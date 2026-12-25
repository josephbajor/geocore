//! Spline carriers: a file's B-spline curves and surfaces brought into the
//! canonical form of [`kmodel::freeform`].
//!
//! `B_SPLINE_SURFACE_WITH_KNOTS`, `BEZIER_SURFACE`, `UNIFORM_SURFACE` and
//! `QUASI_UNIFORM_SURFACE` are read as simple instances, or as complex ones
//! with `RATIONAL_B_SPLINE_SURFACE`; the curves are those of
//! [`super::section`]. What a file may leave open is settled here:
//!
//! * knots that are not clamped (uniform and periodic forms) are cut at the
//!   ends of the domain, which keeps the geometry;
//! * ends that coincide, and sides that are one point, within the kernel's
//!   linear resolution are made to coincide exactly (a file's decimals need
//!   not repeat);
//! * a surface whose control points lie in one plane within that resolution
//!   is that plane: converters write every flat face as a B-spline.
//!
//! Everything else (degree, pieces, tangents, regularity) is decided by the
//! class itself, whose refusal is passed on.

use kcore::tolerance::LINEAR_RESOLUTION;
use kgeom::frame::Frame;
use kgeom::nurbs::{NurbsCurve, NurbsSurface};
use kgeom::surface::Plane;
use kgeom::vec::{Point3, Vec3};
use kmodel::brep::BrepSurface;
use kmodel::freeform::{FreeformError, SplineCurve, SplineSurface};

use super::geom::{FileSurface, invalid, point};
use super::model::{Model, Rec, number};
use super::section::{Poles, degree, implied_knots, knots};
use crate::error::{At, StepReadError};
use crate::part21::{Body, Param};

/// Simple entities read as surfaces here.
pub(super) const SURFACES: [&str; 4] = [
    "B_SPLINE_SURFACE_WITH_KNOTS",
    "BEZIER_SURFACE",
    "UNIFORM_SURFACE",
    "QUASI_UNIFORM_SURFACE",
];

/// Relative difference below which two end weights are one.
const SAME_WEIGHT: f64 = 1e-12;

/// A control point and its weight.
type Control = (Point3, f64);

/// Control rows across one direction with its knots.
struct Net {
    degree: usize,
    knots: Vec<f64>,
    rows: Vec<Vec<Control>>,
}

impl Net {
    /// Cut the knots at both ends of the domain.
    fn clamp(&mut self) {
        self.clamp_start();
        self.turn();
        self.clamp_start();
        self.turn();
    }

    /// Run the direction backwards.
    fn turn(&mut self) {
        self.rows.reverse();
        self.knots.reverse();
        self.knots.iter_mut().for_each(|k| *k = -*k);
    }

    fn clamp_start(&mut self) {
        let p = self.degree;
        let start = self.knots[p];
        // The first span that is not empty; controls before it are not used.
        let mut first = p;
        while first + 1 < self.rows.len() && self.knots[first + 1] == start {
            first += 1;
        }
        self.knots.drain(..first - p);
        self.rows.drain(..first - p);
        if self.knots[0] == start {
            return;
        }
        // Blossom values of the first piece at `start`, repeated, and the
        // knots that follow.
        let mut fresh = Vec::with_capacity(p);
        for i in 0..p {
            let args: Vec<f64> = (0..p)
                .map(|k| {
                    if k < p - i {
                        start
                    } else {
                        self.knots[i + k + 1]
                    }
                })
                .collect();
            fresh.push(self.blossom(&args));
        }
        for (row, new) in self.rows.iter_mut().zip(fresh) {
            *row = new;
        }
        self.knots[..p].fill(start);
    }

    /// The blossom of the first piece.
    fn blossom(&self, args: &[f64]) -> Vec<Control> {
        let p = self.degree;
        let mut d: Vec<Vec<[f64; 4]>> = self.rows[..=p]
            .iter()
            .map(|row| {
                let lift = |&(q, w): &Control| [q.x * w, q.y * w, q.z * w, w];
                row.iter().map(lift).collect()
            })
            .collect();
        for (step, a) in args.iter().enumerate() {
            for j in (step + 1..=p).rev() {
                let (lo, hi) = (self.knots[j], self.knots[j + p - step]);
                let s = (a - lo) / (hi - lo);
                let (before, here) = d.split_at_mut(j);
                for (x, y) in before[j - 1].iter().zip(&mut here[0]) {
                    for k in 0..4 {
                        y[k] = (1.0 - s) * x[k] + s * y[k];
                    }
                }
            }
        }
        let project = |h: &[f64; 4]| {
            let w = h[3];
            (Point3::new(h[0] / w, h[1] / w, h[2] / w), w)
        };
        d[p].iter().map(project).collect()
    }

    /// Make first and last row equal where they coincide.
    fn close(&mut self) {
        let last = self.rows.len() - 1;
        let same = self.rows[0].iter().zip(&self.rows[last]).all(|(a, b)| {
            a.0.dist(b.0) <= LINEAR_RESOLUTION && (a.1 - b.1).abs() <= SAME_WEIGHT * a.1.abs()
        });
        if same {
            self.rows[last] = self.rows[0].clone();
        }
    }

    /// Make a side that is one point exactly so.
    fn gather(&mut self) {
        let last = self.rows.len() - 1;
        for side in [0, last] {
            let row = &mut self.rows[side];
            let q = row[0].0;
            if row.len() > 1 && row.iter().all(|c| c.0.dist(q) <= LINEAR_RESOLUTION) {
                row.iter_mut().for_each(|c| c.0 = q);
            }
        }
    }

    /// Exchange the directions, given the other one's degree and knots.
    fn transposed(self, degree: usize, knots: Vec<f64>) -> (Net, usize, Vec<f64>) {
        let across = self.rows[0].len();
        let rows = (0..across)
            .map(|j| self.rows.iter().map(|row| row[j]).collect())
            .collect();
        let net = Net {
            degree,
            knots,
            rows,
        };
        (net, self.degree, self.knots)
    }
}

/// Points and weights, the latter only where they differ.
fn split(controls: impl Iterator<Item = Control>) -> (Vec<Point3>, Option<Vec<f64>>) {
    let (points, weights): (Vec<Point3>, Vec<f64>) = controls.unzip();
    let rational = weights.iter().any(|w| *w != weights[0]);
    (points, rational.then_some(weights))
}

/// The carrier of a file's B-spline or polyline.
pub(super) fn curve(poles: &Poles) -> Result<SplineCurve, FreeformError> {
    let polyline = poles.degree == 0;
    let degree = poles.degree.max(1);
    let n = poles.points.len();
    if n <= degree {
        return Err(FreeformError::Invalid("too few control points"));
    }
    let knots = if polyline {
        let at = |k: usize| k.clamp(1, n) as f64 - 1.0;
        (0..n + 2).map(at).collect()
    } else {
        poles.knots.clone()
    };
    let weight = |i: usize| poles.weights.as_ref().map_or(1.0, |w| w[i]);
    let mut net = Net {
        degree,
        knots,
        rows: (0..n).map(|i| vec![(poles.points[i], weight(i))]).collect(),
    };
    net.clamp();
    net.close();
    let (points, weights) = split(net.rows.into_iter().flatten());
    NurbsCurve::new(degree, net.knots, points, weights)
        .map_err(|_| FreeformError::Invalid("spline curve data"))
        .and_then(SplineCurve::new)
}

/// Data of a B-spline surface as the file gives it.
struct SurfaceData {
    degrees: [usize; 2],
    knots: [Vec<f64>; 2],
    /// `rows[i][j]`: `i` along `u`.
    rows: Vec<Vec<Control>>,
}

impl SurfaceData {
    fn read(self, at: At, entity: &str) -> Result<FileSurface, StepReadError> {
        let [du, dv] = self.degrees;
        let [ku, kv] = self.knots;
        let mut net = Net {
            degree: du,
            knots: ku,
            rows: self.rows,
        };
        net.clamp();
        net.close();
        net.gather();
        let (mut net, du, ku) = net.transposed(dv, kv);
        net.clamp();
        net.close();
        net.gather();
        let (net, dv, kv) = net.transposed(du, ku);
        let flat = plane(&net.rows);
        let (points, weights) = split(net.rows.into_iter().flatten());
        let made = NurbsSurface::new(du, dv, net.knots, kv, points, weights)
            .map_err(|_| FreeformError::Invalid("spline surface data"))
            .and_then(SplineSurface::new);
        match (flat, made) {
            (Some(Flat { plane, even: true }), _) => {
                Ok(FileSurface::Exact(BrepSurface::Plane(plane)))
            }
            (Some(Flat { plane, .. }), Ok(_)) => Ok(FileSurface::Exact(BrepSurface::Plane(plane))),
            (_, Ok(surface)) => Ok(FileSurface::Spline(Box::new(surface))),
            (_, Err(error)) => Err(StepReadError::Spline {
                at,
                entity: entity.to_owned(),
                error,
            }),
        }
    }
}

struct Flat {
    /// With `z` along the natural normal.
    plane: Plane,
    /// The map of a polynomial patch is proven not to fold.
    even: bool,
}

/// The plane of a flat control net.
fn plane(rows: &[Vec<Control>]) -> Option<Flat> {
    let (nu, nv) = (rows.len(), rows[0].len());
    // Twice the area vector of the net's outline.
    let outline = (0..nv)
        .map(|j| rows[0][j].0)
        .chain((1..nu).map(|i| rows[i][nv - 1].0))
        .chain((0..nv - 1).rev().map(|j| rows[nu - 1][j].0))
        .chain((1..nu - 1).rev().map(|i| rows[i][0].0));
    let outline: Vec<Point3> = outline.collect();
    let origin = rows[0][0].0;
    let turned = outline
        .windows(2)
        .fold(Vec3::new(0.0, 0.0, 0.0), |sum, pair| {
            sum + (pair[0] - origin).cross(pair[1] - origin)
        });
    // The outline runs along `v` first.
    let normal = (-turned).normalized()?;
    let off = |c: &Control| (c.0 - origin).dot(normal).abs();
    if rows.iter().flatten().any(|c| off(c) > LINEAR_RESOLUTION) {
        return None;
    }
    let across = outline
        .iter()
        .map(|p| *p - origin)
        .max_by(|a, b| a.norm().total_cmp(&b.norm()))?;
    let plane = Plane::new(Frame::new(origin, normal, across).ok()?);
    // `S_u × S_v` is a positive combination of products of differences.
    let weight = rows[0][0].1;
    let polynomial = rows.iter().flatten().all(|c| c.1 == weight);
    let along_u = rows
        .windows(2)
        .flat_map(|w| w[0].iter().zip(&w[1]).map(|(a, b)| b.0 - a.0));
    let along_u: Vec<Vec3> = along_u.collect();
    let along_v = rows
        .iter()
        .flat_map(|r| r.windows(2).map(|w| w[1].0 - w[0].0));
    let along_v: Vec<Vec3> = along_v.collect();
    let even = polynomial
        && along_u.len().saturating_mul(along_v.len()) <= 1 << 20
        && along_u
            .iter()
            .all(|a| along_v.iter().all(|b| a.cross(*b).dot(normal) >= 0.0));
    Some(Flat { plane, even })
}

/// The rows of control points at parameter `i`.
fn net(
    m: &Model<'_>,
    rec: &Rec<'_>,
    i: usize,
    scale: f64,
) -> Result<Vec<Vec<Point3>>, StepReadError> {
    let rows = rec.list(i)?;
    let mut out: Vec<Vec<Point3>> = Vec::with_capacity(rows.len());
    for row in rows {
        let Param::List(items) = row else {
            return Err(invalid(rec.at, "control points are not a net"));
        };
        let read = |p: &Param| match p {
            Param::Ref(id) => point(m, *id, scale, rec.at),
            _ => Err(invalid(rec.at, "control points are not a net")),
        };
        out.push(items.iter().map(read).collect::<Result<_, _>>()?);
    }
    let width = out.first().map_or(0, Vec::len);
    if out.len() < 2 || width < 2 || out.iter().any(|r| r.len() != width) {
        return Err(invalid(rec.at, "control points are not a net"));
    }
    Ok(out)
}

/// Read a simple instance named in [`SURFACES`].
pub(super) fn surface(
    m: &Model<'_>,
    rec: &Rec<'_>,
    scale: f64,
) -> Result<FileSurface, StepReadError> {
    let explicit = rec.name() == SURFACES[0];
    rec.arity(if explicit { 13 } else { 8 })?;
    let degrees = [degree(rec, 1)?, degree(rec, 2)?];
    let points = net(m, rec, 3, scale)?;
    let size = [points.len(), points[0].len()];
    let of = |k: usize| {
        if explicit {
            knots(rec, [8 + k, 10 + k], degrees[k], size[k])
        } else {
            implied_knots(rec, rec.name(), degrees[k], size[k])
        }
    };
    let data = SurfaceData {
        degrees,
        knots: [of(0)?, of(1)?],
        rows: points
            .into_iter()
            .map(|row| row.into_iter().map(|p| (p, 1.0)).collect())
            .collect(),
    };
    data.read(rec.at, rec.name())
}

/// Read a complex instance that is a B-spline surface; `None` for any other
/// instance.
pub(super) fn complex_surface(
    m: &Model<'_>,
    id: u64,
    scale: f64,
    from: At,
) -> Result<Option<FileSurface>, StepReadError> {
    let inst = m.inst(id, from)?;
    let (Body::Complex(_), Some(base)) = (&inst.body, inst.part("B_SPLINE_SURFACE")) else {
        return Ok(None);
    };
    let at = m.at(id);
    let base = Rec { at, rec: base };
    base.arity(7)?;
    let degrees = [degree(&base, 0)?, degree(&base, 1)?];
    let points = net(m, &base, 2, scale)?;
    let size = [points.len(), points[0].len()];
    let explicit = inst.part(SURFACES[0]).map(|rec| Rec { at, rec });
    if let Some(rec) = &explicit {
        rec.arity(5)?;
    }
    let implied = SURFACES[1..].iter().find(|n| inst.part(n).is_some());
    let of = |k: usize| match (&explicit, implied) {
        (Some(rec), _) => knots(rec, [k, 2 + k], degrees[k], size[k]),
        (None, Some(name)) => implied_knots(&base, name, degrees[k], size[k]),
        (None, None) => Err(invalid(at, "B-spline surface without knots")),
    };
    let knots = [of(0)?, of(1)?];
    let weights = match inst.part("RATIONAL_B_SPLINE_SURFACE") {
        Some(rec) => {
            let rec = Rec { at, rec };
            rec.arity(1)?;
            weights(&rec, size)?
        }
        None => vec![vec![1.0; size[1]]; size[0]],
    };
    let rows = points
        .into_iter()
        .zip(weights)
        .map(|(p, w)| p.into_iter().zip(w).collect())
        .collect();
    let data = SurfaceData {
        degrees,
        knots,
        rows,
    };
    data.read(at, base.name()).map(Some)
}

fn weights(rec: &Rec<'_>, size: [usize; 2]) -> Result<Vec<Vec<f64>>, StepReadError> {
    let bad = || {
        invalid(
            rec.at,
            "weights are not positive numbers, one per control point",
        )
    };
    let mut out = Vec::with_capacity(size[0]);
    for row in rec.list(0)? {
        let Param::List(items) = row else {
            return Err(bad());
        };
        let positive = |p: &Param| number(p).filter(|w| w.is_finite() && *w > 0.0);
        let row: Vec<f64> = items
            .iter()
            .map(positive)
            .collect::<Option<_>>()
            .ok_or_else(bad)?;
        if row.len() != size[1] {
            return Err(bad());
        }
        out.push(row);
    }
    if out.len() != size[0] {
        return Err(bad());
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The B-spline basis by its defining recursion.
    fn basis(knots: &[f64], i: usize, p: usize, t: f64) -> f64 {
        if p == 0 {
            return f64::from(u8::from(knots[i] <= t && t < knots[i + 1]));
        }
        let share = |a: f64, w: f64, n: f64| if w > 0.0 { a / w * n } else { 0.0 };
        share(
            t - knots[i],
            knots[i + p] - knots[i],
            basis(knots, i, p - 1, t),
        ) + share(
            knots[i + p + 1] - t,
            knots[i + p + 1] - knots[i + 1],
            basis(knots, i + 1, p - 1, t),
        )
    }

    fn sum(controls: impl Iterator<Item = (f64, Control)>) -> Point3 {
        let (mut q, mut w) = (Vec3::new(0.0, 0.0, 0.0), 0.0);
        for (n, (p, weight)) in controls {
            q += p * (n * weight);
            w += n * weight;
        }
        q / w
    }

    /// Knots in no way clamped, some of them double, on rational controls.
    const KNOTS: [f64; 11] = [-2.0, -1.5, -0.5, 0.0, 0.7, 1.0, 1.0, 2.0, 2.5, 3.5, 3.6];

    fn control(k: usize) -> Control {
        let x = k as f64;
        let bump = [0.0, 1.0, 0.3, 1.4, 0.2, 1.1, 0.4][k % 7];
        (
            Point3::new(x, bump, 0.1 * x * x),
            [1.0, 1.3, 0.8, 1.1, 0.9, 1.2, 1.0][k % 7],
        )
    }

    #[test]
    fn unclamped_curves_keep_their_geometry() {
        let controls: Vec<Control> = (0..7).map(control).collect();
        let made = curve(&Poles {
            degree: 3,
            knots: KNOTS.to_vec(),
            points: controls.iter().map(|c| c.0).collect(),
            weights: Some(controls.iter().map(|c| c.1).collect()),
        })
        .expect("in the class");
        assert_eq!(made.domain(), (0.0, 2.0));
        for k in 0..40 {
            let t = f64::from(k) / 20.0;
            let n = |i: usize| basis(&KNOTS, i, 3, t);
            let expected = sum(controls.iter().enumerate().map(|(i, c)| (n(i), *c)));
            assert!(made.eval(t).dist(expected) <= 1e-13, "{t}");
        }
    }

    /// A uniform periodic cubic closes with its first controls repeated.
    #[test]
    fn uniform_periodic_curves_close() {
        let ring = [
            (2.0, 0.0),
            (0.5, 1.8),
            (-1.6, 1.0),
            (-1.5, -1.2),
            (0.6, -1.9),
        ];
        let points: Vec<Point3> = (0..8)
            .map(|k| Point3::new(ring[k % 5].0, ring[k % 5].1, 0.4))
            .collect();
        let made = curve(&Poles {
            degree: 3,
            knots: (0..12).map(f64::from).collect(),
            points,
            weights: None,
        })
        .expect("in the class");
        assert_eq!(made.period(), Some(5.0));
    }

    #[test]
    fn unclamped_surfaces_keep_their_geometry() {
        let rows: Vec<Vec<Control>> = (0..7)
            .map(|i| {
                let (p, w) = control(i);
                let lift = |j: usize| Vec3::new(0.0, 0.2 * j as f64, 2.0 * j as f64);
                (0..7).map(|j| (p + lift(j), w * control(j).1)).collect()
            })
            .collect();
        let data = SurfaceData {
            degrees: [3, 3],
            knots: [KNOTS.to_vec(), KNOTS.to_vec()],
            rows: rows.clone(),
        };
        let at = At { id: 1, line: 1 };
        let FileSurface::Spline(made) = data.read(at, "test").expect("in the class") else {
            panic!("not a spline");
        };
        for k in 0..100 {
            let (u, v) = (f64::from(k % 10) / 5.0, f64::from(k / 10) / 5.0);
            let terms = rows.iter().enumerate().flat_map(|(i, row)| {
                let n = basis(&KNOTS, i, 3, u);
                let m = move |j| n * basis(&KNOTS, j, 3, v);
                row.iter().enumerate().map(move |(j, c)| (m(j), *c))
            });
            assert!(made.eval([u, v]).dist(sum(terms)) <= 1e-12, "{u} {v}");
        }
    }
}
