//! Surfaces of revolution about a common axis, and pairs of planes.
//!
//! Two surfaces of revolution with a certified common axis (a plane
//! perpendicular to the axis and a sphere centered on it count as surfaces
//! of revolution about it) meet in circles: the crossings of their meridian
//! profiles in the half-plane `(ρ ≥ 0, h)`. Profiles are horizontal lines
//! (planes), vertical lines (cylinders), rays from the apex (cones), and
//! circles (spheres centered on the axis, tori). A tangent crossing is a
//! circle along which the surfaces touch; a crossing on the axis is an
//! isolated point.

use kgeom::curve::{Circle, Line};
use kgeom::frame::Frame;
use kgeom::vec::Vec3;

use super::fiber::Quad;
use super::{Component, Section, Singular, SsiError};
use crate::numeric::{EPS_ON, Mag, mag};

fn v(a: [f64; 3]) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

/// Certified three-way test of a linear deviation.
fn lin(dev: f64, err: f64) -> Mag {
    mag(kcore::interval::Interval::new(
        (dev - err).max(0.0),
        dev + err,
    ))
}

/// Rounding allowance for deviations computed from data of size `s`.
fn rerr(s: f64) -> f64 {
    64.0 * f64::EPSILON * (1.0 + s)
}

/// Distance from `p` to the line `(o, w)` and its rounding allowance.
fn axis_dist(p: Vec3, o: Vec3, w: Vec3) -> (f64, f64) {
    let y = p - o;
    let d = (y - w * y.dot(w)).norm();
    (d, rerr(y.norm()))
}

/// The common axis `(point, unit direction)` of two surfaces, when
/// certified; `Ok(None)` when certainly not coaxial.
pub(crate) fn common_axis(a: &Quad, b: &Quad, ell: f64) -> Result<Option<(Vec3, Vec3)>, SsiError> {
    let fixed = |q: &Quad| match q {
        Quad::Cyl { .. } | Quad::Cone { .. } | Quad::Torus { .. } => {
            Some((v(q.point()), v(q.axis().unwrap_or([0.0, 0.0, 1.0]))))
        }
        _ => None,
    };
    let amb = |what| Err(SsiError::Ambiguous { what, near: None });
    match (fixed(a), fixed(b)) {
        (Some((o1, w1)), Some((o2, w2))) => {
            let tilt = w1.cross(w2).norm() * ell;
            let (d, e) = axis_dist(o2, o1, w1);
            match (lin(tilt, rerr(ell)), lin(d, e)) {
                (Mag::On, Mag::On) => Ok(Some((o1, w1))),
                (Mag::Off, _) | (_, Mag::Off) => Ok(None),
                _ => amb("axes nearly coincident"),
            }
        }
        (Some((o, w)), None) | (None, Some((o, w))) => {
            let other = if fixed(a).is_some() { b } else { a };
            match *other {
                Quad::Sphere { c, .. } => {
                    let (d, e) = axis_dist(v(c), o, w);
                    match lin(d, e) {
                        Mag::On => Ok(Some((o, w))),
                        Mag::Off => Ok(None),
                        Mag::Ambiguous => amb("sphere center near the axis"),
                    }
                }
                Quad::Plane { n, .. } => {
                    let tilt = v(n).cross(w).norm() * ell;
                    match lin(tilt, rerr(ell)) {
                        Mag::On => Ok(Some((o, w))),
                        Mag::Off => Ok(None),
                        Mag::Ambiguous => amb("plane nearly perpendicular to the axis"),
                    }
                }
                _ => Ok(None),
            }
        }
        (None, None) => match (*a, *b) {
            (Quad::Sphere { c: c1, .. }, Quad::Sphere { c: c2, .. }) => {
                let d = v(c2) - v(c1);
                let w = d.normalized().unwrap_or(Vec3::new(0.0, 0.0, 1.0));
                Ok(Some((v(c1), w)))
            }
            (Quad::Sphere { c, .. }, Quad::Plane { n, .. })
            | (Quad::Plane { n, .. }, Quad::Sphere { c, .. }) => Ok(Some((v(c), v(n)))),
            _ => Ok(None),
        },
    }
}

/// A meridian profile primitive in `(ρ, h)`.
#[derive(Debug, Clone, Copy)]
enum Prof {
    /// `h = h0`.
    H(f64),
    /// `ρ = r`.
    V(f64),
    /// Ray from `(0, h0)` along `(sin β, ±cos β)`.
    Ray(f64, f64, f64),
    /// Circle center `(ρc, hc)`, radius `r`.
    Circ(f64, f64, f64),
}

fn profiles(q: &Quad, o: Vec3, w: Vec3) -> Vec<Prof> {
    let h = |p: [f64; 3]| (v(p) - o).dot(w);
    match *q {
        Quad::Plane { o: p, .. } => vec![Prof::H(h(p))],
        Quad::Cyl { r, .. } => vec![Prof::V(r)],
        Quad::Cone { k, sb, cb, .. } => {
            vec![Prof::Ray(h(k), sb, cb), Prof::Ray(h(k), sb, -cb)]
        }
        Quad::Sphere { c, r } => vec![Prof::Circ(0.0, h(c), r)],
        Quad::Torus {
            o: c, big, small, ..
        } => vec![Prof::Circ(big, h(c), small)],
    }
}

/// A crossing of two profiles: `(ρ, h, tangent)`.
type Cross = (f64, f64, bool);

/// Line `p + t d` (d unit, t ≥ tmin) against a circle.
fn line_circle(
    p: [f64; 2],
    d: [f64; 2],
    tmin: f64,
    c: [f64; 2],
    r: f64,
    err: f64,
) -> Result<Vec<Cross>, SsiError> {
    let (dx, dy) = (c[0] - p[0], c[1] - p[1]);
    let along = dx * d[0] + dy * d[1];
    let off = (dx * d[1] - dy * d[0]).abs();
    let gap = off - r;
    let mut out = Vec::new();
    match lin(gap.abs(), err) {
        Mag::On => {
            if along >= tmin {
                out.push((p[0] + along * d[0], p[1] + along * d[1], true));
            }
        }
        Mag::Off if gap < 0.0 => {
            let half = ((r - off) * (r + off)).max(0.0).sqrt();
            for t in [along - half, along + half] {
                if t >= tmin - err {
                    out.push((p[0] + t * d[0], p[1] + t * d[1], false));
                }
            }
        }
        Mag::Off => {}
        Mag::Ambiguous => {
            return Err(SsiError::Ambiguous {
                what: "profiles nearly tangent",
                near: None,
            });
        }
    }
    Ok(out)
}

fn coincident() -> SsiError {
    SsiError::Coincident
}

fn cross(p: &Prof, q: &Prof, ell: f64) -> Result<Vec<Cross>, SsiError> {
    let err = rerr(ell);
    let amb = |what| SsiError::Ambiguous { what, near: None };
    match (*p, *q) {
        (Prof::H(a), Prof::H(b)) => match lin((a - b).abs(), err) {
            Mag::On => Err(coincident()),
            Mag::Off => Ok(vec![]),
            Mag::Ambiguous => Err(amb("parallel planes in the guard band")),
        },
        (Prof::V(a), Prof::V(b)) => match lin((a - b).abs(), err) {
            Mag::On => Err(coincident()),
            Mag::Off => Ok(vec![]),
            Mag::Ambiguous => Err(amb("coaxial cylinders of nearly equal radius")),
        },
        (Prof::H(h), Prof::V(r)) | (Prof::V(r), Prof::H(h)) => Ok(vec![(r, h, false)]),
        (Prof::H(h0), Prof::Ray(hk, sb, cb)) | (Prof::Ray(hk, sb, cb), Prof::H(h0)) => {
            let t = (h0 - hk) / cb;
            match lin(t.abs(), err) {
                Mag::On => Ok(vec![(0.0, hk, true)]),
                Mag::Off if t > 0.0 => Ok(vec![(t * sb, h0, false)]),
                Mag::Off => Ok(vec![]),
                Mag::Ambiguous => Err(amb("plane through the cone apex in the guard band")),
            }
        }
        (Prof::V(r), Prof::Ray(hk, sb, cb)) | (Prof::Ray(hk, sb, cb), Prof::V(r)) => {
            let t = r / sb;
            Ok(vec![(r, hk + t * cb, false)])
        }
        (Prof::Ray(h1, s1, c1), Prof::Ray(h2, s2, c2)) => {
            // (t s1, h1 + t c1) = (τ s2, h2 + τ c2).
            let det = -s1 * c2 + c1 * s2;
            let same_apex = lin((h1 - h2).abs(), err);
            if lin(det.abs() * ell, err) == Mag::On {
                return match same_apex {
                    Mag::On if (c1 > 0.0) == (c2 > 0.0) => Err(coincident()),
                    _ => Ok(vec![]),
                };
            }
            if same_apex == Mag::On {
                return Ok(vec![(0.0, h1, true)]);
            }
            if same_apex == Mag::Ambiguous {
                return Err(amb("cone apexes nearly coincident"));
            }
            // τ = t s1 / s2, so t (c1 s2 - s1 c2) = (h2 - h1) s2.
            let dh = h2 - h1;
            let t = dh * s2 / det;
            let tau = dh * s1 / det;
            if t > err && tau > err {
                Ok(vec![(t * s1, h1 + t * c1, false)])
            } else if t < -err || tau < -err {
                Ok(vec![])
            } else {
                Err(amb("cone profiles meet near an apex"))
            }
        }
        (Prof::Circ(rc, hc, r), l) | (l, Prof::Circ(rc, hc, r)) if !matches!(l, Prof::Circ(..)) => {
            let (p0, d, tmin) = match l {
                Prof::H(h) => ([0.0, h], [1.0, 0.0], f64::NEG_INFINITY),
                Prof::V(rr) => ([rr, 0.0], [0.0, 1.0], f64::NEG_INFINITY),
                Prof::Ray(hk, sb, cb) => ([0.0, hk], [sb, cb], 0.0),
                Prof::Circ(..) => unreachable!("guarded"),
            };
            let pts = line_circle(p0, d, tmin, [rc, hc], r, err)?;
            Ok(pts.into_iter().filter(|x| x.0 >= -err).collect())
        }
        (Prof::Circ(r1c, h1, r1), Prof::Circ(r2c, h2, r2)) => {
            let (dx, dy) = (r2c - r1c, h2 - h1);
            let d = (dx * dx + dy * dy).sqrt();
            if lin(d, err) == Mag::On {
                return match lin((r1 - r2).abs(), err) {
                    Mag::On => Err(coincident()),
                    Mag::Off => Ok(vec![]),
                    Mag::Ambiguous => Err(amb("concentric profiles of nearly equal radius")),
                };
            }
            let outer = d - (r1 + r2);
            let inner = d - (r1 - r2).abs();
            let (mo, mi) = (lin(outer.abs(), err), lin(inner.abs(), err));
            if mo == Mag::Ambiguous || mi == Mag::Ambiguous {
                return Err(amb("profile circles nearly tangent"));
            }
            let ux = [dx / d, dy / d];
            if mo == Mag::On || mi == Mag::On {
                let sgn = if mo == Mag::On || r1 >= r2 { 1.0 } else { -1.0 };
                let p = (r1c + sgn * r1 * ux[0], h1 + sgn * r1 * ux[1], true);
                return Ok(if p.0 >= -err { vec![p] } else { vec![] });
            }
            if outer > 0.0 || inner < 0.0 {
                return Ok(vec![]);
            }
            let a = (d * d + r1 * r1 - r2 * r2) / (2.0 * d);
            let hgt = (r1 * r1 - a * a).max(0.0).sqrt();
            let base = [r1c + a * ux[0], h1 + a * ux[1]];
            Ok([1.0, -1.0]
                .into_iter()
                .map(|s| (base[0] - s * hgt * ux[1], base[1] + s * hgt * ux[0], false))
                .filter(|x| x.0 >= -err)
                .collect())
        }
        _ => Ok(vec![]),
    }
}

/// Section of two coaxial surfaces of revolution.
pub(crate) fn coaxial(a: &Quad, b: &Quad, o: Vec3, w: Vec3, ell: f64) -> Result<Section, SsiError> {
    let pa = profiles(a, o, w);
    let pb = profiles(b, o, w);
    let mut pts: Vec<Cross> = Vec::new();
    for p in &pa {
        for q in &pb {
            for x in cross(p, q, ell)? {
                // Merge duplicates (cone rays share the apex).
                if !pts
                    .iter()
                    .any(|y| (y.0 - x.0).abs() <= EPS_ON && (y.1 - x.1).abs() <= EPS_ON)
                {
                    pts.push(x);
                }
            }
        }
    }
    let mut out = Section {
        components: Vec::new(),
        singular: Vec::new(),
    };
    for (rho, h, tangent) in pts {
        let center = o + w * h;
        match lin(rho.abs(), rerr(ell)) {
            Mag::On => out.singular.push(Singular::Isolated { point: center }),
            Mag::Ambiguous => {
                return Err(SsiError::Ambiguous {
                    what: "circle of nearly zero radius",
                    near: Some(center),
                });
            }
            Mag::Off => {
                let frame =
                    Frame::from_z(center, w).map_err(|_| SsiError::InvalidInput("axis frame"))?;
                let c = Circle::new(frame, rho).map_err(|_| SsiError::InvalidInput("circle"))?;
                if tangent {
                    out.singular.push(Singular::Touch {
                        component: out.components.len(),
                    });
                }
                out.components.push(Component::Circle(c));
            }
        }
    }
    Ok(out)
}

/// Two planes: a line, nothing (parallel), or coincidence.
pub(crate) fn plane_plane(a: &Quad, b: &Quad, ell: f64) -> Result<Section, SsiError> {
    let (Quad::Plane { o: o1, n: n1 }, Quad::Plane { o: o2, n: n2 }) = (*a, *b) else {
        return Err(SsiError::InvalidInput("plane_plane needs two planes"));
    };
    let (n1, n2) = (v(n1), v(n2));
    let d = n1.cross(n2);
    let empty = Section {
        components: Vec::new(),
        singular: Vec::new(),
    };
    match lin(d.norm() * ell, rerr(ell)) {
        Mag::On => {
            let gap = (v(o2) - v(o1)).dot(n1).abs();
            match lin(gap, rerr(ell)) {
                Mag::On => Err(SsiError::Coincident),
                Mag::Off => Ok(empty),
                Mag::Ambiguous => Err(SsiError::Ambiguous {
                    what: "parallel planes in the guard band",
                    near: None,
                }),
            }
        }
        Mag::Ambiguous => Err(SsiError::Ambiguous {
            what: "planes nearly parallel",
            near: None,
        }),
        Mag::Off => {
            // Point on both planes nearest to o1: o1 + α n1 + β n2.
            let (h1, h2) = (0.0, (v(o2) - v(o1)).dot(n2));
            let c = n1.dot(n2);
            let det = 1.0 - c * c;
            let al = (h1 - h2 * c) / det;
            let be = (h2 - h1 * c) / det;
            let p = v(o1) + n1 * al + n2 * be;
            let line = Line::new(p, d).map_err(|_| SsiError::InvalidInput("line"))?;
            Ok(Section {
                components: vec![Component::Line(line)],
                singular: Vec::new(),
            })
        }
    }
}
