//! Which side of its loops a sphere or torus face covers, told by its seam.
//!
//! A loop cuts these carriers into two bounded regions, so an inverted bound
//! flag leaves a face that is valid by itself and covers the wrong region.
//! Systems that write seams give more: a loop running along a seam in both
//! directions bounds a disc of the parameter plane, and the face is that
//! disc (less its holes). With the loops listed interior-left seen from the
//! side shown, the area
//!
//! `A = σ (−∮ G(v) du)`, `G' = |∂u × ∂v|`, `σ = ±1` the face sense,
//!
//! is then positive (`G = R² sin v` on a sphere, `r (R v + r sin v)` on a
//! torus). A loop through one pole of a sphere turns once around the axis
//! there without an edge saying so.

use kcore::math;
use kgeom::frame::Frame;
use kgeom::vec::Point3;
use kmodel::brep::{BrepCurve, BrepSurface, SplineTable};
use kmodel::sew::{SewEdge, SewFace, SewUse};
use ktopo::entity::Sense;

const TAU: f64 = core::f64::consts::TAU;
const PI: f64 = core::f64::consts::PI;
/// Samples per edge; only the sign of an area well away from zero is used.
const SAMPLES: u32 = 32;
/// Neighbours in one coordinate compared when looking for a seam.
const NEAR: usize = 8;

/// Parameters of a sphere or torus.
struct Chart {
    frame: Frame,
    big: f64,
    small: f64,
    pole: f64,
}

impl Chart {
    fn of(s: &BrepSurface, tolerance: f64) -> Option<Chart> {
        let (frame, big, small) = match s {
            BrepSurface::Sphere(s) => (*s.frame(), 0.0, s.radius()),
            BrepSurface::Torus(t) => (*t.frame(), t.major_radius(), t.minor_radius()),
            _ => return None,
        };
        Some(Chart {
            frame,
            big,
            small,
            pole: 4.0 * tolerance,
        })
    }

    /// `(u, v)`; no `u` at a pole.
    fn at(&self, p: Point3) -> (Option<f64>, f64) {
        let l = self.frame.to_local(p);
        let rho = (l.x * l.x + l.y * l.y).sqrt();
        let u = (rho > self.pole).then(|| math::atan2(l.y, l.x));
        (u, math::atan2(l.z, rho - self.big))
    }

    /// The integral of the area element in `v`.
    fn g(&self, v: f64) -> f64 {
        self.small * (self.big * v + self.small * math::sin(v))
    }
}

fn point(splines: &SplineTable, edge: &SewEdge, k: u32) -> Option<Point3> {
    let s = f64::from(k) / f64::from(SAMPLES);
    match edge {
        SewEdge::Arc { curve, range, .. } => {
            eval(splines, curve, range.0 + (range.1 - range.0) * s)
        }
        SewEdge::Ring { curve } => eval(splines, curve, curve.period()? * s),
        SewEdge::Approximate { curve, .. } => {
            let at = s * curve.pieces() as f64;
            let piece = (at as usize).min(curve.pieces() - 1);
            curve.eval(piece, at - piece as f64)
        }
    }
}

fn eval(splines: &SplineTable, curve: &BrepCurve, t: f64) -> Option<Point3> {
    match curve {
        BrepCurve::Spline(handle) => Some(splines.curve(*handle)?.eval(t)),
        curve => Some(curve.eval(t)),
    }
}

/// Whether two uses of the loop run along one curve in opposite directions.
fn has_seam(splines: &SplineTable, uses: &[SewUse], tolerance: f64) -> bool {
    let mut spans: Vec<[Point3; 3]> = Vec::with_capacity(uses.len());
    for u in uses {
        let ends = match u.sense {
            Sense::Forward => [0, SAMPLES],
            Sense::Reversed => [SAMPLES, 0],
        };
        let [Some(a), Some(mid), Some(b)] =
            [ends[0], SAMPLES / 2, ends[1]].map(|k| point(splines, &u.edge, k))
        else {
            return false;
        };
        spans.push([mid, a, b]);
    }
    spans.sort_by(|a, b| a[0].x.total_cmp(&b[0].x));
    let near = |p: Point3, q: Point3| p.dist(q) <= 2.0 * tolerance;
    (0..spans.len()).any(|i| {
        let [mid, a, b] = spans[i];
        spans[i + 1..]
            .iter()
            .take(NEAR)
            .any(|o| near(o[0], mid) && near(o[1], b) && near(o[2], a))
    })
}

/// Signed area of a sphere or torus face with a seam; `None` when it has
/// none or the area does not tell.
pub(super) fn seamed_area(face: &SewFace, splines: &SplineTable, tolerance: f64) -> Option<f64> {
    let chart = Chart::of(&face.surface, tolerance)?;
    if !face.loops.iter().any(|l| has_seam(splines, l, tolerance)) {
        return None;
    }
    let mut total = 0.0;
    for l in &face.loops {
        total -= along(&chart, splines, l)?;
    }
    let sigma = match face.sense {
        Sense::Forward => 1.0,
        Sense::Reversed => -1.0,
    };
    // Far below any face, far above rounding.
    let floor = 1e-9 * chart.small * (chart.small + chart.big);
    (total.abs() > floor).then_some(total * sigma)
}

/// `∮ G(v) du` over a loop bounding a disc of the parameter plane.
fn along(chart: &Chart, splines: &SplineTable, uses: &[SewUse]) -> Option<f64> {
    let lift = |x: f64, to: f64| x + TAU * ((to - x) / TAU).round();
    let mut sum = 0.0;
    let mut last: Option<(f64, f64)> = None;
    let mut first: Option<(f64, f64)> = None;
    let mut poles = [false; 2];
    for u in uses {
        for k in 0..=SAMPLES {
            let k = match u.sense {
                Sense::Forward => k,
                Sense::Reversed => SAMPLES - k,
            };
            let (at, v) = chart.at(point(splines, &u.edge, k)?);
            let Some(at) = at else {
                poles[usize::from(v > 0.0)] = true;
                continue;
            };
            let next = match last {
                Some((u0, v0)) => {
                    let next = (lift(at, u0), lift(v, v0));
                    sum += 0.5 * (chart.g(v0) + chart.g(next.1)) * (next.0 - u0);
                    next
                }
                None => (at, v),
            };
            first.get_or_insert(next);
            last = Some(next);
        }
    }
    let (start, end) = (first?, last?);
    // Back to the first sample.
    let close = (lift(start.0, end.0), lift(start.1, end.1));
    sum += 0.5 * (chart.g(end.1) + chart.g(close.1)) * (close.0 - end.0);
    let turned = ((close.0 - start.0) / TAU).round();
    let raised = ((close.1 - start.1) / TAU).round();
    match (turned == 0.0, poles) {
        _ if raised != 0.0 => None,
        (true, [false, false]) => Some(sum),
        (false, [true, false]) => Some(sum - chart.g(-0.5 * PI) * turned * TAU),
        (false, [false, true]) => Some(sum - chart.g(0.5 * PI) * turned * TAU),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use kgeom::curve::Circle;
    use kgeom::surface::{Sphere, Torus};
    use kgeom::vec::Vec3;

    const V: fn(f64, f64, f64) -> Vec3 = Vec3::new;

    fn arc(c: Circle, range: (f64, f64), sense: Sense) -> SewUse {
        SewUse {
            edge: SewEdge::Arc {
                curve: Box::new(BrepCurve::Circle(c)),
                range,
                ends: [range.0, range.1].map(|t| BrepCurve::Circle(c).eval(t)),
            },
            sense,
        }
    }

    fn circle(o: Vec3, z: Vec3, x: Vec3, r: f64) -> Circle {
        Circle::new(Frame::new(o, z, x).unwrap(), r).unwrap()
    }

    /// Both regions of a cap and of a quarter bend, with seams, from the
    /// closed forms of their areas.
    #[test]
    fn seamed_faces_have_their_closed_form_areas() {
        let none = SplineTable::default();
        let (x, y, z) = (V(1.0, 0.0, 0.0), V(0.0, 1.0, 0.0), V(0.0, 0.0, 1.0));
        let o = V(0.0, 0.0, 0.0);
        // The cap of a unit sphere above z = 1/2: area 2π(1 − 1/2).
        let rim = circle(z * 0.5, z, x, 0.75f64.sqrt());
        let meridian = circle(o, -y, x, 1.0);
        let up = (PI / 6.0, PI / 2.0);
        let cap = |reverse: bool| {
            let mut uses = vec![
                arc(rim, (0.0, TAU), Sense::Forward),
                arc(meridian, up, Sense::Forward),
                arc(meridian, up, Sense::Reversed),
            ];
            if reverse {
                uses.reverse();
                uses.iter_mut().for_each(|u| u.sense = u.sense.flipped());
            }
            SewFace {
                surface: BrepSurface::Sphere(Sphere::new(Frame::world(), 1.0).unwrap()),
                sense: Sense::Forward,
                loops: vec![uses],
            }
        };
        let a = seamed_area(&cap(false), &none, 1e-8).unwrap();
        assert!((a - PI).abs() < 1e-2, "{a}");
        assert_eq!(seamed_area(&cap(true), &none, 1e-8), Some(-a));
        let turned = SewFace {
            sense: Sense::Reversed,
            ..cap(true)
        };
        assert_eq!(seamed_area(&turned, &none, 1e-8), Some(a));
        // A quarter of a torus: area (2πr)(2πR)/4.
        let (big, small) = (3.0, 1.0);
        let start = circle(x * big, -y, x, small);
        let end = circle(y * big, x, y, small);
        let seam = circle(o, z, x, big + small);
        let bend = SewFace {
            surface: BrepSurface::Torus(Torus::new(Frame::world(), big, small).unwrap()),
            sense: Sense::Forward,
            loops: vec![vec![
                arc(seam, (0.0, PI / 2.0), Sense::Forward),
                arc(end, (0.0, TAU), Sense::Forward),
                arc(seam, (0.0, PI / 2.0), Sense::Reversed),
                arc(start, (0.0, TAU), Sense::Reversed),
            ]],
        };
        let a = seamed_area(&bend, &none, 1e-8).unwrap();
        assert!((a - PI * PI * big * small).abs() < 0.1, "{a}");
        // Without a seam the loops do not tell.
        let mut open = bend;
        open.loops[0].truncate(2);
        assert_eq!(seamed_area(&open, &none, 1e-8), None);
    }
}
