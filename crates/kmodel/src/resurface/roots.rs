//! The crossing of a curve and a surface that continues an old vertex.
//!
//! While carriers move, a vertex travels with a crossing of an edge curve
//! and a face carrier. As long as the two stay transversal there, the curve
//! keeps passing the surface the same way (from its inner to its outer side
//! or back), and between two crossings of one way there is always one of
//! the other. [`continuation`] therefore isolates *every* crossing within
//! reach of the old position (certified interval isolation, see
//! [`crate::geom_roots`]), keeps those passing the way the old vertex did,
//! and accepts the nearest only when it is certified nearer than the next.
//! A crossing that cannot be isolated, or two about equally near, refuse.

use kgeom::vec::Vec3;

use super::ResurfaceError;
use super::carrier::{ambiguous, curve_eval, curve_radius, decide, distance, project};
use crate::brep::{BrepCurve, BrepSurface};
use crate::geom::{Curve, Surface};
use crate::geom_roots::curve_surface_roots;
use crate::numeric::Side;

const PI: f64 = core::f64::consts::PI;
const TAU: f64 = core::f64::consts::TAU;

/// Newton on the signed distance to `surface` along `curve` from `t`.
fn refine(curve: &BrepCurve, surface: &BrepSurface, mut t: f64, scale: f64) -> Option<f64> {
    let radius = curve_radius(curve);
    for _ in 0..64 {
        let (p, d) = curve_eval(curve, t);
        let (f, n) = distance(surface, p)?;
        let slope = n.dot(d);
        if slope == 0.0 || !slope.is_finite() || !f.is_finite() {
            return None;
        }
        let step = f / slope;
        t -= step;
        if (step * radius).abs() <= 1e-16 * scale {
            break;
        }
    }
    t.is_finite().then_some(t)
}

/// The crossing of `curve` with `surface` nearest `start` along the curve,
/// among those where the curve passes the surface in the direction of the
/// sign `way` (among all when `None`); `Ok(None)` when there is none within
/// the model's extent.
pub(super) fn continuation(
    curve: &BrepCurve,
    surface: &BrepSurface,
    start: Vec3,
    way: Option<f64>,
    scale: f64,
) -> Result<Option<Vec3>, ResurfaceError> {
    if let BrepCurve::Intersection(curve) = curve {
        return super::general::continuation(curve, surface, start, way, scale);
    }
    let from = project(curve, start);
    let newton = refine(curve, surface, from, scale);
    if let (BrepCurve::Line(_), BrepSurface::Plane(_)) = (curve, surface) {
        // One crossing at most.
        return Ok(newton.map(|t| curve_eval(curve, t).0));
    }
    let what = "crossings near a moved vertex";
    let (Some(c), Some(s)) = (Curve::of(curve), Surface::of(surface)) else {
        return Err(ambiguous(what, start));
    };
    let closed = c.is_closed();
    // Half-length of the window searched, in the curve's parameter.
    let widest = if closed { PI } else { 4.0 * scale };
    let mut reach = newton.map_or(0.0, |t| 1.5 * (t - from).abs());
    reach = reach.max(if closed { 0.1 } else { 0.01 * scale });
    loop {
        let whole = closed && reach >= PI;
        let half = reach.min(widest);
        let window = |stretch: f64| {
            let h = half * stretch;
            curve_surface_roots(&c, &s, from - h, from + h)
        };
        // A crossing on the window's very end cannot be certified there.
        let found = window(1.0).or_else(|| if whole { None } else { window(0.93) });
        let Some(found) = found else {
            return Err(ambiguous(what, start));
        };
        let away = |t: f64| {
            let gap = t - from;
            if closed {
                (gap - TAU * (gap / TAU).round()).abs()
            } else {
                gap.abs()
            }
        };
        let mut near = Vec::new();
        for t in found {
            let (p, d) = curve_eval(curve, t);
            let Some((_, n)) = distance(surface, p) else {
                return Err(ambiguous(what, p));
            };
            if way.is_none_or(|w| w * n.dot(d) > 0.0) {
                near.push((away(t), t));
            }
        }
        near.sort_by(|a, b| a.0.total_cmp(&b.0));
        if let Some(&(gap, t)) = near.first() {
            let radius = curve_radius(curve);
            // Beyond the window every crossing is farther than its end.
            let next = near.get(1).map_or(0.93 * half, |n| n.0);
            let clear =
                (whole && near.len() == 1) || decide((next - gap) * radius, scale) == Side::Pos;
            if clear {
                let t = refine(curve, surface, t, scale).filter(|r| (r - t).abs() < 1e-6);
                return t
                    .map(|t| Some(curve_eval(curve, t).0))
                    .ok_or_else(|| ambiguous(what, start));
            }
            if near.len() > 1 {
                return Err(ambiguous("nearest continuation of a moved vertex", start));
            }
        }
        if reach >= widest {
            return Ok(None);
        }
        reach *= 3.0;
    }
}

#[cfg(test)]
mod tests {
    use kgeom::curve::{Circle, Line};
    use kgeom::surface::{Cylinder, Sphere, Torus};

    use super::*;

    /// Along `x`, at height `y`, over carriers centred on the origin: the
    /// torus is crossed at ∓3 and ±1, the round ones at ∓2.
    #[test]
    fn the_nearest_crossing_of_the_same_way_continues_a_vertex() {
        for frame in crate::resurface::tests::frames() {
            let line = |y: f64| {
                BrepCurve::Line(Line::new(frame.point_at(0.0, y, 0.0), frame.x()).unwrap())
            };
            let torus = BrepSurface::Torus(Torus::new(frame, 2.0, 1.0).unwrap());
            let cylinder = BrepSurface::Cylinder(Cylinder::new(frame, 2.0).unwrap());
            let sphere = BrepSurface::Sphere(Sphere::new(frame, 2.0).unwrap());
            let (l, out, back) = (line(0.0), Some(1.0), Some(-1.0));
            // Where from, which way, and the crossing; `None` when two of
            // one way are equally near.
            let table = [
                (&torus, 1.2, back, Some(1.0)),
                // The crossing at 1 is nearer, but passed the other way.
                (&torus, 1.2, out, Some(3.0)),
                (&torus, -1.2, out, Some(-1.0)),
                (&torus, -1.2, back, Some(-3.0)),
                (&torus, 2.2, None, Some(3.0)),
                (&torus, 1.0, out, None),
                (&torus, 2.0, None, None),
                (&cylinder, -1.9, out, Some(2.0)),
                (&cylinder, 1.9, back, Some(-2.0)),
                (&cylinder, 0.0, None, None),
                (&sphere, -1.9, back, Some(-2.0)),
                (&sphere, 0.1, out, Some(2.0)),
            ];
            for (surface, from, way, expected) in table {
                let start = frame.point_at(from, 0.0, 0.0);
                let got = continuation(&l, surface, start, way, 5.0);
                match expected {
                    Some(x) => {
                        let miss = got.unwrap().unwrap().dist(frame.point_at(x, 0.0, 0.0));
                        assert!(miss < 1e-12, "{from} {way:?}: {miss}");
                    }
                    None => assert!(
                        matches!(got, Err(ResurfaceError::AmbiguousGeometry { .. })),
                        "{from} {way:?}: {got:?}"
                    ),
                }
            }
            // Clear of the carrier: no crossing. Touching it: undecided.
            let start = frame.point_at(0.0, 2.5, 0.0);
            let got = continuation(&line(2.5), &sphere, start, None, 5.0);
            assert_eq!(got, Ok(None));
            let start = frame.point_at(0.0, 2.0, 0.0);
            assert!(continuation(&line(2.0), &sphere, start, None, 5.0).is_err());
            // Around a circle that crosses the cylinder twice, once a way.
            let at = frame.with_origin(frame.point_at(2.0, 0.0, 0.0));
            let ring = BrepCurve::Circle(Circle::new(at, 1.0).unwrap());
            let up = frame.point_at(1.75, 0.9375_f64.sqrt(), 0.0);
            let down = frame.point_at(1.75, -0.9375_f64.sqrt(), 0.0);
            for (way, to) in [(back, up), (out, down)] {
                for start in [up, down] {
                    let got = continuation(&ring, &cylinder, start, way, 5.0);
                    assert!(got.unwrap().unwrap().dist(to) < 1e-12);
                }
            }
        }
    }
}
