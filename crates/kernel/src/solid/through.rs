//! The cubic spline through given points.

use kgeom::vec::Vec2;
use kmodel::build::CurveSegment;

use crate::Point2;

/// The cubic with continuous second derivative from `from` through `points`,
/// parametrized by chord length, in control-point form. An end with a
/// tangent has that derivative, an end without one no curvature. Points that
/// repeat give control points that are not finite, which the generator
/// refuses.
pub(super) fn spline(
    from: Point2,
    points: &[Point2],
    [start, end]: [Option<Vec2>; 2],
) -> CurveSegment {
    let all: Vec<Point2> = core::iter::once(from)
        .chain(points.iter().copied())
        .collect();
    let chords: Vec<Vec2> = all.windows(2).map(|w| w[1] - w[0]).collect();
    let h: Vec<f64> = chords.iter().map(|c| c.norm()).collect();
    let last = chords.len();
    if last == 0 {
        return CurveSegment::Control {
            degree: 3,
            knots: Vec::new(),
            points: Vec::new(),
            weights: None,
        };
    }
    let slope = |i: usize| chords[i] * (1.0 / h[i]);
    // Derivatives d at the points: with the second derivative continuous,
    // h_i d_{i-1} + 2 (h_{i-1} + h_i) d_i + h_{i-1} d_{i+1}
    //   = 3 (h_i s_{i-1} + h_{i-1} s_i),
    // and at an end without curvature 2 d_0 + d_1 = 3 s_0. The rows are
    // diagonally dominant: elimination needs no pivoting.
    let mut d: Vec<Vec2> = Vec::with_capacity(last + 1);
    let mut above: Vec<f64> = Vec::with_capacity(last + 1);
    for i in 0..=last {
        let (a, b, c, r) = match (i, start, end) {
            (0, Some(tangent), _) => (0.0, 1.0, 0.0, tangent),
            (0, None, _) => (0.0, 2.0, 1.0, slope(0) * 3.0),
            (i, _, Some(tangent)) if i == last => (0.0, 1.0, 0.0, tangent),
            (i, _, None) if i == last => (1.0, 2.0, 0.0, slope(last - 1) * 3.0),
            _ => (
                h[i],
                2.0 * (h[i - 1] + h[i]),
                h[i - 1],
                (slope(i - 1) * h[i] + slope(i) * h[i - 1]) * 3.0,
            ),
        };
        let (before, u) = match i {
            0 => (Vec2::new(0.0, 0.0), 0.0),
            _ => (d[i - 1], above[i - 1]),
        };
        let pivot = b - a * u;
        d.push((r - before * a) * (1.0 / pivot));
        above.push(c / pivot);
    }
    for i in (0..last).rev() {
        d[i] = d[i] - d[i + 1] * above[i];
    }
    // The inner Bézier points of span i lie h_i/3 along the derivatives from
    // its ends; the control point between knots i, i+1 and i+2 continues the
    // line through them.
    let mut knots = vec![0.0; 4];
    let mut controls = vec![all[0] + d[0] * (h[0] / 3.0)];
    let mut t = 0.0;
    for i in 0..last {
        t += h[i];
        let inner = [
            all[i] + d[i] * (h[i] / 3.0),
            all[i + 1] - d[i + 1] * (h[i] / 3.0),
        ];
        if i + 1 < last {
            knots.push(t);
            controls.push(inner[1] + (inner[1] - inner[0]) * (h[i + 1] / h[i]));
        } else {
            knots.extend([t; 4]);
            controls.extend([inner[1], all[last]]);
        }
    }
    CurveSegment::Control {
        degree: 3,
        knots,
        points: controls,
        weights: None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use kgeom::curve2d::{Curve2d, NurbsCurve2d};

    /// Through the points at the chord lengths, twice continuously
    /// differentiable, with the asked derivatives or no curvature at the
    /// ends: these conditions have one solution.
    #[test]
    fn the_spline_meets_its_defining_conditions() {
        let from = Point2::new(0.5, -1.0);
        let points =
            [(2.0, 0.3), (2.5, 1.9), (0.0, 2.2), (-1.0, 0.0)].map(|(x, y)| Point2::new(x, y));
        let tangent = Vec2::new(0.7, 0.9);
        for ends in [
            [None, None],
            [Some(tangent), None],
            [None, Some(tangent)],
            [Some(tangent), Some(-tangent)],
        ] {
            for count in 1..=points.len() {
                let CurveSegment::Control {
                    degree,
                    knots,
                    points: controls,
                    weights: None,
                } = spline(from, &points[..count], ends)
                else {
                    panic!("polynomial control form expected")
                };
                let all: Vec<Point2> = core::iter::once(from).chain(controls).collect();
                let curve = NurbsCurve2d::new(degree, knots, all, None).unwrap();
                let mut t = 0.0;
                let mut before = from;
                assert_eq!(curve.eval(0.0), from);
                for (index, &point) in points[..count].iter().enumerate() {
                    t += (point - before).norm();
                    before = point;
                    assert!((curve.eval(t) - point).norm() < 1e-14);
                    if index + 1 < count {
                        let jet = |t: f64| curve.eval_derivs(t, 2);
                        let (a, b) = (jet(t - 1e-9), jet(t + 1e-9));
                        for k in 0..3 {
                            assert!((a.d[k] - b.d[k]).norm() < 1e-7, "derivative {k}");
                        }
                    }
                }
                for (at, end) in [(0.0, ends[0]), (t, ends[1])] {
                    let jet = curve.eval_derivs(at, 2);
                    let off = end.map_or(jet.d[2], |end| jet.d[1] - end);
                    assert!(off.norm() < 1e-12, "{off:?}");
                }
            }
        }
    }
}
