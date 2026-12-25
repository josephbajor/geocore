//! Whether a spline visits every point once.

use std::sync::Arc as Shared;

use kgeom::aabb::Aabb3;
use kgeom::bvh::AabbBvh;
use kgeom::vec::Vec3;

use super::SplineCurve;
use super::arc::{Arc, Span};
use super::ring::{dot, point};
use crate::ssi::num::Iv;

/// Pairs of parts looked at before giving up, for each piece of the curve
/// and at least.
const PAIRS: (usize, usize) = (64, 200_000);

/// Whether a range of a spline visits every point once, certified: any two
/// parts have disjoint boxes, or adjoin with tangents in one half-space. A
/// range of a whole period may meet itself at its ends only. `false` also
/// when the proof exceeds its budget.
///
/// Only pieces whose boxes meet are compared, so the cost grows with the
/// number of pieces and not with its square.
pub(crate) fn visits_once(curve: &Shared<SplineCurve>, (lo, hi): (f64, f64)) -> bool {
    let ring = curve.period().is_some_and(|p| hi - lo >= p * (1.0 - 1e-12));
    let arc = Arc::Spline(curve.clone());
    let spans = arc.spans((lo, hi));
    let part = |span: Span| -> Part {
        let [place, slope] = arc.over(&span, Iv::new(span.lo, span.hi));
        Part { span, place, slope }
    };
    let parts: Vec<Part> = spans.into_iter().map(part).collect();
    let boxes: Vec<Aabb3> = parts.iter().map(|p| boxed(&p.place)).collect();
    let near = AabbBvh::build(&boxes).and_then(|tree| tree.overlapping_pairs(&tree, 0.0));
    let Ok(near) = near else {
        return false;
    };
    let mut stack: Vec<(Part, Part)> = near
        .into_iter()
        .filter(|(i, j)| i <= j)
        .map(|(i, j)| (parts[i], parts[j]))
        .collect();
    let budget = PAIRS.1.max(PAIRS.0 * parts.len());
    let mut count = stack.len();
    while let Some((a, b)) = stack.pop() {
        count += 2;
        if count > budget {
            return false;
        }
        let halves = |p: &Part| {
            let m = 0.5 * (p.span.lo + p.span.hi);
            (p.span.lo < m && m < p.span.hi).then(|| {
                [(p.span.lo, m), (m, p.span.hi)].map(|(lo, hi)| part(Span { lo, hi, ..p.span }))
            })
        };
        if a.span == b.span {
            if one_way(&[a.slope]) {
                continue;
            }
            let Some([x, y]) = halves(&a) else {
                return false;
            };
            stack.extend([(x, x), (y, y), (x, y)]);
            continue;
        }
        if (0..3).any(|k| a.place[k].meet(b.place[k]).is_none()) {
            continue;
        }
        let adjoin = a.span.hi == b.span.lo || (ring && a.span.lo == lo && b.span.hi == hi);
        if adjoin && one_way(&[a.slope, b.slope]) {
            continue;
        }
        let long = a.span.hi - a.span.lo >= b.span.hi - b.span.lo;
        let Some([x, y]) = halves(if long { &a } else { &b }) else {
            return false;
        };
        stack.extend(if long {
            [(x, b), (y, b)]
        } else {
            [(a, x), (a, y)]
        });
    }
    true
}

/// A part of one polynomial piece with the boxes of its points and slopes.
#[derive(Clone, Copy)]
struct Part {
    span: Span,
    place: [Iv; 3],
    slope: [Iv; 3],
}

fn boxed(b: &[Iv; 3]) -> Aabb3 {
    Aabb3 {
        min: Vec3::new(b[0].lo(), b[1].lo(), b[2].lo()),
        max: Vec3::new(b[0].hi(), b[1].hi(), b[2].hi()),
    }
}

/// All tangents of the parts within a half-space: no chord closes.
fn one_way(slopes: &[[Iv; 3]]) -> bool {
    let sum = slopes.iter().fold(Vec3::default(), |s, d| {
        s + Vec3::new(d[0].mid(), d[1].mid(), d[2].mid())
    });
    let w = point(sum);
    slopes.iter().all(|d| dot(d, &w).lo() > 0.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use kcore::math::sincos;
    use kgeom::nurbs::NurbsCurve;
    use kgeom::vec::Point3;

    /// Cubic with control points on `r = 1 + lift·k` about the axis, `turns`
    /// around: a spiral, or a circle run through more than once.
    fn wound(count: usize, turns: f64, lift: f64) -> Shared<SplineCurve> {
        let points: Vec<Point3> = (0..count)
            .map(|k| {
                let share = k as f64 / (count - 1) as f64;
                let (s, c) = sincos(core::f64::consts::TAU * turns * share);
                let r = 1.0 + lift * share;
                Point3::new(r * c, r * s, 0.0)
            })
            .collect();
        let inner = count - 4;
        let mut knots = vec![0.0; 4];
        knots.extend((1..=inner).map(|k| k as f64));
        knots.extend([(inner + 1) as f64; 4]);
        Shared::new(SplineCurve::new(NurbsCurve::new(3, knots, points, None).unwrap()).unwrap())
    }

    /// Spirals never meet themselves; a flat curve that turns more than once
    /// about a point at an even distance does. Every other prefix and the
    /// all-pairs form of the test agree.
    #[test]
    fn spirals_are_simple_and_repeated_turns_are_not() {
        for count in [12, 60, 300] {
            assert!(visits_once(
                &wound(count, 0.9, 0.0),
                (0.0, (count - 3) as f64)
            ));
            // Eleven control points a turn or more: the runs of the spiral
            // stay a third of its pitch apart.
            let turns = (count as f64 / 24.0).min(8.0);
            assert!(visits_once(
                &wound(count, turns, 3.0),
                (0.0, (count - 3) as f64)
            ));
        }
        for count in [60, 300] {
            let twice = wound(count, 1.7, 0.0);
            assert!(!visits_once(&twice, (0.0, (count - 3) as f64)));
            assert!(visits_once(&twice, (0.0, 0.5 * (count - 3) as f64)));
        }
        for count in [12, 48] {
            for (turns, lift) in [(0.9, 0.0), (1.7, 0.0), (2.5, 3.0), (2.5, -1.4)] {
                let curve = wound(count, turns, lift);
                let end = (count - 3) as f64;
                for range in [(0.0, end), (0.1 * end, 0.8 * end), (0.3 * end, 0.4 * end)] {
                    assert_eq!(visits_once(&curve, range), curve.is_simple(range));
                }
            }
        }
    }
}
