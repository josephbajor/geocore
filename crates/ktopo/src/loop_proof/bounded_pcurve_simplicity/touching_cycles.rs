//! Relation of the simple cycles of one plane loop that touches itself at
//! vertices.
//!
//! A closed walk that visits a vertex twice splits there into two closed
//! walks. Once every cycle is simple and two cycles meet only at their common
//! vertex, whether the walk crosses itself at the vertex is a fact about the
//! whole cycles, not about tangents: one cycle lies entirely inside or
//! entirely outside the other, and the walk crosses exactly when they are
//! nested with equal orientation or side by side with opposite orientations.

use super::crossing_parity::{ParityLoop, certify_loop_inside};
use super::{
    BoundedLoopSpan, CertifiedBoundedLoopJoin, CertifiedSharedJoin, PairRelation, endpoint_point,
    shared_endpoint_parameters, span_relation,
};
use kcore::interval::Interval;
use kgeom::vec::Point2;

/// One simple closed cycle of a plane loop.
#[derive(Debug, Clone)]
pub(in crate::loop_proof) struct TouchingCycle<'a, K> {
    /// Its spans; a full circle is given as two halves.
    pub(in crate::loop_proof) spans: Vec<BoundedLoopSpan<'a, K>>,
    /// The same closed curve prepared for point location.
    pub(in crate::loop_proof) curve: ParityLoop<'a>,
    /// Whether the face lies inside the cycle, seen from the cycle alone.
    pub(in crate::loop_proof) encloses_face: bool,
}

/// Whether the cycles meet only at common vertices and together bound one
/// connected region without crossing: `Some(false)` when that is disproved,
/// `None` when it is not decided.
///
/// `tolerance` is the chart distance within which the ends of one vertex are
/// accepted. Besides crossings this disproves touching cycles that leave the
/// face in separate pieces, such as two discs joined at a point.
pub(in crate::loop_proof) fn certify_touching_cycles<K: Copy + Eq>(
    cycles: &[TouchingCycle<'_, K>],
    tolerance: f64,
) -> Option<bool> {
    let mut undecided = false;
    for (index, left) in cycles.iter().enumerate() {
        for right in &cycles[index + 1..] {
            match cycles_meet_only_at_vertices(left, right, tolerance) {
                Some(true) => {}
                Some(false) => return Some(false),
                None => undecided = true,
            }
        }
    }
    if undecided {
        return None;
    }
    // The face lies inside at most one cycle, which holds all the others, and
    // outside every other one, none of which holds another.
    for (index, cycle) in cycles.iter().enumerate() {
        for (other, container) in cycles.iter().enumerate() {
            if index == other {
                continue;
            }
            let inside = certify_loop_inside(&cycle.curve, &container.curve)?;
            if inside != container.encloses_face || inside && cycle.encloses_face {
                return Some(false);
            }
        }
    }
    Some(true)
}

fn cycles_meet_only_at_vertices<K: Copy + Eq>(
    left: &TouchingCycle<'_, K>,
    right: &TouchingCycle<'_, K>,
    tolerance: f64,
) -> Option<bool> {
    let evidence = CertifiedBoundedLoopJoin::new(tolerance)?;
    let mut undecided = false;
    for &first in &left.spans {
        for &second in &right.spans {
            let shared = shared_endpoint_parameters(first, second);
            let mut joins = Vec::with_capacity(shared.len());
            for &(left_parameter, right_parameter) in &shared {
                let ends = (
                    endpoint_point(first.geometry, left_parameter)?,
                    endpoint_point(second.geometry, right_parameter)?,
                );
                if !within(ends.0, ends.1, tolerance) {
                    return None;
                }
                joins.push(CertifiedSharedJoin {
                    left_parameter,
                    right_parameter,
                    evidence,
                });
            }
            let contact = first.contact_tolerance.min(second.contact_tolerance);
            match span_relation(first.geometry, second.geometry, &shared, &joins, contact) {
                Ok(PairRelation::Disjoint) => {}
                Ok(PairRelation::ForbiddenIntersection) => return Some(false),
                Ok(PairRelation::Indeterminate | PairRelation::Coincident) | Err(()) => {
                    undecided = true;
                }
            }
        }
    }
    (!undecided).then_some(true)
}

fn within(first: Point2, second: Point2, tolerance: f64) -> bool {
    let gap = (Interval::point(first.x) - Interval::point(second.x)).square()
        + (Interval::point(first.y) - Interval::point(second.y)).square();
    gap.hi().is_finite() && gap.hi() <= Interval::point(tolerance).square().lo()
}

#[cfg(test)]
mod tests {
    use super::super::BoundedPcurveSpan;
    use super::*;
    use crate::geom::Curve2dGeom;
    use kgeom::curve2d::{Circle2d, Line2d};
    use kgeom::vec::Vec2;

    const TOLERANCE: f64 = 2.0e-8;

    /// A circle through the common vertex at parameter `start`.
    fn circle(center: [f64; 2], radius: f64) -> Curve2dGeom {
        let center = Point2::new(center[0], center[1]);
        Curve2dGeom::Circle(Circle2d::new(center, radius, Vec2::new(1.0, 0.0)).unwrap())
    }

    /// The whole circle from its vertex (key 0) back to it; `id` names the
    /// cut. The caller's face lies on the left of the traversal.
    fn cycle(curve: &Curve2dGeom, start: f64, ccw: bool, id: u8) -> TouchingCycle<'_, u8> {
        let half = if ccw { 1.0 } else { -1.0 } * core::f64::consts::PI;
        let span = |from: f64, to: f64, tail, head| {
            BoundedLoopSpan::new(
                BoundedPcurveSpan::new(curve, from, to, Point2::default()),
                tail,
                head,
            )
            .with_contact_tolerance(0.5 * TOLERANCE)
        };
        let middle = start + half;
        TouchingCycle {
            spans: vec![
                span(start, middle, 0, id),
                span(middle, middle + half, id, 0),
            ],
            curve: ParityLoop::full_circle(curve, Point2::default()).unwrap(),
            encloses_face: ccw,
        }
    }

    /// Every way two circles through one vertex can follow each other. The
    /// walk is legitimate only for a hole inside the outline and for two
    /// holes side by side; figure eights and double windings cross, and the
    /// others leave the face in two pieces.
    #[test]
    fn only_non_crossing_touches_around_a_connected_region_are_certified() {
        let pi = core::f64::consts::PI;
        let outer = circle([0.0, 0.0], 2.0);
        let inside = circle([1.0, 0.0], 1.0);
        let beside = circle([3.0, 0.0], 1.0);
        for (name, second, start, ccw, expected) in [
            (
                "hole touching the outline",
                &inside,
                0.0,
                [true, false],
                true,
            ),
            ("double winding", &inside, 0.0, [true, true], false),
            (
                "reversed double winding",
                &inside,
                0.0,
                [false, false],
                false,
            ),
            ("island in a hole", &inside, 0.0, [false, true], false),
            ("two holes side by side", &beside, pi, [false, false], true),
            (
                "two discs joined at a point",
                &beside,
                pi,
                [true, true],
                false,
            ),
            ("figure eight", &beside, pi, [true, false], false),
            ("reversed figure eight", &beside, pi, [false, true], false),
        ] {
            let pair = [
                cycle(&outer, 0.0, ccw[0], 1),
                cycle(second, start, ccw[1], 2),
            ];
            let swapped = [pair[1].clone(), pair[0].clone()];
            assert_eq!(
                certify_touching_cycles(&pair, TOLERANCE),
                Some(expected),
                "{name}"
            );
            assert_eq!(
                certify_touching_cycles(&swapped, TOLERANCE),
                Some(expected),
                "{name}"
            );
        }
    }

    /// The circle meets the line `x = 2` at the vertex and again `depth`
    /// deep: a proven crossing above the resolution, undecided below it.
    #[test]
    fn a_second_crossing_is_proven_only_when_it_is_deeper_than_the_resolution() {
        let half_chord = |depth: f64| (depth * (2.0 - depth)).sqrt();
        for (depth, expected) in [
            (1.0e-3, Some(false)),
            (1.0e-7, Some(false)),
            (1.0e-10, None),
            (1.0e-13, None),
        ] {
            // The arc bulges past the line by `depth` between the two
            // crossings at heights +-h; the vertex is the lower one.
            let h = half_chord(depth);
            let arc = circle([1.0 + depth, 0.0], 1.0);
            let low = -kcore::math::atan2(h, 1.0 - depth);
            let hole = cycle(&arc, low, false, 1);
            let vertex = arc.as_curve().eval(low);
            let corners = [
                vertex,
                Point2::new(vertex.x, 3.0),
                Point2::new(-3.0, 3.0),
                Point2::new(-3.0, -3.0),
                Point2::new(vertex.x, -3.0),
            ];
            let sides = (0..5)
                .map(|index| {
                    let (from, to) = (corners[index], corners[(index + 1) % 5]);
                    let line = Line2d::new(from, to - from).unwrap();
                    (Curve2dGeom::Line(line), (to - from).norm())
                })
                .collect::<Vec<_>>();
            let geometry = sides
                .iter()
                .map(|(curve, length)| {
                    BoundedPcurveSpan::new(curve, 0.0, *length, Point2::default())
                })
                .collect::<Vec<_>>();
            let keys = [0, 10, 11, 12, 13];
            let outline = TouchingCycle {
                spans: geometry
                    .iter()
                    .enumerate()
                    .map(|(index, &span)| {
                        BoundedLoopSpan::new(span, keys[index], keys[(index + 1) % 5])
                            .with_contact_tolerance(0.5 * TOLERANCE)
                    })
                    .collect(),
                curve: ParityLoop::bounded(&geometry).unwrap(),
                encloses_face: true,
            };
            assert_eq!(
                certify_touching_cycles(&[outline, hole], TOLERANCE),
                expected,
                "depth {depth}"
            );
        }
    }
}
