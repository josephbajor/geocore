//! Exact relations of straight-segment rings in one plane chart.
//!
//! The pair loops ask only for segments whose boxes meet. Closed segments
//! with disjoint boxes have no common point, and the predicates below are
//! exact, so they would answer "no contact" for every pair left out.

use super::LoopSimplicity;
use crate::candidates::{BoxIndex, planar_box};
use kcore::predicates::{Orientation, orient2d, polygon_orientation2d_iter};
use kcore::tolerance::LINEAR_RESOLUTION;
use kgeom::aabb::Aabb3;
use kgeom::vec::Point2;

#[derive(Debug, Clone, Copy)]
pub(super) struct Segment2 {
    pub(super) start: Point2,
    pub(super) end: Point2,
}

impl Segment2 {
    fn bounds(self) -> Aabb3 {
        planar_box(
            Point2::new(self.start.x.min(self.end.x), self.start.y.min(self.end.y)),
            Point2::new(self.start.x.max(self.end.x), self.start.y.max(self.end.y)),
        )
    }
}

pub(super) fn strict_ring_orientation(segments: &[Segment2]) -> Option<Orientation> {
    if !strict_segment_ring(segments) {
        return None;
    }
    match polygon_orientation2d_iter(
        segments
            .iter()
            .map(|segment| [segment.start.x, segment.start.y]),
    ) {
        Orientation::Zero => None,
        orientation => Some(orientation),
    }
}

fn strict_segment_ring(segments: &[Segment2]) -> bool {
    if segments.len() < 3 {
        return false;
    }
    for (index, segment) in segments.iter().enumerate() {
        let next = segments[(index + 1) % segments.len()];
        if !finite_point(segment.start)
            || !finite_point(segment.end)
            || segment.start == segment.end
            || !points_bit_equal(segment.end, next.start)
        {
            return false;
        }
    }
    !ring_meets_itself(segments, 0.0)
}

/// Whether two adjacent segments overlap by more than `tolerance`, or two
/// others have a common point.
fn ring_meets_itself(segments: &[Segment2], tolerance: f64) -> bool {
    let count = segments.len();
    let closing = (count > 2).then_some((0, count - 1));
    if (1..count)
        .map(|index| (index - 1, index))
        .chain(closing)
        .any(|(left, right)| adjacent_overlap(segments[left], segments[right], tolerance))
    {
        return true;
    }
    let bounds = segments
        .iter()
        .map(|segment| segment.bounds())
        .collect::<Vec<_>>();
    let index = BoxIndex::new(&bounds);
    (0..count).any(|left| {
        index.meeting(bounds[left]).into_iter().any(|right| {
            let adjacent = right == left + 1 || left == 0 && right + 1 == count;
            right > left && !adjacent && segments_intersect(segments[left], segments[right])
        })
    })
}

fn points_bit_equal(first: Point2, second: Point2) -> bool {
    first.x.to_bits() == second.x.to_bits() && first.y.to_bits() == second.y.to_bits()
}

/// The one ring that strictly contains all the others, none of which meets
/// or contains another.
pub(super) fn containment_outer_index(rings: &[Vec<Segment2>]) -> Option<usize> {
    let segments = rings
        .iter()
        .enumerate()
        .flat_map(|(ring, segments)| segments.iter().map(move |&segment| (ring, segment)))
        .collect::<Vec<_>>();
    let bounds = segments
        .iter()
        .map(|(_, segment)| segment.bounds())
        .collect::<Vec<_>>();
    let index = BoxIndex::new(&bounds);
    for (left, &(ring, segment)) in segments.iter().enumerate() {
        if index.meeting(bounds[left]).into_iter().any(|right| {
            let (other, candidate) = segments[right];
            other > ring && segments_intersect(segment, candidate)
        }) {
            return None;
        }
    }

    let right_end = bounds.iter().fold(f64::NEG_INFINITY, |x, b| x.max(b.max.x));
    let mut containers = vec![Vec::new(); rings.len()];
    for inner in 0..rings.len() {
        let witness = rings[inner][0].start;
        // Segments off the ray from the witness towards positive x do not
        // contribute to any winding number; see `winding_step`.
        let ray = planar_box(witness, Point2::new(right_end.max(witness.x), witness.y));
        let mut current = None;
        for hit in index.meeting(ray) {
            let (ring, segment) = segments[hit];
            if ring == inner {
                continue;
            }
            let (outer, location) = current.get_or_insert((ring, Some(0_i32)));
            if *outer != ring {
                if location.is_some_and(|winding| winding != 0) {
                    containers[inner].push(*outer);
                }
                (*outer, *location) = (ring, Some(0));
            }
            *location = location
                .zip(winding_step(witness, segment))
                .map(|(winding, step)| winding + step);
        }
        if let Some((outer, Some(winding))) = current
            && winding != 0
        {
            containers[inner].push(outer);
        }
    }
    let outers: Vec<_> = containers
        .iter()
        .enumerate()
        .filter_map(|(index, containers)| containers.is_empty().then_some(index))
        .collect();
    let [outer] = outers.as_slice() else {
        return None;
    };
    if containers
        .iter()
        .enumerate()
        .all(|(index, containers)| index == *outer || containers.as_slice() == [*outer])
    {
        Some(*outer)
    } else {
        None
    }
}

/// Contribution of one directed segment to the winding number about `point`,
/// or `None` when the point lies on it.
///
/// It is zero for a segment whose y range misses the point, and for one that
/// ends before the point in x: an upward segment then has the point on its
/// right and a downward one on its left.
fn winding_step(point: Point2, segment: Segment2) -> Option<i32> {
    let side = orient(segment.start, segment.end, point);
    if side == Orientation::Zero && point_on_segment(point, segment) {
        return None;
    }
    Some(if segment.start.y <= point.y {
        i32::from(segment.end.y > point.y && side == Orientation::Positive)
    } else {
        -i32::from(segment.end.y <= point.y && side == Orientation::Negative)
    })
}

pub(super) fn certify_segment_ring(segments: &[Segment2]) -> LoopSimplicity {
    let scale = segments
        .iter()
        .flat_map(|segment| [segment.start, segment.end])
        .flat_map(|point| [point.x.abs(), point.y.abs()])
        .fold(0.0, f64::max);
    let join_tolerance = LINEAR_RESOLUTION.max(4096.0 * f64::EPSILON * (1.0 + scale));
    for (index, segment) in segments.iter().enumerate() {
        if !finite_point(segment.start)
            || !finite_point(segment.end)
            || segment.start.dist(segment.end) <= join_tolerance
        {
            return LoopSimplicity::Indeterminate;
        }
        let next = segments[(index + 1) % segments.len()];
        if segment.end.dist(next.start) > join_tolerance {
            return LoopSimplicity::Indeterminate;
        }
    }

    if ring_meets_itself(segments, join_tolerance) {
        LoopSimplicity::SelfIntersecting
    } else {
        LoopSimplicity::Certified
    }
}

fn finite_point(point: Point2) -> bool {
    point.x.is_finite() && point.y.is_finite()
}

fn adjacent_overlap(left: Segment2, right: Segment2, tolerance: f64) -> bool {
    if orient(left.start, left.end, right.start) != Orientation::Zero
        || orient(left.start, left.end, right.end) != Orientation::Zero
    {
        return false;
    }
    let (left_lo, left_hi, right_lo, right_hi) =
        if (left.end.x - left.start.x).abs() >= (left.end.y - left.start.y).abs() {
            ordered_intervals(left.start.x, left.end.x, right.start.x, right.end.x)
        } else {
            ordered_intervals(left.start.y, left.end.y, right.start.y, right.end.y)
        };
    left_hi.min(right_hi) - left_lo.max(right_lo) > tolerance
}

fn ordered_intervals(a: f64, b: f64, c: f64, d: f64) -> (f64, f64, f64, f64) {
    (a.min(b), a.max(b), c.min(d), c.max(d))
}

fn segments_intersect(left: Segment2, right: Segment2) -> bool {
    let o1 = orient(left.start, left.end, right.start);
    let o2 = orient(left.start, left.end, right.end);
    let o3 = orient(right.start, right.end, left.start);
    let o4 = orient(right.start, right.end, left.end);
    if o1.as_i8() * o2.as_i8() < 0 && o3.as_i8() * o4.as_i8() < 0 {
        return true;
    }
    (o1 == Orientation::Zero && point_on_segment(right.start, left))
        || (o2 == Orientation::Zero && point_on_segment(right.end, left))
        || (o3 == Orientation::Zero && point_on_segment(left.start, right))
        || (o4 == Orientation::Zero && point_on_segment(left.end, right))
}

fn orient(a: Point2, b: Point2, c: Point2) -> Orientation {
    orient2d([a.x, a.y], [b.x, b.y], [c.x, c.y])
}

fn point_on_segment(point: Point2, segment: Segment2) -> bool {
    point.x >= segment.start.x.min(segment.end.x)
        && point.x <= segment.start.x.max(segment.end.x)
        && point.y >= segment.start.y.min(segment.end.y)
        && point.y <= segment.start.y.max(segment.end.y)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ring(points: &[(f64, f64)]) -> Vec<Segment2> {
        (0..points.len())
            .map(|index| {
                let (start, end) = (points[index], points[(index + 1) % points.len()]);
                Segment2 {
                    start: Point2::new(start.0, start.1),
                    end: Point2::new(end.0, end.1),
                }
            })
            .collect()
    }

    fn all_pairs_meet(segments: &[Segment2]) -> bool {
        let count = segments.len();
        (0..count).any(|left| {
            (left + 1..count).any(|right| {
                if right == left + 1 || left == 0 && right + 1 == count {
                    adjacent_overlap(segments[left], segments[right], 0.0)
                } else {
                    segments_intersect(segments[left], segments[right])
                }
            })
        })
    }

    fn contains(point: Point2, ring: &[Segment2]) -> bool {
        ring.iter()
            .map(|&segment| winding_step(point, segment))
            .sum::<Option<i32>>()
            .is_some_and(|winding| winding != 0)
    }

    fn outer_over_all_pairs(rings: &[Vec<Segment2>]) -> Option<usize> {
        let meet = |a: usize, b: usize| {
            let hits = |&left: &Segment2| rings[b].iter().any(|&r| segments_intersect(left, r));
            rings[a].iter().any(hits)
        };
        if (0..rings.len()).any(|a| (a + 1..rings.len()).any(|b| meet(a, b))) {
            return None;
        }
        let containers = |inner: usize| {
            (0..rings.len())
                .filter(|&outer| outer != inner && contains(rings[inner][0].start, &rings[outer]))
                .collect::<Vec<_>>()
        };
        let containers = (0..rings.len()).map(containers).collect::<Vec<_>>();
        let mut free = (0..rings.len()).filter(|&ring| containers[ring].is_empty());
        let (Some(outer), None) = (free.next(), free.next()) else {
            return None;
        };
        (0..rings.len())
            .all(|ring| ring == outer || containers[ring] == [outer])
            .then_some(outer)
    }

    /// Integer coordinates make touching, collinear and shared corners
    /// common, which is where a box test and an exact predicate could differ.
    #[test]
    fn indexed_relations_equal_those_over_all_pairs() {
        let mut state = 0x2545_f491_4f6c_dd1d_u64;
        let mut random = move |range: u64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            ((state >> 20) % range) as f64
        };
        let (mut simple, mut nested, mut refused) = (0, 0, 0);
        for round in 0..400 {
            // A staircase whose steps sometimes fold back over each other.
            let mut points = vec![(0.0, -10.0)];
            let mut x = 0.0;
            for step in 0..12 + round % 9 {
                let y = random(3) + if step % 2 == 0 { 0.0 } else { 3.0 };
                points.push((x, y));
                x += if random(60) == 0.0 { -2.0 } else { 1.0 };
                points.push((x, y));
            }
            points.push((x, -10.0));
            let stair = ring(&points);
            assert_eq!(ring_meets_itself(&stair, 0.0), all_pairs_meet(&stair));
            simple += usize::from(!all_pairs_meet(&stair));

            // Squares on a grid inside a frame, some displaced onto others.
            let mut rings = (0..9_u32)
                .map(|cell| {
                    let slip = if random(20) == 0.0 { random(4) } else { 0.0 };
                    let x = f64::from(cell % 3) * 4.0 + slip;
                    let y = f64::from(cell / 3) * 4.0;
                    ring(&[(x, y), (x + 2.0, y), (x + 2.0, y + 2.0), (x, y + 2.0)])
                })
                .collect::<Vec<_>>();
            let far = 11.0 + random(3);
            let frame = ring(&[(-1.0, -1.0), (far, -1.0), (far, far), (-1.0, far)]);
            rings.insert(round % 10, frame);
            let expected = outer_over_all_pairs(&rings);
            assert_eq!(containment_outer_index(&rings), expected);
            nested += usize::from(expected == Some(round % 10));
            refused += usize::from(expected.is_none());
        }
        assert!(simple > 50 && simple < 390, "{simple}");
        assert!(nested > 50 && refused > 50, "{nested} {refused}");
    }
}
