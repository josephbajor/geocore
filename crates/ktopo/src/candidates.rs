//! Broad phase of the all-pairs checks.
//!
//! A pass that applies one predicate to every pair of items asks this index
//! only for the pairs that the predicate could answer with a contact. Each
//! caller states why the predicate's answer for every pair left out is known
//! from the boxes alone, so leaving it out cannot change a verdict.

use kgeom::aabb::Aabb3;
use kgeom::bvh::AabbBvh;
use kgeom::vec::{Point2, Point3};
use std::collections::HashSet;
use std::hash::Hash;

/// Below this many boxes every index is a candidate of every query.
const SMALL: usize = 16;

/// Coordinates beyond this magnitude disable the index, so that no caller's
/// argument has to consider overflow.
const MAX_COORDINATE: f64 = 1.0e100;

/// Closed boxes, asked for those meeting a query box.
#[derive(Debug)]
pub(crate) struct BoxIndex {
    count: usize,
    tree: Option<AabbBvh>,
}

impl BoxIndex {
    /// Index `boxes` by position. Boxes that cannot be indexed safely make
    /// every query return every position.
    pub(crate) fn new(boxes: &[Aabb3]) -> Self {
        let indexable = boxes.len() >= SMALL && boxes.iter().all(|&bounds| in_range(bounds));
        Self {
            count: boxes.len(),
            tree: indexable.then(|| AabbBvh::build(boxes).ok()).flatten(),
        }
    }

    /// Ascending positions including every box that meets `query`.
    pub(crate) fn meeting(&self, query: Aabb3) -> Vec<usize> {
        self.tree
            .as_ref()
            .filter(|_| in_range(query))
            .and_then(|tree| tree.query_aabb(query, 0.0).ok())
            .unwrap_or_else(|| (0..self.count).collect())
    }
}

fn in_range(bounds: Aabb3) -> bool {
    [
        bounds.min.x,
        bounds.min.y,
        bounds.min.z,
        bounds.max.x,
        bounds.max.y,
        bounds.max.z,
    ]
    .iter()
    .all(|value| value.abs() <= MAX_COORDINATE)
}

/// Distinct items in the order of their first insertion.
#[derive(Debug, Clone)]
pub(crate) struct OrderedSet<T> {
    order: Vec<T>,
    seen: HashSet<T>,
}

impl<T: Copy + Eq + Hash> OrderedSet<T> {
    pub(crate) fn new() -> Self {
        Self {
            order: Vec::new(),
            seen: HashSet::new(),
        }
    }

    /// Add an item; `false` when it was there already.
    pub(crate) fn insert(&mut self, item: T) -> bool {
        let new = self.seen.insert(item);
        if new {
            self.order.push(item);
        }
        new
    }

    pub(crate) fn as_slice(&self) -> &[T] {
        &self.order
    }

    pub(crate) fn into_vec(self) -> Vec<T> {
        self.order
    }
}

/// Box in the plane `z = 0` with the given exact corners.
pub(crate) fn planar_box(min: Point2, max: Point2) -> Aabb3 {
    Aabb3 {
        min: Point3::new(min.x, min.y, 0.0),
        max: Point3::new(max.x, max.y, 0.0),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn meeting_boxes_are_complete_and_unindexable_input_returns_everything() {
        let row = |count: usize, far: f64| {
            let mut boxes = (0..count)
                .map(|index| {
                    let x = index as f64;
                    planar_box(Point2::new(x, 0.0), Point2::new(x + 1.0, 1.0))
                })
                .collect::<Vec<_>>();
            boxes[count - 1].max.x = far;
            boxes
        };
        let query = planar_box(Point2::new(5.0, 1.0), Point2::new(5.5, 2.0));
        // Touching boxes meet; the last one reaches over nothing else.
        assert_eq!(BoxIndex::new(&row(40, 40.0)).meeting(query), [4, 5]);
        let all = (0..40).collect::<Vec<_>>();
        for far in [1.0e101, f64::INFINITY, f64::NAN] {
            assert_eq!(BoxIndex::new(&row(40, far)).meeting(query), all);
        }
        let mut unbounded = query;
        unbounded.max.x = f64::INFINITY;
        assert_eq!(BoxIndex::new(&row(40, 40.0)).meeting(unbounded), all);
        assert_eq!(BoxIndex::new(&row(3, 3.0)).meeting(query), [0, 1, 2]);
        assert_eq!(BoxIndex::new(&[]).meeting(query), [0; 0]);
    }
}
