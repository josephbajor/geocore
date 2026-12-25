//! General certified layout proof for multi-loop plane faces.
//!
//! One algorithm covers every face whose loops are cyclic sequences of
//! bounded `Line2d`/`Circle2d` pcurve spans or single full `Circle2d` loops,
//! with any non-convex outer and any number of holes:
//!
//! 1. every loop is independently certified simple and oriented;
//! 2. every pair of loops is certified disjoint (span/span exact or interval
//!    relations plus join-connector hulls), or a contact is proven;
//! 3. given disjointness, one certified crossing-parity location per ordered
//!    loop pair classifies the whole loop as inside or outside the other;
//! 4. exactly one loop must be uncontained, every other loop must be contained
//!    by that loop alone, and orientations must match the face sense.
//!
//! A proven contact, nesting, missing/duplicate outer, or misorientation is a
//! violation; anything unresolved is an explicit indeterminate verdict.

use super::bounded_pcurve_simplicity::crossing_parity::{
    FULL_CIRCLE_COVER, MAX_WITNESS_CANDIDATES, ParityLoop, RAY_DIRECTIONS, certify_loop_inside,
    certify_loops_disjoint,
};
use super::{
    LoopSimplicity, certify_loop_orientation, certify_loop_simplicity, exact_period,
    is_one_vertex_full_period_circle_edge, prepare_bounded_analytic_loop,
};
use crate::entity::{FaceId, LoopId};
use crate::geom::{Curve2dGeom, SurfaceGeom};
use crate::incidence_authority::{WholeFinIncidence, certify_whole_fin_incidence};
use crate::store::Store;
use kcore::error::Result;
use kcore::predicates::Orientation;
use kcore::tolerance::LINEAR_RESOLUTION;
use kgeom::vec::Point2;

/// Certified face-loop layout violation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum LoopLayoutViolation {
    /// Two distinct loops of one face cross or touch.
    BoundaryContact,
    /// Pairwise-disjoint loops do not have exactly one uncontained loop.
    NoUniqueOuter,
    /// A hole lies inside another hole.
    NestedHole,
    /// Containment is certified, but this loop's orientation contradicts its
    /// outer/hole role under the face sense.
    WrongOrientation(LoopId),
}

/// Verdict of the general plane-face layout proof.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum PlaneLayoutVerdict {
    /// Loops are pairwise disjoint, `outer` strictly contains every other
    /// loop, and no hole contains another. `misoriented` names the first
    /// loop, in face order, whose certified orientation contradicts its role
    /// under the face sense.
    Embedded {
        outer: LoopId,
        misoriented: Option<LoopId>,
    },
    /// A layout violation was proven by certified predicates.
    Violated(LoopLayoutViolation),
    /// Some loop representation, pair relation, or location was not decided.
    Indeterminate,
}

/// Deterministic structural work bound for one general plane-layout proof.
///
/// Every fin contributes at most [`FULL_CIRCLE_COVER`] covering spans and one
/// join hull. The bound charges every covering-span pair and join/piece test,
/// plus, for every ordered loop pair, each witness candidate's clearance test
/// and each of its rays over the complete target.
pub(crate) fn general_plane_layout_work(loop_count: usize, fin_count: usize) -> Option<u64> {
    let loops = u64::try_from(loop_count).ok()?;
    let fins = u64::try_from(fin_count).ok()?;
    let pieces = fins.checked_mul(FULL_CIRCLE_COVER as u64)?;
    let items = pieces.checked_add(fins)?;
    let pair_work = items.checked_mul(items)?;
    let per_candidate = (RAY_DIRECTIONS as u64 + 1).checked_mul(items)?;
    let per_ordered_pair = (MAX_WITNESS_CANDIDATES as u64).checked_mul(per_candidate)?;
    let ordered_pairs = loops.checked_mul(loops.saturating_sub(1))?;
    pair_work.checked_add(ordered_pairs.checked_mul(per_ordered_pair)?)
}

/// Charge the general proof's structural bound to the face-loop stage.
pub(super) fn charge_general_plane_layout_work(
    store: &Store,
    face_id: crate::entity::FaceId,
    scope: &mut kcore::operation::OperationScope<'_, '_>,
) -> Result<()> {
    let face = store.get(face_id)?;
    let mut fin_count = 0_usize;
    for &loop_id in &face.loops {
        fin_count = fin_count
            .checked_add(store.get(loop_id)?.fins.len())
            .ok_or(kcore::error::Error::InvalidGeometry {
                reason: "general plane-layout fin count overflow",
            })?;
    }
    let work = general_plane_layout_work(face.loops.len(), fin_count).ok_or(
        kcore::error::Error::InvalidGeometry {
            reason: "general plane-layout work overflow",
        },
    )?;
    scope
        .ledger_mut()
        .charge(
            super::analytic_face_layout::FACE_LOOP_CONTAINMENT_WORK,
            work,
        )
        .map_err(kcore::error::Error::from)
}

/// Prove the complete loop layout of one multi-loop plane face.
pub(crate) fn certify_general_plane_layout(
    store: &Store,
    face_id: FaceId,
) -> Result<PlaneLayoutVerdict> {
    let face = store.get(face_id)?;
    if !matches!(store.get(face.surface)?, SurfaceGeom::Plane(_)) || face.loops.len() < 2 {
        return Ok(PlaneLayoutVerdict::Indeterminate);
    }
    let mut loops = Vec::with_capacity(face.loops.len());
    for &loop_id in &face.loops {
        let Some(prepared) = prepare_plane_loop(store, face_id, loop_id)? else {
            return Ok(PlaneLayoutVerdict::Indeterminate);
        };
        loops.push(prepared);
    }

    let mut undecided = false;
    for left in 0..loops.len() {
        for right in left + 1..loops.len() {
            match certify_loops_disjoint(&loops[left].0, &loops[right].0) {
                Some(true) => {}
                Some(false) => {
                    return Ok(PlaneLayoutVerdict::Violated(
                        LoopLayoutViolation::BoundaryContact,
                    ));
                }
                None => undecided = true,
            }
        }
    }
    if undecided {
        return Ok(PlaneLayoutVerdict::Indeterminate);
    }

    let mut containers = vec![Vec::new(); loops.len()];
    for inner in 0..loops.len() {
        for outer in 0..loops.len() {
            if inner == outer {
                continue;
            }
            match certify_loop_inside(&loops[inner].0, &loops[outer].0) {
                Some(true) => containers[inner].push(outer),
                Some(false) => {}
                None => return Ok(PlaneLayoutVerdict::Indeterminate),
            }
        }
    }
    let uncontained = containers
        .iter()
        .enumerate()
        .filter_map(|(index, containers)| containers.is_empty().then_some(index))
        .collect::<Vec<_>>();
    let [outer] = uncontained.as_slice() else {
        return Ok(PlaneLayoutVerdict::Violated(
            LoopLayoutViolation::NoUniqueOuter,
        ));
    };
    if !containers
        .iter()
        .enumerate()
        .all(|(index, containers)| index == *outer || containers.as_slice() == [*outer])
    {
        return Ok(PlaneLayoutVerdict::Violated(
            LoopLayoutViolation::NestedHole,
        ));
    }
    let misoriented = face
        .loops
        .iter()
        .zip(&loops)
        .enumerate()
        .find(|(index, (_, (_, orientation)))| {
            let expect_positive = (*index == *outer) == face.sense.is_forward();
            (*orientation == Orientation::Positive) != expect_positive
        })
        .map(|(_, (&loop_id, _))| loop_id);
    Ok(PlaneLayoutVerdict::Embedded {
        outer: face.loops[*outer],
        misoriented,
    })
}

/// Prepare one loop as exact pcurve geometry after independent simplicity and
/// orientation certification.
fn prepare_plane_loop<'a>(
    store: &'a Store,
    face_id: FaceId,
    loop_id: LoopId,
) -> Result<Option<(ParityLoop<'a>, Orientation)>> {
    if certify_loop_simplicity(store, loop_id)? != LoopSimplicity::Certified {
        return Ok(None);
    }
    let Some(orientation) = certify_loop_orientation(store, face_id, loop_id)? else {
        return Ok(None);
    };
    let loop_ = store.get(loop_id)?;
    if loop_.fins.len() >= 2 {
        let Some(spans) = prepare_bounded_analytic_loop(store, face_id, loop_id)? else {
            return Ok(None);
        };
        let spans = spans.iter().map(|span| span.geometry()).collect::<Vec<_>>();
        return Ok(ParityLoop::bounded(&spans).map(|prepared| (prepared, orientation)));
    }
    let [fin_id] = loop_.fins.as_slice() else {
        return Ok(None);
    };
    let fin = store.get(*fin_id)?;
    let edge = store.get(fin.edge)?;
    let Some(use_) = fin.pcurve else {
        return Ok(None);
    };
    let curve = store.get(use_.curve())?;
    if !matches!(curve, Curve2dGeom::Circle(_)) {
        return Ok(None);
    }
    let ring = use_.closure_winding() == Some([0, 0])
        && exact_period(use_.range().lo, use_.range().hi, core::f64::consts::TAU);
    let one_vertex =
        use_.closure_winding().is_none() && is_one_vertex_full_period_circle_edge(store, edge)?;
    if fin.parent != loop_id
        || edge.tolerance.is_some()
        || use_.seam().is_some()
        || !(ring || one_vertex)
        || certify_whole_fin_incidence(store, face_id, loop_id, *fin_id, LINEAR_RESOLUTION)
            != WholeFinIncidence::Certified
    {
        return Ok(None);
    }
    let offset = use_.chart().apply(Point2::default(), [None, None])?;
    Ok(ParityLoop::full_circle(curve, offset).map(|prepared| (prepared, orientation)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn work_bound_is_monotone_and_overflow_safe() {
        assert_eq!(general_plane_layout_work(0, 0), Some(0));
        let small = general_plane_layout_work(2, 8).unwrap();
        let items = 8 * 5;
        assert_eq!(small, items * items + 2 * 8 * 5 * items);
        assert!(general_plane_layout_work(3, 8).unwrap() > small);
        assert_eq!(general_plane_layout_work(usize::MAX, usize::MAX), None);
    }
}
