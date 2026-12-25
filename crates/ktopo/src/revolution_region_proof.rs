//! Shell layout of a solid region whose shells are all coaxial shells of
//! revolution.
//!
//! **Theorem.** Let every shell of a solid region satisfy the
//! revolution-shell theorem about one common axis, with meridian curves
//! `Γ₀ … Γₙ`. If the curves' surface pieces are pairwise disjoint, exactly
//! one curve `Γ₀` winds positively, every other curve winds negatively,
//! lies inside `Γ₀` and outside every other `Γⱼ`, then the region is the
//! revolution of the meridian domain bounded by `Γ₀` minus the domains of
//! the cavities: an embedded solid with one outer shell and disjoint,
//! unnested cavities. (Closing axis segments are not surface; two curves
//! may share axis, but a shared axis *point* of surface pieces fails the
//! disjointness test.)
//!
//! **Certification.** Disjointness reuses the subdivision enclosures of the
//! shell proof. Containment evaluates the winding number of one curve about
//! a point `p` of another, at positive distance from it by that
//! disjointness: each piece is subdivided until its enclosure misses `p`
//! by the margin, so the sub-piece lies in an open half plane through `p`
//! and subtends the normalized angle between its endpoints. The sum is
//! accepted only within `0.25` of a whole turn.

use crate::entity::{RegionId, RegionKind};
use crate::region_proof::RegionCertification;
use crate::store::Store;
use kcore::error::Result;
use kcore::math::atan2;

use super::{End, Geom, MAX_DEPTH, MAX_WORK, Meridian, Piece, disjoint, first_axis, meridian};
use crate::shell_proof::ShellOrientation;

/// Most shells one region may have for this proof.
const MAX_SHELLS: usize = 16;

/// Certify a multi-shell solid region of coaxial revolution shells.
///
/// `NotApplicable` when the region is not such a region (or has one shell,
/// which the shell proof covers); `Indeterminate` when it is, but a step
/// of the proof fails. Never reports `Invalid`.
pub(crate) fn certify_revolution_region(
    store: &Store,
    region_id: RegionId,
) -> Result<RegionCertification> {
    let region = store.get(region_id)?;
    if region.kind != RegionKind::Solid
        || region.shells.len() < 2
        || region.shells.len() > MAX_SHELLS
    {
        return Ok(RegionCertification::NotApplicable);
    }
    let first = store.get(region.shells[0])?;
    let Some(axis) = first_axis(store, &first.faces)? else {
        return Ok(RegionCertification::NotApplicable);
    };
    let mut work = 0_usize;
    let mut meridians: Vec<Meridian> = Vec::with_capacity(region.shells.len());
    for &shell_id in &region.shells {
        let Some(meridian) = meridian(store, shell_id, &axis, &mut work)? else {
            return Ok(RegionCertification::NotApplicable);
        };
        meridians.push(meridian);
    }
    let outer: Vec<usize> = (0..meridians.len())
        .filter(|&index| meridians[index].orientation == ShellOrientation::Positive)
        .collect();
    let [outer] = outer.as_slice() else {
        return Ok(RegionCertification::Indeterminate);
    };
    let margin = meridians
        .iter()
        .map(|meridian| meridian.margin)
        .fold(0.0, f64::max);
    for first in 0..meridians.len() {
        for second in first + 1..meridians.len() {
            if !curves_disjoint(
                &meridians[first].curve,
                &meridians[second].curve,
                margin,
                &mut work,
            ) {
                return Ok(RegionCertification::Indeterminate);
            }
        }
    }
    for (index, cavity) in meridians.iter().enumerate() {
        if index == *outer {
            continue;
        }
        let Some(point) = sample(&cavity.curve) else {
            return Ok(RegionCertification::Indeterminate);
        };
        for (other, meridian) in meridians.iter().enumerate() {
            if other == index {
                continue;
            }
            let expected = if other == *outer { 1 } else { 0 };
            if winding(&meridian.curve, point, margin, &mut work) != Some(expected) {
                return Ok(RegionCertification::Indeterminate);
            }
        }
    }
    Ok(RegionCertification::Certified)
}

/// Whether the surface pieces of two curves are separated.
fn curves_disjoint(first: &[Piece], second: &[Piece], margin: f64, work: &mut usize) -> bool {
    let surface = |piece: &&Piece| !(piece.start == End::Axis && piece.end == End::Axis);
    let mut combined: Vec<Piece> = first.iter().filter(surface).copied().collect();
    let split = combined.len();
    combined.extend(second.iter().filter(surface).copied());
    (0..split)
        .all(|i| (split..combined.len()).all(|j| disjoint(&combined, i, j, &[], margin, work)))
}

/// A point of the curve's first surface piece, off the axis.
fn sample(curve: &[Piece]) -> Option<[f64; 2]> {
    let piece = curve
        .iter()
        .find(|piece| !(piece.start == End::Axis && piece.end == End::Axis))?;
    let point = piece.geom.at(0.5);
    (point[0] > 0.0).then_some(point)
}

/// The winding number of `curve` about `point`, which must clear it.
fn winding(curve: &[Piece], point: [f64; 2], margin: f64, work: &mut usize) -> Option<i64> {
    let mut total = 0.0;
    for piece in curve {
        total += subtended(&piece.geom, 0.0, 1.0, point, margin, 0, work)?;
    }
    let turns = total / core::f64::consts::TAU;
    let rounded = turns.round();
    ((turns - rounded).abs() < 0.25).then_some(rounded as i64)
}

fn subtended(
    geom: &Geom,
    u0: f64,
    u1: f64,
    point: [f64; 2],
    margin: f64,
    depth: u32,
    work: &mut usize,
) -> Option<f64> {
    *work += 1;
    if *work > MAX_WORK {
        return None;
    }
    if let Some(enclosure) = geom.enclosure(u0, u1)
        && (point[0] + margin < enclosure[0]
            || enclosure[1] + margin < point[0]
            || point[1] + margin < enclosure[2]
            || enclosure[3] + margin < point[1])
    {
        let (a, b) = (geom.at(u0), geom.at(u1));
        let start = atan2(a[1] - point[1], a[0] - point[0]);
        let end = atan2(b[1] - point[1], b[0] - point[0]);
        let tau = core::f64::consts::TAU;
        let mut delta = end - start;
        delta -= tau * (delta / tau).round();
        return Some(delta);
    }
    if depth >= MAX_DEPTH {
        return None;
    }
    let mid = 0.5 * u0 + 0.5 * u1;
    Some(
        subtended(geom, u0, mid, point, margin, depth + 1, work)?
            + subtended(geom, mid, u1, point, margin, depth + 1, work)?,
    )
}
