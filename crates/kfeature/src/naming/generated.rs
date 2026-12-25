//! Names of the faces of a body generated from a profile, from the
//! generator's own account of what it made each face from
//! (`BodyCreated::lineage`).
//!
//! The caps are [`FaceRole::CapStart`] and [`FaceRole::CapEnd`]. A side face
//! has the role of the profile segment that made it; one joined from
//! several segments or pieces has the least of them. What the role leaves
//! open is a name step: [`NameStep::Piece`] for the piece of a path, or for
//! the half of a two-sided extrusion behind the profile plane when the
//! draft folds there; [`NameStep::Wall`] for the side of a thin wall and
//! [`NameStep::Corner`] for its round corners. Faces that still share a name
//! are told apart as [`PieceNames`] says.

use std::collections::{BTreeSet, HashMap};

use kernel::{
    BodyCreated, FaceId, GeneratedFaceSource as Source, GeneratedLineage, OutlineFeature, Part,
};

use super::classify::ClassifyError;
use super::propagate::{discriminate, same_support};
use super::{FaceName, FaceNames, FaceRole, NameStep, PieceNames};
use crate::feature::FeatureId;
use crate::geom::{GeomError, face_support, tolerance};

/// Role of every segment of a profile: by loop, the outer one first, then by
/// segment.
pub(crate) type SegmentRoles = Vec<Vec<FaceRole>>;

/// Roles of a polygon profile with these numbers of points.
pub(crate) fn polygon_roles(outer: usize, holes: impl Iterator<Item = usize>) -> SegmentRoles {
    let index = |i: usize| u32::try_from(i).unwrap_or(u32::MAX);
    let outer = (0..outer).map(|i| FaceRole::Side(index(i))).collect();
    let holes = holes.enumerate().map(|(hole, count)| {
        let side = |edge| FaceRole::HoleSide {
            hole: index(hole),
            edge: index(edge),
        };
        (0..count).map(side).collect()
    });
    std::iter::once(outer).chain(holes).collect()
}

/// Roles of a sketch profile: the sketch entity of every segment.
pub(crate) fn sketch_roles(profile: &ksketch::Profile) -> SegmentRoles {
    std::iter::once(&profile.outer)
        .chain(&profile.holes)
        .map(|boundary| {
            (boundary.segments.iter())
                .map(|segment| FaceRole::SketchSide(crate::sketch::segment_source(segment)))
                .collect()
        })
        .collect()
}

/// What the generator's caps and pieces mean to the feature.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Motion {
    /// One motion away from the profile plane.
    Forward,
    /// One motion toward the profile plane: the generator starts at the far
    /// cap.
    Backward,
    /// Along the pieces of a path.
    Path,
}

/// Name the faces of `created`, made by `feature` (pattern instance
/// `instance`) from a profile with `roles`.
pub(crate) fn name_generated(
    part: &Part<'_>,
    rule: PieceNames,
    created: &BodyCreated,
    roles: &SegmentRoles,
    motion: Motion,
    (feature, instance): (FeatureId, u32),
) -> Result<FaceNames, ClassifyError> {
    let lineage = created.lineage().ok_or(ClassifyError::NoLineage)?;
    // Lookup only.
    let sources: HashMap<&FaceId, &[Source]> = (lineage.faces().iter())
        .map(|(face, sources)| (face, sources.as_slice()))
        .collect();
    let revisited = match motion {
        Motion::Path if rule == PieceNames::ByPosition => revisited(part, lineage, roles)?,
        _ => HashMap::new(),
    };
    let faces = part
        .body(created.body())
        .and_then(|body| Ok(body.faces()?.collect::<Vec<_>>()))
        .map_err(GeomError::from)?;
    // Both halves of a folded extrusion are there.
    let folded = lineage
        .faces()
        .iter()
        .flat_map(|(_, sources)| sources)
        .any(|source| matches!(piece_of(source), Some(1..)));
    let mut base = Vec::with_capacity(faces.len());
    for (index, face) in faces.into_iter().enumerate() {
        let unmatched = ClassifyError::Unmatched { face: index };
        let source = sources.get(&face).and_then(|sources| sources.iter().min());
        let (role, mut path) = source
            .and_then(|source| named(source, roles, motion))
            .ok_or(unmatched)?;
        let piece = source.and_then(piece_of).unwrap_or(0);
        if motion == Motion::Path {
            if let Some(piece) = source.and_then(piece_of) {
                let first = revisited.get(&face).copied().unwrap_or(piece);
                path.push(NameStep::Piece(u32::try_from(first).unwrap_or(u32::MAX)));
            }
        } else if folded && piece == 0 && source.and_then(piece_of).is_some() {
            path.push(NameStep::Piece(1));
        }
        let name = FaceName {
            feature,
            instance,
            role,
            path,
        };
        base.push((face, Some(name), None));
    }
    Ok(discriminate(part, rule, base, BTreeSet::new(), None)?.0)
}

fn piece_of(source: &Source) -> Option<usize> {
    match source {
        Source::Side { piece, .. } | Source::Wall { piece, .. } => Some(*piece),
        _ => None,
    }
}

/// Role of a source, and the steps that tell a wall's faces apart.
fn named(
    source: &Source,
    roles: &SegmentRoles,
    motion: Motion,
) -> Option<(FaceRole, Vec<NameStep>)> {
    let role = |loop_index: usize, segment: usize| roles.get(loop_index)?.get(segment).copied();
    Some(match *source {
        Source::StartCap if motion == Motion::Backward => (FaceRole::CapEnd, Vec::new()),
        Source::EndCap if motion == Motion::Backward => (FaceRole::CapStart, Vec::new()),
        Source::StartCap => (FaceRole::CapStart, Vec::new()),
        Source::EndCap => (FaceRole::CapEnd, Vec::new()),
        Source::Side {
            loop_index,
            segment,
            ..
        } => (role(loop_index, segment)?, Vec::new()),
        Source::Wall { inner, origin, .. } => {
            let wall = NameStep::Wall { inner };
            match origin {
                OutlineFeature::Segment {
                    loop_index,
                    segment,
                } => (role(loop_index, segment)?, vec![wall]),
                OutlineFeature::Vertex { loop_index, vertex } => {
                    (role(loop_index, vertex)?, vec![wall, NameStep::Corner])
                }
                _ => return None,
            }
        }
        _ => return None,
    })
}

/// First pieces of faces whose path comes back to the surface they lie on.
///
/// A whole circle has no corners to say which of two legs on one line made
/// a tube, and before the generator reported it both were named by the
/// first leg and told apart by [`NameStep::Split`]. Documents that name
/// pieces by position use those names, so they stay there.
fn revisited(
    part: &Part<'_>,
    lineage: &GeneratedLineage,
    roles: &SegmentRoles,
) -> Result<HashMap<FaceId, usize>, GeomError> {
    let mut out = HashMap::new();
    for (loop_index, boundary) in roles.iter().enumerate() {
        if boundary.len() != 1 {
            continue;
        }
        let mut tubes = Vec::new();
        for (face, sources) in lineage.faces() {
            if let Some(Source::Side {
                loop_index: made_by,
                piece,
                ..
            }) = sources.iter().min()
                && *made_by == loop_index
            {
                tubes.push((face, face_support(part, face)?, *piece));
            }
        }
        for (face, support, piece) in &tubes {
            let tol = tolerance(support.scale());
            let first = (tubes.iter())
                .filter(|(_, other, _)| same_support(*support, *other, tol))
                .map(|(_, _, piece)| *piece)
                .min();
            out.insert((*face).clone(), first.unwrap_or(*piece));
        }
    }
    Ok(out)
}
