//! The format version each construct was introduced in.

use super::sketch_free::{is_free_form, sketch_since};
use crate::document::{CombineStrategy, Document};
use crate::feature::{
    ChamferShape, ExtrudeExtent, ExtrudeOptions, FeatureKind, PatternLayout, Profile,
};
use crate::naming::{FaceName, FaceRole, NameStep, PieceNames};
use crate::sketch::{ProfileSelection, SketchProfile};

fn kind_since(kind: &FeatureKind) -> u32 {
    match kind {
        FeatureKind::Extrude { profile, .. }
        | FeatureKind::Revolve { profile, .. }
        | FeatureKind::Sweep { profile, .. }
            if needs_7(profile) =>
        {
            7
        }
        FeatureKind::DeleteFaces { .. } => 8,
        FeatureKind::Drill(_) | FeatureKind::Split { .. } => 7,
        FeatureKind::Pattern { layout, .. } | FeatureKind::BodyPattern { layout, .. }
            if !matches!(
                layout,
                PatternLayout::Linear { .. } | PatternLayout::Circular { .. }
            ) =>
        {
            7
        }
        FeatureKind::Extrude { options, .. }
            if matches!(
                options.extent,
                ExtrudeExtent::ThroughAll { .. } | ExtrudeExtent::UpToFace(_)
            ) =>
        {
            7
        }
        FeatureKind::Extrude { options, .. } if **options != ExtrudeOptions::default() => 6,
        FeatureKind::Chamfer { shape, .. } if *shape != ChamferShape::Equal => 6,
        FeatureKind::Sketch(def) => sketch_since(def),
        FeatureKind::Sphere { .. }
        | FeatureKind::Cone { .. }
        | FeatureKind::Torus { .. }
        | FeatureKind::Revolve { .. }
        | FeatureKind::Chamfer { .. }
        | FeatureKind::Fillet { .. } => 3,
        FeatureKind::Shell { .. }
        | FeatureKind::OffsetFaces { .. }
        | FeatureKind::Mirror { .. }
        | FeatureKind::Scale { .. }
        | FeatureKind::Sweep { .. }
        | FeatureKind::BodyPattern { .. } => 4,
        FeatureKind::Draft { .. }
        | FeatureKind::MoveFaces { .. }
        | FeatureKind::ReplaceFace { .. } => 5,
        FeatureKind::Extrude {
            profile: Profile::Sketch(_),
            ..
        } => 2,
        _ => 1,
    }
}

/// Whether a profile runs along a path or is chosen by a free-form entity.
fn needs_7(profile: &Profile) -> bool {
    match profile {
        Profile::Path(_) => true,
        Profile::Sketch(SketchProfile {
            selection: ProfileSelection::Containing(entity),
            ..
        }) => is_free_form(*entity),
        _ => false,
    }
}

fn name_since(name: &FaceName) -> u32 {
    let role = match name.role {
        FaceRole::SketchSide(entity) if is_free_form(entity) => 7,
        FaceRole::EntryWall
        | FaceRole::EntryFloor
        | FaceRole::DrillTip
        | FaceRole::PathSide { .. }
        | FaceRole::PathEnd { .. }
        | FaceRole::PathCorner(_) => 7,
        FaceRole::SketchSide(_) => 2,
        FaceRole::ConeSide | FaceRole::SphereFace | FaceRole::TorusFace | FaceRole::Blend(_) => 3,
        _ => 1,
    };
    let steps = name
        .path
        .iter()
        .map(|step| match step {
            NameStep::Split(_) | NameStep::Copy(_) => 1,
            NameStep::Mirror(_)
            | NameStep::Shell(_)
            | NameStep::Piece(_)
            | NameStep::Instance { .. } => 4,
            NameStep::Wall { .. } | NameStep::Corner => 6,
            NameStep::Beside(_) => PIECE_NAMES,
        })
        .max()
        .unwrap_or(1);
    role.max(steps)
}

/// The construct of `kind` newer than `version`, with the version that
/// introduced it, if any.
pub(super) fn newer_construct(kind: &FeatureKind, version: u32) -> Option<(&'static str, u32)> {
    let own = kind_since(kind);
    if own > version {
        return Some((kind.label(), own));
    }
    kind.face_names()
        .into_iter()
        .map(name_since)
        .find(|since| *since > version)
        .map(|since| ("face name", since))
}

/// First version with [`PieceNames::BySource`] and the names it gives.
pub(super) const PIECE_NAMES: u32 = 8;

/// First version with the rollback marker and configurations.
pub(super) const DOCUMENT_LISTS: u32 = 5;

/// The version `document` is written in: the one it was read from, or the
/// first that has everything it uses.
pub(super) fn of(document: &Document) -> u32 {
    let kinds = document.features().iter().map(|feature| {
        let names = feature.kind.face_names().into_iter().map(name_since);
        names.fold(kind_since(&feature.kind), u32::max)
    });
    let settings = match document.combine_strategy() {
        CombineStrategy::Certified => 1,
        _ => 2,
    };
    let settings = match document.piece_names() {
        PieceNames::ByPosition => settings,
        PieceNames::BySource => PIECE_NAMES,
    };
    let lists = if document.rollback().is_some() || !document.configurations().is_empty() {
        DOCUMENT_LISTS
    } else {
        1
    };
    kinds.fold(document.format.max(settings).max(lists), u32::max)
}
