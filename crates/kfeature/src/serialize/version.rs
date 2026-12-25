//! The format version each construct was introduced in.

use crate::feature::{FeatureKind, Profile};
use crate::naming::{FaceName, FaceRole, NameStep};

fn kind_since(kind: &FeatureKind) -> u32 {
    match kind {
        FeatureKind::Sketch(def) if !def.sketch.snapshot().extended_constraints.is_empty() => 4,
        FeatureKind::Sketch(_) => 2,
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
        FeatureKind::Extrude {
            profile: Profile::Sketch(_),
            ..
        } => 2,
        _ => 1,
    }
}

fn name_since(name: &FaceName) -> u32 {
    let role = match name.role {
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
