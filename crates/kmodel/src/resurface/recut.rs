//! Features that leave the faces they were cut from.
//!
//! A substitution keeps every edge between the faces it was between. A hole
//! that moves out through a side wall, or grows into the next one, has to
//! be bounded by faces it never touched: the outlines on one face cross
//! ([`ResurfaceError::BoundaryCrosses`]), or faces that share nothing meet
//! ([`ResurfaceError::NotEmbedded`]). The changed faces are then taken for
//! what they are, the sides of a body that was added to or taken from the
//! solid without them:
//!
//! 1. the solid is healed without the changed faces ([`super::heal`]);
//! 2. the difference between it and the source is the *tool*, bounded by the
//!    changed carriers and, where it ends, by carriers of faces that stay;
//! 3. the substitution is made on the tool, whose ends stay on theirs;
//! 4. the tool is taken from the healed solid, or added to it.
//!
//! This is what the substitution asks for only if the new tool still ends
//! where the faces that stay do. So every face of the result must lie on
//! the carrier of a face of the source, changed or not, and face its way (a
//! boss pushed out over a step would leave its foot hanging in the air), and
//! of every feature among the changed faces a carrier must still bound the
//! result (one moved off the solid altogether is refused). Faces that are no
//! feature of their own (the end of a boss, a hole's floor alone) do not
//! heal, and the first refusal stands.

use kgeom::vec::Vec3;

use super::carrier::decide;
use super::heal::{delete_tracked, regions};
use super::vanish::layer;
use super::{ResurfaceError, face_changes, in_place, model_scale};
use crate::boolean::{BoolOp, boolean};
use crate::brep::{Brep, BrepSurface, FaceIx};
use crate::measure::volume;
use crate::numeric::Side;
use crate::transform::Transform;

/// What the search for the solid without the changed faces may spend (see
/// [`super::heal::WORK`]).
const WORK: usize = 2_000;

/// Whether a face on `a`, facing along its natural normal times `s`, is one
/// on `b` facing along `t`; undecided counts as no.
fn alike((a, s): (&BrepSurface, f64), (b, t): (&BrepSurface, f64), scale: f64) -> bool {
    let layers = layer(a, b, scale, Vec3::default());
    layers
        .ok()
        .flatten()
        .is_some_and(|l| l.agree * s * t > 0.0 && decide(l.distance, scale) == Side::On)
}

/// The substitution made on the feature the changed faces bound; `None`
/// when they bound none or the result is not what was asked for. Refused only
/// where the search for the solid without them reached its limit.
pub(super) fn recut(
    brep: &Brep,
    new: &[Option<BrepSurface>],
    motion: Option<&Transform>,
) -> Result<Option<Brep>, ResurfaceError> {
    let faces: Vec<FaceIx> = (0..new.len())
        .filter(|&f| new[f].is_some())
        .map(FaceIx)
        .collect();
    match delete_tracked(brep, &faces, WORK) {
        Ok((plain, _)) => Ok(on_healed(brep, &plain, new, &faces, motion)),
        Err(limit @ ResurfaceError::SearchExhausted { .. }) => Err(limit),
        Err(_) => Ok(None),
    }
}

/// [`recut`], given the solid `plain` without the changed `faces`.
fn on_healed(
    brep: &Brep,
    plain: &Brep,
    new: &[Option<BrepSurface>],
    faces: &[FaceIx],
    motion: Option<&Transform>,
) -> Option<Brep> {
    let size = |b: &Brep| volume(b).ok();
    let (before, without) = (size(brep)?, size(plain)?);
    let removed = without > before;
    let tool = match removed {
        true => boolean(plain, brep, BoolOp::Subtract).ok()?,
        false => boolean(brep, plain, BoolOp::Subtract).ok()?,
    };
    // Something both added and taken away is no single feature.
    if ((without - before).abs() - size(&tool)?).abs() > 1e-9 * before.max(without) {
        return None;
    }
    let changes = face_changes(brep, new, motion);
    let scale = model_scale(brep).max(model_scale(plain));
    let turned = if removed { -1.0 } else { 1.0 };
    let moved = face_changes(&tool, &vec![None; tool.faces.len()], None);
    let moved: Vec<Option<BrepSurface>> = moved
        .iter()
        .map(|side| {
            let of = |f: &&FaceIx| {
                let change = &changes[f.0];
                alike(
                    (&side.old, side.sign * turned),
                    (&change.old, change.sign),
                    scale,
                )
            };
            faces.iter().find(of).map(|f| changes[f.0].new)
        })
        .collect();
    let (tool, _) = in_place(&tool, &moved, &[], motion).ok()?;
    let op = if removed {
        BoolOp::Subtract
    } else {
        BoolOp::Unite
    };
    let out = boolean(plain, &tool, op).ok()?;
    let made = face_changes(&out, &vec![None; out.faces.len()], None);
    let on = |at: usize, want: usize| {
        let (made, want) = (&made[at], &changes[want]);
        alike((&made.old, made.sign), (&want.new, want.sign), scale)
    };
    let asked = (0..made.len()).all(|f| (0..changes.len()).any(|g| on(f, g)));
    // A side may end up outside altogether, but not a whole feature.
    let kept = regions(brep, faces)
        .iter()
        .all(|feature| feature.iter().any(|g| (0..made.len()).any(|f| on(f, g.0))));
    if !asked || !kept {
        return None;
    }
    crate::embed::certify(&out).ok()?;
    Some(out)
}

/// Whether a refusal says that the changed faces met others than those they
/// shared edges with.
pub(super) fn left_its_faces(refusal: &ResurfaceError) -> bool {
    matches!(
        refusal,
        ResurfaceError::BoundaryCrosses { .. } | ResurfaceError::NotEmbedded { .. }
    )
}
