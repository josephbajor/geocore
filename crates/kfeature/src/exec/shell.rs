//! Shell and face offset (press-pull): faces resolved by persistent name on
//! the regenerated target, one facade call, names through exact lineage.
//!
//! Like blends, the facade commits the result as a new body and leaves the
//! target live; the target is consumed and swept after regeneration. A
//! refusal leaves the part unchanged.

use kernel::{FaceId, OffsetFacesRequest, ShellBodyRequest, ShellOutcome, ShellRefusal};

use super::{BuiltBody, Context};
use crate::expr::Expr;
use crate::failure::{FeatureFailure, InputError, ShellReason, kernel};
use crate::feature::{BodyRef, FeatureId, ShellSide};
use crate::naming::propagate::propagate;
use crate::naming::shell::name_shell;
use crate::naming::{FaceName, FaceNames};

/// Every face (split pieces included) carrying each listed name.
pub(super) fn resolve_all(
    names: &FaceNames,
    listed: &[&FaceName],
) -> Result<Vec<Vec<FaceId>>, FeatureFailure> {
    listed
        .iter()
        .enumerate()
        .map(|(index, name)| {
            let pieces = names.resolve_pieces(name);
            if pieces.is_empty() {
                Err(FeatureFailure::FaceUnresolved {
                    index: u32::try_from(index).unwrap_or(u32::MAX),
                    face: Box::new((*name).clone()),
                    error: crate::naming::NameError::Dangling(name.to_string()),
                })
            } else {
                Ok(pieces)
            }
        })
        .collect()
}

fn refused(names: &FaceNames, refusal: ShellRefusal) -> FeatureFailure {
    let (reason, face, at) = ShellReason::of(&refusal);
    let face = face
        .and_then(|face| names.name_of(face))
        .cloned()
        .map(Box::new);
    FeatureFailure::ShellRefused {
        reason,
        face,
        at,
        refusal,
    }
}

/// Hollow `target`, removing the faces named `open`.
pub(super) fn shell(
    ctx: &mut Context<'_>,
    id: FeatureId,
    target: BodyRef,
    open: &[FaceName],
    thickness: &Expr,
    side: ShellSide,
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    let target = ctx.input(target)?.clone();
    let thickness = ctx.positive(thickness, "shell thickness")?;
    let listed: Vec<&FaceName> = open.iter().collect();
    let faces: Vec<FaceId> = resolve_all(&target.names, &listed)?
        .into_iter()
        .flatten()
        .collect();
    let side = match side {
        ShellSide::Inward => kernel::ShellSide::Inward,
        ShellSide::Outward => kernel::ShellSide::Outward,
    };
    let mut edit = ctx
        .session
        .edit_part(ctx.part.clone())
        .map_err(kernel("edit_part"))?;
    let outcome = edit
        .shell_body(ShellBodyRequest::new(target.body.clone(), faces, thickness).with_side(side))
        .map_err(kernel("shell_body"))?
        .into_result()
        .map_err(kernel("shell_body"))?;
    let created = match outcome {
        ShellOutcome::Created(created) => created,
        ShellOutcome::Refused(refusal) => return Err(refused(&target.names, refusal)),
        _ => return Err(FeatureFailure::UnrecognizedOutcome("shell_body")),
    };
    let part = edit.as_part();
    let mut out = Vec::with_capacity(created.bodies().len());
    for body in created.bodies() {
        let names = name_shell(&part, body, created.journal(), &target.names, id)?;
        out.push((
            super::body_key(&part, body)?,
            BuiltBody {
                body: body.clone(),
                names,
            },
        ));
    }
    out.sort_by(|a, b| crate::geom::lexicographic(&a.0, &b.0));
    Ok(out.into_iter().map(|(_, body)| body).collect())
}

/// Move the named faces of `target` by their signed outward distances.
pub(super) fn offset(
    ctx: &mut Context<'_>,
    target: BodyRef,
    faces: &[(FaceName, Expr)],
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    if faces.is_empty() {
        return Err(InputError::NoFaces.into());
    }
    let target = ctx.input(target)?.clone();
    let distances = faces
        .iter()
        .map(|(_, distance)| ctx.eval(distance))
        .collect::<Result<Vec<f64>, _>>()?;
    let listed: Vec<&FaceName> = faces.iter().map(|(name, _)| name).collect();
    let offsets: Vec<(FaceId, f64)> = resolve_all(&target.names, &listed)?
        .into_iter()
        .zip(distances)
        .flat_map(|(pieces, distance)| pieces.into_iter().map(move |face| (face, distance)))
        .collect();
    let mut edit = ctx
        .session
        .edit_part(ctx.part.clone())
        .map_err(kernel("edit_part"))?;
    let outcome = edit
        .offset_faces(OffsetFacesRequest::new(target.body.clone(), offsets))
        .map_err(kernel("offset_faces"))?
        .into_result()
        .map_err(kernel("offset_faces"))?;
    let created = match outcome {
        ShellOutcome::Created(created) => created,
        ShellOutcome::Refused(refusal) => return Err(refused(&target.names, refusal)),
        _ => return Err(FeatureFailure::UnrecognizedOutcome("offset_faces")),
    };
    let part = edit.as_part();
    let mut out = Vec::with_capacity(created.bodies().len());
    for body in created.bodies() {
        let named = propagate(&part, body, created.journal(), &[&target.names], None)?;
        out.push(BuiltBody {
            body: body.clone(),
            names: named.names,
        });
    }
    Ok(out)
}
