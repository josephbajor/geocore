//! Draft, face move, replacement and deletion: faces resolved by persistent name
//! on the regenerated target, one facade call, names through exact lineage.
//!
//! The facade keeps the topology, but for deleted faces, and commits a new body; the target is
//! consumed and swept after regeneration. A refusal changes nothing.

use kernel::{
    AnalyticSurface, DeleteFacesRequest, DraftFacesRequest, FaceId, Frame, LocalOpOutcome,
    LocalOpRefusal, MoveFacesRequest, OperationOutcome, PartEdit, ReplaceFaceRequest, Transform,
};

use super::shell::resolve_listed;
use super::{BuiltBody, Context};
use crate::expr::Expr;
use crate::failure::{FeatureFailure, InputError, LocalOpReason, kernel};
use crate::feature::{BodyRef, FaceSurface, Placement, RigidMotion};
use crate::naming::propagate::propagate;
use crate::naming::{FaceName, NameError};

/// Run one facade call on `target` and name the bodies it created.
fn apply(
    ctx: &mut Context<'_>,
    target: &BuiltBody,
    operation: &'static str,
    call: impl FnOnce(&mut PartEdit<'_>) -> kernel::Result<OperationOutcome<LocalOpOutcome>>,
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    let rule = ctx.document.piece_names();
    let mut edit = ctx
        .session
        .edit_part(ctx.part.clone())
        .map_err(kernel("edit_part"))?;
    let outcome = call(&mut edit)
        .map_err(kernel(operation))?
        .into_result()
        .map_err(kernel(operation))?;
    let created = match outcome {
        LocalOpOutcome::Created(created) => created,
        LocalOpOutcome::Refused(refusal) => {
            let (reason, face, at) = LocalOpReason::of(&refusal);
            let face = face.and_then(|face| target.names.name_of(face));
            return Err(FeatureFailure::LocalOpRefused {
                reason,
                face: face.cloned().map(Box::new),
                at,
                refusal,
            });
        }
        _ => return Err(FeatureFailure::UnrecognizedOutcome(operation)),
    };
    let part = edit.as_part();
    let mut out = Vec::with_capacity(created.bodies().len());
    for body in created.bodies() {
        let named = propagate(&part, rule, body, created.journal(), &[&target.names], None)?;
        out.push(BuiltBody {
            body: body.clone(),
            names: named.names,
        });
    }
    super::in_output_order(&part, rule, out)
}

fn resolve(
    ctx: &Context<'_>,
    target: &BuiltBody,
    faces: &[FaceName],
) -> Result<Vec<FaceId>, FeatureFailure> {
    if faces.is_empty() {
        return Err(InputError::NoFaces.into());
    }
    let part = ctx.session.part(ctx.part.clone()).map_err(kernel("part"))?;
    resolve_listed(&part, &target.names, faces)
}

/// Tilt the named walls of `target` by `angle` about the plane `neutral`.
pub(super) fn draft(
    ctx: &mut Context<'_>,
    target: BodyRef,
    faces: &[FaceName],
    neutral: &Placement,
    angle: &Expr,
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    let target = ctx.input(target)?.clone();
    let faces = resolve(ctx, &target, faces)?;
    let neutral = ctx.frame(neutral)?;
    let angle = ctx.eval(angle)?;
    let request = DraftFacesRequest::new(target.body.clone(), faces, neutral.z(), neutral, angle);
    apply(ctx, &target, "draft_faces", |edit| {
        edit.draft_faces(request)
    })
}

/// Move the named faces of `target` by `motion`.
pub(super) fn move_faces(
    ctx: &mut Context<'_>,
    target: BodyRef,
    faces: &[FaceName],
    motion: &RigidMotion,
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    let target = ctx.input(target)?.clone();
    let faces = resolve(ctx, &target, faces)?;
    let degenerate = FeatureFailure::InvalidInput(InputError::DegenerateFrame);
    let motion = (ctx.motion(motion)?.as_frame())
        .and_then(|frame| Transform::placement(&frame).ok())
        .ok_or(degenerate)?;
    let request = MoveFacesRequest::new(target.body.clone(), faces, motion);
    apply(ctx, &target, "move_faces", |edit| edit.move_faces(request))
}

/// Take the named faces off `target` and close it.
pub(super) fn delete_faces(
    ctx: &mut Context<'_>,
    target: BodyRef,
    faces: &[FaceName],
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    let target = ctx.input(target)?.clone();
    let faces = resolve(ctx, &target, faces)?;
    let request = DeleteFacesRequest::new(target.body.clone(), faces);
    apply(ctx, &target, "delete_faces", |edit| {
        edit.delete_faces(request)
    })
}

/// Put the face named `face` of `target` on `surface` at `placement`.
pub(super) fn replace_face(
    ctx: &mut Context<'_>,
    target: BodyRef,
    face: &FaceName,
    placement: &Placement,
    surface: &FaceSurface,
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    let target = ctx.input(target)?.clone();
    let faces = resolve(ctx, &target, core::slice::from_ref(face))?;
    let [id] = faces.as_slice() else {
        return Err(FeatureFailure::FaceUnresolved {
            index: 0,
            face: Box::new(face.clone()),
            error: NameError::Ambiguous {
                name: face.to_string(),
                count: faces.len(),
            },
        });
    };
    let frame = ctx.frame(placement)?;
    let carrier = match surface {
        FaceSurface::Plane => AnalyticSurface::Plane { frame },
        FaceSurface::Cylinder { radius } => AnalyticSurface::Cylinder {
            frame,
            radius: ctx.positive(radius, "surface radius")?,
        },
        FaceSurface::Sphere { radius } => AnalyticSurface::Sphere {
            frame,
            radius: ctx.positive(radius, "surface radius")?,
        },
    };
    let mut put = |carrier| {
        let request = ReplaceFaceRequest::new(target.body.clone(), id.clone(), carrier);
        apply(ctx, &target, "replace_face", |edit| {
            edit.replace_face(request)
        })
    };
    let result = put(carrier);
    // A plane is the same set of points whichever way its normal points, so
    // the side the facade wants is not the author's concern.
    if matches!(surface, FaceSurface::Plane)
        && let Err(FeatureFailure::LocalOpRefused {
            refusal: LocalOpRefusal::FacesOtherWay { .. },
            ..
        }) = &result
        && let Ok(turned) = Frame::new(frame.origin(), frame.z() * -1.0, frame.x())
    {
        return put(AnalyticSurface::Plane { frame: turned });
    }
    result
}
