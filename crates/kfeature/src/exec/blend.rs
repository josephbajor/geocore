//! Chamfer and fillet: edge references resolved on the regenerated target,
//! one facade `blend_edges` call, blend-face naming.
//!
//! The facade commits the blended solid as a new body and leaves the
//! target live; the target is a document-level body consumed by the
//! feature, so regeneration's sweep deletes it like a Boolean operand. A
//! refusal leaves the part unchanged.

use kernel::{BlendEdgesRequest, BlendOutcome, EdgeBlendShape, EdgeId};

use super::{BuiltBody, Context};
use crate::failure::{BlendReason, FeatureFailure, kernel};
use crate::feature::{BodyRef, ChamferShape, FeatureId};
use crate::naming::blend::name_blend;
use crate::naming::edges::{EdgeRef, resolve_edge_ref};

/// Which blend, with its evaluated size.
pub(super) enum Shape {
    Chamfer(f64, ChamferShape),
    Fillet(f64),
}

pub(super) fn blend(
    ctx: &mut Context<'_>,
    id: FeatureId,
    target: BodyRef,
    edges: &[EdgeRef],
    shape: Shape,
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    let target = ctx.input(target)?.clone();
    let mut ids: Vec<EdgeId> = Vec::with_capacity(edges.len());
    {
        let part = ctx.session.part(ctx.part.clone()).map_err(kernel("part"))?;
        for (index, reference) in edges.iter().enumerate() {
            let edge = resolve_edge_ref(&part, &target.body, &target.names, reference).map_err(
                |error| FeatureFailure::EdgeUnresolved {
                    index: u32::try_from(index).unwrap_or(u32::MAX),
                    edge: Box::new(reference.clone()),
                    error: Box::new(error),
                },
            )?;
            ids.push(edge);
        }
    }
    let mut request_face = None;
    let shape = match shape {
        Shape::Fillet(radius) => EdgeBlendShape::Fillet { radius },
        Shape::Chamfer(distance, shape) => {
            if let Some(name) = shape.reference() {
                let face = target.names.resolve(name).map_err(|error| {
                    FeatureFailure::ReferenceFaceUnresolved {
                        face: Box::new(name.clone()),
                        error,
                    }
                })?;
                request_face = Some(face);
            }
            match shape {
                ChamferShape::Equal => EdgeBlendShape::Chamfer { distance },
                ChamferShape::Distances { other, .. } => EdgeBlendShape::ChamferDistances {
                    on_reference: distance,
                    on_other: ctx.positive(&other, "other chamfer distance")?,
                },
                ChamferShape::Angle { angle, .. } => EdgeBlendShape::ChamferAngle {
                    distance,
                    angle: ctx.positive(&angle, "chamfer angle")?,
                },
            }
        }
    };
    let mut request = BlendEdgesRequest::new(target.body.clone(), ids.clone(), shape);
    if let Some(face) = request_face {
        request = request.with_reference_face(face);
    }
    let mut edit = ctx
        .session
        .edit_part(ctx.part.clone())
        .map_err(kernel("edit_part"))?;
    let outcome = edit
        .blend_edges(request)
        .map_err(kernel("blend_edges"))?
        .into_result()
        .map_err(kernel("blend_edges"))?;
    let created = match outcome {
        BlendOutcome::Created(created) => created,
        BlendOutcome::Refused(refusal) => {
            let (reason, edge, at) = BlendReason::of(&refusal);
            // A duplicate is named at its later occurrence.
            let index = edge.and_then(|edge| match reason {
                BlendReason::DuplicateEdge => ids.iter().rposition(|id| id == edge),
                _ => ids.iter().position(|id| id == edge),
            });
            return Err(FeatureFailure::BlendRefused {
                index: index.and_then(|i| u32::try_from(i).ok()),
                edge: index.and_then(|i| edges.get(i).cloned().map(Box::new)),
                reason,
                at,
                refusal,
            });
        }
        _ => return Err(FeatureFailure::UnrecognizedOutcome("blend_edges")),
    };
    let part = edit.as_part();
    let names = name_blend(&part, &created, &target.names, id, &ids)?;
    Ok(vec![BuiltBody {
        body: created.body(),
        names,
    }])
}
