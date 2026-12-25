//! Mirror, uniform scale, and whole-body patterns through the facade's
//! body transforms. Every one creates new bodies with exact `DerivedFrom`
//! face lineage and leaves its source live.

use kernel::{
    CircularPatternRequest, LinearPatternRequest, MirrorBodyRequest, Point3, ScaleBodyRequest,
    TransformCreated, TransformOutcome,
};

use super::layout::{Instances, Shift, instances};
use super::{BuiltBody, Context, combine, many};
use crate::expr::Expr;
use crate::failure::{FeatureFailure, TransformReason, kernel};
use crate::feature::{BodyRef, BooleanOp, FeatureId, MirrorMode, PatternLayout, Placement};
use crate::naming::NameStep;
use crate::naming::propagate::propagate;

/// The created bodies of a facade transform outcome, or its refusal.
fn created(
    outcome: TransformOutcome,
    operation: &'static str,
) -> Result<TransformCreated, FeatureFailure> {
    match outcome {
        TransformOutcome::Created(created) => Ok(created),
        TransformOutcome::Refused(refusal) => Err(FeatureFailure::TransformRefused {
            reason: TransformReason::of(&refusal),
            refusal,
        }),
        _ => Err(FeatureFailure::UnrecognizedOutcome(operation)),
    }
}

/// Name `bodies` of `created` from `source`, with `step` appended.
fn named(
    ctx: &mut Context<'_>,
    created: &TransformCreated,
    source: &BuiltBody,
    step: Option<NameStep>,
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    let rule = ctx.document.piece_names();
    let part = ctx.session.part(ctx.part.clone()).map_err(kernel("part"))?;
    created
        .bodies()
        .iter()
        .map(|body| {
            let named = propagate(
                &part,
                rule,
                body,
                created.journal(),
                &[&source.names],
                step.clone(),
            )?;
            Ok(BuiltBody {
                body: body.clone(),
                names: named.names,
            })
        })
        .collect()
}

/// Mirror `target` in the plane of `plane`.
pub(super) fn mirror(
    ctx: &mut Context<'_>,
    id: FeatureId,
    target: BodyRef,
    plane: &Placement,
    mode: MirrorMode,
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    let source = ctx.input(target)?.clone();
    let frame = ctx.frame(plane)?;
    let mut edit = ctx
        .session
        .edit_part(ctx.part.clone())
        .map_err(kernel("edit_part"))?;
    let outcome = edit
        .mirror_body(MirrorBodyRequest::new(
            source.body.clone(),
            frame.origin(),
            frame.z(),
        ))
        .map_err(kernel("mirror_body"))?
        .into_result()
        .map_err(kernel("mirror_body"))?;
    let created = created(outcome, "mirror_body")?;
    let step = (mode != MirrorMode::Image).then_some(NameStep::Mirror(id));
    let images = named(ctx, &created, &source, step)?;
    if mode != MirrorMode::Unite {
        return Ok(images);
    }
    let [image] = images.as_slice() else {
        return Err(FeatureFailure::UnrecognizedOutcome("mirror_body"));
    };
    combine(ctx, BooleanOp::Unite, &source, image, 0, &[&image.body])
}

/// Scale `target` by `factor` about `center`.
pub(super) fn scale(
    ctx: &mut Context<'_>,
    target: BodyRef,
    center: &[Expr; 3],
    factor: &Expr,
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    let source = ctx.input(target)?.clone();
    let center = ctx.vec3(center)?;
    let factor = ctx.positive(factor, "scale factor")?;
    let mut edit = ctx
        .session
        .edit_part(ctx.part.clone())
        .map_err(kernel("edit_part"))?;
    let outcome = edit
        .scale_body(ScaleBodyRequest::new(
            source.body.clone(),
            Point3::new(center.x, center.y, center.z),
            factor,
        ))
        .map_err(kernel("scale_body"))?
        .into_result()
        .map_err(kernel("scale_body"))?;
    let created = created(outcome, "scale_body")?;
    named(ctx, &created, &source, None)
}

/// Copies of `target` in `layout`; united into one body with `unite`.
///
/// Every copy is its own two-instance facade pattern at the instance's
/// total step, so a request's fixed work budget bounds one copy and not the
/// instance count.
pub(super) fn body_pattern(
    ctx: &mut Context<'_>,
    id: FeatureId,
    target: BodyRef,
    layout: &PatternLayout,
    unite: bool,
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    let source = ctx.input(target)?.clone();
    let Instances { all, even } = instances(ctx, layout)?;
    let Some(&(last, _)) = all.last() else {
        return Ok(if unite { vec![source] } else { Vec::new() });
    };
    let mut copies = Vec::with_capacity(all.len());
    for (instance, shift) in all {
        let body = source.body.clone();
        let mut edit = ctx
            .session
            .edit_part(ctx.part.clone())
            .map_err(kernel("edit_part"))?;
        let outcome = match shift {
            Shift::Along {
                direction,
                distance,
            } => edit.pattern_body_linear(LinearPatternRequest::new(body, direction, distance, 2)),
            Shift::About {
                origin,
                axis,
                angle,
            } => edit
                .pattern_body_circular(CircularPatternRequest::new(body, origin, axis, angle, 2)),
        }
        .map_err(kernel("pattern_body"))?
        .into_result()
        .map_err(kernel("pattern_body"))?;
        let created = created(outcome, "pattern_body")?;
        let step = NameStep::Instance {
            feature: id,
            instance,
        };
        let copy = named(ctx, &created, &source, Some(step))?;
        copies.extend(copy.into_iter().map(|copy| (instance, copy)));
    }
    if !unite {
        return Ok(copies.into_iter().map(|(_, copy)| copy).collect());
    }
    let steps = (copies.into_iter())
        .flat_map(|(instance, copy)| many::steps(instance, vec![copy]))
        .collect();
    let result = many::apply(
        ctx,
        BooleanOp::Unite,
        source,
        steps,
        even.then_some(many::Chain),
    )?;
    let bodies = result.len();
    if bodies != 1 {
        return Err(FeatureFailure::PatternBodyCount {
            instance: last,
            count: bodies,
        });
    }
    Ok(result)
}
