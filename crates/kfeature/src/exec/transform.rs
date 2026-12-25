//! Mirror, uniform scale, and whole-body patterns through the facade's
//! body transforms. Every one creates new bodies with exact `DerivedFrom`
//! face lineage and leaves its source live.

use kernel::{
    BodyId, CircularPatternRequest, LinearPatternRequest, MirrorBodyRequest, Point3,
    ScaleBodyRequest, TransformCreated, TransformOutcome, Vec3,
};

use super::{BuiltBody, Context, combine};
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
    let part = ctx.session.part(ctx.part.clone()).map_err(kernel("part"))?;
    created
        .bodies()
        .iter()
        .map(|body| {
            let named = propagate(&part, body, created.journal(), &[&source.names], step)?;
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

/// An evaluated pattern layout.
#[derive(Clone, Copy)]
enum Layout {
    Linear {
        direction: Vec3,
        spacing: f64,
    },
    Circular {
        origin: Point3,
        axis: Vec3,
        step: f64,
    },
}

/// Evaluate a layout: its instance count and step.
fn layout_of(ctx: &Context<'_>, layout: &PatternLayout) -> Result<(u32, Layout), FeatureFailure> {
    Ok(match layout {
        PatternLayout::Linear {
            direction,
            spacing,
            count,
        } => {
            let direction = ctx.direction(direction, "pattern direction")?;
            let spacing = ctx.eval(spacing)?;
            (ctx.count(count)?, Layout::Linear { direction, spacing })
        }
        PatternLayout::Circular {
            axis_origin,
            axis_direction,
            angle_step,
            count,
        } => {
            let origin = ctx.vec3(axis_origin)?;
            let origin = Point3::new(origin.x, origin.y, origin.z);
            let axis = ctx.direction(axis_direction, "pattern axis")?;
            let step = ctx.eval(angle_step)?;
            (ctx.count(count)?, Layout::Circular { origin, axis, step })
        }
    })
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
    let (count, layout) = layout_of(ctx, layout)?;
    if count == 1 {
        return Ok(if unite { vec![source] } else { Vec::new() });
    }
    let mut copies = Vec::with_capacity(count as usize - 1);
    for instance in 1..count {
        let times = f64::from(instance);
        let body = source.body.clone();
        let mut edit = ctx
            .session
            .edit_part(ctx.part.clone())
            .map_err(kernel("edit_part"))?;
        let outcome = match layout {
            Layout::Linear { direction, spacing } => edit.pattern_body_linear(
                LinearPatternRequest::new(body, direction, times * spacing, 2),
            ),
            Layout::Circular { origin, axis, step } => edit.pattern_body_circular(
                CircularPatternRequest::new(body, origin, axis, times * step, 2),
            ),
        }
        .map_err(kernel("pattern_body"))?
        .into_result()
        .map_err(kernel("pattern_body"))?;
        let created = created(outcome, "pattern_body")?;
        let step = NameStep::Instance {
            feature: id,
            instance,
        };
        copies.extend(named(ctx, &created, &source, Some(step))?);
    }
    if !unite {
        return Ok(copies);
    }
    let mut current = source;
    for (i, copy) in copies.into_iter().enumerate() {
        let instance = u32::try_from(i + 1).unwrap_or(u32::MAX);
        let consumed: Vec<&BodyId> = std::iter::once(&copy.body)
            .chain((i > 0).then_some(&current.body))
            .collect();
        let result = combine(ctx, BooleanOp::Unite, &current, &copy, instance, &consumed)?;
        let count = result.len();
        let [next] = <[BuiltBody; 1]>::try_from(result)
            .map_err(|_| FeatureFailure::PatternBodyCount { instance, count })?;
        current = next;
    }
    Ok(vec![current])
}
