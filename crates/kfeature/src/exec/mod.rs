//! The execution seam: every feature kind maps to facade calls here.
//!
//! Adding a feature kind (revolve, fillet, sketch-profile extrude, ...)
//! means one new match arm in [`execute`] plus, for tool-producing kinds,
//! one arm in [`tools::build_tool`]. Nothing else in the crate calls the
//! modeling facade.

mod placement;
mod tools;

use std::collections::BTreeMap;

use kernel::{
    BodyId, BooleanBodiesRequest, BooleanOperation, BooleanOutcome, BooleanResult, CopyBodyRequest,
    PartId, Session,
};

pub use placement::MAX_PATTERN_COUNT;

use crate::document::Document;
use crate::expr::Scope;
use crate::failure::{FeatureFailure, InputError, kernel};
use crate::feature::{BodyRef, BooleanOp, Feature, FeatureId, FeatureKind, PatternLayout};
use crate::geom::Rigid;
use crate::naming::propagate::propagate;
use crate::naming::{FaceNames, NameStep};

/// One live body with its face names.
#[derive(Debug, Clone)]
pub struct BuiltBody {
    /// Facade identity.
    pub body: BodyId,
    /// Names of every face.
    pub names: FaceNames,
}

/// Everything a feature needs while it is built.
pub(crate) struct Context<'a> {
    pub session: &'a mut Session,
    pub part: PartId,
    pub scope: &'a Scope,
    pub document: &'a Document,
    pub bodies: &'a BTreeMap<BodyRef, BuiltBody>,
}

impl Context<'_> {
    /// An available earlier body.
    pub(crate) fn input(&self, reference: BodyRef) -> Result<&BuiltBody, FeatureFailure> {
        self.bodies
            .get(&reference)
            .ok_or(FeatureFailure::DanglingBody(reference))
    }
}

/// Build one (unsuppressed, reference-checked) feature.
pub(crate) fn execute(
    ctx: &mut Context<'_>,
    feature: &Feature,
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    let id = feature.id();
    match &feature.kind {
        FeatureKind::Block { .. } | FeatureKind::Cylinder { .. } => Ok(vec![tools::build_tool(
            ctx,
            &feature.kind,
            id,
            0,
            None,
            None,
        )?]),
        FeatureKind::Extrude { mode, .. } => match (mode.op(), mode.target()) {
            (Some(op), Some(target)) => {
                let target_body = ctx.input(target)?.clone();
                let tool = tools::build_tool(ctx, &feature.kind, id, 0, None, Some(&target_body))?;
                combine(ctx, op, &target_body, &tool, 0)
            }
            _ => Ok(vec![tools::build_tool(
                ctx,
                &feature.kind,
                id,
                0,
                None,
                None,
            )?]),
        },
        FeatureKind::Hole { target, .. } => {
            let target_body = ctx.input(*target)?.clone();
            let tool = tools::build_tool(ctx, &feature.kind, id, 0, None, Some(&target_body))?;
            combine(ctx, BooleanOp::Subtract, &target_body, &tool, 0)
        }
        FeatureKind::Boolean { op, target, tool } => {
            let target = ctx.input(*target)?.clone();
            let tool = ctx.input(*tool)?.clone();
            combine(ctx, *op, &target, &tool, 0)
        }
        FeatureKind::Pattern {
            seed,
            target,
            layout,
        } => pattern(ctx, id, *seed, *target, layout),
        FeatureKind::Transform {
            source,
            motion,
            keep_original,
        } => {
            let source = ctx.input(*source)?.clone();
            let rigid = ctx.motion(motion)?;
            let placement = rigid
                .as_frame()
                .ok_or(FeatureFailure::InvalidInput(InputError::DegenerateFrame))?;
            let mut edit = ctx
                .session
                .edit_part(ctx.part.clone())
                .map_err(kernel("edit_part"))?;
            let created = edit
                .copy_body_rigid(CopyBodyRequest::new(source.body.clone(), placement))
                .map_err(kernel("copy_body_rigid"))?
                .into_result()
                .map_err(kernel("copy_body_rigid"))?;
            let step = keep_original.then_some(NameStep::Copy(id));
            let part = edit.as_part();
            let named = propagate(
                &part,
                &created.body(),
                created.journal(),
                &[&source.names],
                step,
            )?;
            Ok(vec![BuiltBody {
                body: created.body(),
                names: named.names,
            }])
        }
    }
}

/// Facade Boolean of two named bodies, naming every result body.
pub(crate) fn combine(
    ctx: &mut Context<'_>,
    op: BooleanOp,
    target: &BuiltBody,
    tool: &BuiltBody,
    instance: u32,
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    let operation = match op {
        BooleanOp::Unite => BooleanOperation::Unite,
        BooleanOp::Subtract => BooleanOperation::Subtract,
        BooleanOp::Intersect => BooleanOperation::Intersect,
    };
    let mut edit = ctx
        .session
        .edit_part(ctx.part.clone())
        .map_err(kernel("edit_part"))?;
    let outcome = edit
        .boolean_bodies(BooleanBodiesRequest::new(
            operation,
            target.body.clone(),
            tool.body.clone(),
        ))
        .map_err(kernel("boolean_bodies"))?
        .into_result()
        .map_err(kernel("boolean_bodies"))?;
    let created = match outcome {
        BooleanOutcome::Success(BooleanResult::Created(created)) => created,
        BooleanOutcome::Success(BooleanResult::ProvenEmpty) => return Ok(Vec::new()),
        BooleanOutcome::Refused(refusal) => {
            return Err(FeatureFailure::BooleanRefused {
                op,
                instance,
                refusal,
            });
        }
        _ => return Err(FeatureFailure::UnrecognizedOutcome("boolean_bodies")),
    };
    let part = edit.as_part();
    let mut out = Vec::with_capacity(created.bodies().len());
    for body in created.bodies() {
        let named = propagate(
            &part,
            body,
            created.journal(),
            &[&target.names, &tool.names],
            None,
        )?;
        out.push(BuiltBody {
            body: body.clone(),
            names: named.names,
        });
    }
    Ok(out)
}

fn pattern(
    ctx: &mut Context<'_>,
    id: FeatureId,
    seed: FeatureId,
    target: BodyRef,
    layout: &PatternLayout,
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    let document = ctx.document;
    let seed_kind = &document
        .feature(seed)
        .ok_or(FeatureFailure::Reference(
            crate::document::IssueKind::UnknownFeature(seed),
        ))?
        .kind;
    let op = match seed_kind {
        FeatureKind::Hole { .. } => BooleanOp::Subtract,
        FeatureKind::Extrude { mode, .. } => mode
            .op()
            .ok_or(FeatureFailure::InvalidInput(InputError::NotAToolFeature))?,
        _ => return Err(InputError::NotAToolFeature.into()),
    };
    let (count, motion_of): (u32, Box<dyn Fn(u32) -> Rigid>) = match layout {
        PatternLayout::Linear {
            direction,
            spacing,
            count,
        } => {
            let direction = ctx.direction(direction, "pattern direction")?;
            let spacing = ctx.eval(spacing)?;
            let count = ctx.count(count)?;
            (
                count,
                Box::new(move |i| Rigid::translation(direction * (f64::from(i) * spacing))),
            )
        }
        PatternLayout::Circular {
            axis_origin,
            axis_direction,
            angle_step,
            count,
        } => {
            let origin = ctx.vec3(axis_origin)?;
            let axis = ctx.direction(axis_direction, "pattern axis")?;
            let step = ctx.eval(angle_step)?;
            let count = ctx.count(count)?;
            (
                count,
                Box::new(move |i| Rigid::rotation(origin, axis, f64::from(i) * step)),
            )
        }
    };
    let mut current = ctx.input(target)?.clone();
    for instance in 1..count {
        let motion = motion_of(instance);
        let tool = tools::build_tool(ctx, seed_kind, id, instance, Some(motion), Some(&current))?;
        let mut result = combine(ctx, op, &current, &tool, instance)?;
        if result.len() != 1 {
            return Err(FeatureFailure::PatternBodyCount {
                instance,
                count: result.len(),
            });
        }
        if let Some(next) = result.pop() {
            current = next;
        }
    }
    Ok(vec![current])
}
