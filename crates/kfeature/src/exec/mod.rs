//! The execution seam: every feature kind maps to facade calls here.
//!
//! Adding a feature kind means one new match arm in
//! [`execute`] plus, for tool-producing kinds, one arm in
//! [`tools::build_tools`]. Nothing else in the crate calls the modeling
//! facade.
//!
//! Body lifecycle: tool bodies built inside a feature (hole cylinders,
//! extrusion tools, pattern intermediates) are deleted as soon as the
//! combine that consumed them commits. Document-level bodies consumed by a
//! feature may still be read by later placements, so regeneration deletes
//! them, and anything a failed feature left behind, once history is done
//! ([`sweep_part`]).

mod blend;
mod clear;
mod local;
pub(crate) mod many;
mod placement;
mod region;
mod revolve;
mod shell;
mod sweep;
mod tools;
mod transform;

use std::collections::BTreeMap;

use kernel::{
    BodyId, BooleanBodiesRequest, BooleanOperation, BooleanOutcome, BooleanRefusal, BooleanResult,
    CopyBodyRequest, DeleteBodiesRequest, MeasureBodyRequest, Part, PartId, Session,
};

pub use placement::MAX_PATTERN_COUNT;
pub(crate) use placement::View;

use crate::document::{CombineStrategy, Document};
use crate::expr::Scope;
use crate::failure::{FeatureFailure, GeneralBooleanReason, InputError, kernel};
use crate::feature::{BodyRef, BooleanOp, Feature, FeatureId, FeatureKind, PatternLayout};
use crate::geom::{GeomError, Rigid, lexicographic};
use crate::naming::propagate::propagate;
use crate::naming::{FaceNames, NameStep};
use crate::sketch::{SolveError, SolvedSketch};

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
    pub sketches: &'a BTreeMap<FeatureId, SolvedSketch>,
    pub strategy: CombineStrategy,
    /// Apply the tools of a feature one Boolean at a time even where
    /// [`many`] would apply them together.
    pub one_by_one: bool,
}

/// What one feature produced.
pub(crate) enum Built {
    /// Output bodies in output order.
    Bodies(Vec<BuiltBody>),
    /// A solved sketch (no body).
    Sketch(Box<SolvedSketch>),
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
pub(crate) fn execute(ctx: &mut Context<'_>, feature: &Feature) -> Result<Built, FeatureFailure> {
    let id = feature.id();
    let bodies = match &feature.kind {
        FeatureKind::Sketch(def) => {
            let frame = ctx.frame(&def.placement)?;
            return match crate::sketch::solve(def, ctx.scope, frame) {
                Ok(solved) => Ok(Built::Sketch(Box::new(solved))),
                Err(SolveError::Expression(expr, error)) => Err(FeatureFailure::Expression {
                    source: expr.source().to_owned(),
                    error,
                }),
                Err(SolveError::Sketch(failure)) => Err(FeatureFailure::Sketch(failure)),
            };
        }
        FeatureKind::Block { .. }
        | FeatureKind::Cylinder { .. }
        | FeatureKind::Sphere { .. }
        | FeatureKind::Cone { .. }
        | FeatureKind::Torus { .. } => {
            vec![tools::build_tool(ctx, &feature.kind, id, 0, None, None)?]
        }
        FeatureKind::Extrude { mode, .. }
        | FeatureKind::Revolve { mode, .. }
        | FeatureKind::Sweep { mode, .. } => match (mode.op(), mode.target()) {
            (Some(op), Some(target)) => {
                let target_body = ctx.input(target)?.clone();
                let tools =
                    tools::build_tools(ctx, &feature.kind, id, 0, None, Some(&target_body))?;
                if op == BooleanOp::Intersect && tools.len() != 1 {
                    return Err(InputError::IntersectNeedsOneProfile { count: tools.len() }.into());
                }
                let steps = many::steps(0, tools).collect();
                many::apply(ctx, op, target_body, steps, None)?
            }
            _ => tools::build_tools(ctx, &feature.kind, id, 0, None, None)?,
        },
        FeatureKind::Hole { target, .. } => {
            let target_body = ctx.input(*target)?.clone();
            let tool = tools::build_tool(ctx, &feature.kind, id, 0, None, Some(&target_body))?;
            combine(
                ctx,
                BooleanOp::Subtract,
                &target_body,
                &tool,
                0,
                &[&tool.body],
            )?
        }
        FeatureKind::Boolean { op, target, tool } => {
            let target = ctx.input(*target)?.clone();
            let tool = ctx.input(*tool)?.clone();
            combine(ctx, *op, &target, &tool, 0, &[])?
        }
        FeatureKind::Pattern {
            seed,
            target,
            layout,
        } => pattern(ctx, id, *seed, *target, layout)?,
        FeatureKind::Chamfer {
            target,
            edges,
            distance,
            shape,
        } => {
            let size = ctx.positive(distance, "chamfer distance")?;
            blend::blend(
                ctx,
                id,
                *target,
                edges,
                blend::Shape::Chamfer(size, shape.clone()),
            )?
        }
        FeatureKind::Fillet {
            target,
            edges,
            radius,
        } => {
            let size = ctx.positive(radius, "fillet radius")?;
            blend::blend(ctx, id, *target, edges, blend::Shape::Fillet(size))?
        }
        FeatureKind::Shell {
            target,
            open,
            thickness,
            side,
        } => shell::shell(ctx, id, *target, open, thickness, *side)?,
        FeatureKind::OffsetFaces { target, faces } => shell::offset(ctx, *target, faces)?,
        FeatureKind::Mirror {
            target,
            plane,
            mode,
        } => transform::mirror(ctx, id, *target, plane, *mode)?,
        FeatureKind::Scale {
            target,
            center,
            factor,
        } => transform::scale(ctx, *target, center, factor)?,
        FeatureKind::BodyPattern {
            target,
            layout,
            unite,
        } => transform::body_pattern(ctx, id, *target, layout, *unite)?,
        FeatureKind::Draft {
            target,
            faces,
            neutral,
            angle,
        } => local::draft(ctx, *target, faces, neutral, angle)?,
        FeatureKind::MoveFaces {
            target,
            faces,
            motion,
        } => local::move_faces(ctx, *target, faces, motion)?,
        FeatureKind::ReplaceFace {
            target,
            face,
            placement,
            surface,
        } => local::replace_face(ctx, *target, face, placement, surface)?,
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
            vec![BuiltBody {
                body: created.body(),
                names: named.names,
            }]
        }
    };
    Ok(Built::Bodies(bodies))
}

/// Facade Boolean of two named bodies with the document's strategy,
/// naming every result body. Result bodies are ordered by their centroid
/// (lexicographic `x, y, z`), so output indices follow geometry rather than
/// engine order. On success the bodies in `consumed` (feature-internal
/// operands) are deleted.
pub(crate) fn combine(
    ctx: &mut Context<'_>,
    op: BooleanOp,
    target: &BuiltBody,
    tool: &BuiltBody,
    instance: u32,
    consumed: &[&BodyId],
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
        .boolean_bodies(
            BooleanBodiesRequest::new(operation, target.body.clone(), tool.body.clone())
                .with_strategy(ctx.strategy.kernel()),
        )
        .map_err(kernel("boolean_bodies"))?
        .into_result()
        .map_err(kernel("boolean_bodies"))?;
    let created = match outcome {
        BooleanOutcome::Success(BooleanResult::Created(created)) => created,
        BooleanOutcome::Success(BooleanResult::ProvenEmpty) => {
            delete_bodies(ctx.session, &ctx.part, consumed)?;
            return Ok(Vec::new());
        }
        BooleanOutcome::Refused(BooleanRefusal::General(refusal)) => {
            let (reason, at) = GeneralBooleanReason::of(&refusal);
            return Err(FeatureFailure::GeneralBooleanRefused {
                op,
                instance,
                reason,
                at,
                refusal,
            });
        }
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
    let out = in_output_order(&part, out)?;
    delete_bodies(ctx.session, &ctx.part, consumed)?;
    Ok(out)
}

/// The bodies one operation made, ordered by [`body_key`]; measured only
/// when there is an order to find.
fn in_output_order(
    part: &Part<'_>,
    bodies: Vec<BuiltBody>,
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    if bodies.len() < 2 {
        return Ok(bodies);
    }
    let mut keyed = bodies
        .into_iter()
        .map(|built| Ok((body_key(part, &built.body)?, built)))
        .collect::<Result<Vec<_>, GeomError>>()?;
    keyed.sort_by(|a, b| lexicographic(&a.0, &b.0));
    Ok(keyed.into_iter().map(|(_, built)| built).collect())
}

/// Geometric order key of a result body: its closed-form centroid, else
/// its lexicographically smallest vertex.
fn body_key(part: &Part<'_>, body: &BodyId) -> Result<[f64; 3], GeomError> {
    let measured = part
        .measure_body(MeasureBodyRequest::new(body.clone()))
        .ok()
        .and_then(|outcome| outcome.into_result().ok())
        .and_then(|outcome| outcome.measure().and_then(|m| m.centroid()));
    if let Some(c) = measured {
        return Ok([c.x, c.y, c.z]);
    }
    let mut key = [f64::INFINITY; 3];
    for vertex in part.body(body.clone())?.vertices()? {
        let p = part.vertex(vertex)?.position()?;
        if lexicographic(&[p.x, p.y, p.z], &key).is_lt() {
            key = [p.x, p.y, p.z];
        }
    }
    Ok(key)
}

/// Delete bodies with the facade.
pub(crate) fn delete_bodies(
    session: &mut Session,
    part: &PartId,
    bodies: &[&BodyId],
) -> Result<(), FeatureFailure> {
    if bodies.is_empty() {
        return Ok(());
    }
    let mut edit = session
        .edit_part(part.clone())
        .map_err(kernel("edit_part"))?;
    let doomed = bodies.iter().map(|&body| body.clone());
    edit.delete_bodies(DeleteBodiesRequest::new(doomed))
        .map_err(kernel("delete_bodies"))?
        .into_result()
        .map_err(kernel("delete_bodies"))?;
    Ok(())
}

/// Delete every body of the part that is not to be kept; returns the number
/// deleted and the first facade error (deletion continues past it).
pub(crate) fn sweep_part(
    session: &mut Session,
    part: &PartId,
    keep: impl Fn(&BodyId) -> bool,
) -> (usize, Option<kernel::Error>) {
    let doomed: Vec<BodyId> = match session.part(part.clone()) {
        Ok(view) => view.bodies().filter(|body| !keep(body)).collect(),
        Err(error) => return (0, Some(error)),
    };
    if delete_bodies(session, part, &doomed.iter().collect::<Vec<_>>()).is_ok() {
        return (doomed.len(), None);
    }
    // One of them cannot go: delete the others one by one.
    let mut deleted = 0;
    let mut first_error = None;
    for body in &doomed {
        match delete_bodies(session, part, &[body]) {
            Ok(()) => deleted += 1,
            Err(FeatureFailure::Kernel { error, .. }) => {
                first_error.get_or_insert(error);
            }
            Err(_) => {}
        }
    }
    (deleted, first_error)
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
        FeatureKind::Extrude { mode, .. }
        | FeatureKind::Revolve { mode, .. }
        | FeatureKind::Sweep { mode, .. } => mode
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
    let target = ctx.input(target)?.clone();
    let mut steps = Vec::new();
    // A tool that cannot be built fails the feature only if the instances
    // before it do not.
    let mut unbuilt = None;
    for instance in 1..count {
        let motion = motion_of(instance);
        match tools::build_tools(ctx, seed_kind, id, instance, Some(motion), Some(&target)) {
            Ok(tools) => steps.extend(many::steps(instance, tools)),
            Err(failure) => {
                unbuilt = Some(failure);
                break;
            }
        }
    }
    let last = steps.last().map_or(0, |step| step.instance);
    let result = many::apply(ctx, op, target, steps, None)?;
    let count = result.len();
    if count != 1 {
        return Err(FeatureFailure::PatternBodyCount {
            instance: last,
            count,
        });
    }
    unbuilt.map_or(Ok(result), Err)
}
