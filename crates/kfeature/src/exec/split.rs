//! Cutting a body along a plane, by Booleans with a block on one side of it.

use kernel::{BlockRequest, BodyId, Frame};

use super::{BuiltBody, Context, combine, delete_bodies};
use crate::failure::{FeatureFailure, InputError, kernel};
use crate::feature::{BodyRef, BooleanOp, FeatureId, Placement, SplitKeep};
use crate::geom::body_extent;
use crate::naming::classify::{Construction, classify};
use crate::naming::{BlockSide, FaceRole};

/// Fraction of a body's size by which the block reaches past it.
const MARGIN: f64 = 0.25;

/// A block on the side of `plane` its `z` points to, wide and high enough to
/// hold everything of `body` there, or `None` when nothing is. Its face in
/// the plane has the role `cut`.
pub(super) fn half_space(
    ctx: &mut Context<'_>,
    body: &BodyId,
    plane: Frame,
    cut: FaceRole,
    (feature, instance): (FeatureId, u32),
) -> Result<Option<BuiltBody>, FeatureFailure> {
    let part = ctx.session.part(ctx.part.clone()).map_err(kernel("part"))?;
    let along = |direction| body_extent(&part, body, plane.origin(), direction);
    let [x, y, z] = [along(plane.x())?, along(plane.y())?, along(plane.z())?];
    if z.1 <= 0.0 {
        return Ok(None);
    }
    let margin = MARGIN
        * [x, y, z]
            .iter()
            .fold(0.0, |m, (lo, hi)| f64::max(m, hi - lo));
    let height = z.1 + margin;
    let centre = plane.point_at((x.0 + x.1) / 2.0, (y.0 + y.1) / 2.0, height / 2.0);
    let frame = plane.with_origin(centre);
    let size = [x.1 - x.0 + 2.0 * margin, y.1 - y.0 + 2.0 * margin, height];
    let mut edit = ctx
        .session
        .edit_part(ctx.part.clone())
        .map_err(kernel("edit_part"))?;
    let created = edit
        .create_block(BlockRequest::new(frame, size))
        .map_err(kernel("create_block"))?
        .into_result()
        .map_err(kernel("create_block"))?;
    let names = classify(
        &edit.as_part(),
        &created.body(),
        &frame,
        Construction::Block,
        feature,
        instance,
    )?;
    Ok(Some(BuiltBody {
        body: created.body(),
        names: names.with_role(FaceRole::BlockFace(BlockSide::NegZ), cut),
    }))
}

/// Cut `target` in the plane of `plane`.
pub(super) fn split(
    ctx: &mut Context<'_>,
    id: FeatureId,
    target: BodyRef,
    plane: &Placement,
    keep: SplitKeep,
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    let target = ctx.input(target)?.clone();
    let plane = ctx.frame(plane)?;
    let missed = || FeatureFailure::InvalidInput(InputError::PlaneMissesBody);
    let tool = half_space(ctx, &target.body, plane, FaceRole::CapEnd, (id, 0))?;
    let tool = tool.ok_or_else(missed)?;
    let side = |ctx: &mut Context<'_>, side: SplitKeep| {
        let (op, cut) = match side {
            SplitKeep::Above => (BooleanOp::Intersect, FaceRole::CapStart),
            _ => (BooleanOp::Subtract, FaceRole::CapEnd),
        };
        let tool = BuiltBody {
            body: tool.body.clone(),
            names: tool.names.with_role(FaceRole::CapEnd, cut),
        };
        let bodies = combine(ctx, op, &target, &tool, 0, &[])?;
        if bodies.is_empty() {
            return Err(missed());
        }
        Ok(bodies)
    };
    let mut out = Vec::new();
    for one in [SplitKeep::Below, SplitKeep::Above] {
        if keep == SplitKeep::Both || keep == one {
            out.extend(side(ctx, one)?);
        }
    }
    // One side alone does not say that there is another, unless the plane
    // left a face of its own. (It leaves none where one was flush with it.)
    let cut = |built: &BuiltBody| {
        let mut names = built.names.entries().iter().filter_map(|(_, n)| n.as_ref());
        names.any(|name| name.feature == id)
    };
    if keep != SplitKeep::Both && !out.iter().any(cut) {
        let other = match keep {
            SplitKeep::Above => SplitKeep::Below,
            _ => SplitKeep::Above,
        };
        let other = side(ctx, other)?;
        let other: Vec<&BodyId> = other.iter().map(|built| &built.body).collect();
        delete_bodies(ctx.session, &ctx.part, &other)?;
    }
    delete_bodies(ctx.session, &ctx.part, &[&tool.body])?;
    Ok(out)
}
