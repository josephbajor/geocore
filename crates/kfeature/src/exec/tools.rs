//! Construction of primitive and tool bodies through the facade.

use kernel::{BlockRequest, CylinderRequest, ExtrudeProfileRequest, Frame, Point2};

use super::{BuiltBody, Context};
use crate::failure::{FeatureFailure, InputError, kernel};
use crate::feature::{FeatureId, FeatureKind, HoleDepth, Profile};
use crate::geom::{Rigid, body_extent};
use crate::naming::classify::{Construction, classify};

/// Fraction of the diameter by which a hole tool starts above its plane, so
/// the tool never meets the drilled face flush.
const HOLE_TOP_MARGIN: f64 = 0.25;
/// Through-all tools extend past the target by this fraction of the
/// target's extent along the drilling axis, plus `HOLE_TOP_MARGIN` diameters.
const THROUGH_MARGIN: f64 = 0.1;

/// Build the bodies a primitive or tool-producing feature creates (one,
/// except a sketch extrude of several profiles), optionally moved by
/// `motion` (pattern instances), named with `feature`/`instance`. `target`
/// is the body a through-all hole must traverse.
pub(super) fn build_tools(
    ctx: &mut Context<'_>,
    kind: &FeatureKind,
    feature: FeatureId,
    instance: u32,
    motion: Option<Rigid>,
    target: Option<&BuiltBody>,
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    if let FeatureKind::Extrude {
        placement,
        profile: Profile::Sketch(selected),
        distance,
        ..
    } = kind
    {
        return super::region::sweep(
            ctx,
            placement,
            selected,
            distance,
            motion,
            (feature, instance),
        );
    }
    build_tool(ctx, kind, feature, instance, motion, target).map(|tool| vec![tool])
}

/// [`build_tools`] for kinds that build exactly one body.
pub(super) fn build_tool(
    ctx: &mut Context<'_>,
    kind: &FeatureKind,
    feature: FeatureId,
    instance: u32,
    motion: Option<Rigid>,
    target: Option<&BuiltBody>,
) -> Result<BuiltBody, FeatureFailure> {
    let moved = |frame: Frame| match motion {
        None => Ok(frame),
        Some(rigid) => rigid
            .apply_frame(&frame)
            .ok_or(FeatureFailure::InvalidInput(InputError::DegenerateFrame)),
    };
    match kind {
        FeatureKind::Block { placement, size } => {
            let frame = moved(ctx.frame(placement)?)?;
            let extents = [
                ctx.positive(&size[0], "block size x")?,
                ctx.positive(&size[1], "block size y")?,
                ctx.positive(&size[2], "block size z")?,
            ];
            let mut edit = ctx
                .session
                .edit_part(ctx.part.clone())
                .map_err(kernel("edit_part"))?;
            let created = edit
                .create_block(BlockRequest::new(frame, extents))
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
            Ok(BuiltBody {
                body: created.body(),
                names,
            })
        }
        FeatureKind::Cylinder {
            placement,
            radius,
            height,
        } => {
            let frame = moved(ctx.frame(placement)?)?;
            let radius = ctx.positive(radius, "cylinder radius")?;
            let height = ctx.positive(height, "cylinder height")?;
            cylinder(ctx, frame, radius, height, feature, instance)
        }
        FeatureKind::Extrude {
            placement,
            profile,
            distance,
            ..
        } => {
            let frame = moved(ctx.frame(placement)?)?;
            extrude(ctx, frame, profile, distance, feature, instance)
        }
        FeatureKind::Hole {
            placement,
            position,
            diameter,
            depth,
            ..
        } => {
            let plane = moved(ctx.frame(placement)?)?;
            let diameter = ctx.positive(diameter, "hole diameter")?;
            let center = plane.point_at(ctx.eval(&position[0])?, ctx.eval(&position[1])?, 0.0);
            let drill = -plane.z();
            let above = HOLE_TOP_MARGIN * diameter;
            let below = match depth {
                HoleDepth::Blind(depth) => ctx.positive(depth, "hole depth")?,
                HoleDepth::ThroughAll => {
                    let body =
                        target.ok_or(FeatureFailure::InvalidInput(InputError::NotAToolFeature))?;
                    let part = ctx.session.part(ctx.part.clone()).map_err(kernel("part"))?;
                    let (lo, hi) = body_extent(&part, &body.body, center, drill)?;
                    hi.max(0.0) + THROUGH_MARGIN * (hi - lo) + above
                }
            };
            let frame = Frame::new(center - drill * above, drill, plane.x())
                .map_err(|_| FeatureFailure::InvalidInput(InputError::DegenerateFrame))?;
            cylinder(ctx, frame, diameter / 2.0, above + below, feature, instance)
        }
        _ => Err(InputError::NotAToolFeature.into()),
    }
}

fn cylinder(
    ctx: &mut Context<'_>,
    frame: Frame,
    radius: f64,
    height: f64,
    feature: FeatureId,
    instance: u32,
) -> Result<BuiltBody, FeatureFailure> {
    let mut edit = ctx
        .session
        .edit_part(ctx.part.clone())
        .map_err(kernel("edit_part"))?;
    let created = edit
        .create_cylinder(CylinderRequest::new(frame, radius, height))
        .map_err(kernel("create_cylinder"))?
        .into_result()
        .map_err(kernel("create_cylinder"))?;
    let names = classify(
        &edit.as_part(),
        &created.body(),
        &frame,
        Construction::Cylinder { height },
        feature,
        instance,
    )?;
    Ok(BuiltBody {
        body: created.body(),
        names,
    })
}

fn extrude(
    ctx: &mut Context<'_>,
    plane: Frame,
    profile: &Profile,
    distance: &crate::expr::Expr,
    feature: FeatureId,
    instance: u32,
) -> Result<BuiltBody, FeatureFailure> {
    let Profile::Polygon(polygon) = profile else {
        return Err(InputError::NotAToolFeature.into());
    };
    let point = |p: &[crate::expr::Expr; 2]| -> Result<Point2, FeatureFailure> {
        Ok(Point2::new(ctx.eval(&p[0])?, ctx.eval(&p[1])?))
    };
    let outer = polygon
        .outer
        .iter()
        .map(point)
        .collect::<Result<Vec<_>, _>>()?;
    let holes = polygon
        .holes
        .iter()
        .map(|ring| ring.iter().map(point).collect::<Result<Vec<_>, _>>())
        .collect::<Result<Vec<_>, _>>()?;
    if outer.len() < 3 || holes.iter().any(|ring| ring.len() < 3) {
        return Err(InputError::TooFewProfilePoints.into());
    }
    let distance = ctx.eval(distance)?;
    if distance == 0.0 {
        return Err(InputError::ZeroDistance.into());
    }
    // A negative distance extrudes below the profile plane: build upward
    // from the far cap so the facade always receives a positive height.
    let (frame, start, end) = if distance > 0.0 {
        (plane, 0.0, distance)
    } else {
        (
            plane.with_origin(plane.origin() + plane.z() * distance),
            -distance,
            0.0,
        )
    };
    let mut edit = ctx
        .session
        .edit_part(ctx.part.clone())
        .map_err(kernel("edit_part"))?;
    let created = edit
        .extrude_profile(ExtrudeProfileRequest::new(
            frame,
            outer.clone(),
            holes.clone(),
            distance.abs(),
        ))
        .map_err(kernel("extrude_profile"))?
        .into_result()
        .map_err(kernel("extrude_profile"))?;
    let names = classify(
        &edit.as_part(),
        &created.body(),
        &frame,
        Construction::Extrude {
            outer: &outer,
            holes: &holes,
            start,
            end,
        },
        feature,
        instance,
    )?;
    Ok(BuiltBody {
        body: created.body(),
        names,
    })
}
