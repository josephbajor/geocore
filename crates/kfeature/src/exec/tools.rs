//! Construction of primitive and tool bodies through the facade.

use kernel::{
    BlockRequest, ConeRequest, CylinderRequest, ExtrudeProfileRequest, Frame, Point2, Point3,
    SphereRequest, TorusRequest, Vec3,
};

use super::region::{Extrusion, profiles};
use super::{BuiltBody, Context};
use crate::expr::Expr;
use crate::failure::{FeatureFailure, InputError, kernel};
use crate::feature::{ExtrudeOptions, FeatureId, FeatureKind, HoleDepth, PolygonProfile, Profile};
use crate::geom::{Rigid, body_extent};
use crate::naming::classify::{Construction, classify};

/// Fraction of the diameter by which a hole tool starts above its plane, so
/// the tool never meets the drilled face flush.
pub(super) const HOLE_TOP_MARGIN: f64 = 0.25;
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
        profile,
        distance,
        options,
        ..
    } = kind
        && !(matches!(profile, Profile::Polygon(_)) && **options == ExtrudeOptions::default())
    {
        let (plane, regions) = profiles(ctx, placement, profile)?;
        let plane = moved(plane, motion)?;
        let extrusion = Extrusion::evaluate(ctx, distance, options, (plane, target))?;
        return super::region::extrude(ctx, plane, regions, &extrusion, (feature, instance));
    }
    if let FeatureKind::Drill(def) = kind {
        // Named by hole; `super::pattern` adds the instance.
        let target = target.ok_or(FeatureFailure::InvalidInput(InputError::NotAToolFeature))?;
        return super::drill::tools(ctx, def, feature, motion, target);
    }
    if let FeatureKind::Revolve {
        placement,
        profile,
        axis,
        extent,
        ..
    } = kind
    {
        let inputs = super::revolve::RevolveInputs {
            placement,
            profile,
            axis,
            extent,
        };
        return super::revolve::revolve(ctx, &inputs, motion, (feature, instance));
    }
    if let FeatureKind::Sweep {
        placement,
        profile,
        path,
        ..
    } = kind
    {
        return super::sweep::sweep(ctx, placement, profile, path, motion, (feature, instance))
            .map(|tool| vec![tool]);
    }
    build_tool(ctx, kind, feature, instance, motion, target).map(|tool| vec![tool])
}

/// `frame` moved by a pattern instance's motion.
pub(super) fn moved(frame: Frame, motion: Option<Rigid>) -> Result<Frame, FeatureFailure> {
    match motion {
        None => Ok(frame),
        Some(rigid) => rigid
            .apply_frame(&frame)
            .ok_or(FeatureFailure::InvalidInput(InputError::DegenerateFrame)),
    }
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
    let moved = |frame: Frame| moved(frame, motion);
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
        FeatureKind::Sphere { placement, radius } => {
            let frame = moved(ctx.frame(placement)?)?;
            let radius = ctx.positive(radius, "sphere radius")?;
            let request = SphereRequest::new(frame, radius);
            let construction = Construction::Sphere { radius };
            primitive(
                ctx,
                frame,
                construction,
                (feature, instance),
                "create_sphere",
                |edit| edit.create_sphere(request),
            )
        }
        FeatureKind::Cone {
            placement,
            base_radius,
            top_radius,
            height,
        } => {
            let frame = moved(ctx.frame(placement)?)?;
            let base = ctx.positive(base_radius, "cone base radius")?;
            let top = ctx.positive(top_radius, "cone top radius")?;
            let height = ctx.positive(height, "cone height")?;
            if base == top {
                return Err(InputError::EqualConeRadii(base).into());
            }
            let request = ConeRequest::new(frame, base, top, height);
            let construction = Construction::Cone {
                size: base.max(top).max(height),
            };
            primitive(
                ctx,
                frame,
                construction,
                (feature, instance),
                "create_cone",
                |edit| edit.create_cone(request),
            )
        }
        FeatureKind::Torus {
            placement,
            major_radius,
            minor_radius,
        } => {
            let frame = moved(ctx.frame(placement)?)?;
            let major = ctx.positive(major_radius, "torus major radius")?;
            let minor = ctx.positive(minor_radius, "torus minor radius")?;
            if minor >= major {
                return Err(InputError::TorusTubeTooThick { major, minor }.into());
            }
            let request = TorusRequest::new(frame, major, minor);
            let construction = Construction::Torus {
                size: major + minor,
            };
            primitive(
                ctx,
                frame,
                construction,
                (feature, instance),
                "create_torus",
                |edit| edit.create_torus(request),
            )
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
                    through_depth(ctx, body, center, drill)? + above
                }
            };
            let frame = Frame::new(center - drill * above, drill, plane.x())
                .map_err(|_| FeatureFailure::InvalidInput(InputError::DegenerateFrame))?;
            cylinder(ctx, frame, diameter / 2.0, above + below, feature, instance)
        }
        _ => Err(InputError::NotAToolFeature.into()),
    }
}

/// How far along `direction` a tool from `start` has to reach to be through
/// `target`, with something to spare.
pub(super) fn through_depth(
    ctx: &Context<'_>,
    target: &BuiltBody,
    start: Point3,
    direction: Vec3,
) -> Result<f64, FeatureFailure> {
    let part = ctx.session.part(ctx.part.clone()).map_err(kernel("part"))?;
    let (lo, hi) = body_extent(&part, &target.body, start, direction)?;
    Ok(hi.max(0.0) + THROUGH_MARGIN * (hi - lo))
}

/// Create one sphere, cone, or torus with `create` and name its faces.
fn primitive(
    ctx: &mut Context<'_>,
    frame: Frame,
    construction: Construction<'_>,
    (feature, instance): (FeatureId, u32),
    operation: &'static str,
    create: impl FnOnce(
        &mut kernel::PartEdit<'_>,
    ) -> kernel::Result<kernel::OperationOutcome<kernel::BodyCreated>>,
) -> Result<BuiltBody, FeatureFailure> {
    let mut edit = ctx
        .session
        .edit_part(ctx.part.clone())
        .map_err(kernel("edit_part"))?;
    let created = create(&mut edit)
        .map_err(kernel(operation))?
        .into_result()
        .map_err(kernel(operation))?;
    let names = classify(
        &edit.as_part(),
        &created.body(),
        &frame,
        construction,
        feature,
        instance,
    )?;
    Ok(BuiltBody {
        body: created.body(),
        names,
    })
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

/// Evaluated outer loop and holes of a polygon profile.
pub(super) fn polygon_points(
    ctx: &Context<'_>,
    polygon: &PolygonProfile,
) -> Result<(Vec<Point2>, Vec<Vec<Point2>>), FeatureFailure> {
    let ring = |points: &[[Expr; 2]]| {
        (points.iter())
            .map(|p| Ok(Point2::new(ctx.eval(&p[0])?, ctx.eval(&p[1])?)))
            .collect::<Result<Vec<_>, FeatureFailure>>()
    };
    let outer = ring(&polygon.outer)?;
    let holes = (polygon.holes.iter())
        .map(|hole| ring(hole))
        .collect::<Result<Vec<_>, _>>()?;
    if outer.len() < 3 || holes.iter().any(|hole| hole.len() < 3) {
        return Err(InputError::TooFewProfilePoints.into());
    }
    Ok((outer, holes))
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
    let (outer, holes) = polygon_points(ctx, polygon)?;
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
