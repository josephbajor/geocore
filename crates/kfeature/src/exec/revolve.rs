//! Turning profiles about an axis with `revolve_region`.

use kernel::{
    Frame, PlanarRegion, Point2, RevolveExtent as KernelExtent, RevolveRegionRequest, SolidOutcome,
};

use super::region::{region_of, solved_sketch};
use super::tools::polygon_points;
use super::{BuiltBody, Context};
use crate::failure::{FeatureFailure, InputError, RevolveReason, kernel};
use crate::feature::{
    FeatureId, Placement, PlacementBase, Profile, REVOLVE_FULL_TURN_TOLERANCE, RevolveAxis,
    RevolveExtent,
};
use crate::geom::{Rigid, compose_frames};
use crate::naming::generated::{Motion, SegmentRoles, name_generated, polygon_roles, sketch_roles};
use crate::sketch::{ProfileSelection, SketchFailure, select};

const FULL_TURN: f64 = 2.0 * core::f64::consts::PI;

/// Inputs of one revolve (feature fields).
pub(super) struct RevolveInputs<'a> {
    pub placement: &'a Placement,
    pub profile: &'a Profile,
    pub axis: &'a RevolveAxis,
    pub extent: &'a RevolveExtent,
}

/// Facade extent of an evaluated revolve extent: a magnitude within
/// [`REVOLVE_FULL_TURN_TOLERANCE`] of a whole turn is a whole turn.
pub(crate) fn extent_of(angle: Option<f64>) -> Result<Option<f64>, InputError> {
    let Some(angle) = angle else {
        return Ok(None);
    };
    let size = angle.abs();
    if !size.is_finite() || size > FULL_TURN + REVOLVE_FULL_TURN_TOLERANCE {
        return Err(InputError::AngleBeyondFullTurn(angle));
    }
    if size == 0.0 {
        return Err(InputError::ZeroAngle);
    }
    if size >= FULL_TURN - REVOLVE_FULL_TURN_TOLERANCE {
        return Ok(None);
    }
    Ok(Some(angle))
}

/// Revolve the profile, one named body per profile in selection order.
pub(super) fn revolve(
    ctx: &mut Context<'_>,
    inputs: &RevolveInputs<'_>,
    motion: Option<Rigid>,
    (feature, instance): (FeatureId, u32),
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    let degenerate = || FeatureFailure::InvalidInput(InputError::DegenerateFrame);
    let (plane, turned, sketch_axis) = match inputs.profile {
        Profile::Polygon(polygon) => {
            let plane = ctx.frame(inputs.placement)?;
            let (outer, holes) = polygon_points(ctx, polygon)?;
            (plane, vec![polygon_region(&outer, &holes)], None)
        }
        Profile::Sketch(selected) => {
            if matches!(inputs.placement.base, PlacementBase::OnFace(_)) {
                return Err(InputError::OnFaceRelativeToSketch.into());
            }
            let solved = solved_sketch(ctx, selected.sketch)?;
            let local = ctx.frame(inputs.placement)?;
            let plane = compose_frames(&solved.frame, &local).ok_or_else(degenerate)?;
            let profiles: Vec<&ksketch::Profile> =
                match select(&solved.profiles, selected.selection) {
                    Some(profiles) => profiles,
                    None => {
                        return Err(match selected.selection {
                            ProfileSelection::Containing(entity) => {
                                InputError::ProfileNotInSketch(entity).into()
                            }
                            ProfileSelection::All => SketchFailure::NoProfile.into(),
                        });
                    }
                };
            let axis = match inputs.axis {
                RevolveAxis::SketchLine(line) => {
                    let missing = || FeatureFailure::from(InputError::AxisLineNotInSketch(*line));
                    let line = solved.sketch.line(*line).map_err(|_| missing())?;
                    let a = solved.sketch.point(line.start).map_err(|_| missing())?;
                    let b = solved.sketch.point(line.end).map_err(|_| missing())?;
                    Some([[a.x, a.y], [b.x, b.y]])
                }
                RevolveAxis::Points(_) => None,
            };
            let turned = (profiles.into_iter())
                .map(|profile| (region_of(profile), sketch_roles(profile)))
                .collect();
            (plane, turned, axis)
        }
    };
    let axis = match (inputs.axis, sketch_axis) {
        (_, Some(axis)) => axis,
        (RevolveAxis::Points(points), None) => [
            [ctx.eval(&points[0][0])?, ctx.eval(&points[0][1])?],
            [ctx.eval(&points[1][0])?, ctx.eval(&points[1][1])?],
        ],
        (RevolveAxis::SketchLine(_), None) => {
            return Err(InputError::AxisLineNeedsSketchProfile.into());
        }
    };
    let angle = match inputs.extent {
        RevolveExtent::Full => None,
        RevolveExtent::Angle(angle) => Some(ctx.eval(angle)?),
    };
    let angle = extent_of(angle)?;
    let frame = match motion {
        None => plane,
        Some(rigid) => rigid.apply_frame(&plane).ok_or_else(degenerate)?,
    };
    let mut out = Vec::with_capacity(turned.len());
    for (index, turned) in turned.into_iter().enumerate() {
        out.push(turn_one(
            ctx,
            frame,
            turned,
            axis,
            angle,
            (feature, instance, index),
        )?);
    }
    Ok(out)
}

fn turn_one(
    ctx: &mut Context<'_>,
    frame: Frame,
    (region, roles): (PlanarRegion, SegmentRoles),
    axis: [[f64; 2]; 2],
    angle: Option<f64>,
    (feature, instance, index): (FeatureId, u32, usize),
) -> Result<BuiltBody, FeatureFailure> {
    let extent = match angle {
        None => KernelExtent::Full,
        Some(angle) => KernelExtent::Angle(angle),
    };
    let points = axis.map(|p| Point2::new(p[0], p[1]));
    let mut edit = ctx
        .session
        .edit_part(ctx.part.clone())
        .map_err(kernel("edit_part"))?;
    let outcome = edit
        .revolve_region(RevolveRegionRequest::new(frame, region, points, extent))
        .map_err(kernel("revolve_region"))?
        .into_result()
        .map_err(kernel("revolve_region"))?;
    let created = match outcome {
        SolidOutcome::Created(created) => created,
        SolidOutcome::Refused(refusal) => {
            return Err(FeatureFailure::RevolveRefused {
                profile: index,
                reason: RevolveReason::of(&refusal),
                refusal,
            });
        }
        _ => return Err(FeatureFailure::UnrecognizedOutcome("revolve_region")),
    };
    let source = (feature, instance);
    Ok(BuiltBody {
        body: created.body(),
        names: name_generated(&edit.as_part(), &created, &roles, Motion::Forward, source)?,
    })
}

/// Region and segment roles of a polygon profile.
pub(super) fn polygon_region(
    outer: &[Point2],
    holes: &[Vec<Point2>],
) -> (PlanarRegion, SegmentRoles) {
    let region = (holes.iter()).fold(PlanarRegion::polygon(outer), |region, ring| {
        region.with_polygon_hole(ring)
    });
    (
        region,
        polygon_roles(outer.len(), holes.iter().map(Vec::len)),
    )
}
