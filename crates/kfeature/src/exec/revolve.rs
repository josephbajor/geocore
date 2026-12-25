//! Turning profiles about an axis with `revolve_region`.

use kernel::{
    Frame, PlanarRegion, Point2, RevolveExtent as KernelExtent, RevolveRegionRequest, SolidOutcome,
};
use ksketch::{ProfileLoop, ProfileSegment};

use super::region::{lower, solved_sketch};
use super::{BuiltBody, Context};
use crate::expr::Expr;
use crate::failure::{FeatureFailure, InputError, RevolveReason, kernel};
use crate::feature::{
    FeatureId, Placement, PlacementBase, Profile, REVOLVE_FULL_TURN_TOLERANCE, RevolveAxis,
    RevolveExtent,
};
use crate::geom::{Rigid, compose_frames};
use crate::naming::FaceRole;
use crate::naming::classify::{Construction, classify};
use crate::naming::revolve::{RevolveGeometry, SegmentShape, SweptSegment};
use crate::sketch::{ProfileSelection, SketchFailure, select};

const FULL_TURN: f64 = 2.0 * core::f64::consts::PI;

/// Inputs of one revolve (feature fields).
pub(super) struct RevolveInputs<'a> {
    pub placement: &'a Placement,
    pub profile: &'a Profile,
    pub axis: &'a RevolveAxis,
    pub extent: &'a RevolveExtent,
}

/// One region to turn with the roles of its segments.
struct Turned {
    region: PlanarRegion,
    segments: Vec<SweptSegment>,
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
            let point = |p: &[Expr; 2]| -> Result<[f64; 2], FeatureFailure> {
                Ok([ctx.eval(&p[0])?, ctx.eval(&p[1])?])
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
            let turned = profiles.into_iter().map(sketch_region).collect();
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
    turned: Turned,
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
        .revolve_region(RevolveRegionRequest::new(
            frame,
            turned.region,
            points,
            extent,
        ))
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
    let names = classify(
        &edit.as_part(),
        &created.body(),
        &frame,
        Construction::Revolve(RevolveGeometry {
            segments: &turned.segments,
            axis,
            angle,
        }),
        feature,
        instance,
    )?;
    Ok(BuiltBody {
        body: created.body(),
        names,
    })
}

/// Region and segment roles of a polygon profile: `Side(i)` for outer edge
/// `i`, `HoleSide` for hole edges.
fn polygon_region(outer: &[[f64; 2]], holes: &[Vec<[f64; 2]>]) -> Turned {
    let point = |p: &[f64; 2]| Point2::new(p[0], p[1]);
    let mut segments = Vec::new();
    let mut ring_segments = |ring: &[[f64; 2]], role: &dyn Fn(u32) -> FaceRole| {
        for (i, start) in ring.iter().enumerate() {
            let Some(end) = ring.get((i + 1) % ring.len()) else {
                continue;
            };
            segments.push(SweptSegment {
                role: role(u32::try_from(i).unwrap_or(u32::MAX)),
                shape: SegmentShape::Line {
                    start: *start,
                    end: *end,
                },
            });
        }
    };
    ring_segments(outer, &FaceRole::Side);
    for (h, ring) in holes.iter().enumerate() {
        let hole = u32::try_from(h).unwrap_or(u32::MAX);
        ring_segments(ring, &|edge| FaceRole::HoleSide { hole, edge });
    }
    let outer_points: Vec<Point2> = outer.iter().map(point).collect();
    let region = holes
        .iter()
        .fold(PlanarRegion::polygon(&outer_points), |region, ring| {
            let ring: Vec<Point2> = ring.iter().map(point).collect();
            region.with_polygon_hole(&ring)
        });
    Turned { region, segments }
}

/// Region and segment roles of a sketch profile: each segment's face is
/// named by its sketch entity.
fn sketch_region(profile: &ksketch::Profile) -> Turned {
    let region = profile
        .holes
        .iter()
        .fold(PlanarRegion::new(lower(&profile.outer)), |region, hole| {
            region.with_hole(lower(hole))
        });
    let segments = std::iter::once(&profile.outer)
        .chain(profile.holes.iter())
        .flat_map(|l: &ProfileLoop| l.segments.iter())
        .map(|segment| SweptSegment {
            role: FaceRole::SketchSide(crate::sketch::segment_source(segment)),
            shape: match *segment {
                ProfileSegment::Line { start, end, .. } => SegmentShape::Line { start, end },
                ProfileSegment::Arc {
                    start,
                    end,
                    center,
                    radius,
                    ..
                } => SegmentShape::Arc {
                    start,
                    end,
                    center,
                    radius,
                },
                ProfileSegment::Circle { center, radius, .. } => {
                    SegmentShape::Circle { center, radius }
                }
                // Refused when the sketch is solved.
                _ => SegmentShape::Line {
                    start: [f64::NAN; 2],
                    end: [f64::NAN; 2],
                },
            },
        })
        .collect();
    Turned { region, segments }
}
