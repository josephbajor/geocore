//! Sweeping a profile along a path of line and arc pieces with
//! `sweep_region`.

use kernel::{Frame, PlanarRegion, Point2, SweepOutcome, SweepPathSegment, SweepRegionRequest};

use super::region::{region_of, solved_sketch};
use super::revolve::polygon_region;
use super::tools::polygon_points;
use super::{BuiltBody, Context};
use crate::failure::{FeatureFailure, InputError, SweepReason, kernel};
use crate::feature::{FeatureId, PathSegment, Placement, PlacementBase, Profile};
use crate::geom::{Rigid, compose_frames};
use crate::naming::generated::{Motion, SegmentRoles, name_generated, sketch_roles};
use crate::sketch::{ProfileSelection, SketchFailure, select};

/// Region and segment roles of the profile, with its plane.
fn profile_region(
    ctx: &Context<'_>,
    placement: &Placement,
    profile: &Profile,
) -> Result<(Frame, PlanarRegion, SegmentRoles), FeatureFailure> {
    match profile {
        Profile::Polygon(polygon) => {
            let plane = ctx.frame(placement)?;
            let (outer, holes) = polygon_points(ctx, polygon)?;
            let (region, roles) = polygon_region(&outer, &holes);
            Ok((plane, region, roles))
        }
        Profile::Sketch(selected) => {
            if matches!(placement.base, PlacementBase::OnFace(_)) {
                return Err(InputError::OnFaceRelativeToSketch.into());
            }
            let solved = solved_sketch(ctx, selected.sketch)?;
            let local = ctx.frame(placement)?;
            let plane = compose_frames(&solved.frame, &local)
                .ok_or(FeatureFailure::InvalidInput(InputError::DegenerateFrame))?;
            let profiles = select(&solved.profiles, selected.selection).ok_or_else(|| {
                match selected.selection {
                    ProfileSelection::Containing(entity) => {
                        FeatureFailure::from(InputError::ProfileNotInSketch(entity))
                    }
                    ProfileSelection::All => SketchFailure::NoProfile.into(),
                }
            })?;
            let [profile] = profiles.as_slice() else {
                return Err(InputError::SweepNeedsOneProfile {
                    count: profiles.len(),
                }
                .into());
            };
            Ok((plane, region_of(profile), sketch_roles(profile)))
        }
    }
}

/// Sweep the profile along the path: one named body.
pub(super) fn sweep(
    ctx: &mut Context<'_>,
    placement: &Placement,
    profile: &Profile,
    path: &[PathSegment],
    motion: Option<Rigid>,
    (feature, instance): (FeatureId, u32),
) -> Result<BuiltBody, FeatureFailure> {
    let (plane, region, roles) = profile_region(ctx, placement, profile)?;
    let frame = match motion {
        None => plane,
        Some(rigid) => rigid
            .apply_frame(&plane)
            .ok_or(FeatureFailure::InvalidInput(InputError::DegenerateFrame))?,
    };
    let mut request = Vec::with_capacity(path.len());
    for piece in path {
        request.push(match piece {
            PathSegment::Line { length } => SweepPathSegment::Line {
                length: ctx.eval(length)?,
            },
            PathSegment::Arc {
                radius,
                angle,
                toward,
            } => SweepPathSegment::Arc {
                radius: ctx.eval(radius)?,
                angle: ctx.eval(angle)?,
                toward: Point2::new(ctx.eval(&toward[0])?, ctx.eval(&toward[1])?),
            },
        });
    }
    let mut edit = ctx
        .session
        .edit_part(ctx.part.clone())
        .map_err(kernel("edit_part"))?;
    let outcome = edit
        .sweep_region(SweepRegionRequest::new(frame, region, request))
        .map_err(kernel("sweep_region"))?
        .into_result()
        .map_err(kernel("sweep_region"))?;
    let created = match outcome {
        SweepOutcome::Created(created) => created,
        SweepOutcome::Refused(refusal) => {
            let (reason, pieces) = SweepReason::of(&refusal);
            return Err(FeatureFailure::PathSweepRefused {
                reason,
                pieces,
                refusal,
            });
        }
        _ => return Err(FeatureFailure::UnrecognizedOutcome("sweep_region")),
    };
    let source = (feature, instance);
    Ok(BuiltBody {
        body: created.body(),
        names: name_generated(&edit.as_part(), &created, &roles, Motion::Path, source)?,
    })
}
