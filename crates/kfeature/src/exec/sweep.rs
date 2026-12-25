//! Sweeping a profile along a path of line and arc pieces with
//! `sweep_region`.

use kernel::{Point2, SweepOutcome, SweepPathSegment, SweepRegionRequest};

use super::region::profiles;
use super::{BuiltBody, Context};
use crate::failure::{FeatureFailure, InputError, SweepReason, kernel};
use crate::feature::{FeatureId, PathSegment, Placement, Profile};
use crate::geom::Rigid;
use crate::naming::generated::{Motion, name_generated};

/// Sweep the profile along the path: one named body.
pub(super) fn sweep(
    ctx: &mut Context<'_>,
    placement: &Placement,
    profile: &Profile,
    path: &[PathSegment],
    motion: Option<Rigid>,
    (feature, instance): (FeatureId, u32),
) -> Result<BuiltBody, FeatureFailure> {
    let (plane, regions) = profiles(ctx, placement, profile)?;
    let count = regions.len();
    let mut regions = regions.into_iter();
    let (Some((region, roles)), None) = (regions.next(), regions.next()) else {
        return Err(InputError::SweepNeedsOneProfile { count }.into());
    };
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
        names: name_generated(
            &edit.as_part(),
            ctx.document.piece_names(),
            &created,
            &roles,
            Motion::Path,
            source,
        )?,
    })
}
