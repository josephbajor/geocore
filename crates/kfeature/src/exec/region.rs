//! Sweeping solved sketch profiles with `extrude_region`.

use kernel::{ExtrudeRegionRequest, Frame, PlanarRegion, Point2, RegionSegment, SolidOutcome};
use ksketch::{ProfileLoop, ProfileSegment};

use super::{BuiltBody, Context};
use crate::document::IssueKind;
use crate::expr::Expr;
use crate::failure::{FeatureFailure, InputError, kernel};
use crate::feature::{FeatureId, Placement, PlacementBase};
use crate::geom::{Rigid, compose_frames};
use crate::naming::classify::{Construction, classify};
use crate::sketch::{ProfileSelection, SketchFailure, SketchProfile, select};

fn point(p: [f64; 2]) -> Point2 {
    Point2::new(p[0], p[1])
}

/// Facade boundary loop of one sketch loop (each segment ends where the
/// next starts, so only end points are passed).
pub(super) fn lower(profile_loop: &ProfileLoop) -> Vec<RegionSegment> {
    profile_loop
        .segments
        .iter()
        .map(|segment| match *segment {
            ProfileSegment::Line { end, .. } => RegionSegment::Line { to: point(end) },
            ProfileSegment::Arc {
                end, center, ccw, ..
            } => RegionSegment::Arc {
                to: point(end),
                center: point(center),
                ccw,
            },
            ProfileSegment::Circle { center, radius, .. } => RegionSegment::Circle {
                center: point(center),
                radius,
            },
            // Refused when the sketch is solved; not a number is refused here.
            _ => RegionSegment::Line {
                to: point([f64::NAN; 2]),
            },
        })
        .collect()
}

/// The regenerated sketch feature `sketch`.
pub(super) fn solved_sketch<'a>(
    ctx: &Context<'a>,
    sketch: FeatureId,
) -> Result<&'a crate::sketch::SolvedSketch, FeatureFailure> {
    ctx.sketches
        .get(&sketch)
        .ok_or(FeatureFailure::Reference(IssueKind::NotASketch(sketch)))
}

/// Sweep the selected profiles of a solved sketch by `distance` along the
/// sketch-relative `placement`'s `z`, one named body per profile in
/// selection order.
pub(super) fn sweep(
    ctx: &mut Context<'_>,
    placement: &Placement,
    selected: &SketchProfile,
    distance: &Expr,
    motion: Option<Rigid>,
    (feature, instance): (FeatureId, u32),
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    if matches!(placement.base, PlacementBase::OnFace(_)) {
        return Err(InputError::OnFaceRelativeToSketch.into());
    }
    let solved = solved_sketch(ctx, selected.sketch)?;
    let degenerate = || FeatureFailure::InvalidInput(InputError::DegenerateFrame);
    let local = ctx.frame(placement)?;
    let mut plane = compose_frames(&solved.frame, &local).ok_or_else(degenerate)?;
    if let Some(rigid) = motion {
        plane = rigid.apply_frame(&plane).ok_or_else(degenerate)?;
    }
    let profiles: Vec<ksketch::Profile> = match select(&solved.profiles, selected.selection) {
        Some(profiles) => profiles.into_iter().cloned().collect(),
        None => {
            let entity = match selected.selection {
                ProfileSelection::Containing(entity) => entity,
                ProfileSelection::All => return Err(SketchFailure::NoProfile.into()),
            };
            return Err(InputError::ProfileNotInSketch(entity).into());
        }
    };
    let distance = ctx.eval(distance)?;
    if distance == 0.0 {
        return Err(InputError::ZeroDistance.into());
    }
    // A negative distance sweeps below the sketch plane: build upward from
    // the far cap so the facade always receives a positive height.
    let (frame, start, end) = if distance > 0.0 {
        (plane, 0.0, distance)
    } else {
        (
            plane.with_origin(plane.origin() + plane.z() * distance),
            -distance,
            0.0,
        )
    };
    let mut out = Vec::with_capacity(profiles.len());
    for (index, profile) in profiles.iter().enumerate() {
        out.push(sweep_one(
            ctx,
            frame,
            profile,
            distance.abs(),
            [start, end],
            (feature, instance, index),
        )?);
    }
    Ok(out)
}

fn sweep_one(
    ctx: &mut Context<'_>,
    frame: Frame,
    profile: &ksketch::Profile,
    height: f64,
    [start, end]: [f64; 2],
    (feature, instance, index): (FeatureId, u32, usize),
) -> Result<BuiltBody, FeatureFailure> {
    let region = profile
        .holes
        .iter()
        .fold(PlanarRegion::new(lower(&profile.outer)), |region, hole| {
            region.with_hole(lower(hole))
        });
    let mut edit = ctx
        .session
        .edit_part(ctx.part.clone())
        .map_err(kernel("edit_part"))?;
    let outcome = edit
        .extrude_region(ExtrudeRegionRequest::new(frame, region, height))
        .map_err(kernel("extrude_region"))?
        .into_result()
        .map_err(kernel("extrude_region"))?;
    let created = match outcome {
        SolidOutcome::Created(created) => created,
        SolidOutcome::Refused(refusal) => {
            return Err(FeatureFailure::SweepRefused {
                profile: index,
                refusal,
            });
        }
        _ => return Err(FeatureFailure::UnrecognizedOutcome("extrude_region")),
    };
    let loops: Vec<&[ProfileSegment]> = std::iter::once(&profile.outer)
        .chain(profile.holes.iter())
        .map(|l| l.segments.as_slice())
        .collect();
    let names = classify(
        &edit.as_part(),
        &created.body(),
        &frame,
        Construction::Region {
            loops: &loops,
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
