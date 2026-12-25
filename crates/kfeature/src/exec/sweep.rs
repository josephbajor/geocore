//! Sweeping a profile along a path of line and arc pieces with
//! `sweep_region`.

use kernel::{Frame, PlanarRegion, Point2, SweepOutcome, SweepPathSegment, SweepRegionRequest};
use ksketch::ProfileSegment;

use super::region::{lower, solved_sketch};
use super::{BuiltBody, Context};
use crate::expr::Expr;
use crate::failure::{FeatureFailure, InputError, SweepReason, kernel};
use crate::feature::{FeatureId, PathSegment, Placement, PlacementBase, Profile};
use crate::geom::{Rigid, compose_frames};
use crate::naming::FaceRole;
use crate::naming::sweep::{PathPiece, SweepSegment, name_sweep};
use crate::sketch::{ProfileSelection, SketchFailure, select};

const TURN: f64 = 2.0 * core::f64::consts::PI;

fn line_segment(role: FaceRole, start: [f64; 2], end: [f64; 2]) -> SweepSegment {
    let (dx, dy) = (end[0] - start[0], end[1] - start[1]);
    let length = (dx * dx + dy * dy).sqrt();
    let normal = if length > 0.0 {
        [dy / length, -dx / length]
    } else {
        [0.0, 0.0]
    };
    SweepSegment {
        role,
        ends: [start, end],
        mid: [(start[0] + end[0]) / 2.0, (start[1] + end[1]) / 2.0],
        normal,
    }
}

fn sketch_segment(segment: &ProfileSegment) -> SweepSegment {
    let role = FaceRole::SketchSide(crate::sketch::segment_source(segment));
    match *segment {
        ProfileSegment::Line { start, end, .. } => line_segment(role, start, end),
        ProfileSegment::Arc {
            start,
            end,
            center,
            radius,
            ccw,
            ..
        } => {
            let a0 = kcore::math::atan2(start[1] - center[1], start[0] - center[0]);
            let a1 = kcore::math::atan2(end[1] - center[1], end[0] - center[0]);
            let mid = if ccw {
                a0 + (a1 - a0).rem_euclid(TURN) / 2.0
            } else {
                a0 - (a0 - a1).rem_euclid(TURN) / 2.0
            };
            let (s, c) = kcore::math::sincos(mid);
            SweepSegment {
                role,
                ends: [start, end],
                mid: [center[0] + radius * c, center[1] + radius * s],
                normal: [c, s],
            }
        }
        ProfileSegment::Circle { center, radius, .. } => SweepSegment {
            role,
            ends: [[center[0] + radius, center[1]]; 2],
            mid: [center[0] + radius, center[1]],
            normal: [1.0, 0.0],
        },
        // Refused when the sketch is solved.
        _ => line_segment(role, [f64::NAN; 2], [f64::NAN; 2]),
    }
}

/// Region and segments of the profile, with its plane.
fn profile_region(
    ctx: &Context<'_>,
    placement: &Placement,
    profile: &Profile,
) -> Result<(Frame, PlanarRegion, Vec<SweepSegment>), FeatureFailure> {
    match profile {
        Profile::Polygon(polygon) => {
            let plane = ctx.frame(placement)?;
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
            let mut segments = Vec::new();
            let mut ring = |points: &[[f64; 2]], role: &dyn Fn(u32) -> FaceRole| {
                for (i, start) in points.iter().enumerate() {
                    let end = points[(i + 1) % points.len()];
                    let i = u32::try_from(i).unwrap_or(u32::MAX);
                    segments.push(line_segment(role(i), *start, end));
                }
            };
            ring(&outer, &FaceRole::Side);
            for (h, points) in holes.iter().enumerate() {
                let hole = u32::try_from(h).unwrap_or(u32::MAX);
                ring(points, &|edge| FaceRole::HoleSide { hole, edge });
            }
            let p2 = |p: &[f64; 2]| Point2::new(p[0], p[1]);
            let outer: Vec<Point2> = outer.iter().map(p2).collect();
            let region = holes
                .iter()
                .fold(PlanarRegion::polygon(&outer), |region, points| {
                    let points: Vec<Point2> = points.iter().map(p2).collect();
                    region.with_polygon_hole(&points)
                });
            Ok((plane, region, segments))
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
            let region = profile
                .holes
                .iter()
                .fold(PlanarRegion::new(lower(&profile.outer)), |region, hole| {
                    region.with_hole(lower(hole))
                });
            let segments = std::iter::once(&profile.outer)
                .chain(profile.holes.iter())
                .flat_map(|l| l.segments.iter())
                .map(sketch_segment)
                .collect();
            Ok((plane, region, segments))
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
    let (plane, region, segments) = profile_region(ctx, placement, profile)?;
    let frame = match motion {
        None => plane,
        Some(rigid) => rigid
            .apply_frame(&plane)
            .ok_or(FeatureFailure::InvalidInput(InputError::DegenerateFrame))?,
    };
    let mut pieces = Vec::with_capacity(path.len());
    for piece in path {
        pieces.push(match piece {
            PathSegment::Line { length } => PathPiece::Line {
                length: ctx.eval(length)?,
            },
            PathSegment::Arc {
                radius,
                angle,
                toward,
            } => PathPiece::Arc {
                radius: ctx.eval(radius)?,
                angle: ctx.eval(angle)?,
                toward: [ctx.eval(&toward[0])?, ctx.eval(&toward[1])?],
            },
        });
    }
    let request: Vec<SweepPathSegment> = pieces
        .iter()
        .map(|piece| match *piece {
            PathPiece::Line { length } => SweepPathSegment::Line { length },
            PathPiece::Arc {
                radius,
                angle,
                toward,
            } => SweepPathSegment::Arc {
                radius,
                angle,
                toward: Point2::new(toward[0], toward[1]),
            },
        })
        .collect();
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
    let names = name_sweep(
        &edit.as_part(),
        &created.body(),
        frame,
        &segments,
        &pieces,
        (feature, instance),
    )?;
    Ok(BuiltBody {
        body: created.body(),
        names,
    })
}
