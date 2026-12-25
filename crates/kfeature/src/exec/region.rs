//! Sweeping solved sketch profiles with `extrude_region`.

use kernel::{
    DraftPlane, ExtrudeDraft, ExtrudeExtent, ExtrudeRegionRequest, Frame, PlanarRegion, Point2,
    RegionSegment, SolidOutcome, SolidRefusal,
};
use ksketch::{ProfileLoop, ProfileSegment};

use super::{BuiltBody, Context};
use crate::document::IssueKind;
use crate::expr::Expr;
use crate::failure::{FeatureFailure, InputError, kernel};
use crate::feature::{
    ExtrudeExtent as Extent, ExtrudeOptions, FeatureId, Placement, PlacementBase,
};
use crate::geom::{Rigid, compose_frames};
use crate::naming::generated::{Motion, SegmentRoles, name_generated, sketch_roles};
use crate::sketch::{ProfileSelection, SketchFailure, SketchProfile, select};

const TURN: f64 = 2.0 * core::f64::consts::PI;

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

/// Extrude the selected profiles of a solved sketch off the sketch-relative
/// `placement`, in selection order.
pub(super) fn sweep(
    ctx: &mut Context<'_>,
    placement: &Placement,
    selected: &SketchProfile,
    (distance, options): (&Expr, &ExtrudeOptions),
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
    let regions = profiles
        .iter()
        .map(|profile| (region_of(profile), sketch_roles(profile)))
        .collect();
    let motion = Extrusion::evaluate(ctx, distance, options)?;
    extrude(ctx, plane, regions, &motion, (feature, instance))
}

/// Facade region of a sketch profile.
pub(super) fn region_of(profile: &ksketch::Profile) -> PlanarRegion {
    (profile.holes.iter()).fold(PlanarRegion::new(lower(&profile.outer)), |region, hole| {
        region.with_hole(lower(hole))
    })
}

/// An evaluated extrusion.
pub(super) struct Extrusion {
    extent: ExtrudeExtent,
    draft: Option<ExtrudeDraft>,
    /// Which cap is the profile plane's.
    motion: Motion,
    /// Height of the frame over the profile plane.
    base: f64,
    offset: f64,
    /// Outward and inward thickness.
    wall: Option<[f64; 2]>,
}

impl Extrusion {
    /// Evaluate the distance and the options of an extrude feature.
    pub(super) fn evaluate(
        ctx: &Context<'_>,
        distance: &Expr,
        options: &ExtrudeOptions,
    ) -> Result<Extrusion, FeatureFailure> {
        let distance = ctx.eval(distance)?;
        let draft = match &options.draft {
            Some(draft) => Some((ctx.eval(&draft.angle)?, draft.folded)),
            None => None,
        };
        let not_negative = |input, value: f64| {
            if value >= 0.0 {
                Ok(value)
            } else {
                Err(FeatureFailure::from(InputError::Negative { input, value }))
            }
        };
        let mut folded = draft.is_some_and(|(_, folded)| folded);
        let (mut motion, mut base) = (Motion::Forward, 0.0);
        let extent = match &options.extent {
            Extent::OneSided if distance == 0.0 => return Err(InputError::ZeroDistance.into()),
            // A straight extrusion downward is built up from its far cap.
            Extent::OneSided if distance < 0.0 && draft.is_none() => {
                (motion, base) = (Motion::Backward, distance);
                ExtrudeExtent::Forward(-distance)
            }
            Extent::OneSided if distance < 0.0 => {
                (motion, folded) = (Motion::Backward, true);
                ExtrudeExtent::TwoSided {
                    forward: 0.0,
                    backward: -distance,
                }
            }
            Extent::OneSided => ExtrudeExtent::Forward(distance),
            Extent::Symmetric if distance > 0.0 => ExtrudeExtent::Symmetric(distance),
            Extent::Symmetric => {
                let (input, value) = ("symmetric extrusion distance", distance);
                return Err(InputError::NonPositive { input, value }.into());
            }
            Extent::TwoSided { backward } => {
                let backward = not_negative("backward distance", ctx.eval(backward)?)?;
                let forward = not_negative("forward distance", distance)?;
                if forward + backward == 0.0 {
                    return Err(InputError::ZeroDistance.into());
                }
                ExtrudeExtent::TwoSided { forward, backward }
            }
        };
        let plane = if folded {
            DraftPlane::Split
        } else {
            DraftPlane::Through
        };
        Ok(Extrusion {
            extent,
            draft: draft.map(|(angle, _)| ExtrudeDraft { angle, plane }),
            motion,
            base,
            offset: match &options.offset {
                Some(offset) => ctx.eval(offset)?,
                None => 0.0,
            },
            wall: match &options.wall {
                Some(wall) => Some([
                    not_negative("outward wall thickness", ctx.eval(&wall.outward)?)?,
                    not_negative("inward wall thickness", ctx.eval(&wall.inward)?)?,
                ]),
                None => None,
            },
        })
    }
}

/// Extrude every region of `profiles` off `plane`: one named body each, or
/// one for every wall.
pub(super) fn extrude(
    ctx: &mut Context<'_>,
    plane: Frame,
    profiles: Vec<(PlanarRegion, SegmentRoles)>,
    extrusion: &Extrusion,
    source: (FeatureId, u32),
) -> Result<Vec<BuiltBody>, FeatureFailure> {
    let frame = if extrusion.base == 0.0 {
        plane
    } else {
        plane.with_origin(plane.origin() + plane.z() * extrusion.base)
    };
    let mut out = Vec::with_capacity(profiles.len());
    for (index, (mut region, mut roles)) in profiles.into_iter().enumerate() {
        let refused = |fault| FeatureFailure::SweepRefused {
            profile: index,
            refusal: SolidRefusal::InvalidRegion(fault),
        };
        if extrusion.offset != 0.0 {
            let moved = region.offset_mitred(extrusion.offset).map_err(refused)?;
            follow_orientation(&mut roles, &region, &moved);
            region = moved;
        }
        let Some([outward, inward]) = extrusion.wall else {
            let request = extrusion.request(frame, region);
            out.push(extrude_one(
                ctx,
                request,
                &roles,
                extrusion.motion,
                index,
                source,
            )?);
            continue;
        };
        let walls = region.walls(outward, inward).map_err(refused)?.len();
        let outlines = 1 + region.holes().len();
        if walls != outlines {
            return Err(InputError::WallsMeet { outlines, walls }.into());
        }
        // One outline at a time. From the inside of a hole the material is
        // outward.
        for (at, outline) in std::iter::once(region.outer())
            .chain(region.holes().iter().map(Vec::as_slice))
            .enumerate()
        {
            let widths = if at == 0 {
                [outward, inward]
            } else {
                [inward, outward]
            };
            let roles = vec![roles.get(at).cloned().unwrap_or_default()];
            let request = extrusion
                .request(frame, PlanarRegion::new(outline.to_vec()))
                .with_wall(widths[0], widths[1]);
            let mut wall = extrude_one(ctx, request, &roles, extrusion.motion, index, source)?;
            if at > 0 {
                wall.names = wall.names.with_wall_sides_exchanged();
            }
            out.push(wall);
        }
    }
    Ok(out)
}

impl Extrusion {
    fn request(&self, frame: Frame, region: PlanarRegion) -> ExtrudeRegionRequest {
        // The extent below replaces the height.
        let request = ExtrudeRegionRequest::new(frame, region, 0.0).with_extent(self.extent);
        match self.draft {
            Some(draft) => request.with_draft(draft),
            None => request,
        }
    }
}

/// Reverse the roles of the loops that `moved` runs through the other way
/// round than `region`.
fn follow_orientation(roles: &mut SegmentRoles, region: &PlanarRegion, moved: &PlanarRegion) {
    let loops = |region: &PlanarRegion| -> Vec<Option<bool>> {
        std::iter::once(region.outer())
            .chain(region.holes().iter().map(Vec::as_slice))
            .map(counter_clockwise)
            .collect()
    };
    for ((roles, before), after) in roles.iter_mut().zip(loops(region)).zip(loops(moved)) {
        if before != after {
            roles.reverse();
        }
    }
}

/// Orientation of a simple loop: the sign of its enclosed area.
fn counter_clockwise(segments: &[RegionSegment]) -> Option<bool> {
    let end = |segment: &RegionSegment| match *segment {
        RegionSegment::Line { to } | RegionSegment::Arc { to, .. } => Some(to),
        RegionSegment::Circle { center, .. } => Some(center),
        _ => None,
    };
    let mut from = end(segments.last()?)?;
    let mut twice_area = 0.0;
    for segment in segments {
        let to = end(segment)?;
        twice_area += from.x * to.y - to.x * from.y;
        if let RegionSegment::Arc { center, ccw, .. } = *segment {
            // The circular segment between the arc and its chord.
            let (a, b) = (from - center, to - center);
            let turn = kcore::math::atan2(a.x * b.y - a.y * b.x, a.dot(b));
            let turn = if ccw {
                turn.rem_euclid(TURN)
            } else {
                -(-turn).rem_euclid(TURN)
            };
            twice_area += a.dot(a) * (turn - kcore::math::sin(turn));
        }
        from = to;
    }
    Some(twice_area >= 0.0)
}

fn extrude_one(
    ctx: &mut Context<'_>,
    request: ExtrudeRegionRequest,
    roles: &SegmentRoles,
    motion: Motion,
    profile: usize,
    source: (FeatureId, u32),
) -> Result<BuiltBody, FeatureFailure> {
    let mut edit = ctx
        .session
        .edit_part(ctx.part.clone())
        .map_err(kernel("edit_part"))?;
    let outcome = edit
        .extrude_region(request)
        .map_err(kernel("extrude_region"))?
        .into_result()
        .map_err(kernel("extrude_region"))?;
    let created = match outcome {
        SolidOutcome::Created(created) => created,
        SolidOutcome::Refused(refusal) => {
            return Err(FeatureFailure::SweepRefused { profile, refusal });
        }
        _ => return Err(FeatureFailure::UnrecognizedOutcome("extrude_region")),
    };
    Ok(BuiltBody {
        body: created.body(),
        names: name_generated(&edit.as_part(), &created, roles, motion, source)?,
    })
}
