//! Sweeping solved sketch profiles with `extrude_region`.

use kernel::{
    DraftPlane, ExtrudeDraft, ExtrudeExtent, ExtrudeRegionRequest, Frame, PlanarRegion, Point2,
    RegionSegment, SolidOutcome, SolidRefusal,
};
use ksketch::{ProfileLoop, ProfileSegment};

use super::end::{End, Slant, cut_off, up_to_face};
use super::layout::on_sketch;
use super::revolve::polygon_region;
use super::tools::{polygon_points, through_depth};
use super::{BuiltBody, Context};
use crate::document::IssueKind;
use crate::expr::Expr;
use crate::failure::{FeatureFailure, InputError, kernel};
use crate::feature::{ExtrudeExtent as Extent, ExtrudeOptions, FeatureId, Placement, Profile};
use crate::naming::FaceRole;
use crate::naming::generated::{Motion, SegmentRoles, name_generated, sketch_roles};
use crate::sketch::{ProfileSelection, SketchFailure, select};

const TURN: f64 = 2.0 * core::f64::consts::PI;

fn point(p: [f64; 2]) -> Point2 {
    Point2::new(p[0], p[1])
}

/// Facade boundary loop of one sketch loop (each segment ends where the
/// next starts, so only end points are passed).
pub(super) fn lower(profile_loop: &ProfileLoop) -> Vec<RegionSegment> {
    // A spline that is a whole loop closes on itself.
    let alone = profile_loop.segments.len() == 1;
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
            ProfileSegment::EllipticArc {
                end,
                center,
                axis,
                minor,
                ccw,
                ..
            } => RegionSegment::EllipticArc {
                to: point(end),
                center: point(center),
                axis: point(axis),
                other: minor,
                ccw,
            },
            ProfileSegment::Ellipse {
                center,
                axis,
                minor,
                ..
            } => RegionSegment::Ellipse {
                center: point(center),
                axis: point(axis),
                other: minor,
            },
            ProfileSegment::Spline { ref curve, .. } => {
                let form = curve.bspline();
                let mut points: Vec<Point2> = form.control_points.into_iter().map(point).collect();
                let (degree, knots, weights) = (form.degree, form.knots, None);
                if alone {
                    RegionSegment::ClosedSpline {
                        degree,
                        knots,
                        points,
                        weights,
                    }
                } else {
                    points.drain(..points.len().min(1));
                    RegionSegment::Spline {
                        degree,
                        knots,
                        points,
                        weights,
                    }
                }
            }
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

/// The plane of a profile, and its regions with the roles of their
/// segments, in selection order.
pub(super) fn profiles(
    ctx: &Context<'_>,
    placement: &Placement,
    profile: &Profile,
) -> Result<(Frame, Vec<(PlanarRegion, SegmentRoles)>), FeatureFailure> {
    match profile {
        Profile::Polygon(polygon) => {
            let plane = ctx.frame(placement)?;
            let (outer, holes) = polygon_points(ctx, polygon)?;
            Ok((plane, vec![polygon_region(&outer, &holes)]))
        }
        Profile::Sketch(selected) => {
            let plane = on_sketch(ctx, selected.sketch, placement)?;
            let solved = solved_sketch(ctx, selected.sketch)?;
            let Some(profiles) = select(&solved.profiles, selected.selection) else {
                return Err(match selected.selection {
                    ProfileSelection::Containing(entity) => {
                        InputError::ProfileNotInSketch(entity).into()
                    }
                    ProfileSelection::All => SketchFailure::NoProfile.into(),
                });
            };
            if profiles.is_empty() {
                // A sketch for a layout.
                return Err(SketchFailure::NoProfile.into());
            }
            let regions = (profiles.into_iter()).map(region_of).collect();
            Ok((plane, regions))
        }
        Profile::Path(path) => {
            let plane = on_sketch(ctx, path.sketch, placement)?;
            Ok((plane, super::path::band(ctx, path)?))
        }
    }
}

/// Facade region of a sketch profile, and the roles of its segments.
fn region_of(profile: &ksketch::Profile) -> (PlanarRegion, SegmentRoles) {
    let mut roles = sketch_roles(profile);
    let mut loops = (std::iter::once(&profile.outer).chain(&profile.holes))
        .zip(&mut roles)
        .map(|(boundary, roles)| whole_segments(lower(boundary), roles));
    let outer = loops.next().unwrap_or_default();
    let region = loops.fold(PlanarRegion::new(outer), PlanarRegion::with_hole);
    (region, roles)
}

/// The loop with every run of segments that go on along one line, circle or
/// ellipse as one segment, as the pieces of a split curve do: they bound one
/// face. It has the least role of the run, which is that of the curve that
/// was split as long as its id is there.
fn whole_segments(segments: Vec<RegionSegment>, roles: &mut Vec<FaceRole>) -> Vec<RegionSegment> {
    let ends: Option<Vec<Point2>> = segments.iter().map(RegionSegment::end).collect();
    // A closed curve is a loop by itself.
    let Some(ends) = ends.filter(|ends| ends.len() > 1 && ends.len() == roles.len()) else {
        return segments;
    };
    let size = ends.iter().fold(0.0, |m: f64, p| m.max(p.norm()));
    let tol = crate::geom::tolerance(size);
    let starts = ends.iter().cycle().skip(ends.len() - 1).copied();
    let mut out: Vec<(Point2, RegionSegment, FaceRole)> = Vec::with_capacity(segments.len());
    for ((from, segment), role) in starts.zip(segments).zip(roles.iter().copied()) {
        match out.last_mut() {
            Some(last) if continues((last.0, &last.1), (from, &segment), tol) => {
                (last.1, last.2) = (segment, last.2.min(role));
            }
            _ => out.push((from, segment, role)),
        }
    }
    // Over the start of the loop.
    if let [first, .., last] = out.as_mut_slice()
        && continues((last.0, &last.1), (first.0, &first.1), tol)
    {
        (first.0, first.2) = (last.0, first.2.min(last.2));
        out.pop();
    }
    if let [(from, segment, _)] = out.as_mut_slice() {
        match *segment {
            RegionSegment::Arc { center, .. } => {
                let radius = (*from - center).norm();
                *segment = RegionSegment::Circle { center, radius };
            }
            RegionSegment::EllipticArc {
                center,
                axis,
                other,
                ..
            } => {
                *segment = RegionSegment::Ellipse {
                    center,
                    axis,
                    other,
                };
            }
            _ => {}
        }
    }
    *roles = out.iter().map(|(_, _, role)| *role).collect();
    out.into_iter().map(|(_, segment, _)| segment).collect()
}

/// Whether `b` goes on where `a` ends, along the same curve in the same
/// direction. Each comes with its start.
fn continues(
    (start, a): (Point2, &RegionSegment),
    (joint, b): (Point2, &RegionSegment),
    tol: f64,
) -> bool {
    use RegionSegment as S;
    let near = |p: Point2, q: Point2| (p - q).norm() <= tol;
    match (a, b) {
        (S::Line { .. }, S::Line { to }) => {
            let (before, after, chord) = (joint - start, *to - joint, *to - start);
            let off = chord.x * before.y - chord.y * before.x;
            before.dot(after) > 0.0 && off.abs() <= tol * chord.norm()
        }
        (
            S::Arc { center, ccw, .. },
            S::Arc {
                center: c, ccw: w, ..
            },
        ) => ccw == w && near(*center, *c),
        (
            S::EllipticArc {
                center,
                axis,
                other,
                ccw,
                ..
            },
            S::EllipticArc {
                center: c,
                axis: x,
                other: o,
                ccw: w,
                ..
            },
        ) => ccw == w && near(*center, *c) && near(*axis, *x) && (other - o).abs() <= tol,
        _ => false,
    }
}

/// An evaluated extrusion.
#[derive(Clone, Copy)]
pub(super) struct Extrusion {
    extent: ExtrudeExtent,
    draft: Option<ExtrudeDraft>,
    /// Which cap is the profile plane's.
    motion: Motion,
    /// Height of the frame over the profile plane.
    base: f64,
    /// The plane that cuts it off, in place of the height.
    slant: Option<Slant>,
    offset: f64,
    /// Outward and inward thickness.
    wall: Option<[f64; 2]>,
}

impl Extrusion {
    /// Evaluate the distance and the options of an extrude feature off
    /// `plane`; `target` is what an extrusion through all goes through.
    pub(super) fn evaluate(
        ctx: &Context<'_>,
        distance: &Expr,
        options: &ExtrudeOptions,
        (plane, target): (Frame, Option<&BuiltBody>),
    ) -> Result<Extrusion, FeatureFailure> {
        let mut distance = ctx.eval(distance)?;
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
        let mut slant = None;
        let mut backward = None;
        match &options.extent {
            Extent::UpToFace(face) => match up_to_face(ctx, plane, face, distance)? {
                End::Height(height) => distance = height,
                End::Slanted(_) if draft.is_some() => {
                    return Err(InputError::DraftToSlantedFace.into());
                }
                // Its height depends on the profile.
                End::Slanted(end) => (slant, distance) = (Some(end), 1.0),
            },
            Extent::ThroughAll { both } => {
                let target = target.ok_or(InputError::ThroughAllNeedsTarget)?;
                let through = |way| through_depth(ctx, target, plane.origin(), way);
                let (way, past) = (plane.z(), distance.abs());
                if past == 0.0 {
                    return Err(InputError::ZeroDistance.into());
                }
                if *both {
                    distance = through(way)? + past;
                    backward = Some(through(-way)? + past);
                } else {
                    let depth = through(way * distance.signum())? + past;
                    distance = depth * distance.signum();
                }
            }
            Extent::TwoSided { backward: back } => {
                backward = Some(not_negative("backward distance", ctx.eval(back)?)?);
            }
            Extent::OneSided | Extent::Symmetric => {}
        }
        let extent = match (&options.extent, backward) {
            (_, Some(backward)) => {
                let forward = not_negative("forward distance", distance)?;
                if forward + backward == 0.0 {
                    return Err(InputError::ZeroDistance.into());
                }
                ExtrudeExtent::TwoSided { forward, backward }
            }
            (Extent::Symmetric, _) if distance > 0.0 => ExtrudeExtent::Symmetric(distance),
            (Extent::Symmetric, _) => {
                let (input, value) = ("symmetric extrusion distance", distance);
                return Err(InputError::NonPositive { input, value }.into());
            }
            _ if distance == 0.0 => return Err(InputError::ZeroDistance.into()),
            // A straight extrusion downward is built up from its far cap.
            _ if distance < 0.0 && draft.is_none() => {
                (motion, base) = (Motion::Backward, distance);
                ExtrudeExtent::Forward(-distance)
            }
            _ if distance < 0.0 => {
                (motion, folded) = (Motion::Backward, true);
                ExtrudeExtent::TwoSided {
                    forward: 0.0,
                    backward: -distance,
                }
            }
            _ => ExtrudeExtent::Forward(distance),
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
            slant,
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
            let (extrusion, end) = extrusion.over(plane, std::slice::from_ref(&region))?;
            let request = extrusion.request(plane, region);
            let prism = extrude_one(ctx, request, &roles, extrusion.motion, index, source)?;
            out.push(match end {
                Some(end) => cut_off(ctx, &prism, end, source)?,
                None => prism,
            });
            continue;
        };
        let walls = region.walls(outward, inward).map_err(refused)?;
        let (extrusion, end) = extrusion.over(plane, &walls)?;
        let walls = walls.len();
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
                .request(plane, PlanarRegion::new(outline.to_vec()))
                .with_wall(widths[0], widths[1]);
            let mut wall = extrude_one(ctx, request, &roles, extrusion.motion, index, source)?;
            if at > 0 {
                wall.names = wall.names.with_wall_sides_exchanged();
            }
            if let Some(end) = end {
                wall = cut_off(ctx, &wall, end, source)?;
            }
            out.push(wall);
        }
    }
    Ok(out)
}

impl Extrusion {
    /// The extrusion of `regions` off `plane`, and the plane that then cuts
    /// it off, if one does.
    fn over(
        &self,
        plane: Frame,
        regions: &[PlanarRegion],
    ) -> Result<(Extrusion, Option<Frame>), FeatureFailure> {
        let Some(slant) = self.slant else {
            return Ok((*self, None));
        };
        let (height, end) = slant.over(plane, regions)?;
        let (motion, base) = if height > 0.0 {
            (Motion::Forward, 0.0)
        } else {
            (Motion::Backward, height)
        };
        let extrusion = Extrusion {
            extent: ExtrudeExtent::Forward(height.abs()),
            motion,
            base,
            ..*self
        };
        Ok((extrusion, Some(end)))
    }

    fn request(&self, plane: Frame, region: PlanarRegion) -> ExtrudeRegionRequest {
        let frame = if self.base == 0.0 {
            plane
        } else {
            plane.with_origin(plane.origin() + plane.z() * self.base)
        };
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

/// Orientation of a simple loop of lines, arcs and circles: the sign of its
/// enclosed area.
fn counter_clockwise(segments: &[RegionSegment]) -> Option<bool> {
    let end = |segment: &RegionSegment| match *segment {
        RegionSegment::Circle { center, .. } => Some(center),
        _ => segment.end(),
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
        names: name_generated(
            &edit.as_part(),
            ctx.document.piece_names(),
            &created,
            roles,
            motion,
            source,
        )?,
    })
}
