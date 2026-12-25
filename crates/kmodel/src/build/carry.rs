//! Extrusion and revolution of profiles with ellipses and splines.
//!
//! Both motions are one construction. The profile is traversed so that it
//! runs counter-clockwise as seen from where it moves to; with `T` the
//! direction of a segment and `w` that of the motion, `T × w` points out of
//! the solid. Every segment has a copy at the start and at the end of the
//! motion, every vertex sweeps a lateral edge (a line, or a circle about the
//! axis), and every segment sweeps a face: on a plane, cylinder, cone,
//! sphere or torus where the segment is a line or a circular arc that gives
//! one, and on a spline surface otherwise.

use std::sync::Arc as Shared;

use core::f64::consts::TAU;

use kcore::math::atan2;
use kgeom::curve::{Circle, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::{Point2, Point3, Vec3};
use ktopo::entity::Sense;

use super::curved::{CurveProfile, Loop, Part, Shape, lift, loops};
use super::lineage::LoopOrder;
use super::{BuildError, EdgeSource, FaceSource, Generated, RevolveAxis, RevolveSweep, positive};
use crate::brep::{
    BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex,
    CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use crate::freeform::{FreeformError, SplineSurface, make};
use crate::ssi::num::Iv;
use crate::transform::Transform;

/// Distance from the axis, relative to the profile's extent about it, that
/// counts as on the axis.
const SNAP: f64 = 1.0e-11;

/// Smallest partial turn, and smallest gap left by one, in radians.
const MIN_ANGLE: f64 = 1.0e-9;

/// Cells one segment may take to certify its side of the axis.
const SIDE_CELLS: usize = 20_000;

/// Extrude a profile along `frame.z()` by `height`.
///
/// Faces and edges carry the caller's segment indices in the lineage. The
/// profile is given in the frame's `(x, y)` coordinates.
pub fn extrude_curves(
    frame: &Frame,
    profile: &CurveProfile,
    height: f64,
) -> Result<Generated, BuildError> {
    let height = positive(height, "extrusion height")?;
    let start = placement(frame)?;
    let shift = frame.z() * height;
    let end = Transform::translation(shift)
        .and_then(|t| start.then(&t))
        .map_err(|_| BuildError::InvalidFrame)?;
    let loops = loops(profile, false)?;
    let mut builder = Builder::new([start, end], Motion::Along { shift, height });
    builder.partial(&loops, false)?;
    Ok(builder.out)
}

/// Revolve a profile about an axis in its plane.
///
/// The profile lies on one side of the axis. It may run along the axis, and
/// a segment may start or end there next to such a stretch when it meets
/// the axis at a right angle; an oblique line there would give a cone's apex
/// and an oblique spline a surface without a normal, and both are refused.
pub fn revolve_curves(
    frame: &Frame,
    profile: &CurveProfile,
    axis: RevolveAxis,
    sweep: RevolveSweep,
) -> Result<Generated, BuildError> {
    let start = placement(frame)?;
    let direction = axis.direction;
    let length = direction.norm();
    let finite = |p: Point2| p.x.is_finite() && p.y.is_finite();
    if !(finite(axis.origin) && finite(direction) && length > 0.0 && length.is_finite()) {
        return Err(BuildError::InvalidAxis);
    }
    let mut along = lift(direction * (1.0 / length));
    let angle = match sweep {
        RevolveSweep::Full => None,
        RevolveSweep::Angle(angle) => {
            let size = angle.abs();
            if !(size > MIN_ANGLE && size < TAU - MIN_ANGLE) {
                return Err(BuildError::InvalidDimension("revolve angle"));
            }
            if angle < 0.0 {
                along = -along;
            }
            Some(size)
        }
    };
    let origin = lift(axis.origin);
    // The side of the axis is that of the profile; the certified check below
    // refuses it when the profile is on both.
    let right = along.cross(Vec3::new(0.0, 0.0, 1.0));
    let forward = loops(profile, false)?;
    let farthest = forward
        .iter()
        .flat_map(|l| &l.parts)
        .flat_map(|p| {
            [0.0, 0.5, 1.0]
                .map(|s| p.range.0 + (p.range.1 - p.range.0) * s)
                .map(|t| p.arc().eval(t))
        })
        .map(|p| (p - origin).dot(right))
        .fold(0.0_f64, |far, d| if d.abs() > far.abs() { d } else { far });
    let toward = if farthest < 0.0 { -right } else { right };
    // Points move along `along × toward`, which is with or against `z`.
    let mirrored = along.cross(toward).z < 0.0;
    let loops = if mirrored {
        loops(profile, true)?
    } else {
        forward
    };
    let local = Frame::new(origin, along, toward).map_err(|_| BuildError::InvalidAxis)?;
    let snap = SNAP * extent(&loops, &local);
    for (loop_index, l) in loops.iter().enumerate() {
        check_axis(l, &local, snap, loop_index)?;
    }
    let world = Frame::new(
        start.point(origin),
        start.direction(along),
        start.direction(toward),
    )
    .map_err(|_| BuildError::InvalidFrame)?;
    let end = Transform::rotation(world.origin(), world.z(), angle.unwrap_or(0.0))
        .and_then(|t| start.then(&t))
        .map_err(|_| BuildError::InvalidFrame)?;
    let motion = Motion::About {
        local,
        world,
        angle,
        snap,
    };
    let mut builder = Builder::new([start, end], motion);
    if angle.is_some() {
        builder.partial(&loops, mirrored)?;
    } else {
        builder.full(&loops)?;
    }
    Ok(builder.out)
}

pub(super) fn placement(frame: &Frame) -> Result<Transform, BuildError> {
    let finite = crate::check::finite_point;
    if !(finite(frame.origin()) && finite(frame.x()) && finite(frame.z())) {
        return Err(BuildError::InvalidFrame);
    }
    Transform::placement(frame).map_err(|_| BuildError::InvalidFrame)
}

/// Distance from the axis and height of a profile point.
fn meridian(local: &Frame, p: Point3) -> Point2 {
    let d = p - local.origin();
    Point2::new(d.dot(local.x()), d.dot(local.z()))
}

/// Size of the profile about the axis.
fn extent(loops: &[Loop], local: &Frame) -> f64 {
    loops
        .iter()
        .flat_map(|l| &l.parts)
        .map(|part| {
            let p = part.arc().place(part.range);
            (0..3).fold(0.0_f64, |m, k| {
                m.max((p[k] - Iv::pt(local.origin().to_array()[k])).mag())
            })
        })
        .fold(0.0, f64::max)
}

/// The profile stays on its side of the axis: certified on every segment.
/// Vertices on the axis must join a stretch of it to a segment off it.
fn check_axis(l: &Loop, local: &Frame, snap: f64, loop_index: usize) -> Result<(), BuildError> {
    let on = |p: Point2| meridian(local, lift(p)).x.abs() <= snap;
    let lies = |part: &Part| {
        matches!(part.shape, Shape::Line(_)) && part.ends.is_some_and(|(a, b)| on(a) && on(b))
    };
    let count = l.parts.len();
    for (index, part) in l.parts.iter().enumerate() {
        if lies(part) {
            continue;
        }
        if !clears_axis(part, local, snap) {
            return Err(BuildError::CrossesAxis);
        }
        let Some((a, b)) = part.ends else { continue };
        let (previous, next) = (
            &l.parts[(index + count - 1) % count],
            &l.parts[(index + 1) % count],
        );
        if (on(a) && !lies(previous)) || (on(b) && !lies(next)) {
            return Err(BuildError::AxisContact { loop_index });
        }
    }
    Ok(())
}

/// Whether the open part is off the axis: on every cell the distance is
/// positive, or monotone with ends that are.
fn clears_axis(part: &Part, local: &Frame, snap: f64) -> bool {
    let arc = part.arc();
    let (o, x) = (local.origin().to_array(), local.x().to_array());
    let distance = |t: f64| (arc.eval(t) - local.origin()).dot(local.x());
    let (start, end) = part.range;
    // An end may be on the axis, a cut between cells may not.
    let clear = |t: f64| distance(t) > snap || (t == start || t == end) && distance(t) >= -snap;
    let closed = part.ends.is_none();
    for span in arc.spans(part.range) {
        let mut stack = vec![(span.lo, span.hi)];
        let mut cells = 0;
        while let Some((a, b)) = stack.pop() {
            cells += 1;
            let [p, d] = arc.over(&span, Iv::new(a, b));
            let place = (0..3).fold(Iv::ZERO, |s, k| s + (p[k] - Iv::pt(o[k])) * Iv::pt(x[k]));
            if place.lo() > snap {
                continue;
            }
            let slope = (0..3).fold(Iv::ZERO, |s, k| s + d[k] * Iv::pt(x[k]));
            if !slope.has_zero() {
                if clear(a) && clear(b) && !(closed && (distance(a) <= snap || distance(b) <= snap))
                {
                    continue;
                }
                return false;
            }
            let m = 0.5 * (a + b);
            if cells > SIDE_CELLS || !(a < m && m < b) || distance(m) <= -snap {
                return false;
            }
            stack.extend([(a, m), (m, b)]);
        }
    }
    true
}

/// How the profile moves.
enum Motion {
    /// A translation.
    Along { shift: Vec3, height: f64 },
    /// A turn about the `z` axis of a frame whose `x` points to the profile,
    /// in profile and in model coordinates; `None` for a complete turn.
    About {
        local: Frame,
        world: Frame,
        angle: Option<f64>,
        snap: f64,
    },
}

/// A profile vertex: its copies, and the lateral edge between them unless it
/// is on the axis.
#[derive(Clone, Copy)]
struct Corner {
    vertices: [VertexIx; 2],
    lateral: Option<EdgeIx>,
}

struct Builder {
    places: [Transform; 2],
    motion: Motion,
    out: Generated,
}

/// Plane or cylinder of a line or circle extruded from a placement.
pub(super) fn extruded(
    place: &Transform,
    part: &Part,
    shift: Vec3,
) -> Option<(BrepSurface, Sense)> {
    Builder::new([*place; 2], Motion::Along { shift, height: 1.0 })
        .extruded(part, shift)
        .ok()?
}

/// Analytic carrier of a line or circle turned about an axis in the plane
/// of `frame`, which places the profile; the profile moves along `z`.
pub(super) fn turned(
    frame: &Frame,
    part: &Part,
    origin: Point3,
    axis: Vec3,
) -> Option<(BrepSurface, Sense)> {
    let place = placement(frame).ok()?;
    let flat = |v: Vec3| Vec3::new(v.dot(frame.x()), v.dot(frame.y()), 0.0);
    // `along × toward` is the direction of motion, the profile's `z`.
    let along = flat(axis);
    let toward = Vec3::new(0.0, 0.0, 1.0).cross(along);
    let centre = flat(origin - frame.origin());
    let local = Frame::new(centre, along, toward).ok()?;
    let world = Frame::new(origin, axis, place.direction(toward)).ok()?;
    let reach = part.arc().place(part.range);
    let size = (0..2).fold(0.0_f64, |m, k| {
        m.max((reach[k] - Iv::pt(centre.to_array()[k])).mag())
    });
    let motion = Motion::About {
        local,
        world,
        angle: Some(1.0),
        snap: SNAP * size,
    };
    Builder::new([place; 2], motion)
        .revolved(part, &world)
        .ok()?
}

/// The circle about an axis that starts at a point.
pub(super) fn circle_from(point: Point3, origin: Point3, axis: Vec3) -> Option<BrepCurve> {
    let centre = origin + axis * (point - origin).dot(axis);
    let frame = Frame::new(centre, axis, point - centre).ok()?;
    Circle::new(frame, (point - centre).norm())
        .map(BrepCurve::Circle)
        .ok()
}

fn sense(forward: bool) -> Sense {
    if forward {
        Sense::Forward
    } else {
        Sense::Reversed
    }
}

fn use_of(edge: EdgeIx, forward: bool) -> EdgeUse {
    EdgeUse {
        edge,
        sense: sense(forward),
    }
}

const FAILED: BuildError = BuildError::Geometry("degenerate carrier");

impl Builder {
    fn new(places: [Transform; 2], motion: Motion) -> Builder {
        Builder {
            places,
            motion,
            out: Generated::default(),
        }
    }

    fn vertex(&mut self, point: Point3) -> VertexIx {
        self.out.brep.vertices.push(BrepVertex {
            point,
            source: None,
        });
        VertexIx(self.out.brep.vertices.len() - 1)
    }

    fn edge(&mut self, curve: BrepCurve, span: EdgeSpan, source: EdgeSource) -> EdgeIx {
        let brep = &mut self.out.brep;
        brep.curves.push(curve);
        brep.edges.push(BrepEdge {
            curve: CurveIx(brep.curves.len() - 1),
            span,
            sources: Vec::new(),
        });
        self.out.lineage.edges.push(vec![source]);
        EdgeIx(brep.edges.len() - 1)
    }

    fn face(
        &mut self,
        source: FaceSource,
        surface: BrepSurface,
        sense: Sense,
        loops: Vec<Vec<EdgeUse>>,
    ) -> FaceIx {
        let brep = &mut self.out.brep;
        brep.surfaces.push(surface);
        brep.faces.push(BrepFace {
            surface: SurfaceIx(brep.surfaces.len() - 1),
            sense,
            loops: loops.into_iter().map(|uses| BrepLoop { uses }).collect(),
            sources: Vec::new(),
        });
        self.out.lineage.faces.push(vec![source]);
        FaceIx(brep.faces.len() - 1)
    }

    /// Distance from the axis and height of a vertex, exactly zero on the
    /// axis; `None` without an axis.
    fn radius(&self, p: Point2) -> Option<Point2> {
        let Motion::About { local, snap, .. } = &self.motion else {
            return None;
        };
        let q = meridian(local, lift(p));
        Some(Point2::new(if q.x.abs() <= *snap { 0.0 } else { q.x }, q.y))
    }

    fn on_axis(&self, p: Point2) -> bool {
        self.radius(p).is_some_and(|q| q.x == 0.0)
    }

    /// Whether a part is a stretch of the axis, which sweeps nothing.
    fn still(&self, part: &Part) -> bool {
        matches!(part.shape, Shape::Line(_))
            && part
                .ends
                .is_some_and(|(a, b)| self.on_axis(a) && self.on_axis(b))
    }

    /// The circle a point off the axis runs along.
    fn circle(world: &Frame, at: Point2) -> Result<BrepCurve, BuildError> {
        let frame = world.with_origin(world.point_at(0.0, 0.0, at.y));
        Circle::new(frame, at.x)
            .map(BrepCurve::Circle)
            .map_err(|_| FAILED)
    }

    /// The copies of a vertex and its lateral edge.
    fn corner(&mut self, p: Point2, source: EdgeSource) -> Result<Corner, BuildError> {
        let polar = self.radius(p);
        let (curve, end) = match (&self.motion, polar) {
            (Motion::Along { shift, height }, _) => {
                let line = Line::new(self.places[0].point(lift(p)), *shift).map_err(|_| FAILED)?;
                (BrepCurve::Line(line), *height)
            }
            (Motion::About { world, .. }, Some(at)) if at.x == 0.0 => {
                let point = world.point_at(0.0, 0.0, at.y);
                let vertex = self.vertex(point);
                return Ok(Corner {
                    vertices: [vertex; 2],
                    lateral: None,
                });
            }
            (Motion::About { world, angle, .. }, Some(at)) => {
                (Self::circle(world, at)?, angle.ok_or(FAILED)?)
            }
            _ => return Err(FAILED),
        };
        let ends = [0, 1].map(|k| self.places[k].point(lift(p)));
        let vertices = ends.map(|point| self.vertex(point));
        let span = EdgeSpan::Bounded {
            range: (0.0, end),
            vertices,
        };
        Ok(Corner {
            vertices,
            lateral: Some(self.edge(curve, span, source)),
        })
    }

    /// A part's copy at the start (`k = 0`) or end of the motion.
    fn copy(
        &mut self,
        part: &Part,
        k: usize,
        ends: Option<[VertexIx; 2]>,
        source: EdgeSource,
        refused: impl Fn(FreeformError) -> BuildError,
    ) -> Result<EdgeIx, BuildError> {
        let place = self.places[k];
        let curve = match (part.analytic(), &part.shape) {
            (Some(curve), _) => place.curve(&curve).map_err(|_| FAILED)?,
            (None, Shape::Spline(s)) => {
                let image = s.image(|p| place.point(p), false).map_err(refused)?;
                self.out.brep.splines.add_curve(image)
            }
            _ => return Err(FAILED),
        };
        let span = match ends {
            Some([a, b]) => EdgeSpan::Bounded {
                range: part.range,
                vertices: if part.forward { [a, b] } else { [b, a] },
            },
            None => EdgeSpan::Ring,
        };
        Ok(self.edge(curve, span, source))
    }

    /// Carrier of the face a part sweeps, and its sense.
    fn swept(
        &mut self,
        part: &Part,
    ) -> Result<Result<(BrepSurface, Sense), FreeformError>, BuildError> {
        let analytic = match self.motion {
            Motion::Along { shift, .. } => self.extruded(part, shift)?,
            Motion::About { world, .. } => self.revolved(part, &world)?,
        };
        if let Some(found) = analytic {
            return Ok(Ok(found));
        }
        let place = self.places[0];
        let surface = part
            .spline()
            .and_then(|s| s.image(|p| place.point(p), false))
            .and_then(|curve| self.spline_surface(&Shared::new(curve)));
        Ok(surface.map(|surface| {
            // The natural normal is C′ × w of an extrusion, w × C′ of a
            // revolution.
            let along = matches!(self.motion, Motion::Along { .. });
            let surface = self.out.brep.splines.add_surface(surface);
            (surface, sense(part.forward == along))
        }))
    }

    fn spline_surface(
        &self,
        curve: &crate::freeform::SplineCurve,
    ) -> Result<SplineSurface, FreeformError> {
        match &self.motion {
            Motion::Along { shift, .. } => make::extrusion(curve, *shift),
            Motion::About {
                world, angle, snap, ..
            } => {
                let range = (0.0, angle.unwrap_or(TAU));
                // Model coordinates carry rounding of their own size.
                let snap = 2.0 * snap + 1e-15 * curve.reach();
                make::revolution(curve, world.origin(), world.z(), range, snap)
            }
        }
    }

    /// Plane or cylinder of an extruded line or circle.
    fn extruded(
        &self,
        part: &Part,
        shift: Vec3,
    ) -> Result<Option<(BrepSurface, Sense)>, BuildError> {
        let place = &self.places[0];
        Ok(match (&part.shape, part.ends) {
            (Shape::Line(_), Some((a, b))) => {
                let (a, b) = (place.point(lift(a)), place.point(lift(b)));
                let frame = Frame::new(a, (b - a).cross(shift), b - a).map_err(|_| FAILED)?;
                Some((BrepSurface::Plane(Plane::new(frame)), Sense::Forward))
            }
            (Shape::Circle(c), _) => {
                let f = c.frame();
                let frame = Frame::new(place.point(f.origin()), shift, place.direction(f.x()))
                    .map_err(|_| FAILED)?;
                let cylinder = Cylinder::new(frame, c.radius()).map_err(|_| FAILED)?;
                Some((BrepSurface::Cylinder(cylinder), sense(part.forward)))
            }
            _ => None,
        })
    }

    /// Analytic carrier of a revolved line or circle, if it has one.
    fn revolved(
        &self,
        part: &Part,
        world: &Frame,
    ) -> Result<Option<(BrepSurface, Sense)>, BuildError> {
        let level = |h: f64| world.with_origin(world.point_at(0.0, 0.0, h));
        match (&part.shape, part.ends) {
            (Shape::Line(_), Some((a, b))) => {
                let (Some(a), Some(b)) = (self.radius(a), self.radius(b)) else {
                    return Err(FAILED);
                };
                let (run, rise) = (b.x - a.x, b.y - a.y);
                let flat = SNAP * a.x.max(b.x).max(run.abs()).max(rise.abs());
                // Outward is `(−rise, run)` in (distance, height).
                if rise.abs() <= flat {
                    let plane = Plane::new(level(a.y));
                    return Ok(Some((BrepSurface::Plane(plane), sense(run > 0.0))));
                }
                let outward = sense(rise < 0.0);
                if run.abs() <= flat {
                    let cylinder = Cylinder::new(*world, a.x).map_err(|_| FAILED)?;
                    return Ok(Some((BrepSurface::Cylinder(cylinder), outward)));
                }
                // The carrier's axis points the way the cone widens.
                let axis = if run * rise > 0.0 {
                    world.z()
                } else {
                    -world.z()
                };
                let frame = Frame::new(level(a.y).origin(), axis, world.x()).map_err(|_| FAILED)?;
                let cone =
                    Cone::new(frame, a.x, atan2(run.abs(), rise.abs())).map_err(|_| FAILED)?;
                Ok(Some((BrepSurface::Cone(cone), outward)))
            }
            (Shape::Circle(c), _) => {
                let Motion::About { local, snap, .. } = &self.motion else {
                    return Err(FAILED);
                };
                let centre = meridian(local, c.frame().origin());
                // Counter-clockwise as seen from ahead of the motion.
                let ccw = part.forward == (local.y().z > 0.0);
                let surface = if centre.x.abs() <= *snap {
                    Sphere::new(level(centre.y), c.radius()).map(BrepSurface::Sphere)
                } else if centre.x - c.radius() > *snap {
                    Torus::new(level(centre.y), centre.x, c.radius()).map(BrepSurface::Torus)
                } else {
                    // Part of a horn or spindle torus: a spline surface.
                    return Ok(None);
                };
                Ok(Some((surface.map_err(|_| FAILED)?, sense(ccw))))
            }
            _ => Ok(None),
        }
    }

    /// A motion with two caps.
    fn partial(&mut self, loops: &[Loop], mirrored: bool) -> Result<(), BuildError> {
        let mut faces = Vec::new();
        let (mut start_cap, mut end_cap) = (Vec::new(), Vec::new());
        for (loop_index, l) in loops.iter().enumerate() {
            let order = LoopOrder::new(loop_index, l.parts.len(), l.reversed);
            let count = l.parts.len();
            let mut corners = Vec::with_capacity(count);
            for (index, part) in l.parts.iter().enumerate() {
                if let Some((a, _)) = part.ends {
                    corners.push(self.corner(a, order.lateral(index, 0))?);
                }
            }
            let (mut start_uses, mut end_uses) = (Vec::new(), Vec::new());
            for (index, part) in l.parts.iter().enumerate() {
                let refused = |reason| BuildError::Spline {
                    loop_index,
                    segment: order.segment(index),
                    reason,
                };
                self.apex(part, loop_index)?;
                let around = part
                    .ends
                    .map(|_| (corners[index], corners[(index + 1) % count]));
                let ends = |k: usize| around.map(|(a, b)| [a.vertices[k], b.vertices[k]]);
                let start = self.copy(part, 0, ends(0), order.start(index), refused)?;
                let still = self.still(part);
                let end = if still {
                    // A stretch of the axis is one edge shared by both caps.
                    self.out.lineage.edges[start.0].push(order.end(index));
                    start
                } else {
                    self.copy(part, 1, ends(1), order.end(index), refused)?
                };
                start_uses.push(use_of(start, !part.forward));
                end_uses.push(use_of(end, part.forward));
                if still {
                    continue;
                }
                let bounds = if let Some((a, b)) = around {
                    let mut uses = vec![use_of(start, part.forward)];
                    uses.extend(b.lateral.map(|edge| use_of(edge, true)));
                    uses.push(use_of(end, !part.forward));
                    uses.extend(a.lateral.map(|edge| use_of(edge, false)));
                    vec![uses]
                } else {
                    vec![
                        vec![use_of(start, part.forward)],
                        vec![use_of(end, !part.forward)],
                    ]
                };
                let (surface, sense) = self.swept(part)?.map_err(refused)?;
                faces.push(self.face(order.side(index, 0), surface, sense, bounds));
            }
            // Seen from outside, the start cap shows the profile mirrored.
            start_uses.reverse();
            start_cap.push(start_uses);
            end_cap.push(end_uses);
        }
        for (k, source, bounds) in [
            (0, FaceSource::StartCap, start_cap),
            (1, FaceSource::EndCap, end_cap),
        ] {
            let place = &self.places[k];
            let ahead = place.direction(Vec3::new(0.0, 0.0, if mirrored { -1.0 } else { 1.0 }));
            let frame = Frame::new(
                place.offset(),
                ahead,
                place.direction(Vec3::new(1.0, 0.0, 0.0)),
            )
            .map_err(|_| FAILED)?;
            let plane = BrepSurface::Plane(Plane::new(frame));
            faces.push(self.face(source, plane, sense(k == 1), bounds));
        }
        self.out.brep.solids.push(BrepSolid {
            outer: BrepShell { faces },
            cavities: Vec::new(),
        });
        Ok(())
    }

    /// Refuse an oblique line that ends on the axis.
    fn apex(&self, part: &Part, loop_index: usize) -> Result<(), BuildError> {
        let (Shape::Line(_), Some((a, b))) = (&part.shape, part.ends) else {
            return Ok(());
        };
        let (Some(a), Some(b)) = (self.radius(a), self.radius(b)) else {
            return Ok(());
        };
        let reaches = (a.x == 0.0) != (b.x == 0.0);
        if reaches && (b.y - a.y).abs() > SNAP * a.x.max(b.x) {
            return Err(BuildError::ConeApex { loop_index });
        }
        Ok(())
    }

    /// A complete turn: a ring for every vertex off the axis; the chains of
    /// segments between stretches of the axis are the shells.
    fn full(&mut self, loops: &[Loop]) -> Result<(), BuildError> {
        let Motion::About { world, .. } = self.motion else {
            return Err(FAILED);
        };
        // Faces of each shell and the stretch of the axis it spans.
        let mut shells: Vec<(f64, Vec<FaceIx>)> = Vec::new();
        for (loop_index, l) in loops.iter().enumerate() {
            let count = l.parts.len();
            let order = LoopOrder::new(loop_index, count, l.reversed);
            let mut rings = Vec::with_capacity(count);
            for (index, part) in l.parts.iter().enumerate() {
                let at = part.ends.and_then(|(a, _)| self.radius(a));
                rings.push(match at {
                    Some(at) if at.x > 0.0 => {
                        let circle = Self::circle(&world, at)?;
                        Some(self.edge(circle, EdgeSpan::Ring, order.lateral(index, 0)))
                    }
                    _ => None,
                });
            }
            let height = |p: Point2| self.radius(p).map_or(0.0, |q| q.y);
            let heights: Vec<(f64, f64)> = l
                .parts
                .iter()
                .map(|p| p.ends.map_or((0.0, 0.0), |(a, b)| (height(a), height(b))))
                .collect();
            let first = l.parts.iter().position(|p| self.still(p));
            let begin = first.map_or(0, |index| index + 1);
            let mut chain: Vec<FaceIx> = Vec::new();
            let mut from = 0.0;
            for offset in 0..count {
                let index = (begin + offset) % count;
                let part = &l.parts[index];
                if self.still(part) {
                    if !chain.is_empty() {
                        let span = (heights[index].0 - from).abs();
                        shells.push((span, core::mem::take(&mut chain)));
                    }
                    continue;
                }
                if chain.is_empty() {
                    from = heights[index].0;
                }
                self.apex(part, loop_index)?;
                let mut bounds = Vec::new();
                if part.ends.is_some() {
                    let ring =
                        |edge: Option<EdgeIx>, forward| edge.map(|e| vec![use_of(e, forward)]);
                    bounds.extend(ring(rings[(index + 1) % count], true));
                    bounds.extend(ring(rings[index], false));
                }
                let (surface, sense) = self.swept(part)?.map_err(|reason| BuildError::Spline {
                    loop_index,
                    segment: order.segment(index),
                    reason,
                })?;
                chain.push(self.face(order.side(index, 0), surface, sense, bounds));
            }
            if !chain.is_empty() {
                // Only the outer loop's first shell may go without a
                // stretch of the axis; a hole's is a cavity.
                let span = if loop_index == 0 { f64::INFINITY } else { -1.0 };
                shells.push((span, chain));
            }
        }
        // Of the shells of the outer loop, the one that spans most of the
        // axis encloses the others.
        let outer = (0..shells.len()).fold(0, |best, k| {
            if shells[k].0 > shells[best].0 {
                k
            } else {
                best
            }
        });
        if shells.is_empty() {
            return Err(BuildError::DegenerateLoop { loop_index: 0 });
        }
        let boundary = shells.remove(outer).1;
        self.out.brep.solids.push(BrepSolid {
            outer: BrepShell { faces: boundary },
            cavities: shells
                .into_iter()
                .map(|(_, faces)| BrepShell { faces })
                .collect(),
        });
        Ok(())
    }
}
