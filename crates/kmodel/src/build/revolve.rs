//! Revolution of a validated planar profile about an axis in its plane.
//!
//! The profile is mapped into the meridian half plane `(ρ, h)`: distance
//! from the axis and height along it. There every segment sweeps a face of
//! one carrier class:
//!
//! | segment                              | face                      |
//! |--------------------------------------|---------------------------|
//! | line perpendicular to the axis       | plane (disc or annulus)   |
//! | line parallel to the axis, `ρ > 0`   | cylinder                  |
//! | other line                           | cone                      |
//! | arc centred on the axis              | sphere                    |
//! | other arc or whole circle            | torus                     |
//! | line on the axis                     | none: the solid's inside  |
//!
//! and every profile vertex off the axis sweeps a circle. With material on
//! the left of each segment in `(ρ, h)`, the outward normal of a swept face
//! is the segment's right-hand normal, and the swept circle of a segment's
//! start runs with the rotation, that of its end against it.
//!
//! A complete turn produces ring edges and no vertex; chains of segments
//! between stretches of the axis close into separate shells (the outermost
//! is the solid's boundary, the others cavities, as are revolved holes). A
//! partial turn adds the two planar caps in the meridian planes.
//!
//! Refused, because the neutral form or the carrier classes cannot hold
//! the result: a profile on both sides of the axis, a profile touching the
//! axis at an isolated point (a pinch), a cone face reaching its apex, and
//! arcs whose circle reaches the axis without being centred on it (horn
//! and spindle tori).

use kcore::math::{atan2, sincos};
use kgeom::curve::{Circle, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::{Point2, Point3, Vec2, Vec3};
use ktopo::entity::Sense;

use super::lineage::LoopOrder;
use super::profile::Outline;
use super::{BuildError, EdgeSource, FaceSource, Generated, Lineage, Profile, Seg, profile};
use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex,
    CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use crate::check::FULL_TURN;

/// Relative distance, in units of the profile's extent about the axis,
/// within which a coordinate counts as on the axis, a line as perpendicular
/// or parallel to it, and an arc as centred on it. The incidence error this
/// introduces is the same fraction of the extent, far below modelling
/// tolerance.
const SNAP: f64 = 1.0e-11;
/// Smallest partial turn, and smallest gap left by one, in radians.
const MIN_ANGLE: f64 = 1.0e-9;

/// The axis of a revolution, in the profile's own coordinates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RevolveAxis {
    /// A point on the axis.
    pub origin: Point2,
    /// Direction of the axis; a positive angle turns right-handed about it.
    pub direction: Vec2,
}

/// How far a profile is revolved.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RevolveSweep {
    /// A complete turn.
    Full,
    /// A partial turn starting in the profile plane, in radians,
    /// right-handed about the axis direction when positive. Its magnitude
    /// must lie strictly between zero and a full turn.
    Angle(f64),
}

/// A profile segment in meridian coordinates `(x, y) = (ρ, h)`, traversed
/// with material on its left.
#[derive(Debug, Clone, Copy)]
enum Mer {
    Line {
        a: Point2,
        b: Point2,
    },
    Arc {
        a: Point2,
        b: Point2,
        center: Point2,
        radius: f64,
        ccw: bool,
        /// Polar angle of `a` about `center`, in `[0, 2π)`.
        start: f64,
        /// Positive swept angle, below a full turn.
        sweep: f64,
    },
    Circle {
        center: Point2,
        radius: f64,
        ccw: bool,
    },
}

impl Mer {
    fn ends(&self) -> Option<(Point2, Point2)> {
        match *self {
            Mer::Line { a, b } | Mer::Arc { a, b, .. } => Some((a, b)),
            Mer::Circle { .. } => None,
        }
    }

    /// Whether the segment lies on the axis and sweeps nothing.
    fn on_axis(&self) -> bool {
        matches!(*self, Mer::Line { a, b } if a.x == 0.0 && b.x == 0.0)
    }

    /// Whether the open arc passes through polar angle `angle`.
    fn passes(&self, angle: f64) -> bool {
        let Mer::Arc {
            ccw, start, sweep, ..
        } = *self
        else {
            return matches!(self, Mer::Circle { .. });
        };
        let turned = if ccw { angle - start } else { start - angle };
        let turned = turned.rem_euclid(FULL_TURN);
        turned > 0.0 && turned < sweep
    }

    /// Largest distance from the axis.
    fn reach(&self) -> f64 {
        match *self {
            Mer::Line { a, b } => a.x.max(b.x),
            Mer::Arc {
                a,
                b,
                center,
                radius,
                ..
            } => {
                if self.passes(0.0) {
                    center.x + radius
                } else {
                    a.x.max(b.x)
                }
            }
            Mer::Circle { center, radius, .. } => center.x + radius,
        }
    }
}

/// Revolve `profile`, given in `frame`'s `(x, y)` coordinates, about `axis`
/// into one solid.
///
/// The profile must lie on one side of the axis; it may run along the axis
/// but not touch it at an isolated point. See the module documentation for
/// the faces produced and the profiles refused.
pub fn revolve_profile(
    frame: &Frame,
    profile: &Profile,
    axis: RevolveAxis,
    sweep: RevolveSweep,
) -> Result<Brep, BuildError> {
    Ok(revolve_traced(frame, profile, axis, sweep)?.brep)
}

/// [`revolve_profile`] with the sources of the faces and edges. The start
/// cap lies in the profile's plane; a complete turn has no cap.
pub fn revolve_traced(
    frame: &Frame,
    profile: &Profile,
    axis: RevolveAxis,
    sweep: RevolveSweep,
) -> Result<Generated, BuildError> {
    if !crate::check::finite_point(frame.origin())
        || !crate::check::finite_point(frame.x())
        || !crate::check::finite_point(frame.z())
    {
        return Err(BuildError::InvalidFrame);
    }
    let finite = [
        axis.origin.x,
        axis.origin.y,
        axis.direction.x,
        axis.direction.y,
    ]
    .iter()
    .all(|value| value.is_finite());
    let length = (axis.direction.x * axis.direction.x + axis.direction.y * axis.direction.y).sqrt();
    if !(finite && length > 0.0 && length.is_finite()) {
        return Err(BuildError::InvalidAxis);
    }
    let mut along = Vec2::new(axis.direction.x / length, axis.direction.y / length);
    let angle = match sweep {
        RevolveSweep::Full => None,
        RevolveSweep::Angle(angle) => {
            let size = angle.abs();
            if !(size.is_finite() && size > MIN_ANGLE && size < FULL_TURN - MIN_ANGLE) {
                return Err(BuildError::InvalidDimension("revolve angle"));
            }
            if angle < 0.0 {
                // Turning backwards about an axis is turning forwards about
                // its reverse.
                along = Vec2::new(-along.x, -along.y);
            }
            Some(size)
        }
    };
    let outlines = profile::outlines(profile)?;
    let (loops, side) = meridian_loops(&outlines, axis.origin, along)?;
    let orders = LoopOrder::of(&outlines, side < 0.0);
    for (loop_index, segs) in loops.iter().enumerate() {
        check_axis_contacts(segs, loop_index)?;
    }
    let toward = Vec2::new(along.y * side, -along.x * side);
    let lift = |v: Vec2| frame.x() * v.x + frame.y() * v.y;
    let origin = frame.point_at(axis.origin.x, axis.origin.y, 0.0);
    let frame = Frame::new(origin, lift(along), lift(toward))
        .map_err(|_| BuildError::Geometry("degenerate revolve frame"))?;
    let mut builder = Builder {
        frame,
        radial: [frame.x(), frame.x()],
        turning: [frame.y(), frame.y()],
        brep: Brep::default(),
        lineage: Lineage::default(),
    };
    match angle {
        None => builder.full(&loops, &orders)?,
        Some(angle) => {
            let (sin, cos) = sincos(angle);
            builder.radial[1] = frame.x() * cos + frame.y() * sin;
            builder.turning[1] = frame.y() * cos - frame.x() * sin;
            builder.partial(&loops, &orders, angle)?;
        }
    }
    Ok(Generated {
        brep: builder.brep,
        lineage: builder.lineage,
    })
}

/// Map validated profile loops into the meridian half plane, snapping
/// coordinates on the axis onto it. Returns the loops, each traversed with
/// material on its left, and the side (`±1`, along the right-hand normal
/// of the axis direction) the profile lies on.
fn meridian_loops(
    loops: &[Outline],
    origin: Point2,
    along: Vec2,
) -> Result<(Vec<Vec<Mer>>, f64), BuildError> {
    // Signed distance on the right of the axis direction, and height.
    let raw = |p: Point2| {
        let d = p - origin;
        Point2::new(d.x * along.y - d.y * along.x, d.x * along.x + d.y * along.y)
    };
    let mut distance = (f64::INFINITY, f64::NEG_INFINITY);
    let mut height = (f64::INFINITY, f64::NEG_INFINITY);
    let mut note = |p: Point2| {
        distance = (distance.0.min(p.x), distance.1.max(p.x));
        height = (height.0.min(p.y), height.1.max(p.y));
    };
    for seg in loops.iter().flat_map(|outline| &outline.segs) {
        match *seg {
            Seg::Line { a, b } => {
                note(raw(a));
                note(raw(b));
            }
            Seg::Arc {
                a,
                b,
                center,
                radius,
                ccw,
                start,
                sweep,
            } => {
                note(raw(a));
                note(raw(b));
                // An arc from the axis to the axis is on the side of its
                // middle.
                let middle = if ccw {
                    start + 0.5 * sweep
                } else {
                    start - 0.5 * sweep
                };
                let (sin, cos) = sincos(middle);
                note(raw(Point2::new(
                    center.x + radius * cos,
                    center.y + radius * sin,
                )));
            }
            Seg::Circle { center, radius, .. } => {
                let c = raw(center);
                note(Point2::new(c.x - radius, c.y - radius));
                note(Point2::new(c.x + radius, c.y + radius));
            }
        }
    }
    let scale = distance
        .0
        .abs()
        .max(distance.1.abs())
        .max(height.1 - height.0);
    if !(scale > 0.0 && scale.is_finite()) {
        return Err(BuildError::DegenerateLoop { loop_index: 0 });
    }
    let tolerance = SNAP * scale;
    let side = if distance.0 >= -tolerance {
        1.0
    } else if distance.1 <= tolerance {
        -1.0
    } else {
        return Err(BuildError::CrossesAxis);
    };
    let snap = |value: f64| if value.abs() <= tolerance { 0.0 } else { value };
    let map = |p: Point2| {
        let q = raw(p);
        Point2::new(snap(q.x * side), q.y)
    };
    let mut out = Vec::with_capacity(loops.len());
    for (loop_index, Outline { segs, .. }) in loops.iter().enumerate() {
        let mut mapped = Vec::with_capacity(segs.len());
        for seg in segs {
            // A reflection reverses orientation; traversing the loop
            // backwards restores material on the left and leaves every
            // arc's turning sense as it was.
            let ordered = |a: Point2, b: Point2| if side > 0.0 { (a, b) } else { (b, a) };
            let mer = match *seg {
                Seg::Line { a, b } => {
                    let (a, b) = ordered(map(a), map(b));
                    Mer::Line { a, b }
                }
                Seg::Arc {
                    a,
                    b,
                    center,
                    radius,
                    ccw,
                    sweep,
                    ..
                } => {
                    let (a, b) = ordered(map(a), map(b));
                    let center = map(center);
                    let arc = Mer::Arc {
                        a,
                        b,
                        center,
                        radius,
                        ccw,
                        start: atan2(a.y - center.y, a.x - center.x).rem_euclid(FULL_TURN),
                        sweep,
                    };
                    check_circle(center, radius, arc.passes(PI), tolerance, loop_index)?;
                    arc
                }
                Seg::Circle {
                    center,
                    radius,
                    ccw,
                } => {
                    let center = map(center);
                    check_circle(center, radius, true, tolerance, loop_index)?;
                    Mer::Circle {
                        center,
                        radius,
                        ccw,
                    }
                }
            };
            mapped.push(mer);
        }
        if side < 0.0 {
            mapped.reverse();
        }
        out.push(mapped);
    }
    Ok((out, side))
}

const PI: f64 = core::f64::consts::PI;

/// Refuse a circle that reaches the axis without being centred on it.
/// `inward` says whether the segment includes the circle's point nearest
/// the axis.
fn check_circle(
    center: Point2,
    radius: f64,
    inward: bool,
    tolerance: f64,
    loop_index: usize,
) -> Result<(), BuildError> {
    let nearest = center.x - radius;
    if inward && nearest < -tolerance {
        return Err(BuildError::CrossesAxis);
    }
    if center.x != 0.0 && nearest <= tolerance {
        return Err(BuildError::SpindleTorus { loop_index });
    }
    Ok(())
}

/// How a line sweeps.
enum LineKind {
    Axis,
    Perpendicular,
    Parallel,
    Oblique,
}

fn line_kind(a: Point2, b: Point2) -> LineKind {
    let (run, rise) = ((b.x - a.x).abs(), (b.y - a.y).abs());
    let tolerance = SNAP * a.x.abs().max(b.x.abs()).max(run).max(rise);
    if a.x == 0.0 && b.x == 0.0 {
        LineKind::Axis
    } else if rise <= tolerance {
        LineKind::Perpendicular
    } else if run <= tolerance {
        LineKind::Parallel
    } else {
        LineKind::Oblique
    }
}

/// Refuse pinches and cone apexes: a vertex on the axis must join a
/// stretch of the axis to a segment that closes smoothly there.
fn check_axis_contacts(segs: &[Mer], loop_index: usize) -> Result<(), BuildError> {
    let count = segs.len();
    for (segment, seg) in segs.iter().enumerate() {
        let Some((a, b)) = seg.ends() else { continue };
        if let Mer::Line { .. } = seg
            && matches!(line_kind(a, b), LineKind::Oblique)
            && (a.x == 0.0 || b.x == 0.0)
        {
            return Err(BuildError::ConeApex { loop_index });
        }
        if a.x == 0.0 {
            let previous = &segs[(segment + count - 1) % count];
            if !seg.on_axis() && !previous.on_axis() {
                return Err(BuildError::AxisContact { loop_index });
            }
        }
    }
    Ok(())
}

/// The two copies of a profile vertex and the circle between them.
#[derive(Clone, Copy)]
struct Corner {
    /// Vertex in the start and end meridian planes; equal on the axis.
    vertices: [VertexIx; 2],
    /// Swept arc from the start copy to the end copy; none on the axis.
    arc: Option<EdgeIx>,
}

struct Builder {
    /// Origin on the axis, `z` along it, `x` toward the profile.
    frame: Frame,
    /// Radial direction of the start and end meridian planes.
    radial: [Vec3; 2],
    /// Direction of rotation at the start and end meridian planes.
    turning: [Vec3; 2],
    brep: Brep,
    lineage: Lineage,
}

fn use_of(edge: EdgeIx, sense: Sense) -> EdgeUse {
    EdgeUse { edge, sense }
}

impl Builder {
    /// Model point of meridian point `p` in meridian plane `k`.
    fn at(&self, p: Point2, k: usize) -> Point3 {
        self.frame.origin() + self.radial[k] * p.x + self.frame.z() * p.y
    }

    /// The revolve frame moved along the axis to height `h`.
    fn level(&self, h: f64) -> Frame {
        self.frame.with_origin(self.frame.point_at(0.0, 0.0, h))
    }

    fn surface(&mut self, surface: BrepSurface) -> SurfaceIx {
        self.brep.surfaces.push(surface);
        SurfaceIx(self.brep.surfaces.len() - 1)
    }

    fn vertex(&mut self, point: Point3) -> VertexIx {
        self.brep.vertices.push(BrepVertex {
            point,
            source: None,
        });
        VertexIx(self.brep.vertices.len() - 1)
    }

    fn edge(&mut self, curve: BrepCurve, span: EdgeSpan, source: EdgeSource) -> EdgeIx {
        self.lineage.edges.push(vec![source]);
        self.brep.curves.push(curve);
        self.brep.edges.push(BrepEdge {
            curve: CurveIx(self.brep.curves.len() - 1),
            span,
            sources: Vec::new(),
        });
        EdgeIx(self.brep.edges.len() - 1)
    }

    fn face(
        &mut self,
        source: FaceSource,
        surface: SurfaceIx,
        sense: Sense,
        loops: Vec<Vec<EdgeUse>>,
    ) -> FaceIx {
        self.lineage.faces.push(vec![source]);
        self.brep.faces.push(BrepFace {
            surface,
            sense,
            loops: loops.into_iter().map(|uses| BrepLoop { uses }).collect(),
            sources: Vec::new(),
        });
        FaceIx(self.brep.faces.len() - 1)
    }

    /// The circle swept by meridian point `p`, running with the rotation.
    fn swept_circle(&self, p: Point2) -> Result<BrepCurve, BuildError> {
        Circle::new(self.level(p.y), p.x)
            .map(BrepCurve::Circle)
            .map_err(|_| BuildError::Geometry("degenerate swept circle"))
    }

    /// Carrier and sense of the face swept by `seg`; `None` on the axis.
    fn swept_surface(&mut self, seg: &Mer) -> Result<Option<(SurfaceIx, Sense)>, BuildError> {
        let forward = |yes: bool| if yes { Sense::Forward } else { Sense::Reversed };
        let (surface, sense) = match *seg {
            Mer::Line { a, b } => match line_kind(a, b) {
                LineKind::Axis => return Ok(None),
                // Outward is the right-hand normal `(dh, -dρ)`.
                LineKind::Perpendicular => (
                    BrepSurface::Plane(Plane::new(self.level(a.y))),
                    forward(b.x < a.x),
                ),
                LineKind::Parallel => (
                    BrepSurface::Cylinder(
                        Cylinder::new(self.frame, a.x)
                            .map_err(|_| BuildError::Geometry("degenerate swept cylinder"))?,
                    ),
                    forward(b.y > a.y),
                ),
                LineKind::Oblique => {
                    // The carrier's axis points the way the cone widens.
                    let widens_up = (b.x - a.x) * (b.y - a.y) > 0.0;
                    let axis = if widens_up {
                        self.frame.z()
                    } else {
                        -self.frame.z()
                    };
                    let frame = Frame::new(self.level(a.y).origin(), axis, self.frame.x())
                        .map_err(|_| BuildError::Geometry("degenerate cone frame"))?;
                    let half_angle = atan2((b.x - a.x).abs(), (b.y - a.y).abs());
                    (
                        BrepSurface::Cone(
                            Cone::new(frame, a.x, half_angle)
                                .map_err(|_| BuildError::Geometry("degenerate swept cone"))?,
                        ),
                        forward(b.y > a.y),
                    )
                }
            },
            Mer::Arc {
                center,
                radius,
                ccw,
                ..
            }
            | Mer::Circle {
                center,
                radius,
                ccw,
            } => {
                let frame = self.level(center.y);
                let surface = if center.x == 0.0 {
                    BrepSurface::Sphere(
                        Sphere::new(frame, radius)
                            .map_err(|_| BuildError::Geometry("degenerate swept sphere"))?,
                    )
                } else {
                    BrepSurface::Torus(
                        Torus::new(frame, center.x, radius)
                            .map_err(|_| BuildError::Geometry("degenerate swept torus"))?,
                    )
                };
                // Material on the left of a counter-clockwise arc is toward
                // its centre, so outward is away from it.
                (surface, forward(ccw))
            }
        };
        Ok(Some((self.surface(surface), sense)))
    }

    /// A complete turn: one ring per vertex off the axis, one face per
    /// segment off the axis, one shell per chain of such segments.
    fn full(&mut self, loops: &[Vec<Mer>], orders: &[LoopOrder]) -> Result<(), BuildError> {
        let mut shells: Vec<(f64, Vec<FaceIx>)> = Vec::new();
        for (segs, order) in loops.iter().zip(orders) {
            let count = segs.len();
            let mut rings = Vec::with_capacity(count);
            for (index, seg) in segs.iter().enumerate() {
                rings.push(match seg.ends() {
                    Some((a, _)) if a.x > 0.0 => {
                        let circle = self.swept_circle(a)?;
                        Some(self.edge(circle, EdgeSpan::Ring, order.lateral(index, 0)))
                    }
                    _ => None,
                });
            }
            // Start each chain after a stretch of the axis, if there is one.
            let first = segs
                .iter()
                .position(Mer::on_axis)
                .map_or(0, |index| index + 1);
            let mut chain: (f64, Vec<FaceIx>) = (0.0, Vec::new());
            for offset in 0..count {
                let index = (first + offset) % count;
                let seg = &segs[index];
                let Some((surface, sense)) = self.swept_surface(seg)? else {
                    if !chain.1.is_empty() {
                        shells.push(core::mem::take(&mut chain));
                    }
                    continue;
                };
                let mut bounds = Vec::new();
                if seg.ends().is_some() {
                    if let Some(ring) = rings[index] {
                        bounds.push(vec![use_of(ring, Sense::Forward)]);
                    }
                    if let Some(ring) = rings[(index + 1) % count] {
                        bounds.push(vec![use_of(ring, Sense::Reversed)]);
                    }
                }
                chain.0 = chain.0.max(seg.reach());
                chain
                    .1
                    .push(self.face(order.side(index, 0), surface, sense, bounds));
            }
            if !chain.1.is_empty() {
                shells.push(chain);
            }
        }
        // The shell reaching farthest from the axis encloses the others.
        let mut outer = 0;
        for (index, shell) in shells.iter().enumerate() {
            if shell.0 > shells[outer].0 {
                outer = index;
            }
        }
        let mut cavities = Vec::new();
        let mut boundary = Vec::new();
        for (index, (_, faces)) in shells.into_iter().enumerate() {
            if index == outer {
                boundary = faces;
            } else {
                cavities.push(BrepShell { faces });
            }
        }
        if boundary.is_empty() {
            return Err(BuildError::DegenerateLoop { loop_index: 0 });
        }
        self.brep.solids.push(BrepSolid {
            outer: BrepShell { faces: boundary },
            cavities,
        });
        Ok(())
    }

    /// The copy of `seg` in meridian plane `k` as an edge, and the sense in
    /// which the segment's own direction traverses it.
    fn meridian_edge(
        &mut self,
        seg: &Mer,
        k: usize,
        from: VertexIx,
        to: VertexIx,
        source: EdgeSource,
    ) -> Result<(EdgeIx, Sense), BuildError> {
        // In a meridian plane, counter-clockwise in `(ρ, h)` is
        // counter-clockwise about `-turning`.
        let in_plane = |builder: &Builder, center: Point2| {
            Frame::new(
                builder.at(center, k),
                -builder.turning[k],
                builder.radial[k],
            )
            .map_err(|_| BuildError::Geometry("degenerate meridian frame"))
        };
        match *seg {
            Mer::Line { a, b } => {
                let (start, end) = (self.at(a, k), self.at(b, k));
                let line = Line::new(start, end - start)
                    .map_err(|_| BuildError::Geometry("degenerate meridian line"))?;
                let span = EdgeSpan::Bounded {
                    range: (0.0, (end - start).norm()),
                    vertices: [from, to],
                };
                Ok((
                    self.edge(BrepCurve::Line(line), span, source),
                    Sense::Forward,
                ))
            }
            Mer::Arc {
                center,
                radius,
                ccw,
                start,
                sweep,
                ..
            } => {
                let circle = Circle::new(in_plane(self, center)?, radius)
                    .map_err(|_| BuildError::Geometry("degenerate meridian arc"))?;
                let (low, vertices, sense) = if ccw {
                    (start, [from, to], Sense::Forward)
                } else {
                    (
                        (start - sweep).rem_euclid(FULL_TURN),
                        [to, from],
                        Sense::Reversed,
                    )
                };
                let span = EdgeSpan::Bounded {
                    range: (low, low + sweep),
                    vertices,
                };
                Ok((self.edge(BrepCurve::Circle(circle), span, source), sense))
            }
            Mer::Circle {
                center,
                radius,
                ccw,
            } => {
                let circle = Circle::new(in_plane(self, center)?, radius)
                    .map_err(|_| BuildError::Geometry("degenerate meridian circle"))?;
                let sense = if ccw { Sense::Forward } else { Sense::Reversed };
                Ok((
                    self.edge(BrepCurve::Circle(circle), EdgeSpan::Ring, source),
                    sense,
                ))
            }
        }
    }

    /// A partial turn of `angle`: swept faces bounded by swept arcs and by
    /// the profile's copies in the two meridian planes, and the two caps.
    fn partial(
        &mut self,
        loops: &[Vec<Mer>],
        orders: &[LoopOrder],
        angle: f64,
    ) -> Result<(), BuildError> {
        let mut faces = Vec::new();
        let mut start_cap = Vec::with_capacity(loops.len());
        let mut end_cap = Vec::with_capacity(loops.len());
        for (segs, order) in loops.iter().zip(orders) {
            let count = segs.len();
            let mut corners: Vec<Corner> = Vec::with_capacity(count);
            for (index, seg) in segs.iter().enumerate() {
                let Some((a, _)) = seg.ends() else { continue };
                corners.push(if a.x > 0.0 {
                    let vertices = [self.vertex(self.at(a, 0)), self.vertex(self.at(a, 1))];
                    let circle = self.swept_circle(a)?;
                    let span = EdgeSpan::Bounded {
                        range: (0.0, angle),
                        vertices,
                    };
                    Corner {
                        vertices,
                        arc: Some(self.edge(circle, span, order.lateral(index, 0))),
                    }
                } else {
                    let vertex = self.vertex(self.at(a, 0));
                    Corner {
                        vertices: [vertex; 2],
                        arc: None,
                    }
                });
            }
            let mut start_uses = Vec::with_capacity(count);
            let mut end_uses = Vec::with_capacity(count);
            for (index, seg) in segs.iter().enumerate() {
                // A whole circle has no corner; the indices are then unused.
                let (from, to) = match corners.len() {
                    0 => ([VertexIx(0); 2], [VertexIx(0); 2]),
                    _ => (
                        corners[index].vertices,
                        corners[(index + 1) % count].vertices,
                    ),
                };
                let (start_edge, sense) =
                    self.meridian_edge(seg, 0, from[0], to[0], order.start(index))?;
                // A stretch of the axis is one edge shared by both caps.
                let end_edge = if seg.on_axis() {
                    self.lineage.edges[start_edge.0].push(order.end(index));
                    start_edge
                } else {
                    self.meridian_edge(seg, 1, from[1], to[1], order.end(index))?
                        .0
                };
                start_uses.push(use_of(start_edge, sense));
                end_uses.push(use_of(end_edge, sense.flipped()));
                let Some((surface, face_sense)) = self.swept_surface(seg)? else {
                    continue;
                };
                let bounds = if seg.ends().is_none() {
                    vec![
                        vec![use_of(end_edge, sense)],
                        vec![use_of(start_edge, sense.flipped())],
                    ]
                } else {
                    let mut uses = Vec::with_capacity(4);
                    if let Some(arc) = corners[index].arc {
                        uses.push(use_of(arc, Sense::Forward));
                    }
                    uses.push(use_of(end_edge, sense));
                    if let Some(arc) = corners[(index + 1) % count].arc {
                        uses.push(use_of(arc, Sense::Reversed));
                    }
                    uses.push(use_of(start_edge, sense.flipped()));
                    vec![uses]
                };
                faces.push(self.face(order.side(index, 0), surface, face_sense, bounds));
            }
            // Seen from outside, the end cap shows the profile mirrored.
            end_uses.reverse();
            start_cap.push(start_uses);
            end_cap.push(end_uses);
        }
        let cap = |builder: &Builder, k: usize| {
            Frame::new(
                builder.frame.origin(),
                builder.turning[k],
                builder.radial[k],
            )
            .map(|frame| BrepSurface::Plane(Plane::new(frame)))
            .map_err(|_| BuildError::Geometry("degenerate cap plane"))
        };
        let start_plane = cap(self, 0)?;
        let start_plane = self.surface(start_plane);
        let end_plane = cap(self, 1)?;
        let end_plane = self.surface(end_plane);
        // Material lies ahead of the start plane and behind the end plane.
        faces.push(self.face(
            FaceSource::StartCap,
            start_plane,
            Sense::Reversed,
            start_cap,
        ));
        faces.push(self.face(FaceSource::EndCap, end_plane, Sense::Forward, end_cap));
        self.brep.solids.push(BrepSolid {
            outer: BrepShell { faces },
            cavities: Vec::new(),
        });
        Ok(())
    }
}
