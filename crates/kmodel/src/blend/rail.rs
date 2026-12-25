//! A blended edge as a section carried by a rigid motion.
//!
//! A straight edge is swept by a translation, a circular one by a rotation
//! about its axis. The blend's cross-section is the same all along the edge
//! exactly when both neighbouring faces are carried into themselves by that
//! motion: for a translation planes and cylinders parallel to the edge, for
//! a rotation planes across the axis, coaxial cylinders, cones and tori, and
//! spheres centred on the axis. The faces' traces in the section are then
//! lines and circles ([`super::section`]), the blend's face is swept by a
//! line or a circle and lies on one of the same five carriers. Any other
//! neighbour is refused.

use kcore::math::{atan2, sincos};
use kgeom::curve::{Circle, Curve, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::{Point2, Point3, Vec2, Vec3};
use ktopo::entity::Sense;

use super::section::{NoSection, Piece, Section, Size, Trace, solve};
use super::{ALIGNED, BlendDomain, BlendError, MIN_BEND};
use crate::brep::{Brep, BrepCurve, BrepSurface, EdgeIx, EdgeSpan, VertexIx};
use crate::build::BuildError;
use crate::geom::Surface;
use crate::numeric::{EPS_OFF, EPS_ON};

/// The rigid motion sweeping a section, by the edge's own parameter.
#[derive(Debug, Clone, Copy)]
pub(super) enum Motion {
    /// Translation along `dir`; section coordinates are along `x`, `y`.
    Slide {
        origin: Point3,
        dir: Vec3,
        x: Vec3,
        y: Vec3,
    },
    /// Rotation about the frame's z; section coordinates are the distance
    /// from the axis and the height along it.
    Turn { frame: Frame },
}

impl Motion {
    pub(super) fn at(&self, t: f64, p: Point2) -> Point3 {
        match self {
            Motion::Slide { origin, dir, x, y } => *origin + *dir * t + *x * p.x + *y * p.y,
            Motion::Turn { frame } => {
                let (sin, cos) = sincos(t);
                frame.origin() + (frame.x() * cos + frame.y() * sin) * p.x + frame.z() * p.y
            }
        }
    }

    /// A section direction in space at `t`. Not the difference of two points:
    /// far from the origin that loses digits, and a fillet solved with such
    /// directions misses its faces by enough to split the contact in two.
    pub(super) fn lift(&self, t: f64, v: Vec2) -> Vec3 {
        match self {
            Motion::Slide { x, y, .. } => *x * v.x + *y * v.y,
            Motion::Turn { frame } => {
                let (sin, cos) = sincos(t);
                (frame.x() * cos + frame.y() * sin) * v.x + frame.z() * v.y
            }
        }
    }

    /// Unit direction of travel at `t`.
    pub(super) fn tangent(&self, t: f64) -> Vec3 {
        match self {
            Motion::Slide { dir, .. } => *dir,
            Motion::Turn { frame } => {
                let (sin, cos) = sincos(t);
                frame.y() * cos - frame.x() * sin
            }
        }
    }

    /// Section coordinates of a direction at `t`.
    fn flat(&self, t: f64, v: Vec3) -> Vec2 {
        Vec2::new(
            v.dot(self.lift(t, Vec2::new(1.0, 0.0))),
            v.dot(self.lift(t, Vec2::new(0.0, 1.0))),
        )
    }

    /// Whether a section point is fixed by the motion.
    pub(super) fn fixes(&self, p: Point2) -> bool {
        matches!(self, Motion::Turn { .. }) && p.x == 0.0
    }

    /// Distance travelled by the section point farthest out per unit of `t`.
    pub(super) fn speed(&self, section: &Section) -> f64 {
        match self {
            Motion::Slide { .. } => 1.0,
            Motion::Turn { .. } => section
                .samples()
                .iter()
                .fold(0.0, |most: f64, p| most.max(p.x)),
        }
    }

    /// The curve a section point runs along; the edge's parameter is its
    /// parameter.
    pub(super) fn path(&self, p: Point2) -> Option<BrepCurve> {
        match self {
            Motion::Slide { dir, .. } => {
                Some(BrepCurve::Line(Line::new(self.at(0.0, p), *dir).ok()?))
            }
            Motion::Turn { frame } => {
                let level = frame.with_origin(frame.origin() + frame.z() * p.y);
                Some(BrepCurve::Circle(Circle::new(level, p.x).ok()?))
            }
        }
    }

    /// The curve and parameter range of a section segment at `t`, running
    /// from its start to its end.
    pub(super) fn across(&self, t: f64, piece: &Piece) -> Option<(BrepCurve, (f64, f64))> {
        let (from, to) = (self.at(t, piece.from), self.at(t, piece.to));
        match piece.round {
            None => {
                let line = Line::new(from, to - from).ok()?;
                Some((BrepCurve::Line(line), (0.0, (to - from).norm())))
            }
            Some((center, radius, ccw)) => {
                let normal = self
                    .lift(t, Vec2::new(1.0, 0.0))
                    .cross(self.lift(t, Vec2::new(0.0, 1.0)));
                let normal = if ccw { normal } else { -normal };
                let frame = Frame::new(
                    self.at(t, center),
                    normal,
                    self.lift(t, piece.from - center),
                )
                .ok()?;
                let circle = Circle::new(frame, radius).ok()?;
                Some((BrepCurve::Circle(circle), (0.0, piece.angle())))
            }
        }
    }

    /// The surface swept by a section segment.
    pub(super) fn swept(&self, piece: &Piece) -> Result<BrepSurface, BuildError> {
        let bad = |_| BuildError::Geometry("degenerate blend surface");
        let along = piece.to - piece.from;
        Ok(match (self, piece.round) {
            (Motion::Slide { dir, .. }, None) => {
                let across = self.lift(0.0, along);
                BrepSurface::Plane(Plane::new(
                    Frame::new(self.at(0.0, piece.from), dir.cross(across), *dir).map_err(bad)?,
                ))
            }
            (Motion::Slide { dir, .. }, Some((center, radius, _))) => {
                let x = self.lift(0.0, piece.from - center);
                let frame = Frame::new(self.at(0.0, center), *dir, x).map_err(bad)?;
                BrepSurface::Cylinder(Cylinder::new(frame, radius).map_err(bad)?)
            }
            (Motion::Turn { frame }, None) => {
                let level = |h: f64| frame.with_origin(frame.origin() + frame.z() * h);
                let length = along.norm();
                if along.y.abs() <= ALIGNED * length {
                    BrepSurface::Plane(Plane::new(level(piece.from.y)))
                } else if along.x.abs() <= ALIGNED * length {
                    BrepSurface::Cylinder(Cylinder::new(*frame, piece.from.x).map_err(bad)?)
                } else if piece.from.x == 0.0 || piece.to.x == 0.0 {
                    return Err(BuildError::ConeApex { loop_index: 0 });
                } else {
                    // The carrier's axis points the way the cone widens.
                    let up = along.x * along.y > 0.0;
                    let axis = if up { frame.z() } else { -frame.z() };
                    let placed =
                        Frame::new(level(piece.from.y).origin(), axis, frame.x()).map_err(bad)?;
                    let half_angle = atan2(along.x.abs(), along.y.abs());
                    BrepSurface::Cone(Cone::new(placed, piece.from.x, half_angle).map_err(bad)?)
                }
            }
            (Motion::Turn { frame }, Some((center, radius, _))) => {
                let placed = frame.with_origin(frame.origin() + frame.z() * center.y);
                if center.x == 0.0 {
                    BrepSurface::Sphere(Sphere::new(placed, radius).map_err(bad)?)
                } else {
                    BrepSurface::Torus(
                        Torus::new(placed, center.x, radius)
                            .map_err(|_| BuildError::SpindleTorus { loop_index: 0 })?,
                    )
                }
            }
        })
    }

    /// How a face carried into itself by the motion leaves the corner.
    fn trace(&self, surface: &Surface, corner: Point2, leave: Vec2) -> Option<Trace> {
        let circle = |center: Point2, radius: f64| Trace::Circle {
            center,
            radius,
            ccw: (corner - center).cross(leave) > 0.0,
        };
        match self {
            Motion::Slide { origin, dir, x, y } => match surface {
                Surface::Plane(f) => (f.z.dot(*dir).abs() <= ALIGNED).then_some(Trace::Line),
                Surface::Cyl(f, radius) => {
                    let to = f.o - *origin;
                    (f.z.cross(*dir).norm() <= ALIGNED)
                        .then(|| circle(Vec2::new(to.dot(*x), to.dot(*y)), *radius))
                }
                _ => None,
            },
            Motion::Turn { frame } => {
                let axis = frame.z();
                let to = |o: Point3| {
                    let offset = o - frame.origin();
                    let height = offset.dot(axis);
                    ((offset - axis * height).norm(), height)
                };
                let slack = ALIGNED * (1.0 + corner.x);
                let along = |z: Vec3| z.cross(axis).norm() <= ALIGNED;
                match surface {
                    Surface::Plane(f) => along(f.z).then_some(Trace::Line),
                    Surface::Cyl(f, _) => (along(f.z) && to(f.o).0 <= slack).then_some(Trace::Line),
                    Surface::Cone(c) => {
                        (along(c.f.z) && to(c.f.o).0 <= slack).then_some(Trace::Line)
                    }
                    Surface::Sphere(f, radius) => {
                        let (off, height) = to(f.o);
                        (off <= slack).then(|| circle(Vec2::new(0.0, height), *radius))
                    }
                    Surface::Torus(f, major, minor) => {
                        let (off, height) = to(f.o);
                        (along(f.z) && off <= slack)
                            .then(|| circle(Vec2::new(*major, height), *minor))
                    }
                }
            }
        }
    }
}

/// One edge to blend, with its section solved.
#[derive(Debug, Clone)]
pub(super) struct Rail {
    /// The edge to name in a refusal.
    pub(super) edge: EdgeIx,
    /// The edge itself, in the solid being blended.
    pub(super) at: EdgeIx,
    pub(super) motion: Motion,
    /// Parameter range and end vertices; `None` for a whole circle.
    pub(super) span: Option<((f64, f64), [VertexIx; 2])>,
    /// The two neighbouring faces, in the order of the section's strips.
    pub(super) faces: [usize; 2],
    pub(super) section: Section,
    /// Whether material fills the wedge (the blend removes material).
    pub(super) convex: bool,
}

impl Rail {
    /// Unit direction in which the edge leaves its end `end`, pointing out
    /// of the edge.
    pub(super) fn outgoing(&self, end: usize) -> Option<Vec3> {
        let ((start, stop), _) = self.span?;
        Some(if end == 0 {
            -self.motion.tangent(start)
        } else {
            self.motion.tangent(stop)
        })
    }
}

/// Outward normal of the solid on `face` at `point`.
pub(super) fn outward(brep: &Brep, face: usize, point: Point3) -> Option<Vec3> {
    let face = brep.faces.get(face)?;
    let natural = Surface::of(brep.surfaces.get(face.surface.0)?)?.normal_at(point);
    Some(match face.sense {
        Sense::Forward => natural,
        Sense::Reversed => -natural,
    })
}

/// The two faces using `edge`, each with whether its loop runs along it.
fn sides(brep: &Brep, edge: EdgeIx) -> Option<[(usize, bool); 2]> {
    let mut found = Vec::with_capacity(2);
    for (face, data) in brep.faces.iter().enumerate() {
        for use_ in data.loops.iter().flat_map(|lp| lp.uses.iter()) {
            if use_.edge == edge {
                found.push((face, use_.sense == Sense::Forward));
            }
        }
    }
    match found[..] {
        [a, b] if a.0 != b.0 => Some([a, b]),
        _ => None,
    }
}

/// Snap section points and centres that lie on the axis to it, and refuse
/// those that lie beyond it or too near to tell.
fn settle(section: &mut Section) -> Result<(), BuildError> {
    let place = |p: &mut Point2| {
        if p.x.abs() <= 0.1 * EPS_ON {
            p.x = 0.0;
            Ok(())
        } else if p.x < 0.0 {
            Err(BuildError::CrossesAxis)
        } else if p.x <= EPS_OFF {
            Err(BuildError::AxisContact { loop_index: 0 })
        } else {
            Ok(())
        }
    };
    for piece in &mut section.strips {
        place(&mut piece.to)?;
    }
    place(&mut section.blend.from)?;
    place(&mut section.blend.to)?;
    if let Some((center, ..)) = &mut section.blend.round {
        place(center)?;
    }
    Ok(())
}

/// Read `edge` of `brep` and solve its section; refusals name `report`. With
/// a `reference`, the size's first number belongs to the neighbour it names.
pub(super) fn rail(
    brep: &Brep,
    edge: EdgeIx,
    report: EdgeIx,
    size: Size,
    reference: Option<&[usize]>,
) -> Result<Rail, BlendError> {
    let refuse = |reason| BlendError::OutsideDomain {
        edge: report,
        reason,
    };
    let data = brep.edges.get(edge.0).ok_or(BlendError::InvalidIndex)?;
    let curve = brep
        .curves
        .get(data.curve.0)
        .ok_or(BlendError::InvalidIndex)?;
    let mut sides = sides(brep, edge).ok_or(BlendError::InvalidIndex)?;
    if let Some(reference) = reference {
        match sides.map(|(face, _)| reference.contains(&face)) {
            [true, false] => {}
            [false, true] => sides.reverse(),
            _ => return Err(BlendError::ReferenceFace { edge: report }),
        }
    }
    let span = match data.span {
        EdgeSpan::Bounded { range, vertices } => Some((range, vertices)),
        EdgeSpan::Ring => None,
    };
    let middle = span.map_or(0.0, |((a, b), _)| 0.5 * (a + b));
    let (along, point) = match (curve, span) {
        (BrepCurve::Line(line), Some(_)) => (line.dir(), line.eval(middle)),
        (BrepCurve::Circle(circle), _) => (
            Motion::Turn {
                frame: *circle.frame(),
            }
            .tangent(middle),
            circle.eval(middle),
        ),
        _ => return Err(refuse(BlendDomain::Carrier)),
    };
    let mut normals = [Vec3::new(0.0, 0.0, 0.0); 2];
    let mut leave = normals;
    for (index, (face, forward)) in sides.into_iter().enumerate() {
        let normal = outward(brep, face, point).ok_or(BlendError::InvalidIndex)?;
        // With the outward normal toward the viewer the face lies on the
        // left of its loop.
        let travel = if forward { along } else { -along };
        normals[index] = normal;
        leave[index] = normal
            .cross(travel)
            .normalized()
            .ok_or(refuse(BlendDomain::Faces))?;
    }
    let (motion, corner) = match curve {
        BrepCurve::Line(line) => (
            Motion::Slide {
                origin: line.origin(),
                dir: along,
                x: leave[0],
                y: along.cross(leave[0]),
            },
            Vec2::new(0.0, 0.0),
        ),
        BrepCurve::Circle(circle) => (
            Motion::Turn {
                frame: *circle.frame(),
            },
            Vec2::new(circle.radius(), 0.0),
        ),
        _ => return Err(refuse(BlendDomain::Carrier)),
    };
    let leaves = leave.map(|v| motion.flat(middle, v));
    let mut traces = [Trace::Line; 2];
    for (index, (face, _)) in sides.into_iter().enumerate() {
        let surface = Surface::of(&brep.surfaces[brep.faces[face].surface.0])
            .ok_or(BlendError::InvalidIndex)?;
        traces[index] = motion
            .trace(&surface, corner, leaves[index])
            .ok_or(refuse(BlendDomain::Faces))?;
    }
    let cos = leave[0].dot(leave[1]);
    let (_, bend) = sincos(MIN_BEND);
    if cos > bend {
        return Err(refuse(BlendDomain::Sharp));
    }
    // Material fills the wedge when each face falls away below the other.
    let below = [leave[0].dot(normals[1]), leave[1].dot(normals[0])];
    if cos < -bend || below[0] * below[1] <= 0.0 {
        return Err(refuse(BlendDomain::Smooth));
    }
    let mut section = solve(corner, leaves, traces, size).map_err(|why| match why {
        NoSection::Size => BlendError::InvalidSize,
        NoSection::TooLarge => BlendError::Interference { edge: report },
    })?;
    if matches!(motion, Motion::Turn { .. }) {
        settle(&mut section).map_err(|error| BlendError::Tool {
            edge: report,
            error,
        })?;
    }
    Ok(Rail {
        edge: report,
        at: edge,
        motion,
        span,
        faces: sides.map(|(face, _)| face),
        section,
        convex: below[0] < 0.0,
    })
}
