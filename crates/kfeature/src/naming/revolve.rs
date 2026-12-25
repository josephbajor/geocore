//! Role assignment for faces of a revolved profile.
//!
//! `revolve_region` journals creations but no segment-to-face map, so
//! faces are matched to the profile segments that swept them in the
//! meridian half plane of the axis, `(ρ, h)` = (distance from the axis,
//! height along it):
//!
//! | segment                         | carrier matched                          |
//! |---------------------------------|------------------------------------------|
//! | line perpendicular to the axis  | plane perpendicular to the axis at `h`   |
//! | line parallel to the axis       | coaxial cylinder of radius `ρ`           |
//! | other line                      | coaxial cone through both endpoints      |
//! | arc centred on the axis         | sphere with the arc's center and radius  |
//! | other arc or whole circle       | coaxial torus with the arc's circle      |
//!
//! Segments sharing one carrier (the two shoulders of a groove on one
//! cylinder) are told apart by their endpoints off the axis: each must be
//! a vertex of the face or the circle of one of its vertex-less ring
//! edges. The planes through the axis of a partial turn are the start cap
//! (the profile plane) and the end cap (the turned plane), told apart by
//! the side of the axis an off-axis point of the face lies on.

use kernel::{AnalyticCurve, FaceId, Frame, Part, Point3, Vec3};

use super::FaceRole;
use crate::geom::{GeomError, Rigid, Support, face_vertex_positions};

/// Shape of one profile segment in the profile plane's `(x, y)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SegmentShape {
    /// Straight segment.
    Line {
        /// Start point.
        start: [f64; 2],
        /// End point.
        end: [f64; 2],
    },
    /// Circular arc (either sense).
    Arc {
        /// Start point.
        start: [f64; 2],
        /// End point.
        end: [f64; 2],
        /// Center.
        center: [f64; 2],
        /// Radius.
        radius: f64,
    },
    /// Whole circle.
    Circle {
        /// Center.
        center: [f64; 2],
        /// Radius.
        radius: f64,
    },
}

impl SegmentShape {
    /// Points that bound the coordinate extent of the segment.
    pub(crate) fn extent_points(&self) -> ([[f64; 2]; 3], f64) {
        match *self {
            SegmentShape::Line { start, end } => ([start, end, end], 0.0),
            SegmentShape::Arc {
                start,
                end,
                center,
                radius,
            } => ([start, end, center], radius),
            SegmentShape::Circle { center, radius } => ([center; 3], radius),
        }
    }
}

/// One profile segment and the role of the face it sweeps.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SweptSegment {
    /// Role given to the swept face.
    pub role: FaceRole,
    /// Segment geometry.
    pub shape: SegmentShape,
}

/// Meridian coordinates `(ρ, h)` about an axis.
#[derive(Debug, Clone, Copy)]
struct Meridian {
    origin: Point3,
    direction: Vec3,
}

impl Meridian {
    fn of(&self, p: Point3) -> [f64; 2] {
        let v = p - self.origin;
        let h = v.dot(self.direction);
        [(v - self.direction * h).norm(), h]
    }

    /// Unit direction from the axis toward `p`, if `p` is off the axis.
    fn radial(&self, p: Point3) -> Option<Vec3> {
        let v = p - self.origin;
        (v - self.direction * v.dot(self.direction)).normalized()
    }

    /// Whether a carrier with axis line `(point, axis)` is coaxial.
    fn coaxial(&self, point: Point3, axis: Vec3, tol: f64) -> bool {
        axis.dot(self.direction).abs() > 1.0 - tol && self.of(point)[0] <= tol
    }
}

/// Segment in meridian coordinates.
enum Mer {
    Line([f64; 2], [f64; 2]),
    Arc {
        ends: Option<[[f64; 2]; 2]>,
        center: [f64; 2],
        radius: f64,
    },
}

/// Revolve construction in the frame of the swept profile.
#[derive(Debug, Clone, Copy)]
pub struct RevolveGeometry<'a> {
    /// Profile segments with their roles.
    pub segments: &'a [SweptSegment],
    /// Axis points in the profile plane's `(x, y)`, directed first to
    /// second.
    pub axis: [[f64; 2]; 2],
    /// Signed partial-turn angle (right-handed about the axis), `None` for
    /// a whole turn.
    pub angle: Option<f64>,
}

/// Role of one face of a revolved profile, `None` when no segment or cap
/// matches uniquely.
pub(crate) fn revolve_role(
    part: &Part<'_>,
    face: &FaceId,
    frame: &Frame,
    support: Support,
    geometry: RevolveGeometry<'_>,
    tol: f64,
) -> Result<Option<FaceRole>, GeomError> {
    let lift = |q: [f64; 2]| frame.point_at(q[0], q[1], 0.0);
    let origin = lift(geometry.axis[0]);
    let direction = (lift(geometry.axis[1]) - origin)
        .normalized()
        .ok_or(GeomError::Degenerate)?;
    let m = Meridian { origin, direction };
    let near = |a: [f64; 2], b: [f64; 2]| (a[0] - b[0]).abs() <= tol && (a[1] - b[1]).abs() <= tol;
    let mers: Vec<(FaceRole, Mer)> = geometry
        .segments
        .iter()
        .map(|segment| {
            let mer = match segment.shape {
                SegmentShape::Line { start, end } => Mer::Line(m.of(lift(start)), m.of(lift(end))),
                SegmentShape::Arc {
                    start,
                    end,
                    center,
                    radius,
                } => Mer::Arc {
                    ends: Some([m.of(lift(start)), m.of(lift(end))]),
                    center: m.of(lift(center)),
                    radius,
                },
                SegmentShape::Circle { center, radius } => Mer::Arc {
                    ends: None,
                    center: m.of(lift(center)),
                    radius,
                },
            };
            (segment.role, mer)
        })
        .collect();
    let lines = |keep: &dyn Fn([f64; 2]) -> bool| -> Vec<(FaceRole, Option<[[f64; 2]; 2]>)> {
        mers.iter()
            .filter_map(|(role, mer)| match *mer {
                Mer::Line(a, b) if keep(a) && keep(b) && !(a[0] <= tol && b[0] <= tol) => {
                    Some((*role, Some([a, b])))
                }
                _ => None,
            })
            .collect()
    };
    let arcs = |keep: &dyn Fn([f64; 2], f64) -> bool| -> Vec<(FaceRole, Option<[[f64; 2]; 2]>)> {
        mers.iter()
            .filter_map(|(role, mer)| match *mer {
                Mer::Arc {
                    ends,
                    center,
                    radius,
                } if keep(center, radius) => Some((*role, ends)),
                _ => None,
            })
            .collect()
    };
    let candidates = match support {
        Support::Plane { point, normal } => {
            let along = normal.dot(direction);
            if along.abs() > 1.0 - tol {
                let h = (point - origin).dot(direction);
                lines(&|p| (p[1] - h).abs() <= tol)
            } else if along.abs() <= tol && (point - origin).dot(normal).abs() <= tol {
                let toward = geometry
                    .segments
                    .iter()
                    .flat_map(|segment| segment.shape.extent_points().0)
                    .map(lift)
                    .find(|p| m.of(*p)[0] > tol)
                    .and_then(|p| m.radial(p));
                return cap_role(part, face, &m, toward, geometry.angle, tol);
            } else {
                Vec::new()
            }
        }
        Support::Cylinder {
            axis_point,
            axis,
            radius,
        } if m.coaxial(axis_point, axis, tol) => lines(&|p| (p[0] - radius).abs() <= tol),
        Support::Cone {
            axis_point,
            axis,
            radius,
            half_angle,
        } if m.coaxial(axis_point, axis, tol) => {
            let (sin, cos) = kcore::math::sincos(half_angle);
            let slope = sin / cos * axis.dot(direction).signum();
            let h0 = m.of(axis_point)[1];
            let slack = tol * (1.0 + slope.abs());
            lines(&|p| (p[0] - (radius + slope * (p[1] - h0))).abs() <= slack)
        }
        Support::Sphere { center, radius } if m.of(center)[0] <= tol => {
            let c = m.of(center);
            arcs(&|center, r| near(center, [0.0, c[1]]) && (r - radius).abs() <= tol)
        }
        Support::Torus {
            center,
            axis,
            major_radius,
            minor_radius,
        } if m.coaxial(center, axis, tol) => {
            let c = m.of(center);
            arcs(&|center, r| near(center, [major_radius, c[1]]) && (r - minor_radius).abs() <= tol)
        }
        _ => Vec::new(),
    };
    let chosen: Vec<FaceRole> = if candidates.len() > 1 {
        let samples = meridian_samples(part, face, &m, tol)?;
        candidates
            .into_iter()
            .filter(|(_, ends)| {
                ends.is_some_and(|ends| {
                    ends.iter()
                        .all(|p| p[0] <= tol || samples.iter().any(|s| near(*p, *s)))
                })
            })
            .map(|(role, _)| role)
            .collect()
    } else {
        candidates.into_iter().map(|(role, _)| role).collect()
    };
    Ok(match chosen.as_slice() {
        [role] => Some(*role),
        _ => None,
    })
}

/// Start or end cap of a partial turn: the half plane an off-axis point of
/// the face lies in, against `toward`, the profile's own half plane.
fn cap_role(
    part: &Part<'_>,
    face: &FaceId,
    m: &Meridian,
    toward: Option<Vec3>,
    angle: Option<f64>,
    tol: f64,
) -> Result<Option<FaceRole>, GeomError> {
    let (Some(angle), Some(toward)) = (angle, toward) else {
        return Ok(None);
    };
    let Some(point) = face_points(part, face)?
        .into_iter()
        .find(|p| m.of(*p)[0] > tol)
    else {
        return Ok(None);
    };
    let Some(radial) = m.radial(point) else {
        return Ok(None);
    };
    let turned =
        Rigid::rotation(Point3::new(0.0, 0.0, 0.0), m.direction, angle).apply_vector(toward);
    let (d0, d1) = (radial.dot(toward), radial.dot(turned));
    Ok(if d0 > d1 + tol {
        Some(FaceRole::CapStart)
    } else if d1 > d0 + tol {
        Some(FaceRole::CapEnd)
    } else {
        None
    })
}

/// Vertex positions of a face plus the centers of its vertex-less circle
/// edges.
fn face_points(part: &Part<'_>, face: &FaceId) -> Result<Vec<Point3>, GeomError> {
    let mut points = face_vertex_positions(part, face)?;
    for (frame, _) in ring_circles(part, face)? {
        points.push(frame.origin());
    }
    Ok(points)
}

/// Frames and radii of the vertex-less circle edges bounding a face.
fn ring_circles(part: &Part<'_>, face: &FaceId) -> Result<Vec<(Frame, f64)>, GeomError> {
    let mut out = Vec::new();
    for loop_id in part.face(face.clone())?.loops() {
        for fin in part.loop_(loop_id)?.fins() {
            let edge = part.edge(part.fin(fin)?.edge())?;
            if edge.vertices().iter().any(Option::is_some) {
                continue;
            }
            let Some(curve) = edge.curve() else { continue };
            if let Some(AnalyticCurve::Circle { frame, radius }) = part.curve(curve)?.analytic() {
                out.push((frame, radius));
            }
        }
    }
    Ok(out)
}

/// Meridian points on the boundary of a face: its vertices and the
/// `(radius, height)` of its coaxial ring edges.
fn meridian_samples(
    part: &Part<'_>,
    face: &FaceId,
    m: &Meridian,
    tol: f64,
) -> Result<Vec<[f64; 2]>, GeomError> {
    let mut samples: Vec<[f64; 2]> = face_vertex_positions(part, face)?
        .into_iter()
        .map(|p| m.of(p))
        .collect();
    for (frame, radius) in ring_circles(part, face)? {
        if m.coaxial(frame.origin(), frame.z(), tol) {
            samples.push([radius, m.of(frame.origin())[1]]);
        }
    }
    Ok(samples)
}
