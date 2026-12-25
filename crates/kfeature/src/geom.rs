//! Facade geometry reads and small rigid-motion helpers.
//!
//! Everything here reaches the model through `kernel::Part` read views and
//! `evaluate_surface`; no lower-layer crate is used.

use kernel::{
    AnalyticCurve, AnalyticSurface, BodyBoundsOutcome, BodyBoundsRequest, BodyId, FaceId, Frame,
    Part, Point3, Sense, SurfaceDerivativeOrder, SurfaceEvaluationRequest, Vec3, VertexId,
};

/// Supporting-surface class key of facade planes.
pub const PLANE_CLASS: &str = "kernel.surface.plane.v1";
/// Supporting-surface class key of facade cylinders.
pub const CYLINDER_CLASS: &str = "kernel.surface.cylinder.v1";
/// Supporting-surface class key of facade cones.
pub const CONE_CLASS: &str = "kernel.surface.cone.v1";

/// Why a geometric query could not be answered.
#[derive(Debug, Clone, PartialEq)]
pub enum GeomError {
    /// A facade read or evaluation failed.
    Kernel(kernel::Error),
    /// The face has no finite parameter domain.
    MissingDomain,
    /// The face's supporting surface class is not handled by this query.
    UnsupportedSurface(String),
    /// A derived direction or radius was degenerate.
    Degenerate,
}

impl From<kernel::Error> for GeomError {
    fn from(error: kernel::Error) -> Self {
        GeomError::Kernel(error)
    }
}

/// Supporting surface of one face with its outward orientation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Support {
    /// Plane through `point` with unit outward `normal`.
    Plane {
        /// Point on the plane.
        point: Point3,
        /// Unit outward normal (face sense applied).
        normal: Vec3,
    },
    /// Cylinder with axis line and radius.
    Cylinder {
        /// Point on the axis.
        axis_point: Point3,
        /// Unit axis direction (surface `v` direction).
        axis: Vec3,
        /// Radius.
        radius: f64,
    },
    /// Cone about an axis line: radius `radius` in the plane through
    /// `axis_point` perpendicular to the axis, widening along `axis` at
    /// `half_angle` (radians, strictly between zero and a right angle).
    Cone {
        /// Point on the axis where the cross-section radius is `radius`.
        axis_point: Point3,
        /// Unit axis direction the cone widens toward.
        axis: Vec3,
        /// Cross-section radius at `axis_point`.
        radius: f64,
        /// Angle between the axis and the rulings.
        half_angle: f64,
    },
    /// Sphere.
    Sphere {
        /// Center.
        center: Point3,
        /// Radius.
        radius: f64,
    },
    /// Ring torus about an axis line.
    Torus {
        /// Center (on the axis, in the spine circle's plane).
        center: Point3,
        /// Unit axis direction.
        axis: Vec3,
        /// Distance from the axis to the tube center.
        major_radius: f64,
        /// Tube radius.
        minor_radius: f64,
    },
}

impl Support {
    /// Largest coordinate magnitude of the support's defining data, used to
    /// scale tolerances.
    pub fn scale(self) -> f64 {
        let (p, extra) = match self {
            Support::Plane { point, .. } => (point, 0.0),
            Support::Cylinder {
                axis_point, radius, ..
            }
            | Support::Cone {
                axis_point, radius, ..
            } => (axis_point, radius),
            Support::Sphere { center, radius } => (center, radius),
            Support::Torus {
                center,
                major_radius,
                minor_radius,
                ..
            } => (center, major_radius + minor_radius),
        };
        p.x.abs().max(p.y.abs()).max(p.z.abs()) + extra
    }
}

/// Linear scale used for relative tolerances.
pub fn tolerance(scale: f64) -> f64 {
    1e-9 * (1.0 + scale.abs())
}

fn evaluate(
    part: &Part<'_>,
    face: &FaceId,
    uv: [f64; 2],
    order: SurfaceDerivativeOrder,
) -> Result<kernel::SurfaceDerivs, GeomError> {
    let view = part.face(face.clone())?;
    let evaluation = part
        .evaluate_surface(SurfaceEvaluationRequest::new(view.surface(), uv, order))?
        .into_result()?;
    Ok(evaluation.derivatives())
}

/// Supporting surface of a plane or cylinder face.
///
/// Reads the surface's analytic definition when the facade exposes one
/// (authored and Boolean-created surfaces alike), else evaluates the
/// surface at the face's domain center.
pub fn face_support(part: &Part<'_>, face: &FaceId) -> Result<Support, GeomError> {
    let view = part.face(face.clone())?;
    let surface = part.surface(view.surface())?;
    match surface.analytic() {
        Some(AnalyticSurface::Plane { frame }) => {
            let normal = if view.sense() == Sense::Reversed {
                -frame.z()
            } else {
                frame.z()
            };
            return Ok(Support::Plane {
                point: frame.origin(),
                normal,
            });
        }
        Some(AnalyticSurface::Cylinder { frame, radius }) if radius > 0.0 => {
            return Ok(Support::Cylinder {
                axis_point: frame.origin(),
                axis: frame.z(),
                radius,
            });
        }
        Some(AnalyticSurface::Cone {
            frame,
            radius,
            half_angle,
        }) if radius > 0.0 => {
            return Ok(Support::Cone {
                axis_point: frame.origin(),
                axis: frame.z(),
                radius,
                half_angle,
            });
        }
        Some(AnalyticSurface::Sphere { frame, radius }) if radius > 0.0 => {
            return Ok(Support::Sphere {
                center: frame.origin(),
                radius,
            });
        }
        Some(AnalyticSurface::Torus {
            frame,
            major_radius,
            minor_radius,
        }) if minor_radius > 0.0 => {
            return Ok(Support::Torus {
                center: frame.origin(),
                axis: frame.z(),
                major_radius,
                minor_radius,
            });
        }
        _ => {}
    }
    let class = surface.class_key().as_str();
    let domain = view.domain().ok_or(GeomError::MissingDomain)?;
    match class {
        PLANE_CLASS => {
            let d = evaluate(part, face, domain.center(), SurfaceDerivativeOrder::First)?;
            let mut normal = d.du.cross(d.dv).normalized().ok_or(GeomError::Degenerate)?;
            if view.sense() == Sense::Reversed {
                normal = -normal;
            }
            Ok(Support::Plane { point: d.p, normal })
        }
        CYLINDER_CLASS => {
            let d = evaluate(part, face, domain.center(), SurfaceDerivativeOrder::Second)?;
            let radius = d.duu.norm();
            let axis = d.dv.normalized().ok_or(GeomError::Degenerate)?;
            if radius <= 0.0 || radius.is_nan() {
                return Err(GeomError::Degenerate);
            }
            Ok(Support::Cylinder {
                axis_point: d.p + d.duu,
                axis,
                radius,
            })
        }
        other => Err(GeomError::UnsupportedSurface(other.to_owned())),
    }
}

/// The surface point at a face's parameter-domain center.
pub fn face_point(part: &Part<'_>, face: &FaceId) -> Result<Point3, GeomError> {
    let view = part.face(face.clone())?;
    let domain = view.domain().ok_or(GeomError::MissingDomain)?;
    Ok(evaluate(
        part,
        face,
        domain.center(),
        SurfaceDerivativeOrder::Position,
    )?
    .p)
}

/// Distinct vertices bounding a face, in loop/fin order.
pub fn face_vertices(part: &Part<'_>, face: &FaceId) -> Result<Vec<VertexId>, GeomError> {
    let view = part.face(face.clone())?;
    let mut out: Vec<VertexId> = Vec::new();
    for loop_id in view.loops() {
        for fin_id in part.loop_(loop_id)?.fins() {
            if let Some(vertex) = part.fin(fin_id)?.tail()?
                && !out.contains(&vertex)
            {
                out.push(vertex);
            }
        }
    }
    Ok(out)
}

/// Positions of a face's vertices.
pub fn face_vertex_positions(part: &Part<'_>, face: &FaceId) -> Result<Vec<Point3>, GeomError> {
    face_vertices(part, face)?
        .into_iter()
        .map(|vertex| Ok(part.vertex(vertex)?.position()?))
        .collect()
}

/// Deterministic geometric sort key of a face: its lexicographically
/// smallest vertex, or the surface point at its domain center when it has
/// no vertices, or the smallest center of its circular and elliptic edges
/// when the facade does not know a domain.
pub fn face_sort_key(part: &Part<'_>, face: &FaceId) -> Result<[f64; 3], GeomError> {
    let positions = face_vertex_positions(part, face)?;
    let key = positions
        .iter()
        .map(|p| [p.x, p.y, p.z])
        .min_by(lexicographic);
    if let Some(key) = key {
        return Ok(key);
    }
    let view = part.face(face.clone())?;
    if view.domain().is_some() {
        let p = face_point(part, face)?;
        return Ok([p.x, p.y, p.z]);
    }
    let mut centers: Vec<[f64; 3]> = Vec::new();
    for boundary in view.loops() {
        for fin in part.loop_(boundary)?.fins() {
            let edge = part.edge(part.fin(fin)?.edge())?;
            let Some(curve) = edge.curve() else { continue };
            if let Some(
                AnalyticCurve::Circle { frame, .. } | AnalyticCurve::Ellipse { frame, .. },
            ) = part.curve(curve)?.analytic()
            {
                centers.push(frame.origin().to_array());
            }
        }
    }
    (centers.into_iter().min_by(lexicographic)).ok_or(GeomError::MissingDomain)
}

/// Total lexicographic order on coordinate triples (`total_cmp`).
pub fn lexicographic(a: &[f64; 3], b: &[f64; 3]) -> core::cmp::Ordering {
    a[0].total_cmp(&b[0])
        .then(a[1].total_cmp(&b[1]))
        .then(a[2].total_cmp(&b[2]))
}

/// Conservative interval of `dot(p - origin, direction)` over a body made of
/// plane, cylinder, cone, sphere, and torus faces.
///
/// Planes use the corners of their conservative parameter box; cylinders and
/// cones the end cross-sections of their parameter box (center widened by
/// the radius); spheres and tori their bounding sphere. Other surface
/// classes are reported as unsupported. When the facade does not know the
/// parameter box of a face, the interval is that of its own bounds of the
/// body.
pub fn body_extent(
    part: &Part<'_>,
    body: &BodyId,
    origin: Point3,
    direction: Vec3,
) -> Result<(f64, f64), GeomError> {
    match extent_of_faces(part, body, origin, direction) {
        Err(GeomError::MissingDomain) => {
            let frame = Frame::from_z(origin, direction).map_err(|_| GeomError::Degenerate)?;
            let request = BodyBoundsRequest::new(body.clone()).in_frame(frame);
            match part.body_bounds(request)?.into_result()? {
                BodyBoundsOutcome::Bounded(bounds) => Ok((bounds.min().z, bounds.max().z)),
                _ => Err(GeomError::MissingDomain),
            }
        }
        known => known,
    }
}

fn extent_of_faces(
    part: &Part<'_>,
    body: &BodyId,
    origin: Point3,
    direction: Vec3,
) -> Result<(f64, f64), GeomError> {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    let mut include = |p: Point3, pad: f64| {
        let t = (p - origin).dot(direction);
        lo = lo.min(t - pad);
        hi = hi.max(t + pad);
    };
    for face in part.body(body.clone())?.faces()? {
        let view = part.face(face.clone())?;
        let surface = part.surface(view.surface())?;
        match surface.analytic() {
            Some(AnalyticSurface::Sphere { frame, radius }) => {
                include(frame.origin(), radius.abs());
                continue;
            }
            Some(AnalyticSurface::Torus {
                frame,
                major_radius,
                minor_radius,
            }) => {
                include(frame.origin(), major_radius.abs() + minor_radius.abs());
                continue;
            }
            _ => {}
        }
        let class = surface.class_key().as_str();
        let domain = view.domain().ok_or(GeomError::MissingDomain)?;
        let (u, v) = (domain.u(), domain.v());
        match class {
            PLANE_CLASS => {
                for uv in [[u.lo, v.lo], [u.lo, v.hi], [u.hi, v.lo], [u.hi, v.hi]] {
                    include(
                        evaluate(part, &face, uv, SurfaceDerivativeOrder::Position)?.p,
                        0.0,
                    );
                }
            }
            // A cone face between two cross-sections lies in the convex
            // hull of their circles, like a cylinder's.
            CYLINDER_CLASS | CONE_CLASS => {
                for v_end in [v.lo, v.hi] {
                    let d = evaluate(
                        part,
                        &face,
                        [u.lerp(0.5), v_end],
                        SurfaceDerivativeOrder::Second,
                    )?;
                    include(d.p + d.duu, d.duu.norm());
                }
            }
            other => return Err(GeomError::UnsupportedSurface(other.to_owned())),
        }
    }
    if lo.is_finite() && hi.is_finite() {
        Ok((lo, hi))
    } else {
        Err(GeomError::Degenerate)
    }
}

/// `local` read in the coordinates of `base`: the frame whose origin and
/// axes are `local`'s, mapped from `base`-local to model space.
pub fn compose_frames(base: &Frame, local: &Frame) -> Option<Frame> {
    let dir = |v: Vec3| base.x() * v.x + base.y() * v.y + base.z() * v.z;
    let o = local.origin();
    Frame::new(base.point_at(o.x, o.y, o.z), dir(local.z()), dir(local.x())).ok()
}

/// Rigid motion `p -> R p + t` with a row-major rotation matrix.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rigid {
    rows: [Vec3; 3],
    translation: Vec3,
}

impl Rigid {
    /// Identity motion.
    pub const fn identity() -> Rigid {
        Rigid {
            rows: [
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            ],
            translation: Vec3::new(0.0, 0.0, 0.0),
        }
    }

    /// Pure translation.
    pub const fn translation(t: Vec3) -> Rigid {
        let mut rigid = Rigid::identity();
        rigid.translation = t;
        rigid
    }

    /// Rotation by `angle` about the unit `axis` through `center`
    /// (Rodrigues' formula with deterministic `kcore::math::sincos`).
    pub fn rotation(center: Point3, axis: Vec3, angle: f64) -> Rigid {
        let (s, c) = kcore::math::sincos(angle);
        let (x, y, z) = (axis.x, axis.y, axis.z);
        let k = 1.0 - c;
        let rows = [
            Vec3::new(c + x * x * k, x * y * k - z * s, x * z * k + y * s),
            Vec3::new(y * x * k + z * s, c + y * y * k, y * z * k - x * s),
            Vec3::new(z * x * k - y * s, z * y * k + x * s, c + z * z * k),
        ];
        let rotated_center = Vec3::new(
            rows[0].dot(center),
            rows[1].dot(center),
            rows[2].dot(center),
        );
        Rigid {
            rows,
            translation: center - rotated_center,
        }
    }

    /// `self` after `first`: `p -> self(first(p))`.
    pub fn compose(self, first: Rigid) -> Rigid {
        let columns = [
            first.apply_vector(Vec3::new(1.0, 0.0, 0.0)),
            first.apply_vector(Vec3::new(0.0, 1.0, 0.0)),
            first.apply_vector(Vec3::new(0.0, 0.0, 1.0)),
        ]
        .map(|column| self.apply_vector(column));
        Rigid {
            rows: [
                Vec3::new(columns[0].x, columns[1].x, columns[2].x),
                Vec3::new(columns[0].y, columns[1].y, columns[2].y),
                Vec3::new(columns[0].z, columns[1].z, columns[2].z),
            ],
            translation: self.apply_point(first.translation),
        }
    }

    /// Rotate a vector.
    pub fn apply_vector(&self, v: Vec3) -> Vec3 {
        Vec3::new(
            self.rows[0].dot(v),
            self.rows[1].dot(v),
            self.rows[2].dot(v),
        )
    }

    /// Move a point.
    pub fn apply_point(&self, p: Point3) -> Point3 {
        self.apply_vector(p) + self.translation
    }

    /// Image of a frame under this motion.
    pub fn apply_frame(&self, frame: &Frame) -> Option<Frame> {
        Frame::new(
            self.apply_point(frame.origin()),
            self.apply_vector(frame.z()),
            self.apply_vector(frame.x()),
        )
        .ok()
    }

    /// The motion as a copy placement frame (`p -> frame.point_at(p)`).
    pub fn as_frame(&self) -> Option<Frame> {
        self.apply_frame(&Frame::world())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quarter_turn_rotation_and_composition() {
        let rotation = Rigid::rotation(
            Point3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            core::f64::consts::FRAC_PI_2,
        );
        let p = rotation.apply_point(Point3::new(2.0, 0.0, 5.0));
        assert!((p - Point3::new(1.0, 1.0, 5.0)).norm() < 1e-15);
        let moved = Rigid::translation(Vec3::new(0.0, 0.0, -5.0)).compose(rotation);
        let q = moved.apply_point(Point3::new(2.0, 0.0, 5.0));
        assert!((q - Point3::new(1.0, 1.0, 0.0)).norm() < 1e-15);
        assert_eq!(Rigid::identity().as_frame(), Some(Frame::world()));
    }
}
