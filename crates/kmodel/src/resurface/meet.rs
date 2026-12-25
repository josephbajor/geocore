//! The meeting curve of two new carriers along an old edge.
//!
//! The curve is decided from the two new carriers alone. Each pair of
//! carriers is reduced, by a property of the pair rather than of a shape,
//! to the first of these configurations that applies:
//!
//! * **coaxial** — both are surfaces of revolution about one axis (planes
//!   normal to it, cylinders, cones and tori about it, spheres centred on
//!   it). Their meridians in the signed half plane `(ρ, h)` are lines and
//!   circles, and every meeting point sweeps a circle;
//! * **prismatic** — both are invariant along one direction (planes
//!   containing it, cylinders along it). Their cross sections are lines and
//!   circles, and every meeting point sweeps a line;
//! * **conical** — both are cones over one apex (a plane through a cone's
//!   apex, two cones with a common apex). Their traces on the unit sphere
//!   about the apex are circles, and every meeting point sweeps a ruling;
//! * **meridian plane** — a plane containing a torus's axis meets it in the
//!   two tube circles;
//! * **pipes** — cylinders and tori of one tube radius whose spines touch
//!   meet in a tube circle, cylinders whose axes cross in two ellipses (see
//!   [`super::pipes`]);
//! * **plane section** — a plane oblique to a cylinder meets it in an
//!   ellipse, and a plane oblique to a cone not through its apex in an
//!   ellipse when it is steeper than the rulings (`|n·z| > sin α`).
//!
//! Any other pair (cylinders with skew axes or unequal radii, a plane that
//! cuts a cone in a hyperbola or a torus obliquely, a cylinder off a
//! sphere's centre, …) meets in the components of [`super::general`]. A
//! torus against a cylinder, cone or torus in general position is refused as
//! [`ResurfaceError::NonRepresentableMeeting`].
//!
//! Each meeting point in the reduced configuration is decided by a guarded
//! gap (see [`super::section`]): crossing carriers give a transversal
//! meeting curve, touching carriers (a plane tangent to a cylinder or a
//! cone along a ruling, a cylinder tangent to a torus along a circle) the
//! tangential contact curve. Of all candidate curves the one nearest the
//! old edge is taken, and it must be certified nearer than every other. A
//! cone is met on the nappe its face lies on ([`on_faces`]).

use kcore::math::sincos;
use kgeom::curve::{Circle, Ellipse, Line};
use kgeom::frame::Frame;
use kgeom::vec::{Vec2, Vec3};

use super::carrier::{ambiguous, curve_distance, curve_eval, decide, is_zero, perp, project};
use super::pipes::pipes;
use super::section::{self, Meets, Shape};
use super::{FaceChange, ResurfaceError, general};
use crate::brep::{BrepCurve, BrepSurface, EdgeIx, FaceIx};
use crate::numeric::Side;

/// One candidate meeting curve.
#[derive(Debug, Clone)]
pub(super) struct Candidate {
    /// The curve, or why it is degenerate (a circle of zero radius).
    pub(super) curve: Result<BrepCurve, ResurfaceError>,
    /// Whether the carriers touch along it rather than cross.
    pub(super) touching: bool,
    /// Distance from the reference point (for a general component an upper
    /// bound of it).
    pub(super) distance: f64,
    /// Whether the curve passes a point where the carriers touch and it
    /// crosses another of their meeting curves.
    pub(super) crossed: bool,
}

fn coincident(edge: EdgeIx) -> ResurfaceError {
    ResurfaceError::NonRepresentableMeeting {
        edge,
        what: "the carriers of the two faces coincide",
    }
}

/// Every candidate meeting curve of carriers `a` and `b`, ranked against
/// the reference point `at` on (the image of) the old edge.
pub(super) fn candidates(
    edge: EdgeIx,
    a: &BrepSurface,
    b: &BrepSurface,
    scale: f64,
    at: Vec3,
) -> Result<Vec<Candidate>, ResurfaceError> {
    if let Some((origin, axis)) = common_axis(edge, a, b, scale, at)? {
        return coaxial(edge, [a, b], origin, axis, scale, at);
    }
    match prism_direction(a, b, scale, at)? {
        Prism::Direction(direction) => return prismatic(edge, [a, b], direction, scale, at),
        Prism::ParallelPlanes(gap) => {
            return match decide(gap, scale) {
                Side::On => Err(coincident(edge)),
                Side::Pos | Side::Neg => Ok(Vec::new()),
                Side::Ambiguous => Err(ambiguous("coincidence of parallel faces", at)),
            };
        }
        Prism::None => {}
    }
    if let Some(apex) = common_apex(a, b, scale, at)? {
        return rulings(edge, [a, b], apex, scale, at);
    }
    if let Some(circles) = meridian_plane(a, b, scale, at)? {
        return Ok(circles);
    }
    if let Some(curves) = pipes(a, b, scale, at)? {
        return Ok(curves);
    }
    if let Some(ellipse) = plane_section(edge, a, b, scale, at)? {
        return Ok(vec![ellipse]);
    }
    general::candidates(edge, a, b, at)
}

/// The [`candidates`] of two faces' new carriers that lie, next to `at`, on
/// the nappes the faces are on. Carriers that meet beyond a cone's apex only
/// leave nothing of the face there.
pub(super) fn on_faces(
    edge: EdgeIx,
    faces: [(FaceIx, &FaceChange); 2],
    scale: f64,
    at: Vec3,
) -> Result<Vec<Candidate>, ResurfaceError> {
    let mut found = candidates(edge, &faces[0].1.new, &faces[1].1.new, scale, at)?;
    for (face, change) in faces {
        let before = found.len();
        found.retain(|candidate| {
            let Ok(curve) = &candidate.curve else {
                return true;
            };
            let near = curve_eval(curve, project(curve, at)).0;
            change
                .nappe_height(near)
                .is_none_or(|height| decide(height, scale) != Side::Neg)
        });
        if before > 0 && found.is_empty() {
            return Err(ResurfaceError::ApexInFace { face });
        }
    }
    Ok(found)
}

/// The candidate nearest `at`, certified nearer than every other.
pub(super) fn choose(
    edge: EdgeIx,
    mut candidates: Vec<Candidate>,
    scale: f64,
    at: Vec3,
) -> Result<Candidate, ResurfaceError> {
    candidates.sort_by(|x, y| x.distance.total_cmp(&y.distance));
    let mut ranked = candidates.into_iter();
    let Some(best) = ranked.next() else {
        return Err(ResurfaceError::FacesNoLongerMeet { edge });
    };
    for other in ranked {
        let farther = match &other.curve {
            Ok(BrepCurve::Intersection(curve)) => general::beyond(curve, at, best.distance),
            _ => decide(other.distance - best.distance, scale) == Side::Pos,
        };
        if !farther {
            return Err(ambiguous("choice among meeting curves", at));
        }
    }
    Ok(best)
}

/// How a carrier relates to axes of revolution.
enum Revolution {
    /// A definite axis: cylinder, cone, torus.
    Axis(Vec3, Vec3),
    /// Any axis through a center: sphere.
    Center(Vec3),
    /// Any axis along a direction: plane.
    Normal(Vec3),
}

/// No point: every decision reads it as ambiguous.
const NOWHERE: Vec3 = Vec3::new(f64::NAN, f64::NAN, f64::NAN);

fn revolution(surface: &BrepSurface) -> Revolution {
    match surface {
        BrepSurface::Plane(plane) => Revolution::Normal(plane.frame().z()),
        BrepSurface::Cylinder(c) => Revolution::Axis(c.frame().origin(), c.frame().z()),
        BrepSurface::Cone(c) => Revolution::Axis(c.frame().origin(), c.frame().z()),
        BrepSurface::Torus(t) => Revolution::Axis(t.frame().origin(), t.frame().z()),
        BrepSurface::Sphere(s) => Revolution::Center(s.frame().origin()),
        // Refused by `refuse_splines` before any meeting is solved.
        BrepSurface::Spline(_) => Revolution::Center(NOWHERE),
    }
}

/// The axis both carriers revolve about, when there is one.
fn common_axis(
    edge: EdgeIx,
    a: &BrepSurface,
    b: &BrepSurface,
    scale: f64,
    at: Vec3,
) -> Result<Option<(Vec3, Vec3)>, ResurfaceError> {
    use Revolution::{Axis, Center, Normal};
    let what = "coaxiality of the meeting faces";
    Ok(match (revolution(a), revolution(b)) {
        (Axis(oa, za), Axis(ob, zb)) => {
            let deviation = za.cross(zb).norm() * scale + perp(ob - oa, za).norm();
            is_zero(deviation, scale, what, at)?.then_some((oa, za))
        }
        (Axis(o, z), Normal(n)) | (Normal(n), Axis(o, z)) => {
            is_zero(z.cross(n).norm() * scale, scale, what, at)?.then_some((o, z))
        }
        (Axis(o, z), Center(c)) | (Center(c), Axis(o, z)) => {
            is_zero(perp(c - o, z).norm(), scale, what, at)?.then_some((o, z))
        }
        (Normal(n), Center(c)) | (Center(c), Normal(n)) => Some((c, n)),
        (Center(ca), Center(cb)) => {
            if is_zero((cb - ca).norm(), scale, what, at)? {
                return Err(ResurfaceError::NonRepresentableMeeting {
                    edge,
                    what: "concentric spheres do not meet in a curve",
                });
            }
            (cb - ca).normalized().map(|z| (ca, z))
        }
        (Normal(_), Normal(_)) => None,
    })
}

/// The meridian of a carrier about the axis `(o, z)` in the signed half
/// plane: `ρ < 0` stands for the mirror image across the axis.
fn meridian(surface: &BrepSurface, o: Vec3, z: Vec3) -> Shape {
    let h = |p: Vec3| (p - o).dot(z);
    match surface {
        BrepSurface::Plane(plane) => Shape::Line {
            p: Vec2::new(0.0, h(plane.frame().origin())),
            d: Vec2::new(1.0, 0.0),
        },
        BrepSurface::Cylinder(c) => Shape::Line {
            p: Vec2::new(c.radius(), h(c.frame().origin())),
            d: Vec2::new(0.0, 1.0),
        },
        BrepSurface::Cone(c) => {
            // Both nappes: the line continues through the apex to ρ < 0.
            let (sin_a, cos_a) = sincos(c.half_angle());
            let sense = if c.frame().z().dot(z) >= 0.0 {
                1.0
            } else {
                -1.0
            };
            Shape::Line {
                p: Vec2::new(c.radius(), h(c.frame().origin())),
                d: Vec2::new(sin_a, sense * cos_a),
            }
        }
        BrepSurface::Sphere(s) => Shape::Circle {
            c: Vec2::new(0.0, h(s.frame().origin())),
            r: s.radius(),
        },
        BrepSurface::Torus(t) => Shape::Circle {
            c: Vec2::new(t.major_radius(), h(t.frame().origin())),
            r: t.minor_radius(),
        },
        BrepSurface::Spline(_) => Shape::Circle {
            c: Vec2::new(f64::NAN, f64::NAN),
            r: f64::NAN,
        },
    }
}

/// A frame for a circle about the axis `(o, z)` at height `h`, its `x`
/// towards `at` where possible.
fn axial_frame(o: Vec3, z: Vec3, h: f64, at: Vec3) -> kcore::error::Result<Frame> {
    let center = o + z * h;
    match perp(at - o, z).normalized() {
        Some(x) => Frame::new(center, z, x),
        None => Frame::from_z(center, z),
    }
}

fn coaxial(
    edge: EdgeIx,
    surfaces: [&BrepSurface; 2],
    origin: Vec3,
    axis: Vec3,
    scale: f64,
    at: Vec3,
) -> Result<Vec<Candidate>, ResurfaceError> {
    let first = meridian(surfaces[0], origin, axis);
    let second = meridian(surfaces[1], origin, axis);
    // Every circle of the first carrier's meridian meets the second's
    // meridian or its mirror image; folding to ρ ≥ 0 identifies the two.
    let mut roots: Vec<section::Contact> = Vec::new();
    for other in [second, second.mirrored()] {
        let Meets::Points(points) = section::meet(first, other, scale, at)? else {
            return Err(coincident(edge));
        };
        for mut contact in points {
            contact.point.x = contact.point.x.abs();
            if !roots
                .iter()
                .any(|r| r.point.dist(contact.point) <= 1e-12 * scale)
            {
                roots.push(contact);
            }
        }
    }
    let q = at - origin;
    let target = Vec2::new(perp(q, axis).norm(), q.dot(axis));
    let collapsed = |_| ResurfaceError::EdgeCollapses { edge };
    Ok(roots
        .into_iter()
        .map(|contact| {
            let (rho, h) = (contact.point.x, contact.point.y);
            let curve = match decide(rho, scale) {
                Side::Pos => axial_frame(origin, axis, h, at)
                    .and_then(|frame| Circle::new(frame, rho))
                    .map(BrepCurve::Circle)
                    .map_err(collapsed),
                Side::Ambiguous => Err(ambiguous("radius of a meeting circle", at)),
                Side::On | Side::Neg => Err(ResurfaceError::EdgeCollapses { edge }),
            };
            Candidate {
                curve,
                touching: contact.touching,
                distance: contact.point.dist(target),
                crossed: false,
            }
        })
        .collect())
}

/// A direction along which both carriers are invariant.
enum Prism {
    /// Both carriers are invariant along this unit direction.
    Direction(Vec3),
    /// Two parallel planes, at this distance.
    ParallelPlanes(f64),
    /// No common direction.
    None,
}

fn prism_direction(
    a: &BrepSurface,
    b: &BrepSurface,
    scale: f64,
    at: Vec3,
) -> Result<Prism, ResurfaceError> {
    let what = "parallelism of the meeting faces";
    Ok(match (a, b) {
        (BrepSurface::Plane(p), BrepSurface::Plane(q)) => {
            let cross = p.frame().z().cross(q.frame().z());
            match cross.normalized() {
                Some(direction) if !is_zero(cross.norm() * scale, scale, what, at)? => {
                    Prism::Direction(direction)
                }
                _ => Prism::ParallelPlanes(
                    (q.frame().origin() - p.frame().origin())
                        .dot(p.frame().z())
                        .abs(),
                ),
            }
        }
        (BrepSurface::Plane(p), BrepSurface::Cylinder(c))
        | (BrepSurface::Cylinder(c), BrepSurface::Plane(p)) => {
            let z = c.frame().z();
            if is_zero(p.frame().z().dot(z).abs() * scale, scale, what, at)? {
                Prism::Direction(z)
            } else {
                Prism::None
            }
        }
        (BrepSurface::Cylinder(c), BrepSurface::Cylinder(d)) => {
            let z = c.frame().z();
            if is_zero(z.cross(d.frame().z()).norm() * scale, scale, what, at)? {
                Prism::Direction(z)
            } else {
                Prism::None
            }
        }
        _ => Prism::None,
    })
}

fn prismatic(
    edge: EdgeIx,
    surfaces: [&BrepSurface; 2],
    direction: Vec3,
    scale: f64,
    at: Vec3,
) -> Result<Vec<Candidate>, ResurfaceError> {
    let collapsed = |_| ResurfaceError::EdgeCollapses { edge };
    let frame = Frame::from_z(at, direction).map_err(collapsed)?;
    let (u, v) = (frame.x(), frame.y());
    let flat = |p: Vec3| Vec2::new((p - at).dot(u), (p - at).dot(v));
    let section = |surface: &BrepSurface| match surface {
        BrepSurface::Plane(plane) => {
            let n = plane.frame().z();
            let normal = Vec2::new(n.dot(u), n.dot(v));
            let length = normal.norm();
            Shape::Line {
                p: flat(plane.frame().origin()),
                d: Vec2::new(-normal.y, normal.x) / length,
            }
        }
        BrepSurface::Cylinder(c) => Shape::Circle {
            c: flat(c.frame().origin()),
            r: c.radius(),
        },
        // `prism_direction` admits planes and cylinders only.
        _ => Shape::Circle {
            c: Vec2::new(f64::NAN, f64::NAN),
            r: f64::NAN,
        },
    };
    let Meets::Points(points) =
        section::meet(section(surfaces[0]), section(surfaces[1]), scale, at)?
    else {
        return Err(coincident(edge));
    };
    Ok(points
        .into_iter()
        .map(|contact| Candidate {
            curve: Line::new(at + u * contact.point.x + v * contact.point.y, direction)
                .map(BrepCurve::Line)
                .map_err(collapsed),
            touching: contact.touching,
            distance: contact.point.norm(),
            crossed: false,
        })
        .collect())
}

/// The common apex of two carriers that are cones over one point.
fn common_apex(
    a: &BrepSurface,
    b: &BrepSurface,
    scale: f64,
    at: Vec3,
) -> Result<Option<Vec3>, ResurfaceError> {
    let what = "a plane or cone through a cone's apex";
    Ok(match (a, b) {
        (BrepSurface::Plane(p), BrepSurface::Cone(c))
        | (BrepSurface::Cone(c), BrepSurface::Plane(p)) => {
            let reach = (c.apex() - p.frame().origin()).dot(p.frame().z()).abs();
            is_zero(reach, scale, what, at)?.then_some(c.apex())
        }
        (BrepSurface::Cone(c), BrepSurface::Cone(d)) => {
            is_zero(c.apex().dist(d.apex()), scale, what, at)?.then_some(c.apex())
        }
        _ => None,
    })
}

/// The trace of a cone over the apex on the unit sphere: directions `u`
/// with `u·axis = cosine`, for each listed cosine.
fn traces(surface: &BrepSurface) -> Vec<(Vec3, f64)> {
    match surface {
        BrepSurface::Plane(p) => vec![(p.frame().z(), 0.0)],
        BrepSurface::Cone(c) => {
            let cosine = kcore::math::cos(c.half_angle());
            let z = c.frame().z();
            vec![(z, cosine), (z, -cosine)]
        }
        _ => Vec::new(),
    }
}

/// Rulings common to two cones over `apex` (a plane through it counts as a
/// cone of half-angle π/2).
fn rulings(
    edge: EdgeIx,
    surfaces: [&BrepSurface; 2],
    apex: Vec3,
    scale: f64,
    at: Vec3,
) -> Result<Vec<Candidate>, ResurfaceError> {
    // The gap of a near-tangent pair grows with the distance from the apex.
    let reach = at.dist(apex).max(1.0);
    let mut lines: Vec<(Vec3, bool)> = Vec::new();
    let mut push = |u: Vec3, touching: bool| {
        if !lines.iter().any(|(w, _)| w.cross(u).norm() <= 1e-12) {
            lines.push((u, touching));
        }
    };
    for (a1, c1) in traces(surfaces[0]) {
        for (a2, c2) in traces(surfaces[1]) {
            let g = a1.dot(a2);
            let w = a1.cross(a2);
            let w2 = w.norm_sq();
            if w2 <= 1e-24 {
                // Coaxial traces are handled as coaxial carriers.
                continue;
            }
            let alpha = (c1 - c2 * g) / w2;
            let beta = (c2 - c1 * g) / w2;
            let p = a1 * alpha + a2 * beta;
            let excess = 1.0 - p.norm_sq();
            match decide(excess * reach, scale) {
                Side::Ambiguous => return Err(ambiguous("tangency of a plane or cone", at)),
                Side::Neg => {}
                Side::On => {
                    if let Some(u) = p.normalized() {
                        push(u, true);
                    }
                }
                Side::Pos => {
                    let gamma = (excess / w2).sqrt();
                    for u in [p + w * gamma, p - w * gamma] {
                        if let Some(u) = u.normalized() {
                            push(u, false);
                        }
                    }
                }
            }
        }
    }
    let collapsed = |_| ResurfaceError::EdgeCollapses { edge };
    Ok(lines
        .into_iter()
        .map(|(u, touching)| {
            let foot = apex + u * (at - apex).dot(u);
            Candidate {
                curve: Line::new(foot, u).map(BrepCurve::Line).map_err(collapsed),
                touching,
                distance: foot.dist(at),
                crossed: false,
            }
        })
        .collect())
}

/// The two tube circles of a torus cut by a plane containing its axis.
fn meridian_plane(
    a: &BrepSurface,
    b: &BrepSurface,
    scale: f64,
    at: Vec3,
) -> Result<Option<Vec<Candidate>>, ResurfaceError> {
    let ((BrepSurface::Plane(p), BrepSurface::Torus(t))
    | (BrepSurface::Torus(t), BrepSurface::Plane(p))) = (a, b)
    else {
        return Ok(None);
    };
    let what = "a plane through a torus's axis";
    let (n, z, o) = (p.frame().z(), t.frame().z(), t.frame().origin());
    let parallel = is_zero(n.dot(z).abs() * scale, scale, what, at)?;
    if !parallel || !is_zero((o - p.frame().origin()).dot(n).abs(), scale, what, at)? {
        return Ok(None);
    }
    let Some(across) = z.cross(n).normalized() else {
        return Ok(None);
    };
    Ok(Some(
        [1.0, -1.0]
            .into_iter()
            .map(|side| {
                let center = o + across * (side * t.major_radius());
                let curve = Frame::new(center, n, across)
                    .and_then(|frame| Circle::new(frame, t.minor_radius()))
                    .map(BrepCurve::Circle)
                    .map_err(|_| ambiguous("tube circle of a torus", at));
                let distance = match &curve {
                    Ok(circle) => curve_distance(circle, at),
                    Err(_) => f64::INFINITY,
                };
                Candidate {
                    curve,
                    touching: false,
                    distance,
                    crossed: false,
                }
            })
            .collect(),
    ))
}

/// The ellipse in which a plane cuts a cylinder or a cone obliquely; `None`
/// for a plane that cuts a cone in another conic, and for any other pair.
fn plane_section(
    edge: EdgeIx,
    a: &BrepSurface,
    b: &BrepSurface,
    scale: f64,
    at: Vec3,
) -> Result<Option<Candidate>, ResurfaceError> {
    let collapsed = |_| ResurfaceError::EdgeCollapses { edge };
    let (plane, other) = match (a, b) {
        (BrepSurface::Plane(p), other) | (other, BrepSurface::Plane(p)) => (p, other),
        _ => return Ok(None),
    };
    let (n, p0) = (plane.frame().z(), plane.frame().origin());
    let ellipse = |center: Vec3, major: Vec3, r1: f64, r2: f64| {
        Frame::new(center, n, major)
            .and_then(|frame| Ellipse::new(frame, r1.max(r2), r2))
            .map(BrepCurve::Ellipse)
            .map_err(collapsed)
    };
    let curve = match other {
        BrepSurface::Cylinder(cylinder) => {
            let (z, o) = (cylinder.frame().z(), cylinder.frame().origin());
            let cosine = n.dot(z);
            let Some(major) = perp(z, n).normalized() else {
                return Err(ambiguous("obliquity of a plane to a cylinder", at));
            };
            let r = cylinder.radius();
            ellipse(
                o + z * ((p0 - o).dot(n) / cosine),
                major,
                r / cosine.abs(),
                r,
            )
        }
        BrepSurface::Cone(cone) => {
            let (z, apex) = (cone.frame().z(), cone.apex());
            let (sin_a, cos_a) = sincos(cone.half_angle());
            let cosine = n.dot(z);
            match decide((cosine.abs() - sin_a) * scale, scale) {
                Side::Pos => {}
                Side::On | Side::Neg => return Ok(None),
                Side::Ambiguous => return Err(ambiguous("obliquity of a plane to a cone", at)),
            }
            // In the plane, with `u` along the projection of the axis and
            // `d` the apex's distance below the plane, the section is
            // `A₂ (x − d c s / A₂)² + cos²α y² = d² sin²α cos²α / A₂`
            // with `c = n·z`, `s = |z − c n|`, `A₂ = c² − sin²α` (derived in
            // the module tests).
            let towards = z - n * cosine;
            let s = towards.norm();
            let Some(u) = towards.normalized() else {
                return Err(ambiguous("obliquity of a plane to a cone", at));
            };
            let d = (p0 - apex).dot(n);
            let a2 = cosine * cosine - sin_a * sin_a;
            ellipse(
                apex + n * d + u * (d * cosine * s / a2),
                u,
                d.abs() * sin_a * cos_a / a2,
                d.abs() * sin_a / a2.sqrt(),
            )
        }
        _ => return Ok(None),
    };
    Ok(Some(Candidate {
        curve,
        touching: false,
        distance: 0.0,
        crossed: false,
    }))
}
