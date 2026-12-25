//! Edge carriers of an offset solid: the meeting curve of the two moved
//! faces, or the offset of a tangent junction.
//!
//! A transverse junction is resolved by one of three configurations, each a
//! property of the two carrier surfaces rather than of a shape:
//!
//! * **coaxial** — both surfaces are surfaces of revolution about one axis
//!   (planes normal to it, cylinders, cones, tori about it, spheres centred
//!   on it). Their meridians in the half plane `(ρ, h)` are lines and
//!   circles; every meridian crossing sweeps a circle;
//! * **prismatic** — both surfaces are invariant along one direction
//!   (planes containing it, cylinders along it). Their cross sections are
//!   lines and circles; every crossing sweeps a line;
//! * **oblique section** — a plane cutting a cylinder at an angle meets it
//!   in an ellipse.
//!
//! Where several crossings exist, the one nearest the old edge is taken,
//! and it must be certified nearer than every other. Any other pair (a
//! plane oblique to a cone or a torus, skew cylinders, …) meets in a curve
//! outside lines, circles and ellipses and is refused.

use kgeom::curve::{Circle, Ellipse, Line};
use kgeom::frame::Frame;
use kgeom::vec::{Vec2, Vec3};

use super::carrier::{ambiguous, decide, distance, is_zero, perp};
use super::{FaceMove, OffsetError};
use crate::brep::{BrepCurve, BrepSurface, EdgeIx};
use crate::numeric::{ANGLE_DISTINCT, ANGLE_TIE, Side};

/// Outward normal of a face at `p`, on its old carrier.
fn outward(face: &FaceMove, p: Vec3) -> Result<Vec3, OffsetError> {
    distance(&face.old, p)
        .map(|(_, n)| n * face.sign)
        .ok_or_else(|| ambiguous("face normal on a carrier axis", p))
}

/// The carrier of `edge` after its two faces moved.
pub(super) fn edge_curve(
    edge: EdgeIx,
    old: &BrepCurve,
    samples: &[Vec3],
    faces: [&FaceMove; 2],
    scale: f64,
) -> Result<BrepCurve, OffsetError> {
    let [a, b] = faces;
    let (mut tangent, mut transverse) = (false, false);
    for &p in samples {
        let (na, nb) = (outward(a, p)?, outward(b, p)?);
        let deviation = (na - nb).norm();
        if deviation <= ANGLE_TIE {
            tangent = true;
        } else if deviation >= ANGLE_DISTINCT {
            if (na + nb).norm() < ANGLE_DISTINCT {
                return Err(OffsetError::NonRepresentableMeeting {
                    edge,
                    what: "the faces fold back onto each other",
                });
            }
            transverse = true;
        } else {
            return Err(ambiguous("tangency of the faces along an edge", p));
        }
    }
    if tangent && transverse {
        return Err(ambiguous("tangency of the faces along an edge", samples[0]));
    }
    if tangent {
        if a.offset != b.offset {
            return Err(OffsetError::UnequalTangentOffsets { edge });
        }
        return tangent_curve(edge, old, a, samples, scale);
    }
    let at = samples[0];
    if let Some((origin, axis)) = common_axis(edge, &a.old, &b.old, scale, at)? {
        return coaxial_curve(edge, old, [a, b], origin, axis, at, scale);
    }
    if let Some(direction) = prism_direction(&a.old, &b.old, scale, at)? {
        return prism_curve(edge, old, [a, b], direction, scale);
    }
    oblique_curve(edge, old, [a, b], scale)
}

/// A tangent junction: the old curve moved along the common normal by the
/// common offset.
fn tangent_curve(
    edge: EdgeIx,
    old: &BrepCurve,
    face: &FaceMove,
    samples: &[Vec3],
    scale: f64,
) -> Result<BrepCurve, OffsetError> {
    let d = face.offset;
    let not_symmetric = OffsetError::NonRepresentableMeeting {
        edge,
        what: "the normal along a tangent junction is not constant about the edge",
    };
    match old {
        BrepCurve::Line(line) => {
            let n = outward(face, line.origin())?;
            for &p in samples {
                if (outward(face, p)? - n).norm() > ANGLE_TIE {
                    return Err(not_symmetric);
                }
            }
            Line::new(line.origin() + n * d, line.dir())
                .map(BrepCurve::Line)
                .map_err(|_| OffsetError::EdgeCollapses { edge })
        }
        BrepCurve::Circle(circle) => {
            let frame = circle.frame();
            let start = frame.origin() + frame.x() * circle.radius();
            let n0 = outward(face, start)?;
            let (radial, axial) = (n0.dot(frame.x()), n0.dot(frame.z()));
            if n0.dot(frame.y()).abs() > ANGLE_TIE {
                return Err(not_symmetric);
            }
            for &p in samples {
                let Some(e) = perp(p - frame.origin(), frame.z()).normalized() else {
                    return Err(not_symmetric);
                };
                let predicted = e * radial + frame.z() * axial;
                if (outward(face, p)? - predicted).norm() > ANGLE_TIE {
                    return Err(not_symmetric);
                }
            }
            let r = circle.radius() + radial * d;
            if decide(r, scale) != Side::Pos {
                return Err(OffsetError::EdgeCollapses { edge });
            }
            Circle::new(
                frame.with_origin(frame.origin() + frame.z() * (axial * d)),
                r,
            )
            .map(BrepCurve::Circle)
            .map_err(|_| OffsetError::EdgeCollapses { edge })
        }
        BrepCurve::Ellipse(_) => Err(OffsetError::NonRepresentableMeeting {
            edge,
            what: "the offset of an elliptical tangent junction is not an ellipse",
        }),
    }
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

fn revolution(surface: &BrepSurface) -> Revolution {
    match surface {
        BrepSurface::Plane(plane) => Revolution::Normal(plane.frame().z()),
        BrepSurface::Cylinder(c) => Revolution::Axis(c.frame().origin(), c.frame().z()),
        BrepSurface::Cone(c) => Revolution::Axis(c.frame().origin(), c.frame().z()),
        BrepSurface::Torus(t) => Revolution::Axis(t.frame().origin(), t.frame().z()),
        BrepSurface::Sphere(s) => Revolution::Center(s.frame().origin()),
    }
}

/// The axis both carriers revolve about, when there is one.
fn common_axis(
    edge: EdgeIx,
    a: &BrepSurface,
    b: &BrepSurface,
    scale: f64,
    at: Vec3,
) -> Result<Option<(Vec3, Vec3)>, OffsetError> {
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
                return Err(OffsetError::NonRepresentableMeeting {
                    edge,
                    what: "concentric spheres do not meet in a curve",
                });
            }
            (cb - ca).normalized().map(|z| (ca, z))
        }
        (Normal(_), Normal(_)) => None,
    })
}

/// A line or circle in a plane: a meridian or a cross section.
#[derive(Clone, Copy)]
enum Shape {
    Line { p: Vec2, d: Vec2 },
    Circle { c: Vec2, r: f64 },
}

fn line_circle(p: Vec2, d: Vec2, c: Vec2, r: f64) -> Vec<Vec2> {
    let foot = p + d * (c - p).dot(d);
    let h2 = r * r - (c - foot).norm_sq();
    if h2 < 0.0 {
        return Vec::new();
    }
    let h = h2.sqrt();
    vec![foot + d * h, foot - d * h]
}

/// Crossings of two shapes (none for parallel lines or concentric circles).
fn crossings(a: Shape, b: Shape) -> Vec<Vec2> {
    match (a, b) {
        (Shape::Line { p: p1, d: d1 }, Shape::Line { p: p2, d: d2 }) => {
            let den = d1.cross(d2);
            if den.abs() <= 1e-12 {
                return Vec::new();
            }
            vec![p1 + d1 * ((p2 - p1).cross(d2) / den)]
        }
        (Shape::Line { p, d }, Shape::Circle { c, r })
        | (Shape::Circle { c, r }, Shape::Line { p, d }) => line_circle(p, d, c, r),
        (Shape::Circle { c: c1, r: r1 }, Shape::Circle { c: c2, r: r2 }) => {
            let between = c2 - c1;
            let dist = between.norm();
            if dist <= 0.0 || !dist.is_finite() {
                return Vec::new();
            }
            let along = (r1 * r1 - r2 * r2 + dist * dist) / (2.0 * dist);
            let h2 = r1 * r1 - along * along;
            if h2 < 0.0 {
                return Vec::new();
            }
            let base = c1 + between * (along / dist);
            let across = Vec2::new(-between.y, between.x) * (h2.sqrt() / dist);
            vec![base + across, base - across]
        }
    }
}

/// The crossing nearest `target`, certified nearer than every other.
fn nearest(
    edge: EdgeIx,
    roots: &[Vec2],
    target: Vec2,
    scale: f64,
    at: Vec3,
) -> Result<Vec2, OffsetError> {
    let mut ranked: Vec<(f64, Vec2)> = roots.iter().map(|&r| (r.dist(target), r)).collect();
    ranked.sort_by(|x, y| x.0.total_cmp(&y.0));
    let Some(&(best, root)) = ranked.first() else {
        return Err(OffsetError::FacesNoLongerMeet { edge });
    };
    if let Some(&(second, other)) = ranked.get(1)
        && other.dist(root) > 1e-12 * scale
        && decide(second - best, scale) != Side::Pos
    {
        return Err(ambiguous("choice among meeting curves", at));
    }
    Ok(root)
}

/// The meridian of a carrier about the axis `(o, z)`.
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
            let (sin_a, cos_a) = kcore::math::sincos(c.half_angle());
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
    }
}

fn coaxial_curve(
    edge: EdgeIx,
    old: &BrepCurve,
    faces: [&FaceMove; 2],
    origin: Vec3,
    axis: Vec3,
    at: Vec3,
    scale: f64,
) -> Result<BrepCurve, OffsetError> {
    let BrepCurve::Circle(circle) = old else {
        return Err(OffsetError::NonRepresentableMeeting {
            edge,
            what: "coaxial faces meeting along a curve that is not a circle",
        });
    };
    let mut roots: Vec<Vec2> = Vec::new();
    for root in crossings(
        meridian(&faces[0].new, origin, axis),
        meridian(&faces[1].new, origin, axis),
    ) {
        // A meridian crossing and its mirror image sweep the same circle.
        let root = Vec2::new(root.x.abs(), root.y);
        if !roots.iter().any(|r| r.dist(root) <= 1e-12 * scale) {
            roots.push(root);
        }
    }
    let q = at - origin;
    let target = Vec2::new(perp(q, axis).norm(), q.dot(axis));
    let root = nearest(edge, &roots, target, scale, at)?;
    if decide(root.x, scale) != Side::Pos {
        return Err(OffsetError::EdgeCollapses { edge });
    }
    let z = if circle.frame().z().dot(axis) >= 0.0 {
        axis
    } else {
        -axis
    };
    let collapsed = |_| OffsetError::EdgeCollapses { edge };
    let frame = Frame::new(origin + axis * root.y, z, circle.frame().x()).map_err(collapsed)?;
    Circle::new(frame, root.x)
        .map(BrepCurve::Circle)
        .map_err(collapsed)
}

/// A direction along which both carriers are invariant, when there is one.
fn prism_direction(
    a: &BrepSurface,
    b: &BrepSurface,
    scale: f64,
    at: Vec3,
) -> Result<Option<Vec3>, OffsetError> {
    let what = "parallelism of the meeting faces";
    Ok(match (a, b) {
        (BrepSurface::Plane(p), BrepSurface::Plane(q)) => {
            p.frame().z().cross(q.frame().z()).normalized()
        }
        (BrepSurface::Plane(p), BrepSurface::Cylinder(c))
        | (BrepSurface::Cylinder(c), BrepSurface::Plane(p)) => {
            let z = c.frame().z();
            is_zero(p.frame().z().dot(z).abs() * scale, scale, what, at)?.then_some(z)
        }
        (BrepSurface::Cylinder(c), BrepSurface::Cylinder(d)) => {
            let z = c.frame().z();
            is_zero(z.cross(d.frame().z()).norm() * scale, scale, what, at)?.then_some(z)
        }
        _ => None,
    })
}

fn prism_curve(
    edge: EdgeIx,
    old: &BrepCurve,
    faces: [&FaceMove; 2],
    direction: Vec3,
    scale: f64,
) -> Result<BrepCurve, OffsetError> {
    let BrepCurve::Line(line) = old else {
        return Err(OffsetError::NonRepresentableMeeting {
            edge,
            what: "prismatic faces meeting along a curve that is not a line",
        });
    };
    let base = line.origin();
    let collapsed = |_| OffsetError::EdgeCollapses { edge };
    let frame = Frame::from_z(base, direction).map_err(collapsed)?;
    let (u, v) = (frame.x(), frame.y());
    let flat = |p: Vec3| Vec2::new((p - base).dot(u), (p - base).dot(v));
    let section = |surface: &BrepSurface| match surface {
        BrepSurface::Plane(plane) => {
            let n = plane.frame().z();
            let normal = Vec2::new(n.dot(u), n.dot(v));
            let length = normal.norm();
            Some(Shape::Line {
                p: flat(plane.frame().origin()),
                d: Vec2::new(-normal.y, normal.x) / length,
            })
        }
        BrepSurface::Cylinder(c) => Some(Shape::Circle {
            c: flat(c.frame().origin()),
            r: c.radius(),
        }),
        _ => None,
    };
    let (Some(sa), Some(sb)) = (section(&faces[0].new), section(&faces[1].new)) else {
        return Err(OffsetError::NonRepresentableMeeting {
            edge,
            what: "prismatic meeting of a surface that is not a plane or cylinder",
        });
    };
    let root = nearest(edge, &crossings(sa, sb), Vec2::new(0.0, 0.0), scale, base)?;
    let dir = if direction.dot(line.dir()) >= 0.0 {
        direction
    } else {
        -direction
    };
    Line::new(base + u * root.x + v * root.y, dir)
        .map(BrepCurve::Line)
        .map_err(collapsed)
}

fn oblique_curve(
    edge: EdgeIx,
    old: &BrepCurve,
    faces: [&FaceMove; 2],
    scale: f64,
) -> Result<BrepCurve, OffsetError> {
    let unsupported = OffsetError::NonRepresentableMeeting {
        edge,
        what: "the moved faces meet in a curve outside lines, circles and ellipses",
    };
    let (plane, cylinder) = match (&faces[0].new, &faces[1].new) {
        (BrepSurface::Plane(p), BrepSurface::Cylinder(c))
        | (BrepSurface::Cylinder(c), BrepSurface::Plane(p)) => (p, c),
        _ => return Err(unsupported),
    };
    let BrepCurve::Ellipse(ellipse) = old else {
        return Err(unsupported);
    };
    let (n, z) = (plane.frame().z(), cylinder.frame().z());
    let cosine = n.dot(z);
    if decide(cosine.abs() * scale, scale) != Side::Pos {
        return Err(unsupported);
    }
    let reach = (plane.frame().origin() - cylinder.frame().origin()).dot(n) / cosine;
    let center = cylinder.frame().origin() + z * reach;
    let Some(major) = perp(z, n).normalized() else {
        return Err(unsupported);
    };
    let old_frame = ellipse.frame();
    let x = if major.dot(old_frame.x()) >= 0.0 {
        major
    } else {
        -major
    };
    let normal = if n.dot(old_frame.z()) >= 0.0 { n } else { -n };
    let r2 = cylinder.radius();
    let r1 = (r2 / cosine.abs()).max(r2);
    let collapsed = |_| OffsetError::EdgeCollapses { edge };
    let frame = Frame::new(center, normal, x).map_err(collapsed)?;
    Ellipse::new(frame, r1, r2)
        .map(BrepCurve::Ellipse)
        .map_err(collapsed)
}
