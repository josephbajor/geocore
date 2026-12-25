//! Meeting curves of two pipes swept by one ball.
//!
//! A cylinder and a torus are pipes: the ball of the tube's radius swept
//! along a spine, a line or a circle. Two pipes of equal radius whose
//! spines have a common point meet in curves that lie in planes through it,
//! because both are circumscribed about the ball there:
//!
//! * spines **touching** (one tangent): the pipes touch along the ball's
//!   great circle normal to the tangent — a fillet running from a straight
//!   edge into a rounded one, a bent tube;
//! * two straight spines **crossing**: the cylinders meet in the two
//!   ellipses in the planes that halve the angles between the axes — the
//!   mitre of two fillets.
//!
//! Pipes of different radii, or with spines that miss each other, are left
//! to the caller.

use kcore::error::Result as FrameResult;
use kgeom::curve::{Circle, Ellipse};
use kgeom::frame::Frame;
use kgeom::vec::Vec3;

use super::ResurfaceError;
use super::carrier::{ambiguous, curve_distance, is_zero, perp};
use super::meet::Candidate;
use crate::brep::{BrepCurve, BrepSurface};

/// The path of the ball's centre.
#[derive(Clone, Copy)]
enum Spine {
    /// Through a point along a unit direction.
    Line(Vec3, Vec3),
    /// Center, unit normal and radius.
    Circle(Vec3, Vec3, f64),
}

fn pipe(surface: &BrepSurface) -> Option<(Spine, f64)> {
    match surface {
        BrepSurface::Cylinder(c) => {
            Some((Spine::Line(c.frame().origin(), c.frame().z()), c.radius()))
        }
        BrepSurface::Torus(t) => {
            let spine = Spine::Circle(t.frame().origin(), t.frame().z(), t.major_radius());
            Some((spine, t.minor_radius()))
        }
        _ => None,
    }
}

impl Spine {
    /// Distance of `p` from the spine and its tangent at the nearest point.
    fn at(&self, p: Vec3) -> Option<(f64, Vec3)> {
        match *self {
            Spine::Line(o, d) => Some((perp(p - o, d).norm(), d)),
            Spine::Circle(c, z, r) => {
                let out = perp(p - c, z).normalized()?;
                Some((p.dist(c + out * r), z.cross(out)))
            }
        }
    }
}

/// Points where two spines may touch.
fn contacts(a: Spine, b: Spine, scale: f64, near: Vec3) -> Result<Vec<Vec3>, ResurfaceError> {
    let what = "common plane of two pipes' spines";
    Ok(match (a, b) {
        (Spine::Line(..), Spine::Line(..)) => Vec::new(),
        (Spine::Line(o, d), Spine::Circle(c, ..)) | (Spine::Circle(c, ..), Spine::Line(o, d)) => {
            vec![o + d * (c - o).dot(d)]
        }
        (Spine::Circle(c, z, r), Spine::Circle(e, y, _)) => {
            let along = if is_zero(z.cross(y).norm() * scale, scale, what, near)? {
                (e - c).normalized()
            } else {
                // The tangent they share lies in both planes; the point is
                // the foot of either centre on that line.
                let line = z.cross(y);
                let side = line.cross(z);
                let reach = side.dot(y);
                Some(side * ((e - c).dot(y) / reach)).and_then(Vec3::normalized)
            };
            along.map_or_else(Vec::new, |u| vec![c + u * r, c - u * r])
        }
    })
}

/// The meeting curves of two pipes of one radius whose spines touch or
/// cross; `None` for any other pair.
pub(super) fn pipes(
    a: &BrepSurface,
    b: &BrepSurface,
    scale: f64,
    at: Vec3,
) -> Result<Option<Vec<Candidate>>, ResurfaceError> {
    let (Some((one, r)), Some((two, s))) = (pipe(a), pipe(b)) else {
        return Ok(None);
    };
    if !is_zero((r - s).abs(), scale, "equality of two pipes' radii", at)? {
        return Ok(None);
    }
    let candidate = |curve: FrameResult<BrepCurve>, touching: bool| {
        let curve = curve.map_err(|_| ambiguous("meeting curve of two pipes", at));
        let distance = match &curve {
            Ok(curve) => curve_distance(curve, at),
            Err(_) => f64::INFINITY,
        };
        Candidate {
            // The two mitre ellipses cross each other.
            crossed: !touching,
            curve,
            touching,
            distance,
        }
    };
    if let (Spine::Line(o, d), Spine::Line(p, e)) = (one, two) {
        let normal = d.cross(e);
        let (Some(unit), sine2) = (normal.normalized(), normal.norm_sq()) else {
            return Ok(None);
        };
        if !is_zero((p - o).dot(unit).abs(), scale, "crossing of two axes", at)? {
            return Ok(None);
        }
        let center = o + d * ((p - o).cross(e).dot(normal) / sine2);
        // Halfway between the axes one way or the other: the plane holds
        // the normal of both axes and one bisector, on which a cylinder of
        // radius r is cut at r / sin of the angle to its axis.
        let halves = [d + e, d - e].into_iter().filter_map(|h| {
            let along = h.normalized()?;
            let sine = along.cross(d).norm();
            let curve = Frame::new(center, along.cross(unit), along)
                .and_then(|frame| Ellipse::new(frame, (r / sine).max(r), r))
                .map(BrepCurve::Ellipse);
            Some(candidate(curve, false))
        });
        return Ok(Some(halves.collect()));
    }
    let mut found = Vec::new();
    for point in contacts(one, two, scale, at)? {
        let (Some((off, t)), Some((miss, u))) = (one.at(point), two.at(point)) else {
            continue;
        };
        let what = "contact of two pipes' spines";
        if is_zero(off + miss, scale, what, at)?
            && is_zero(t.cross(u).norm() * scale, scale, what, at)?
        {
            let x = perp(at - point, t).normalized();
            let frame = match x {
                Some(x) => Frame::new(point, t, x),
                None => Frame::from_z(point, t),
            };
            let curve = frame.and_then(|f| Circle::new(f, r)).map(BrepCurve::Circle);
            found.push(candidate(curve, true));
        }
    }
    Ok((!found.is_empty()).then_some(found))
}

#[cfg(test)]
mod tests {
    use kgeom::surface::{Cylinder, Torus};

    use super::*;
    use crate::resurface::carrier::{curve_eval, distance};

    /// Every curve lies on both pipes, and they touch along it or cross.
    #[test]
    fn pipes_of_one_radius_meet_where_their_spines_do() {
        for frame in crate::resurface::tests::frames() {
            let along = |o: [f64; 3], d: Vec3, r: f64| {
                let f = Frame::from_z(frame.point_at(o[0], o[1], o[2]), d).unwrap();
                BrepSurface::Cylinder(Cylinder::new(f, r).unwrap())
            };
            let ring = |o: [f64; 3], z: Vec3, big: f64, r: f64| {
                let f = Frame::from_z(frame.point_at(o[0], o[1], o[2]), z).unwrap();
                BrepSurface::Torus(Torus::new(f, big, r).unwrap())
            };
            let (x, y, z) = (frame.x(), frame.y(), frame.z());
            let o = [0.0; 3];
            // The number of curves and whether the pipes touch there;
            // `None` where the rule does not apply.
            let table = [
                (along(o, x, 0.5), along(o, y, 0.5), Some((2, false))),
                (along(o, x, 0.5), along(o, x + y, 0.5), Some((2, false))),
                (along(o, x, 0.5), along(o, y, 0.4), None),
                (along(o, x, 0.5), along([0.0, 0.0, 0.1], y, 0.5), None),
                (
                    along([0.0, 2.0, 0.0], x, 0.5),
                    ring(o, z, 2.0, 0.5),
                    Some((1, true)),
                ),
                (along([0.0, 1.9, 0.0], x, 0.5), ring(o, z, 2.0, 0.5), None),
                (
                    ring(o, z, 2.0, 0.5),
                    ring([3.0, 0.0, 0.0], z, 1.0, 0.5),
                    Some((1, true)),
                ),
                (
                    ring(o, z, 2.0, 0.5),
                    ring([2.0, 0.0, 1.0], y, 1.0, 0.5),
                    None,
                ),
                (
                    ring(o, z, 2.0, 0.5),
                    ring([2.0, 0.0, 1.0], x, 1.0, 0.5),
                    Some((1, true)),
                ),
            ];
            for (i, (a, b, expected)) in table.into_iter().enumerate() {
                let at = frame.point_at(0.3, 0.4, 0.5);
                let found = pipes(&a, &b, 5.0, at).unwrap();
                let Some((count, touching)) = expected else {
                    assert!(found.is_none(), "{i}");
                    continue;
                };
                let found = found.unwrap();
                assert_eq!(found.len(), count, "{i}");
                for candidate in found {
                    assert_eq!(candidate.touching, touching, "{i}");
                    let curve = candidate.curve.unwrap();
                    for k in 0..12 {
                        let (p, _) = curve_eval(&curve, 0.5 * f64::from(k) + 0.1);
                        let ((da, na), (db, nb)) =
                            (distance(&a, p).unwrap(), distance(&b, p).unwrap());
                        assert!(da.abs().max(db.abs()) < 1e-12, "{i}: {da} {db}");
                        assert!(!touching || na.cross(nb).norm() < 1e-12, "{i}");
                    }
                }
            }
        }
    }
}
