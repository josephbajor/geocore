//! Carrier substitution: the meeting solver by carrier pair, the
//! orientation convention, and faces on either nappe of a cone.

use kcore::tolerance::Tolerances;
use kgeom::curve::Curve;
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::{Point2, Vec3};
use ktopo::entity::Sense;

use super::carrier::distance;
use super::*;
use crate::build::{self, Profile, ProfileSegment};
use crate::check::check_orientation;
use crate::measure;

pub(super) const PI: f64 = core::f64::consts::PI;

/// The world frame and a tilted, shifted frame.
pub(super) fn frames() -> [Frame; 2] {
    [
        Frame::world(),
        Frame::new(
            Vec3::new(0.3, -0.2, 0.5),
            Vec3::new(1.0, 2.0, 2.0),
            Vec3::new(2.0, -1.0, 0.0),
        )
        .unwrap(),
    ]
}

/// `tan` through the deterministic `sincos`.
pub(super) fn tan(x: f64) -> f64 {
    let (s, c) = kcore::math::sincos(x);
    s / c
}

pub(super) fn close(actual: f64, expected: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= 1e-10 * expected.abs().max(1.0),
        "{what}: {actual} vs {expected}"
    );
}

/// The result is valid and oriented, has the input's counts and lineage,
/// and its volume and area equal the closed forms.
pub(super) fn assert_result(input: &Brep, out: &Brep, volume: f64, area: f64, what: &str) {
    check_brep(out, Tolerances::default()).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    check_orientation(out, Tolerances::default()).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    assert_eq!(out.faces.len(), input.faces.len(), "{what} faces");
    assert_eq!(out.edges.len(), input.edges.len(), "{what} edges");
    assert_eq!(out.vertices.len(), input.vertices.len(), "{what} vertices");
    for (a, b) in out.faces.iter().zip(&input.faces) {
        assert_eq!(a.sources, b.sources, "{what} face lineage");
        assert_eq!(a.loops, b.loops, "{what} loops");
    }
    for (a, b) in out.edges.iter().zip(&input.edges) {
        assert_eq!(a.sources, b.sources, "{what} edge lineage");
    }
    close(
        measure::volume(out).unwrap(),
        volume,
        &format!("{what} volume"),
    );
    close(measure::area(out).unwrap(), area, &format!("{what} area"));
}

pub(super) fn line(x: f64, y: f64) -> ProfileSegment {
    ProfileSegment::Line {
        to: Point2::new(x, y),
    }
}

pub(super) fn polygon(points: &[(f64, f64)]) -> Vec<ProfileSegment> {
    points.iter().map(|&(x, y)| line(x, y)).collect()
}

/// Outward normal of a planar face, or `None`.
pub(super) fn plane_normal(brep: &Brep, face: FaceIx) -> Option<Vec3> {
    let f = &brep.faces[face.0];
    match brep.surfaces[f.surface.0] {
        BrepSurface::Plane(p) => Some(match f.sense {
            Sense::Forward => p.frame().z(),
            Sense::Reversed => -p.frame().z(),
        }),
        _ => None,
    }
}

/// The planar faces whose outward normal is `n`, ordered by height along
/// `n` (lowest first).
pub(super) fn facing_all(brep: &Brep, n: Vec3) -> Vec<FaceIx> {
    let height = |f: FaceIx| match brep.surfaces[brep.faces[f.0].surface.0] {
        BrepSurface::Plane(p) => p.frame().origin().dot(n),
        _ => f64::INFINITY,
    };
    let mut found: Vec<FaceIx> = (0..brep.faces.len())
        .map(FaceIx)
        .filter(|&f| plane_normal(brep, f).is_some_and(|m| (m - n).norm() < 1e-9))
        .collect();
    found.sort_by(|&f, &g| height(f).total_cmp(&height(g)));
    found
}

/// The outermost planar face whose outward normal is `n`.
pub(super) fn facing(brep: &Brep, n: Vec3) -> FaceIx {
    *facing_all(brep, n).last().expect("a face with that normal")
}

/// Every face on a carrier of the given class.
pub(super) fn faces_where(brep: &Brep, keep: impl Fn(&BrepSurface) -> bool) -> Vec<FaceIx> {
    (0..brep.faces.len())
        .map(FaceIx)
        .filter(|f| keep(&brep.surfaces[brep.faces[f.0].surface.0]))
        .collect()
}

/// A plate `w × d × h` with a through hole of radius `r` at `(cx, cy)`.
pub(super) fn drilled_plate(
    frame: &Frame,
    (w, d, h): (f64, f64, f64),
    (cx, cy, r): (f64, f64, f64),
) -> Brep {
    build::extrude_profile(
        frame,
        &Profile {
            outer: polygon(&[(0.0, 0.0), (w, 0.0), (w, d), (0.0, d)]),
            holes: vec![vec![ProfileSegment::Circle {
                center: Point2::new(cx, cy),
                radius: r,
            }]],
        },
        h,
    )
    .unwrap()
}

/// `solid` with everything beyond the plane through `frame`'s `point` with
/// outward normal `normal` removed (both in `frame`'s coordinates).
pub(super) fn cut(solid: &Brep, frame: &Frame, point: Vec3, normal: Vec3) -> Brep {
    let n = frame.point_at(normal.x, normal.y, normal.z) - frame.origin();
    let center = frame.point_at(point.x, point.y, point.z) + n * 10.0;
    let knife = build::block(&Frame::from_z(center, n).unwrap(), [40.0, 40.0, 20.0]).unwrap();
    crate::boolean::boolean(solid, &knife, crate::boolean::BoolOp::Subtract).unwrap()
}

/// What the meeting solver returns for one pair.
#[derive(Debug, PartialEq)]
enum Got {
    Line,
    Circle,
    Ellipse,
    General,
    Refused(&'static str),
}

/// Every candidate meeting curve of a pair, checked to lie on both
/// carriers, and the kind of the one chosen at `at`.
fn solve(a: BrepSurface, b: BrepSurface, at: Vec3) -> (Got, bool, usize) {
    let edge = EdgeIx(0);
    let scale = 10.0;
    let found = match meet::candidates(edge, &a, &b, scale, at) {
        Ok(found) => found,
        Err(ResurfaceError::NonRepresentableMeeting { what, .. }) => {
            return (Got::Refused(what), false, 0);
        }
        Err(ResurfaceError::FacesNoLongerMeet { .. }) => return (Got::Refused("miss"), false, 0),
        Err(other) => panic!("{other:?}"),
    };
    let count = found.len();
    for candidate in &found {
        let Ok(curve) = &candidate.curve else {
            continue;
        };
        // Exact invariant: points along the curve lie on both carriers.
        for k in 0..8 {
            let t = match curve {
                BrepCurve::Intersection(c) => {
                    let range = c.param_range();
                    range.lo + (range.hi - range.lo) * (0.1 + 0.1 * k as f64)
                }
                _ => k as f64 * 0.7 - 2.0,
            };
            let p = match curve {
                BrepCurve::Line(l) => l.eval(t),
                BrepCurve::Circle(c) => c.eval(t),
                BrepCurve::Ellipse(e) => e.eval(t),
                BrepCurve::Intersection(c) => c.eval(t),
                BrepCurve::Spline(_) => panic!("no such fixture"),
            };
            for s in [&a, &b] {
                let (d, _) = distance(s, p).unwrap();
                assert!(d.abs() < 1e-12, "{curve:?} off {s:?} by {d}");
            }
        }
    }
    let chosen = match meet::choose(edge, found, scale, at) {
        Ok(chosen) => chosen,
        Err(ResurfaceError::FacesNoLongerMeet { .. }) => return (Got::Refused("miss"), false, 0),
        Err(other) => panic!("{other:?}"),
    };
    let kind = match chosen.curve.unwrap() {
        BrepCurve::Line(_) => Got::Line,
        BrepCurve::Circle(_) => Got::Circle,
        BrepCurve::Ellipse(_) => Got::Ellipse,
        BrepCurve::Intersection(_) => Got::General,
        BrepCurve::Spline(_) => panic!("no such fixture"),
    };
    (kind, chosen.touching, count)
}

#[test]
fn meeting_curves_by_carrier_pair() {
    for frame in frames() {
        let at = |x: f64, y: f64, z: f64| frame.point_at(x, y, z);
        let dir = |x: f64, y: f64, z: f64| frame.point_at(x, y, z) - frame.origin();
        let plane = |o: Vec3, n: Vec3| {
            BrepSurface::Plane(Plane::new(Frame::new(o, n, dir(0.3, 0.7, 0.1)).unwrap()))
        };
        let axis = |o: Vec3, z: Vec3| Frame::new(o, z, dir(1.0, 0.2, 0.3)).unwrap();
        let cylinder =
            |o: Vec3, z: Vec3, r: f64| BrepSurface::Cylinder(Cylinder::new(axis(o, z), r).unwrap());
        let cone = |o: Vec3, z: Vec3, r: f64, a: f64| {
            BrepSurface::Cone(Cone::new(axis(o, z), r, a).unwrap())
        };
        let sphere = BrepSurface::Sphere(
            Sphere::new(axis(at(0.0, 0.0, 0.0), dir(0.0, 0.0, 1.0)), 2.0).unwrap(),
        );
        let torus = BrepSurface::Torus(
            Torus::new(axis(at(0.0, 0.0, 0.0), dir(0.0, 0.0, 1.0)), 3.0, 1.0).unwrap(),
        );
        let z = dir(0.0, 0.0, 1.0);
        let origin = at(0.0, 0.0, 0.0);
        let (s30, c30) = kcore::math::sincos(PI / 6.0);
        let alpha = PI / 6.0;
        // A cone of half-angle 30° with its apex at the origin, opening up.
        let apex_cone = cone(at(0.0, 0.0, 1.0), z, tan(alpha), alpha);
        // The plane through the apex tangent to it along the ruling in the
        // xz half plane x > 0: normal (cos α, 0, −sin α).
        let tangent = plane(origin, dir(c30, 0.0, -s30));
        // A second cone over the same apex, its axis tilted by atan 0.2.
        let tilted = dir(0.2, 0.0, 1.0).normalized().unwrap();
        let cases: Vec<(&str, BrepSurface, BrepSurface, Vec3, Got, bool, usize)> = vec![
            (
                "plane/plane",
                plane(origin, z),
                plane(origin, dir(1.0, 0.0, 0.0)),
                at(0.0, 1.0, 0.0),
                Got::Line,
                false,
                1,
            ),
            (
                "parallel planes",
                plane(origin, z),
                plane(at(0.0, 0.0, 1.0), z),
                origin,
                Got::Refused("miss"),
                false,
                0,
            ),
            (
                "plane normal to a cylinder",
                plane(at(0.0, 0.0, 1.0), z),
                cylinder(origin, z, 1.0),
                at(1.0, 0.0, 1.0),
                Got::Circle,
                false,
                1,
            ),
            (
                "plane along a cylinder",
                plane(at(0.5, 0.0, 0.0), dir(1.0, 0.0, 0.0)),
                cylinder(origin, z, 1.0),
                at(0.5, 0.8, 0.0),
                Got::Line,
                false,
                2,
            ),
            (
                "plane tangent to a cylinder",
                plane(at(1.0, 0.0, 0.0), dir(1.0, 0.0, 0.0)),
                cylinder(origin, z, 1.0),
                at(1.0, 0.0, 0.0),
                Got::Line,
                true,
                1,
            ),
            (
                "plane oblique to a cylinder",
                plane(origin, dir(0.6, 0.0, 0.8)),
                cylinder(origin, z, 1.0),
                at(1.0, 0.0, -0.75),
                Got::Ellipse,
                false,
                1,
            ),
            (
                "plane normal to a cone",
                plane(at(0.0, 0.0, 2.0), z),
                apex_cone,
                at(1.0, 0.0, 2.0),
                Got::Circle,
                false,
                1,
            ),
            (
                "plane steeper than a cone",
                plane(at(0.0, 0.0, 2.0), dir(0.3, 0.0, 1.0)),
                apex_cone,
                at(1.0, 0.0, 2.0),
                Got::Ellipse,
                false,
                1,
            ),
            (
                "plane on the lower nappe",
                plane(at(0.0, 0.0, -2.0), dir(0.3, 0.0, 1.0)),
                apex_cone,
                at(1.0, 0.0, -2.0),
                Got::Ellipse,
                false,
                1,
            ),
            (
                "plane shallower than a cone",
                plane(at(0.0, 0.0, 2.0), dir(1.0, 0.0, 0.2)),
                apex_cone,
                at(0.0, 0.0, 2.0),
                Got::General,
                false,
                2,
            ),
            (
                "plane parallel to a ruling",
                plane(at(0.0, 0.0, 2.0), dir(c30, 0.0, -s30)),
                apex_cone,
                at(0.0, 0.0, 2.0),
                Got::General,
                false,
                1,
            ),
            (
                "plane through the apex",
                plane(origin, dir(1.0, 0.0, 0.0)),
                apex_cone,
                at(0.0, 0.5, 1.0),
                Got::Line,
                false,
                2,
            ),
            (
                "plane tangent to a cone",
                tangent,
                apex_cone,
                at(s30, 0.0, c30),
                Got::Line,
                true,
                1,
            ),
            (
                "plane and sphere",
                plane(at(0.0, 0.0, 1.0), dir(0.0, 0.0, 1.0)),
                sphere,
                at(1.7, 0.0, 1.0),
                Got::Circle,
                false,
                1,
            ),
            (
                "plane normal to a torus",
                plane(at(0.0, 0.0, 0.5), z),
                torus,
                at(2.2, 0.0, 0.5),
                Got::Circle,
                false,
                2,
            ),
            (
                "plane touching a torus",
                plane(at(0.0, 0.0, 1.0), z),
                torus,
                at(3.0, 0.0, 1.0),
                Got::Circle,
                true,
                1,
            ),
            (
                "plane through a torus's axis",
                plane(origin, dir(0.0, 1.0, 0.0)),
                torus,
                at(3.0, 0.0, 1.0),
                Got::Circle,
                false,
                2,
            ),
            (
                "plane oblique to a torus",
                plane(origin, dir(0.0, 0.3, 1.0)),
                torus,
                at(4.0, 0.0, 0.0),
                Got::General,
                false,
                2,
            ),
            (
                "torus and a tilted cylinder",
                cylinder(origin, dir(1.0, 0.0, 0.1), 0.5),
                torus,
                at(4.0, 0.5, 0.0),
                Got::Refused("torus against a cylinder or cone in general position"),
                false,
                0,
            ),
            (
                "coaxial cylinder and cone",
                cylinder(origin, z, 1.0),
                cone(origin, z, 0.5, alpha),
                at(1.0, 0.0, 0.0),
                Got::Circle,
                false,
                2,
            ),
            (
                "cylinder tangent to a torus",
                cylinder(origin, z, 4.0),
                torus,
                at(4.0, 0.0, 0.0),
                Got::Circle,
                true,
                1,
            ),
            (
                "cylinder in a torus",
                cylinder(origin, z, 3.5),
                torus,
                at(3.5, 0.0, 0.9),
                Got::Circle,
                false,
                2,
            ),
            (
                "parallel cylinders",
                cylinder(origin, z, 1.0),
                cylinder(at(1.5, 0.0, 0.0), z, 1.0),
                at(0.75, 0.6, 0.0),
                Got::Line,
                false,
                2,
            ),
            (
                "tangent cylinders",
                cylinder(origin, z, 1.0),
                cylinder(at(2.0, 0.0, 0.0), z, 1.0),
                at(1.0, 0.0, 0.0),
                Got::Line,
                true,
                1,
            ),
            (
                "skew cylinders",
                cylinder(origin, z, 1.0),
                cylinder(at(0.0, 0.0, 0.0), dir(1.0, 0.0, 0.0), 0.5),
                at(0.8, 0.5, 0.0),
                Got::General,
                false,
                2,
            ),
            (
                "sphere on a cylinder's axis",
                sphere,
                cylinder(origin, z, 1.0),
                at(1.0, 0.0, 1.7),
                Got::Circle,
                false,
                2,
            ),
            (
                "cones over one apex",
                apex_cone,
                cone(origin + tilted, tilted, tan(alpha), alpha),
                at(0.1, 0.5, 0.85),
                Got::Line,
                false,
                2,
            ),
        ];
        for (what, a, b, near, kind, touching, count) in cases {
            let (got, contact, n) = solve(a, b, near);
            assert_eq!((got, contact), (kind, touching), "{what}");
            if count > 0 {
                assert_eq!(n, count, "{what} candidates");
            }
            // The pair is symmetric.
            let (again, _, _) = solve(b, a, near);
            let (got, _, _) = solve(a, b, near);
            assert_eq!(again, got, "{what} swapped");
        }
    }
}

#[test]
fn plane_cone_ellipse_matches_the_closed_form() {
    // Cone with apex at the origin, axis z, half-angle α; the plane through
    // (0, 0, H) with normal (sin β, 0, cos β). In the plane's coordinates
    // (u along the projected axis, v across), with q = d n + x u + y v from
    // the apex, F = (q·z)² − cos²α |q|² = 0 gives
    // (c² − sin²α)(x − x₀)² + cos²α y² = d² sin²α cos²α / (c² − sin²α),
    // c = cos β, s = sin β, d = H cos β, x₀ = d c s / (c² − sin²α): semi
    // axes a = |d| sin α cos α / A₂, b = |d| sin α / √A₂.
    let (alpha, beta, height): (f64, f64, f64) = (0.4, 0.5, 2.0);
    let (sa, ca) = kcore::math::sincos(alpha);
    let (sb, cb) = kcore::math::sincos(beta);
    let cone_frame = Frame::world().with_origin(Vec3::new(0.0, 0.0, 1.0));
    let cone = BrepSurface::Cone(Cone::new(cone_frame, tan(alpha), alpha).unwrap());
    let n = Vec3::new(sb, 0.0, cb);
    let plane = BrepSurface::Plane(Plane::new(
        Frame::new(Vec3::new(0.0, 0.0, height), n, Vec3::new(0.0, 1.0, 0.0)).unwrap(),
    ));
    let found = meet::candidates(EdgeIx(0), &plane, &cone, 10.0, Vec3::new(1.0, 0.0, 2.0)).unwrap();
    let Ok(BrepCurve::Ellipse(ellipse)) = found[0].curve else {
        panic!("an ellipse");
    };
    let d = height * cb;
    let a2 = cb * cb - sa * sa;
    close(ellipse.major_radius(), d * sa * ca / a2, "major");
    close(ellipse.minor_radius(), d * sa / a2.sqrt(), "minor");
    // Its center: the apex's foot d n plus x₀ along u = (z − c n)/s.
    let u = (Vec3::new(0.0, 0.0, 1.0) - n * cb) / sb;
    let center = n * d + u * (d * cb * sb / a2);
    assert!((ellipse.frame().origin() - center).norm() < 1e-12);
}

#[test]
fn identity_and_orientation_convention() {
    for frame in frames() {
        let block = build::block(&frame, [2.0, 3.0, 4.0]).unwrap();
        // Supplying the same carriers changes nothing measurable.
        let top = facing(&block, frame.z());
        let same = resurface(
            &block,
            &[(top, block.surfaces[block.faces[top.0].surface.0])],
        )
        .unwrap();
        assert_result(&block, &same, 24.0, 52.0, "identity");
        assert_eq!(resurface(&block, &[]).unwrap().surfaces, block.surfaces);
        // A new carrier facing the other way reverses the face's area.
        let flipped = BrepSurface::Plane(Plane::new(
            Frame::new(frame.point_at(0.0, 0.0, 2.5), -frame.z(), frame.x()).unwrap(),
        ));
        assert!(matches!(
            resurface(&block, &[(top, flipped)]),
            Err(ResurfaceError::FaceInverted { .. } | ResurfaceError::InvalidResult(_))
        ));
        assert_eq!(
            resurface(&block, &[(FaceIx(9), flipped)]),
            Err(ResurfaceError::UnknownFace(FaceIx(9)))
        );
        assert_eq!(
            resurface(&block, &[(top, flipped), (top, flipped)]),
            Err(ResurfaceError::DuplicateFace(top))
        );
    }
}

#[test]
fn a_cone_face_measures_alike_on_either_nappe() {
    // A conical hole: radius r0 at the bottom of the plate growing to r1 at
    // its top. The same double cone is written with its frame on the face's
    // nappe and with a frame on the opposite nappe (z reversed, origin
    // mirrored through the apex): the hole is the same.
    let (w, d, h, r) = (4.0, 4.0, 1.0, 1.0);
    let alpha: f64 = 0.2;
    let (r0, r1) = (r, r + h * tan(alpha));
    let volume = w * d * h - PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
    let slant = h / kcore::math::cos(alpha);
    let area = 2.0 * w * d - PI * (r0 * r0 + r1 * r1) + 2.0 * (w + d) * h + PI * (r0 + r1) * slant;
    for frame in frames() {
        let plate = drilled_plate(&frame, (w, d, h), (2.0, 2.0, r));
        let [hole] = faces_where(&plate, |s| matches!(s, BrepSurface::Cylinder(_)))[..] else {
            panic!("one hole");
        };
        let apex_height = -r / tan(alpha);
        let near = Frame::new(frame.point_at(2.0, 2.0, 0.0), frame.z(), frame.x()).unwrap();
        let far = Frame::new(
            frame.point_at(2.0, 2.0, 2.0 * apex_height),
            -frame.z(),
            frame.x(),
        )
        .unwrap();
        for (carrier, nappe) in [(near, 1.0), (far, -1.0)] {
            let cone = BrepSurface::Cone(Cone::new(carrier, r, alpha).unwrap());
            let out = replace_face(&plate, hole, cone).unwrap();
            assert_result(&plate, &out, volume, area, "conical hole");
            assert_eq!(cone_nappe(&out, hole, 10.0).unwrap(), Some(nappe));
            // Offsetting the cone on either nappe widens the hole alike.
            let wider = crate::offset::offset_faces(&out, &[(hole, -0.1)]).unwrap();
            let grow = 0.1 / kcore::math::cos(alpha);
            let (q0, q1) = (r0 + grow, r1 + grow);
            close(
                measure::volume(&wider).unwrap(),
                w * d * h - PI * h / 3.0 * (q0 * q0 + q0 * q1 + q1 * q1),
                "offset cone on either nappe",
            );
        }
    }
}
