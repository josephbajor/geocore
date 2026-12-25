//! Inquiries on solids with spline faces and edges.
//!
//! What the solids are is known without the kernel's splines: an ellipsoid
//! of revolution and an elliptic cylinder by formulas, all of them as swept
//! regions of a profile given by its defining curves
//! ([`super::tests_region`]), and by OpenCascade.

use core::f64::consts::{PI, TAU};

use kcore::math::{atan2, sincos};
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Vec3};

use super::index::Inquiry;
use super::nearest::PointClass;
use super::tests_region::{Shape, known, known_spheroid};
use super::tests_zoo::Random;
use super::{
    Aperture, Clearance, Crossing, CurveKind, Entity, OutlinePiece, QueryError, SurfaceKind,
};
use super::{bounds_in, distance};
use crate::brep::{Brep, BrepCurve, BrepSurface, EdgeIx, FaceIx};
use crate::build;
use crate::build::curved_solids::{COUNT, Path, conic, dome, fixture, frames, region, vase};
use crate::build::{CurveProfile, CurveSegment, RevolveAxis, RevolveSweep, revolve_curves};
use crate::transform::{Transform, transform};

/// The ellipsoid with semi-axes 1, 2, 1 along the frame's axes: one face
/// with two poles and no edge.
pub(crate) fn spheroid(frame: &Frame) -> Brep {
    let p = Point2::new;
    let half = CurveProfile {
        outer: vec![
            CurveSegment::EllipticArc {
                to: p(0.0, 2.0),
                center: p(0.0, 0.0),
                major: p(0.0, 2.0),
                ratio: 0.5,
                ccw: true,
            },
            CurveSegment::Line { to: p(0.0, -2.0) },
        ],
        holes: Vec::new(),
    };
    let axis = RevolveAxis {
        origin: p(0.0, 0.0),
        direction: p(0.0, 1.0),
    };
    revolve_curves(frame, &half, axis, RevolveSweep::Full)
        .unwrap()
        .brep
}

/// The fixtures and the ellipsoid, which comes last.
fn solid(index: usize, frame: &Frame) -> (Brep, Shape) {
    if index == COUNT {
        (spheroid(frame), known_spheroid())
    } else {
        (fixture(index, frame).brep, known(index))
    }
}

/// Middle and half size of the region the tests try points in, in the
/// frame's coordinates.
const PLACES: [([f64; 3], f64); COUNT + 1] = [
    ([0.0, 0.0, 0.7], 3.5),
    ([1.0, 2.0, 1.0], 3.5),
    ([0.0, 0.4, 0.3], 2.5),
    ([0.0, 3.0, 0.0], 4.5),
    ([0.5, 3.0, 1.0], 4.5),
    ([0.0, 1.2, 0.0], 3.5),
    ([0.7, 1.2, -0.6], 3.0),
    ([0.0, 0.0, 0.0], 8.5),
    ([0.0, 0.0, 0.0], 3.0),
];

/// A vector of the frame.
fn along(frame: &Frame, v: Vec3) -> Vec3 {
    frame.x() * v.x + frame.y() * v.y + frame.z() * v.z
}

fn v3(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

/// Least and greatest coordinates against the supports of the defining
/// curves, in the solid's own frame and in one askew to it.
#[test]
fn boxes_have_the_supports_of_the_profiles() {
    let axes = [v3(0.3, -0.5, 0.8), v3(1.0, 0.4, 0.2)];
    let askew = Frame::new(v3(0.2, 0.1, -0.4), axes[0], axes[1]).unwrap();
    for index in 0..=COUNT {
        for frame in frames() {
            let (brep, shape) = solid(index, &frame);
            // One box in each placement.
            let local = if frame == Frame::world() {
                frame
            } else {
                askew
            };
            let world = Frame::new(
                frame.point_at(local.origin().x, local.origin().y, local.origin().z),
                along(&frame, local.z()),
                along(&frame, local.x()),
            )
            .unwrap();
            let found = bounds_in(&brep, &world).unwrap();
            let (min, max) = (found.min.to_array(), found.max.to_array());
            for (k, d) in [local.x(), local.y(), local.z()].into_iter().enumerate() {
                let level = local.origin().dot(d);
                let (low, high) = (-shape.support(-d) - level, shape.support(d) - level);
                assert!((min[k] - low).abs() < 1e-9, "{index} {k}: {} {low}", min[k]);
                assert!(
                    (max[k] - high).abs() < 1e-9,
                    "{index} {k}: {} {high}",
                    max[k]
                );
            }
        }
    }
}

/// Random points against the distance in the plane of the profile.
#[test]
fn signed_distances_reduce_to_the_profile() {
    for index in [0, 1, 2, 3, 5, 7, 8] {
        for frame in frames() {
            let (brep, shape) = solid(index, &frame);
            let inquiry = Inquiry::new(&brep).unwrap();
            let (middle, half) = PLACES[index];
            let mut random = Random::new(40 + index as u64);
            for _ in 0..8 {
                let x = random.point(Vec3::from_array(middle), half);
                let p = frame.point_at(x.x, x.y, x.z);
                let want = shape.signed(x);
                let found = inquiry.signed_distance(p).unwrap();
                assert!(
                    (found.value() - want).abs() < 1e-10,
                    "{index} {x:?}: {want}"
                );
                let near = found.nearest;
                assert!((near.point.dist(p) - near.distance).abs() < 1e-13);
                assert!(near.tolerance < 1e-9);
                assert_eq!(found.class, inquiry.classify(p).unwrap());
                assert_eq!(found.class == PointClass::Inside, want < 0.0);
            }
        }
    }
}

/// Points of the wall are on it, points beside it by more or less than the
/// guard band allows are on or off, and those between are refused.
#[test]
fn walls_have_a_guard_band() {
    let frame = frames()[1];
    let brep = spheroid(&frame);
    let inquiry = Inquiry::new(&brep).unwrap();
    for (s, t) in [(0.3, 0.9), (1.2, 4.0), (-0.7, 2.2)] {
        let ((ss, cs), (st, ct)) = (sincos(s), sincos(t));
        let x = v3(cs * ct, 2.0 * ss, cs * st);
        let n = v3(x.x, 0.25 * x.y, x.z).normalized().unwrap();
        let at = |h: f64| {
            let q = x + n * h;
            inquiry.classify(frame.point_at(q.x, q.y, q.z))
        };
        let on = PointClass::OnBoundary(Entity::Face(FaceIx(0)));
        assert_eq!(at(0.0).unwrap(), on);
        assert_eq!(at(5e-9).unwrap(), on);
        assert_eq!(at(-5e-9).unwrap(), on);
        assert!(matches!(at(5e-8), Err(QueryError::Ambiguous { .. })));
        assert_eq!(at(2e-7).unwrap(), PointClass::Outside);
        assert_eq!(at(-2e-7).unwrap(), PointClass::Inside);
    }
    // Poles, a rim, and the wall beside it.
    let pole = frame.point_at(0.0, 2.0, 0.0);
    assert!(matches!(
        inquiry.classify(pole),
        Ok(PointClass::OnBoundary(Entity::Face(_)))
    ));
    let brep = fixture(1, &frame).brep;
    let rim = frame.point_at(1.0 + 3.0 * 0.6, 2.0 + 1.2 * 0.8, 2.0);
    let found = Inquiry::new(&brep).unwrap().classify(rim).unwrap();
    assert!(
        matches!(found, PointClass::OnBoundary(Entity::Edge(_))),
        "{found:?}"
    );
}

/// Every hit is on the boundary, and between the hits the ray is where the
/// profile says.
#[test]
fn rays_change_sides_where_the_profile_does() {
    for (index, (middle, half)) in PLACES.into_iter().enumerate() {
        for frame in frames().into_iter().skip(index % 2).step_by(2) {
            let (brep, shape) = solid(index, &frame);
            let inquiry = Inquiry::new(&brep).unwrap();
            let middle = Vec3::from_array(middle);
            let mut random = Random::new(7 + index as u64);
            for _ in 0..4 {
                let o = random.point(middle, 1.5 * half);
                let d = (random.point(middle, 0.5 * half) - o).normalized().unwrap();
                let hits = inquiry
                    .ray_cast(frame.point_at(o.x, o.y, o.z), along(&frame, d))
                    .unwrap();
                for h in &hits {
                    let x = o + d * h.parameter;
                    if let Entity::Face(f) = h.entity
                        && let BrepSurface::Spline(_) = brep.surfaces[brep.faces[f.0].surface.0]
                    {
                        assert!(shape.wall(x) < 1e-11, "{index}: {}", shape.wall(x));
                    }
                }
                let start = shape.holds(o);
                for k in 0..400 {
                    let t = 4.0 * half * (f64::from(k) + 0.5) / 400.0;
                    if hits.iter().any(|h| (h.parameter - t).abs() < 1e-4) {
                        continue;
                    }
                    let passed = hits.iter().filter(|h| h.parameter < t).count();
                    let inside = start != (passed % 2 == 1);
                    assert_eq!(shape.holds(o + d * t), inside, "{index} {o:?} {d:?} at {t}");
                }
            }
        }
    }
}

/// Rays through the ellipsoid by the quadratic, also along its axis through
/// both poles; a tangent one is refused.
#[test]
fn rays_meet_the_ellipsoid_at_the_roots_of_a_quadratic() {
    for frame in frames() {
        let brep = spheroid(&frame);
        let inquiry = Inquiry::new(&brep).unwrap();
        for (o, d) in [
            (v3(-3.0, 0.0, 0.0), v3(1.0, 0.0, 0.0)),
            (v3(0.0, -3.0, 0.0), v3(0.0, 1.0, 0.0)),
            (v3(-3.0, 0.3, 0.1), v3(1.0, 0.2, 0.03)),
            (v3(0.4, 5.0, -0.2), v3(0.02, -1.0, 0.11)),
            (v3(-3.0, 0.3, 1.0), v3(1.0, 0.0, 0.0)),
            (v3(0.1, 0.1, 0.2), v3(0.3, 0.7, 0.4)),
        ] {
            let d = d.normalized().unwrap();
            let q = |a: Vec3, b: Vec3| a.x * b.x + 0.25 * a.y * b.y + a.z * b.z;
            let (a, b, c) = (q(d, d), q(o, d), q(o, o) - 1.0);
            let det = b * b - a * c;
            let mut want = Vec::new();
            if det > 0.0 {
                want = vec![(-b - det.sqrt()) / a, (-b + det.sqrt()) / a];
                want.retain(|t| *t > 0.0);
            }
            let hits = inquiry
                .ray_cast(frame.point_at(o.x, o.y, o.z), along(&frame, d))
                .unwrap();
            assert_eq!(hits.len(), want.len(), "{o:?} {d:?}");
            for (h, w) in hits.iter().zip(&want) {
                assert!((h.parameter - w).abs() < 1e-12, "{} {w}", h.parameter);
            }
            if let Some(last) = hits.last() {
                assert_eq!(last.crossing, Crossing::Leave);
            }
        }
        let found = inquiry.ray_cast(frame.point_at(-3.0, 0.0, 1.0), frame.x());
        assert!(
            matches!(found, Err(QueryError::Ambiguous { .. })),
            "{found:?}"
        );
    }
}

/// A selection ray means the wall it hits, or the rim it passes within the
/// aperture.
#[test]
fn picking_tells_walls_from_rims() {
    for frame in frames() {
        let brep = fixture(1, &frame).brep;
        let inquiry = Inquiry::new(&brep).unwrap();
        let shoot = |z: f64| {
            let from = frame.point_at(9.0, 2.0, z);
            let aperture = Aperture::radius(0.05);
            inquiry.pick(from, -frame.x(), aperture).unwrap().unwrap()
        };
        let wall = shoot(1.0);
        assert!(matches!(wall.entity, Entity::Face(_)), "{wall:?}");
        assert!((wall.depth - 5.0).abs() < 1e-9);
        let rim = shoot(1.98);
        let Entity::Edge(e) = rim.entity else {
            panic!("{rim:?}")
        };
        let carrier = &brep.curves[brep.edges[e.0].curve.0];
        assert!(!matches!(carrier, BrepCurve::Line(_)));
        assert!((rim.offset - 0.02).abs() < 1e-6, "{rim:?}");
    }
}

/// Length of a defining curve by Gauss quadrature.
fn length(path: Path) -> f64 {
    region(&[vec![path]]).length
}

/// Plane sections of the ellipsoid are ellipses, also those through the
/// poles, on spline pieces.
#[test]
fn sections_of_the_ellipsoid_are_ellipses() {
    let planes = [
        vec![
            (v3(0.0, 0.7, 0.0), v3(0.0, 1.0, 0.0)),
            (v3(0.0, 0.0, 0.0), v3(0.0, 0.0, 1.0)),
        ],
        vec![
            (v3(0.1, 0.2, 0.0), v3(0.3, 0.5, 0.4)),
            (v3(0.0, 0.0, 0.0), v3(0.6, 0.0, 0.8)),
            (v3(0.0, 0.3, 0.2), v3(0.2, 0.05, 1.0)),
        ],
    ];
    for (frame, planes) in frames().into_iter().zip(planes) {
        let brep = spheroid(&frame);
        let inquiry = Inquiry::new(&brep).unwrap();
        for (o, n) in planes {
            let n = n.normalized().unwrap();
            // Semi-axes of the parallel section through the centre, by the
            // map to the unit ball, and its share of the size.
            let m = v3(n.x, 2.0 * n.y, n.z);
            let depth = n.dot(o) / m.norm();
            let share = (1.0 - depth * depth).sqrt();
            let short = 1.0;
            let long = 2.0 / m.norm();
            let plane = Frame::new(
                frame.point_at(o.x, o.y, o.z),
                along(&frame, n),
                along(&frame, v3(0.9, 0.1, 0.3)),
            )
            .unwrap();
            let found = inquiry.section(&plane).unwrap();
            let area = PI * short * long * share * share;
            assert!(
                (found.area - area).abs() < 1e-8,
                "{n:?}: {} {area}",
                found.area
            );
            let rim = conic(
                Point2::new(0.0, 0.0),
                Point2::new(long * share, 0.0),
                Point2::new(0.0, short * share),
                0.0,
                TAU,
            );
            assert!((found.perimeter - length(rim)).abs() < 1e-8, "{n:?}");
            let [region] = &found.regions[..] else {
                panic!("{found:?}")
            };
            assert!(region.holes.is_empty());
            let spline = |p: &OutlinePiece| matches!(p, OutlinePiece::Spline { .. });
            assert!(region.outer.pieces.iter().all(spline));
            // The centre of the ellipse.
            let c = v3(n.x, 4.0 * n.y, n.z) * (n.dot(o) / m.norm_sq());
            let centre = plane.to_local(frame.point_at(c.x, c.y, c.z));
            let off = region.centroid - Point2::new(centre.x, centre.y);
            assert!(off.norm() < 1e-8, "{off:?}");
        }
    }
}

/// Area, perimeter and number of holes of a section of a solid.
fn cut(index: usize, frame: &Frame, o: Vec3, n: Vec3) -> (f64, f64, usize) {
    let brep = solid(index, frame).0;
    let hint = if n.x.abs() < 0.6 {
        frame.x()
    } else {
        frame.y()
    };
    let origin = frame.point_at(o.x, o.y, o.z);
    let plane = Frame::new(origin, along(frame, n), hint).unwrap();
    let s = Inquiry::new(&brep).unwrap().section(&plane).unwrap();
    let holes = s.regions.iter().map(|r| r.holes.len()).sum();
    (s.area, s.perimeter, holes)
}

fn assert_cut(found: (f64, f64, usize), area: f64, length: f64, holes: usize) {
    assert!((found.0 - area).abs() < 1e-8, "{found:?} {area}");
    assert!((found.1 - length).abs() < 1e-8, "{found:?} {length}");
    assert_eq!(found.2, holes);
}

/// Across the sweep, and a slanted section of the elliptic cylinder.
#[test]
fn sections_of_the_extrusions_have_the_measures_of_the_profiles() {
    for frame in frames().into_iter().skip(1) {
        // Volume and lateral area over the height.
        let blob = fixture(0, &frame).mass;
        let area = blob.volume / 1.5;
        let found = cut(0, &frame, v3(0.0, 0.0, 0.4), v3(0.0, 0.0, 1.0));
        assert_cut(found, area, (blob.area - 2.0 * area) / 1.5, 2);
        let rim = conic(
            Point2::new(0.0, 0.0),
            Point2::new(3.0, 0.0),
            Point2::new(0.0, 1.2),
            0.0,
            TAU,
        );
        let middle = v3(1.0, 2.0, 1.0);
        let found = cut(1, &frame, middle, v3(0.0, 0.0, 1.0));
        assert_cut(found, 3.6 * PI, length(rim), 0);
        let n = v3(0.1, 0.2, 1.0).normalized().unwrap();
        let slanted = cut(1, &frame, middle, n);
        assert!((slanted.0 - 3.6 * PI / n.z).abs() < 1e-8);
    }
}

/// Through the axis, where the poles are: the profile and its mirror image,
/// without the axis. Two of the planes hold the seam or its opposite.
#[test]
fn sections_through_the_axis_show_the_profile_twice() {
    for (index, profile, axis) in [(3, vase().1, 6.0), (5, dome().1, 2.5)] {
        let r = region(&[profile]);
        for (frame, angle) in [(0, 0.0), (1, 0.4), (0, 0.5 * PI)] {
            let (s, c) = sincos(angle);
            let found = cut(index, &frames()[frame], v3(0.0, 1.0, 0.0), v3(s, 0.0, c));
            assert_cut(found, 2.0 * r.area, 2.0 * (r.length - axis), 0);
        }
    }
}

/// Distances of the ellipsoid from an analytic neighbour and a copy of
/// itself, along its axes.
#[test]
fn clearances_along_the_axes_of_the_ellipsoid() {
    for frame in frames().into_iter().take(1) {
        let brep = spheroid(&frame);
        let at = |x: f64, y: f64, z: f64| {
            Frame::new(
                frame.point_at(x, y, z),
                along(&frame, v3(0.3, 0.2, 1.0)),
                frame.x(),
            )
            .unwrap()
        };
        let ball = |f: Frame| build::sphere(&f, 0.5).unwrap();
        for (x, y, z, want) in [
            (0.0, 3.0, 0.0, 0.5),
            (2.0, 0.0, 0.0, 0.5),
            (0.0, -2.7, 0.0, 0.2),
        ] {
            let found = distance(&brep, &ball(at(x, y, z))).unwrap();
            assert!(matches!(found, Clearance::Apart { .. }));
            assert!((found.distance() - want).abs() < 1e-9, "{found:?}");
            let [a, b] = found.witness().unwrap();
            assert!((a.point.dist(b.point) - want).abs() < 1e-9);
        }
        let shift = |v: Vec3| Transform::translation(along(&frame, v)).unwrap();
        let copy = |v: Vec3| transform(&brep, &shift(v)).unwrap();
        // End to end, with one point next to the other.
        let found = distance(&brep, &copy(v3(0.0, 4.3, 0.0))).unwrap();
        assert!((found.distance() - 0.3).abs() < 1e-9, "{found:?}");
        let found = distance(&brep, &copy(v3(2.5, 0.0, 0.0))).unwrap();
        assert!((found.distance() - 0.5).abs() < 1e-9, "{found:?}");
        let found = distance(&brep, &copy(v3(1.2, 0.5, 0.1))).unwrap();
        assert!(matches!(found, Clearance::Interfering { .. }), "{found:?}");
        // A plate at its end.
        let plate = |y: f64| {
            let f = Frame::new(frame.point_at(0.0, y, 0.0), frame.y(), frame.x()).unwrap();
            build::block(&f, [2.0, 2.0, 1.0]).unwrap()
        };
        let found = distance(&brep, &plate(2.75)).unwrap();
        assert!((found.distance() - 0.25).abs() < 1e-9, "{found:?}");
    }
}

#[test]
fn values_of_spline_edges_and_faces() {
    for frame in frames() {
        // The elliptic cylinder: rims and wall.
        let brep = fixture(1, &frame).brep;
        let inquiry = Inquiry::new(&brep).unwrap();
        let rim = length(conic(
            Point2::new(0.0, 0.0),
            Point2::new(3.0, 0.0),
            Point2::new(0.0, 1.2),
            0.0,
            TAU,
        ));
        for (e, edge) in brep.edges.iter().enumerate() {
            if !matches!(brep.curves[edge.curve.0], BrepCurve::Line(_)) {
                let info = inquiry.edge_info(EdgeIx(e)).unwrap();
                assert!((info.length - rim).abs() < 1e-9, "{} {rim}", info.length);
            }
        }
        let wall = brep
            .faces
            .iter()
            .position(|f| matches!(brep.surfaces[f.surface.0], BrepSurface::Spline(_)))
            .unwrap();
        let info = inquiry.face_info(FaceIx(wall)).unwrap();
        assert!((info.area - 2.0 * rim).abs() < 1e-8);
        assert!((info.perimeter - 2.0 * rim).abs() < 1e-8);
        assert!(
            matches!(info.surface, SurfaceKind::Spline { .. }),
            "{info:?}"
        );
        // At the end of the long axis the ellipse bends by a / b².
        let p = inquiry
            .face_at(FaceIx(wall), frame.point_at(4.0, 2.0, 1.0))
            .unwrap();
        assert!((p.normal - frame.x()).norm() < 1e-9);
        let [k, l] = p.curvatures;
        let (most, least) = (k.abs().max(l.abs()), k.abs().min(l.abs()));
        assert!((most - 3.0 / 1.44).abs() < 1e-8 && least < 1e-9, "{k} {l}");

        // The ellipsoid: at the equator 1 around and 1 / 4 along.
        let brep = spheroid(&frame);
        let inquiry = Inquiry::new(&brep).unwrap();
        let info = inquiry.face_info(FaceIx(0)).unwrap();
        let e = 0.75_f64.sqrt();
        let area = TAU * (1.0 + 2.0 / e * atan2(e, 0.5));
        assert!((info.area - area).abs() < 1e-8);
        assert_eq!(info.perimeter, 0.0);
        let p = inquiry
            .face_at(FaceIx(0), frame.point_at(0.6, 0.0, 0.8))
            .unwrap();
        assert!((p.normal - along(&frame, v3(0.6, 0.0, 0.8))).norm() < 1e-9);
        let [k, l] = p.curvatures.map(f64::abs);
        assert!((k.max(l) - 1.0).abs() < 1e-8 && (k.min(l) - 0.25).abs() < 1e-8);
        // The parameter lines give no directions at a pole.
        let pole = inquiry.face_at(FaceIx(0), frame.point_at(0.0, 2.0, 0.0));
        assert!(
            matches!(pole, Err(QueryError::Ambiguous { .. })),
            "{pole:?}"
        );
    }
    let brep = fixture(0, &frames()[0]).brep;
    let inquiry = Inquiry::new(&brep).unwrap();
    let kinds = (0..brep.edges.len()).map(|e| inquiry.edge_info(EdgeIx(e)).unwrap().curve);
    let closed = |k: &CurveKind| {
        matches!(
            k,
            CurveKind::Spline {
                degree: 3,
                closed: true
            }
        )
    };
    assert_eq!(kinds.filter(closed).count(), 2);
}

/// A plane face level with the border of a spline face, beyond which the
/// nearest surface points lie off to the side: the faces do not cross. The
/// distance is OpenCascade's.
#[test]
fn faces_beyond_the_border_of_a_spline_are_apart() {
    let get = |k: usize| fixture(k, &Frame::world()).brep;
    let axis = v3(0.7802463014755063, -0.624019402653735, 0.042608615859576676);
    let shift = v3(-0.7481045528506559, -0.6656970424570988, 2.9797551433755896);
    let turn = Transform::rotation(v3(0.0, 0.0, 0.0), axis, 4.702139811722581).unwrap();
    let there = turn.then(&Transform::translation(shift).unwrap()).unwrap();
    let found = distance(&get(2), &transform(&get(6), &there).unwrap()).unwrap();
    assert!(matches!(found, Clearance::Apart { .. }), "{found:?}");
    assert!((found.distance() - 0.029495328036341452).abs() < 1e-9);
}

/// Contacts that no certified margin decides are refused by type.
#[test]
fn undecided_configurations_are_refused() {
    let frame = Frame::world();
    let brep = spheroid(&frame);
    let inquiry = Inquiry::new(&brep).unwrap();
    // A plane touching the pole, and one touching the side.
    for (o, n) in [
        (v3(0.0, 2.0, 0.0), v3(0.0, 1.0, 0.0)),
        (v3(0.0, 0.0, 1.0), v3(0.0, 0.0, 1.0)),
    ] {
        let plane = Frame::new(o, n, v3(1.0, 0.0, 0.0)).unwrap();
        let found = inquiry.section(&plane);
        assert!(
            matches!(
                found,
                Err(QueryError::Tangent { .. } | QueryError::Ambiguous { .. })
            ),
            "{found:?}"
        );
    }
    // Clear of it, there is nothing.
    let plane = Frame::new(v3(0.0, 2.1, 0.0), v3(0.0, 1.0, 0.0), v3(1.0, 0.0, 0.0)).unwrap();
    assert!(inquiry.section(&plane).unwrap().is_empty());
}

/// More than the largest differences from OpenCascade in the full comparison
/// of 1,600 questions: 4.7e-12, 2.7e-15, 2.2e-14, 3.5e-6, 2.7e-15. The areas
/// are those of its own section curves, fitted within a tolerance.
const AGREED: [f64; 5] = [1e-9, 1e-9, 1e-9, 1e-5, 1e-9];

/// OpenCascade's boxes, points, rays, planes and pairs on the fixtures in
/// the world placement; the pinned file is a sample.
fn compare(kinds: &[&str]) {
    let path = std::env::var("GEOCORE_SPLINE_REFERENCE");
    let text = path.map_or_else(
        |_| include_str!("spline_reference.tsv").to_owned(),
        |p| std::fs::read_to_string(p).unwrap(),
    );
    let ready: Vec<(Brep, Inquiry)> = (0..COUNT)
        .map(|k| {
            let brep = fixture(k, &Frame::world()).brep;
            let inquiry = Inquiry::new(&brep).unwrap();
            (brep, inquiry)
        })
        .collect();
    let mut worst = [(); 5].map(|()| (0.0_f64, String::new()));
    let (mut count, mut refused, mut wrong) = ([0; 5], Vec::new(), Vec::new());
    for line in text.lines() {
        let fields: Vec<&str> = line.split('\t').collect();
        if !kinds.contains(&fields[0]) {
            continue;
        }
        let number = |k: usize| -> f64 { fields[k].parse().unwrap() };
        let vector = |k: usize| v3(number(k), number(k + 1), number(k + 2));
        let solid: usize = fields[1].parse().unwrap();
        let (brep, mine) = &ready[solid];
        let hint = |n: Vec3| {
            if n.x.abs() < 0.6 {
                v3(1.0, 0.0, 0.0)
            } else {
                v3(0.0, 1.0, 0.0)
            }
        };
        let (kind, found) = match fields[0] {
            "box" => {
                let d = vector(2);
                let frame = Frame::new(v3(0.0, 0.0, 0.0), d, hint(d)).unwrap();
                let gap = bounds_in(brep, &frame).map(|b| {
                    // Its search may stop short of the extreme: by 1e-3 on
                    // the slice of the vase. The profile bounds the rest.
                    let shape = known(solid);
                    let (low, high) = (-shape.support(-d), shape.support(d));
                    let own = (b.min.z - low).abs().max((b.max.z - high).abs());
                    own.max(b.min.z - number(5)).max(number(6) - b.max.z)
                });
                (0, gap)
            }
            "point" => {
                let d = mine.signed_distance(vector(2));
                (1, d.map(|d| (d.value() - number(5)).abs()))
            }
            "ray" => {
                let want: Vec<f64> = (8..fields.len()).map(number).collect();
                let hits = mine.ray_cast(vector(2), vector(5)).map(|hits| {
                    assert_eq!(hits.len(), want.len(), "{line}: {hits:?}");
                    let gaps = hits.iter().zip(&want).map(|(h, w)| (h.parameter - w).abs());
                    gaps.fold(0.0, f64::max)
                });
                (2, hits)
            }
            "plane" => {
                let n = vector(5);
                let plane = Frame::new(vector(2), n, hint(n)).unwrap();
                (3, mine.section(&plane).map(|s| (s.area - number(8)).abs()))
            }
            "pair" => {
                let other: usize = fields[2].parse().unwrap();
                let turn = Transform::rotation(v3(0.0, 0.0, 0.0), vector(6), number(9)).unwrap();
                let there = turn
                    .then(&Transform::translation(vector(3)).unwrap())
                    .unwrap();
                let moved = transform(&ready[other].0, &there).unwrap();
                let theirs = Inquiry::new(&moved).unwrap();
                let overlap = fields[10] == "overlap";
                let gap = mine.distance(&theirs).map(|f| match f {
                    Clearance::Apart {
                        distance, witness, ..
                    } if !overlap => {
                        let [a, b] = witness.map(|w| w.point);
                        assert!((a.dist(b) - distance).abs() < 1e-9, "{line}");
                        // Its search may stop short of the minimum.
                        (distance - number(10)).max(0.0)
                    }
                    Clearance::Interfering { at } if overlap => {
                        for solid in [mine, &theirs] {
                            let class = solid.classify(at);
                            assert_ne!(class, Ok(PointClass::Outside), "{line}: {at:?}");
                        }
                        0.0
                    }
                    f => {
                        wrong.push(format!("{f:?} at {line}"));
                        0.0
                    }
                });
                (4, gap)
            }
            _ => panic!("{line}"),
        };
        count[kind] += 1;
        match found {
            Ok(gap) if gap > worst[kind].0 => worst[kind] = (gap, line.to_owned()),
            Ok(_) => {}
            Err(why) => refused.push(format!("{why:?} at {line}")),
        }
    }
    println!(
        "{count:?}, {} refused, {} wrong",
        refused.len(),
        wrong.len()
    );
    for r in &refused {
        println!("refused {r}");
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
    for w in &worst {
        println!("{:.2e} {}", w.0, w.1);
    }
    assert!(refused.is_empty(), "{refused:#?}");
    assert_eq!(count.iter().filter(|n| **n >= 8).count(), kinds.len());
    for (w, agreed) in worst.iter().zip(AGREED) {
        assert!(w.0 <= agreed, "{w:?}");
    }
}

#[test]
fn spline_answers_agree_with_opencascade_at_points() {
    compare(&["box", "point", "ray"]);
}

#[test]
fn spline_answers_agree_with_opencascade_on_planes() {
    compare(&["plane"]);
}

#[test]
fn spline_answers_agree_with_opencascade_between_solids() {
    compare(&["pair"]);
}
