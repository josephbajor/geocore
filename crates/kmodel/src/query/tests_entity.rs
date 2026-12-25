//! Values of single edges, faces and vertices.
//!
//! Oracles: closed forms of the primitives and of trimmed faces (partial
//! turns, caps, an oblique cut whose rim is an ellipse); curvatures checked
//! against differences of the normal along the surface; sums over entities
//! against the whole-body measure.

use super::tests_zoo::{Random, lipped, rounded, zoo};
use super::{CurveKind, Entity, Inquiry, PointClass, QueryError, SurfaceKind};
use crate::brep::{Brep, EdgeIx, FaceIx, VertexIx};
use crate::build::{
    Profile, ProfileSegment, RevolveAxis, RevolveSweep, block, cone, cylinder, revolve_profile,
    sphere, torus,
};
use crate::measure;
use crate::measure::tests::{bevelled_cylinder, dir, frames, half_torus, spherical_cap};
use core::f64::consts::PI;
use kgeom::vec::{Point2, Vec2, Vec3};

const TAU: f64 = 2.0 * PI;

fn near(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

/// The faces of a carrier class with their values.
fn faces(q: &Inquiry, want: impl Fn(&SurfaceKind) -> bool) -> Vec<super::FaceInfo> {
    (0..q.brep().faces.len())
        .map(|f| q.face_info(FaceIx(f)).unwrap())
        .filter(|i| want(&i.surface))
        .collect()
}

#[test]
fn faces_of_primitives_report_their_defining_values() {
    for base in frames() {
        let q = Inquiry::new(&cylinder(&base, 1.2, 3.0).unwrap()).unwrap();
        let wall = faces(&q, |s| matches!(s, SurfaceKind::Cylinder { .. }));
        let [w] = wall[..] else { panic!("{wall:?}") };
        let SurfaceKind::Cylinder { axis, radius, .. } = w.surface else {
            panic!()
        };
        assert!(radius == 1.2 && axis.cross(base.z()).norm() < 1e-15 && w.convex);
        assert!(near(w.area, TAU * 1.2 * 3.0, 1e-12) && near(w.perimeter, 2.0 * TAU * 1.2, 1e-12));
        assert!(w.u == (0.0, TAU) && near(w.v.0, 0.0, 1e-14) && near(w.v.1, 3.0, 1e-14));

        let q = Inquiry::new(&cone(&base, 2.0, 0.5, 3.0).unwrap()).unwrap();
        let wall = faces(&q, |s| matches!(s, SurfaceKind::Cone { .. }));
        let [w] = wall[..] else { panic!("{wall:?}") };
        let SurfaceKind::Cone {
            apex,
            axis,
            half_angle,
        } = w.surface
        else {
            panic!()
        };
        assert!(apex.dist(base.point_at(0.0, 0.0, 4.0)) < 1e-13);
        assert!((axis + base.z()).norm() < 1e-14, "{axis:?}");
        assert!(near(half_angle, 0.5_f64.atan_(), 1e-15));
        let slant = (1.5_f64 * 1.5 + 9.0).sqrt();
        assert!(near(w.area, PI * 2.5 * slant, 1e-11) && w.u == (0.0, TAU));
        assert!(near(w.v.1 - w.v.0, slant, 1e-13), "{w:?}");

        let q = Inquiry::new(&sphere(&base, 1.3).unwrap()).unwrap();
        let w = q.face_info(FaceIx(0)).unwrap();
        assert!(near(w.area, 4.0 * PI * 1.69, 1e-12) && w.perimeter == 0.0);
        assert!(w.u == (0.0, TAU) && w.v == (-PI / 2.0, PI / 2.0));

        let q = Inquiry::new(&torus(&base, 2.0, 0.6).unwrap()).unwrap();
        let w = q.face_info(FaceIx(0)).unwrap();
        assert!(near(w.area, TAU * TAU * 1.2, 1e-11));
        assert!(w.u == (0.0, TAU) && w.v == (0.0, TAU), "{w:?}");

        let q = Inquiry::new(&block(&base, [2.0, 3.0, 4.0]).unwrap()).unwrap();
        let mut areas: Vec<f64> = (0..6)
            .map(|f| {
                let i = q.face_info(FaceIx(f)).unwrap();
                let SurfaceKind::Plane { normal, .. } = i.surface else {
                    panic!()
                };
                // Outward, and the chart extent spans the rectangle.
                let e = q.brep().faces[f].loops[0].uses[0].edge;
                let p = q.edge_info(e).unwrap().ends[0];
                assert!((p - base.origin()).dot(normal) > 0.9);
                assert!(near((i.u.1 - i.u.0) * (i.v.1 - i.v.0), i.area, 1e-12));
                i.area
            })
            .collect();
        areas.sort_by(f64::total_cmp);
        let want = [6.0, 6.0, 8.0, 8.0, 12.0, 12.0];
        assert!(areas.iter().zip(want).all(|(a, b)| near(*a, b, 1e-12)));
    }
}

/// The arc tangent through the deterministic library.
trait Atan {
    fn atan_(self) -> f64;
}
impl Atan for f64 {
    fn atan_(self) -> f64 {
        kcore::math::atan(self)
    }
}

#[test]
fn trimmed_faces_report_their_chart_extent() {
    for base in frames() {
        // A ring segment: 1 ≤ ρ ≤ 2, height 1, turned by 200 degrees.
        let to = |x: f64, y: f64| ProfileSegment::Line {
            to: Point2::new(x, y),
        };
        let profile = Profile {
            outer: vec![to(2.0, 0.0), to(2.0, 1.0), to(1.0, 1.0), to(1.0, 0.0)],
            holes: vec![],
        };
        let axis = RevolveAxis {
            origin: Point2::new(0.0, 0.0),
            direction: Vec2::new(0.0, 1.0),
        };
        let turn = 200.0_f64.to_radians();
        let part = revolve_profile(&base, &profile, axis, RevolveSweep::Angle(turn)).unwrap();
        let q = Inquiry::new(&part).unwrap();
        let walls = faces(&q, |s| matches!(s, SurfaceKind::Cylinder { .. }));
        assert_eq!(walls.len(), 2);
        for w in &walls {
            let SurfaceKind::Cylinder { radius, .. } = w.surface else {
                panic!()
            };
            assert_eq!(w.convex, radius > 1.5);
            assert!(near(w.u.1 - w.u.0, turn, 1e-9), "{w:?}");
            assert!(near(w.v.1 - w.v.0, 1.0, 1e-12) && near(w.area, turn * radius, 1e-11));
        }

        // Half torus: half a turn about the axis, the whole tube.
        let q = Inquiry::new(&half_torus(&base, 1.6, 0.5)).unwrap();
        let w = faces(&q, |s| matches!(s, SurfaceKind::Torus { .. }))[0];
        assert!(
            near(w.u.1 - w.u.0, PI, 1e-9) && near(w.v.1 - w.v.0, TAU, 1e-9),
            "{w:?}"
        );

        // A cap about the chart's pole and one across its equator.
        let r = 1.5;
        for (n, d) in [([0.0, 0.0, 1.0], 0.9), ([1.0, 0.0, 0.0], 0.9)] {
            let spin = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let cap = spherical_cap(&base, r, n, d, spin);
            let q = Inquiry::new(&cap).unwrap();
            let w = faces(&q, |s| matches!(s, SurfaceKind::Sphere { .. }))[0];
            let half = kcore::math::atan2((r * r - d * d).sqrt(), d);
            if n[2] == 1.0 {
                assert_eq!(w.u, (0.0, TAU));
                assert!(
                    near(w.v.0, PI / 2.0 - half, 1e-9) && w.v.1 == PI / 2.0,
                    "{w:?}"
                );
            } else {
                assert!(near(w.u.1 - w.u.0, 2.0 * half, 1e-9), "{w:?}");
                assert!(near(w.v.0, -half, 1e-9) && near(w.v.1, half, 1e-9), "{w:?}");
            }
        }

        // Fillets: a quarter of the tube, a quarter of a cylinder, an
        // eighth of a ball.
        let q = Inquiry::new(&lipped(&base)).unwrap();
        for w in faces(&q, |s| matches!(s, SurfaceKind::Torus { .. })) {
            assert!(near(w.v.1 - w.v.0, PI / 2.0, 1e-9), "{w:?}");
        }
        let q = Inquiry::new(&rounded(&base)).unwrap();
        let strips = faces(&q, |s| matches!(s, SurfaceKind::Cylinder { .. }));
        assert_eq!(strips.len(), 8);
        assert!(strips.iter().all(|w| near(w.u.1 - w.u.0, PI / 2.0, 1e-9)));
        let corners = faces(&q, |s| matches!(s, SurfaceKind::Sphere { .. }));
        assert_eq!(corners.len(), 4);
        assert!(corners.iter().all(|w| near(w.area, 0.5 * PI * 0.09, 1e-12)));
    }
}

#[test]
fn edges_report_length_ends_and_points() {
    for base in frames() {
        let q = Inquiry::new(&block(&base, [2.0, 3.0, 4.0]).unwrap()).unwrap();
        let mut total = 0.0;
        for e in 0..12 {
            let i = q.edge_info(EdgeIx(e)).unwrap();
            let [a, b] = i.ends;
            assert!(near(i.length, a.dist(b), 1e-14));
            let [v, w] = i.vertices.unwrap();
            assert_eq!([q.vertex_point(v), q.vertex_point(w)], [Ok(a), Ok(b)]);
            let m = q.edge_at_fraction(EdgeIx(e), 0.25).unwrap();
            assert!(m.point.dist(a + (b - a) * 0.25) < 1e-14 && m.curvature == 0.0);
            assert!((m.tangent * i.length).dist(b - a) < 1e-13);
            total += i.length;
        }
        assert!(near(total, 36.0, 1e-12));

        // The rim of an oblique cut: an ellipse, semi-axes r/cos and r.
        let (r, degrees) = (1.0, 25.0_f64);
        let q = Inquiry::new(&bevelled_cylinder(&base, r, 2.0, degrees)).unwrap();
        let (_, cos) = kcore::math::sincos(degrees.to_radians());
        let rim = (0..q.brep().edges.len())
            .map(EdgeIx)
            .find(|&e| matches!(q.edge_info(e).unwrap().curve, CurveKind::Ellipse { .. }))
            .unwrap();
        let i = q.edge_info(rim).unwrap();
        let CurveKind::Ellipse {
            center,
            major_axis,
            major_radius: a,
            minor_radius: b,
            ..
        } = i.curve
        else {
            panic!()
        };
        assert!(near(a, r / cos, 1e-14) && b == r && i.vertices.is_none());
        // Perimeter by the arithmetic–geometric mean.
        let (mut x, mut y, mut sum, mut two) = (a, b, 0.5 * (a * a + b * b), 0.5);
        while (x - y).abs() > 1e-15 {
            two *= 2.0;
            let c = 0.5 * (x - y);
            (x, y) = (0.5 * (x + y), (x * y).sqrt());
            sum -= 0.5 * two * c * c * 2.0;
        }
        let perimeter = TAU * sum / x;
        assert!(near(i.length, perimeter, 1e-12), "{} {perimeter}", i.length);
        // A quarter of the length is a quarter of the curve.
        for (share, along) in [(0.0, a), (0.25, 0.0), (0.5, -a), (0.75, 0.0), (1.0, a)] {
            let p = q.edge_at_fraction(rim, share).unwrap();
            assert!(
                near((p.point - center).dot(major_axis), along, 1e-11),
                "{p:?}"
            );
            assert!(near(p.tangent.norm(), 1.0, 1e-15));
            let k = if along == 0.0 {
                b / (a * a)
            } else {
                a / (b * b)
            };
            assert!(near(p.curvature, k, 1e-11), "{p:?}");
        }
        // Equal shares cut off equal lengths.
        let (s, t) = (
            q.edge_at_fraction(rim, 0.1).unwrap().parameter,
            q.edge_at_fraction(rim, 0.6).unwrap().parameter,
        );
        assert!(near(t - s, PI, 1e-11));
    }
}

#[test]
fn normals_and_curvatures_follow_the_surface() {
    for base in frames() {
        let local = |v: [f64; 3]| dir(&base, v);
        // The inner and outer equator of a torus; inner is a saddle.
        let q = Inquiry::new(&torus(&base, 2.0, 0.6).unwrap()).unwrap();
        for (x, second) in [(2.6, 1.0 / 2.6), (1.4, -1.0 / 1.4)] {
            let p = q.face_at(FaceIx(0), base.point_at(x, 0.0, 0.0)).unwrap();
            assert!(near(p.curvatures[0], 1.0 / 0.6, 1e-13), "{p:?}");
            assert!(near(p.curvatures[1], second, 1e-13), "{p:?}");
            assert!(near(p.directions[0].dot(base.z()).abs(), 1.0, 1e-13));
            assert!((p.normal - local([(x - 2.0) / 0.6, 0.0, 0.0])).norm() < 1e-13);
        }
        for (name, solid) in zoo(&base) {
            let q = Inquiry::new(&solid).unwrap();
            let mut random = Random::new(3);
            let mut asked = 0;
            for _ in 0..40 {
                let near_point = q.closest_point(random.point(base.origin(), 2.5)).unwrap();
                let Entity::Face(f) = near_point.entity else {
                    continue;
                };
                let p = q.face_at(f, near_point.point).unwrap();
                assert!(near(p.normal.norm(), 1.0, 1e-14), "{name}");
                assert!(p.curvatures[0].abs() >= p.curvatures[1].abs());
                assert!(near(p.directions[0].dot(p.directions[1]), 0.0, 1e-14));
                // Outward: a step along the normal leaves the material.
                let step = 1e-4;
                for (s, class) in [(step, PointClass::Outside), (-step, PointClass::Inside)] {
                    assert_eq!(q.classify(p.point + p.normal * s), Ok(class), "{name}");
                }
                // Weingarten: the normal turns at the curvature's rate.
                for (k, d) in p.curvatures.iter().zip(p.directions) {
                    assert!(near(d.dot(p.normal), 0.0, 1e-14), "{name}");
                    let h = 1e-5;
                    let side = |s: f64| q.face_at(f, back(&q, p.point + d * s, f));
                    let (Ok(a), Ok(b)) = (side(h), side(-h)) else {
                        continue;
                    };
                    let turn = (a.normal - b.normal) * (0.5 / h);
                    assert!((turn - d * *k).norm() < 1e-6, "{name}: {turn:?} {k} {d:?}");
                }
                asked += 1;
            }
            assert!(asked > 5, "{name}: {asked}");
        }
    }
}

/// `p` moved onto the boundary near a face.
fn back(q: &Inquiry, p: Vec3, _: FaceIx) -> Vec3 {
    q.closest_point(p).unwrap().point
}

#[test]
fn entity_values_add_up_to_the_body_and_bad_requests_are_typed() {
    for base in frames() {
        for (name, solid) in zoo(&base) {
            let q = Inquiry::new(&solid).unwrap();
            let infos: Vec<_> = (0..solid.faces.len())
                .map(|f| q.face_info(FaceIx(f)).unwrap())
                .collect();
            let area: f64 = infos.iter().map(|i| i.area).sum();
            let whole = measure::area(&solid).unwrap();
            assert!(near(area, whole, 1e-12 * whole), "{name}");
            // Every edge bounds two faces (or one twice).
            let edges: f64 = (0..solid.edges.len())
                .map(|e| q.edge_info(EdgeIx(e)).unwrap().length)
                .sum();
            let around: f64 = infos.iter().map(|i| i.perimeter).sum();
            assert!(near(around, 2.0 * edges, 1e-11), "{name}: {around} {edges}");
            for i in &infos {
                assert!(i.u.1 > i.u.0 && i.v.1 > i.v.0, "{name}: {i:?}");
            }
        }
        let q = Inquiry::new(&block(&base, [2.0; 3]).unwrap()).unwrap();
        let invalid = |r: Result<(), QueryError>| {
            assert!(matches!(r, Err(QueryError::InvalidInput { .. })), "{r:?}");
        };
        invalid(q.vertex_point(VertexIx(99)).map(drop));
        invalid(q.edge_info(EdgeIx(99)).map(drop));
        invalid(q.face_info(FaceIx(99)).map(drop));
        invalid(q.edge_at(EdgeIx(0), f64::NAN).map(drop));
        invalid(q.edge_at_fraction(EdgeIx(0), 1.5).map(drop));
        invalid(q.face_at(FaceIx(0), base.origin()).map(drop));
        invalid(
            q.face_at(FaceIx(0), Vec3::new(f64::NAN, 0.0, 0.0))
                .map(drop),
        );
        assert!(matches!(
            Inquiry::new(&Brep::default()).map(drop),
            Ok(()) | Err(QueryError::Empty)
        ));
    }
}
