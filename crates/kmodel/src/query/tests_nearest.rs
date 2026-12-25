//! Nearest points, signed distance and classification.
//!
//! Oracles: closed-form distance functions of the primitives; a fine mesh
//! of every other solid, whose vertices lie on the boundary and so bound
//! the distance from above, and from below up to the mesh spacing; and the
//! general engine's own point location ([`crate::boolean::point_in_brep`]),
//! which shares no code with the ray and nearest-point classification.

use super::tests_zoo::{Random, zoo};
use super::{Entity, Inquiry, PointClass, QueryError, classify, closest_point, signed_distance};
use crate::boolean::point_in_brep;
use crate::boolean::{BoolOp, boolean};
use crate::brep::Brep;
use crate::build::{block, cone, cylinder, sphere, torus};
use crate::measure::tests::{frames, sub};
use crate::tess::{TessOptions, tessellate};
use kgeom::vec::Vec3;

#[test]
fn nearest_points_agree_with_meshes_and_membership_with_the_engine() {
    for (round, base) in frames().into_iter().enumerate() {
        for (name, solid) in zoo(&base) {
            let inquiry = Inquiry::new(&solid).unwrap();
            let mut options = TessOptions::new(4e-3);
            options.max_edge_len = Some(0.4);
            let mesh = tessellate(&solid, &options).unwrap();
            let mut random = Random::new(7 + round as u64);
            let reach = super::bounds(&solid).unwrap();
            let (mut inside, mut asked) = (0, 0);
            for k in 0..30 {
                let p = if k % 3 == 0 {
                    random.point(base.origin(), 4.0)
                } else {
                    let u = random.point(Vec3::new(0.5, 0.5, 0.5), 0.5);
                    let size = reach.max - reach.min;
                    reach.min + Vec3::new(size.x * u.x, size.y * u.y, size.z * u.z)
                };
                let near = match inquiry.closest_point(p) {
                    Ok(near) => near,
                    Err(e) => panic!("{name}: {p:?}: {e:?}"),
                };
                asked += 1;
                assert!((near.distance - p.dist(near.point)).abs() < 1e-14);
                assert!(near.tolerance <= 1e-8, "{name}: {near:?}");
                let vertex = mesh
                    .positions
                    .iter()
                    .map(|q| q.dist(p))
                    .fold(f64::INFINITY, f64::min);
                assert!(
                    near.distance <= vertex + 1e-12 && vertex <= near.distance + 0.4,
                    "{name}: {near:?} from {p:?} against mesh {vertex}"
                );
                // The point is on the boundary.
                match inquiry.classify(near.point) {
                    Ok(PointClass::OnBoundary(e)) => assert_eq!(e, near.entity, "{name}"),
                    other => panic!("{name}: {near:?} classified {other:?}"),
                }
                let class = inquiry.classify(p).unwrap();
                let engine = point_in_brep(&solid, p).unwrap();
                assert_eq!(class == PointClass::Inside, engine, "{name}: {p:?}");
                let signed = inquiry.signed_distance(p).unwrap();
                assert_eq!(signed.class, class, "{name}: {p:?}");
                inside += usize::from(engine);
            }
            assert!(inside > 0 && inside < asked, "{name}: {inside} of {asked}");
        }
    }
}

/// Signed distance of a convex or simple solid at a local point.
type Field = fn([f64; 3]) -> f64;

/// A solid placed in a frame.
type Placed = fn(&kgeom::frame::Frame) -> Brep;

fn hypot(a: f64, b: f64) -> f64 {
    (a * a + b * b).sqrt()
}

/// Signed distance of the solid of revolution of a convex polygon given by
/// its edges `(point, outward unit normal)` and corners.
fn half_planes(q: [f64; 2], lines: &[([f64; 2], [f64; 2])], corners: &[[f64; 2]]) -> f64 {
    let depth = lines
        .iter()
        .map(|(p, n)| (q[0] - p[0]) * n[0] + (q[1] - p[1]) * n[1])
        .fold(f64::NEG_INFINITY, f64::max);
    if depth <= 0.0 {
        return depth;
    }
    // Outside: the nearest point of the segments between the corners.
    (0..corners.len() - 1)
        .map(|i| {
            let (a, b) = (corners[i], corners[i + 1]);
            let (d, w) = ([b[0] - a[0], b[1] - a[1]], [q[0] - a[0], q[1] - a[1]]);
            let t = (w[0] * d[0] + w[1] * d[1]) / (d[0] * d[0] + d[1] * d[1]);
            let t = t.clamp(0.0, 1.0);
            hypot(w[0] - t * d[0], w[1] - t * d[1])
        })
        .fold(f64::INFINITY, f64::min)
}

#[test]
fn signed_distances_match_closed_forms() {
    let fields: [(&str, Placed, Field); 6] = [
        (
            "block",
            |f| block(f, [2.0, 3.0, 4.0]).unwrap(),
            |p| {
                let g = [p[0].abs() - 1.0, p[1].abs() - 1.5, p[2].abs() - 2.0];
                let out = g.map(|v| v.max(0.0));
                let d = hypot(hypot(out[0], out[1]), out[2]);
                if d > 0.0 { d } else { g[0].max(g[1]).max(g[2]) }
            },
        ),
        (
            "cylinder",
            |f| cylinder(f, 1.0, 3.0).unwrap(),
            |p| {
                let q = [hypot(p[0], p[1]), p[2]];
                half_planes(
                    q,
                    &[
                        ([1.0, 0.0], [1.0, 0.0]),
                        ([0.0, 3.0], [0.0, 1.0]),
                        ([0.0, 0.0], [0.0, -1.0]),
                    ],
                    &[[0.0, 0.0], [1.0, 0.0], [1.0, 3.0], [0.0, 3.0]],
                )
            },
        ),
        (
            "cone",
            |f| cone(f, 2.0, 0.5, 3.0).unwrap(),
            |p| {
                let q = [hypot(p[0], p[1]), p[2]];
                let l = hypot(1.5, 3.0);
                half_planes(
                    q,
                    &[
                        ([2.0, 0.0], [3.0 / l, 1.5 / l]),
                        ([0.0, 3.0], [0.0, 1.0]),
                        ([0.0, 0.0], [0.0, -1.0]),
                    ],
                    &[[0.0, 0.0], [2.0, 0.0], [0.5, 3.0], [0.0, 3.0]],
                )
            },
        ),
        (
            "sphere",
            |f| sphere(f, 1.3).unwrap(),
            |p| hypot(hypot(p[0], p[1]), p[2]) - 1.3,
        ),
        (
            "torus",
            |f| torus(f, 2.0, 0.6).unwrap(),
            |p| hypot(hypot(p[0], p[1]) - 2.0, p[2]) - 0.6,
        ),
        (
            "bored block",
            |f| {
                let tool = sub(f, [0.0, 0.0, -3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
                boolean(
                    &block(f, [40.0, 40.0, 2.0]).unwrap(),
                    &cylinder(&tool, 1.0, 6.0).unwrap(),
                    BoolOp::Subtract,
                )
                .unwrap()
            },
            // Valid well inside the outer walls.
            |p| {
                let g = [1.0 - hypot(p[0], p[1]), p[2].abs() - 1.0];
                if g[0] > 0.0 || g[1] > 0.0 {
                    hypot(g[0].max(0.0), g[1].max(0.0))
                } else {
                    g[0].max(g[1])
                }
            },
        ),
    ];
    let mut worst = 0.0_f64;
    for base in frames() {
        for (name, solid, field) in &fields {
            let inquiry = Inquiry::new(&solid(&base)).unwrap();
            let mut random = Random::new(23);
            for k in 0..150 {
                let half = if k % 2 == 0 { 1.4 } else { 4.0 };
                let p = random.point(base.origin(), half);
                let want = field(base.to_local(p).to_array());
                let got = inquiry.signed_distance(p).unwrap();
                worst = worst.max((got.value() - want).abs());
                assert!((got.value() - want).abs() < 1e-13, "{name}: {got:?} {want}");
            }
        }
    }
    assert!(worst > 0.0, "computed independently");
    println!("worst signed distance error {worst:e}");
}

#[test]
fn equidistant_points_have_a_nearest_point_all_the_same() {
    // Centers, axes and spines are at the same distance from a continuum.
    let tilt = [0.0, 0.0, 1.0];
    for base in frames() {
        let ball = sphere(&base, 1.3).unwrap();
        let rod = cylinder(&base, 1.0, 6.0).unwrap();
        let ring = torus(&base, 2.0, 0.6).unwrap();
        let bore = boolean(
            &block(&base, [6.0, 6.0, 6.0]).unwrap(),
            &cylinder(
                &sub(&base, [0.0, 0.0, -4.0], tilt, [1.0, 0.0, 0.0]),
                1.0,
                8.0,
            )
            .unwrap(),
            BoolOp::Subtract,
        )
        .unwrap();
        for (solid, p, want) in [
            (&ball, [0.0, 0.0, 0.0], -1.3),
            (&rod, [0.0, 0.0, 3.0], -1.0),
            (&rod, [0.0, 0.0, 0.5], -0.5),
            (&ring, [0.0, 0.0, 0.0], 1.4),
            (&ring, [0.0, 2.0, 0.0], -0.6),
            (&bore, [0.0, 0.0, 0.4], 1.0),
        ] {
            let p = base.point_at(p[0], p[1], p[2]);
            let got = signed_distance(solid, p).unwrap();
            assert!((got.value() - want).abs() < 1e-13, "{got:?} {want}");
        }
    }
}

#[test]
fn points_on_the_boundary_name_their_entity_and_the_guard_band_is_refused() {
    for base in frames() {
        let cube = block(&base, [2.0, 2.0, 2.0]).unwrap();
        let ring = torus(&base, 2.0, 0.6).unwrap();
        let at = |p: [f64; 3]| base.point_at(p[0], p[1], p[2]);
        let kind = |b: &Brep, p: [f64; 3]| match classify(b, at(p)) {
            Ok(PointClass::OnBoundary(Entity::Face(_))) => "face",
            Ok(PointClass::OnBoundary(Entity::Edge(_))) => "edge",
            Ok(PointClass::OnBoundary(Entity::Vertex(_))) => "vertex",
            Ok(PointClass::Inside) => "in",
            Ok(PointClass::Outside) => "out",
            Err(QueryError::Ambiguous { .. }) => "refused",
            Err(e) => panic!("{e:?}"),
        };
        for (p, want) in [
            ([1.0, 0.2, 0.3], "face"),
            ([1.0 + 5e-9, 0.2, 0.3], "face"),
            ([1.0 - 5e-9, 0.2, 0.3], "face"),
            ([1.0 + 5e-8, 0.2, 0.3], "refused"),
            ([1.0 - 5e-8, 0.2, 0.3], "refused"),
            ([1.0 + 2e-7, 0.2, 0.3], "out"),
            ([1.0 - 2e-7, 0.2, 0.3], "in"),
            ([1.0, 1.0, 0.3], "edge"),
            ([1.0, 1.0, 1.0], "vertex"),
            ([1.0 + 3e-8, 1.0 + 3e-8, 1.0 + 3e-8], "refused"),
        ] {
            assert_eq!(kind(&cube, p), want, "{p:?}");
        }
        for (z, want) in [
            (0.6, "face"),
            (0.6 + 5e-8, "refused"),
            (0.6 - 5e-8, "refused"),
            (0.6 + 2e-7, "out"),
            (0.6 - 2e-7, "in"),
        ] {
            assert_eq!(kind(&ring, [0.0, 2.0, z]), want, "{z}");
        }
        for bad in [f64::NAN, f64::INFINITY, 1e200] {
            let p = Vec3::new(0.0, bad, 0.0);
            for got in [
                classify(&cube, p).map(drop),
                closest_point(&cube, p).map(drop),
            ] {
                assert!(
                    matches!(got, Err(QueryError::InvalidInput { .. })),
                    "{got:?}"
                );
            }
        }
        assert_eq!(
            closest_point(&Brep::default(), base.origin()),
            Err(QueryError::Empty)
        );
    }
}
