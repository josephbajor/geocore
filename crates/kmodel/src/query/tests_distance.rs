//! Distances between solids.
//!
//! Oracles: closed forms of the primitives and of mating features at known
//! clearances; symmetry; the vertices of fine meshes, which bound the
//! distance from above and miss it by at most the mesh spacing; and
//! OpenCascade for pairs without a closed form.

use super::tests_zoo::{Random, hollow, zoo};
use super::{Clearance, Entity, Inquiry, PointClass, QueryError, distance};
use crate::boolean::{BoolOp, boolean};
use crate::brep::Brep;
use crate::build::{block, cone, cylinder, sphere, torus};
use crate::measure::tests::{frames, sub};
use crate::ssi::solids;
use crate::tess::{TessOptions, tessellate};
use crate::transform::{Transform, transform};
use kcore::math::sincos;
use kgeom::frame::Frame;
use kgeom::vec::Vec3;

const UP: [f64; 3] = [0.0, 0.0, 1.0];
const EAST: [f64; 3] = [1.0, 0.0, 0.0];
const NORTH: [f64; 3] = [0.0, 1.0, 0.0];

/// What a pair must answer.
#[derive(Clone, Copy, Debug)]
enum Want {
    Gap(f64),
    Touch,
    Overlap,
}
use Want::{Gap, Overlap, Touch};

fn check_pair(name: &str, a: &Brep, b: &Brep, want: Want) {
    for (first, second) in [(a, b), (b, a)] {
        let got = distance(first, second).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        match (want, got) {
            (
                Gap(d),
                Clearance::Apart {
                    distance,
                    tolerance,
                    witness: [x, y],
                },
            ) => {
                assert!((distance - d).abs() < 1e-11, "{name}: {distance} vs {d}");
                assert!(tolerance < 2.1e-8, "{name}: {tolerance}");
                assert!((x.point.dist(y.point) - distance).abs() < 1e-13);
                for (solid, w) in [(first, x), (second, y)] {
                    assert_eq!(
                        super::classify(solid, w.point),
                        Ok(PointClass::OnBoundary(w.entity)),
                        "{name}"
                    );
                }
            }
            (Touch, Clearance::Touching { witness: [x, y] }) => {
                assert!(x.point.dist(y.point) <= 1e-8, "{name}");
                for (solid, w) in [(first, x), (second, y)] {
                    assert!(
                        matches!(
                            super::classify(solid, w.point),
                            Ok(PointClass::OnBoundary(_))
                        ),
                        "{name}"
                    );
                }
            }
            (Overlap, Clearance::Interfering { at }) => {
                for solid in [first, second] {
                    assert_ne!(
                        super::classify(solid, at),
                        Ok(PointClass::Outside),
                        "{name}"
                    );
                }
            }
            _ => panic!("{name}: {got:?} instead of {want:?}"),
        }
    }
}

#[test]
fn primitives_at_known_clearances() {
    let r2 = 2.0_f64.sqrt();
    for base in frames() {
        let up = |o: [f64; 3]| sub(&base, o, UP, EAST);
        let turned = |o: [f64; 3]| sub(&base, o, UP, [1.0, 1.0, 0.0]);
        let ball = |o: [f64; 3], r: f64| sphere(&up(o), r).unwrap();
        let cube = |o: [f64; 3], s: f64| block(&up(o), [s; 3]).unwrap();
        let pin = |o, z, x, r, h| cylinder(&sub(&base, o, z, x), r, h).unwrap();
        let cases: Vec<(&str, Brep, Brep, Want)> = vec![
            (
                "balls",
                ball([0.0; 3], 1.0),
                ball([3.0, 4.0, 0.0], 1.5),
                Gap(2.5),
            ),
            (
                "balls crossing",
                ball([0.0; 3], 1.0),
                ball([1.2, 0.3, 0.0], 0.7),
                Overlap,
            ),
            (
                "ball in ball",
                ball([0.0; 3], 1.0),
                ball([0.2, 0.1, 0.0], 0.5),
                Overlap,
            ),
            (
                "concentric balls",
                ball([0.0; 3], 1.0),
                ball([0.0; 3], 0.5),
                Overlap,
            ),
            (
                "cubes face to face",
                cube([0.0; 3], 2.0),
                cube([2.5, 0.3, -0.4], 1.0),
                Gap(1.0),
            ),
            (
                "cubes edge to edge",
                cube([0.0; 3], 2.0),
                cube([3.0, 3.0, 0.2], 2.0),
                Gap(r2),
            ),
            (
                "cubes corner to corner",
                cube([0.0; 3], 2.0),
                cube([3.0, 3.0, 3.0], 2.0),
                Gap(3.0_f64.sqrt()),
            ),
            (
                "edge to face",
                cube([0.0; 3], 2.0),
                block(&turned([4.0, 0.0, 0.0]), [2.0; 3]).unwrap(),
                Gap(3.0 - r2),
            ),
            (
                "cube in cube",
                cube([0.0; 3], 2.0),
                cube([0.1, 0.2, 0.0], 1.0),
                Overlap,
            ),
            (
                "cubes overlapping",
                cube([0.0; 3], 2.0),
                cube([1.1, 0.7, 0.6], 1.0),
                Overlap,
            ),
            (
                "cubes in contact",
                cube([0.0; 3], 2.0),
                cube([1.5, 0.2, 0.3], 1.0),
                Touch,
            ),
            (
                "cubes sharing an edge",
                cube([0.0; 3], 2.0),
                cube([2.0, 2.0, 0.5], 2.0),
                Touch,
            ),
            (
                "cubes sharing a corner",
                cube([0.0; 3], 2.0),
                cube([2.0, 2.0, 2.0], 2.0),
                Touch,
            ),
            (
                "equal cubes",
                cube([0.0; 3], 2.0),
                cube([0.0; 3], 2.0),
                Overlap,
            ),
            (
                "skew cylinders",
                pin([0.0, 0.0, -3.0], UP, EAST, 1.0, 6.0),
                pin([-3.0, 2.5, 0.2], EAST, UP, 0.7, 6.0),
                Gap(0.8),
            ),
            (
                "parallel cylinders",
                pin([0.0; 3], UP, EAST, 1.0, 2.0),
                pin([3.0, 0.0, 1.0], UP, EAST, 0.5, 2.0),
                Gap(1.5),
            ),
            (
                "stacked cylinders",
                pin([0.0; 3], UP, EAST, 1.0, 2.0),
                pin([0.3, 0.0, 2.25], UP, EAST, 1.0, 2.0),
                Gap(0.25),
            ),
            (
                "crossing cylinders",
                pin([0.0, 0.0, -3.0], UP, EAST, 1.0, 6.0),
                pin([-3.0, 0.2, 0.2], EAST, UP, 0.7, 6.0),
                Overlap,
            ),
            (
                "ball over cone",
                cone(&base, 2.0, 1.0, 1.0).unwrap(),
                // On the wall's normal through its middle point.
                ball([1.5 + 1.5, 0.0, 0.5 + 1.5], 0.5),
                Gap(1.5 * r2 - 0.5),
            ),
        ];
        for (name, a, b, want) in &cases {
            check_pair(name, a, b, *want);
        }
    }
}

#[test]
fn rings_at_known_clearances() {
    for base in frames() {
        let ball = |o: [f64; 3], r: f64| sphere(&sub(&base, o, UP, EAST), r).unwrap();
        let pin = |o, z, x, r, h| cylinder(&sub(&base, o, z, x), r, h).unwrap();
        let ring = |o, z, x, a, b| torus(&sub(&base, o, z, x), a, b).unwrap();
        let cases: Vec<(&str, Brep, Brep, Want)> = vec![
            (
                "ball in ring",
                ring([0.0; 3], UP, EAST, 2.0, 0.5),
                ball([0.0; 3], 0.75),
                Gap(0.75),
            ),
            (
                "ball beside ring",
                ring([0.0; 3], UP, EAST, 2.0, 0.5),
                ball([5.0, 0.0, 4.0], 1.0),
                Gap(3.5),
            ),
            (
                "stacked rings",
                ring([0.0; 3], UP, EAST, 2.0, 0.5),
                ring([0.0, 0.0, 1.75], UP, NORTH, 2.0, 0.5),
                Gap(0.75),
            ),
            (
                "nested rings",
                ring([0.0; 3], UP, EAST, 3.0, 0.5),
                ring([0.0, 0.0, 0.0], UP, NORTH, 1.5, 0.25),
                Gap(0.75),
            ),
            (
                "ring over a plate",
                ring([0.0, 0.0, 2.0], [0.6, 0.0, 0.8], NORTH, 1.0, 0.25),
                block(&base, [6.0, 6.0, 1.0]).unwrap(),
                Gap(2.0 - 0.6 - 0.25 - 0.5),
            ),
            (
                "pin through ring",
                ring([0.0; 3], UP, EAST, 2.0, 0.5),
                pin([0.4, 0.0, -2.0], UP, EAST, 0.6, 4.0),
                Gap(0.5),
            ),
            (
                "pin piercing ring",
                ring([0.0; 3], UP, EAST, 2.0, 0.5),
                pin([1.9, 0.0, -2.0], UP, EAST, 0.2, 4.0),
                Overlap,
            ),
        ];
        for (name, a, b, want) in &cases {
            check_pair(name, a, b, *want);
        }
    }
}

#[test]
fn mating_features_at_their_clearance() {
    for base in frames() {
        let up = |o: [f64; 3]| sub(&base, o, UP, EAST);
        let plate = boolean(
            &block(&base, [4.0, 4.0, 1.0]).unwrap(),
            &cylinder(&up([0.0, 0.0, -1.0]), 0.8, 2.0).unwrap(),
            BoolOp::Subtract,
        )
        .unwrap();
        let shaft = |x: f64, r: f64| cylinder(&up([x, 0.0, -2.0]), r, 4.0).unwrap();
        // Coaxial, eccentric, in contact all around, oversize.
        check_pair("coaxial shaft", &plate, &shaft(0.0, 0.75), Gap(0.05));
        check_pair("eccentric shaft", &plate, &shaft(0.02, 0.75), Gap(0.03));
        check_pair("fitted shaft", &plate, &shaft(0.0, 0.8), Touch);
        check_pair("interference fit", &plate, &shaft(0.0, 0.81), Overlap);
        // A ball in a void: apart, though inside the outer shell.
        let shell = hollow(&base);
        let ball = |r: f64| sphere(&up([0.2, -0.1, 0.5]), r).unwrap();
        check_pair("ball in a void", &shell, &ball(0.5), Gap(0.9 - 0.2 - 0.5));
        check_pair("ball swallowing the void", &shell, &ball(1.15), Overlap);
        // A cube in a pocket: seated on the floor.
        let pocket = boolean(
            &block(&base, [4.0, 4.0, 2.0]).unwrap(),
            &block(&up([0.0, 0.0, 1.0]), [2.0, 2.0, 2.0]).unwrap(),
            BoolOp::Subtract,
        )
        .unwrap();
        let key = |z: f64, s: f64| block(&up([0.1, 0.0, z]), [s, s, 1.0]).unwrap();
        check_pair("floating key", &pocket, &key(0.75, 1.5), Gap(0.15));
        check_pair("seated key", &pocket, &key(0.5, 1.5), Touch);
        check_pair("sunk key", &pocket, &key(0.4, 1.5), Overlap);
    }
}

#[test]
fn coaxial_features_far_from_the_origin_keep_their_clearance() {
    let [_, base] = frames();
    let up = |z: f64| sub(&base, [0.0, 0.0, z], UP, EAST);
    let plate = boolean(
        &block(&base, [0.4, 0.4, 0.1]).unwrap(),
        &cylinder(&up(-0.2), 0.05, 0.4).unwrap(),
        BoolOp::Subtract,
    )
    .unwrap();
    let pin = cylinder(&up(-0.3), 0.045, 0.6).unwrap();
    let ring = torus(&up(0.1), 0.045, 0.005).unwrap();
    // The ring's spine passes 0.05 above the rim and 0.005 inside it.
    let over = (0.005_f64 * 0.005 + 0.05 * 0.05).sqrt() - 0.005;
    for reach in [10.0, 300.0, 5e3] {
        let away = Vec3::new(reach, -0.7 * reach, 0.4 * reach);
        let there = Transform::translation(away).unwrap();
        let plate = transform(&plate, &there).unwrap();
        for (solid, want) in [(&pin, 0.005), (&ring, over)] {
            let got = distance(&plate, &transform(solid, &there).unwrap()).unwrap();
            assert!(
                (got.distance() - want).abs() < 1e-15 * (10.0 + 10.0 * reach),
                "{reach}: {got:?}"
            );
        }
    }
}

/// Thin tubes bent into rings: the walls cross although hardly any sample
/// of one lies in the other's material.
#[test]
fn crossing_thin_ring_walls_interfere() {
    for base in frames() {
        let ring = |frame: &Frame| {
            boolean(
                &torus(frame, 1.0, 0.25).unwrap(),
                &torus(frame, 1.0, 0.249).unwrap(),
                BoolOp::Subtract,
            )
            .unwrap()
        };
        let a = ring(&base);
        let at = |x: f64, z: [f64; 3]| ring(&sub(&base, [x, 0.1, 0.05], z, NORTH));
        check_pair("crossing tubes", &a, &at(1.1, [0.3, 0.0, 1.0]), Overlap);
        // Linked like a chain: from the spine (x + cos t, 0, sin t) to the
        // unit circle about the origin the squared distance is
        // 1 + (x − 1)² + 2 (x − 1) cos t, least at t = π for x > 1.
        let link = |x: f64| ring(&sub(&base, [x, 0.0, 0.0], NORTH, EAST));
        check_pair("chain links", &a, &link(1.1), Gap(0.9 - 0.5));
        // At x = 1 it is constant: every point is nearest.
        check_pair("level links", &a, &link(1.0), Gap(1.0 - 0.5));
    }
}

#[test]
fn gaps_in_the_guard_band_are_refused() {
    for base in frames() {
        let ball = |x: f64| sphere(&sub(&base, [x, 0.0, 0.0], UP, EAST), 1.0).unwrap();
        let cube = |x: f64| block(&sub(&base, [x, 0.0, 0.0], UP, EAST), [2.0; 3]).unwrap();
        for (a, b) in [(ball(0.0), ball(2.0 + 4e-8)), (cube(0.0), cube(2.0 + 4e-8))] {
            let got = distance(&a, &b);
            assert!(matches!(got, Err(QueryError::Ambiguous { .. })), "{got:?}");
        }
        check_pair("just apart", &cube(0.0), &cube(2.0 + 1e-6), Gap(1e-6));
        check_pair("balls just apart", &ball(0.0), &ball(2.0 + 1e-6), Gap(1e-6));
        let empty = distance(&Brep::default(), &ball(0.0));
        assert_eq!(empty, Err(QueryError::Empty));
    }
}

#[test]
fn random_pairs_agree_with_meshes_both_ways() {
    let base = Frame::world();
    let solids: Vec<(&str, Brep, Vec<Vec3>)> = zoo(&base)
        .into_iter()
        .map(|(name, b)| {
            let mut options = TessOptions::new(2e-3);
            options.max_edge_len = Some(0.35);
            let points = tessellate(&b, &options).unwrap().positions;
            (name, b, points)
        })
        .collect();
    let mut random = Random::new(5);
    for (i, (name, a, pa)) in solids.iter().enumerate() {
        let (other, b, pb) = &solids[(5 * i + 3) % solids.len()];
        let away = random.direction() * 5.5;
        let placed = Transform::rotation(base.origin(), random.direction(), 6.0 * random.unit())
            .unwrap()
            .then(&Transform::translation(away).unwrap())
            .unwrap();
        let moved = transform(b, &placed).unwrap();
        let forth = distance(a, &moved).unwrap_or_else(|e| panic!("{name} {other}: {e:?}"));
        let back = distance(&moved, a).unwrap_or_else(|e| panic!("{other} {name}: {e:?}"));
        assert!((forth.distance() - back.distance()).abs() < 1e-10);
        let pb: Vec<Vec3> = pb.iter().map(|p| placed.point(*p)).collect();
        let mesh = pa
            .iter()
            .flat_map(|p| pb.iter().map(move |q| p.dist(*q)))
            .fold(f64::INFINITY, f64::min);
        let d = forth.distance();
        assert!(d > 0.0, "{name} {other}: {forth:?}");
        assert!(
            d <= mesh + 1e-12 && mesh <= d + 0.5,
            "{name} {other}: {d} vs mesh {mesh}"
        );
    }
}

/// An elliptic disc: a cylinder of radius `r` cut at both ends by parallel
/// planes, whose rims are ellipses with semi-axes `r` and `r / cos α`.
fn slanted(base: &Frame, r: f64, degrees: f64) -> Brep {
    let (sn, cs) = sincos(degrees.to_radians());
    let tool = |z: f64| {
        block(
            &sub(base, [sn * z, 0.0, cs * z], [sn, 0.0, cs], NORTH),
            [40.0, 40.0, 2.0],
        )
        .unwrap()
    };
    let body = cylinder(&sub(base, [0.0, 0.0, -20.0], UP, EAST), r, 40.0).unwrap();
    boolean(&body, &tool(0.0), BoolOp::Intersect).unwrap()
}

/// Two slanted discs whose elliptic rims face each other. In the plane of
/// symmetry the tips of the rims are the nearest points: the first disc's
/// upper tip and the second one's lower tip, moved apart along `x`.
#[test]
fn facing_elliptic_rims_have_the_distance_of_their_tips() {
    for base in frames() {
        for (degrees, other) in [(30.0, 30.0), (30.0, 40.0), (20.0, 50.0)] {
            let a = slanted(&base, 1.0, degrees);
            // Turned half a turn about z, the second disc shows the first
            // one the side of its own `x = 1`.
            let there = sub(&base, [6.0, 0.0, 0.0], UP, [-1.0, 0.0, 0.0]);
            let b = slanted(&there, 1.0, other);
            // A disc spans `|x sin α + z cos α| ≤ 1`: at `x = 1` the heights
            // `(∓1 − sin α)/cos α`. Where the two overlap, rulings of the
            // cylinders face each other.
            let span = |d: f64| {
                let (s, c) = sincos(f64::to_radians(d));
                ((-1.0 - s) / c, (1.0 - s) / c)
            };
            let ((l0, h0), (l1, h1)) = (span(degrees), span(other));
            assert!(l0.max(l1) < h0.min(h1));
            check_pair("facing rulings", &a, &b, Gap(4.0));
            // Lifted clear of each other, only the tips are left.
            let lift = h0 - l1 + 0.7;
            let up = sub(&base, [6.0, 0.0, lift], UP, [-1.0, 0.0, 0.0]);
            let b = slanted(&up, 1.0, other);
            let gap = (4.0_f64 * 4.0 + 0.7 * 0.7).sqrt();
            check_pair("elliptic tips", &a, &b, Gap(gap));
        }
    }
}

/// Tangent contact of curved faces: at a point, along a line, and over a
/// common piece of surface; and the same pairs pressed together or apart.
#[test]
fn tangent_curved_contacts_touch() {
    for base in frames() {
        let up = |o: [f64; 3]| sub(&base, o, UP, EAST);
        let ball = |o: [f64; 3], r: f64| sphere(&up(o), r).unwrap();
        let plate = block(&base, [4.0, 4.0, 1.0]).unwrap();
        // The cylinder's axis along x, in and above the plate's top.
        let lying =
            |z: f64, r: f64| cylinder(&sub(&base, [-1.5, 0.0, z], EAST, NORTH), r, 3.0).unwrap();
        let groove = boolean(
            &plate,
            &cylinder(&sub(&base, [-3.0, 0.0, 0.5], EAST, NORTH), 0.3, 6.0).unwrap(),
            BoolOp::Subtract,
        )
        .unwrap();
        let first = ball([0.0; 3], 1.0);
        for (shift, want) in [(0.0, Touch), (0.01, Gap(0.01)), (-0.01, Overlap)] {
            // Centres 1.5 apart along (0.6, 0, 0.8).
            let d = 1.5 + shift;
            let second = ball([0.6 * d, 0.0, 0.8 * d], 0.5);
            check_pair("ball on ball", &first, &second, want);
            let above = ball([0.3, -0.2, 0.5 + 0.7 + shift], 0.7);
            check_pair("ball on plane", &plate, &above, want);
            check_pair("cylinder on plane", &plate, &lying(0.8 + shift, 0.3), want);
            check_pair(
                "cylinder in its groove",
                &groove,
                &lying(0.5, 0.3 - shift),
                want,
            );
        }
    }
}

/// A ball resting on a plate beside a bore: the carriers of the ball and of
/// the bore cross, the faces do not. And the same contact from inside, on a
/// solid with intersection-curve edges, and with the ball let in.
#[test]
fn contact_inside_faces_needs_no_boolean() {
    for base in frames() {
        let up = |o: [f64; 3]| sub(&base, o, UP, EAST);
        let ball = |o: [f64; 3], r: f64| sphere(&up(o), r).unwrap();
        let plate = block(&base, [8.0, 5.0, 1.0]).unwrap();
        for bore in [0.5, 1.0, 1.75] {
            let tool = cylinder(&up([0.0, 0.0, -2.0]), bore, 4.0).unwrap();
            let plate = boolean(&plate, &tool, BoolOp::Subtract).unwrap();
            for (z, want) in [(1.5, Touch), (1.6, Gap(0.1)), (1.4, Overlap)] {
                let above = ball([1.5, 1.0, z], 1.0);
                check_pair("ball beside a bore", &plate, &above, want);
            }
        }
        // Inside the plate, against its top; and in a cavity, against its
        // wall at the point the ball's own frame starts from.
        check_pair("ball let in", &plate, &ball([1.5, 1.0, 0.2], 0.3), Overlap);
        let room = boolean(&plate, &ball([2.0, 0.0, 0.0], 0.4), BoolOp::Subtract).unwrap();
        check_pair("ball in a room", &room, &ball([2.1, 0.0, 0.0], 0.3), Touch);
        // The ball about a point that reaches a face's inside touches it.
        let mut touched = 0;
        for solid in solids::all(&base) {
            let q = Inquiry::new(&solid.brep).unwrap();
            let far = base.point_at(7.0, 6.0, 5.0);
            let near = q.closest_point(far).unwrap();
            let Entity::Face(_) = near.entity else {
                continue;
            };
            let place = Frame::new(far, base.z(), base.x()).unwrap();
            let tangent = sphere(&place, near.distance).unwrap();
            check_pair(solid.name, &solid.brep, &tangent, Touch);
            touched += 1;
        }
        println!("{touched} fixtures touched");
        assert!(touched >= 3, "{touched}");
    }
}
