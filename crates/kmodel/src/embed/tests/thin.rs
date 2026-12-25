//! Gaps and overlaps of known size, down to just above the guard band: a
//! thin wall is a wall, and must stay certified.

use super::random::hollow;
use super::*;
use crate::build::{cone, torus};
use ViolationKind::*;

/// Gaps that are walls, and the sizes of overlaps.
const SIZES: [f64; 5] = [3e-7, 1e-6, 1e-5, 1e-3, 0.05];

/// Two cavities in a block: certified at the given gaps, crossing at the
/// same overlaps, with a witness near the contact (the overlap of two
/// curved walls is as wide as the root of its depth).
fn at_every_size(what: &str, pair: impl Fn(f64) -> [Brep; 2], off_contact: impl Fn(Vec3) -> f64) {
    let outer = bx([-20.0; 3], [20.0; 3]);
    let kinds = [FacesMeet, EdgeMeetsFace, EdgeMeetsBoundary];
    for place in placements() {
        for size in SIZES {
            let form = |gap: f64| transform(&hollow(&outer, &pair(gap)), &place).unwrap();
            check(&form(size)).unwrap_or_else(|e| panic!("{what}, gap {size}: {e}"));
            caught(what, &form(-size), &place, &kinds, |p| {
                off_contact(p) < 4.0 * size.sqrt()
            });
        }
    }
}

/// A torus threaded through another in the plane across it. Where they meet
/// the one's tube circle is concentric with the other's inner circle, and
/// the gap is the same all along it.
#[test]
fn linked_rings_at_a_constant_gap_are_decided() {
    let across = Frame::new(v3(3.0, 0.0, 0.0), v3(0.0, 1.0, 0.0), v3(1.0, 0.0, 0.0)).unwrap();
    at_every_size(
        "linked rings",
        |gap| {
            [
                torus(&Frame::world(), 3.0, 0.5).unwrap(),
                torus(&across, 1.2, 0.7 - gap).unwrap(),
            ]
        },
        |p| p.y.abs() + (((p.x - 3.0).powi(2) + p.z * p.z).sqrt() - 0.5).abs(),
    );
}

/// A rod, and a cone, through the hole of a torus beside its axis: nearest
/// in one point of the inner equator.
#[test]
fn rods_and_cones_through_a_ring_are_decided() {
    let ring = || torus(&Frame::world(), 3.0, 0.5).unwrap();
    let off = |p: Vec3| (p - v3(2.5, 0.0, 0.0)).norm();
    at_every_size(
        "rod",
        |gap| {
            [
                ring(),
                rod(v3(1.5 - gap, 0.0, -2.0), v3(0.0, 0.0, 1.0), 1.0, 4.0),
            ]
        },
        off,
    );
    // The cone's generator nearest to the ring stands upright at x = 2.5.
    let half = 0.2_f64;
    let (s, c) = kcore::math::sincos(half);
    let lean = |gap: f64| {
        let axis = v3(-s, 0.0, c);
        // The axis passes the contact at distance 1 across the generator.
        let o = v3(2.5 - gap, 0.0, 0.0) - v3(c, 0.0, s) + axis * -2.0;
        let t = s / c;
        // A generator at angle `half` to the axis, 1 / c wide at mid height.
        let r = |h: f64| 1.0 + h * t;
        let f = Frame::new(o, axis, v3(0.0, 1.0, 0.0)).unwrap();
        cone(&f, r(-2.0), r(2.0), 4.0).unwrap()
    };
    at_every_size("cone", |gap| [ring(), lean(gap)], off);
}

/// A bore beside a bore, parallel and crossing at a slant.
#[test]
fn bores_with_a_membrane_between_them_are_decided() {
    for turn in [0.0, 0.3, 0.5 * core::f64::consts::PI] {
        let (s, c) = kcore::math::sincos(turn);
        at_every_size(
            "bores",
            |gap| {
                let along = v3(c, s, 0.0);
                [
                    rod(v3(-3.0, 0.0, 0.0), v3(1.0, 0.0, 0.0), 0.7, 6.0),
                    rod(v3(0.0, 0.0, 1.8 + gap) - along * 3.0, along, 1.1, 6.0),
                ]
            },
            |p| {
                let far = if turn == 0.0 {
                    p.y.abs()
                } else {
                    p.y.abs() * s
                };
                far + (p.z - 0.7).abs()
            },
        );
    }
}
