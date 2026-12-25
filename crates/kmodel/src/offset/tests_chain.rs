//! Shells from random operation chains compared with OpenCascade: walls
//! that leave no cavity, and walls that run into each other.

use kcore::math::{atan2, sincos};
use kgeom::frame::Frame;
use kgeom::vec::Vec3;

use super::tests::{PI, all_faces, frames, polygon};
use super::tests_vanish::{assert_solid, block_at, wall};
use super::*;
use crate::build::{self, Profile};
use crate::embed::check_embedding;
use crate::measure::volume;

fn unite(a: &Brep, b: &Brep) -> Brep {
    boolean(a, b, BoolOp::Unite).unwrap()
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    boolean(a, b, BoolOp::Subtract).unwrap()
}

/// A rod of radius `r` along `d` from the local point `o`.
fn rod(frame: &Frame, o: [f64; 3], d: Vec3, r: f64, h: f64) -> Brep {
    let at = Frame::from_z(frame.point_at(o[0], o[1], o[2]), d).unwrap();
    build::cylinder(&at, r, h).unwrap()
}

/// Walls thicker than the solid leave no cavity: refused, whatever the
/// solid and whichever face is open, in metres as in millimetres. Below
/// that a wall is never the whole solid.
#[test]
fn a_wall_that_leaves_no_cavity_is_refused() {
    for s in [0.001, 1.0] {
        for frame in frames() {
            let at = |z: f64, d: Vec3| {
                Frame::new(frame.point_at(0.0, 0.0, z * s), d, frame.x()).unwrap()
            };
            let rod = build::cylinder(&frame, 35.75 * s, 87.75 * s).unwrap();
            let down = at(9.875, -frame.z());
            let foot = build::cone(&down, 54.3 * s, 32.58 * s, 19.75 * s).unwrap();
            let step = build::cylinder(&down, 54.3 * s, 19.75 * s).unwrap();
            let block = block_at(&frame, [0.0; 3], [40.0 * s, 30.0 * s, 20.0 * s]);
            let pocket = [10.0 * s, 10.0 * s, 8.0 * s];
            let pocket = block_at(&frame, pocket, [30.0 * s, 20.0 * s, 25.0 * s]);
            for (name, solid) in [
                ("rod on a cone", unite(&rod, &foot)),
                ("stepped rod", unite(&rod, &step)),
                ("cone", foot.clone()),
                ("pocket", cut(&block, &pocket)),
                ("block", block.clone()),
            ] {
                let whole = volume(&solid).unwrap();
                let none = core::iter::once(Vec::new());
                for open in none.chain(all_faces(&solid).into_iter().map(|f| vec![f])) {
                    for t in [5.0, 12.0, 21.0, 40.0, 60.0] {
                        if let Ok(wall) = shell(&solid, &open, t * s) {
                            let left = volume(&wall).unwrap();
                            assert!(left < 0.999 * whole, "{name} {open:?} {t}: {left}");
                        }
                    }
                    for t in [120.0, 193.125, 1000.0] {
                        let got = shell(&solid, &open, t * s).map(|w| volume(&w));
                        assert!(got.is_err(), "{name} {open:?} {t}: {got:?}");
                    }
                }
            }
        }
    }
}

/// The part of a disc of radius `r` beyond a chord at distance `d`.
fn segment(r: f64, d: f64) -> f64 {
    let a = 2.0 * atan2((r * r - d * d).sqrt(), d);
    0.5 * r * r * (a - sincos(a).0)
}

/// `solid` less a cavity of the given volume, certified as a whole.
fn assert_wall(got: Result<Brep, OffsetError>, solid: &Brep, cavity: f64, what: &str) {
    let got = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
    assert_solid(&got, volume(solid).unwrap() - cavity, what);
    check_embedding(&got, Tolerances::default()).unwrap_or_else(|e| panic!("{what}: {e:?}"));
}

#[test]
fn walls_that_run_into_each_other_become_one() {
    for frame in frames() {
        let z = frame.z();
        // Two bores 1 apart, with walls that overlap from t = 0.2 on.
        let cube = block_at(&frame, [0.0; 3], [6.0; 3]);
        let one = cut(&cube, &rod(&frame, [3.0, 2.0, -1.0], z, 0.3, 8.0));
        let two = cut(&one, &rod(&frame, [3.0, 3.0, -1.0], z, 0.3, 8.0));
        for t in [0.15, 0.25, 0.6] {
            let (e, r) = (6.0 - 2.0 * t, 0.3 + t);
            let lens = if r > 0.5 { 2.0 * segment(r, 0.5) } else { 0.0 };
            let cavity = (e * e - 2.0 * PI * r * r + lens) * e;
            assert_wall(shell(&two, &[], t), &two, cavity, &format!("bores {t}"));
        }
        // A blind hole whose wall reaches the bottom's: the cavity is a ring.
        let plate = block_at(&frame, [-20.0, -20.0, -10.0], [20.0, 20.0, 10.0]);
        let holed = cut(&plate, &rod(&frame, [0.0, 0.0, -4.0], z, 5.0, 20.0));
        let ring = (32.0 * 32.0 - PI * 81.0) * 12.0;
        assert_wall(shell(&holed, &[], 4.0), &holed, ring, "ring");
        // With the top open the ring opens too.
        let top = wall(&holed, &frame, z, 10.0);
        let ring = (32.0 * 32.0 - PI * 81.0) * 16.0;
        assert_wall(shell(&holed, &[top], 4.0), &holed, ring, "open ring");
        // Outward: a boss that grows into the wall across a channel.
        let body = block_at(&frame, [0.0; 3], [10.0, 6.0, 8.0]);
        let channel = cut(&body, &block_at(&frame, [1.0, -1.0, 2.0], [8.0, 7.0, 9.0]));
        let boss = unite(&channel, &rod(&frame, [1.0, 3.0, 5.0], frame.x(), 0.3, 6.0));
        for t in [0.4, 0.6] {
            let block = (10.0 + 2.0 * t) * (6.0 + 2.0 * t) * (8.0 + 2.0 * t);
            let gap = (7.0 - 2.0 * t) * (6.0 + 2.0 * t) * 6.0;
            // From the grown wall at 1 + t to the cap or the wall across.
            let reach = (7.0_f64 + t).min(8.0 - t) - (1.0 + t);
            let outer = block - gap + PI * (0.3 + t) * (0.3 + t) * reach;
            let got = shell_outward(&boss, &[], t).unwrap_or_else(|e| panic!("{t}: {e:?}"));
            assert_solid(&got, outer - volume(&boss).unwrap(), "grown boss");
        }
    }
}

/// A block with a pocket in its side and a six-sided one in its end, one
/// wall of which is open: with walls of 4.3 those of the two pockets
/// overlap. The cavity is the inset block less both grown pockets, built
/// without any offset. (OpenCascade's volume, by the same construction.)
#[test]
fn the_walls_of_two_pockets_meet_beside_an_open_face() {
    let root = 3.0_f64.sqrt();
    let hexagon = |r: f64| -> Vec<(f64, f64)> {
        let h = 0.5 * root * r;
        let half = 0.5 * r;
        vec![
            (r, 0.0),
            (half, h),
            (-half, h),
            (-r, 0.0),
            (-half, -h),
            (half, -h),
        ]
    };
    for frame in frames() {
        // The hexagon's plane is local (y, z), its centre (5.25, 5.6).
        let end = |x: f64| Frame::new(frame.point_at(x, 5.25, 5.6), frame.x(), frame.y()).unwrap();
        let prism = |x: f64, h: f64, outer: Vec<(f64, f64)>| {
            let outer = polygon(&outer);
            let holes = Vec::new();
            build::extrude_profile(&end(x), &Profile { outer, holes }, h).unwrap()
        };
        let block = block_at(&frame, [-30.25, -20.0, -20.7], [30.25, 20.0, 19.0]);
        let side = block_at(&frame, [0.05, -30.0, 0.1], [14.45, -1.8, 8.7]);
        let hole = prism(-40.0, 40.0 - 7.25, hexagon(5.0));
        let solid = cut(&cut(&block, &side), &hole);
        let n = frame.y() * (-0.5 * root) - frame.z() * 0.5;
        // The distance of that wall from the hexagon's centre is 2.5 √3.
        let at = (frame.point_at(0.0, 5.25, 5.6) - frame.origin()).dot(n) - 2.5 * root;
        let open = wall(&solid, &frame, n, at);
        for t in [1.0, 3.0, 4.3] {
            let inset = block_at(
                &frame,
                [-30.25 + t, -20.0 + t, -20.7 + t],
                [30.25 - t, 20.0 - t, 19.0 - t],
            );
            let side = block_at(
                &frame,
                [0.05 - t, -30.0, 0.1 - t],
                [14.45 + t, -1.8 + t, 8.7 + t],
            );
            // Five walls move out by t; the open one, between the first two
            // corners, stays.
            let grown = hexagon(5.0 + 2.0 * t / root);
            let slide = t * 2.0 / root;
            let mut outer = grown;
            // Corner 0 moves back along the wall from it to corner 5, and
            // corner 1 along the wall from it to corner 2.
            outer[0].0 -= 0.5 * slide;
            outer[0].1 -= 0.5 * root * slide;
            outer[1].0 -= slide;
            let hole = prism(-40.0, 40.0 - 7.25 + t, outer);
            let inner = cut(&cut(&inset, &side), &hole);
            let cavity = volume(&inner).unwrap();
            assert_wall(shell(&solid, &[open], t), &solid, cavity, &format!("{t}"));
        }
    }
}
