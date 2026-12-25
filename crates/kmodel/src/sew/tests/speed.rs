//! Cost: a plate with a grid of holes, exploded.
//!
//! `KMODEL_SEW_GRID=100 cargo test --release -p kmodel --lib
//! sew::tests::speed -- --nocapture` times ten thousand holes.

use core::f64::consts::PI;
use std::time::Instant;

use super::*;
use crate::build::{Profile, ProfileSegment, extrude_profile};
use kgeom::vec::Point2;

#[test]
fn a_drilled_plate_is_sewn() {
    let n: usize = std::env::var("KMODEL_SEW_GRID")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(8);
    let side = n as f64;
    let corner = |x: f64, y: f64| ProfileSegment::Line {
        to: Point2::new(x, y),
    };
    let hole = |i: usize| {
        vec![ProfileSegment::Circle {
            center: Point2::new((i % n) as f64 + 0.5, (i / n) as f64 + 0.5),
            radius: 0.3,
        }]
    };
    let profile = Profile {
        outer: vec![
            corner(side, 0.0),
            corner(side, side),
            corner(0.0, side),
            corner(0.0, 0.0),
        ],
        holes: (0..n * n).map(hole).collect(),
    };
    let start = Instant::now();
    let plate = extrude_profile(&Frame::world(), &profile, 0.5).unwrap();
    let built = start.elapsed();
    let mut rng = Rng::new(7);
    let damaged = mangle(&plate, &mut rng, &Damage::within(TOL));
    let start = Instant::now();
    let table = input::Table::new(&damaged.faces, &damaged.splines, TOL).unwrap();
    let matched = pair::match_edges(&table).unwrap();
    let paired = start.elapsed();
    drop(matched);
    let start = Instant::now();
    let sewn = sew(&damaged.faces, TOL).unwrap();
    let total = start.elapsed();
    println!(
        "{} faces: built {built:?}, matched {paired:?}, sewn and certified {total:?}",
        damaged.faces.len()
    );
    assert_eq!(sewn.brep.faces.len(), n * n + 6);
    let holes = (n * n) as f64 * PI * 0.09;
    let volume = crate::measure::volume(&sewn.brep).unwrap();
    assert!((volume - 0.5 * (side * side - holes)).abs() <= 1e-10 * volume);
}
