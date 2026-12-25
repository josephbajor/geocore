//! Times of the check in a release build:
//! `cargo test --release -p kmodel --lib embed::tests::speed -- --ignored --nocapture`.

use std::time::Instant;

use super::sections::{along, drilled, with_hole};
use super::*;
use crate::build::sweep_profile;
use crate::check::check_brep;
use crate::ssi::solids;

/// Best of a few runs of the check behind the form check, in milliseconds.
fn time(what: &str, brep: &Brep) -> f64 {
    let run = |step: &dyn Fn()| {
        let start = Instant::now();
        step();
        start.elapsed().as_secs_f64() * 1e3
    };
    let best = |step: &dyn Fn()| (0..5).map(|_| run(step)).fold(f64::INFINITY, f64::min);
    let own = best(&|| assert_eq!(certify(brep), Ok(()), "{what}"));
    let form = best(&|| check_brep(brep, Tolerances::default()).unwrap());
    let (f, e) = (brep.faces.len(), brep.edges.len());
    println!("{what}: {f} faces, {e} edges: {own:.2} ms (form check {form:.2} ms)");
    own
}

#[test]
#[ignore = "timing"]
fn times() {
    for solid in solids::all(&Frame::world()) {
        time(solid.name, &solid.brep);
    }
    for n in [120, 240, 480] {
        let at = |k: usize| {
            let (s, c) = kcore::math::sincos(core::f64::consts::TAU * k as f64 / n as f64);
            (3.0 * c, 3.0 * s)
        };
        let points: Vec<(f64, f64)> = (0..n).map(at).collect();
        time(&format!("prism of {n} sides"), &extruded(&points, 2.0));
    }
    // A shaft of 4 holes to the unit length, all from one side: the first
    // one's caps lie beyond the last hole.
    for n in [25, 50, 100, 200] {
        let half = 1.0 + 0.25 * n as f64;
        let hole = |k: usize| {
            let place = along(&Frame::world(), 0.0, 0.25 * k as f64);
            drilled(&place, half, 0.1, 0.1, 0.1)
        };
        let brep = (1..n).fold(hole(0), |brep, k| with_hole(&brep, &hole(k)));
        time(&format!("shaft with {n} cross holes"), &brep);
    }
    let tube = profile(circle(0.0, 0.0, 0.5), vec![circle(0.0, 0.0, 0.3)]);
    for (name, pieces) in super::valid::bends() {
        let start = Instant::now();
        let brep = sweep_profile(&Frame::world(), &tube, &pieces).unwrap();
        let whole = start.elapsed().as_secs_f64() * 1e3;
        let check = time(&format!("tube along {name}"), &brep);
        println!(
            "  swept and checked in {whole:.2} ms, {:.0} %",
            100.0 * check / whole
        );
    }
}
