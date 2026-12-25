//! STEP round trip of every solid of the edge-blend fixtures of `kmodel`:
//! equal entity counts, volume and area.

use kcore::tolerance::Tolerances;
use kmodel::brep::Brep;
use kmodel::check::check_brep;
use kmodel::measure::{area, volume};

use super::support::{counts, rel};
use crate::{ReadOptions, WriteOptions, read_step, write_step};

#[path = "../../../kmodel/src/blend/tests_fixture.rs"]
#[allow(dead_code)]
mod fixture;

fn round_trip(solid: &Brep) -> Result<(), String> {
    let text = write_step(solid, &WriteOptions::default()).map_err(|e| format!("write: {e}"))?;
    let read = read_step(&text, &ReadOptions::default()).map_err(|e| format!("read: {e}"))?;
    let [back] = &read.solids[..] else {
        return Err(format!("{} solids", read.solids.len()));
    };
    let back = &back.brep;
    check_brep(back, Tolerances::default()).map_err(|e| format!("read form: {e:?}"))?;
    if counts(back) != counts(solid) {
        return Err(format!("{:?} vs {:?}", counts(back), counts(solid)));
    }
    let measure = |b: &Brep| -> Result<[f64; 2], String> {
        let fail = |e| format!("measure: {e:?}");
        Ok([volume(b).map_err(fail)?, area(b).map_err(fail)?])
    };
    let ([v, a], [w, b]) = (measure(solid)?, measure(back)?);
    if rel(w, v) > 1.0e-11 || rel(b, a) > 1.0e-11 {
        return Err(format!("volume {w} vs {v}, area {b} vs {a}"));
    }
    Ok(())
}

fn every_blend_survives(part: usize, count: usize) {
    let (solids, failed) = fixture::check_solids(part, 3, round_trip);
    assert!(failed.is_empty(), "{failed:#?}");
    assert_eq!(solids, count);
}

#[test]
fn blended_solids_round_trip_first_third() {
    every_blend_survives(0, 212);
}

#[test]
fn blended_solids_round_trip_second_third() {
    every_blend_survives(1, 203);
}

#[test]
fn blended_solids_round_trip_last_third() {
    every_blend_survives(2, 214);
}
