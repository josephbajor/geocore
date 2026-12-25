//! Curved-face layouts found by the revolved facade differential: every
//! non-empty Boolean step of these cases lowers, and the final result's
//! volume matches the independent OpenCascade reference volume.
//!
//! - `cone_oblique_slab_*`: a cone band whose two winding ellipse loops
//!   overlap in `v` (the band order is decided by both extremes).
//! - `axis_block_torus_*`: a torus face pierced by disc holes with no
//!   winding loop (the pierced layout).
//! - `block_spheres_chain_02`: a sphere face whose bounded loops fit no
//!   single full-period window (no declared domain); the final intersect
//!   is empty, as in the reference.

use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::Vec3;
use ktopo::check::{CheckLevel, check_body_report};
use ktopo::store::Store;

use super::materialize_with_report;
use crate::boolean::{BoolOp, boolean};
use crate::brep::Brep;

const CASES: &str = include_str!("../../tests/fixtures/csg/cases_revolved.txt");
const REFERENCE: &str = include_str!("../../tests/fixtures/csg/reference_revolved.tsv");

fn frame(numbers: &[f64]) -> Frame {
    Frame::new(
        Vec3::new(numbers[0], numbers[1], numbers[2]),
        Vec3::new(numbers[3], numbers[4], numbers[5]),
        Vec3::new(numbers[6], numbers[7], numbers[8]),
    )
    .expect("case frame")
}

/// Lower `brep` into a fresh store; it must pass the Fast check.
fn lowers(name: &str, brep: &Brep) {
    let mut store = Store::new();
    let mut transaction = store.transaction().expect("transaction");
    let bodies = materialize_with_report(&mut transaction, brep, Tolerances::default())
        .unwrap_or_else(|error| panic!("{name}: lowering refused: {error:?}"));
    for lowered in bodies {
        let fast = check_body_report(transaction.store(), lowered.body, CheckLevel::Fast)
            .expect("fast check runs");
        assert!(fast.faults.is_empty(), "{name}: {:?}", fast.faults);
    }
}

/// Evaluate the case, lowering every non-empty Boolean result.
fn evaluate(name: &str) -> Brep {
    let mut active = false;
    let mut stack: Vec<Brep> = Vec::new();
    for line in CASES.lines() {
        let mut words = line.split_whitespace();
        let Some(head) = words.next() else {
            continue;
        };
        if head == "case" {
            active = words.next() == Some(name);
            continue;
        }
        if !active {
            continue;
        }
        let n: Vec<f64> = words.filter_map(|word| word.parse().ok()).collect();
        let operand = match head {
            "end" => break,
            "block" => Some(crate::build::block(&frame(&n), [n[9], n[10], n[11]])),
            "cylinder" => Some(crate::build::cylinder(&frame(&n), n[9], n[10])),
            "cone" => Some(crate::build::cone(&frame(&n), n[9], n[10], n[11])),
            "sphere" => Some(crate::build::sphere(&frame(&n), n[9])),
            "torus" => Some(crate::build::torus(&frame(&n), n[9], n[10])),
            _ => None,
        };
        if let Some(operand) = operand {
            stack.push(operand.expect("operand builds"));
            continue;
        }
        let op = match head {
            "unite" => BoolOp::Unite,
            "subtract" => BoolOp::Subtract,
            "intersect" => BoolOp::Intersect,
            other => panic!("{name}: unknown step {other}"),
        };
        let second = stack.pop().expect("second operand");
        let first = stack.pop().expect("first operand");
        let result = boolean(&first, &second, op).expect("boolean evaluates");
        if !result.solids.is_empty() {
            lowers(name, &result);
        }
        stack.push(result);
    }
    stack.pop().expect("case result")
}

fn reference_volume(name: &str) -> f64 {
    REFERENCE
        .lines()
        .find_map(|line| {
            let mut fields = line.split('\t');
            (fields.next() == Some(name)).then(|| fields.next())?
        })
        .and_then(|volume| volume.parse().ok())
        .expect("reference row")
}

#[test]
fn differential_layouts_lower_with_reference_volumes() {
    for name in [
        "cone_oblique_slab_intersect",
        "cone_oblique_slab_intersect_tilted",
        "block_spheres_chain_02",
        "axis_block_torus_00",
        "axis_block_torus_02",
        "axis_block_torus_05",
        "axis_block_torus_08",
    ] {
        let result = evaluate(name);
        let expected = reference_volume(name);
        if expected == 0.0 {
            assert!(result.solids.is_empty(), "{name}: expected empty");
            continue;
        }
        let volume = crate::measure::volume(&result).expect("volume measures");
        assert!(
            (volume - expected).abs() <= 1.0e-7 * expected,
            "{name}: volume {volume} vs reference {expected}"
        );
    }
}
