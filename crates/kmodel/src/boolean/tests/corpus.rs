//! Bit-level dump of the engine's answers over the fixture corpus.
//!
//! Every Boolean step of every case is run under all three operations; each
//! answer (the complete solid, or the refusal) is reduced to an FNV-1a hash
//! of its exact debug form, which prints every number to the bit. Comparing
//! two dumps shows whether a change of the engine changed any result.

use super::occt::{Step, all_cases, solid_of};
use crate::boolean::{BoolOp, boolean};
use crate::brep::Brep;
use std::fmt::Write as _;

const BLENDS: &str = include_str!("../../../tests/fixtures/blend/cases.txt");

/// FNV-1a of the debug form of a value.
pub fn fingerprint(value: &impl core::fmt::Debug) -> u64 {
    struct Fnv(u64);
    impl core::fmt::Write for Fnv {
        fn write_str(&mut self, s: &str) -> core::fmt::Result {
            for b in s.bytes() {
                self.0 = (self.0 ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3);
            }
            Ok(())
        }
    }
    let mut h = Fnv(0xcbf2_9ce4_8422_2325);
    write!(h, "{value:?}").expect("hashing cannot fail");
    h.0
}

/// Write one line per case, step and operation to the file named by
/// `KMODEL_CORPUS_DUMP`:
/// `KMODEL_CORPUS_DUMP=/path cargo test -p kmodel --lib corpus_dump -- --ignored`.
#[test]
#[ignore = "a dump for comparing two builds, not a check"]
fn corpus_dump() {
    let path = std::env::var("KMODEL_CORPUS_DUMP").expect("KMODEL_CORPUS_DUMP names the output");
    let mut out = String::new();
    for (name, steps) in all_cases() {
        let mut stack: Vec<Brep> = Vec::new();
        for (i, step) in steps.iter().enumerate() {
            let Step::Op(op) = step else {
                stack.push(solid_of(step));
                continue;
            };
            let b = stack.pop().unwrap();
            let a = stack.pop().unwrap();
            let mut next = None;
            for (tag, o) in [
                ("unite", BoolOp::Unite),
                ("subtract", BoolOp::Subtract),
                ("intersect", BoolOp::Intersect),
            ] {
                let start = std::time::Instant::now();
                let r = boolean(&a, &b, o);
                let spent = start.elapsed().as_secs_f64();
                if spent > 2.0 {
                    eprintln!("{name} step {i} {tag}: {spent:.1} s");
                }
                let what = match &r {
                    Ok(_) => "ok".to_string(),
                    Err(e) => e.to_string(),
                };
                writeln!(out, "{name}\t{i}\t{tag}\t{:016x}\t{what}", fingerprint(&r)).unwrap();
                if o == *op {
                    next = r.ok();
                }
            }
            let Some(next) = next else { break };
            stack.push(next);
        }
    }
    for case in crate::blend::tests_occt::parse(BLENDS) {
        let start = std::time::Instant::now();
        let outcome = crate::blend::tests_occt::run(&case);
        let spent = start.elapsed().as_secs_f64();
        if spent > 2.0 {
            eprintln!("{} blend: {spent:.1} s", case.name);
        }
        let (hash, what) = match outcome {
            crate::blend::tests_occt::Outcome::Solid(b, _) => (fingerprint(&b), "ok".into()),
            crate::blend::tests_occt::Outcome::Refused(why, _) => (0, why),
            crate::blend::tests_occt::Outcome::Unselected(i) => (0, format!("unselected {i}")),
        };
        writeln!(out, "{}\tblend\t-\t{hash:016x}\t{what}", case.name).unwrap();
    }
    std::fs::write(path, out).expect("write the dump");
}

/// Print the full debug form of the blend case named by `KMODEL_CORPUS_CASE`.
#[test]
#[ignore = "prints a case for comparing two builds, not a check"]
fn corpus_case() {
    let wanted = std::env::var("KMODEL_CORPUS_CASE").expect("KMODEL_CORPUS_CASE names a case");
    for case in crate::blend::tests_occt::parse(BLENDS) {
        if case.name == wanted
            && let crate::blend::tests_occt::Outcome::Solid(b, _) =
                crate::blend::tests_occt::run(&case)
        {
            println!("{b:#?}");
        }
    }
}
