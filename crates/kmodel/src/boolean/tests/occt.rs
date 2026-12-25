//! Differential test against OpenCascade reference results.
//!
//! `cases.txt` holds CSG stack programs over blocks and cylinders;
//! `reference.tsv` holds OpenCascade's volume, area, solid count and
//! merged face count for each (all cross-checked by point sampling). Every
//! case the engine completes must agree on volume, area and solid count and
//! pass the structural self-check; the refused set is ratcheted exactly.

use super::fixtures::*;
use crate::boolean::validate::validate;
use crate::boolean::{BoolOp, BooleanError, boolean};
use crate::brep::Brep;
use std::collections::BTreeMap;

const CASES: &str = include_str!("../../../tests/fixtures/csg/cases.txt");
const REFERENCE: &str = include_str!("../../../tests/fixtures/csg/reference.tsv");

pub struct RefRow {
    pub volume: f64,
    pub area: f64,
    pub solids: usize,
    pub faces: usize,
}

pub fn reference() -> BTreeMap<String, RefRow> {
    let mut out = BTreeMap::new();
    for line in REFERENCE.lines().skip(1) {
        let c: Vec<&str> = line.split('\t').collect();
        if c.len() < 7 {
            continue;
        }
        out.insert(
            c[0].to_string(),
            RefRow {
                volume: c[1].parse().unwrap(),
                area: c[2].parse().unwrap(),
                solids: c[3].parse().unwrap(),
                faces: c[4].parse().unwrap(),
            },
        );
    }
    out
}

pub enum Step {
    Block([f64; 12]),
    Cyl([f64; 11]),
    Op(BoolOp),
}

pub fn cases() -> Vec<(String, Vec<Step>)> {
    let mut out = Vec::new();
    let mut cur: Option<(String, Vec<Step>)> = None;
    for line in CASES.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut it = line.split_whitespace();
        let head = it.next().unwrap();
        let nums: Vec<f64> = it.clone().filter_map(|t| t.parse().ok()).collect();
        match head {
            "case" => cur = Some((it.next().unwrap().to_string(), Vec::new())),
            "end" => out.push(cur.take().unwrap()),
            "block" => cur
                .as_mut()
                .unwrap()
                .1
                .push(Step::Block(nums.try_into().unwrap())),
            "cylinder" => cur
                .as_mut()
                .unwrap()
                .1
                .push(Step::Cyl(nums.try_into().unwrap())),
            "unite" => cur.as_mut().unwrap().1.push(Step::Op(BoolOp::Unite)),
            "subtract" => cur.as_mut().unwrap().1.push(Step::Op(BoolOp::Subtract)),
            "intersect" => cur.as_mut().unwrap().1.push(Step::Op(BoolOp::Intersect)),
            other => panic!("unknown step {other}"),
        }
    }
    out
}

fn fr(n: &[f64]) -> kgeom::frame::Frame {
    frame(
        v3(n[0], n[1], n[2]),
        v3(n[3], n[4], n[5]),
        v3(n[6], n[7], n[8]),
    )
}

pub fn run_case(steps: &[Step]) -> Result<Brep, BooleanError> {
    let mut stack: Vec<Brep> = Vec::new();
    for s in steps {
        match s {
            Step::Block(n) => {
                let f = fr(n);
                let (dx, dy, dz) = (n[9], n[10], n[11]);
                let corner = f.point_at(-0.5 * dx, -0.5 * dy, -0.5 * dz);
                stack.push(prism(&f.with_origin(corner), &[rect(0.0, 0.0, dx, dy)], dz));
            }
            Step::Cyl(n) => stack.push(cyl_in(&fr(n), n[9], n[10])),
            Step::Op(op) => {
                let b = stack.pop().unwrap();
                let a = stack.pop().unwrap();
                stack.push(boolean(&a, &b, *op)?);
            }
        }
    }
    Ok(stack.pop().unwrap())
}

pub fn category(e: &BooleanError) -> &'static str {
    match e {
        BooleanError::InvalidOperand { .. } => "invalid-operand",
        BooleanError::AmbiguousGeometry { .. } => "ambiguous",
        BooleanError::TangentContact { .. } => "tangent",
        BooleanError::NonRepresentableIntersection { .. } => "non-representable",
        BooleanError::NonManifoldResult { .. } => "non-manifold",
        BooleanError::DegenerateSliver { .. } => "sliver",
        BooleanError::InternalInconsistency { .. } => "internal",
    }
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-7 * b.abs() + 1e-9
}

/// Ratchet: every refused case with its category. Improvements must shrink
/// this list; a new refusal or any disagreement fails the test.
const REFUSED: &[(&str, &str)] = &[
    ("crossing_cylinders_subtract", "non-representable"),
    ("crossing_cylinders_unite", "non-representable"),
    // Step 4 unites two blocks touching only along an edge: a non-manifold
    // intermediate, refused by contract (later steps would heal it).
    ("grid_blocks_chain_25", "non-manifold"),
    ("plate_subtract_tilted_hole", "non-representable"),
    ("plate_unite_tilted_boss", "non-representable"),
    ("shaft_cross_hole", "non-representable"),
];

#[test]
fn occt_differential_ratchet() {
    let refs = reference();
    let mut ok = 0;
    let mut refused: Vec<(String, &'static str)> = Vec::new();
    let mut wrong: Vec<String> = Vec::new();
    let mut face_mismatch = Vec::new();
    let mut max_rel = 0.0f64;
    let all = cases();
    assert_eq!(all.len(), refs.len());
    for (name, steps) in &all {
        let r = &refs[name];
        match run_case(steps) {
            Ok(b) => {
                let v = crate::measure::volume(&b).unwrap_or(f64::NAN);
                let a = crate::measure::area(&b).unwrap_or(f64::NAN);
                let valid = validate(&b).is_ok();
                if close(v, r.volume) && close(a, r.area) && b.solids.len() == r.solids && valid {
                    ok += 1;
                    if r.volume > 0.0 {
                        max_rel = max_rel.max((v - r.volume).abs() / r.volume);
                    }
                    if b.faces.len() != r.faces {
                        face_mismatch.push(format!("{name}: {} vs {}", b.faces.len(), r.faces));
                    }
                } else {
                    wrong.push(format!(
                        "{name}: vol {v} vs {} area {a} vs {} solids {} vs {} valid {valid}",
                        r.volume,
                        r.area,
                        b.solids.len(),
                        r.solids
                    ));
                }
            }
            Err(e) => refused.push((name.clone(), category(&e))),
        }
    }
    eprintln!(
        "occt: ok {ok} refused {} wrong {} total {} max_rel_volume {max_rel:e} face_mismatch {}",
        refused.len(),
        wrong.len(),
        all.len(),
        face_mismatch.len()
    );
    for f in &face_mismatch {
        eprintln!("face count differs: {f}");
    }
    assert!(
        wrong.is_empty(),
        "disagreements with OpenCascade: {wrong:#?}"
    );
    refused.sort();
    let expect: Vec<(String, &str)> = REFUSED.iter().map(|(n, c)| (n.to_string(), *c)).collect();
    assert_eq!(refused, expect, "refusal ratchet changed");
}
