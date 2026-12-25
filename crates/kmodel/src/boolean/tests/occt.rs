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
const CASES_REVOLVED: &str = include_str!("../../../tests/fixtures/csg/cases_revolved.txt");
const REFERENCE_REVOLVED: &str = include_str!("../../../tests/fixtures/csg/reference_revolved.tsv");

const CASES_SECTIONS: &str = include_str!("../../../tests/fixtures/csg/cases_sections.txt");
const REFERENCE_SECTIONS: &str = include_str!("../../../tests/fixtures/csg/reference_sections.tsv");

pub struct RefRow {
    pub volume: f64,
    pub area: f64,
    pub solids: usize,
    pub faces: usize,
}

pub fn reference() -> BTreeMap<String, RefRow> {
    parse_reference(REFERENCE)
}

fn parse_reference(text: &str) -> BTreeMap<String, RefRow> {
    let mut out = BTreeMap::new();
    for line in text.lines().skip(1) {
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
    Cone([f64; 12]),
    Sphere([f64; 10]),
    Torus([f64; 11]),
    Op(BoolOp),
}

pub fn cases() -> Vec<(String, Vec<Step>)> {
    parse_cases(CASES)
}

pub fn parse_cases(text: &str) -> Vec<(String, Vec<Step>)> {
    let mut out = Vec::new();
    let mut cur: Option<(String, Vec<Step>)> = None;
    for line in text.lines() {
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
            "cone" => cur
                .as_mut()
                .unwrap()
                .1
                .push(Step::Cone(nums.try_into().unwrap())),
            "sphere" => cur
                .as_mut()
                .unwrap()
                .1
                .push(Step::Sphere(nums.try_into().unwrap())),
            "torus" => cur
                .as_mut()
                .unwrap()
                .1
                .push(Step::Torus(nums.try_into().unwrap())),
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

/// The primitive solid of a non-operation step.
pub fn solid_of(step: &Step) -> Brep {
    match step {
        Step::Block(n) => {
            let f = fr(n);
            let (dx, dy, dz) = (n[9], n[10], n[11]);
            let corner = f.point_at(-0.5 * dx, -0.5 * dy, -0.5 * dz);
            prism(&f.with_origin(corner), &[rect(0.0, 0.0, dx, dy)], dz)
        }
        Step::Cyl(n) => cyl_in(&fr(n), n[9], n[10]),
        Step::Cone(n) => crate::build::cone(&fr(n), n[9], n[10], n[11]).expect("cone"),
        Step::Sphere(n) => crate::build::sphere(&fr(n), n[9]).expect("sphere"),
        Step::Torus(n) => crate::build::torus(&fr(n), n[9], n[10]).expect("torus"),
        Step::Op(_) => panic!("an operation is no solid"),
    }
}

/// Every case of the fixture corpora.
pub fn all_cases() -> Vec<(String, Vec<Step>)> {
    let mut out = cases();
    out.extend(parse_cases(CASES_REVOLVED));
    out
}

pub fn run_case(steps: &[Step]) -> Result<Brep, BooleanError> {
    let mut stack: Vec<Brep> = Vec::new();
    for s in steps {
        if let Step::Op(op) = s {
            let b = stack.pop().unwrap();
            let a = stack.pop().unwrap();
            stack.push(boolean(&a, &b, *op)?);
        } else {
            stack.push(solid_of(s));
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

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * b.abs() + 1e-9
}

/// Ratchet: every refused case with its category. Improvements must shrink
/// this list; a new refusal or any disagreement fails the test.
const REFUSED: &[(&str, &str)] = &[
    // Step 4 unites two blocks touching only along an edge: a non-manifold
    // intermediate, refused by contract (later steps would heal it).
    ("grid_blocks_chain_25", "non-manifold"),
];

/// Outcome counts of one differential run.
#[derive(Debug, Default)]
struct Tally {
    /// Agreed with exact measure (volume, area).
    exact: usize,
    /// Agreed by line-quadrature volume (measure does not cover the
    /// result's carriers).
    sampled: usize,
    refused: Vec<(String, &'static str)>,
    wrong: Vec<String>,
}

/// Run a case set against its reference. `tol` is the relative tolerance
/// for exact measure; quadrature volumes are compared at 1e-3.
fn differential(
    cases: Vec<(String, Vec<Step>)>,
    refs: &BTreeMap<String, RefRow>,
    tol: f64,
) -> Tally {
    assert_eq!(cases.len(), refs.len());
    let mut t = Tally::default();
    let mut face_mismatch = Vec::new();
    for (name, steps) in &cases {
        let r = &refs[name];
        match run_case(steps) {
            Ok(b) => {
                let valid = validate(&b).is_ok()
                    && (b.solids.is_empty()
                        || crate::check::check_brep(&b, kcore::tolerance::Tolerances::default())
                            .is_ok());
                let solids = b.solids.len() == r.solids;
                let (ok, exact, v, a) = match (crate::measure::volume(&b), crate::measure::area(&b))
                {
                    (Ok(v), Ok(a)) => {
                        (close(v, r.volume, tol) && close(a, r.area, tol), true, v, a)
                    }
                    _ => {
                        let v = qvol(&b, 160);
                        (close(v, r.volume, 1e-3), false, v, f64::NAN)
                    }
                };
                if ok && solids && valid {
                    if exact {
                        t.exact += 1;
                    } else {
                        t.sampled += 1;
                    }
                    if b.faces.len() != r.faces {
                        face_mismatch.push(format!("{name}: {} vs {}", b.faces.len(), r.faces));
                    }
                } else {
                    t.wrong.push(format!(
                        "{name}: vol {v} vs {} area {a} vs {} solids {} vs {} valid {valid}",
                        r.volume,
                        r.area,
                        b.solids.len(),
                        r.solids
                    ));
                }
            }
            Err(e) => {
                if std::env::var_os("OCCT_VERBOSE").is_some() {
                    eprintln!("ERR {name}: {e}");
                }
                t.refused.push((name.clone(), category(&e)))
            }
        }
    }
    t.refused.sort();
    eprintln!(
        "occt: exact {} sampled {} refused {} wrong {} total {} face_mismatch {}",
        t.exact,
        t.sampled,
        t.refused.len(),
        t.wrong.len(),
        cases.len(),
        face_mismatch.len()
    );
    for f in &face_mismatch {
        eprintln!("face count differs: {f}");
    }
    t
}

#[test]
fn occt_differential_ratchet() {
    let t = differential(cases(), &reference(), 1e-7);
    assert!(
        t.wrong.is_empty(),
        "disagreements with OpenCascade: {:#?}",
        t.wrong
    );
    let expect: Vec<(String, &str)> = REFUSED.iter().map(|(n, c)| (n.to_string(), *c)).collect();
    assert_eq!(t.refused, expect, "refusal ratchet changed");
    assert_eq!(t.exact, 318);
}

/// Revolved-set refusals with their categories.
const REFUSED_REVOLVED: &[(&str, &str)] = &[];

/// Ratchet of the revolved set (cones, spheres, tori, oblique cuts),
/// compared at 1e-6 as its README prescribes.
#[test]
fn occt_revolved_differential_ratchet() {
    let t = differential(
        parse_cases(CASES_REVOLVED),
        &parse_reference(REFERENCE_REVOLVED),
        1e-6,
    );
    for (n, c) in &t.refused {
        eprintln!("refused {n} {c}");
    }
    for w in &t.wrong {
        eprintln!("WRONG {w}");
    }
    assert!(
        t.wrong.is_empty(),
        "disagreements with OpenCascade: {:#?}",
        t.wrong
    );
    let expect: Vec<(String, &str)> = REFUSED_REVOLVED
        .iter()
        .map(|(n, c)| (n.to_string(), *c))
        .collect();
    assert_eq!(t.refused, expect, "revolved refusal ratchet changed");
    assert_eq!(t.exact, 413);
    assert_eq!(t.sampled, 0);
}

/// Sections-set refusals with their categories.
///
/// `ssi` does not intersect tori with cylinders off their axis.
const REFUSED_SECTIONS: &[(&str, &str)] = &[
    ("chain_torus_sliced_drilled", "non-representable"),
    ("chain_torus_sliced_drilled_tilted", "non-representable"),
    ("section_torus_drilled", "non-representable"),
    ("section_torus_drilled_tilted", "non-representable"),
];

/// Part `k` of [`SPLIT`] of the sections set: its evaluations of general
/// curves are slow in a debug build.
fn sections(k: usize) {
    let mut refs = parse_reference(REFERENCE_SECTIONS);
    let part: Vec<_> = parse_cases(CASES_SECTIONS)
        .into_iter()
        .enumerate()
        .filter(|(i, _)| i % SPLIT == k)
        .map(|(_, c)| c)
        .collect();
    refs.retain(|name, _| part.iter().any(|c| c.0 == *name));
    let expect: Vec<(String, &str)> = REFUSED_SECTIONS
        .iter()
        .filter(|(n, _)| refs.contains_key(*n))
        .map(|(n, c)| (n.to_string(), *c))
        .collect();
    let total = part.len();
    let t = differential(part, &refs, 1e-6);
    assert!(
        t.wrong.is_empty(),
        "disagreements with OpenCascade: {:#?}",
        t.wrong
    );
    assert_eq!(t.refused, expect, "sections refusal ratchet changed");
    assert_eq!(t.exact, total - expect.len());
}

const SPLIT: usize = 20;

/// Surfaces meeting in curves that are no conics, inside the faces
/// (`section_*`, `chain_*`, `shaft_*`) or only outside them (`apart_*`).
mod sections_ratchet {
    #[test]
    fn part_00() {
        super::sections(0);
    }
    #[test]
    fn part_01() {
        super::sections(1);
    }
    #[test]
    fn part_02() {
        super::sections(2);
    }
    #[test]
    fn part_03() {
        super::sections(3);
    }
    #[test]
    fn part_04() {
        super::sections(4);
    }
    #[test]
    fn part_05() {
        super::sections(5);
    }
    #[test]
    fn part_06() {
        super::sections(6);
    }
    #[test]
    fn part_07() {
        super::sections(7);
    }
    #[test]
    fn part_08() {
        super::sections(8);
    }
    #[test]
    fn part_09() {
        super::sections(9);
    }
    #[test]
    fn part_10() {
        super::sections(10);
    }
    #[test]
    fn part_11() {
        super::sections(11);
    }
    #[test]
    fn part_12() {
        super::sections(12);
    }
    #[test]
    fn part_13() {
        super::sections(13);
    }
    #[test]
    fn part_14() {
        super::sections(14);
    }
    #[test]
    fn part_15() {
        super::sections(15);
    }
    #[test]
    fn part_16() {
        super::sections(16);
    }
    #[test]
    fn part_17() {
        super::sections(17);
    }
    #[test]
    fn part_18() {
        super::sections(18);
    }
    #[test]
    fn part_19() {
        super::sections(19);
    }
}
