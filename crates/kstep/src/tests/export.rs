//! Export differential: every corpus solid ([`super::corpus`]) is written,
//! read back through `kstep`, and compared with OpenCascade's reading of the
//! same file.
//!
//! * Re-import through [`read_step`] gives the same solid count, the same
//!   `(faces, edges, vertices)` and volume, area and centroid equal to the
//!   kernel's `kmodel::measure` of the original to `1e-11` (relative; the
//!   centroid relative to the model size).
//! * `tests/fixtures/export/reference.tsv` holds OpenCascade's reading of
//!   the bytes this writer produced (`scripts/oracle/occt/step_export_reference.py`):
//!   transferred, `BRepCheck_Analyzer` validity, solid count, volume, area
//!   and centroid from `BRepGProp` adaptive integration, and the counts of
//!   faces, edges and vertices, which must equal the file's
//!   `ADVANCED_FACE`, `EDGE_CURVE` and `VERTEX_POINT` counts (OpenCascade
//!   neither merges nor splits anything). The kernel's measures must agree
//!   with the reference to [`TOLERANCE`] relative.
//! * Cases in [`KNOWN`] are pinned findings with their reason: each must
//!   still fail exactly as recorded (the list may only shrink).
//!
//! Regenerating the reference (dev time only, outside the normal lanes):
//!
//! ```text
//! KSTEP_EXPORT_DIR=/scratch/dir cargo test -p kstep --lib export::write_export_corpus -- --ignored
//! occt-python scripts/oracle/occt/step_export_reference.py /scratch/dir \
//!     crates/kstep/tests/fixtures/export/reference.tsv
//! ```
//!
//! The reference records the FNV-1a hash of each file it read; a case whose
//! bytes have changed since is reported as stale (its measures are still
//! compared, the kernel solid being the same shape).

use kgeom::vec::Vec3;
use kmodel::brep::Brep;
use kmodel::measure::mass_properties;

use super::corpus::{Case, shapes};
use super::reframe::reframe;
use super::support::{concat, counts};
use crate::{LengthUnit, ReadOptions, StepWriteError, WriteOptions, read_step, write_step};

/// Default relative agreement with OpenCascade's measures.
pub const TOLERANCE: f64 = 1e-7;

/// Pinned findings: `(case, finding text)`. Every finding of a case must
/// contain the text of one of its pins, and every pin must still match a
/// finding: remove a pin when it stops failing (the list may only shrink).
const KNOWN: &[(&str, &str)] = &[];

/// Per-shape relative tolerance (pattern: a case-name prefix) where
/// OpenCascade's own reading is the limit, with the justification: the
/// kernel's measures equal independent integrals to 1e-12
/// ([`loosened_cases_match_independent_integrals`]).
const LOOSE: &[(&str, f64, &str)] = &[
    (
        "oblique_cut_cylinder.",
        5e-6,
        "OpenCascade approximates the parameter curve of an ellipse on a cylinder",
    ),
    (
        "cone_oblique_cut.",
        5e-6,
        "OpenCascade approximates the parameter curve of an ellipse on a cone",
    ),
];

const REFERENCE: &str = include_str!("../../tests/fixtures/export/reference.tsv");

/// The corpus and, after each case, the same solid described with other
/// frames, parameter origins, directions and orders (`<case>~`), which must
/// be a valid neutral form too.
fn corpus(class: Option<&str>) -> (Vec<Case>, Vec<(String, String)>) {
    use kcore::tolerance::Tolerances;
    let (cases, refused) = super::corpus::corpus(class);
    let mut out = Vec::new();
    for case in cases {
        let name = format!("{}~", case.name);
        let brep = reframe(&case.brep, case.scale, fnv(&name));
        kmodel::check::check_brep(&brep, Tolerances::default())
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let twin = Case { name, brep, ..case };
        out.push(case);
        out.push(twin);
    }
    (out, refused)
}

/// Volume, area and centroid.
#[derive(Debug, Clone, Copy)]
struct Mass {
    volume: f64,
    area: f64,
    centroid: Vec3,
}

fn mass(b: &Brep) -> Result<Mass, String> {
    let m = mass_properties(b).map_err(|e| format!("measure: {e:?}"))?;
    Ok(Mass {
        volume: m.volume,
        area: m.area,
        centroid: m.centroid,
    })
}

fn options(case: &Case) -> WriteOptions {
    WriteOptions {
        // Millimetre-sized cases are written in millimetres.
        length_unit: if case.scale < 1e-2 {
            LengthUnit::Millimetre
        } else {
            LengthUnit::Metre
        },
        file_name: format!("{}.step", case.name),
        ..WriteOptions::default()
    }
}

/// FNV-1a, 64 bit.
pub(super) fn fnv(text: &str) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in text.bytes() {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    h
}

/// `(faces, edges, vertices)` of a written file that do not depend on how
/// a reader completes periodic faces: every `ADVANCED_FACE`; the
/// `EDGE_CURVE`s no face uses twice (not seams); the vertices bounding such
/// an edge with distinct ends. The reference counts OpenCascade's shape the
/// same way (seams: edges closed on a face; degenerate edges excluded).
fn file_counts(text: &str) -> Result<(usize, usize, usize), String> {
    use crate::part21::{Param, parse};
    use std::collections::{BTreeMap, BTreeSet};
    let ex = parse(text, 64).map_err(|e| format!("parse: {e}"))?;
    let record = |id: &u64, name: &str| ex.data.get(id).and_then(|i| i.part(name));
    let refs = |p: Option<&Param>| -> Vec<u64> {
        match p {
            Some(Param::List(items)) => items
                .iter()
                .filter_map(|x| match x {
                    Param::Ref(r) => Some(*r),
                    _ => None,
                })
                .collect(),
            Some(Param::Ref(r)) => vec![*r],
            _ => Vec::new(),
        }
    };
    let mut seams = BTreeSet::new();
    let mut faces = 0;
    for inst in ex.data.values() {
        let Some(face) = inst.part("ADVANCED_FACE") else {
            continue;
        };
        faces += 1;
        let mut uses: BTreeMap<u64, usize> = BTreeMap::new();
        for bound in refs(face.params.get(1)) {
            let b = record(&bound, "FACE_BOUND").or_else(|| record(&bound, "FACE_OUTER_BOUND"));
            for lp in refs(b.and_then(|b| b.params.get(1))) {
                for oe in refs(record(&lp, "EDGE_LOOP").and_then(|l| l.params.get(1))) {
                    for e in refs(record(&oe, "ORIENTED_EDGE").and_then(|o| o.params.get(3))) {
                        *uses.entry(e).or_default() += 1;
                    }
                }
            }
        }
        seams.extend(uses.into_iter().filter(|&(_, n)| n > 1).map(|(e, _)| e));
    }
    let (mut edges, mut vertices) = (0, BTreeSet::new());
    for (id, inst) in &ex.data {
        let Some(edge) = inst.part("EDGE_CURVE") else {
            continue;
        };
        if seams.contains(id) {
            continue;
        }
        edges += 1;
        let ends: Vec<u64> = [1, 2]
            .iter()
            .flat_map(|&k| refs(edge.params.get(k)))
            .collect();
        if let [a, b] = ends[..]
            && a != b
        {
            vertices.insert(a);
            vertices.insert(b);
        }
    }
    Ok((faces, edges, vertices.len()))
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(f64::MIN_POSITIVE)
}

/// OpenCascade's reading of one file.
#[derive(Debug, Clone)]
struct Reference {
    hash: u64,
    transferred: bool,
    valid: bool,
    solids: usize,
    volume: f64,
    area: f64,
    centroid: Vec3,
    counts: (usize, usize, usize),
    flipped: i64,
}

fn reference(name: &str) -> Option<Reference> {
    let mut lines = REFERENCE.lines();
    let header: Vec<&str> = lines.next()?.split('\t').collect();
    let row = lines.find(|l| l.split('\t').next() == Some(name))?;
    let cells: Vec<&str> = row.split('\t').collect();
    let get = |key: &str| {
        header
            .iter()
            .position(|h| *h == key)
            .and_then(|i| cells.get(i).copied())
            .unwrap_or("")
    };
    let f = |key: &str| get(key).parse::<f64>().unwrap_or(f64::NAN);
    let u = |key: &str| get(key).parse::<usize>().unwrap_or(usize::MAX);
    Some(Reference {
        hash: u64::from_str_radix(get("hash"), 16).unwrap_or(0),
        transferred: get("transferred") == "1",
        valid: get("valid") == "1",
        solids: u("solids"),
        volume: f("volume"),
        area: f("area"),
        centroid: Vec3::new(f("cx"), f("cy"), f("cz")),
        counts: (u("faces"), u("edges"), u("vertices")),
        flipped: get("flipped").parse::<i64>().unwrap_or(-1),
    })
}

/// The differential of one case: its findings (empty when it agrees) and
/// whether the reference row is stale.
fn differential(case: &Case) -> (Vec<String>, bool) {
    let mut findings = Vec::new();
    let original = match mass(&case.brep) {
        Ok(m) => m,
        Err(e) => return (vec![e], false),
    };
    let text = match write_step(&case.brep, &options(case)) {
        Ok(text) => text,
        Err(e) => return (vec![writer_finding(&e)], false),
    };
    if let Err(e) = reread(case, &text, &original) {
        findings.push(e);
    }
    let stale = match opencascade(case, &text, &original) {
        Ok(stale) => stale,
        Err(e) => {
            findings.push(e);
            false
        }
    };
    (findings, stale)
}

/// Re-import through `kstep`: same solids, counts and measures.
fn reread(case: &Case, text: &str, original: &Mass) -> Result<(), String> {
    let import = read_step(text, &ReadOptions::default()).map_err(|e| format!("reread: {e}"))?;
    let parts: Vec<Brep> = import.solids.iter().map(|s| s.brep.clone()).collect();
    let back = concat(&parts);
    if back.solids.len() != case.brep.solids.len() {
        return Err(format!(
            "reread: {} solids, wrote {}",
            back.solids.len(),
            case.brep.solids.len()
        ));
    }
    if counts(&back) != counts(&case.brep) {
        return Err(format!(
            "reread counts {:?} vs {:?}",
            counts(&back),
            counts(&case.brep)
        ));
    }
    agree("reread", &mass(&back)?, original, case.scale, 1e-11)
}

/// OpenCascade's reading of the same bytes; `Ok(stale)`.
fn opencascade(case: &Case, text: &str, original: &Mass) -> Result<bool, String> {
    let r = reference(&case.name).ok_or("no reference row: regenerate reference.tsv")?;
    if !r.transferred || r.solids != case.brep.solids.len() {
        return Err(format!(
            "occt: transferred {} with {} solids",
            r.transferred, r.solids
        ));
    }
    if !r.valid {
        return Err("occt: BRepCheck_Analyzer rejects the shape".into());
    }
    if r.flipped != 0 {
        return Err(format!("occt: {} faces re-oriented by healing", r.flipped));
    }
    let file = file_counts(text)?;
    if r.counts != file {
        return Err(format!("occt counts {:?} vs file {file:?}", r.counts));
    }
    let tol = LOOSE
        .iter()
        .find(|(n, ..)| case.name.starts_with(n))
        .map_or(TOLERANCE, |l| l.1);
    let occt = Mass {
        volume: r.volume,
        area: r.area,
        centroid: r.centroid,
    };
    agree("occt", original, &occt, case.scale, tol).map_err(|e| format!("WRONG {e}"))?;
    Ok(r.hash != fnv(text))
}

fn writer_finding(e: &StepWriteError) -> String {
    format!("write: {e}")
}

fn agree(what: &str, a: &Mass, b: &Mass, size: f64, tol: f64) -> Result<(), String> {
    let dv = rel(a.volume, b.volume);
    let da = rel(a.area, b.area);
    let dc = (a.centroid - b.centroid).norm() / size;
    if dv <= tol && da <= tol && dc <= tol {
        Ok(())
    } else {
        Err(format!(
            "{what}: volume {:e} vs {:e} (rel {dv:.1e}), area rel {da:.1e}, centroid rel {dc:.1e}",
            a.volume, b.volume
        ))
    }
}

/// Run the differential over one shape class; returns a summary line.
fn run_class(class: &str) -> String {
    let (cases, refused) = corpus(Some(class));
    assert!(
        refused.is_empty(),
        "corpus shapes refused by kmodel: {refused:?}"
    );
    let mut failures = Vec::new();
    let mut stale = Vec::new();
    let mut known = 0;
    for case in &cases {
        let (findings, is_stale) = differential(case);
        if is_stale {
            stale.push(case.name.clone());
        }
        let pins: Vec<&str> = KNOWN
            .iter()
            .filter(|(pattern, _)| *pattern == case.name.trim_end_matches('~'))
            .map(|(_, reason)| *reason)
            .collect();
        for f in &findings {
            if !pins.iter().any(|p| f.contains(p)) {
                failures.push(format!("{}: {f}", case.name));
            }
        }
        for p in &pins {
            if !findings.iter().any(|f| f.contains(p)) {
                failures.push(format!(
                    "{}: no longer fails with {p:?}; unpin it",
                    case.name
                ));
            }
        }
        known += usize::from(!findings.is_empty());
    }
    assert!(failures.is_empty(), "{class}: {failures:#?}");
    if !stale.is_empty() {
        eprintln!("{class}: reference stale for {stale:?}");
    }
    format!("{class}: {} cases, {known} known", cases.len())
}

#[test]
fn corpus_names_are_unique_and_every_case_has_a_reference() {
    let mut names: Vec<String> = Vec::new();
    let places = super::corpus::places();
    for shape in shapes() {
        for &p in shape.places {
            let name = format!("{}.{}", shape.name, places[p].tag);
            names.push(format!("{name}~"));
            names.push(name);
        }
    }
    let total = names.len();
    names.sort();
    names.dedup();
    assert_eq!(names.len(), total, "duplicate case names");
    let missing: Vec<&String> = names.iter().filter(|n| reference(n).is_none()).collect();
    assert!(missing.is_empty(), "no reference for {missing:?}");
    for (pattern, _) in KNOWN {
        assert!(
            names.iter().any(|n| n == pattern),
            "KNOWN names no case {pattern}"
        );
    }
}

macro_rules! class_tests {
    ($($test:ident => $class:literal),* $(,)?) => {$(
        #[test]
        fn $test() {
            eprintln!("{}", run_class($class));
        }
    )*};
}

class_tests! {
    build_generators_export_like_opencascade_reads_them => "build",
    revolves_export_like_opencascade_reads_them => "revolve",
    sweeps_export_like_opencascade_reads_them => "sweep",
    booleans_export_like_opencascade_reads_them => "boolean",
    blends_export_like_opencascade_reads_them => "blend",
    offsets_export_like_opencascade_reads_them => "offset",
    transforms_export_like_opencascade_reads_them => "transform",
    windows_no_seam_avoids_export_like_opencascade_reads_them => "windows",
    multi_solid_forms_export_like_opencascade_reads_them => "multi",
    cross_holes_export_like_opencascade_reads_them => "section_bores",
    section_cuts_export_like_opencascade_reads_them => "section_cuts",
}

/// Dev-time driver: with `KSTEP_EXPORT_DIR` set, writes every case's STEP
/// file and `kernel.tsv` (the kernel's own measures and counts) there.
#[test]
#[ignore = "writes files; run by hand to regenerate the OpenCascade reference"]
fn write_export_corpus() {
    let Some(dir) = std::env::var_os("KSTEP_EXPORT_DIR") else {
        return;
    };
    let dir = std::path::PathBuf::from(dir);
    let (cases, refused) = corpus(None);
    let mut tsv = String::from(
        "case\tclass\tscale\thash\tsolids\tvolume\tarea\tcx\tcy\tcz\tfaces\tedges\tvertices\twrite\n",
    );
    for case in &cases {
        let m = mass(&case.brep).unwrap_or(Mass {
            volume: f64::NAN,
            area: f64::NAN,
            centroid: Vec3::new(f64::NAN, f64::NAN, f64::NAN),
        });
        let (hash, counts, write) = match write_step(&case.brep, &options(case)) {
            Ok(text) => {
                std::fs::write(dir.join(format!("{}.step", case.name)), &text).expect("write");
                (
                    format!("{:016x}", fnv(&text)),
                    file_counts(&text).unwrap_or((0, 0, 0)),
                    "ok".to_owned(),
                )
            }
            Err(e) => (String::new(), (0, 0, 0), writer_finding(&e)),
        };
        tsv.push_str(&format!(
            "{}\t{}\t{:e}\t{hash}\t{}\t{:e}\t{:e}\t{:e}\t{:e}\t{:e}\t{}\t{}\t{}\t{write}\n",
            case.name,
            case.class,
            case.scale,
            case.brep.solids.len(),
            m.volume,
            m.area,
            m.centroid.x,
            m.centroid.y,
            m.centroid.z,
            counts.0,
            counts.1,
            counts.2,
        ));
    }
    for (name, reason) in &refused {
        tsv.push_str(&format!(
            "{name}\trefused\t\t\t\t\t\t\t\t\t\t\t\t{reason}\n"
        ));
    }
    std::fs::write(dir.join("kernel.tsv"), tsv).expect("write manifest");
}

/// The kernel's measures of the [`LOOSE`] shapes against integrals written
/// here: over the base disc, the solid under a plane `z = z₀ + k y`.
#[test]
fn loosened_cases_match_independent_integrals() {
    use core::f64::consts::PI;
    let (cases, _) = corpus(Some("boolean"));
    let of = |name: &str| {
        let case = cases.iter().find(|c| c.name == name).expect("case");
        mass(&case.brep).expect("measure")
    };
    // Cylinder, radius 0.8, under `z = 1.4 + y tan 30°`.
    let m = of("oblique_cut_cylinder.w1");
    let (r, z0, k) = (0.8_f64, 1.4, 1.0 / 3.0_f64.sqrt());
    let volume = PI * r * r * z0;
    let second = PI * r.powi(4) / 4.0;
    let centroid = Vec3::new(
        0.0,
        k * second / volume,
        (z0 * z0 * PI * r * r + k * k * second) / (2.0 * volume),
    );
    assert!(rel(m.volume, volume) < 1e-12);
    assert!((m.centroid - centroid).norm() < 1e-12, "{:?}", m.centroid);
    // Frustum `z = (1 - ρ) / c` under `z = z₀ + k y`: both heights are
    // linear along a ray, so the radial integral is exact on each side of
    // their crossing; the angular one is a periodic trapezoid sum.
    let m = of("cone_oblique_cut.w1");
    let (sin, cos) = (0.342_020_143_325_668_7, 0.939_692_620_785_908_4);
    let (z0, k, c) = (1.611 - cos, sin / cos, 0.7 / 1.6);
    let steps = 4096;
    let mut volume = 0.0;
    for i in 0..steps {
        let turn = 2.0 * PI * f64::from(i) / f64::from(steps);
        let slope = k * kcore::math::sin(turn);
        let r = (1.0 / c - z0) / (slope + 1.0 / c);
        let under_plane = 0.5 * z0 * r * r + slope * r.powi(3) / 3.0;
        let cone = |r: f64| (0.5 * r * r - r.powi(3) / 3.0) / c;
        volume += (under_plane + cone(1.0) - cone(r)) * 2.0 * PI / f64::from(steps);
    }
    assert!(rel(m.volume, volume) < 1e-12, "{} vs {volume}", m.volume);
}

/// A line's parameter is a length: blocks with sides longer than 2π model
/// units normalize (hectometre-sized corpus cases re-import through this).
#[test]
fn a_straight_edge_longer_than_a_full_turn() {
    use kcore::tolerance::Tolerances;
    use kmodel::normalize::normalize;
    for x in [6.0, 7.0, 700.0] {
        let block =
            kmodel::build::block(&kgeom::frame::Frame::world(), [x, 1.0, 1.0]).expect("block");
        assert!(normalize(&block, Tolerances::default()).is_ok(), "{x}");
    }
}
