//! Differential test of edge blends against OpenCascade.
//!
//! `tests/fixtures/blend/cases.txt` holds base solids (CSG stack programs
//! plus polygon prisms) with blend stages whose edges are selected
//! geometrically; `reference.tsv` holds what OpenCascade's
//! `BRepFilletAPI_MakeChamfer` / `MakeFillet` produce for each (or, where
//! three chamfers meet at a corner of a convex polyhedron, the plane-extended
//! mitre computed with OpenCascade Booleans). Both are written by
//! `scripts/oracle/occt/blend_{cases,reference}.py`; OpenCascade is not
//! needed here.
//!
//! Every case OpenCascade completes is classified: agree (volume and area
//! within `1e-7` relative, centroid within `1e-7` of the size, equal solid
//! count, `check_brep` clean), refused (a typed error, ratcheted exactly
//! with its class), or wrong (any other result), which must not occur.

use kcore::tolerance::Tolerances;

use super::tests_fixture::{CASES, Row, check_solids, joined, on_every, reference};
pub use super::tests_fixture::{Outcome, parse, run};
use crate::brep::Brep;
use crate::check::check_brep;
use crate::measure::{area, mass_properties, volume};
use crate::tess::{Mesh, TessOptions};

const REFERENCE: &str = include_str!("../../tests/fixtures/blend/reference.tsv");

/// Relative agreement on volume, area and centroid.
const AGREE: f64 = 1.0e-7;

/// References less exact than [`AGREE`]: OpenCascade approximates the edge
/// between a sphere and a chamfer's cone here, and its own two frames differ
/// by as much. The closed form decides these sections in
/// `circular_edges_beside_every_carrier`.
const APPROXIMATE: &[&str] = &[
    "ball_neck_chamfer",
    "ball_neck_chamfer_tilted",
    "two_balls_chamfer",
];
const AGREE_APPROXIMATE: f64 = 1.0e-6;

/// Compare a kernel result with its reference row; `Err` describes a
/// disagreement.
fn compare(name: &str, solid: &Brep, counts: &[usize], row: &Row) -> Result<f64, String> {
    check_brep(solid, Tolerances::default()).map_err(|e| format!("check_brep: {e:?}"))?;
    if joined(counts) != row.edges {
        return Err(format!("selected {} vs {}", joined(counts), row.edges));
    }
    if solid.solids.len() != row.solids {
        return Err(format!("solids {} vs {}", solid.solids.len(), row.solids));
    }
    let measured = mass_properties(solid).map_err(|e| format!("measure: {e:?}"))?;
    let scale = row.area.sqrt();
    let within = if APPROXIMATE.contains(&name) {
        AGREE_APPROXIMATE
    } else {
        AGREE
    };
    let close = |a: f64, b: f64, size: f64| (a - b).abs() <= within * size;
    let centroid = [
        measured.centroid.x,
        measured.centroid.y,
        measured.centroid.z,
    ];
    if !close(measured.volume, row.volume, row.volume.abs())
        || !close(measured.area, row.area, row.area.abs())
        || (0..3).any(|i| !close(centroid[i], row.centroid[i], scale))
    {
        return Err(format!(
            "volume {} vs {}, area {} vs {}, centroid {centroid:?} vs {:?}",
            measured.volume, row.volume, measured.area, row.area, row.centroid
        ));
    }
    let error = |a: f64, b: f64| (a - b).abs() / b.abs();
    Ok(error(measured.volume, row.volume).max(error(measured.area, row.area)))
}

/// Outcome of the whole differential.
#[derive(Default)]
struct Tally {
    agree: Vec<String>,
    refused: Vec<(String, String)>,
    wrong: Vec<String>,
    /// Cases OpenCascade did not give a comparable answer for, with the
    /// kernel's outcome.
    excluded: Vec<(String, String)>,
    face_mismatch: Vec<String>,
    /// Largest relative difference of volume or area, and its case.
    worst: (f64, String),
}

fn differential() -> Tally {
    let cases = parse(CASES);
    let rows = reference(REFERENCE);
    assert_eq!(cases.len(), rows.len(), "cases and reference rows");
    let outcomes = on_every(&cases, run);
    let mut t = Tally::default();
    for (case, outcome) in cases.iter().zip(outcomes) {
        let row = &rows[&case.name];
        let name = case.name.clone();
        if row.status != "ok" {
            let what = match &outcome {
                Outcome::Solid(solid, _) => match check_brep(solid, Tolerances::default()) {
                    Ok(()) => "solid".to_string(),
                    Err(e) => format!("INVALID {e:?}"),
                },
                Outcome::Refused(class, _) => class.clone(),
                Outcome::Unselected(stage) => format!("unselected:{stage}"),
            };
            t.excluded.push((name, format!("{} -> {what}", row.status)));
            continue;
        }
        match outcome {
            Outcome::Solid(solid, counts) => match compare(&case.name, &solid, &counts, row) {
                Ok(error) => {
                    if error > t.worst.0 && !APPROXIMATE.contains(&name.as_str()) {
                        t.worst = (error, name.clone());
                    }
                    if solid.faces.len() != row.faces {
                        t.face_mismatch.push(format!(
                            "{name}: {} vs {}",
                            solid.faces.len(),
                            row.faces
                        ));
                    }
                    t.agree.push(name);
                }
                Err(why) => t.wrong.push(format!("{name} [{}]: {why}", case.family)),
            },
            Outcome::Refused(class, counts) => {
                // A refusal after selecting other edges than OpenCascade did
                // is a selection disagreement, not a refusal.
                let reference: Vec<&str> = row.edges.split('+').collect();
                let reached: Vec<String> = counts.iter().map(usize::to_string).collect();
                if !reached.iter().zip(&reference).all(|(a, b)| a == b) {
                    t.wrong.push(format!(
                        "{name}: selected {} vs {}",
                        joined(&counts),
                        row.edges
                    ));
                } else {
                    t.refused.push((name, class));
                }
            }
            Outcome::Unselected(stage) => t
                .wrong
                .push(format!("{name}: stage {stage} selects nothing")),
        }
    }
    let kinds = rows.values().filter(|r| r.kind == "mitre").count();
    eprintln!(
        "blend occt: agree {} refused {} wrong {} excluded {} total {} (mitre references {kinds}, face count differs {}, worst {:.1e} {})",
        t.agree.len(),
        t.refused.len(),
        t.wrong.len(),
        t.excluded.len(),
        cases.len(),
        t.face_mismatch.len(),
        t.worst.0,
        t.worst.1
    );
    if std::env::var_os("BLEND_OCCT_VERBOSE").is_some() {
        for (n, c) in &t.refused {
            eprintln!("refused {n} {c}");
        }
        for (n, c) in &t.excluded {
            eprintln!("excluded {n} {c}");
        }
        for f in &t.face_mismatch {
            eprintln!("faces {f}");
        }
    }
    t
}

/// Refused cases with their classes. Improvements must shrink this list; a
/// new refusal or any disagreement fails the test.
const REFUSED: &[(&str, &str)] = &[
    ("across_fillet_3p0_fillet_1p0", "boolean:non-representable"),
    (
        "across_fillet_3p0_fillet_1p0_tilted",
        "boolean:non-representable",
    ),
    (
        "across_fillet_5p0_fillet_2p0_tilted",
        "boolean:non-representable",
    ),
    ("around_fillet_3p0_fillet_1p0", "boolean:non-representable"),
    (
        "around_fillet_3p0_fillet_1p0_tilted",
        "boolean:non-representable",
    ),
    (
        "around_fillet_5p0_fillet_2p0_tilted",
        "boolean:non-representable",
    ),
    ("boss_foot_loop_fillet_tilted", "boolean:ambiguous"),
    ("bracket_hole_8_chamfer", "interference"),
    ("bracket_hole_8_chamfer_tilted", "interference"),
    ("bracket_hole_8_fillet", "interference"),
    ("bracket_hole_8_fillet_tilted", "interference"),
    ("cone_rim_base_03_tilted", "tool:SpindleTorus"),
    ("cone_rim_base_07_tilted", "tool:SpindleTorus"),
    ("cone_rim_base_10", "tool:SpindleTorus"),
    ("cone_rim_top_02", "tool:SpindleTorus"),
    ("cone_rim_top_06", "tool:SpindleTorus"),
    ("cone_rim_top_11_tilted", "tool:SpindleTorus"),
    ("cone_rim_top_15_tilted", "tool:SpindleTorus"),
    ("cylinder_rim_bottom_07_tilted", "tool:SpindleTorus"),
    ("cylinder_rim_bottom_10", "tool:SpindleTorus"),
    ("cylinder_rim_top_03_tilted", "tool:SpindleTorus"),
    ("cylinder_rim_top_15_tilted", "tool:SpindleTorus"),
    ("eccentric_tube_chamfer", "boolean:non-representable"),
    ("eccentric_tube_chamfer_tilted", "boolean:non-representable"),
    ("eccentric_tube_fillet", "boolean:non-representable"),
    ("eccentric_tube_fillet_tilted", "boolean:non-representable"),
    ("edge_on_scallop_fillet", "boolean:non-representable"),
    ("edge_on_scallop_fillet_tilted", "boolean:non-representable"),
    ("flat_top_loop_chamfer", "boolean:non-representable"),
    ("flat_top_loop_chamfer_tilted", "boolean:non-representable"),
    ("flat_top_loop_fillet", "boolean:non-representable"),
    ("flat_top_loop_fillet_tilted", "boolean:non-representable"),
    ("rounded_top_loop_fillet_0p8_0p5", "tool:SpindleTorus"),
    (
        "rounded_top_loop_fillet_0p8_0p5_tilted",
        "tool:SpindleTorus",
    ),
    ("shaft_flat_arc_chamfer", "boolean:non-representable"),
    ("shaft_flat_arc_fillet", "boolean:non-representable"),
    ("shaft_flat_top_line_fillet", "boolean:non-representable"),
    ("slotted_bore_chamfer", "boolean:non-representable"),
    ("slotted_bore_chamfer_tilted", "boolean:non-representable"),
    ("slotted_bore_fillet", "boolean:non-representable"),
    ("slotted_bore_fillet_tilted", "boolean:non-representable"),
    ("slotted_end_blind_chamfer", "boolean:non-representable"),
    (
        "slotted_end_blind_chamfer_tilted",
        "boolean:non-representable",
    ),
    ("slotted_end_blind_fillet", "boolean:non-representable"),
    (
        "slotted_end_blind_fillet_tilted",
        "boolean:non-representable",
    ),
    ("slotted_end_through_chamfer", "boolean:non-representable"),
    (
        "slotted_end_through_chamfer_tilted",
        "boolean:non-representable",
    ),
    ("slotted_end_through_fillet", "boolean:non-representable"),
    (
        "slotted_end_through_fillet_tilted",
        "boolean:non-representable",
    ),
    ("stepped_shaft_end_10", "tool:SpindleTorus"),
    ("wall_step_3p0_chamfer", "interference"),
    ("wall_step_3p0_chamfer_tilted", "interference"),
    ("wall_step_3p0_fillet", "interference"),
    ("wall_step_3p0_fillet_tilted", "interference"),
];

/// Cases without a comparable OpenCascade answer, with the kernel's
/// outcome (`status -> outcome`).
const EXCLUDED: &[(&str, &str)] = &[
    ("block_too_large_0_chamfer", "failed:blend0 -> interference"),
    ("block_too_large_0_fillet", "failed:blend0 -> interference"),
    ("block_too_large_1_chamfer", "failed:blend0 -> interference"),
    ("block_too_large_1_fillet", "failed:blend0 -> interference"),
    (
        "rounded_top_loop_chamfer_0p4_0p4",
        "failed:blend1 -> tool:ConeApex",
    ),
    ("rounded_one_edge_chamfer", "chain:1 -> solid"),
    ("rounded_one_edge_fillet", "chain:1 -> solid"),
    ("l_concave_and_top_chamfer", "corner:0 -> solid"),
    (
        "rounded_top_loop_chamfer_0p4_0p4_tilted",
        "failed:blend1 -> tool:ConeApex",
    ),
    ("rounded_one_edge_chamfer_tilted", "chain:1 -> solid"),
    ("rounded_one_edge_fillet_tilted", "chain:1 -> solid"),
    ("l_concave_and_top_chamfer_tilted", "corner:0 -> solid"),
    ("slant_end_1p4_chamfer", "invalid -> solid"),
    ("slant_end_2p0_chamfer", "invalid -> solid"),
    ("shoulder_5_chamfer", "failed:blend0 -> interference"),
    ("shoulder_30_chamfer", "failed:blend0 -> interference"),
    ("nicked_edge_2p0_chamfer", "failed:blend0 -> interference"),
    ("shoulder_5_fillet", "failed:blend0 -> interference"),
    ("shoulder_30_fillet", "failed:blend0 -> interference"),
    ("nicked_edge_2p0_fillet", "failed:blend0 -> interference"),
    ("slant_end_1p4_chamfer_tilted", "invalid -> solid"),
    ("slant_end_2p0_chamfer_tilted", "invalid -> solid"),
    ("shoulder_5_chamfer_tilted", "failed:blend0 -> interference"),
    (
        "shoulder_30_chamfer_tilted",
        "failed:blend0 -> interference",
    ),
    (
        "nicked_edge_2p0_chamfer_tilted",
        "failed:blend0 -> interference",
    ),
    ("shoulder_5_fillet_tilted", "failed:blend0 -> interference"),
    ("shoulder_30_fillet_tilted", "failed:blend0 -> interference"),
    (
        "nicked_edge_2p0_fillet_tilted",
        "failed:blend0 -> interference",
    ),
    ("ends_on_fillet_chamfer", "chain:1 -> solid"),
    ("ends_on_equal_fillet_chamfer", "chain:1 -> solid"),
    ("beside_fillet_chamfer", "chain:1 -> solid"),
    ("ends_on_fillet_fillet", "chain:1 -> solid"),
    ("ends_on_equal_fillet_fillet", "chain:1 -> solid"),
    ("beside_fillet_fillet", "chain:1 -> solid"),
    ("wall_turned_3p0_chamfer", "failed:blend0 -> solid"),
    ("wall_cavity_3p0_chamfer", "failed:blend0 -> solid"),
    ("wall_turned_3p0_fillet", "failed:blend0 -> solid"),
    ("wall_cavity_3p0_fillet", "failed:blend0 -> solid"),
    ("ends_on_fillet_chamfer_tilted", "chain:1 -> solid"),
    ("ends_on_equal_fillet_chamfer_tilted", "chain:1 -> solid"),
    ("beside_fillet_chamfer_tilted", "chain:1 -> solid"),
    ("ends_on_fillet_fillet_tilted", "chain:1 -> solid"),
    ("ends_on_equal_fillet_fillet_tilted", "chain:1 -> solid"),
    ("beside_fillet_fillet_tilted", "chain:1 -> solid"),
    ("wall_turned_3p0_chamfer_tilted", "failed:blend0 -> solid"),
    ("wall_cavity_3p0_chamfer_tilted", "failed:blend0 -> solid"),
    ("wall_turned_3p0_fillet_tilted", "failed:blend0 -> solid"),
    ("wall_cavity_3p0_fillet_tilted", "failed:blend0 -> solid"),
];

/// Known wrong answers (minimal cases, kept failing until fixed).
const KNOWN_WRONG: &[&str] = &[];

#[test]
fn occt_blend_differential_ratchet() {
    let t = differential();
    for w in &t.wrong {
        eprintln!("WRONG {w}");
    }
    assert!(
        t.wrong.is_empty(),
        "disagreements with OpenCascade (known: {KNOWN_WRONG:?}): {:#?}",
        t.wrong
    );
    let mut refused = t.refused.clone();
    refused.sort();
    let expect: Vec<(String, String)> = REFUSED
        .iter()
        .map(|(n, c)| (n.to_string(), c.to_string()))
        .collect();
    assert_eq!(refused, expect, "refusal ratchet changed");
    let excluded: Vec<(String, String)> = EXCLUDED
        .iter()
        .map(|(n, c)| (n.to_string(), c.to_string()))
        .collect();
    assert_eq!(t.excluded, excluded, "excluded outcomes changed");
    assert_eq!(t.agree.len(), 569);
}

/// Mesh every solid of the ratchet: the volume between the triangles may
/// differ from the exact one by the chord tolerance over the whole surface.
fn meshes_enclose_the_volume(part: usize, count: usize) {
    let (solids, failed) = check_solids(part, 3, |solid| {
        let say = |e: &dyn core::fmt::Debug| format!("{e:?}");
        let (v, a) = (
            volume(solid).map_err(|e| say(&e))?,
            area(solid).map_err(|e| say(&e))?,
        );
        let chord = 1.0e-3 * a.sqrt();
        let mesh = Mesh::of(solid, &TessOptions::new(chord)).map_err(|e| say(&e))?;
        let off = (mesh.volume() - v).abs();
        if off <= chord * a {
            Ok(())
        } else {
            Err(format!("mesh volume {} vs {v}", mesh.volume()))
        }
    });
    assert!(failed.is_empty(), "{failed:#?}");
    assert_eq!(solids, count);
}

#[test]
fn meshes_of_blended_solids_first_third() {
    meshes_enclose_the_volume(0, 201);
}

#[test]
fn meshes_of_blended_solids_second_third() {
    meshes_enclose_the_volume(1, 190);
}

#[test]
fn meshes_of_blended_solids_last_third() {
    meshes_enclose_the_volume(2, 208);
}

/// Development aid: the differential on case files named by
/// `BLEND_CASES` and `BLEND_REFERENCE`, printed.
#[test]
#[ignore = "needs files named in the environment"]
fn compare_named_files() {
    let read = |name: &str| std::fs::read_to_string(std::env::var(name).unwrap()).unwrap();
    let rows = reference(&read("BLEND_REFERENCE"));
    for case in parse(&read("BLEND_CASES")) {
        let row = &rows[&case.name];
        let start = std::time::Instant::now();
        let said = match run(&case) {
            Outcome::Solid(solid, counts) => {
                let faces = solid.faces.len();
                let mesh = Mesh::of(&solid, &TessOptions::new(2.0e-3)).expect("mesh");
                let gap = (mesh.volume() - volume(&solid).unwrap()).abs() / area(&solid).unwrap();
                assert!(gap <= 2.0e-3, "{}: mesh off by {gap}", case.name);
                match compare(&case.name, &solid, &counts, row) {
                    Ok(_) => format!("agree, faces {faces} vs {}", row.faces),
                    Err(why) => format!("DIFFER faces {faces} vs {}: {why}", row.faces),
                }
            }
            Outcome::Refused(class, _) => format!("refused {class}"),
            Outcome::Unselected(stage) => format!("unselected {stage}"),
        };
        println!(
            "{} [{}] {said} ({:.1?})",
            case.name,
            row.status,
            start.elapsed()
        );
    }
}
