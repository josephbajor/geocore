//! OpenCascade reference fixtures on planes and cylinders (`manifest.tsv`): every file reads into
//! convention-checked solids whose independently integrated volume and area
//! match the OCCT manifest, with counts related to OCCT's by the seam rule
//! (`edges = occt_edges - seams`, `vertices = occt_vertices - seam_vertices`,
//! `faces = occt_faces`), and survives `write_step` → `read_step`. The
//! fixtures with cones, spheres, tori and ellipses (`curved_manifest.tsv`)
//! are covered by [`super::curved`].

use kgeom::vec::Point3;

use super::support::{self, Measure, check_conventions, concat, counts, measure, rel};
use crate::{ReadOptions, StepNote, WriteOptions, read_step, write_step};

fn totals(parts: &[kmodel::brep::Brep]) -> (Measure, (usize, usize, usize)) {
    let mut m = Measure {
        volume: 0.0,
        area: 0.0,
    };
    let mut c = (0, 0, 0);
    for b in parts {
        let x = measure(b);
        m.volume += x.volume;
        m.area += x.area;
        let (f, e, v) = counts(b);
        c = (c.0 + f, c.1 + e, c.2 + v);
    }
    (m, c)
}

#[test]
fn every_occt_fixture_matches_its_manifest() {
    let rows = support::manifest();
    assert_eq!(rows.len(), 28);
    for row in rows.into_iter().take(support::PLANE_CYLINDER_FIXTURES) {
        let import = read_step(support::fixture(&row.name), &ReadOptions::default())
            .unwrap_or_else(|e| panic!("{}: {e}", row.name));
        assert_eq!(import.solids.len(), row.solids, "{}", row.name);
        let breps: Vec<_> = import.solids.iter().map(|s| s.brep.clone()).collect();
        for (s, b) in import.solids.iter().zip(&breps) {
            check_conventions(b, s.tolerance).unwrap_or_else(|e| panic!("{}: {e}", row.name));
            assert!(measure(b).volume > 0.0, "{}: orientation", row.name);
        }
        let (m, c) = totals(&breps);
        assert!(
            rel(m.volume, row.volume) < 1e-9,
            "{}: volume {} vs {}",
            row.name,
            m.volume,
            row.volume
        );
        assert!(
            rel(m.area, row.area) < 1e-9,
            "{}: area {} vs {}",
            row.name,
            m.area,
            row.area
        );
        let expected = (
            row.faces,
            row.edges - row.seams,
            row.vertices - row.seam_vertices,
        );
        assert_eq!(c, expected, "{}: counts", row.name);
    }
}

#[test]
fn fixture_notes_report_schema_and_ignored_product_entities() {
    let import = read_step(support::fixture("box"), &ReadOptions::default()).expect("read");
    assert!(import.notes.contains(&StepNote::Schema(vec![
        "AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }".into()
    ])));
    assert!(import.notes.iter().any(|n| matches!(
        n,
        StepNote::IgnoredEntities { entity, count: 1 } if entity == "PRODUCT"
    )));
    assert_eq!(import.solids[0].tolerance, 1e-7);
}

#[test]
fn units_are_scaled_to_metres() {
    let mm = read_step(support::fixture("box_hole_mm"), &ReadOptions::default()).expect("mm");
    let b = &mm.solids[0].brep;
    let (lo, hi) = bounds(b);
    assert!(lo.dist(Point3::new(0.0, 0.0, 0.0)) < 1e-12);
    assert!(hi.dist(Point3::new(0.04, 0.03, 0.02)) < 1e-12);
    assert!(rel(mm.solids[0].tolerance, 1e-7) < 1e-12);
    let inch = read_step(support::fixture("l_prism_inch"), &ReadOptions::default()).expect("in");
    let (_, hi) = bounds(&inch.solids[0].brep);
    assert!(hi.dist(Point3::new(0.2, 0.15, 0.04)) < 1e-12);
}

fn bounds(b: &kmodel::brep::Brep) -> (Point3, Point3) {
    let mut lo = Point3::new(f64::MAX, f64::MAX, f64::MAX);
    let mut hi = -lo;
    for v in &b.vertices {
        lo = lo.min(v.point);
        hi = hi.max(v.point);
    }
    (lo, hi)
}

#[test]
fn assembly_placements_are_applied_per_instance() {
    let import =
        read_step(support::fixture("assembly_moved"), &ReadOptions::default()).expect("read");
    assert_eq!(import.solids.len(), 3);
    assert_eq!(import.solids[0].entity, import.solids[1].entity);
    assert!(
        import
            .notes
            .iter()
            .any(|n| matches!(n, StepNote::Instanced { placements: 2, .. }))
    );
    // First instance: rotated a quarter turn about z, moved by (0.5, 0, 0.1).
    let (lo, hi) = bounds(&import.solids[0].brep);
    assert!(lo.dist(Point3::new(0.3, 0.0, 0.1)) < 1e-12, "{lo:?}");
    assert!(hi.dist(Point3::new(0.5, 0.1, 0.15)) < 1e-12, "{hi:?}");
}

/// `read_step → write_step → read_step` preserves counts, volume, and area.
/// With `KSTEP_REEXPORT_DIR` set, the re-exported files are written there
/// for `scripts/oracle/occt/check_step.py`.
#[test]
fn fixtures_survive_reexport() {
    let dir = std::env::var_os("KSTEP_REEXPORT_DIR");
    for row in support::manifest()
        .into_iter()
        .take(support::PLANE_CYLINDER_FIXTURES)
    {
        let first = read_step(support::fixture(&row.name), &ReadOptions::default()).expect("read");
        let all = concat(
            &first
                .solids
                .iter()
                .map(|s| s.brep.clone())
                .collect::<Vec<_>>(),
        );
        let text = write_step(&all, &WriteOptions::default()).expect("write");
        assert_eq!(
            text,
            write_step(&all, &WriteOptions::default()).expect("again")
        );
        if let Some(dir) = &dir {
            let path = std::path::Path::new(dir).join(format!("{}.step", row.name));
            std::fs::write(path, &text).expect("write file");
        }
        let second = read_step(&text, &ReadOptions::default()).expect("reread");
        let again = concat(
            &second
                .solids
                .iter()
                .map(|s| s.brep.clone())
                .collect::<Vec<_>>(),
        );
        assert_eq!(counts(&again), counts(&all), "{}", row.name);
        assert_eq!(again.solids.len(), all.solids.len());
        let (a, b) = (measure(&all), measure(&again));
        assert!(rel(b.volume, a.volume) < 1e-12, "{}", row.name);
        assert!(rel(b.area, a.area) < 1e-12, "{}", row.name);
        assert!(rel(b.volume, row.volume) < 1e-9, "{}", row.name);
    }
}

fn cylinder_with(edits: &[(&str, &str)]) -> f64 {
    let mut text = support::fixture("cylinder").to_owned();
    for (from, to) in edits {
        assert_eq!(text.matches(from).count(), 1, "{from}");
        text = text.replace(from, to);
    }
    let import = read_step(&text, &ReadOptions::default()).expect("read");
    let b = &import.solids[0].brep;
    check_conventions(b, import.solids[0].tolerance).expect("conventions");
    measure(b).volume
}

#[test]
fn wrapper_entities_are_unwrapped_with_their_orientation() {
    let reference = cylinder_with(&[]);
    // TRIMMED_CURVE agreeing with its basis.
    let trimmed = cylinder_with(&[
        (
            "#79 = SURFACE_CURVE('',#80,",
            "#79 = SURFACE_CURVE('',#9100,",
        ),
        (
            "ENDSEC;\nEND-ISO",
            "#9100 = TRIMMED_CURVE('',#80,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(6.28)),.T.,.PARAMETER.);\nENDSEC;\nEND-ISO",
        ),
    ]);
    assert!(rel(trimmed, reference) < 1e-14);
    // A reversing TRIMMED_CURVE under an EDGE_CURVE with same_sense .F. is
    // the same edge.
    let reversed = cylinder_with(&[
        (
            "#78 = EDGE_CURVE('',#56,#56,#79,.T.);",
            "#78 = EDGE_CURVE('',#56,#56,#79,.F.);",
        ),
        (
            "#79 = SURFACE_CURVE('',#80,",
            "#79 = SURFACE_CURVE('',#9100,",
        ),
        (
            "ENDSEC;\nEND-ISO",
            "#9100 = TRIMMED_CURVE('',#80,(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(6.28)),.F.,.PARAMETER.);\nENDSEC;\nEND-ISO",
        ),
    ]);
    assert!(rel(reversed, reference) < 1e-14);
    // ORIENTED_FACE(.F.) around a face written the other way round.
    let oriented = cylinder_with(&[
        (
            "#16 = CLOSED_SHELL('',(#17,",
            "#16 = CLOSED_SHELL('',(#9100,",
        ),
        (
            "#17 = ADVANCED_FACE('',(#18),#31,.T.);",
            "#17 = ADVANCED_FACE('',(#18),#31,.F.);",
        ),
        (
            "#18 = FACE_BOUND('',#19,.T.);",
            "#18 = FACE_BOUND('',#19,.F.);",
        ),
        (
            "ENDSEC;\nEND-ISO",
            "#9100 = ORIENTED_FACE('',*,#17,.F.);\nENDSEC;\nEND-ISO",
        ),
    ]);
    assert!(rel(oriented, reference) < 1e-14);
    // The whole shell wrapped the same way.
    let shell = cylinder_with(&[
        (
            "#15 = MANIFOLD_SOLID_BREP('',#16);",
            "#15 = MANIFOLD_SOLID_BREP('',#9100);",
        ),
        (
            "#17 = ADVANCED_FACE('',(#18),#31,.T.);",
            "#17 = ADVANCED_FACE('',(#18),#31,.F.);",
        ),
        (
            "#18 = FACE_BOUND('',#19,.T.);",
            "#18 = FACE_BOUND('',#19,.F.);",
        ),
        (
            "#105 = ADVANCED_FACE('',(#106),#43,.T.);",
            "#105 = ADVANCED_FACE('',(#106),#43,.F.);",
        ),
        (
            "#106 = FACE_BOUND('',#107,.T.);",
            "#106 = FACE_BOUND('',#107,.F.);",
        ),
        (
            "#109 = ADVANCED_FACE('',(#110),#93,.F.);",
            "#109 = ADVANCED_FACE('',(#110),#93,.T.);",
        ),
        (
            "#110 = FACE_BOUND('',#111,.T.);",
            "#110 = FACE_BOUND('',#111,.F.);",
        ),
        (
            "ENDSEC;\nEND-ISO",
            "#9100 = ORIENTED_CLOSED_SHELL('',*,#16,.F.);\nENDSEC;\nEND-ISO",
        ),
    ]);
    assert!(rel(shell, reference) < 1e-14);
}

#[test]
fn solids_outside_product_structure_are_read() {
    let v = cylinder_with(&[(
        "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#11,#15),#113);",
        "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#11),#113);",
    )]);
    assert!(rel(v, cylinder_with(&[])) < 1e-14);
}
