//! Files whose faces share no edges (`fixtures/sew`, written by
//! `scripts/oracle/occt/step_sew_fixtures.py`): bare shells, open shells
//! that close together, separately copied faces, solids whose faces have
//! edges of their own. The solids agree with those OpenCascade sews; files
//! that do not close are refused with the gap.

use kcore::tolerance::Tolerances;
use kmodel::brep::{Brep, BrepCurve};
use kmodel::check::check_brep;
use kmodel::measure::mass_properties;
use kmodel::sew::{GapReport, SewError};

use super::support::{concat, rel};
use crate::{
    At, ReadOptions, StepNote, StepReadError, WriteOptions, read_step, read_step_document,
    write_step,
};

const MANIFEST: &str = include_str!("../../tests/fixtures/sew/manifest.tsv");

macro_rules! files {
    ($($name:literal),* $(,)?) => {
        [$(($name, include_str!(concat!("../../tests/fixtures/sew/", $name, ".step")))),*]
    };
}

const FILES: [(&str, &str); 13] = files![
    "rims_shell",
    "cavity_shells",
    "cavity_components",
    "bracket_faces",
    "bracket_faces_mm",
    "elbow_faces",
    "rounded_halves",
    "fillet_loose_solid",
    "three_solids_faces",
    "cross_hole_faces",
    "cross_hole_loose_solid",
    "box_missing_face",
    "box_lifted_face",
];

/// Solids, their cavities and faces: those of the solid taken apart.
const SHAPES: [(&str, usize, usize, usize); 11] = [
    ("rims_shell", 1, 0, 5),
    ("cavity_shells", 1, 1, 7),
    ("cavity_components", 1, 1, 7),
    ("bracket_faces", 1, 0, 10),
    ("bracket_faces_mm", 1, 0, 10),
    ("elbow_faces", 1, 0, 8),
    ("rounded_halves", 1, 0, 26),
    ("fillet_loose_solid", 1, 0, 10),
    ("three_solids_faces", 3, 1, 6),
    ("cross_hole_faces", 1, 0, 4),
    ("cross_hole_loose_solid", 1, 0, 4),
];

pub(super) fn file(name: &str) -> &'static str {
    FILES.iter().find(|f| f.0 == name).expect("fixture").1
}

fn read(text: &str) -> Result<crate::StepImport, StepReadError> {
    read_step(text, &ReadOptions::default())
}

/// Volume, area and centroid OpenCascade measures.
fn reference(name: &str) -> (f64, f64, [f64; 3]) {
    let row = MANIFEST
        .lines()
        .find(|l| l.starts_with(&format!("{name}\t")));
    let cells: Vec<&str> = row.expect("row").split('\t').collect();
    let c: Vec<f64> = cells[6].split(',').map(|x| x.parse().expect("c")).collect();
    let number = |i: usize| cells[i].parse().expect("number");
    (number(4), number(5), [c[0], c[1], c[2]])
}

#[test]
fn loose_faces_become_the_solids_opencascade_sews() {
    for (name, solids, cavities, faces) in SHAPES {
        let import = read(file(name)).unwrap_or_else(|e| panic!("{name}: {e}"));
        let parts: Vec<Brep> = import.solids.iter().map(|s| s.brep.clone()).collect();
        for s in &import.solids {
            let tolerance = Tolerances::with_linear(s.tolerance).expect("tolerance");
            check_brep(&s.brep, tolerance).unwrap_or_else(|e| panic!("{name}: {e}"));
        }
        let all = concat(&parts);
        let holes: usize = all.solids.iter().map(|s| s.cavities.len()).sum();
        assert_eq!(
            (parts.len(), holes, all.faces.len()),
            (solids, cavities, faces),
            "{name}"
        );
        let (volume, area, centroid) = reference(name);
        let m = mass_properties(&all).expect("measure");
        assert!(
            rel(m.volume, volume) <= 1e-9,
            "{name}: {} {volume}",
            m.volume
        );
        assert!(rel(m.area, area) <= 1e-9, "{name}: {} {area}", m.area);
        let c = m.centroid.to_array();
        for i in 0..3 {
            assert!((c[i] - centroid[i]).abs() <= 1e-9 * volume.cbrt(), "{name}");
        }
        let mut count = 0;
        for n in &import.notes {
            if let StepNote::Sewn {
                solids, deviation, ..
            } = n
            {
                count += solids;
                assert!(*deviation <= import.solids[0].tolerance, "{name}");
            }
        }
        assert_eq!(count, solids, "{name}");
        // The tree holds the same solids.
        let tree = read_step_document(file(name), &ReadOptions::default()).expect("tree");
        let held: Vec<&Brep> = (tree.document.products.iter())
            .flat_map(|p| &p.solids)
            .map(|s| &s.brep)
            .collect();
        assert_eq!(held, parts.iter().collect::<Vec<_>>(), "{name}");
        // Written as solids, they are read without sewing.
        let text = write_step(&all, &WriteOptions::default()).expect("write");
        let again = read(&text).expect("read");
        assert!(
            !again
                .notes
                .iter()
                .any(|n| matches!(n, StepNote::Sewn { .. }))
        );
        let back: Vec<Brep> = again.solids.into_iter().map(|s| s.brep).collect();
        let back = mass_properties(&concat(&back)).expect("measure");
        assert!(rel(back.volume, m.volume) <= 1e-10, "{name}");
    }
}

/// Section edges given twice as splines share one exact curve.
#[test]
fn sewn_section_edges_are_exact() {
    for name in ["cross_hole_faces", "cross_hole_loose_solid"] {
        let import = read(file(name)).expect("read");
        let b = &import.solids[0].brep;
        let exact = b
            .edges
            .iter()
            .filter(|e| matches!(b.curves[e.curve.0], BrepCurve::Intersection(_)));
        assert_eq!(exact.count(), 2, "{name}");
    }
}

fn gaps(e: &StepReadError) -> (&GapReport, &[At]) {
    match e {
        StepReadError::Sewing { error, faces, .. } => match &**error {
            SewError::Free(report) => (report, faces),
            other => panic!("{other}"),
        },
        other => panic!("{other}"),
    }
}

#[test]
fn faces_that_do_not_close_are_refused_with_the_gap() {
    let e = read(file("box_missing_face")).expect_err("open");
    let (report, faces) = gaps(&e);
    assert_eq!(
        (report.edges.len(), report.boundaries, faces.len()),
        (4, 1, 5)
    );
    // OpenCascade's first face of the box is the one at x = 0.
    for edge in &report.edges {
        assert!(edge.points.iter().all(|p| p.x.abs() < 1e-15));
        let at = faces[edge.at.face];
        let line = file("box_missing_face").lines().nth(at.line - 1);
        let head = format!("#{} = ADVANCED_FACE(", at.id);
        assert!(line.is_some_and(|l| l.starts_with(&head)), "{at}");
    }
    let e = read(file("box_lifted_face")).expect_err("gap");
    let (report, _) = gaps(&e);
    assert_eq!(report.edges.len(), 8);
    assert!((report.largest_gap().expect("gap") - 1e-5).abs() < 1e-12);
    // The gap closes at a tolerance that allows it, and the height with it.
    let wide = ReadOptions {
        min_tolerance: 2e-5,
        ..ReadOptions::default()
    };
    let import = read_step(file("box_lifted_face"), &wide).expect("closes");
    let volume = mass_properties(&import.solids[0].brep)
        .expect("measure")
        .volume;
    assert!(rel(volume, 0.05 * 0.04 * 0.03001) < 1e-12, "{volume}");
}

/// Loose faces beside a solid do not take the solid away.
#[test]
fn open_faces_beside_a_solid_are_noted() {
    let solid = super::support::fixture("box");
    let open = file("box_missing_face");
    let data = |t: &str| {
        let from = t.find("DATA;\n").expect("data") + 6;
        t[from..t.rfind("ENDSEC;").expect("end")].to_owned()
    };
    // Renumber the second file out of the way of the first.
    let mut moved = String::new();
    for (k, piece) in data(open).split('#').enumerate() {
        if k > 0 {
            moved.push_str("#9");
            let digits = piece.find(|c: char| !c.is_ascii_digit()).expect("digit");
            moved.push_str(&"0".repeat(5 - digits));
        }
        moved.push_str(piece);
    }
    let both = solid.replacen("ENDSEC;\nEND-ISO", &format!("{moved}ENDSEC;\nEND-ISO"), 1);
    let import = read(&both).expect("read");
    let alone = read(solid).expect("read");
    assert_eq!(import.solids.len(), 1);
    assert_eq!(import.solids[0].brep, alone.solids[0].brep);
    let note = import.notes.iter().find_map(|n| match n {
        StepNote::NotSewn { error, .. } => Some(error),
        _ => None,
    });
    assert_eq!(gaps(note.expect("note")).0.edges.len(), 4);
}
