//! Damaged files with loose faces and product structure: typed errors that
//! name a place in the file, never a panic, through both readers.

use super::robustness::{Lcg, structured};
use super::{assembly, sewing};
use crate::{ReadOptions, StepReadError, read_step, read_step_document};

/// The line an error names, where it names one.
fn line(e: &StepReadError) -> Option<usize> {
    use StepReadError as E;
    Some(match e {
        E::Syntax { line, .. }
        | E::UnexpectedEnd { line }
        | E::NestingTooDeep { line, .. }
        | E::NumberOutOfRange { line }
        | E::DuplicateInstance { line, .. } => *line,
        E::MissingInstance {
            referenced_by: at, ..
        }
        | E::CyclicReference { at }
        | E::WrongParameterCount { at, .. }
        | E::WrongParameterType { at, .. }
        | E::UnexpectedEntity { at, .. }
        | E::Unsupported { at, .. }
        | E::InvalidGeometry { at, .. }
        | E::VertexOffCurve { edge: at, .. }
        | E::CurveOffSurface { edge: at, .. }
        | E::EdgeCurve { edge: at, .. }
        | E::Spline { at, .. }
        | E::SplineEdge { edge: at, .. }
        | E::InconsistentEdge { edge: at, .. }
        | E::InconsistentOrientation { face: at, .. }
        | E::NotOriented { solid: at, .. }
        | E::DisconnectedShell { solid: at, .. }
        | E::Units { at, .. }
        | E::Placement { at, .. }
        | E::Normalize { solid: at, .. }
        | E::Sewing { model: at, .. } => at.line,
        E::NotText { .. } | E::NoSolids | E::LimitExceeded { .. } => return None,
    })
}

fn texts() -> Vec<&'static str> {
    let mut out: Vec<&str> = assembly::FILES[..2].iter().map(|f| f.1).collect();
    out.extend(
        [
            "rims_shell",
            "elbow_faces",
            "three_solids_faces",
            "cross_hole_loose_solid",
        ]
        .map(sewing::file),
    );
    out
}

/// Both readers' outcomes; a stated line is a line of the file.
fn outcome(text: &str) -> [Option<StepReadError>; 2] {
    let options = ReadOptions::default();
    let flat = read_step(text, &options).err();
    let tree = read_step_document(text, &options).err();
    let lines = text.lines().count() + 1;
    for e in flat.iter().chain(&tree) {
        assert!(!e.to_string().is_empty());
        if let Some(line) = line(e) {
            assert!((1..=lines).contains(&line), "{e:?}");
        }
    }
    [flat, tree]
}

#[test]
fn a_file_cut_anywhere_is_a_typed_error() {
    for text in texts() {
        let whole = text.rfind("END-ISO").expect("end");
        for k in 0..60 {
            let cut = text.floor_char_boundary(whole * k / 60);
            for e in outcome(&text[..cut]) {
                assert!(
                    matches!(
                        e,
                        Some(StepReadError::UnexpectedEnd { .. } | StepReadError::Syntax { .. })
                    ),
                    "{cut}: {e:?}"
                );
            }
        }
    }
}

/// Every other file from `first`, each damaged many times.
fn damaged(first: usize) {
    let texts = texts();
    let mut refused = 0;
    for (k, text) in texts.iter().enumerate().skip(first).step_by(2) {
        let mut rng = Lcg(0x00dd_ba11 + k as u64);
        // Every read of the last file recovers four splines.
        for _ in 0..if k == 5 { 15 } else { 40 } {
            let [flat, tree] = outcome(&structured(text, &mut rng));
            refused += usize::from(flat.is_some());
            // What the flat reader refuses, the tree does too.
            assert!(flat.is_none() || tree.is_some(), "{flat:?}");
        }
    }
    assert!(refused > 0);
}

#[test]
fn damaged_structure_and_shells_never_panic_a() {
    damaged(0);
}

#[test]
fn damaged_structure_and_shells_never_panic_b() {
    damaged(1);
}

/// Loose faces are not shared edges: listing one very often must cost no
/// more than its copies, within the reader's budget.
#[test]
fn one_loose_face_listed_very_often_is_refused() {
    let text = sewing::file("bracket_faces_mm");
    let at = text.find("OPEN_SHELL('',(#").expect("shell") + "OPEN_SHELL('',(".len();
    let end = at + text[at..].find(')').expect("end");
    let face = &text[at..end];
    let often = |n: usize| {
        let refs = vec![face; n].join(",");
        format!("{}{refs}{}", &text[..at], &text[end..])
    };
    let [flat, _] = outcome(&often(5_000));
    assert!(
        matches!(&flat, Some(StepReadError::Sewing { error, .. })
            if matches!(&**error, kmodel::sew::SewError::Overused { uses, .. } if uses.len() > 4_000)),
        "{:.300}",
        format!("{flat:?}")
    );
    let few = ReadOptions {
        max_topology_reads: 10_000,
        ..ReadOptions::default()
    };
    assert!(matches!(
        read_step(&often(5_000), &few),
        Err(StepReadError::LimitExceeded { limit: 10_000, .. })
    ));
}
