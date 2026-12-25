//! Bodies on spline surfaces through STEP files, against the measures
//! OpenCascade has of the solids it wrote
//! (`crates/kstep/tests/fixtures/spline`).

use super::*;
use crate::{Kernel, MeasureBodyRequest, PartId, Session};

const DIRECTORY: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../kstep/tests/fixtures/spline"
);

fn measure(session: &Session, part: &PartId, body: &BodyId) -> (f64, f64) {
    let part = session.part(part.clone()).unwrap();
    let request = MeasureBodyRequest::new(body.clone());
    let outcome = part.measure_body(request).unwrap().into_result().unwrap();
    let measure = outcome.measure().expect("measured");
    (measure.volume(), measure.surface_area())
}

fn import(session: &mut Session, part: &PartId, bytes: &[u8]) -> StepImportOutcome {
    let mut edit = session.edit_part(part.clone()).unwrap();
    let outcome = edit.import_step(ImportStepRequest::new(bytes)).unwrap();
    outcome.into_result().unwrap()
}

/// Outcome of every file: `None` when it comes in, goes out and comes in
/// again, else the class of the refusal.
fn through(name: &str, volume: f64, area: f64) -> Option<String> {
    let bytes = std::fs::read(format!("{DIRECTORY}/{name}.step")).unwrap();
    let mut session = Kernel::new().create_session();
    let part = session.create_part();
    let outcome = import(&mut session, &part, &bytes);
    let imported = match outcome {
        StepImportOutcome::Imported(imported) => imported,
        StepImportOutcome::Refused(refusal) => return Some(format!("{refusal:?}")),
    };
    let [body] = imported.bodies() else {
        panic!("{name}: {} bodies", imported.bodies().len());
    };
    let found = measure(&session, &part, body);
    let off = (found.0 / volume - 1.0)
        .abs()
        .max((found.1 / area - 1.0).abs());
    // Files whose own edges are approximate differ by what those leave open
    // (see the kstep tests).
    assert!(off <= 3e-8, "{name}: {found:?} vs {volume} {area}");
    let view = session.part(part.clone()).unwrap();
    let request = ExportStepRequest::new(vec![body.clone()]);
    let written = view.export_step(request).unwrap().into_result().unwrap();
    let text = match written {
        StepExportOutcome::Written(written) => written.into_text(),
        StepExportOutcome::Refused(refusal) => panic!("{name}: {refusal:?}"),
    };
    let again = session.create_part();
    let outcome = import(&mut session, &again, text.as_bytes());
    let back = outcome
        .imported()
        .unwrap_or_else(|| panic!("{name}: {:?}", outcome.refusal()));
    let back = measure(&session, &again, &back.bodies()[0]);
    assert!(
        (back.0 / found.0 - 1.0).abs() <= 1e-10 && (back.1 / found.1 - 1.0).abs() <= 1e-10,
        "{name}: {back:?} vs {found:?}"
    );
    None
}

#[test]
fn opencascade_spline_solids_come_in_and_go_out() {
    let manifest = std::fs::read_to_string(format!("{DIRECTORY}/manifest.tsv")).unwrap();
    let mut lines = manifest.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let column = |name: &str| header.iter().position(|c| *c == name).unwrap();
    let (volume, area) = (column("volume_m3"), column("area_m2"));
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
    let refused: Vec<(String, String)> = std::thread::scope(|scope| {
        let runs: Vec<_> = rows
            .iter()
            .map(|row| {
                let number = |k: usize| row[k].parse::<f64>().unwrap();
                let (volume, area) = (number(volume), number(area));
                let run = move || through(row[0], volume, area);
                (row[0], scope.spawn(run))
            })
            .collect();
        runs.into_iter()
            .filter_map(|(name, run)| Some((name.to_owned(), run.join().unwrap()?)))
            .collect()
    });
    let names: Vec<&str> = refused.iter().map(|(name, _)| name.as_str()).collect();
    assert_eq!(
        names,
        ["loft_high_degree", "fillet_spline", "windows_staggered"]
    );
    assert!(
        refused
            .iter()
            .all(|(_, refusal)| refusal.starts_with("OutsideDomain")),
        "{refused:?}"
    );
}
