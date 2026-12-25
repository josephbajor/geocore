//! STEP documents through the session, against OpenCascade's document reader
//! (`scripts/oracle/occt/step_assembly.py`).
//!
//! The four assemblies OpenCascade wrote
//! (`crates/kstep/tests/fixtures/assembly`) come in as the tree it reads:
//! `manifest.tsv`. The documents the facade writes from them, and one made
//! here with a body on a spline surface, are read by OpenCascade as the tree
//! they were written from: `facade.tsv`, with the hash of the bytes it read.
//! Regenerate (dev time only):
//!
//! ```text
//! KERNEL_STEP_DIR=/scratch/dir cargo test -p kernel --lib step::tests_document::write_documents -- --ignored
//! occt-python scripts/oracle/occt/step_assembly.py read /scratch/dir \
//!     crates/kstep/tests/fixtures/assembly/facade.tsv
//! ```

use std::collections::BTreeMap;

use kgeom::vec::Vec2;

use super::*;
use crate::{
    BlockRequest, ExtrudeRegionRequest, Frame, Kernel, MeasureBodyRequest, PartId, PlanarRegion,
    Point2, Point3, RegionSegment, Session, Vec3,
};

const DIRECTORY: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../kstep/tests/fixtures/assembly"
);
const FILES: [&str; 4] = [
    "cart",
    "copies",
    "cart_turned_relations",
    "cart_swapped_items",
];

/// One occurrence of a body: product names from the root, occurrence names,
/// volume, area, centroid, colour, and how many faces have which colour.
#[derive(Debug, Clone)]
struct Row {
    names: [String; 4],
    measures: [f64; 5],
}

fn hash(text: &str) -> String {
    let step = |h: u64, b: u8| (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3);
    format!("{:016x}", text.bytes().fold(0xcbf2_9ce4_8422_2325, step))
}

/// OpenCascade's rows of a file, with the hash of the file it read.
fn reference(table: &str, file: &str) -> (String, Vec<Row>) {
    let table = std::fs::read_to_string(format!("{DIRECTORY}/{table}")).unwrap();
    let mut hash = String::new();
    let mut rows = Vec::new();
    for line in table.lines().skip(1) {
        let c: Vec<&str> = line.split('\t').collect();
        if c[0] != file {
            continue;
        }
        assert_eq!(c[4], "1", "OpenCascade rejects {line}");
        hash = c[1].to_owned();
        let centroid: Vec<f64> = c[7].split(',').map(|x| x.parse().unwrap()).collect();
        rows.push(Row {
            names: [c[2], c[3], c[9], c[10]].map(str::to_owned),
            measures: [
                c[5].parse().unwrap(),
                c[6].parse().unwrap(),
                centroid[0],
                centroid[1],
                centroid[2],
            ],
        });
    }
    assert!(!rows.is_empty(), "{file}");
    (hash, rows)
}

fn measure(session: &Session, body: &BodyId) -> (f64, f64, Point3) {
    let part = session.part(body.part().clone()).unwrap();
    let request = MeasureBodyRequest::new(body.clone());
    let outcome = part.measure_body(request).unwrap().into_result().unwrap();
    let measure = outcome.measure().expect("measured");
    (
        measure.volume(),
        measure.surface_area(),
        measure.centroid().unwrap(),
    )
}

/// The same table of an assembly in the session.
fn rows(session: &Session, assembly: &StepAssembly) -> Vec<Row> {
    let text = |c: &StepColour| {
        let [r, g, b] = c.rgb();
        format!("{r:.4},{g:.4},{b:.4}")
    };
    let mut out = Vec::new();
    for instance in assembly.instances(1000).unwrap() {
        let mut at = instance.root;
        let mut products = vec![assembly.products[at].name.as_str()];
        let mut occurrences = Vec::new();
        for k in &instance.path {
            let component = &assembly.products[at].components[*k];
            at = component.product;
            products.push(&assembly.products[at].name);
            occurrences.push(component.name.as_str());
        }
        for body in &assembly.products[at].bodies {
            let (volume, area, centroid) = measure(session, &body.body);
            let centroid = instance
                .placement
                .point_at(centroid.x, centroid.y, centroid.z);
            let mut faces: BTreeMap<String, usize> = BTreeMap::new();
            for (_, colour) in &body.face_colours {
                *faces.entry(text(colour)).or_default() += 1;
            }
            let faces: Vec<String> = faces.iter().map(|(c, n)| format!("{c}*{n}")).collect();
            out.push(Row {
                names: [
                    products.join("/"),
                    occurrences.join("/"),
                    body.colour.as_ref().map_or("-".into(), text),
                    if faces.is_empty() {
                        "-".into()
                    } else {
                        faces.join(";")
                    },
                ],
                measures: [volume, area, centroid.x, centroid.y, centroid.z],
            });
        }
    }
    out
}

fn compare(name: &str, ours: &[Row], theirs: &[Row]) {
    let sorted = |rows: &[Row]| {
        let mut rows = rows.to_vec();
        rows.sort_by(|a, b| a.names.cmp(&b.names));
        rows
    };
    assert_eq!(ours.len(), theirs.len(), "{name}: instances");
    for (a, b) in sorted(ours).iter().zip(&sorted(theirs)) {
        assert_eq!(a.names, b.names, "{name}");
        let (x, y) = (a.measures, b.measures);
        for k in 0..2 {
            assert!((x[k] - y[k]).abs() <= 1e-9 * y[k], "{name}: {x:?} {y:?}");
        }
        for k in 2..5 {
            assert!((x[k] - y[k]).abs() <= 1e-10, "{name}: {x:?} {y:?}");
        }
    }
}

fn import(session: &mut Session, text: &str) -> StepDocumentImportOutcome {
    let request = ImportStepDocumentRequest::new(text.as_bytes());
    let outcome = session.import_step_document(request).unwrap();
    outcome.into_result().unwrap()
}

fn imported(session: &mut Session, name: &str, text: &str) -> StepAssembly {
    match import(session, text) {
        StepDocumentImportOutcome::Imported(result) => result.into_assembly(),
        StepDocumentImportOutcome::Refused(refusal) => panic!("{name}: {refusal:?}"),
    }
}

fn export(session: &Session, assembly: &StepAssembly, unit: StepLengthUnit) -> StepExportOutcome {
    let request = ExportStepDocumentRequest::new(assembly.clone()).with_unit(unit);
    let outcome = session.export_step_document(request).unwrap();
    outcome.into_result().unwrap()
}

fn written(session: &Session, assembly: &StepAssembly, unit: StepLengthUnit) -> String {
    match export(session, assembly, unit) {
        StepExportOutcome::Written(result) => result.into_text(),
        StepExportOutcome::Refused(refusal) => panic!("{refusal:?}"),
    }
}

fn fixture(name: &str) -> String {
    std::fs::read_to_string(format!("{DIRECTORY}/{name}.step")).unwrap()
}

/// A cam, extruded from an ellipse, placed twice beside a coloured block.
fn made() -> (Session, StepAssembly) {
    let mut session = Kernel::new().create_session();
    let part = session.create_part();
    let mut edit = session.edit_part(part.clone()).unwrap();
    let region = PlanarRegion::new(vec![RegionSegment::Ellipse {
        center: Point2::new(0.01, 0.0),
        axis: Vec2::new(0.024, 0.018),
        other: 0.02,
    }]);
    let request = ExtrudeRegionRequest::new(Frame::world(), region, 0.012);
    let outcome = edit.extrude_region(request).unwrap().into_result().unwrap();
    let cam = outcome.body().unwrap_or_else(|| panic!("{outcome:?}"));
    let other = session.create_part();
    let mut edit = session.edit_part(other.clone()).unwrap();
    let request = BlockRequest::new(Frame::world(), [0.1, 0.06, 0.01]);
    let made = edit.create_block(request).unwrap().into_result().unwrap();
    let plate = made.body();
    let faces = |body: &BodyId| -> Vec<FaceId> {
        let part = session.part(body.part().clone()).unwrap();
        let view = part.body(body.clone()).unwrap();
        view.faces().unwrap().collect()
    };
    let red = StepColour::new(1.0, 0.0, 0.0);
    let grey = StepColour::new(0.25, 0.25, 0.25);
    let cam = StepBody {
        name: "cam".into(),
        colour: Some(grey),
        face_colours: vec![(faces(&cam)[1].clone(), red)],
        ..StepBody::new(cam)
    };
    let plate = StepBody {
        face_colours: faces(&plate).drain(2..4).map(|f| (f, red)).collect(),
        ..StepBody::new(plate)
    };
    let tilted = Frame::new(
        Point3::new(0.4, -0.1, 0.3),
        Vec3::new(0.36, 0.48, 0.8),
        Vec3::new(0.8, -0.6, 0.0),
    )
    .unwrap();
    let place = |name: &str, product, placement| StepComponent {
        name: name.into(),
        product,
        placement,
    };
    let assembly = StepAssembly {
        products: vec![
            StepProduct {
                name: "drive".into(),
                bodies: Vec::new(),
                components: vec![
                    place("plate", 2, Frame::world()),
                    place("left", 1, Frame::world()),
                    place("right", 1, tilted),
                ],
            },
            StepProduct {
                name: "cam".into(),
                bodies: vec![cam],
                components: Vec::new(),
            },
            StepProduct {
                name: "plate".into(),
                bodies: vec![plate],
                components: Vec::new(),
            },
        ],
    };
    (session, assembly)
}

/// Files written through the facade: every fixture again, and [`made`].
fn documents() -> Vec<(String, Session, StepAssembly, String)> {
    let mut out = Vec::new();
    for name in FILES {
        let mut session = Kernel::new().create_session();
        let assembly = imported(&mut session, name, &fixture(name));
        let text = written(&session, &assembly, StepLengthUnit::Millimetre);
        out.push((name.to_owned(), session, assembly, text));
    }
    let (session, assembly) = made();
    let text = written(&session, &assembly, StepLengthUnit::Metre);
    out.push(("made".to_owned(), session, assembly, text));
    out
}

#[test]
fn opencascade_assemblies_become_parts_and_the_tree_it_reads() {
    for name in FILES {
        let mut session = Kernel::new().create_session();
        let outcome = import(&mut session, &fixture(name));
        let result = outcome
            .imported()
            .unwrap_or_else(|| panic!("{name}: {:?}", outcome.refusal()));
        let assembly = result.assembly();
        let (_, theirs) = reference("manifest.tsv", name);
        compare(name, &rows(&session, assembly), &theirs);
        assert_eq!(result.notes(), [], "{name}");
        // Shared products are held once, each in a part of its own.
        let parts: Vec<PartId> = (assembly.products.iter())
            .filter_map(StepProduct::part)
            .collect();
        let expected = if name == "copies" { 1 } else { 3 };
        assert_eq!(parts.len(), expected, "{name}");
        assert_eq!(session.parts().collect::<Vec<_>>(), parts, "{name}");
        assert_eq!(result.journals().len(), expected, "{name}");
        assert_eq!(result.reports().len(), expected, "{name}");
        assert_eq!(assembly.roots().len(), 1, "{name}");
    }
}

#[test]
fn written_assemblies_read_back_here_and_by_opencascade() {
    for (name, session, assembly, text) in documents() {
        let ours = rows(&session, &assembly);
        let mut other = Kernel::new().create_session();
        let again = imported(&mut other, &name, &text);
        assert_eq!(again.products.len(), assembly.products.len(), "{name}");
        compare(&name, &rows(&other, &again), &ours);
        let (read, theirs) = reference("facade.tsv", &name);
        assert_eq!(read, hash(&text), "{name}: stale reference");
        compare(&name, &ours, &theirs);
    }
}

#[test]
#[ignore = "writes the documents for the OpenCascade reference"]
fn write_documents() {
    let directory = std::env::var("KERNEL_STEP_DIR").expect("KERNEL_STEP_DIR");
    for (name, _, _, text) in documents() {
        std::fs::write(format!("{directory}/{name}.step"), text).expect("write file");
    }
}

/// A document that cannot come in whole leaves no part behind, whichever
/// product is at fault.
#[test]
fn refused_documents_leave_the_session_as_it_was() {
    let mut session = Kernel::new().create_session();
    let own = [session.create_part()];
    let text = fixture("cart");
    let outside = text.replace("CYLINDRICAL_SURFACE(", "DEGENERATE_TOROIDAL_SURFACE(");
    type Expectation = fn(&StepImportRefusal) -> bool;
    let cases: [(&[u8], Expectation); 3] = [
        (b"\xff\xfe", |r| {
            matches!(r, StepImportRefusal::MalformedFile { .. })
        }),
        (&text.as_bytes()[..text.len() / 2], |r| {
            matches!(r, StepImportRefusal::MalformedFile { .. })
        }),
        (outside.as_bytes(), |r| {
            matches!(r, StepImportRefusal::OutsideDomain { .. })
        }),
    ];
    for (bytes, expected) in cases {
        let request = ImportStepDocumentRequest::new(bytes);
        let outcome = session.import_step_document(request).unwrap();
        let outcome = outcome.into_result().unwrap();
        let refusal = outcome.refusal().expect("refused");
        assert!(expected(refusal), "{refusal:?}");
        assert_eq!(session.parts().collect::<Vec<_>>(), own);
    }
    // The deck and the rod commit; the wheel is within its file's tolerance
    // but not within the session's.
    let loose = text
        .replace("LENGTH_MEASURE(1.E-04),#546", "LENGTH_MEASURE(1.E-02),#546")
        .replace("#484,50.)", "#484,50.0005)");
    let outcome = import(&mut session, &loose);
    assert_eq!(
        outcome.refusal(),
        Some(&StepImportRefusal::LoweringRejected { solid: 2 })
    );
    assert_eq!(session.parts().collect::<Vec<_>>(), own);
}

#[test]
fn unusable_assemblies_are_refused_by_type() {
    let (mut session, assembly) = made();
    let part = assembly.products[1].part().unwrap();
    let mut edit = session.edit_part(part.clone()).unwrap();
    let request = BlockRequest::new(Frame::world(), [1.0, 1.0, 1.0]);
    let made = edit.create_block(request).unwrap().into_result().unwrap();
    let spare = session.part(part).unwrap();
    let spare = spare.body(made.body()).unwrap().faces().unwrap().next();
    let refusal = |assembly: &StepAssembly| {
        let outcome = export(&session, assembly, StepLengthUnit::Metre);
        outcome.refusal().expect("refused").clone()
    };
    let fault = |assembly: &StepAssembly| match refusal(assembly) {
        StepExportRefusal::InvalidAssembly { fault } => fault,
        other => panic!("{other:?}"),
    };
    let mut missing = assembly.clone();
    missing.products[0].components[1].product = 9;
    let expected = StepAssemblyFault::MissingProduct {
        product: 0,
        component: 1,
    };
    assert_eq!(fault(&missing), expected);
    assert_eq!(missing.instances(10), Err(expected));

    let mut cycle = assembly.clone();
    let back = StepComponent {
        product: 0,
        ..cycle.products[0].components[0].clone()
    };
    cycle.products[2].components.push(back);
    assert!(matches!(fault(&cycle), StepAssemblyFault::Cycle { .. }));

    let expected = Err(StepAssemblyFault::TooManyInstances { limit: 3 });
    assert_eq!(assembly.instances(3), expected);
    assert_eq!(assembly.instances(4).unwrap().len(), 4);

    // A face of another body, in the same part and in another.
    let mut foreign = assembly.clone();
    let stolen = (spare.unwrap(), StepColour::new(0.0, 0.0, 1.0));
    let colours = &mut foreign.products[1].bodies[0].face_colours;
    colours.push(stolen.clone());
    let expected = StepExportRefusal::ForeignFace {
        body: foreign.products[1].bodies[0].body.clone(),
        face: stolen.0,
    };
    assert_eq!(refusal(&foreign), expected);
    foreign.products[1].bodies[0].face_colours[1] =
        assembly.products[2].bodies[0].face_colours[0].clone();
    let request = ExportStepDocumentRequest::new(foreign);
    let outcome = session.export_step_document(request).unwrap();
    let outcome = outcome.into_result().unwrap();
    assert!(matches!(
        outcome.refusal(),
        Some(StepExportRefusal::ForeignFace { .. })
    ));

    let mut loud = assembly.clone();
    loud.products[1].bodies[0].colour = Some(StepColour::new(2.0, 0.0, 0.0));
    assert!(matches!(
        refusal(&loud),
        StepExportRefusal::WriterRejected { .. }
    ));

    let empty = StepAssembly::default();
    assert_eq!(refusal(&empty), StepExportRefusal::NoBodies);

    // Bodies of another session are not looked at.
    let other = Kernel::new().create_session();
    let request = ExportStepDocumentRequest::new(assembly);
    assert!(other.export_step_document(request).is_err());
}
