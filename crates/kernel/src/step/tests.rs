//! Bodies of one part through STEP files.

use super::*;
use crate::{
    BlockRequest, BooleanBodiesRequest, BooleanOperation, BooleanOutcome, BooleanResult,
    BooleanStrategy, CylinderRequest, Frame, Kernel, MeasureBodyRequest, PartId, Point3, Session,
    Vec3,
};

fn measures(session: &Session, part: &PartId, bodies: &[BodyId]) -> Vec<(f64, f64, Point3)> {
    let part = session.part(part.clone()).unwrap();
    bodies
        .iter()
        .map(|body| {
            let outcome = part
                .measure_body(MeasureBodyRequest::new(body.clone()))
                .unwrap()
                .into_result()
                .unwrap();
            let measure = outcome.measure().expect("measured");
            (
                measure.volume(),
                measure.surface_area(),
                measure.centroid().unwrap(),
            )
        })
        .collect()
}

fn import(session: &mut Session, part: &PartId, bytes: &[u8]) -> StepImportOutcome {
    session
        .edit_part(part.clone())
        .unwrap()
        .import_step(ImportStepRequest::new(bytes))
        .unwrap()
        .into_result()
        .unwrap()
}

fn close(actual: f64, expected: f64) -> bool {
    (actual - expected).abs() <= 1e-9 * expected.abs()
}

/// A block, a cylinder, and a tube in one part.
fn sample_part(session: &mut Session) -> (PartId, Vec<BodyId>) {
    let part = session.create_part();
    let frame = |x: f64| {
        Frame::new(
            Point3::new(x, 0.02, -0.01),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let mut edit = session.edit_part(part.clone()).unwrap();
    let block = edit
        .create_block(BlockRequest::new(frame(0.0), [0.04, 0.03, 0.02]))
        .unwrap()
        .into_result()
        .unwrap()
        .body();
    let cylinder = edit
        .create_cylinder(CylinderRequest::new(frame(0.1), 0.015, 0.05))
        .unwrap()
        .into_result()
        .unwrap()
        .body();
    let shaft = edit
        .create_cylinder(CylinderRequest::new(frame(0.2), 0.02, 0.04))
        .unwrap()
        .into_result()
        .unwrap()
        .body();
    let bore = edit
        .create_cylinder(CylinderRequest::new(frame(0.2), 0.01, 0.04))
        .unwrap()
        .into_result()
        .unwrap()
        .body();
    let outcome = edit
        .boolean_bodies(
            BooleanBodiesRequest::new(BooleanOperation::Subtract, shaft, bore)
                .with_strategy(BooleanStrategy::General),
        )
        .unwrap()
        .into_result()
        .unwrap();
    let BooleanOutcome::Success(BooleanResult::Created(created)) = outcome else {
        panic!("tube was not created: {outcome:?}");
    };
    let tube = created.bodies()[0].clone();
    (part, vec![block, cylinder, tube])
}

#[test]
fn exported_bodies_reimport_with_the_same_measures_in_both_units() {
    let mut session = Kernel::new().create_session();
    let (source, bodies) = sample_part(&mut session);
    let expected = measures(&session, &source, &bodies);
    let mut texts = Vec::new();
    for unit in [StepLengthUnit::Metre, StepLengthUnit::Millimetre] {
        let outcome = session
            .part(source.clone())
            .unwrap()
            .export_step(
                ExportStepRequest::new(bodies.clone())
                    .with_unit(unit)
                    .with_product_name("sample"),
            )
            .unwrap()
            .into_result()
            .unwrap();
        let text = outcome.written().expect("written").text().to_owned();
        assert!(text.starts_with("ISO-10303-21;"));
        assert!(text.contains("'sample'"));

        let target = session.create_part();
        let outcome = import(&mut session, &target, text.as_bytes());
        let imported = outcome.imported().unwrap_or_else(|| {
            panic!("import refused: {:?}", outcome.refusal());
        });
        assert_eq!(imported.bodies().len(), bodies.len());
        assert_eq!(imported.reports().len(), bodies.len());
        assert!(
            imported
                .schema()
                .iter()
                .any(|name| name.contains("AUTOMOTIVE_DESIGN"))
        );
        let actual = measures(&session, &target, imported.bodies());
        for ((volume, area, centroid), (v, a, c)) in actual.iter().zip(&expected) {
            assert!(close(*volume, *v), "{volume} vs {v}");
            assert!(close(*area, *a), "{area} vs {a}");
            assert!((*centroid - *c).norm() <= 1e-10, "{centroid:?} vs {c:?}");
        }
        texts.push(text);
    }
    // The two files differ only by their declared unit and scale.
    assert_ne!(texts[0], texts[1]);
    // Export is deterministic.
    let again = session
        .part(source)
        .unwrap()
        .export_step(ExportStepRequest::new(bodies).with_product_name("sample"))
        .unwrap()
        .into_result()
        .unwrap();
    assert_eq!(again.written().unwrap().text(), texts[0]);
}

/// A block with every edge rounded, a plate with rounded corners, a tray
/// (a box shelled through its top), a box with a closed cavity, a swept
/// pipe elbow and its mirror image: closed-form volumes, and equal
/// measures after export and re-import.
#[test]
fn bodies_of_every_modeling_class_export_and_reimport() {
    use crate::{
        BlendEdgesRequest, EdgeBlendShape, EdgeId, FaceId, MirrorBodyRequest, PlanarRegion, Point2,
        ShellBodyRequest, SweepPathSegment, SweepRegionRequest,
    };
    const PI: f64 = core::f64::consts::PI;
    let frame = Frame::new(
        Point3::new(0.3, -1.2, 2.5),
        Vec3::new(0.36, 0.48, 0.8),
        Vec3::new(0.8, -0.6, 0.0),
    )
    .unwrap();
    let mut session = Kernel::new().create_session();
    let part = session.create_part();
    let (x, y, z) = (4.0, 3.0, 2.0);
    let block = |session: &mut Session, frame: Frame| {
        let mut edit = session.edit_part(part.clone()).unwrap();
        let request = BlockRequest::new(frame, [x, y, z]);
        let made = edit.create_block(request).unwrap().into_result().unwrap();
        made.body()
    };
    let edges = |session: &Session, body: &BodyId, upright: bool| -> Vec<EdgeId> {
        let part = session.part(part.clone()).unwrap();
        let height = |vertex| {
            let point = part.vertex(vertex).unwrap().position().unwrap();
            frame.to_local(point).z
        };
        let view = part.body(body.clone()).unwrap();
        let all = view.edges().unwrap();
        all.into_iter()
            .filter(|edge| {
                let ends = part.edge(edge.clone()).unwrap().vertices();
                let ends: Vec<f64> = ends.into_iter().flatten().map(height).collect();
                !upright || (ends[0] - ends[1]).abs() > 1.0
            })
            .collect()
    };
    let fillet = |session: &mut Session, body: BodyId, edges, radius| {
        let request = BlendEdgesRequest::new(body, edges, EdgeBlendShape::Fillet { radius });
        let mut edit = session.edit_part(part.clone()).unwrap();
        let outcome = edit.blend_edges(request).unwrap().into_result().unwrap();
        outcome.body().unwrap_or_else(|| panic!("{outcome:?}"))
    };
    let mut bodies = Vec::new();

    // The rounded block is a box grown by a ball.
    let r = 0.4;
    let body = block(&mut session, Frame::world());
    let all = edges(&session, &body, false);
    assert_eq!(all.len(), 12);
    let (a, b, c) = (x - 2.0 * r, y - 2.0 * r, z - 2.0 * r);
    let volume = a * b * c
        + 2.0 * r * (a * b + b * c + c * a)
        + PI * r * r * (a + b + c)
        + 4.0 * PI * r * r * r / 3.0;
    bodies.push((fillet(&mut session, body, all, r), volume));

    let body = block(&mut session, frame);
    let upright = edges(&session, &body, true);
    assert_eq!(upright.len(), 4);
    let volume = (x * y - (4.0 - PI) * r * r) * z;
    bodies.push((fillet(&mut session, body, upright, r), volume));

    let wall = 0.25;
    for open_top in [true, false] {
        let body = block(&mut session, frame);
        let open: Vec<FaceId> = {
            let view = session.part(part.clone()).unwrap();
            let solid = view.body(body.clone()).unwrap();
            let faces = solid.faces().unwrap();
            let top = |face: &FaceId| {
                let surface = view.face(face.clone()).unwrap().surface();
                let Some(crate::AnalyticSurface::Plane { frame: plane }) =
                    view.surface(surface).unwrap().analytic()
                else {
                    return false;
                };
                // Any point of the top face's plane is at height z / 2.
                plane.z().cross(frame.z()).norm() < 1e-9 && frame.to_local(plane.origin()).z > 0.0
            };
            faces.into_iter().filter(|f| open_top && top(f)).collect()
        };
        assert_eq!(open.len(), usize::from(open_top));
        let depth = if open_top { z - wall } else { z - 2.0 * wall };
        let volume = x * y * z - (x - 2.0 * wall) * (y - 2.0 * wall) * depth;
        let mut edit = session.edit_part(part.clone()).unwrap();
        let outcome = edit
            .shell_body(ShellBodyRequest::new(body, open, wall))
            .unwrap()
            .into_result()
            .unwrap();
        let crate::ShellOutcome::Created(created) = outcome else {
            panic!("{outcome:?}");
        };
        bodies.push((created.bodies()[0].clone(), volume));
    }

    let (outer, inner) = (0.4, 0.25);
    let centre = Point2::new(0.0, 0.0);
    let pipe = PlanarRegion::circle(centre, outer).with_circle_hole(centre, inner);
    let path = vec![
        SweepPathSegment::Line { length: 1.0 },
        SweepPathSegment::Arc {
            radius: 1.0,
            angle: 0.5 * PI,
            toward: Point2::new(0.0, 1.0),
        },
        SweepPathSegment::Line { length: 0.6 },
    ];
    let volume = PI * (outer * outer - inner * inner) * (1.6 + 0.5 * PI);
    let mut edit = session.edit_part(part.clone()).unwrap();
    let outcome = edit
        .sweep_region(SweepRegionRequest::new(frame, pipe, path))
        .unwrap()
        .into_result()
        .unwrap();
    let elbow = outcome.body().unwrap_or_else(|| panic!("{outcome:?}"));
    bodies.push((elbow.clone(), volume));
    let plane = Vec3::new(1.0, 0.2, -0.5);
    let outcome = edit
        .mirror_body(MirrorBodyRequest::new(
            elbow,
            Point3::new(5.0, 0.0, 0.0),
            plane,
        ))
        .unwrap()
        .into_result()
        .unwrap();
    let mirrored = outcome.body().unwrap_or_else(|| panic!("{outcome:?}"));
    bodies.push((mirrored, volume));

    for (index, (body, volume)) in bodies.into_iter().enumerate() {
        let written = session
            .part(part.clone())
            .unwrap()
            .export_step(ExportStepRequest::new(vec![body.clone()]))
            .unwrap()
            .into_result()
            .unwrap();
        let text = written
            .written()
            .unwrap_or_else(|| panic!("{index}: {:?}", written.refusal()))
            .text();
        let target = session.create_part();
        let outcome = import(&mut session, &target, text.as_bytes());
        let imported = outcome
            .imported()
            .unwrap_or_else(|| panic!("{index}: {:?}", outcome.refusal()));
        let before = measures(&session, &part, &[body])[0];
        let after = measures(&session, &target, imported.bodies());
        assert_eq!(after.len(), 1, "{index}");
        assert!(close(before.0, volume), "{index}: {} vs {volume}", before.0);
        assert!(close(after[0].0, volume), "{index}: {}", after[0].0);
        assert!(close(after[0].1, before.1), "{index}: area");
        assert!((after[0].2 - before.2).norm() <= 1e-10, "{index}: centroid");
    }
}

#[test]
fn opencascade_files_import_with_their_reference_measures() {
    let directory = concat!(env!("CARGO_MANIFEST_DIR"), "/../kstep/tests/fixtures/occt");
    let mut session = Kernel::new().create_session();
    let mut read = 0;
    for manifest in ["manifest.tsv", "curved_manifest.tsv"] {
        let manifest = std::fs::read_to_string(format!("{directory}/{manifest}")).unwrap();
        let mut rows = manifest.lines();
        let header: Vec<&str> = rows.next().unwrap().split('\t').collect();
        let column = |name: &str| header.iter().position(|field| *field == name).unwrap();
        let (name, solids, volume, area) = (
            column("fixture"),
            column("solids"),
            column("volume_m3"),
            column("area_m2"),
        );
        for row in rows.filter(|row| !row.trim().is_empty()) {
            let fields: Vec<&str> = row.split('\t').collect();
            let fixture = fields[name];
            let bytes = std::fs::read(format!("{directory}/{fixture}.step")).unwrap();
            let part = session.create_part();
            let outcome = import(&mut session, &part, &bytes);
            if fixture == "cone_full" {
                // A cone face that reaches its apex is outside the
                // neutral form.
                assert!(
                    matches!(
                        outcome.refusal(),
                        Some(StepImportRefusal::OutsideDomain { .. })
                    ),
                    "{fixture}: {:?}",
                    outcome.refusal()
                );
                continue;
            }
            let imported = outcome.imported().unwrap_or_else(|| {
                panic!("{fixture}: import refused: {:?}", outcome.refusal());
            });
            assert_eq!(
                imported.bodies().len(),
                fields[solids].parse::<usize>().unwrap(),
                "{fixture}"
            );
            // The reference for the oblique cylinder carries
            // OpenCascade's own integration error on its elliptic face
            // (2.5e-6 against the closed form).
            let tolerance = if fixture == "cylinder_oblique" {
                3e-6
            } else {
                1e-9
            };
            let near = |actual: f64, expected: f64| {
                (actual - expected).abs() <= tolerance * expected.abs()
            };
            let measured = measures(&session, &part, imported.bodies());
            let total_volume: f64 = measured.iter().map(|(v, _, _)| v).sum();
            let total_area: f64 = measured.iter().map(|(_, a, _)| a).sum();
            assert!(
                near(total_volume, fields[volume].parse().unwrap()),
                "{fixture}: volume {total_volume} vs {}",
                fields[volume]
            );
            assert!(
                near(total_area, fields[area].parse().unwrap()),
                "{fixture}: area {total_area} vs {}",
                fields[area]
            );

            // Written back and read again, the solids measure the same.
            let written = session
                .part(part.clone())
                .unwrap()
                .export_step(ExportStepRequest::new(imported.bodies().to_vec()))
                .unwrap()
                .into_result()
                .unwrap();
            let text = written
                .written()
                .unwrap_or_else(|| panic!("{fixture}: export refused: {:?}", written.refusal()))
                .text()
                .to_owned();
            let again = session.create_part();
            let outcome = import(&mut session, &again, text.as_bytes());
            let reimported = outcome.imported().unwrap_or_else(|| {
                panic!("{fixture}: re-import refused: {:?}", outcome.refusal());
            });
            let remeasured = measures(&session, &again, reimported.bodies());
            let volume_again: f64 = remeasured.iter().map(|(v, _, _)| v).sum();
            let area_again: f64 = remeasured.iter().map(|(_, a, _)| a).sum();
            assert!(
                (volume_again - total_volume).abs() <= 1e-11 * total_volume
                    && (area_again - total_area).abs() <= 1e-11 * total_area,
                "{fixture}: round trip {volume_again} / {area_again} vs {total_volume} / {total_area}"
            );
            read += 1;
        }
    }
    assert_eq!(read, 13 + 14);
}

/// OpenCascade files of the wider classes (its own fillets, thick solids,
/// cavities, several solids, mirrored copies, schemas, units, reversed
/// flags) import with their reference measures and export again; the
/// one that does not close is refused by class.
#[test]
fn opencascade_breadth_files_import_or_refuse_by_class() {
    let directory = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../kstep/tests/fixtures/import"
    );
    let manifest = std::fs::read_to_string(format!("{directory}/manifest.tsv")).unwrap();
    let mut rows = manifest.lines();
    let header: Vec<&str> = rows.next().unwrap().split('\t').collect();
    let column = |name: &str| header.iter().position(|field| *field == name).unwrap();
    let (name, solids) = (column("fixture"), column("solids"));
    let (volume, area) = (column("volume_m3"), column("area_m2"));
    let mut session = Kernel::new().create_session();
    let (mut read, mut refused) = (0, 0);
    for row in rows.filter(|row| !row.trim().is_empty()) {
        let fields: Vec<&str> = row.split('\t').collect();
        let fixture = fields[name];
        let bytes = std::fs::read(format!("{directory}/{fixture}.step")).unwrap();
        let part = session.create_part();
        let outcome = import(&mut session, &part, &bytes);
        let expected = match fixture {
            "open_box_shell" => {
                matches!(
                    outcome.refusal(),
                    Some(StepImportRefusal::OutsideDomain { .. })
                )
            }
            _ => outcome.imported().is_some(),
        };
        assert!(expected, "{fixture}: {:?}", outcome.refusal());
        let Some(imported) = outcome.imported() else {
            assert_eq!(session.part(part).unwrap().bodies().count(), 0);
            refused += 1;
            continue;
        };
        let total = |session: &Session, part: &PartId, bodies: &[BodyId]| {
            let all = measures(session, part, bodies);
            all.iter().fold((0.0, 0.0), |t, m| (t.0 + m.0, t.1 + m.1))
        };
        // `cylinder_rims` with each seam written as two edges: OpenCascade
        // leaves it open, here it is sewn to the same body.
        let fields: Vec<&str> = if fixture == "rims_split_seams" {
            let same = |row: &&str| row.starts_with("cylinder_rims\t");
            manifest.lines().find(same).unwrap().split('\t').collect()
        } else {
            fields
        };
        let count: usize = fields[solids].parse().unwrap();
        assert_eq!(imported.bodies().len(), count, "{fixture}");
        let got = total(&session, &part, imported.bodies());
        // OpenCascade's own integration of sphere octants (see kstep).
        let tolerance = if fixture == "thick_box_arc" {
            3e-9
        } else {
            1e-9
        };
        for (actual, field) in [(got.0, volume), (got.1, area)] {
            let expected: f64 = fields[field].parse().unwrap();
            assert!(
                (actual - expected).abs() <= tolerance * expected,
                "{fixture}: {actual} vs {expected}"
            );
        }
        let written = session
            .part(part.clone())
            .unwrap()
            .export_step(ExportStepRequest::new(imported.bodies().to_vec()))
            .unwrap()
            .into_result()
            .unwrap();
        let text = written
            .written()
            .unwrap_or_else(|| panic!("{fixture}: {:?}", written.refusal()))
            .text();
        let again = session.create_part();
        let outcome = import(&mut session, &again, text.as_bytes());
        let back = outcome
            .imported()
            .unwrap_or_else(|| panic!("{fixture}: {:?}", outcome.refusal()));
        let back = total(&session, &again, back.bodies());
        assert!(
            (back.0 - got.0).abs() <= 1e-10 * got.0 && (back.1 - got.1).abs() <= 1e-10 * got.1,
            "{fixture}: round trip"
        );
        read += 1;
    }
    assert_eq!((read, refused), (32, 1));
}

#[test]
fn refusals_are_typed_and_leave_the_part_unchanged() {
    let mut session = Kernel::new().create_session();
    let (part, bodies) = sample_part(&mut session);
    let before = session.part(part.clone()).unwrap().bodies().count();

    let empty = session
        .part(part.clone())
        .unwrap()
        .export_step(ExportStepRequest::new(Vec::new()))
        .unwrap()
        .into_result()
        .unwrap();
    assert_eq!(empty.refusal(), Some(&StepExportRefusal::NoBodies));

    let text = session
        .part(part.clone())
        .unwrap()
        .export_step(ExportStepRequest::new(bodies))
        .unwrap()
        .into_result()
        .unwrap()
        .written()
        .unwrap()
        .text()
        .to_owned();
    let truncated = &text.as_bytes()[..text.len() / 2];
    // An entity the reader names but does not model.
    let outside = text.replacen("CYLINDRICAL_SURFACE(", "DEGENERATE_TOROIDAL_SURFACE(", 1);
    let header_only = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
                       FILE_NAME('','',(''),(''),'','','');\n\
                       FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\nENDSEC;\n\
                       END-ISO-10303-21;\n";
    type Expectation = fn(&StepImportRefusal) -> bool;
    let cases: [(&[u8], Expectation); 4] = [
        (b"not a step file", |refusal| {
            matches!(refusal, StepImportRefusal::MalformedFile { .. })
        }),
        (truncated, |refusal| {
            matches!(refusal, StepImportRefusal::MalformedFile { .. })
        }),
        (outside.as_bytes(), |refusal| {
            matches!(refusal, StepImportRefusal::OutsideDomain { .. })
        }),
        (header_only.as_bytes(), |refusal| {
            matches!(refusal, StepImportRefusal::NoSolids)
        }),
    ];
    for (bytes, expected) in cases {
        let outcome = import(&mut session, &part, bytes);
        let refusal = outcome.refusal().expect("refused");
        assert!(expected(refusal), "{refusal:?}");
    }
    assert_eq!(session.part(part).unwrap().bodies().count(), before);
}

/// Loose faces come in as a body with a note of how they were sewn, and the
/// ones that do not close beside a solid as a note alone.
#[test]
fn sewn_and_unsewn_faces_are_noted() {
    let directory = concat!(env!("CARGO_MANIFEST_DIR"), "/../kstep/tests/fixtures/sew");
    let read = |name: &str| std::fs::read_to_string(format!("{directory}/{name}.step")).unwrap();
    let mut session = Kernel::new().create_session();
    let part = session.create_part();
    let loose = read("bracket_faces");
    let outcome = import(&mut session, &part, loose.as_bytes());
    let imported = outcome.imported().expect("imported");
    let [
        StepImportNote::Sewn {
            faces,
            solids,
            deviation,
            ..
        },
    ] = imported.notes()
    else {
        panic!("{:?}", imported.notes());
    };
    assert_eq!((*faces, *solids), (10, 1));
    assert!(*deviation <= 1e-7, "{deviation}");
    // The volume OpenCascade sews.
    let manifest = std::fs::read_to_string(format!("{directory}/manifest.tsv")).unwrap();
    let row = manifest
        .lines()
        .find(|row| row.starts_with("bracket_faces\t"));
    let volume: f64 = row.unwrap().split('\t').nth(4).unwrap().parse().unwrap();
    let found = measures(&session, &part, imported.bodies())[0].0;
    assert!(close(found, volume), "{found} vs {volume}");

    // Alone, faces that do not close are refused.
    let open = read("box_missing_face");
    let part = session.create_part();
    let outcome = import(&mut session, &part, open.as_bytes());
    let refusal = outcome.refusal().expect("refused");
    assert!(
        matches!(refusal, StepImportRefusal::OutsideDomain { detail } if detail.contains("free edges")),
        "{refusal:?}"
    );

    // Beside a solid they are left out, and named: a box, and the open one
    // renumbered out of its way.
    let whole = read("../occt/box");
    let data = |text: &str| {
        let from = text.find("DATA;\n").unwrap() + 6;
        text[from..text.rfind("ENDSEC;").unwrap()].to_owned()
    };
    let mut moved = String::new();
    for (k, piece) in data(&open).split('#').enumerate() {
        if k > 0 {
            let digits = piece.find(|c: char| !c.is_ascii_digit()).unwrap();
            moved.push_str(&format!("#9{}", "0".repeat(5 - digits)));
        }
        moved.push_str(piece);
    }
    let end = "ENDSEC;\nEND-ISO";
    let both = whole.replacen(end, &format!("{moved}{end}"), 1);
    let part = session.create_part();
    let outcome = import(&mut session, &part, both.as_bytes());
    let imported = outcome.imported().expect("imported");
    assert_eq!(imported.bodies().len(), 1);
    assert!(
        matches!(imported.notes(), [StepImportNote::NotSewn { detail, .. }] if detail.contains("4 free edges")),
        "{:?}",
        imported.notes()
    );
}
