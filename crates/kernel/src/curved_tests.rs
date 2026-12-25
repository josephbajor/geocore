//! Every read operation of the facade on OpenCascade's solids with
//! intersection-curve edges (`kstep/tests/fixtures/section`): crossing
//! bores, a tee, cone cuts, a drilled ball, a sliced torus, a countersink.
//! Volume and area come from the manifest; the other answers are judged by
//! identities they must satisfy with those and with each other.

use super::*;
use crate::{
    BodyBoundsRequest, ExportStepRequest, Frame, ImportStepRequest, Kernel, MeasureBodyRequest,
    MeshBodyRequest, MeshOptions, PlaneSectionPiece, PlaneSectionRequest, Session,
    StepImportOutcome, StepImportRefusal, Transform, TransformBodyRequest,
};

macro_rules! read {
    ($session:expr, $part:expr, $method:ident, $request:expr) => {{
        let view = $session.part($part.clone()).unwrap();
        view.$method($request).unwrap().into_result().unwrap()
    }};
}

fn import(session: &mut Session, part: &PartId, bytes: &[u8]) -> StepImportOutcome {
    let mut edit = session.edit_part(part.clone()).unwrap();
    edit.import_step(ImportStepRequest::new(bytes))
        .unwrap()
        .into_result()
        .unwrap()
}

/// Name, bytes, volume and area of a fixture.
type File = (String, Vec<u8>, f64, f64);

fn fixtures() -> Vec<File> {
    let directory = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../kstep/tests/fixtures/section"
    );
    let manifest = std::fs::read_to_string(format!("{directory}/manifest.tsv")).unwrap();
    manifest
        .lines()
        .skip(1)
        .filter(|row| !row.trim().is_empty())
        .map(|row| {
            let fields: Vec<&str> = row.split('\t').collect();
            let bytes = std::fs::read(format!("{directory}/{}.step", fields[0])).unwrap();
            (
                fields[0].to_owned(),
                bytes,
                fields[5].parse().unwrap(),
                fields[6].parse().unwrap(),
            )
        })
        .collect()
}

/// One test per few files, so that they run side by side.
macro_rules! over_files {
    ($check:ident: $($name:ident $range:expr),*) => {$(
        #[test]
        fn $name() {
            let all = fixtures();
            assert_eq!(all.len(), 12);
            $check(all[$range].to_vec());
        }
    )*};
}

over_files!(round_trip:
    bored_shaft_files_import_measure_mesh_and_export 0..4,
    tee_and_cone_files_import_measure_mesh_and_export 4..8,
    ball_files_import_measure_mesh_and_export 8..10,
    torus_and_sink_files_import_measure_mesh_and_export 10..12);
over_files!(inquiries:
    bored_shaft_files_answer_inquiries_and_sections 0..4,
    tee_and_cone_files_answer_inquiries_and_sections 4..8,
    ball_files_answer_inquiries_and_sections 8..10,
    torus_and_sink_files_answer_inquiries_and_sections 10..12);

/// Import and commit, measure, mesh, export and import again.
fn round_trip(all: Vec<File>) {
    let mut session = Kernel::new().create_session();
    let mut worst = [0.0_f64; 4];
    for (name, bytes, volume, area) in all {
        let part = session.create_part();
        let outcome = import(&mut session, &part, &bytes);
        let imported = outcome
            .imported()
            .unwrap_or_else(|| panic!("{name}: {:?}", outcome.refusal()));
        let [body] = imported.bodies() else {
            panic!("{name}: one body expected")
        };
        let measure = |session: &Session, part: &PartId, body: &BodyId| {
            let found = read!(
                session,
                part,
                measure_body,
                MeasureBodyRequest::new(body.clone())
            );
            let found = found.measure().expect("measured");
            (found.volume(), found.surface_area())
        };
        let (v, a) = measure(&session, &part, body);
        worst[0] = worst[0].max((v / volume - 1.0).abs());
        worst[1] = worst[1].max((a / area - 1.0).abs());

        let size = volume.cbrt();
        let request = MeshBodyRequest::new(body.clone(), MeshOptions::new(2e-3 * size));
        let meshed = read!(session, part, mesh_body, request);
        let mesh = meshed
            .meshed()
            .unwrap_or_else(|| panic!("{name}: {:?}", meshed.refusal()));
        worst[2] = worst[2].max((mesh.mesh().enclosed_volume() / volume - 1.0).abs());
        // The box holds the mesh's vertices and is reached by them.
        let bounds = read!(
            session,
            part,
            body_bounds,
            BodyBoundsRequest::new(body.clone())
        );
        let bounds = bounds
            .bounds()
            .unwrap_or_else(|| panic!("{name}: {bounds:?}"));
        let (mut low, mut high) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in mesh.mesh().positions() {
            for (k, x) in p.to_array().into_iter().enumerate() {
                (low[k], high[k]) = (low[k].min(x), high[k].max(x));
            }
        }
        let (min, max) = (bounds.min().to_array(), bounds.max().to_array());
        for k in 0..3 {
            for gap in [low[k] - min[k], max[k] - high[k]] {
                assert!((-1e-12..=3e-3 * size).contains(&gap), "{name}: {k} {gap:e}");
            }
        }

        let request = ExportStepRequest::new(vec![body.clone()]);
        let written = read!(session, part, export_step, request);
        let text = written
            .written()
            .unwrap_or_else(|| panic!("{name}: {:?}", written.refusal()))
            .text()
            .to_owned();
        let again = session.create_part();
        let outcome = import(&mut session, &again, text.as_bytes());
        let back = outcome
            .imported()
            .unwrap_or_else(|| panic!("{name}: {:?}", outcome.refusal()));
        let (w, b) = measure(&session, &again, &back.bodies()[0]);
        worst[3] = worst[3].max((w / v - 1.0).abs()).max((b / a - 1.0).abs());
    }
    println!(
        "volume {:.1e} area {:.1e} mesh {:.1e} round trip {:.1e}",
        worst[0], worst[1], worst[2], worst[3]
    );
    assert!(worst[0] < 1e-6 && worst[1] < 1e-6, "{worst:?}");
    assert!(worst[2] < 1e-2 && worst[3] < 1e-10, "{worst:?}");
}

/// Entity values add up, rays and points agree with each other, sections
/// add up to the volume, and a moved copy has the clearance of the boxes'
/// nearest points.
fn inquiries(all: Vec<File>) {
    let mut session = Kernel::new().create_session();
    let mut pieces = 0;
    let quartic = all.iter().any(|f| f.0 == "torus_sliced");
    for (name, bytes, volume, area) in all {
        let part = session.create_part();
        let outcome = import(&mut session, &part, &bytes);
        let body = outcome.imported().expect("imported").bodies()[0].clone();
        let size = volume.cbrt();
        let shift = Vec3::new(5.0 * size, 2.0 * size, 1.0 * size);
        let copy = session
            .edit_part(part.clone())
            .unwrap()
            .transform_body(TransformBodyRequest::new(
                body.clone(),
                Transform::translation(shift).unwrap(),
            ))
            .unwrap()
            .into_result()
            .unwrap();
        let copy = copy.body().expect("moved");
        let ready = |body: &BodyId| {
            let found = read!(
                session,
                part,
                inquire_body,
                BodyInquiryRequest::new(body.clone())
            );
            found
                .inquiry()
                .unwrap_or_else(|| panic!("{name}: {found:?}"))
                .clone()
        };
        let (solid, moved) = (ready(&body), ready(&copy));
        let view = session.part(part.clone()).unwrap();
        let of = view.body(body.clone()).unwrap();

        let faces: Vec<FaceInquiry> = of
            .faces()
            .unwrap()
            .map(|f| solid.face(&f).unwrap())
            .collect();
        let total: f64 = faces.iter().map(|f| f.area).sum();
        assert!((total / area - 1.0).abs() < 1e-6, "{name}: {total} {area}");
        let mut lengths = 0.0;
        let mut curved = 0;
        for e in of.edges().unwrap() {
            // Seams are not part of the neutral form.
            let Ok(info) = solid.edge(&e) else { continue };
            lengths += info.length;
            curved += usize::from(matches!(info.curve, CurveKind::Intersection { .. }));
            let at = solid.edge_at_fraction(&e, 0.37).unwrap();
            assert!((at.tangent.norm() - 1.0).abs() < 1e-14 && at.curvature.is_finite());
            assert!(matches!(
                solid.classify(at.point).unwrap(),
                PointLocation::OnBoundary(BoundaryEntity::Edge(found)) if found == e
            ));
        }
        assert!(curved > 0, "{name}");
        let perimeters: f64 = faces.iter().map(|f| f.perimeter).sum();
        assert!((perimeters / (2.0 * lengths) - 1.0).abs() < 1e-12, "{name}");

        // Rays from outside: hits lie on the boundary and alternate, and the
        // middles between them are inside and outside in turn.
        let bounds = view
            .body_bounds(BodyBoundsRequest::new(body.clone()))
            .unwrap()
            .into_result()
            .unwrap();
        let bounds = bounds.bounds().unwrap().clone();
        let center = (bounds.min() + bounds.max()) * 0.5;
        for k in 0..8 {
            let k = f64::from(k);
            let aim = center + Vec3::new(0.13, -0.21, 0.09) * (size * (0.3 * k - 1.6));
            let d = Vec3::new(0.3 + 0.1 * k, 1.0 - 0.2 * k, 0.4)
                .normalized()
                .unwrap();
            let from = aim - d * (6.0 * size);
            let hits = solid.ray_cast(from, d).unwrap();
            assert_eq!(hits.len() % 2, 0, "{name}");
            for (i, hit) in hits.iter().enumerate() {
                assert!(solid.closest_point(hit.point).unwrap().distance < 1e-12);
                if let Some(next) = hits.get(i + 1) {
                    let middle = from + d * (0.5 * (hit.parameter + next.parameter));
                    let depth = solid.signed_distance(middle).unwrap();
                    assert_eq!(depth < 0.0, i % 2 == 0, "{name}");
                }
            }
            if let Some(first) = hits.first() {
                let picked = solid.pick(from, d, PickAperture::radius(1e-9)).unwrap();
                assert!((picked.unwrap().depth - first.parameter).abs() < 1e-8);
            }
        }

        let BodyClearance::Apart {
            distance, witness, ..
        } = solid.clearance(&moved).unwrap()
        else {
            panic!("{name}: apart")
        };
        assert!((witness[0].0.dist(witness[1].0) - distance).abs() < 1e-12);
        let back = moved.closest_point(witness[0].0).unwrap().distance;
        assert!((back - distance).abs() < 1e-10, "{name}: {back} {distance}");

        // Slices across an oblique direction.
        let frame = Frame::new(center, Vec3::new(0.3, 0.2, 0.9), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let along = solid.bounds_in(frame).unwrap();
        let (low, high) = (along.min().z, along.max().z);
        let count = 16;
        let step = (high - low) / f64::from(count);
        let mut sum = 0.0;
        let level = PlaneSectionRequest::new(body.clone(), frame);
        let direct = view.section_body(level).unwrap().into_result().unwrap();
        assert_eq!(direct.section(), Some(&solid.section(frame).unwrap()));
        for k in 0..count {
            let z = low + step * (f64::from(k) + 0.5);
            let plane = frame.with_origin(frame.point_at(0.0, 0.0, z));
            let cut = solid.section(plane);
            let cut = cut.unwrap_or_else(|why| panic!("{name} {k}: {why:?}"));
            sum += cut.area() * step;
            for p in cut.regions().iter().flat_map(|r| r.outer()) {
                if let PlaneSectionPiece::Intersection(c) = p {
                    pieces += 1;
                    assert!(c.surfaces().iter().all(Option::is_some) && c.length() > 0.0);
                    let q = c.point_at(0.5);
                    let near = solid.closest_point(plane.point_at(q.x, q.y, 0.0)).unwrap();
                    assert!(near.distance < 1e-12, "{name}");
                }
            }
        }
        assert!(
            (sum / volume - 1.0).abs() < 1.5e-2,
            "{name}: {sum} {volume}"
        );
    }
    // Oblique planes cut cylinders, cones and balls in conics, a torus not.
    assert_eq!(pieces > 5, quartic, "{pieces}");
}

/// A section edge moved off its surfaces is an inconsistent model, not a
/// malformed file.
#[test]
fn a_section_edge_off_its_surfaces_is_an_inconsistent_model() {
    let (_, bytes, ..) = fixtures().swap_remove(0);
    let text = String::from_utf8(bytes).unwrap();
    // Move one control point of the first B-spline in space (the others are
    // in the parameter planes).
    let line = text
        .match_indices("B_SPLINE_CURVE_WITH_KNOTS")
        .find_map(|(start, _)| {
            let list = start + text[start..].find("(#")? + 1;
            let id = text[list..].split(',').nth(4)?.trim();
            let line = text.find(&format!("\n{id} = CARTESIAN_POINT"))? + 1;
            let end = line + text[line..].find(';')?;
            (text[line..end].matches(',').count() == 3).then_some((line, end, id.to_owned()))
        });
    let (line, end, id) = line.expect("a control point in space");
    let mut broken = text.clone();
    broken.replace_range(
        line..end,
        &format!("{id} = CARTESIAN_POINT('',(0.1,0.1,0.1))"),
    );
    let mut session = Kernel::new().create_session();
    let part = session.create_part();
    let outcome = import(&mut session, &part, broken.as_bytes());
    assert!(
        matches!(
            outcome.refusal(),
            Some(StepImportRefusal::InconsistentModel { .. })
        ),
        "{:?}",
        outcome.refusal()
    );
}
