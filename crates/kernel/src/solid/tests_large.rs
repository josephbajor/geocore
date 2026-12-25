//! Every operation of the facade's solid modules on plates of up to two
//! hundred holes, with the default budgets.
//!
//! What is Full-checked (transforms, `import_step`) takes time far beyond
//! linear in the holes and runs on a smaller plate here, and so does
//! `tessellate_body`, tested beside it.

use core::f64::consts::PI;

use super::*;
use crate::{
    BodyMeshOutcome, BudgetPlan, CircularPatternRequest, ExportStepRequest, ImportStepRequest,
    Kernel, LimitSpec, LinearPatternRequest, MESH_BODY_WORK, MeasureBodyRequest, MeshBodyRequest,
    MeshOptions, MirrorBodyRequest, PartId, Point3, ScaleBodyRequest, Session, Transform,
    TransformBodyRequest, Vec3,
};
use kcore::operation::{AccountingMode, ResourceKind};

const HOLES: usize = 200;

fn volume(holes: usize) -> f64 {
    2.0 * (60.0 * 30.0 - holes as f64 * PI)
}

/// The plate with `holes` round holes of radius 1, committed.
pub(crate) fn perforated(session: &mut Session, holes: usize) -> (PartId, BodyId) {
    let mut region = PlanarRegion::polygon(&[
        Point2::new(0.0, 0.0),
        Point2::new(60.0, 0.0),
        Point2::new(60.0, 30.0),
        Point2::new(0.0, 30.0),
    ]);
    for index in 0..holes {
        region = region.with_hole(vec![RegionSegment::Circle {
            center: Point2::new(
                1.5 + 3.0 * (index % 20) as f64,
                1.5 + 3.0 * (index / 20) as f64,
            ),
            radius: 1.0,
        }]);
    }
    let part = session.create_part();
    let created = session
        .edit_part(part.clone())
        .unwrap()
        .extrude_region(ExtrudeRegionRequest::new(Frame::world(), region, 2.0))
        .unwrap()
        .into_result()
        .unwrap()
        .into_created()
        .unwrap();
    assert_eq!(created.lineage().unwrap().faces().len(), holes + 6);
    (part, created.body())
}

fn measured(session: &Session, part: &PartId, body: BodyId) -> f64 {
    let outcome = session
        .part(part.clone())
        .unwrap()
        .measure_body(MeasureBodyRequest::new(body))
        .unwrap()
        .into_result()
        .unwrap();
    let measure = outcome.measure().unwrap();
    measure.volume()
}

/// The chords of a hole lie inside its circle, within the tolerance.
pub(crate) fn assert_faceted(mesh: &crate::BodyMesh, holes: usize, tolerance: f64) {
    let excess = mesh.enclosed_volume() - volume(holes);
    let slack = 2.0 * holes as f64 * 2.0 * PI * tolerance;
    assert!(excess > 0.0 && excess < slack, "{excess} {slack}");
}

#[test]
fn reads_of_a_plate_with_two_hundred_holes_stay_within_default_budgets() {
    let mut session = Kernel::new().create_session();
    let (part, body) = perforated(&mut session, HOLES);
    let near = |found: f64| {
        assert!(
            (found - volume(HOLES)).abs() < 1.0e-12 * volume(HOLES),
            "{found}"
        )
    };
    near(measured(&session, &part, body.clone()));
    let view = session.part(part.clone()).unwrap();

    let tolerance = 1.0e-2;
    let mesh = view
        .mesh_body(MeshBodyRequest::new(
            body.clone(),
            MeshOptions::new(tolerance),
        ))
        .unwrap()
        .into_result()
        .unwrap();
    let mesh = mesh.meshed().unwrap().mesh();
    assert_faceted(mesh, HOLES, tolerance);

    // Written as is; read back, which Full-checks, from a smaller plate.
    let export = |session: &Session, part: &PartId, body: BodyId| {
        let written = session
            .part(part.clone())
            .unwrap()
            .export_step(ExportStepRequest::new(vec![body]))
            .unwrap()
            .into_result()
            .unwrap();
        written.written().unwrap().text().to_owned()
    };
    let text = export(&session, &part, body);
    assert_eq!(text.matches("ADVANCED_FACE").count(), HOLES + 6);
    let (part, body) = perforated(&mut session, 60);
    let text = export(&session, &part, body);
    let part = session.create_part();
    let read = session
        .edit_part(part.clone())
        .unwrap()
        .import_step(ImportStepRequest::new(text.as_bytes()))
        .unwrap()
        .into_result()
        .unwrap();
    let [copy] = read.imported().unwrap().bodies() else {
        panic!("one solid was written");
    };
    let found = measured(&session, &part, copy.clone());
    assert!((found - volume(60)).abs() < 1.0e-12 * volume(60));
}

/// Apply each operation and compare count and volume of its bodies.
#[test]
fn transforms_of_perforated_plates_stay_within_default_budgets() {
    let axis = Vec3::new(0.6, 0.0, 0.8);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let far = Point3::new(-100.0, 0.0, 0.0);
    for (holes, checked) in [(HOLES, false), (60, true)] {
        let mut session = Kernel::new().create_session();
        let (part, body) = perforated(&mut session, holes);
        let mut edit = session.edit_part(part.clone()).unwrap();
        let mut outcomes = Vec::new();
        if checked {
            let mirror = MirrorBodyRequest::new(body.clone(), far, axis);
            let scale = ScaleBodyRequest::new(body.clone(), far, 0.5);
            let turn = Transform::rotation(far, axis, 0.7).unwrap();
            let turn = TransformBodyRequest::new(body, turn);
            outcomes.push((edit.mirror_body(mirror).unwrap(), 1, 1.0));
            outcomes.push((edit.scale_body(scale).unwrap(), 1, 0.125));
            outcomes.push((edit.transform_body(turn).unwrap(), 1, 1.0));
        } else {
            let row = LinearPatternRequest::new(body.clone(), up, 5.0, 3);
            let ring = CircularPatternRequest::new(body, far, up, 1.0, 3);
            outcomes.push((edit.pattern_body_linear(row).unwrap(), 2, 1.0));
            outcomes.push((edit.pattern_body_circular(ring).unwrap(), 2, 1.0));
        }
        for (index, (outcome, count, factor)) in outcomes.into_iter().enumerate() {
            let outcome = outcome.into_result().unwrap();
            assert_eq!(outcome.bodies().len(), count, "{index}: {outcome:?}");
            for body in outcome.bodies() {
                let found = measured(&session, &part, body.clone());
                let expected = factor * volume(holes);
                assert!((found - expected).abs() < 1.0e-11 * expected, "{index}");
            }
        }
    }
}

#[test]
fn meshing_is_charged_and_stops_at_the_work_limit() {
    let mut session = Kernel::new().create_session();
    let (part, body) = perforated(&mut session, HOLES);
    let view = session.part(part).unwrap();
    let edges = view.body(body.clone()).unwrap().edges().unwrap().count();
    let mesh = |limit: Option<u64>, triangles: usize| {
        let options = MeshOptions::new(1.0e-2).with_max_triangles(triangles);
        let mut settings = OperationSettings::default();
        if let Some(limit) = limit {
            let limit = LimitSpec::new(
                MESH_BODY_WORK,
                ResourceKind::Work,
                AccountingMode::Cumulative,
                limit,
            );
            settings = settings.with_budget_overrides(BudgetPlan::new([limit]).unwrap());
        }
        view.mesh_body(MeshBodyRequest::new(body.clone(), options).with_settings(settings))
            .unwrap()
    };
    let free = mesh(None, 1 << 20);
    let used = |report: &kcore::operation::OperationReport| {
        report
            .usage()
            .iter()
            .find(|usage| usage.stage == MESH_BODY_WORK)
            .unwrap()
            .consumed
    };
    let work = used(free.report());
    let free = free.into_result().unwrap();
    let count = free.meshed().unwrap().mesh().triangles().len();
    assert_eq!(work, (HOLES + 6 + edges + count) as u64);

    // Exactly enough, one too few, and not even the reading.
    let exact = mesh(Some(work), 1 << 20).into_result().unwrap();
    assert_eq!(exact, free);
    for limit in [work - 1, (HOLES + 6 + edges) as u64, 10] {
        let short = mesh(Some(limit), 1 << 20);
        assert!(
            short
                .report()
                .limit_events()
                .iter()
                .any(|event| { event.stage == MESH_BODY_WORK && event.allowed == limit })
        );
        assert!(short.into_result().is_err(), "{limit}");
    }
    // The request's own triangle budget stays a refusal by value.
    let refused = mesh(None, count - 1).into_result().unwrap();
    assert_eq!(
        refused,
        BodyMeshOutcome::Refused(crate::MeshRefusal::TriangleBudget { limit: count - 1 })
    );
}
