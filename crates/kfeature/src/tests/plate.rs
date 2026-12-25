//! The parametric drilled plate: volume oracle, naming stability,
//! determinism, and text round trip.

use kernel::{Point3, Vec3};

use super::{assert_cylinder, assert_plane, assert_volume, drilled_plate, plate_volume};
use crate::{BodyRef, EdgeName, FaceName, FaceRole, FeatureStatus, VertexName, parse_document};

fn instance_wall(feature: crate::FeatureId, instance: u32) -> FaceName {
    FaceName {
        feature,
        instance,
        role: FaceRole::CylinderSide,
        path: Vec::new(),
    }
}

#[test]
fn drilled_plate_matches_closed_form_volume_and_names_every_face() {
    let (doc, ids) = drilled_plate();
    assert!(doc.check().is_empty());
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    let result = BodyRef::first(ids.big);
    assert_eq!(model.final_bodies(), [result]);
    assert_volume(
        &model,
        result,
        plate_volume(0.12, 0.06, 0.008, 3.0, 0.01, 0.016),
    );
    let names = model.face_names(result).expect("names");
    // 6 plate faces plus 3 row walls plus the big hole wall.
    assert_eq!(names.entries().len(), 10);
    assert_eq!(names.unnamed_count(), 0);
    assert!(names.duplicated().is_empty());
}

#[test]
fn parameter_change_keeps_names_on_the_moved_faces() {
    let (mut doc, ids) = drilled_plate();
    let result = BodyRef::first(ids.big);
    let check = |model: &crate::RegenResult, l: f64, w: f64, t: f64, n: u32, d1: f64| {
        let face = |name: &FaceName| model.resolve_face(result, name).expect("name resolves");
        let plate = |role| face(&FaceName::new(ids.plate, role));
        assert_plane(model, &plate(FaceRole::CapEnd), Vec3::new(0.0, 0.0, 1.0), t);
        assert_plane(
            model,
            &plate(FaceRole::CapStart),
            Vec3::new(0.0, 0.0, -1.0),
            0.0,
        );
        assert_plane(
            model,
            &plate(FaceRole::Side(0)),
            Vec3::new(0.0, -1.0, 0.0),
            0.0,
        );
        assert_plane(
            model,
            &plate(FaceRole::Side(1)),
            Vec3::new(1.0, 0.0, 0.0),
            l,
        );
        assert_plane(
            model,
            &plate(FaceRole::Side(2)),
            Vec3::new(0.0, 1.0, 0.0),
            w,
        );
        assert_plane(
            model,
            &plate(FaceRole::Side(3)),
            Vec3::new(-1.0, 0.0, 0.0),
            0.0,
        );
        let (x0, y0, pitch) = (0.02, w / 3.0, 0.03);
        assert_cylinder(
            model,
            &face(&instance_wall(ids.hole, 0)),
            (x0, y0),
            d1 / 2.0,
        );
        for i in 1..n {
            let wall = face(&instance_wall(ids.row, i));
            assert_cylinder(model, &wall, (x0 + f64::from(i) * pitch, y0), d1 / 2.0);
        }
        let big = face(&instance_wall(ids.big, 0));
        assert_cylinder(model, &big, (l / 2.0, w - 0.015), 0.008);
    };
    let before = doc.regenerate();
    check(&before, 0.12, 0.06, 0.008, 3, 0.01);

    doc.set_parameter("L", "150 mm").expect("set");
    doc.set_parameter("T", "1 cm").expect("set");
    doc.set_parameter("D1", "12 mm").expect("set");
    doc.set_parameter("n", "4").expect("set");
    let after = doc.regenerate();
    assert!(after.is_clean(), "{:?}", after.records());
    assert_volume(
        &after,
        result,
        plate_volume(0.15, 0.06, 0.01, 4.0, 0.012, 0.016),
    );
    check(&after, 0.15, 0.06, 0.01, 4, 0.012);
    assert_eq!(
        after.face_names(result).map(|n| n.entries().len()),
        Some(11)
    );
}

#[test]
fn edges_and_vertices_are_named_by_adjacent_faces() {
    let (doc, ids) = drilled_plate();
    let model = doc.regenerate();
    let result = BodyRef::first(ids.big);
    let part = model.session().part(model.part_id()).expect("part");
    let top = FaceName::new(ids.plate, FaceRole::CapEnd);
    let mut ring = vec![top.clone(), instance_wall(ids.hole, 0)];
    ring.sort();
    let edge = model
        .resolve_edge(
            result,
            &EdgeName {
                faces: ring,
                ordinal: 0,
            },
        )
        .expect("ring edge");
    assert_eq!(part.edge(edge).expect("edge").vertices(), [None, None]);
    let mut corner = vec![
        top,
        FaceName::new(ids.plate, FaceRole::Side(0)),
        FaceName::new(ids.plate, FaceRole::Side(1)),
    ];
    corner.sort();
    let vertex = model
        .resolve_vertex(
            result,
            &VertexName {
                faces: corner,
                ordinal: 0,
            },
        )
        .expect("corner vertex");
    let position = part
        .vertex(vertex)
        .expect("vertex")
        .position()
        .expect("position");
    assert!((position - Point3::new(0.12, 0.0, 0.008)).norm() < 1e-15);
    let edges = model.edge_names(result).expect("edge names");
    // 12 plate edges plus two ring edges per hole.
    assert_eq!(edges.len(), 12 + 2 * 4);
    assert!(edges.iter().all(|(_, name)| name.is_some()));
}

#[test]
fn regeneration_is_deterministic_and_survives_text_round_trip() {
    let (doc, ids) = drilled_plate();
    let first = doc.regenerate().export_final_xt().expect("export");
    let second = doc.regenerate().export_final_xt().expect("export");
    assert_eq!(first.len(), 1);
    assert_eq!(first, second);

    let text = doc.to_text();
    let parsed = parse_document(&text).expect("parses");
    assert_eq!(parsed, doc);
    assert_eq!(parsed.to_text(), text);
    let reparsed = parsed.regenerate();
    assert_eq!(reparsed.status(ids.big), Some(&FeatureStatus::Ok));
    assert_eq!(reparsed.export_final_xt().expect("export"), first);
}
