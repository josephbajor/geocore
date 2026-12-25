//! Feature kinds against closed-form geometry, plus the facade lineage
//! facts the naming layer relies on.

use kernel::{
    BlockRequest, BooleanBodiesRequest, BooleanOperation, BooleanOutcome, BooleanResult,
    CopyBodyRequest, Frame, JournalEntity, Kernel, LineageView, Point3, Vec3,
};

use super::{assert_cylinder, assert_plane, assert_volume, e, e3, rect};
use crate::{
    BlockSide, BodyRef, BooleanOp, CombineMode, Document, FaceName, FaceRole, FeatureKind,
    FeatureStatus, HoleDepth, NameStep, PatternLayout, Placement, PolygonProfile, Profile,
    RigidMotion,
};

fn plate(doc: &mut Document, size: &str, t: &str) -> crate::FeatureId {
    let half = format!("{size} / 2");
    let neg = format!("-{size} / 2");
    doc.add_feature(
        "plate",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: rect(&neg, &neg, &half, &half),
            distance: e(t),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    )
}

#[test]
fn block_and_cylinder_faces_follow_their_frames() {
    let mut doc = Document::new();
    let block = doc.add_feature(
        "block",
        FeatureKind::Block {
            placement: Placement::world()
                .with_offset(e3("1", "2", "3"))
                .with_rotation(e("30 deg")),
            size: e3("2", "4", "6"),
        },
    );
    let cylinder = doc.add_feature(
        "cylinder",
        FeatureKind::Cylinder {
            placement: Placement::world().with_offset(e3("10", "0", "-1")),
            radius: e("0.5"),
            height: e("3"),
        },
    );
    let model = doc.regenerate();
    assert!(model.is_clean());
    let b = BodyRef::first(block);
    assert_volume(&model, b, 48.0);
    let (s, c) = kcore::math::sincos(core::f64::consts::PI / 6.0);
    let center = Point3::new(1.0, 2.0, 3.0);
    let x = Vec3::new(c, s, 0.0);
    let y = Vec3::new(-s, c, 0.0);
    for (side, normal, half) in [
        (BlockSide::PosX, x, 1.0),
        (BlockSide::NegX, -x, 1.0),
        (BlockSide::PosY, y, 2.0),
        (BlockSide::NegY, -y, 2.0),
        (BlockSide::PosZ, Vec3::new(0.0, 0.0, 1.0), 3.0),
    ] {
        let face = model
            .resolve_face(b, &FaceName::new(block, FaceRole::BlockFace(side)))
            .expect("block face");
        assert_plane(&model, &face, normal, center.dot(normal) + half);
    }
    let cyl = BodyRef::first(cylinder);
    let pi = core::f64::consts::PI;
    assert_volume(&model, cyl, pi * 0.25 * 3.0);
    let side = model
        .resolve_face(cyl, &FaceName::new(cylinder, FaceRole::CylinderSide))
        .expect("side");
    assert_cylinder(&model, &side, (10.0, 0.0), 0.5);
    let top = model
        .resolve_face(cyl, &FaceName::new(cylinder, FaceRole::CapEnd))
        .expect("top");
    assert_plane(&model, &top, Vec3::new(0.0, 0.0, 1.0), 2.0);
}

#[test]
fn negative_extrusion_and_profile_holes_are_named_geometrically() {
    let mut doc = Document::new();
    let p = |x: &str, y: &str| [e(x), e(y)];
    let frame = doc.add_feature(
        "frame",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: Profile::Polygon(PolygonProfile {
                outer: vec![p("0", "0"), p("4", "0"), p("4", "4"), p("0", "4")],
                holes: vec![vec![p("1", "1"), p("1", "3"), p("3", "3"), p("3", "1")]],
            }),
            distance: e("-2"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    let body = BodyRef::first(frame);
    assert_volume(&model, body, (16.0 - 4.0) * 2.0);
    let face = |role| {
        model
            .resolve_face(body, &FaceName::new(frame, role))
            .expect("face")
    };
    assert_plane(
        &model,
        &face(FaceRole::CapStart),
        Vec3::new(0.0, 0.0, 1.0),
        0.0,
    );
    assert_plane(
        &model,
        &face(FaceRole::CapEnd),
        Vec3::new(0.0, 0.0, -1.0),
        2.0,
    );
    // Hole edge 0 runs from (1, 1) to (1, 3); its wall faces into the hole.
    let wall = face(FaceRole::HoleSide { hole: 0, edge: 0 });
    assert_plane(&model, &wall, Vec3::new(1.0, 0.0, 0.0), 1.0);
    let wall = face(FaceRole::HoleSide { hole: 0, edge: 1 });
    assert_plane(&model, &wall, Vec3::new(0.0, -1.0, 0.0), -3.0);
}

#[test]
fn circular_pattern_of_holes_matches_closed_form() {
    let mut doc = Document::new();
    doc.add_parameter("R", "30 mm").expect("param");
    doc.add_parameter("d", "8 mm").expect("param");
    let base = plate(&mut doc, "100 mm", "10 mm");
    let seed = doc.add_feature(
        "seed",
        FeatureKind::Hole {
            target: BodyRef::first(base),
            placement: Placement::world().with_offset(e3("0", "0", "10 mm")),
            position: [e("R"), e("0")],
            diameter: e("d"),
            depth: HoleDepth::ThroughAll,
        },
    );
    let ring = doc.add_feature(
        "ring",
        FeatureKind::Pattern {
            seed,
            target: BodyRef::first(seed),
            layout: PatternLayout::Circular {
                axis_origin: e3("0", "0", "0"),
                axis_direction: e3("0", "0", "1"),
                angle_step: e("90 deg"),
                count: e("4"),
            },
        },
    );
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    let body = BodyRef::first(ring);
    let pi = core::f64::consts::PI;
    assert_volume(
        &model,
        body,
        0.1 * 0.1 * 0.01 - 4.0 * pi * 0.004 * 0.004 * 0.01,
    );
    let wall = FaceName {
        feature: ring,
        instance: 1,
        role: FaceRole::CylinderSide,
        path: Vec::new(),
    };
    let face = model.resolve_face(body, &wall).expect("instance wall");
    let part = model.session().part(model.part_id()).expect("part");
    let crate::geom::Support::Cylinder { axis_point, .. } =
        crate::geom::face_support(&part, &face).expect("support")
    else {
        panic!("cylinder");
    };
    assert!(axis_point.x.abs() < 1e-15 && (axis_point.y - 0.03).abs() < 1e-15);
}

#[test]
fn copy_keeps_the_original_and_move_consumes_it() {
    let mut doc = Document::new();
    let block = doc.add_feature(
        "block",
        FeatureKind::Block {
            placement: Placement::world(),
            size: e3("1", "2", "3"),
        },
    );
    let copy = doc.add_feature(
        "copy",
        FeatureKind::Transform {
            source: BodyRef::first(block),
            motion: RigidMotion::translation(e3("5", "0", "0")),
            keep_original: true,
        },
    );
    let mover = doc.add_feature(
        "move",
        FeatureKind::Transform {
            source: BodyRef::first(copy),
            motion: RigidMotion {
                translation: e3("0", "0", "10"),
                axis: e3("0", "0", "1"),
                angle: e("90 deg"),
            },
            keep_original: false,
        },
    );
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    assert_eq!(
        model.final_bodies(),
        [BodyRef::first(block), BodyRef::first(mover)]
    );
    assert_volume(&model, BodyRef::first(mover), 6.0);
    let top =
        FaceName::new(block, FaceRole::BlockFace(BlockSide::PosX)).with_step(NameStep::Copy(copy));
    let moved = model
        .resolve_face(BodyRef::first(mover), &top)
        .expect("copied name");
    // +X of the copy at x = 5.5 is rotated a quarter turn to +Y at y = 5.5.
    assert_plane(&model, &moved, Vec3::new(0.0, 1.0, 0.0), 5.5);
    let original = FaceName::new(block, FaceRole::BlockFace(BlockSide::PosX));
    assert!(model.resolve_face(BodyRef::first(block), &original).is_ok());
    assert!(
        model
            .resolve_face(BodyRef::first(mover), &original)
            .is_err()
    );
}

#[test]
fn through_slot_splits_the_plate_into_two_outputs() {
    let mut doc = Document::new();
    let base = plate(&mut doc, "4", "1");
    let slot = doc.add_feature(
        "slot",
        FeatureKind::Extrude {
            placement: Placement::world().with_offset(e3("0", "0", "-0.5")),
            profile: rect("-0.5", "-3", "0.5", "3"),
            distance: e("2"),
            mode: CombineMode::Cut(BodyRef::first(base)),
            options: Box::default(),
        },
    );
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    let outputs = [
        BodyRef {
            feature: slot,
            output: 0,
        },
        BodyRef {
            feature: slot,
            output: 1,
        },
    ];
    assert_eq!(model.final_bodies(), outputs);
    for body in outputs {
        assert_volume(&model, body, 1.5 * 4.0);
        let top = model
            .resolve_face(body, &FaceName::new(base, FaceRole::CapEnd))
            .expect("each half keeps the top name");
        assert_plane(&model, &top, Vec3::new(0.0, 0.0, 1.0), 1.0);
    }
    assert!(
        model
            .resolve_final_face(&FaceName::new(base, FaceRole::CapEnd))
            .is_err()
    );
}

#[test]
fn boss_union_adds_the_protruding_cylinder() {
    let mut doc = Document::new();
    let base = plate(&mut doc, "4", "1");
    let boss = doc.add_feature(
        "boss",
        FeatureKind::Cylinder {
            placement: Placement::world().with_offset(e3("0", "0", "0.5")),
            radius: e("0.5"),
            height: e("2"),
        },
    );
    let union = doc.add_feature(
        "union",
        FeatureKind::Boolean {
            op: BooleanOp::Unite,
            target: BodyRef::first(base),
            tool: BodyRef::first(boss),
        },
    );
    let model = doc.regenerate();
    assert_eq!(model.status(union), Some(&FeatureStatus::Ok));
    let body = BodyRef::first(union);
    assert_eq!(model.final_bodies(), [body]);
    let pi = core::f64::consts::PI;
    assert_volume(&model, body, 16.0 + pi * 0.25 * 1.5);
    let top = model
        .resolve_face(body, &FaceName::new(boss, FaceRole::CapEnd))
        .expect("boss top");
    assert_plane(&model, &top, Vec3::new(0.0, 0.0, 1.0), 2.5);
}

/// The facade lineage facts `naming::propagate` documents and relies on.
#[test]
fn facade_lineage_facts() {
    let mut session = Kernel::new().create_session();
    let part = session.create_part();
    let mut edit = session.edit_part(part).expect("edit");
    let a = edit
        .create_block(BlockRequest::new(Frame::world(), [2.0, 2.0, 2.0]))
        .expect("block")
        .into_result()
        .expect("block");
    assert_eq!(a.journal().lineage_count(), 0);
    let copy = edit
        .copy_body_rigid(CopyBodyRequest::new(a.body(), Frame::world()))
        .expect("copy")
        .into_result()
        .expect("copy");
    assert_eq!(
        copy.journal().lineage_count(),
        copy.journal().mutation_count()
    );
    let b = edit
        .create_block(BlockRequest::new(
            Frame::world().with_origin(Point3::new(1.0, 0.5, 0.5)),
            [2.0, 2.0, 2.0],
        ))
        .expect("block")
        .into_result()
        .expect("block");
    let outcome = edit
        .boolean_bodies(BooleanBodiesRequest::new(
            BooleanOperation::Unite,
            a.body(),
            b.body(),
        ))
        .expect("boolean")
        .into_result()
        .expect("boolean");
    let BooleanOutcome::Success(BooleanResult::Created(created)) = outcome else {
        panic!("overlapping blocks unite");
    };
    let part = edit.as_part();
    let faces: Vec<_> = part
        .body(created.bodies()[0].clone())
        .expect("body")
        .faces()
        .expect("faces")
        .collect();
    for face in faces {
        assert!(created.journal().lineage().any(|event| matches!(
            event,
            LineageView::DerivedFrom { derived: JournalEntity::Face(f), source: JournalEntity::Face(_) }
                if f == face
        )));
    }
}

#[test]
fn blind_hole_and_extruded_boss_match_closed_form() {
    let mut doc = Document::new();
    doc.add_parameter("depth", "0.4").expect("param");
    let base = plate(&mut doc, "4", "1");
    let pocket = doc.add_feature(
        "pocket",
        FeatureKind::Hole {
            target: BodyRef::first(base),
            placement: Placement::world().with_offset(e3("0", "0", "1")),
            position: [e("1"), e("1")],
            diameter: e("1"),
            depth: HoleDepth::Blind(e("depth")),
        },
    );
    let other = plate(&mut doc, "4", "1");
    let boss = doc.add_feature(
        "boss",
        FeatureKind::Extrude {
            placement: Placement::world().with_offset(e3("0", "0", "0.5")),
            profile: rect("-1", "-1", "1", "1"),
            distance: e("1.5"),
            mode: CombineMode::Add(BodyRef::first(other)),
            options: Box::default(),
        },
    );
    // Drilling the stepped union: refused by the certified pipelines, built
    // by the general engine (the default strategy).
    let boss_pocket = doc.add_feature(
        "boss pocket",
        FeatureKind::Hole {
            target: BodyRef::first(boss),
            placement: Placement::world().with_offset(e3("0", "0", "2")),
            position: [e("0"), e("0")],
            diameter: e("1"),
            depth: HoleDepth::Blind(e("depth")),
        },
    );
    let model = doc.regenerate();
    assert_eq!(model.status(pocket), Some(&FeatureStatus::Ok));
    assert_eq!(model.status(boss), Some(&FeatureStatus::Ok));
    assert_eq!(model.status(boss_pocket), Some(&FeatureStatus::Ok));
    let pi = core::f64::consts::PI;
    let body = BodyRef::first(pocket);
    assert_volume(&model, body, 16.0 - pi * 0.25 * 0.4);
    let floor = model
        .resolve_face(body, &FaceName::new(pocket, FaceRole::CapEnd))
        .expect("hole floor");
    assert_plane(&model, &floor, Vec3::new(0.0, 0.0, 1.0), 0.6);
    let wall = model
        .resolve_face(body, &FaceName::new(pocket, FaceRole::CylinderSide))
        .expect("hole wall");
    assert_cylinder(&model, &wall, (1.0, 1.0), 0.5);
    // The boss union was consumed by its pocket and deleted.
    assert!(matches!(
        model.measure(BodyRef::first(boss)),
        Err(crate::QueryError::NotLive(_))
    ));
    let boss_body = BodyRef::first(boss_pocket);
    assert_volume(&model, boss_body, 16.0 + 4.0 - pi * 0.25 * 0.4);
    let boss_top = model
        .resolve_face(boss_body, &FaceName::new(boss, FaceRole::CapEnd))
        .expect("boss top");
    assert_plane(&model, &boss_top, Vec3::new(0.0, 0.0, 1.0), 2.0);
    assert_eq!(model.final_bodies(), [body, boss_body]);
}

#[test]
fn split_face_pieces_still_define_a_placement_plane() {
    let mut doc = Document::new();
    let base = plate(&mut doc, "4", "1");
    // A notch at the plate edge: the facade's planar pipeline partitions
    // the top cap into several coplanar result faces.
    let notch = doc.add_feature(
        "notch",
        FeatureKind::Extrude {
            placement: Placement::world().with_offset(e3("0", "0", "-1")),
            profile: rect("1", "-1", "3", "0"),
            distance: e("3"),
            mode: CombineMode::Cut(BodyRef::first(base)),
            options: Box::default(),
        },
    );
    let top = FaceName::new(base, FaceRole::CapEnd);
    let post = doc.add_feature(
        "post",
        FeatureKind::Cylinder {
            placement: Placement::on(crate::PlacementBase::OnFace(crate::FaceRef {
                body: BodyRef::first(notch),
                face: top.clone(),
            }))
            .with_offset(e3("0.5", "0.5", "0")),
            radius: e("0.25"),
            height: e("2"),
        },
    );
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    let notched = BodyRef::first(notch);
    assert_volume(&model, notched, 16.0 - 1.0);
    let pieces = model.resolve_face_pieces(notched, &top).expect("pieces");
    assert!(!pieces.is_empty());
    for piece in &pieces {
        assert_plane(&model, piece, Vec3::new(0.0, 0.0, 1.0), 1.0);
    }
    if pieces.len() > 1 {
        assert!(model.resolve_face(notched, &top).is_err());
    }
    let cyl = BodyRef::first(post);
    let base_cap = model
        .resolve_face(cyl, &FaceName::new(post, FaceRole::CapStart))
        .expect("post base");
    assert_plane(&model, &base_cap, Vec3::new(0.0, 0.0, -1.0), -1.0);
    let side = model
        .resolve_face(cyl, &FaceName::new(post, FaceRole::CylinderSide))
        .expect("post side");
    assert_cylinder(&model, &side, (0.5, 0.5), 0.25);
}
