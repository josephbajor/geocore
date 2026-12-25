//! What chains of random operations, built as features, found in this layer
//! (`examples/parametric-part/examples/chain_features`), cut down to parts
//! with volumes in closed form.

use super::blends::{chamfer, params};
use super::{
    assert_measured_volume, assert_round_trip, assert_sound, assert_volume, e, e3, plate_in, poly,
    rect,
};
use crate::{
    BodyRef, BooleanOp, CombineMode, Document, EdgeRef, EdgeRefError, FaceName, FaceRole,
    FeatureFailure, FeatureId, FeatureKind, FeatureStatus, HoleDepth, NameStep, PieceNames,
    Placement, PlacementBase, Regenerator, RigidMotion, ShellReason,
};

const PI: f64 = core::f64::consts::PI;

/// Along a horizontal direction from a point.
fn towards(origin: [&str; 3], x: &str, y: &str) -> Placement {
    let [a, b, c] = origin;
    Placement::on(PlacementBase::Explicit {
        origin: e3(a, b, c),
        normal: e3(x, y, "0"),
        x_dir: e3("0", "0", "1"),
    })
}

fn subtract(doc: &mut Document, target: FeatureId, tool: FeatureKind) -> [FeatureId; 2] {
    let tool = doc.add_feature("tool", tool);
    let kind = FeatureKind::Boolean {
        op: BooleanOp::Subtract,
        target: BodyRef::first(target),
        tool: BodyRef::first(tool),
    };
    [tool, doc.add_feature("subtract", kind)]
}

/// Seed 3089: a hexagonal prism, a square channel between two of its flats
/// and a hole across the channel between two others. The hole is left in two
/// tubes that have no vertices and no known parameter domain, so there was
/// nothing to number them by.
#[test]
fn a_hole_across_a_channel_in_a_hexagonal_prism() {
    let mut doc = Document::new();
    params(&mut doc, &[("R", 0.04), ("s", 0.0044), ("r", 0.0018)]);
    let half = "R * sqrt(3) / 2";
    let low = format!("-{half}");
    let hexagon = poly(&[
        ("R", "0"),
        ("R / 2", half),
        ("-R / 2", half),
        ("-R", "0"),
        ("-R / 2", &low),
        ("R / 2", &low),
    ]);
    let prism = doc.add_feature(
        "prism",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: hexagon,
            distance: e("0.01"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    let channel = FeatureKind::Block {
        placement: towards(["0", "0", "0.005"], "sqrt(3) / 2", "0.5"),
        size: [e("s"), e("s"), e("3 * R")],
    };
    let [_, channel] = subtract(&mut doc, prism, channel);
    let hole = FeatureKind::Cylinder {
        placement: towards(
            ["1.5 * R * sqrt(3) / 2", "-1.5 * R / 2", "0.0051"],
            "-sqrt(3) / 2",
            "0.5",
        ),
        radius: e("r"),
        height: e("3 * R"),
    };
    let [tool, hole] = subtract(&mut doc, channel, hole);
    // Its depth is the extent of the body, tubes included.
    let through = doc.add_feature(
        "through",
        FeatureKind::Hole {
            target: BodyRef::first(hole),
            placement: Placement::world().with_offset(e3("0", "0", "0.01")),
            position: [e("0"), e("R / 2")],
            diameter: e("2 * r"),
            depth: HoleDepth::ThroughAll,
        },
    );
    let mut kept = Regenerator::new();
    for rule in PieceNames::ALL {
        doc.set_piece_names(rule);
        for (radius, side, r) in [(0.04, 0.0044, 0.0018), (0.03, 0.005, 0.002)] {
            params(&mut doc, &[("R", radius), ("s", side), ("r", r)]);
            assert_round_trip(&doc);
            let model = doc.regenerate();
            assert_sound(&model);
            // The channel is higher than the hole and crosses it at 60 deg.
            let across = radius * 3.0f64.sqrt();
            let expected = 1.5 * radius * across * 0.01
                - side * side * across
                - PI * r * r * (across - side / 0.75f64.sqrt() + 0.01);
            assert_measured_volume(&model, BodyRef::first(through), expected);
            let tube = FaceName::new(tool, FaceRole::CylinderSide);
            let names = model.face_names(BodyRef::first(through)).expect("live");
            assert_eq!(names.resolve_pieces(&tube).len(), 2);
            assert_eq!(names.unnamed_count(), 0);
            // Each has a place by its rims: on the axis of the hole, on a
            // flat or on a wall of the channel.
            let part = model.session().part(model.part_id()).expect("part");
            let mut places: Vec<f64> = (names.resolve_pieces(&tube).iter())
                .map(|face| {
                    let [x, y, z] = crate::geom::face_sort_key(&part, face).expect("placed");
                    assert!((0.5 * x + 0.75f64.sqrt() * y).abs() < 1e-12 && z > 0.0);
                    0.5 * y - 0.75f64.sqrt() * x
                })
                .collect();
            places.sort_by(f64::total_cmp);
            let wall = side / 2.0 / 0.75f64.sqrt();
            for (place, expected) in places.iter().zip([-wall, across / 2.0]) {
                assert!((place - expected).abs() < 1e-12, "{places:?}");
            }
            assert!(names.duplicated().is_empty());
            let again = kept.regenerate(&doc);
            assert_eq!(
                again
                    .face_names(BodyRef::first(through))
                    .expect("live")
                    .entries()
                    .iter()
                    .map(|e| &e.1)
                    .collect::<Vec<_>>(),
                names.entries().iter().map(|e| &e.1).collect::<Vec<_>>()
            );
        }
    }
}

/// Seeds 2633 and 2496: an edge recorded on one piece of a face is found on
/// the whole face when nothing cuts that any more.
///
/// A slot across the top at `a` leaves two strips; the chamfer is on the
/// front edge of one of them. Pushed up out of the plate it leaves the top
/// whole.
#[test]
fn an_edge_of_a_piece_is_found_when_the_face_is_whole_again() {
    let plate_volume = 0.1 * 0.05 * 0.01;
    // A chamfer of 1 mm along `length`.
    let chamfered = |length: f64| 0.5 * 0.001 * 0.001 * length;
    for rule in PieceNames::ALL {
        let mut doc = Document::new();
        doc.set_piece_names(rule);
        params(
            &mut doc,
            &[("L", 0.1), ("W", 0.05), ("T", 0.01), ("up", 0.0)],
        );
        let world = Placement::world();
        let plate = plate_in(&mut doc, &world);
        let slot = doc.add_feature(
            "slot",
            FeatureKind::Extrude {
                placement: world.with_offset(e3("0", "0", "T / 2 + up")),
                profile: rect("0.03", "-0.01", "0.035", "W + 0.01"),
                distance: e("T"),
                mode: CombineMode::Cut(BodyRef::first(plate)),
                options: Box::default(),
            },
        );
        let top = FaceName::new(plate, FaceRole::CapEnd);
        let side = |i| FaceName::new(plate, FaceRole::Side(i));
        let body = BodyRef::first(slot);
        let front = |piece: &FaceName| EdgeRef::between(piece.clone(), side(0));
        let model = doc.regenerate();
        let pieces: Vec<FaceName> = (model.face_names(body).expect("live").entries().iter())
            .filter_map(|(_, name)| name.clone())
            .filter(|name| name.is_piece_of(&top))
            .collect();
        assert_eq!(pieces.len(), 2);
        params(&mut doc, &[("up", 0.02)]);
        let whole = doc.regenerate();
        params(&mut doc, &[("up", 0.0)]);
        for piece in &pieces {
            // One of several edges, counted on the piece, is not known on
            // the whole face.
            let counted = EdgeRef::nth(piece.clone(), side(0), 0);
            assert!(model.resolve_edge_ref(body, &counted).is_ok());
            assert!(whole.resolve_edge_ref(body, &counted).is_err());
            let mut doc = doc.clone();
            let edge = doc.add_feature("edge", chamfer(body, vec![front(piece)], "0.001"));
            let mut both: Vec<EdgeRef> = pieces.iter().map(front).collect();
            // One more, on the bottom, which keeps its place in the list.
            let bottom = FaceName::new(plate, FaceRole::CapStart);
            both.push(EdgeRef::between(bottom, side(2)));
            let all = doc.add_feature("all", chamfer(BodyRef::first(edge), both, "0.001"));
            doc.set_suppressed(all, true).expect("there");
            let first = *piece == top.with_step(NameStep::Split(0));
            let by_name = rule == PieceNames::BySource;
            let mut kept = Regenerator::new();
            for up in [0.0, 0.02, 0.0] {
                params(&mut doc, &[("up", up)]);
                let model = doc.regenerate();
                let again = kept.regenerate(&doc);
                assert_eq!(again.records(), model.records());
                let after = BodyRef::first(edge);
                if up == 0.0 {
                    assert_sound(&model);
                    let cut = plate_volume - 0.005 * 0.005 * 0.05;
                    let volume = model.measure(after).expect("measured").volume;
                    let lengths = [0.03, 0.065].map(|l| cut - chamfered(l));
                    assert!(lengths.iter().any(|v| (v - volume).abs() < 1e-14));
                } else if by_name || first {
                    assert_sound(&model);
                    assert_volume(&model, after, plate_volume - chamfered(0.1));
                } else {
                    // The second piece by position: which part of the whole
                    // face it was is not known, nor that it is there at all.
                    let status = model.status(edge);
                    let Some(FeatureStatus::Failed(FeatureFailure::EdgeUnresolved {
                        error, ..
                    })) = status
                    else {
                        panic!("{status:?}");
                    };
                    assert_eq!(error.as_ref(), &EdgeRefError::NoSuchFace(piece.clone()));
                }
            }
            // Both edges at once: they become one.
            doc.set_suppressed(edge, true).expect("there");
            doc.set_suppressed(all, false).expect("there");
            params(&mut doc, &[("up", 0.02)]);
            let model = doc.regenerate();
            if by_name {
                assert_sound(&model);
                let after = BodyRef::first(all);
                assert_volume(&model, after, plate_volume - 2.0 * chamfered(0.1));
                for (i, there) in [(0, true), (1, false), (2, true)] {
                    let face = FaceName::new(all, FaceRole::Blend(i));
                    assert_eq!(model.resolve_face(after, &face).is_ok(), there);
                }
            }
        }
    }
}

/// The face that is left may be the other piece: with the slot past the
/// plate's end, or as a step cut off that end, the right strip is gone. Its
/// edge is not found, and that of the left strip still is.
#[test]
fn an_edge_of_a_piece_that_is_gone_is_not_found_on_the_other() {
    let mut doc = Document::new();
    params(
        &mut doc,
        &[
            ("L", 0.1),
            ("W", 0.05),
            ("T", 0.01),
            ("a", 0.07),
            ("w", 0.005),
        ],
    );
    let world = Placement::world();
    let plate = plate_in(&mut doc, &world);
    let slot = doc.add_feature(
        "slot",
        FeatureKind::Extrude {
            placement: world.with_offset(e3("0", "0", "T / 2")),
            profile: rect("a", "-0.01", "a + w", "W + 0.01"),
            distance: e("T"),
            mode: CombineMode::Cut(BodyRef::first(plate)),
            options: Box::default(),
        },
    );
    let top = FaceName::new(plate, FaceRole::CapEnd);
    let side = |i| FaceName::new(plate, FaceRole::Side(i));
    let strip = |i| top.with_step(NameStep::Beside(vec![side(i)]));
    for (i, there) in [(1, false), (3, true)] {
        let mut doc = doc.clone();
        let front = EdgeRef::between(strip(i), side(0));
        let edge = doc.add_feature("edge", chamfer(BodyRef::first(slot), vec![front], "0.001"));
        assert_sound(&doc.regenerate());
        params(&mut doc, &[("w", 0.05)]);
        let model = doc.regenerate();
        assert_eq!(model.status(edge) == Some(&FeatureStatus::Ok), there);
        if there {
            let step = 0.05 * (0.1 * 0.01 - 0.03 * 0.005);
            assert_volume(&model, BodyRef::first(edge), step - 0.5e-6 * 0.07);
        }
    }
}

/// Faces listed by the names of their pieces are listed once when they are
/// whole; by different distances they are refused.
#[test]
fn pieces_listed_together_are_one_face_when_it_is_whole() {
    let mut doc = Document::new();
    params(
        &mut doc,
        &[
            ("L", 0.1),
            ("W", 0.05),
            ("T", 0.01),
            ("up", 0.0),
            ("d", 0.0),
        ],
    );
    let world = Placement::world();
    let plate = plate_in(&mut doc, &world);
    let slot = doc.add_feature(
        "slot",
        FeatureKind::Extrude {
            placement: world.with_offset(e3("0", "0", "T / 2 + up")),
            profile: rect("0.03", "-0.01", "0.035", "W + 0.01"),
            distance: e("T"),
            mode: CombineMode::Cut(BodyRef::first(plate)),
            options: Box::default(),
        },
    );
    let top = FaceName::new(plate, FaceRole::CapEnd);
    let strips = [1, 3].map(|i| {
        let side = FaceName::new(plate, FaceRole::Side(i));
        top.with_step(NameStep::Beside(vec![side]))
    });
    let distances = [e("0.001"), e("0.001 + d")];
    let raised = doc.add_feature(
        "raised",
        FeatureKind::OffsetFaces {
            target: BodyRef::first(slot),
            faces: strips.iter().cloned().zip(distances).collect(),
        },
    );
    let moved = doc.add_feature(
        "moved",
        FeatureKind::MoveFaces {
            target: BodyRef::first(raised),
            faces: strips.to_vec(),
            motion: RigidMotion::translation(e3("0", "0", "0.002")),
        },
    );
    let body = BodyRef::first(moved);
    let model = doc.regenerate();
    assert_sound(&model);
    let slot_area = 0.005 * 0.05;
    assert_volume(&model, body, 0.005 * 0.013 - slot_area * 0.008);
    params(&mut doc, &[("up", 0.02)]);
    let model = doc.regenerate();
    assert_sound(&model);
    assert_volume(&model, body, 0.005 * 0.013);
    params(&mut doc, &[("d", 0.001)]);
    let model = doc.regenerate();
    assert!(matches!(
        model.status(raised),
        Some(FeatureStatus::Failed(FeatureFailure::ShellRefused {
            reason: ShellReason::DuplicateFace,
            ..
        }))
    ));
}
