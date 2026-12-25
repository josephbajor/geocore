//! Faces taken off a body: what is left is the body without the feature that
//! made them, by closed form, and its faces keep their names.

use kernel::LocalOpRefusal;

use super::blends::{all_named, fillet, fillet_area, params};
use super::{assert_round_trip, assert_sound, assert_volume, e, e3, plate_in, rect, tilted};
use crate::{
    BodyRef, CombineMode, Document, EdgeRef, FaceName, FaceRole, FeatureFailure, FeatureId,
    FeatureKind, FeatureStatus, HoleDepth, LocalOpReason, NameError, NameStep, Placement,
    RegenResult, RigidMotion,
};

const PI: f64 = core::f64::consts::PI;

/// Length, width and thickness of the plate; radius of the bore and of the
/// fillet; depth of the pocket and height of the boss.
const SIZES: [[f64; 7]; 3] = [
    [0.12, 0.06, 0.01, 0.005, 0.004, 0.004, 0.006],
    [0.15, 0.08, 0.02, 0.008, 0.002, 0.015, 0.001],
    [0.1, 0.05, 0.005, 0.002, 0.006, 0.001, 0.02],
];

fn sized(doc: &mut Document, size: [f64; 7]) {
    let names = ["L", "W", "T", "r", "f", "d", "h"];
    let values: Vec<_> = names.into_iter().zip(size).collect();
    params(doc, &values);
}

/// The rectangle from height `z` over `h`.
fn bar(
    placement: &Placement,
    z: &str,
    [x0, y0, x1, y1]: [&str; 4],
    h: &str,
    mode: CombineMode,
) -> FeatureKind {
    FeatureKind::Extrude {
        placement: placement.clone().with_offset(e3("0", "0", z)),
        profile: rect(x0, y0, x1, y1),
        distance: e(h),
        mode,
        options: Box::default(),
    }
}

/// A plate with a bore, a pocket, a boss and a fillet, in that order.
fn part(placement: &Placement) -> (Document, FeatureId, [FeatureId; 4]) {
    let mut doc = Document::new();
    sized(&mut doc, SIZES[0]);
    let plate = plate_in(&mut doc, placement);
    let bore = doc.add_feature(
        "bore",
        FeatureKind::Hole {
            target: BodyRef::first(plate),
            placement: placement.clone().with_offset(e3("0", "0", "T")),
            position: [e("0.015"), e("0.025")],
            diameter: e("2 * r"),
            depth: HoleDepth::ThroughAll,
        },
    );
    let mode = CombineMode::Cut(BodyRef::first(bore));
    let area = ["0.03", "0.02", "0.05", "0.03"];
    let pocket = doc.add_feature("pocket", bar(placement, "T - d", area, "d", mode));
    let mode = CombineMode::Add(BodyRef::first(pocket));
    let area = ["0.06", "0.02", "0.08", "0.03"];
    let boss = doc.add_feature("boss", bar(placement, "T", area, "h", mode));
    let side = |i| FaceName::new(plate, FaceRole::Side(i));
    let edge = EdgeRef::between(side(0), side(1));
    let round = doc.add_feature("round", fillet(BodyRef::first(boss), vec![edge], "f"));
    (doc, plate, [bore, pocket, boss, round])
}

fn delete(target: FeatureId, faces: Vec<FaceName>) -> FeatureKind {
    FeatureKind::DeleteFaces {
        target: BodyRef::first(target),
        faces,
    }
}

fn faces_of(model: &RegenResult, body: FeatureId, maker: FeatureId) -> Vec<FaceName> {
    let mut names = all_named(model, BodyRef::first(body));
    names.retain(|name| name.feature == maker);
    names
}

#[test]
fn a_hole_a_pocket_a_boss_and_a_fillet_are_taken_off() {
    for placement in [Placement::world(), tilted()] {
        let (mut doc, _, features) = part(&placement);
        let last = features[3];
        let whole = doc.regenerate();
        assert_sound(&whole);
        let before = all_named(&whole, BodyRef::first(last));
        for (which, count) in [(0, 1), (1, 5), (2, 5), (3, 1)] {
            let gone = faces_of(&whole, last, features[which]);
            assert_eq!(gone.len(), count, "{gone:?}");
            let bare = doc.add_feature("bare", delete(last, gone.clone()));
            assert_round_trip(&doc);
            let mut kept = before.clone();
            kept.retain(|name| !gone.contains(name));
            for size @ [l, w, t, r, f, d, h] in SIZES {
                sized(&mut doc, size);
                let model = doc.regenerate();
                assert_sound(&model);
                let mut parts = [
                    -PI * r * r * t,
                    -0.02 * 0.01 * d,
                    0.02 * 0.01 * h,
                    -fillet_area(f) * t,
                ];
                parts[which] = 0.0;
                let volume = l * w * t + parts.iter().sum::<f64>();
                assert_volume(&model, BodyRef::first(bare), volume);
                assert_eq!(all_named(&model, BodyRef::first(bare)), kept);
            }
            doc.remove_feature(bare).expect("nothing uses it");
        }
    }
}

/// A slot across the plate cuts its top in two, a deletion makes it one
/// again, under the name it had. With the pieces named by position it keeps
/// the first one's.
#[test]
fn the_pieces_of_a_face_grow_together() {
    use crate::PieceNames::{ByPosition, BySource};
    for (placement, rule) in [
        (Placement::world(), BySource),
        (tilted(), BySource),
        (Placement::world(), ByPosition),
    ] {
        let mut doc = Document::new();
        doc.set_piece_names(rule);
        sized(&mut doc, SIZES[0]);
        params(&mut doc, &[("x", 0.03)]);
        let plate = plate_in(&mut doc, &placement);
        let mode = CombineMode::Cut(BodyRef::first(plate));
        let across = ["x", "-0.01", "x + 0.01", "W + 0.01"];
        let slot = doc.add_feature("slot", bar(&placement, "T / 2", across, "T", mode));
        let model = doc.regenerate();
        let gone = faces_of(&model, slot, slot);
        assert_eq!(gone.len(), 3);
        let bare = doc.add_feature("bare", delete(slot, gone));
        for (x, size) in [0.03, 0.05, 0.02].into_iter().zip(SIZES) {
            sized(&mut doc, size);
            params(&mut doc, &[("x", x)]);
            let model = doc.regenerate();
            assert_sound(&model);
            let [l, w, t, ..] = size;
            assert_volume(&model, BodyRef::first(bare), l * w * t);
            let roles = [FaceRole::CapStart, FaceRole::CapEnd];
            let roles = roles.into_iter().chain((0..4).map(FaceRole::Side));
            let mut expected: Vec<_> = roles.map(|role| FaceName::new(plate, role)).collect();
            expected.sort();
            if rule == ByPosition {
                let top = expected.iter_mut().find(|n| n.role == FaceRole::CapEnd);
                top.expect("a top").path.push(NameStep::Split(0));
            }
            assert_eq!(all_named(&model, BodyRef::first(bare)), expected);
        }
    }
}

/// A later feature on a deleted face fails and says which face it misses,
/// and so does everything on its result; the rest regenerates.
#[test]
fn a_reference_to_a_deleted_face_names_it() {
    let (mut doc, _, [bore, _, _, last]) = part(&Placement::world());
    let wall = FaceName::new(bore, FaceRole::CylinderSide);
    let bare = doc.add_feature("bare", delete(last, vec![wall.clone()]));
    let moved = doc.add_feature(
        "moved",
        FeatureKind::MoveFaces {
            target: BodyRef::first(bare),
            faces: vec![wall.clone()],
            motion: RigidMotion::translation(e3("0.001", "0", "0")),
        },
    );
    let copied = |target| FeatureKind::Transform {
        source: BodyRef::first(target),
        motion: RigidMotion::translation(e3("1", "0", "0")),
        keep_original: true,
    };
    let dependent = doc.add_feature("dependent", copied(moved));
    let aside = doc.add_feature(
        "aside",
        FeatureKind::Block {
            placement: Placement::world(),
            size: e3("1", "1", "1"),
        },
    );
    let model = doc.regenerate();
    let failed = FeatureFailure::FaceUnresolved {
        index: 0,
        face: Box::new(wall.clone()),
        error: NameError::Dangling(wall.to_string()),
    };
    match model.status(moved) {
        Some(FeatureStatus::Failed(found)) => {
            assert_eq!(format!("{found:?}"), format!("{failed:?}"));
        }
        other => panic!("{other:?}"),
    }
    assert!(matches!(
        model.status(dependent),
        Some(FeatureStatus::Skipped { .. })
    ));
    for built in [bare, aside] {
        assert!(matches!(model.status(built), Some(FeatureStatus::Ok)));
    }
    // With the deletion suppressed the face is there again.
    doc.set_suppressed(bare, true).expect("there");
    assert!(doc.regenerate().is_clean());
}

/// The facade's refusals of a deletion, by type, with the face they name;
/// only what depends on it is held up.
#[test]
fn refused_deletions_fail_alone() {
    for placement in [Placement::world(), tilted()] {
        let (mut doc, _, [_, pocket, _, last]) = part(&placement);
        let whole = doc.regenerate();
        let walls = faces_of(&whole, last, pocket);
        let floor = (walls.iter())
            .find(|name| !matches!(name.role, FaceRole::Side(_)))
            .expect("a floor");
        let all = all_named(&whole, BodyRef::first(last));
        let absent = FaceName::new(last, FaceRole::Blend(7));
        let copied = |target| FeatureKind::Transform {
            source: BodyRef::first(target),
            motion: RigidMotion::translation(e3("1", "0", "0")),
            keep_original: true,
        };
        for (faces, expected) in [
            (
                vec![floor.clone()],
                Some((LocalOpReason::GapNotClosed, Some(floor))),
            ),
            (all, Some((LocalOpReason::NothingLeft, None))),
            (
                vec![floor.clone(), floor.clone()],
                Some((LocalOpReason::DuplicateFace, Some(floor))),
            ),
            (vec![absent.clone()], None),
        ] {
            let bare = doc.add_feature("bare", delete(last, faces));
            let dependent = doc.add_feature("dependent", copied(bare));
            let aside = doc.add_feature(
                "aside",
                FeatureKind::Block {
                    placement: Placement::world(),
                    size: e3("1", "1", "1"),
                },
            );
            assert_round_trip(&doc);
            let model = doc.regenerate();
            match (model.status(bare), expected) {
                (
                    Some(FeatureStatus::Failed(FeatureFailure::LocalOpRefused {
                        reason,
                        face,
                        ..
                    })),
                    Some((why, named)),
                ) => assert_eq!((*reason, face.as_deref()), (why, named)),
                (
                    Some(FeatureStatus::Failed(FeatureFailure::FaceUnresolved { face, .. })),
                    None,
                ) => assert_eq!(**face, absent),
                (other, expected) => panic!("{other:?}, expected {expected:?}"),
            }
            assert!(matches!(
                model.status(dependent),
                Some(FeatureStatus::Skipped { .. })
            ));
            assert!(matches!(model.status(aside), Some(FeatureStatus::Ok)));
            for added in [aside, dependent, bare] {
                doc.remove_feature(added).expect("unused");
            }
        }
        // No solid is known here whose gap closes in two ways: the reason is
        // pinned at the translation.
        let part = whole.session().part(whole.part_id()).expect("part");
        let id = whole.body(BodyRef::first(last)).expect("live");
        let face = part
            .body(id)
            .expect("body")
            .faces()
            .expect("faces")
            .next()
            .expect("a face");
        let refusal = LocalOpRefusal::GapAmbiguous { face: face.clone() };
        assert_eq!(
            LocalOpReason::of(&refusal),
            (LocalOpReason::GapAmbiguous, Some(&face), None)
        );
    }
}
