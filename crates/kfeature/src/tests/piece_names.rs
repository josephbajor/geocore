//! What pieces of split faces are called and in which order bodies come
//! out, while cuts move, change places, appear and vanish.
//!
//! The oracle is where a piece is: the corner of the plate it must reach.

use kernel::Point3;

use super::blends::{all_named, params};
use super::{assert_round_trip, assert_sound, assert_volume, e, e3, plate_in, poly, rect, tilted};
use crate::geom::face_vertex_positions;
use crate::{
    BodyRef, CombineMode, Document, FaceName, FaceRole, FeatureId, FeatureKind, NameStep,
    PieceNames, Placement, Profile, RegenResult,
};

const PI: f64 = core::f64::consts::PI;

fn cut(
    target: FeatureId,
    placement: &Placement,
    z: &str,
    profile: Profile,
    h: &str,
) -> FeatureKind {
    FeatureKind::Extrude {
        placement: placement.clone().with_offset(e3("0", "0", z)),
        profile,
        distance: e(h),
        mode: CombineMode::Cut(BodyRef::first(target)),
        options: Box::default(),
    }
}

/// A slot of width 5 mm across the plate from `x` on, half its depth.
fn slot(target: FeatureId, placement: &Placement, x: &str) -> FeatureKind {
    let area = rect(x, "-0.01", &format!("{x} + 0.005"), "W + 0.01");
    cut(target, placement, "T / 2", area, "T")
}

/// Whether the one face called `name` reaches the point.
fn reaches(model: &RegenResult, body: FeatureId, name: &FaceName, point: Point3) -> bool {
    let face = model
        .resolve_face(BodyRef::first(body), name)
        .expect("named");
    let part = model.session().part(model.part_id()).expect("part");
    let corners = face_vertex_positions(&part, &face).expect("corners");
    corners.iter().any(|&corner| (corner - point).norm() < 1e-9)
}

fn beside(face: &FaceName, neighbour: FaceName) -> FaceName {
    face.with_step(NameStep::Beside(vec![neighbour]))
}

/// The first renumbering: two slots cut the top into strips. They move,
/// change places and are switched on and off; the strips at the ends keep
/// their names. Numbered by position they do not.
#[test]
fn strips_keep_their_names_while_slots_come_and_go() {
    // Slots by their position, `None` for a suppressed one.
    let states = [
        [Some(0.03), None],
        [Some(0.03), Some(0.07)],
        [Some(0.05), Some(0.02)],
        [None, Some(0.02)],
        [Some(0.09), Some(0.08)],
    ];
    for placement in [Placement::world(), tilted()] {
        let mut doc = Document::new();
        params(
            &mut doc,
            &[
                ("L", 0.1),
                ("W", 0.05),
                ("T", 0.01),
                ("a", 0.03),
                ("b", 0.07),
            ],
        );
        let plate = plate_in(&mut doc, &placement);
        let first = doc.add_feature("first", slot(plate, &placement, "a"));
        let second = doc.add_feature("second", slot(first, &placement, "b"));
        assert_round_trip(&doc);
        let top = FaceName::new(plate, FaceRole::CapEnd);
        let side = |i| FaceName::new(plate, FaceRole::Side(i));
        // Beside the planes at x = L and at x = 0.
        let (right, left) = (beside(&top, side(1)), beside(&top, side(3)));
        let frame = doc.regenerate().placement_frame(&placement).expect("frame");
        let corner = |x: f64| frame.point_at(x, 0.0, 0.01);
        let mut numbers = Vec::new();
        for state in states {
            let mut there = 0.0;
            for ((id, name), at) in [(first, "a"), (second, "b")].into_iter().zip(state) {
                doc.set_suppressed(id, at.is_none()).expect("there");
                if let Some(at) = at {
                    params(&mut doc, &[(name, at)]);
                    there += 1.0;
                }
            }
            doc.set_piece_names(PieceNames::BySource);
            let model = doc.regenerate();
            assert_sound(&model);
            assert_volume(
                &model,
                BodyRef::first(second),
                0.05 * 0.01 * (0.1 - there * 0.0025),
            );
            assert!(reaches(&model, second, &right, corner(0.1)), "{state:?}");
            assert!(reaches(&model, second, &left, corner(0.0)), "{state:?}");
            let pieces = model.face_names(BodyRef::first(second)).expect("live");
            assert_eq!(pieces.resolve_pieces(&top).len() as f64, there + 1.0);

            doc.set_piece_names(PieceNames::ByPosition);
            let model = doc.regenerate();
            let names = all_named(&model, BodyRef::first(second));
            let strips = names.into_iter().filter(|name| name.is_piece_of(&top));
            let right: Vec<_> = strips
                .filter(|name| reaches(&model, second, name, corner(0.1)))
                .collect();
            numbers.extend(right);
        }
        numbers.dedup();
        assert!(numbers.len() > 1, "{numbers:?}");
    }
}

/// The second renumbering: a sloping cut leaves a lower and an upper body.
/// Which has the smaller centroid depends on the slope; which is which does
/// not.
#[test]
fn bodies_keep_their_order_while_their_centroids_trade_places() {
    for placement in [Placement::world(), tilted()] {
        let mut doc = Document::new();
        params(
            &mut doc,
            &[("L", 0.1), ("W", 0.05), ("T", 0.01), ("s", 0.01)],
        );
        let plate = plate_in(&mut doc, &placement);
        let band = poly(&[
            ("-0.1", "0.02 - 3 * s"),
            ("0.2", "0.02 + 3 * s"),
            ("0.2", "0.025 + 3 * s"),
            ("-0.1", "0.025 - 3 * s"),
        ]);
        let split = doc.add_feature("split", cut(plate, &placement, "-T", band, "3 * T"));
        let bodies = [0, 1].map(|output| BodyRef {
            feature: split,
            output,
        });
        let mut first = Vec::new();
        for s in [0.005, -0.005, 0.003, -0.002] {
            params(&mut doc, &[("s", s)]);
            // At mid-length the band is at 0.02, whatever its slope.
            let areas = [0.1 * 0.02, 0.1 * 0.025];
            for rule in PieceNames::ALL {
                doc.set_piece_names(rule);
                let model = doc.regenerate();
                assert_sound(&model);
                assert_eq!(model.final_bodies(), bodies);
                if rule == PieceNames::BySource {
                    for (body, area) in bodies.into_iter().zip(areas) {
                        assert_volume(&model, body, area * 0.01);
                    }
                } else {
                    let volume = model.measure(bodies[0]).expect("measured").volume;
                    first.push(volume < 0.1 * 0.0225 * 0.01);
                }
            }
        }
        // By centroid either comes first.
        first.sort_unstable();
        first.dedup();
        assert_eq!(first, [false, true]);
    }
}

/// What still follows geometry: two flats leave two pieces of a round bar
/// between the same faces. Turned past the vertical, they trade numbers.
#[test]
fn pieces_with_the_same_neighbours_are_numbered_by_position() {
    let mut doc = Document::new();
    params(&mut doc, &[("t", 80.0)]);
    let bar = doc.add_feature(
        "bar",
        FeatureKind::Cylinder {
            placement: Placement::world(),
            radius: e("0.02"),
            height: e("0.05"),
        },
    );
    let turned = Placement::world().with_rotation(e("t * 1 deg"));
    let lower = cut(
        bar,
        &turned,
        "-0.01",
        rect("-0.03", "-0.03", "0.03", "-0.01"),
        "0.07",
    );
    let lower = doc.add_feature("lower", lower);
    let upper = cut(
        lower,
        &turned,
        "-0.01",
        rect("-0.03", "0.01", "0.03", "0.03"),
        "0.07",
    );
    let upper = doc.add_feature("upper", upper);
    let side = FaceName::new(bar, FaceRole::CylinderSide);
    // The disk less two segments at half the radius.
    let area = 0.02 * 0.02 * (PI - 2.0 * (PI / 3.0 - 0.75f64.sqrt() / 2.0));
    let mut firsts = Vec::new();
    for t in [80.0, 85.0, 100.0] {
        params(&mut doc, &[("t", t)]);
        let model = doc.regenerate();
        assert_sound(&model);
        assert_volume(&model, BodyRef::first(upper), area * 0.05);
        let names = all_named(&model, BodyRef::first(upper));
        let pieces: Vec<_> = names.iter().filter(|n| n.is_piece_of(&side)).collect();
        let numbered = [0, 1].map(|k| side.with_step(NameStep::Split(k)));
        assert_eq!(pieces, numbered.iter().collect::<Vec<_>>());
        // The corner of the first piece on the lower flat, near `+x'`.
        let (sin, cos) = kcore::math::sincos(t * PI / 180.0);
        let (x, y) = (0.02 * 0.75f64.sqrt(), -0.01);
        let corner = Point3::new(x * cos - y * sin, x * sin + y * cos, 0.0);
        firsts.push(reaches(&model, upper, &numbered[0], corner));
    }
    assert_eq!(firsts[0], firsts[1]);
    assert_ne!(firsts[1], firsts[2]);
}

/// A piece can only be told by faces it borders on: when the cut that did it
/// changes, so does the name of the strip between two slots. A reference to
/// it then dangles; it never means another strip.
#[test]
fn a_strip_between_slots_is_named_by_one_of_them() {
    let mut doc = Document::new();
    params(
        &mut doc,
        &[
            ("L", 0.1),
            ("W", 0.05),
            ("T", 0.01),
            ("a", 0.03),
            ("b", 0.07),
        ],
    );
    let place = Placement::world();
    let plate = plate_in(&mut doc, &place);
    let first = doc.add_feature("first", slot(plate, &place, "a"));
    let second = doc.add_feature("second", slot(first, &place, "b"));
    let top = FaceName::new(plate, FaceRole::CapEnd);
    let far = beside(&top, FaceName::new(first, FaceRole::Side(1)));
    let near = beside(&top, FaceName::new(first, FaceRole::Side(3)));
    let body = BodyRef::first(second);
    let model = doc.regenerate();
    // Right of the first slot, and with the slots exchanged left of it.
    assert!(reaches(&model, second, &far, Point3::new(0.07, 0.0, 0.01)));
    assert!(model.resolve_face(body, &near).is_err());
    params(&mut doc, &[("a", 0.07), ("b", 0.03)]);
    let model = doc.regenerate();
    assert!(reaches(&model, second, &near, Point3::new(0.07, 0.0, 0.01)));
    assert!(model.resolve_face(body, &far).is_err());
}

/// Switching the rule renames the pieces of a kept model as well.
#[test]
fn a_kept_model_follows_the_rule() {
    let mut doc = Document::new();
    params(
        &mut doc,
        &[("L", 0.1), ("W", 0.05), ("T", 0.01), ("a", 0.03)],
    );
    let place = Placement::world();
    let plate = plate_in(&mut doc, &place);
    let cut = doc.add_feature("slot", slot(plate, &place, "a"));
    let top = FaceName::new(plate, FaceRole::CapEnd);
    let side = |i| FaceName::new(plate, FaceRole::Side(i));
    let mut kept = crate::Regenerator::new();
    for (rule, expected) in [
        (
            PieceNames::BySource,
            [beside(&top, side(1)), beside(&top, side(3))],
        ),
        (
            PieceNames::ByPosition,
            [0, 1].map(|k| top.with_step(NameStep::Split(k))),
        ),
        (
            PieceNames::BySource,
            [beside(&top, side(1)), beside(&top, side(3))],
        ),
    ] {
        doc.set_piece_names(rule);
        let mut names = all_named(kept.regenerate(&doc), BodyRef::first(cut));
        names.retain(|name| name.is_piece_of(&top));
        assert_eq!(names, expected);
    }
}
