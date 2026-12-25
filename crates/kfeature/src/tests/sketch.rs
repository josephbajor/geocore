//! Sketch-driven features against hand-derived closed forms.

use kernel::Vec3;
use ksketch::ProfileSource;

use super::sketcher::Sketcher;
use super::{assert_cylinder, assert_plane, assert_volume, e, e3};
use crate::{
    BodyRef, CombineMode, Document, FaceName, FaceRef, FaceRole, FeatureId, FeatureKind,
    FeatureStatus, HoleDepth, Placement, PlacementBase, Profile, ProfileSelection, SketchProfile,
};

const PI: f64 = core::f64::consts::PI;

fn sketch_extrude(sketch: FeatureId, distance: &str, mode: CombineMode) -> FeatureKind {
    FeatureKind::Extrude {
        placement: Placement::world(),
        profile: Profile::Sketch(SketchProfile {
            sketch,
            selection: ProfileSelection::All,
        }),
        distance: e(distance),
        mode,
        options: Box::default(),
    }
}

fn set(doc: &mut Document, values: &[(&str, &str)]) {
    for (name, source) in values {
        doc.set_parameter(name, source).expect("parameter");
    }
}

/// A `W x H x T` plate whose sketch has an arc-ended slot (arc centers
/// `SL` apart, end radius `SR`, flats `SH = SR / sqrt 2` off the axis, so
/// each end arc spans 90 degrees and meets the flats at 45 degrees) and two
/// circular holes of diameter `D`.
struct Bracket {
    doc: Document,
    sketch: FeatureId,
    plate: FeatureId,
    outline: [ksketch::LineId; 4],
    slot: super::sketcher::Slot,
    holes: [ksketch::CircleId; 2],
}

fn bracket() -> Bracket {
    let mut doc = Document::new();
    for (name, source) in [
        ("W", "100 mm"),
        ("H", "50 mm"),
        ("T", "8 mm"),
        ("D", "8 mm"),
        ("SL", "30 mm"),
        ("SR", "6 mm"),
        ("M", "12 mm"),
    ] {
        doc.add_parameter(name, source).expect("parameter");
    }
    let mut s = Sketcher::new(&doc);
    let outline = s.rect("0", "0", "W", "H");
    let slot = s.arc_ended_slot("W / 2 - SL / 2", "H / 2", "SL", "SR", "SR / sqrt(2)");
    let holes = [s.circle("M", "M", "D"), s.circle("W - M", "H - M", "D")];
    let sketch = doc.add_feature(
        "bracket sketch",
        FeatureKind::Sketch(Box::new(s.finish(Placement::world()))),
    );
    let plate = doc.add_feature("bracket", sketch_extrude(sketch, "T", CombineMode::NewBody));
    Bracket {
        doc,
        sketch,
        plate,
        outline,
        slot,
        holes,
    }
}

fn bracket_volume(w: f64, h: f64, t: f64, d: f64, sl: f64, sr: f64) -> f64 {
    // Rectangle between the arc/flat joins plus two 90-degree circular
    // segments: `r^2 (theta - sin theta cos theta)` with `theta = pi / 4`.
    let hh = sr / 2.0_f64.sqrt();
    let slot = (sl + 2.0 * hh) * 2.0 * hh + 2.0 * sr * sr * (PI / 4.0 - 0.5);
    let holes = 2.0 * PI * (d / 2.0) * (d / 2.0);
    (w * h - slot - holes) * t
}

#[test]
fn slotted_bracket_follows_its_parameters_in_closed_form() {
    let Bracket {
        mut doc,
        sketch,
        plate,
        outline,
        slot,
        holes,
    } = bracket();
    let body = BodyRef::first(plate);
    for (values, [w, h, t, d, sl, sr]) in [
        (vec![], [0.1, 0.05, 0.008, 0.008, 0.03, 0.006]),
        (
            vec![
                ("W", "140 mm"),
                ("H", "60 mm"),
                ("SL", "45 mm"),
                ("SR", "9 mm"),
            ],
            [0.14, 0.06, 0.008, 0.008, 0.045, 0.009],
        ),
    ] {
        set(&mut doc, &values);
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        let solved = model.sketch(sketch).expect("solved sketch");
        assert_eq!(solved.profiles.len(), 1);
        assert_eq!(solved.profiles[0].holes.len(), 3);
        assert_eq!(
            solved.diagnostics.status,
            ksketch::ConstraintStatus::FullyConstrained
        );
        assert_volume(&model, body, bracket_volume(w, h, t, d, sl, sr));
        // 4 outline sides, 2 slot flats, 2 slot ends, 2 hole walls, 2 caps.
        let names = model.face_names(body).expect("names");
        assert_eq!(names.entries().len(), 12);
        assert_eq!(names.unnamed_count(), 0);
        let side = |source| FaceName::new(plate, FaceRole::SketchSide(source));
        let bottom = model
            .resolve_face(body, &side(ProfileSource::Line(outline[0])))
            .expect("bottom side");
        assert_plane(&model, &bottom, Vec3::new(0.0, -1.0, 0.0), 0.0);
        let right = model
            .resolve_face(body, &side(ProfileSource::Line(outline[1])))
            .expect("right side");
        assert_plane(&model, &right, Vec3::new(1.0, 0.0, 0.0), w);
        let slot_flat = model
            .resolve_face(body, &side(ProfileSource::Line(slot.lines[1])))
            .expect("slot top flat");
        // The slot is a hole: its top flat faces down into the slot.
        let hh = sr / 2.0_f64.sqrt();
        assert!(
            matches!(super::support(&model, &slot_flat), crate::geom::Support::Plane { point, normal }
                if (normal - Vec3::new(0.0, -1.0, 0.0)).norm() < 1e-12
                    && (point.y - (h / 2.0 + hh)).abs() < 1e-12)
        );
        let end = model
            .resolve_face(body, &side(ProfileSource::Arc(slot.arcs[0])))
            .expect("slot right end");
        assert_cylinder(&model, &end, (w / 2.0 + sl / 2.0, h / 2.0), sr);
        let m = 0.012;
        let hole = model
            .resolve_face(body, &side(ProfileSource::Circle(holes[1])))
            .expect("hole wall");
        assert_cylinder(&model, &hole, (w - m, h - m), d / 2.0);
        let top = model
            .resolve_face(body, &FaceName::new(plate, FaceRole::CapEnd))
            .expect("top cap");
        assert_plane(&model, &top, Vec3::new(0.0, 0.0, 1.0), t);
        let measured = model.measure(body).expect("measure");
        let centroid = measured.centroid.expect("centroid");
        // Holes are point-symmetric about the plate center, the slot is
        // centered: the centroid is the plate's center.
        assert!((centroid - kernel::Point3::new(w / 2.0, h / 2.0, t / 2.0)).norm() < 1e-12);
    }
}

#[test]
fn sketch_on_a_face_and_a_hole_on_a_sketch_side_survive_upstream_changes() {
    let mut doc = Document::new();
    for (name, source) in [
        ("L", "80 mm"),
        ("W", "40 mm"),
        ("T", "6 mm"),
        ("BX", "20 mm"),
        ("BY", "10 mm"),
        ("A", "30 mm"),
        ("B", "20 mm"),
        ("HB", "16 mm"),
        ("d", "6 mm"),
    ] {
        doc.add_parameter(name, source).expect("parameter");
    }
    let plate = doc.add_feature(
        "plate",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: super::rect("0", "0", "L", "W"),
            distance: e("T"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    // The face frame is the plate's top plane with world x/y as local axes.
    let mut s = Sketcher::new(&doc);
    let boss_outline = s.rect("BX", "BY", "A", "B");
    let top = FaceRef {
        body: BodyRef::first(plate),
        face: FaceName::new(plate, FaceRole::CapEnd),
    };
    let sketch = doc.add_feature(
        "boss sketch",
        FeatureKind::Sketch(Box::new(
            s.finish(Placement::on(PlacementBase::OnFace(top))),
        )),
    );
    let boss = doc.add_feature(
        "boss",
        sketch_extrude(sketch, "HB", CombineMode::Add(BodyRef::first(plate))),
    );
    // Drill across the boss from its +x side (named by the sketch line
    // that generated it). The side's frame has local x = world +Y and
    // local y = world +Z.
    let right_side = FaceName::new(
        boss,
        FaceRole::SketchSide(ProfileSource::Line(boss_outline[1])),
    );
    let cross = doc.add_feature(
        "cross hole",
        FeatureKind::Hole {
            target: BodyRef::first(boss),
            placement: Placement::on(PlacementBase::OnFace(FaceRef {
                body: BodyRef::first(boss),
                face: right_side.clone(),
            })),
            position: [e("BY + B / 2"), e("T + HB / 2")],
            diameter: e("d"),
            depth: HoleDepth::ThroughAll,
        },
    );
    let body = BodyRef::first(cross);
    for (values, [l, w, t, a, b, hb, d]) in [
        (vec![], [0.08, 0.04, 0.006, 0.03, 0.02, 0.016, 0.006]),
        (
            vec![("T", "10 mm"), ("A", "36 mm"), ("HB", "20 mm")],
            [0.08, 0.04, 0.010, 0.036, 0.02, 0.020, 0.006],
        ),
    ] {
        set(&mut doc, &values);
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        assert_eq!(model.status(cross), Some(&FeatureStatus::Ok));
        let r = d / 2.0;
        assert_volume(&model, body, l * w * t + a * b * hb - PI * r * r * a);
        let boss_top = model
            .resolve_face(body, &FaceName::new(boss, FaceRole::CapEnd))
            .expect("boss top");
        assert_plane(&model, &boss_top, Vec3::new(0.0, 0.0, 1.0), t + hb);
        // The drilled side keeps its sketch name and its plane moves with A.
        let side = model
            .resolve_face_pieces(body, &right_side)
            .expect("right side pieces");
        assert!(!side.is_empty());
        for piece in &side {
            assert_plane(&model, piece, Vec3::new(1.0, 0.0, 0.0), 0.02 + a);
        }
        // One live body; the plate, the union, and the tools were deleted.
        assert_eq!(model.final_bodies(), [body]);
        let part = model.session().part(model.part_id()).expect("part");
        assert_eq!(part.bodies().count(), 1);
    }
}

#[test]
fn sketch_cut_that_splits_a_plate_orders_pieces_by_centroid() {
    let mut doc = Document::new();
    // By source, the piece beside `Side(1)` would come first, here the right
    // one; `tests::piece_names` has that order.
    doc.set_piece_names(crate::PieceNames::ByPosition);
    for (name, source) in [("L", "60 mm"), ("G", "10 mm"), ("X", "20 mm")] {
        doc.add_parameter(name, source).expect("parameter");
    }
    let plate = doc.add_feature(
        "plate",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: super::rect("0", "0", "L", "20 mm"),
            distance: e("5 mm"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    // A gap of width G at X, taller than the plate, swept through it.
    let mut s = Sketcher::new(&doc);
    s.rect("X", "-5 mm", "G", "30 mm");
    let sketch = doc.add_feature(
        "gap",
        FeatureKind::Sketch(Box::new(
            s.finish(Placement::world().with_offset(e3("0", "0", "-1 mm"))),
        )),
    );
    let cut = doc.add_feature(
        "cut",
        sketch_extrude(sketch, "7 mm", CombineMode::Cut(BodyRef::first(plate))),
    );
    for (values, x) in [(vec![], 0.02), (vec![("X", "35 mm")], 0.035)] {
        set(&mut doc, &values);
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        let pieces = [
            BodyRef::first(cut),
            BodyRef {
                feature: cut,
                output: 1,
            },
        ];
        assert_eq!(model.final_bodies(), pieces);
        // Output 0 is the piece with the smaller centroid x.
        let (h, t) = (0.02, 0.005);
        assert_volume(&model, pieces[0], x * h * t);
        assert_volume(&model, pieces[1], (0.06 - x - 0.01) * h * t);
        let c0 = model
            .measure(pieces[0])
            .expect("measure")
            .centroid
            .expect("c");
        assert!((c0.x - x / 2.0).abs() < 1e-12);
    }
}

#[test]
fn tangent_stadium_slot_survives_parameter_changes_in_any_frame() {
    // A world sketch plane, and one tilted, offset, and rotated about its
    // own normal so no face is axis aligned.
    let tilted = Placement::on(crate::PlacementBase::Explicit {
        origin: [e("12 mm"), e("-7 mm"), e("31 mm")],
        normal: [e("0.36"), e("0.48"), e("0.8")],
        x_dir: [e("0.8"), e("-0.6"), e("0")],
    })
    .with_offset([e("3 mm"), e("-2 mm"), e("5 mm")])
    .with_rotation(e("33 deg"));
    for placement in [Placement::world(), tilted] {
        let mut doc = Document::new();
        for (name, source) in [
            ("W", "100 mm"),
            ("H", "50 mm"),
            ("SL", "30 mm"),
            ("SR", "6 mm"),
        ] {
            doc.add_parameter(name, source).expect("parameter");
        }
        let mut s = Sketcher::new(&doc);
        s.rect("0", "0", "W", "H");
        s.slot("W / 2 - SL / 2", "H / 2", "SL", "SR");
        let sketch = doc.add_feature(
            "stadium sketch",
            FeatureKind::Sketch(Box::new(s.finish(placement))),
        );
        let plate = doc.add_feature(
            "plate",
            sketch_extrude(sketch, "8 mm", CombineMode::NewBody),
        );
        // The first set sweeps the stored coordinates, where the flats are
        // exactly tangent to the end arcs. After each change the solver
        // moves the sketch and the tangency holds only up to rounding: the
        // certified sweep assembly cannot prove the plane/cylinder ruling
        // there, and the general lowering tier builds the body.
        let sets: [&[(&str, &str)]; 3] = [
            &[],
            &[
                ("W", "140 mm"),
                ("H", "60 mm"),
                ("SL", "45 mm"),
                ("SR", "9 mm"),
            ],
            &[("W", "91.3 mm"), ("SL", "17.7 mm"), ("SR", "11.9 mm")],
        ];
        let values = [
            (0.1, 0.05, 0.03, 0.006),
            (0.14, 0.06, 0.045, 0.009),
            (0.0913, 0.06, 0.0177, 0.0119),
        ];
        for (changes, (w, h, sl, sr)) in sets.into_iter().zip(values) {
            set(&mut doc, changes);
            let model = doc.regenerate();
            assert!(model.is_clean(), "{:?}", model.records());
            assert_volume(
                &model,
                BodyRef::first(plate),
                (w * h - 2.0 * sr * sl - PI * sr * sr) * 0.008,
            );
            let part = model.session().part(model.part_id()).expect("part");
            assert_eq!(part.bodies().count(), 1);
        }
    }
}

#[test]
fn multi_profile_cuts_patterned_sketch_pockets_and_suppressed_sketches() {
    let mut doc = Document::new();
    for (name, source) in [("R", "4 mm"), ("DEPTH", "3 mm"), ("P", "20 mm")] {
        doc.add_parameter(name, source).expect("parameter");
    }
    let plate = doc.add_feature(
        "plate",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: super::rect("0", "0", "100 mm", "40 mm"),
            distance: e("10 mm"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    // Two disjoint circles: two profiles, cut one after the other.
    let mut s = Sketcher::new(&doc);
    s.circle("10 mm", "10 mm", "2 * R");
    let far = s.circle("10 mm", "30 mm", "2 * R");
    let pockets = doc.add_feature(
        "pocket sketch",
        FeatureKind::Sketch(Box::new(
            s.finish(Placement::world().with_offset(e3("0", "0", "10 mm"))),
        )),
    );
    let pocket = doc.add_feature(
        "pockets",
        sketch_extrude(pockets, "-DEPTH", CombineMode::Cut(BodyRef::first(plate))),
    );
    // The pocket pair, repeated twice more along x.
    let row = doc.add_feature(
        "pocket row",
        FeatureKind::Pattern {
            seed: pocket,
            target: BodyRef::first(pocket),
            layout: crate::PatternLayout::Linear {
                direction: e3("1", "0", "0"),
                spacing: e("P"),
                count: e("3"),
            },
        },
    );
    let block = doc.add_feature(
        "block",
        FeatureKind::Block {
            placement: Placement::world().with_offset(e3("0.5", "0", "0")),
            size: e3("0.1", "0.1", "0.1"),
        },
    );
    let both = doc.add_feature(
        "intersect with both",
        sketch_extrude(pockets, "1", CombineMode::Intersect(BodyRef::first(block))),
    );
    let model = doc.regenerate();
    assert_eq!(model.status(row), Some(&FeatureStatus::Ok));
    let (r, depth) = (0.004, 0.003);
    let plate_volume = 0.1 * 0.04 * 0.01;
    assert_volume(
        &model,
        BodyRef::first(row),
        plate_volume - 6.0 * PI * r * r * depth,
    );
    // Pattern instances are named by the pattern feature and instance; the
    // seed's faces keep the seed's name. The two floors of one instance
    // share the cap role and are told apart by split order.
    let wall = |feature, instance| FaceName {
        instance,
        ..FaceName::new(feature, FaceRole::SketchSide(ProfileSource::Circle(far)))
    };
    let body = BodyRef::first(row);
    let seed_wall = model
        .resolve_face(body, &wall(pocket, 0))
        .expect("seed wall");
    assert_cylinder(&model, &seed_wall, (0.01, 0.03), r);
    let third = model.resolve_face(body, &wall(row, 2)).expect("third wall");
    assert_cylinder(&model, &third, (0.05, 0.03), r);
    let floors = model
        .resolve_face_pieces(
            body,
            &FaceName {
                instance: 2,
                ..FaceName::new(row, FaceRole::CapEnd)
            },
        )
        .expect("floors");
    assert_eq!(floors.len(), 2);
    for floor in &floors {
        assert_plane(&model, floor, Vec3::new(0.0, 0.0, 1.0), 0.01 - depth);
    }
    assert_eq!(
        model.status(both),
        Some(&FeatureStatus::Failed(crate::FeatureFailure::InvalidInput(
            crate::InputError::IntersectNeedsOneProfile { count: 2 }
        )))
    );

    // Suppressing the sketch skips everything that sweeps it, including the
    // pattern of its extrusion.
    doc.set_suppressed(pockets, true).expect("suppress");
    let model = doc.regenerate();
    assert_eq!(model.status(pockets), Some(&FeatureStatus::Suppressed));
    assert_eq!(
        model.status(pocket),
        Some(&FeatureStatus::Skipped { input: pockets })
    );
    assert_eq!(
        model.status(row),
        Some(&FeatureStatus::Skipped { input: pocket })
    );
    assert_volume(&model, BodyRef::first(plate), plate_volume);
}
