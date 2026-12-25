//! Drilled holes: entries, depths, positions, names, patterns of them, and
//! what is refused.

use ksketch::{Constraint as C, PointId, Sketch};

use super::blends::{all_named, params};
use super::{
    assert_measured_volume, assert_round_trip, assert_sound, e, e3, input_error, plate_in, tilted,
};
use crate::{
    BodyRef, Document, DrillDef, FaceName, FaceRole, FeatureFailure, FeatureId, FeatureKind,
    FeatureStatus, HoleDepth, HoleEntry, HolePositions, InputError, NameStep, PatternLayout,
    Placement, RevolveReason, SketchDef,
};

const PI: f64 = core::f64::consts::PI;

fn at(positions: &[(&str, &str)]) -> HolePositions {
    HolePositions::At(positions.iter().map(|(x, y)| [e(x), e(y)]).collect())
}

fn counterbore() -> HoleEntry {
    HoleEntry::Counterbore {
        diameter: e("D"),
        depth: e("H"),
    }
}

fn countersink() -> HoleEntry {
    HoleEntry::Countersink {
        diameter: e("D"),
        angle: e("A"),
    }
}

/// Volume of a hole of bore `d` and depth `t` under an entry; `third` is the
/// depth of a counterbore or the angle of a countersink.
fn hole_volume(entry: &HoleEntry, [d, t, wide, third]: [f64; 4]) -> f64 {
    let (r, w) = (d / 2.0, wide / 2.0);
    let disc = |r: f64| PI * r * r;
    match entry {
        HoleEntry::Plain => disc(r) * t,
        HoleEntry::Counterbore { .. } => disc(r) * (t - third) + disc(w) * third,
        HoleEntry::Countersink { .. } => {
            let (sin, cos) = kcore::math::sincos(third / 2.0);
            let h = (w - r) * cos / sin;
            disc(r) * (t - h) + PI * h * (w * w + w * r + r * r) / 3.0
        }
    }
}

fn plate(placement: &Placement) -> (Document, FeatureId) {
    let mut doc = Document::new();
    params(
        &mut doc,
        &[
            ("L", 0.1),
            ("W", 0.06),
            ("T", 0.012),
            ("d", 0.006),
            ("D", 0.011),
            ("H", 0.004),
            ("A", 1.4),
            ("B", 0.008),
        ],
    );
    let plate = plate_in(&mut doc, placement);
    (doc, plate)
}

/// The top of [`plate_in`].
fn top(placement: &Placement) -> Placement {
    placement.clone().with_offset(e3("0", "0", "T"))
}

#[test]
fn every_entry_and_depth_removes_its_closed_form() {
    let entries = [HoleEntry::Plain, counterbore(), countersink()];
    for placement in [Placement::world(), tilted()] {
        for entry in &entries {
            for blind in [false, true] {
                let (mut doc, plate) = plate(&placement);
                let positions = at(&[("0.02", "0.02"), ("0.05", "0.03"), ("L - 0.02", "0.04")]);
                let target = BodyRef::first(plate);
                let mut def = DrillDef::through(target, top(&placement), positions, e("d"));
                def.entry = entry.clone();
                if blind {
                    def.depth = HoleDepth::Blind(e("B"));
                }
                let drill = doc.add_feature("holes", FeatureKind::Drill(Box::new(def)));
                assert_round_trip(&doc);
                let mut names = None;
                for [t, d, wide, third] in [
                    [0.012, 0.006, 0.011, 0.004],
                    [0.02, 0.004, 0.012, 0.003],
                    [0.015, 0.007, 0.009, 0.0065],
                ] {
                    // A countersink of `third` rad would be a needle.
                    let angle = 1.0 + 100.0 * third;
                    let edit = [("T", t), ("d", d), ("D", wide), ("H", third), ("A", angle)];
                    params(&mut doc, &edit);
                    let model = doc.regenerate();
                    assert_sound(&model);
                    let depth = if blind { 0.008 } else { t };
                    let last = match entry {
                        HoleEntry::Countersink { .. } => angle,
                        _ => third,
                    };
                    let hole = hole_volume(entry, [d, depth, wide, last]);
                    let body = BodyRef::first(drill);
                    assert_measured_volume(&model, body, 0.1 * 0.06 * t - 3.0 * hole);
                    let found = all_named(&model, body);
                    let per_hole = 1
                        + usize::from(blind)
                        + match entry {
                            HoleEntry::Plain => 0,
                            HoleEntry::Counterbore { .. } => 2,
                            HoleEntry::Countersink { .. } => 1,
                        };
                    assert_eq!(found.len(), 6 + 3 * per_hole);
                    let bore = FaceName {
                        instance: 2,
                        ..FaceName::new(drill, FaceRole::CylinderSide)
                    };
                    assert!(found.contains(&bore));
                    assert_eq!(*names.get_or_insert_with(|| found.clone()), found);
                }
            }
        }
    }
}

/// A fixed point, one level with it at a length, and a free one.
fn points() -> (Sketch, [PointId; 3], ksketch::ConstraintId) {
    let mut s = Sketch::new();
    let p =
        [(0.02, 0.02), (0.07, 0.02), (0.05, 0.04)].map(|(x, y)| s.add_point(x, y).expect("point"));
    s.fix_point(p[0]).expect("fix");
    let line = s.add_line(p[0], p[1], true).expect("line");
    s.add_constraint(C::Horizontal { line }).expect("level");
    let length = s.add_constraint(C::Length { line, value: 0.05 });
    (s, p, length.expect("length"))
}

#[test]
fn holes_at_sketch_points_are_named_after_them() {
    for placement in [Placement::world(), tilted()] {
        let (mut doc, plate) = plate(&placement);
        params(&mut doc, &[("u", 0.05)]);
        let (s, p, length) = points();
        let def = SketchDef::new(top(&placement), s).for_layout();
        let def = def.bind(length, e("u"));
        let sketch = doc.add_feature("points", FeatureKind::Sketch(Box::new(def)));
        let drill = |points: Vec<PointId>| {
            let positions = HolePositions::SketchPoints { sketch, points };
            let target = BodyRef::first(plate);
            let mut def = DrillDef::through(target, Placement::world(), positions, e("d"));
            def.entry = counterbore();
            FeatureKind::Drill(Box::new(def))
        };
        let holes = doc.add_feature("holes", drill(vec![p[0], p[1]]));
        assert_round_trip(&doc);
        let body = BodyRef::first(holes);
        let one = hole_volume(&counterbore(), [0.006, 0.012, 0.011, 0.004]);
        let whole = 0.1 * 0.06 * 0.012;
        let of = |point: PointId| FaceName {
            instance: point.raw(),
            ..FaceName::new(holes, FaceRole::EntryFloor)
        };
        for u in [0.05, 0.03, 0.06] {
            params(&mut doc, &[("u", u)]);
            let model = doc.regenerate();
            assert_sound(&model);
            assert_measured_volume(&model, body, whole - 2.0 * one);
            let place = |point| {
                let face = model.resolve_face(body, &of(point)).expect("named");
                let part = model.session().part(model.part_id()).expect("part");
                crate::geom::face_point(&part, &face).expect("on the plane")
            };
            // Floors are concentric rings, their parameter boxes centred.
            let apart = (place(p[1]) - place(p[0])).norm();
            assert!((apart - u).abs() < 1e-9, "{apart} for {u}");
        }
        // Without the first point the second keeps its names.
        doc.feature_mut(holes).expect("there").kind = drill(vec![p[1]]);
        let model = doc.regenerate();
        assert_sound(&model);
        assert_measured_volume(&model, body, whole - one);
        assert!(model.resolve_face(body, &of(p[1])).is_ok());
        assert!(model.resolve_face(body, &of(p[0])).is_err());

        for (points, expected) in [
            (vec![p[2]], InputError::SketchPointFree(p[2])),
            (vec![p[0], p[0]], InputError::RepeatedPoint(p[0])),
            (
                vec![PointId::from_raw(99)],
                InputError::PointNotInSketch(PointId::from_raw(99)),
            ),
            (vec![], InputError::NoHoles),
        ] {
            doc.feature_mut(holes).expect("there").kind = drill(points);
            assert_eq!(input_error(&doc.regenerate(), holes), expected);
        }
    }
}

#[test]
fn a_pattern_repeats_every_hole_of_its_seed() {
    for placement in [Placement::world(), tilted()] {
        let (mut doc, plate) = plate(&placement);
        let mut def = DrillDef::through(
            BodyRef::first(plate),
            top(&placement),
            at(&[("0.015", "0.015"), ("0.015", "W - 0.015")]),
            e("d"),
        );
        def.entry = countersink();
        let seed = doc.add_feature("holes", FeatureKind::Drill(Box::new(def)));
        let frame = doc.regenerate().placement_frame(&placement).expect("frame");
        let along = frame.x();
        let direction = [along.x, along.y, along.z].map(|v| e(&format!("{v:?}")));
        params(&mut doc, &[("n", 3.0)]);
        let layout = PatternLayout::Linear {
            direction,
            spacing: e("0.02"),
            count: e("n"),
        };
        let row = doc.add_feature(
            "row",
            FeatureKind::Pattern {
                seed,
                target: BodyRef::first(seed),
                layout,
            },
        );
        for n in [3.0, 4.0, 1.0] {
            params(&mut doc, &[("n", n)]);
            let model = doc.regenerate();
            assert_sound(&model);
            let hole = hole_volume(&countersink(), [0.006, 0.012, 0.011, 1.4]);
            let expected = 0.1 * 0.06 * 0.012 - 2.0 * n * hole;
            assert_measured_volume(&model, BodyRef::first(row), expected);
            let second = FaceName {
                feature: row,
                instance: 2,
                role: FaceRole::EntryWall,
                path: vec![NameStep::Instance {
                    feature: seed,
                    instance: 1,
                }],
            };
            let found = all_named(&model, BodyRef::first(row));
            assert_eq!(found.contains(&second), n > 2.0);
        }
    }
}

/// The kernel makes no cone that reaches its apex, so a drill tip is
/// refused. When it does, this fails with "builds now": the volumes below
/// are then the assertion to keep.
#[test]
fn a_drill_tip_waits_for_cones_with_an_apex() {
    for placement in [Placement::world(), tilted()] {
        let (mut doc, plate) = plate(&placement);
        let positions = at(&[("0.03", "0.03")]);
        let target = BodyRef::first(plate);
        let mut def = DrillDef::through(target, top(&placement), positions, e("d"));
        def.depth = HoleDepth::Blind(e("B"));
        def.tip = Some(e("P"));
        params(&mut doc, &[("P", 2.06)]);
        let drill = doc.add_feature("hole", FeatureKind::Drill(Box::new(def)));
        assert_round_trip(&doc);
        for angle in [2.06, 1.6, 2.4] {
            params(&mut doc, &[("P", angle)]);
            let model = doc.regenerate();
            let (sin, cos) = kcore::math::sincos(angle / 2.0);
            let r = 0.003;
            let volume = 0.1 * 0.06 * 0.012 - PI * r * r * (0.008 + r * cos / sin / 3.0);
            if model.is_clean() {
                assert_measured_volume(&model, BodyRef::first(drill), volume);
                panic!("builds now, with the right volume");
            }
            let status = model.status(drill);
            assert!(
                matches!(
                    status,
                    Some(FeatureStatus::Failed(FeatureFailure::RevolveRefused {
                        reason: RevolveReason::ConeApex,
                        ..
                    }))
                ),
                "{status:?}"
            );
            // What came before is still there.
            assert_measured_volume(&model, BodyRef::first(plate), 0.1 * 0.06 * 0.012);
        }
        // A through hole has no bottom to put a tip on.
        if let Some(FeatureKind::Drill(def)) = doc.feature_mut(drill).map(|f| &mut f.kind) {
            def.depth = HoleDepth::ThroughAll;
        }
        assert_sound(&doc.regenerate());
    }
}

#[test]
fn impossible_holes_say_what_is_wrong() {
    let (mut doc, plate) = plate(&Placement::world());
    let drill = doc.add_feature("holes", FeatureKind::Sketch(Box::new(def_of_nothing())));
    let mut fails = |entry: HoleEntry, depth: HoleDepth, edit: &[(&str, f64)]| {
        params(&mut doc, &[("d", 0.006), ("D", 0.011), ("H", 0.004)]);
        params(&mut doc, &[("A", 1.4), ("B", 0.008)]);
        params(&mut doc, edit);
        let positions = at(&[("0.03", "0.03")]);
        let target = BodyRef::first(plate);
        let mut def = DrillDef::through(target, top(&Placement::world()), positions, e("d"));
        (def.entry, def.depth) = (entry, depth);
        doc.feature_mut(drill).expect("there").kind = FeatureKind::Drill(Box::new(def));
        input_error(&doc.regenerate(), drill)
    };
    let (all, blind) = (HoleDepth::ThroughAll, HoleDepth::Blind(e("B")));
    for entry in [counterbore(), countersink()] {
        assert_eq!(
            fails(entry, all.clone(), &[("D", 0.006)]),
            InputError::EntryNotWider {
                entry: 0.006,
                bore: 0.006
            }
        );
    }
    assert_eq!(
        fails(counterbore(), blind.clone(), &[("H", 0.008)]),
        InputError::EntryTooDeep {
            entry: 0.008,
            hole: 0.008
        }
    );
    assert!(matches!(
        fails(countersink(), blind.clone(), &[("A", 0.1)]),
        InputError::EntryTooDeep { .. }
    ));
    for angle in [0.0, PI, -1.0] {
        assert_eq!(
            fails(countersink(), all.clone(), &[("A", angle)]),
            InputError::InvalidConeAngle(angle)
        );
    }
    assert!(matches!(
        fails(HoleEntry::Plain, blind, &[("B", 0.0)]),
        InputError::NonPositive { .. }
    ));
}

fn def_of_nothing() -> SketchDef {
    SketchDef::new(Placement::world(), Sketch::new())
}
