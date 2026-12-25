//! Many tools in one Boolean give what they give one by one.

use super::incremental::Random;
use super::{assert_volume, e, e3, rect, tilted};
use crate::exec::many::TOGETHER;
use crate::{
    BodyRef, CombineMode, Document, FeatureFailure, FeatureId, FeatureKind, FeatureStatus,
    HoleDepth, PatternLayout, PieceNames, Placement, Profile, RegenResult,
};

/// Regenerate both ways, compare, and return the model and how many tools
/// were applied together.
#[track_caller]
fn both(doc: &Document) -> (RegenResult, usize) {
    let before = TOGETHER.get();
    let model = doc.regenerate();
    let together = TOGETHER.get() - before;
    let reference = doc.regenerate_one_by_one();
    assert_eq!(TOGETHER.get() - before, together);
    assert_eq!(
        model.difference(&reference),
        None,
        "{}",
        crate::write_document(doc)
    );
    (model, together)
}

fn linear(direction: [&str; 3], spacing: &str, count: u32) -> PatternLayout {
    let [x, y, z] = direction;
    PatternLayout::Linear {
        direction: e3(x, y, z),
        spacing: e(spacing),
        count: e(&count.to_string()),
    }
}

/// An `l x w x 1` plate standing on `placement`.
fn plate(placement: &Placement, l: &str, w: &str) -> (Document, FeatureId) {
    let mut doc = Document::new();
    let plate = doc.add_feature(
        "plate",
        FeatureKind::Extrude {
            placement: placement.clone(),
            profile: rect("0", "0", l, w),
            distance: e("1"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    (doc, plate)
}

/// Extrude `profile` from height `z` over `h` in `mode` on `target`, and
/// repeat it.
fn repeated(
    doc: &mut Document,
    placement: &Placement,
    mode: impl Fn(BodyRef) -> CombineMode,
    (profile, z, h): (Profile, &str, &str),
    layout: PatternLayout,
) -> FeatureId {
    let target = doc.features().last().expect("a target").id();
    let seed = doc.add_feature(
        "seed",
        FeatureKind::Extrude {
            placement: placement.clone().with_offset(e3("0", "0", z)),
            profile,
            distance: e(h),
            mode: mode(BodyRef::first(target)),
            options: Box::default(),
        },
    );
    doc.add_feature(
        "pattern",
        FeatureKind::Pattern {
            seed,
            target: BodyRef::first(seed),
            layout,
        },
    )
}

/// Local `x` of `placement`, as pattern direction components.
fn along(placement: &Placement) -> [&'static str; 3] {
    if *placement == Placement::world() {
        ["1", "0", "0"]
    } else {
        // `tilted()`: x `(2, -1, 0) / sqrt 5`, turned by 25 degrees toward
        // `z x x = (2, 4, -5) / (3 sqrt 5)`.
        [
            "2 * cos(25 deg) + 2 / 3 * sin(25 deg)",
            "-cos(25 deg) + 4 / 3 * sin(25 deg)",
            "-5 / 3 * sin(25 deg)",
        ]
    }
}

#[test]
fn a_row_of_holes_is_one_operation() {
    let pi = core::f64::consts::PI;
    for placement in [Placement::world(), tilted()] {
        let (mut doc, base) = plate(&placement, "26", "3");
        let hole = doc.add_feature(
            "hole",
            FeatureKind::Hole {
                target: BodyRef::first(base),
                placement: placement.clone().with_offset(e3("0", "0", "1")),
                position: [e("1"), e("1.5")],
                diameter: e("0.8"),
                depth: HoleDepth::ThroughAll,
            },
        );
        let row = doc.add_feature(
            "row",
            FeatureKind::Pattern {
                seed: hole,
                target: BodyRef::first(hole),
                layout: linear(along(&placement), "1", 24),
            },
        );
        let (model, together) = both(&doc);
        assert_eq!(together, 23);
        let volume = 26.0 * 3.0 - 24.0 * pi * 0.16;
        assert_volume(&model, BodyRef::first(row), volume);
    }
}

/// What makes the names of the sequence differ from those of one operation:
/// faces split step by step, faces joined with a tool's, tools that meet.
#[test]
fn split_joined_and_meeting_tools_keep_the_names_of_the_sequence() {
    let (add, cut) = (CombineMode::Add, CombineMode::Cut);
    type Case = (
        fn(BodyRef) -> CombineMode,
        [&'static str; 4],
        [&'static str; 3],
        u32,
        [usize; 2],
        f64,
    );
    // Profile, height and depth, count, tools together by the rule for the
    // names of pieces, volume.
    let cases: [Case; 6] = [
        // Slots across the plate: the top falls into strips.
        (
            cut,
            ["1", "-1", "1.5", "4"],
            ["0.5", "1", "2"],
            5,
            [4, 0],
            60.0 - 5.0 * 0.75,
        ),
        // Pockets inside it: nothing splits.
        (
            cut,
            ["1", "1", "1.5", "2"],
            ["0.5", "1", "2"],
            5,
            [4, 4],
            60.0 - 5.0 * 0.25,
        ),
        // Ribs flush with the plate's sides.
        (
            add,
            ["1", "0", "1.5", "3"],
            ["1", "1", "2"],
            5,
            [4, 0],
            60.0 + 5.0 * 1.5,
        ),
        // Ribs inside.
        (
            add,
            ["1", "1", "1.5", "2"],
            ["1", "1", "2"],
            5,
            [4, 4],
            60.0 + 5.0 * 0.5,
        ),
        // Overlapping bosses: a step of 2 against a width of 3.
        (
            add,
            ["1", "1", "4", "2"],
            ["1", "1", "2"],
            5,
            [0, 0],
            60.0 + 11.0,
        ),
        // Bosses that touch along a face.
        (
            add,
            ["1", "1", "3", "2"],
            ["1", "1", "2"],
            5,
            [0, 0],
            60.0 + 10.0,
        ),
    ];
    let rules = [PieceNames::BySource, PieceNames::ByPosition];
    for (placement, rule) in (0..4).map(|i| (i / 2, i % 2)) {
        let placement = [Placement::world(), tilted()][placement].clone();
        for (mode, [x0, y0, x1, y1], [z, h, step], count, expected, volume) in cases {
            let expected = expected[rule];
            let (mut doc, _) = plate(&placement, "20", "3");
            doc.set_piece_names(rules[rule]);
            let row = repeated(
                &mut doc,
                &placement,
                mode,
                (rect(x0, y0, x1, y1), z, h),
                linear(along(&placement), step, count),
            );
            let (model, together) = both(&doc);
            assert_eq!(together, expected, "{x0} {y0} {x1} {y1}");
            assert_volume(&model, BodyRef::first(row), volume);
        }
    }
}

/// Copies of a body at equal steps, each meeting the one before.
#[test]
fn a_chain_of_copies_is_one_operation() {
    for placement in [Placement::world(), tilted()] {
        // Copies that touch, and copies that overlap by half their length.
        for (step, volume) in [("2", 30.0 * 3.0), ("1", 16.0 * 3.0)] {
            let (mut doc, base) = plate(&placement, "2", "3");
            let row = doc.add_feature(
                "row",
                FeatureKind::BodyPattern {
                    target: BodyRef::first(base),
                    layout: linear(along(&placement), step, 15),
                    unite: true,
                },
            );
            let (model, together) = both(&doc);
            assert_volume(&model, BodyRef::first(row), volume);
            // A copy that overlaps the next by half touches the one after.
            assert_eq!(together, if step == "2" { 11 } else { 0 });
        }
    }
    // A ring of twelve sectors: the last copy meets the first as well.
    let mut doc = Document::new();
    let sector = doc.add_feature(
        "sector",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: super::poly(&[
                ("4 * cos(15 deg)", "-4 * sin(15 deg)"),
                ("6 * cos(15 deg)", "-6 * sin(15 deg)"),
                ("6 * cos(15 deg)", "6 * sin(15 deg)"),
                ("4 * cos(15 deg)", "4 * sin(15 deg)"),
            ]),
            distance: e("1"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    let ring = doc.add_feature(
        "ring",
        FeatureKind::BodyPattern {
            target: BodyRef::first(sector),
            layout: PatternLayout::Circular {
                axis_origin: e3("0", "0", "0"),
                axis_direction: e3("0", "0", "1"),
                angle_step: e("30 deg"),
                count: e("12"),
            },
            unite: true,
        },
    );
    let (model, together) = both(&doc);
    assert!(together >= 6, "{together}");
    // Twelve isosceles trapezoids: `(R^2 - r^2) sin a cos a` each.
    assert_volume(&model, BodyRef::first(ring), 12.0 * 20.0 * 0.25);
}

/// Failures name the instance at which the sequence stops.
#[test]
fn failures_are_those_of_the_sequence() {
    let world = Placement::world();
    // The fourth boss stands beside the plate.
    let (mut doc, _) = plate(&world, "7", "3");
    let boss = (rect("0.5", "1", "1.5", "2"), "1", "1");
    let row = repeated(
        &mut doc,
        &world,
        CombineMode::Add,
        boss,
        linear(["1", "0", "0"], "2.5", 6),
    );
    let (model, _) = both(&doc);
    assert!(
        matches!(
            model.status(row),
            Some(FeatureStatus::Failed(FeatureFailure::PatternBodyCount {
                instance: 3,
                count: 2
            }))
        ),
        "{:?}",
        model.status(row)
    );
    // The third hole touches the plate's side from within.
    let (mut doc, base) = plate(&world, "20", "4");
    let hole = doc.add_feature(
        "hole",
        FeatureKind::Hole {
            target: BodyRef::first(base),
            placement: world.with_offset(e3("0", "0", "1")),
            position: [e("1"), e("1.5")],
            diameter: e("1"),
            depth: HoleDepth::ThroughAll,
        },
    );
    let row = doc.add_feature(
        "row",
        FeatureKind::Pattern {
            seed: hole,
            target: BodyRef::first(hole),
            layout: linear(["3", "1", "0"], "sqrt(10)", 4),
        },
    );
    let (model, _) = both(&doc);
    assert!(
        matches!(
            model.status(row),
            Some(FeatureStatus::Failed(
                FeatureFailure::GeneralBooleanRefused { instance: 2, .. }
            ))
        ),
        "{:?}",
        model.status(row)
    );
}

/// Tools on a coarse grid, where flush faces, shared edges, splits and
/// disconnected results are common.
#[test]
fn random_patterns_match_the_sequence() {
    let mut random = Random(0x2545_F491_4F6C_DD1D);
    let (mut together, mut clean) = (0, 0);
    let rounds = std::env::var("KFEATURE_SWEEP").map_or(14, |n| n.parse().expect("n"));
    for round in 0..rounds {
        let placement = if round % 4 == 3 {
            tilted()
        } else {
            Placement::world()
        };
        let mut pick = |low: usize, high: usize| low + random.below(high - low + 1);
        let half = |n: usize| format!("{n} / 2");
        let (mut doc, mut base) = plate(&placement, "12", "4");
        // Every third part has its pieces named by position; every second one
        // has a second pattern, on what the first left.
        if round % 3 == 2 {
            doc.set_piece_names(PieceNames::ByPosition);
        }
        for _ in 0..1 + round % 2 {
            let (x, y) = (pick(0, 6), pick(0, 7));
            let (w, d) = (pick(1, 3), pick(1, 5));
            let profile = rect(&half(x), &half(y), &half(x + w), &half(y + d));
            let count = u32::try_from(pick(3, 7)).expect("small");
            let direction = if round % 4 == 3 {
                along(&placement)
            } else {
                [["1", "0", "0"], ["0", "1", "0"], ["1", "1", "0"]][pick(0, 2)]
            };
            let step = half(pick(1, 7));
            let layout = linear(direction, &step, count);
            if pick(0, 4) == 0 {
                let target = BodyRef::first(base);
                let kind = FeatureKind::BodyPattern {
                    target,
                    layout,
                    unite: true,
                };
                base = doc.add_feature("copies", kind);
            } else {
                let mode = if pick(0, 1) == 0 {
                    CombineMode::Add
                } else {
                    CombineMode::Cut
                };
                let tool = (
                    profile,
                    ["0", "1 / 2", "1"][pick(0, 2)],
                    ["1 / 2", "1"][pick(0, 1)],
                );
                base = repeated(&mut doc, &placement, mode, tool, layout);
            }
        }
        let (model, count) = both(&doc);
        together += count;
        clean += usize::from(model.is_clean());
    }
    assert!(
        together > rounds / 2 && clean > rounds / 2,
        "{together} together, {clean} clean"
    );
}
