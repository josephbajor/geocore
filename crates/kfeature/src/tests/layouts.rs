//! Patterns by grid and by sketch point, instances left out, and counts and
//! spacings that parameters drive through a sketch.

use ksketch::{Constraint as C, ConstraintId, PointId, Sketch};

use super::blends::{all_named, params};
use super::{
    assert_measured_volume, assert_round_trip, assert_sound, e, e3, input_error, plate_in, poly,
    tilted,
};
use crate::{
    BodyRef, CombineMode, Document, Expr, ExtrudeOptions, FaceName, FaceRole, FeatureFailure,
    FeatureId, FeatureKind, FeatureStatus, HoleDepth, InputError, NameStep, PatternLayout,
    Placement, SketchDef,
};

const PI: f64 = core::f64::consts::PI;

fn number(v: f64) -> Expr {
    e(&format!("{v:?}"))
}

/// Local axes of a placement as directions.
fn axes(placement: &Placement) -> [[Expr; 3]; 2] {
    let frame = Document::new().regenerate().placement_frame(placement);
    let frame = frame.expect("frame");
    [frame.x(), frame.y()].map(|v| [v.x, v.y, v.z].map(number))
}

fn top(placement: &Placement) -> Placement {
    placement.clone().with_offset(e3("0", "0", "T"))
}

/// A plate with one plain hole at `(x, y)`.
fn drilled(placement: &Placement, x: &str, y: &str) -> (Document, FeatureId) {
    let mut doc = Document::new();
    params(
        &mut doc,
        &[("L", 0.12), ("W", 0.08), ("T", 0.01), ("d", 0.006)],
    );
    let plate = plate_in(&mut doc, placement);
    let hole = doc.add_feature(
        "hole",
        FeatureKind::Hole {
            target: BodyRef::first(plate),
            placement: top(placement),
            position: [e(x), e(y)],
            diameter: e("d"),
            depth: HoleDepth::ThroughAll,
        },
    );
    (doc, hole)
}

fn pattern(doc: &mut Document, seed: FeatureId, layout: PatternLayout) -> FeatureId {
    doc.add_feature(
        "pattern",
        FeatureKind::Pattern {
            seed,
            target: BodyRef::first(seed),
            layout,
        },
    )
}

/// Volume of the plate with `n` holes.
fn with_holes(n: usize) -> f64 {
    0.12 * 0.08 * 0.01 - f64::from(u32::try_from(n).expect("few")) * PI * 0.003 * 0.003 * 0.01
}

fn bore(feature: FeatureId, instance: u32) -> FaceName {
    FaceName {
        instance,
        ..FaceName::new(feature, FaceRole::CylinderSide)
    }
}

#[test]
fn a_grid_numbers_its_instances_whatever_the_counts() {
    for placement in [Placement::world(), tilted()] {
        let (mut doc, hole) = drilled(&placement, "0.02", "0.02");
        params(&mut doc, &[("nu", 4.0), ("nv", 3.0)]);
        let grid = PatternLayout::Grid {
            directions: axes(&placement),
            spacings: [e("0.02"), e("0.015")],
            counts: [e("nu"), e("nv")],
        };
        let rows = pattern(&mut doc, hole, grid.clone());
        assert_round_trip(&doc);
        let body = BodyRef::first(rows);
        for [nu, nv] in [[4u32, 3u32], [2, 3], [4, 1], [1, 4], [1, 1]] {
            let edit = [("nu", f64::from(nu)), ("nv", f64::from(nv))];
            params(&mut doc, &edit);
            let model = doc.regenerate();
            assert_sound(&model);
            assert_measured_volume(&model, body, with_holes((nu * nv) as usize));
            let found = all_named(&model, body);
            for j in 0..5 {
                for i in 0..5 {
                    let there = i < nu && j < nv && i + j > 0;
                    assert_eq!(found.contains(&bore(rows, i + 1000 * j)), there);
                }
            }
        }
        params(&mut doc, &[("nu", 4.0), ("nv", 3.0)]);
        // Numbers the grid does not have are ignored.
        let layout = |skip: &[u32]| FeatureKind::Pattern {
            seed: hole,
            target: BodyRef::first(hole),
            layout: grid.clone().skipping(skip.to_vec()),
        };
        doc.feature_mut(rows).expect("there").kind = layout(&[2, 1001, 2003, 77]);
        assert_round_trip(&doc);
        let model = doc.regenerate();
        assert_sound(&model);
        assert_measured_volume(&model, body, with_holes(9));
        assert!(!all_named(&model, body).contains(&bore(rows, 1001)));
        assert!(all_named(&model, body).contains(&bore(rows, 1002)));
        doc.feature_mut(rows).expect("there").kind = layout(&[0]);
        assert_eq!(
            input_error(&doc.regenerate(), rows),
            InputError::SeedSkipped
        );
        params(&mut doc, &[("nu", 40.0), ("nv", 30.0)]);
        doc.feature_mut(rows).expect("there").kind = layout(&[]);
        assert_eq!(
            input_error(&doc.regenerate(), rows),
            InputError::TooManyInstances(1200)
        );
    }
}

/// `n` points on a circle about (0.06, 0.04), `space_on_circle`, the first
/// level with the centre: points, steps, and the radius.
fn ring(n: u32) -> (Sketch, Vec<PointId>, Vec<ConstraintId>, ConstraintId) {
    let mut s = Sketch::new();
    let centre = s.add_point(0.06, 0.04).expect("point");
    s.fix_point(centre).expect("fix");
    let points: Vec<_> = (0..n)
        .map(|i| {
            let (sin, cos) = kcore::math::sincos(2.0 * PI * f64::from(i) / f64::from(n));
            (s.add_point(0.06 + 0.025 * cos, 0.04 + 0.025 * sin)).expect("point")
        })
        .collect();
    let spoke = s.add_line(centre, points[0], true).expect("line");
    s.add_constraint(C::Horizontal { line: spoke })
        .expect("level");
    let value = 0.025;
    let radius = s.add_constraint(C::Length { line: spoke, value });
    let steps = s.space_on_circle(centre, &points).expect("spaced");
    (s, points, steps, radius.expect("length"))
}

/// The count is a parameter although the points are sketched: the pattern
/// uses the first `n` of them, and `n` sets the step between them.
#[test]
fn a_parameter_drives_the_number_of_holes_on_a_circle() {
    for placement in [Placement::world(), tilted()] {
        let (s, points, steps, radius) = ring(8);
        let mut def = SketchDef::new(top(&placement), s).for_layout();
        def = def.bind(radius, e("R"));
        for step in steps {
            def = def.bind(step, e("360 deg / n"));
        }
        let (mut doc, _) = drilled(&placement, "0.06 + R", "0.04");
        let hole = doc.features()[1].id();
        params(&mut doc, &[("R", 0.025), ("n", 8.0)]);
        let sketch = doc.add_feature("circle", FeatureKind::Sketch(Box::new(def)));
        let layout = PatternLayout::SketchPoints {
            sketch,
            points: points.clone(),
            count: Some(e("n")),
        };
        let holes = pattern(&mut doc, hole, layout);
        assert_round_trip(&doc);
        let body = BodyRef::first(holes);
        for (n, r) in [
            (8u32, 0.025),
            (8, 0.03),
            (6, 0.03),
            (5, 0.02),
            (3, 0.02),
            (7, 0.028),
        ] {
            params(&mut doc, &[("n", f64::from(n)), ("R", r)]);
            let model = doc.regenerate();
            assert_sound(&model);
            assert_measured_volume(&model, body, with_holes(n as usize));
            // Evenly spaced holes about the plate's centre leave its centroid
            // there.
            let c = model.measure(body).expect("measured").centroid;
            let frame = model.placement_frame(&placement).expect("frame");
            let middle = frame.point_at(0.06, 0.04, 0.005);
            let c = c.expect("closed form");
            assert!((c - middle).norm() < 1e-12, "{n}: {c:?} {middle:?}");
            let found = all_named(&model, body);
            for (i, point) in (0u32..).zip(&points).skip(1) {
                assert_eq!(found.contains(&bore(holes, point.raw() + 1)), i < n);
            }
        }
        params(&mut doc, &[("n", 9.0)]);
        assert_eq!(
            input_error(&doc.regenerate(), holes),
            InputError::TooFewPoints {
                count: 9,
                points: 8
            }
        );
    }
}

/// One dimension spaces a row of points evenly.
#[test]
fn a_parameter_drives_the_spacing_of_a_row() {
    let mut s = Sketch::new();
    let p: Vec<_> = (0..5)
        .map(|i| (s.add_point(0.01 + 0.02 * f64::from(i), 0.02)).expect("point"))
        .collect();
    s.fix_point(p[0]).expect("fix");
    let first = s.add_line(p[0], p[1], true).expect("line");
    s.add_constraint(C::Horizontal { line: first })
        .expect("level");
    let value = 0.02;
    let spacing = s.add_constraint(C::Length { line: first, value });
    s.space_evenly(&p).expect("spaced");
    for placement in [Placement::world(), tilted()] {
        let def = SketchDef::new(top(&placement), s.clone()).for_layout();
        let def = def.bind(*spacing.as_ref().expect("length"), e("pitch"));
        let (mut doc, hole) = drilled(&placement, "0.01", "0.02");
        params(&mut doc, &[("pitch", 0.02)]);
        let sketch = doc.add_feature("row", FeatureKind::Sketch(Box::new(def)));
        let layout = PatternLayout::SketchPoints {
            sketch,
            points: p.clone(),
            count: None,
        };
        // The fourth is left out, by its number.
        let holes = pattern(&mut doc, hole, layout.skipping(vec![p[3].raw() + 1]));
        assert_round_trip(&doc);
        for pitch in [0.02, 0.025, 0.009] {
            params(&mut doc, &[("pitch", pitch)]);
            let model = doc.regenerate();
            assert_sound(&model);
            assert_measured_volume(&model, BodyRef::first(holes), with_holes(4));
            let c = model.measure(BodyRef::first(holes)).expect("measured");
            let frame = model.placement_frame(&placement).expect("frame");
            let x = (c.centroid.expect("closed form") - frame.origin()).dot(frame.x());
            // Holes at 0, 1, 2 and 4 steps from 0.01.
            let hole = PI * 0.003 * 0.003 * 0.01;
            let moment = 0.12 * 0.08 * 0.01 * 0.06 - hole * (4.0 * 0.01 + 7.0 * pitch);
            let expected = moment / with_holes(4);
            assert!((x - expected).abs() < 1e-12, "{x} != {expected}");
        }
    }
}

/// Copies of a whole body at sketch points and over a grid with gaps.
#[test]
fn body_patterns_take_every_layout() {
    for placement in [Placement::world(), tilted()] {
        let mut doc = Document::new();
        params(&mut doc, &[("L", 0.02), ("W", 0.01), ("T", 0.004)]);
        let bar = plate_in(&mut doc, &placement);
        // Overlapping along the first direction, apart along the second,
        // but for a crossbar that the seed brings along.
        let cross = doc.add_feature(
            "crossbar",
            FeatureKind::Extrude {
                placement: placement.clone(),
                profile: poly(&[("0", "0"), ("0.004", "0"), ("0.004", "0.03"), ("0", "0.03")]),
                distance: e("T"),
                mode: CombineMode::Add(BodyRef::first(bar)),
                options: Box::new(ExtrudeOptions::default()),
            },
        );
        let layout = PatternLayout::Grid {
            directions: axes(&placement),
            spacings: [e("0.015"), e("0.02")],
            counts: [e("3"), e("2")],
        };
        let united = doc.add_feature(
            "united",
            FeatureKind::BodyPattern {
                target: BodyRef::first(cross),
                layout: layout.skipping(vec![1002]),
                unite: true,
            },
        );
        assert_round_trip(&doc);
        let model = doc.regenerate();
        assert_sound(&model);
        // First row: a bar of 50 by 10 with three posts of 4 by 20 on it.
        // Second row, two instances: a bar of 35 by 10 that overlaps the
        // posts at 0 and 15, and the parts of those above it.
        let first = 0.05 * 0.01 + 3.0 * 0.004 * 0.02;
        let second = 0.035 * 0.01 - 3.0 * 0.004 * 0.01 + 2.0 * 0.004 * 0.02;
        assert_measured_volume(&model, BodyRef::first(united), (first + second) * 0.004);
        let last = NameStep::Instance {
            feature: united,
            instance: 1001,
        };
        let found = all_named(&model, BodyRef::first(united));
        assert!(found.iter().any(|name| name.path.contains(&last)));

        // Without the crossbar's copy between them the rows do not meet.
        let layout = PatternLayout::Linear {
            direction: axes(&placement)[1].clone(),
            spacing: e("0.02"),
            count: e("4"),
        };
        doc.feature_mut(united).expect("there").kind = FeatureKind::BodyPattern {
            target: BodyRef::first(cross),
            layout: layout.skipping(vec![1]),
            unite: true,
        };
        doc.set_suppressed(cross, true).expect("suppress");
        let model = doc.regenerate();
        let status = model.status(united);
        assert!(
            matches!(
                status,
                Some(FeatureStatus::Failed(FeatureFailure::PatternBodyCount {
                    instance: 2,
                    count: 2
                }))
            ),
            "{status:?}"
        );
    }
}
