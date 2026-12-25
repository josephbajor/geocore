//! Actionable sketch diagnoses against hand-derived constraint sets.

use ksketch::{Constraint, ConstraintId, EntityFreedom, SketchEntity};

use super::sketch_failures::sketch_failure;
use super::sketcher::Sketcher;
use crate::{Document, FeatureKind, Placement, SketchDef, SketchDiagnosis, SketchFailure};

/// Regenerate `def` alone and return its failure.
fn failure_of(mut doc: Document, def: SketchDef) -> SketchFailure {
    let id = doc.add_feature("sketch", FeatureKind::Sketch(Box::new(def)));
    sketch_failure(doc.regenerate().status(id)).clone()
}

fn diagnosis_of(doc: Document, def: SketchDef) -> SketchDiagnosis {
    failure_of(doc, def)
        .diagnosis()
        .expect("failure carries a diagnosis")
        .clone()
}

/// A bar between two fixed points 3 m apart with a bound length of 4 m.
/// Differentials: `dL = dx_b - dx_a`, the fixes give `dx_a = dx_b = 0`, so
/// the only dependent set is {fix a, fix b, length}. The unrelated
/// vertical distance `a -> c` is in no circuit and must not be named. The
/// only free unknown is `c`'s `x`.
#[test]
fn conflict_names_the_minimal_set_and_nothing_else() {
    let mut doc = Document::new();
    doc.add_parameter("L", "4").expect("parameter");
    let mut s = Sketcher::new(&doc);
    let a = s.point("0", "0");
    let b = s.point("3", "0");
    let c = s.point("1", "2");
    let bar = s.sketch.add_line(a, b, false).expect("line");
    let fix_a = s.sketch.fix_point(a).expect("fix");
    let fix_b = s.sketch.fix_point(b).expect("fix");
    s.add(Constraint::VerticalDistance {
        a,
        b: c,
        value: 2.0,
    });
    let length = s.bound(
        Constraint::Length {
            line: bar,
            value: 4.0,
        },
        "L",
    );
    let failure = failure_of(doc, s.finish(Placement::world()));
    assert!(matches!(failure, SketchFailure::NotSolved { .. }));
    let diagnosis = failure.diagnosis().expect("diagnosis");
    assert_eq!(diagnosis.conflicts.len(), 1, "{diagnosis:?}");
    let conflict = &diagnosis.conflicts[0];
    assert_eq!(conflict.constraint, length);
    assert_eq!(
        SketchDiagnosis::members(conflict),
        vec![fix_a, fix_b, length]
    );
    // The bar cannot stretch: the residual is the missing 4 - 3 = 1 m.
    assert!((conflict.inconsistency - 1.0).abs() < 1e-9, "{conflict:?}");
    assert!(diagnosis.redundant.is_empty());
    assert!(diagnosis.unsatisfied.is_empty());
    assert_eq!(diagnosis.dof, 1);
    assert_eq!(
        diagnosis.free,
        vec![EntityFreedom {
            entity: SketchEntity::Point(c),
            dof: 1,
            directions: vec![[1.0, 0.0]],
        }]
    );
}

/// A `4 x 2` rectangle whose corner, bottom length and directions are
/// given but whose height is not, plus a Parallel(bottom, top) implied by
/// the two Horizontals. The one motion left lifts the top edge: both top
/// points move along `+y`; the right, top and left lines contain a moving
/// point, the bottom line does not. A free construction point is not
/// reported, because the rule only concerns profile geometry.
#[test]
fn missing_height_names_free_entities_and_the_redundant_set() {
    let doc = Document::new();
    let mut s = Sketcher::new(&doc);
    let p = [("0", "0"), ("4", "0"), ("4", "2"), ("0", "2")].map(|(x, y)| s.point(x, y));
    let lines = [0, 1, 2, 3].map(|i| {
        s.sketch
            .add_line(p[i], p[(i + 1) % 4], false)
            .expect("line")
    });
    s.point("9", "9");
    s.locate(p[0], "0", "0");
    let bottom = s.add(Constraint::Horizontal { line: lines[0] });
    s.add(Constraint::Vertical { line: lines[1] });
    let top = s.add(Constraint::Horizontal { line: lines[2] });
    s.add(Constraint::Vertical { line: lines[3] });
    s.bound(
        Constraint::Length {
            line: lines[0],
            value: 4.0,
        },
        "4",
    );
    let parallel = s.add(Constraint::Parallel {
        a: lines[0],
        b: lines[2],
    });
    let failure = failure_of(doc, s.finish(Placement::world()));
    assert!(matches!(failure, SketchFailure::UnderDetermined { .. }));
    let diagnosis = failure.diagnosis().expect("diagnosis");
    assert!(diagnosis.conflicts.is_empty() && diagnosis.unsatisfied.is_empty());
    let redundant: Vec<(ConstraintId, Vec<ConstraintId>)> = diagnosis
        .redundant
        .iter()
        .map(|d| (d.constraint, SketchDiagnosis::members(d)))
        .collect();
    assert_eq!(redundant, vec![(parallel, vec![bottom, top, parallel])]);
    // One lift of the top edge, two motions of the loose point.
    assert_eq!(diagnosis.dof, 3);
    let free: Vec<(SketchEntity, usize)> =
        diagnosis.free.iter().map(|f| (f.entity, f.dof)).collect();
    assert_eq!(
        free,
        vec![
            (SketchEntity::Point(p[2]), 1),
            (SketchEntity::Point(p[3]), 1),
            (SketchEntity::Line(lines[1]), 1),
            (SketchEntity::Line(lines[2]), 1),
            (SketchEntity::Line(lines[3]), 1),
        ]
    );
    for freedom in &diagnosis.free[..2] {
        let [[dx, dy]] = freedom.directions[..] else {
            panic!("one direction: {freedom:?}");
        };
        assert!(dx.abs() < 1e-12 && (dy - 1.0).abs() < 1e-12);
    }
}

/// A located circle without a diameter: only its radius is free.
#[test]
fn free_radius_is_reported_on_the_circle() {
    let doc = Document::new();
    let mut s = Sketcher::new(&doc);
    let center = s.point("1", "1");
    let circle = s.sketch.add_circle(center, 0.5, false).expect("circle");
    s.locate(center, "1", "1");
    let diagnosis = diagnosis_of(doc, s.finish(Placement::world()));
    assert_eq!(
        diagnosis,
        SketchDiagnosis {
            dof: 1,
            free: vec![EntityFreedom {
                entity: SketchEntity::Circle(circle),
                dof: 1,
                directions: vec![],
            }],
            ..SketchDiagnosis::default()
        }
    );
}
