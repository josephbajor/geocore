//! Typed sketch and general-Boolean failures, isolated from independent
//! features.

use ksketch::{Constraint, PointFreedom, ProfileError, ProfileSource, SolveStatus};

use super::sketcher::Sketcher;
use super::{assert_volume, e, e3};
use crate::{
    BodyRef, BooleanOp, CombineMode, ConstraintRule, Document, FeatureFailure, FeatureId,
    FeatureKind, FeatureStatus, GeneralBooleanReason, InputError, Placement, PlacementBase,
    Profile, ProfileSelection, SketchFailure, SketchProfile,
};

fn extrude(sketch: FeatureId, selection: ProfileSelection) -> FeatureKind {
    FeatureKind::Extrude {
        placement: Placement::world(),
        profile: Profile::Sketch(SketchProfile { sketch, selection }),
        distance: e("1"),
        mode: CombineMode::NewBody,
        options: Box::default(),
    }
}

fn unit_block(doc: &mut Document, x: &str) -> FeatureId {
    doc.add_feature(
        "independent block",
        FeatureKind::Block {
            placement: Placement::world().with_offset(e3(x, "0", "0")),
            size: e3("1", "1", "1"),
        },
    )
}

pub(super) fn sketch_failure(status: Option<&FeatureStatus>) -> &SketchFailure {
    match status {
        Some(FeatureStatus::Failed(FeatureFailure::Sketch(failure))) => failure,
        other => panic!("expected a sketch failure, got {other:?}"),
    }
}

#[test]
fn conflicting_dimensions_fail_the_sketch_with_its_diagnosis() {
    let mut doc = Document::new();
    doc.add_parameter("W", "4").expect("parameter");
    doc.add_parameter("W2", "5").expect("parameter");
    let mut s = Sketcher::new(&doc);
    let lines = s.rect("0", "0", "W", "2");
    // A second length on the bottom edge, bound to a different value.
    let value = s.value("W2");
    let second = s.bound(
        Constraint::Length {
            line: lines[0],
            value,
        },
        "W2",
    );
    let sketch = doc.add_feature(
        "sketch",
        FeatureKind::Sketch(Box::new(s.finish(Placement::world()))),
    );
    let body = doc.add_feature("extrude", extrude(sketch, ProfileSelection::All));
    let other = unit_block(&mut doc, "10");
    let model = doc.regenerate();
    let SketchFailure::NotSolved { report, .. } = sketch_failure(model.status(sketch)) else {
        panic!("expected NotSolved: {:?}", model.status(sketch));
    };
    assert!(matches!(report.status, SolveStatus::NotConverged { .. }));
    let diagnostics = report.diagnostics.as_ref().expect("diagnosis attached");
    assert_eq!(diagnostics.conflicting, vec![second]);
    assert_eq!(
        model.status(body),
        Some(&FeatureStatus::Skipped { input: sketch })
    );
    assert_eq!(model.status(other), Some(&FeatureStatus::Ok));
    assert_volume(&model, BodyRef::first(other), 1.0);
    assert_eq!(model.final_bodies(), [BodyRef::first(other)]);

    // Making the bindings agree regenerates the chain.
    doc.set_parameter("W2", "W").expect("parameter");
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    assert_volume(&model, BodyRef::first(body), 8.0);
}

#[test]
fn open_under_determined_and_empty_sketches_are_typed() {
    let mut doc = Document::new();
    // Open: three sides of a square.
    let mut s = Sketcher::new(&doc);
    let p: Vec<_> = [("0", "0"), ("1", "0"), ("1", "1"), ("0", "1")]
        .iter()
        .map(|(x, y)| s.point(x, y))
        .collect();
    for i in 0..3 {
        s.sketch.add_line(p[i], p[i + 1], false).expect("line");
    }
    let open = doc.add_feature(
        "open",
        FeatureKind::Sketch(Box::new(
            s.finish(Placement::world())
                .with_rule(ConstraintRule::AllowUnderConstrained),
        )),
    );
    let open_body = doc.add_feature("open extrude", extrude(open, ProfileSelection::All));
    // Under-determined: a closed square with no dimensions at all.
    let mut s = Sketcher::new(&doc);
    let q: Vec<_> = [("0", "0"), ("1", "0"), ("1", "1"), ("0", "1")]
        .iter()
        .map(|(x, y)| s.point(x, y))
        .collect();
    for i in 0..4 {
        s.sketch
            .add_line(q[i], q[(i + 1) % 4], false)
            .expect("line");
    }
    let loose = doc.add_feature(
        "loose",
        FeatureKind::Sketch(Box::new(s.finish(Placement::world()))),
    );
    // Empty: construction geometry only.
    let mut s = Sketcher::new(&doc);
    let a = s.point("0", "0");
    let b = s.point("1", "0");
    s.sketch.add_line(a, b, true).expect("construction line");
    let empty = doc.add_feature(
        "empty",
        FeatureKind::Sketch(Box::new(
            s.finish(Placement::world())
                .with_rule(ConstraintRule::AllowUnderConstrained),
        )),
    );
    let other = unit_block(&mut doc, "10");
    let model = doc.regenerate();

    let SketchFailure::Profile { error, .. } = sketch_failure(model.status(open)) else {
        panic!("expected a profile failure");
    };
    assert!(matches!(error, ProfileError::OpenChain { .. }), "{error:?}");
    assert_eq!(
        model.status(open_body),
        Some(&FeatureStatus::Skipped { input: open })
    );
    let SketchFailure::UnderDetermined {
        free_points,
        free_radii,
        diagnostics,
        ..
    } = sketch_failure(model.status(loose))
    else {
        panic!("expected an under-determined failure");
    };
    assert_eq!(free_points, &q);
    assert!(free_radii.is_empty());
    // The fixed construction origin is not reported.
    assert_eq!(diagnostics.points[0], (s_origin(), PointFreedom::Fixed));
    assert_eq!(
        sketch_failure(model.status(empty)),
        &SketchFailure::NoProfile
    );
    assert_eq!(model.status(other), Some(&FeatureStatus::Ok));
    assert_eq!(model.final_bodies(), [BodyRef::first(other)]);

    // The same loose square regenerates under the permissive rule.
    if let Some(feature) = doc.feature_mut(loose)
        && let FeatureKind::Sketch(def) = &mut feature.kind
    {
        def.rule = ConstraintRule::AllowUnderConstrained;
    }
    let loose_body = doc.add_feature("loose extrude", extrude(loose, ProfileSelection::All));
    let model = doc.regenerate();
    assert_eq!(model.status(loose), Some(&FeatureStatus::Ok));
    assert_volume(&model, BodyRef::first(loose_body), 1.0);
}

/// The sketcher's construction origin is always the sketch's first point.
fn s_origin() -> ksketch::PointId {
    ksketch::PointId::from_raw(0)
}

#[test]
fn bad_bindings_and_selections_are_typed() {
    let mut doc = Document::new();
    let mut s = Sketcher::new(&doc);
    let lines = s.rect("0", "0", "2", "1");
    let horizontal = s
        .sketch
        .constraints()
        .find(|(_, c)| matches!(c, Constraint::Horizontal { line } if *line == lines[0]))
        .map(|(id, _)| id)
        .expect("horizontal constraint");
    let good = s.finish(Placement::world());
    let bad = good.clone().bind(horizontal, e("3"));
    let bad_binding = doc.add_feature("bad binding", FeatureKind::Sketch(Box::new(bad)));
    let sketch = doc.add_feature("good", FeatureKind::Sketch(Box::new(good)));
    let missing = ProfileSource::Circle(ksketch::CircleId::from_raw(9));
    let wrong = doc.add_feature(
        "wrong selection",
        extrude(sketch, ProfileSelection::Containing(missing)),
    );
    let right = doc.add_feature(
        "right selection",
        extrude(
            sketch,
            ProfileSelection::Containing(ProfileSource::Line(lines[2])),
        ),
    );
    let on_face = doc.add_feature(
        "on-face relative to a sketch",
        FeatureKind::Extrude {
            placement: Placement::on(PlacementBase::OnFace(crate::FaceRef {
                body: BodyRef::first(right),
                face: crate::FaceName::new(right, crate::FaceRole::CapEnd),
            })),
            profile: Profile::Sketch(SketchProfile {
                sketch,
                selection: ProfileSelection::All,
            }),
            distance: e("1"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    let model = doc.regenerate();
    assert!(matches!(
        sketch_failure(model.status(bad_binding)),
        SketchFailure::Binding {
            constraint,
            error: ksketch::SketchError::NotDimensional(_),
        } if *constraint == horizontal
    ));
    assert_eq!(
        model.status(wrong),
        Some(&FeatureStatus::Failed(FeatureFailure::InvalidInput(
            InputError::ProfileNotInSketch(missing)
        )))
    );
    assert_eq!(
        model.status(on_face),
        Some(&FeatureStatus::Failed(FeatureFailure::InvalidInput(
            InputError::OnFaceRelativeToSketch
        )))
    );
    assert_eq!(model.status(right), Some(&FeatureStatus::Ok));
    assert_volume(&model, BodyRef::first(right), 2.0);
    // A reference to a non-sketch feature is structural.
    let not_sketch = doc.add_feature("not a sketch", extrude(right, ProfileSelection::All));
    let model = doc.regenerate();
    assert_eq!(
        model.status(not_sketch),
        Some(&FeatureStatus::Failed(FeatureFailure::Reference(
            crate::IssueKind::NotASketch(right)
        )))
    );
}

#[test]
fn crossing_cylinders_are_a_typed_general_refusal_and_later_features_regenerate() {
    let mut doc = Document::new();
    let along_z = doc.add_feature(
        "along z",
        FeatureKind::Cylinder {
            placement: Placement::world().with_offset(e3("0", "0", "-3")),
            radius: e("1"),
            height: e("6"),
        },
    );
    // World YZ: local z is world +X.
    let along_x = doc.add_feature(
        "along x",
        FeatureKind::Cylinder {
            placement: Placement::on(PlacementBase::WorldYZ).with_offset(e3("0", "0", "-3")),
            radius: e("0.5"),
            height: e("6"),
        },
    );
    let cross = doc.add_feature(
        "cross",
        FeatureKind::Boolean {
            op: BooleanOp::Unite,
            target: BodyRef::first(along_z),
            tool: BodyRef::first(along_x),
        },
    );
    let drill = doc.add_feature(
        "drill the cross",
        FeatureKind::Hole {
            target: BodyRef::first(cross),
            placement: Placement::world().with_offset(e3("0", "0", "3")),
            position: [e("0"), e("0")],
            diameter: e("0.5"),
            depth: crate::HoleDepth::ThroughAll,
        },
    );
    let other = unit_block(&mut doc, "10");
    let model = doc.regenerate();
    // Pinned expected refusal: cylinders of unequal radii meet in a quartic
    // curve the engine does not represent.
    let Some(FeatureStatus::Failed(FeatureFailure::GeneralBooleanRefused {
        op,
        instance,
        reason,
        at,
        refusal,
    })) = model.status(cross)
    else {
        panic!("expected a general refusal: {:?}", model.status(cross));
    };
    assert_eq!((*op, *instance), (BooleanOp::Unite, 0));
    assert_eq!(*reason, GeneralBooleanReason::NonRepresentableIntersection);
    let at = at.expect("refusal point");
    assert!(at.x.abs() <= 3.0 && at.y.abs() <= 3.0 && at.z.abs() <= 3.0);
    assert!(matches!(
        refusal,
        kernel::GeneralBooleanRefusal::NonRepresentableIntersection { .. }
    ));
    assert_eq!(
        model.status(drill),
        Some(&FeatureStatus::Skipped { input: cross })
    );
    assert_eq!(model.status(other), Some(&FeatureStatus::Ok));
    // The refused union consumed nothing: both cylinders stay live.
    assert_eq!(
        model.final_bodies(),
        [
            BodyRef::first(along_z),
            BodyRef::first(along_x),
            BodyRef::first(other)
        ]
    );
    let pi = core::f64::consts::PI;
    assert_volume(&model, BodyRef::first(along_x), 1.5 * pi);
    let part = model.session().part(model.part_id()).expect("part");
    assert_eq!(part.bodies().count(), 3);
}
