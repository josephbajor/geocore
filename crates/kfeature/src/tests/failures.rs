//! Failure isolation, suppression pass-through, and dangling references.

use super::{assert_volume, drilled_plate, e, e3};
use crate::{
    BodyRef, BooleanOp, EvalError, FaceName, FaceRef, FaceRole, FeatureFailure, FeatureKind,
    FeatureStatus, HoleDepth, IssueKind, NameError, Placement, PlacementBase,
};

fn block(doc: &mut crate::Document, name: &str, x: &str, size: &str) -> crate::FeatureId {
    doc.add_feature(
        name,
        FeatureKind::Block {
            placement: Placement::world().with_offset(e3(x, "0", "0")),
            size: e3(size, size, size),
        },
    )
}

#[test]
fn refused_feature_fails_dependents_skip_and_suppression_restores() {
    let mut doc = crate::Document::new();
    // The certified pipelines refuse face-to-face contact; the general
    // engine (checked at the end) unites it.
    doc.set_combine_strategy(crate::CombineStrategy::Certified);
    let a = block(&mut doc, "a", "0", "2");
    let touching = block(&mut doc, "touching", "2", "2");
    // Face-to-face contact: the facade Boolean refuses with BoundaryContact.
    let flush = doc.add_feature(
        "flush union",
        FeatureKind::Boolean {
            op: BooleanOp::Unite,
            target: BodyRef::first(a),
            tool: BodyRef::first(touching),
        },
    );
    let drill = doc.add_feature(
        "drill",
        FeatureKind::Hole {
            target: BodyRef::first(flush),
            placement: Placement::world().with_offset(e3("0", "0", "1")),
            position: [e("0"), e("0")],
            diameter: e("0.5"),
            depth: HoleDepth::ThroughAll,
        },
    );
    let other = block(&mut doc, "independent", "10", "1");
    let other_drill = doc.add_feature(
        "independent drill",
        FeatureKind::Hole {
            target: BodyRef::first(other),
            placement: Placement::world().with_offset(e3("10", "0", "0.5")),
            position: [e("0"), e("0")],
            diameter: e("0.5"),
            depth: HoleDepth::ThroughAll,
        },
    );
    let model = doc.regenerate();
    assert!(matches!(
        model.status(flush),
        Some(FeatureStatus::Failed(FeatureFailure::BooleanRefused {
            op: BooleanOp::Unite,
            refusal: kernel::BooleanRefusal::BoundaryContact,
            ..
        }))
    ));
    assert_eq!(
        model.status(drill),
        Some(&FeatureStatus::Skipped { input: flush })
    );
    assert_eq!(model.status(other_drill), Some(&FeatureStatus::Ok));
    let pi = core::f64::consts::PI;
    assert_volume(&model, BodyRef::first(other_drill), 1.0 - pi * 0.0625);
    // The failed union consumed nothing: both blocks stay final.
    assert_eq!(
        model.final_bodies(),
        [
            BodyRef::first(a),
            BodyRef::first(touching),
            BodyRef::first(other_drill)
        ]
    );

    doc.set_suppressed(flush, true).expect("suppress");
    let model = doc.regenerate();
    assert_eq!(model.status(flush), Some(&FeatureStatus::Suppressed));
    assert_eq!(model.status(drill), Some(&FeatureStatus::Ok));
    // The suppressed union passes block `a` through to the drill.
    assert_volume(&model, BodyRef::first(drill), 8.0 - pi * 0.0625 * 2.0);
    assert_eq!(
        model.final_bodies(),
        [
            BodyRef::first(touching),
            BodyRef::first(drill),
            BodyRef::first(other_drill)
        ]
    );

    doc.set_suppressed(flush, false).expect("unsuppress");
    doc.set_combine_strategy(crate::CombineStrategy::General);
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    // A 4 x 2 x 2 bar minus the through hole drilled in block `a`'s half.
    assert_volume(&model, BodyRef::first(drill), 16.0 - pi * 0.0625 * 2.0);
    assert_eq!(
        model.final_bodies(),
        [BodyRef::first(drill), BodyRef::first(other_drill)]
    );
    // The fallback strategy reaches the general engine after the certified
    // refusal and builds the same model.
    doc.set_combine_strategy(crate::CombineStrategy::CertifiedThenGeneral);
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    assert_volume(&model, BodyRef::first(drill), 16.0 - pi * 0.0625 * 2.0);
}

#[test]
fn dangling_references_are_typed_and_later_features_skip() {
    let (doc, ids) = drilled_plate();
    // Editing refuses to leave such a history; a file can hold one.
    let features = doc.features()[1..].to_vec();
    let doc = crate::Document::from_parts(doc.parameters().clone(), features, doc.next_id())
        .expect("identities are fine");
    assert!(doc.check().iter().any(
        |issue| issue.feature == ids.hole && issue.kind == IssueKind::UnknownFeature(ids.plate)
    ));
    let model = doc.regenerate();
    assert_eq!(
        model.status(ids.hole),
        Some(&FeatureStatus::Failed(FeatureFailure::Reference(
            IssueKind::UnknownFeature(ids.plate)
        )))
    );
    assert_eq!(
        model.status(ids.row),
        Some(&FeatureStatus::Skipped { input: ids.hole })
    );
    assert_eq!(
        model.status(ids.big),
        Some(&FeatureStatus::Skipped { input: ids.row })
    );
    assert_eq!(model.blocked_by(ids.big), Some(ids.hole));
    assert_eq!(model.blocked_by(ids.hole), None);
    assert!(model.final_bodies().is_empty());
}

#[test]
fn dangling_face_name_and_expression_errors_are_typed() {
    let (mut doc, ids) = drilled_plate();
    // A face role the plate never had.
    let missing = FaceName::new(ids.plate, FaceRole::Side(7));
    if let Some(feature) = doc.feature_mut(ids.hole)
        && let FeatureKind::Hole { placement, .. } = &mut feature.kind
    {
        *placement = Placement::on(PlacementBase::OnFace(FaceRef {
            body: BodyRef::first(ids.plate),
            face: missing.clone(),
        }));
    }
    let model = doc.regenerate();
    assert_eq!(
        model.status(ids.hole),
        Some(&FeatureStatus::Failed(FeatureFailure::DanglingFace {
            face: FaceRef {
                body: BodyRef::first(ids.plate),
                face: missing.clone(),
            },
            error: NameError::Dangling(missing.to_string()),
        }))
    );
    assert_eq!(
        model.status(ids.row),
        Some(&FeatureStatus::Skipped { input: ids.hole })
    );

    let (mut doc, ids) = drilled_plate();
    doc.set_parameter("D2", "16 mm / (n - 3)").expect("set");
    let model = doc.regenerate();
    assert_eq!(
        model.status(ids.big),
        Some(&FeatureStatus::Failed(FeatureFailure::Expression {
            source: "D2".into(),
            error: EvalError::BrokenParameter("D2".into()),
        }))
    );
    assert!(model.parameter_errors().contains_key("D2"));
    assert_eq!(model.status(ids.row), Some(&FeatureStatus::Ok));
    assert_eq!(model.final_bodies(), [BodyRef::first(ids.row)]);
}

#[test]
fn history_edits_validate_backward_references() {
    let (mut doc, ids) = drilled_plate();
    let moved = doc.move_feature(ids.plate, 3);
    assert!(matches!(moved, Err(crate::DocError::WouldBreak(issues))
        if issues.iter().any(|i| i.kind == IssueKind::ForwardReference(ids.plate))));
    assert_eq!(doc.position(ids.plate), Some(0));
    let before = doc.clone();
    // A second consumer of the plate body is reported.
    let double = doc.add_feature(
        "double",
        FeatureKind::Boolean {
            op: BooleanOp::Subtract,
            target: BodyRef::first(ids.plate),
            tool: BodyRef::first(ids.big),
        },
    );
    assert!(doc.check().iter().any(|i| i.feature == double
        && i.kind
            == IssueKind::ConsumedTwice {
                body: BodyRef::first(ids.plate),
                first: ids.hole,
            }));
    doc.remove_feature(double).expect("remove");
    assert_ne!(doc, before, "identity counter advanced");
    let next = doc.add_feature(
        "after",
        FeatureKind::Block {
            placement: Placement::world(),
            size: e3("1", "1", "1"),
        },
    );
    assert!(next.get() > double.get(), "identities are never reused");
    // Parameter removal is blocked while features use it.
    assert!(doc.remove_parameter("D2").is_err());
    doc.rename_parameter("D2", "big_d").expect("rename");
    assert!(doc.check().is_empty());
    let model = doc.regenerate();
    assert_eq!(model.status(ids.big), Some(&FeatureStatus::Ok));
}
