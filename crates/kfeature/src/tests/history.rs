//! Editing a history: every edit is checked, refused edits change nothing,
//! and the edited models have their closed-form volumes.

use super::incremental::digest;
use super::{Plate, assert_round_trip, assert_volume, drilled_plate, e, e3, plate_volume};
use crate::{
    BodyRef, CombineMode, DocError, Document, FaceName, FaceRef, FaceRole, FeatureId, FeatureKind,
    FeatureStatus, HoleDepth, IssueKind, ParamError, Placement, PlacementBase, Regenerator,
};

const PI: f64 = core::f64::consts::PI;

fn drill(target: FeatureId, diameter: &str) -> FeatureKind {
    FeatureKind::Hole {
        target: BodyRef::first(target),
        placement: Placement::world().with_offset(e3("0", "0", "T")),
        position: [e("L - 12 mm"), e("W - 12 mm")],
        diameter: e(diameter),
        depth: HoleDepth::ThroughAll,
    }
}

/// The plate of [`drilled_plate`] with `n` row holes and `extra` area taken
/// out of it.
fn volume(n: f64, d2: f64, extra: f64) -> f64 {
    plate_volume(0.12, 0.06, 0.008, n, 0.01, d2) - extra * 0.008
}

fn kinds(error: Result<impl std::fmt::Debug, DocError>) -> Vec<(FeatureId, IssueKind)> {
    match error {
        Err(DocError::WouldBreak(issues)) => {
            issues.into_iter().map(|i| (i.feature, i.kind)).collect()
        }
        other => panic!("expected WouldBreak: {other:?}"),
    }
}

#[test]
fn removal_reports_dependents_cascades_or_bypasses() {
    let (
        doc,
        Plate {
            plate,
            hole,
            row,
            big,
        },
    ) = drilled_plate();
    assert_eq!(doc.dependents(plate), [hole, row, big]);
    assert_eq!(doc.dependents(row), [big]);
    assert_eq!(doc.dependents(big), []);

    // Refused, with every reference named; the document is untouched.
    let mut edited = doc.clone();
    assert_eq!(
        kinds(edited.remove_feature(plate)),
        [
            (hole, IssueKind::UnknownFeature(plate)),
            (hole, IssueKind::UnknownFeature(plate)),
            (hole, IssueKind::UnknownNameSource(plate)),
        ]
    );
    // The row repeats the hole's tool, so the hole cannot be bypassed.
    assert_eq!(
        kinds(edited.bypass_feature(hole)),
        [(row, IssueKind::UnknownFeature(hole))]
    );
    assert_eq!(edited, doc);

    // Bypassing the row hands its target to the last hole.
    let removed = edited.bypass_feature(row).expect("bypassed");
    assert_eq!((removed.id(), removed.name.as_str()), (row, "hole row"));
    assert!(edited.check().is_empty());
    let model = edited.regenerate();
    assert!(model.is_clean());
    assert_volume(&model, BodyRef::first(big), volume(1.0, 0.016, 0.0));
    // That is what suppressing it builds.
    let mut suppressed = doc.clone();
    suppressed.set_suppressed(row, true).expect("suppress");
    let suppressed = suppressed.regenerate();
    assert_eq!(suppressed.status(row), Some(&FeatureStatus::Suppressed));
    assert_eq!(
        model.export_final_xt().expect("exported"),
        suppressed.export_final_xt().expect("exported")
    );

    // The end of the chain goes without ceremony; a cascade takes the rest.
    edited.remove_feature(big).expect("nothing depends on it");
    let gone = edited.remove_with_dependents(plate).expect("removed");
    assert_eq!(
        gone.iter().map(|f| f.id()).collect::<Vec<_>>(),
        [plate, hole]
    );
    assert!(edited.features().is_empty());
    assert_eq!(
        edited.remove_with_dependents(plate),
        Err(DocError::UnknownFeature(plate))
    );
}

#[test]
fn insertion_reorder_and_replacement_keep_references_backward() {
    let (mut doc, ids) = drilled_plate();
    // A second consumer of the plate is refused; spliced, it takes the
    // hole's place in the chain.
    let first = ids.hole;
    let before = doc.clone();
    assert!(matches!(
        kinds(doc.insert_feature(1, "extra", drill(ids.plate, "D2")))[..],
        [(feature, IssueKind::ConsumedTwice { .. })] if feature == first
    ));
    assert_eq!(doc, before);
    let extra = doc
        .splice_feature(1, "extra", drill(ids.plate, "D2"))
        .expect("spliced");
    assert_eq!(doc.position(extra), Some(1));
    assert!(doc.check().is_empty());
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    let area = PI * 0.008 * 0.008;
    assert_volume(&model, BodyRef::first(ids.big), volume(3.0, 0.016, area));

    // A reference to something later is refused in every way of making one.
    let later = kinds(doc.insert_feature(0, "early", drill(ids.big, "D1")));
    assert_eq!(later.len(), 1);
    assert_eq!(later[0].1, IssueKind::ForwardReference(ids.big));
    assert!(matches!(
        kinds(doc.move_feature(extra, 2))[..],
        [(feature, IssueKind::ForwardReference(id))] if feature == first && id == extra
    ));
    assert!(matches!(
        kinds(doc.replace_feature_kind(extra, drill(ids.row, "D1")))[0],
        (feature, IssueKind::ForwardReference(id)) if feature == extra && id == ids.row
    ));
    assert_eq!(
        doc.insert_feature(9, "far", drill(ids.big, "D1")),
        Err(DocError::InvalidPosition(9))
    );
    // Independent features change places; the model is the same.
    let block = FeatureKind::Block {
        placement: Placement::world().with_offset(e3("1", "1", "1")),
        size: e3("L", "L", "L"),
    };
    let aside = doc.insert_feature(0, "aside", block).expect("inserted");
    let reference = doc.regenerate();
    doc.move_feature(aside, 3).expect("moved");
    assert_eq!(doc.position(aside), Some(3));
    let moved = doc.regenerate();
    for body in [aside, ids.big].map(BodyRef::first) {
        assert_eq!(moved.measure(body), reference.measure(body));
    }
    let old = doc
        .replace_feature_kind(extra, drill(ids.plate, "D1"))
        .expect("replaced");
    assert_eq!(old, drill(ids.plate, "D2"));
    let area = PI * 0.005 * 0.005;
    let model = doc.regenerate();
    assert_volume(&model, BodyRef::first(ids.big), volume(3.0, 0.016, area));
    doc.rename_feature(extra, "corner hole").expect("renamed");
    assert_eq!(doc.feature(extra).expect("there").name, "corner hole");
    assert_round_trip(&doc);
}

#[test]
fn rollback_marks_a_prefix_and_follows_edits() {
    let (mut doc, ids) = drilled_plate();
    assert_eq!((doc.rollback(), doc.active_len()), (None, 4));
    doc.roll_back(2).expect("in range");
    let model = doc.regenerate();
    assert!(model.is_clean());
    let status: Vec<_> = model.records().iter().map(|r| &r.status).collect();
    use FeatureStatus::{Ok, RolledBack};
    assert_eq!(status, [&Ok, &Ok, &RolledBack, &RolledBack]);
    // The bodies are those of a document without the later features.
    assert_eq!(model.final_bodies(), [BodyRef::first(ids.hole)]);
    let mut short = doc.clone();
    short.roll_forward();
    short.remove_with_dependents(ids.row).expect("removed");
    let short = short.regenerate();
    let body = BodyRef::first(ids.hole);
    assert_eq!(model.export_xt(body), short.export_xt(body));
    assert_volume(&model, body, volume(1.0, 0.0, 0.0));

    // A feature added at the marker is active and takes its place in the
    // chain when the history rolls forward.
    let at = doc.active_len();
    let extra = doc
        .splice_feature(at, "extra", drill(ids.hole, "D1"))
        .expect("spliced");
    assert_eq!(doc.rollback(), Some(3));
    assert_round_trip(&doc);
    let area = PI * 0.005 * 0.005;
    let rolled = doc.regenerate();
    assert_volume(&rolled, BodyRef::first(extra), volume(1.0, 0.0, area));
    // One appended behind the marker is not active.
    let block = FeatureKind::Block {
        placement: Placement::world().with_offset(e3("1", "1", "1")),
        size: e3("L", "L", "L"),
    };
    let last = doc.add_feature("last", block);
    assert_eq!((doc.rollback(), doc.features().len()), (Some(3), 6));
    // Moving across the marker activates and deactivates.
    doc.move_feature(last, 0).expect("moved");
    assert_eq!(doc.rollback(), Some(4));
    doc.move_feature(last, 3).expect("moved");
    assert_eq!(doc.rollback(), Some(4));
    doc.move_feature(last, 5).expect("moved");
    assert_eq!(doc.rollback(), Some(3));
    // Removing on either side.
    doc.remove_feature(last).expect("removed");
    assert_eq!(doc.rollback(), Some(3));
    doc.bypass_feature(extra).expect("removed");
    assert_eq!(doc.rollback(), Some(2));
    doc.remove_with_dependents(ids.hole).expect("removed");
    // One feature is left, all of it active: no marker.
    assert_eq!((doc.rollback(), doc.active_len()), (None, 1));
    assert_eq!(doc.roll_back(2), Err(DocError::InvalidPosition(2)));
    doc.roll_back(0).expect("nothing active");
    assert!(doc.regenerate().final_bodies().is_empty());
}

/// Suppressing or failing a feature without a target to pass on blocks its
/// dependents, and nothing else.
#[test]
fn dependents_of_missing_features_are_skipped() {
    let (mut doc, ids) = drilled_plate();
    let aside = doc.add_feature(
        "aside",
        FeatureKind::Extrude {
            placement: Placement::world().with_offset(e3("1", "0", "0")),
            profile: super::rect("0", "0", "L", "W"),
            distance: e("T"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    let boss = doc.add_feature(
        "on aside",
        FeatureKind::Block {
            placement: Placement::on(PlacementBase::OnFace(FaceRef {
                body: BodyRef::first(aside),
                face: FaceName::new(aside, FaceRole::CapEnd),
            })),
            size: e3("T", "T", "T"),
        },
    );
    doc.set_suppressed(ids.plate, true).expect("suppress");
    let model = doc.regenerate();
    for (feature, input) in [
        (ids.hole, ids.plate),
        (ids.row, ids.hole),
        (ids.big, ids.row),
    ] {
        assert_eq!(
            model.status(feature),
            Some(&FeatureStatus::Skipped { input })
        );
        assert_eq!(model.blocked_by(feature), Some(ids.plate));
    }
    assert_eq!(
        model.final_bodies(),
        [BodyRef::first(aside), BodyRef::first(boss)]
    );
    assert_volume(&model, BodyRef::first(aside), 0.12 * 0.06 * 0.008);
    // Suppression survives the text format, model and all.
    let copy = Document::from_text(&doc.to_text()).expect("parses");
    assert_eq!(digest(&copy.regenerate()), digest(&model));
}

#[test]
fn configurations_are_checked_parameter_overrides() {
    let (mut doc, ids) = drilled_plate();
    doc.add_configuration("wide").expect("new");
    doc.add_configuration("plain").expect("new");
    assert_eq!(
        doc.add_configuration("wide"),
        Err(DocError::DuplicateConfiguration("wide".into()))
    );
    doc.set_override("wide", "L", "200 mm").expect("set");
    doc.set_override("wide", "D2", "D1 * 2").expect("set");
    doc.set_override("wide", "L", "240 mm").expect("replaced");
    assert_eq!(
        doc.configuration("wide").expect("there").overrides().len(),
        2
    );
    let not_found = |name: &str| DocError::Parameter(ParamError::NotFound(name.into()));
    assert_eq!(doc.set_override("wide", "Q", "1"), Err(not_found("Q")));
    assert!(matches!(
        doc.set_override("wide", "L", "1 +"),
        Err(DocError::Parameter(ParamError::Syntax { .. }))
    ));
    let unknown = DocError::UnknownConfiguration("tall".into());
    assert_eq!(doc.set_override("tall", "L", "1"), Err(unknown.clone()));
    assert_eq!(doc.configured("tall"), Err(unknown));

    // One regenerator walks the family and rebuilds what differs.
    let mut kept = Regenerator::new();
    let plain = doc.configured("plain").expect("there");
    let wide = doc.configured("wide").expect("there");
    let result = BodyRef::first(ids.big);
    kept.regenerate(&plain);
    assert_volume(kept.model(), result, volume(3.0, 0.016, 0.0));
    kept.regenerate(&wide);
    assert_volume(
        kept.model(),
        result,
        plate_volume(0.24, 0.06, 0.008, 3.0, 0.01, 0.02),
    );
    assert_eq!(digest(kept.model()), digest(&wide.regenerate()));

    // Renaming a parameter reaches the overrides, and one in use stays.
    doc.rename_parameter("D1", "small").expect("renamed");
    doc.rename_parameter("L", "long").expect("renamed");
    let overrides = doc.configuration("wide").expect("there").overrides();
    let sources: Vec<_> = overrides
        .iter()
        .map(|(n, e)| (n.as_str(), e.source()))
        .collect();
    assert_eq!(sources, [("long", "240 mm"), ("D2", "small * 2")]);
    doc.add_parameter("spare", "1").expect("new");
    doc.set_override("plain", "spare", "2").expect("set");
    assert_eq!(
        doc.remove_parameter("spare"),
        Err(DocError::Parameter(ParamError::Referenced {
            name: "spare".into(),
            by: vec!["configuration plain".into()],
        }))
    );
    assert_round_trip(&doc);
    assert_eq!(doc.clear_override("plain", "spare"), Ok(true));
    assert_eq!(doc.clear_override("plain", "spare"), Ok(false));
    doc.remove_parameter("spare").expect("free");
    let gone = doc.remove_configuration("wide").expect("removed");
    assert_eq!(gone.name(), "wide");
    assert_eq!(doc.configurations().len(), 1);
}
