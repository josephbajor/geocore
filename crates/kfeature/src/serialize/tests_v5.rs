//! Format version 5: draft, moved and replaced faces, the rollback marker
//! and configurations; and older texts written back in their own version.

use super::tests::{e, e3, every_kind, every_kind_v3};
use super::tests_v6::kinds_v6;
use super::*;
use crate::document::CombineStrategy;
use crate::feature::{BodyRef, FaceSurface, FeatureKind, Placement, RigidMotion};
use crate::naming::{FaceName, FaceRole, NameStep};

/// Each version-5 feature kind with each of its variants.
pub(crate) fn kinds_v5(doc: &Document) -> Vec<FeatureKind> {
    let first = doc.features()[0].id();
    let target = BodyRef::first(first);
    let face = FaceName::new(first, FaceRole::Side(1));
    let split = face.with_step(NameStep::Split(1));
    let mut out = vec![
        FeatureKind::Draft {
            target,
            faces: vec![face.clone(), split.clone()],
            neutral: Placement::world().with_offset(e3("0", "0", "L")),
            angle: e("3 deg"),
        },
        FeatureKind::MoveFaces {
            target,
            faces: vec![split],
            motion: RigidMotion {
                translation: e3("L", "0", "1 mm"),
                axis: e3("0", "1", "0"),
                angle: e("-L"),
            },
        },
    ];
    let surfaces = [
        FaceSurface::Plane,
        FaceSurface::Cylinder { radius: e("2 * L") },
        FaceSurface::Sphere { radius: e("L") },
    ];
    out.extend(surfaces.map(|surface| FeatureKind::ReplaceFace {
        target,
        face: face.clone(),
        placement: Placement::world().with_rotation(e("L")),
        surface,
    }));
    out
}

pub(super) fn under(text: &str, version: u32) -> String {
    let (_, rest) = text.split_once('\n').expect("a header line");
    format!("{MAGIC} {version}\n{rest}")
}

#[test]
fn version_5_constructs_round_trip_and_are_gated() {
    let base = every_kind();
    assert!(write_document(&base).starts_with("kfeature-document 4\n"));
    let mut full = base.clone();
    let mut variants = Vec::new();
    for kind in kinds_v5(&base) {
        let mut single = base.clone();
        single.add_feature("new", kind.clone());
        full.add_feature("new", kind.clone());
        variants.push((single, kind.label()));
    }
    let mut rolled = base.clone();
    rolled.roll_back(2).expect("in range");
    full.roll_back(3).expect("in range");
    variants.push((rolled, "rollback"));
    let mut configured = base.clone();
    for doc in [&mut configured, &mut full] {
        doc.add_configuration("M8 \"long\"").expect("new");
        doc.add_configuration("empty").expect("new");
        doc.set_override("M8 \"long\"", "L", "80 mm").expect("set");
    }
    variants.push((configured, "configurations"));
    for (doc, construct) in variants {
        let text = write_document(&doc);
        assert!(text.starts_with("kfeature-document 5\n"), "{construct}");
        let parsed = parse_document(&text).expect(construct);
        assert_eq!(parsed, doc, "{construct}");
        assert_eq!(write_document(&parsed), text, "{construct}");
        let error = parse_document(&under(&text, 4)).expect_err(construct);
        assert_eq!(
            error.kind,
            ParseErrorKind::NewerConstruct {
                construct,
                since: 5
            }
        );
    }
    let text = write_document(&full);
    for token in [
        "(settings (combine-strategy certified-then-general) (rollback 3))",
        "(configurations (configuration \"M8 \\\"long\\\"\" (set \"L\" \"80 mm\")) (configuration \"empty\"))",
        "(draft",
        "(faces (face 1 0 (side 1)) (face 1 0 (side 1) (split 1)))",
        "(move-faces",
        "(motion (\"L\" \"0\" \"1 mm\") (\"0\" \"1\" \"0\") \"-L\")",
        "(replace-face",
        "(plane)",
        "(cylinder \"2 * L\")",
        "(sphere \"L\")",
    ] {
        assert!(text.contains(token), "{token}\n{text}");
    }
    assert_eq!(parse_document(&text).expect("parses"), full);

    // Malformed version-5 lists are typed errors.
    use crate::document::DocError as D;
    let features = full.features().len();
    for (from, to, expected) in [
        ("(rollback 3)", "(rollback 999)", D::InvalidPosition(999)),
        (
            "(configuration \"empty\")",
            "(configuration \"M8 \\\"long\\\"\")",
            D::DuplicateConfiguration("M8 \"long\"".into()),
        ),
        (
            "(set \"L\" \"80 mm\")",
            "(set \"Q\" \"80 mm\")",
            D::Parameter(ParamError::NotFound("Q".into())),
        ),
    ] {
        let error = parse_document(&text.replacen(from, to, 1)).expect_err(to);
        assert_eq!(error.kind, ParseErrorKind::Document(expected));
    }
    for (from, to, expected) in [
        ("(rollback 3)", "(rollback x)", "feature count"),
        ("(rollback 3)", "(rollbock 3)", "rollback"),
        ("(rollback 3)", "(rollback 3) 1", "end of list"),
        ("(plane)", "(plain)", "face surface"),
        ("(set \"L\"", "(put \"L\"", "set"),
        (
            "(configuration \"empty\")",
            "(configuration)",
            "configuration name",
        ),
    ] {
        let error = parse_document(&text.replacen(from, to, 1)).expect_err(to);
        assert!(
            matches!(error.kind, ParseErrorKind::Expected { expected: e, .. } if e == expected),
            "{to}: {error}"
        );
    }
    // A marker at the end is no marker.
    let end = text.replacen("(rollback 3)", &format!("(rollback {features})"), 1);
    assert_eq!(parse_document(&end).expect("parses").rollback(), None);
    // An identity counter that would overflow is refused.
    let next = format!("(next-id {})", full.next_id());
    let huge = text.replacen(&next, &format!("(next-id {})", u64::MAX), 1);
    assert_eq!(
        parse_document(&huge).map_err(|e| e.kind),
        Err(ParseErrorKind::Document(D::IdCounter))
    );
}

/// The last document each older version could express, in the text its
/// writer produced: it loads and is written back byte for byte, also after
/// an edit that needs nothing newer, and moves up only when one does.
#[test]
fn older_texts_keep_their_version() {
    let mut plain = Document::new();
    plain.set_piece_names(crate::PieceNames::ByPosition);
    plain.add_parameter("L", "100 mm").expect("new");
    let size = e3("L", "L", "L");
    let block = plain.add_feature(
        "block",
        FeatureKind::Block {
            placement: Placement::world(),
            size,
        },
    );
    plain.set_suppressed(block, true).expect("there");
    plain.set_combine_strategy(CombineStrategy::Certified);
    let v2 = under(&write_document(&plain), 2);
    let v1 = under(&v2, 1).replacen("(settings (combine-strategy certified))\n", "", 1);
    let v3 = under(&write_document(&every_kind_v3()), 3);
    let v4 = write_document(&every_kind());
    let mut newest = every_kind();
    for kind in kinds_v5(&newest) {
        newest.add_feature("new", kind);
    }
    newest.add_configuration("wide").expect("new");
    let v5 = write_document(&newest);
    for kind in kinds_v6(&newest) {
        newest.add_feature("new", kind);
    }
    let v6 = write_document(&newest);
    assert!(v6.starts_with("kfeature-document 6\n"));
    for (version, text) in (1..).zip([v1, v2, v3, v4, v5, v6]) {
        let mut doc = parse_document(&text).expect("loads");
        assert_eq!(write_document(&doc), text, "version {version}");
        doc.set_parameter("L", "120 mm").expect("set");
        let edited = text.replacen("\"L\" \"100 mm\"", "\"L\" \"120 mm\"", 1);
        assert_eq!(write_document(&doc), edited, "version {version}");
        // The general strategy needs settings, a rollback needs version 5.
        doc.set_combine_strategy(CombineStrategy::General);
        let head = |doc: &Document| {
            let text = write_document(doc);
            assert_eq!(&parse_document(&text).expect("parses"), doc);
            text.lines().next().unwrap_or_default().to_owned()
        };
        assert_eq!(head(&doc), format!("{MAGIC} {}", version.max(2)));
        doc.roll_back(0).expect("in range");
        assert_eq!(head(&doc), format!("{MAGIC} {}", version.max(5)));
    }
}
