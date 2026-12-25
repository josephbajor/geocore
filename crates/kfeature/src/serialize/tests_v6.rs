//! Format version 6: the options of an extrusion, the unequal chamfers and
//! the names of walls and corners.

use super::tests::{e, every_kind};
use super::tests_v5::{kinds_v5, under};
use super::*;
use crate::feature::{
    BodyRef, ChamferShape, CombineMode, ExtrudeDraft, ExtrudeExtent, ExtrudeOptions, ExtrudeWall,
    FeatureKind, Placement,
};
use crate::naming::edges::EdgeRef;
use crate::naming::{FaceName, FaceRole, NameStep};
use crate::tests::rect;

/// Each version-6 construct in each of its variants.
pub(crate) fn kinds_v6(doc: &Document) -> Vec<FeatureKind> {
    let first = doc.features()[0].id();
    let side = |i| FaceName::new(first, FaceRole::Side(i));
    let extrude = |options| FeatureKind::Extrude {
        placement: Placement::world(),
        profile: rect("0", "0", "L", "L"),
        distance: e("L"),
        mode: CombineMode::NewBody,
        options: Box::new(options),
    };
    let backward = || ExtrudeExtent::TwoSided {
        backward: e("L / 2"),
    };
    let draft = |folded| {
        let angle = e("3 deg");
        Some(ExtrudeDraft { angle, folded })
    };
    let wall = || {
        let (outward, inward) = (e("1 mm"), e("0"));
        Some(ExtrudeWall { outward, inward })
    };
    let none = ExtrudeOptions::default;
    let mut out: Vec<FeatureKind> = [
        ExtrudeOptions {
            extent: ExtrudeExtent::Symmetric,
            ..none()
        },
        ExtrudeOptions {
            extent: backward(),
            ..none()
        },
        ExtrudeOptions {
            draft: draft(false),
            ..none()
        },
        ExtrudeOptions {
            offset: Some(e("-1 mm")),
            ..none()
        },
        ExtrudeOptions {
            wall: wall(),
            ..none()
        },
        ExtrudeOptions {
            extent: backward(),
            draft: draft(true),
            offset: Some(e("L / 10")),
            wall: wall(),
        },
    ]
    .map(extrude)
    .into();
    let chamfer = |target, edge: EdgeRef, shape| FeatureKind::Chamfer {
        target: BodyRef::first(target),
        edges: vec![edge],
        distance: e("1 mm"),
        shape,
    };
    let edge = || EdgeRef::between(side(0), side(1));
    out.push(chamfer(
        first,
        edge(),
        ChamferShape::Distances {
            other: e("2 mm"),
            reference: side(0),
        },
    ));
    out.push(chamfer(
        first,
        edge(),
        ChamferShape::Angle {
            angle: e("30 deg"),
            reference: side(1),
        },
    ));
    for inner in [false, true] {
        let wall = side(0).with_step(NameStep::Wall { inner });
        let corner = wall.with_step(NameStep::Corner);
        let edge = EdgeRef::between(wall, corner);
        out.push(chamfer(first, edge, ChamferShape::Equal));
    }
    out
}

#[test]
fn version_6_constructs_round_trip_and_are_gated() {
    let base = every_kind();
    let mut full = base.clone();
    for kind in kinds_v5(&base).into_iter().chain(kinds_v6(&base)) {
        full.add_feature("new", kind);
    }
    for kind in kinds_v6(&base) {
        let mut doc = base.clone();
        doc.add_feature("new", kind.clone());
        let text = write_document(&doc);
        assert!(text.starts_with("kfeature-document 6\n"), "{kind:?}");
        let parsed = parse_document(&text).expect("parses");
        assert_eq!(parsed, doc);
        assert_eq!(write_document(&parsed), text);
        let plain =
            matches!(&kind, FeatureKind::Chamfer { shape, .. } if *shape == ChamferShape::Equal);
        let construct = if plain { "face name" } else { kind.label() };
        for older in 4..6 {
            let error = parse_document(&under(&text, older)).expect_err("newer");
            let since = 6;
            let expected = ParseErrorKind::NewerConstruct { construct, since };
            assert_eq!(error.kind, expected, "{kind:?}");
        }
        // Taken back, the document is written in its own version again.
        let id = doc.features().last().expect("added").id();
        doc.remove_feature(id).expect("last");
        assert!(write_document(&doc).starts_with("kfeature-document 4\n"));
    }
    let text = write_document(&full);
    assert_eq!(parse_document(&text).expect("parses"), full);
    // On one line, whatever the layout.
    let text = text.split_whitespace().collect::<Vec<_>>().join(" ");
    let text = text.replacen(" (settings", "\n(settings", 1);
    for token in [
        "(new-body) (symmetric))",
        "(new-body) (backward \"L / 2\"))",
        "(new-body) (draft \"3 deg\" through))",
        "(new-body) (offset \"-1 mm\"))",
        "(new-body) (wall \"1 mm\" \"0\"))",
        "(backward \"L / 2\") (draft \"3 deg\" folded) (offset \"L / 10\") (wall \"1 mm\" \"0\"))",
        "\"1 mm\" (other-distance \"2 mm\" (face 1 0 (side 0))))",
        "\"1 mm\" (angle \"30 deg\" (face 1 0 (side 1))))",
        "(face 1 0 (side 0) (wall outer) (corner))",
        "(face 1 0 (side 0) (wall inner) (corner))",
    ] {
        assert!(text.contains(token), "{token}\n{text}");
    }
    for (from, to, expected) in [
        ("(symmetric)", "(symmetrical)", "extrude option"),
        (
            "(symmetric)",
            "(symmetric) (symmetric)",
            "extrude options once each, in order",
        ),
        (
            "(symmetric)",
            "(wall \"1\" \"1\") (symmetric)",
            "extrude options once each, in order",
        ),
        ("(symmetric)", "(symmetric 1)", "end of list"),
        ("through))", "across))", "draft plane"),
        ("(wall outer)", "(wall sideways)", "wall side"),
        ("(other-distance", "(another-distance", "chamfer shape"),
        (
            "(angle \"30 deg\" (face 1 0 (side 1)))",
            "(angle \"30 deg\")",
            "reference face",
        ),
    ] {
        assert!(text.contains(from), "{from}");
        let error = parse_document(&text.replacen(from, to, 1)).expect_err(to);
        assert!(
            matches!(error.kind, ParseErrorKind::Expected { expected: e, .. } if e == expected),
            "{to}: {error}"
        );
    }
}
