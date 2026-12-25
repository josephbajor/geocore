use super::*;
use crate::feature::{
    BodyRef, BooleanOp, CombineMode, FaceRef, FeatureKind, HoleDepth, PatternLayout, Placement,
    PlacementBase, PolygonProfile, Profile, RigidMotion,
};
use crate::naming::{BlockSide, FaceName, FaceRole, NameStep};
use crate::{Expr, FeatureId};

fn e(source: &str) -> Expr {
    Expr::parse(source).expect("expression")
}

fn e3(a: &str, b: &str, c: &str) -> [Expr; 3] {
    [e(a), e(b), e(c)]
}

/// A document exercising every feature kind, placement base, and name form.
fn every_kind() -> Document {
    let mut doc = Document::new();
    doc.add_parameter("L", "100 mm").expect("param");
    doc.add_parameter("quote", "L * 2 ^ 3").expect("param");
    let block = doc.add_feature(
        "block \"quoted\"\nname\t\u{1}",
        FeatureKind::Block {
            placement: Placement::on(PlacementBase::Explicit {
                origin: e3("1", "2.5e-3", "-L"),
                normal: e3("0", "0", "1"),
                x_dir: e3("1", "0", "0"),
            })
            .with_rotation(Expr::number(0.1)),
            size: e3("L", "L / 2", "1e-2"),
        },
    );
    let cyl = doc.add_feature(
        "cyl",
        FeatureKind::Cylinder {
            placement: Placement::on(PlacementBase::WorldYZ),
            radius: Expr::number(1e-7),
            height: e("3"),
        },
    );
    let face = FaceName {
        feature: block,
        instance: 2,
        role: FaceRole::BlockFace(BlockSide::NegY),
        path: vec![NameStep::Split(1), NameStep::Copy(cyl)],
    };
    let ext = doc.add_feature(
        "ext",
        FeatureKind::Extrude {
            placement: Placement::on(PlacementBase::OnFace(FaceRef {
                body: BodyRef::first(block),
                face,
            })),
            profile: Profile::Polygon(PolygonProfile {
                outer: vec![[e("0"), e("0")], [e("1"), e("0")], [e("0"), e("1")]],
                holes: vec![vec![
                    [e("0.1"), e("0.1")],
                    [e("0.2"), e("0.1")],
                    [e("0.1"), e("0.2")],
                ]],
            }),
            distance: e("-L"),
            mode: CombineMode::Add(BodyRef::first(block)),
        },
    );
    let hole = doc.add_feature(
        "hole",
        FeatureKind::Hole {
            target: BodyRef::first(ext),
            placement: Placement::on(PlacementBase::WorldZX),
            position: [e("1"), e("2")],
            diameter: e("3"),
            depth: HoleDepth::Blind(e("4")),
        },
    );
    let row = doc.add_feature(
        "row",
        FeatureKind::Pattern {
            seed: hole,
            target: BodyRef::first(hole),
            layout: PatternLayout::Circular {
                axis_origin: e3("0", "0", "0"),
                axis_direction: e3("0", "0", "1"),
                angle_step: e("30 deg"),
                count: e("6"),
            },
        },
    );
    let line = doc.add_feature(
        "line",
        FeatureKind::Pattern {
            seed: hole,
            target: BodyRef::first(row),
            layout: PatternLayout::Linear {
                direction: e3("1", "0", "0"),
                spacing: e("5"),
                count: e("2"),
            },
        },
    );
    doc.add_feature(
        "bool",
        FeatureKind::Boolean {
            op: BooleanOp::Intersect,
            target: BodyRef::first(line),
            tool: BodyRef {
                feature: cyl,
                output: 3,
            },
        },
    );
    let moved = doc.add_feature(
        "move",
        FeatureKind::Transform {
            source: BodyRef::first(cyl),
            motion: RigidMotion::translation(e3("1", "2", "3")),
            keep_original: true,
        },
    );
    doc.set_suppressed(moved, true).expect("suppress");
    doc.add_feature(
        "cut",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: Profile::Polygon(PolygonProfile {
                outer: vec![[e("0"), e("0")], [e("1"), e("0")], [e("1"), e("1")]],
                holes: vec![],
            }),
            distance: e("1"),
            mode: CombineMode::Cut(BodyRef::first(moved)),
        },
    );
    doc
}

#[test]
fn round_trip_is_exact_and_canonical() {
    let doc = every_kind();
    let text = write_document(&doc);
    assert!(text.starts_with("kfeature-document 1\n"));
    let parsed = parse_document(&text).expect("parses");
    assert_eq!(parsed, doc);
    assert_eq!(write_document(&parsed), text);
    // Whitespace and comments are not significant.
    let noisy = text.replace('\n', " \n ; comment\n  ");
    assert_eq!(parse_document(&noisy).expect("parses"), doc);
    let empty = Document::new();
    assert_eq!(
        parse_document(&write_document(&empty)).expect("empty"),
        empty
    );
}

#[test]
fn malformed_input_reports_typed_positions() {
    let good = write_document(&every_kind());
    let header = "kfeature-document 1\n";
    let cases: Vec<(String, ParseErrorKind, usize, usize)> = vec![
        (String::new(), ParseErrorKind::BadHeader, 1, 1),
        ("other 1".into(), ParseErrorKind::BadHeader, 1, 1),
        (
            "kfeature-document 9".into(),
            ParseErrorKind::UnsupportedVersion("9".into()),
            1,
            19,
        ),
        (
            format!("{header}(parameters"),
            ParseErrorKind::UnclosedList,
            2,
            1,
        ),
        (format!("{header})"), ParseErrorKind::UnbalancedClose, 2, 1),
        (
            format!("{header}(p \"abc"),
            ParseErrorKind::UnterminatedString,
            2,
            4,
        ),
        (
            format!("{header}(p \"a\\q\")"),
            ParseErrorKind::BadEscape,
            2,
            6,
        ),
        (
            format!("{header}(p \"\\u{{110000}}\")"),
            ParseErrorKind::BadEscape,
            2,
            5,
        ),
        (
            format!("{header}  #"),
            ParseErrorKind::UnexpectedChar('#'),
            2,
            3,
        ),
        (
            format!("{header}{}1{}", "(".repeat(100), ")".repeat(100)),
            ParseErrorKind::TooDeep,
            2,
            65,
        ),
        (
            format!("{header}(parameters (param \"x\" \"1 +\"))"),
            ParseErrorKind::Param(crate::ParamError::Syntax {
                name: "x".into(),
                error: crate::ExprError {
                    kind: crate::ExprErrorKind::UnexpectedEnd,
                    column: 4,
                },
            }),
            2,
            13,
        ),
        (
            format!("{header}(parameters)\n(features (feature 1 \"a\" maybe (block)))"),
            ParseErrorKind::Expected {
                expected: "true or false",
                found: "maybe".into(),
            },
            3,
            26,
        ),
        (
            format!("{header}(parameters)\n(features)"),
            ParseErrorKind::Expected {
                expected: "next-id",
                found: "end of input".into(),
            },
            3,
            1,
        ),
        (
            format!("{header}(parameters)\n(features)\n(next-id 1)\n(extra)"),
            ParseErrorKind::Expected {
                expected: "end of input",
                found: "(extra ...)".into(),
            },
            5,
            1,
        ),
    ];
    for (text, kind, line, column) in cases {
        let error = parse_document(&text).expect_err(&text);
        assert_eq!(error, ParseError { kind, line, column }, "{text}");
    }
    let duplicate = good.replacen("(feature 2 ", "(feature 1 ", 1);
    assert!(matches!(
        parse_document(&duplicate).map_err(|e| e.kind),
        Err(ParseErrorKind::Document(crate::DocError::DuplicateId(id))) if id == FeatureId::new(1)
    ));
}

/// Every truncation and every single-byte corruption of a valid document
/// either parses or fails with a typed error; none panics.
#[test]
fn truncations_and_corruptions_never_panic() {
    let good = write_document(&every_kind());
    for cut in (0..good.len()).filter(|&i| good.is_char_boundary(i)) {
        let _ = parse_document(good.get(..cut).unwrap_or_default());
    }
    let bytes = good.as_bytes();
    for (i, replacement) in
        (0..bytes.len()).zip([b')', b'(', b'"', b'x', b' ', b'\\'].iter().cycle())
    {
        let mut corrupted = bytes.to_vec();
        if let Some(byte) = corrupted.get_mut(i) {
            *byte = *replacement;
        }
        if let Ok(text) = String::from_utf8(corrupted) {
            let _ = parse_document(&text);
        }
    }
}
