use super::*;
use crate::feature::{
    BodyRef, BooleanOp, CombineMode, FaceRef, FeatureKind, HoleDepth, PatternLayout, Placement,
    PlacementBase, PolygonProfile, Profile, RigidMotion,
};
use crate::naming::{BlockSide, FaceName, FaceRole, NameStep, PieceNames};
use crate::{Expr, FeatureId};

pub(super) fn e(source: &str) -> Expr {
    Expr::parse(source).expect("expression")
}

pub(super) fn e3(a: &str, b: &str, c: &str) -> [Expr; 3] {
    [e(a), e(b), e(c)]
}

/// A document exercising every feature kind, placement base, and name form.
pub(crate) fn every_kind() -> Document {
    let (mut doc, block, turned) = every_kind_v3_parts();
    super::tests_v4::add_v4(&mut doc, block, turned);
    doc
}

/// Every construct of format version 3.
pub(super) fn every_kind_v3() -> Document {
    every_kind_v3_parts().0
}

fn every_kind_v3_parts() -> (Document, FeatureId, FeatureId) {
    let mut doc = Document::new();
    // What a document says by itself is gated by its own version.
    doc.set_piece_names(PieceNames::ByPosition);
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
            options: Box::default(),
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
            options: Box::default(),
        },
    );
    let sketch = add_sketches(&mut doc, block);
    let turned = add_revolved(&mut doc, block, sketch);
    add_blends(&mut doc, block, turned);
    (doc, block, turned)
}

/// Chamfer and fillet with edge references in both forms, one naming a
/// blend face with a split step.
fn add_blends(doc: &mut Document, block: FeatureId, turned: FeatureId) {
    use crate::EdgeRef;
    let side = |role| FaceName::new(turned, role);
    let chamfer = doc.add_feature(
        "chamfer",
        FeatureKind::Chamfer {
            target: BodyRef::first(turned),
            edges: vec![
                EdgeRef::between(side(FaceRole::Side(2)), side(FaceRole::CapEnd)),
                EdgeRef::nth(
                    side(FaceRole::Side(0)),
                    FaceName::new(block, FaceRole::BlockFace(crate::BlockSide::NegY)),
                    3,
                ),
            ],
            distance: e("L / 20"),
            shape: crate::ChamferShape::Equal,
        },
    );
    doc.add_feature(
        "fillet",
        FeatureKind::Fillet {
            target: BodyRef::first(chamfer),
            edges: vec![EdgeRef::between(
                FaceName::new(chamfer, FaceRole::Blend(1)).with_step(NameStep::Split(1)),
                side(FaceRole::Side(1)),
            )],
            radius: e("2 mm"),
        },
    );
}

/// Version-3 constructs: sphere, cone, and torus features placed on faces
/// with the new roles, and revolves with both axis forms and both extents.
fn add_revolved(doc: &mut Document, block: FeatureId, sketch: FeatureId) -> FeatureId {
    use crate::feature::{RevolveAxis, RevolveExtent};
    let on = |feature: FeatureId, role: FaceRole| {
        Placement::on(PlacementBase::OnFace(FaceRef {
            body: BodyRef::first(block),
            face: FaceName {
                feature,
                instance: 3,
                role,
                path: vec![NameStep::Split(2)],
            },
        }))
    };
    let ball = doc.add_feature(
        "ball",
        FeatureKind::Sphere {
            placement: on(block, FaceRole::TorusFace),
            radius: e("L / 4"),
        },
    );
    let cone = doc.add_feature(
        "cone",
        FeatureKind::Cone {
            placement: on(ball, FaceRole::SphereFace).with_rotation(e("-1.5e-3")),
            base_radius: e("3 mm"),
            top_radius: e("1e-3"),
            height: e("L"),
        },
    );
    doc.add_feature(
        "torus",
        FeatureKind::Torus {
            placement: on(cone, FaceRole::ConeSide),
            major_radius: e("2 * L"),
            minor_radius: Expr::number(0.25),
        },
    );
    let turned = doc.add_feature(
        "turned polygon",
        FeatureKind::Revolve {
            placement: Placement::on(PlacementBase::WorldZX).with_offset(e3("1", "0", "-2")),
            profile: Profile::Polygon(PolygonProfile {
                outer: vec![[e("1"), e("0")], [e("2"), e("0")], [e("2"), e("L")]],
                holes: vec![],
            }),
            axis: RevolveAxis::Points([[e("0"), e("-1")], [e("1e-3"), e("L")]]),
            extent: RevolveExtent::Angle(e("-270 deg")),
            mode: CombineMode::NewBody,
        },
    );
    doc.add_feature(
        "turned sketch",
        FeatureKind::Revolve {
            placement: Placement::world(),
            profile: Profile::Sketch(crate::SketchProfile {
                sketch,
                selection: crate::ProfileSelection::All,
            }),
            axis: RevolveAxis::SketchLine(ksketch::LineId::from_raw(2)),
            extent: RevolveExtent::Full,
            mode: CombineMode::Cut(BodyRef::first(turned)),
        },
    )
}

/// A sketch using every entity and constraint kind (it need not solve:
/// the format stores it as data), placed on a sketch-generated face, and
/// extrusions of its profiles with both selection kinds.
fn add_sketches(doc: &mut Document, block: FeatureId) -> FeatureId {
    use ksketch::{Constraint as C, CurveId, ProfileSource, Sketch, TangencyKind};
    doc.set_combine_strategy(crate::CombineStrategy::CertifiedThenGeneral);
    let mut s = Sketch::new();
    let p: Vec<_> = [
        (0.0, 0.0),
        (1.5, -0.0),
        (1e-7, 2.25),
        (-3.0, 1e300),
        (0.1, 0.2),
        (0.3, 0.7),
    ]
    .iter()
    .map(|&(x, y)| s.add_point(x, y).expect("point"))
    .collect();
    let l0 = s.add_line(p[0], p[1], false).expect("line");
    let l1 = s.add_line(p[1], p[2], false).expect("line");
    let l2 = s.add_line(p[2], p[3], true).expect("line");
    let gone = s.add_line(p[3], p[0], false).expect("line");
    s.remove_line(gone).expect("remove");
    let circle = CurveId::Circle(s.add_circle(p[4], 0.1 + 0.2, false).expect("circle"));
    let arc = s.add_arc(p[5], p[1], p[2], true).expect("arc");
    let arc_curve = CurveId::Arc(arc);
    let constraints = [
        C::Coincident { a: p[0], b: p[1] },
        C::PointOnLine {
            point: p[2],
            line: l0,
        },
        C::PointOnCurve {
            point: p[3],
            curve: circle,
        },
        C::Midpoint {
            point: p[4],
            line: l1,
        },
        C::Horizontal { line: l0 },
        C::Vertical { line: l1 },
        C::HorizontalPoints { a: p[0], b: p[2] },
        C::VerticalPoints { a: p[1], b: p[3] },
        C::Parallel { a: l0, b: l2 },
        C::Perpendicular { a: l0, b: l1 },
        C::Collinear { a: l1, b: l2 },
        C::TangentLineCurve {
            line: l0,
            curve: arc_curve,
        },
        C::TangentCurves {
            a: circle,
            b: arc_curve,
            kind: TangencyKind::External,
        },
        C::TangentCurves {
            a: arc_curve,
            b: circle,
            kind: TangencyKind::Internal,
        },
        C::Concentric {
            a: circle,
            b: arc_curve,
        },
        C::EqualLength { a: l0, b: l2 },
        C::EqualRadius {
            a: circle,
            b: arc_curve,
        },
        C::Symmetric {
            a: p[0],
            b: p[3],
            axis: l1,
        },
        C::Fix {
            point: p[5],
            x: -0.0,
            y: 1.0 / 3.0,
        },
        C::Distance {
            a: p[0],
            b: p[4],
            value: 0.1,
        },
        C::DistancePointLine {
            point: p[5],
            line: l2,
            value: 0.0,
        },
        C::HorizontalDistance {
            a: p[0],
            b: p[5],
            value: -2.5e-3,
        },
        C::VerticalDistance {
            a: p[1],
            b: p[5],
            value: 7.0,
        },
        C::Length {
            line: l1,
            value: 123.456,
        },
        C::Angle {
            a: l0,
            b: l1,
            value: -4.0,
        },
        C::Radius {
            curve: circle,
            value: 5e-324,
        },
        C::Diameter {
            curve: arc_curve,
            value: f64::MAX,
        },
    ];
    let mut ids = Vec::new();
    for constraint in constraints {
        ids.push(s.add_constraint(constraint).expect("constraint"));
    }
    let face = FaceName {
        feature: block,
        instance: 1,
        role: FaceRole::SketchSide(ProfileSource::Arc(arc)),
        path: vec![NameStep::Split(0)],
    };
    let def = crate::SketchDef::new(
        Placement::on(PlacementBase::OnFace(FaceRef {
            body: BodyRef::first(block),
            face,
        }))
        .with_offset(e3("0", "0", "1 mm")),
        s,
    )
    .bind(ids[23], e("L / 2"))
    .bind(ids[24], e("30 deg"))
    .with_rule(crate::ConstraintRule::AllowUnderConstrained);
    let sketch = doc.add_feature("every constraint", FeatureKind::Sketch(Box::new(def)));
    for (name, selection) in [
        ("all", crate::ProfileSelection::All),
        (
            "containing",
            crate::ProfileSelection::Containing(ProfileSource::Circle(
                ksketch::CircleId::from_raw(0),
            )),
        ),
    ] {
        doc.add_feature(
            name,
            FeatureKind::Extrude {
                placement: Placement::world().with_rotation(e("pi / 2")),
                profile: Profile::Sketch(crate::SketchProfile { sketch, selection }),
                distance: e("-L"),
                mode: CombineMode::NewBody,
                options: Box::default(),
            },
        );
    }
    sketch
}

#[test]
fn version_1_documents_still_parse_with_the_certified_strategy() {
    let current = write_document(&every_kind());
    let mut old = Document::new();
    old.set_piece_names(PieceNames::ByPosition);
    old.add_parameter("L", "100 mm").expect("param");
    old.add_feature(
        "block",
        FeatureKind::Block {
            placement: Placement::world(),
            size: e3("L", "L", "L"),
        },
    );
    old.set_combine_strategy(crate::CombineStrategy::Certified);
    let text = write_document(&old);
    let v1 = text
        .replacen("kfeature-document 4", "kfeature-document 1", 1)
        .replacen("(settings (combine-strategy certified))\n", "", 1);
    let parsed = parse_document(&v1).expect("version 1 parses");
    assert_eq!(parsed, old);
    assert_eq!(parsed.combine_strategy(), crate::CombineStrategy::Certified);
    assert!(current.contains("(settings (combine-strategy certified-then-general))"));
    // Invalid sketch data is a typed sketch error at the sketch.
    let dangling = current.replacen("(l 0 0 1 false)", "(l 0 0 77 false)", 1);
    assert!(matches!(
        parse_document(&dangling).map_err(|e| e.kind),
        Err(ParseErrorKind::Sketch(ksketch::SketchError::UnknownPoint(
            _
        )))
    ));
    let infinite = current.replacen("(p 0 0.0 0.0)", "(p 0 inf 0.0)", 1);
    assert!(matches!(
        parse_document(&infinite).map_err(|e| e.kind),
        Err(ParseErrorKind::Expected {
            expected: "finite number",
            ..
        })
    ));
    assert!(matches!(
        parse_document(&current.replacen("certified-then-general", "best", 1)).map_err(|e| e.kind),
        Err(ParseErrorKind::Expected {
            expected: "combine strategy",
            ..
        })
    ));
}

/// A version-2 text (every construct that version knew) still loads, to
/// the same document the current writer would describe; version-3 tokens
/// in a corrupted revolve are typed errors.
#[test]
fn version_2_documents_still_load() {
    let mut doc = Document::new();
    doc.add_parameter("L", "100 mm").expect("param");
    let block = doc.add_feature(
        "block",
        FeatureKind::Block {
            placement: Placement::world(),
            size: e3("L", "L", "L"),
        },
    );
    add_sketches(&mut doc, block);
    let v2 = write_document(&doc).replacen("kfeature-document 4", "kfeature-document 2", 1);
    assert_eq!(parse_document(&v2).expect("version 2 parses"), doc);
    let current = write_document(&every_kind());
    for (from, to, expected) in [
        ("(full-turn)", "(half-turn)", "revolve extent"),
        ("(axis-line 2)", "(axis-ray 2)", "revolve axis"),
        ("(torus-face)", "(donut-face)", "face role"),
        ("(blend 1)", "(blend x)", "edge index"),
        ("(edges", "(edgez", "edges"),
    ] {
        let broken = current.replacen(from, to, 1);
        assert!(
            matches!(
                parse_document(&broken).map_err(|e| e.kind),
                Err(ParseErrorKind::Expected { expected: found, .. }) if found == expected
            ),
            "{from}"
        );
    }
}

#[test]
fn round_trip_is_exact_and_canonical() {
    let doc = every_kind();
    let text = write_document(&doc);
    assert!(text.starts_with("kfeature-document 4\n"));
    let headed = |head: &str| {
        [' ', '\n']
            .iter()
            .any(|next| text.contains(&format!("({head}{next}")))
    };
    for head in [
        "sphere",
        "cone",
        "torus",
        "revolve",
        "axis-points",
        "chamfer",
        "fillet",
        "edges",
        "edge",
    ] {
        assert!(headed(head), "{head}");
    }
    for token in [
        "(axis-line 2)",
        "(full-turn)",
        "(angle \"-270 deg\")",
        "(cone-side)",
        "(sphere-face)",
        "(torus-face)",
        "(blend 1)",
        "\"L / 20\"",
    ] {
        assert!(text.contains(token), "{token}");
    }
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
