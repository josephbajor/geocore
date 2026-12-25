//! Format version 4: extended sketch constraints, shells, face offsets,
//! mirrors, scales, path sweeps, body patterns, and their name steps;
//! version gating of every construct.

use super::tests::{e, e3, every_kind, every_kind_v3};
use super::*;
use crate::feature::{
    BodyRef, CombineMode, FaceRef, FeatureKind, MirrorMode, PathSegment, PatternLayout, Placement,
    PlacementBase, PolygonProfile, Profile, ShellSide,
};
use crate::naming::{FaceName, FaceRole, NameStep};
use crate::{FeatureId, SketchDef};

/// A sketch carrying every extended constraint kind next to base ones (it
/// need not solve: the format stores data), plus one feature of every
/// version-4 kind whose face names use every version-4 step.
pub(super) fn add_v4(doc: &mut Document, block: FeatureId, turned: FeatureId) {
    use ksketch::{Constraint as C, CurveId, ExtendedConstraint as X, LineSide, Sketch};
    let mut s = Sketch::new();
    let p: Vec<_> = [(0.0, 0.0), (2.0, 0.0), (2.0, 1.5), (0.0, 1.5), (1.0, 2.5)]
        .iter()
        .map(|&(x, y)| s.add_point(x, y).expect("point"))
        .collect();
    let l0 = s.add_line(p[0], p[1], false).expect("line");
    let l1 = s.add_line(p[1], p[2], false).expect("line");
    let l2 = s.add_line(p[3], p[0], true).expect("line");
    let arc = s.add_arc(p[4], p[2], p[3], true).expect("arc");
    let circle = s.add_circle(p[4], 0.25, false).expect("circle");
    s.add_constraint(C::Horizontal { line: l0 }).expect("base");
    let mut def = SketchDef::new(Placement::world(), s);
    let extended = [
        X::PointOnArc { point: p[4], arc },
        X::PointOnSegment {
            point: p[3],
            line: l1,
        },
        X::EqualAngle {
            a: l0,
            b: l1,
            c: l2,
            d: l0,
        },
        X::TangentLineCurveSided {
            line: l1,
            curve: CurveId::Arc(arc),
            side: LineSide::Left,
        },
        X::TangentLineCurveSided {
            line: l2,
            curve: CurveId::Circle(circle),
            side: LineSide::Right,
        },
    ];
    for constraint in extended {
        def.add_constraint(constraint).expect("extended");
    }
    def.add_dimension(
        X::ArcLength {
            arc,
            value: 1.0 / 3.0,
        },
        e("L / 3"),
    )
    .expect("arc length");
    def.add_dimension(
        X::SignedDistancePointLine {
            point: p[2],
            line: l0,
            value: -1e-300,
        },
        e("-L"),
    )
    .expect("signed distance");
    def.add_dimension(
        X::ParallelOffset {
            a: l0,
            b: l2,
            value: 5e-324,
        },
        e("2 mm"),
    )
    .expect("offset");
    assert_eq!(
        def.add_dimension(C::Vertical { line: l1 }, e("1")),
        Err(ksketch::SketchError::NotDimensional(
            ksketch::ConstraintId::from_raw(9)
        ))
    );
    let sketch = doc.add_feature("extended", FeatureKind::Sketch(Box::new(def)));
    let name = |feature, role, path: Vec<NameStep>| FaceName {
        feature,
        instance: 0,
        role,
        path,
    };
    let shell = doc.add_feature(
        "shell",
        FeatureKind::Shell {
            target: BodyRef::first(turned),
            open: vec![
                name(turned, FaceRole::CapEnd, vec![]),
                name(turned, FaceRole::Side(1), vec![NameStep::Split(0)]),
            ],
            thickness: e("L / 50"),
            side: ShellSide::Outward,
        },
    );
    let pressed = doc.add_feature(
        "press-pull",
        FeatureKind::OffsetFaces {
            target: BodyRef::first(shell),
            faces: vec![
                (
                    name(turned, FaceRole::Side(2), vec![NameStep::Shell(shell)]),
                    e("-1 mm"),
                ),
                (name(turned, FaceRole::CapStart, vec![]), e("L")),
            ],
        },
    );
    let mirrored = doc.add_feature(
        "mirror",
        FeatureKind::Mirror {
            target: BodyRef::first(pressed),
            plane: Placement::on(PlacementBase::OnFace(FaceRef {
                body: BodyRef::first(pressed),
                face: name(
                    block,
                    FaceRole::BlockFace(crate::BlockSide::PosX),
                    vec![NameStep::Mirror(shell), NameStep::Piece(3)],
                ),
            })),
            mode: MirrorMode::Unite,
        },
    );
    for (label, mode) in [("image", MirrorMode::Image), ("copy", MirrorMode::Copy)] {
        doc.add_feature(
            label,
            FeatureKind::Mirror {
                target: BodyRef::first(block),
                plane: Placement::on(PlacementBase::WorldYZ).with_offset(e3("0", "0", "L")),
                mode,
            },
        );
    }
    let scaled = doc.add_feature(
        "scale",
        FeatureKind::Scale {
            target: BodyRef::first(mirrored),
            center: e3("1", "-2", "L"),
            factor: e("1.5"),
        },
    );
    let swept = doc.add_feature(
        "sweep",
        FeatureKind::Sweep {
            placement: Placement::world().with_rotation(e("10 deg")),
            profile: Profile::Polygon(PolygonProfile {
                outer: vec![[e("0"), e("0")], [e("1"), e("0")], [e("0"), e("1")]],
                holes: vec![],
            }),
            path: vec![
                PathSegment::Line { length: e("L") },
                PathSegment::Arc {
                    radius: e("2 * L"),
                    angle: e("90 deg"),
                    toward: [e("1"), e("-0.5")],
                },
            ],
            mode: CombineMode::Add(BodyRef::first(scaled)),
        },
    );
    doc.add_feature(
        "sketch sweep",
        FeatureKind::Sweep {
            placement: Placement::world(),
            profile: Profile::Sketch(crate::SketchProfile {
                sketch,
                selection: crate::ProfileSelection::All,
            }),
            path: vec![PathSegment::Line { length: e("1") }],
            mode: CombineMode::NewBody,
        },
    );
    for unite in [false, true] {
        doc.add_feature(
            "body pattern",
            FeatureKind::BodyPattern {
                target: BodyRef::first(swept),
                layout: PatternLayout::Linear {
                    direction: e3("1", "0", "0"),
                    spacing: e("L"),
                    count: e("3"),
                },
                unite,
            },
        );
    }
    let instance = name(
        swept,
        FaceRole::CapEnd,
        vec![NameStep::Instance {
            feature: swept,
            instance: 2,
        }],
    );
    doc.add_feature(
        "circular body pattern",
        FeatureKind::BodyPattern {
            target: BodyRef::first(block),
            layout: PatternLayout::Circular {
                axis_origin: e3("0", "0", "0"),
                axis_direction: e3("0", "0", "1"),
                angle_step: e("60 deg"),
                count: e("6"),
            },
            unite: false,
        },
    );
    doc.add_feature(
        "offset an instance face",
        FeatureKind::OffsetFaces {
            target: BodyRef::first(swept),
            faces: vec![(instance, e("1"))],
        },
    );
}

#[test]
fn version_4_constructs_round_trip_canonically() {
    let doc = every_kind();
    let text = write_document(&doc);
    assert!(text.starts_with("kfeature-document 4\n"));
    for token in [
        "(extended-constraints",
        "(point-on-arc 4 0)",
        "(point-on-segment 3 1)",
        "(arc-length 0 0.3333333333333333)",
        "(equal-angle 0 1 2 0)",
        "(signed-distance-point-line 2 0 -1e-300)",
        "(parallel-offset 0 2 5e-324)",
        "(tangent-line-curve-sided 1 (arc 0) left)",
        "(tangent-line-curve-sided 2 (circle 0) right)",
        "(shell\n",
        "outward)",
        "(offset-faces\n",
        "(offsets\n",
        "(mirror\n",
        "unite)",
        "image))",
        "copy))",
        "(scale (body 23 0) (\"1\" \"-2\" \"L\") \"1.5\")",
        "(sweep\n",
        "(path (line \"L\") (arc \"2 * L\" \"90 deg\" (\"1\" \"-0.5\")))",
        "(body-pattern (body 27 0) (linear",
        "(circular (\"0\" \"0\" \"0\")",
        "(mirror 21)",
        "(shell 21)",
        "(piece 3)",
        "(instance 27 2)",
    ] {
        assert!(text.contains(token), "{token}\n{text}");
    }
    let parsed = parse_document(&text).expect("parses");
    assert_eq!(parsed, doc);
    assert_eq!(write_document(&parsed), text);
}

/// Every construct is refused under a header older than its version, at
/// the feature kind, and accepted from its version on; version-3 texts
/// load unchanged under their own header.
#[test]
fn constructs_are_gated_by_the_header_version() {
    let current = write_document(&every_kind());
    let under = |version: u32| {
        current.replacen(
            "kfeature-document 4",
            &format!("kfeature-document {version}"),
            1,
        )
    };
    let error = parse_document(&under(3)).expect_err("version 4 constructs under 3");
    assert!(
        matches!(
            error.kind,
            ParseErrorKind::NewerConstruct {
                construct: "sketch",
                since: 4
            }
        ),
        "{error:?}"
    );
    // Each version-4 feature alone under a version-3 header.
    let v3 = every_kind_v3();
    let v3_text = write_document(&v3).replacen("kfeature-document 4", "kfeature-document 3", 1);
    assert_eq!(parse_document(&v3_text).expect("version 3 parses"), v3);
    let doc = every_kind();
    for feature in doc.features().iter().skip(v3.features().len()) {
        let mut single = v3.clone();
        single.add_feature(&feature.name, feature.kind.clone());
        let text =
            write_document(&single).replacen("kfeature-document 4", "kfeature-document 3", 1);
        let error = parse_document(&text).expect_err(&feature.name);
        let expected = match &feature.kind {
            FeatureKind::Sketch(_) => "sketch",
            other => other.label(),
        };
        assert_eq!(
            error.kind,
            ParseErrorKind::NewerConstruct {
                construct: expected,
                since: 4
            },
            "{}",
            feature.name
        );
    }
    // A version-4 name step in a version-3 feature's face reference.
    let mut stepped = v3.clone();
    let block = v3.features()[0].id();
    stepped.add_feature(
        "on a mirrored face",
        FeatureKind::Block {
            placement: Placement::on(PlacementBase::OnFace(FaceRef {
                body: BodyRef::first(block),
                face: FaceName::new(block, FaceRole::CapEnd).with_step(NameStep::Mirror(block)),
            })),
            size: e3("1", "1", "1"),
        },
    );
    let text = write_document(&stepped).replacen("kfeature-document 4", "kfeature-document 3", 1);
    assert_eq!(
        parse_document(&text).map_err(|e| e.kind),
        Err(ParseErrorKind::NewerConstruct {
            construct: "face name",
            since: 4
        })
    );
    // Version-3 kinds and roles under a version-2 header, version-2 sketches
    // under version 1.
    let v2 = write_document(&v3).replacen("kfeature-document 4", "kfeature-document 2", 1);
    assert!(matches!(
        parse_document(&v2).map_err(|e| e.kind),
        Err(ParseErrorKind::NewerConstruct { since: 3, .. })
    ));
    let v1 = under(1);
    assert!(parse_document(&v1).is_err());
    // Malformed version-4 tokens are typed errors.
    for (from, to, expected) in [
        ("outward)", "sideways)", "inward or outward"),
        ("unite)", "merge)", "image, copy, or unite"),
        ("(path (line", "(path (spiral", "path piece"),
        ("(offsets (offset", "(offsets (offzet", "offset"),
        ("(point-on-arc", "(point-on-spiral", "extended constraint"),
        ("(arc 0) left)", "(arc 0) up)", "left or right"),
        ("(piece 3)", "(piece x)", "piece"),
    ] {
        let broken = current.replacen(from, to, 1);
        assert!(
            matches!(
                parse_document(&broken).map_err(|e| e.kind),
                Err(ParseErrorKind::Expected { expected: found, .. }) if found == expected
            ),
            "{from}: {:?}",
            parse_document(&broken).map_err(|e| e.kind)
        );
    }
}
