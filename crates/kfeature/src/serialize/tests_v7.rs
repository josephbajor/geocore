//! Format version 7: free-form sketch geometry with its constraints, driven
//! dimensions and named measures.

use ksketch::{
    AnyConstraint, Constraint, CurveId, ExtendedConstraint as X, ProfileSource, Sketch, SplineKind,
};

use super::tests::every_kind;
use super::tests_v5::under;
use super::*;
use crate::feature::{CombineMode, FeatureKind, Placement, Profile};
use crate::naming::{FaceName, FaceRole};
use crate::sketch::{ProfileSelection, SketchDef, SketchProfile};
use crate::tests::e;

/// Every free-form entity, every version-7 constraint, driven dimensions of
/// both constraint families, and gaps in every id space. Not meant to solve.
fn everything() -> SketchDef {
    let mut s = Sketch::new();
    let p: Vec<_> = (0..12u32)
        .map(|i| {
            let x = f64::from(i);
            s.add_point(x / 7.0, x * x / 30.0 + 0.1).expect("point")
        })
        .collect();
    let line = s.add_line(p[0], p[1], false).expect("line");
    let circle = s.add_circle(p[2], 0.3, true).expect("circle");
    let arc = s.add_arc(p[3], p[4], p[5], false).expect("arc");
    // Removed again: its id stays used.
    let gone = s.add_ellipse(p[0], p[1], 0.7, true).expect("ellipse");
    s.remove_ellipse(gone).expect("live");
    let ellipse = s.add_ellipse(p[6], p[7], 0.1 + 0.2, true).expect("ellipse");
    let part = (s.add_elliptic_arc(ellipse, p[7], p[8], false)).expect("elliptic arc");
    let spline = (s.add_spline(SplineKind::Interpolated, &p[8..11], false)).expect("spline");
    s.set_spline_handles(spline, None, Some(p[11]))
        .expect("handles");
    s.add_spline(SplineKind::Control, &p[0..5], true)
        .expect("spline");
    let (on_line, on_spline) = (ProfileSource::Line(line), ProfileSource::Spline(spline));
    let value = 0.1;
    let constraints = [
        X::ArcSweep { arc, value: 1.25 },
        X::Direction { line, value: -0.5 },
        X::RadiusOffset {
            a: CurveId::Circle(circle),
            b: CurveId::Arc(arc),
            value: -1e-3,
        },
        X::Rotated {
            center: p[0],
            point: p[1],
            image: p[2],
            value,
        },
        X::EqualOffset {
            a: p[0],
            b: p[1],
            c: p[1],
            d: p[2],
        },
        X::MidpointOf {
            point: p[1],
            a: p[0],
            b: p[2],
        },
        X::PointOnEllipse {
            point: p[9],
            ellipse,
        },
        X::PointOnEllipticArc {
            point: p[10],
            arc: part,
        },
        X::PointOnSpline {
            point: p[5],
            spline,
        },
        X::SemiAxis { ellipse, value },
        X::MinorSemiAxis { ellipse, value },
        X::TangentLineEllipse { line, ellipse },
        X::TangentAt {
            point: p[8],
            a: ProfileSource::EllipticArc(part),
            b: on_spline,
        },
        X::CurvatureAt {
            point: p[8],
            a: on_spline,
            b: ProfileSource::EllipticArc(part),
        },
    ];
    let mut def = SketchDef::new(Placement::world(), s);
    let mut ids = Vec::new();
    for c in constraints {
        ids.push(def.add_constraint(c).expect("constraint"));
    }
    def = def.bind(ids[9], e("L / 3"));
    for (name, dimension) in [
        ("run", Constraint::Length { line, value: 0.0 }.into()),
        ("sweep", X::ArcSweep { arc, value: 0.0 }.into()),
    ] {
        let dimension: AnyConstraint = dimension;
        def.add_measure(name, dimension).expect("driven");
    }
    let unused = X::SemiAxis {
        ellipse,
        value: 0.0,
    };
    let unused = def.sketch.add_driven_dimension(unused).expect("driven");
    def.sketch.remove_driven_dimension(unused).expect("live");
    assert!(def.sketch.any_constraint(ids[0]).is_ok() && on_line != on_spline);
    def
}

/// Documents that need version 7, each with what an older header refuses.
pub(crate) fn documents_v7(base: &Document) -> Vec<(Document, &'static str)> {
    let mut out = Vec::new();
    let sketch = |def: SketchDef| {
        let mut doc = base.clone();
        doc.add_feature("sketch", FeatureKind::Sketch(Box::new(def)));
        (doc, "sketch")
    };
    let full = everything();
    out.push(sketch(full.clone()));
    // Each constraint, entity and counter needs the version by itself.
    for (_, c) in full.sketch.extended_constraints() {
        if !matches!(
            c,
            X::ArcSweep { .. }
                | X::Direction { .. }
                | X::RadiusOffset { .. }
                | X::Rotated { .. }
                | X::EqualOffset { .. }
                | X::MidpointOf { .. }
        ) {
            continue;
        }
        let mut s = full.sketch.snapshot();
        (s.ellipses, s.elliptic_arcs, s.splines, s.driven) = Default::default();
        (s.next_ellipse, s.next_elliptic_arc) = (0, 0);
        (s.next_spline, s.next_driven) = (0, 0);
        s.extended_constraints = vec![(ksketch::ConstraintId::from_raw(0), c)];
        let s = Sketch::from_snapshot(&s).expect("consistent");
        out.push(sketch(SketchDef::new(Placement::world(), s)));
    }
    let mut counted = Sketch::new();
    let [a, b] = [0.0, 1.0].map(|x| counted.add_point(x, 0.0).expect("point"));
    let gone = counted.add_ellipse(a, b, 1.0, false).expect("ellipse");
    counted.remove_ellipse(gone).expect("live");
    out.push(sketch(SketchDef::new(Placement::world(), counted)));
    // Selecting and naming by a free-form entity.
    let (doc, _) = sketch(full.clone());
    let id = doc.features().last().expect("added").id();
    let source = (full
        .sketch
        .splines()
        .map(|(id, _)| ProfileSource::Spline(id)))
    .next()
    .expect("a spline");
    let mut selecting = base.clone();
    selecting.add_feature(
        "extrude",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: Profile::Sketch(SketchProfile {
                sketch: id,
                selection: ProfileSelection::Containing(source),
            }),
            distance: e("L"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    out.push((selecting, "extrude"));
    let mut naming = base.clone();
    let first = base.features()[0].id();
    naming.add_feature(
        "open",
        FeatureKind::Shell {
            target: crate::BodyRef::first(first),
            open: vec![FaceName::new(first, FaceRole::SketchSide(source))],
            thickness: e("L"),
            side: crate::ShellSide::Inward,
        },
    );
    out.push((naming, "face name"));
    out.extend(super::tests_shapes::documents(base));
    out
}

#[test]
fn version_7_constructs_round_trip_and_are_gated() {
    for (doc, construct) in documents_v7(&every_kind()) {
        let text = write_document(&doc);
        assert!(text.starts_with("kfeature-document 7\n"), "{construct}");
        let parsed = parse_document(&text).expect("parses");
        assert_eq!(parsed, doc);
        assert_eq!(write_document(&parsed), text);
        for older in 4..7 {
            let error = parse_document(&under(&text, older)).expect_err("newer");
            let since = 7;
            let expected = ParseErrorKind::NewerConstruct { construct, since };
            assert_eq!(error.kind, expected);
        }
        // Taken back, the document is written in its own version again.
        let mut doc = doc;
        doc.remove_feature(doc.features().last().expect("added").id())
            .expect("last");
        assert!(write_document(&doc).starts_with("kfeature-document 4\n"));
    }
}

#[test]
fn the_sketch_tables_have_one_spelling_and_typed_errors() {
    let mut doc = Document::new();
    doc.add_feature("sketch", FeatureKind::Sketch(Box::new(everything())));
    let text = write_document(&doc);
    let text = text.split_whitespace().collect::<Vec<_>>().join(" ");
    let text = text.replacen(" (settings", "\n(settings", 1);
    assert_eq!(parse_document(&text).expect("parses"), doc);
    for token in [
        "(arc-sweep 0 1.25)",
        "(direction 0 -0.5)",
        "(radius-offset (circle 0) (arc 0) -0.001)",
        "(rotated 0 1 2 0.1)",
        "(equal-offset 0 1 1 2)",
        "(midpoint-of 1 0 2)",
        "(point-on-ellipse 9 1)",
        "(point-on-elliptic-arc 10 0)",
        "(point-on-spline 5 0)",
        "(semi-axis 1 0.1)",
        "(minor-semi-axis 1 0.1)",
        "(tangent-line-ellipse 0 1)",
        "(tangent-at 8 (elliptic-arc 0) (spline 0))",
        "(curvature-at 8 (spline 0) (elliptic-arc 0))",
        "(ellipses (e 1 6 7 0.30000000000000004 true))",
        "(elliptic-arcs (ea 0 1 7 8 false))",
        "(s 0 interpolated (8 9 10) none 11 false)",
        "(s 1 control (0 1 2 3 4) none none true)",
        "(driven (d 0 (length 0 0.0)) (d 1 (arc-sweep 0 0.0)))",
        "(next-free-form 2 1 2 3)",
        "(measures (measure \"run\" 0) (measure \"sweep\" 1))",
    ] {
        assert!(text.contains(token), "{token}\n{text}");
    }
    for (from, to, expected) in [
        ("(semi-axis 1 0.1)", "(semi-axis 1)", "value"),
        (
            "(tangent-at 8 (elliptic-arc 0)",
            "(tangent-at 8 (oval 0)",
            "sketch entity",
        ),
        (
            "interpolated (8 9 10)",
            "drawn (8 9 10)",
            "interpolated or control",
        ),
        ("(8 9 10) none", "(8 9 10) free", "point id or none"),
        ("(ellipses", "(ovals", "next"),
        ("(measure \"run\" 0)", "(measure run 0)", "measure name"),
        (
            "(next-free-form 2 1 2 3)",
            "(next-free-form 2 1 2)",
            "next driven dimension id",
        ),
        (
            "(d 0 (length 0 0.0))",
            "(d 0 (width 0 0.0))",
            "extended constraint",
        ),
    ] {
        assert!(text.contains(from), "{from}");
        let error = parse_document(&text.replacen(from, to, 1)).expect_err(to);
        assert!(
            matches!(error.kind, ParseErrorKind::Expected { expected: e, .. } if e == expected),
            "{to}: {error}"
        );
    }
    // Rebuilt through the sketch's own validation.
    for (from, to) in [
        ("(point-on-ellipse 9 1)", "(point-on-ellipse 9 0)"),
        ("(d 0 (length 0 0.0))", "(d 0 (horizontal 0))"),
        ("(next-free-form 2 1", "(next-free-form 1 1"),
    ] {
        let error = parse_document(&text.replacen(from, to, 1)).expect_err(to);
        assert!(matches!(error.kind, ParseErrorKind::Sketch(_)), "{error}");
    }
}
