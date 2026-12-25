//! Parameters behind derived sketch operations, measured lengths behind
//! later features, and edits that would flip a sketch.

use ksketch::{
    BranchFlip, Constraint as C, ConstraintId, ExtendedConstraint as X, LineId, PointId,
    ProfileSource, Sketch, StallCause,
};

use super::blends::{all_named, params};
use super::incremental::digest;
use super::sketch_failures::sketch_failure;
use super::{assert_measured_volume, assert_round_trip, e, e3, tilted};
use crate::{
    BodyRef, CombineMode, DocError, Document, EvalError, FeatureId, FeatureKind, FeatureStatus,
    IssueKind, ParamError, Placement, Profile, ProfileSelection, Regenerator, SketchDef,
    SketchProfile,
};

const PI: f64 = core::f64::consts::PI;

/// A rectangle with a fixed corner, its corners, sides, and the two lengths.
fn rectangle(w: f64, h: f64) -> (Sketch, [PointId; 4], [LineId; 4], [ConstraintId; 2]) {
    let mut s = Sketch::new();
    let p =
        [(0.0, 0.0), (w, 0.0), (w, h), (0.0, h)].map(|(x, y)| s.add_point(x, y).expect("point"));
    let l = [0, 1, 2, 3].map(|i| s.add_line(p[i], p[(i + 1) % 4], false).expect("line"));
    s.fix_point(p[0]).expect("fix");
    for i in [0, 2] {
        s.add_constraint(C::Horizontal { line: l[i] })
            .expect("horizontal");
        s.add_constraint(C::Vertical { line: l[i + 1] })
            .expect("vertical");
    }
    let sizes = [(l[0], w), (l[1], h)].map(|(line, value)| {
        s.add_constraint(C::Length { line, value })
            .expect("a length")
    });
    (s, p, l, sizes)
}

pub(super) fn extrude(sketch: FeatureId, distance: &str) -> FeatureKind {
    FeatureKind::Extrude {
        placement: Placement::world(),
        profile: Profile::Sketch(SketchProfile {
            sketch,
            selection: ProfileSelection::All,
        }),
        distance: e(distance),
        mode: CombineMode::NewBody,
        options: Box::default(),
    }
}

/// A frame: a rectangle with two fillets of radius `r` and a chamfer with
/// setbacks `c0`, `c1`, less its own inward offset by `d`.
#[test]
fn parameters_drive_fillets_a_chamfer_and_a_chain_offset() {
    let (mut s, p, l, sizes) = rectangle(0.08, 0.05);
    let fillets = [p[1], p[2]].map(|corner| s.fillet(corner, 0.012).expect("fillet"));
    let chamfer = s.chamfer(p[0], [0.01, 0.014]).expect("chamfer");
    assert_eq!(chamfer.segments[0], ProfileSource::Line(l[0]));
    // Counter-clockwise from the chamfer, so that inward is to the left.
    let outline = [
        ProfileSource::Line(chamfer.line),
        ProfileSource::Line(l[0]),
        ProfileSource::Arc(fillets[0].arc),
        ProfileSource::Line(l[1]),
        ProfileSource::Arc(fillets[1].arc),
        ProfileSource::Line(l[2]),
        ProfileSource::Line(l[3]),
    ];
    let chain = s.offset_chain(&outline, 0.004).expect("offset");
    assert!(chain.dimensions.len() > 1);
    for placement in [Placement::world(), tilted()] {
        let mut def = SketchDef::new(placement, s.clone())
            .bind(sizes[0], e("w"))
            .bind(sizes[1], e("h"));
        for fillet in &fillets {
            def = def.bind(fillet.radius, e("r"));
        }
        def.bind_chamfer(&chamfer, [e("c0"), e("c1")]);
        def.bind_chain(&chain, &e("d")).expect("negates");
        let mut doc = Document::new();
        let mut names = None;
        let mut body = None;
        for [w, h, r, c0, c1, d] in [
            [0.08, 0.05, 0.012, 0.01, 0.014, 0.004],
            [0.08, 0.05, 0.012, 0.01, 0.014, 0.001],
            [0.08, 0.05, 0.02, 0.01, 0.014, 0.007],
            [0.12, 0.045, 0.015, 0.02, 0.008, 0.006],
            [0.06, 0.07, 0.008, 0.012, 0.012, 0.0075],
        ] {
            let values = [
                ("w", w),
                ("h", h),
                ("r", r),
                ("c0", c0),
                ("c1", c1),
                ("d", d),
            ];
            params(&mut doc, &values);
            let body = *body.get_or_insert_with(|| {
                let sketch = doc.add_feature("sketch", FeatureKind::Sketch(Box::new(def.clone())));
                BodyRef::first(doc.add_feature("frame", extrude(sketch, "5 mm")))
            });
            let model = doc.regenerate();
            assert!(model.is_clean(), "{d}: {:?}", model.records());
            let round = |r: f64| 2.0 * (1.0 - PI / 4.0) * r * r;
            let outer = w * h - round(r) - c0 * c1 / 2.0;
            // The chamfer's line, moved in by `d`, cuts a similar triangle
            // off the corner at `(d, d)`.
            let similar = 1.0 + d * (1.0 / (c0 * c0) + 1.0 / (c1 * c1)).sqrt() - d / c0 - d / c1;
            let inner =
                (w - 2.0 * d) * (h - 2.0 * d) - round(r - d) - similar * similar * c0 * c1 / 2.0;
            assert_measured_volume(&model, body, 0.005 * (outer - inner));
            let found = all_named(&model, body);
            assert_eq!(found.len(), 2 * 7 + 2);
            assert_eq!(*names.get_or_insert_with(|| found.clone()), found);
        }
        assert_round_trip(&doc);
    }
}

/// A right triangle whose legs are dimensioned and whose hypotenuse and
/// angle are measured; blocks that use the measured values.
fn measuring() -> (Document, [FeatureId; 5]) {
    let mut doc = Document::new();
    params(
        &mut doc,
        &[("a", 0.03), ("b", 0.04), ("t", 0.01), ("q", 0.02)],
    );
    let mut s = Sketch::new();
    let p = [(0.0, 0.0), (0.03, 0.0), (0.0, 0.04)].map(|(x, y)| s.add_point(x, y).expect("point"));
    let l = [0, 1, 2].map(|i| s.add_line(p[i], p[(i + 1) % 3], false).expect("line"));
    s.fix_point(p[0]).expect("fix");
    let mut def = SketchDef::new(Placement::world(), s);
    def.add_constraint(C::Horizontal { line: l[0] })
        .expect("horizontal");
    def.add_constraint(C::Vertical { line: l[2] })
        .expect("vertical");
    for (line, value, source) in [(l[0], 0.03, "a"), (l[2], 0.04, "b")] {
        def.add_dimension(C::Length { line, value }, e(source))
            .expect("length");
    }
    let (line, value) = (l[1], 0.0);
    def.add_measure("slant", C::Length { line, value })
        .expect("measured");
    def.add_measure("lean", X::Direction { line, value })
        .expect("measured");
    let sketch = doc.add_feature("triangle", FeatureKind::Sketch(Box::new(def)));
    let prism = doc.add_feature("prism", extrude(sketch, "t"));
    let block = |doc: &mut Document, name: &str, x: &str, height: &str| {
        let kind = FeatureKind::Block {
            placement: Placement::world().with_offset(e3(x, "0", "0")),
            size: e3("q", "q", height),
        };
        doc.add_feature(name, kind)
    };
    let tall = block(&mut doc, "tall", "1", "slant");
    let steep = block(&mut doc, "steep", "2", "lean / 10");
    let aside = block(&mut doc, "aside", "3", "t");
    (doc, [sketch, prism, tall, steep, aside])
}

#[test]
fn measured_values_drive_later_features_and_only_their_change_rebuilds_them() {
    let (mut doc, [sketch, prism, tall, steep, aside]) = measuring();
    assert_eq!(doc.check(), []);
    assert_round_trip(&doc);
    assert_eq!(doc.dependents(sketch), [prism, tall, steep]);
    let mut kept = Regenerator::new();
    let step = |doc: &Document, kept: &mut Regenerator| {
        let fresh = digest(&doc.regenerate());
        assert_eq!(digest(kept.regenerate(doc)), fresh);
        kept.report().built.clone()
    };
    let check = |doc: &Document, kept: &Regenerator| {
        let scope = doc.parameters().evaluate().scope;
        let [a, b, t, q] = ["a", "b", "t", "q"].map(|name| scope.get(name).expect("a value"));
        let model = kept.model();
        assert!(model.is_clean(), "{:?}", model.records());
        let slant = (a * a + b * b).sqrt();
        let lean = PI - kcore::math::atan2(b, a);
        for (body, volume) in [
            (prism, a * b / 2.0 * t),
            (tall, q * q * slant),
            (steep, q * q * lean / 10.0),
            (aside, q * q * t),
        ] {
            assert_measured_volume(model, BodyRef::first(body), volume);
        }
        assert!((model.scope().get("slant").expect("measured") - slant).abs() < 1e-12);
    };
    assert_eq!(step(&doc, &mut kept), [sketch, prism, tall, steep, aside]);
    check(&doc, &kept);
    // The measured values change with the sketch.
    params(&mut doc, &[("a", 0.05)]);
    assert_eq!(step(&doc, &mut kept), [sketch, prism, tall, steep]);
    check(&doc, &kept);
    // What measures nothing new rebuilds nothing.
    params(&mut doc, &[("t", 0.02)]);
    assert_eq!(step(&doc, &mut kept), [prism, aside]);
    check(&doc, &kept);
    // Another sketch with the same measured values: its own dependants run
    // again, those of the values do not.
    let Some(FeatureKind::Sketch(def)) = doc.feature_mut(sketch).map(|f| &mut f.kind) else {
        panic!("a sketch");
    };
    def.placement = Placement::world().with_offset(e3("0", "0", "q"));
    assert_eq!(step(&doc, &mut kept), [sketch, prism]);
    check(&doc, &kept);
    // Without the sketch its dependants wait for it, and come back unbuilt.
    doc.set_suppressed(sketch, true).expect("known");
    assert_eq!(step(&doc, &mut kept), []);
    for id in [prism, tall, steep] {
        let waiting = FeatureStatus::Skipped { input: sketch };
        assert_eq!(kept.model().status(id), Some(&waiting));
    }
    doc.set_suppressed(sketch, false).expect("known");
    assert_eq!(step(&doc, &mut kept), []);
    check(&doc, &kept);
}

#[test]
fn measure_names_are_references_like_any_other() {
    let (mut doc, [sketch, _, tall, _, _]) = measuring();
    let slant = || "slant".to_owned();
    // The sketch cannot go, move behind its users, or lose the measure.
    let Err(DocError::WouldBreak(issues)) = doc.remove_feature(sketch) else {
        panic!("removed");
    };
    let missing = |name: &str| IssueKind::UnknownParameter(name.to_owned());
    assert!(
        issues
            .iter()
            .any(|i| i.feature == tall && i.kind == missing("slant"))
    );
    let Err(DocError::WouldBreak(issues)) = doc.move_feature(sketch, 4) else {
        panic!("moved");
    };
    assert!(
        issues
            .iter()
            .any(|i| i.feature == tall && i.kind == IssueKind::ForwardReference(sketch))
    );
    let mut bare = doc.feature(sketch).expect("known").kind.clone();
    if let FeatureKind::Sketch(def) = &mut bare {
        def.measures.clear();
    }
    assert!(doc.replace_feature_kind(sketch, bare).is_err());
    // One name space with the parameters.
    let taken = Err(DocError::Parameter(ParamError::Duplicate(slant())));
    assert_eq!(doc.add_parameter("slant", "1"), taken);
    assert_eq!(doc.rename_parameter("t", "slant"), taken);
    let duplicate = Err(DocError::Parameter(ParamError::Duplicate("a".to_owned())));
    assert_eq!(doc.rename_measure("slant", "a"), duplicate);
    doc.rename_measure("slant", "long_side").expect("free");
    assert_eq!(doc.check(), []);
    assert!(doc.regenerate().is_clean());
    // A parameter comes before every sketch and cannot read one.
    doc.add_parameter("early", "long_side").expect("syntax");
    let model = doc.regenerate();
    let error = EvalError::UnknownName("long_side".to_owned());
    let name = "early".to_owned();
    let expected = ParamError::Eval { name, error };
    assert_eq!(model.parameter_errors().get("early"), Some(&expected));
    // The sketch itself comes before its own measures; bad names are named.
    let edit = |change: &dyn Fn(&mut SketchDef)| {
        let mut doc = doc.clone();
        let Some(FeatureKind::Sketch(def)) = doc.feature_mut(sketch).map(|f| &mut f.kind) else {
            panic!("a sketch");
        };
        change(def);
        let model = doc.regenerate();
        match model.status(sketch) {
            Some(FeatureStatus::Failed(crate::FeatureFailure::Reference(kind))) => kind.clone(),
            other => panic!("{other:?}"),
        }
    };
    let own = edit(&|def| def.bindings[0].value = e("long_side"));
    assert_eq!(own, IssueKind::ForwardReference(sketch));
    let named = |name: &'static str| edit(&move |def| name.clone_into(&mut def.measures[0].name));
    assert_eq!(named("t"), IssueKind::DuplicateMeasure("t".to_owned()));
    assert_eq!(
        named("lean"),
        IssueKind::DuplicateMeasure("lean".to_owned())
    );
    assert_eq!(named("2x"), IssueKind::InvalidMeasure("2x".to_owned()));
    // A measure of nothing.
    let Some(FeatureKind::Sketch(def)) = doc.feature_mut(sketch).map(|f| &mut f.kind) else {
        panic!("a sketch");
    };
    def.measures[0].dimension = ksketch::DrivenId::from_raw(7);
    let model = doc.regenerate();
    let failure = sketch_failure(model.status(sketch));
    assert!(matches!(failure, crate::SketchFailure::Measure { name, .. } if name == "long_side"));
}

/// A slice of radius 50 mm from the `x` axis to a spoke, dimensioned as
/// `dimension` of its arc and spoke says.
fn slice<D: Into<ksketch::AnyConstraint>>(
    dimension: impl Fn(ksketch::ArcId, LineId, f64) -> D,
) -> (SketchDef, ksketch::ArcId) {
    let mut s = Sketch::new();
    let turn: f64 = 0.2;
    let (sin, cos) = kcore::math::sincos(turn);
    let p = [(0.0, 0.0), (0.05, 0.0), (0.05 * cos, 0.05 * sin)]
        .map(|(x, y)| s.add_point(x, y).expect("point"));
    s.fix_point(p[0]).expect("fix");
    s.fix_point(p[1]).expect("fix");
    let arc = s.add_arc(p[0], p[1], p[2], false).expect("arc");
    s.add_line(p[0], p[1], false).expect("line");
    let line = s.add_line(p[0], p[2], false).expect("line");
    let mut def = SketchDef::new(Placement::world(), s);
    def.add_dimension(dimension(arc, line, turn), e("turn"))
        .expect("an angle");
    (def, arc)
}

/// A disc of radius 20 mm standing on a line, its centre 50 mm from a point
/// at height `turn` over the line.
fn standing_disc() -> SketchDef {
    let mut s = Sketch::new();
    let p = [(-0.05, 0.0), (0.05, 0.0), (0.0, 0.02), (0.05, 0.02)]
        .map(|(x, y)| s.add_point(x, y).expect("point"));
    s.fix_point(p[0]).expect("fix");
    s.fix_point(p[1]).expect("fix");
    let line = s.add_line(p[0], p[1], true).expect("line");
    let curve = s.add_circle(p[3], 0.02, false).expect("circle").into();
    let mut def = SketchDef::new(Placement::world(), s);
    def.add_constraint(C::TangentLineCurve { line, curve })
        .expect("tangent");
    let (a, b) = (p[0], p[2]);
    for constraint in [
        C::Radius { curve, value: 0.02 },
        C::HorizontalDistance { a, b, value: 0.05 },
        C::Distance {
            a: b,
            b: p[3],
            value: 0.05,
        },
    ] {
        def.add_constraint(constraint).expect("constraint");
    }
    def.add_dimension(C::VerticalDistance { a, b, value: 0.02 }, e("turn"))
        .expect("height");
    def
}

#[test]
fn an_edit_that_would_flip_a_sketch_is_a_typed_failure() {
    let (slice, arc) = slice(|_, line, value| X::Direction { line, value });
    let disc = standing_disc();
    let slice_area = |t: f64| 0.05 * 0.05 * t / 2.0;
    let disc_area = |_: f64| PI * 0.02 * 0.02;
    type Case<'a> = (
        SketchDef,
        Vec<BranchFlip>,
        &'a dyn Fn(f64) -> f64,
        [f64; 3],
        [f64; 2],
    );
    let cases: [Case<'_>; 2] = [
        // A direction half a turn and more from the drawn one is reached
        // the other way round, through a slice of no width.
        (
            slice,
            vec![BranchFlip::Arc(arc)],
            &slice_area,
            [0.2, 1.5, 3.0],
            [-0.2, 3.5],
        ),
        (
            disc,
            vec![],
            &disc_area,
            [0.02, 0.065, -0.025],
            // Only a disc hanging from the line reaches this low. The
            // sketcher follows the standing one to where it ends and
            // stalls there, on this side: it does not name the side as a
            // flip (`BranchFlip::Side`) after a gradual approach.
            [-0.05, -0.065],
        ),
    ];
    for (def, flips, area, good, bad) in cases {
        let mut doc = Document::new();
        params(&mut doc, &[("turn", good[0])]);
        let before = doc.add_feature(
            "before",
            FeatureKind::Block {
                placement: Placement::world(),
                size: e3("1", "1", "1"),
            },
        );
        let sketch = doc.add_feature("sketch", FeatureKind::Sketch(Box::new(def)));
        let body = doc.add_feature("body", extrude(sketch, "0.01"));
        let mut kept = Regenerator::new();
        for turn in good {
            params(&mut doc, &[("turn", turn)]);
            let model = kept.regenerate(&doc);
            assert!(model.is_clean(), "{turn}: {:?}", model.records());
            assert_measured_volume(model, BodyRef::first(body), 0.01 * area(turn));
        }
        for turn in bad {
            params(&mut doc, &[("turn", turn)]);
            let model = kept.regenerate(&doc);
            let failure = sketch_failure(model.status(sketch));
            let diagnosis = failure.diagnosis().expect("diagnosed");
            assert_eq!(diagnosis.flips, flips, "{turn} {failure:?}");
            let crate::SketchFailure::NotSolved { report, .. } = failure else {
                panic!("{failure:?}");
            };
            let ksketch::SolveStatus::NotConverged { cause } = report.status else {
                panic!("{:?}", report.status);
            };
            assert_eq!(cause == StallCause::BranchFlip, !flips.is_empty());
            // What came before stands, what follows waits.
            assert_measured_volume(model, BodyRef::first(before), 1.0);
            let waiting = FeatureStatus::Skipped { input: sketch };
            assert_eq!(model.status(body), Some(&waiting));
            assert_eq!(kept.report().built, [sketch]);
            assert_eq!(kept.report().reused, [before]);
        }
        params(&mut doc, &[("turn", good[0])]);
        let model = kept.regenerate(&doc);
        assert_measured_volume(model, BodyRef::first(body), 0.01 * area(good[0]));
    }
}

/// Dimensioned by its sweep, the slice follows past half a turn.
#[test]
fn an_arc_follows_its_sweep_past_half_a_turn() {
    let (def, _) = slice(|arc, _, value| X::ArcSweep { arc, value });
    let mut doc = Document::new();
    params(&mut doc, &[("turn", 0.2)]);
    let sketch = doc.add_feature("sketch", FeatureKind::Sketch(Box::new(def)));
    let body = doc.add_feature("body", extrude(sketch, "0.01"));
    for turn in [0.2, 3.0, 3.5, 6.0, 0.01] {
        params(&mut doc, &[("turn", turn)]);
        let model = doc.regenerate();
        assert!(model.is_clean(), "{turn}: {:?}", model.records());
        let volume = 0.01 * 0.05 * 0.05 * turn / 2.0;
        assert_measured_volume(&model, BodyRef::first(body), volume);
    }
}
