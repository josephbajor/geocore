//! A document saved and loaded again is the document: it regenerates to the
//! same solids, measures and names bit for bit, and is saved as the same
//! text. For every kind of sketch entity and constraint, driven and driving,
//! on a sketch whose points stand where the constraints want them.
//! `examples/parametric-part` does the same for its catalogue of parts.

use std::collections::BTreeSet;

use ksketch::{
    AnyConstraint, Constraint as C, CurveId, ExtendedConstraint as X, LineId, LineSide, PointId,
    ProfileSource, Sketch, SplineKind, TangencyKind,
};

use super::incremental::digest;
use super::{assert_sound, assert_volume, e, tilted};
use crate::{
    BodyRef, CombineMode, Document, FeatureId, FeatureKind, Placement, Profile, ProfileSelection,
    SketchDef, SketchProfile, parse_document, write_document,
};

const PI: f64 = core::f64::consts::PI;
/// Sketch unit, metres.
const U: f64 = 0.01;

/// Load what `doc` is saved as and compare everything both show.
#[track_caller]
pub(super) fn assert_same_when_loaded(doc: &Document) -> crate::RegenResult {
    let text = write_document(doc);
    let loaded = parse_document(&text).expect("loads");
    assert_eq!(&loaded, doc);
    assert_eq!(write_document(&loaded), text);
    let (model, again) = (doc.regenerate(), loaded.regenerate());
    assert_eq!(digest(&model), digest(&again));
    for feature in doc.features() {
        assert_eq!(model.sketch(feature.id()), again.sketch(feature.id()));
    }
    model
}

/// Every kind of entity, all points fixed, next to a rectangle of
/// `4 x 3` units; and one constraint of every kind that holds there, with
/// the value it has if it is a dimension.
fn fixture() -> (Sketch, Vec<AnyConstraint>) {
    let mut s = Sketch::new();
    let mut at = |x: f64, y: f64| {
        let point = s.add_point(x * U, y * U).expect("point");
        s.fix_point(point).expect("fix");
        point
    };
    let corners = [(-9., 0.), (-5., 0.), (-5., 3.), (-9., 3.)].map(|(x, y)| at(x, y));
    let [o, middle, right] = [0., 4., 8.].map(|x| at(x, 0.));
    let [over, over_right] = [0., 8.].map(|x| at(x, 3.));
    let again = at(0., 0.);
    let up = at(0., 4.);
    let beyond = [10., 14.].map(|x| at(x, 0.));
    let axis = [-1., 1.].map(|y| at(4., y));
    let under = [2., 6.].map(|x| at(x, 6.));
    let [centre, beside, rim] = [(4., 8.), (8., 8.), (6., 8.)].map(|(x, y)| at(x, y));
    let [bow, bow_from, bow_to, on_bow] =
        [(20., 0.), (25., 0.), (20., 5.), (23., 4.)].map(|(x, y)| at(x, y));
    let [oval, vertex, top, on_oval] =
        [(30., 0.), (35., 0.), (30., 3.), (33., 2.4)].map(|(x, y)| at(x, y));
    let lid = [28., 32.].map(|x| at(x, 3.));
    let through = [(40., 0.), (42., 1.), (44., 0.)].map(|(x, y)| at(x, y));
    let run_in = [48., 58.].map(|x| at(x, 0.));
    let bent = [(50., 0.), (51., 0.), (52., 1.), (53., 3.)].map(|(x, y)| at(x, y));
    let eased = [(60., 0.), (61., 0.), (62., 0.), (63., 2.)].map(|(x, y)| at(x, y));
    let handle = at(41., 2.);

    let mut line = |a: PointId, b: PointId| s.add_line(a, b, true).expect("line");
    let base = line(o, right);
    let ceiling = line(over, over_right);
    let (left_wall, right_wall) = (line(o, over), line(right, over_right));
    let further = line(beyond[0], beyond[1]);
    let mirror = line(axis[0], axis[1]);
    let floor = line(under[0], under[1]);
    let lid = line(lid[0], lid[1]);
    let into: [LineId; 2] = [line(run_in[0], bent[0]), line(run_in[1], eased[0])];
    for i in 0..4 {
        s.add_line(corners[i], corners[(i + 1) % 4], false)
            .expect("line");
    }
    let mut circle = |c: PointId, r: f64| s.add_circle(c, r * U, true).expect("circle");
    let [inner, outer, next] =
        [(centre, 2.), (centre, 3.), (beside, 2.)].map(|(c, r)| CurveId::Circle(circle(c, r)));
    let arc = s.add_arc(bow, bow_from, bow_to, true).expect("arc");
    let ellipse = s.add_ellipse(oval, vertex, 3. * U, true).expect("ellipse");
    let part = s
        .add_elliptic_arc(ellipse, vertex, top, true)
        .expect("elliptic arc");
    let spline = s
        .add_spline(SplineKind::Interpolated, &through, true)
        .expect("spline");
    s.set_spline_handles(spline, Some(handle), None)
        .expect("handle");
    let [bent_spline, eased_spline] = [bent, eased]
        .map(|p| ProfileSource::Spline(s.add_spline(SplineKind::Control, &p, true).expect("s")));

    let quarter = PI / 2.0;
    let base_kinds = [
        C::Coincident { a: o, b: again },
        C::PointOnLine {
            point: beyond[0],
            line: base,
        },
        C::PointOnCurve {
            point: rim,
            curve: inner,
        },
        C::Midpoint {
            point: middle,
            line: base,
        },
        C::Horizontal { line: base },
        C::Vertical { line: left_wall },
        C::HorizontalPoints { a: o, b: middle },
        C::VerticalPoints { a: o, b: over },
        C::Parallel {
            a: base,
            b: ceiling,
        },
        C::Perpendicular {
            a: base,
            b: left_wall,
        },
        C::Collinear {
            a: base,
            b: further,
        },
        C::TangentLineCurve {
            line: floor,
            curve: inner,
        },
        C::TangentCurves {
            a: inner,
            b: next,
            kind: TangencyKind::External,
        },
        C::Concentric { a: inner, b: outer },
        C::EqualLength {
            a: left_wall,
            b: right_wall,
        },
        C::EqualRadius { a: inner, b: next },
        C::Symmetric {
            a: o,
            b: right,
            axis: mirror,
        },
        C::Fix {
            point: middle,
            x: 4. * U,
            y: 0.,
        },
        C::Distance {
            a: o,
            b: right,
            value: 8. * U,
        },
        C::DistancePointLine {
            point: over,
            line: base,
            value: 3. * U,
        },
        C::HorizontalDistance {
            a: right,
            b: o,
            value: -8. * U,
        },
        C::VerticalDistance {
            a: o,
            b: over,
            value: 3. * U,
        },
        C::Length {
            line: base,
            value: 8. * U,
        },
        C::Angle {
            a: base,
            b: left_wall,
            value: quarter,
        },
        C::Radius {
            curve: inner,
            value: 2. * U,
        },
        C::Diameter {
            curve: outer,
            value: 6. * U,
        },
    ];
    let extended = [
        X::PointOnArc { point: on_bow, arc },
        X::PointOnSegment {
            point: middle,
            line: base,
        },
        X::ArcLength {
            arc,
            value: 5. * U * quarter,
        },
        X::EqualAngle {
            a: base,
            b: left_wall,
            c: ceiling,
            d: right_wall,
        },
        X::SignedDistancePointLine {
            point: axis[0],
            line: base,
            value: -U,
        },
        X::ParallelOffset {
            a: base,
            b: ceiling,
            value: 3. * U,
        },
        X::TangentLineCurveSided {
            line: floor,
            curve: inner,
            side: LineSide::Left,
        },
        X::ArcSweep {
            arc,
            value: quarter,
        },
        X::Direction {
            line: left_wall,
            value: quarter,
        },
        X::RadiusOffset {
            a: inner,
            b: outer,
            value: U,
        },
        X::Rotated {
            center: o,
            point: middle,
            image: up,
            value: quarter,
        },
        X::EqualOffset {
            a: o,
            b: middle,
            c: middle,
            d: right,
        },
        X::MidpointOf {
            point: middle,
            a: o,
            b: right,
        },
        X::PointOnEllipse {
            point: on_oval,
            ellipse,
        },
        X::PointOnEllipticArc {
            point: on_oval,
            arc: part,
        },
        X::PointOnSpline {
            point: through[1],
            spline,
        },
        X::SemiAxis {
            ellipse,
            value: 5. * U,
        },
        X::MinorSemiAxis {
            ellipse,
            value: 3. * U,
        },
        X::TangentLineEllipse { line: lid, ellipse },
        X::TangentAt {
            point: bent[0],
            a: ProfileSource::Line(into[0]),
            b: bent_spline,
        },
        X::CurvatureAt {
            point: eased[0],
            a: ProfileSource::Line(into[1]),
            b: eased_spline,
        },
    ];
    let all = (base_kinds.into_iter().map(AnyConstraint::from))
        .chain(extended.into_iter().map(AnyConstraint::from))
        .collect();
    (s, all)
}

/// The rectangle of the fixture over `H`.
fn solid(def: SketchDef) -> (Document, FeatureId, BodyRef) {
    let mut doc = Document::new();
    doc.add_parameter("H", "2 mm").expect("new");
    let sketch = doc.add_feature("sketch", FeatureKind::Sketch(Box::new(def)));
    let block = doc.add_feature(
        "block",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: Profile::Sketch(SketchProfile {
                sketch,
                selection: ProfileSelection::All,
            }),
            distance: e("H"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    (doc, sketch, BodyRef::first(block))
}

fn dimension(constraint: &AnyConstraint) -> Option<f64> {
    match constraint {
        AnyConstraint::Base(c) => c.dimension(),
        AnyConstraint::Extended(c) => c.dimension(),
    }
}

/// `Debug` name of the variant.
fn kind(constraint: &AnyConstraint) -> String {
    let text = match constraint {
        AnyConstraint::Base(c) => format!("{c:?}"),
        AnyConstraint::Extended(c) => format!("{c:?}"),
    };
    text.split([' ', '{']).next().unwrap_or_default().to_owned()
}

#[test]
fn every_constraint_kind_survives_saving() {
    let (sketch, constraints) = fixture();
    // The number of kinds the sketcher has today: 26 and 21.
    let kinds: BTreeSet<String> = constraints.iter().map(kind).collect();
    assert_eq!(kinds.len(), 47, "{kinds:?}");
    let volume = 12.0 * U * U * 0.002;
    // One at a time, a dimension by a parameter.
    for (i, constraint) in constraints.iter().enumerate() {
        let place = if i % 2 == 0 {
            Placement::world()
        } else {
            tilted()
        };
        let mut def = SketchDef::new(place, sketch.clone());
        let added = match dimension(constraint) {
            Some(_) => def.add_dimension(*constraint, e("value")).map(drop),
            None => def.add_constraint(*constraint).map(drop),
        };
        added.unwrap_or_else(|error| panic!("{constraint:?}: {error}"));
        let (mut doc, id, body) = solid(def);
        if let Some(value) = dimension(constraint) {
            doc.add_parameter("value", &format!("{value:?}"))
                .expect("new");
        }
        let model = assert_same_when_loaded(&doc);
        assert_sound(&model);
        assert_volume(&model, body, volume);
        let solved = model.sketch(id).expect("solved");
        assert!(
            solved.diagnostics.conflicting.is_empty(),
            "{constraint:?} {:?}",
            solved.diagnostics
        );
    }
}

/// Every dimension measured instead of driving, and used by a later feature.
#[test]
fn every_driven_dimension_survives_saving() {
    let (sketch, constraints) = fixture();
    let mut def = SketchDef::new(tilted(), sketch);
    // The circles' sizes and the ellipse's second axis are not points'.
    let sizes = ["Radius", "EqualRadius", "Diameter", "MinorSemiAxis"];
    for constraint in constraints
        .iter()
        .filter(|c| sizes.contains(&kind(c).as_str()))
    {
        def.add_constraint(*constraint).expect("size");
    }
    let mut expected = Vec::new();
    for constraint in &constraints {
        if let Some(value) = dimension(constraint) {
            let name = format!("m_{}", kind(constraint));
            def.add_measure(&name, *constraint).expect("a dimension");
            expected.push((name, value));
        }
    }
    assert_eq!(expected.len(), 17);
    let (mut doc, id, body) = solid(def);
    doc.set_parameter("H", "2 mm").expect("there");
    let FeatureKind::Extrude { distance, .. } =
        &mut doc.feature_mut(body.feature).expect("there").kind
    else {
        panic!("an extrusion");
    };
    *distance = e("H + m_Length + m_SemiAxis");
    let model = assert_same_when_loaded(&doc);
    assert_sound(&model);
    assert_volume(&model, body, 12.0 * U * U * (0.002 + 13.0 * U));
    let found = &model.sketch(id).expect("solved").measures;
    assert_eq!(found.len(), expected.len());
    for ((name, value), (wanted, exact)) in found.iter().zip(&expected) {
        assert_eq!(name, wanted);
        assert!((value - exact).abs() < 1e-9, "{name}: {value} {exact}");
    }
}
