//! Solids over ellipses and splines: extruded, and turned about an axis.
//!
//! Every case states what the solid must be when it builds, by closed form.
//! [`TODAY`] says that features refuse such profiles; when they take them,
//! every case fails with "builds now", and `TODAY` becomes
//! [`Today::Builds`] (or, kind by kind, each case's own). Nothing else
//! changes.

use ksketch::{
    Constraint as C, ExtendedConstraint as X, PointId, ProfileSource, Sketch, SplineKind,
};

use super::blends::{all_named, params};
use super::derived_sketch::extrude;
use super::sketch_failures::sketch_failure;
use super::{assert_round_trip, e, tilted};
use crate::{
    BodyRef, CombineMode, Document, FeatureId, FeatureKind, Placement, Profile, ProfileSelection,
    RevolveAxis, RevolveExtent, SketchDef, SketchFailure, SketchProfile,
};

const PI: f64 = core::f64::consts::PI;

#[derive(Debug, Clone, Copy, PartialEq)]
enum Today {
    #[allow(dead_code)] // until the first case builds
    Builds,
    Refused,
}

const TODAY: Today = Today::Refused;

/// Semi-axes `a`, `b`; the third value is a height or an angle.
const SIZES: [[f64; 3]; 3] = [[0.03, 0.02, 0.01], [0.04, 0.01, 0.025], [0.02, 0.03, 0.005]];

/// Regenerate at every size in both placements. `kind` makes the solid from
/// the sketch; `faces` is how many it has.
fn check(
    today: Today,
    def: &SketchDef,
    source: ProfileSource,
    kind: impl Fn(FeatureId) -> FeatureKind,
    volume: impl Fn([f64; 3]) -> f64,
    faces: usize,
) {
    for placement in [Placement::world(), tilted()] {
        let mut doc = Document::new();
        params(&mut doc, &[("a", 0.03), ("b", 0.02), ("c", 0.01)]);
        let mut def = def.clone();
        def.placement = placement;
        let sketch = doc.add_feature("sketch", FeatureKind::Sketch(Box::new(def)));
        let body = BodyRef::first(doc.add_feature("solid", kind(sketch)));
        assert_round_trip(&doc);
        let mut names = None;
        for size @ [a, b, c] in SIZES {
            params(&mut doc, &[("a", a), ("b", b), ("c", c)]);
            let model = doc.regenerate();
            match today {
                Today::Refused => {
                    assert!(!model.is_clean(), "builds now");
                    let failure = sketch_failure(model.status(sketch));
                    let SketchFailure::Profile { error, .. } = failure else {
                        panic!("fails differently: {failure:?}");
                    };
                    assert_eq!(*error, ksketch::ProfileError::Unsupported { source });
                }
                Today::Builds => {
                    assert!(model.is_clean(), "{size:?} {:?}", model.records());
                    let found = model.measure(body).expect("measured").volume;
                    let expected = volume(size);
                    let error = (found - expected).abs();
                    assert!(error < 1e-9 * expected, "{size:?}: {found} != {expected}");
                    let found = all_named(&model, body);
                    assert_eq!(found.len(), faces);
                    assert_eq!(*names.get_or_insert_with(|| found.clone()), found);
                }
            }
        }
    }
}

fn revolve(sketch: FeatureId, axis: RevolveAxis, extent: RevolveExtent) -> FeatureKind {
    FeatureKind::Revolve {
        placement: Placement::world(),
        profile: Profile::Sketch(SketchProfile {
            sketch,
            selection: ProfileSelection::All,
        }),
        axis,
        extent,
        mode: CombineMode::NewBody,
    }
}

fn x_axis() -> RevolveAxis {
    RevolveAxis::Points([[e("0"), e("0")], [e("1"), e("0")]])
}

/// A fixed centre at `(0, y)` and a vertex on the horizontal through it.
fn centred(y: f64) -> (Sketch, PointId, PointId) {
    let mut s = Sketch::new();
    let center = s.add_point(0.0, y).expect("point");
    let vertex = s.add_point(0.03, y).expect("point");
    s.fix_point(center).expect("fix");
    (s, center, vertex)
}

/// Dimension an ellipse by `a` and `b`, its first axis horizontal.
fn sized(s: Sketch, center: PointId, vertex: PointId, ellipse: ksketch::EllipseId) -> SketchDef {
    let mut def = SketchDef::new(Placement::world(), s);
    def.add_constraint(C::HorizontalPoints {
        a: center,
        b: vertex,
    })
    .expect("horizontal");
    let value = 0.03;
    def.add_dimension(X::SemiAxis { ellipse, value }, e("a"))
        .expect("first axis");
    let value = 0.02;
    def.add_dimension(X::MinorSemiAxis { ellipse, value }, e("b"))
        .expect("second axis");
    def
}

#[test]
fn an_extruded_ellipse_has_volume_pi_a_b_h() {
    let (mut s, center, vertex) = centred(0.0);
    let ellipse = (s.add_ellipse(center, vertex, 0.02, false)).expect("ellipse");
    let def = sized(s, center, vertex, ellipse);
    let source = ProfileSource::Ellipse(ellipse);
    let volume = |[a, b, h]: [f64; 3]| PI * a * b * h;
    check(TODAY, &def, source, |s| extrude(s, "c"), volume, 3);
}

/// The upper half of an ellipse over its first axis, turned about it.
#[test]
fn a_turned_half_ellipse_is_an_ellipsoid() {
    let (mut s, center, vertex) = centred(0.0);
    let far = s.add_point(-0.03, 0.0).expect("point");
    let ellipse = (s.add_ellipse(center, vertex, 0.02, true)).expect("ellipse");
    let arc = (s.add_elliptic_arc(ellipse, vertex, far, false)).expect("arc");
    s.add_line(far, vertex, false).expect("line");
    let mut def = sized(s, center, vertex, ellipse);
    def.add_constraint(X::MidpointOf {
        point: center,
        a: vertex,
        b: far,
    })
    .expect("opposite");
    let source = ProfileSource::EllipticArc(arc);
    let volume = |[a, b, _]: [f64; 3]| 4.0 / 3.0 * PI * a * b * b;
    let kind = |s| revolve(s, x_axis(), RevolveExtent::Full);
    check(TODAY, &def, source, kind, volume, 1);
}

/// An ellipse turned about an axis beside it (Pappus), whole and in part.
#[test]
fn a_turned_ellipse_follows_pappus() {
    let (mut s, center, vertex) = centred(0.05);
    let ellipse = (s.add_ellipse(center, vertex, 0.02, false)).expect("ellipse");
    let def = sized(s, center, vertex, ellipse);
    let source = ProfileSource::Ellipse(ellipse);
    let ring = |[a, b, _]: [f64; 3]| 2.0 * PI * 0.05 * PI * a * b;
    let kind = |s| revolve(s, x_axis(), RevolveExtent::Full);
    check(TODAY, &def, source, kind, ring, 1);
    let bend = |[a, b, c]: [f64; 3]| 100.0 * c * 0.05 * PI * a * b;
    let kind = |s| revolve(s, x_axis(), RevolveExtent::Angle(e("100 * c")));
    check(TODAY, &def, source, kind, bend, 3);
}

/// A control-point spline of four points is one cubic Bézier curve; under it
/// lies `3/20` of a bilinear form of its points.
#[test]
fn an_extruded_spline_cap_follows_its_control_points() {
    let mut s = Sketch::new();
    let p = [(0.0, 0.0), (0.03, 0.0), (0.03, 0.02), (0.0, 0.02)]
        .map(|(x, y)| s.add_point(x, y).expect("point"));
    s.fix_point(p[0]).expect("fix");
    let spline = (s.add_spline(SplineKind::Control, &p, false)).expect("spline");
    s.add_line(p[3], p[0], false).expect("line");
    let mut def = SketchDef::new(Placement::world(), s);
    for (point, x, y) in [(p[1], "a", "0"), (p[2], "a", "b"), (p[3], "0", "b")] {
        let (a, b, value) = (p[0], point, 0.01);
        def.add_dimension(C::HorizontalDistance { a, b, value }, e(x))
            .expect("x");
        def.add_dimension(C::VerticalDistance { a, b, value }, e(y))
            .expect("y");
    }
    let source = ProfileSource::Spline(spline);
    // x = 3 a t (1 - t), y = b t^2 (3 - 2 t): the integral of x dy is
    // 18 a b times that of t^2 (1 - t)^2, which is 1/30.
    let volume = |[a, b, h]: [f64; 3]| 0.6 * a * b * h;
    check(TODAY, &def, source, |s| extrude(s, "c"), volume, 4);
}

/// Dimensions missing on profile geometry of every free-form kind.
#[test]
fn free_form_geometry_that_can_still_move_is_named() {
    let regenerate = |def: SketchDef| {
        let mut doc = Document::new();
        let sketch = doc.add_feature("sketch", FeatureKind::Sketch(Box::new(def)));
        let model = doc.regenerate();
        match sketch_failure(model.status(sketch)) {
            SketchFailure::UnderDetermined {
                free_points,
                free_axes,
                diagnosis,
                ..
            } => {
                assert!(!diagnosis.free.is_empty());
                Some((free_points.clone(), free_axes.clone()))
            }
            SketchFailure::Profile { .. } => None,
            other => panic!("{other:?}"),
        }
    };
    let world = |s: &Sketch| SketchDef::new(Placement::world(), s.clone());
    // The second semi-axis of an ellipse, also of one that only carries an
    // arc.
    let (mut s, center, vertex) = centred(0.0);
    s.fix_point(vertex).expect("fix");
    let mut whole = s.clone();
    let ellipse = (whole.add_ellipse(center, vertex, 0.02, false)).expect("ellipse");
    assert_eq!(regenerate(world(&whole)), Some((vec![], vec![ellipse])));
    let far = s.add_point(-0.03, 0.0).expect("point");
    s.fix_point(far).expect("fix");
    let carrier = (s.add_ellipse(center, vertex, 0.02, true)).expect("ellipse");
    s.add_elliptic_arc(carrier, vertex, far, false)
        .expect("arc");
    s.add_line(far, vertex, false).expect("line");
    assert_eq!(regenerate(world(&s)), Some((vec![], vec![carrier])));
    // Points and handles of a spline.
    let mut s = Sketch::new();
    let p = [
        (0.0, 0.0),
        (0.02, 0.01),
        (0.03, 0.0),
        (0.0, 0.01),
        (0.03, 0.01),
    ]
    .map(|(x, y)| s.add_point(x, y).expect("point"));
    s.fix_point(p[0]).expect("fix");
    s.fix_point(p[2]).expect("fix");
    let spline = (s.add_spline(SplineKind::Interpolated, &p[..3], false)).expect("spline");
    s.set_spline_handles(spline, Some(p[3]), Some(p[4]))
        .expect("handles");
    s.add_line(p[2], p[0], false).expect("line");
    let free = Some((vec![p[1], p[3], p[4]], vec![]));
    assert_eq!(regenerate(world(&s)), free);
    for point in [p[1], p[3], p[4]] {
        s.fix_point(point).expect("fix");
    }
    assert_eq!(regenerate(world(&s)), None);
}
