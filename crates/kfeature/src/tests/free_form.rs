//! Solids over ellipses and splines: extruded, and turned about an axis.
//!
//! Every case states what the solid must be, by closed form, at several
//! values of the parameters that drive its sketch; its faces keep their
//! names over the edits.

use kernel::{RegionFaultKind, SolidRefusal};
use ksketch::{
    Constraint as C, ExtendedConstraint as X, PointId, ProfileSource, Sketch, SplineId, SplineKind,
};

use super::blends::{all_named, fillet, params};
use super::derived_sketch::extrude;
use super::sketch_failures::sketch_failure;
use super::{assert_round_trip, e, tilted};
use crate::{
    BodyRef, BooleanOp, CombineMode, Document, EdgeRef, FaceName, FaceRole, FeatureFailure,
    FeatureId, FeatureKind, FeatureStatus, GeneralBooleanReason, HoleDepth, Placement, Profile,
    ProfileSelection, RevolveAxis, RevolveExtent, SketchDef, SketchFailure, SketchProfile,
};

const PI: f64 = core::f64::consts::PI;

/// Semi-axes `a`, `b`; the third value is a height or an angle.
const SIZES: [[f64; 3]; 3] = [[0.03, 0.02, 0.01], [0.04, 0.01, 0.025], [0.02, 0.03, 0.005]];

/// Regenerate at every size in both placements. `kind` makes the solid from
/// the sketch; `faces` is how many it has.
fn check(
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
            assert!(model.is_clean(), "{size:?} {:?}", model.records());
            let found = model.measure(body).expect("measured").volume;
            let expected = volume(size);
            let error = (found - expected).abs();
            assert!(error < 1e-9 * expected, "{size:?}: {found} != {expected}");
            let found = all_named(&model, body);
            assert_eq!(found.len(), faces);
            let side = |name: &FaceName| name.role == FaceRole::SketchSide(source);
            assert!(found.iter().any(side), "{found:?}");
            assert_eq!(*names.get_or_insert_with(|| found.clone()), found);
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
    check(&def, source, |s| extrude(s, "c"), volume, 3);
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
    check(&def, source, kind, volume, 1);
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
    check(&def, source, kind, ring, 1);
    let bend = |[a, b, c]: [f64; 3]| 100.0 * c * 0.05 * PI * a * b;
    let kind = |s| revolve(s, x_axis(), RevolveExtent::Angle(e("100 * c")));
    check(&def, source, kind, bend, 3);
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
    check(&def, source, |s| extrude(s, "c"), volume, 4);
}

/// Dimensions missing on profile geometry of every free-form kind.
#[test]
fn free_form_geometry_that_can_still_move_is_named() {
    let regenerate = |def: SketchDef| {
        let mut doc = Document::new();
        let sketch = doc.add_feature("sketch", FeatureKind::Sketch(Box::new(def)));
        let model = doc.regenerate();
        if model.is_clean() {
            return None;
        }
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

/// Twice the area a curve of cubic Bézier pieces sweeps about the origin.
fn twice_swept(pieces: &[[[f64; 2]; 4]]) -> f64 {
    pieces
        .iter()
        .map(|b| {
            let cross = |i: usize, j: usize| b[i][0] * b[j][1] - b[j][0] * b[i][1];
            (6.0 * (cross(0, 1) + cross(2, 3))
                + 3.0 * (cross(0, 2) + cross(1, 2) + cross(1, 3))
                + cross(0, 3))
                / 10.0
        })
        .sum()
}

/// A spline that closes on itself at `(a, 0)`, through `(0, b)`, `(-a, 0)`
/// and `(0, -b)`, arriving from below; it leaves toward `(a, slant)`.
fn ring(slant: f64) -> (SketchDef, SplineId, [PointId; 4]) {
    let mut s = Sketch::new();
    let o = s.add_point(0.0, 0.0).expect("point");
    s.fix_point(o).expect("fix");
    let p = [(0.03, 0.0), (0.0, 0.02), (-0.03, 0.0), (0.0, -0.02)]
        .map(|(x, y)| s.add_point(x, y).expect("point"));
    let up = s.add_point(0.03 + slant, 0.01).expect("point");
    let down = s.add_point(0.03, -0.01).expect("point");
    let through = [p[0], p[1], p[2], p[3], p[0]];
    let spline = (s.add_spline(SplineKind::Interpolated, &through, false)).expect("spline");
    s.set_spline_handles(spline, Some(up), Some(down))
        .expect("handles");
    let mut def = SketchDef::new(Placement::world(), s);
    let leaning = if slant == 0.0 { "a" } else { "1.2 * a" };
    for (point, x, y) in [
        (p[0], "a", "0"),
        (p[1], "0", "b"),
        (p[2], "-a", "0"),
        (p[3], "0", "-b"),
        (up, leaning, "b / 2"),
        (down, "a", "-b / 2"),
    ] {
        let (a, b, value) = (o, point, 0.01);
        def.add_dimension(C::HorizontalDistance { a, b, value }, e(x))
            .expect("x");
        def.add_dimension(C::VerticalDistance { a, b, value }, e(y))
            .expect("y");
    }
    (def, spline, p)
}

/// The volume is the area inside the sketch's own Bézier pieces times the
/// height, for a spline alone and with straight and round neighbours.
#[test]
fn extruded_splines_have_the_area_of_the_sketch() {
    let (def, spline, _) = ring(0.0);
    let mut doc = Document::new();
    params(&mut doc, &[("a", 0.03), ("b", 0.02), ("c", 0.01)]);
    let sketch = doc.add_feature("sketch", FeatureKind::Sketch(Box::new(def)));
    let body = BodyRef::first(doc.add_feature("solid", extrude(sketch, "c")));
    assert_round_trip(&doc);
    let mut names = None;
    for [a, b, c] in SIZES {
        params(&mut doc, &[("a", a), ("b", b), ("c", c)]);
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        let solved = &model.sketch(sketch).expect("solved").sketch;
        let curve = solved.spline_curve(spline).expect("curve");
        let expected = 0.5 * twice_swept(&curve.pieces).abs() * c;
        let found = model.measure(body).expect("measured").volume;
        assert!((found - expected).abs() < 1e-9 * expected);
        let found = all_named(&model, body);
        assert_eq!(found.len(), 3);
        assert_eq!(*names.get_or_insert_with(|| found.clone()), found);
    }
}

#[test]
fn a_closed_spline_with_a_corner_is_refused_by_type() {
    let (def, ..) = ring(0.006);
    let mut doc = Document::new();
    params(&mut doc, &[("a", 0.03), ("b", 0.02), ("c", 0.01)]);
    let sketch = doc.add_feature("sketch", FeatureKind::Sketch(Box::new(def)));
    let solid = doc.add_feature("solid", extrude(sketch, "c"));
    let model = doc.regenerate();
    let Some(FeatureStatus::Failed(FeatureFailure::SweepRefused { refusal, .. })) =
        model.status(solid)
    else {
        panic!("{:?}", model.records());
    };
    let SolidRefusal::InvalidRegion(fault) = refusal else {
        panic!("{refusal:?}");
    };
    assert_eq!(fault.kind(), RegionFaultKind::SplineCorner);
}

/// Two lines, a quarter circle of radius `b` and a spline over the top,
/// through a point that a dimension moves.
#[test]
fn a_mixed_outline_follows_its_dimensions() {
    let mut s = Sketch::new();
    let p = [
        (0.0, 0.0),
        (0.05, 0.0),
        (0.07, 0.02),
        (0.03, 0.05),
        (0.0, 0.03),
    ]
    .map(|(x, y)| s.add_point(x, y).expect("point"));
    let center = s.add_point(0.05, 0.02).expect("point");
    s.fix_point(p[0]).expect("fix");
    s.add_line(p[4], p[0], false).expect("line");
    s.add_line(p[0], p[1], false).expect("line");
    s.add_arc(center, p[1], p[2], false).expect("arc");
    let spline = (s.add_spline(SplineKind::Interpolated, &p[2..5], false)).expect("spline");
    let mut def = SketchDef::new(Placement::world(), s);
    for (point, x, y) in [
        (p[1], "0.05", "0"),
        (center, "0.05", "b"),
        (p[2], "0.05 + b", "b"),
        (p[3], "a", "0.05"),
        (p[4], "0", "0.03"),
    ] {
        let (a, b, value) = (p[0], point, 0.01);
        // The arc's radius places its end, level with the centre, along x.
        if point != p[2] {
            def.add_dimension(C::HorizontalDistance { a, b, value }, e(x))
                .expect("x");
        }
        def.add_dimension(C::VerticalDistance { a, b, value }, e(y))
            .expect("y");
    }
    let source = ProfileSource::Spline(spline);
    let volume = |[a, b, h]: [f64; 3]| {
        // The spline by itself, at the same points.
        let mut s = Sketch::new();
        let p =
            [(0.05 + b, b), (a, 0.05), (0.0, 0.03)].map(|(x, y)| s.add_point(x, y).expect("point"));
        let over = (s.add_spline(SplineKind::Interpolated, &p, false)).expect("spline");
        let curve = s.spline_curve(over).expect("curve");
        // The lines run through the origin; the round corner is the sector
        // about its centre and two triangles.
        let corner = 0.25 * PI * b * b + 0.5 * (0.05 * b - b * b);
        (0.5 * twice_swept(&curve.pieces) + corner) * h
    };
    check(&def, source, |s| extrude(s, "c"), volume, 6);
}

/// A cut into such a body and a fillet on it fail with a typed reason; what
/// does not depend on them regenerates.
#[test]
fn unsupported_operations_on_a_free_form_body_fail_alone() {
    let (mut s, center, vertex) = centred(0.0);
    let ellipse = (s.add_ellipse(center, vertex, 0.02, false)).expect("ellipse");
    let def = sized(s, center, vertex, ellipse);
    let mut doc = Document::new();
    params(&mut doc, &[("a", 0.03), ("b", 0.02), ("c", 0.01)]);
    let sketch = doc.add_feature("sketch", FeatureKind::Sketch(Box::new(def)));
    // A body goes into one feature only.
    let [drilled, notched, solid] =
        ["drilled", "notched", "solid"].map(|name| doc.add_feature(name, extrude(sketch, "c")));
    let target = BodyRef::first(solid);
    let hole = doc.add_feature(
        "hole",
        FeatureKind::Hole {
            target: BodyRef::first(drilled),
            placement: Placement::world(),
            position: [e("0"), e("0")],
            diameter: e("0.01"),
            depth: HoleDepth::ThroughAll,
        },
    );
    let block = |x: &str| FeatureKind::Block {
        placement: Placement::world().with_offset(super::e3(x, "0", "0")),
        size: super::e3("0.01", "0.01", "0.01"),
    };
    let tool = doc.add_feature("tool", block("0"));
    let cut = doc.add_feature(
        "cut",
        FeatureKind::Boolean {
            op: BooleanOp::Subtract,
            target: BodyRef::first(notched),
            tool: BodyRef::first(tool),
        },
    );
    let wall = FaceName::new(solid, FaceRole::SketchSide(ProfileSource::Ellipse(ellipse)));
    let rim = EdgeRef::between(FaceName::new(solid, FaceRole::CapEnd), wall);
    let round = doc.add_feature("round", fillet(target, vec![rim], "0.001"));
    let later = doc.add_feature("later", block("1"));
    let model = doc.regenerate();
    let failed = |feature| match model.status(feature) {
        Some(FeatureStatus::Failed(failure)) => failure,
        other => panic!("{other:?}"),
    };
    // The depth of "through all" needs the extent of the target.
    assert!(
        matches!(
            failed(hole),
            FeatureFailure::Geometry(crate::geom::GeomError::UnsupportedSurface(_))
        ),
        "{:?}",
        failed(hole)
    );
    assert!(
        matches!(
            failed(cut),
            FeatureFailure::GeneralBooleanRefused {
                reason: GeneralBooleanReason::OperandInvalid(_),
                ..
            }
        ),
        "{:?}",
        failed(cut)
    );
    assert!(
        matches!(failed(round), FeatureFailure::BlendRefused { .. }),
        "{:?}",
        failed(round)
    );
    assert_eq!(model.status(later), Some(&FeatureStatus::Ok));
    let found = model.measure(target).expect("still there").volume;
    assert!((found / (PI * 0.03 * 0.02 * 0.01) - 1.0).abs() < 1e-9);
}
