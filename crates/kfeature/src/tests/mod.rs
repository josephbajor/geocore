//! End-to-end regeneration tests against closed-form oracles.
//!
//! Wall-time budget: the whole module runs in well under 10 s in debug.

mod blend_failures;
mod blends;
mod campaign;
mod chain;
mod chamfers;
mod cross_holes;
mod deletions;
mod derived_sketch;
mod edges;
mod ends;
mod extended_sketch;
mod extrude_options;
mod failures;
mod features;
mod free_form;
mod history;
mod holes;
pub(crate) mod incremental;
mod inquiry;
mod kernel_gaps;
mod layouts;
mod local;
mod many;
mod mirrors;
mod paths;
mod piece_names;
mod plate;
mod primitives;
mod probe;
mod refusals;
mod revolve;
mod robustness;
mod saved_text;
mod shells;
mod sketch;
mod sketch_diagnosis;
mod sketch_edits;
mod sketch_failures;
mod sketcher;
mod splits;
mod stack_budget;
mod sweeps;
mod turned;

use kernel::{FaceId, Point3, Vec3};

use crate::geom::{Support, face_support};
use crate::{
    BodyRef, CombineMode, Document, Expr, FaceName, FaceRef, FeatureId, FeatureKind, HoleDepth,
    PatternLayout, Placement, PlacementBase, PolygonProfile, Profile, RegenResult,
};

pub(super) fn e(source: &str) -> Expr {
    Expr::parse(source).expect("test expression parses")
}

pub(super) fn e3(a: &str, b: &str, c: &str) -> [Expr; 3] {
    [e(a), e(b), e(c)]
}

/// Axis-aligned rectangle profile `[x0, x1] x [y0, y1]`.
pub(super) fn rect(x0: &str, y0: &str, x1: &str, y1: &str) -> Profile {
    Profile::Polygon(PolygonProfile {
        outer: vec![
            [e(x0), e(y0)],
            [e(x1), e(y0)],
            [e(x1), e(y1)],
            [e(x0), e(y1)],
        ],
        holes: vec![],
    })
}

/// Polygon profile through `(x, y)` expression pairs.
pub(super) fn poly(points: &[(&str, &str)]) -> Profile {
    Profile::Polygon(PolygonProfile {
        outer: points.iter().map(|(x, y)| [e(x), e(y)]).collect(),
        holes: vec![],
    })
}

/// The world XZ plane as a placement whose local `x` is world `+X` and
/// local `y` world `+Z` (normal `-Y`), so profile `(x, y)` reads as
/// `(radius, height)` about the world `z` axis.
pub(super) fn xz() -> Placement {
    Placement::on(PlacementBase::Explicit {
        origin: e3("0", "0", "0"),
        normal: e3("0", "-1", "0"),
        x_dir: e3("1", "0", "0"),
    })
}

/// How a meridian outline vertex joins the next one.
#[derive(Clone, Copy)]
pub(super) enum MJoin {
    /// Straight segment.
    Line,
    /// Arc about the center, counter-clockwise or not.
    Arc([f64; 2], bool),
}

/// First moment `integral of rho dA` of a closed meridian outline
/// `(rho, h)`, by Green's theorem as the boundary integral of
/// `rho^2 / 2 dh`: lines `(h1 - h0) (r0^2 + r0 r1 + r1^2) / 6`, arcs
/// `rho = cx + r cos t, h = cy + r sin t` integrated in closed form. The
/// magnitude is returned, so either orientation works. Pappus: a revolve
/// by angle `a` encloses `|a|` times this.
pub(super) fn first_moment(outline: &[([f64; 2], MJoin)]) -> f64 {
    let mut total = 0.0;
    for (i, &(a, join)) in outline.iter().enumerate() {
        let b = outline[(i + 1) % outline.len()].0;
        total += match join {
            MJoin::Line => (b[1] - a[1]) * (a[0] * a[0] + a[0] * b[0] + b[0] * b[0]) / 6.0,
            MJoin::Arc(c, ccw) => {
                let r = ((a[0] - c[0]) * (a[0] - c[0]) + (a[1] - c[1]) * (a[1] - c[1])).sqrt();
                let ta = kcore::math::atan2(a[1] - c[1], a[0] - c[0]);
                let tb = kcore::math::atan2(b[1] - c[1], b[0] - c[0]);
                let turn = 2.0 * core::f64::consts::PI;
                let tb = if ccw {
                    ta + (tb - ta).rem_euclid(turn)
                } else {
                    ta - (ta - tb).rem_euclid(turn)
                };
                let cx = c[0];
                let primitive = |t: f64| {
                    let (s, co) = kcore::math::sincos(t);
                    // integral of (cx + r cos t)^2 cos t dt
                    cx * cx * s + cx * r * (t + s * co) + r * r * (s - s * s * s / 3.0)
                };
                0.5 * r * (primitive(tb) - primitive(ta))
            }
        };
    }
    total.abs()
}

/// Assert the closed-form volume of a live body matches `expected` to a
/// relative `1e-10`.
pub(super) fn assert_measured_volume(model: &RegenResult, body: BodyRef, expected: f64) {
    let measured = model.measure(body).expect("closed-form measure").volume;
    assert!(
        (measured - expected).abs() <= 1e-10 * expected.abs(),
        "measured volume {measured} != {expected}"
    );
}

/// [`assert_measured_volume`], plus: the certified enclosure contains
/// `expected` whenever the body's Full check lets the facade certify one.
pub(super) fn assert_volume(model: &RegenResult, body: BodyRef, expected: f64) {
    assert_measured_volume(model, body, expected);
    match model.volume(body) {
        Ok(volume) => {
            let slack = 1e-12 * expected.abs();
            assert!(
                volume.lower() - slack <= expected && expected <= volume.upper() + slack,
                "volume [{}, {}] does not contain {expected}",
                volume.lower(),
                volume.upper()
            );
        }
        Err(crate::QueryError::PropertiesRefused(_)) => {}
        Err(error) => panic!("volume query failed: {error}"),
    }
}

pub(super) fn support(model: &RegenResult, face: &FaceId) -> Support {
    let part = model.session().part(model.part_id()).expect("part");
    face_support(&part, face).expect("support")
}

pub(super) fn assert_plane(model: &RegenResult, face: &FaceId, normal: Vec3, offset: f64) {
    let Support::Plane { point, normal: n } = support(model, face) else {
        panic!("expected a plane");
    };
    assert!((n - normal).norm() < 1e-12, "normal {n:?} != {normal:?}");
    assert!(
        (point.dot(n) - offset).abs() < 1e-12,
        "plane offset {} != {offset}",
        point.dot(n)
    );
}

pub(super) fn assert_cylinder(
    model: &RegenResult,
    face: &FaceId,
    axis_xy: (f64, f64),
    radius: f64,
) {
    let Support::Cylinder {
        axis_point,
        axis,
        radius: r,
    } = support(model, face)
    else {
        panic!("expected a cylinder");
    };
    assert!(axis.z.abs() > 1.0 - 1e-12, "axis along z");
    let offset = axis_point - Point3::new(axis_xy.0, axis_xy.1, axis_point.z);
    assert!(offset.norm() < 1e-12, "axis position {axis_point:?}");
    assert!((r - radius).abs() < 1e-12, "radius {r} != {radius}");
}

/// A frame in general position.
pub(super) fn tilted() -> Placement {
    Placement::on(PlacementBase::Explicit {
        origin: e3("0.3", "-0.2", "0.7"),
        normal: e3("1", "2", "2"),
        x_dir: e3("2", "-1", "0"),
    })
    .with_rotation(e("25 deg"))
}

/// Everything regenerated, and every final body has an embedded boundary, a
/// valid Fast check, and a name of its own for every face.
pub(super) fn assert_sound(model: &RegenResult) {
    assert!(model.is_clean(), "{:?}", model.records());
    let part = model.session().part(model.part_id()).expect("part");
    for (body, found) in model.check_embeddings().expect("checked") {
        assert_eq!(found, crate::EmbeddingCheck::Embedded, "{body:?}");
        let id = model.body(body).expect("live");
        let request = kernel::CheckBodyRequest::new(id, kernel::CheckLevel::Fast);
        let report = part.check_body(request).expect("checks").into_result();
        let outcome = report.expect("checks").outcome();
        assert_eq!(outcome, kernel::CheckOutcome::Valid, "{body:?}");
        blends::all_named(model, body);
    }
}

/// The input that made a feature fail.
pub(super) fn input_error(model: &RegenResult, feature: FeatureId) -> crate::InputError {
    match model.status(feature) {
        Some(crate::FeatureStatus::Failed(crate::FeatureFailure::InvalidInput(error))) => {
            error.clone()
        }
        other => panic!("expected an input error, got {other:?}"),
    }
}

/// The plate `[0, L] x [0, W] x [0, T]` of `placement`.
pub(super) fn plate_in(doc: &mut Document, placement: &Placement) -> FeatureId {
    doc.add_feature(
        "plate",
        FeatureKind::Extrude {
            placement: placement.clone(),
            profile: rect("0", "0", "L", "W"),
            distance: e("T"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    )
}

/// The document survives the text format unchanged and canonically.
pub(super) fn assert_round_trip(doc: &Document) {
    let text = crate::write_document(doc);
    let parsed = crate::parse_document(&text).expect("document parses");
    assert_eq!(&parsed, doc);
    assert_eq!(crate::write_document(&parsed), text);
}

/// Identities of the parametric drilled plate.
pub(super) struct Plate {
    pub plate: FeatureId,
    pub hole: FeatureId,
    pub row: FeatureId,
    pub big: FeatureId,
}

/// Parametric drilled plate: an `L x W x T` plate, a row of `n` through
/// holes of diameter `D1` with pitch `P` starting at `(X0, Y0)` (the seed
/// hole is placed on the plate's top face), and one more through hole of
/// diameter `D2` at `(X2, Y2)`.
pub(super) fn drilled_plate() -> (Document, Plate) {
    let mut doc = Document::new();
    for (name, source) in [
        ("L", "120 mm"),
        ("W", "60 mm"),
        ("T", "8 mm"),
        ("n", "3"),
        ("D1", "10 mm"),
        ("P", "30 mm"),
        ("X0", "20 mm"),
        ("Y0", "W / 3"),
        ("D2", "16 mm"),
        ("X2", "L / 2"),
        ("Y2", "W - 15 mm"),
    ] {
        doc.add_parameter(name, source).expect("parameter");
    }
    let plate = doc.add_feature(
        "plate",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: rect("0", "0", "L", "W"),
            distance: e("T"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    let hole = doc.add_feature(
        "seed hole",
        FeatureKind::Hole {
            target: BodyRef::first(plate),
            placement: Placement::on(PlacementBase::OnFace(FaceRef {
                body: BodyRef::first(plate),
                face: FaceName::new(plate, crate::FaceRole::CapEnd),
            })),
            position: [e("X0"), e("Y0")],
            diameter: e("D1"),
            depth: HoleDepth::ThroughAll,
        },
    );
    let row = doc.add_feature(
        "hole row",
        FeatureKind::Pattern {
            seed: hole,
            target: BodyRef::first(hole),
            layout: PatternLayout::Linear {
                direction: e3("1", "0", "0"),
                spacing: e("P"),
                count: e("n"),
            },
        },
    );
    let big = doc.add_feature(
        "big hole",
        FeatureKind::Hole {
            target: BodyRef::first(row),
            placement: Placement::world().with_offset(e3("0", "0", "T")),
            position: [e("X2"), e("Y2")],
            diameter: e("D2"),
            depth: HoleDepth::ThroughAll,
        },
    );
    (
        doc,
        Plate {
            plate,
            hole,
            row,
            big,
        },
    )
}

/// Closed-form drilled-plate volume `L W T - n pi r1^2 T - pi r2^2 T`.
pub(super) fn plate_volume(l: f64, w: f64, t: f64, n: f64, d1: f64, d2: f64) -> f64 {
    let pi = core::f64::consts::PI;
    let (r1, r2) = (d1 / 2.0, d2 / 2.0);
    l * w * t - n * pi * r1 * r1 * t - pi * r2 * r2 * t
}
