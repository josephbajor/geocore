//! End-to-end regeneration tests against closed-form oracles.
//!
//! Wall-time budget: the whole module runs in well under 10 s in debug.

mod chain;
mod failures;
mod features;
mod plate;
mod sketch;
mod sketch_failures;
mod sketcher;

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
    assert!((point.dot(n) - offset).abs() < 1e-12, "plane offset");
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
