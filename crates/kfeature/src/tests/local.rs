//! Draft, moved and replaced faces, and meshes of final bodies, against
//! closed forms in world and tilted placements.

use std::collections::BTreeMap;

use kernel::MeshOptions;

use super::{assert_round_trip, assert_volume, e, e3, rect, tilted};
use crate::{
    BodyRef, CombineMode, Document, FaceName, FaceRole, FaceSurface, FeatureFailure, FeatureId,
    FeatureKind, FeatureStatus, HoleDepth, InputError, LocalOpReason, NameError, Placement,
    QueryError, RegenResult, RigidMotion,
};

const PI: f64 = core::f64::consts::PI;
/// Block edges and bore radius, metres.
const A: f64 = 0.04;
const B: f64 = 0.03;
const C: f64 = 0.02;
const R: f64 = 0.004;

/// A 40 x 30 x 20 mm block on `place` with an 8 mm bore through its middle.
fn bored(place: &Placement) -> (Document, FeatureId, FeatureId) {
    let mut doc = Document::new();
    let block = doc.add_feature(
        "block",
        FeatureKind::Extrude {
            placement: place.clone(),
            profile: rect("0", "0", "40 mm", "30 mm"),
            distance: e("20 mm"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    let bore = doc.add_feature(
        "bore",
        FeatureKind::Hole {
            target: BodyRef::first(block),
            placement: place.clone().with_offset(shift(place, "20 mm")),
            position: [e("0"), e("0")],
            diameter: e("8 mm"),
            depth: HoleDepth::ThroughAll,
        },
    );
    (doc, block, bore)
}

/// The offset of the point `(20 mm, 15 mm, z)` of `place`. An offset comes
/// before the rotation, so the rotation is undone by hand.
fn shift(place: &Placement, z: &str) -> [crate::Expr; 3] {
    let turn = place.rotation.source();
    [
        e(&format!("20 mm * cos({turn}) - 15 mm * sin({turn})")),
        e(&format!("20 mm * sin({turn}) + 15 mm * cos({turn})")),
        e(z),
    ]
}

fn sorted_names(model: &RegenResult, body: BodyRef) -> Vec<String> {
    let names = model.face_names(body).expect("live");
    let mut out: Vec<_> = (names.entries().iter())
        .map(|(_, name)| name.as_ref().expect("named").to_string())
        .collect();
    out.sort();
    out
}

fn motion(translation: [&str; 3]) -> RigidMotion {
    let [x, y, z] = translation;
    RigidMotion::translation(e3(x, y, z))
}

/// Unit normals of the two placements are `(0, 0, 1)` and `(1, 2, 2) / 3`;
/// `(2, -1, 0) / sqrt(5)` lies in the second plane.
fn places() -> [(Placement, [&'static str; 3], [&'static str; 3]); 2] {
    [
        (Placement::world(), ["0", "0", "3 mm"], ["5 mm", "0", "0"]),
        (
            tilted(),
            ["1 mm", "2 mm", "2 mm"],
            ["10 mm / sqrt(5)", "-5 mm / sqrt(5)", "0"],
        ),
    ]
}

#[test]
fn local_operations_have_their_closed_forms() {
    let block = A * B * C;
    let bore = PI * R * R * C;
    for (place, _, along) in places() {
        let (doc, base, hole) = bored(&place);
        let target = BodyRef::first(hole);
        let walls: Vec<_> = (0..4)
            .map(|i| FaceName::new(base, FaceRole::Side(i)))
            .collect();
        let cylinder = FaceName::new(hole, FaceRole::CylinderSide);
        let (sin, cos) = kcore::math::sincos(5.0 * PI / 180.0);
        let t = sin / cos;
        let wide = R + C * t;
        let cases = [
            (
                "tapered walls",
                FeatureKind::Draft {
                    target,
                    faces: walls,
                    neutral: place.clone(),
                    angle: e("5 deg"),
                },
                block - (A + B) * t * C * C + 4.0 / 3.0 * t * t * C * C * C - bore,
            ),
            (
                "tapered bore",
                FeatureKind::Draft {
                    target,
                    faces: vec![cylinder.clone()],
                    neutral: place.clone(),
                    angle: e("5 deg"),
                },
                block - PI * C / 3.0 * (R * R + R * wide + wide * wide),
            ),
            (
                "moved bore",
                FeatureKind::MoveFaces {
                    target,
                    faces: vec![cylinder.clone()],
                    motion: motion(along),
                },
                block - bore,
            ),
            (
                "bore on a wider cylinder",
                FeatureKind::ReplaceFace {
                    target,
                    face: cylinder,
                    placement: place.clone().with_offset(shift(&place, "1 mm")),
                    surface: FaceSurface::Cylinder { radius: e("6 mm") },
                },
                block - bore * 2.25,
            ),
        ];
        let before = doc.regenerate();
        assert!(before.is_clean(), "{:?}", before.records());
        for (label, kind, expected) in cases {
            let mut doc = doc.clone();
            let id = doc.add_feature(label, kind);
            assert_round_trip(&doc);
            let model = doc.regenerate();
            assert!(model.is_clean(), "{label}: {:?}", model.status(id));
            let body = BodyRef::first(id);
            assert_volume(&model, body, expected);
            assert_eq!(sorted_names(&model, body), sorted_names(&before, target));
            if label == "moved bore" {
                // The centroid moves against the bore, by the ratio of
                // the volumes.
                let centroid = |m: &RegenResult, b| m.measure(b).expect("measured").centroid;
                let from = centroid(&before, target).expect("solid");
                let moved = (centroid(&model, body).expect("solid") - from).norm();
                let expected = 0.005 * bore / (block - bore);
                assert!((moved - expected).abs() < 1e-12, "{moved} {expected}");
            }
        }
    }
}

/// The top raised by 3 mm, moved or put on another plane. On the bored
/// block both are refused by lowering: the bore's new rim starts at another
/// angle than its old one, and the window of the cylinder's face then spans
/// more than a turn (`kmodel::materialize`, certified tier).
#[test]
fn a_cap_moves_unless_a_bore_ends_in_it() {
    for (place, up, _) in places() {
        let (doc, base, hole) = bored(&place);
        let top = FaceName::new(base, FaceRole::CapEnd);
        let kinds = |target| {
            [
                FeatureKind::MoveFaces {
                    target,
                    faces: vec![top.clone()],
                    motion: motion(up),
                },
                FeatureKind::ReplaceFace {
                    target,
                    face: top.clone(),
                    placement: (place.clone())
                        .with_offset(e3("0", "0", "23 mm"))
                        .with_rotation(e("10 deg")),
                    surface: FaceSurface::Plane,
                },
            ]
        };
        let mut plain = doc.clone();
        plain.remove_feature(hole).expect("last");
        for kind in kinds(BodyRef::first(base)) {
            let mut doc = plain.clone();
            let id = doc.add_feature("raised", kind);
            let model = doc.regenerate();
            assert!(model.is_clean(), "{:?}", model.status(id));
            assert_volume(&model, BodyRef::first(id), A * B * C * 1.15);
        }
        for kind in kinds(BodyRef::first(hole)) {
            let mut doc = doc.clone();
            let id = doc.add_feature("raised", kind);
            assert!(matches!(
                doc.regenerate().status(id),
                Some(FeatureStatus::Failed(FeatureFailure::LocalOpRefused {
                    reason: LocalOpReason::LoweringRejected,
                    ..
                }))
            ));
        }
    }
}

/// The top of a round bar on a sphere about the bar's axis.
#[test]
fn a_face_moves_onto_a_sphere() {
    for place in [Placement::world(), tilted()] {
        let mut doc = Document::new();
        let bar = doc.add_feature(
            "bar",
            FeatureKind::Cylinder {
                placement: place.clone(),
                radius: e("10 mm"),
                height: e("30 mm"),
            },
        );
        let dome = doc.add_feature(
            "dome",
            FeatureKind::ReplaceFace {
                target: BodyRef::first(bar),
                face: FaceName::new(bar, FaceRole::CapEnd),
                placement: place.with_offset(e3("0", "0", "8 mm")),
                surface: FaceSurface::Sphere { radius: e("26 mm") },
            },
        );
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.status(dome));
        // 26^2 - 10^2 = 24^2.
        let (r, big, z) = (0.01_f64, 0.026_f64, 0.024_f64);
        let expected = PI * r * r * 0.008 + 2.0 * PI / 3.0 * (big * big * big - z * z * z);
        assert_volume(&model, BodyRef::first(dome), expected);
    }
}

#[test]
fn refusals_are_typed_and_block_only_their_dependents() {
    let place = Placement::world();
    let (doc, base, hole) = bored(&place);
    let target = BodyRef::first(hole);
    let top = FaceName::new(base, FaceRole::CapEnd);
    let wall = FaceName::new(base, FaceRole::Side(0));
    let bore = FaceName::new(hole, FaceRole::CylinderSide);
    let missing = FaceName::new(base, FaceRole::Side(9));
    let draft = |faces: &[&FaceName], angle: &str| FeatureKind::Draft {
        target,
        faces: faces.iter().map(|&f| f.clone()).collect(),
        neutral: place.clone(),
        angle: e(angle),
    };
    let moved = |face: &FaceName, by| FeatureKind::MoveFaces {
        target,
        faces: vec![face.clone()],
        motion: motion(by),
    };
    let replaced = |face: &FaceName, surface| FeatureKind::ReplaceFace {
        target,
        face: face.clone(),
        placement: place.clone().with_offset(e3("0", "0", "5 mm")),
        surface,
    };
    let status = |kind: FeatureKind| {
        let mut doc = doc.clone();
        let id = doc.add_feature("refused", kind);
        let after = doc.add_feature(
            "after",
            FeatureKind::Transform {
                source: BodyRef::first(id),
                motion: motion(["1", "0", "0"]),
                keep_original: false,
            },
        );
        let model = doc.regenerate();
        assert_eq!(model.blocked_by(after), Some(id));
        // The body before the refused feature is still there.
        assert_volume(&model, target, A * B * C - PI * R * R * C);
        match model.status(id) {
            Some(FeatureStatus::Failed(failure)) => failure.clone(),
            other => panic!("expected a failure: {other:?}"),
        }
    };
    use LocalOpReason as L;
    let refused = [
        (draft(&[&top], "5 deg"), L::NotParallelToPull, Some(&top)),
        (draft(&[&wall], "90 deg"), L::InvalidAngle, None),
        (
            draft(&[&wall, &wall], "5 deg"),
            L::DuplicateFace,
            Some(&wall),
        ),
        // The bore leaves the block.
        (moved(&bore, ["18 mm", "0", "0"]), L::BoundaryCrosses, None),
    ];
    for (kind, reason, face) in refused {
        let text = format!("{kind:?}");
        let FeatureFailure::LocalOpRefused {
            reason: got,
            face: named,
            ..
        } = status(kind)
        else {
            panic!("{text}: not a local refusal");
        };
        assert_eq!(got, reason, "{text}");
        if let Some(face) = face {
            assert_eq!(named.as_deref(), Some(face), "{text}");
        }
    }
    assert_eq!(
        status(draft(&[], "5 deg")),
        FeatureFailure::InvalidInput(InputError::NoFaces)
    );
    assert!(matches!(
        status(moved(&missing, ["0", "0", "1 mm"])),
        FeatureFailure::FaceUnresolved {
            index: 0,
            error: NameError::Dangling(_),
            ..
        }
    ));
    let radius = FaceSurface::Cylinder { radius: e("-1 mm") };
    assert!(matches!(
        status(replaced(&bore, radius)),
        FeatureFailure::InvalidInput(InputError::NonPositive { .. })
    ));
}

/// Meshes are closed and within the chord tolerance of the solid, and the
/// writers emit every triangle.
#[test]
fn final_bodies_mesh_and_export() {
    for place in [Placement::world(), tilted()] {
        let (doc, _, hole) = bored(&place);
        let model = doc.regenerate();
        let body = BodyRef::first(hole);
        let tolerance = 1e-5;
        let mesh = model.mesh(body, MeshOptions::new(tolerance)).expect("mesh");
        // Every directed side is met once by its reverse: closed, oriented.
        let mut sides: BTreeMap<(u32, u32), u32> = BTreeMap::new();
        for &[a, b, c] in mesh.triangles() {
            for side in [(a, b), (b, c), (c, a)] {
                *sides.entry(side).or_default() += 1;
            }
        }
        assert!(
            sides
                .iter()
                .all(|(&(a, b), &n)| n == 1 && sides.get(&(b, a)) == Some(&1))
        );
        // Only the bore is curved, and its chords lie inside the bore's
        // circle: the mesh holds more than the solid, by at most the bore's
        // area times the tolerance.
        let extra = mesh.enclosed_volume() - (A * B * C - PI * R * R * C);
        assert!(
            extra > 0.0 && extra <= 2.0 * PI * R * C * tolerance,
            "{extra}"
        );
        let count = mesh.triangles().len();
        assert_eq!(mesh.to_stl().len(), 84 + 50 * count);
        let obj = mesh.to_obj();
        assert_eq!(obj.lines().filter(|l| l.starts_with("f ")).count(), count);
        assert!(
            model
                .export_final_step()
                .expect("written")
                .starts_with("ISO-10303-21;")
        );
        assert!(matches!(
            model.mesh(
                BodyRef::first(FeatureId::new(99)),
                MeshOptions::new(tolerance)
            ),
            Err(QueryError::UnknownBody(_))
        ));
    }
    let nothing = Document::new().regenerate();
    assert!(matches!(
        nothing.export_final_step(),
        Err(QueryError::StepRefused(_))
    ));
}
