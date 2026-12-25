//! Sphere, cone, and torus features alone and combined by Booleans,
//! against closed-form volumes.

use super::{assert_measured_volume, e, e3, support};
use crate::geom::Support;
use crate::{
    BodyRef, BooleanOp, Document, FaceName, FaceRole, FeatureFailure, FeatureId, FeatureKind,
    FeatureStatus, InputError, Placement, PlacementBase,
};

const PI: f64 = core::f64::consts::PI;

fn mm(v: f64) -> String {
    format!("{} mm", v * 1000.0)
}

fn set(doc: &mut Document, names: &[&str], values: &[f64]) {
    for (name, value) in names.iter().zip(values) {
        doc.set_parameter(name, &mm(*value)).expect("parameter");
    }
}

fn params(doc: &mut Document, names: &[&str], values: &[f64]) {
    for (name, value) in names.iter().zip(values) {
        doc.add_parameter(name, &mm(*value)).expect("parameter");
    }
}

fn tilted() -> Placement {
    Placement::on(PlacementBase::Explicit {
        origin: e3("0.03", "-0.012", "0.025"),
        normal: e3("0.36", "0.48", "0.8"),
        x_dir: e3("0.8", "-0.6", "0"),
    })
    .with_rotation(e("20 deg"))
}

fn roles(model: &crate::RegenResult, body: BodyRef) -> Vec<FaceRole> {
    let mut roles: Vec<FaceRole> = model
        .face_names(body)
        .expect("live")
        .entries()
        .iter()
        .map(|(_, name)| name.as_ref().expect("named").role)
        .collect();
    roles.sort();
    roles
}

/// A sphere `4/3 pi R^3`, a frustum `pi h / 3 (R1^2 + R1 R2 + R2^2)`, and a
/// ring torus `2 pi^2 R r^2` in a tilted frame at three parameter sets,
/// each face named by its role (the cone base contains the placement
/// origin).
#[test]
fn primitives_match_closed_form_and_name_their_faces() {
    let names = ["Rs", "R1", "R2", "H", "R", "r"];
    let sets = [
        [0.010, 0.012, 0.004, 0.020, 0.015, 0.004],
        [0.004, 0.003, 0.009, 0.006, 0.030, 0.012],
        [0.025, 0.020, 0.019, 0.050, 0.008, 0.007],
    ];
    let mut doc = Document::new();
    params(&mut doc, &names, &sets[0]);
    let ball = doc.add_feature(
        "ball",
        FeatureKind::Sphere {
            placement: tilted(),
            radius: e("Rs"),
        },
    );
    let frustum = doc.add_feature(
        "frustum",
        FeatureKind::Cone {
            placement: tilted(),
            base_radius: e("R1"),
            top_radius: e("R2"),
            height: e("H"),
        },
    );
    let ring = doc.add_feature(
        "ring",
        FeatureKind::Torus {
            placement: tilted(),
            major_radius: e("R"),
            minor_radius: e("r"),
        },
    );
    for values in sets {
        set(&mut doc, &names, &values);
        let [rs, r1, r2, h, big, small] = values;
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        assert_measured_volume(&model, BodyRef::first(ball), 4.0 / 3.0 * PI * rs * rs * rs);
        assert_measured_volume(
            &model,
            BodyRef::first(frustum),
            PI * h / 3.0 * (r1 * r1 + r1 * r2 + r2 * r2),
        );
        assert_measured_volume(
            &model,
            BodyRef::first(ring),
            2.0 * PI * PI * big * small * small,
        );
        assert_eq!(roles(&model, BodyRef::first(ball)), [FaceRole::SphereFace]);
        assert_eq!(roles(&model, BodyRef::first(ring)), [FaceRole::TorusFace]);
        assert_eq!(
            roles(&model, BodyRef::first(frustum)),
            [FaceRole::CapStart, FaceRole::CapEnd, FaceRole::ConeSide]
        );
        let base = model
            .resolve_face(
                BodyRef::first(frustum),
                &FaceName::new(frustum, FaceRole::CapStart),
            )
            .expect("base");
        let Support::Plane { point, normal } = support(&model, &base) else {
            panic!("base is planar");
        };
        let origin = kernel::Point3::new(0.03, -0.012, 0.025);
        assert!((origin - point).dot(normal).abs() < 1e-12);
    }
}

/// Primitives combined with Booleans at three parameter sets each:
/// a ball end on a shaft (`pi Rc^2 L + 4/3 pi Rs^3 - 2/3 pi (Rs^3 -
/// (Rs^2 - Rc^2)^(3/2))`, the lens inside the shaft counted once), an
/// O-ring groove made by subtracting a torus centred on a cylinder's
/// surface (`pi Rc^2 L - (pi^2 r^2 Rc - 4/3 pi r^3)`, the inner half of the
/// tube by Pappus), a cone boss through a block's top (the frustum above
/// the top), an octant of a sphere cut from a block corner, and a
/// through-all hole along a ball-ended shaft's axis.
#[test]
fn primitives_combine_by_booleans_in_closed_form() {
    let names = ["Rc", "L", "Rs", "r", "B", "T", "C1", "C2", "CH", "S"];
    let sets = [
        [
            0.005, 0.030, 0.007, 0.001, 0.040, 0.010, 0.006, 0.003, 0.015, 0.008,
        ],
        [
            0.008, 0.050, 0.009, 0.002, 0.060, 0.012, 0.010, 0.002, 0.030, 0.010,
        ],
        [
            0.003, 0.020, 0.0045, 0.0005, 0.030, 0.006, 0.004, 0.0035, 0.010, 0.004,
        ],
    ];
    let mut doc = Document::new();
    params(&mut doc, &names, &sets[0]);
    let shaft = |doc: &mut Document| {
        doc.add_feature(
            "shaft",
            FeatureKind::Cylinder {
                placement: Placement::world(),
                radius: e("Rc"),
                height: e("L"),
            },
        )
    };
    let boolean = |doc: &mut Document, op, target: FeatureId, tool: FeatureId| {
        doc.add_feature(
            "combine",
            FeatureKind::Boolean {
                op,
                target: BodyRef::first(target),
                tool: BodyRef::first(tool),
            },
        )
    };
    let first = shaft(&mut doc);
    let ball = doc.add_feature(
        "ball",
        FeatureKind::Sphere {
            placement: Placement::world().with_offset(e3("0", "0", "L")),
            radius: e("Rs"),
        },
    );
    let ball_end = boolean(&mut doc, BooleanOp::Unite, first, ball);
    let second = shaft(&mut doc);
    let torus = doc.add_feature(
        "o-ring",
        FeatureKind::Torus {
            placement: Placement::world().with_offset(e3("0", "0", "L / 2")),
            major_radius: e("Rc"),
            minor_radius: e("r"),
        },
    );
    let grooved = boolean(&mut doc, BooleanOp::Subtract, second, torus);
    let block = |doc: &mut Document| {
        doc.add_feature(
            "block",
            FeatureKind::Block {
                placement: Placement::world().with_offset(e3("0", "0", "T / 2")),
                size: e3("B", "B", "T"),
            },
        )
    };
    let plate = block(&mut doc);
    let cone = doc.add_feature(
        "boss",
        FeatureKind::Cone {
            placement: Placement::world().with_offset(e3("0", "0", "T / 2")),
            base_radius: e("C1"),
            top_radius: e("C2"),
            height: e("CH"),
        },
    );
    let bossed = boolean(&mut doc, BooleanOp::Unite, plate, cone);
    let corner_block = block(&mut doc);
    let corner_ball = doc.add_feature(
        "corner ball",
        FeatureKind::Sphere {
            placement: Placement::world().with_offset(e3("B / 2", "B / 2", "T")),
            radius: e("S"),
        },
    );
    let notched = boolean(&mut doc, BooleanOp::Subtract, corner_block, corner_ball);
    // A through-all hole along the axis of another ball-ended shaft: its
    // length comes from the body extent, which bounds the sphere.
    let third = shaft(&mut doc);
    let third_ball = doc.add_feature(
        "ball",
        FeatureKind::Sphere {
            placement: Placement::world().with_offset(e3("0", "0", "L")),
            radius: e("Rs"),
        },
    );
    let ended = boolean(&mut doc, BooleanOp::Unite, third, third_ball);
    let drilled = doc.add_feature(
        "axial hole",
        FeatureKind::Hole {
            target: BodyRef::first(ended),
            placement: Placement::world().with_offset(e3("0", "0", "L + Rs")),
            position: [e("0"), e("0")],
            diameter: e("Rc"),
            depth: crate::HoleDepth::ThroughAll,
        },
    );
    for values in sets {
        set(&mut doc, &names, &values);
        let [rc, l, rs, r, b, t, c1, c2, ch, s] = values;
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        let lens =
            2.0 / 3.0 * PI * (rs * rs * rs - (rs * rs - rc * rc) * (rs * rs - rc * rc).sqrt());
        assert_measured_volume(
            &model,
            BodyRef::first(ball_end),
            PI * rc * rc * l + 4.0 / 3.0 * PI * rs * rs * rs - lens,
        );
        assert_measured_volume(
            &model,
            BodyRef::first(grooved),
            PI * rc * rc * l - (PI * PI * r * r * rc - 4.0 / 3.0 * PI * r * r * r),
        );
        // The frustum above the top starts at the radius it has there.
        let rt = c1 + (c2 - c1) * (t / 2.0) / ch;
        let above = ch - t / 2.0;
        assert_measured_volume(
            &model,
            BodyRef::first(bossed),
            b * b * t + PI * above / 3.0 * (rt * rt + rt * c2 + c2 * c2),
        );
        assert_measured_volume(
            &model,
            BodyRef::first(notched),
            b * b * t - PI * s * s * s / 6.0,
        );
        // The bore of radius Rc / 2 removes its column through the shaft
        // and, inside the ball, `2/3 pi (Rs^3 - (Rs^2 - rh^2)^(3/2))`.
        let rh = rc / 2.0;
        let column = PI * rh * rh * l
            + 2.0 / 3.0 * PI * (rs * rs * rs - (rs * rs - rh * rh) * (rs * rs - rh * rh).sqrt());
        assert_measured_volume(
            &model,
            BodyRef::first(drilled),
            PI * rc * rc * l + 4.0 / 3.0 * PI * rs * rs * rs - lens - column,
        );
        // Curved faces keep their primitive roles through the Booleans.
        for (body, name) in [
            (ball_end, FaceName::new(ball, FaceRole::SphereFace)),
            (grooved, FaceName::new(torus, FaceRole::TorusFace)),
            (bossed, FaceName::new(cone, FaceRole::ConeSide)),
            (notched, FaceName::new(corner_ball, FaceRole::SphereFace)),
        ] {
            let pieces = model
                .resolve_face_pieces(BodyRef::first(body), &name)
                .expect("live");
            assert!(!pieces.is_empty(), "{name}");
        }
    }
}

/// A torus handle standing on a block's top face with its axis in the
/// face, so the plane sections are the tube's meridian circles: the union
/// is the block plus the upper half torus, `B^2 T + pi^2 R r^2`, at three
/// parameter sets, and the torus face keeps its role.
#[test]
fn torus_handle_on_a_block_top_matches_closed_form() {
    let names = ["B", "T", "R", "r"];
    let mut doc = Document::new();
    params(&mut doc, &names, &[0.040, 0.010, 0.006, 0.0015]);
    let block = doc.add_feature(
        "block",
        FeatureKind::Block {
            placement: Placement::world().with_offset(e3("0", "0", "T / 2")),
            size: e3("B", "B", "T"),
        },
    );
    // World ZX: local z = world +Y, local x = world +Z, so the offset puts
    // the torus center on the top face with its axis along world Y.
    let handle = doc.add_feature(
        "handle",
        FeatureKind::Torus {
            placement: Placement::on(PlacementBase::WorldZX).with_offset(e3("T", "0", "0")),
            major_radius: e("R"),
            minor_radius: e("r"),
        },
    );
    let united = doc.add_feature(
        "united",
        FeatureKind::Boolean {
            op: BooleanOp::Unite,
            target: BodyRef::first(block),
            tool: BodyRef::first(handle),
        },
    );
    for values in [
        [0.040, 0.010, 0.006, 0.0015],
        [0.060, 0.020, 0.012, 0.004],
        [0.030, 0.012, 0.004, 0.003],
    ] {
        set(&mut doc, &names, &values);
        let [b, t, big, small] = values;
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        assert_measured_volume(
            &model,
            BodyRef::first(united),
            b * b * t + PI * PI * big * small * small,
        );
        let tube = model
            .resolve_face_pieces(
                BodyRef::first(united),
                &FaceName::new(handle, FaceRole::TorusFace),
            )
            .expect("live");
        assert!(!tube.is_empty());
    }
}

/// Tangent junctions on a shaft of radius `Rc` and length `L`: a
/// hemispherical end of the shaft's own radius (tangent-continuous along
/// the rim) unites to `pi Rc^2 L + 2/3 pi Rc^3` at three parameter sets;
/// a torus bead resting on the shaft (spine radius `Rc + r`, touching it
/// along a circle) is refused as tangent contact at the touching circle.
/// Pinned: flip to `pi Rc^2 L + 2 pi^2 (Rc + r) r^2` (the interiors are
/// disjoint) when the engine unites solids touching along a curve.
#[test]
fn tangent_junctions_on_a_shaft() {
    let names = ["Rc", "L", "r"];
    let mut doc = Document::new();
    params(&mut doc, &names, &[0.005, 0.030, 0.001]);
    let shaft = |doc: &mut Document| {
        doc.add_feature(
            "shaft",
            FeatureKind::Cylinder {
                placement: Placement::world(),
                radius: e("Rc"),
                height: e("L"),
            },
        )
    };
    let first = shaft(&mut doc);
    let dome = doc.add_feature(
        "dome",
        FeatureKind::Sphere {
            placement: Placement::world().with_offset(e3("0", "0", "L")),
            radius: e("Rc"),
        },
    );
    let domed = doc.add_feature(
        "domed",
        FeatureKind::Boolean {
            op: BooleanOp::Unite,
            target: BodyRef::first(first),
            tool: BodyRef::first(dome),
        },
    );
    let second = shaft(&mut doc);
    let bead = doc.add_feature(
        "bead",
        FeatureKind::Torus {
            placement: Placement::world().with_offset(e3("0", "0", "L / 2")),
            major_radius: e("Rc + r"),
            minor_radius: e("r"),
        },
    );
    let beaded = doc.add_feature(
        "beaded",
        FeatureKind::Boolean {
            op: BooleanOp::Unite,
            target: BodyRef::first(second),
            tool: BodyRef::first(bead),
        },
    );
    for values in [
        [0.005, 0.030, 0.001],
        [0.012, 0.020, 0.004],
        [0.002, 0.050, 0.0005],
    ] {
        set(&mut doc, &names, &values);
        let [rc, l, r] = values;
        let model = doc.regenerate();
        assert_eq!(model.status(domed), Some(&FeatureStatus::Ok));
        assert_measured_volume(
            &model,
            BodyRef::first(domed),
            PI * rc * rc * l + 2.0 / 3.0 * PI * rc * rc * rc,
        );
        let Some(FeatureStatus::Failed(FeatureFailure::GeneralBooleanRefused {
            reason, at, ..
        })) = model.status(beaded)
        else {
            panic!("expected the pinned refusal: {:?}", model.status(beaded));
        };
        // The bead touches the shaft along a whole circle; the engine
        // cannot yet certify that contact as tangential there.
        assert_eq!(*reason, crate::GeneralBooleanReason::AmbiguousGeometry);
        // The engine names a point of the touching circle.
        let at = at.expect("refusal point");
        assert!(((at.x * at.x + at.y * at.y).sqrt() - rc).abs() < 1e-9);
        assert!((at.z - l / 2.0).abs() < 1e-9);
        // The operands stay final and measure in closed form.
        assert_measured_volume(&model, BodyRef::first(second), PI * rc * rc * l);
        assert_measured_volume(
            &model,
            BodyRef::first(bead),
            2.0 * PI * PI * (rc + r) * r * r,
        );
    }
}

/// Invalid primitive dimensions are typed input failures.
#[test]
fn invalid_primitive_dimensions_are_typed() {
    let cases = [
        (
            FeatureKind::Cone {
                placement: Placement::world(),
                base_radius: e("2"),
                top_radius: e("2"),
                height: e("1"),
            },
            InputError::EqualConeRadii(2.0),
        ),
        (
            FeatureKind::Torus {
                placement: Placement::world(),
                major_radius: e("1"),
                minor_radius: e("1"),
            },
            InputError::TorusTubeTooThick {
                major: 1.0,
                minor: 1.0,
            },
        ),
        (
            FeatureKind::Sphere {
                placement: Placement::world(),
                radius: e("-1"),
            },
            InputError::NonPositive {
                input: "sphere radius",
                value: -1.0,
            },
        ),
        (
            FeatureKind::Cone {
                placement: Placement::world(),
                base_radius: e("1"),
                top_radius: e("0"),
                height: e("1"),
            },
            InputError::NonPositive {
                input: "cone top radius",
                value: 0.0,
            },
        ),
    ];
    for (kind, expected) in cases {
        let mut doc = Document::new();
        let feature = doc.add_feature("bad", kind);
        let model = doc.regenerate();
        assert_eq!(
            model.status(feature),
            Some(&FeatureStatus::Failed(FeatureFailure::InvalidInput(
                expected
            )))
        );
        assert!(model.final_bodies().is_empty());
    }
}
