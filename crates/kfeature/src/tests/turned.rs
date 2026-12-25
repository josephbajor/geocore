//! Sketch-driven revolves: turned parts whose profiles change with their
//! parameters, against hand-derived closed forms.

use ksketch::ProfileSource;

use super::sketcher::{Join, Sketcher};
use super::{MJoin, assert_measured_volume, e, e3, first_moment, poly, support, xz};
use crate::geom::Support;
use crate::{
    BodyRef, CombineMode, Document, FaceName, FaceRole, FeatureFailure, FeatureId, FeatureKind,
    FeatureStatus, InputError, Placement, PlacementBase, Profile, ProfileSelection, RevolveAxis,
    RevolveExtent, RevolveReason, SketchProfile,
};

const PI: f64 = core::f64::consts::PI;

fn set(doc: &mut Document, names: &[&str], values: &[f64]) {
    for (name, value) in names.iter().zip(values) {
        doc.set_parameter(name, &format!("{} mm", value * 1000.0))
            .expect("parameter");
    }
}

fn add_params(doc: &mut Document, names: &[&str], values: &[f64]) {
    for (name, value) in names.iter().zip(values) {
        doc.add_parameter(name, &format!("{} mm", value * 1000.0))
            .expect("parameter");
    }
}

fn sketch_revolve(
    sketch: FeatureId,
    axis: RevolveAxis,
    extent: RevolveExtent,
    mode: CombineMode,
) -> FeatureKind {
    FeatureKind::Revolve {
        placement: Placement::world(),
        profile: Profile::Sketch(SketchProfile {
            sketch,
            selection: ProfileSelection::All,
        }),
        axis,
        extent,
        mode,
    }
}

fn side(feature: FeatureId, source: ProfileSource) -> FaceName {
    FaceName::new(feature, FaceRole::SketchSide(source))
}

/// A stepped shaft turned about a sketch construction line: radius `R1`
/// to `L1`, radius `R2` to `L2` with a groove of floor radius `Rg` and
/// width `Gw` at `G0`, and a hemispherical dome of radius `R2`; then an
/// O-ring groove of depth `Od` and width `Ow` at `O0` cut into the `R1`
/// section by a polygon revolve. Volume
/// `pi R1^2 L1 + pi R2^2 (L2 - L1) - pi (R2^2 - Rg^2) Gw + 2/3 pi R2^3`
/// minus `pi (R1^2 - (R1 - Od)^2) Ow` (cross-checked by Pappus with the outline's boundary-integral moment),
/// at three parameter sets; the two `R2` shoulders share one cylinder and
/// keep distinct names.
#[test]
fn stepped_shaft_with_groove_dome_and_o_ring_groove_follows_its_parameters() {
    let names = ["R1", "L1", "R2", "L2", "Rg", "G0", "Gw", "O0", "Ow", "Od"];
    let sets = [
        [
            0.012, 0.030, 0.008, 0.070, 0.006, 0.045, 0.005, 0.010, 0.003, 0.002,
        ],
        [
            0.015, 0.020, 0.010, 0.090, 0.007, 0.050, 0.008, 0.006, 0.004, 0.003,
        ],
        [
            0.010, 0.040, 0.004, 0.060, 0.003, 0.048, 0.002, 0.020, 0.002, 0.001,
        ],
    ];
    let mut doc = Document::new();
    add_params(&mut doc, &names, &sets[0]);
    let mut s = Sketcher::new(&doc);
    let sides = s.outline(&[
        ("0", "0", Join::Line),
        ("R1", "0", Join::Line),
        ("R1", "L1", Join::Line),
        ("R2", "L1", Join::Line),
        ("R2", "G0", Join::Line),
        ("Rg", "G0", Join::Line),
        ("Rg", "G0 + Gw", Join::Line),
        ("R2", "G0 + Gw", Join::Line),
        ("R2", "L2", Join::Arc("0", "L2", true)),
        ("0", "L2 + R2", Join::Line),
    ]);
    let axis = s.construction_line(("0", "0"), ("0", "L2"));
    let sketch = doc.add_feature("profile", FeatureKind::Sketch(Box::new(s.finish(xz()))));
    let shaft = doc.add_feature(
        "shaft",
        sketch_revolve(
            sketch,
            RevolveAxis::SketchLine(axis),
            RevolveExtent::Full,
            CombineMode::NewBody,
        ),
    );
    let o_ring = doc.add_feature(
        "o-ring groove",
        FeatureKind::Revolve {
            placement: xz(),
            profile: poly(&[
                ("R1 - Od", "O0"),
                ("R1 + 1 mm", "O0"),
                ("R1 + 1 mm", "O0 + Ow"),
                ("R1 - Od", "O0 + Ow"),
            ]),
            axis: RevolveAxis::Points([[e("0"), e("0")], [e("0"), e("1")]]),
            extent: RevolveExtent::Full,
            mode: CombineMode::Cut(BodyRef::first(shaft)),
        },
    );
    let body = BodyRef::first(o_ring);
    for values in sets {
        set(&mut doc, &names, &values);
        let [r1, l1, r2, l2, rg, _, gw, _, ow, od] = values;
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        let shaft_volume = PI * r1 * r1 * l1 + PI * r2 * r2 * (l2 - l1)
            - PI * (r2 * r2 - rg * rg) * gw
            + 2.0 / 3.0 * PI * r2 * r2 * r2;
        // Pappus with the boundary-integral moment of the same outline.
        let [_, _, _, _, _, g0, ..] = values;
        let outline = [
            ([0.0, 0.0], MJoin::Line),
            ([r1, 0.0], MJoin::Line),
            ([r1, l1], MJoin::Line),
            ([r2, l1], MJoin::Line),
            ([r2, g0], MJoin::Line),
            ([rg, g0], MJoin::Line),
            ([rg, g0 + gw], MJoin::Line),
            ([r2, g0 + gw], MJoin::Line),
            ([r2, l2], MJoin::Arc([0.0, l2], true)),
            ([0.0, l2 + r2], MJoin::Line),
        ];
        let pappus = 2.0 * PI * first_moment(&outline);
        assert!((pappus - shaft_volume).abs() <= 1e-12 * shaft_volume);
        let expected = shaft_volume - PI * (r1 * r1 - (r1 - od) * (r1 - od)) * ow;
        assert_measured_volume(&model, body, expected);
        let face = |source| {
            model
                .resolve_face_pieces(body, &side(shaft, source))
                .expect("live")
        };
        let radius_of = |source| match face(source).as_slice() {
            [f, ..] => match support(&model, f) {
                Support::Cylinder { radius, .. } | Support::Sphere { radius, .. } => radius,
                other => panic!("unexpected carrier {other:?}"),
            },
            [] => panic!("{source:?} has no face"),
        };
        // The R1 cylinder is split by the O-ring groove; the two R2
        // shoulders are separate faces of one cylinder.
        assert_eq!(face(sides[1]).len(), 2);
        for shoulder in [sides[3], sides[7]] {
            assert_eq!(face(shoulder).len(), 1);
            assert!((radius_of(shoulder) - r2).abs() < 1e-12);
        }
        assert_ne!(face(sides[3]), face(sides[7]));
        assert!((radius_of(sides[5]) - rg).abs() < 1e-12, "groove floor");
        assert!((radius_of(sides[8]) - r2).abs() < 1e-12, "dome");
        assert!(matches!(
            support(&model, &face(sides[8])[0]),
            Support::Sphere { .. }
        ));
        let floor = model
            .resolve_face(body, &FaceName::new(o_ring, FaceRole::Side(0)))
            .expect("o-ring floor plane");
        assert!(matches!(support(&model, &floor), Support::Plane { .. }));
        let bottom = model
            .resolve_face(body, &FaceName::new(o_ring, FaceRole::Side(3)))
            .expect("o-ring groove floor cylinder");
        let Support::Cylinder { radius, .. } = support(&model, &bottom) else {
            panic!("groove floor is a cylinder");
        };
        assert!((radius - (r1 - od)).abs() < 1e-12);
    }
    // Deterministic: two regenerations and a text round trip give
    // bit-identical measures and identical face and edge names.
    let text = doc.to_text();
    let parsed = Document::from_text(&text).expect("parse");
    assert_eq!(parsed, doc);
    let fingerprint = |model: &crate::RegenResult| {
        let m = model.measure(body).expect("measure");
        let c = m.centroid.expect("centroid");
        let names: Vec<String> = model
            .face_names(body)
            .expect("names")
            .entries()
            .iter()
            .map(|(_, name)| name.as_ref().map_or("-".to_owned(), ToString::to_string))
            .collect();
        let edges: Vec<String> = model
            .edge_names(body)
            .expect("edges")
            .into_iter()
            .map(|(_, name)| name.map_or("-".to_owned(), |n| n.to_string()))
            .collect();
        (
            [m.volume, m.surface_area, c.x, c.y, c.z].map(f64::to_bits),
            names,
            edges,
        )
    };
    let first = fingerprint(&doc.regenerate());
    assert_eq!(fingerprint(&doc.regenerate()), first);
    assert_eq!(fingerprint(&parsed.regenerate()), first);
}

/// A flanged bushing (bore `Rb`, flange `Rf` x `F`, body `Ro` to `H`)
/// sketched on a tilted, offset plane to the left of a vertical axis given
/// by points, turned by `A` (270 degrees, then a whole turn): volume
/// `A [(Rf^2 - Rb^2) F + (Ro^2 - Rb^2) (H - F)] / 2`.
#[test]
fn flanged_bushing_on_a_tilted_plane_left_of_its_axis() {
    let names = ["Rb", "Rf", "F", "Ro", "H"];
    let sets = [
        [0.005, 0.020, 0.004, 0.010, 0.025],
        [0.008, 0.030, 0.006, 0.012, 0.020],
        [0.003, 0.012, 0.002, 0.004, 0.040],
    ];
    let mut doc = Document::new();
    add_params(&mut doc, &names, &sets[0]);
    doc.add_parameter("A", "270 deg").expect("parameter");
    let mut s = Sketcher::new(&doc);
    let sides = s.outline(&[
        ("-Rb", "0", Join::Line),
        ("-Rf", "0", Join::Line),
        ("-Rf", "F", Join::Line),
        ("-Ro", "F", Join::Line),
        ("-Ro", "H", Join::Line),
        ("-Rb", "H", Join::Line),
    ]);
    let plane = Placement::on(PlacementBase::Explicit {
        origin: e3("0.1", "-0.05", "0.02"),
        normal: e3("0.36", "0.48", "0.8"),
        x_dir: e3("0.8", "-0.6", "0"),
    })
    .with_offset(e3("1 mm", "2 mm", "0"))
    .with_rotation(e("15 deg"));
    let sketch = doc.add_feature("profile", FeatureKind::Sketch(Box::new(s.finish(plane))));
    let bushing = doc.add_feature(
        "bushing",
        sketch_revolve(
            sketch,
            RevolveAxis::Points([[e("0"), e("0")], [e("0"), e("1")]]),
            RevolveExtent::Angle(e("A")),
            CombineMode::NewBody,
        ),
    );
    let body = BodyRef::first(bushing);
    for (angle_source, angle) in [("270 deg", 1.5 * PI), ("360 deg", 2.0 * PI)] {
        doc.set_parameter("A", angle_source).expect("parameter");
        for values in sets {
            set(&mut doc, &names, &values);
            let [rb, rf, f, ro, h] = values;
            let model = doc.regenerate();
            assert!(model.is_clean(), "{:?}", model.records());
            let expected = 0.5 * angle * ((rf * rf - rb * rb) * f + (ro * ro - rb * rb) * (h - f));
            assert_measured_volume(&model, body, expected);
            for (k, source) in sides.iter().enumerate() {
                let face = model
                    .resolve_face(body, &side(bushing, *source))
                    .expect("every side named");
                let carrier = support(&model, &face);
                let radius = match carrier {
                    Support::Cylinder { radius, .. } => Some(radius),
                    _ => None,
                };
                // Odd sides run along the axis: bore, flange rim, body.
                let want = match k {
                    1 => Some(rf),
                    3 => Some(ro),
                    5 => Some(rb),
                    _ => None,
                };
                match want {
                    Some(r) => assert!((radius.expect("cylinder") - r).abs() < 1e-12),
                    None => assert!(matches!(carrier, Support::Plane { .. })),
                }
            }
            let cap = model.resolve_face(body, &FaceName::new(bushing, FaceRole::CapEnd));
            assert_eq!(cap.is_ok(), angle < 2.0 * PI);
        }
    }
}

/// A pulley turned about the sketch's horizontal construction line: rim
/// `Ro`, bore `Rb`, width `W`, and a V-groove from `(a, Ro)` down to
/// `(W / 2, Rv)`: volume `pi (Ro^2 - Rb^2) W - 2 pi A rho` with the groove
/// triangle's area `A = (W - 2a)(Ro - Rv) / 2` and centroid radius
/// `rho = (2 Ro + Rv) / 3`; the groove flanks are cones.
#[test]
fn pulley_with_a_v_groove_about_a_horizontal_sketch_line() {
    let names = ["Rb", "Ro", "W", "a", "Rv"];
    let sets = [
        [0.004, 0.030, 0.020, 0.003, 0.020],
        [0.006, 0.040, 0.016, 0.002, 0.034],
        [0.002, 0.025, 0.030, 0.008, 0.012],
    ];
    let mut doc = Document::new();
    add_params(&mut doc, &names, &sets[0]);
    let mut s = Sketcher::new(&doc);
    let sides = s.outline(&[
        ("0", "Rb", Join::Line),
        ("0", "Ro", Join::Line),
        ("a", "Ro", Join::Line),
        ("W / 2", "Rv", Join::Line),
        ("W - a", "Ro", Join::Line),
        ("W", "Ro", Join::Line),
        ("W", "Rb", Join::Line),
    ]);
    let axis = s.construction_line(("0", "0"), ("W", "0"));
    let sketch = doc.add_feature(
        "profile",
        FeatureKind::Sketch(Box::new(s.finish(Placement::on(PlacementBase::WorldYZ)))),
    );
    let pulley = doc.add_feature(
        "pulley",
        sketch_revolve(
            sketch,
            RevolveAxis::SketchLine(axis),
            RevolveExtent::Full,
            CombineMode::NewBody,
        ),
    );
    let body = BodyRef::first(pulley);
    for values in sets {
        set(&mut doc, &names, &values);
        let [rb, ro, w, a, rv] = values;
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        let area = (w - 2.0 * a) * (ro - rv) / 2.0;
        let expected = PI * (ro * ro - rb * rb) * w - 2.0 * PI * area * (2.0 * ro + rv) / 3.0;
        assert_measured_volume(&model, body, expected);
        for flank in [sides[2], sides[3]] {
            let face = model
                .resolve_face(body, &side(pulley, flank))
                .expect("flank");
            let Support::Cone { half_angle, .. } = support(&model, &face) else {
                panic!("groove flank is a cone");
            };
            let expected = kcore::math::atan2(ro - rv, w / 2.0 - a);
            assert!((half_angle - expected).abs() < 1e-12);
        }
    }
}

/// Sketch-only revolve refusals: a half-disk notch touching the axis at
/// two isolated points, a circle tangent to the axis, and an axis line
/// that is not in the sketch.
#[test]
fn sketch_revolve_refusals_are_typed() {
    let doc = Document::new();
    let mut notch = Sketcher::new(&doc);
    notch.outline(&[
        ("0", "-1", Join::Arc("0", "0", true)),
        ("0", "1", Join::Line),
        ("2", "1", Join::Line),
        ("2", "-1", Join::Line),
    ]);
    let mut tangent = Sketcher::new(&doc);
    tangent.circle("1", "0", "2");
    let mut plain = Sketcher::new(&doc);
    plain.outline(&[
        ("1", "0", Join::Line),
        ("2", "0", Join::Line),
        ("2", "1", Join::Line),
        ("1", "1", Join::Line),
    ]);
    let y_axis = RevolveAxis::Points([[e("0"), e("0")], [e("0"), e("1")]]);
    let cases = [
        (
            notch,
            y_axis.clone(),
            FeatureFailure::RevolveRefused {
                profile: 0,
                reason: RevolveReason::AxisContact,
                refusal: kernel::SolidRefusal::AssemblyRejected,
            },
        ),
        (
            tangent,
            y_axis,
            FeatureFailure::RevolveRefused {
                profile: 0,
                reason: RevolveReason::SpindleTorus,
                refusal: kernel::SolidRefusal::AssemblyRejected,
            },
        ),
        (
            plain,
            RevolveAxis::SketchLine(ksketch::LineId::from_raw(99)),
            FeatureFailure::InvalidInput(InputError::AxisLineNotInSketch(
                ksketch::LineId::from_raw(99),
            )),
        ),
    ];
    for (sketcher, axis, expected) in cases {
        let mut doc = Document::new();
        let sketch = doc.add_feature(
            "profile",
            FeatureKind::Sketch(Box::new(sketcher.finish(Placement::world()))),
        );
        let turned = doc.add_feature(
            "turned",
            sketch_revolve(sketch, axis, RevolveExtent::Full, CombineMode::NewBody),
        );
        let model = doc.regenerate();
        assert_eq!(model.status(sketch), Some(&FeatureStatus::Ok));
        match (model.status(turned), &expected) {
            (
                Some(FeatureStatus::Failed(FeatureFailure::RevolveRefused { reason, .. })),
                FeatureFailure::RevolveRefused { reason: want, .. },
            ) => assert_eq!(reason, want),
            (Some(FeatureStatus::Failed(failure)), _) => assert_eq!(failure, &expected),
            (other, _) => panic!("expected {expected:?}, got {other:?}"),
        }
        assert!(model.final_bodies().is_empty());
    }
}
