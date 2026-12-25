//! Polygon-profile revolves against Pappus closed forms, revolve cuts and
//! adds on blocks, the whole-turn seam, and every typed revolve failure.

use kernel::{Frame, Point3, Vec3};

use super::{MJoin, assert_measured_volume, e, e3, first_moment, poly, support, xz};
use crate::geom::Support;
use crate::{
    BodyRef, CombineMode, Document, FaceName, FaceRole, FeatureFailure, FeatureId, FeatureKind,
    FeatureStatus, InputError, PatternLayout, Placement, PlacementBase, Profile, RevolveAxis,
    RevolveExtent, RevolveReason,
};

const PI: f64 = core::f64::consts::PI;

fn set(doc: &mut Document, values: &[(&str, &str)]) {
    for (name, source) in values {
        doc.set_parameter(name, source).expect("parameter");
    }
}

fn revolve(profile: Profile, axis: [(&str, &str); 2], extent: RevolveExtent) -> FeatureKind {
    FeatureKind::Revolve {
        placement: Placement::world(),
        profile,
        axis: RevolveAxis::Points(axis.map(|(x, y)| [e(x), e(y)])),
        extent,
        mode: CombineMode::NewBody,
    }
}

fn names_of(model: &crate::RegenResult, body: BodyRef) -> Vec<FaceRole> {
    let mut roles: Vec<FaceRole> = model
        .face_names(body)
        .expect("live body")
        .entries()
        .iter()
        .map(|(_, name)| name.as_ref().expect("every face named").role)
        .collect();
    roles.sort();
    roles
}

/// A trapezoid `(Ri, 0) (Ro, 0) (Ro - C, H) (Ri, H)` in meridian
/// coordinates, written in the placement plane about an axis through
/// `(X0, Y0)` along `(0.6, 0.8)`, with the profile on the right of the axis
/// or mirrored to its left; placed in the world or in a tilted, offset
/// frame; turned fully, by 90 degrees, or back by 200 degrees; at three
/// parameter sets. Volume `|a| * first moment`; faces: plane, cone, plane,
/// cylinder, plus the two caps of a partial turn.
#[test]
fn polygon_revolves_match_pappus_in_any_frame_on_either_side_of_the_axis() {
    let tilted = ([0.03, -0.012, 0.025], [0.36, 0.48, 0.8], [0.8, -0.6, 0.0]);
    let params = [
        [0.010, 0.025, 0.012, 0.004],
        [0.005, 0.030, 0.008, 0.010],
        [0.012, 0.014, 0.040, 0.001],
    ];
    for frame in [None, Some(tilted)] {
        for toward in [[0.8, -0.6], [-0.8, 0.6]] {
            for (extent, angle) in [
                (None, 2.0 * PI),
                (Some("90 deg"), 0.5 * PI),
                (Some("-200 deg"), 200.0 / 180.0 * PI),
            ] {
                let mut doc = Document::new();
                for name in ["Ri", "Ro", "H", "C"] {
                    doc.add_parameter(name, "1 mm").expect("parameter");
                }
                doc.add_parameter("X0", "7 mm").expect("parameter");
                doc.add_parameter("Y0", "-3 mm").expect("parameter");
                let at = |r: &str, h: &str| {
                    (
                        format!("X0 + ({}) * ({r}) + 0.6 * ({h})", toward[0]),
                        format!("Y0 + ({}) * ({r}) + 0.8 * ({h})", toward[1]),
                    )
                };
                let corners = [
                    at("Ri", "0"),
                    at("Ro", "0"),
                    at("Ro - C", "H"),
                    at("Ri", "H"),
                ];
                let refs: Vec<(&str, &str)> = corners
                    .iter()
                    .map(|(x, y)| (x.as_str(), y.as_str()))
                    .collect();
                let mut kind = revolve(
                    poly(&refs),
                    [("X0", "Y0"), ("X0 + 0.6", "Y0 + 0.8")],
                    extent.map_or(RevolveExtent::Full, |a| RevolveExtent::Angle(e(a))),
                );
                if let (Some((o, n, x)), FeatureKind::Revolve { placement, .. }) =
                    (frame, &mut kind)
                {
                    let s =
                        |v: [f64; 3]| e3(&v[0].to_string(), &v[1].to_string(), &v[2].to_string());
                    *placement = Placement::on(PlacementBase::Explicit {
                        origin: s(o),
                        normal: s(n),
                        x_dir: s(x),
                    });
                }
                let ring = doc.add_feature("ring", kind);
                let body = BodyRef::first(ring);
                let model_frame = match frame {
                    None => Frame::world(),
                    Some((o, n, x)) => Frame::new(
                        Point3::new(o[0], o[1], o[2]),
                        Vec3::new(n[0], n[1], n[2]),
                        Vec3::new(x[0], x[1], x[2]),
                    )
                    .expect("frame"),
                };
                for [ri, ro, h, c] in params {
                    let mm = |v: f64| format!("{} mm", v * 1000.0);
                    set(
                        &mut doc,
                        &[
                            ("Ri", &mm(ri)),
                            ("Ro", &mm(ro)),
                            ("H", &mm(h)),
                            ("C", &mm(c)),
                        ],
                    );
                    let model = doc.regenerate();
                    assert!(model.is_clean(), "{:?}", model.records());
                    let outline = [
                        ([ri, 0.0], MJoin::Line),
                        ([ro, 0.0], MJoin::Line),
                        ([ro - c, h], MJoin::Line),
                        ([ri, h], MJoin::Line),
                    ];
                    assert_measured_volume(&model, body, angle * first_moment(&outline));
                    let mut expected = vec![
                        FaceRole::Side(0),
                        FaceRole::Side(1),
                        FaceRole::Side(2),
                        FaceRole::Side(3),
                    ];
                    if extent.is_some() {
                        expected.extend([FaceRole::CapStart, FaceRole::CapEnd]);
                    }
                    expected.sort();
                    assert_eq!(names_of(&model, body), expected);
                    let face = |role| {
                        model
                            .resolve_face(body, &FaceName::new(ring, role))
                            .expect("role resolves")
                    };
                    // Side 1 sweeps the cone of half-angle atan(C / H).
                    let Support::Cone { half_angle, .. } =
                        support(&model, &face(FaceRole::Side(1)))
                    else {
                        panic!("side 1 is a cone");
                    };
                    assert!((half_angle - kcore::math::atan2(c, h)).abs() < 1e-12);
                    let Support::Cylinder { radius, .. } =
                        support(&model, &face(FaceRole::Side(3)))
                    else {
                        panic!("side 3 is a cylinder");
                    };
                    assert!((radius - ri).abs() < 1e-12);
                    assert!(matches!(
                        support(&model, &face(FaceRole::Side(0))),
                        Support::Plane { .. }
                    ));
                    if extent.is_some() {
                        // The start cap is the profile's own plane half:
                        // it contains the profile point at mid radius.
                        let rho = 0.5 * (ri + ro - c);
                        let local = [
                            0.007 + toward[0] * rho + 0.6 * 0.5 * h,
                            -0.003 + toward[1] * rho + 0.8 * 0.5 * h,
                        ];
                        let p = model_frame.point_at(local[0], local[1], 0.0);
                        let Support::Plane { point, normal } =
                            support(&model, &face(FaceRole::CapStart))
                        else {
                            panic!("start cap is planar");
                        };
                        assert!((p - point).dot(normal).abs() < 1e-12, "start cap plane");
                        let Support::Plane { point, normal } =
                            support(&model, &face(FaceRole::CapEnd))
                        else {
                            panic!("end cap is planar");
                        };
                        assert!((p - point).dot(normal).abs() > 1e-4, "end cap is turned");
                    }
                }
            }
        }
    }
}

/// A parameter sweep of the angle through a whole turn: magnitudes within
/// the tolerance of 360 degrees regenerate as a whole turn (no caps, the
/// complete Pappus volume), just below it as a partial turn, beyond it,
/// at zero, and below the facade's smallest angle as typed failures.
#[test]
fn angle_sweep_through_a_whole_turn_is_seamless() {
    let mut doc = Document::new();
    doc.add_parameter("A", "90 deg").expect("parameter");
    let ring = doc.add_feature(
        "ring",
        revolve(
            poly(&[("1", "0"), ("2", "0"), ("2", "1"), ("1", "1")]),
            [("0", "0"), ("0", "1")],
            RevolveExtent::Angle(e("A")),
        ),
    );
    let body = BodyRef::first(ring);
    let moment = 1.5; // (2^2 - 1^2) / 2 * 1
    for (angle, value, caps) in [
        ("359 deg", 359.0 / 180.0 * PI, true),
        ("360 deg - 1e-9", 2.0 * PI, false),
        ("360 deg", 2.0 * PI, false),
        ("360 deg + 1e-9", 2.0 * PI, false),
        ("-360 deg", 2.0 * PI, false),
        ("-359.9 deg", 359.9 / 180.0 * PI, true),
    ] {
        set(&mut doc, &[("A", angle)]);
        let model = doc.regenerate();
        assert!(model.is_clean(), "{angle}: {:?}", model.records());
        assert_measured_volume(&model, body, value * moment);
        let cap = model.resolve_face(body, &FaceName::new(ring, FaceRole::CapStart));
        assert_eq!(cap.is_ok(), caps, "{angle}");
    }
    let failure = |doc: &Document| match doc.regenerate().status(ring) {
        Some(FeatureStatus::Failed(failure)) => failure.clone(),
        other => panic!("expected a failure, got {other:?}"),
    };
    set(&mut doc, &[("A", "361 deg")]);
    assert!(matches!(
        failure(&doc),
        FeatureFailure::InvalidInput(InputError::AngleBeyondFullTurn(a)) if a > 2.0 * PI
    ));
    set(&mut doc, &[("A", "0")]);
    assert_eq!(
        failure(&doc),
        FeatureFailure::InvalidInput(InputError::ZeroAngle)
    );
    set(&mut doc, &[("A", "1e-12")]);
    assert!(matches!(
        failure(&doc),
        FeatureFailure::RevolveRefused {
            profile: 0,
            reason: RevolveReason::InvalidDimension,
            ..
        }
    ));
}

/// Every facade refusal of `revolve_region` and every revolve input check
/// is its own typed failure; a failed revolve builds nothing, its
/// dependents are skipped, and independent features still regenerate.
#[test]
fn revolve_failures_are_typed_and_atomic() {
    let y_axis = [("0", "0"), ("0", "1")];
    let full = || RevolveExtent::Full;
    let cases: Vec<(FeatureKind, FeatureFailure)> = vec![
        (
            revolve(
                poly(&[("-1", "0"), ("1", "0"), ("1", "1"), ("-1", "1")]),
                y_axis,
                full(),
            ),
            revolve_refused(RevolveReason::CrossesAxis),
        ),
        (
            revolve(poly(&[("0", "0"), ("1", "0"), ("0", "1")]), y_axis, full()),
            revolve_refused(RevolveReason::ConeApex),
        ),
        (
            revolve(
                poly(&[("1", "0"), ("2", "0"), ("2", "1"), ("1", "1")]),
                [("0", "0"), ("0", "0")],
                full(),
            ),
            revolve_refused(RevolveReason::InvalidAxis),
        ),
        (
            revolve(poly(&[("1", "0"), ("2", "0")]), y_axis, full()),
            FeatureFailure::InvalidInput(InputError::TooFewProfilePoints),
        ),
        (
            FeatureKind::Revolve {
                placement: Placement::world(),
                profile: poly(&[("1", "0"), ("2", "0"), ("2", "1"), ("1", "1")]),
                axis: RevolveAxis::SketchLine(ksketch::LineId::from_raw(0)),
                extent: full(),
                mode: CombineMode::NewBody,
            },
            FeatureFailure::InvalidInput(InputError::AxisLineNeedsSketchProfile),
        ),
    ];
    for (kind, expected) in cases {
        let mut doc = Document::new();
        let bad = doc.add_feature("bad", kind);
        let after = doc.add_feature(
            "dependent",
            FeatureKind::Hole {
                target: BodyRef::first(bad),
                placement: Placement::world(),
                position: [e("1.5"), e("0.5")],
                diameter: e("0.1"),
                depth: crate::HoleDepth::ThroughAll,
            },
        );
        let independent = doc.add_feature(
            "independent",
            revolve(
                poly(&[("1", "0"), ("2", "0"), ("2", "1"), ("1", "1")]),
                y_axis,
                full(),
            ),
        );
        let model = doc.regenerate();
        match (model.status(bad), &expected) {
            (
                Some(FeatureStatus::Failed(FeatureFailure::RevolveRefused {
                    reason, refusal, ..
                })),
                FeatureFailure::RevolveRefused { reason: want, .. },
            ) => {
                assert_eq!(reason, want);
                assert!(matches!(refusal, kernel::SolidRefusal::InvalidRegion(_)));
            }
            (Some(FeatureStatus::Failed(failure)), _) => assert_eq!(failure, &expected),
            (other, _) => panic!("expected {expected:?}, got {other:?}"),
        }
        assert_eq!(
            model.status(after),
            Some(&FeatureStatus::Skipped { input: bad })
        );
        assert_eq!(model.status(independent), Some(&FeatureStatus::Ok));
        assert_eq!(model.live_bodies().len(), 1);
        let part = model.session().part(model.part_id()).expect("part");
        assert_eq!(part.bodies().count(), 1, "nothing left by the failure");
    }
}

fn revolve_refused(reason: RevolveReason) -> FeatureFailure {
    FeatureFailure::RevolveRefused {
        profile: 0,
        reason,
        refusal: kernel::SolidRefusal::AssemblyRejected,
    }
}

/// An `L x L x T` block with a countersunk hole turned into its top face
/// (bore radius `r` to depth `D`, 45-degree countersink of depth `c`), a
/// circular pattern of it, a turned annular groove (full and partial),
/// and a revolved boss with a chamfered top added; three parameter sets.
#[test]
fn revolve_cuts_and_adds_on_blocks_match_closed_form() {
    let mut doc = Document::new();
    for (name, source) in [
        ("L", "60 mm"),
        ("T", "10 mm"),
        ("X", "18 mm"),
        ("r", "2 mm"),
        ("D", "6 mm"),
        ("c", "1.5 mm"),
        ("n", "4"),
        ("a", "5 mm"),
        ("w", "2 mm"),
        ("d", "3 mm"),
        ("G", "135 deg"),
    ] {
        doc.add_parameter(name, source).expect("parameter");
    }
    let block = doc.add_feature(
        "block",
        FeatureKind::Block {
            placement: Placement::world().with_offset(e3("0", "0", "T / 2")),
            size: e3("L", "L", "T"),
        },
    );
    let countersink = doc.add_feature(
        "countersink",
        FeatureKind::Revolve {
            placement: xz(),
            profile: poly(&[
                ("X", "T - D"),
                ("X + r", "T - D"),
                ("X + r", "T - c"),
                ("X + r + c + 1 mm", "T + 1 mm"),
                ("X", "T + 1 mm"),
            ]),
            axis: RevolveAxis::Points([[e("X"), e("0")], [e("X"), e("1")]]),
            extent: RevolveExtent::Full,
            mode: CombineMode::Cut(BodyRef::first(block)),
        },
    );
    let ring = doc.add_feature(
        "bolt circle",
        FeatureKind::Pattern {
            seed: countersink,
            target: BodyRef::first(countersink),
            layout: PatternLayout::Circular {
                axis_origin: e3("0", "0", "0"),
                axis_direction: e3("0", "0", "1"),
                angle_step: e("360 deg / n"),
                count: e("n"),
            },
        },
    );
    let groove = |extent| FeatureKind::Revolve {
        placement: xz(),
        profile: poly(&[
            ("a", "T - d"),
            ("a + w", "T - d"),
            ("a + w", "T + 1 mm"),
            ("a", "T + 1 mm"),
        ]),
        axis: RevolveAxis::Points([[e("0"), e("0")], [e("0"), e("1")]]),
        extent,
        mode: CombineMode::Cut(BodyRef::first(ring)),
    };
    let full_groove = doc.add_feature("groove", groove(RevolveExtent::Full));
    let mut partial = doc.clone();
    partial.set_suppressed(full_groove, true).expect("suppress");
    let arc_groove = partial.add_feature("arc groove", {
        let mut kind = groove(RevolveExtent::Angle(e("G")));
        if let FeatureKind::Revolve { mode, .. } = &mut kind {
            *mode = CombineMode::Cut(BodyRef::first(full_groove));
        }
        kind
    });
    let boss = |doc: &mut Document, target: FeatureId| {
        doc.add_feature(
            "boss",
            FeatureKind::Revolve {
                placement: xz(),
                profile: poly(&[
                    ("0", "T / 2"),
                    ("a - 1 mm", "T / 2"),
                    ("a - 1 mm", "T + 2 * d - c"),
                    ("a - 1 mm - c", "T + 2 * d"),
                    ("0", "T + 2 * d"),
                ]),
                axis: RevolveAxis::Points([[e("0"), e("0")], [e("0"), e("1")]]),
                extent: RevolveExtent::Full,
                mode: CombineMode::Add(BodyRef::first(target)),
            },
        )
    };
    let full_boss = boss(&mut doc, full_groove);
    let partial_boss = boss(&mut partial, arc_groove);
    for values in [
        [
            0.060, 0.010, 0.018, 0.002, 0.006, 0.0015, 4.0, 0.005, 0.002, 0.003,
        ],
        [
            0.080, 0.012, 0.025, 0.003, 0.009, 0.002, 6.0, 0.008, 0.004, 0.005,
        ],
        [
            0.050, 0.008, 0.015, 0.0015, 0.004, 0.001, 3.0, 0.006, 0.0015, 0.002,
        ],
    ] {
        let [l, t, x, r, dd, c, n, a, w, d] = values;
        let mm = |v: f64| format!("{} mm", v * 1000.0);
        let assignments = [
            ("L", mm(l)),
            ("T", mm(t)),
            ("X", mm(x)),
            ("r", mm(r)),
            ("D", mm(dd)),
            ("c", mm(c)),
            ("n", n.to_string()),
            ("a", mm(a)),
            ("w", mm(w)),
            ("d", mm(d)),
        ];
        let assignments: Vec<(&str, &str)> =
            assignments.iter().map(|(k, v)| (*k, v.as_str())).collect();
        set(&mut doc, &assignments);
        set(&mut partial, &assignments);
        // Bore below the countersink plus a frustum from r to r + c.
        let sink = PI * r * r * (dd - c) + PI * c / 3.0 * (r * r + r * (r + c) + (r + c) * (r + c));
        let annulus = 0.5 * ((a + w) * (a + w) - a * a) * d;
        let rb = a - 0.001;
        let above = 2.0 * d;
        let boss_volume = PI * rb * rb * (above - c)
            + PI * c / 3.0 * (rb * rb + rb * (rb - c) + (rb - c) * (rb - c));
        let base = l * l * t - n * sink;
        for (document, result, groove_angle) in [
            (&doc, full_boss, 2.0 * PI),
            (&partial, partial_boss, 0.75 * PI),
        ] {
            let model = document.regenerate();
            assert!(model.is_clean(), "{:?}", model.records());
            assert_measured_volume(
                &model,
                BodyRef::first(result),
                base - groove_angle * annulus + boss_volume,
            );
            // Every countersink cone keeps its name through the pattern,
            // the groove, and the boss: one 45-degree cone per instance.
            let body = BodyRef::first(result);
            for instance in 0..n as u32 {
                let mut name = FaceName::new(
                    if instance == 0 { countersink } else { ring },
                    FaceRole::Side(2),
                );
                name.instance = instance;
                let face = model.resolve_face(body, &name).expect("countersink cone");
                let Support::Cone { half_angle, .. } = support(&model, &face) else {
                    panic!("countersink is a cone");
                };
                assert!((half_angle - PI / 4.0).abs() < 1e-12);
            }
            // The boss's chamfer survives its union.
            let chamfer = FaceName::new(
                if groove_angle < 2.0 * PI {
                    partial_boss
                } else {
                    full_boss
                },
                FaceRole::Side(2),
            );
            assert!(matches!(
                support(
                    &model,
                    &model.resolve_face(body, &chamfer).expect("chamfer")
                ),
                Support::Cone { .. }
            ));
        }
    }
}
