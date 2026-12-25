//! Chamfer and fillet failures: every typed failure the feature reaches,
//! the facade mapping of the rest, failure isolation, and the pinned
//! engine refusals with the closed form each must flip to.

use kernel::{BlendEdgeFault, BlendRefusal, GeneralBooleanRefusal};

use super::blends::{block_face, chamfer, fillet, fillet_area, fillet_offset, params};
use super::sketcher::Sketcher;
use super::{assert_volume, drilled_plate, e, e3, poly, rect, xz};
use crate::failure::BlendReason;
use crate::{
    BlockSide, BodyRef, BooleanOp, CombineMode, Document, EdgeRef, EdgeRefError, FaceName,
    FaceRole, FeatureFailure, FeatureId, FeatureKind, FeatureStatus, GeneralBooleanReason,
    HoleDepth, InputError, Placement, PlacementBase, Profile, ProfileSelection, RegenResult,
    RevolveAxis, RevolveExtent, SketchProfile,
};

const PI: f64 = core::f64::consts::PI;
const S45: f64 = core::f64::consts::FRAC_1_SQRT_2;

/// A predicate on the expected failure.
type Expected = dyn Fn(&FeatureFailure) -> bool;

fn failure(model: &RegenResult, id: FeatureId) -> &FeatureFailure {
    match model.status(id) {
        Some(FeatureStatus::Failed(failure)) => failure,
        other => panic!("expected a failure, got {other:?}"),
    }
}

/// The blend reason of a failed feature and the index of the edge
/// reference it names.
fn refused(model: &RegenResult, id: FeatureId) -> (BlendReason, Option<u32>) {
    match failure(model, id) {
        FeatureFailure::BlendRefused {
            reason,
            index,
            edge,
            ..
        } => {
            assert_eq!(index.is_some(), edge.is_some());
            (*reason, *index)
        }
        other => panic!("expected a blend refusal, got {other:?}"),
    }
}

/// `feature` builds cleanly and its body has the closed-form `volume`.
fn builds(doc: &Document, feature: FeatureId, volume: f64) {
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    assert_volume(&model, BodyRef::first(feature), volume);
    super::blends::all_named(&model, BodyRef::first(feature));
}

fn block(doc: &mut Document, size: [&str; 3]) -> FeatureId {
    doc.add_feature(
        "block",
        FeatureKind::Block {
            placement: Placement::world(),
            size: e3(size[0], size[1], size[2]),
        },
    )
}

fn hole(doc: &mut Document, target: BodyRef, diameter: &str) -> FeatureId {
    doc.add_feature(
        "hole",
        FeatureKind::Hole {
            target,
            placement: Placement::world().with_offset(e3("0", "0", "1")),
            position: [e("0"), e("0")],
            diameter: e(diameter),
            depth: HoleDepth::ThroughAll,
        },
    )
}

/// Input and resolver failures: a non-positive size, an empty edge list,
/// two references to one edge, faces that do not exist or are not
/// adjacent, an ambiguous reference (and its `nth` fix).
#[test]
fn inputs_and_edge_references_fail_typed() {
    use BlockSide::{NegY, NegZ, PosX, PosZ};
    let mut doc = Document::new();
    params(&mut doc, &[("d", 0.0)]);
    let b = block(&mut doc, ["0.04", "0.03", "0.02"]);
    let f = |side| block_face(b, side);
    let edge = EdgeRef::between(f(PosX), f(PosZ));
    let c = doc.add_feature("c", chamfer(BodyRef::first(b), vec![edge.clone()], "d"));
    let model = doc.regenerate();
    assert_eq!(
        failure(&model, c),
        &FeatureFailure::InvalidInput(InputError::NonPositive {
            input: "chamfer distance",
            value: 0.0,
        })
    );
    params(&mut doc, &[("d", 0.002)]);
    let cases: [(Vec<EdgeRef>, &Expected); 4] = [
        (vec![], &|f| {
            matches!(
                f,
                FeatureFailure::BlendRefused {
                    reason: BlendReason::NoEdges,
                    index: None,
                    refusal: BlendRefusal::NoEdges,
                    ..
                }
            )
        }),
        (
            vec![edge.clone(), EdgeRef::nth(f(PosZ), f(PosX), 0)],
            &|f| {
                matches!(
                    f,
                    FeatureFailure::BlendRefused {
                        reason: BlendReason::DuplicateEdge,
                        index: Some(1),
                        ..
                    }
                )
            },
        ),
        (
            vec![edge.clone(), EdgeRef::between(f(PosZ), f(NegZ))],
            &|f| {
                matches!(
                    f,
                    FeatureFailure::EdgeUnresolved { index: 1, error, .. }
                        if matches!(**error, EdgeRefError::NoSuchEdge { count: 0, .. })
                )
            },
        ),
        (
            vec![EdgeRef::between(
                f(PosZ),
                FaceName::new(c, FaceRole::Blend(0)),
            )],
            &|f| {
                matches!(
                    f,
                    FeatureFailure::EdgeUnresolved { index: 0, error, .. }
                        if matches!(**error, EdgeRefError::NoSuchFace(_))
                )
            },
        ),
    ];
    for (edges, expected) in cases {
        doc.feature_mut(c).expect("feature").kind = chamfer(BodyRef::first(b), edges, "d");
        let model = doc.regenerate();
        assert!(expected(failure(&model, c)), "{:?}", failure(&model, c));
        // Failure-atomic: the target survives as the final body.
        assert_eq!(model.final_bodies(), [BodyRef::first(b)]);
        assert_volume(&model, BodyRef::first(b), 0.04 * 0.03 * 0.02);
    }

    // A slot cut across the top splits it in two: both pieces meet -y.
    let slot = doc.add_feature(
        "slot",
        FeatureKind::Extrude {
            placement: Placement::world().with_offset(e3("0", "0", "0.01")),
            profile: rect("-0.005", "-0.02", "0.005", "0.02"),
            distance: e("-0.004"),
            mode: CombineMode::Cut(BodyRef::first(b)),
            options: Box::default(),
        },
    );
    doc.remove_feature(c).expect("remove");
    let any = EdgeRef::between(f(PosZ), f(NegY));
    let c = doc.add_feature("c", chamfer(BodyRef::first(slot), vec![any], "d"));
    let model = doc.regenerate();
    assert!(matches!(
        failure(&model, c),
        FeatureFailure::EdgeUnresolved { error, .. }
            if matches!(**error, EdgeRefError::Ambiguous { count: 2, .. })
    ));
    // `nth` picks one (geometric order: the -x piece first): a chamfer of
    // length (0.04 - 0.01) / 2 along x.
    let picked = EdgeRef::nth(f(PosZ), f(NegY), 0);
    doc.feature_mut(c).expect("feature").kind = chamfer(BodyRef::first(slot), vec![picked], "d");
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    let slotted = 0.04 * 0.03 * 0.02 - 0.01 * 0.03 * 0.004;
    assert_volume(
        &model,
        BodyRef::first(c),
        slotted - 0.015 * 0.002 * 0.002 / 2.0,
    );
    // Both edges between the same two names: each blend face goes to the
    // reference whose edge is nearest (`nth` 1 is the +x piece).
    doc.feature_mut(c).expect("feature").kind = chamfer(
        BodyRef::first(slot),
        vec![
            EdgeRef::nth(f(PosZ), f(NegY), 1),
            EdgeRef::nth(f(PosZ), f(NegY), 0),
        ],
        "d",
    );
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    assert_volume(
        &model,
        BodyRef::first(c),
        slotted - 2.0 * 0.015 * 0.002 * 0.002 / 2.0,
    );
    super::blends::all_named(&model, BodyRef::first(c));
    let part = model.session().part(model.part_id()).expect("part");
    for (i, sign) in [(0, 1.0), (1, -1.0)] {
        let face = model
            .resolve_face(BodyRef::first(c), &FaceName::new(c, FaceRole::Blend(i)))
            .expect("blend face");
        let p = crate::geom::face_point(&part, &face).expect("point");
        assert!(p.x * sign > 0.005, "blend {i} at {p:?}");
    }
}

/// Edges outside the blend's domain, by the facade's fault: a straight
/// edge between a plane and a tangent cylinder (Smooth), an ellipse rim
/// (Carrier); a convex rim fillet whose torus would reach the axis
/// (ToolRejected, at `r >= R / 2`; the same rim passes at `R / 5`). Inside
/// the domain, and held to closed forms: a rim against a sphere, and an
/// edge ending on a hole wall.
#[test]
fn edges_outside_the_domain_are_refused_by_fault() {
    use BlockSide::{PosX, PosZ};
    // Stadium slot plate: line side meets arc side tangentially.
    let mut doc = Document::new();
    let mut s = Sketcher::new(&doc);
    let slot = s.slot("0", "0", "0.03", "0.01");
    let sketch = doc.add_feature(
        "sketch",
        FeatureKind::Sketch(Box::new(s.finish(Placement::world()))),
    );
    let plate = doc.add_feature(
        "stadium",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: Profile::Sketch(SketchProfile {
                sketch,
                selection: ProfileSelection::All,
            }),
            distance: e("0.01"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    let side = |source| FaceName::new(plate, FaceRole::SketchSide(source));
    let tangent = doc.add_feature(
        "tangent edge",
        chamfer(
            BodyRef::first(plate),
            vec![EdgeRef::between(
                side(ksketch::ProfileSource::Line(slot.lines[0])),
                side(ksketch::ProfileSource::Arc(slot.arcs[0])),
            )],
            "0.001",
        ),
    );
    let model = doc.regenerate();
    assert_eq!(
        refused(&model, tangent),
        (
            BlendReason::EdgeOutsideDomain(BlendEdgeFault::Smooth),
            Some(0)
        )
    );

    // A tilted cylinder cut through a block leaves ellipse rims.
    let mut doc = Document::new();
    let b = block(&mut doc, ["0.04", "0.04", "0.02"]);
    let tool = doc.add_feature(
        "tilted",
        FeatureKind::Cylinder {
            placement: Placement::on(PlacementBase::Explicit {
                origin: e3("0", "0", "-0.03"),
                normal: e3("0.3", "0", "1"),
                x_dir: e3("1", "0", "-0.3"),
            }),
            radius: e("0.005"),
            height: e("0.06"),
        },
    );
    let cut = doc.add_feature(
        "cut",
        FeatureKind::Boolean {
            op: BooleanOp::Subtract,
            target: BodyRef::first(b),
            tool: BodyRef::first(tool),
        },
    );
    let ellipse = doc.add_feature(
        "ellipse",
        chamfer(
            BodyRef::first(cut),
            vec![EdgeRef::between(
                block_face(b, PosZ),
                FaceName::new(tool, FaceRole::CylinderSide),
            )],
            "0.001",
        ),
    );
    // A sphere boss: its rim on the block top has a spherical neighbour.
    let ball = doc.add_feature(
        "ball",
        FeatureKind::Sphere {
            placement: Placement::world().with_offset(e3("0.012", "0.012", "0.01")),
            radius: e("0.004"),
        },
    );
    doc.feature_mut(ellipse).expect("feature").suppressed = true;
    let boss = doc.add_feature(
        "boss",
        FeatureKind::Boolean {
            op: BooleanOp::Unite,
            target: BodyRef::first(ellipse),
            tool: BodyRef::first(ball),
        },
    );
    let sphere_rim = doc.add_feature(
        "sphere rim",
        fillet(
            BodyRef::first(boss),
            vec![EdgeRef::between(
                block_face(b, PosZ),
                FaceName::new(ball, FaceRole::SphereFace),
            )],
            "0.001",
        ),
    );
    // The fillet builds. Between the top plane, the ball (radius `R`) and
    // the tube (radius `q`, spine radius `a`, `a^2 = (R + q)^2 - q^2`) it
    // adds, from the contact circle at radius `a R / (R + q)` out to `a`,
    // `2 pi int x (q - sqrt(q^2 - (x - a)^2) - sqrt(R^2 - x^2)) dx`.
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    let (big, q) = (0.004_f64, 0.001_f64);
    let reach = big + q;
    let a = (reach * reach - q * q).sqrt();
    let (contact, u, w) = (a * big / reach, -a * q / reach, q * q / reach);
    let under_tube =
        (w * w * w - q * q * q) / 3.0 - a * (0.5 * u * w - 0.5 * q * q * kcore::math::atan2(a, q));
    let under_ball = (big * big - contact * contact).powi(3).sqrt() / 3.0;
    let added = 2.0 * PI * (0.5 * q * (a * a - contact * contact) - under_tube - under_ball);
    // Block, less the tilted bore (section `pi r^2 / cos` over the height),
    // plus the upper half of the ball, plus the fillet.
    let bore = PI * 0.005 * 0.005 * 0.02 * 1.09_f64.sqrt();
    let dome = 2.0 / 3.0 * PI * big * big * big;
    assert_volume(
        &model,
        BodyRef::first(sphere_rim),
        0.04 * 0.04 * 0.02 - bore + dome + added,
    );
    doc.feature_mut(ellipse).expect("feature").suppressed = false;
    let model = doc.regenerate();
    assert_eq!(
        refused(&model, ellipse),
        (
            BlendReason::EdgeOutsideDomain(BlendEdgeFault::Carrier),
            Some(0)
        )
    );
    // Downstream of the failed chamfer: skipped.
    assert_eq!(
        model.status(boss),
        Some(&FeatureStatus::Skipped { input: ellipse })
    );

    // A block edge ending on a hole drilled through its corner.
    let mut doc = Document::new();
    let b = block(&mut doc, ["0.04", "0.03", "0.02"]);
    let corner = doc.add_feature(
        "corner hole",
        FeatureKind::Hole {
            target: BodyRef::first(b),
            placement: Placement::world().with_offset(e3("0", "0", "0.01")),
            position: [e("0.02"), e("0.015")],
            diameter: e("0.008"),
            depth: HoleDepth::ThroughAll,
        },
    );
    let end = doc.add_feature(
        "end",
        chamfer(
            BodyRef::first(corner),
            vec![EdgeRef::between(block_face(b, PosX), block_face(b, PosZ))],
            "0.002",
        ),
    );
    // The chamfer builds and stops at the hole wall: a strip at depth `d`
    // behind the side face runs `0.03 - sqrt(r^2 - d^2)` along the edge.
    // With `c = r / 2` the lost length integrates to
    // `c (c sqrt(r^2 - c^2) / 2 + r^2 pi / 12) - (r^3 - (r^2 - c^2)^(3/2)) / 3`.
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    let (r, c) = (0.004_f64, 0.002_f64);
    let rest = (r * r - c * c).sqrt();
    let lost = c * (0.5 * c * rest + r * r * PI / 12.0) - (r * r * r - rest * rest * rest) / 3.0;
    let quarter_bore = PI * r * r * 0.02 / 4.0;
    assert_volume(
        &model,
        BodyRef::first(end),
        0.04 * 0.03 * 0.02 - quarter_bore - (0.03 * c * c / 2.0 - lost),
    );

    // Convex cylinder rim: fillet passes at r = R / 5 (Pappus at
    // rho = R - offset) and is ToolRejected from r = R / 2.
    let mut doc = Document::new();
    params(&mut doc, &[("R", 0.01), ("H", 0.05), ("r", 0.002)]);
    let cylinder = doc.add_feature(
        "cylinder",
        FeatureKind::Cylinder {
            placement: Placement::world(),
            radius: e("R"),
            height: e("H"),
        },
    );
    let rim = doc.add_feature(
        "rim",
        fillet(
            BodyRef::first(cylinder),
            vec![EdgeRef::between(
                FaceName::new(cylinder, FaceRole::CylinderSide),
                FaceName::new(cylinder, FaceRole::CapEnd),
            )],
            "r",
        ),
    );
    for (r, ok) in [(0.002, true), (0.001, true), (0.005, false), (0.011, false)] {
        params(&mut doc, &[("r", r)]);
        let model = doc.regenerate();
        if ok {
            assert!(model.is_clean(), "{:?}", model.records());
            let expected =
                PI * 0.01 * 0.01 * 0.05 - 2.0 * PI * (0.01 - fillet_offset(r)) * fillet_area(r);
            assert_volume(&model, BodyRef::first(rim), expected);
        } else {
            assert_eq!(refused(&model, rim), (BlendReason::ToolRejected, Some(0)));
        }
    }
}

/// A blend that grows past its neighbouring face is refused as
/// Interference; its dependents are skipped and an independent body is
/// intact. An edge reference to a pattern instance stops resolving when
/// the pattern count drops.
#[test]
fn growing_blends_and_vanishing_edges_isolate_their_dependents() {
    use BlockSide::{PosX, PosZ};
    let mut doc = Document::new();
    params(&mut doc, &[("d", 0.004)]);
    let b = block(&mut doc, ["0.04", "0.03", "0.02"]);
    let c = doc.add_feature(
        "chamfer",
        chamfer(
            BodyRef::first(b),
            vec![EdgeRef::between(block_face(b, PosX), block_face(b, PosZ))],
            "d",
        ),
    );
    let drill = hole(&mut doc, BodyRef::first(c), "0.006");
    let other = doc.add_feature(
        "other",
        FeatureKind::Block {
            placement: Placement::world().with_offset(e3("1", "0", "0")),
            size: e3("0.01", "0.01", "0.01"),
        },
    );
    let section = |d: f64| 0.04 * 0.03 * 0.02 - 0.03 * d * d / 2.0 - PI * 0.003 * 0.003 * 0.02;
    for (d, ok) in [(0.004, true), (0.016, true), (0.021, false), (0.05, false)] {
        params(&mut doc, &[("d", d)]);
        let model = doc.regenerate();
        assert_volume(&model, BodyRef::first(other), 1e-6);
        if ok {
            assert!(model.is_clean(), "{:?}", model.records());
            assert_volume(&model, BodyRef::first(drill), section(d));
        } else {
            assert_eq!(refused(&model, c), (BlendReason::Interference, Some(0)));
            assert_eq!(
                model.status(drill),
                Some(&FeatureStatus::Skipped { input: c })
            );
            assert_eq!(
                model.final_bodies(),
                [BodyRef::first(b), BodyRef::first(other)]
            );
        }
    }

    // The third pattern instance's rim; then the pattern shrinks to two.
    let (mut doc, ids) = drilled_plate();
    let top = FaceName::new(ids.plate, FaceRole::CapEnd);
    let wall = FaceName {
        feature: ids.row,
        instance: 2,
        role: FaceRole::CylinderSide,
        path: Vec::new(),
    };
    let rim = doc.add_feature(
        "rim",
        chamfer(
            BodyRef::first(ids.big),
            vec![EdgeRef::between(top.clone(), wall.clone())],
            "1 mm",
        ),
    );
    let after = hole(&mut doc, BodyRef::first(rim), "2 mm");
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    doc.set_parameter("n", "2").expect("parameter");
    let model = doc.regenerate();
    assert!(matches!(
        failure(&model, rim),
        FeatureFailure::EdgeUnresolved { index: 0, error, .. }
            if **error == EdgeRefError::NoSuchFace(wall.clone())
    ));
    assert_eq!(
        model.status(after),
        Some(&FeatureStatus::Skipped { input: rim })
    );
    assert_eq!(model.status(ids.big), Some(&FeatureStatus::Ok));
    assert_volume(
        &model,
        BodyRef::first(ids.big),
        super::plate_volume(0.12, 0.06, 0.008, 2.0, 0.01, 0.016),
    );
}

/// Facade refusal classes the feature does not reach through valid
/// documents (its own checks come first, or the engine has not produced
/// them) map to their reasons all the same.
#[test]
fn every_facade_refusal_class_maps_to_a_reason() {
    let mut doc = Document::new();
    let b = block(&mut doc, ["1", "1", "1"]);
    let model = doc.regenerate();
    let (edge, _) = model
        .edge_names(BodyRef::first(b))
        .expect("edges")
        .into_iter()
        .next()
        .expect("an edge");
    let cases = [
        (BlendRefusal::InvalidSize, BlendReason::InvalidSize, false),
        (
            BlendRefusal::BodyOutsideDomain,
            BlendReason::BodyOutsideDomain,
            false,
        ),
        (
            BlendRefusal::EdgeNotOnBody { edge: edge.clone() },
            BlendReason::EdgeNotOnBody,
            true,
        ),
        (
            BlendRefusal::EdgeOutsideDomain {
                edge: edge.clone(),
                fault: BlendEdgeFault::Smooth,
            },
            BlendReason::EdgeOutsideDomain(BlendEdgeFault::Smooth),
            true,
        ),
        (
            BlendRefusal::EdgeOutsideDomain {
                edge: edge.clone(),
                fault: BlendEdgeFault::Sharp,
            },
            BlendReason::EdgeOutsideDomain(BlendEdgeFault::Sharp),
            true,
        ),
        (
            BlendRefusal::EngineRefused {
                edge: edge.clone(),
                reason: GeneralBooleanRefusal::EngineInconsistency,
            },
            BlendReason::EngineRefused(GeneralBooleanReason::EngineInconsistency),
            true,
        ),
        (
            BlendRefusal::LoweringRejected,
            BlendReason::LoweringRejected,
            false,
        ),
        (
            BlendRefusal::CandidateTopologyInvalid { fault_count: 3 },
            BlendReason::CandidateTopologyInvalid { fault_count: 3 },
            false,
        ),
        (
            BlendRefusal::FullValidationRejected {
                reports: Vec::new(),
            },
            BlendReason::FullValidationRejected,
            false,
        ),
    ];
    for (refusal, reason, names_edge) in cases {
        let (got, named, _) = BlendReason::of(&refusal);
        assert_eq!(got, reason);
        assert_eq!(named == Some(&edge), names_edge);
        assert_eq!(named.is_some(), names_edge);
    }
}

/// Fillets on two edges meeting at a block corner (the third edge sharp)
/// mitre where their cylinders cross along a quarter ellipse:
/// `L W H - (L + W)(1 - pi/4) r^2 + (5/3 - pi/2) r^3` (the corner cube
/// both tools remove, `integral (r - sqrt(r^2 - w^2))^2 dw`).
#[test]
fn fillets_that_meet_at_a_vertex_mitre() {
    use BlockSide::{PosX, PosY, PosZ};
    for (l, w, h, r) in [
        (0.04, 0.03, 0.02, 0.003),
        (0.05, 0.05, 0.01, 0.002),
        (0.03, 0.02, 0.03, 0.005),
    ] {
        let mut doc = Document::new();
        params(&mut doc, &[("L", l), ("W", w), ("H", h), ("r", r)]);
        let b = block(&mut doc, ["L", "W", "H"]);
        let f = |side| block_face(b, side);
        let meet = doc.add_feature(
            "fillets meeting",
            fillet(
                BodyRef::first(b),
                vec![
                    EdgeRef::between(f(PosX), f(PosZ)),
                    EdgeRef::between(f(PosY), f(PosZ)),
                ],
                "r",
            ),
        );
        let mitre = l * w * h - (l + w) * fillet_area(r) + (5.0 / 3.0 - PI / 2.0) * r * r * r;
        builds(&doc, meet, mitre);
        // Chamfers on the same pair mitre too.
        doc.feature_mut(meet).expect("feature").kind = chamfer(
            BodyRef::first(b),
            vec![
                EdgeRef::between(f(PosX), f(PosZ)),
                EdgeRef::between(f(PosY), f(PosZ)),
            ],
            "r",
        );
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        // Overlap of the two prisms in the corner: a pyramid r^3 / 3.
        assert_volume(
            &model,
            BodyRef::first(meet),
            l * w * h - (l + w) * r * r / 2.0 + r * r * r / 3.0,
        );
    }
}

/// The top loop of a rounded plate (four straight edges and four arcs,
/// smoothly joined), filleted or chamfered. With plate `L x W x T`, corner
/// radius `r`, blend size `s`: `(L W - (4 - pi) r^2) T - A(s) (2 (L - 2r) +
/// 2 (W - 2r)) - 2 pi (r - c(s)) A(s)`, with section area `A` and
/// centroid offset `c`: fillet `(1 - pi/4) s^2` and
/// `s (10 - 3 pi) / (12 - 3 pi)`; chamfer `s^2 / 2` and `s / 3`. In
/// the last set the tangent circles of two corner tools' tori cross.
#[test]
fn smooth_edge_chains_are_blended() {
    for (l, w, t, r, s) in [
        (0.06, 0.04, 0.01, 0.008, 0.002),
        (0.05, 0.05, 0.008, 0.006, 0.0025),
        (0.08, 0.03, 0.012, 0.010, 0.004),
    ] {
        let mut doc = Document::new();
        params(
            &mut doc,
            &[("L", l), ("W", w), ("T", t), ("r", r), ("s", s)],
        );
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
        let side = |i| FaceName::new(plate, FaceRole::Side(i));
        let round = doc.add_feature(
            "round",
            fillet(
                BodyRef::first(plate),
                (0..4)
                    .map(|i| EdgeRef::between(side(i), side((i + 1) % 4)))
                    .collect(),
                "r",
            ),
        );
        let top = FaceName::new(plate, FaceRole::CapEnd);
        let mut chain: Vec<EdgeRef> = (0..4)
            .map(|i| EdgeRef::between(top.clone(), side(i)))
            .collect();
        chain.extend(
            (0..4).map(|i| EdgeRef::between(top.clone(), FaceName::new(round, FaceRole::Blend(i)))),
        );
        let rounded = (l * w - 4.0 * fillet_area(r)) * t;
        let straight = 2.0 * (l - 2.0 * r) + 2.0 * (w - 2.0 * r);
        let loop_fillet =
            doc.add_feature("loop", fillet(BodyRef::first(round), chain.clone(), "s"));
        let filleted = rounded
            - fillet_area(s) * straight
            - 2.0 * PI * (r - fillet_offset(s)) * fillet_area(s);
        builds(&doc, loop_fillet, filleted);
        doc.feature_mut(loop_fillet).expect("feature").kind =
            chamfer(BodyRef::first(round), chain, "s");
        let triangle = s * s / 2.0;
        let chamfered = rounded - triangle * straight - 2.0 * PI * (r - s / 3.0) * triangle;
        builds(&doc, loop_fillet, chamfered);
    }
}

/// A half cylinder (a rectangle revolved through 180 degrees): its top
/// arc ends on the planes through the axis. Pappus through half a turn:
/// the chamfer's triangle at `rho = R - d/3`, the fillet
/// `pi R^2 H / 2 - pi (R - c(r)) (1 - pi/4) r^2`.
#[test]
fn an_arc_ending_on_the_axis_plane_is_chamfered_and_filleted() {
    for (radius, height, size) in [
        (0.01, 0.03, 0.002),
        (0.015, 0.02, 0.004),
        (0.008, 0.04, 0.001),
    ] {
        let mut doc = Document::new();
        params(&mut doc, &[("R", radius), ("H", height), ("s", size)]);
        let half = doc.add_feature(
            "half",
            FeatureKind::Revolve {
                placement: xz(),
                profile: poly(&[("0", "0"), ("R", "0"), ("R", "H"), ("0", "H")]),
                axis: RevolveAxis::Points([[e("0"), e("0")], [e("0"), e("1")]]),
                extent: RevolveExtent::Angle(e("180 deg")),
                mode: CombineMode::NewBody,
            },
        );
        let side = |i| FaceName::new(half, FaceRole::Side(i));
        let arc = vec![EdgeRef::between(side(1), side(2))];
        let blend = doc.add_feature("arc", chamfer(BodyRef::first(half), arc.clone(), "s"));
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        let base = PI * radius * radius * height / 2.0;
        assert_volume(
            &model,
            BodyRef::first(blend),
            base - PI * (radius - size / 3.0) * size * size / 2.0,
        );
        super::blends::all_named(&model, BodyRef::first(blend));
        doc.feature_mut(blend).expect("feature").kind = fillet(BodyRef::first(half), arc, "s");
        let filleted = base - PI * (radius - fillet_offset(size)) * fillet_area(size);
        builds(&doc, blend, filleted);
    }
}

/// On a plate `0.04 x 0.04 x 0.01` with a hole of radius 4 mm whose two
/// rims are chamfered 1 mm, the two chamfers lie on the two nappes of one
/// double cone (their apexes meet at mid height). Chamfering the top
/// 135-degree rim (between the cone and the top face) again removes a
/// triangle of legs `e` at 135 degrees, area `e^2 sin(135) / 2`, centroid
/// at `rho = R + d + e (1 - cos 45) / 3`.
#[test]
fn a_second_chamfer_on_a_chamfered_rim() {
    let (radius, d) = (0.004, 0.001);
    for e2 in [d / 4.0, d / 10.0, d / 2.0] {
        let mut doc = Document::new();
        params(&mut doc, &[("e", e2)]);
        let plate = block(&mut doc, ["0.04", "0.04", "0.01"]);
        let drill = hole(&mut doc, BodyRef::first(plate), "0.008");
        let wall = FaceName::new(drill, FaceRole::CylinderSide);
        let rims = doc.add_feature(
            "rims",
            chamfer(
                BodyRef::first(drill),
                vec![
                    EdgeRef::between(wall.clone(), block_face(plate, BlockSide::PosZ)),
                    EdgeRef::between(wall.clone(), block_face(plate, BlockSide::NegZ)),
                ],
                "1 mm",
            ),
        );
        let again = doc.add_feature(
            "again",
            chamfer(
                BodyRef::first(rims),
                vec![EdgeRef::between(
                    FaceName::new(rims, FaceRole::Blend(0)),
                    block_face(plate, BlockSide::PosZ),
                )],
                "e",
            ),
        );
        let chamfered = 0.04 * 0.04 * 0.01
            - PI * radius * radius * 0.01
            - 2.0 * 2.0 * PI * (radius + d / 3.0) * d * d / 2.0;
        let twice =
            chamfered - 2.0 * PI * (radius + d + e2 * (1.0 - S45) / 3.0) * e2 * e2 * S45 / 2.0;
        builds(&doc, again, twice);
        // With the bottom rim left sharp, the same second chamfer builds.
        doc.feature_mut(rims).expect("feature").kind = chamfer(
            BodyRef::first(drill),
            vec![EdgeRef::between(
                wall.clone(),
                block_face(plate, BlockSide::PosZ),
            )],
            "1 mm",
        );
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        let one_rim = chamfered + 2.0 * PI * (radius + d / 3.0) * d * d / 2.0;
        let built =
            one_rim - 2.0 * PI * (radius + d + e2 * (1.0 - S45) / 3.0) * e2 * e2 * S45 / 2.0;
        assert_volume(&model, BodyRef::first(again), built);
    }
}
