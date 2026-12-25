//! Mirror, uniform scale, and whole-body patterns against closed forms,
//! with the names of images, copies, and faces merged across a plane.

use kernel::{PatternFault, Point3};

use super::blends::{all_named, chamfer, params};
use super::{assert_round_trip, assert_volume, e, e3, poly, rect, tilted};
use crate::failure::TransformReason;
use crate::naming::NameStep;
use crate::{
    BodyRef, CombineMode, Document, EdgeRef, FaceName, FaceRef, FaceRole, FeatureFailure,
    FeatureId, FeatureKind, FeatureStatus, HoleDepth, InputError, MirrorMode, PatternLayout,
    PieceNames, Placement, PlacementBase, RegenResult,
};

const PI: f64 = core::f64::consts::PI;

fn clean(doc: &Document) -> RegenResult {
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    model
}

fn on(body: FeatureId, face: FaceName) -> Placement {
    Placement::on(PlacementBase::OnFace(FaceRef {
        body: BodyRef::first(body),
        face,
    }))
}

/// Plate `[0, L] x [0, W] x [0, T]` with a through hole of radius `r` at
/// `(a, b)`, in `placement`. Sides 0..3 are `y = 0`, `x = L`, `y = W`,
/// `x = 0`.
fn drilled(doc: &mut Document, placement: Placement) -> (FeatureId, FeatureId) {
    let plate = doc.add_feature(
        "plate",
        FeatureKind::Extrude {
            placement: placement.clone(),
            profile: rect("0", "0", "L", "W"),
            distance: e("T"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    let mut top = placement;
    top.offset = e3("0", "0", "T");
    // The rotation acts about local z after the offset, so (a, b) are the
    // plate's own coordinates.
    let hole = doc.add_feature(
        "hole",
        FeatureKind::Hole {
            target: BodyRef::first(plate),
            placement: top,
            position: [e("a"), e("b")],
            diameter: e("2 * r"),
            depth: HoleDepth::ThroughAll,
        },
    );
    (plate, hole)
}

fn plate_params(doc: &mut Document, [l, w, t, a, b, r]: [f64; 6]) -> f64 {
    params(
        doc,
        &[("L", l), ("W", w), ("T", t), ("a", a), ("b", b), ("r", r)],
    );
    (l * w - PI * r * r) * t
}

const PLATES: [[f64; 6]; 3] = [
    [4.0, 3.0, 0.5, 1.5, 1.0, 0.5],
    [2.0, 5.0, 1.0, 1.25, 4.0, 0.25],
    [0.12, 0.08, 0.01, 0.05, 0.03, 0.01],
];

/// Mirror in the plate's own `x = 0` face and unite: two plates back to
/// back, `V = 2 (LW - pi r^2) T`. The four faces perpendicular to the
/// mirror plane merge with their images and keep the plate's names, the
/// mirror face vanishes, and the other images carry the mirror step. An
/// edge of an image face still chamfers: `d^2 W / 2` less.
#[test]
fn mirror_across_a_face_and_unite_names_merged_faces() {
    for placement in [Placement::world(), tilted()] {
        let mut doc = Document::new();
        plate_params(&mut doc, PLATES[0]);
        params(&mut doc, &[("d", 0.1)]);
        let (plate, hole) = drilled(&mut doc, placement);
        let side = |i| FaceName::new(plate, FaceRole::Side(i));
        let bore = FaceName::new(hole, FaceRole::CylinderSide);
        let both = doc.add_feature(
            "both",
            FeatureKind::Mirror {
                target: BodyRef::first(hole),
                plane: on(hole, side(3)),
                mode: MirrorMode::Unite,
            },
        );
        let image = |name: &FaceName| name.with_step(NameStep::Mirror(both));
        let cap = FaceName::new(plate, FaceRole::CapEnd);
        let cut = doc.add_feature(
            "chamfer",
            chamfer(
                BodyRef::first(both),
                vec![EdgeRef::between(image(&side(1)), cap.clone())],
                "d",
            ),
        );
        assert_round_trip(&doc);
        for set in PLATES {
            let half = plate_params(&mut doc, set);
            let [_, w, t, ..] = set;
            let d = t / 8.0;
            params(&mut doc, &[("d", d)]);
            doc.set_suppressed(cut, true).expect("suppress");
            let model = clean(&doc);
            assert_volume(&model, BodyRef::first(both), 2.0 * half);
            assert_eq!(model.final_bodies(), [BodyRef::first(cut)]);
            let mut expected = vec![
                FaceName::new(plate, FaceRole::CapStart),
                cap.clone(),
                side(0),
                side(1),
                side(2),
                bore.clone(),
                image(&side(1)),
                image(&bore),
            ];
            expected.sort();
            assert_eq!(all_named(&model, BodyRef::first(both)), expected);
            doc.set_suppressed(cut, false).expect("unsuppress");
            let model = clean(&doc);
            assert_volume(&model, BodyRef::first(cut), 2.0 * half - d * d * w / 2.0);
            // Suppressed, the mirror passes the plate through; the edge
            // named by an image face then has nothing to resolve to.
            doc.set_suppressed(both, true).expect("suppress");
            let model = doc.regenerate();
            assert_volume(&model, BodyRef::first(both), half);
            assert!(matches!(
                model.status(cut),
                Some(FeatureStatus::Failed(FeatureFailure::EdgeUnresolved { .. }))
            ));
            doc.set_suppressed(both, false).expect("unsuppress");
        }
    }
}

/// `Image` replaces the target and keeps names; `Copy` keeps the target
/// and marks every image face. The centroid of the plate less its hole is
/// `((L^2 W / 2 - a A) / (L W - A), ..)` with `A = pi r^2`; the mirror in
/// `x = at` sends `x` to `2 at - x`.
#[test]
fn image_and_copy_modes() {
    let mut doc = Document::new();
    plate_params(&mut doc, PLATES[0]);
    params(&mut doc, &[("at", 7.0)]);
    let (_, hole) = drilled(&mut doc, Placement::world());
    let plane = Placement::on(PlacementBase::WorldYZ).with_offset(e3("0", "0", "at"));
    let mirror = |mode| FeatureKind::Mirror {
        target: BodyRef::first(hole),
        plane: plane.clone(),
        mode,
    };
    let copy = doc.add_feature("copy", mirror(MirrorMode::Copy));
    let image = doc.add_feature("image", mirror(MirrorMode::Image));
    assert_round_trip(&doc);
    for (set, m) in PLATES.into_iter().zip([7.0, -1.0, 0.05]) {
        let v = plate_params(&mut doc, set);
        params(&mut doc, &[("at", m)]);
        let [l, w, t, a, b, r] = set;
        let hole_area = PI * r * r;
        let area = l * w - hole_area;
        let x = (l * l * w / 2.0 - a * hole_area) / area;
        let y = (l * w * w / 2.0 - b * hole_area) / area;
        let expected = Point3::new(2.0 * m - x, y, t / 2.0);
        doc.set_suppressed(image, true).expect("suppress");
        let model = clean(&doc);
        // Suppressing `Image` passes the plate through; the copy stays.
        let source = all_named(&model, BodyRef::first(image));
        let copied = all_named(&model, BodyRef::first(copy));
        let marked: Vec<FaceName> = source
            .iter()
            .map(|name| name.with_step(NameStep::Mirror(copy)))
            .collect();
        assert_eq!(copied, marked);
        doc.set_suppressed(image, false).expect("unsuppress");
        let model = clean(&doc);
        assert_eq!(
            model.final_bodies(),
            [BodyRef::first(copy), BodyRef::first(image)]
        );
        assert_eq!(all_named(&model, BodyRef::first(image)), source);
        for body in [copy, image] {
            assert_volume(&model, BodyRef::first(body), v);
            let measured = model.measure(BodyRef::first(body)).expect("measure");
            let c = measured.centroid.expect("centroid");
            assert!((c - expected).norm() < 1e-12 * l.max(m.abs()).max(w) * 10.0);
        }
    }
    // A suppressed copy has no output of its own.
    doc.set_suppressed(copy, true).expect("suppress");
    let model = clean(&doc);
    assert_eq!(model.final_bodies(), [BodyRef::first(image)]);
}

/// Scale by `k` about `c`: `V k^3`, area `k^2`, names kept.
#[test]
fn scale_keeps_names() {
    for placement in [Placement::world(), tilted()] {
        let mut doc = Document::new();
        plate_params(&mut doc, PLATES[0]);
        params(&mut doc, &[("k", 2.0)]);
        let (_, hole) = drilled(&mut doc, placement);
        let scaled = doc.add_feature(
            "scale",
            FeatureKind::Scale {
                target: BodyRef::first(hole),
                center: e3("1", "-2", "0.5"),
                factor: e("k"),
            },
        );
        assert_round_trip(&doc);
        for (set, k) in PLATES.into_iter().zip([2.0, 0.3, 25.4]) {
            let v = plate_params(&mut doc, set);
            params(&mut doc, &[("k", k)]);
            doc.set_suppressed(scaled, true).expect("suppress");
            let model = clean(&doc);
            let body = BodyRef::first(scaled);
            let before = model.measure(body).expect("measure");
            let names = all_named(&model, body);
            doc.set_suppressed(scaled, false).expect("unsuppress");
            let model = clean(&doc);
            let after = model.measure(body).expect("measure");
            assert_volume(&model, body, v * k * k * k);
            let area = before.surface_area * k * k;
            assert!((after.surface_area - area).abs() < 1e-10 * area);
            assert_eq!(all_named(&model, body), names);
            let c = Point3::new(1.0, -2.0, 0.5);
            let moved = c + (before.centroid.expect("centroid") - c) * k;
            let error = (after.centroid.expect("centroid") - moved).norm();
            assert!(error < 1e-11 * k.max(1.0) * 10.0, "{error}");
        }
        params(&mut doc, &[("k", 0.0)]);
        assert!(matches!(
            doc.regenerate().status(scaled),
            Some(FeatureStatus::Failed(FeatureFailure::InvalidInput(
                InputError::NonPositive { .. }
            )))
        ));
    }
}

/// Whole-body patterns. Linear with pitch `L`: `n` plates end to end,
/// `n (LW - pi r^2) T`; the long faces merge and keep the plate's names.
/// Without uniting the copies are `n - 1` separate outputs.
#[test]
fn linear_body_pattern_united_and_separate() {
    let mut doc = Document::new();
    plate_params(&mut doc, PLATES[0]);
    params(&mut doc, &[("n", 3.0)]);
    let (plate, hole) = drilled(&mut doc, Placement::world());
    let pattern = |unite| FeatureKind::BodyPattern {
        target: BodyRef::first(hole),
        layout: PatternLayout::Linear {
            direction: e3("1", "0", "0"),
            spacing: e("L"),
            count: e("n"),
        },
        unite,
    };
    let loose = doc.add_feature("loose", pattern(false));
    let row = doc.add_feature("row", pattern(true));
    assert_round_trip(&doc);
    let bore = FaceName::new(hole, FaceRole::CylinderSide);
    let instance = |feature, name: &FaceName, instance| {
        name.with_step(NameStep::Instance { feature, instance })
    };
    for (set, n) in PLATES.into_iter().zip([3_u32, 2, 9]) {
        let v = plate_params(&mut doc, set);
        params(&mut doc, &[("n", f64::from(n))]);
        let model = clean(&doc);
        assert_volume(&model, BodyRef::first(row), f64::from(n) * v);
        let side = |i| FaceName::new(plate, FaceRole::Side(i));
        let mut expected = vec![
            FaceName::new(plate, FaceRole::CapStart),
            FaceName::new(plate, FaceRole::CapEnd),
            side(0),
            side(2),
            side(3),
            instance(row, &side(1), n - 1),
            bore.clone(),
        ];
        expected.extend((1..n).map(|k| instance(row, &bore, k)));
        expected.sort();
        assert_eq!(all_named(&model, BodyRef::first(row)), expected);
        let copies: Vec<BodyRef> = (0..n - 1)
            .map(|output| BodyRef {
                feature: loose,
                output,
            })
            .collect();
        for (k, copy) in (1..n).zip(&copies) {
            assert_volume(&model, *copy, v);
            let names = all_named(&model, *copy);
            assert!(names.contains(&instance(loose, &bore, k)));
        }
        let mut finals = copies;
        finals.push(BodyRef::first(row));
        assert_eq!(model.final_bodies(), finals);
    }
    // One instance is the body itself.
    params(&mut doc, &[("n", 1.0)]);
    let model = clean(&doc);
    assert_eq!(model.final_bodies(), [BodyRef::first(row)]);
    // A zero pitch is the facade's refusal.
    params(&mut doc, &[("n", 2.0)]);
    let Some(feature) = doc.feature_mut(row) else {
        panic!("row");
    };
    if let FeatureKind::BodyPattern {
        layout: PatternLayout::Linear { spacing, .. },
        ..
    } = &mut feature.kind
    {
        *spacing = e("0");
    }
    let model = doc.regenerate();
    let Some(FeatureStatus::Failed(FeatureFailure::TransformRefused { reason, .. })) =
        model.status(row)
    else {
        panic!("expected a transform refusal: {:?}", model.status(row));
    };
    assert_eq!(
        *reason,
        TransformReason::InvalidPattern(PatternFault::ZeroStep)
    );
}

/// Four arms `[0, R] x [-w/2, w/2]` about the origin united into a plus:
/// two bars less the shared square, `(4 R w - w^2) T`, with 4 ends, 8
/// flanks and 2 caps.
#[test]
fn circular_body_pattern_unites_a_plus() {
    let mut doc = Document::new();
    params(&mut doc, &[("R", 3.0), ("w", 1.0), ("T", 0.5)]);
    let arm = doc.add_feature(
        "arm",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: poly(&[
                ("0", "-w / 2"),
                ("R", "-w / 2"),
                ("R", "w / 2"),
                ("0", "w / 2"),
            ]),
            distance: e("T"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    let plus = doc.add_feature(
        "plus",
        FeatureKind::BodyPattern {
            target: BodyRef::first(arm),
            layout: PatternLayout::Circular {
                axis_origin: e3("0", "0", "0"),
                axis_direction: e3("0", "0", "1"),
                angle_step: e("90 deg"),
                count: e("4"),
            },
            unite: true,
        },
    );
    assert_round_trip(&doc);
    let mut names = None;
    for (r, w, t) in [(3.0, 1.0, 0.5), (1.0, 0.75, 2.0), (0.05, 0.01, 0.004)] {
        params(&mut doc, &[("R", r), ("w", w), ("T", t)]);
        let model = clean(&doc);
        assert_volume(&model, BodyRef::first(plus), (4.0 * r * w - w * w) * t);
        let found = all_named(&model, BodyRef::first(plus));
        assert_eq!(found.len(), 14);
        assert_eq!(names.get_or_insert_with(|| found.clone()), &found);
    }
}

/// Mirroring across a plane off the body and uniting leaves two bodies: the
/// target, whose names are the lesser, and then its image. By position the
/// image comes first, at negative `x`.
#[test]
fn disjoint_mirror_union_is_two_ordered_bodies() {
    let mut doc = Document::new();
    let v = plate_params(&mut doc, PLATES[0]);
    let (_, hole) = drilled(&mut doc, Placement::world());
    let pair = doc.add_feature(
        "pair",
        FeatureKind::Mirror {
            target: BodyRef::first(hole),
            plane: Placement::on(PlacementBase::WorldYZ).with_offset(e3("0", "0", "-1")),
            mode: MirrorMode::Unite,
        },
    );
    let bodies = [0, 1].map(|output| BodyRef {
        feature: pair,
        output,
    });
    for (rule, images) in [
        (PieceNames::BySource, [false, true]),
        (PieceNames::ByPosition, [true, false]),
    ] {
        doc.set_piece_names(rule);
        let model = clean(&doc);
        assert_eq!(model.final_bodies(), bodies);
        for (body, mirrored) in bodies.into_iter().zip(images) {
            assert_volume(&model, body, v);
            assert!(
                all_named(&model, body)
                    .iter()
                    .all(|name| name.path.contains(&NameStep::Mirror(pair)) == mirrored)
            );
        }
    }
}

/// The instance count is not bounded by one request's work budget:
/// `n = 20` separate copies of a unit block.
#[test]
fn many_separate_copies() {
    let mut doc = Document::new();
    let block = doc.add_feature(
        "block",
        FeatureKind::Block {
            placement: Placement::world(),
            size: e3("1", "1", "1"),
        },
    );
    doc.add_feature(
        "copies",
        FeatureKind::BodyPattern {
            target: BodyRef::first(block),
            layout: PatternLayout::Linear {
                direction: e3("0", "1", "0"),
                spacing: e("2"),
                count: e("20"),
            },
            unite: false,
        },
    );
    let model = clean(&doc);
    assert_eq!(model.final_bodies().len(), 20);
    let mut last = -1.0;
    for body in model.final_bodies() {
        assert_volume(&model, *body, 1.0);
        let y = model
            .measure(*body)
            .expect("measure")
            .centroid
            .expect("c")
            .y;
        assert!((y - last - if last < 0.0 { 1.0 } else { 2.0 }).abs() < 1e-12);
        last = y;
    }
}
