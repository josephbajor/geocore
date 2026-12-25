//! Chamfer and fillet features against closed forms: straight edges by
//! section area times length (chamfer `d^2 / 2` at a right angle, fillet
//! `(1 - pi/4) r^2`), rims by Pappus, mitred cube corners by
//! `s^3 - 6 s d^2 + 6 d^3`; names of trimmed and blend faces through
//! parameter sweeps and a text round trip.

use kernel::Vec3;

use super::sketcher::{Join, Sketcher};
use super::{assert_plane, assert_volume, drilled_plate, e, e3, plate_volume, poly, rect, xz};
use crate::geom::Support;
use crate::{
    BlockSide, BodyRef, CombineMode, Document, EdgeRef, FaceName, FaceRef, FaceRole, FeatureId,
    FeatureKind, HoleDepth, Placement, PlacementBase, Profile, ProfileSelection, RegenResult,
    RevolveAxis, RevolveExtent, SketchProfile, parse_document, write_document,
};

const PI: f64 = core::f64::consts::PI;

/// Fillet section area at a right-angle edge.
pub(super) fn fillet_area(r: f64) -> f64 {
    (1.0 - PI / 4.0) * r * r
}

/// Distance of the fillet section's centroid from either face, for a
/// right-angle edge: `r (10 - 3 pi) / (12 - 3 pi)`.
pub(super) fn fillet_offset(r: f64) -> f64 {
    r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI)
}

pub(super) fn params(doc: &mut Document, values: &[(&str, f64)]) {
    for (name, value) in values {
        let source = format!("{value}");
        if doc.set_parameter(name, &source).is_err() {
            doc.add_parameter(name, &source).expect("parameter");
        }
    }
}

pub(super) fn block_face(block: FeatureId, side: BlockSide) -> FaceName {
    FaceName::new(block, FaceRole::BlockFace(side))
}

pub(super) fn chamfer(target: BodyRef, edges: Vec<EdgeRef>, d: &str) -> FeatureKind {
    FeatureKind::Chamfer {
        target,
        edges,
        distance: e(d),
        shape: crate::ChamferShape::Equal,
    }
}

pub(super) fn fillet(target: BodyRef, edges: Vec<EdgeRef>, r: &str) -> FeatureKind {
    FeatureKind::Fillet {
        target,
        edges,
        radius: e(r),
    }
}

/// Volume of the model with the features in `later` suppressed (each
/// passes its target through), measured at the final body.
pub(super) fn assert_stage(doc: &mut Document, later: &[FeatureId], expected: f64) {
    for id in later {
        doc.set_suppressed(*id, true).expect("suppress");
    }
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    let [body] = model.final_bodies() else {
        panic!("one final body");
    };
    assert_volume(&model, *body, expected);
    for id in later {
        doc.set_suppressed(*id, false).expect("unsuppress");
    }
}

/// Every face of `body` is named, uniquely; returns the names.
pub(super) fn all_named(model: &RegenResult, body: BodyRef) -> Vec<FaceName> {
    let names = model.face_names(body).expect("names");
    assert_eq!(names.unnamed_count(), 0, "{names:?}");
    assert!(names.duplicated().is_empty(), "{:?}", names.duplicated());
    let mut out: Vec<FaceName> = names
        .entries()
        .iter()
        .filter_map(|(_, name)| name.clone())
        .collect();
    out.sort();
    out
}

fn blend_face(feature: FeatureId, i: u32) -> FaceName {
    FaceName::new(feature, FaceRole::Blend(i))
}

fn support_of(model: &RegenResult, body: BodyRef, name: &FaceName) -> Support {
    let face = model.resolve_face(body, name).expect("blend face resolves");
    super::support(model, &face)
}

/// A block `L x W x H` centred on the origin.
fn block_doc(l: f64, w: f64, h: f64) -> (Document, FeatureId) {
    let mut doc = Document::new();
    params(&mut doc, &[("L", l), ("W", w), ("H", h)]);
    let block = doc.add_feature(
        "block",
        FeatureKind::Block {
            placement: Placement::world(),
            size: e3("L", "W", "H"),
        },
    );
    (doc, block)
}

/// The twelve edges of a block, by their face pairs.
fn twelve(block: FeatureId) -> Vec<EdgeRef> {
    use BlockSide::{NegX, NegY, NegZ, PosX, PosY, PosZ};
    let f = |side| block_face(block, side);
    let mut out = Vec::new();
    for (a, b) in [(NegX, PosX), (NegY, PosY), (NegZ, PosZ)] {
        for (c, d) in [(NegX, PosX), (NegY, PosY), (NegZ, PosZ)] {
            if a == c {
                continue;
            }
            for p in [a, b] {
                for q in [c, d] {
                    let edge = EdgeRef::between(f(p), f(q));
                    if !out.contains(&edge) {
                        out.push(edge);
                    }
                }
            }
        }
    }
    out
}

/// One block edge chamfered and filleted; four upright edges; all twelve
/// edges of a cube (mitred corners). Blend faces carry their edge's index
/// and lie on the closed-form planes and cylinders.
#[test]
fn block_edges_are_chamfered_and_filleted() {
    use BlockSide::{NegX, NegY, PosX, PosY, PosZ};
    for (l, w, h, d) in [
        (0.04, 0.03, 0.02, 0.004),
        (0.05, 0.02, 0.03, 0.007),
        (0.03, 0.03, 0.01, 0.002),
    ] {
        // One edge, between +x and +z (length W).
        let (mut doc, block) = block_doc(l, w, h);
        params(&mut doc, &[("d", d)]);
        let edge = EdgeRef::between(block_face(block, PosX), block_face(block, PosZ));
        let one = doc.add_feature("chamfer", chamfer(BodyRef::first(block), vec![edge], "d"));
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        let body = BodyRef::first(one);
        assert_eq!(model.final_bodies(), [body]);
        assert_volume(&model, body, l * w * h - w * d * d / 2.0);
        assert_eq!(all_named(&model, body).len(), 7);
        let n = Vec3::new(1.0, 0.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
        let face = model
            .resolve_face(body, &blend_face(one, 0))
            .expect("chamfer face");
        assert_plane(
            &model,
            &face,
            n,
            (l / 2.0 + h / 2.0 - d) * core::f64::consts::FRAC_1_SQRT_2,
        );

        // An edge of the chamfer face chamfered again: the 135-degree edge
        // between it and +z, legs e at 135 degrees (area e^2 sin(135) / 2).
        let again = doc.add_feature(
            "chamfer of a chamfer",
            chamfer(
                body,
                vec![EdgeRef::between(
                    block_face(block, PosZ),
                    blend_face(one, 0),
                )],
                "d / 3",
            ),
        );
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        let e2 = d / 3.0;
        assert_volume(
            &model,
            BodyRef::first(again),
            l * w * h - w * d * d / 2.0 - w * e2 * e2 * core::f64::consts::FRAC_1_SQRT_2 / 2.0,
        );
        assert_eq!(all_named(&model, BodyRef::first(again)).len(), 8);
        doc.remove_feature(again).expect("remove");

        // The same edge filleted: a cylinder of radius r along y.
        let r = d;
        doc.feature_mut(one).expect("feature").kind = fillet(
            BodyRef::first(block),
            vec![EdgeRef::between(
                block_face(block, PosX),
                block_face(block, PosZ),
            )],
            "d",
        );
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        assert_volume(&model, body, l * w * h - w * fillet_area(r));
        assert_eq!(all_named(&model, body).len(), 7);
        let Support::Cylinder {
            axis_point,
            axis,
            radius,
        } = support_of(&model, body, &blend_face(one, 0))
        else {
            panic!("fillet face is a cylinder");
        };
        assert!(axis.y.abs() > 1.0 - 1e-12);
        assert!((radius - r).abs() < 1e-12);
        assert!(
            (axis_point.x - (l / 2.0 - r)).abs() < 1e-12
                && (axis_point.z - (h / 2.0 - r)).abs() < 1e-12
        );

        // Four upright edges: chamfered, then filleted (rounded prism).
        let (mut doc, block) = block_doc(l, w, h);
        params(&mut doc, &[("d", d)]);
        let f = |side| block_face(block, side);
        let upright = vec![
            EdgeRef::between(f(NegX), f(NegY)),
            EdgeRef::between(f(PosX), f(NegY)),
            EdgeRef::between(f(PosX), f(PosY)),
            EdgeRef::between(f(NegX), f(PosY)),
        ];
        let four = doc.add_feature(
            "chamfer",
            chamfer(BodyRef::first(block), upright.clone(), "d"),
        );
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        let body = BodyRef::first(four);
        assert_volume(&model, body, l * w * h - 4.0 * h * d * d / 2.0);
        let names = all_named(&model, body);
        assert_eq!(names.len(), 10);
        for i in 0..4 {
            assert!(names.contains(&blend_face(four, i)));
        }
        doc.feature_mut(four).expect("feature").kind = fillet(BodyRef::first(block), upright, "d");
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        assert_volume(&model, body, l * w * h - 4.0 * h * fillet_area(d));
        assert_eq!(all_named(&model, body).len(), 10);
        // Blend face i sits at edge i's corner.
        for (i, (x, y)) in [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
            .into_iter()
            .enumerate()
        {
            let name = blend_face(four, u32::try_from(i).expect("index"));
            let Support::Cylinder { axis_point, .. } = support_of(&model, body, &name) else {
                panic!("cylinder");
            };
            assert!((axis_point.x - x * (l / 2.0 - d)).abs() < 1e-12);
            assert!((axis_point.y - y * (w / 2.0 - d)).abs() < 1e-12);
        }

        // All twelve edges of a cube of side s = W: mitred corners.
        let s = w;
        let (mut doc, cube) = block_doc(s, s, s);
        params(&mut doc, &[("d", d)]);
        let all = doc.add_feature(
            "chamfer all",
            chamfer(BodyRef::first(cube), twelve(cube), "d"),
        );
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        let body = BodyRef::first(all);
        assert_volume(&model, body, s * s * s - 6.0 * s * d * d + 6.0 * d * d * d);
        let names = all_named(&model, body);
        for i in 0..12 {
            assert!(names.contains(&blend_face(all, i)), "blend face {i}");
        }
        assert_eq!(names.len(), 18);
    }
}

/// A rounded plate (four upright edges filleted), a hole drilled through
/// its top face, the hole's two rims chamfered by edge references to the
/// hole wall. Names survive the parameter sweep and a text round trip.
#[test]
fn rounded_plate_with_a_chamfered_hole() {
    let sets = [
        (0.06, 0.04, 0.008, 0.006, 0.008, 0.001),
        (0.08, 0.05, 0.010, 0.010, 0.006, 0.002),
        (0.05, 0.05, 0.006, 0.004, 0.012, 0.0015),
    ];
    let mut doc = Document::new();
    let names = ["L", "W", "T", "r", "D", "d"];
    let set = |doc: &mut Document, values: (f64, f64, f64, f64, f64, f64)| {
        let (l, w, t, r, dd, d) = values;
        params(
            doc,
            &names
                .iter()
                .copied()
                .zip([l, w, t, r, dd, d])
                .collect::<Vec<_>>(),
        );
    };
    set(&mut doc, sets[0]);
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
    let corners = (0..4)
        .map(|i| EdgeRef::between(side(i), side((i + 1) % 4)))
        .collect();
    let rounded = doc.add_feature("round", fillet(BodyRef::first(plate), corners, "r"));
    let top = FaceName::new(plate, FaceRole::CapEnd);
    let bottom = FaceName::new(plate, FaceRole::CapStart);
    let hole = doc.add_feature(
        "hole",
        FeatureKind::Hole {
            target: BodyRef::first(rounded),
            placement: Placement::on(PlacementBase::OnFace(FaceRef {
                body: BodyRef::first(rounded),
                face: top.clone(),
            })),
            position: [e("L / 2"), e("W / 2")],
            diameter: e("D"),
            depth: HoleDepth::ThroughAll,
        },
    );
    let wall = FaceName::new(hole, FaceRole::CylinderSide);
    let rims = doc.add_feature(
        "rims",
        chamfer(
            BodyRef::first(hole),
            vec![
                EdgeRef::between(top.clone(), wall.clone()),
                EdgeRef::between(bottom.clone(), wall.clone()),
            ],
            "d",
        ),
    );
    assert!(doc.check().is_empty(), "{:?}", doc.check());
    let mut first: Option<Vec<FaceName>> = None;
    for values in sets {
        set(&mut doc, values);
        let (l, w, t, r, dd, d) = values;
        let rounded_volume = (l * w - 4.0 * fillet_area(r)) * t;
        assert_stage(&mut doc, &[hole, rims], rounded_volume);
        let big = dd / 2.0;
        let drilled = rounded_volume - PI * big * big * t;
        assert_stage(&mut doc, &[rims], drilled);
        // Convex rims: a right triangle of legs d at radius R + d/3.
        let chamfered = drilled - 2.0 * 2.0 * PI * (big + d / 3.0) * d * d / 2.0;
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        assert_volume(&model, BodyRef::first(rims), chamfered);
        let names = all_named(&model, BodyRef::first(rims));
        // Plate 6, four fillets, hole wall, two rim chamfers.
        assert_eq!(names.len(), 13, "{names:?}");
        match &first {
            None => first = Some(names),
            Some(first) => assert_eq!(first, &names, "names survive the sweep"),
        }
    }
    // Text round trip regenerates the same names and volume.
    let text = write_document(&doc);
    let reread = parse_document(&text).expect("parses");
    assert_eq!(write_document(&reread), text);
    let model = reread.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    assert_eq!(Some(all_named(&model, BodyRef::first(rims))), first);
}

/// A turned shaft (radius R1 to height H1, then R2 to H): bottom,
/// shoulder and top rims chamfered (convex), the concave shoulder corner
/// filleted. Each rim by Pappus: triangle `d^2/2` at `rho = R -/+ d/3`,
/// fillet section at `rho = R2 + r (10 - 3 pi)/(12 - 3 pi)`.
#[test]
fn stepped_shaft_rims_are_chamfered_and_its_shoulder_filleted() {
    let sets = [
        (0.012, 0.020, 0.007, 0.050, 0.001, 0.002),
        (0.015, 0.030, 0.006, 0.045, 0.002, 0.003),
        (0.010, 0.015, 0.004, 0.035, 0.0005, 0.0015),
    ];
    let mut doc = Document::new();
    let names = ["R1", "H1", "R2", "H", "d", "r"];
    let set = |doc: &mut Document, v: (f64, f64, f64, f64, f64, f64)| {
        let (a, b, c, dd, ee, f) = v;
        params(
            doc,
            &names
                .iter()
                .copied()
                .zip([a, b, c, dd, ee, f])
                .collect::<Vec<_>>(),
        );
    };
    set(&mut doc, sets[0]);
    let shaft = doc.add_feature(
        "shaft",
        FeatureKind::Revolve {
            placement: xz(),
            profile: poly(&[
                ("0", "0"),
                ("R1", "0"),
                ("R1", "H1"),
                ("R2", "H1"),
                ("R2", "H"),
                ("0", "H"),
            ]),
            axis: RevolveAxis::Points([[e("0"), e("0")], [e("0"), e("1")]]),
            extent: RevolveExtent::Full,
            mode: CombineMode::NewBody,
        },
    );
    let side = |i| FaceName::new(shaft, FaceRole::Side(i));
    let rims = doc.add_feature(
        "rims",
        chamfer(
            BodyRef::first(shaft),
            vec![
                EdgeRef::between(side(0), side(1)),
                EdgeRef::between(side(1), side(2)),
                EdgeRef::between(side(3), side(4)),
            ],
            "d",
        ),
    );
    let shoulder = doc.add_feature(
        "shoulder",
        fillet(
            BodyRef::first(rims),
            vec![EdgeRef::between(side(2), side(3))],
            "r",
        ),
    );
    let mut first = None;
    for values in sets {
        set(&mut doc, values);
        let (r1, h1, r2, h, d, r) = values;
        let turned = PI * r1 * r1 * h1 + PI * r2 * r2 * (h - h1);
        let triangle = d * d / 2.0;
        let chamfered = turned
            - 2.0 * PI * (r1 - d / 3.0) * triangle * 2.0
            - 2.0 * PI * (r2 - d / 3.0) * triangle;
        assert_stage(&mut doc, &[shoulder], chamfered);
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        let filleted = chamfered + 2.0 * PI * (r2 + fillet_offset(r)) * fillet_area(r);
        assert_volume(&model, BodyRef::first(shoulder), filleted);
        let names = all_named(&model, BodyRef::first(shoulder));
        assert_eq!(names.len(), 9, "{names:?}");
        assert!(names.contains(&blend_face(shoulder, 0)));
        let Support::Torus {
            major_radius,
            minor_radius,
            ..
        } = support_of(&model, BodyRef::first(shoulder), &blend_face(shoulder, 0))
        else {
            panic!("a concave rim fillet is a torus");
        };
        assert!((major_radius - (r2 + r)).abs() < 1e-12 && (minor_radius - r).abs() < 1e-12);
        match &first {
            None => first = Some(names),
            Some(first) => assert_eq!(first, &names),
        }
    }
}

/// An L-bracket swept from a sketch: the concave inner corner filleted
/// (material added) and three convex outer corners chamfered.
#[test]
fn l_bracket_inner_corner_filleted_outer_corners_chamfered() {
    let sets = [
        (0.05, 0.04, 0.008, 0.02, 0.004, 0.002),
        (0.06, 0.03, 0.010, 0.03, 0.006, 0.003),
        (0.04, 0.05, 0.006, 0.01, 0.002, 0.001),
    ];
    let mut doc = Document::new();
    let names = ["A", "B", "T", "D", "r", "c"];
    let set = |doc: &mut Document, v: (f64, f64, f64, f64, f64, f64)| {
        let (a, b, c, dd, ee, f) = v;
        params(
            doc,
            &names
                .iter()
                .copied()
                .zip([a, b, c, dd, ee, f])
                .collect::<Vec<_>>(),
        );
    };
    set(&mut doc, sets[0]);
    let mut s = Sketcher::new(&doc);
    let sides = s.outline(&[
        ("0", "0", Join::Line),
        ("A", "0", Join::Line),
        ("A", "T", Join::Line),
        ("T", "T", Join::Line),
        ("T", "B", Join::Line),
        ("0", "B", Join::Line),
    ]);
    let sketch = doc.add_feature(
        "profile",
        FeatureKind::Sketch(Box::new(s.finish(Placement::world()))),
    );
    let bracket = doc.add_feature(
        "bracket",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: Profile::Sketch(SketchProfile {
                sketch,
                selection: ProfileSelection::All,
            }),
            distance: e("D"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    let side = |i: usize| FaceName::new(bracket, FaceRole::SketchSide(sides[i]));
    let inner = doc.add_feature(
        "inner fillet",
        fillet(
            BodyRef::first(bracket),
            vec![EdgeRef::between(side(2), side(3))],
            "r",
        ),
    );
    let outer = doc.add_feature(
        "outer chamfers",
        chamfer(
            BodyRef::first(inner),
            vec![
                EdgeRef::between(side(5), side(0)),
                EdgeRef::between(side(0), side(1)),
                EdgeRef::between(side(4), side(5)),
            ],
            "c",
        ),
    );
    let mut first = None;
    for values in sets {
        set(&mut doc, values);
        let (a, b, t, depth, r, c) = values;
        let section = a * t + (b - t) * t;
        assert_stage(&mut doc, &[inner, outer], section * depth);
        let filleted = (section + fillet_area(r)) * depth;
        assert_stage(&mut doc, &[outer], filleted);
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        assert_volume(
            &model,
            BodyRef::first(outer),
            filleted - 3.0 * c * c / 2.0 * depth,
        );
        let names = all_named(&model, BodyRef::first(outer));
        assert_eq!(names.len(), 12);
        match &first {
            None => first = Some(names),
            Some(first) => assert_eq!(first, &names),
        }
    }
}

/// The drilled plate (a row pattern of holes and one big hole), then the
/// top rim of every hole chamfered by references to the pattern
/// instances' walls.
#[test]
fn blend_after_a_pattern_of_holes() {
    let (mut doc, ids) = drilled_plate();
    let top = FaceName::new(ids.plate, FaceRole::CapEnd);
    let wall = |feature, instance| FaceName {
        feature,
        instance,
        role: FaceRole::CylinderSide,
        path: Vec::new(),
    };
    doc.add_parameter("d", "1 mm").expect("parameter");
    let rims = doc.add_feature(
        "rims",
        chamfer(
            BodyRef::first(ids.big),
            vec![
                EdgeRef::between(top.clone(), wall(ids.hole, 0)),
                EdgeRef::between(top.clone(), wall(ids.row, 1)),
                EdgeRef::between(top.clone(), wall(ids.row, 2)),
                EdgeRef::between(top.clone(), wall(ids.big, 0)),
            ],
            "d",
        ),
    );
    let mut first = None;
    for (t, d1, d2, d) in [
        (0.008, 0.010, 0.016, 0.001),
        (0.012, 0.008, 0.020, 0.002),
        (0.006, 0.012, 0.010, 0.0005),
    ] {
        params(&mut doc, &[("T", t), ("D1", d1), ("D2", d2), ("d", d)]);
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        let rim = |radius: f64| 2.0 * PI * (radius + d / 3.0) * d * d / 2.0;
        let expected =
            plate_volume(0.12, 0.06, t, 3.0, d1, d2) - 3.0 * rim(d1 / 2.0) - rim(d2 / 2.0);
        assert_volume(&model, BodyRef::first(rims), expected);
        let names = all_named(&model, BodyRef::first(rims));
        assert_eq!(names.len(), 14);
        match &first {
            None => first = Some(names),
            Some(first) => assert_eq!(first, &names),
        }
    }
}
