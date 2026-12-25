//! Edge references (two face names plus an ordinal) resolved on blocks,
//! drilled plates, arc extrusions, and revolved bodies across parameter
//! changes; resolved edges are checked against the geometry they must
//! have, read independently from the facade's curve and vertex views.

use kernel::{AnalyticCurve, EdgeId, Point3};
use ksketch::ProfileSource;

use super::sketcher::Sketcher;
use super::{drilled_plate, e, e3, poly, xz};
use crate::{
    BlockSide, BodyRef, CombineMode, Document, EdgeRef, EdgeRefError, FaceName, FaceRole,
    FeatureKind, Placement, Profile, ProfileSelection, QueryError, RegenResult, RevolveAxis,
    RevolveExtent, SketchProfile,
};

/// Positions of an edge's vertices.
fn ends(model: &RegenResult, edge: &EdgeId) -> Vec<Point3> {
    let part = model.session().part(model.part_id()).expect("part");
    part.edge(edge.clone())
        .expect("edge")
        .vertices()
        .into_iter()
        .flatten()
        .map(|v| {
            part.vertex(v)
                .expect("vertex")
                .position()
                .expect("position")
        })
        .collect()
}

/// Center, axis, and radius of a circular edge.
fn circle(model: &RegenResult, edge: &EdgeId) -> (Point3, kernel::Vec3, f64) {
    let part = model.session().part(model.part_id()).expect("part");
    let curve = part
        .edge(edge.clone())
        .expect("edge")
        .curve()
        .expect("curve");
    match part.curve(curve).expect("curve").analytic() {
        Some(AnalyticCurve::Circle { frame, radius }) => (frame.origin(), frame.z(), radius),
        other => panic!("expected a circle, got {other:?}"),
    }
}

fn close(a: Point3, b: Point3) -> bool {
    (a - b).norm() < 1e-12
}

/// Every pair of adjacent block faces names exactly one edge, on the line
/// where the two face planes meet; opposite faces share none. Checked at
/// three sizes.
#[test]
fn block_edges_resolve_by_their_two_faces() {
    let mut doc = Document::new();
    for (name, source) in [("A", "30 mm"), ("B", "20 mm"), ("C", "10 mm")] {
        doc.add_parameter(name, source).expect("parameter");
    }
    let block = doc.add_feature(
        "block",
        FeatureKind::Block {
            placement: Placement::world().with_offset(e3("1 mm", "2 mm", "3 mm")),
            size: e3("A", "B", "C"),
        },
    );
    let body = BodyRef::first(block);
    let axis_of = |side: BlockSide| match side {
        BlockSide::NegX | BlockSide::PosX => 0,
        BlockSide::NegY | BlockSide::PosY => 1,
        BlockSide::NegZ | BlockSide::PosZ => 2,
    };
    let positive =
        |side: BlockSide| matches!(side, BlockSide::PosX | BlockSide::PosY | BlockSide::PosZ);
    for size in [[0.03, 0.02, 0.01], [0.05, 0.01, 0.04], [0.002, 0.07, 0.03]] {
        for (name, value) in ["A", "B", "C"].iter().zip(size) {
            doc.set_parameter(name, &format!("{} mm", value * 1000.0))
                .expect("parameter");
        }
        let model = doc.regenerate();
        assert!(model.is_clean());
        let center = [0.001, 0.002, 0.003];
        let mut found = 0;
        for a in BlockSide::ALL {
            for b in BlockSide::ALL {
                if a >= b {
                    continue;
                }
                let reference = EdgeRef::between(
                    FaceName::new(block, FaceRole::BlockFace(a)),
                    FaceName::new(block, FaceRole::BlockFace(b)),
                );
                let resolved = model.resolve_edge_ref(body, &reference);
                if axis_of(a) == axis_of(b) {
                    assert_eq!(
                        resolved,
                        Err(QueryError::Edge(EdgeRefError::NoSuchEdge {
                            edge: reference,
                            count: 0
                        }))
                    );
                    continue;
                }
                let edge = resolved.expect("adjacent faces share one edge");
                found += 1;
                for p in ends(&model, &edge) {
                    let p = [p.x, p.y, p.z];
                    for side in [a, b] {
                        let i = axis_of(side);
                        let sign = if positive(side) { 0.5 } else { -0.5 };
                        assert!((p[i] - (center[i] + sign * size[i])).abs() < 1e-12);
                    }
                }
            }
        }
        assert_eq!(found, 12);
    }
}

/// A drilled plate: each hole rim on the top cap is the one edge between
/// the cap and the hole's cylinder, a circle of the hole's radius centred
/// on the hole axis in the top plane, at two parameter sets (the seed
/// hole of the pattern and the large hole move).
#[test]
fn drilled_plate_hole_rims_follow_the_holes() {
    let (mut doc, ids) = drilled_plate();
    for (values, [t, d1, x0, y0, d2, x2, y2]) in [
        (vec![], [0.008, 0.010, 0.020, 0.020, 0.016, 0.060, 0.045]),
        (
            vec![
                ("T", "12 mm"),
                ("D1", "6 mm"),
                ("X0", "15 mm"),
                ("D2", "20 mm"),
            ],
            [0.012, 0.006, 0.015, 0.020, 0.020, 0.060, 0.045],
        ),
    ] {
        for (name, source) in &values {
            doc.set_parameter(name, source).expect("parameter");
        }
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        let body = BodyRef::first(ids.big);
        let top = FaceName::new(ids.plate, FaceRole::CapEnd);
        let bottom = FaceName::new(ids.plate, FaceRole::CapStart);
        for (hole, center, radius) in [
            (ids.hole, [x0, y0], d1 / 2.0),
            (ids.big, [x2, y2], d2 / 2.0),
        ] {
            let wall = FaceName::new(hole, FaceRole::CylinderSide);
            for (cap, z) in [(&top, t), (&bottom, 0.0)] {
                let edge = model
                    .resolve_edge_ref(body, &EdgeRef::between(cap.clone(), wall.clone()))
                    .expect("one rim");
                let (c, axis, r) = circle(&model, &edge);
                assert!(close(c, Point3::new(center[0], center[1], z)), "{c:?}");
                assert!(axis.z.abs() > 1.0 - 1e-12);
                assert!((r - radius).abs() < 1e-12);
            }
        }
        // A face name that is not on the body.
        let missing = FaceName::new(ids.row, FaceRole::Side(7));
        assert_eq!(
            model.resolve_edge_ref(body, &EdgeRef::between(top.clone(), missing.clone())),
            Err(QueryError::Edge(EdgeRefError::NoSuchFace(missing)))
        );
    }
}

/// A plate with a stadium slot swept from a sketch: the edge between the
/// top cap and the slot's right arc is that arc (its ends on the arc's
/// endpoints at the top), and the edge between the slot's bottom line and
/// right arc is the vertical seam at their join; at two parameter sets.
#[test]
fn arc_extrusion_edges_follow_the_sketch() {
    let mut doc = Document::new();
    for (name, source) in [
        ("W", "100 mm"),
        ("H", "50 mm"),
        ("SL", "30 mm"),
        ("SR", "6 mm"),
        ("T", "8 mm"),
    ] {
        doc.add_parameter(name, source).expect("parameter");
    }
    let mut s = Sketcher::new(&doc);
    s.rect("0", "0", "W", "H");
    let slot = s.slot("W / 2 - SL / 2", "H / 2", "SL", "SR");
    let sketch = doc.add_feature(
        "sketch",
        FeatureKind::Sketch(Box::new(s.finish(Placement::world()))),
    );
    let plate = doc.add_feature(
        "plate",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: Profile::Sketch(SketchProfile {
                sketch,
                selection: ProfileSelection::All,
            }),
            distance: e("T"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    let body = BodyRef::first(plate);
    let arc = FaceName::new(
        plate,
        FaceRole::SketchSide(ProfileSource::Arc(slot.arcs[0])),
    );
    let bottom = FaceName::new(
        plate,
        FaceRole::SketchSide(ProfileSource::Line(slot.lines[0])),
    );
    let top = FaceName::new(plate, FaceRole::CapEnd);
    for (values, [w, h, sl, sr, t]) in [
        (vec![], [0.1, 0.05, 0.03, 0.006, 0.008]),
        (
            vec![("SL", "40 mm"), ("SR", "9 mm"), ("T", "5 mm")],
            [0.1, 0.05, 0.04, 0.009, 0.005],
        ),
    ] {
        for (name, source) in &values {
            doc.set_parameter(name, source).expect("parameter");
        }
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        let x = w / 2.0 + sl / 2.0;
        let rim = model
            .resolve_edge_ref(body, &EdgeRef::between(top.clone(), arc.clone()))
            .expect("arc rim");
        let mut points = ends(&model, &rim);
        points.sort_by(|a, b| a.y.total_cmp(&b.y));
        assert!(close(points[0], Point3::new(x, h / 2.0 - sr, t)));
        assert!(close(points[1], Point3::new(x, h / 2.0 + sr, t)));
        let (c, _, r) = circle(&model, &rim);
        assert!(close(c, Point3::new(x, h / 2.0, t)) && (r - sr).abs() < 1e-12);
        let seam = model
            .resolve_edge_ref(body, &EdgeRef::between(bottom.clone(), arc.clone()))
            .expect("join seam");
        let mut points = ends(&model, &seam);
        points.sort_by(|a, b| a.z.total_cmp(&b.z));
        assert!(close(points[0], Point3::new(x, h / 2.0 - sr, 0.0)));
        assert!(close(points[1], Point3::new(x, h / 2.0 - sr, t)));
    }
}

/// Revolved bodies: the rim between a turned ring's bottom plane and its
/// outer cone is the circle of radius `Ro` at the bottom; on a shaft with
/// a torus O-ring groove centred on its surface, the torus face meets the
/// two shaft pieces in two circles at `Z0 -+ r`, so the unqualified
/// reference is ambiguous and `nth` 0 and 1 pick them bottom-up; `nth` 2
/// does not exist. Three parameter sets.
#[test]
fn revolved_body_edges_survive_parameter_changes() {
    let mut doc = Document::new();
    for (name, source) in [
        ("Ri", "10 mm"),
        ("Ro", "20 mm"),
        ("H", "8 mm"),
        ("Rc", "6 mm"),
        ("L", "40 mm"),
        ("Z0", "15 mm"),
        ("r", "1 mm"),
    ] {
        doc.add_parameter(name, source).expect("parameter");
    }
    let ring = doc.add_feature(
        "ring",
        FeatureKind::Revolve {
            placement: xz(),
            profile: poly(&[("Ri", "0"), ("Ro", "0"), ("Ro - 2 mm", "H"), ("Ri", "H")]),
            axis: RevolveAxis::Points([[e("0"), e("0")], [e("0"), e("1")]]),
            extent: RevolveExtent::Angle(e("250 deg")),
            mode: CombineMode::NewBody,
        },
    );
    let shaft = doc.add_feature(
        "shaft",
        FeatureKind::Revolve {
            placement: xz().with_offset(e3("100 mm", "0", "0")),
            profile: poly(&[("0", "0"), ("Rc", "0"), ("Rc", "L"), ("0", "L")]),
            axis: RevolveAxis::Points([[e("0"), e("0")], [e("0"), e("1")]]),
            extent: RevolveExtent::Full,
            mode: CombineMode::NewBody,
        },
    );
    let torus = doc.add_feature(
        "o-ring",
        FeatureKind::Torus {
            placement: Placement::world().with_offset(e3("100 mm", "0", "Z0")),
            major_radius: e("Rc"),
            minor_radius: e("r"),
        },
    );
    let grooved = doc.add_feature(
        "groove",
        FeatureKind::Boolean {
            op: crate::BooleanOp::Subtract,
            target: BodyRef::first(shaft),
            tool: BodyRef::first(torus),
        },
    );
    for [ri, ro, h, rc, l, z0, r] in [
        [0.010, 0.020, 0.008, 0.006, 0.040, 0.015, 0.001],
        [0.004, 0.030, 0.020, 0.009, 0.060, 0.040, 0.003],
        [0.015, 0.018, 0.003, 0.004, 0.025, 0.010, 0.0015],
    ] {
        for (name, value) in ["Ri", "Ro", "H", "Rc", "L", "Z0", "r"]
            .iter()
            .zip([ri, ro, h, rc, l, z0, r])
        {
            doc.set_parameter(name, &format!("{} mm", value * 1000.0))
                .expect("parameter");
        }
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        let rim = model
            .resolve_edge_ref(
                BodyRef::first(ring),
                &EdgeRef::between(
                    FaceName::new(ring, FaceRole::Side(0)),
                    FaceName::new(ring, FaceRole::Side(1)),
                ),
            )
            .expect("bottom outer rim");
        let (c, axis, radius) = circle(&model, &rim);
        assert!(close(c, Point3::new(0.0, 0.0, 0.0)) && axis.z.abs() > 1.0 - 1e-12);
        assert!((radius - ro).abs() < 1e-12);
        let _ = (ri, h, l);
        let body = BodyRef::first(grooved);
        let wall = FaceName::new(shaft, FaceRole::Side(1));
        let tube = FaceName::new(torus, FaceRole::TorusFace);
        let any = EdgeRef::between(wall.clone(), tube.clone());
        assert_eq!(
            model.resolve_edge_ref(body, &any),
            Err(QueryError::Edge(EdgeRefError::Ambiguous {
                edge: any.clone(),
                count: 2
            }))
        );
        for (nth, z) in [(0, z0 - r), (1, z0 + r)] {
            let edge = model
                .resolve_edge_ref(body, &EdgeRef::nth(wall.clone(), tube.clone(), nth))
                .expect("groove rim");
            let (c, _, radius) = circle(&model, &edge);
            assert!(close(c, Point3::new(0.1, 0.0, z)), "{c:?} vs {z}");
            assert!((radius - rc).abs() < 1e-12);
        }
        let third = EdgeRef::nth(wall.clone(), tube.clone(), 2);
        assert_eq!(
            model.resolve_edge_ref(body, &third),
            Err(QueryError::Edge(EdgeRefError::NoSuchEdge {
                edge: third,
                count: 2
            }))
        );
    }
}
