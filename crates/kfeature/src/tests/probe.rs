//! Rays, picking, nearest points, clearances, entity values and the
//! embedding check in persistent names, against closed forms on a drilled
//! plate, in a world and a tilted placement, through parameter edits.

use kernel::{
    BodyClearance, CurveKind, InquiryRefusal, PickAperture, RayCrossing, SurfaceKind, Vec3,
};

use super::blends::{block_face, chamfer, params};
use super::{e, e3, tilted};
use crate::{
    BlockSide, BodyRef, Document, EmbeddingCheck, EntityName, FaceName, FaceRole, FeatureId,
    FeatureKind, HoleDepth, NameError, NamedLocation, Placement, QueryError, RegenResult,
};

const PI: f64 = core::f64::consts::PI;

fn close(actual: f64, expected: f64) {
    assert!((actual - expected).abs() <= 1e-10, "{actual} != {expected}");
}

/// A plate `L x W x 1` with a hole of radius `r`, and a ball of radius 1
/// centred `gap + 1` over its top at `(1.5, 1)`.
struct Scene {
    doc: Document,
    placement: Placement,
    plate: FeatureId,
    hole: FeatureId,
    ball: FeatureId,
}

fn over_the_plate(height: &str) -> [crate::Expr; 3] {
    e3("1.5", "1", height)
}

fn scene(placement: Placement) -> Scene {
    let mut doc = Document::new();
    params(
        &mut doc,
        &[("L", 6.0), ("W", 4.0), ("r", 0.5), ("gap", 0.75)],
    );
    let plate = doc.add_feature(
        "plate",
        FeatureKind::Block {
            placement: placement.clone(),
            size: e3("L", "W", "1"),
        },
    );
    let hole = doc.add_feature(
        "hole",
        FeatureKind::Hole {
            target: BodyRef::first(plate),
            placement: placement.clone().with_offset(e3("0", "0", "0.5")),
            position: [e("0"), e("0")],
            diameter: e("2 * r"),
            depth: HoleDepth::ThroughAll,
        },
    );
    let ball = doc.add_feature(
        "ball",
        FeatureKind::Sphere {
            placement: placement.clone().with_offset(over_the_plate("1.5 + gap")),
            radius: e("1"),
        },
    );
    Scene {
        doc,
        placement,
        plate,
        hole,
        ball,
    }
}

fn clean(doc: &Document) -> RegenResult {
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    model
}

/// A drilled plate asked at every kind of place; the names found at one
/// size answer at the next.
#[test]
fn answers_carry_names_that_survive_edits() {
    for placement in [Placement::world(), tilted()] {
        let Scene {
            mut doc,
            placement,
            plate,
            hole,
            ball,
        } = scene(placement);
        let body = BodyRef::first(hole);
        let first = clean(&doc);
        let frame = first.placement_frame(&placement).expect("frame");
        let (at, along) = (
            |x, y, z| frame.point_at(x, y, z),
            |v: Vec3| frame.x() * v.x + frame.y() * v.y + frame.z() * v.z,
        );
        let face = |side| EntityName::Face(block_face(plate, side));
        let bore = FaceName::new(hole, FaceRole::CylinderSide);

        let probe = first.probe(body).expect("ready");
        assert_eq!(probe.body(), body);
        // Straight across the hole: in, out into the hole, in, out.
        let hits = (probe.ray_cast(at(-10.0, 0.0, 0.0), along(Vec3::new(1.0, 0.0, 0.0))))
            .expect("answered");
        let bored = EntityName::Face(bore.clone());
        for (hit, (depth, name, crossing)) in hits.iter().zip([
            (7.0, face(BlockSide::NegX), RayCrossing::Enter),
            (9.5, bored.clone(), RayCrossing::Leave),
            (10.5, bored, RayCrossing::Enter),
            (13.0, face(BlockSide::PosX), RayCrossing::Leave),
        ]) {
            close(hit.value.parameter, depth);
            assert_eq!(hit.name.as_ref(), Some(&name));
            assert_eq!(hit.value.crossing, crossing);
        }
        assert_eq!(hits.len(), 4);

        // A face, an edge and a vertex under the cursor, looking down.
        let pick = |x, y| {
            let (origin, down) = (at(x, y, 9.0), along(Vec3::new(0.0, 0.0, -1.0)));
            let picked = probe.pick(origin, down, PickAperture::radius(0.1));
            picked.expect("answered")
        };
        let top = pick(-1.5, 1.0).expect("the top");
        assert_eq!(top.name, Some(face(BlockSide::PosZ)));
        close(top.value.depth, 8.5);
        assert!(pick(0.0, 0.0).is_none(), "through the hole");
        let Some(EntityName::Edge(rim)) = pick(0.55, 0.0).expect("the rim").name else {
            panic!("an edge");
        };
        let Some(EntityName::Edge(side)) = pick(2.95, 0.5).expect("the side").name else {
            panic!("an edge");
        };
        let Some(EntityName::Vertex(corner)) = pick(2.95, 1.95).expect("the corner").name else {
            panic!("a vertex");
        };

        // Everything named so far, at other sizes.
        for (l, w, r) in [(6.0, 4.0, 0.5), (8.0, 5.0, 1.0), (5.0, 6.0, 0.25)] {
            params(&mut doc, &[("L", l), ("W", w), ("r", r)]);
            let model = clean(&doc);
            let probe = model.probe(body).expect("ready");
            let wall = probe.face(&bore).expect("the bore");
            close(wall.area, 2.0 * PI * r);
            close(wall.perimeter, 4.0 * PI * r);
            assert!(!wall.convex);
            assert!(matches!(wall.surface, SurfaceKind::Cylinder { radius, .. } if radius == r));
            let bent = probe.face_at(&bore, at(r, 0.0, 0.0)).expect("on it");
            close(bent.curvatures[0], -1.0 / r);
            close((bent.normal + frame.x()).norm(), 0.0);
            let flat = probe.face(&block_face(plate, BlockSide::PosZ));
            close(flat.expect("the top").area, l * w - PI * r * r);
            let round = probe.edge(&rim).expect("the rim");
            close(round.length, 2.0 * PI * r);
            assert!(matches!(round.curve, CurveKind::Circle { .. }));
            close(probe.edge(&side).expect("the side").length, w);
            let middle = probe.edge_at_fraction(&side, 0.5).expect("inside");
            close((middle.point - at(l / 2.0, 0.0, 0.5)).norm(), 0.0);
            let there = probe.vertex(&corner).expect("the corner");
            close((there - at(l / 2.0, w / 2.0, 0.5)).norm(), 0.0);

            let near = probe.closest_point(at(0.0, r / 2.0, 0.0)).expect("near");
            assert_eq!(near.name, Some(EntityName::Face(bore.clone())));
            close(near.value.distance, r / 2.0);
            close(
                probe
                    .signed_distance(at(l / 2.0 + 1.0, 0.0, 0.0))
                    .expect("out"),
                1.0,
            );
            let place = |x, z| probe.classify(at(x, 0.0, z)).expect("decided");
            assert_eq!(place(0.0, 0.0), NamedLocation::Outside);
            assert_eq!(place(r + 0.5, 0.0), NamedLocation::Inside);
            let on = NamedLocation::OnBoundary(Some(face(BlockSide::PosZ)));
            assert_eq!(place(r + 0.5, 0.5), on);

            // The ball over the plate, touching it, and in it.
            let checked = model.check_embeddings().expect("checked");
            assert_eq!(checked.len(), 2);
            assert!(checked.iter().all(|(_, c)| *c == EmbeddingCheck::Embedded));
            for gap in [0.75, -0.5] {
                let mut doc = doc.clone();
                params(&mut doc, &[("gap", gap)]);
                // The two bodies may come from two regenerations.
                let other = clean(&doc);
                let live = other.face_names(BodyRef::first(ball)).expect("live");
                let sphere = live.entries()[0].1.clone().map(EntityName::Face);
                let ball = other.probe(BodyRef::first(ball)).expect("ready");
                let found = probe.clearance(&ball).expect("decided");
                close(found.clearance.distance(), gap.max(0.0));
                match found.clearance {
                    BodyClearance::Apart { witness, .. } => {
                        assert!(gap > 0.0);
                        let seat = placement.clone().with_offset(over_the_plate("0.5"));
                        let seat = other.placement_frame(&seat).expect("frame").origin();
                        close((witness[0].0 - seat).norm(), 0.0);
                        let expected = [Some(face(BlockSide::PosZ)), sphere];
                        assert_eq!(found.between, expected);
                    }
                    BodyClearance::Interfering { .. } => {
                        assert!(gap < 0.0);
                        assert_eq!(found.between, [None, None]);
                    }
                    BodyClearance::Touching { .. } => panic!("no contact"),
                }
            }
        }

        // A box standing on the plate touches it.
        let mut other = Document::new();
        let standing = other.add_feature(
            "box",
            FeatureKind::Block {
                placement: placement.clone().with_offset(e3("-1.5", "1", "1")),
                size: e3("0.5", "0.5", "1"),
            },
        );
        let standing = clean(&other)
            .probe(BodyRef::first(standing))
            .expect("ready");
        let found = first.probe(body).expect("ready").clearance(&standing);
        let found = found.expect("decided");
        assert!(matches!(found.clearance, BodyClearance::Touching { .. }));
        assert_eq!(found.between[0], Some(face(BlockSide::PosZ)));
        assert!(found.between[1].is_some());

        // A picked edge goes straight into a feature.
        params(&mut doc, &[("L", 6.0), ("W", 4.0), ("r", 0.5)]);
        let edge = clean(&doc).edge_ref(body, &side).expect("a reference");
        let cut = doc.add_feature("cut", chamfer(body, vec![edge], "0.25"));
        let volume = 24.0 - PI * 0.25 - 4.0 * 0.03125;
        super::assert_volume(&clean(&doc), BodyRef::first(cut), volume);
    }
}

/// Two bars crossing a slot share four edges with the plate's top in pairs:
/// the reference of a picked one says which it is.
#[test]
fn references_tell_edges_of_two_faces_apart() {
    let mut doc = Document::new();
    let slab = doc.add_feature(
        "slab",
        FeatureKind::Block {
            placement: Placement::world(),
            size: e3("8", "4", "2"),
        },
    );
    // A groove across the top splits it; both halves border the far side.
    let groove = doc.add_feature(
        "groove",
        FeatureKind::Extrude {
            placement: Placement::world().with_offset(e3("0", "0", "0.5")),
            profile: super::rect("-1", "-3", "1", "3"),
            distance: e("1"),
            mode: crate::CombineMode::Cut(BodyRef::first(slab)),
            options: Box::default(),
        },
    );
    let body = BodyRef::first(groove);
    let model = clean(&doc);
    let named = model.edge_names(body).expect("names");
    let mut seen = Vec::new();
    for (id, name) in named {
        let name = name.expect("named");
        let reference = model.edge_ref(body, &name).expect("a reference");
        assert_eq!(model.resolve_edge_ref(body, &reference), Ok(id));
        assert!(!seen.contains(&reference), "{reference}");
        seen.push(reference);
    }
    assert_eq!(seen.len(), 24);
}

#[test]
fn refused_probes_are_typed() {
    let Scene {
        doc, plate, hole, ..
    } = scene(Placement::world());
    let model = clean(&doc);
    let consumed = BodyRef::first(plate);
    assert_eq!(
        model.probe(consumed).err(),
        Some(QueryError::NotLive(consumed))
    );
    assert_eq!(
        model.check_embedding(consumed),
        Err(QueryError::NotLive(consumed))
    );
    let probe = model.probe(BodyRef::first(hole)).expect("ready");
    let gone = FaceName::new(hole, FaceRole::Side(3));
    assert_eq!(
        probe.face(&gone),
        Err(QueryError::Name(NameError::Dangling(gone.to_string())))
    );
    let origin = kernel::Point3::new(0.0, 0.0, 9.0);
    for direction in [Vec3::new(0.0, 0.0, 0.0), Vec3::new(f64::NAN, 0.0, 1.0)] {
        assert!(matches!(
            probe.ray_cast(origin, direction),
            Err(QueryError::InquiryRefused(InquiryRefusal::InvalidInput(_)))
        ));
    }
    let top = block_face(plate, BlockSide::PosZ);
    assert!(matches!(
        probe.face_at(&top, origin),
        Err(QueryError::InquiryRefused(InquiryRefusal::InvalidInput(_)))
    ));
}
