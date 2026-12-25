//! Facade inquiries against closed forms, with the ids checked against the
//! part's own views.

use super::*;
use crate::{
    BlockRequest, BooleanBodiesRequest, BooleanOperation, BooleanOutcome, BooleanResult,
    BooleanStrategy, ConeRequest, CylinderRequest, Frame, Kernel, Session, SphereRequest,
    TorusRequest,
};

const PI: f64 = core::f64::consts::PI;

fn frames() -> [Frame; 2] {
    [
        Frame::world(),
        Frame::new(
            Point3::new(3.0, -1.2, 2.5),
            Vec3::new(0.36, 0.48, 0.8),
            Vec3::new(0.8, -0.6, 0.0),
        )
        .unwrap(),
    ]
}

/// A block 4 × 4 × 2 with a through hole of radius 0.5, a pin of radius 0.45
/// in it, a ball, a ring and a cone.
struct Scene {
    session: Session,
    part: PartId,
    plate: BodyId,
    pin: BodyId,
    ball: BodyId,
    ring: BodyId,
    cone: BodyId,
}

fn scene(frame: Frame) -> Scene {
    let mut session = Kernel::new().create_session();
    let part = session.create_part();
    let mut edit = session.edit_part(part.clone()).unwrap();
    let at = |x: f64, y: f64, z: f64| frame.with_origin(frame.point_at(x, y, z));
    macro_rules! make {
        ($call:ident, $request:expr) => {
            edit.$call($request).unwrap().into_result().unwrap().body()
        };
    }
    let block = make!(create_block, BlockRequest::new(frame, [4.0, 4.0, 2.0]));
    let bore = make!(
        create_cylinder,
        CylinderRequest::new(at(0.0, 0.0, -2.0), 0.5, 4.0)
    );
    let pin = make!(
        create_cylinder,
        CylinderRequest::new(at(0.0, 0.0, -3.0), 0.45, 6.0)
    );
    let ball = make!(create_sphere, SphereRequest::new(at(0.0, 0.0, 6.0), 1.0));
    let ring = make!(create_torus, TorusRequest::new(at(8.0, 0.0, 0.0), 2.0, 0.5));
    let cone = make!(
        create_cone,
        ConeRequest::new(at(0.0, 8.0, 0.0), 2.0, 0.5, 3.0)
    );
    let outcome = edit
        .boolean_bodies(
            BooleanBodiesRequest::new(BooleanOperation::Subtract, block, bore)
                .with_strategy(BooleanStrategy::General),
        )
        .unwrap()
        .into_result()
        .unwrap();
    let BooleanOutcome::Success(BooleanResult::Created(created)) = outcome else {
        panic!("plate was not created: {outcome:?}");
    };
    let plate = created.bodies()[0].clone();
    Scene {
        session,
        part,
        plate,
        pin,
        ball,
        ring,
        cone,
    }
}

fn inquire(s: &Scene, body: &BodyId) -> BodyInquiry {
    let part = s.session.part(s.part.clone()).unwrap();
    let outcome = part
        .inquire_body(BodyInquiryRequest::new(body.clone()))
        .unwrap()
        .into_result()
        .unwrap();
    let found = outcome.inquiry().expect("prepared").clone();
    assert_eq!(found.body(), *body);
    found
}

#[test]
fn rays_picks_and_points_name_the_parts_entities() {
    for frame in frames() {
        let s = scene(frame);
        let part = s.session.part(s.part.clone()).unwrap();
        let plate = inquire(&s, &s.plate);
        let faces: Vec<FaceId> = part
            .body(s.plate.clone())
            .unwrap()
            .faces()
            .unwrap()
            .collect();
        let edges: Vec<EdgeId> = part
            .body(s.plate.clone())
            .unwrap()
            .edges()
            .unwrap()
            .collect();

        // Across the plate and its hole.
        let hits = plate
            .ray_cast(frame.point_at(-5.0, 0.0, 0.2), frame.x() * 3.0)
            .unwrap();
        let want = [
            (3.0, RayCrossing::Enter),
            (4.5, RayCrossing::Leave),
            (5.5, RayCrossing::Enter),
            (7.0, RayCrossing::Leave),
        ];
        assert_eq!(hits.len(), want.len());
        for (h, (t, crossing)) in hits.iter().zip(want) {
            assert!(
                (h.parameter - t).abs() < 1e-12 && h.crossing == crossing,
                "{h:?}"
            );
            let BoundaryEntity::Face(f) = &h.entity else {
                panic!("{h:?}")
            };
            assert!(faces.contains(f));
            // The same face answers for its values and normal.
            let info = plate.face(f).unwrap();
            let bore = (4.0..6.0).contains(&t);
            match info.surface {
                SurfaceKind::Cylinder { radius, .. } => {
                    assert!(bore && radius == 0.5 && !info.convex);
                    assert!((info.area - 2.0 * PI).abs() < 1e-12);
                }
                SurfaceKind::Plane { .. } => assert!(!bore && (info.area - 8.0).abs() < 1e-12),
                other => panic!("{other:?}"),
            }
            let there = plate.face_at(f, h.point).unwrap();
            assert!((there.normal - h.normal.unwrap()).norm() < 1e-13);
            let k = if bore { -2.0 } else { 0.0 };
            assert!((there.curvatures[0] - k).abs() < 1e-12);
        }

        // Selection from above: a corner, the hole's rim, the top face.
        let down = -frame.z();
        let look = |x: f64, y: f64| {
            plate
                .pick(frame.point_at(x, y, 9.0), down, PickAperture::radius(0.05))
                .unwrap()
        };
        let corner = look(1.98, 1.99).unwrap();
        let BoundaryEntity::Vertex(v) = &corner.entity else {
            panic!("{corner:?}")
        };
        let q = plate.vertex(v).unwrap();
        assert!(q.dist(frame.point_at(2.0, 2.0, 1.0)) < 1e-14);
        let rim = look(0.53, 0.0).unwrap();
        let BoundaryEntity::Edge(e) = &rim.entity else {
            panic!("{rim:?}")
        };
        assert!(edges.contains(e));
        let circle = plate.edge(e).unwrap();
        assert!((circle.length - PI).abs() < 1e-13, "{circle:?}");
        assert!(matches!(circle.curve, CurveKind::Circle { radius, .. } if radius == 0.5));
        assert!(circle.ends[0].dist(circle.ends[1]) < 1e-14);
        for (k, share) in [0.0, 0.2, 0.5, 0.9, 1.0].into_iter().enumerate() {
            let p = plate.edge_at_fraction(e, share).unwrap();
            assert!((p.point.dist(frame.point_at(0.0, 0.0, 1.0)) - 0.5).abs() < 1e-14);
            assert!((p.curvature - 2.0).abs() < 1e-13, "{k}");
            let again = plate.edge_at(e, p.parameter).unwrap();
            assert!(again.point.dist(p.point) < 1e-13);
            let from = p.parameter - circle.range.0;
            assert!((from - 2.0 * PI * share).abs() < 1e-12);
        }
        assert!(matches!(
            look(1.0, 1.0).unwrap().entity,
            BoundaryEntity::Face(_)
        ));
        assert_eq!(look(0.0, 0.0), None);

        // Points: the material, the hole, the boundary, the guard band.
        let place = |x: f64, y: f64, z: f64| plate.classify(frame.point_at(x, y, z));
        assert_eq!(place(1.0, 1.0, 0.0), Ok(PointLocation::Inside));
        assert_eq!(place(0.1, 0.0, 0.0), Ok(PointLocation::Outside));
        assert!(matches!(
            place(0.5, 0.0, 0.0),
            Ok(PointLocation::OnBoundary(BoundaryEntity::Face(_)))
        ));
        assert!(matches!(
            place(0.5 + 4e-8, 0.0, 0.0),
            Err(InquiryRefusal::Ambiguous { .. })
        ));
        let near = plate.closest_point(frame.point_at(0.1, 0.0, 0.0)).unwrap();
        assert!((near.distance - 0.4).abs() < 1e-14 && near.tolerance < 1e-12);
        let deep = plate
            .signed_distance(frame.point_at(0.9, 0.0, 0.0))
            .unwrap();
        assert!((deep + 0.4).abs() < 1e-14);
    }
}

#[test]
fn clearances_between_bodies_match_closed_forms() {
    for frame in frames() {
        let s = scene(frame);
        let [plate, pin, ball, ring, cone] =
            [&s.plate, &s.pin, &s.ball, &s.ring, &s.cone].map(|b| inquire(&s, b));
        for (a, b, want) in [
            (&plate, &pin, 0.05),
            // Over the hole: from its rim.
            (&plate, &ball, 25.25_f64.sqrt() - 1.0),
            (&pin, &ball, 2.0),
            (&plate, &ring, 3.5),
            // The base rim level with the plate's side; the wall, in
            // profile the line 2y − z = 12, to the ball at (0, 6).
            (&plate, &cone, 4.0),
            (&ball, &cone, 18.0 / 5.0_f64.sqrt() - 1.0),
        ] {
            for (x, y) in [(a, b), (b, a)] {
                let got = x.clearance(y).unwrap_or_else(|e| panic!("{want}: {e:?}"));
                assert!((got.distance() - want).abs() < 1e-12, "{got:?} {want}");
                let BodyClearance::Apart { witness, .. } = got else {
                    panic!("{got:?}")
                };
                for (q, (p, entity)) in [x, y].into_iter().zip(witness) {
                    assert_eq!(q.classify(p), Ok(PointLocation::OnBoundary(entity)));
                }
            }
        }
        // A body with itself.
        assert!(matches!(
            ball.clearance(&ball),
            Ok(BodyClearance::Interfering { .. }) | Err(InquiryRefusal::OverlapUndecided)
        ));
    }
}

#[test]
fn bad_input_and_foreign_ids_are_typed_and_the_snapshot_survives() {
    let mut s = scene(Frame::world());
    let plate = inquire(&s, &s.plate);
    let ball = inquire(&s, &s.ball);
    let origin = Point3::new(0.0, 0.0, 6.0);
    assert!(matches!(
        ball.ray_cast(origin, Vec3::new(0.0, 0.0, 0.0)),
        Err(InquiryRefusal::InvalidInput(_))
    ));
    assert!(matches!(
        ball.closest_point(Point3::new(f64::NAN, 0.0, 0.0)),
        Err(InquiryRefusal::InvalidInput(_))
    ));
    let part = s.session.part(s.part.clone()).unwrap();
    let view = part.body(s.plate.clone()).unwrap();
    let face = view.faces().unwrap().next().unwrap();
    let edge = view.edges().unwrap().next().unwrap();
    let vertex = view.vertices().unwrap().next().unwrap();
    assert!(plate.face(&face).is_ok() && plate.vertex(&vertex).is_ok());
    assert_eq!(ball.face(&face), Err(InquiryRefusal::UnknownEntity));
    assert_eq!(ball.edge(&edge), Err(InquiryRefusal::UnknownEntity));
    assert_eq!(ball.vertex(&vertex), Err(InquiryRefusal::UnknownEntity));
    assert!(plate.edge_at_fraction(&edge, -0.1).is_err());
    assert!(plate.edge_at(&edge, 1e9).is_err());
    // The same raw handles in another part are not this body's.
    let other = s.session.create_part();
    let foreign = FaceId::new(other, face.raw());
    assert_eq!(plate.face(&foreign), Err(InquiryRefusal::UnknownEntity));
    // Editing the part does not disturb a prepared inquiry.
    let mut edit = s.session.edit_part(s.part.clone()).unwrap();
    edit.create_sphere(SphereRequest::new(Frame::world(), 1.0))
        .unwrap();
    assert_eq!(ball.classify(origin), Ok(PointLocation::Inside));
}

/// A ball of radius 1 resting on a plate, its foot 0.8 beside a bore of
/// radius 1: ball and bore meet as carriers, not as faces.
#[test]
fn a_ball_resting_beside_a_bore_touches_the_plate() {
    let mut session = Kernel::new().create_session();
    let part = session.create_part();
    let mut edit = session.edit_part(part.clone()).unwrap();
    let at = |x: f64, y: f64, z: f64| Frame::world().with_origin(Point3::new(x, y, z));
    macro_rules! make {
        ($call:ident, $request:expr) => {
            edit.$call($request).unwrap().into_result().unwrap().body()
        };
    }
    let block = make!(
        create_block,
        BlockRequest::new(Frame::world(), [8.0, 5.0, 1.0])
    );
    let bore = make!(
        create_cylinder,
        CylinderRequest::new(at(0.0, 0.0, -2.0), 1.0, 4.0)
    );
    let ball = make!(create_sphere, SphereRequest::new(at(1.5, 1.0, 1.5), 1.0));
    let request = BooleanBodiesRequest::new(BooleanOperation::Subtract, block, bore)
        .with_strategy(BooleanStrategy::General);
    let outcome = edit.boolean_bodies(request).unwrap().into_result().unwrap();
    let BooleanOutcome::Success(BooleanResult::Created(created)) = outcome else {
        panic!("plate was not created: {outcome:?}");
    };
    let plate = created.bodies()[0].clone();
    let view = session.part(part).unwrap();
    let prepare = |body: BodyId| {
        let outcome = view.inquire_body(BodyInquiryRequest::new(body)).unwrap();
        let outcome = outcome.into_result().unwrap();
        outcome.inquiry().expect("prepared").clone()
    };
    let (plate, ball) = (prepare(plate), prepare(ball));
    for found in [plate.clearance(&ball), ball.clearance(&plate)] {
        let Ok(BodyClearance::Touching { witness }) = found else {
            panic!("{found:?}");
        };
        for (p, _) in witness {
            assert!((p - Point3::new(1.5, 1.0, 0.5)).norm() < 1e-9, "{p:?}");
        }
    }
}
