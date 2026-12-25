//! Results whose rims start at different angles, and cuts across a seam,
//! through the facade; and the reasons behind refusals.

use crate::{
    AnalyticSurface, BlockRequest, BodyId, BooleanBodiesRequest, BooleanOperation, BooleanOutcome,
    BooleanStrategy, CylinderRequest, FaceId, Frame, Kernel, LoweringReason, MeasureBodyRequest,
    MeshBodyRequest, MeshOptions, OffsetFacesRequest, PartId, Point3, Sense, Session,
    ShellBodyRequest, Vec3,
};

const PI: f64 = core::f64::consts::PI;
const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

struct Bench {
    session: Session,
    part: PartId,
}

fn at(origin: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::new(Point3::from_array(origin), z, x).unwrap()
}

macro_rules! edit {
    ($bench:expr, $method:ident, $request:expr) => {
        $bench
            .session
            .edit_part($bench.part.clone())
            .unwrap()
            .$method($request)
            .unwrap()
            .into_result()
            .unwrap()
    };
}

impl Bench {
    fn new() -> Self {
        let mut session = Kernel::new().create_session();
        let part = session.create_part();
        Self { session, part }
    }

    fn block(&mut self, frame: Frame, size: [f64; 3]) -> BodyId {
        edit!(self, create_block, BlockRequest::new(frame, size)).body()
    }

    fn cylinder(&mut self, frame: Frame, radius: f64, height: f64) -> BodyId {
        edit!(
            self,
            create_cylinder,
            CylinderRequest::new(frame, radius, height)
        )
        .body()
    }

    fn boolean(&mut self, op: BooleanOperation, a: BodyId, b: BodyId) -> BodyId {
        let request = BooleanBodiesRequest::new(op, a, b).with_strategy(BooleanStrategy::General);
        match edit!(self, boolean_bodies, request) {
            BooleanOutcome::Success(result) => result.bodies()[0].clone(),
            other => panic!("{other:?}: {:?}", self.failure()),
        }
    }

    fn failure(&mut self) -> Option<crate::LoweringFailure> {
        let edit = self.session.edit_part(self.part.clone()).unwrap();
        edit.lowering_failure().cloned()
    }

    /// The planar face with outward normal `n` at height `h` along it.
    fn planar(&self, body: &BodyId, n: Vec3, h: f64) -> FaceId {
        let part = self.session.part(self.part.clone()).unwrap();
        let view = part.body(body.clone()).unwrap();
        view.faces()
            .unwrap()
            .find(|id| {
                let face = part.face(id.clone()).unwrap();
                let surface = part.surface(face.surface()).unwrap();
                let Some(AnalyticSurface::Plane { frame }) = surface.analytic() else {
                    return false;
                };
                let outward = match face.sense() {
                    Sense::Forward => frame.z(),
                    Sense::Reversed => -frame.z(),
                };
                (outward - n).norm() < 1e-9 && (frame.origin().dot(n) - h).abs() < 1e-9
            })
            .unwrap()
    }

    fn offset(&mut self, body: &BodyId, face: FaceId, by: f64) -> BodyId {
        let request = OffsetFacesRequest::new(body.clone(), vec![(face, by)]);
        let result = edit!(self, offset_faces, request);
        match result.created() {
            Some(created) => created.bodies()[0].clone(),
            None => panic!("{:?}: {:?}", result.refusal(), self.failure()),
        }
    }

    /// Measured volume against `right`; the body also meshes.
    fn assert_volume(&self, body: &BodyId, right: f64) {
        let part = self.session.part(self.part.clone()).unwrap();
        let measured = part
            .measure_body(MeasureBodyRequest::new(body.clone()))
            .unwrap()
            .into_result()
            .unwrap();
        let volume = measured.measure().unwrap().volume();
        assert!((volume / right - 1.0).abs() < 1e-11, "{volume} {right}");
        let request = MeshBodyRequest::new(body.clone(), MeshOptions::new(0.02));
        let outcome = part.mesh_body(request).unwrap().into_result().unwrap();
        let mesh = outcome.meshed().expect("a closed mesh").mesh();
        assert!((mesh.enclosed_volume() / right - 1.0).abs() < 1e-2);
    }
}

/// Moving one end of a rod, or a plate's face with a hole in it.
#[test]
fn one_end_of_a_round_face_moves() {
    for by in [2.0, -0.5] {
        let mut b = Bench::new();
        let rod = b.cylinder(Frame::world(), 10.0, 20.0);
        for (n, h) in [(Z, 20.0), (-Z, 0.0)] {
            let end = b.planar(&rod, n, h);
            let moved = b.offset(&rod, end, by);
            b.assert_volume(&moved, 100.0 * PI * (20.0 + by));
        }
        let plate = b.block(Frame::world(), [40.0, 40.0, 20.0]);
        let drill = b.cylinder(at([0.0, 0.0, -20.0], Z, X), 5.0, 60.0);
        let drilled = b.boolean(BooleanOperation::Subtract, plate, drill);
        let top = b.planar(&drilled, Z, 10.0);
        let thicker = b.offset(&drilled, top, by);
        b.assert_volume(&thicker, (1600.0 - 25.0 * PI) * (20.0 + by));
        assert_eq!(b.failure(), None);
    }
}

/// A blind hole's floor, a boss's top, and a cup shelled out of a rod.
#[test]
fn floors_tops_and_cups_lower() {
    let mut b = Bench::new();
    let plate = b.block(Frame::world(), [40.0, 40.0, 20.0]);
    let drill = b.cylinder(at([0.0, 0.0, 10.0], -Z, X), 5.0, 12.0);
    let blind = b.boolean(BooleanOperation::Subtract, plate.clone(), drill);
    let floor = b.planar(&blind, Z, -2.0);
    let shallower = b.offset(&blind, floor, 3.0);
    b.assert_volume(&shallower, 32000.0 - 25.0 * PI * 9.0);

    let boss = b.cylinder(at([0.0, 0.0, 5.0], Z, X), 5.0, 12.0);
    let bossed = b.boolean(BooleanOperation::Unite, plate, boss);
    let top = b.planar(&bossed, Z, 17.0);
    let taller = b.offset(&bossed, top, 3.0);
    b.assert_volume(&taller, 32000.0 + 25.0 * PI * 10.0);

    let rod = b.cylinder(Frame::world(), 10.0, 20.0);
    let open = b.planar(&rod, Z, 20.0);
    let result = edit!(b, shell_body, ShellBodyRequest::new(rod, vec![open], 2.0));
    let cup = result.created().expect("a cup").bodies()[0].clone();
    b.assert_volume(&cup, 2000.0 * PI - 64.0 * PI * 18.0);
}

/// A keyway anywhere around a shaft.
#[test]
fn a_keyway_lowers_wherever_the_seam_is() {
    // The key reaches from 4 to 16, so it takes the part of the disc with
    // `x > 4`, `|y| < 2.5`: the integral of `sqrt(100 - y^2) - 4`.
    let half = 2.5_f64;
    let chord = (100.0 - half * half).sqrt();
    let disc = half * chord + 100.0 * kcore::math::atan2(half, chord);
    let right = 4000.0 * PI - 8.0 * (disc - 4.0 * 2.0 * half);
    assert!((right - 12330.5772).abs() < 1e-4, "{right}");
    for degrees in [0.0, 7.0, 45.0, 90.0, 180.0, 353.0] {
        let (sin, cos) = kcore::math::sincos(degrees * PI / 180.0);
        let mut b = Bench::new();
        let rod = b.cylinder(Frame::world(), 10.0, 40.0);
        let out = Vec3::new(cos, sin, 0.0);
        let key = b.block(at([10.0 * cos, 10.0 * sin, 20.0], Z, out), [12.0, 5.0, 8.0]);
        let cut = b.boolean(BooleanOperation::Subtract, rod, key);
        b.assert_volume(&cut, right);
    }
}

/// The reason stays readable until the next result of the part.
#[test]
fn a_refusal_says_what_was_refused_and_where() {
    use kmodel::brep::{BrepCurve, EdgeSpan};
    let good = kmodel::build::block(&Frame::world(), [2.0, 4.0, 6.0]).unwrap();
    let mut b = Bench::new();
    let mut commit = |brep: &kmodel::brep::Brep| {
        super::commit_neutral(&mut b.session, &b.part, brep).unwrap();
        let edit = b.session.edit_part(b.part.clone()).unwrap();
        edit.lowering_failure().cloned()
    };

    // An edge moved off its two faces by a millimetre in metres.
    let mut bent = good.clone();
    let edge = bent.edges[0].clone();
    let EdgeSpan::Bounded { vertices, .. } = edge.span else {
        panic!("a block has bounded edges")
    };
    let BrepCurve::Line(line) = bent.curves[edge.curve.0] else {
        panic!("a block has straight edges")
    };
    let aside = line.origin() + Vec3::new(1e-3, 1e-3, 1e-3);
    bent.curves[edge.curve.0] =
        BrepCurve::Line(kgeom::curve::Line::new(aside, line.dir()).unwrap());
    let failure = commit(&bent).expect("refused");
    assert_eq!(failure.solid(), Some(0));
    assert!(failure.to_string().starts_with("solid 0: "), "{failure}");
    match failure.reason() {
        LoweringReason::OffCarrier { at: Some(at), .. } => {
            assert_eq!(*at, good.vertices[vertices[0].0].point);
        }
        LoweringReason::InvalidBoundary { detail } => assert!(!detail.is_empty()),
        other => panic!("{other:?}"),
    }

    // A face missing.
    let mut open = good.clone();
    open.solids[0].outer.faces.pop();
    assert!(matches!(
        commit(&open).expect("refused").reason(),
        LoweringReason::InvalidBoundary { .. }
    ));
    assert_eq!(commit(&good), None);
}
