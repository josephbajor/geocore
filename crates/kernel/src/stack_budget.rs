//! Bounded-stack regression guard for the facade.
//!
//! Applications call the kernel from a Windows main thread (1 MiB), from
//! small thread-pool workers and from WebAssembly hosts, where a stack
//! overflow ends the process and no typed error can report it. Each case
//! below runs one family of operations on a thread of a fixed stack size.
//!
//! An overflow aborts this test process with the name of the thread, which
//! is the name of the case. To find the chain: call the case from a scratch
//! crate outside the repository whose `main` installs a `SIGSEGV` handler
//! on an alternate stack (`sigaltstack`, `sigaction` with `SA_ONSTACK`) that
//! prints glibc `backtrace`; run it under `ulimit -s KIB` just below the
//! first passing size; resolve the addresses with `addr2line -f -C -e`. To
//! size the frames on it, disassemble the binary with `objdump -d` and add
//! up the `sub $N,%rsp` of each prologue. The usual cause is a large
//! certificate passed or stored by value: borrow it, box it where it is
//! stored, or test applicability first and move the body that needs it into
//! an `#[inline(never)]` function.
//!
//! Wall-time budget: 30 s in debug.

use crate::{
    BlendEdgesRequest, BlockRequest, BodyBoundsRequest, BodyId, BodyPropertiesRequest,
    BodyTessellationBudgetProfile, BooleanBodiesRequest, BooleanOperation, BooleanOutcome,
    BooleanStrategy, CheckBodyRequest, CheckLevel, CheckOutcome, CircularPatternRequest,
    ConeRequest, CopyBodyRequest, CylinderRequest, EdgeBlendShape, ExportStepRequest,
    ExportXtRequest, ExtrudeRegionRequest, Frame, ImportStepRequest, ImportXtRequest, Kernel,
    LinearPatternRequest, MeasureBodyRequest, MirrorBodyRequest, OffsetFacesRequest,
    OperationSettings, PartId, PlanarRegion, PlaneSectionRequest, Point2, Point3, RegionSegment,
    RevolveExtent, RevolveRegionRequest, ScaleBodyRequest, SectionBodiesRequest, Session,
    ShellBodyRequest, SphereRequest, SweepPathSegment, SweepRegionRequest, TessOptions,
    TessellateBodyRequest, TorusRequest, Vec3,
};

const KIB: usize = 1024;

/// Stack of a case without skew-cylinder edges. The largest measured need on
/// x86-64 Linux is 200 KiB in debug and 72 KiB in release, so the margin is
/// 28 % and 78 %.
const GENERAL_STACK: usize = if cfg!(debug_assertions) { 256 } else { 128 } * KIB;
/// Stack of a case that commits skew-cylinder edges: 280 KiB needed in debug
/// and 120 KiB in release, so the margin is 37 % and 33 %.
const SKEW_STACK: usize = if cfg!(debug_assertions) { 384 } else { 160 } * KIB;

type Case = (&'static str, fn());

/// Operations on bodies whose edges are lines and conics.
pub(crate) const GENERAL_CASES: [Case; 13] = [
    ("primitives", primitives),
    ("extrude", extrude),
    ("revolve", revolve),
    ("sweep", sweep),
    ("general_boolean", general_boolean),
    ("certified_boolean", certified_boolean),
    ("blend", blend),
    ("shell_offset", shell_offset),
    ("transform_pattern", transform_pattern),
    ("inquiry", inquiry),
    ("step_round_trip", step_round_trip),
    ("xt_round_trip", xt_round_trip),
    ("tessellation", mesh::tessellation),
];

/// Operations that build, check and copy skew-cylinder spans.
pub(crate) const SKEW_CASES: [Case; 2] = [("skew_lobe", skew_lobe), ("skew_corner", skew_corner)];

fn run_cases(cases: &[Case], stack: usize) {
    for &(name, case) in cases {
        std::thread::Builder::new()
            .name(name.to_owned())
            .stack_size(stack)
            .spawn(case)
            .expect("bounded-stack thread starts")
            .join()
            .unwrap_or_else(|_| panic!("{name} failed on a bounded stack"));
    }
}

#[test]
fn general_operations_fit_a_small_stack() {
    run_cases(&GENERAL_CASES, GENERAL_STACK);
}

#[test]
fn skew_cylinder_operations_fit_a_small_stack() {
    run_cases(&SKEW_CASES, SKEW_STACK);
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::world().with_origin(Point3::new(x, y, z))
}

/// One session with one part.
struct Bench {
    session: Session,
    part: PartId,
}

/// Run one request of the mutable part and return its value.
macro_rules! edit {
    ($bench:expr, $method:ident, $request:expr) => {{
        let part = $bench.part.clone();
        $bench
            .session
            .edit_part(part)
            .unwrap()
            .$method($request)
            .unwrap()
            .into_result()
            .unwrap()
    }};
}

/// Run one request of the read-only part and return its value.
macro_rules! read {
    ($bench:expr, $method:ident, $request:expr) => {
        $bench
            .session
            .part($bench.part.clone())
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

    fn boolean(
        &mut self,
        operation: BooleanOperation,
        [left, right]: [&BodyId; 2],
        strategy: BooleanStrategy,
    ) -> Vec<BodyId> {
        let request = BooleanBodiesRequest::new(operation, left.clone(), right.clone())
            .with_strategy(strategy);
        match edit!(self, boolean_bodies, request) {
            BooleanOutcome::Success(result) => result.bodies().to_vec(),
            other => panic!("Boolean refused: {other:?}"),
        }
    }

    /// Fast and Full checks; no fault is proved.
    fn check(&self, body: &BodyId) {
        for level in [CheckLevel::Fast, CheckLevel::Full] {
            let report = read!(self, check_body, CheckBodyRequest::new(body.clone(), level));
            assert_ne!(report.outcome(), CheckOutcome::Invalid);
        }
    }

    fn volume(&self, body: &BodyId) -> f64 {
        read!(self, measure_body, MeasureBodyRequest::new(body.clone()))
            .measure()
            .expect("body is measured")
            .volume()
    }

    fn edges(&self, body: &BodyId) -> Vec<crate::EdgeId> {
        let part = self.session.part(self.part.clone()).unwrap();
        part.body(body.clone()).unwrap().edges().unwrap().collect()
    }

    fn faces(&self, body: &BodyId) -> Vec<crate::FaceId> {
        let part = self.session.part(self.part.clone()).unwrap();
        part.body(body.clone()).unwrap().faces().unwrap().collect()
    }

    /// Plate 8 x 6 x 1 with one through hole of radius 1.
    fn drilled_plate(&mut self) -> BodyId {
        let region = PlanarRegion::polygon(&[p(0.0, 0.0), p(8.0, 0.0), p(8.0, 6.0), p(0.0, 6.0)])
            .with_circle_hole(p(3.0, 3.0), 1.0);
        edit!(
            self,
            extrude_region,
            ExtrudeRegionRequest::new(Frame::world(), region, 1.0)
        )
        .body()
        .expect("plate is built")
    }
}

fn assert_close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1.0e-9 * expected.abs(),
        "{actual} is not {expected}"
    );
}

fn primitives() {
    let pi = core::f64::consts::PI;
    let mut bench = Bench::new();
    let block = bench.block(Frame::world(), [2.0, 3.0, 4.0]);
    let cylinder = bench.cylinder(at(10.0, 0.0, 0.0), 1.0, 2.0);
    let sphere = edit!(
        bench,
        create_sphere,
        SphereRequest::new(at(20.0, 0.0, 0.0), 1.5)
    )
    .body();
    let torus = edit!(
        bench,
        create_torus,
        TorusRequest::new(at(30.0, 0.0, 0.0), 2.0, 0.5)
    )
    .body();
    let cone = edit!(
        bench,
        create_cone,
        ConeRequest::new(at(40.0, 0.0, 0.0), 2.0, 1.0, 3.0)
    )
    .body();
    for (body, volume) in [
        (block, 24.0),
        (cylinder, 2.0 * pi),
        (sphere, 4.5 * pi),
        (torus, pi * pi),
        (cone, 7.0 * pi),
    ] {
        bench.check(&body);
        assert_close(bench.volume(&body), volume);
    }
}

fn extrude() {
    let mut bench = Bench::new();
    let plate = bench.drilled_plate();
    bench.check(&plate);
    assert_close(bench.volume(&plate), 48.0 - core::f64::consts::PI);
}

fn revolve() {
    let pi = core::f64::consts::PI;
    let mut bench = Bench::new();
    // A ring of rectangular section with one rounded corner.
    let region = PlanarRegion::new(vec![
        RegionSegment::Line { to: p(4.0, 0.0) },
        RegionSegment::Line { to: p(4.0, 1.0) },
        RegionSegment::Arc {
            to: p(3.0, 2.0),
            center: p(3.0, 1.0),
            ccw: true,
        },
        RegionSegment::Line { to: p(2.0, 2.0) },
        RegionSegment::Line { to: p(2.0, 0.0) },
    ]);
    for (extent, turn) in [
        (RevolveExtent::Full, 2.0 * pi),
        (RevolveExtent::Angle(1.0), 1.0),
    ] {
        let request = RevolveRegionRequest::new(
            Frame::world(),
            region.clone(),
            [p(0.0, 0.0), p(0.0, 1.0)],
            extent,
        );
        let body = edit!(bench, revolve_region, request)
            .body()
            .expect("revolved");
        bench.check(&body);
        // Section moment: the square less the corner outside the quarter disk.
        let moment = 12.0 - 3.5 + (0.75 * pi + 1.0 / 3.0);
        assert_close(bench.volume(&body), turn * moment);
    }
}

fn sweep() {
    let pi = core::f64::consts::PI;
    let mut bench = Bench::new();
    let request = SweepRegionRequest::new(
        Frame::world(),
        PlanarRegion::circle(p(0.0, 0.0), 0.5),
        vec![
            SweepPathSegment::Line { length: 2.0 },
            SweepPathSegment::Arc {
                radius: 2.0,
                angle: 0.5 * pi,
                toward: p(1.0, 0.0),
            },
            SweepPathSegment::Line { length: 1.0 },
        ],
    );
    let body = edit!(bench, sweep_region, request).body().expect("swept");
    bench.check(&body);
    assert_close(bench.volume(&body), 0.25 * pi * (3.0 + pi));
}

fn general_boolean() {
    let pi = core::f64::consts::PI;
    let mut bench = Bench::new();
    let plate = bench.drilled_plate();
    let boss = bench.cylinder(at(6.0, 3.0, 0.5), 1.0, 2.0);
    let united = bench.boolean(
        BooleanOperation::Unite,
        [&plate, &boss],
        BooleanStrategy::General,
    );
    assert_close(bench.volume(&united[0]), 48.0 - pi + 1.5 * pi);
    let slot = bench.block(at(6.0, 3.0, 2.5), [0.5, 4.0, 1.0]);
    let cut = bench.boolean(
        BooleanOperation::Subtract,
        [&united[0], &slot],
        BooleanStrategy::CertifiedThenGeneral,
    );
    bench.check(&cut[0]);
    assert!(bench.volume(&cut[0]) < bench.volume(&united[0]));
}

fn certified_boolean() {
    let mut bench = Bench::new();
    let left = bench.block(Frame::world(), [4.0, 4.0, 4.0]);
    let right = bench.block(at(1.0, 1.0, 1.0), [4.0, 4.0, 4.0]);
    let bodies = bench.boolean(
        BooleanOperation::Intersect,
        [&left, &right],
        BooleanStrategy::Certified,
    );
    assert_close(bench.volume(&bodies[0]), 27.0);
    let tool = bench.cylinder(at(0.0, 0.0, -3.0), 1.0, 6.0);
    let bodies = bench.boolean(
        BooleanOperation::Subtract,
        [&left, &tool],
        BooleanStrategy::Certified,
    );
    assert_close(bench.volume(&bodies[0]), 64.0 - 4.0 * core::f64::consts::PI);
}

fn blend() {
    let mut bench = Bench::new();
    let block = bench.block(Frame::world(), [4.0, 4.0, 4.0]);
    let edges = bench.edges(&block);
    let chamfer = EdgeBlendShape::Chamfer { distance: 0.25 };
    let request = BlendEdgesRequest::new(block.clone(), vec![edges[0].clone()], chamfer);
    let chamfered = edit!(bench, blend_edges, request)
        .body()
        .expect("chamfered");
    assert_close(bench.volume(&chamfered), 64.0 - 4.0 * 0.03125);
    let fillet = EdgeBlendShape::Fillet { radius: 0.5 };
    let request = BlendEdgesRequest::new(block, edges, fillet);
    let rounded = edit!(bench, blend_edges, request).body().expect("filleted");
    bench.check(&rounded);
    // Core, three slabs, twelve quarter rods and one ball.
    let pi = core::f64::consts::PI;
    assert_close(bench.volume(&rounded), 27.0 + 27.0 + 2.25 * pi + pi / 6.0);
}

fn shell_offset() {
    let mut bench = Bench::new();
    let block = bench.block(Frame::world(), [4.0, 4.0, 4.0]);
    let faces = bench.faces(&block);
    let request = ShellBodyRequest::new(block.clone(), vec![faces[0].clone()], 0.5);
    let shelled = edit!(bench, shell_body, request);
    let shelled = &shelled.created().expect("hollowed").bodies()[0];
    bench.check(shelled);
    assert_close(bench.volume(shelled), 64.0 - 3.0 * 3.0 * 3.5);
    let request = OffsetFacesRequest::new(block, vec![(faces[0].clone(), 1.0)]);
    let moved = edit!(bench, offset_faces, request);
    assert_close(
        bench.volume(&moved.created().expect("offset").bodies()[0]),
        80.0,
    );
}

fn transform_pattern() {
    let mut bench = Bench::new();
    let plate = bench.drilled_plate();
    let volume = bench.volume(&plate);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let far = Point3::new(20.0, 0.0, 0.0);
    let copy = edit!(
        bench,
        copy_body_rigid,
        CopyBodyRequest::new(plate.clone(), at(0.0, 0.0, 9.0))
    )
    .body();
    let mirrored = edit!(
        bench,
        mirror_body,
        MirrorBodyRequest::new(plate.clone(), far, x)
    );
    let scaled = edit!(
        bench,
        scale_body,
        ScaleBodyRequest::new(plate.clone(), far, 2.0)
    );
    let row = edit!(
        bench,
        pattern_body_linear,
        LinearPatternRequest::new(plate.clone(), x, 10.0, 3)
    );
    let ring = edit!(
        bench,
        pattern_body_circular,
        CircularPatternRequest::new(plate, far, z, 1.0, 3)
    );
    bench.check(&copy);
    assert_close(bench.volume(&copy), volume);
    assert_close(bench.volume(&mirrored.body().unwrap()), volume);
    assert_close(bench.volume(&scaled.body().unwrap()), 8.0 * volume);
    assert_eq!([row.bodies().len(), ring.bodies().len()], [2, 2]);
}

fn inquiry() {
    let mut bench = Bench::new();
    let plate = bench.drilled_plate();
    let bounds = read!(bench, body_bounds, BodyBoundsRequest::new(plate.clone()));
    assert_close(bounds.bounds().expect("bounded").extents().x, 8.0);
    let section = read!(
        bench,
        section_body,
        PlaneSectionRequest::new(plate.clone(), at(0.0, 0.0, 0.5))
    );
    assert_eq!(section.section().expect("cut").regions().len(), 1);
    read!(bench, body_properties, BodyPropertiesRequest::new(plate));
    let left = bench.block(Frame::world(), [4.0, 4.0, 4.0]);
    let right = bench.block(at(1.0, 1.0, 1.0), [4.0, 4.0, 4.0]);
    let graph = read!(
        bench,
        section_bodies,
        SectionBodiesRequest::new(left, right)
    );
    assert!(!graph.edges().is_empty());
}

fn step_round_trip() {
    let mut bench = Bench::new();
    let plate = bench.drilled_plate();
    let exported = read!(bench, export_step, ExportStepRequest::new(vec![plate]));
    let exported = exported.written().expect("STEP is written");
    let imported = edit!(bench, import_step, ImportStepRequest::new(exported.bytes()));
    let body = &imported.imported().expect("STEP is read").bodies()[0];
    bench.check(body);
    assert_close(bench.volume(body), 48.0 - core::f64::consts::PI);
}

fn xt_round_trip() {
    let mut bench = Bench::new();
    let plate = bench.drilled_plate();
    let exported = read!(bench, export_xt, ExportXtRequest::new(plate));
    let imported = edit!(bench, import_xt, ImportXtRequest::new(exported.bytes()));
    let body = &imported.bodies()[0];
    bench.check(body);
    assert_close(bench.volume(body), 48.0 - core::f64::consts::PI);
}

/// Subtract crossing cylinders, then section, check, copy, measure and
/// exchange the result.
fn skew(radii: [f64; 2], spans: [[f64; 2]; 2], bodies: usize) {
    let mut bench = Bench::new();
    let world = Frame::world();
    let first = bench.cylinder(
        at(0.0, 0.0, spans[0][0]),
        radii[0],
        spans[0][1] - spans[0][0],
    );
    let across = Frame::new(Point3::new(spans[1][0], 0.0, 0.0), world.x(), world.y()).unwrap();
    let second = bench.cylinder(across, radii[1], spans[1][1] - spans[1][0]);
    let request = SectionBodiesRequest::new(first.clone(), second.clone());
    let graph = read!(bench, section_bodies, request);
    assert_eq!(graph.completion(), crate::SectionCompletion::Complete);
    let result = bench.boolean(
        BooleanOperation::Subtract,
        [&first, &second],
        BooleanStrategy::Certified,
    );
    assert_eq!(result.len(), bodies);
    let placement = Frame::new(
        Point3::new(-3.25, 2.0, 1.125),
        Vec3::new(0.48, 0.64, 0.6),
        Vec3::new(0.8, -0.6, 0.0),
    )
    .unwrap();
    let request = CopyBodyRequest::new(result[0].clone(), placement);
    let copy = edit!(bench, copy_body_rigid, request).body();
    bench.check(&copy);
    read!(bench, body_properties, BodyPropertiesRequest::new(copy));
    let exported = read!(bench, export_xt, ExportXtRequest::new(result[0].clone()));
    let imported = edit!(bench, import_xt, ImportXtRequest::new(exported.bytes()));
    bench.check(&imported.bodies()[0]);
}

fn skew_lobe() {
    skew([1.0, 2.0], [[1.8, 1.9], [-1.25, 1.25]], 2);
}

fn skew_corner() {
    skew([13.0, 20.0], [[16.0, 17.0], [-14.0, 5.0]], 1);
}

/// Inline because `scripts/legacy_api_contract.py` recognises test code by an
/// inline `#[cfg(test)]` module, and the facade method shares its name with
/// the closed `ktopo` wrapper.
#[cfg(test)]
mod mesh {
    use super::*;

    pub(super) fn tessellation() {
        let mut bench = Bench::new();
        let plate = bench.drilled_plate();
        let options = TessOptions {
            chord_tol: 1.0e-2,
            max_edge_len: None,
        };
        let settings = OperationSettings::new()
            .with_budget_overrides(BodyTessellationBudgetProfile::bounded_v1());
        let request = TessellateBodyRequest::new(plate, options).with_settings(settings);
        let mesh = read!(bench, tessellate_body, request);
        assert!((mesh.enclosed_volume() - (48.0 - core::f64::consts::PI)).abs() < 0.1);
    }
}
