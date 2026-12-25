//! What random parameter values ran into in the kernel, by its public API
//! alone. Each case fails with "builds now" when the kernel does it; then
//! the exception it stands for in `tests/robustness.rs` goes too.

use kernel::{
    BooleanBodiesRequest, BooleanOperation, BooleanOutcome, BooleanRefusal, BooleanResult,
    ExtrudeRegionRequest, Frame, GeneralBooleanRefusal, Kernel, PlanarRegion, Point2, Point3,
    RegionSegment, SolidOutcome,
};

/// An L-shaped plate and a round-ended rib along `y = 0.04` on it. The
/// plate's side `x = x`, which stops at `y = 0.02`, would pass the rib
/// `gap` beyond the end of its straight side if it went on.
fn rib_past_a_side(gap: f64) -> BooleanOutcome {
    let mut session = Kernel::new().create_session();
    let part = session.create_part();
    let mut edit = session.edit_part(part).expect("edit");
    let (x, r) = (0.057, 0.002);
    let plate = [
        (0.0, 0.0),
        (x, 0.0),
        (x, 0.02),
        (0.1, 0.02),
        (0.1, 0.06),
        (0.0, 0.06),
    ]
    .map(|(x, y)| Point2::new(x, y));
    let end = Point2::new(x - gap, 0.04);
    let path = [RegionSegment::Line { to: end }];
    let rib = PlanarRegion::stroke(Point2::new(0.02, 0.04), &path, r).expect("a band");
    let top = Frame::world().with_origin(Point3::new(0.0, 0.0, 0.01));
    let mut extrude = |frame, region, height| {
        let request = ExtrudeRegionRequest::new(frame, region, height);
        let outcome = edit.extrude_region(request).expect("runs").into_result();
        match outcome.expect("runs") {
            SolidOutcome::Created(created) => created.body(),
            other => panic!("not built: {other:?}"),
        }
    };
    let plate = extrude(Frame::world(), PlanarRegion::polygon(&plate), 0.01);
    let rib = extrude(top, rib[0].clone(), 0.01);
    let request = BooleanBodiesRequest::new(BooleanOperation::Unite, plate, rib)
        .with_strategy(kernel::BooleanStrategy::General);
    let outcome = edit.boolean_bodies(request).expect("runs").into_result();
    outcome.expect("runs")
}

#[test]
fn a_far_side_level_with_a_round_end_is_ambiguous() {
    for gap in [1e-3, -1e-3] {
        let outcome = rib_past_a_side(gap);
        assert!(
            matches!(outcome, BooleanOutcome::Success(BooleanResult::Created(_))),
            "{gap}: {outcome:?}"
        );
    }
    let outcome = rib_past_a_side(1e-5);
    assert!(
        matches!(
            outcome,
            BooleanOutcome::Refused(BooleanRefusal::General(
                GeneralBooleanRefusal::AmbiguousGeometry { .. }
            ))
        ),
        "builds now: {outcome:?}"
    );
}
