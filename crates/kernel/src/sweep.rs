//! Sweep of a planar region along a path of lines and circular arcs.
//!
//! The path starts at the placement frame's origin heading along its `z`
//! axis; each segment continues tangentially from the previous one. A
//! line carries the region straight on; an arc turns it about an axis in
//! the region's current plane. The boundary is built in the neutral
//! modeling layer as one solid, lowered into topology, and Fast-checked
//! before it becomes visible; a request that cannot be built is a typed
//! refusal value and commits nothing.

use kcore::operation::OperationScope;
use kgraph::{EvalBudgetProfile, EvalLimits};
use kmodel::build::{self, BuildError, PathPiece, Profile, ProfileSegment};

use crate::operation::{BodyCreated, ChangeJournal, OperationOutcome, OperationSettings};
use crate::{
    BodyId, Error, Frame, PartEdit, PlanarRegion, Point2, RegionFaultKind, RegionSegment, Result,
};

/// One segment of a sweep path, continuing tangentially from the previous
/// segment (the first starts at the frame origin heading along frame `z`).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SweepPathSegment {
    /// Straight run along the current heading.
    Line {
        /// Positive length.
        length: f64,
    },
    /// Circular arc bending toward a direction in the region's current
    /// plane.
    Arc {
        /// Positive radius of the path arc.
        radius: f64,
        /// Positive turned angle in radians, below a full turn.
        angle: f64,
        /// Direction from the path to the arc's centre, in the region's
        /// current `(x, y)` coordinates; any finite non-zero length.
        toward: Point2,
    },
}

/// Typed request to sweep a planar line/arc/circle region along a path.
///
/// The region lies in the frame's `(x, y)` plane. Lines of the path sweep
/// planes and cylinders; arcs sweep planes, cylinders, cones, spheres and
/// tori. Faces of consecutive segments on one surface are one face; the
/// two ends are planar caps, and a path returning to its start with the
/// start frame closes the solid with no cap.
#[derive(Debug, Clone, PartialEq)]
pub struct SweepRegionRequest {
    frame: Frame,
    region: PlanarRegion,
    path: Vec<SweepPathSegment>,
    settings: OperationSettings,
}

impl SweepRegionRequest {
    /// Construct a request using default operation settings.
    pub fn new(frame: Frame, region: PlanarRegion, path: Vec<SweepPathSegment>) -> Self {
        Self {
            frame,
            region,
            path,
            settings: OperationSettings::default(),
        }
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Placement frame.
    pub const fn frame(&self) -> Frame {
        self.frame
    }

    /// Swept region.
    pub const fn region(&self) -> &PlanarRegion {
        &self.region
    }

    /// Sweep path.
    pub fn path(&self) -> &[SweepPathSegment] {
        &self.path
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// Rule a sweep path violated.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SweepPathFaultKind {
    /// The path has no segment.
    Empty,
    /// A length, radius, angle, or direction is not finite.
    NonFinite,
    /// A length, radius, or angle is not positive, or a direction is zero.
    Degenerate,
    /// An arc, alone or merged with the arcs about the same axis it
    /// continues, turns a full turn or more.
    FullTurn,
}

/// Why a well-formed sweep request built nothing.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SweepRefusal {
    /// The region violates a construction rule; loop `0` is the outer loop
    /// and `1 + k` hole `k`, and segments index the first named loop.
    InvalidRegion {
        /// Violated rule.
        kind: RegionFaultKind,
        /// Offending loops, when the rule names any.
        loops: [Option<usize>; 2],
        /// Offending segments, when the rule names any.
        segments: [Option<usize>; 2],
    },
    /// The path violates a construction rule.
    InvalidPath {
        /// Violated rule.
        kind: SweepPathFaultKind,
        /// Offending path segment, when the rule names one.
        segment: Option<usize>,
    },
    /// The region reaches or crosses the axis of a path arc: the arc's
    /// radius is too small for the region.
    RegionReachesAxis {
        /// Offending path segment.
        segment: usize,
    },
    /// Two path segments certifiably sweep overlapping volume.
    SelfIntersection {
        /// First path segment.
        first: usize,
        /// Second path segment.
        second: usize,
    },
    /// The path returns to its start without matching the start frame.
    ClosureMismatch,
    /// The boundary could not be assembled or lowered into checked
    /// topology.
    AssemblyRejected,
    /// The assembled candidate failed Fast validation and was rolled back.
    CandidateTopologyInvalid {
        /// Proven topology fault count.
        fault_count: usize,
    },
}

/// Complete value outcome of a sweep.
#[derive(Debug)]
#[non_exhaustive]
pub enum SweepOutcome {
    /// One solid was committed.
    Created(BodyCreated),
    /// Nothing was committed; the reason is explicit.
    Refused(SweepRefusal),
}

impl SweepOutcome {
    /// Created body, when the sweep succeeded.
    pub fn body(&self) -> Option<BodyId> {
        match self {
            Self::Created(created) => Some(created.body()),
            Self::Refused(_) => None,
        }
    }

    /// Committed result, absent after a refusal.
    pub fn into_created(self) -> Option<BodyCreated> {
        match self {
            Self::Created(created) => Some(created),
            Self::Refused(_) => None,
        }
    }

    /// Refusal, absent after success.
    pub const fn refusal(&self) -> Option<&SweepRefusal> {
        match self {
            Self::Created(_) => None,
            Self::Refused(refusal) => Some(refusal),
        }
    }
}

fn lower_region(region: &PlanarRegion) -> Profile {
    let lower_loop = |segments: &[RegionSegment]| {
        segments
            .iter()
            .map(|segment| match *segment {
                RegionSegment::Line { to } => ProfileSegment::Line { to },
                RegionSegment::Arc { to, center, ccw } => ProfileSegment::Arc { to, center, ccw },
                RegionSegment::Circle { center, radius } => {
                    ProfileSegment::Circle { center, radius }
                }
            })
            .collect()
    };
    Profile {
        outer: lower_loop(region.outer()),
        holes: region.holes().iter().map(|hole| lower_loop(hole)).collect(),
    }
}

fn lower_path(path: &[SweepPathSegment]) -> Vec<PathPiece> {
    path.iter()
        .map(|segment| match *segment {
            SweepPathSegment::Line { length } => PathPiece::Line { length },
            SweepPathSegment::Arc {
                radius,
                angle,
                toward,
            } => PathPiece::Arc {
                radius,
                angle,
                toward,
            },
        })
        .collect()
}

fn refusal_of(error: BuildError) -> SweepRefusal {
    use RegionFaultKind as Kind;
    let region = |kind, loops: [Option<usize>; 2], segments: [Option<usize>; 2]| {
        SweepRefusal::InvalidRegion {
            kind,
            loops,
            segments,
        }
    };
    let in_loop = |kind, loop_index: usize| region(kind, [Some(loop_index), None], [None; 2]);
    let at = |kind, loop_index: usize, segment: usize| {
        region(kind, [Some(loop_index), None], [Some(segment), None])
    };
    let path = |kind, segment: Option<usize>| SweepRefusal::InvalidPath { kind, segment };
    match error {
        BuildError::InvalidFrame => region(Kind::InvalidFrame, [None; 2], [None; 2]),
        BuildError::InvalidDimension(_) => region(Kind::InvalidDimension, [None; 2], [None; 2]),
        BuildError::EmptyLoop { loop_index } => in_loop(Kind::EmptyLoop, loop_index),
        BuildError::TooFewSegments { loop_index } => in_loop(Kind::TooFewSegments, loop_index),
        BuildError::NonFinite {
            loop_index,
            segment,
        } => at(Kind::NonFinite, loop_index, segment),
        BuildError::CircleNotAlone {
            loop_index,
            segment,
        } => at(Kind::CircleNotAlone, loop_index, segment),
        BuildError::DegenerateSegment {
            loop_index,
            segment,
        } => at(Kind::DegenerateSegment, loop_index, segment),
        BuildError::ArcRadiusMismatch {
            loop_index,
            segment,
        } => at(Kind::ArcRadiusMismatch, loop_index, segment),
        BuildError::CollinearJoin {
            loop_index,
            segment,
        } => at(Kind::CollinearJoin, loop_index, segment),
        BuildError::DegenerateLoop { loop_index } => in_loop(Kind::DegenerateLoop, loop_index),
        BuildError::SelfIntersection {
            loop_index,
            first,
            second,
        } => region(
            Kind::SelfIntersection,
            [Some(loop_index), None],
            [Some(first), Some(second)],
        ),
        BuildError::LoopsIntersect {
            first_loop,
            second_loop,
        } => region(
            Kind::LoopsIntersect,
            [Some(first_loop), Some(second_loop)],
            [None; 2],
        ),
        BuildError::HoleOutsideOuter { hole } => in_loop(Kind::HoleOutsideOuter, 1 + hole),
        BuildError::NestedHoles { first, second } => region(
            Kind::NestedHoles,
            [Some(1 + first), Some(1 + second)],
            [None; 2],
        ),
        BuildError::SpindleTorus { loop_index } => in_loop(Kind::SpindleTorus, loop_index),
        BuildError::CrossesAxis => region(Kind::CrossesAxis, [None; 2], [None; 2]),
        BuildError::AxisContact { loop_index } => in_loop(Kind::AxisContact, loop_index),
        BuildError::ConeApex { loop_index } => in_loop(Kind::ConeApex, loop_index),
        BuildError::EmptyPath => path(SweepPathFaultKind::Empty, None),
        BuildError::PathNonFinite { piece } => path(SweepPathFaultKind::NonFinite, Some(piece)),
        BuildError::DegeneratePathPiece { piece } => {
            path(SweepPathFaultKind::Degenerate, Some(piece))
        }
        BuildError::FullTurnArc { piece } => path(SweepPathFaultKind::FullTurn, Some(piece)),
        BuildError::ProfileReachesAxis { piece } => {
            SweepRefusal::RegionReachesAxis { segment: piece }
        }
        BuildError::SweepSelfIntersection { first, second } => {
            SweepRefusal::SelfIntersection { first, second }
        }
        BuildError::ClosureMismatch => SweepRefusal::ClosureMismatch,
        _ => SweepRefusal::AssemblyRejected,
    }
}

impl PartEdit<'_> {
    /// Sweep a planar line/arc/circle region along a path of lines and
    /// circular arcs into one checked solid.
    ///
    /// The candidate is Fast-checked and committed atomically; an invalid
    /// region or path, a certified self-intersection, an assembly
    /// rejection, or a Fast fault is returned as a refusal value and leaves
    /// the part unchanged. The journal records the created topology.
    pub fn sweep_region(
        &mut self,
        request: SweepRegionRequest,
    ) -> Result<OperationOutcome<SweepOutcome>> {
        let SweepRegionRequest {
            frame,
            region,
            path,
            settings,
        } = request;
        let tolerances = settings.tolerances();
        let context = settings.context(self.policy)?.with_family_budget_defaults(
            crate::lower::general_budget_defaults(&EvalBudgetProfile::v1_defaults()),
        );
        EvalLimits::from_budget_plan(&context.effective_budget())?;
        let mut scope = OperationScope::new(&context);
        let part = self.id.clone();
        let result = (|| -> kcore::error::Result<SweepOutcome> {
            let brep =
                match build::sweep_profile(&frame, &lower_region(&region), &lower_path(&path)) {
                    Ok(brep) => brep,
                    Err(error) => return Ok(SweepOutcome::Refused(refusal_of(error))),
                };
            let mut transaction = self.state.store.transaction()?;
            let Ok(bodies) = kmodel::materialize::materialize(&mut transaction, &brep, tolerances)
            else {
                transaction.rollback()?;
                return Ok(SweepOutcome::Refused(SweepRefusal::AssemblyRejected));
            };
            let [body] = bodies[..] else {
                transaction.rollback()?;
                return Ok(SweepOutcome::Refused(SweepRefusal::AssemblyRejected));
            };
            match transaction.commit_checked_in_scope(&[body], &mut scope, 0) {
                Ok(journal) => Ok(SweepOutcome::Created(BodyCreated::new(
                    BodyId::new(part.clone(), body),
                    ChangeJournal::from_raw(part.clone(), journal),
                ))),
                Err(kcore::error::Error::TopologyCheckFailed { fault_count }) => Ok(
                    SweepOutcome::Refused(SweepRefusal::CandidateTopologyInvalid { fault_count }),
                ),
                Err(error) => Err(error),
            }
        })()
        .map_err(Error::from);
        Ok(scope.finish_typed(result))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        CheckBodyRequest, CheckLevel, CheckOutcome, ExportStepRequest, ImportStepRequest, Kernel,
        MeasureBodyRequest, PartId, Point3, Session, Vec3,
    };

    const PI: f64 = core::f64::consts::PI;

    fn point(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    fn line(length: f64) -> SweepPathSegment {
        SweepPathSegment::Line { length }
    }

    fn arc(radius: f64, angle: f64, toward: Point2) -> SweepPathSegment {
        SweepPathSegment::Arc {
            radius,
            angle,
            toward,
        }
    }

    fn sweep(
        session: &mut Session,
        part: &PartId,
        frame: Frame,
        region: PlanarRegion,
        path: Vec<SweepPathSegment>,
    ) -> SweepOutcome {
        session
            .edit_part(part.clone())
            .unwrap()
            .sweep_region(SweepRegionRequest::new(frame, region, path))
            .unwrap()
            .into_result()
            .unwrap()
    }

    fn measure(session: &Session, part: &PartId, body: &BodyId) -> (f64, f64, Point3) {
        let outcome = session
            .part(part.clone())
            .unwrap()
            .measure_body(MeasureBodyRequest::new(body.clone()))
            .unwrap()
            .into_result()
            .unwrap();
        let measure = outcome
            .measure()
            .unwrap_or_else(|| panic!("{:?}", outcome.refusal()));
        (
            measure.volume(),
            measure.surface_area(),
            measure.centroid().unwrap(),
        )
    }

    /// An elbow pipe in a tilted frame and a closed racetrack ring, both
    /// against Pappus closed forms; Fast-valid; through STEP and back with
    /// equal measures.
    #[test]
    fn regions_sweep_along_open_and_closed_paths_to_pappus_measures() {
        let tilted = Frame::new(
            Point3::new(3.0, -1.2, 2.5),
            Vec3::new(0.36, 0.48, 0.8),
            Vec3::new(0.8, -0.6, 0.0),
        )
        .unwrap();
        let mut session = Kernel::new().create_session();
        let part = session.create_part();

        // Elbow: a tube section (r 0.4, bore 0.25) off-centre at c, a
        // straight, a quarter bend of radius 1 toward +y, a straight.
        let (c, outer, inner, bend) = ((0.05, -0.1), 0.4, 0.25, 1.0);
        let tube =
            PlanarRegion::circle(point(c.0, c.1), outer).with_circle_hole(point(c.0, c.1), inner);
        let elbow = sweep(
            &mut session,
            &part,
            tilted,
            tube,
            vec![line(1.0), arc(bend, 0.5 * PI, point(0.0, 2.0)), line(0.6)],
        );
        let elbow = elbow
            .body()
            .unwrap_or_else(|| panic!("elbow refused: {:?}", elbow.refusal()));
        let area = PI * (outer * outer - inner * inner);
        let rim = 2.0 * PI * (outer + inner);
        // The section's centroid sits at c.y toward the bend's centre.
        let mean = bend - c.1;
        let volume = area * (1.6 + 0.5 * PI * mean);
        let surface = rim * (1.6 + 0.5 * PI * mean) + 2.0 * area;

        // Racetrack ring: a disc (r 0.3) at (0.1, 0.05), two straights of
        // 2 and two half turns of radius 1, in the world frame.
        let ring = sweep(
            &mut session,
            &part,
            Frame::world(),
            PlanarRegion::circle(point(0.1, 0.05), 0.3),
            vec![
                line(2.0),
                arc(1.0, PI, point(1.0, 0.0)),
                line(2.0),
                arc(1.0, PI, point(1.0, 0.0)),
            ],
        );
        let ring = ring
            .body()
            .unwrap_or_else(|| panic!("ring refused: {:?}", ring.refusal()));
        let disc = PI * 0.09;
        // Both half turns carry the centroid at 1 - 0.1 from their axes.
        let ring_volume = disc * (4.0 + 2.0 * PI * 0.9);
        let ring_area = 2.0 * PI * 0.3 * (4.0 + 2.0 * PI * 0.9);
        // Symmetric under the half turn about the path's centre line.
        let ring_centroid = Point3::new(1.0, 0.05, 1.0);

        let close = |a: f64, b: f64| (a - b).abs() <= 1e-10 * b.abs();
        let (v, a, _) = measure(&session, &part, &elbow);
        assert!(close(v, volume), "elbow volume {v} vs {volume}");
        assert!(close(a, surface), "elbow area {a} vs {surface}");
        let (v, a, centroid) = measure(&session, &part, &ring);
        assert!(close(v, ring_volume), "ring volume {v} vs {ring_volume}");
        assert!(close(a, ring_area), "ring area {a} vs {ring_area}");
        assert!((centroid - ring_centroid).norm() <= 1e-10, "{centroid:?}");

        let view = session.part(part.clone()).unwrap();
        for (body, faces) in [(&elbow, 8), (&ring, 4)] {
            assert_eq!(
                view.body(body.clone()).unwrap().faces().unwrap().count(),
                faces
            );
            let fast = view
                .check_body(CheckBodyRequest::new(body.clone(), CheckLevel::Fast))
                .unwrap()
                .into_result()
                .unwrap();
            assert_eq!(fast.outcome(), CheckOutcome::Valid);
        }

        let bodies = vec![elbow, ring];
        let exported = view
            .export_step(ExportStepRequest::new(bodies.clone()))
            .unwrap()
            .into_result()
            .unwrap();
        let text = exported
            .written()
            .unwrap_or_else(|| panic!("export refused: {:?}", exported.refusal()))
            .text()
            .to_owned();
        let target = session.create_part();
        let imported = session
            .edit_part(target.clone())
            .unwrap()
            .import_step(ImportStepRequest::new(text.as_bytes()))
            .unwrap()
            .into_result()
            .unwrap();
        let copies = imported
            .imported()
            .unwrap_or_else(|| panic!("import refused: {:?}", imported.refusal()))
            .bodies()
            .to_vec();
        assert_eq!(copies.len(), 2);
        for (original, copy) in bodies.iter().zip(&copies) {
            let (v0, a0, c0) = measure(&session, &part, original);
            let (v1, a1, c1) = measure(&session, &target, copy);
            assert!((v1 - v0).abs() <= 1e-9 * v0, "{v1} vs {v0}");
            assert!((a1 - a0).abs() <= 1e-9 * a0, "{a1} vs {a0}");
            assert!(
                (c1 - c0).norm() <= 1e-9 * (1.0 + c0.norm()),
                "{c1:?} vs {c0:?}"
            );
        }
    }

    /// Harder sweeps through the whole facade: Fast-valid, and through
    /// STEP and back with equal measures (the kmodel tests hold their
    /// Pappus measures).
    #[test]
    fn swept_solids_are_fast_valid_and_round_trip_through_step() {
        let tilted = Frame::new(
            Point3::new(3.0, -1.2, 2.5),
            Vec3::new(0.36, 0.48, 0.8),
            Vec3::new(0.8, -0.6, 0.0),
        )
        .unwrap();
        let l_shape = PlanarRegion::polygon(&[
            point(-0.25, -0.15),
            point(0.35, -0.15),
            point(0.35, 0.05),
            point(-0.05, 0.05),
            point(-0.05, 0.35),
            point(-0.25, 0.35),
        ]);
        let stadium = PlanarRegion::new(vec![
            RegionSegment::Line {
                to: point(0.35, -0.2),
            },
            RegionSegment::Arc {
                to: point(0.35, 0.1),
                center: point(0.35, -0.05),
                ccw: true,
            },
            RegionSegment::Line {
                to: point(-0.15, 0.1),
            },
            RegionSegment::Arc {
                to: point(-0.15, -0.2),
                center: point(-0.15, -0.05),
                ccw: true,
            },
        ]);
        let racetrack = vec![
            line(2.0),
            arc(1.0, PI, point(1.0, 0.0)),
            line(2.0),
            arc(1.0, PI, point(1.0, 0.0)),
        ];
        let s_bend = vec![
            line(1.0),
            arc(1.2, 0.5 * PI, point(1.0, 0.0)),
            arc(1.5, PI / 3.0, point(-1.0, 0.0)),
            line(0.8),
        ];
        let spatial = vec![
            line(0.5),
            arc(1.2, 0.5 * PI, point(1.0, 0.0)),
            line(0.4),
            arc(1.0, 1.0, point(0.0, 1.0)),
            arc(1.4, 0.8, point(-0.6, 0.8)),
            line(0.7),
        ];
        // Region, path, faces.
        let cases: [(&str, PlanarRegion, Vec<SweepPathSegment>, usize); 4] = [
            ("L racetrack", l_shape.clone(), racetrack, 15),
            ("stadium S-bend", stadium.clone(), s_bend, 12),
            ("L in space", l_shape, spatial.clone(), 29),
            ("stadium in space", stadium, spatial, 22),
        ];
        for (name, region, path, faces) in cases {
            for frame in [Frame::world(), tilted] {
                let mut session = Kernel::new().create_session();
                let part = session.create_part();
                let outcome = sweep(&mut session, &part, frame, region.clone(), path.clone());
                let body = outcome
                    .body()
                    .unwrap_or_else(|| panic!("{name} refused: {:?}", outcome.refusal()));
                let view = session.part(part.clone()).unwrap();
                assert_eq!(
                    view.body(body.clone()).unwrap().faces().unwrap().count(),
                    faces,
                    "{name}"
                );
                let fast = view
                    .check_body(CheckBodyRequest::new(body.clone(), CheckLevel::Fast))
                    .unwrap()
                    .into_result()
                    .unwrap();
                assert_eq!(fast.outcome(), CheckOutcome::Valid, "{name}");
                let exported = view
                    .export_step(ExportStepRequest::new(vec![body.clone()]))
                    .unwrap()
                    .into_result()
                    .unwrap();
                let text = exported
                    .written()
                    .unwrap_or_else(|| panic!("{name}: export refused: {:?}", exported.refusal()))
                    .text()
                    .to_owned();
                let target = session.create_part();
                let imported = session
                    .edit_part(target.clone())
                    .unwrap()
                    .import_step(ImportStepRequest::new(text.as_bytes()))
                    .unwrap()
                    .into_result()
                    .unwrap();
                let copies = imported
                    .imported()
                    .unwrap_or_else(|| panic!("{name}: import refused: {:?}", imported.refusal()))
                    .bodies()
                    .to_vec();
                let (v0, a0, c0) = measure(&session, &part, &body);
                let (v1, a1, c1) = measure(&session, &target, &copies[0]);
                assert!((v1 - v0).abs() <= 1e-9 * v0, "{name}: {v1} vs {v0}");
                assert!((a1 - a0).abs() <= 1e-9 * a0, "{name}: {a1} vs {a0}");
                assert!((c1 - c0).norm() <= 1e-9 * (1.0 + c0.norm()), "{name}");
            }
        }
    }

    #[test]
    fn sweeps_that_cannot_be_built_are_refused_with_the_rule() {
        let mut session = Kernel::new().create_session();
        let part = session.create_part();
        let disc = || PlanarRegion::circle(point(0.0, 0.0), 0.3);
        let cases: [(PlanarRegion, Vec<SweepPathSegment>, SweepRefusal); 8] = [
            (
                PlanarRegion::new(Vec::new()),
                vec![line(1.0)],
                SweepRefusal::InvalidRegion {
                    kind: RegionFaultKind::EmptyLoop,
                    loops: [Some(0), None],
                    segments: [None; 2],
                },
            ),
            (
                disc(),
                Vec::new(),
                SweepRefusal::InvalidPath {
                    kind: SweepPathFaultKind::Empty,
                    segment: None,
                },
            ),
            (
                disc(),
                vec![line(1.0), arc(f64::NAN, 1.0, point(1.0, 0.0))],
                SweepRefusal::InvalidPath {
                    kind: SweepPathFaultKind::NonFinite,
                    segment: Some(1),
                },
            ),
            (
                disc(),
                vec![arc(1.0, 1.0, point(0.0, 0.0))],
                SweepRefusal::InvalidPath {
                    kind: SweepPathFaultKind::Degenerate,
                    segment: Some(0),
                },
            ),
            (
                disc(),
                vec![
                    arc(1.0, 4.0, point(1.0, 0.0)),
                    arc(1.0, 3.0, point(1.0, 0.0)),
                ],
                SweepRefusal::InvalidPath {
                    kind: SweepPathFaultKind::FullTurn,
                    segment: Some(1),
                },
            ),
            (
                disc(),
                vec![line(1.0), arc(0.3, 1.0, point(0.0, -1.0))],
                SweepRefusal::RegionReachesAxis { segment: 1 },
            ),
            (
                disc(),
                vec![line(2.0), arc(1.0, 1.5 * PI, point(1.0, 0.0)), line(3.0)],
                SweepRefusal::SelfIntersection {
                    first: 0,
                    second: 2,
                },
            ),
            (
                disc(),
                vec![line(1.0), arc(1.0, 1.5 * PI, point(1.0, 0.0)), line(1.0)],
                SweepRefusal::ClosureMismatch,
            ),
        ];
        for (region, path, expected) in cases {
            let outcome = sweep(&mut session, &part, Frame::world(), region, path);
            assert_eq!(outcome.refusal(), Some(&expected));
        }
        assert_eq!(session.part(part).unwrap().bodies().count(), 0);
    }

    /// Pinned STEP writer gap, to flip: a ring shared by a torus band and
    /// a cylinder band whose circle frame is turned over and has its
    /// parameter origin off the torus's outer equator (an equally valid
    /// neutral form; circle frames carry no topological meaning) is refused
    /// by the writer. This is the frame `revolve_profile` gives its end
    /// cap; the sweep re-frames every cross-section ring along the path, so
    /// it never builds this. When fixed, assert the round-trip volume.
    #[test]
    fn a_turned_over_junction_ring_is_refused_by_the_step_writer() {
        use kmodel::brep::{BrepCurve, EdgeSpan};
        let tube = Profile {
            outer: vec![ProfileSegment::Circle {
                center: Point2::new(0.05, -0.1),
                radius: 0.4,
            }],
            holes: vec![vec![ProfileSegment::Circle {
                center: Point2::new(0.05, -0.1),
                radius: 0.25,
            }]],
        };
        // Up 1, a quarter bend toward +y about the line y = 1, z = 1, then
        // 0.6 along +y: the bend ends in the plane y = 1.
        let path = [
            PathPiece::Line { length: 1.0 },
            PathPiece::Arc {
                radius: 1.0,
                angle: 0.5 * PI,
                toward: Point2::new(0.0, 1.0),
            },
            PathPiece::Line { length: 0.6 },
        ];
        let options = kstep::WriteOptions::default();
        let mut brep = build::sweep_profile(&Frame::world(), &tube, &path).unwrap();
        let volume = kmodel::measure::volume(&brep).unwrap();
        let text = kstep::write_step(&brep, &options).unwrap();
        let read = kstep::read_step(&text, &kstep::ReadOptions::default()).unwrap();
        let back = kmodel::measure::volume(&read.solids[0].brep).unwrap();
        assert!((back - volume).abs() <= 1e-9 * volume);

        let mut turned = 0;
        for index in 0..brep.edges.len() {
            let edge = brep.edges[index].clone();
            let BrepCurve::Circle(circle) = brep.curves[edge.curve.0] else {
                continue;
            };
            if edge.span != EdgeSpan::Ring || (circle.frame().origin().y - 1.0).abs() > 1e-9 {
                continue;
            }
            turned += 1;
            let frame = Frame::new(
                circle.frame().origin(),
                -circle.frame().z(),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap();
            brep.curves[edge.curve.0] =
                BrepCurve::Circle(kgeom::curve::Circle::new(frame, circle.radius()).unwrap());
            for face in &mut brep.faces {
                for edge_use in face.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                    if edge_use.edge.0 == index {
                        edge_use.sense = edge_use.sense.flipped();
                    }
                }
            }
        }
        assert_eq!(turned, 2);
        kmodel::check::check_brep(&brep, crate::Tolerances::default()).unwrap();
        assert!((kmodel::measure::volume(&brep).unwrap() - volume).abs() <= 1e-12 * volume);
        assert!(matches!(
            kstep::write_step(&brep, &options),
            Err(kstep::StepWriteError::PeriodicFace { .. })
        ));
    }
}
