//! Face offsets and shelling through the neutral modeling layer.
//!
//! The source body is read into the neutral boundary form, its faces are
//! moved ([`kmodel::offset::offset_faces`]) or the solid is hollowed
//! ([`kmodel::offset::shell`], which subtracts an offset inner solid with
//! the general Boolean engine), and the result is lowered and committed as
//! a new body; the source stays live. Facade faces are matched to neutral
//! faces through the lineage extraction records. Full reports of the
//! result are returned as evidence and may be indeterminate; when a Full
//! proof exhausts the work budget the result rests on its Fast check.
//! Global self-intersection of an offset is not detected; see
//! [`kmodel::offset`].

use kcore::operation::OperationScope;
use kmodel::brep::{Brep, EdgeSpan, FaceIx};
use kmodel::offset::OffsetError;

use crate::error::EntityKind;
use crate::lower::Lowered;
use crate::operation::{
    BodyCheckReport, ChangeJournal, OperationOutcome, OperationSettings, adapt_transaction_check,
};
use crate::{BodyId, Error, FaceId, PartEdit, Point3, Result};

/// Which side of the boundary a shell's walls are added on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum ShellSide {
    /// Walls inside the boundary: the solid is hollowed.
    #[default]
    Inward,
    /// Walls outside the boundary: the solid itself becomes the cavity.
    Outward,
}

/// Typed request to move faces of a body along their outward normals.
#[derive(Debug, Clone, PartialEq)]
pub struct OffsetFacesRequest {
    body: BodyId,
    offsets: Vec<(FaceId, f64)>,
    settings: OperationSettings,
}

impl OffsetFacesRequest {
    /// Move each listed face of `body` by its signed outward distance.
    pub fn new(body: BodyId, offsets: Vec<(FaceId, f64)>) -> Self {
        Self {
            body,
            offsets,
            settings: OperationSettings::default(),
        }
    }

    /// Replace the contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Source body.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    /// Faces and their signed outward distances.
    pub fn offsets(&self) -> &[(FaceId, f64)] {
        &self.offsets
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// Typed request to hollow a body into walls of a given thickness.
#[derive(Debug, Clone, PartialEq)]
pub struct ShellBodyRequest {
    body: BodyId,
    open: Vec<FaceId>,
    thickness: f64,
    side: ShellSide,
    settings: OperationSettings,
}

impl ShellBodyRequest {
    /// Hollow `body` with walls of `thickness`, removing the `open` faces;
    /// no open face leaves a closed cavity.
    pub fn new(body: BodyId, open: Vec<FaceId>, thickness: f64) -> Self {
        Self {
            body,
            open,
            thickness,
            side: ShellSide::Inward,
            settings: OperationSettings::default(),
        }
    }

    /// Choose the side the walls are added on.
    pub fn with_side(mut self, side: ShellSide) -> Self {
        self.side = side;
        self
    }

    /// Replace the contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Source body.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    /// Faces removed from the walls.
    pub fn open(&self) -> &[FaceId] {
        &self.open
    }

    /// Wall thickness.
    pub const fn thickness(&self) -> f64 {
        self.thickness
    }

    /// Side of the boundary the walls are added on.
    pub const fn side(&self) -> ShellSide {
        self.side
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// Why an offset or shell built nothing.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ShellRefusal {
    /// The source body is not a solid the neutral form can hold.
    OutsideDomain,
    /// A listed face is not a face of the source body.
    FaceNotInBody {
        /// The face.
        face: FaceId,
    },
    /// A face is listed twice.
    DuplicateFace {
        /// The face.
        face: FaceId,
    },
    /// An offset is not finite, or the thickness is not positive and finite.
    InvalidDistance,
    /// Every face is open: no wall would remain.
    NothingLeft,
    /// A face's carrier vanishes (a radius reaches zero).
    SurfaceCollapses {
        /// The face.
        face: FaceId,
    },
    /// An edge's length or arc vanishes.
    EdgeCollapses {
        /// A point on the source edge.
        at: Point3,
    },
    /// An edge's ends overtake each other.
    EdgeReverses {
        /// A point on the source edge.
        at: Point3,
    },
    /// The faces of a tangent junction move by different distances.
    UnequalTangentOffsets {
        /// A point on the tangent edge.
        at: Point3,
    },
    /// Moved faces meet in a curve outside lines, circles and ellipses.
    NonRepresentableMeeting {
        /// A point on the source edge.
        at: Point3,
    },
    /// The moved faces of an edge no longer meet.
    FacesNoLongerMeet {
        /// A point on the source edge.
        at: Point3,
    },
    /// The moved faces around a vertex no longer pass through one point.
    VertexUnresolved {
        /// The source vertex position.
        at: Point3,
    },
    /// A face's loops reversed, or the volume is no longer positive.
    Inverted,
    /// A guarded comparison landed in the guard band.
    AmbiguousGeometry {
        /// Point near the ambiguity.
        at: Point3,
    },
    /// The moved boundary violates the neutral-form conventions.
    InvalidResult,
    /// The general Boolean that hollows the solid refused.
    BooleanRefused,
    /// The result boundary could not be lowered into checked topology.
    LoweringRejected,
    /// The lowered candidate failed Fast validation and was rolled back.
    CandidateTopologyInvalid {
        /// Proven topology fault count.
        fault_count: usize,
    },
    /// Full checking proved a fault; nothing was committed.
    FullValidationRejected {
        /// Full reports of the rolled-back bodies.
        reports: Vec<BodyCheckReport>,
    },
}

/// Committed result bodies of an offset or shell.
#[derive(Debug)]
pub struct ShellCreated {
    bodies: Vec<BodyId>,
    journal: ChangeJournal,
    reports: Vec<BodyCheckReport>,
}

impl ShellCreated {
    /// Created bodies (one for an offset; a shell may fall into several).
    pub fn bodies(&self) -> &[BodyId] {
        &self.bodies
    }

    /// Atomic journal of the commit.
    pub const fn journal(&self) -> &ChangeJournal {
        &self.journal
    }

    /// Full reports in body order; empty when a Full proof exhausted its
    /// work budget and the bodies rest on their Fast check.
    pub fn reports(&self) -> &[BodyCheckReport] {
        &self.reports
    }
}

/// Complete value outcome of an offset or shell.
#[derive(Debug)]
#[non_exhaustive]
pub enum ShellOutcome {
    /// The result was committed as new bodies.
    Created(ShellCreated),
    /// Nothing was committed; the reason is explicit.
    Refused(ShellRefusal),
}

impl ShellOutcome {
    /// Committed result, absent after a refusal.
    pub const fn created(&self) -> Option<&ShellCreated> {
        match self {
            Self::Created(created) => Some(created),
            Self::Refused(_) => None,
        }
    }

    /// Refusal, absent after success.
    pub const fn refusal(&self) -> Option<&ShellRefusal> {
        match self {
            Self::Created(_) => None,
            Self::Refused(refusal) => Some(refusal),
        }
    }
}

/// What a request asks of the neutral layer.
enum Edit {
    Offset(Vec<(FaceId, f64)>),
    Shell {
        open: Vec<FaceId>,
        thickness: f64,
        side: ShellSide,
    },
}

fn point(at: [f64; 3]) -> Point3 {
    Point3::new(at[0], at[1], at[2])
}

/// The facade refusal of a neutral-layer refusal, located on `source`.
fn refusal(edit: &PartEdit<'_>, source: &Brep, error: OffsetError) -> ShellRefusal {
    let face = |ix: FaceIx| {
        source
            .faces
            .get(ix.0)
            .and_then(|face| face.sources.first())
            .map(|&raw| FaceId::new(edit.id.clone(), raw))
    };
    let edge_point = |ix: kmodel::brep::EdgeIx| {
        let at = source.edges.get(ix.0).and_then(|edge| match edge.span {
            EdgeSpan::Bounded { vertices, .. } => source.vertices.get(vertices[0].0),
            EdgeSpan::Ring => None,
        });
        at.map_or(Point3::new(f64::NAN, f64::NAN, f64::NAN), |v| v.point)
    };
    match error {
        OffsetError::InvalidInput(_) => ShellRefusal::OutsideDomain,
        OffsetError::UnknownFace(_) => ShellRefusal::OutsideDomain,
        OffsetError::DuplicateFace(ix) => match face(ix) {
            Some(face) => ShellRefusal::DuplicateFace { face },
            None => ShellRefusal::OutsideDomain,
        },
        OffsetError::InvalidDistance(_) => ShellRefusal::InvalidDistance,
        OffsetError::NothingLeft => ShellRefusal::NothingLeft,
        OffsetError::SurfaceCollapses { face: ix } => match face(ix) {
            Some(face) => ShellRefusal::SurfaceCollapses { face },
            None => ShellRefusal::OutsideDomain,
        },
        OffsetError::EdgeCollapses { edge } => ShellRefusal::EdgeCollapses {
            at: edge_point(edge),
        },
        OffsetError::EdgeReverses { edge } => ShellRefusal::EdgeReverses {
            at: edge_point(edge),
        },
        OffsetError::UnequalTangentOffsets { edge } => ShellRefusal::UnequalTangentOffsets {
            at: edge_point(edge),
        },
        OffsetError::NonRepresentableMeeting { edge, .. } => {
            ShellRefusal::NonRepresentableMeeting {
                at: edge_point(edge),
            }
        }
        OffsetError::FacesNoLongerMeet { edge } => ShellRefusal::FacesNoLongerMeet {
            at: edge_point(edge),
        },
        OffsetError::VertexUnresolved { vertex } => ShellRefusal::VertexUnresolved {
            at: source
                .vertices
                .get(vertex.0)
                .map_or(Point3::new(f64::NAN, f64::NAN, f64::NAN), |v| v.point),
        },
        OffsetError::FaceInverted { .. } | OffsetError::VolumeNotPositive => ShellRefusal::Inverted,
        OffsetError::AmbiguousGeometry { at, .. } => {
            ShellRefusal::AmbiguousGeometry { at: point(at) }
        }
        OffsetError::Boolean(_) => ShellRefusal::BooleanRefused,
        _ => ShellRefusal::InvalidResult,
    }
}

/// The neutral face extracted from a store face of the body.
fn neutral_face(brep: &Brep, face: &FaceId) -> Option<FaceIx> {
    brep.faces
        .iter()
        .position(|candidate| candidate.sources[..] == [face.raw()])
        .map(FaceIx)
}

impl PartEdit<'_> {
    /// Move faces of a body along their outward normals into a new body.
    ///
    /// Unlisted faces stay; every affected edge and vertex is recomputed
    /// from the moved faces. The source body is left unchanged. Wrong-part
    /// and stale identities are errors; a face of another body, a
    /// vanishing or reversing face, edge or vertex, an unrepresentable
    /// meeting curve, unequal offsets across a tangent junction, and
    /// lowering or validation failures are refusal values.
    pub fn offset_faces(
        &mut self,
        request: OffsetFacesRequest,
    ) -> Result<OperationOutcome<ShellOutcome>> {
        let OffsetFacesRequest {
            body,
            offsets,
            settings,
        } = request;
        self.execute_shell(body, Edit::Offset(offsets), settings)
    }

    /// Hollow a body into walls of a given thickness as a new body.
    ///
    /// The open faces are removed; with none the cavity is closed. Inward
    /// walls subtract the solid offset inward from it; outward walls
    /// subtract the solid from its outward offset. The source body is left
    /// unchanged. Refusals are as for [`PartEdit::offset_faces`], plus a
    /// refusal of the general Boolean engine.
    pub fn shell_body(
        &mut self,
        request: ShellBodyRequest,
    ) -> Result<OperationOutcome<ShellOutcome>> {
        let ShellBodyRequest {
            body,
            open,
            thickness,
            side,
            settings,
        } = request;
        self.execute_shell(
            body,
            Edit::Shell {
                open,
                thickness,
                side,
            },
            settings,
        )
    }

    fn check_identity(&self, kind: EntityKind, part: &crate::PartId, exists: bool) -> Result<()> {
        if part != &self.id {
            return Err(Error::WrongPart {
                expected: self.id.clone(),
                actual: part.clone(),
            });
        }
        if exists {
            Ok(())
        } else {
            Err(Error::StaleEntity { kind })
        }
    }

    fn execute_shell(
        &mut self,
        body: BodyId,
        edit: Edit,
        settings: OperationSettings,
    ) -> Result<OperationOutcome<ShellOutcome>> {
        let exists = self.state.store.get(body.raw()).is_ok();
        self.check_identity(EntityKind::Body, body.part(), exists)?;
        let faces: Vec<&FaceId> = match &edit {
            Edit::Offset(offsets) => offsets.iter().map(|(face, _)| face).collect(),
            Edit::Shell { open, .. } => open.iter().collect(),
        };
        for face in faces {
            let exists = self.state.store.get(face.raw()).is_ok();
            self.check_identity(EntityKind::Face, face.part(), exists)?;
        }

        let tolerances = settings.tolerances();
        let context = settings.context(self.policy)?.with_family_budget_defaults(
            crate::lower::general_budget_defaults(&crate::BooleanBudgetProfile::v1_defaults()),
        );
        let mut scope = OperationScope::new(&context);
        let part = self.id.clone();
        let result = (|| -> Result<ShellOutcome> {
            let refused = |refusal| Ok(ShellOutcome::Refused(refusal));
            let Ok(source) = kmodel::extract::extract_solid(&self.state.store, body.raw()) else {
                return refused(ShellRefusal::OutsideDomain);
            };
            let map = |face: &FaceId| {
                neutral_face(&source, face)
                    .ok_or_else(|| ShellRefusal::FaceNotInBody { face: face.clone() })
            };
            let built = match &edit {
                Edit::Offset(offsets) => {
                    let mut neutral = Vec::with_capacity(offsets.len());
                    for (face, distance) in offsets {
                        match map(face) {
                            Ok(ix) => neutral.push((ix, *distance)),
                            Err(refusal) => return refused(refusal),
                        }
                    }
                    kmodel::offset::offset_faces(&source, &neutral)
                }
                Edit::Shell {
                    open,
                    thickness,
                    side,
                } => {
                    let mut neutral = Vec::with_capacity(open.len());
                    for face in open {
                        match map(face) {
                            Ok(ix) => neutral.push(ix),
                            Err(refusal) => return refused(refusal),
                        }
                    }
                    match side {
                        ShellSide::Inward => kmodel::offset::shell(&source, &neutral, *thickness),
                        ShellSide::Outward => {
                            kmodel::offset::shell_outward(&source, &neutral, *thickness)
                        }
                    }
                }
            };
            let brep = match built {
                Ok(brep) => brep,
                Err(error) => return refused(refusal(self, &source, error)),
            };
            if brep.solids.is_empty() {
                return refused(ShellRefusal::BooleanRefused);
            }
            let lowered = crate::lower::commit_lowered(self, &[&brep], tolerances, &mut scope)?;
            let adapt = |checks: &[ktopo::transaction::FullBodyCheck]| {
                checks
                    .iter()
                    .map(|check| adapt_transaction_check(&part, check))
                    .collect::<Vec<_>>()
            };
            match lowered {
                Lowered::Committed {
                    bodies,
                    journal,
                    checks,
                } => Ok(ShellOutcome::Created(ShellCreated {
                    bodies: bodies
                        .into_iter()
                        .map(|raw| BodyId::new(part.clone(), raw))
                        .collect(),
                    journal: ChangeJournal::from_raw(part.clone(), journal),
                    reports: adapt(&checks),
                })),
                Lowered::LoweringRejected(_) => refused(ShellRefusal::LoweringRejected),
                Lowered::FastFaults(fault_count) => {
                    refused(ShellRefusal::CandidateTopologyInvalid { fault_count })
                }
                Lowered::FullFaults(checks) => refused(ShellRefusal::FullValidationRejected {
                    reports: adapt(&checks),
                }),
            }
        })();
        Ok(scope.finish_typed(result))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        AnalyticSurface, BlockRequest, CheckBodyRequest, CheckLevel, CheckOutcome,
        ExportStepRequest, Frame, ImportStepRequest, Kernel, MeasureBodyRequest, PartId,
        PlanarRegion, Point2, RevolveExtent, RevolveRegionRequest, Sense, Session, SphereRequest,
        Vec3,
    };

    const PI: f64 = core::f64::consts::PI;

    fn frames() -> [Frame; 2] {
        [
            Frame::world(),
            Frame::new(
                Point3::new(0.3, -0.2, 0.5),
                Vec3::new(1.0, 2.0, 2.0),
                Vec3::new(2.0, -1.0, 0.0),
            )
            .unwrap(),
        ]
    }

    fn close(actual: f64, expected: f64, what: &str) {
        assert!(
            (actual - expected).abs() <= 1e-10 * expected.abs(),
            "{what}: {actual} vs {expected}"
        );
    }

    /// The planar face whose outward normal is `dir`, farthest along it.
    fn facing(session: &Session, part: &PartId, body: &BodyId, dir: Vec3) -> FaceId {
        let part = session.part(part.clone()).unwrap();
        let mut best: Option<(f64, FaceId)> = None;
        for face in part.body(body.clone()).unwrap().faces().unwrap() {
            let view = part.face(face.clone()).unwrap();
            let Some(AnalyticSurface::Plane { frame }) =
                part.surface(view.surface()).unwrap().analytic()
            else {
                continue;
            };
            let normal = match view.sense() {
                Sense::Forward => frame.z(),
                Sense::Reversed => -frame.z(),
            };
            let height = frame.origin().dot(dir);
            if (normal - dir).norm() < 1e-9 && best.as_ref().is_none_or(|(h, _)| height > *h) {
                best = Some((height, face));
            }
        }
        best.expect("a face facing that way").1
    }

    fn measure(session: &Session, part: &PartId, body: &BodyId) -> (f64, f64) {
        let outcome = session
            .part(part.clone())
            .unwrap()
            .measure_body(MeasureBodyRequest::new(body.clone()))
            .unwrap()
            .into_result()
            .unwrap();
        let measure = outcome.measure().expect("measured");
        (measure.volume(), measure.surface_area())
    }

    fn shell(session: &mut Session, part: &PartId, request: ShellBodyRequest) -> ShellOutcome {
        session
            .edit_part(part.clone())
            .unwrap()
            .shell_body(request)
            .unwrap()
            .into_result()
            .unwrap()
    }

    fn created(outcome: ShellOutcome) -> BodyId {
        match outcome {
            ShellOutcome::Created(created) => {
                let [body] = created.bodies() else {
                    panic!("one body: {created:?}");
                };
                // Full evidence, when the proofs finished, names the body
                // and finds no fault (it may be indeterminate).
                for report in created.reports() {
                    assert_eq!(&report.body(), body);
                    assert_ne!(report.report().outcome(), CheckOutcome::Invalid);
                }
                body.clone()
            }
            ShellOutcome::Refused(refusal) => panic!("refused: {refusal:?}"),
        }
    }

    /// Measures equal the closed forms, the body is Fast valid, and its
    /// STEP export reads back with the same measures.
    fn assert_body(session: &mut Session, part: &PartId, body: &BodyId, expected: (f64, f64)) {
        let (volume, area) = measure(session, part, body);
        close(volume, expected.0, "volume");
        close(area, expected.1, "area");
        let fast = session
            .part(part.clone())
            .unwrap()
            .check_body(CheckBodyRequest::new(body.clone(), CheckLevel::Fast))
            .unwrap()
            .into_result()
            .unwrap();
        assert_eq!(fast.outcome(), CheckOutcome::Valid);
        let text = session
            .part(part.clone())
            .unwrap()
            .export_step(ExportStepRequest::new(vec![body.clone()]))
            .unwrap()
            .into_result()
            .unwrap()
            .written()
            .expect("written")
            .text()
            .to_owned();
        let again = session.create_part();
        let outcome = session
            .edit_part(again.clone())
            .unwrap()
            .import_step(ImportStepRequest::new(text.as_bytes()))
            .unwrap()
            .into_result()
            .unwrap();
        let imported = outcome.imported().expect("re-imported");
        let [copy] = imported.bodies() else {
            panic!("one imported body");
        };
        let (v, a) = measure(session, &again, copy);
        close(v, volume, "re-imported volume");
        close(a, area, "re-imported area");
    }

    #[test]
    fn shelled_box_and_offset_faces_commit_new_valid_bodies() {
        let (w, d, h, t) = (4.0, 3.0, 2.0, 0.25);
        for frame in frames() {
            let mut session = Kernel::new().create_session();
            let part = session.create_part();
            let block = session
                .edit_part(part.clone())
                .unwrap()
                .create_block(BlockRequest::new(frame, [w, d, h]))
                .unwrap()
                .into_result()
                .unwrap()
                .body();
            let top = facing(&session, &part, &block, frame.z());
            let tray = created(shell(
                &mut session,
                &part,
                ShellBodyRequest::new(block.clone(), vec![top.clone()], t),
            ));
            let (wi, di) = (w - 2.0 * t, d - 2.0 * t);
            let volume = w * d * h - wi * di * (h - t);
            let area =
                w * d + 2.0 * (w + d) * h + (w * d - wi * di) + wi * di + 2.0 * (wi + di) * (h - t);
            assert_body(&mut session, &part, &tray, (volume, area));
            // The source is still live and unchanged.
            close(measure(&session, &part, &block).0, w * d * h, "source");

            // Outward walls with the top open.
            let outer = created(shell(
                &mut session,
                &part,
                ShellBodyRequest::new(block.clone(), vec![top.clone()], t)
                    .with_side(ShellSide::Outward),
            ));
            let (wo, d_o) = (w + 2.0 * t, d + 2.0 * t);
            close(
                measure(&session, &part, &outer).0,
                wo * d_o * (h + t) - w * d * h,
                "outward",
            );

            // Press-pull of the top face.
            let outcome = session
                .edit_part(part.clone())
                .unwrap()
                .offset_faces(OffsetFacesRequest::new(
                    block.clone(),
                    vec![(top.clone(), 0.5)],
                ))
                .unwrap()
                .into_result()
                .unwrap();
            let taller = created(outcome);
            assert_body(
                &mut session,
                &part,
                &taller,
                (w * d * (h + 0.5), 2.0 * w * d + 2.0 * (w + d) * (h + 0.5)),
            );

            // A face of another body, a wall thicker than half the part.
            let tray_top = facing(&session, &part, &tray, frame.z());
            let outcome = shell(
                &mut session,
                &part,
                ShellBodyRequest::new(block.clone(), vec![tray_top.clone()], t),
            );
            assert_eq!(
                outcome.refusal(),
                Some(&ShellRefusal::FaceNotInBody { face: tray_top })
            );
            let outcome = shell(
                &mut session,
                &part,
                ShellBodyRequest::new(block.clone(), vec![top.clone()], 2.5),
            );
            assert!(matches!(
                outcome.refusal(),
                Some(ShellRefusal::EdgeReverses { .. })
            ));
            let outcome = shell(
                &mut session,
                &part,
                ShellBodyRequest::new(block.clone(), vec![top.clone()], 0.0),
            );
            assert_eq!(outcome.refusal(), Some(&ShellRefusal::InvalidDistance));
            // Identities of another part are errors, not refusals.
            let other = session.create_part();
            let foreign = session
                .edit_part(other.clone())
                .unwrap()
                .create_block(BlockRequest::new(frame, [1.0, 1.0, 1.0]))
                .unwrap()
                .into_result()
                .unwrap()
                .body();
            let error = session
                .edit_part(part.clone())
                .unwrap()
                .shell_body(ShellBodyRequest::new(foreign, Vec::new(), t))
                .unwrap_err();
            assert!(matches!(error, Error::WrongPart { .. }));
        }
    }

    #[test]
    fn revolved_part_and_ball_shell_through_the_facade() {
        let t = 0.15;
        let (r, h1, n, h2, h3) = (2.0, 3.0, 0.6, 4.0, 5.0);
        let profile = [
            Point2::new(0.0, 0.0),
            Point2::new(r, 0.0),
            Point2::new(r, h1),
            Point2::new(n, h2),
            Point2::new(n, h3),
            Point2::new(0.0, h3),
        ];
        // Pappus over the outer and inner meridians (see the neutral-layer
        // bottle test): the inner corners are where the shoulder's offset
        // line crosses the moved body and neck lines.
        let pappus = |points: &[(f64, f64)]| {
            let mut moment = 0.0;
            let mut walls = Vec::new();
            for (i, &(r0, z0)) in points.iter().enumerate() {
                let (r1, z1) = points[(i + 1) % points.len()];
                moment += (r0 * z1 - r1 * z0) * (r0 + r1) / 6.0;
                let length = ((r1 - r0) * (r1 - r0) + (z1 - z0) * (z1 - z0)).sqrt();
                walls.push(PI * (r0 + r1) * length);
            }
            (2.0 * PI * moment, walls)
        };
        let (sx, sz) = (n - r, h2 - h1);
        let length = (sx * sx + sz * sz).sqrt();
        let (bx, bz) = (r - sz / length * t, h1 + sx / length * t);
        let along = |x: f64| (x, bz + (x - bx) * sz / sx);
        let (a, b) = (along(r - t), along(n - t));
        let outer: Vec<(f64, f64)> = profile.iter().map(|p| (p.x, p.y)).collect();
        let inner = [(0.0, t), (r - t, t), a, b, (n - t, h3), (0.0, h3)];
        let (vo, so) = pappus(&outer);
        let (vi, si) = pappus(&inner);
        let rim = PI * (n * n - (n - t) * (n - t));
        let area = so[..4].iter().sum::<f64>() + rim + si[..4].iter().sum::<f64>();

        for frame in frames() {
            let mut session = Kernel::new().create_session();
            let part = session.create_part();
            let bottle = session
                .edit_part(part.clone())
                .unwrap()
                .revolve_region(RevolveRegionRequest::new(
                    frame,
                    PlanarRegion::polygon(&profile),
                    [Point2::new(0.0, 0.0), Point2::new(0.0, 1.0)],
                    RevolveExtent::Full,
                ))
                .unwrap()
                .into_result()
                .unwrap()
                .body()
                .expect("revolved");
            let neck = facing(&session, &part, &bottle, frame.y());
            let hollow = created(shell(
                &mut session,
                &part,
                ShellBodyRequest::new(bottle, vec![neck], t),
            ));
            assert_body(&mut session, &part, &hollow, (vo - vi, area));

            let ball = session
                .edit_part(part.clone())
                .unwrap()
                .create_sphere(SphereRequest::new(frame, 2.0))
                .unwrap()
                .into_result()
                .unwrap()
                .body();
            let hollow = created(shell(
                &mut session,
                &part,
                ShellBodyRequest::new(ball.clone(), Vec::new(), 0.5),
            ));
            let (v, a) = measure(&session, &part, &hollow);
            close(v, 4.0 / 3.0 * PI * (8.0 - 1.5 * 1.5 * 1.5), "hollow ball");
            close(a, 4.0 * PI * (4.0 + 2.25), "hollow ball area");
            let outcome = shell(
                &mut session,
                &part,
                ShellBodyRequest::new(ball, Vec::new(), 2.0),
            );
            assert!(matches!(
                outcome.refusal(),
                Some(ShellRefusal::SurfaceCollapses { .. })
            ));
        }
    }
}
