//! Face offsets and shelling through the neutral modeling layer.
//!
//! The source body is read into the neutral boundary form, its faces are
//! moved ([`kmodel::offset::offset_faces`]) or the solid is hollowed
//! ([`kmodel::offset::shell`], which subtracts an offset inner solid with
//! the general Boolean engine, or sews the wall where that engine refuses),
//! and the result is lowered and committed as a new body; the source stays
//! live. Open faces stay where they are. Faces and edges the move uses up
//! are missing from the result, and a fillet nobody listed rolls along the
//! faces it blends. Facade faces are matched to neutral faces through the
//! lineage extraction records. Full reports of the
//! result are returned as evidence and may be indeterminate; when a Full
//! proof exhausts the work budget the result rests on its Fast check.
//! An offset that would pass through itself is refused
//! ([`ShellRefusal::NotEmbedded`]).

use kmodel::brep::Brep;
use kmodel::offset::OffsetError;

use crate::embedding::{BodyEmbeddingGap, BodyEmbeddingViolation};
use crate::localop::{Located, Rebuilt};
use crate::operation::{BodyCheckReport, ChangeJournal, OperationOutcome, OperationSettings};
use crate::{BodyId, FaceId, PartEdit, Point3, Result};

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
    /// Moved faces that crossed along an edge would touch along it, or the
    /// reverse.
    TangencyChanged {
        /// A point on the source edge.
        at: Point3,
    },
    /// A conical face would reach its carrier's apex.
    ApexInFace {
        /// The face.
        face: FaceId,
    },
    /// The boundary of a planar face would cross itself, or a hole would
    /// leave its face.
    BoundaryCrosses {
        /// The face.
        face: FaceId,
    },
    /// The search for walls that can be made apart and joined, or for what is
    /// left where a feature is gone, reached its work limit first: whether
    /// the result exists is open.
    SearchExhausted {
        /// A moved face the search was about.
        face: FaceId,
    },
    /// Moved faces meet in a curve that is not resolved or, for a closed
    /// edge, not closed.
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
    /// Certified: the new boundary would pass through or touch itself. The
    /// entities are the source faces whose images meet.
    NotEmbedded(BodyEmbeddingViolation),
    /// Whether the new boundary passes through itself could not be decided.
    EmbeddingUndecided(Box<BodyEmbeddingGap>),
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

/// The facade refusal of a neutral-layer refusal, located on `source`.
fn refusal(located: &Located<'_>, error: OffsetError) -> ShellRefusal {
    use OffsetError as E;
    use ShellRefusal as R;
    let on_face = |ix, make: fn(FaceId) -> R| located.face(ix).map_or(R::OutsideDomain, make);
    let at = |ix| located.edge(ix);
    match error {
        E::InvalidInput(_) | E::UnknownFace(_) => R::OutsideDomain,
        E::DuplicateFace(ix) => on_face(ix, |face| R::DuplicateFace { face }),
        E::InvalidDistance(_) => R::InvalidDistance,
        E::NothingLeft => R::NothingLeft,
        E::SurfaceCollapses { face } => on_face(face, |face| R::SurfaceCollapses { face }),
        E::ApexInFace { face } => on_face(face, |face| R::ApexInFace { face }),
        E::BoundaryCrosses { face } => on_face(face, |face| R::BoundaryCrosses { face }),
        E::SearchExhausted { face } => on_face(face, |face| R::SearchExhausted { face }),
        E::EdgeCollapses { edge } => R::EdgeCollapses { at: at(edge) },
        E::EdgeReverses { edge } => R::EdgeReverses { at: at(edge) },
        E::UnequalTangentOffsets { edge } => R::UnequalTangentOffsets { at: at(edge) },
        E::TangencyLost { edge } | E::TangencyGained { edge } => {
            R::TangencyChanged { at: at(edge) }
        }
        E::NonRepresentableMeeting { edge, .. } => R::NonRepresentableMeeting { at: at(edge) },
        E::FacesNoLongerMeet { edge } => R::FacesNoLongerMeet { at: at(edge) },
        E::VertexUnresolved { vertex } => R::VertexUnresolved {
            at: located.vertex(vertex),
        },
        E::FaceInverted { .. } | E::VolumeNotPositive => R::Inverted,
        E::AmbiguousGeometry { at, .. } => R::AmbiguousGeometry {
            at: Point3::from_array(at),
        },
        E::NotEmbedded { kind, faces, at } => R::NotEmbedded(BodyEmbeddingViolation::refused(
            kind,
            located.faces(faces),
            at,
        )),
        E::EmbeddingUndecided { what, faces, near } => R::EmbeddingUndecided(Box::new(
            BodyEmbeddingGap::refused(what, located.faces(faces), near),
        )),
        E::Boolean(_) => R::BooleanRefused,
        _ => R::InvalidResult,
    }
}

/// The outcome of a rebuilt body.
fn outcome(rebuilt: Rebuilt<'_>) -> ShellOutcome {
    ShellOutcome::Refused(match rebuilt {
        Rebuilt::Committed {
            bodies,
            journal,
            reports,
        } => {
            return ShellOutcome::Created(ShellCreated {
                bodies,
                journal,
                reports,
            });
        }
        Rebuilt::OutsideDomain => ShellRefusal::OutsideDomain,
        Rebuilt::FaceNotInBody(face) => ShellRefusal::FaceNotInBody { face },
        Rebuilt::Refused(located, error) => refusal(&located, error),
        Rebuilt::Empty => ShellRefusal::BooleanRefused,
        Rebuilt::LoweringRejected => ShellRefusal::LoweringRejected,
        Rebuilt::FastFaults(fault_count) => ShellRefusal::CandidateTopologyInvalid { fault_count },
        Rebuilt::FullFaults(reports) => ShellRefusal::FullValidationRejected { reports },
    })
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
        let (faces, distances): (Vec<FaceId>, Vec<f64>) = offsets.into_iter().unzip();
        let build = |source: &Brep, faces: &[_]| {
            let moves: Vec<_> = faces.iter().copied().zip(distances).collect();
            kmodel::offset::offset_faces(source, &moves)
        };
        self.rebuild_body(body, &faces, settings, build, outcome)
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
        let build = |source: &Brep, open: &[_]| match side {
            ShellSide::Inward => kmodel::offset::shell(source, open, thickness),
            ShellSide::Outward => kmodel::offset::shell_outward(source, open, thickness),
        };
        self.rebuild_body(body, &open, settings, build, outcome)
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::{
        AnalyticSurface, BlendEdgesRequest, BlendOutcome, BlockRequest, BooleanBodiesRequest,
        BooleanOperation, BooleanOutcome, CheckBodyRequest, CheckLevel, CheckOutcome,
        CylinderRequest, EdgeBlendShape, Error, ExportStepRequest, Frame, ImportStepRequest,
        Kernel, MeasureBodyRequest, PartId, PlanarRegion, Point2, RevolveExtent,
        RevolveRegionRequest, Sense, Session, SphereRequest, Vec3,
    };

    pub(crate) const PI: f64 = core::f64::consts::PI;

    pub(crate) fn frames() -> [Frame; 2] {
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

    pub(crate) fn close(actual: f64, expected: f64, what: &str) {
        assert!(
            (actual - expected).abs() <= 1e-10 * expected.abs(),
            "{what}: {actual} vs {expected}"
        );
    }

    /// The planar face whose outward normal is `dir`, farthest along it.
    pub(crate) fn facing(session: &Session, part: &PartId, body: &BodyId, dir: Vec3) -> FaceId {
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

    pub(crate) fn measure(session: &Session, part: &PartId, body: &BodyId) -> (f64, f64) {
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
    pub(crate) fn assert_body(
        session: &mut Session,
        part: &PartId,
        body: &BodyId,
        expected: (f64, f64),
    ) {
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

    fn block(session: &mut Session, part: &PartId, frame: Frame, size: [f64; 3]) -> BodyId {
        session
            .edit_part(part.clone())
            .unwrap()
            .create_block(BlockRequest::new(frame, size))
            .unwrap()
            .into_result()
            .unwrap()
            .body()
    }

    /// A block centred on `frame` with its uprights, or all edges, blended.
    fn blended(
        session: &mut Session,
        part: &PartId,
        (frame, size): (Frame, [f64; 3]),
        all: bool,
        shape: EdgeBlendShape,
    ) -> BodyId {
        let block = block(session, part, frame, size);
        let view = session.part(part.clone()).unwrap();
        let body = view.body(block.clone()).unwrap();
        let mut edges: Vec<_> = body.edges().unwrap().collect();
        edges.retain(|edge| {
            let ends = view.edge(edge.clone()).unwrap().vertices();
            let [a, b] = ends.map(|v| {
                let at = view.vertex(v.unwrap()).unwrap().position().unwrap();
                frame.to_local(at).z
            });
            all || (a - b).abs() > 1.0
        });
        let outcome = session
            .edit_part(part.clone())
            .unwrap()
            .blend_edges(BlendEdgesRequest::new(block, edges, shape))
            .unwrap()
            .into_result()
            .unwrap();
        match outcome {
            BlendOutcome::Created(made) => made.body().clone(),
            BlendOutcome::Refused(refusal) => panic!("{refusal:?}"),
        }
    }

    /// Closed shells of a box with every edge rounded, thinner than, equal
    /// to and thicker than the rounding.
    #[test]
    fn rounded_box_shells_through_the_facade() {
        let (size, b) = ([4.0, 3.0, 2.0], 0.3);
        // Volume and area of a box with every edge rounded by `r`.
        let ball = |size: [f64; 3], r: f64| {
            let [x, y, z] = size.map(|e| e - 2.0 * r);
            let faces = 2.0 * (x * y + y * z + z * x);
            let volume = x * y * z + faces * r + PI * r * r * (x + y + z);
            let area = faces + 2.0 * PI * r * (x + y + z) + 4.0 * PI * r * r;
            (volume + 4.0 / 3.0 * PI * r * r * r, area)
        };
        for (frame, walls) in frames().into_iter().zip([[0.2, b], [b, 0.5]]) {
            let mut session = Kernel::new().create_session();
            let part = session.create_part();
            let shape = EdgeBlendShape::Fillet { radius: b };
            let rounded = blended(&mut session, &part, (frame, size), true, shape);
            for t in walls {
                let request = ShellBodyRequest::new(rounded.clone(), Vec::new(), t);
                let hollow = created(shell(&mut session, &part, request));
                let (vo, ao) = ball(size, b);
                let (vi, ai) = ball(size.map(|e| e - 2.0 * t), (b - t).max(0.0));
                assert_body(&mut session, &part, &hollow, (vo - vi, ao + ai));
            }
        }
    }

    /// Open shells of a block with blended uprights, thinner than, equal to
    /// and thicker than what uses the blend up.
    #[test]
    fn blended_uprights_shell_through_the_facade() {
        let root2 = core::f64::consts::SQRT_2;
        let ([l, w, h], b) = ([4.0, 3.0, 2.0], 0.3);
        // Area and perimeter of a rectangle with blended corners.
        let section = |l: f64, w: f64, b: f64, round: bool| {
            let (cut, saved) = if round {
                ((4.0 - PI) * b * b, (8.0 - 2.0 * PI) * b)
            } else {
                (2.0 * b * b, (8.0 - 4.0 * root2) * b)
            };
            (l * w - cut, 2.0 * (l + w) - saved)
        };
        for frame in frames() {
            for (round, shape) in [
                (true, EdgeBlendShape::Fillet { radius: b }),
                (false, EdgeBlendShape::Chamfer { distance: b }),
            ] {
                let mut session = Kernel::new().create_session();
                let part = session.create_part();
                let solid = blended(&mut session, &part, (frame, [l, w, h]), false, shape);
                let shrink = if round { 1.0 } else { 2.0 - root2 };
                let top = facing(&session, &part, &solid, frame.z());
                for t in [0.2, b / shrink, 0.6] {
                    let request = ShellBodyRequest::new(solid.clone(), vec![top.clone()], t);
                    let tray = created(shell(&mut session, &part, request));
                    let (so, po) = section(l, w, b, round);
                    let left = (b - shrink * t).max(0.0);
                    let (si, pi) = section(l - 2.0 * t, w - 2.0 * t, left, round);
                    let volume = so * h - si * (h - t);
                    // Floor outside, walls, rim with floor inside, walls.
                    let area = so + po * h + so + pi * (h - t);
                    assert_body(&mut session, &part, &tray, (volume, area));
                }
            }
        }
    }

    /// A through hole closes when its wall moves in by its radius.
    #[test]
    fn a_hole_closes_through_the_facade() {
        let [l, w, h] = [4.0, 3.0, 2.0];
        for frame in frames() {
            let mut session = Kernel::new().create_session();
            let part = session.create_part();
            let block = block(&mut session, &part, frame, [l, w, h]);
            let base = frame.with_origin(frame.point_at(0.5, 0.2, -3.0));
            let mut edit = session.edit_part(part.clone()).unwrap();
            let drill = edit
                .create_cylinder(CylinderRequest::new(base, 0.4, 6.0))
                .unwrap()
                .into_result()
                .unwrap()
                .body();
            let request =
                BooleanBodiesRequest::new(BooleanOperation::Subtract, block.clone(), drill);
            let outcome = edit.boolean_bodies(request).unwrap().into_result().unwrap();
            drop(edit);
            let BooleanOutcome::Success(made) = outcome else {
                panic!("{outcome:?}");
            };
            let plate = made.bodies()[0].clone();
            let view = session.part(part.clone()).unwrap();
            let body = view.body(plate.clone()).unwrap();
            let mut walls: Vec<_> = body.faces().unwrap().collect();
            walls.retain(|face| {
                let surface = view.face(face.clone()).unwrap().surface();
                let surface = view.surface(surface).unwrap().analytic();
                matches!(surface, Some(AnalyticSurface::Cylinder { .. }))
            });
            let moves = walls.into_iter().map(|face| (face, 0.4)).collect();
            let outcome = session
                .edit_part(part.clone())
                .unwrap()
                .offset_faces(OffsetFacesRequest::new(plate, moves))
                .unwrap()
                .into_result()
                .unwrap();
            let closed = created(outcome);
            let area = 2.0 * (l * w + w * h + h * l);
            assert_body(&mut session, &part, &closed, (l * w * h, area));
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
