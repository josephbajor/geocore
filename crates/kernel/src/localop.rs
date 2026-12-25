//! Local operations through the neutral modeling layer: draft, move,
//! replace and delete faces. Faces and edges that vanish under one are taken
//! out.
//!
//! The source body is read into the neutral boundary form, the carriers of
//! the chosen faces are substituted ([`kmodel::resurface`]), and the result
//! is lowered and committed as a new body; the source stays live. Facade
//! faces are matched to neutral faces through the lineage extraction
//! records. Full reports of the result are returned as evidence and may be
//! indeterminate; when a Full proof exhausts the work budget the result
//! rests on its Fast check. A result whose boundary would pass through
//! itself is refused ([`LocalOpRefusal::NotEmbedded`]).

use kcore::operation::OperationScope;
use kgeom::curve::Curve;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kmodel::brep::{Brep, BrepCurve, BrepSurface, EdgeIx, EdgeSpan, FaceIx, VertexIx};
use kmodel::embed::Entity;
use kmodel::resurface::ResurfaceError;
use kmodel::transform::Transform;

use crate::embedding::{BodyEmbeddingGap, BodyEmbeddingViolation};
use crate::error::EntityKind;
use crate::lower::Lowered;
use crate::operation::{
    BodyCheckReport, ChangeJournal, CheckEntity, OperationOutcome, OperationSettings,
    adapt_transaction_check,
};
use crate::{
    AnalyticSurface, BodyId, Error, FaceId, Frame, PartEdit, PartId, Point3, Result, Vec3,
};

/// Typed request to draft (taper) faces of a body.
#[derive(Debug, Clone, PartialEq)]
pub struct DraftFacesRequest {
    body: BodyId,
    faces: Vec<FaceId>,
    pull: Vec3,
    neutral: Frame,
    angle: f64,
    settings: OperationSettings,
}

impl DraftFacesRequest {
    /// Tilt each listed wall by `angle` radians about its line on the
    /// neutral plane, the `xy` plane of `neutral`, which must be normal to
    /// `pull`.
    ///
    /// At height `z` above the neutral plane along `pull` a drafted face
    /// moves by `−z tan(angle)` along its outward normal: a positive angle
    /// removes material above the neutral plane, so that a boss narrows and
    /// a hole widens along the pull. Planes parallel to the pull tilt;
    /// cylinders along it become cones.
    pub fn new(body: BodyId, faces: Vec<FaceId>, pull: Vec3, neutral: Frame, angle: f64) -> Self {
        Self {
            body,
            faces,
            pull,
            neutral,
            angle,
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

    /// Drafted faces.
    pub fn faces(&self) -> &[FaceId] {
        &self.faces
    }

    /// Pull direction.
    pub const fn pull(&self) -> Vec3 {
        self.pull
    }

    /// Frame whose `xy` plane is the neutral plane.
    pub const fn neutral(&self) -> &Frame {
        &self.neutral
    }

    /// Draft angle in radians.
    pub const fn angle(&self) -> f64 {
        self.angle
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// Typed request to move faces of a body by one rigid motion.
#[derive(Debug, Clone, PartialEq)]
pub struct MoveFacesRequest {
    body: BodyId,
    faces: Vec<FaceId>,
    motion: Transform,
    settings: OperationSettings,
}

impl MoveFacesRequest {
    /// Move the carriers of the listed faces by the rigid `motion`.
    pub fn new(body: BodyId, faces: Vec<FaceId>, motion: Transform) -> Self {
        Self {
            body,
            faces,
            motion,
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

    /// Moved faces.
    pub fn faces(&self) -> &[FaceId] {
        &self.faces
    }

    /// The motion.
    pub const fn motion(&self) -> &Transform {
        &self.motion
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// Typed request to put one face of a body on another surface.
#[derive(Debug, Clone, PartialEq)]
pub struct ReplaceFaceRequest {
    body: BodyId,
    face: FaceId,
    surface: AnalyticSurface,
    settings: OperationSettings,
}

impl ReplaceFaceRequest {
    /// Put `face` on `surface`, of the same or another class.
    ///
    /// The face keeps its sense, so the natural normal of the new surface
    /// must point to the side the old one's did: a flat top whose sense is
    /// forward takes a plane whose frame `z` points up, or a sphere centred
    /// below it (a dome).
    pub fn new(body: BodyId, face: FaceId, surface: AnalyticSurface) -> Self {
        Self {
            body,
            face,
            surface,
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

    /// Replaced face.
    pub fn face(&self) -> FaceId {
        self.face.clone()
    }

    /// New surface.
    pub const fn surface(&self) -> &AnalyticSurface {
        &self.surface
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// Typed request to delete faces of a body and heal it.
#[derive(Debug, Clone, PartialEq)]
pub struct DeleteFacesRequest {
    body: BodyId,
    faces: Vec<FaceId>,
    settings: OperationSettings,
}

impl DeleteFacesRequest {
    /// Remove `faces` and close the gaps by extending the faces around them:
    /// all faces of a hole, pocket, boss or groove, a chamfer or a fillet.
    pub fn new(body: BodyId, faces: Vec<FaceId>) -> Self {
        Self {
            body,
            faces,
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

    /// Deleted faces.
    pub fn faces(&self) -> &[FaceId] {
        &self.faces
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// Why a local operation built nothing.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LocalOpRefusal {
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
    /// The pull direction is zero or not finite.
    InvalidPull,
    /// The draft angle is not finite or not inside `(−π/2, π/2)`.
    InvalidAngle,
    /// The neutral plane is not normal to the pull direction.
    NeutralNotNormalToPull,
    /// A drafted face is not parallel to the pull direction.
    NotParallelToPull {
        /// The face.
        face: FaceId,
    },
    /// A drafted face is spherical, toroidal or conical.
    NotDraftable {
        /// The face.
        face: FaceId,
    },
    /// The motion scales or reflects.
    NotRigid,
    /// The motion's image is not representable.
    InvalidMotion,
    /// The new surface's dimensions are invalid.
    InvalidSurface,
    /// The new surface faces the other way along the face's boundary.
    FacesOtherWay {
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
    /// Faces that were tangent along an edge no longer touch along it.
    TangencyLost {
        /// A point on the source edge.
        at: Point3,
    },
    /// Faces that crossed along an edge would touch along it.
    TangencyGained {
        /// A point on the source edge.
        at: Point3,
    },
    /// New faces coincide, or meet in a curve that is not resolved or, for a
    /// closed edge, not closed.
    NonRepresentableMeeting {
        /// A point on the source edge.
        at: Point3,
    },
    /// The new faces of an edge no longer meet.
    FacesNoLongerMeet {
        /// A point on the source edge.
        at: Point3,
    },
    /// The new faces around a vertex no longer pass through one point.
    VertexUnresolved {
        /// The source vertex position.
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
    /// Every face of the body was to be deleted.
    NothingLeft,
    /// The faces around a deleted one, extended, do not close the gap it
    /// leaves.
    GapNotClosed {
        /// A deleted face of the gap.
        face: FaceId,
    },
    /// The faces around a deleted one close the gap in more than one way.
    GapAmbiguous {
        /// A deleted face of the gap.
        face: FaceId,
    },
    /// The search for a way to close the gap a deleted face leaves reached its
    /// work limit first: whether there is one is open.
    SearchExhausted {
        /// A deleted face of the gap.
        face: FaceId,
    },
    /// A face's loops reversed, or the volume is no longer positive.
    Inverted,
    /// A guarded comparison landed in the guard band.
    AmbiguousGeometry {
        /// Point near the ambiguity.
        at: Point3,
    },
    /// The new boundary violates the neutral-form conventions.
    InvalidResult,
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

/// Committed result bodies of a local operation.
#[derive(Debug)]
pub struct LocalOpCreated {
    bodies: Vec<BodyId>,
    journal: ChangeJournal,
    reports: Vec<BodyCheckReport>,
}

impl LocalOpCreated {
    /// Created bodies, one per solid of the source body.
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

/// Complete value outcome of a local operation.
#[derive(Debug)]
#[non_exhaustive]
pub enum LocalOpOutcome {
    /// The result was committed as new bodies.
    Created(LocalOpCreated),
    /// Nothing was committed; the reason is explicit.
    Refused(LocalOpRefusal),
}

impl LocalOpOutcome {
    /// Committed result, absent after a refusal.
    pub const fn created(&self) -> Option<&LocalOpCreated> {
        match self {
            Self::Created(created) => Some(created),
            Self::Refused(_) => None,
        }
    }

    /// Refusal, absent after success.
    pub const fn refusal(&self) -> Option<&LocalOpRefusal> {
        match self {
            Self::Created(_) => None,
            Self::Refused(refusal) => Some(refusal),
        }
    }
}

/// The extracted source of a rebuild, to locate a neutral-layer refusal.
pub(crate) struct Located<'a> {
    part: &'a PartId,
    source: Brep,
}

impl Located<'_> {
    /// The store face a neutral face was extracted from.
    pub(crate) fn face(&self, ix: FaceIx) -> Option<FaceId> {
        let face = self.source.faces.get(ix.0)?;
        let raw = *face.sources.first()?;
        Some(FaceId::new(self.part.clone(), raw))
    }

    /// The store faces of two neutral ones, without repetition.
    pub(crate) fn faces(&self, faces: [FaceIx; 2]) -> Vec<CheckEntity> {
        crate::embedding::stored(self.part, &self.source, faces.map(Entity::Face))
    }

    /// A point on a source edge: its start vertex, or a point of a ring.
    pub(crate) fn edge(&self, ix: EdgeIx) -> Point3 {
        let point = self.source.edges.get(ix.0).and_then(|edge| {
            if let EdgeSpan::Bounded { vertices, .. } = edge.span {
                return self.source.vertices.get(vertices[0].0).map(|v| v.point);
            }
            match self.source.curves.get(edge.curve.0)? {
                BrepCurve::Line(line) => Some(line.eval(0.0)),
                BrepCurve::Circle(circle) => Some(circle.eval(0.0)),
                BrepCurve::Ellipse(ellipse) => Some(ellipse.eval(0.0)),
                BrepCurve::Intersection(curve) => Some(curve.eval(0.0)),
                _ => None,
            }
        });
        point.unwrap_or(Point3::new(f64::NAN, f64::NAN, f64::NAN))
    }

    /// The position of a source vertex.
    pub(crate) fn vertex(&self, ix: VertexIx) -> Point3 {
        let vertex = self.source.vertices.get(ix.0);
        vertex.map_or(Point3::new(f64::NAN, f64::NAN, f64::NAN), |v| v.point)
    }
}

/// What became of a body rebuilt through the neutral layer.
pub(crate) enum Rebuilt<'a> {
    /// New bodies were committed.
    Committed {
        bodies: Vec<BodyId>,
        journal: ChangeJournal,
        reports: Vec<BodyCheckReport>,
    },
    /// The source is not a solid the neutral form can hold.
    OutsideDomain,
    /// A named face is not a face of the source.
    FaceNotInBody(FaceId),
    /// The neutral layer refused.
    Refused(Located<'a>, ResurfaceError),
    /// The result has no solid.
    Empty,
    /// The result could not be lowered.
    LoweringRejected,
    /// The lowered candidate failed the Fast check.
    FastFaults(usize),
    /// The Full check proved a fault.
    FullFaults(Vec<BodyCheckReport>),
}

impl PartEdit<'_> {
    fn check_identity(&self, kind: EntityKind, part: &PartId, exists: bool) -> Result<()> {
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

    /// Extract `body`, let `build` turn it and the neutral images of
    /// `faces` into a new boundary, and commit that; `report` turns the
    /// result into the operation's outcome. Wrong-part and stale
    /// identities are errors.
    pub(crate) fn rebuild_body<T>(
        &mut self,
        body: BodyId,
        faces: &[FaceId],
        settings: OperationSettings,
        build: impl FnOnce(&Brep, &[FaceIx]) -> core::result::Result<Brep, ResurfaceError>,
        report: impl FnOnce(Rebuilt<'_>) -> T,
    ) -> Result<OperationOutcome<T>> {
        let exists = self.state.store.get(body.raw()).is_ok();
        self.check_identity(EntityKind::Body, body.part(), exists)?;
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
        let result = (|| -> Result<Rebuilt<'_>> {
            let Ok(source) = kmodel::extract::extract_solid(&self.state.store, body.raw()) else {
                return Ok(Rebuilt::OutsideDomain);
            };
            let mut neutral = Vec::with_capacity(faces.len());
            for face in faces {
                let position = source
                    .faces
                    .iter()
                    .position(|candidate| candidate.sources[..] == [face.raw()]);
                match position {
                    Some(index) => neutral.push(FaceIx(index)),
                    None => return Ok(Rebuilt::FaceNotInBody(face.clone())),
                }
            }
            let brep = match build(&source, &neutral) {
                Ok(brep) => brep,
                Err(error) => {
                    let part = &part;
                    return Ok(Rebuilt::Refused(Located { part, source }, error));
                }
            };
            if brep.solids.is_empty() {
                return Ok(Rebuilt::Empty);
            }
            let adapt = |checks: &[ktopo::transaction::FullBodyCheck]| {
                checks
                    .iter()
                    .map(|check| adapt_transaction_check(&part, check))
                    .collect::<Vec<_>>()
            };
            let lowered = crate::lower::commit_lowered(self, &[&brep], tolerances, &mut scope)?;
            Ok(match lowered {
                Lowered::Committed {
                    bodies,
                    journal,
                    checks,
                } => Rebuilt::Committed {
                    bodies: bodies
                        .into_iter()
                        .map(|raw| BodyId::new(part.clone(), raw))
                        .collect(),
                    journal: ChangeJournal::from_raw(part.clone(), journal),
                    reports: adapt(&checks),
                },
                Lowered::LoweringRejected(_) => Rebuilt::LoweringRejected,
                Lowered::FastFaults(count) => Rebuilt::FastFaults(count),
                Lowered::FullFaults(checks) => Rebuilt::FullFaults(adapt(&checks)),
            })
        })();
        Ok(scope.finish_typed(result.map(report)))
    }
}

/// The facade refusal of a neutral-layer refusal, located on `source`.
fn refusal(located: &Located<'_>, error: ResurfaceError) -> LocalOpRefusal {
    use LocalOpRefusal as R;
    use ResurfaceError as E;
    let on_face = |ix, make: fn(FaceId) -> R| located.face(ix).map_or(R::OutsideDomain, make);
    let at = |ix| located.edge(ix);
    match error {
        E::InvalidInput(_) | E::UnknownFace(_) => R::OutsideDomain,
        E::DuplicateFace(face) => on_face(face, |face| R::DuplicateFace { face }),
        E::InvalidPull => R::InvalidPull,
        E::InvalidAngle(_) => R::InvalidAngle,
        E::NeutralNotNormalToPull => R::NeutralNotNormalToPull,
        E::NotParallelToPull { face } => on_face(face, |face| R::NotParallelToPull { face }),
        E::NotDraftable { face } => on_face(face, |face| R::NotDraftable { face }),
        E::NotRigid => R::NotRigid,
        E::InvalidMotion(_) => R::InvalidMotion,
        // Only an invalid replacement surface; no other operation here
        // changes a dimension to zero.
        E::SurfaceCollapses { .. } => R::InvalidSurface,
        E::FacesOtherWay { face } => on_face(face, |face| R::FacesOtherWay { face }),
        E::ApexInFace { face } => on_face(face, |face| R::ApexInFace { face }),
        E::BoundaryCrosses { face } => on_face(face, |face| R::BoundaryCrosses { face }),
        E::NothingLeft => R::NothingLeft,
        E::GapNotClosed { face } => on_face(face, |face| R::GapNotClosed { face }),
        E::GapAmbiguous { face } => on_face(face, |face| R::GapAmbiguous { face }),
        E::SearchExhausted { face } => on_face(face, |face| R::SearchExhausted { face }),
        E::EdgeCollapses { edge } => R::EdgeCollapses { at: at(edge) },
        E::EdgeReverses { edge } => R::EdgeReverses { at: at(edge) },
        E::TangencyLost { edge } => R::TangencyLost { at: at(edge) },
        E::TangencyGained { edge } => R::TangencyGained { at: at(edge) },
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
        _ => R::InvalidResult,
    }
}

/// The outcome of a rebuilt body.
fn outcome(rebuilt: Rebuilt<'_>) -> LocalOpOutcome {
    use LocalOpRefusal as R;
    LocalOpOutcome::Refused(match rebuilt {
        Rebuilt::Committed {
            bodies,
            journal,
            reports,
        } => {
            return LocalOpOutcome::Created(LocalOpCreated {
                bodies,
                journal,
                reports,
            });
        }
        Rebuilt::OutsideDomain => R::OutsideDomain,
        Rebuilt::FaceNotInBody(face) => R::FaceNotInBody { face },
        Rebuilt::Refused(located, error) => refusal(&located, error),
        Rebuilt::Empty => R::InvalidResult,
        Rebuilt::LoweringRejected => R::LoweringRejected,
        Rebuilt::FastFaults(fault_count) => R::CandidateTopologyInvalid { fault_count },
        Rebuilt::FullFaults(reports) => R::FullValidationRejected { reports },
    })
}

/// The neutral carrier of a facade surface; `None` for invalid dimensions.
fn carrier(surface: &AnalyticSurface) -> Option<BrepSurface> {
    match *surface {
        AnalyticSurface::Plane { frame } => Some(BrepSurface::Plane(Plane::new(frame))),
        AnalyticSurface::Cylinder { frame, radius } => {
            Cylinder::new(frame, radius).ok().map(BrepSurface::Cylinder)
        }
        AnalyticSurface::Cone {
            frame,
            radius,
            half_angle,
        } => Cone::new(frame, radius, half_angle)
            .ok()
            .map(BrepSurface::Cone),
        AnalyticSurface::Sphere { frame, radius } => {
            Sphere::new(frame, radius).ok().map(BrepSurface::Sphere)
        }
        AnalyticSurface::Torus {
            frame,
            major_radius,
            minor_radius,
        } => Torus::new(frame, major_radius, minor_radius)
            .ok()
            .map(BrepSurface::Torus),
    }
}

impl PartEdit<'_> {
    /// Draft faces of a body into a new body (see
    /// [`DraftFacesRequest::new`] for the sign convention).
    ///
    /// Every edge and vertex next to a drafted face is solved again, and
    /// faces and edges that vanish are missing from the result; a fillet
    /// nobody listed rolls along the faces it blends. The source body is left
    /// unchanged. Wrong-part and stale identities are errors; every other
    /// failure is a refusal value that leaves the part unchanged.
    pub fn draft_faces(
        &mut self,
        request: DraftFacesRequest,
    ) -> Result<OperationOutcome<LocalOpOutcome>> {
        let DraftFacesRequest {
            body,
            faces,
            pull,
            neutral,
            angle,
            settings,
        } = request;
        let build = |source: &Brep, faces: &[_]| {
            kmodel::resurface::draft_faces(source, faces, pull, &Plane::new(neutral), angle)
        };
        self.rebuild_body(body, &faces, settings, build, outcome)
    }

    /// Move faces of a body by a rigid motion into a new body: a boss, a
    /// hole or a pocket floor along a plate, a slot turned in place.
    ///
    /// The contract is that of [`PartEdit::draft_faces`].
    pub fn move_faces(
        &mut self,
        request: MoveFacesRequest,
    ) -> Result<OperationOutcome<LocalOpOutcome>> {
        let MoveFacesRequest {
            body,
            faces,
            motion,
            settings,
        } = request;
        let build =
            |source: &Brep, faces: &[_]| kmodel::resurface::move_faces(source, faces, &motion);
        self.rebuild_body(body, &faces, settings, build, outcome)
    }

    /// Put one face of a body on another surface, as a new body (see
    /// [`ReplaceFaceRequest::new`] for the orientation of the surface).
    ///
    /// The contract is that of [`PartEdit::draft_faces`].
    pub fn replace_face(
        &mut self,
        request: ReplaceFaceRequest,
    ) -> Result<OperationOutcome<LocalOpOutcome>> {
        let ReplaceFaceRequest {
            body,
            face,
            surface,
            settings,
        } = request;
        let new = carrier(&surface);
        let build = |source: &Brep, faces: &[FaceIx]| {
            let face = faces[0];
            let new = new.ok_or(ResurfaceError::SurfaceCollapses { face })?;
            kmodel::resurface::replace_face(source, face, new)
        };
        self.rebuild_body(body, &[face], settings, build, outcome)
    }

    /// Delete faces of a body and heal it, as a new body: the faces around
    /// each gap grow on their surfaces until they meet.
    ///
    /// Deleting the faces of a hole, a pocket or a boss gives the body
    /// without it, deleting a chamfer or a fillet the sharp edge. Refused
    /// when the faces around a gap do not close it, or not in one way only;
    /// otherwise the contract is that of [`PartEdit::draft_faces`].
    pub fn delete_faces(
        &mut self,
        request: DeleteFacesRequest,
    ) -> Result<OperationOutcome<LocalOpOutcome>> {
        let DeleteFacesRequest {
            body,
            faces,
            settings,
        } = request;
        let build = |source: &Brep, faces: &[_]| kmodel::resurface::delete_faces(source, faces);
        self.rebuild_body(body, &faces, settings, build, outcome)
    }
}

#[cfg(test)]
#[path = "localop_section_tests.rs"]
mod section_tests;
#[cfg(test)]
mod tests {
    use super::*;
    use crate::shell::tests::{PI, assert_body, close, facing, frames, measure};
    use crate::{
        BlockRequest, CheckOutcome, CylinderRequest, ExtrudeRegionRequest, JournalEntity, Kernel,
        LineageView, PlanarRegion, Point2, RegionSegment, Session,
    };
    use kcore::math::{cos, sincos};

    fn tan(x: f64) -> f64 {
        let (s, c) = sincos(x);
        s / c
    }

    fn created(outcome: LocalOpOutcome) -> BodyId {
        let created = outcome
            .created()
            .unwrap_or_else(|| panic!("refused: {:?}", outcome.refusal()));
        let [body] = created.bodies() else {
            panic!("one body: {created:?}");
        };
        for report in created.reports() {
            assert_eq!(&report.body(), body);
            assert_ne!(report.report().outcome(), CheckOutcome::Invalid);
        }
        body.clone()
    }

    fn run(
        session: &mut Session,
        part: &PartId,
        edit: impl FnOnce(&mut PartEdit<'_>) -> Result<OperationOutcome<LocalOpOutcome>>,
    ) -> LocalOpOutcome {
        let mut part = session.edit_part(part.clone()).unwrap();
        edit(&mut part).unwrap().into_result().unwrap()
    }

    fn block(session: &mut Session, part: &PartId, frame: Frame, size: [f64; 3]) -> BodyId {
        let mut edit = session.edit_part(part.clone()).unwrap();
        let made = edit.create_block(BlockRequest::new(frame, size)).unwrap();
        made.into_result().unwrap().body()
    }

    fn body_count(session: &Session, part: &PartId) -> usize {
        session.part(part.clone()).unwrap().bodies().count()
    }

    /// The faces on surfaces of the kind `keep` selects.
    fn faces_on(
        session: &Session,
        part: &PartId,
        body: &BodyId,
        keep: impl Fn(&AnalyticSurface) -> bool,
    ) -> Vec<FaceId> {
        let part = session.part(part.clone()).unwrap();
        let view = part.body(body.clone()).unwrap();
        view.faces()
            .unwrap()
            .filter(|face| {
                let view = part.face(face.clone()).unwrap();
                let surface = part.surface(view.surface()).unwrap().analytic();
                surface.as_ref().is_some_and(&keep)
            })
            .collect()
    }

    /// A plate `2a × 2b × h` centred on the frame's axis with corners of
    /// radius `r` and a hole of radius `q` at `(1, 0)`.
    fn plate(session: &mut Session, part: &PartId, frame: Frame, size: [f64; 5]) -> BodyId {
        let [a, b, r, q, h] = size;
        let line = |x, y| RegionSegment::Line {
            to: Point2::new(x, y),
        };
        let arc = |x, y, cx, cy| RegionSegment::Arc {
            to: Point2::new(x, y),
            center: Point2::new(cx, cy),
            ccw: true,
        };
        let region = PlanarRegion::new(vec![
            line(a - r, -b),
            arc(a, r - b, a - r, r - b),
            line(a, b - r),
            arc(a - r, b, a - r, b - r),
            line(r - a, b),
            arc(-a, b - r, r - a, b - r),
            line(-a, r - b),
            arc(r - a, -b, r - a, r - b),
        ])
        .with_circle_hole(Point2::new(1.0, 0.0), q);
        let mut edit = session.edit_part(part.clone()).unwrap();
        let made = edit
            .extrude_region(ExtrudeRegionRequest::new(frame, region, h))
            .unwrap();
        made.into_result().unwrap().body().expect("extruded")
    }

    #[test]
    fn drafted_plate_with_fillets_and_a_hole_commits() {
        // Closed forms as in the neutral-layer tests: at height z the half
        // sizes and the corner radius shrink, and the hole's radius grows,
        // by t = z tan θ (neutral plane at the base).
        let size @ [a, b, r, q, h] = [3.0, 2.0, 0.5, 0.75, 1.5];
        for frame in frames() {
            for angle in [0.1, -0.1] {
                let mut session = Kernel::new().create_session();
                let part = session.create_part();
                let source = plate(&mut session, &part, frame, size);
                let k = frame.z();
                let walls = faces_on(&session, &part, &source, |s| match s {
                    AnalyticSurface::Plane { frame } => frame.z().dot(k).abs() < 0.5,
                    _ => true,
                });
                assert_eq!(walls.len(), 9);
                let request = DraftFacesRequest::new(source.clone(), walls, k, frame, angle);
                let out = created(run(&mut session, &part, |e| e.draft_faces(request)));
                let outline = |t: f64| {
                    let r = r - t;
                    4.0 * (a - t) * (b - t) - (4.0 - PI) * r * r
                };
                let t = h * tan(angle);
                let q1 = q + t;
                let volume = h / 6.0 * (outline(0.0) + 4.0 * outline(0.5 * t) + outline(t))
                    - PI * h / 3.0 * (q * q + q * q1 + q1 * q1);
                let around = 4.0 * (a - r) + 4.0 * (b - r) + PI * (r + r - t);
                let area = outline(0.0) + outline(t) - PI * (q * q + q1 * q1)
                    + (around + PI * (q + q1)) * h / cos(angle);
                assert_body(&mut session, &part, &out, (volume, area));
                // The source is still live and unchanged.
                let before = (outline(0.0) - PI * q * q) * h;
                close(measure(&session, &part, &source).0, before, "source");
            }
        }
    }

    #[test]
    fn moved_hole_and_replaced_tops_commit() {
        let size @ [a, b, r, q, h] = [3.0, 2.0, 0.5, 0.75, 1.5];
        for frame in frames() {
            let mut session = Kernel::new().create_session();
            let part = session.create_part();
            let k = frame.z();

            let source = plate(&mut session, &part, frame, size);
            let hole = faces_on(
                &session,
                &part,
                &source,
                |s| matches!(s, AnalyticSurface::Cylinder { radius, .. } if *radius > 0.6),
            );
            let expected = measure(&session, &part, &source);
            let section = 4.0 * a * b - (4.0 - PI) * r * r - PI * q * q;
            close(expected.0, section * h, "plate");
            let shift = |x: f64| Transform::translation(frame.x() * x).unwrap();
            let request = MoveFacesRequest::new(source.clone(), hole.clone(), shift(-2.5));
            let out = created(run(&mut session, &part, |e| e.move_faces(request)));
            assert_body(&mut session, &part, &out, expected);

            // Refusals leave the part as it was.
            let count = body_count(&session, &part);
            let request = MoveFacesRequest::new(source.clone(), hole.clone(), shift(6.0));
            let refused = run(&mut session, &part, |e| e.move_faces(request));
            assert!(matches!(
                refused.refusal(),
                Some(LocalOpRefusal::BoundaryCrosses { .. })
            ));
            let scaled = Transform::scaling(frame.origin(), 2.0).unwrap();
            let request = MoveFacesRequest::new(source.clone(), hole, scaled);
            let refused = run(&mut session, &part, |e| e.move_faces(request));
            assert_eq!(refused.refusal(), Some(&LocalOpRefusal::NotRigid));
            assert_eq!(body_count(&session, &part), count);

            // A block, 4 × 3 and 2 high about the frame's origin, under the
            // plane z = 0.4 + 0.1 x: mean height 1.4.
            let source = block(&mut session, &part, frame, [4.0, 3.0, 2.0]);
            let top = facing(&session, &part, &source, k);
            let tilted = Frame::new(
                frame.point_at(0.0, 0.0, 0.4),
                k - frame.x() * 0.1,
                frame.y(),
            );
            let surface = AnalyticSurface::Plane {
                frame: tilted.unwrap(),
            };
            let request = ReplaceFaceRequest::new(source.clone(), top.clone(), surface);
            let out = created(run(&mut session, &part, |e| e.replace_face(request)));
            let area = 12.0 * (1.0 + 1.01_f64.sqrt()) + 14.0 * 1.4;
            assert_body(&mut session, &part, &out, (12.0 * 1.4, area));

            // A rod of radius 1 under a sphere of radius 2 centred at height
            // c: rim at c + √3, cap of height k = 2 − √3.
            let rod = {
                let mut edit = session.edit_part(part.clone()).unwrap();
                let made = edit
                    .create_cylinder(CylinderRequest::new(frame, 1.0, 2.0))
                    .unwrap();
                made.into_result().unwrap().body()
            };
            let lid = facing(&session, &part, &rod, k);
            let dome = |z: f64, radius: f64| AnalyticSurface::Sphere {
                frame: frame.with_origin(frame.point_at(0.0, 0.0, z)),
                radius,
            };
            let request = ReplaceFaceRequest::new(rod.clone(), lid.clone(), dome(0.5, 2.0));
            let out = created(run(&mut session, &part, |e| e.replace_face(request)));
            let rim = 0.5 + 3.0_f64.sqrt();
            let cap = 2.0 - 3.0_f64.sqrt();
            let volume = PI * rim + PI * cap * cap * (6.0 - cap) / 3.0;
            let area = PI + 2.0 * PI * rim + 4.0 * PI * cap;
            assert_body(&mut session, &part, &out, (volume, area));

            // The same on the block: the top's edges become circular arcs.
            let request = ReplaceFaceRequest::new(source.clone(), top.clone(), dome(-4.0, 6.0));
            let out = created(run(&mut session, &part, |e| e.replace_face(request)));
            let patch = faces_on(&session, &part, &out, |s| {
                matches!(s, AnalyticSurface::Sphere { .. })
            });
            assert_eq!(patch.len(), 1);
            let measured = measure(&session, &part, &out);
            assert_body(&mut session, &part, &out, measured);
            // Every height is between the corners' −3 + √(36 − 6.25) and 3.
            assert!(measured.0 > 12.0 * (29.75_f64.sqrt() - 3.0) && measured.0 < 36.0);

            let count = body_count(&session, &part);
            for (surface, expected) in [
                (dome(0.0, -1.0), LocalOpRefusal::InvalidSurface),
                (
                    dome(8.0, 8.0),
                    LocalOpRefusal::FacesOtherWay { face: top.clone() },
                ),
            ] {
                let request = ReplaceFaceRequest::new(source.clone(), top.clone(), surface);
                let refused = run(&mut session, &part, |e| e.replace_face(request));
                assert_eq!(refused.refusal(), Some(&expected));
            }
            let request = ReplaceFaceRequest::new(source.clone(), lid.clone(), surface);
            let refused = run(&mut session, &part, |e| e.replace_face(request));
            assert_eq!(
                refused.refusal(),
                Some(&LocalOpRefusal::FaceNotInBody { face: lid })
            );
            let draft = |faces: &[&FaceId], pull: Vec3, angle: f64| {
                let faces = faces.iter().map(|&f| f.clone()).collect();
                DraftFacesRequest::new(source.clone(), faces, pull, frame, angle)
            };
            let wall = facing(&session, &part, &source, frame.x());
            for (request, expected) in [
                (
                    draft(&[&top], k, 0.1),
                    LocalOpRefusal::NotParallelToPull { face: top.clone() },
                ),
                (draft(&[&wall], k, 2.0), LocalOpRefusal::InvalidAngle),
                (
                    draft(&[&wall], frame.y(), 0.1),
                    LocalOpRefusal::NeutralNotNormalToPull,
                ),
                (
                    draft(&[&wall], Vec3::new(0.0, 0.0, 0.0), 0.1),
                    LocalOpRefusal::InvalidPull,
                ),
                (
                    draft(&[&wall, &wall], k, 0.1),
                    LocalOpRefusal::DuplicateFace { face: wall.clone() },
                ),
            ] {
                let refused = run(&mut session, &part, |e| e.draft_faces(request));
                assert_eq!(refused.refusal(), Some(&expected));
            }
            assert_eq!(body_count(&session, &part), count);
            close(measure(&session, &part, &source).0, 24.0, "source");

            // Identities of another part are errors, not refusals.
            let other = session.create_part();
            let request = MoveFacesRequest::new(source, vec![top], Transform::identity());
            let error = session.edit_part(other).unwrap().move_faces(request);
            assert!(matches!(error, Err(Error::WrongPart { .. })));
        }
    }
    #[test]
    fn a_hole_moved_through_a_wall_commits_as_a_notch() {
        for frame in frames() {
            let mut session = Kernel::new().create_session();
            let part = session.create_part();
            let source = plate(&mut session, &part, frame, [3.0, 2.0, 0.5, 0.75, 1.5]);
            let hole = faces_on(
                &session,
                &part,
                &source,
                |s| matches!(s, AnalyticSurface::Cylinder { radius, .. } if *radius > 0.6),
            );
            let motion = Transform::translation(frame.x() * 2.0).unwrap();
            let request = MoveFacesRequest::new(source, hole, motion);
            let out = created(run(&mut session, &part, |e| e.move_faces(request)));
            // The hole's axis comes to lie in the wall: half a disc is gone.
            let section = 24.0 - (4.0 - PI) * 0.25 - 0.5 * PI * 0.75 * 0.75;
            let around = 16.0 + PI - 1.5 + PI * 0.75;
            let expected = (section * 1.5, 2.0 * section + around * 1.5);
            assert_body(&mut session, &part, &out, expected);
        }
    }

    #[test]
    fn deleted_faces_heal_and_keep_their_lineage() {
        let [a, b, r, q, h] = [3.0, 2.0, 0.5, 0.75, 1.5];
        for frame in frames() {
            let mut session = Kernel::new().create_session();
            let part = session.create_part();
            let source = plate(&mut session, &part, frame, [a, b, r, q, h]);
            let round = |least: f64| move |s: &AnalyticSurface| matches!(s, AnalyticSurface::Cylinder { radius, .. } if *radius > least);
            let hole = faces_on(&session, &part, &source, round(0.6));
            let every = faces_on(&session, &part, &source, round(0.0));
            assert_eq!((hole.len(), every.len()), (1, 5));
            let outline = 4.0 * a * b - (4.0 - PI) * r * r;
            let around = 4.0 * (a + b) - (8.0 - 2.0 * PI) * r;
            for (gone, section, around, left) in [
                (&hole, outline, around, 10),
                (&every, 4.0 * a * b, 4.0 * (a + b), 6),
            ] {
                let request = DeleteFacesRequest::new(source.clone(), gone.clone());
                assert_eq!(request.faces(), &gone[..]);
                let outcome = run(&mut session, &part, |e| e.delete_faces(request));
                let derived: Vec<FaceId> = outcome
                    .created()
                    .unwrap()
                    .journal()
                    .lineage()
                    .filter_map(|event| match event {
                        LineageView::DerivedFrom {
                            derived: JournalEntity::Face(_),
                            source: JournalEntity::Face(from),
                        } => Some(from),
                        _ => None,
                    })
                    .collect();
                let out = created(outcome);
                let mass = (section * h, 2.0 * section + around * h);
                assert_body(&mut session, &part, &out, mass);
                assert_eq!(faces_on(&session, &part, &out, |_| true).len(), left);
                // Every face that stays comes from its own, none from a
                // deleted one.
                assert_eq!(derived.len(), left);
                for face in faces_on(&session, &part, &source, |_| true) {
                    let count = derived.iter().filter(|f| **f == face).count();
                    assert_eq!(count, usize::from(!gone.contains(&face)));
                }
            }
            let before = (outline - PI * q * q) * h;
            close(measure(&session, &part, &source).0, before, "source");

            let count = body_count(&session, &part);
            let cube = block(&mut session, &part, frame, [2.0; 3]);
            let top = facing(&session, &part, &cube, frame.z());
            let all = faces_on(&session, &part, &cube, |_| true);
            let twice = vec![top.clone(), top.clone()];
            for (faces, expected) in [
                (
                    vec![top.clone()],
                    LocalOpRefusal::GapNotClosed { face: top.clone() },
                ),
                (all, LocalOpRefusal::NothingLeft),
                (twice, LocalOpRefusal::DuplicateFace { face: top }),
                (
                    hole.clone(),
                    LocalOpRefusal::FaceNotInBody {
                        face: hole[0].clone(),
                    },
                ),
            ] {
                let request = DeleteFacesRequest::new(cube.clone(), faces);
                let refused = run(&mut session, &part, |e| e.delete_faces(request));
                assert_eq!(refused.refusal(), Some(&expected));
            }
            assert_eq!(body_count(&session, &part), count + 1);
        }
    }
}
