//! The regenerated model: feature statuses, live bodies, name resolution,
//! measurement and export. [`crate::incremental`] builds it.
//!
//! After regeneration every body of the part that is not a final body is
//! deleted through the facade, so the part holds exactly the document's
//! result (a [`crate::Regenerator`] defers that while it keeps results);
//! queries on consumed bodies report [`QueryError::NotLive`].

use std::collections::{BTreeMap, HashSet};

use kernel::{
    BodyBoundsRefusal, BodyId, BodyMeasureRefusal, BodyMesh, BodyMeshOutcome,
    BodyPropertiesOutcome, BodyPropertiesRefusal, BodyPropertiesRequest, EdgeId, ExportStepRequest,
    ExportXtRequest, FaceId, InquiryRefusal, Kernel, MeasureBodyRequest, MeshBodyRequest,
    MeshOptions, MeshRefusal, PartId, PlaneSectionRefusal, Point3, ScalarEnclosure, Session,
    StepExportOutcome, StepExportRefusal, TessOptions, TessellateBodyRequest, VertexId,
};

use crate::exec::{BuiltBody, View};
use crate::expr::Scope;
use crate::failure::FeatureFailure;
use crate::feature::{BodyRef, FeatureId};
use crate::geom::GeomError;
use crate::naming::edges::{EdgeRef, EdgeRefError, edges_between, resolve_edge_ref};
use crate::naming::topology::{edge_names, resolve_unique, vertex_names};
use crate::naming::{EdgeName, FaceName, FaceNames, NameError, VertexName};
use crate::params::ParamError;
use crate::sketch::SolvedSketch;

/// Regeneration status of one feature.
#[derive(Debug, Clone, PartialEq)]
pub enum FeatureStatus {
    /// Built successfully.
    Ok,
    /// Suppressed; a feature that modifies a target passes it through.
    Suppressed,
    /// Behind the document's rollback marker; it consumes and produces
    /// nothing.
    RolledBack,
    /// Could not be built.
    Failed(FeatureFailure),
    /// Not attempted because input `input` failed, was skipped, or was
    /// suppressed without producing the referenced body.
    Skipped {
        /// Unavailable input feature.
        input: FeatureId,
    },
}

/// Per-feature regeneration record.
#[derive(Debug, Clone, PartialEq)]
pub struct FeatureRecord {
    /// Feature identity.
    pub id: FeatureId,
    /// Status.
    pub status: FeatureStatus,
    /// Output bodies (pass-through for suppressed modifying features).
    pub outputs: Vec<BodyRef>,
}

/// Failure of a query against a regenerated model.
#[derive(Debug, Clone, PartialEq)]
pub enum QueryError {
    /// No body was produced for this reference.
    UnknownBody(BodyRef),
    /// A facade call failed.
    Kernel(kernel::Error),
    /// Certified properties were refused.
    PropertiesRefused(BodyPropertiesRefusal),
    /// A name did not resolve.
    Name(NameError),
    /// A geometric read failed.
    Geometry(GeomError),
    /// The body was consumed by a later feature and deleted after
    /// regeneration; only final bodies stay live.
    NotLive(BodyRef),
    /// Closed-form measurement was refused.
    MeasureRefused(BodyMeasureRefusal),
    /// An edge reference did not resolve.
    Edge(EdgeRefError),
    /// The body encloses no volume, so it has no inertia.
    ZeroVolume(BodyRef),
    /// The bounding box was refused.
    BoundsRefused(BodyBoundsRefusal),
    /// The plane section was refused.
    SectionRefused(PlaneSectionRefusal),
    /// The mesh was refused.
    MeshRefused(MeshRefusal),
    /// The STEP export was refused.
    StepRefused(StepExportRefusal),
    /// An inquiry was refused.
    InquiryRefused(InquiryRefusal),
    /// The placement of a query did not evaluate to a frame.
    Placement(Box<FeatureFailure>),
}

/// Closed-form measurement of one body (no Full proof needed).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Measurement {
    /// Enclosed volume.
    pub volume: f64,
    /// Total boundary area.
    pub surface_area: f64,
    /// Centroid of the volume, absent for zero volume.
    pub centroid: Option<Point3>,
}

impl From<kernel::Error> for QueryError {
    fn from(error: kernel::Error) -> Self {
        QueryError::Kernel(error)
    }
}

impl From<GeomError> for QueryError {
    fn from(error: GeomError) -> Self {
        QueryError::Geometry(error)
    }
}

impl From<InquiryRefusal> for QueryError {
    fn from(refusal: InquiryRefusal) -> Self {
        QueryError::InquiryRefused(refusal)
    }
}

impl std::fmt::Display for QueryError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for QueryError {}

/// Regenerated model: the live facade session plus history evidence.
pub struct RegenResult {
    pub(crate) session: Session,
    pub(crate) part: PartId,
    pub(crate) scope: Scope,
    pub(crate) parameter_errors: BTreeMap<String, ParamError>,
    pub(crate) records: Vec<FeatureRecord>,
    pub(crate) bodies: BTreeMap<BodyRef, BuiltBody>,
    pub(crate) sketches: BTreeMap<FeatureId, SolvedSketch>,
    pub(crate) final_bodies: Vec<BodyRef>,
    pub(crate) live: Vec<BodyId>,
    pub(crate) deleted: usize,
    pub(crate) lifecycle_error: Option<kernel::Error>,
}

impl RegenResult {
    /// The model of an empty document in a new session of `kernel`.
    pub(crate) fn empty(kernel: &Kernel) -> RegenResult {
        let mut session = kernel.create_session();
        let part = session.create_part();
        RegenResult {
            session,
            part,
            scope: Scope::new(),
            parameter_errors: BTreeMap::new(),
            records: Vec::new(),
            bodies: BTreeMap::new(),
            sketches: BTreeMap::new(),
            final_bodies: Vec::new(),
            live: Vec::new(),
            deleted: 0,
            lifecycle_error: None,
        }
    }

    /// Output bodies of one feature, in output order.
    pub(crate) fn outputs_of(&self, id: FeatureId) -> Vec<BodyRef> {
        let bodies = self.bodies.range(BodyRef::first(id)..);
        bodies
            .map(|(body, _)| *body)
            .take_while(|body| body.feature == id)
            .collect()
    }

    /// Choose the final bodies: every output that is not `consumed`.
    pub(crate) fn settle(&mut self, consumed: &HashSet<BodyRef>) {
        self.final_bodies = (self.records.iter())
            .flat_map(|record| record.outputs.iter().copied())
            .filter(|body| !consumed.contains(body))
            .collect();
        self.live.clear();
        for built in self.final_bodies.iter().filter_map(|r| self.bodies.get(r)) {
            if !self.live.contains(&built.body) {
                self.live.push(built.body.clone());
            }
        }
    }

    /// Per-feature records in history order.
    pub fn records(&self) -> &[FeatureRecord] {
        &self.records
    }

    /// Status of one feature.
    pub fn status(&self, id: FeatureId) -> Option<&FeatureStatus> {
        self.records
            .iter()
            .find(|record| record.id == id)
            .map(|record| &record.status)
    }

    /// The feature that keeps `id` from being built: the end of the chain of
    /// [`FeatureStatus::Skipped`] inputs, itself failed, suppressed, or
    /// rolled back. `None` when `id` was not skipped.
    pub fn blocked_by(&self, id: FeatureId) -> Option<FeatureId> {
        let mut at = id;
        // Inputs come earlier in history, so the chain is shorter than it.
        for _ in 0..self.records.len() {
            match self.status(at) {
                Some(FeatureStatus::Skipped { input }) => at = *input,
                _ => break,
            }
        }
        (at != id).then_some(at)
    }

    /// Whether every feature is `Ok`, `Suppressed` or `RolledBack`, every parameter
    /// evaluated, and the part was cleaned up.
    pub fn is_clean(&self) -> bool {
        self.parameter_errors.is_empty()
            && self.lifecycle_error.is_none()
            && self.records.iter().all(|r| {
                matches!(
                    r.status,
                    FeatureStatus::Ok | FeatureStatus::Suppressed | FeatureStatus::RolledBack
                )
            })
    }

    /// Evaluated parameters.
    pub const fn scope(&self) -> &Scope {
        &self.scope
    }

    /// Parameters that failed, keyed by name.
    pub const fn parameter_errors(&self) -> &BTreeMap<String, ParamError> {
        &self.parameter_errors
    }

    /// Unconsumed bodies: the document's result, in history order.
    pub fn final_bodies(&self) -> &[BodyRef] {
        &self.final_bodies
    }

    /// Facade identity of a live (final) body.
    pub fn body(&self, body: BodyRef) -> Option<BodyId> {
        self.built(body).ok().map(|built| built.body.clone())
    }

    /// Face names of a live (final) body.
    pub fn face_names(&self, body: BodyRef) -> Option<&FaceNames> {
        self.built(body).ok().map(|built| &built.names)
    }

    /// Facade identities of the live bodies, in final-body order: after
    /// regeneration these are exactly the bodies of the part.
    pub fn live_bodies(&self) -> &[BodyId] {
        &self.live
    }

    /// Number of bodies deleted after the last feature (consumed operands
    /// and leftovers of failed features).
    pub const fn deleted_after_regeneration(&self) -> usize {
        self.deleted
    }

    /// Facade error met while deleting non-final bodies, if any.
    pub const fn lifecycle_error(&self) -> Option<&kernel::Error> {
        self.lifecycle_error.as_ref()
    }

    /// A regenerated sketch feature: its frame, solved geometry, profiles,
    /// and diagnosis.
    pub fn sketch(&self, id: FeatureId) -> Option<&SolvedSketch> {
        self.sketches.get(&id)
    }

    /// The live facade session holding every body built.
    pub const fn session(&self) -> &Session {
        &self.session
    }

    /// Mutable access to the session for further facade work.
    pub fn session_mut(&mut self) -> &mut Session {
        &mut self.session
    }

    /// The part all bodies were built in.
    pub fn part_id(&self) -> PartId {
        self.part.clone()
    }

    /// Give up the session.
    pub fn into_session(self) -> (Session, PartId) {
        (self.session, self.part)
    }

    /// The view that evaluates placements against this model.
    pub(crate) fn view(&self) -> View<'_> {
        View {
            session: &self.session,
            part: &self.part,
            scope: &self.scope,
            bodies: &self.bodies,
        }
    }

    pub(crate) fn built(&self, body: BodyRef) -> Result<&BuiltBody, QueryError> {
        let built = self
            .bodies
            .get(&body)
            .ok_or(QueryError::UnknownBody(body))?;
        if self.live.contains(&built.body) {
            Ok(built)
        } else {
            Err(QueryError::NotLive(body))
        }
    }

    /// Closed-form volume, area, and centroid of a live body, through the
    /// facade's `measure_body` (no Full proof needed).
    pub fn measure(&self, body: BodyRef) -> Result<Measurement, QueryError> {
        let built = self.built(body)?;
        let part = self.session.part(self.part.clone())?;
        let outcome = part
            .measure_body(MeasureBodyRequest::new(built.body.clone()))?
            .into_result()?;
        match (outcome.measure(), outcome.refusal()) {
            (Some(m), _) => Ok(Measurement {
                volume: m.volume(),
                surface_area: m.surface_area(),
                centroid: m.centroid(),
            }),
            (None, Some(refusal)) => Err(QueryError::MeasureRefused(*refusal)),
            (None, None) => Err(QueryError::MeasureRefused(
                BodyMeasureRefusal::OutsideDomain,
            )),
        }
    }

    /// [`Self::measure`] of every final body, in final-body order.
    pub fn final_measurements(&self) -> Vec<(BodyRef, Result<Measurement, QueryError>)> {
        self.final_bodies
            .iter()
            .map(|body| (*body, self.measure(*body)))
            .collect()
    }

    /// Sum of the closed-form volumes of the final bodies.
    pub fn total_volume(&self) -> Result<f64, QueryError> {
        self.final_bodies
            .iter()
            .map(|body| self.measure(*body).map(|m| m.volume))
            .sum()
    }

    /// Resolve a face name within one body.
    pub fn resolve_face(&self, body: BodyRef, name: &FaceName) -> Result<FaceId, QueryError> {
        self.built(body)?
            .names
            .resolve(name)
            .map_err(QueryError::Name)
    }

    /// Faces of one body carrying `name` or a split piece of it.
    pub fn resolve_face_pieces(
        &self,
        body: BodyRef,
        name: &FaceName,
    ) -> Result<Vec<FaceId>, QueryError> {
        Ok(self.built(body)?.names.resolve_pieces(name))
    }

    /// Resolve a face name across the final bodies; it must name exactly
    /// one face of exactly one final body.
    pub fn resolve_final_face(&self, name: &FaceName) -> Result<(BodyRef, FaceId), QueryError> {
        let mut found = Vec::new();
        for body in &self.final_bodies {
            match self.resolve_face(*body, name) {
                Ok(face) => found.push((*body, face)),
                Err(QueryError::Name(NameError::Dangling(_))) => {}
                Err(error) => return Err(error),
            }
        }
        let count = found.len();
        match found.pop() {
            Some(hit) if count == 1 => Ok(hit),
            None => Err(QueryError::Name(NameError::Dangling(name.to_string()))),
            Some(_) => Err(QueryError::Name(NameError::Ambiguous {
                name: name.to_string(),
                count,
            })),
        }
    }

    /// Names of every edge of a body.
    pub fn edge_names(&self, body: BodyRef) -> Result<Vec<(EdgeId, Option<EdgeName>)>, QueryError> {
        let built = self.built(body)?;
        let part = self.session.part(self.part.clone())?;
        Ok(edge_names(&part, &built.body, &built.names)?)
    }

    /// Resolve an edge name within one body.
    pub fn resolve_edge(&self, body: BodyRef, name: &EdgeName) -> Result<EdgeId, QueryError> {
        resolve_unique(&self.edge_names(body)?, name).map_err(QueryError::Name)
    }

    /// Resolve a persistent edge reference (two face names plus an
    /// optional ordinal) to the facade edge of a live body.
    pub fn resolve_edge_ref(&self, body: BodyRef, edge: &EdgeRef) -> Result<EdgeId, QueryError> {
        let built = self.built(body)?;
        let part = self.session.part(self.part.clone())?;
        resolve_edge_ref(&part, &built.body, &built.names, edge).map_err(QueryError::Edge)
    }

    /// Every edge between the two faces of `edge` (its `nth` ignored), in
    /// the geometric order an ordinal counts in.
    pub fn edges_between(&self, body: BodyRef, edge: &EdgeRef) -> Result<Vec<EdgeId>, QueryError> {
        let built = self.built(body)?;
        let part = self.session.part(self.part.clone())?;
        edges_between(&part, &built.body, &built.names, edge).map_err(QueryError::Edge)
    }

    /// Names of every vertex of a body.
    pub fn vertex_names(
        &self,
        body: BodyRef,
    ) -> Result<Vec<(VertexId, Option<VertexName>)>, QueryError> {
        let built = self.built(body)?;
        let part = self.session.part(self.part.clone())?;
        Ok(vertex_names(&part, &built.body, &built.names)?)
    }

    /// Resolve a vertex name within one body.
    pub fn resolve_vertex(&self, body: BodyRef, name: &VertexName) -> Result<VertexId, QueryError> {
        resolve_unique(&self.vertex_names(body)?, name).map_err(QueryError::Name)
    }

    /// Certified mass properties (with Full-check evidence) of a body.
    pub fn properties(&self, body: BodyRef) -> Result<BodyPropertiesOutcome, QueryError> {
        let built = self.built(body)?;
        let part = self.session.part(self.part.clone())?;
        Ok(part
            .body_properties(BodyPropertiesRequest::new(built.body.clone()))?
            .into_result()?)
    }

    /// Certified volume enclosure of a body.
    pub fn volume(&self, body: BodyRef) -> Result<ScalarEnclosure, QueryError> {
        match self.properties(body)? {
            BodyPropertiesOutcome::Certified { properties, .. } => Ok(properties.volume()),
            BodyPropertiesOutcome::Refused { reason, .. } => {
                Err(QueryError::PropertiesRefused(reason))
            }
        }
    }

    /// Mesh a body for display or export within the limits of `options`:
    /// closed, outward oriented, with a triangle range per face. Its
    /// [`BodyMesh::to_stl`] and [`BodyMesh::to_obj`] write files.
    pub fn mesh(&self, body: BodyRef, options: MeshOptions) -> Result<BodyMesh, QueryError> {
        let built = self.built(body)?;
        let part = self.session.part(self.part.clone())?;
        let outcome = part
            .mesh_body(MeshBodyRequest::new(built.body.clone(), options))?
            .into_result()?;
        match outcome {
            BodyMeshOutcome::Meshed(meshed) => Ok(meshed.into_mesh()),
            BodyMeshOutcome::Refused(refusal) => Err(QueryError::MeshRefused(refusal)),
            _ => Err(QueryError::MeshRefused(MeshRefusal::OutsideDomain)),
        }
    }

    /// STEP text of the final bodies, one solid each, in final-body order.
    pub fn export_final_step(&self) -> Result<String, QueryError> {
        let part = self.session.part(self.part.clone())?;
        let outcome = part
            .export_step(ExportStepRequest::new(self.live.clone()))?
            .into_result()?;
        match outcome {
            StepExportOutcome::Written(file) => Ok(file.text().to_owned()),
            StepExportOutcome::Refused(refusal) => Err(QueryError::StepRefused(refusal)),
            _ => Err(QueryError::StepRefused(StepExportRefusal::NoBodies)),
        }
    }

    /// Tessellate a body through its store topology, sheets included;
    /// [`RegenResult::mesh`] covers every solid the kernel builds with fewer
    /// triangles.
    pub fn tessellate(&self, body: BodyRef, options: TessOptions) -> Result<BodyMesh, QueryError> {
        let built = self.built(body)?;
        let part = self.session.part(self.part.clone())?;
        Ok(part
            .tessellate_body(TessellateBodyRequest::new(built.body.clone(), options))?
            .into_result()?)
    }

    /// Export a body as X_T text.
    pub fn export_xt(&self, body: BodyRef) -> Result<String, QueryError> {
        let built = self.built(body)?;
        let part = self.session.part(self.part.clone())?;
        let exported = part
            .export_xt(ExportXtRequest::new(built.body.clone()))?
            .into_result()?;
        Ok(exported.text().to_owned())
    }

    /// X_T exports of every final body, in final-body order.
    pub fn export_final_xt(&self) -> Result<Vec<String>, QueryError> {
        self.final_bodies
            .iter()
            .map(|body| self.export_xt(*body))
            .collect()
    }
}
