//! Deterministic from-scratch regeneration.
//!
//! [`Document::regenerate`] evaluates parameters, then builds every feature
//! in history order into a fresh facade session and part. Each feature's
//! inputs are the evaluated parameter scope plus the bodies produced
//! earlier; a per-feature cache keyed by those inputs could later skip
//! rebuilding unchanged prefixes without changing this structure.
//!
//! After the last feature, every body of the part that is not a final body
//! is deleted through the facade, so the part holds exactly the document's
//! result; queries on consumed bodies report [`QueryError::NotLive`].

use std::collections::BTreeMap;

use kernel::{
    BodyBoundsRefusal, BodyId, BodyMeasureRefusal, BodyMesh, BodyPropertiesOutcome,
    BodyPropertiesRefusal, BodyPropertiesRequest, EdgeId, ExportXtRequest, FaceId, Kernel,
    MeasureBodyRequest, PartId, PlaneSectionRefusal, Point3, ScalarEnclosure, Session, TessOptions,
    TessellateBodyRequest, VertexId,
};

use crate::document::{Document, IssueKind};
use crate::exec::{Built, BuiltBody, Context, View, execute, sweep_part};
use crate::expr::Scope;
use crate::failure::FeatureFailure;
use crate::feature::{BodyRef, BodyUse, Feature, FeatureId};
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

impl std::fmt::Display for QueryError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for QueryError {}

/// Regenerated model: the live facade session plus history evidence.
pub struct RegenResult {
    session: Session,
    part: PartId,
    scope: Scope,
    parameter_errors: BTreeMap<String, ParamError>,
    records: Vec<FeatureRecord>,
    bodies: BTreeMap<BodyRef, BuiltBody>,
    sketches: BTreeMap<FeatureId, SolvedSketch>,
    final_bodies: Vec<BodyRef>,
    live: Vec<BodyId>,
    deleted: usize,
    lifecycle_error: Option<kernel::Error>,
}

impl Document {
    /// Regenerate from scratch in a fresh session of a default kernel.
    pub fn regenerate(&self) -> RegenResult {
        self.regenerate_with(&Kernel::new())
    }

    /// Regenerate from scratch in a fresh session of `kernel`.
    pub fn regenerate_with(&self, kernel: &Kernel) -> RegenResult {
        let mut session = kernel.create_session();
        let part = session.create_part();
        let evaluation = self.parameters().evaluate();
        let issues = self.check();
        let mut bodies: BTreeMap<BodyRef, BuiltBody> = BTreeMap::new();
        let mut sketches: BTreeMap<FeatureId, SolvedSketch> = BTreeMap::new();
        let mut records: Vec<FeatureRecord> = Vec::with_capacity(self.features().len());
        let mut consumed: Vec<BodyRef> = Vec::new();
        for (index, feature) in self.features().iter().enumerate() {
            let structural = issues
                .iter()
                .find(|issue| {
                    issue.feature == feature.id()
                        && !matches!(issue.kind, IssueKind::UnknownParameter(_))
                })
                .map(|issue| issue.kind.clone());
            let refs = self.body_refs(feature);
            let status = if feature.suppressed {
                pass_through(feature, &mut bodies)
            } else if let Some(kind) = structural {
                FeatureStatus::Failed(FeatureFailure::Reference(kind))
            } else if let Some(status) = unavailable_input(self, index, &refs, &records, &bodies)
                .or_else(|| unavailable_sketch(self, feature, &records, &sketches))
            {
                status
            } else {
                let mut ctx = Context {
                    session: &mut session,
                    part: part.clone(),
                    scope: &evaluation.scope,
                    document: self,
                    bodies: &bodies,
                    sketches: &sketches,
                    strategy: self.combine_strategy(),
                };
                match execute(&mut ctx, feature) {
                    Ok(Built::Sketch(solved)) => {
                        sketches.insert(feature.id(), *solved);
                        FeatureStatus::Ok
                    }
                    Ok(Built::Bodies(outputs)) => {
                        for (output, built) in outputs.into_iter().enumerate() {
                            let output = u32::try_from(output).unwrap_or(u32::MAX);
                            bodies.insert(
                                BodyRef {
                                    feature: feature.id(),
                                    output,
                                },
                                built,
                            );
                        }
                        FeatureStatus::Ok
                    }
                    Err(failure) => FeatureStatus::Failed(failure),
                }
            };
            let produced = matches!(status, FeatureStatus::Ok)
                || (feature.suppressed && bodies.contains_key(&BodyRef::first(feature.id())));
            if produced {
                let used = refs.iter().filter(|(_, usage)| *usage == BodyUse::Consume);
                if feature.suppressed {
                    consumed.extend(feature.kind.primary_target());
                } else {
                    consumed.extend(used.map(|(body, _)| *body));
                }
            }
            let outputs = bodies
                .keys()
                .filter(|body| body.feature == feature.id())
                .copied()
                .collect();
            records.push(FeatureRecord {
                id: feature.id(),
                status,
                outputs,
            });
        }
        let final_bodies: Vec<BodyRef> = records
            .iter()
            .flat_map(|record| record.outputs.iter().copied())
            .filter(|body| !consumed.contains(body))
            .collect();
        let mut live: Vec<BodyId> = Vec::with_capacity(final_bodies.len());
        for body in final_bodies.iter().filter_map(|r| bodies.get(r)) {
            if !live.contains(&body.body) {
                live.push(body.body.clone());
            }
        }
        let (deleted, lifecycle_error) = sweep_part(&mut session, &part, &live);
        RegenResult {
            session,
            part,
            scope: evaluation.scope,
            parameter_errors: evaluation.errors,
            records,
            bodies,
            sketches,
            final_bodies,
            live,
            deleted,
            lifecycle_error,
        }
    }
}

fn pass_through(feature: &Feature, bodies: &mut BTreeMap<BodyRef, BuiltBody>) -> FeatureStatus {
    if let Some(target) = feature.kind.primary_target()
        && let Some(built) = bodies.get(&target).cloned()
    {
        bodies.insert(BodyRef::first(feature.id()), built);
    }
    FeatureStatus::Suppressed
}

/// The status of a feature whose inputs are not all available, if any.
fn unavailable_input(
    document: &Document,
    index: usize,
    refs: &[(BodyRef, BodyUse)],
    records: &[FeatureRecord],
    bodies: &BTreeMap<BodyRef, BuiltBody>,
) -> Option<FeatureStatus> {
    for (body, _) in refs {
        let Some(position) = document.position(body.feature) else {
            return Some(FeatureStatus::Failed(FeatureFailure::Reference(
                IssueKind::UnknownFeature(body.feature),
            )));
        };
        if position >= index {
            return Some(FeatureStatus::Failed(FeatureFailure::Reference(
                IssueKind::ForwardReference(body.feature),
            )));
        }
        if bodies.contains_key(body) {
            continue;
        }
        let record = records.iter().find(|record| record.id == body.feature)?;
        return Some(match record.status {
            FeatureStatus::Ok => FeatureStatus::Failed(FeatureFailure::DanglingBody(*body)),
            _ => FeatureStatus::Skipped {
                input: body.feature,
            },
        });
    }
    None
}

/// The status of a feature whose profile sketch (own or pattern seed's) did
/// not regenerate, if any.
fn unavailable_sketch(
    document: &Document,
    feature: &Feature,
    records: &[FeatureRecord],
    sketches: &BTreeMap<FeatureId, SolvedSketch>,
) -> Option<FeatureStatus> {
    document
        .sketch_refs(feature)
        .into_iter()
        .find(|id| !sketches.contains_key(id))
        .map(|input| match records.iter().find(|r| r.id == input) {
            Some(_) => FeatureStatus::Skipped { input },
            None => {
                FeatureStatus::Failed(FeatureFailure::Reference(IssueKind::UnknownFeature(input)))
            }
        })
}

impl RegenResult {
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

    /// Whether every feature is `Ok` or `Suppressed`, every parameter
    /// evaluated, and the part was cleaned up.
    pub fn is_clean(&self) -> bool {
        self.parameter_errors.is_empty()
            && self.lifecycle_error.is_none()
            && self
                .records
                .iter()
                .all(|r| matches!(r.status, FeatureStatus::Ok | FeatureStatus::Suppressed))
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

    /// Tessellate a body.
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
