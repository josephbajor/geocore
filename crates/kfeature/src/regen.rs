//! Deterministic from-scratch regeneration.
//!
//! [`Document::regenerate`] evaluates parameters, then builds every feature
//! in history order into a fresh facade session and part. Each feature's
//! inputs are the evaluated parameter scope plus the bodies produced
//! earlier; a per-feature cache keyed by those inputs could later skip
//! rebuilding unchanged prefixes without changing this structure.

use std::collections::BTreeMap;

use kernel::{
    BodyId, BodyMesh, BodyPropertiesOutcome, BodyPropertiesRefusal, BodyPropertiesRequest, EdgeId,
    ExportXtRequest, FaceId, Kernel, PartId, ScalarEnclosure, Session, TessOptions,
    TessellateBodyRequest, VertexId,
};

use crate::document::{Document, IssueKind};
use crate::exec::{BuiltBody, Context, execute};
use crate::expr::Scope;
use crate::failure::FeatureFailure;
use crate::feature::{BodyRef, BodyUse, Feature, FeatureId};
use crate::geom::GeomError;
use crate::naming::topology::{edge_names, resolve_unique, vertex_names};
use crate::naming::{EdgeName, FaceName, FaceNames, NameError, VertexName};
use crate::params::ParamError;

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
    final_bodies: Vec<BodyRef>,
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
            } else if let Some(status) = unavailable_input(self, index, &refs, &records, &bodies) {
                status
            } else {
                let mut ctx = Context {
                    session: &mut session,
                    part: part.clone(),
                    scope: &evaluation.scope,
                    document: self,
                    bodies: &bodies,
                };
                match execute(&mut ctx, feature) {
                    Ok(outputs) => {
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
        let final_bodies = records
            .iter()
            .flat_map(|record| record.outputs.iter().copied())
            .filter(|body| !consumed.contains(body))
            .collect();
        RegenResult {
            session,
            part,
            scope: evaluation.scope,
            parameter_errors: evaluation.errors,
            records,
            bodies,
            final_bodies,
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

    /// Whether every feature is `Ok` or `Suppressed` and every parameter
    /// evaluated.
    pub fn is_clean(&self) -> bool {
        self.parameter_errors.is_empty()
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

    /// Facade identity of a produced body.
    pub fn body(&self, body: BodyRef) -> Option<BodyId> {
        self.bodies.get(&body).map(|built| built.body.clone())
    }

    /// Face names of a produced body.
    pub fn face_names(&self, body: BodyRef) -> Option<&FaceNames> {
        self.bodies.get(&body).map(|built| &built.names)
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

    fn built(&self, body: BodyRef) -> Result<&BuiltBody, QueryError> {
        self.bodies.get(&body).ok_or(QueryError::UnknownBody(body))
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
