//! Rays, picking, nearest points, clearances, entity values and the
//! embedding check on a regenerated model, in persistent names.
//!
//! [`RegenResult::probe`] reads a live body once into a [`BodyProbe`], which
//! owns what it needs: it answers any number of questions, for the body as
//! it was, also after the model has been regenerated. Answers are the
//! facade's values (`kernel::BodyInquiry` states their tolerances) together
//! with the [`EntityName`] of what they are about, so a face picked now can
//! be found again after an edit. An entity on a face without a name has
//! none. Every facade refusal is a [`QueryError`].

use std::collections::HashMap;
use std::fmt;

use kernel::{
    BodyClearance, BodyEmbeddingFault, BodyEmbeddingOutcome, BodyEmbeddingRequest, BodyInquiry,
    BodyInquiryOutcome, BodyInquiryRequest, BoundaryEntity, CheckEntity, EdgeId, EdgeInquiry,
    EdgePoint, FaceInquiry, FacePoint, InquiryRefusal, NearestBoundaryPoint, PickAperture,
    PickedEntity, Point3, PointLocation, RayHit, Vec3, VertexId,
};

use crate::feature::BodyRef;
use crate::naming::edges::{EdgeRef, EdgeRefError};
use crate::naming::topology::resolve_unique;
use crate::naming::{EdgeName, FaceName, FaceNames, NameError, VertexName};
use crate::regen::{QueryError, RegenResult};

/// Persistent name of a face, an edge or a vertex.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum EntityName {
    /// A face.
    Face(FaceName),
    /// An edge.
    Edge(EdgeName),
    /// A vertex.
    Vertex(VertexName),
}

impl EntityName {
    /// The face name, if this names a face.
    pub const fn face(&self) -> Option<&FaceName> {
        match self {
            Self::Face(name) => Some(name),
            _ => None,
        }
    }
}

impl fmt::Display for EntityName {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Face(name) => name.fmt(f),
            Self::Edge(name) => name.fmt(f),
            Self::Vertex(name) => name.fmt(f),
        }
    }
}

/// An answer and the name of the entity it is about.
#[derive(Debug, Clone, PartialEq)]
pub struct Named<T> {
    /// The facade's answer.
    pub value: T,
    /// Name of its entity; absent next to a face without a name.
    pub name: Option<EntityName>,
}

/// Where a point lies relative to a body.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum NamedLocation {
    /// In the material.
    Inside,
    /// Off the material.
    Outside,
    /// On the boundary, on the entity of this name.
    OnBoundary(Option<EntityName>),
}

/// How two bodies lie to each other, and between which entities.
#[derive(Debug, Clone, PartialEq)]
pub struct NamedClearance {
    /// The facade's answer.
    pub clearance: BodyClearance,
    /// Names of the witnesses' entities, on the asking body and on the
    /// other; both absent for interfering bodies, which have no witnesses.
    pub between: [Option<EntityName>; 2],
}

/// Whether the boundary of a body meets itself only in the edges and
/// vertices its faces share.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum EmbeddingCheck {
    /// Certified: it does.
    Embedded,
    /// Certified: it does not.
    Violated {
        /// What is violated.
        fault: BodyEmbeddingFault,
        /// Names of the one or two entities involved.
        entities: Vec<Option<EntityName>>,
        /// A point where it happens.
        at: Point3,
    },
    /// Not decided.
    Undecided {
        /// The undecided question.
        reason: &'static str,
        /// Names of the one or two entities involved.
        entities: Vec<Option<EntityName>>,
        /// A point nearby, when one is known.
        near: Option<Point3>,
    },
    /// The body is outside the check's classes of geometry.
    OutsideDomain,
}

/// Names of every face, edge and vertex of one body.
#[derive(Debug, Clone)]
struct Directory {
    faces: FaceNames,
    edges: Vec<(EdgeId, Option<EdgeName>)>,
    vertices: Vec<(VertexId, Option<VertexName>)>,
    // Lookup only: positions in `edges` and `vertices`.
    edge_at: HashMap<EdgeId, usize>,
    vertex_at: HashMap<VertexId, usize>,
}

impl Directory {
    fn of(model: &RegenResult, body: BodyRef) -> Result<Directory, QueryError> {
        let faces = model.built(body)?.names.clone();
        let edges = model.edge_names(body)?;
        let vertices = model.vertex_names(body)?;
        let edge_at = (edges.iter().enumerate())
            .map(|(at, (edge, _))| (edge.clone(), at))
            .collect();
        let vertex_at = (vertices.iter().enumerate())
            .map(|(at, (vertex, _))| (vertex.clone(), at))
            .collect();
        Ok(Directory {
            faces,
            edges,
            vertices,
            edge_at,
            vertex_at,
        })
    }

    fn name(&self, entity: &BoundaryEntity) -> Option<EntityName> {
        match entity {
            BoundaryEntity::Face(face) => self.faces.name_of(face).cloned().map(EntityName::Face),
            BoundaryEntity::Edge(edge) => {
                let (_, name) = self.edges.get(*self.edge_at.get(edge)?)?;
                name.clone().map(EntityName::Edge)
            }
            BoundaryEntity::Vertex(vertex) => {
                let (_, name) = self.vertices.get(*self.vertex_at.get(vertex)?)?;
                name.clone().map(EntityName::Vertex)
            }
        }
    }

    fn checked(&self, entities: &[CheckEntity]) -> Vec<Option<EntityName>> {
        (entities.iter())
            .map(|entity| match entity {
                CheckEntity::Face(face) => self.name(&BoundaryEntity::Face(face.clone())),
                CheckEntity::Edge(edge) => self.name(&BoundaryEntity::Edge(edge.clone())),
                CheckEntity::Vertex(at) => self.name(&BoundaryEntity::Vertex(at.clone())),
                _ => None,
            })
            .collect()
    }
}

/// One body prepared for inquiries; see the module text.
#[derive(Debug, Clone)]
pub struct BodyProbe {
    body: BodyRef,
    inquiry: Box<BodyInquiry>,
    names: Directory,
}

type Answer<T> = Result<T, QueryError>;

impl BodyProbe {
    /// The body that was read.
    pub const fn body(&self) -> BodyRef {
        self.body
    }

    /// The facade's inquiry, for questions about facade identities.
    pub const fn inquiry(&self) -> &BodyInquiry {
        &self.inquiry
    }

    /// Persistent name of an entity of this body.
    pub fn name(&self, entity: &BoundaryEntity) -> Option<EntityName> {
        self.names.name(entity)
    }

    /// Every contact of a ray with the boundary, in order.
    pub fn ray_cast(&self, origin: Point3, direction: Vec3) -> Answer<Vec<Named<RayHit>>> {
        let hits = self.inquiry.ray_cast(origin, direction)?;
        Ok(hits
            .into_iter()
            .map(|hit| Named {
                name: self.name(&hit.entity),
                value: hit,
            })
            .collect())
    }

    /// What a selection ray means: the visible vertex within the aperture
    /// nearest to the ray, else the visible edge, else the first face hit.
    pub fn pick(
        &self,
        origin: Point3,
        direction: Vec3,
        aperture: PickAperture,
    ) -> Answer<Option<Named<PickedEntity>>> {
        let picked = self.inquiry.pick(origin, direction, aperture)?;
        Ok(picked.map(|picked| Named {
            name: self.name(&picked.entity),
            value: picked,
        }))
    }

    /// The boundary point nearest to `point`.
    pub fn closest_point(&self, point: Point3) -> Answer<Named<NearestBoundaryPoint>> {
        let near = self.inquiry.closest_point(point)?;
        Ok(Named {
            name: self.name(&near.entity),
            value: near,
        })
    }

    /// Distance of `point` from the boundary, negative in the material.
    pub fn signed_distance(&self, point: Point3) -> Answer<f64> {
        Ok(self.inquiry.signed_distance(point)?)
    }

    /// Whether `point` lies inside, outside or on the boundary.
    pub fn classify(&self, point: Point3) -> Answer<NamedLocation> {
        Ok(match self.inquiry.classify(point)? {
            PointLocation::Inside => NamedLocation::Inside,
            PointLocation::Outside => NamedLocation::Outside,
            PointLocation::OnBoundary(entity) => NamedLocation::OnBoundary(self.name(&entity)),
        })
    }

    /// Minimum distance to another body, contact, or interference. The
    /// bodies may come from different models.
    pub fn clearance(&self, other: &BodyProbe) -> Answer<NamedClearance> {
        let clearance = self.inquiry.clearance(&other.inquiry)?;
        let between = match &clearance {
            BodyClearance::Apart { witness, .. } | BodyClearance::Touching { witness } => {
                let [(_, here), (_, there)] = witness;
                [self.name(here), other.name(there)]
            }
            BodyClearance::Interfering { .. } => [None, None],
        };
        Ok(NamedClearance { clearance, between })
    }

    /// Carrier values, area, perimeter and extent of a face.
    pub fn face(&self, name: &FaceName) -> Answer<FaceInquiry> {
        let face = self.names.faces.resolve(name).map_err(QueryError::Name)?;
        Ok(self.inquiry.face(&face)?)
    }

    /// Normal and curvatures of a face at one of its points.
    pub fn face_at(&self, name: &FaceName, point: Point3) -> Answer<FacePoint> {
        let face = self.names.faces.resolve(name).map_err(QueryError::Name)?;
        Ok(self.inquiry.face_at(&face, point)?)
    }

    fn edge_id(&self, name: &EdgeName) -> Answer<EdgeId> {
        resolve_unique(&self.names.edges, name).map_err(QueryError::Name)
    }

    /// Carrier values, ends and length of an edge.
    pub fn edge(&self, name: &EdgeName) -> Answer<EdgeInquiry> {
        Ok(self.inquiry.edge(&self.edge_id(name)?)?)
    }

    /// Point, tangent and curvature of an edge at a fraction of its length.
    pub fn edge_at_fraction(&self, name: &EdgeName, fraction: f64) -> Answer<EdgePoint> {
        let edge = self.edge_id(name)?;
        Ok(self.inquiry.edge_at_fraction(&edge, fraction)?)
    }

    /// Position of a vertex.
    pub fn vertex(&self, name: &VertexName) -> Answer<Point3> {
        let vertex = resolve_unique(&self.names.vertices, name).map_err(QueryError::Name)?;
        Ok(self.inquiry.vertex(&vertex)?)
    }
}

impl RegenResult {
    /// Prepare a live body for rays, picking, nearest points, clearances
    /// and entity values.
    pub fn probe(&self, body: BodyRef) -> Result<BodyProbe, QueryError> {
        let id = self.built(body)?.body.clone();
        let part = self.session().part(self.part_id())?;
        let outcome = part
            .inquire_body(BodyInquiryRequest::new(id))?
            .into_result()?;
        match outcome {
            BodyInquiryOutcome::Ready(inquiry) => Ok(BodyProbe {
                body,
                inquiry,
                names: Directory::of(self, body)?,
            }),
            BodyInquiryOutcome::Refused(refusal) => Err(refusal.into()),
            _ => Err(InquiryRefusal::OutsideDomain.into()),
        }
    }

    /// The reference a feature needs to an edge of a live body, such as one
    /// just picked: its two faces and, where they share several edges, which
    /// of them it is.
    pub fn edge_ref(&self, body: BodyRef, edge: &EdgeName) -> Result<EdgeRef, QueryError> {
        let id = self.resolve_edge(body, edge)?;
        let (a, b) = match edge.faces.as_slice() {
            [a] => (a, a),
            [a, b, ..] => (a, b),
            [] => return Err(QueryError::Name(NameError::Dangling(edge.to_string()))),
        };
        let reference = EdgeRef::between(a.clone(), b.clone());
        let edges = self.edges_between(body, &reference)?;
        if edges.len() == 1 {
            return Ok(reference);
        }
        let nth = (0..).zip(&edges).find(|(_, found)| **found == id);
        match nth {
            Some((nth, _)) => Ok(EdgeRef::nth(a.clone(), b.clone(), nth)),
            None => Err(QueryError::Edge(EdgeRefError::NoSuchEdge {
                edge: reference,
                count: edges.len(),
            })),
        }
    }

    /// Decide whether the boundary of a live body is embedded.
    pub fn check_embedding(&self, body: BodyRef) -> Result<EmbeddingCheck, QueryError> {
        let id = self.built(body)?.body.clone();
        let part = self.session().part(self.part_id())?;
        let outcome = part
            .check_body_embedding(BodyEmbeddingRequest::new(id))?
            .into_result()?;
        Ok(match outcome {
            BodyEmbeddingOutcome::Embedded => EmbeddingCheck::Embedded,
            BodyEmbeddingOutcome::Violated(violation) => EmbeddingCheck::Violated {
                fault: violation.fault(),
                entities: Directory::of(self, body)?.checked(violation.entities()),
                at: violation.witness(),
            },
            BodyEmbeddingOutcome::Undecided(gap) => EmbeddingCheck::Undecided {
                reason: gap.reason(),
                entities: Directory::of(self, body)?.checked(gap.entities()),
                near: gap.near(),
            },
            _ => EmbeddingCheck::OutsideDomain,
        })
    }

    /// [`Self::check_embedding`] of every final body, in their order.
    pub fn check_embeddings(&self) -> Result<Vec<(BodyRef, EmbeddingCheck)>, QueryError> {
        (self.final_bodies().iter())
            .map(|body| Ok((*body, self.check_embedding(*body)?)))
            .collect()
    }
}
