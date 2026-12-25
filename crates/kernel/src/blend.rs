//! Edge blends through the neutral modeling layer.
//!
//! A chamfer or a constant-radius fillet replaces sharp edges of a solid by
//! blend faces. The body is read into the neutral boundary form, each edge's
//! blend is made there by the general Boolean engine, and the result is
//! lowered and committed as a new body; the source body stays live. The Full
//! report of the result is returned as evidence and may be indeterminate,
//! and every face of the new body says which face, edge or vertex of the
//! source body it comes from.

use kcore::operation::OperationScope;
use kgeom::curve::Curve;
use kgeom::vec::Point3;
use kmodel::blend::{BlendDomain, BlendError, Blended, EdgeBlend, FaceOrigin};
use kmodel::brep::{Brep, BrepCurve, BrepSurface, EdgeIx, EdgeSpan, FaceIx};
use kmodel::embed::Entity;
use ktopo::store::Store;

use crate::boolean::{BooleanBudgetProfile, GeneralBooleanRefusal, validate_operand};
use crate::embedding::{BodyEmbeddingGap, BodyEmbeddingViolation};
use crate::lower::Lowered;
use crate::operation::{
    ChangeJournal, CheckEntity, OperationOutcome, OperationSettings, adapt_transaction_check,
};
use crate::{BodyCheckReport, BodyId, EdgeId, Error, FaceId, PartEdit, PartId, Result, VertexId};

/// The shape of an edge blend.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum EdgeBlendShape {
    /// A flat face meeting both neighbouring faces at `distance` from the
    /// edge.
    Chamfer {
        /// Distance from the edge along each neighbouring face.
        distance: f64,
    },
    /// A flat face at different distances on the two neighbours. Needs
    /// [`BlendEdgesRequest::with_reference_face`].
    ChamferDistances {
        /// Distance from the edge along the reference face.
        on_reference: f64,
        /// Distance from the edge along the other face.
        on_other: f64,
    },
    /// A flat face at `distance` on one neighbour and inclined to it. Needs
    /// [`BlendEdgesRequest::with_reference_face`].
    ChamferAngle {
        /// Distance from the edge along the reference face.
        distance: f64,
        /// Angle in radians between the chamfer and the reference face,
        /// inside the corner that is cut off (or filled).
        angle: f64,
    },
    /// A circular face of `radius` tangent to both neighbouring faces.
    Fillet {
        /// Blend radius.
        radius: f64,
    },
}

/// Request to blend edges of one solid body.
///
/// An edge can be blended when both its faces keep their shape along it:
/// straight edges between planes and cylinders parallel to them, and circles
/// or circular arcs between faces of revolution about the circle's axis
/// (planes across it, coaxial cylinders, cones and tori, spheres centred on
/// it). Chamfers that meet at a vertex mitre; three fillets that meet there
/// get the rolling ball's spherical corner.
#[derive(Debug, Clone, PartialEq)]
pub struct BlendEdgesRequest {
    body: BodyId,
    edges: Vec<EdgeId>,
    shape: EdgeBlendShape,
    reference: Option<FaceId>,
    settings: OperationSettings,
}

impl BlendEdgesRequest {
    /// Construct a request using default operation settings.
    pub fn new(body: BodyId, edges: Vec<EdgeId>, shape: EdgeBlendShape) -> Self {
        Self {
            body,
            edges,
            shape,
            reference: None,
            settings: OperationSettings::default(),
        }
    }

    /// Name the face the sizes of an unequal chamfer are measured on. Every
    /// blended edge must bound it; symmetric shapes ignore it.
    pub fn with_reference_face(mut self, face: FaceId) -> Self {
        self.reference = Some(face);
        self
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Body whose edges are blended.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    /// Edges to blend.
    pub fn edges(&self) -> &[EdgeId] {
        &self.edges
    }

    /// Blend shape.
    pub const fn shape(&self) -> EdgeBlendShape {
        self.shape
    }

    /// Face the sizes of an unequal chamfer are measured on.
    pub const fn reference_face(&self) -> Option<&FaceId> {
        self.reference.as_ref()
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// Why an edge cannot be blended.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BlendEdgeFault {
    /// The edge is neither a straight segment nor a circle or circular arc.
    Carrier,
    /// A neighbouring face does not keep its shape along the edge: it is no
    /// plane or cylinder parallel to a straight edge, or no face of
    /// revolution about a circular edge's axis.
    Faces,
    /// The faces meet smoothly: there is nothing to blend.
    Smooth,
    /// The faces meet at a knife edge.
    Sharp,
    /// The faces at an end of the edge are outside the supported layouts.
    End,
    /// Three or more fillets meet at a vertex with more than three faces, or
    /// where no ball touches all three.
    Corner,
}

/// Why a blend built nothing.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BlendRefusal {
    /// No edge was named.
    NoEdges,
    /// The blend size is not finite and positive.
    InvalidSize,
    /// The body has a carrier or boundary form the neutral layer does not
    /// read.
    BodyOutsideDomain,
    /// A named edge is not an edge of the body.
    EdgeNotOnBody {
        /// The edge.
        edge: EdgeId,
    },
    /// An edge is named twice.
    DuplicateEdge {
        /// The edge.
        edge: EdgeId,
    },
    /// An unequal chamfer was asked for without a reference face.
    NoReferenceFace,
    /// The reference face is not a face of the body.
    FaceNotOnBody {
        /// The face.
        face: FaceId,
    },
    /// A named edge does not lie between the reference face and another
    /// face.
    EdgeOffReferenceFace {
        /// The edge.
        edge: EdgeId,
    },
    /// An edge is outside the supported configurations.
    EdgeOutsideDomain {
        /// The edge.
        edge: EdgeId,
        /// What rules it out.
        fault: BlendEdgeFault,
    },
    /// The blend's own geometry cannot be generated at this size (for
    /// example it would reach the axis of a circular edge).
    ToolRejected {
        /// The edge.
        edge: EdgeId,
    },
    /// The general Boolean engine refused to apply an edge's blend.
    EngineRefused {
        /// The edge.
        edge: EdgeId,
        /// The engine's reason.
        reason: GeneralBooleanRefusal,
    },
    /// The blend is larger than a neighbouring face or runs into other
    /// geometry.
    Interference {
        /// The edge.
        edge: EdgeId,
    },
    /// Certified: the blended boundary would touch or pass through itself.
    /// The entities are those of the source body the faces that meet come
    /// from.
    NotEmbedded(BodyEmbeddingViolation),
    /// Whether the blended boundary meets itself could not be decided.
    EmbeddingUndecided(Box<BodyEmbeddingGap>),
    /// The result boundary could not be lowered into checked topology.
    LoweringRejected,
    /// The lowered candidate failed Fast validation and was rolled back.
    CandidateTopologyInvalid {
        /// Proven topology fault count.
        fault_count: usize,
    },
    /// Full checking proved a fault in the candidate, which was rolled back.
    FullValidationRejected {
        /// Full evidence; the body identities are stale.
        reports: Vec<BodyCheckReport>,
    },
}

/// An entity of the source body that a face of a blended body comes from.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum BlendSource {
    /// The face is (a piece of) this face.
    Face(FaceId),
    /// The face blends this edge.
    Edge(EdgeId),
    /// The face rounds or turns around the corner that was at this vertex.
    Vertex(VertexId),
}

/// A face of a blended body with what it comes from.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BlendedFace {
    face: FaceId,
    sources: Vec<BlendSource>,
}

impl BlendedFace {
    /// The face, on the blended body.
    pub const fn face(&self) -> &FaceId {
        &self.face
    }

    /// The entities of the source body it comes from. Several when pieces
    /// from several places became one face, or when the source held one
    /// geometric face or edge in several pieces.
    pub fn sources(&self) -> &[BlendSource] {
        &self.sources
    }

    /// Whether the blend made this face: it comes from edges or vertices
    /// only.
    pub fn is_created(&self) -> bool {
        !self
            .sources
            .iter()
            .any(|source| matches!(source, BlendSource::Face(_)))
    }
}

/// A committed blend.
#[derive(Debug)]
pub struct BlendCreated {
    body: BodyId,
    faces: Vec<BlendedFace>,
    journal: ChangeJournal,
    reports: Vec<BodyCheckReport>,
}

impl BlendCreated {
    /// The blended body. The source body is still live.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    /// Every face of the blended body with what it comes from.
    pub fn faces(&self) -> &[BlendedFace] {
        &self.faces
    }

    /// Deterministic committed mutation evidence.
    pub const fn journal(&self) -> &ChangeJournal {
        &self.journal
    }

    /// Full evidence for the blended body; empty when the Full proof
    /// exhausted its work budget and the commit rests on the Fast check.
    pub fn reports(&self) -> &[BodyCheckReport] {
        &self.reports
    }
}

/// Complete value outcome of an edge blend.
#[derive(Debug)]
#[non_exhaustive]
pub enum BlendOutcome {
    /// The blended solid was committed as a new body.
    Created(BlendCreated),
    /// Nothing was committed; the reason is explicit.
    Refused(BlendRefusal),
}

impl BlendOutcome {
    /// Blended body, when the operation succeeded.
    pub fn body(&self) -> Option<BodyId> {
        match self {
            Self::Created(created) => Some(created.body()),
            Self::Refused(_) => None,
        }
    }

    /// Committed result, absent after a refusal.
    pub fn into_created(self) -> Option<BlendCreated> {
        match self {
            Self::Created(created) => Some(created),
            Self::Refused(_) => None,
        }
    }

    /// Refusal, absent after success.
    pub const fn refusal(&self) -> Option<&BlendRefusal> {
        match self {
            Self::Created(_) => None,
            Self::Refused(refusal) => Some(refusal),
        }
    }
}

impl PartEdit<'_> {
    /// Chamfer or fillet edges of a solid body.
    ///
    /// Wrong-part and stale identities are rejected before operation
    /// settings are validated. The source body remains live; on success the
    /// blended solid is committed atomically as a new body. A blend that
    /// cannot be made is a typed refusal and leaves the part unchanged.
    pub fn blend_edges(
        &mut self,
        request: BlendEdgesRequest,
    ) -> Result<OperationOutcome<BlendOutcome>> {
        let BlendEdgesRequest {
            body,
            edges,
            shape,
            reference,
            settings,
        } = request;
        validate_operand(self, &body)?;
        for edge in &edges {
            if edge.part() != &self.id {
                return Err(Error::WrongPart {
                    expected: self.id.clone(),
                    actual: edge.part().clone(),
                });
            }
        }
        if let Some(face) = &reference
            && face.part() != &self.id
        {
            return Err(Error::WrongPart {
                expected: self.id.clone(),
                actual: face.part().clone(),
            });
        }
        let tolerances = settings.tolerances();
        let context = settings.context(self.policy)?.with_family_budget_defaults(
            crate::lower::general_budget_defaults(&BooleanBudgetProfile::v1_defaults()),
        );
        let mut scope = OperationScope::new(&context);
        let part = self.id.clone();
        let result = (|| -> Result<BlendOutcome> {
            let refused = |refusal| Ok(BlendOutcome::Refused(refusal));
            if edges.is_empty() {
                return refused(BlendRefusal::NoEdges);
            }
            let Ok(brep) = kmodel::extract::extract_solid(&self.state.store, body.raw()) else {
                return refused(BlendRefusal::BodyOutsideDomain);
            };
            // Each store edge names the neutral edge read from it.
            let mut indices: Vec<EdgeIx> = Vec::with_capacity(edges.len());
            let mut named: Vec<&EdgeId> = Vec::with_capacity(edges.len());
            for (position, edge) in edges.iter().enumerate() {
                if edges[..position].contains(edge) {
                    return refused(BlendRefusal::DuplicateEdge { edge: edge.clone() });
                }
                let Some(index) = brep
                    .edges
                    .iter()
                    .position(|candidate| candidate.sources.contains(&edge.raw()))
                else {
                    return refused(BlendRefusal::EdgeNotOnBody { edge: edge.clone() });
                };
                // Pieces of one closed edge name the same neutral edge.
                if !indices.contains(&EdgeIx(index)) {
                    indices.push(EdgeIx(index));
                    named.push(edge);
                }
            }
            let shape = match neutral_shape(&brep, shape, reference.as_ref()) {
                Ok(shape) => shape,
                Err(refusal) => return refused(refusal),
            };
            let blended = match kmodel::blend::blend_edges_traced(&brep, &indices, shape) {
                Ok(blended) => blended,
                Err(error) => {
                    let name = |index: EdgeIx| {
                        indices
                            .iter()
                            .position(|candidate| *candidate == index)
                            .map_or_else(|| edges[0].clone(), |at| named[at].clone())
                    };
                    return refused(refusal_of(error, name, |origins| {
                        origin_entities(&part, &brep, origins)
                    }));
                }
            };
            if blended.brep.solids.len() != 1 {
                return refused(BlendRefusal::LoweringRejected);
            }
            let lowered =
                crate::lower::commit_lowered(self, &[&blended.brep], tolerances, &mut scope)?;
            match lowered {
                Lowered::Committed {
                    bodies,
                    journal,
                    checks,
                } => {
                    let [raw] = bodies[..] else {
                        return Err(kcore::error::Error::InvalidGeometry {
                            reason: "a one-solid blend lowered to several bodies",
                        }
                        .into());
                    };
                    Ok(BlendOutcome::Created(BlendCreated {
                        body: BodyId::new(part.clone(), raw),
                        faces: face_sources(&self.state.store, raw, &brep, &blended, &part),
                        journal: ChangeJournal::from_raw(part.clone(), journal),
                        reports: checks
                            .iter()
                            .map(|check| adapt_transaction_check(&part, check))
                            .collect(),
                    }))
                }
                Lowered::LoweringRejected(_) => refused(BlendRefusal::LoweringRejected),
                Lowered::FastFaults(fault_count) => {
                    refused(BlendRefusal::CandidateTopologyInvalid { fault_count })
                }
                Lowered::FullFaults(checks) => refused(BlendRefusal::FullValidationRejected {
                    reports: checks
                        .iter()
                        .map(|check| adapt_transaction_check(&part, check))
                        .collect(),
                }),
            }
        })();
        Ok(scope.finish_typed(result))
    }
}

/// The neutral blend asked for, with its reference face looked up.
fn neutral_shape(
    brep: &Brep,
    shape: EdgeBlendShape,
    reference: Option<&FaceId>,
) -> core::result::Result<EdgeBlend, BlendRefusal> {
    let on = || {
        let face = reference.ok_or(BlendRefusal::NoReferenceFace)?;
        brep.faces
            .iter()
            .position(|candidate| candidate.sources.contains(&face.raw()))
            .map(FaceIx)
            .ok_or_else(|| BlendRefusal::FaceNotOnBody { face: face.clone() })
    };
    Ok(match shape {
        EdgeBlendShape::Chamfer { distance } => EdgeBlend::Chamfer { distance },
        EdgeBlendShape::ChamferDistances {
            on_reference,
            on_other,
        } => EdgeBlend::ChamferDistances {
            on: on()?,
            distances: [on_reference, on_other],
        },
        EdgeBlendShape::ChamferAngle { distance, angle } => EdgeBlend::ChamferAngle {
            on: on()?,
            distance,
            angle,
        },
        EdgeBlendShape::Fillet { radius } => EdgeBlend::Fillet { radius },
    })
}

/// The source body's entities behind two origins.
fn origin_entities(
    part: &PartId,
    brep: &Brep,
    origins: [Option<FaceOrigin>; 2],
) -> Vec<CheckEntity> {
    let entity = |origin| match origin {
        FaceOrigin::Face(face) => Entity::Face(face),
        FaceOrigin::Edge(edge) => Entity::Edge(edge),
        FaceOrigin::Vertex(vertex) => Entity::Vertex(vertex),
    };
    let named = origins.map(|origin| origin.map(entity));
    match (named[0].or(named[1]), named[1].or(named[0])) {
        (Some(a), Some(b)) => crate::embedding::stored(part, brep, [a, b]),
        _ => Vec::new(),
    }
}

/// The refusal for a neutral blend error; `name` finds the caller's edge
/// and `behind` the entities behind origins of created faces.
fn refusal_of(
    error: BlendError,
    name: impl Fn(EdgeIx) -> EdgeId,
    behind: impl Fn([Option<FaceOrigin>; 2]) -> Vec<CheckEntity>,
) -> BlendRefusal {
    match error {
        BlendError::NotEmbedded { kind, between, at } => {
            BlendRefusal::NotEmbedded(BodyEmbeddingViolation::refused(kind, behind(between), at))
        }
        BlendError::EmbeddingUndecided {
            what,
            between,
            near,
        } => BlendRefusal::EmbeddingUndecided(Box::new(BodyEmbeddingGap::refused(
            what,
            behind(between),
            near,
        ))),
        BlendError::InvalidSize => BlendRefusal::InvalidSize,
        BlendError::InvalidIndex => BlendRefusal::BodyOutsideDomain,
        BlendError::DuplicateEdge { edge } => BlendRefusal::DuplicateEdge { edge: name(edge) },
        BlendError::ReferenceFace { edge } => {
            BlendRefusal::EdgeOffReferenceFace { edge: name(edge) }
        }
        BlendError::OutsideDomain { edge, reason } => BlendRefusal::EdgeOutsideDomain {
            edge: name(edge),
            fault: match reason {
                BlendDomain::Carrier => BlendEdgeFault::Carrier,
                BlendDomain::Faces => BlendEdgeFault::Faces,
                BlendDomain::Smooth => BlendEdgeFault::Smooth,
                BlendDomain::Sharp => BlendEdgeFault::Sharp,
                BlendDomain::End => BlendEdgeFault::End,
                BlendDomain::Corner => BlendEdgeFault::Corner,
            },
        },
        BlendError::Tool { edge, .. } => BlendRefusal::ToolRejected { edge: name(edge) },
        BlendError::Boolean { edge, error } => BlendRefusal::EngineRefused {
            edge: name(edge),
            reason: GeneralBooleanRefusal::from_engine(error),
        },
        BlendError::Interference { edge } | BlendError::Measure { edge } => {
            BlendRefusal::Interference { edge: name(edge) }
        }
    }
}

/// Points by which an edge is recognized in another reading of the same
/// solid: its middle and ends, or a ring's centre and a point across it.
fn edge_marks(brep: &Brep, edge: usize) -> Option<[Point3; 3]> {
    let data = &brep.edges[edge];
    let curve: &dyn Curve = match &brep.curves[data.curve.0] {
        BrepCurve::Line(line) => line,
        BrepCurve::Circle(circle) => circle,
        BrepCurve::Ellipse(ellipse) => ellipse,
        _ => return None,
    };
    Some(match data.span {
        EdgeSpan::Bounded { range, vertices } => {
            let [a, b] = vertices.map(|vertex| brep.vertices[vertex.0].point);
            [curve.eval(0.5 * (range.0 + range.1)), a, b]
        }
        EdgeSpan::Ring => {
            let half = 0.5 * core::f64::consts::TAU;
            let across = curve.eval(0.0);
            let center = across + (curve.eval(half) - across) * 0.5;
            [center, across, across]
        }
    })
}

/// Read the committed body back and carry each neutral face's origins to
/// the store faces that hold it.
///
/// Lowering keeps the faces and their order but not the neutral indices, so
/// each face read back is matched to a face of `made` on the same carrier
/// class with the same edges; faces that agree in both (two caps of one
/// sphere) are told apart by their order. Should a face not be recognized,
/// its sources stay empty.
fn face_sources(
    store: &Store,
    body: ktopo::entity::BodyId,
    source: &Brep,
    made: &Blended,
    part: &PartId,
) -> Vec<BlendedFace> {
    let Ok(read) = kmodel::extract::extract_solid(store, body) else {
        return Vec::new();
    };
    let near = |a: Point3, b: Point3| a.dist(b) <= 1.0e-6;
    let same_edge = |a: usize, b: usize| {
        let ring = |brep: &Brep, edge: usize| matches!(brep.edges[edge].span, EdgeSpan::Ring);
        let (Some(p), Some(q)) = (edge_marks(&made.brep, a), edge_marks(&read, b)) else {
            return false;
        };
        if ring(&made.brep, a) || ring(&read, b) {
            // The two may start anywhere on the ring.
            let radius = |m: [Point3; 3]| m[0].dist(m[1]);
            return ring(&made.brep, a) == ring(&read, b)
                && near(p[0], q[0])
                && (radius(p) - radius(q)).abs() <= 1.0e-6;
        }
        near(p[0], q[0])
            && ((near(p[1], q[1]) && near(p[2], q[2])) || (near(p[1], q[2]) && near(p[2], q[1])))
    };
    let uses = |brep: &Brep, face: usize| -> Vec<usize> {
        let loops = brep.faces[face].loops.iter();
        loops
            .flat_map(|lp| lp.uses.iter().map(|use_| use_.edge.0))
            .collect()
    };
    let class = |brep: &Brep, face: usize| -> core::mem::Discriminant<BrepSurface> {
        core::mem::discriminant(&brep.surfaces[brep.faces[face].surface.0])
    };
    let same_face = |a: usize, b: usize| {
        let (p, q) = (uses(&made.brep, a), uses(&read, b));
        class(&made.brep, a) == class(&read, b)
            && p.len() == q.len()
            && p.iter().all(|a| q.iter().any(|b| same_edge(*a, *b)))
    };
    let mut taken = vec![false; made.brep.faces.len()];
    let mut out = Vec::new();
    for face in 0..read.faces.len() {
        let found = (face < taken.len() && !taken[face] && same_face(face, face))
            .then_some(face)
            .or_else(|| (0..taken.len()).find(|&at| !taken[at] && same_face(at, face)));
        let mut sources = Vec::new();
        if let Some(at) = found {
            taken[at] = true;
            for origin in &made.origins[at] {
                match origin {
                    FaceOrigin::Face(face) => sources.extend(
                        source.faces[face.0]
                            .sources
                            .iter()
                            .map(|raw| BlendSource::Face(FaceId::new(part.clone(), *raw))),
                    ),
                    FaceOrigin::Edge(edge) => sources.extend(
                        source.edges[edge.0]
                            .sources
                            .iter()
                            .map(|raw| BlendSource::Edge(EdgeId::new(part.clone(), *raw))),
                    ),
                    FaceOrigin::Vertex(vertex) => sources.extend(
                        source.vertices[vertex.0]
                            .source
                            .iter()
                            .map(|raw| BlendSource::Vertex(VertexId::new(part.clone(), *raw))),
                    ),
                }
            }
        }
        for raw in &read.faces[face].sources {
            out.push(BlendedFace {
                face: FaceId::new(part.clone(), *raw),
                sources: sources.clone(),
            });
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        AnalyticCurve, BlockRequest, BooleanBodiesRequest, BooleanOperation, BooleanStrategy,
        CheckBodyRequest, CheckLevel, CheckOutcome, CylinderRequest, DeleteBodyRequest,
        ExportStepRequest, Frame, ImportStepRequest, Kernel, MeasureBodyRequest, Session,
        SphereRequest, TessOptions, TessellateBodyRequest, Vec3,
    };

    const PI: f64 = core::f64::consts::PI;

    fn frames() -> [Frame; 2] {
        [
            Frame::world(),
            Frame::new(
                Point3::new(0.3, -1.2, 2.5),
                Vec3::new(0.36, 0.48, 0.8),
                Vec3::new(0.8, -0.6, 0.0),
            )
            .unwrap(),
        ]
    }

    fn near(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-9
    }

    /// What a test can see of an edge, in the coordinates of `frame`.
    struct Seen {
        /// End points; empty for a closed edge without a vertex.
        ends: Vec<[f64; 3]>,
        /// Centre and radius, for a circular edge.
        circle: Option<([f64; 3], f64)>,
    }

    fn edges_where(
        session: &Session,
        part: &PartId,
        body: &BodyId,
        frame: &Frame,
        wanted: impl Fn(&Seen) -> bool,
    ) -> Vec<EdgeId> {
        let part = session.part(part.clone()).unwrap();
        let local = |point: Point3| {
            let v = frame.to_local(point);
            [v.x, v.y, v.z]
        };
        let body = part.body(body.clone()).unwrap();
        let mut found = Vec::new();
        for edge in body.edges().unwrap() {
            let view = part.edge(edge.clone()).unwrap();
            let ends = view
                .vertices()
                .into_iter()
                .flatten()
                .map(|vertex| local(part.vertex(vertex).unwrap().position().unwrap()))
                .collect();
            let circle = view
                .curve()
                .and_then(|curve| part.curve(curve).unwrap().analytic())
                .and_then(|curve| match curve {
                    AnalyticCurve::Circle { frame, radius } => {
                        Some((local(frame.origin()), radius))
                    }
                    _ => None,
                });
            if wanted(&Seen { ends, circle }) {
                found.push(edge);
            }
        }
        found
    }

    fn block(session: &mut Session, part: &PartId, frame: Frame, extents: [f64; 3]) -> BodyId {
        session
            .edit_part(part.clone())
            .unwrap()
            .create_block(BlockRequest::new(frame, extents))
            .unwrap()
            .into_result()
            .unwrap()
            .body()
    }

    fn blend(
        session: &mut Session,
        part: &PartId,
        body: &BodyId,
        edges: Vec<EdgeId>,
        shape: EdgeBlendShape,
    ) -> BlendOutcome {
        session
            .edit_part(part.clone())
            .unwrap()
            .blend_edges(BlendEdgesRequest::new(body.clone(), edges, shape))
            .unwrap()
            .into_result()
            .unwrap()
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

    fn assert_measures(name: &str, measured: (f64, f64), volume: f64, area: f64) {
        assert!(
            (measured.0 - volume).abs() <= 1e-10 * volume,
            "{name}: volume {} vs {volume}",
            measured.0
        );
        assert!(
            (measured.1 - area).abs() <= 1e-10 * area,
            "{name}: area {} vs {area}",
            measured.1
        );
    }

    /// One upright edge of a block, chamfered and filleted: the section
    /// removed is a right triangle or a square less a quarter disc.
    #[test]
    fn a_block_edge_is_chamfered_and_filleted() {
        let (dx, dy, dz, size) = (4.0, 3.0, 2.0, 0.5);
        let (volume, area) = (dx * dy * dz, 2.0 * (dx * dy + dy * dz + dz * dx));
        let cases = [
            (
                EdgeBlendShape::Chamfer { distance: size },
                0.5 * size * size,
                2.0_f64.sqrt() * size,
            ),
            (
                EdgeBlendShape::Fillet { radius: size },
                (1.0 - 0.25 * PI) * size * size,
                0.5 * PI * size,
            ),
        ];
        for frame in frames() {
            for (shape, section, across) in cases {
                let mut session = Kernel::new().create_session();
                let part = session.create_part();
                let solid = block(&mut session, &part, frame, [dx, dy, dz]);
                let upright = edges_where(&session, &part, &solid, &frame, |edge| {
                    edge.ends
                        .iter()
                        .all(|end| near(end[0], 2.0) && near(end[1], 1.5))
                });
                assert_eq!(upright.len(), 1);
                let outcome = blend(&mut session, &part, &solid, upright, shape);
                let blended = outcome
                    .body()
                    .unwrap_or_else(|| panic!("{shape:?}: {:?}", outcome.refusal()));
                assert_measures(
                    &format!("{shape:?}"),
                    measure(&session, &part, &blended),
                    volume - section * dz,
                    area - 2.0 * size * dz + across * dz - 2.0 * section,
                );
                let view = session.part(part.clone()).unwrap();
                assert_eq!(
                    view.body(blended.clone()).unwrap().faces().unwrap().count(),
                    7
                );
                let fast = view
                    .check_body(CheckBodyRequest::new(blended.clone(), CheckLevel::Fast))
                    .unwrap()
                    .into_result()
                    .unwrap();
                assert_eq!(fast.outcome(), CheckOutcome::Valid);
                // The faceted volume approaches the closed form.
                let mesh = view
                    .tessellate_body(TessellateBodyRequest::new(
                        blended.clone(),
                        TessOptions {
                            chord_tol: 1e-3,
                            max_edge_len: None,
                        },
                    ))
                    .unwrap()
                    .into_result()
                    .unwrap();
                let exact = volume - section * dz;
                assert!((mesh.enclosed_volume() - exact).abs() <= 2e-3 * exact);
                // The source body is still there and can be deleted.
                assert_eq!(view.bodies().count(), 2);
                session
                    .edit_part(part.clone())
                    .unwrap()
                    .delete_body(DeleteBodyRequest::new(solid))
                    .unwrap()
                    .into_result()
                    .unwrap();
                assert_measures(
                    "after deleting the source",
                    measure(&session, &part, &blended),
                    volume - section * dz,
                    area - 2.0 * size * dz + across * dz - 2.0 * section,
                );
            }
        }
    }

    /// A drilled plate: both rims of the hole chamfered, then the four
    /// upright edges of the plate filleted, then written and read as STEP.
    #[test]
    fn a_drilled_plate_is_blended_in_two_steps_and_exchanged() {
        let (dx, dy, dz, bore, d, r) = (6.0, 5.0, 1.0, 1.5, 0.2, 0.75);
        for frame in frames() {
            let mut session = Kernel::new().create_session();
            let part = session.create_part();
            let plate = block(&mut session, &part, frame, [dx, dy, dz]);
            let drill = session
                .edit_part(part.clone())
                .unwrap()
                .create_cylinder(CylinderRequest::new(
                    frame.with_origin(frame.point_at(0.0, 0.0, -2.0)),
                    bore,
                    4.0,
                ))
                .unwrap()
                .into_result()
                .unwrap()
                .body();
            let drilled = session
                .edit_part(part.clone())
                .unwrap()
                .boolean_bodies(
                    BooleanBodiesRequest::new(BooleanOperation::Subtract, plate, drill)
                        .with_strategy(BooleanStrategy::General),
                )
                .unwrap()
                .into_result()
                .unwrap();
            let crate::BooleanOutcome::Success(crate::BooleanResult::Created(drilled)) = drilled
            else {
                panic!("drilling was refused");
            };
            let drilled = drilled.bodies()[0].clone();

            let rims = edges_where(&session, &part, &drilled, &frame, |edge| {
                edge.circle.is_some_and(|(_, radius)| near(radius, bore))
            });
            assert!(!rims.is_empty());
            let outcome = blend(
                &mut session,
                &part,
                &drilled,
                rims,
                EdgeBlendShape::Chamfer { distance: d },
            );
            let chamfered = outcome
                .body()
                .unwrap_or_else(|| panic!("rims: {:?}", outcome.refusal()));
            // Pappus: each rim loses a triangle of area d²/2 whose centroid
            // is d/3 outside the bore; a cone band replaces two strips.
            let ring = 2.0 * PI * 0.5 * d * d * (bore + d / 3.0);
            let volume = dx * dy * dz - PI * bore * bore * dz - 2.0 * ring;
            let area = 2.0 * (dx * dy - PI * bore * bore)
                + 2.0 * (dx + dy) * dz
                + 2.0 * PI * bore * dz
                + 2.0
                    * (PI * (2.0 * bore + d) * 2.0_f64.sqrt() * d
                        - PI * ((bore + d).powi(2) - bore * bore)
                        - 2.0 * PI * bore * d);
            assert_measures(
                "chamfered rims",
                measure(&session, &part, &chamfered),
                volume,
                area,
            );

            let upright = edges_where(&session, &part, &chamfered, &frame, |edge| {
                edge.ends.len() == 2
                    && near(edge.ends[0][0], edge.ends[1][0])
                    && near(edge.ends[0][1], edge.ends[1][1])
                    && near(edge.ends[0][0].abs(), 3.0)
                    && near(edge.ends[0][1].abs(), 2.5)
            });
            assert_eq!(upright.len(), 4);
            let outcome = blend(
                &mut session,
                &part,
                &chamfered,
                upright,
                EdgeBlendShape::Fillet { radius: r },
            );
            let rounded = outcome
                .body()
                .unwrap_or_else(|| panic!("corners: {:?}", outcome.refusal()));
            let corners = (4.0 - PI) * r * r;
            let volume = volume - corners * dz;
            let area = area - 2.0 * corners + (2.0 * PI * r - 8.0 * r) * dz;
            assert_measures(
                "rounded corners",
                measure(&session, &part, &rounded),
                volume,
                area,
            );

            // Through STEP and back.
            let text = session
                .part(part.clone())
                .unwrap()
                .export_step(ExportStepRequest::new(vec![rounded.clone()]))
                .unwrap()
                .into_result()
                .unwrap()
                .written()
                .expect("exported")
                .text()
                .to_owned();
            let copy = session.create_part();
            let imported = session
                .edit_part(copy.clone())
                .unwrap()
                .import_step(ImportStepRequest::new(text.as_bytes()))
                .unwrap()
                .into_result()
                .unwrap();
            let bodies = imported.imported().expect("imported").bodies().to_vec();
            assert_eq!(bodies.len(), 1);
            assert_measures(
                "re-imported",
                measure(&session, &copy, &bodies[0]),
                volume,
                area,
            );
        }
    }

    #[test]
    fn blends_that_cannot_be_made_are_refused_and_change_nothing() {
        let frame = Frame::world();
        let mut session = Kernel::new().create_session();
        let part = session.create_part();
        let solid = block(&mut session, &part, frame, [4.0, 3.0, 2.0]);
        let other = block(
            &mut session,
            &part,
            frame.with_origin(Point3::new(10.0, 0.0, 0.0)),
            [1.0, 1.0, 1.0],
        );
        let upright = edges_where(&session, &part, &solid, &frame, |edge| {
            edge.ends
                .iter()
                .all(|end| near(end[0], 2.0) && near(end[1], 1.5))
        });
        let foreign = edges_where(&session, &part, &other, &frame, |_| true);
        let chamfer = |distance: f64| EdgeBlendShape::Chamfer { distance };
        let edge = upright[0].clone();

        let cases: [(Vec<EdgeId>, EdgeBlendShape, BlendRefusal); 6] = [
            (Vec::new(), chamfer(0.2), BlendRefusal::NoEdges),
            (upright.clone(), chamfer(0.0), BlendRefusal::InvalidSize),
            (
                upright.clone(),
                EdgeBlendShape::Fillet { radius: f64::NAN },
                BlendRefusal::InvalidSize,
            ),
            (
                vec![foreign[0].clone()],
                chamfer(0.2),
                BlendRefusal::EdgeNotOnBody {
                    edge: foreign[0].clone(),
                },
            ),
            (
                vec![edge.clone(), edge.clone()],
                chamfer(0.2),
                BlendRefusal::DuplicateEdge { edge: edge.clone() },
            ),
            // Wider than the face beside the edge.
            (
                upright.clone(),
                chamfer(3.5),
                BlendRefusal::Interference { edge: edge.clone() },
            ),
        ];
        for (edges, shape, expected) in cases {
            let outcome = blend(&mut session, &part, &solid, edges, shape);
            assert_eq!(outcome.refusal(), Some(&expected));
            assert_eq!(session.part(part.clone()).unwrap().bodies().count(), 2);
        }

        // An edge of another part is an identity error, not a refusal.
        let elsewhere = session.create_part();
        let stray = block(&mut session, &elsewhere, frame, [1.0, 1.0, 1.0]);
        let stray_edges = edges_where(&session, &elsewhere, &stray, &frame, |_| true);
        let result = session
            .edit_part(part.clone())
            .unwrap()
            .blend_edges(BlendEdgesRequest::new(
                solid,
                vec![stray_edges[0].clone()],
                chamfer(0.2),
            ));
        assert!(matches!(result, Err(Error::WrongPart { .. })));
    }

    fn subtract(session: &mut Session, part: &PartId, a: BodyId, b: BodyId) -> BodyId {
        let outcome = session
            .edit_part(part.clone())
            .unwrap()
            .boolean_bodies(
                BooleanBodiesRequest::new(BooleanOperation::Subtract, a, b)
                    .with_strategy(BooleanStrategy::General),
            )
            .unwrap()
            .into_result()
            .unwrap();
        let crate::BooleanOutcome::Success(crate::BooleanResult::Created(made)) = outcome else {
            panic!("subtraction was refused");
        };
        made.bodies()[0].clone()
    }

    /// Volume and area after writing the body as STEP and reading it back.
    fn exchanged(session: &mut Session, part: &PartId, body: &BodyId) -> (f64, f64) {
        let text = session
            .part(part.clone())
            .unwrap()
            .export_step(ExportStepRequest::new(vec![body.clone()]))
            .unwrap()
            .into_result()
            .unwrap()
            .written()
            .expect("exported")
            .text()
            .to_owned();
        let copy = session.create_part();
        let imported = session
            .edit_part(copy.clone())
            .unwrap()
            .import_step(ImportStepRequest::new(text.as_bytes()))
            .unwrap()
            .into_result()
            .unwrap();
        let bodies = imported.imported().expect("imported").bodies().to_vec();
        assert_eq!(bodies.len(), 1);
        measure(session, &copy, &bodies[0])
    }

    /// How often `source` is the only source of a face.
    fn made_from(created: &BlendCreated, source: &BlendSource) -> usize {
        let faces = created.faces().iter();
        faces
            .filter(|face| face.sources() == core::slice::from_ref(source))
            .count()
    }

    /// Three fillets at one corner of a block: three faces from edges, one
    /// from the vertex, six from the block's own faces.
    #[test]
    fn every_face_of_a_blend_names_its_source() {
        let r = 0.4;
        for frame in frames() {
            let mut session = Kernel::new().create_session();
            let part = session.create_part();
            let solid = block(&mut session, &part, frame, [4.0, 3.0, 2.0]);
            let corner = [2.0, 1.5, 1.0];
            let at_corner = |end: &[f64; 3]| (0..3).all(|i| near(end[i], corner[i]));
            let three = edges_where(&session, &part, &solid, &frame, |edge| {
                edge.ends.iter().any(at_corner)
            });
            assert_eq!(three.len(), 3);
            let view = session.part(part.clone()).unwrap();
            let vertex = view
                .edge(three[0].clone())
                .unwrap()
                .vertices()
                .into_iter()
                .flatten()
                .find(|vertex| {
                    let p = view.vertex(vertex.clone()).unwrap().position().unwrap();
                    let p = frame.to_local(p);
                    at_corner(&[p.x, p.y, p.z])
                })
                .unwrap();
            let own: Vec<FaceId> = view.body(solid.clone()).unwrap().faces().unwrap().collect();
            let shape = EdgeBlendShape::Fillet { radius: r };
            let created = blend(&mut session, &part, &solid, three.clone(), shape)
                .into_created()
                .unwrap();
            assert_eq!(created.faces().len(), 10);
            for edge in three {
                assert_eq!(made_from(&created, &BlendSource::Edge(edge)), 1);
            }
            for face in own {
                assert_eq!(made_from(&created, &BlendSource::Face(face)), 1);
            }
            let rounded = BlendSource::Vertex(vertex);
            assert_eq!(made_from(&created, &rounded), 1);
            assert_eq!(created.faces().iter().filter(|f| f.is_created()).count(), 4);
            // The faces named are the body's.
            let view = session.part(part.clone()).unwrap();
            let body = view.body(created.body()).unwrap();
            let all: Vec<FaceId> = body.faces().unwrap().collect();
            assert!(created.faces().iter().all(|f| all.contains(f.face())));

            let run = 9.0 - 3.0 * r;
            let section = (1.0 - 0.25 * PI) * r * r;
            let volume = 24.0 - r.powi(3) * (1.0 - PI / 6.0) - section * run;
            let area =
                52.0 - (2.0 - 0.5 * PI) * r * run - 3.0 * section - 3.0 * r * r + 0.5 * PI * r * r;
            let body = created.body();
            assert_measures("corner", measure(&session, &part, &body), volume, area);
            let copy = exchanged(&mut session, &part, &body);
            assert_measures("exchanged corner", copy, volume, area);
        }
    }

    /// Edges beside a sphere and beside a cylinder, through commit and STEP.
    #[test]
    fn edges_beside_round_faces_are_blended_and_exchanged() {
        for frame in frames() {
            let mut session = Kernel::new().create_session();
            let part = session.create_part();
            // A ball's flat, and a flat along a shaft.
            let ball = session
                .edit_part(part.clone())
                .unwrap()
                .create_sphere(SphereRequest::new(frame, 1.5))
                .unwrap()
                .into_result()
                .unwrap()
                .body();
            let low = frame.with_origin(frame.point_at(0.0, 0.0, -1.5));
            let slab = block(&mut session, &part, low, [4.0, 4.0, 2.0]);
            let dome = subtract(&mut session, &part, ball, slab);
            let shaft = session
                .edit_part(part.clone())
                .unwrap()
                .create_cylinder(CylinderRequest::new(frame, 2.0, 3.0))
                .unwrap()
                .into_result()
                .unwrap()
                .body();
            let beside = frame.with_origin(frame.point_at(2.5, 0.0, 1.5));
            let tool = block(&mut session, &part, beside, [2.0, 6.0, 6.0]);
            let flat = subtract(&mut session, &part, shaft, tool);
            let rim = edges_where(&session, &part, &dome, &frame, |edge| edge.circle.is_some());
            let sides = edges_where(&session, &part, &flat, &frame, |edge| {
                edge.circle.is_none() && !near(edge.ends[0][2], edge.ends[1][2])
            });
            assert_eq!(sides.len(), 2);
            for (solid, edges) in [(dome, rim), (flat, sides)] {
                let before = measure(&session, &part, &solid);
                for shape in [
                    EdgeBlendShape::Chamfer { distance: 0.2 },
                    EdgeBlendShape::Fillet { radius: 0.2 },
                ] {
                    let outcome = blend(&mut session, &part, &solid, edges.clone(), shape);
                    let created = outcome
                        .into_created()
                        .unwrap_or_else(|| panic!("{shape:?} was refused"));
                    let body = created.body();
                    let after = measure(&session, &part, &body);
                    assert!(after.0 < before.0 && after.1 < before.1, "{shape:?}");
                    assert!(created.faces().iter().all(|f| !f.sources().is_empty()));
                    let made = created.faces().iter().filter(|f| f.is_created()).count();
                    assert!(made >= 1);
                    let copy = exchanged(&mut session, &part, &body);
                    assert_measures("exchanged", copy, after.0, after.1);
                }
            }
        }
    }

    /// Two distances, and a distance with an angle, on a named face.
    #[test]
    fn unequal_chamfers_are_measured_on_the_reference_face() {
        let tan = (1.0_f64 / 3.0).sqrt();
        for frame in frames() {
            let mut session = Kernel::new().create_session();
            let part = session.create_part();
            let solid = block(&mut session, &part, frame, [4.0, 3.0, 2.0]);
            let long = edges_where(&session, &part, &solid, &frame, |edge| {
                edge.ends.iter().all(|p| near(p[1], 1.5) && near(p[2], 1.0))
            });
            let view = session.part(part.clone()).unwrap();
            let level = |face: &FaceId, z: f64| {
                let face = view.face(face.clone()).unwrap();
                face.loops().into_iter().all(|lp| {
                    let lp = view.loop_(lp).unwrap();
                    lp.fins().into_iter().all(|fin| {
                        let edge = view.edge(view.fin(fin).unwrap().edge()).unwrap();
                        edge.vertices().into_iter().flatten().all(|vertex| {
                            let p = view.vertex(vertex).unwrap().position().unwrap();
                            near(frame.to_local(p).z, z)
                        })
                    })
                })
            };
            let faces: Vec<FaceId> = view.body(solid.clone()).unwrap().faces().unwrap().collect();
            let top = faces.iter().find(|face| level(face, 1.0)).unwrap().clone();
            let bottom = faces.iter().find(|face| level(face, -1.0)).unwrap().clone();
            let uneven = EdgeBlendShape::ChamferDistances {
                on_reference: 0.3,
                on_other: 0.6,
            };
            let angled = EdgeBlendShape::ChamferAngle {
                distance: 0.6,
                angle: PI / 6.0,
            };
            let mut ask = |face: Option<&FaceId>, shape: EdgeBlendShape| {
                let mut request = BlendEdgesRequest::new(solid.clone(), long.clone(), shape);
                if let Some(face) = face {
                    request = request.with_reference_face(face.clone());
                }
                let mut edit = session.edit_part(part.clone()).unwrap();
                edit.blend_edges(request).unwrap().into_result().unwrap()
            };
            let made = [(uneven, [0.3, 0.6]), (angled, [0.6, 0.6 * tan])]
                .map(|(shape, sizes)| (ask(Some(&top), shape).into_created().unwrap(), sizes));
            assert_eq!(
                ask(None, uneven).refusal(),
                Some(&BlendRefusal::NoReferenceFace)
            );
            assert_eq!(
                ask(Some(&bottom), angled).refusal(),
                Some(&BlendRefusal::EdgeOffReferenceFace {
                    edge: long[0].clone()
                })
            );
            let stale = made[0].0.faces()[0].face().clone();
            assert_eq!(
                ask(Some(&stale), uneven).refusal(),
                Some(&BlendRefusal::FaceNotOnBody { face: stale })
            );
            for (created, [on_top, down]) in made {
                let slope = (on_top * on_top + down * down).sqrt();
                assert_measures(
                    "unequal chamfer",
                    measure(&session, &part, &created.body()),
                    24.0 - 0.5 * on_top * down * 4.0,
                    52.0 - (on_top + down - slope) * 4.0 - on_top * down,
                );
                // The contact on the top face lies at its own distance.
                let contact = edges_where(&session, &part, &created.body(), &frame, |edge| {
                    edge.ends
                        .iter()
                        .all(|p| near(p[1], 1.5 - on_top) && near(p[2], 1.0))
                });
                assert_eq!(contact.len(), 1);
            }
        }
    }
}
