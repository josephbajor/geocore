//! Rays, picking, nearest points, membership, clearances and the values of
//! single entities, through the neutral modeling layer.
//!
//! [`Part::inquire_body`] reads a committed solid once into a prepared,
//! self-contained [`BodyInquiry`]; every question is then a method on it, so
//! a viewer can ask thousands without touching the part again. The snapshot
//! answers for the body as it was when read. Answers name faces, edges and
//! vertices of the part, use the general kernel's tolerance (one place
//! within `1e-8`, apart beyond `1e-7`), and refuse what falls between.
//!
//! [`Part::classify_point_in_body`] and [`Part::body_distance`] are the
//! separate proof-carrying operations over checked bodies; this module
//! covers every solid of the analytic classes, checked or not.

use kcore::operation::OperationScope;
use kgraph::EvalBudgetProfile;
use kmodel::brep::{EdgeIx, FaceIx, VertexIx};
use kmodel::query::{Clearance, Entity, Inquiry, PointClass, QueryError};

pub use kmodel::query::{
    Aperture as PickAperture, Crossing as RayCrossing, CurveKind, EdgePoint, FacePoint, SurfaceKind,
};

use crate::error::Result;
use crate::operation::{OperationOutcome, OperationSettings};
use crate::session::Part;
use crate::{
    BodyBounds, BodyId, EdgeId, FaceId, Frame, PartId, PlaneSection, Point3, Vec3, VertexId,
};

/// Typed request to prepare a solid for inquiries.
#[derive(Debug, Clone, PartialEq)]
pub struct BodyInquiryRequest {
    body: BodyId,
    settings: OperationSettings,
}

impl BodyInquiryRequest {
    /// Prepare `body` with default operation settings.
    pub fn new(body: BodyId) -> Self {
        Self {
            body,
            settings: OperationSettings::default(),
        }
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Body being prepared.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// Why an inquiry has no certified answer.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum InquiryRefusal {
    /// The body is not a solid of the neutral form's carrier classes.
    OutsideDomain,
    /// A point, direction, parameter or aperture is not usable: not finite,
    /// zero, beyond the modeling range, or off the entity it should lie on.
    InvalidInput(&'static str),
    /// A decision landed in the guard band between touching and apart.
    Ambiguous {
        /// What could not be decided.
        what: &'static str,
        /// Where.
        at: Point3,
    },
    /// The solids touch, and the general Boolean that would tell contact
    /// from overlap refused them.
    OverlapUndecided,
    /// The section plane touches the solid without crossing it.
    TangentPlane {
        /// Where.
        at: Point3,
    },
    /// The section plane contains a planar face of the solid.
    CoincidentPlane,
    /// The entity does not belong to the prepared body, or is a seam or
    /// seam vertex the neutral form does not carry.
    UnknownEntity,
}

fn refusal(error: QueryError) -> InquiryRefusal {
    match error {
        QueryError::InvalidInput { what } => InquiryRefusal::InvalidInput(what),
        QueryError::Ambiguous { what, at } => InquiryRefusal::Ambiguous {
            what,
            at: Point3::new(at[0], at[1], at[2]),
        },
        QueryError::Boolean(_) => InquiryRefusal::OverlapUndecided,
        QueryError::InvalidFrame => InquiryRefusal::InvalidInput("frame is not finite"),
        QueryError::Tangent { at } => InquiryRefusal::TangentPlane {
            at: Point3::from_array(at),
        },
        QueryError::Coincident { .. } => InquiryRefusal::CoincidentPlane,
        _ => InquiryRefusal::OutsideDomain,
    }
}

/// Answer of one inquiry.
pub type InquiryResult<T> = core::result::Result<T, InquiryRefusal>;

/// Complete value outcome of preparing a solid.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum BodyInquiryOutcome {
    /// The solid is ready for inquiries.
    Ready(Box<BodyInquiry>),
    /// Nothing was prepared; the reason is explicit.
    Refused(InquiryRefusal),
}

impl BodyInquiryOutcome {
    /// The prepared solid, absent after a refusal.
    pub fn inquiry(&self) -> Option<&BodyInquiry> {
        match self {
            Self::Ready(inquiry) => Some(inquiry),
            Self::Refused(_) => None,
        }
    }

    /// Refusal, absent after success.
    pub const fn refusal(&self) -> Option<&InquiryRefusal> {
        match self {
            Self::Ready(_) => None,
            Self::Refused(refusal) => Some(refusal),
        }
    }
}

/// A boundary entity of a part.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum BoundaryEntity {
    /// A face, away from its boundary.
    Face(FaceId),
    /// An edge, away from its ends.
    Edge(EdgeId),
    /// A vertex.
    Vertex(VertexId),
}

/// One contact of a ray with a body.
#[derive(Debug, Clone, PartialEq)]
pub struct RayHit {
    /// Distance from the ray's origin.
    pub parameter: f64,
    /// Distance at which the contact ends; larger than `parameter` only
    /// where the ray runs along a face or an edge.
    pub end: f64,
    /// The point at `parameter`.
    pub point: Point3,
    /// What was hit.
    pub entity: BoundaryEntity,
    /// Outward unit normal; absent on edges and vertices.
    pub normal: Option<Vec3>,
    /// Entering, leaving or grazing.
    pub crossing: RayCrossing,
}

/// What a selection ray means.
#[derive(Debug, Clone, PartialEq)]
pub struct PickedEntity {
    /// The entity.
    pub entity: BoundaryEntity,
    /// Its point nearest to the ray (on a face, the hit).
    pub point: Point3,
    /// Depth of `point` along the ray.
    pub depth: f64,
    /// Distance of `point` from the ray.
    pub offset: f64,
}

/// The boundary point nearest to a query point.
#[derive(Debug, Clone, PartialEq)]
pub struct NearestBoundaryPoint {
    /// The nearest point.
    pub point: Point3,
    /// The entity it lies on.
    pub entity: BoundaryEntity,
    /// Its distance.
    pub distance: f64,
    /// No boundary point is nearer than `distance - tolerance`.
    pub tolerance: f64,
}

/// Where a point lies relative to a body.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PointLocation {
    /// In the material.
    Inside,
    /// Off the material.
    Outside,
    /// On the boundary, on this entity.
    OnBoundary(BoundaryEntity),
}

/// How two bodies lie to each other.
#[derive(Debug, Clone, PartialEq)]
pub enum BodyClearance {
    /// Disjoint.
    Apart {
        /// Minimum distance.
        distance: f64,
        /// No two points are nearer than `distance - tolerance`.
        tolerance: f64,
        /// Nearest points, on the asking body and on the other.
        witness: [(Point3, BoundaryEntity); 2],
    },
    /// In contact, without common volume.
    Touching {
        /// Points in contact.
        witness: [(Point3, BoundaryEntity); 2],
    },
    /// The interiors overlap; a Boolean intersection gives the volume.
    Interfering {
        /// A point of the common region or of its boundary.
        at: Point3,
    },
}

impl BodyClearance {
    /// Minimum distance, zero for touching and interfering bodies.
    pub const fn distance(&self) -> f64 {
        match self {
            Self::Apart { distance, .. } => *distance,
            _ => 0.0,
        }
    }
}

/// Values of one edge.
#[derive(Debug, Clone, PartialEq)]
pub struct EdgeInquiry {
    /// Carrier class and defining values.
    pub curve: CurveKind,
    /// Parameters of the start and the end on the carrier.
    pub range: (f64, f64),
    /// End points; equal on a closed edge.
    pub ends: [Point3; 2],
    /// Arc length.
    pub length: f64,
}

/// Values of one face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FaceInquiry {
    /// Carrier class and defining values.
    pub surface: SurfaceKind,
    /// The outward normal points away from the axis, center or spine; false
    /// on holes and concave fillets.
    pub convex: bool,
    /// Area.
    pub area: f64,
    /// Length of all boundary loops.
    pub perimeter: f64,
    /// Extent in the carrier chart's first parameter.
    pub u: (f64, f64),
    /// Extent in the second.
    pub v: (f64, f64),
}

/// A solid prepared for inquiries.
#[derive(Debug, Clone)]
pub struct BodyInquiry {
    part: PartId,
    body: BodyId,
    inner: Inquiry,
}

impl BodyInquiry {
    /// The body that was read.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    fn entity(&self, entity: Entity) -> InquiryResult<BoundaryEntity> {
        let brep = self.inner.brep();
        let edge = |e: EdgeIx| {
            let raw = brep.edges.get(e.0)?.sources.first()?;
            Some(BoundaryEntity::Edge(EdgeId::new(self.part.clone(), *raw)))
        };
        let found = match entity {
            Entity::Face(f) => brep
                .faces
                .get(f.0)
                .and_then(|f| f.sources.first())
                .map(|raw| BoundaryEntity::Face(FaceId::new(self.part.clone(), *raw))),
            Entity::Edge(e) => edge(e),
            Entity::Vertex(v) => match brep.vertices.get(v.0).and_then(|v| v.source) {
                Some(raw) => Some(BoundaryEntity::Vertex(VertexId::new(
                    self.part.clone(),
                    raw,
                ))),
                // The middle of a closed edge the neutral form splits.
                None => self.pieces_at(v).first().and_then(|e| edge(*e)),
            },
        };
        found.ok_or(InquiryRefusal::UnknownEntity)
    }

    /// The tight box in the coordinates of `frame`. See
    /// [`kmodel::query::bounds_in`].
    pub fn bounds_in(&self, frame: Frame) -> InquiryResult<BodyBounds> {
        let found = self.inner.bounds_in(&frame).map_err(refusal)?;
        Ok(BodyBounds::new(self.body(), frame, found.min, found.max))
    }

    /// The section by a plane, as [`Part::section_body`] gives it. Cutting
    /// many times costs the preparation of the solid only once.
    pub fn section(&self, plane: Frame) -> InquiryResult<PlaneSection> {
        let found = self.inner.section(&plane).map_err(refusal)?;
        PlaneSection::of(self.body(), plane, &found).ok_or(InquiryRefusal::OutsideDomain)
    }

    fn pieces_at(&self, vertex: VertexIx) -> Vec<EdgeIx> {
        (0..self.inner.brep().edges.len())
            .map(EdgeIx)
            .filter(|e| {
                self.inner
                    .edge_info(*e)
                    .is_ok_and(|i| i.vertices.is_some_and(|v| v.contains(&vertex)))
            })
            .collect()
    }

    /// Every contact of a ray with the boundary, in order; a contact with an
    /// edge or vertex is reported once, as that entity. See
    /// [`kmodel::query::ray_cast`].
    pub fn ray_cast(&self, origin: Point3, direction: Vec3) -> InquiryResult<Vec<RayHit>> {
        self.inner
            .ray_cast(origin, direction)
            .map_err(refusal)?
            .into_iter()
            .map(|hit| {
                Ok(RayHit {
                    parameter: hit.parameter,
                    end: hit.end,
                    point: hit.point,
                    entity: self.entity(hit.entity)?,
                    normal: hit.normal,
                    crossing: hit.crossing,
                })
            })
            .collect()
    }

    /// The visible vertex within the aperture nearest to the ray, else the
    /// visible edge, else the first face hit. See [`kmodel::query::pick()`].
    pub fn pick(
        &self,
        origin: Point3,
        direction: Vec3,
        aperture: PickAperture,
    ) -> InquiryResult<Option<PickedEntity>> {
        self.inner
            .pick(origin, direction, aperture)
            .map_err(refusal)?
            .map(|p| {
                Ok(PickedEntity {
                    entity: self.entity(p.entity)?,
                    point: p.point,
                    depth: p.depth,
                    offset: p.offset,
                })
            })
            .transpose()
    }

    /// The boundary point nearest to `point`. See
    /// [`kmodel::query::closest_point`].
    pub fn closest_point(&self, point: Point3) -> InquiryResult<NearestBoundaryPoint> {
        let near = self.inner.closest_point(point).map_err(refusal)?;
        Ok(NearestBoundaryPoint {
            point: near.point,
            entity: self.entity(near.entity)?,
            distance: near.distance,
            tolerance: near.tolerance,
        })
    }

    /// Distance of `point` from the boundary: negative inside the material,
    /// zero on the boundary.
    pub fn signed_distance(&self, point: Point3) -> InquiryResult<f64> {
        self.inner
            .signed_distance(point)
            .map(|s| s.value())
            .map_err(refusal)
    }

    /// Whether `point` lies inside, outside or on the boundary.
    pub fn classify(&self, point: Point3) -> InquiryResult<PointLocation> {
        Ok(match self.inner.classify(point).map_err(refusal)? {
            PointClass::Inside => PointLocation::Inside,
            PointClass::Outside => PointLocation::Outside,
            PointClass::OnBoundary(e) => PointLocation::OnBoundary(self.entity(e)?),
        })
    }

    /// Minimum distance to another prepared body, contact, or interference.
    /// See [`kmodel::query::distance`].
    pub fn clearance(&self, other: &BodyInquiry) -> InquiryResult<BodyClearance> {
        let found = self.inner.distance(&other.inner).map_err(refusal)?;
        let place = |w: [kmodel::query::Witness; 2]| -> InquiryResult<_> {
            Ok([
                (w[0].point, self.entity(w[0].entity)?),
                (w[1].point, other.entity(w[1].entity)?),
            ])
        };
        Ok(match found {
            Clearance::Apart {
                distance,
                tolerance,
                witness,
            } => BodyClearance::Apart {
                distance,
                tolerance,
                witness: place(witness)?,
            },
            Clearance::Touching { witness } => BodyClearance::Touching {
                witness: place(witness)?,
            },
            Clearance::Interfering { at } => BodyClearance::Interfering { at },
        })
    }

    /// The neutral pieces of an edge in order: one, or two halves of a
    /// closed edge.
    fn pieces(&self, edge: &EdgeId) -> InquiryResult<Vec<(EdgeIx, kmodel::query::EdgeInfo)>> {
        if *edge.part() != self.part {
            return Err(InquiryRefusal::UnknownEntity);
        }
        let mut out = Vec::new();
        for (index, e) in self.inner.brep().edges.iter().enumerate() {
            if e.sources.contains(&edge.raw()) {
                let info = self.inner.edge_info(EdgeIx(index)).map_err(refusal)?;
                out.push((EdgeIx(index), info));
            }
        }
        if out.is_empty() {
            return Err(InquiryRefusal::UnknownEntity);
        }
        Ok(out)
    }

    /// Class, defining values, ends and length of an edge.
    pub fn edge(&self, edge: &EdgeId) -> InquiryResult<EdgeInquiry> {
        let pieces = self.pieces(edge)?;
        let (first, last) = (&pieces[0].1, &pieces[pieces.len() - 1].1);
        let width: f64 = pieces.iter().map(|p| p.1.range.1 - p.1.range.0).sum();
        Ok(EdgeInquiry {
            curve: first.curve,
            range: (first.range.0, first.range.0 + width),
            ends: [first.ends[0], last.ends[1]],
            length: pieces.iter().map(|p| p.1.length).sum(),
        })
    }

    /// Point, tangent and curvature of an edge at a parameter in its range.
    pub fn edge_at(&self, edge: &EdgeId, parameter: f64) -> InquiryResult<EdgePoint> {
        let pieces = self.pieces(edge)?;
        let mut start = pieces[0].1.range.0;
        for (k, (index, info)) in pieces.iter().enumerate() {
            let (lo, hi) = info.range;
            let local = lo + (parameter - start);
            if local <= hi || k + 1 == pieces.len() {
                // Give back the rounding of the split.
                let slip = 1e-12 * (1.0 + hi.abs());
                let local = if local > hi && local <= hi + slip {
                    hi
                } else {
                    local
                };
                let mut found = self.inner.edge_at(*index, local).map_err(refusal)?;
                found.parameter = parameter;
                return Ok(found);
            }
            start += hi - lo;
        }
        Err(InquiryRefusal::UnknownEntity)
    }

    /// Point, tangent and curvature of an edge at a fraction of its length.
    pub fn edge_at_fraction(&self, edge: &EdgeId, fraction: f64) -> InquiryResult<EdgePoint> {
        let pieces = self.pieces(edge)?;
        if !(0.0..=1.0).contains(&fraction) {
            return Err(InquiryRefusal::InvalidInput("edge fraction outside [0, 1]"));
        }
        let mut left = fraction * pieces.iter().map(|p| p.1.length).sum::<f64>();
        let mut start = pieces[0].1.range.0;
        for (k, (index, info)) in pieces.iter().enumerate() {
            if left <= info.length || k + 1 == pieces.len() {
                let share = (left / info.length).clamp(0.0, 1.0);
                let mut found = self
                    .inner
                    .edge_at_fraction(*index, share)
                    .map_err(refusal)?;
                found.parameter = start + (found.parameter - info.range.0);
                return Ok(found);
            }
            left -= info.length;
            start += info.range.1 - info.range.0;
        }
        Err(InquiryRefusal::UnknownEntity)
    }

    fn face_index(&self, face: &FaceId) -> InquiryResult<FaceIx> {
        self.inner
            .brep()
            .faces
            .iter()
            .position(|f| *face.part() == self.part && f.sources.contains(&face.raw()))
            .map(FaceIx)
            .ok_or(InquiryRefusal::UnknownEntity)
    }

    /// Class, defining values, area, perimeter and chart extent of a face.
    pub fn face(&self, face: &FaceId) -> InquiryResult<FaceInquiry> {
        let info = self
            .inner
            .face_info(self.face_index(face)?)
            .map_err(refusal)?;
        Ok(FaceInquiry {
            surface: info.surface,
            convex: info.convex,
            area: info.area,
            perimeter: info.perimeter,
            u: info.u,
            v: info.v,
        })
    }

    /// Outward normal and principal curvatures of a face at a point on it.
    pub fn face_at(&self, face: &FaceId, point: Point3) -> InquiryResult<FacePoint> {
        self.inner
            .face_at(self.face_index(face)?, point)
            .map_err(refusal)
    }

    /// Position of a vertex.
    pub fn vertex(&self, vertex: &VertexId) -> InquiryResult<Point3> {
        self.inner
            .brep()
            .vertices
            .iter()
            .find(|v| *vertex.part() == self.part && v.source == Some(vertex.raw()))
            .map(|v| v.point)
            .ok_or(InquiryRefusal::UnknownEntity)
    }
}

impl Part<'_> {
    /// Read one solid and prepare it for ray casts, picking, nearest points,
    /// membership, clearances and entity values.
    ///
    /// The prepared [`BodyInquiry`] owns what it needs and stays valid for
    /// the state read, whatever happens to the part afterwards.
    pub fn inquire_body(
        &self,
        request: BodyInquiryRequest,
    ) -> Result<OperationOutcome<BodyInquiryOutcome>> {
        let BodyInquiryRequest { body, settings } = request;
        self.body(body.clone())?;
        let context = settings
            .context(self.policy)?
            .with_family_budget_defaults(EvalBudgetProfile::v1_defaults());
        let scope = OperationScope::new(&context);
        let result = (|| -> Result<BodyInquiryOutcome> {
            let Ok(brep) = kmodel::extract::extract_solid(&self.state.store, body.raw()) else {
                return Ok(BodyInquiryOutcome::Refused(InquiryRefusal::OutsideDomain));
            };
            Ok(match Inquiry::new(&brep) {
                Ok(inner) => BodyInquiryOutcome::Ready(Box::new(BodyInquiry {
                    part: self.id.clone(),
                    body,
                    inner,
                })),
                Err(error) => BodyInquiryOutcome::Refused(refusal(error)),
            })
        })();
        Ok(scope.finish_typed(result))
    }
}

#[cfg(test)]
#[path = "inquiry_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "curved_tests.rs"]
mod curved_tests;
