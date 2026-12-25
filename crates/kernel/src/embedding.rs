//! Read-only embedding check of a solid through the neutral modeling layer:
//! does its boundary pass through or touch itself?
//!
//! The answer is certified, a violation with a witness point, or an explicit
//! "undecided"; the part is not changed. Unlike the Full body check, which
//! verifies the committed representation, this reads the body into the
//! neutral form and decides the geometry of its faces against each other.

use kcore::operation::OperationScope;
use kgraph::EvalBudgetProfile;
use kmodel::brep::{Brep, FaceIx};
use kmodel::embed::{EmbedError, Entity, ViolationKind, check_embedding};

use crate::error::Result;
use crate::operation::{CheckEntity, OperationOutcome, OperationSettings};
use crate::session::Part;
use crate::{BodyId, EdgeId, FaceId, PartId, Point3, Tolerances, VertexId};

/// Typed request for the embedding check of a solid.
#[derive(Debug, Clone, PartialEq)]
pub struct BodyEmbeddingRequest {
    body: BodyId,
    settings: OperationSettings,
}

impl BodyEmbeddingRequest {
    /// Check `body` with default operation settings.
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

    /// Body being checked.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// How a boundary fails to be embedded.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BodyEmbeddingFault {
    /// The loops of a face cross, touch, or do not bound one region.
    FaceBoundary,
    /// The boundary touches itself in a vertex or edge without joining there.
    Pinch,
    /// Two parts of the boundary cross, touch or coincide away from the
    /// edges and vertices they share.
    SelfIntersection,
    /// A cavity is outside its outer shell or inside another cavity.
    CavityPlacement,
    /// Two solids of the body share volume.
    LumpOverlap,
}

impl BodyEmbeddingFault {
    fn of(kind: ViolationKind) -> Self {
        use ViolationKind as K;
        match kind {
            K::LoopsCross | K::LoopLayout => Self::FaceBoundary,
            K::VertexPinch => Self::Pinch,
            K::CavityOutside | K::CavitiesNested => Self::CavityPlacement,
            K::SolidsOverlap => Self::LumpOverlap,
            _ => Self::SelfIntersection,
        }
    }
}

/// A certified violation.
#[derive(Debug, Clone, PartialEq)]
pub struct BodyEmbeddingViolation {
    fault: BodyEmbeddingFault,
    entities: Vec<CheckEntity>,
    witness: Point3,
}

impl BodyEmbeddingViolation {
    /// What is violated.
    pub const fn fault(&self) -> BodyEmbeddingFault {
        self.fault
    }

    /// The one or two faces, edges or vertices involved. A loop is named by
    /// its face, a cavity or a lump by one of its faces.
    pub fn entities(&self) -> &[CheckEntity] {
        &self.entities
    }

    /// A model point where it happens.
    pub const fn witness(&self) -> Point3 {
        self.witness
    }
}

/// Where the check could not decide.
#[derive(Debug, Clone, PartialEq)]
pub struct BodyEmbeddingGap {
    reason: &'static str,
    entities: Vec<CheckEntity>,
    near: Option<Point3>,
}

impl BodyEmbeddingGap {
    /// The undecided question.
    pub const fn reason(&self) -> &'static str {
        self.reason
    }

    /// The one or two faces, edges or vertices involved, named as in
    /// [`BodyEmbeddingViolation::entities`].
    pub fn entities(&self) -> &[CheckEntity] {
        &self.entities
    }

    /// A model point nearby, when one is known.
    pub const fn near(&self) -> Option<Point3> {
        self.near
    }
}

/// Complete value outcome of the embedding check.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BodyEmbeddingOutcome {
    /// Certified: the boundary meets itself only in shared edges and
    /// vertices, cavities lie inside their shells, and lumps do not overlap.
    Embedded,
    /// Certified: it does not.
    Violated(BodyEmbeddingViolation),
    /// Not decided: inside the tolerance guard band, or carriers whose
    /// intersection is not supported.
    Undecided(BodyEmbeddingGap),
    /// The body is not a solid of planes, cylinders, cones, spheres and tori
    /// with line, circle and ellipse edges.
    OutsideDomain,
}

impl BodyEmbeddingOutcome {
    /// Whether the boundary is certified as embedded.
    pub const fn is_embedded(&self) -> bool {
        matches!(self, Self::Embedded)
    }

    /// The certified violation, if any.
    pub const fn violation(&self) -> Option<&BodyEmbeddingViolation> {
        match self {
            Self::Violated(violation) => Some(violation),
            _ => None,
        }
    }

    /// The undecided question, if any.
    pub const fn gap(&self) -> Option<&BodyEmbeddingGap> {
        match self {
            Self::Undecided(gap) => Some(gap),
            _ => None,
        }
    }
}

/// The stored entities behind two neutral ones, without repetition.
fn stored(part: &PartId, brep: &Brep, entities: [Entity; 2]) -> Vec<CheckEntity> {
    let face = |f: FaceIx| {
        let raw = *brep.faces.get(f.0)?.sources.first()?;
        Some(CheckEntity::Face(FaceId::new(part.clone(), raw)))
    };
    let mut out = Vec::new();
    for entity in entities {
        let found = match entity {
            Entity::Face(f) | Entity::Loop { face: f, .. } => face(f),
            Entity::Edge(e) => brep
                .edges
                .get(e.0)
                .and_then(|e| e.sources.first())
                .map(|&raw| CheckEntity::Edge(EdgeId::new(part.clone(), raw))),
            Entity::Vertex(v) => brep
                .vertices
                .get(v.0)
                .and_then(|v| v.source)
                .map(|raw| CheckEntity::Vertex(VertexId::new(part.clone(), raw))),
            Entity::Shell { solid, shell } => brep
                .solids
                .get(solid)
                .and_then(|s| match shell {
                    0 => Some(&s.outer),
                    k => s.cavities.get(k - 1),
                })
                .and_then(|s| face(*s.faces.first()?)),
            Entity::Solid(solid) => brep
                .solids
                .get(solid)
                .and_then(|s| face(*s.outer.faces.first()?)),
        };
        if let Some(found) = found
            && !out.contains(&found)
        {
            out.push(found);
        }
    }
    out
}

impl Part<'_> {
    /// Decide whether the boundary of one solid is embedded: its faces meet
    /// only in the edges and vertices they share.
    ///
    /// The answer is certified either way, or explicitly undecided; it is
    /// independent of the body's Full check.
    pub fn check_body_embedding(
        &self,
        request: BodyEmbeddingRequest,
    ) -> Result<OperationOutcome<BodyEmbeddingOutcome>> {
        let BodyEmbeddingRequest { body, settings } = request;
        self.body(body.clone())?;
        let context = settings
            .context(self.policy)?
            .with_family_budget_defaults(EvalBudgetProfile::v1_defaults());
        let scope = OperationScope::new(&context);
        let result = (|| -> Result<BodyEmbeddingOutcome> {
            let Ok(brep) = kmodel::extract::extract_solid(&self.state.store, body.raw()) else {
                return Ok(BodyEmbeddingOutcome::OutsideDomain);
            };
            let part = body.part();
            let named = |entities| stored(part, &brep, entities);
            Ok(match check_embedding(&brep, Tolerances::default()) {
                Ok(()) => BodyEmbeddingOutcome::Embedded,
                Err(EmbedError::Violation(v)) => {
                    BodyEmbeddingOutcome::Violated(BodyEmbeddingViolation {
                        fault: BodyEmbeddingFault::of(v.kind),
                        entities: named(v.entities),
                        witness: v.at,
                    })
                }
                Err(EmbedError::Indeterminate(i)) => {
                    BodyEmbeddingOutcome::Undecided(BodyEmbeddingGap {
                        reason: i.what,
                        entities: named(i.entities),
                        near: i.near,
                    })
                }
                Err(EmbedError::Form(_)) => BodyEmbeddingOutcome::OutsideDomain,
            })
        })();
        Ok(scope.finish_typed(result))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        CylinderRequest, Frame, Kernel, PartEdit, PlanarRegion, Point2, SphereRequest,
        SweepPathSegment, SweepRegionRequest, TorusRequest, Vec3,
    };

    fn frames() -> [Frame; 2] {
        let z = Vec3::new(0.36, 0.48, 0.8);
        let x = Vec3::new(0.8, -0.6, 0.0);
        [
            Frame::world(),
            Frame::new(Point3::new(3.0, -1.2, 2.5), z, x).unwrap(),
        ]
    }

    /// A bar swept through a square turn that comes back `aside` beside its
    /// first run in the frame's `x`; the bar is 0.8 wide there.
    fn returning(edit: &mut PartEdit<'_>, frame: Frame, aside: f64) -> BodyId {
        let line = |length| SweepPathSegment::Line { length };
        let turn = SweepPathSegment::Arc {
            radius: 1.0,
            angle: 0.5 * core::f64::consts::PI,
            toward: Point2::new(1.0, 0.0),
        };
        let bar = [(-0.3, -0.2), (0.5, -0.2), (0.5, 0.4), (-0.3, 0.4)];
        let region = PlanarRegion::polygon(&bar.map(|(x, y)| Point2::new(x, y)));
        let path = vec![
            line(4.0),
            turn,
            line(2.0),
            turn,
            line(4.0),
            turn,
            line(2.0 - aside),
            turn,
            line(2.0),
        ];
        let request = SweepRegionRequest::new(frame, region, path);
        let outcome = edit.sweep_region(request).unwrap().into_result().unwrap();
        outcome.body().expect("swept")
    }

    #[test]
    fn a_committed_sweep_that_runs_into_itself_is_reported() {
        for frame in frames() {
            let mut session = Kernel::new().create_session();
            let id = session.create_part();
            let mut edit = session.edit_part(id.clone()).unwrap();
            let clear = returning(&mut edit, frame, 0.9);
            let overlapping = returning(&mut edit, frame, 0.79);

            let part = session.part(id).unwrap();
            let ask = |body: &BodyId| {
                part.check_body_embedding(BodyEmbeddingRequest::new(body.clone()))
                    .unwrap()
                    .into_result()
                    .unwrap()
            };
            assert_eq!(ask(&clear), BodyEmbeddingOutcome::Embedded);
            let outcome = ask(&overlapping);
            let found = outcome.violation().expect("violation");
            // The flat sides of all runs are one face, whose outline crosses
            // itself where the runs overlap.
            assert_eq!(found.fault(), BodyEmbeddingFault::FaceBoundary);
            assert!(matches!(
                found.entities(),
                [CheckEntity::Edge(a), CheckEntity::Edge(b)] if a != b
            ));
            let d = found.witness() - frame.origin();
            let (x, y, z) = (d.dot(frame.x()), d.dot(frame.y()), d.dot(frame.z()));
            assert!((0.49 - 1e-9..=0.5 + 1e-9).contains(&x), "{x}");
            assert!((-0.2 - 1e-9..=0.4 + 1e-9).contains(&y), "{y}");
            assert!((-1e-9..=2.0 + 1e-9).contains(&z), "{z}");
        }
    }

    #[test]
    fn primitives_are_embedded_and_foreign_bodies_are_errors() {
        for frame in frames() {
            let mut session = Kernel::new().create_session();
            let id = session.create_part();
            let mut edit = session.edit_part(id.clone()).unwrap();
            let bodies = [
                edit.create_sphere(SphereRequest::new(frame, 1.3)),
                edit.create_torus(TorusRequest::new(frame, 3.0, 0.75)),
                edit.create_cylinder(CylinderRequest::new(frame, 1.0, 2.0)),
            ]
            .map(|made| made.unwrap().into_result().unwrap().body());
            let other = session.create_part();
            for body in bodies {
                let request = BodyEmbeddingRequest::new(body);
                let part = session.part(id.clone()).unwrap();
                let outcome = part.check_body_embedding(request.clone()).unwrap();
                assert!(outcome.into_result().unwrap().is_embedded());
                let foreign = session.part(other.clone()).unwrap();
                assert!(foreign.check_body_embedding(request).is_err());
            }
        }
    }
}
