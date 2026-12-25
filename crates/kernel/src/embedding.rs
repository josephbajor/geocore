//! Read-only embedding check of a solid through the neutral modeling layer:
//! does its boundary pass through or touch itself?
//!
//! The answer is certified, a violation with a witness point, or an explicit
//! "undecided"; the part is not changed. Unlike the Full body check, which
//! verifies the committed representation, this reads the body into the
//! neutral form and decides the geometry of its faces against each other.
//!
//! Face offsets, shells, drafts, face moves and replacements, sweeps and
//! blends run the same check on their result before committing it. Their
//! refusals carry the values defined here, with the entities of the source
//! body the result's faces come from.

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
    pub(crate) fn of(kind: ViolationKind) -> Self {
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
    entities: Box<[CheckEntity]>,
    witness: Point3,
}

impl BodyEmbeddingViolation {
    /// The refusal of an operation whose result violates by `kind` at
    /// `witness`, between images of `entities` of the source body.
    pub(crate) fn refused(
        kind: ViolationKind,
        entities: Vec<CheckEntity>,
        witness: [f64; 3],
    ) -> Self {
        Self {
            fault: BodyEmbeddingFault::of(kind),
            entities: entities.into(),
            witness: Point3::from_array(witness),
        }
    }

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

/// What kind of question the check left open.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BodyEmbeddingGapKind {
    /// Inside the tolerance guard band, or a meeting beyond what is decided;
    /// the gap's reason tells which.
    Undecided,
}

/// Where the check could not decide.
#[derive(Debug, Clone, PartialEq)]
pub struct BodyEmbeddingGap {
    kind: BodyEmbeddingGapKind,
    reason: &'static str,
    entities: Box<[CheckEntity]>,
    near: Option<Point3>,
}

impl BodyEmbeddingGap {
    /// The refusal of an operation whose result could not be decided near
    /// images of `entities` of the source body.
    pub(crate) fn refused(
        reason: &'static str,
        entities: Vec<CheckEntity>,
        near: Option<[f64; 3]>,
    ) -> Self {
        Self {
            kind: BodyEmbeddingGapKind::Undecided,
            reason,
            entities: entities.into(),
            near: near.map(Point3::from_array),
        }
    }

    /// What kind of question it is.
    pub const fn kind(&self) -> BodyEmbeddingGapKind {
        self.kind
    }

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
    /// with line, circle, ellipse and intersection-curve edges.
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
pub(crate) fn stored(part: &PartId, brep: &Brep, entities: [Entity; 2]) -> Vec<CheckEntity> {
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
                        entities: named(v.entities).into(),
                        witness: v.at,
                    })
                }
                Err(EmbedError::Indeterminate(i)) => {
                    BodyEmbeddingOutcome::Undecided(BodyEmbeddingGap {
                        kind: BodyEmbeddingGapKind::Undecided,
                        reason: i.what,
                        entities: named(i.entities).into(),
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
    use crate::shell::tests::{PI, close, facing, measure};
    use crate::{
        AnalyticSurface, BlendEdgesRequest, BlendRefusal, BlockRequest, BooleanBodiesRequest,
        BooleanOperation, BooleanOutcome, BooleanRefusal, BooleanStrategy, CylinderRequest,
        DraftFacesRequest, EdgeBlendShape, ExtrudeRegionRequest, Frame, GeneralBooleanRefusal,
        Kernel, LocalOpRefusal, MoveFacesRequest, OffsetFacesRequest, PlanarRegion, Point2,
        Session, ShellBodyRequest, ShellRefusal, SphereRequest, SweepOutcome, SweepPathSegment,
        SweepRefusal, SweepRegionRequest, TorusRequest, Transform, Vec3,
    };
    use kcore::math::atan2;

    /// Walls that must still be built: beyond the guard band, however thin.
    const WALLS: [f64; 3] = [3e-7, 1e-6, 1e-5];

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
    fn returning(session: &mut Session, id: &PartId, frame: Frame, aside: f64) -> SweepOutcome {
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
        let mut edit = session.edit_part(id.clone()).unwrap();
        edit.sweep_region(request).unwrap().into_result().unwrap()
    }

    fn bodies(session: &Session, part: &PartId) -> usize {
        session.part(part.clone()).unwrap().bodies().count()
    }

    fn ask(session: &Session, part: &PartId, body: &BodyId) -> BodyEmbeddingOutcome {
        let part = session.part(part.clone()).unwrap();
        let request = BodyEmbeddingRequest::new(body.clone());
        part.check_body_embedding(request)
            .unwrap()
            .into_result()
            .unwrap()
    }

    /// Coordinates in a frame.
    fn within(frame: &Frame, p: Point3) -> [f64; 3] {
        let d = p - frame.origin();
        [frame.x(), frame.y(), frame.z()].map(|axis| d.dot(axis))
    }

    fn block(session: &mut Session, part: &PartId, frame: Frame, size: [f64; 3]) -> BodyId {
        let mut edit = session.edit_part(part.clone()).unwrap();
        let made = edit.create_block(BlockRequest::new(frame, size)).unwrap();
        made.into_result().unwrap().body()
    }

    fn subtract(session: &mut Session, part: &PartId, a: BodyId, b: BodyId) -> BodyId {
        let mut edit = session.edit_part(part.clone()).unwrap();
        let request = BooleanBodiesRequest::new(BooleanOperation::Subtract, a, b)
            .with_strategy(BooleanStrategy::General);
        let outcome = edit.boolean_bodies(request).unwrap().into_result().unwrap();
        let BooleanOutcome::Success(made) = outcome else {
            panic!("{outcome:?}");
        };
        made.bodies()[0].clone()
    }

    /// A 40 x 40 x 20 block centred on `frame` with holes `[x, radius,
    /// depth]` drilled down from its top.
    fn drilled(session: &mut Session, part: &PartId, frame: Frame, holes: &[[f64; 3]]) -> BodyId {
        let mut body = block(session, part, frame, [40.0, 40.0, 20.0]);
        for &[x, radius, depth] in holes {
            let at = Frame::new(frame.point_at(x, 0.0, 10.0), -frame.z(), frame.x()).unwrap();
            let mut edit = session.edit_part(part.clone()).unwrap();
            let drill = edit.create_cylinder(CylinderRequest::new(at, radius, depth));
            let drill = drill.unwrap().into_result().unwrap().body();
            drop(edit);
            body = subtract(session, part, body, drill);
        }
        body
    }

    /// Both faces of the body, or an edge or vertex of one, are named.
    fn assert_named(found: &BodyEmbeddingViolation) {
        assert_eq!(found.entities().len(), 2, "{found:?}");
    }

    /// The bottom of a block passes through the floor of a hole, moved in
    /// each way a face can be moved; short of it by a thin wall it is built.
    #[test]
    fn faces_moved_through_a_hole_floor_are_refused() {
        for frame in frames() {
            let mut session = Kernel::new().create_session();
            let id = session.create_part();
            let down = -frame.z();

            // The floor lies at -2; the bottom moves up from -10.
            let body = drilled(&mut session, &id, frame, &[[0.0, 3.0, 12.0]]);
            let bottom = facing(&session, &id, &body, down);
            let offset = |session: &mut Session, distance: f64| {
                let request =
                    OffsetFacesRequest::new(body.clone(), vec![(bottom.clone(), distance)]);
                let mut edit = session.edit_part(id.clone()).unwrap();
                edit.offset_faces(request).unwrap().into_result().unwrap()
            };
            for wall in WALLS {
                let made = offset(&mut session, wall - 8.0);
                let made = made.created().expect("offset").bodies()[0].clone();
                let volume = 1600.0 * (12.0 + wall) - PI * 9.0 * 12.0;
                close(measure(&session, &id, &made).0, volume, "offset");
            }
            let before = bodies(&session, &id);
            let outcome = offset(&mut session, -10.0);
            let Some(ShellRefusal::NotEmbedded(found)) = outcome.refusal() else {
                panic!("{outcome:?}");
            };
            assert_named(found);
            let [x, y, z] = within(&frame, found.witness());
            assert!((x * x + y * y).sqrt() < 3.0 + 1e-6, "{x} {y}");
            assert!((-2.0 - 1e-6..=1e-6).contains(&z), "{z}");
            assert_eq!(bodies(&session, &id), before);

            // The floor at -7, the bottom moved.
            let body = drilled(&mut session, &id, frame, &[[0.0, 3.0, 17.0]]);
            let bottom = vec![facing(&session, &id, &body, down)];
            let shift = |session: &mut Session, up: f64| {
                let up = Transform::translation(frame.z() * up).unwrap();
                let request = MoveFacesRequest::new(body.clone(), bottom.clone(), up);
                let mut edit = session.edit_part(id.clone()).unwrap();
                edit.move_faces(request).unwrap().into_result().unwrap()
            };
            for wall in WALLS {
                let made = shift(&mut session, 3.0 - wall);
                let made = made.created().expect("moved").bodies()[0].clone();
                let volume = 1600.0 * (17.0 + wall) - PI * 9.0 * 17.0;
                close(measure(&session, &id, &made).0, volume, "moved");
            }
            let before = bodies(&session, &id);
            let outcome = shift(&mut session, 5.0);
            let Some(LocalOpRefusal::NotEmbedded(found)) = outcome.refusal() else {
                panic!("{outcome:?}");
            };
            assert_named(found);

            // The bottom tilted about its edge at x = -20: above that edge
            // by `(x + 20) tan(angle)`, first at the floor at x = 3.
            let neutral = Frame::new(frame.point_at(-20.0, 0.0, -10.0), frame.x(), frame.y());
            let neutral = neutral.unwrap();
            let tilt = |session: &mut Session, angle: f64| {
                let request =
                    DraftFacesRequest::new(body.clone(), bottom.clone(), frame.x(), neutral, angle);
                let mut edit = session.edit_part(id.clone()).unwrap();
                edit.draft_faces(request).unwrap().into_result().unwrap()
            };
            let outcome = tilt(&mut session, 0.3);
            let Some(LocalOpRefusal::NotEmbedded(found)) = outcome.refusal() else {
                panic!("{outcome:?}");
            };
            assert_named(found);
            assert_eq!(bodies(&session, &id), before);
            for wall in WALLS {
                let rise = 3.0 - wall;
                let made = tilt(&mut session, atan2(rise, 23.0));
                let made = made.created().expect("drafted").bodies()[0].clone();
                let volume = 1600.0 * (20.0 - 20.0 * rise / 23.0) - PI * 9.0 * 17.0;
                close(measure(&session, &id, &made).0, volume, "drafted");
            }
        }
    }

    /// The cavity of a closed shell has 6 - 2 t of room under the hole.
    #[test]
    fn a_shell_whose_walls_meet_under_a_hole_has_a_ring_for_a_cavity() {
        for frame in frames() {
            let mut session = Kernel::new().create_session();
            let id = session.create_part();
            let body = drilled(&mut session, &id, frame, &[[0.0, 5.0, 14.0]]);
            let shell = |session: &mut Session, t: f64| {
                let request = ShellBodyRequest::new(body.clone(), Vec::new(), t);
                let mut edit = session.edit_part(id.clone()).unwrap();
                edit.shell_body(request).unwrap().into_result().unwrap()
            };
            for room in WALLS {
                let t = 3.0 - 0.5 * room;
                let made = shell(&mut session, t);
                let made = made.created().expect("shelled").bodies()[0].clone();
                let side = 40.0 - 2.0 * t;
                let cavity = side * side * (20.0 - 2.0 * t) - PI * (5.0 + t) * (5.0 + t) * 14.0;
                let volume = 32000.0 - PI * 25.0 * 14.0 - cavity;
                close(measure(&session, &id, &made).0, volume, "shelled");
            }
            // At t = 4 the walls under the hole run into each other: the
            // hole's wall stands on the bottom and the cavity is a ring.
            let made = shell(&mut session, 4.0);
            let made = made.created().expect("shelled").bodies()[0].clone();
            let cavity = (32.0 * 32.0 - PI * 81.0) * 12.0;
            let volume = 32000.0 - PI * 25.0 * 14.0 - cavity;
            close(measure(&session, &id, &made).0, volume, "ring");
        }
    }

    /// Two bores of radius 2, 8 apart, widened until they meet.
    #[test]
    fn bores_widened_into_each_other_are_refused() {
        for frame in frames() {
            let mut session = Kernel::new().create_session();
            let id = session.create_part();
            let holes = [[-4.0, 2.0, 12.0], [4.0, 2.0, 12.0]];
            let body = drilled(&mut session, &id, frame, &holes);
            let part = session.part(id.clone()).unwrap();
            let mut walls: Vec<_> = part.body(body.clone()).unwrap().faces().unwrap().collect();
            walls.retain(|face| {
                let surface = part.face(face.clone()).unwrap().surface();
                let surface = part.surface(surface).unwrap().analytic();
                matches!(surface, Some(AnalyticSurface::Cylinder { .. }))
            });
            assert_eq!(walls.len(), 2);
            let widen = |session: &mut Session, by: f64| {
                let moves = walls.iter().map(|face| (face.clone(), -by)).collect();
                let mut edit = session.edit_part(id.clone()).unwrap();
                let outcome = edit.offset_faces(OffsetFacesRequest::new(body.clone(), moves));
                outcome.unwrap().into_result().unwrap()
            };
            for wall in WALLS {
                let radius = 4.0 - 0.5 * wall;
                let made = widen(&mut session, radius - 2.0);
                let made = made.created().expect("widened").bodies()[0].clone();
                let volume = 32000.0 - 2.0 * PI * radius * radius * 12.0;
                close(measure(&session, &id, &made).0, volume, "widened");
            }
            // Their rims cross in the top face, which is refused as such.
            for by in [2.0, 2.1] {
                let outcome = widen(&mut session, by);
                assert!(
                    matches!(
                        outcome.refusal(),
                        Some(ShellRefusal::BoundaryCrosses { .. } | ShellRefusal::NotEmbedded(_))
                    ),
                    "{outcome:?}"
                );
            }
        }
    }

    #[test]
    fn a_sweep_that_runs_into_itself_is_refused() {
        for frame in frames() {
            let mut session = Kernel::new().create_session();
            let id = session.create_part();
            let clear = returning(&mut session, &id, frame, 0.9).body();
            let clear = clear.expect("swept");
            assert_eq!(ask(&session, &id, &clear), BodyEmbeddingOutcome::Embedded);
            let outcome = returning(&mut session, &id, frame, 0.79);
            let SweepOutcome::Refused(SweepRefusal::NotEmbedded {
                segments, witness, ..
            }) = outcome
            else {
                panic!("{outcome:?}");
            };
            // The first and the last run overlap.
            assert_eq!(segments, Some([0, 8]));
            let [x, y, z] = within(&frame, witness);
            assert!((0.49 - 1e-9..=0.5 + 1e-9).contains(&x), "{x}");
            assert!((-0.2 - 1e-9..=0.4 + 1e-9).contains(&y), "{y}");
            assert!((-1e-9..=2.0 + 1e-9).contains(&z), "{z}");
            assert_eq!(bodies(&session, &id), 1);
        }
    }

    /// A chamfer of the block's upright edge that reaches the corner of a
    /// pocket leaves two parts joined in a line.
    #[test]
    fn a_blend_that_grazes_a_pocket_is_refused() {
        for frame in frames() {
            let mut session = Kernel::new().create_session();
            let id = session.create_part();
            let solid = block(&mut session, &id, frame, [4.0, 4.0, 2.0]);
            let above = frame.with_origin(frame.point_at(0.0, 0.0, 1.0));
            let pocket = block(&mut session, &id, above, [2.0, 2.0, 2.0]);
            let body = subtract(&mut session, &id, solid, pocket);
            let part = session.part(id.clone()).unwrap();
            let view = part.body(body.clone()).unwrap();
            let upright: Vec<_> = view
                .edges()
                .unwrap()
                .filter(|edge| {
                    let ends = part.edge(edge.clone()).unwrap().vertices();
                    ends.into_iter().flatten().all(|v| {
                        let at = part.vertex(v).unwrap().position().unwrap();
                        let [x, y, _] = within(&frame, at);
                        (x + 2.0).abs() < 1e-9 && (y + 2.0).abs() < 1e-9
                    })
                })
                .collect();
            assert_eq!(upright.len(), 1);
            let bevel = |session: &mut Session, distance: f64| {
                let shape = EdgeBlendShape::Chamfer { distance };
                let request = BlendEdgesRequest::new(body.clone(), upright.clone(), shape);
                let mut edit = session.edit_part(id.clone()).unwrap();
                edit.blend_edges(request).unwrap().into_result().unwrap()
            };
            for wall in WALLS {
                let d = 2.0 - wall;
                let made = bevel(&mut session, d).body().expect("blended");
                close(measure(&session, &id, &made).0, 28.0 - d * d, "blended");
            }
            let before = bodies(&session, &id);
            let outcome = bevel(&mut session, 2.0);
            // The engine refuses the cut before the check is asked.
            let Some(BlendRefusal::EngineRefused {
                reason: GeneralBooleanRefusal::NonManifoldResult { at },
                ..
            }) = outcome.refusal()
            else {
                panic!("{outcome:?}");
            };
            let [x, y, z] = within(&frame, *at);
            assert!((x + 1.0).abs() < 1e-6 && (y + 1.0).abs() < 1e-6, "{x} {y}");
            assert!((-1e-6..=1.0 + 1e-6).contains(&z), "{z}");
            assert_eq!(bodies(&session, &id), before);
        }
    }

    /// A cut whose face runs through the step's inner edge would leave two
    /// parts that hang together in a line: the engine refuses it.
    #[test]
    fn a_cut_that_leaves_parts_joined_in_a_line_is_refused() {
        let step = [(0., 0.), (4., 0.), (4., 1.), (2., 1.), (2., 3.), (0., 3.)];
        let wedge = [(-1.0, 4.0), (-1.0, -1.0), (4.0, -1.0)];
        for frame in frames() {
            let mut session = Kernel::new().create_session();
            let id = session.create_part();
            let mut extruded = |points: &[(f64, f64)], from: f64, height: f64| {
                let points: Vec<_> = points.iter().map(|&(x, y)| Point2::new(x, y)).collect();
                let at = frame.with_origin(frame.point_at(0.0, 0.0, from));
                let region = PlanarRegion::polygon(&points);
                let mut edit = session.edit_part(id.clone()).unwrap();
                let made = edit.extrude_region(ExtrudeRegionRequest::new(at, region, height));
                made.unwrap().into_result().unwrap().body().unwrap()
            };
            let (step, wedge) = (extruded(&step, 0.0, 5.0), extruded(&wedge, -1.0, 7.0));
            let mut edit = session.edit_part(id.clone()).unwrap();
            let request = BooleanBodiesRequest::new(BooleanOperation::Subtract, step, wedge)
                .with_strategy(BooleanStrategy::General);
            let outcome = edit.boolean_bodies(request).unwrap().into_result().unwrap();
            let BooleanOutcome::Refused(BooleanRefusal::General(
                GeneralBooleanRefusal::NonManifoldResult { at },
            )) = outcome
            else {
                panic!("{outcome:?}");
            };
            let [x, y, z] = within(&frame, at);
            assert!((x - 2.0).abs() < 1e-6 && (y - 1.0).abs() < 1e-6, "{x} {y}");
            assert!((-1e-6..=5.0 + 1e-6).contains(&z), "{z}");
        }
    }

    /// A shaft of height 4 with a bore of radius 0.5 across its middle: the
    /// top comes down to the bore's rim, on an intersection curve, at 2.5.
    #[test]
    fn a_cross_drilled_shaft_is_embedded_until_its_top_reaches_the_hole() {
        for frame in frames() {
            let mut bench = crate::lower::tests::Bench::new();
            let (body, _) = bench.commit(&crate::lower::tests::bored_shaft(frame).0);
            let (session, id) = (&mut bench.session, &bench.part);
            assert!(ask(session, id, &body).is_embedded());
            let top = facing(session, id, &body, frame.z());
            let lower = |session: &mut Session, by: f64| {
                let request = OffsetFacesRequest::new(body.clone(), vec![(top.clone(), -by)]);
                let mut edit = session.edit_part(id.clone()).unwrap();
                edit.offset_faces(request).unwrap().into_result().unwrap()
            };
            let whole = measure(session, id, &body).0;
            let made = lower(session, 1.5 - 1e-5);
            let made = made.created().expect("offset").bodies()[0].clone();
            assert!(ask(session, id, &made).is_embedded());
            let volume = whole - PI * (1.5 - 1e-5);
            close(measure(session, id, &made).0, volume, "cut down");
            // Below that the replacement of the carrier itself is refused.
            let refused = lower(session, 1.7);
            assert!(
                matches!(
                    refused.refusal(),
                    Some(ShellRefusal::BoundaryCrosses { .. })
                ),
                "{refused:?}"
            );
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
