//! Whole-body deletion at the supported facade boundary.
//!
//! A modeling history consumes bodies: tools are subtracted, intermediates
//! are replaced by results. Deletion removes one body with its complete
//! topology and the geometry that only it used, in one checked transaction.
//! What else uses that geometry is asked of the ownership index, so the cost
//! follows the deleted bodies and not the part. A caller with many bodies to
//! drop still names them in one [`DeleteBodiesRequest`]: one transaction, one
//! check.

use std::collections::HashSet;

use kcore::operation::OperationScope;
use kgraph::{EvalBudgetProfile, EvalLimits};

use crate::operation::{ChangeJournal, OperationOutcome, OperationSettings};
use crate::{BodyId, EdgeId, Error, FaceId, PartEdit, Result, VertexId};

/// Typed request to delete one complete body.
#[derive(Debug, Clone, PartialEq)]
pub struct DeleteBodyRequest {
    body: BodyId,
    settings: OperationSettings,
}

impl DeleteBodyRequest {
    /// Construct a deletion request using default operation settings.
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

    /// Body to delete.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// Typed request to delete several complete bodies at once.
#[derive(Debug, Clone, PartialEq)]
pub struct DeleteBodiesRequest {
    bodies: Vec<BodyId>,
    settings: OperationSettings,
}

impl DeleteBodiesRequest {
    /// Construct a deletion request using default operation settings. A body
    /// named twice is deleted once.
    pub fn new(bodies: impl IntoIterator<Item = BodyId>) -> Self {
        let mut seen = HashSet::new();
        Self {
            bodies: bodies
                .into_iter()
                .filter(|body| seen.insert(body.clone()))
                .collect(),
            settings: OperationSettings::default(),
        }
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Bodies to delete, each once, in the order given.
    pub fn bodies(&self) -> &[BodyId] {
        &self.bodies
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// Committed deletion of several bodies in one transaction.
///
/// Every identity reported here is stale.
#[derive(Debug)]
pub struct BodiesDeleted {
    bodies: Vec<BodyId>,
    faces: Vec<FaceId>,
    edges: Vec<EdgeId>,
    vertices: Vec<VertexId>,
    journal: ChangeJournal,
}

impl BodiesDeleted {
    /// Deleted bodies in the order requested.
    pub fn bodies(&self) -> &[BodyId] {
        &self.bodies
    }

    /// Deleted faces, body after body, each in its former traversal order.
    pub fn faces(&self) -> &[FaceId] {
        &self.faces
    }

    /// Deleted edges, body after body, each in first-use order.
    pub fn edges(&self) -> &[EdgeId] {
        &self.edges
    }

    /// Deleted vertices, body after body, each in first-use order.
    pub fn vertices(&self) -> &[VertexId] {
        &self.vertices
    }

    /// Deterministic committed mutation evidence, including one `Deleted`
    /// lineage event for each body.
    pub const fn journal(&self) -> &ChangeJournal {
        &self.journal
    }
}

/// Committed deletion of one body.
///
/// Every identity reported here is stale: it names what was removed so a
/// caller can drop references it still holds.
#[derive(Debug)]
pub struct BodyDeleted {
    body: BodyId,
    faces: Vec<FaceId>,
    edges: Vec<EdgeId>,
    vertices: Vec<VertexId>,
    journal: ChangeJournal,
}

impl BodyDeleted {
    /// Deleted body identity.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    /// Deleted faces in the body's former traversal order.
    pub fn faces(&self) -> &[FaceId] {
        &self.faces
    }

    /// Deleted edges in first-use order.
    pub fn edges(&self) -> &[EdgeId] {
        &self.edges
    }

    /// Deleted vertices in first-use order.
    pub fn vertices(&self) -> &[VertexId] {
        &self.vertices
    }

    /// Deterministic committed mutation evidence, including one `Deleted`
    /// lineage event for the body.
    pub const fn journal(&self) -> &ChangeJournal {
        &self.journal
    }
}

impl PartEdit<'_> {
    /// Delete one body with its whole topology and checked-commit the
    /// removal atomically.
    ///
    /// Geometry attached to the body is removed with it unless another body
    /// still uses it or another geometry node depends on it. Wrong-part and
    /// stale identities are rejected before an operation scope starts. Other
    /// bodies and their identities are unchanged; identities of the deleted
    /// body and of its faces, edges, and vertices become stale.
    pub fn delete_body(
        &mut self,
        request: DeleteBodyRequest,
    ) -> Result<OperationOutcome<BodyDeleted>> {
        let DeleteBodyRequest { body, settings } = request;
        let outcome = self.delete_bodies(DeleteBodiesRequest {
            bodies: vec![body.clone()],
            settings,
        })?;
        Ok(outcome.map(|deleted| BodyDeleted {
            body,
            faces: deleted.faces,
            edges: deleted.edges,
            vertices: deleted.vertices,
            journal: deleted.journal,
        }))
    }

    /// [`Self::delete_body`] for several bodies in one checked transaction:
    /// all of them go, or none. The result is the one of deleting them in
    /// turn, for the cost of one commit.
    ///
    /// An empty request commits nothing new and succeeds.
    pub fn delete_bodies(
        &mut self,
        request: DeleteBodiesRequest,
    ) -> Result<OperationOutcome<BodiesDeleted>> {
        let DeleteBodiesRequest { bodies, settings } = request;
        for body in &bodies {
            self.as_part().body(body.clone())?;
        }

        let context = settings
            .context(self.policy)?
            .with_family_budget_defaults(EvalBudgetProfile::v1_defaults());
        EvalLimits::from_budget_plan(&context.effective_budget())?;
        let mut scope = OperationScope::new(&context);
        let part = self.id.clone();
        let result = (|| -> kcore::error::Result<BodiesDeleted> {
            let raw: Vec<_> = bodies.iter().map(BodyId::raw).collect();
            let mut transaction = self.state.store.transaction()?;
            let removed = transaction.delete_bodies(&raw)?;
            let journal = transaction.commit_checked_in_scope(&[], &mut scope, 0)?;
            let mut deleted = BodiesDeleted {
                bodies,
                faces: Vec::new(),
                edges: Vec::new(),
                vertices: Vec::new(),
                journal: ChangeJournal::from_raw(part.clone(), journal),
            };
            for body in removed {
                let faces = body.faces.into_iter();
                (deleted.faces).extend(faces.map(|face| FaceId::new(part.clone(), face)));
                let edges = body.edges.into_iter();
                (deleted.edges).extend(edges.map(|edge| EdgeId::new(part.clone(), edge)));
                let vertices = body.vertices.into_iter();
                (deleted.vertices).extend(vertices.map(|v| VertexId::new(part.clone(), v)));
            }
            Ok(deleted)
        })()
        .map_err(Error::from);
        Ok(scope.finish_typed(result))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        BlockRequest, BodyPropertiesRequest, CylinderRequest, EntityKind, Frame, Kernel, Point3,
    };

    #[test]
    fn deleting_a_tool_body_leaves_the_part_with_the_other_body_only() {
        let mut session = Kernel::new().create_session();
        let part_id = session.create_part();
        let mut edit = session.edit_part(part_id.clone()).unwrap();
        let keep = edit
            .create_block(BlockRequest::new(Frame::world(), [4.0, 3.0, 2.0]))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let tool = edit
            .create_cylinder(CylinderRequest::new(
                Frame::world().with_origin(Point3::new(9.0, 0.0, 0.0)),
                1.0,
                2.0,
            ))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let faces_of = |part: &crate::Part<'_>, body: &BodyId| -> Vec<FaceId> {
            part.body(body.clone()).unwrap().faces().unwrap().collect()
        };
        let tool_face = faces_of(&edit.as_part(), &tool)[0].clone();
        let keep_faces = faces_of(&edit.as_part(), &keep);

        let deleted = edit
            .delete_body(DeleteBodyRequest::new(tool.clone()))
            .unwrap()
            .into_result()
            .unwrap();
        assert_eq!(deleted.body(), tool);
        assert_eq!(deleted.faces().len(), 3);
        assert_eq!(deleted.edges().len(), 2);
        assert!(deleted.vertices().is_empty());
        assert_eq!(deleted.journal().lineage_count(), 1);

        let part = session.part(part_id.clone()).unwrap();
        assert_eq!(part.bodies().count(), 1);
        assert!(matches!(
            part.body(tool.clone()),
            Err(Error::StaleEntity {
                kind: EntityKind::Body
            })
        ));
        assert!(matches!(
            part.face(tool_face),
            Err(Error::StaleEntity {
                kind: EntityKind::Face
            })
        ));
        assert_eq!(faces_of(&part, &keep), keep_faces);
        let volume = part
            .body_properties(BodyPropertiesRequest::new(keep))
            .unwrap()
            .into_result()
            .unwrap()
            .properties()
            .unwrap()
            .volume();
        assert!((volume.value() - 24.0).abs() <= volume.error_bound());

        // A second deletion of the same identity is a stale-entity error.
        let mut edit = session.edit_part(part_id).unwrap();
        assert!(matches!(
            edit.delete_body(DeleteBodyRequest::new(tool)),
            Err(Error::StaleEntity {
                kind: EntityKind::Body
            })
        ));
    }

    #[test]
    fn deleting_bodies_together_ends_where_deleting_them_in_turn_does() {
        let build = || {
            let mut session = Kernel::new().create_session();
            let part = session.create_part();
            let mut edit = session.edit_part(part.clone()).unwrap();
            let bodies: Vec<_> = (0..4)
                .map(|i| {
                    let at = Point3::new(9.0 * f64::from(i), 0.0, 0.0);
                    let request = CylinderRequest::new(Frame::world().with_origin(at), 1.0, 2.0);
                    let made = edit.create_cylinder(request).unwrap();
                    made.into_result().unwrap().body()
                })
                .collect();
            (session, part, bodies)
        };
        let xt = |session: &crate::Session, part: &crate::PartId, body: &BodyId| {
            let view = session.part(part.clone()).unwrap();
            let request = crate::ExportXtRequest::new(body.clone());
            let outcome = view.export_xt(request).unwrap().into_result().unwrap();
            format!("{outcome:?}")
        };

        let (mut one, part, bodies) = build();
        let mut edit = one.edit_part(part.clone()).unwrap();
        let mut faces = 0;
        for i in [2, 0, 3] {
            let request = DeleteBodyRequest::new(bodies[i].clone());
            let deleted = edit.delete_body(request).unwrap().into_result().unwrap();
            faces += deleted.faces().len();
        }
        let expected = xt(&one, &part, &bodies[1]);

        let (mut all, part, bodies) = build();
        let doomed = [2, 0, 3, 0].map(|i: usize| bodies[i].clone());
        let mut edit = all.edit_part(part.clone()).unwrap();
        let request = DeleteBodiesRequest::new(doomed);
        assert_eq!(request.bodies().len(), 3);
        let outcome = edit.delete_bodies(request.clone()).unwrap();
        let deleted = outcome.into_result().unwrap();
        assert_eq!(deleted.bodies(), request.bodies());
        assert_eq!((deleted.faces().len(), faces), (9, 9));
        assert_eq!(deleted.edges().len(), 6);
        assert_eq!(deleted.journal().lineage_count(), 3);
        // One stale body refuses the rest too.
        let request = DeleteBodiesRequest::new([bodies[1].clone(), bodies[0].clone()]);
        assert!(matches!(
            edit.delete_bodies(request),
            Err(Error::StaleEntity { .. })
        ));
        assert_eq!(
            edit.as_part().bodies().collect::<Vec<_>>(),
            [bodies[1].clone()]
        );
        assert_eq!(xt(&all, &part, &bodies[1]), expected);
    }

    #[test]
    fn wrong_part_bodies_are_rejected() {
        let mut session = Kernel::new().create_session();
        let first = session.create_part();
        let second = session.create_part();
        let body = session
            .edit_part(first)
            .unwrap()
            .create_block(BlockRequest::new(Frame::world(), [1.0, 1.0, 1.0]))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let mut edit = session.edit_part(second).unwrap();
        assert!(matches!(
            edit.delete_body(DeleteBodyRequest::new(body)),
            Err(Error::WrongPart { .. })
        ));
    }
}
