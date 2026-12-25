//! Whole-body deletion at the supported facade boundary.
//!
//! A modeling history consumes bodies: tools are subtracted, intermediates
//! are replaced by results. Deletion removes one body with its complete
//! topology and the geometry that only it used, in one checked transaction.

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
        self.as_part().body(body.clone())?;

        let context = settings
            .context(self.policy)?
            .with_family_budget_defaults(EvalBudgetProfile::v1_defaults());
        EvalLimits::from_budget_plan(&context.effective_budget())?;
        let mut scope = OperationScope::new(&context);
        let part = self.id.clone();
        let result = (|| -> kcore::error::Result<BodyDeleted> {
            let mut transaction = self.state.store.transaction()?;
            let deleted = transaction.delete_body(body.raw())?;
            let journal = transaction.commit_checked_in_scope(&[], &mut scope, 0)?;
            Ok(BodyDeleted {
                faces: deleted
                    .faces
                    .into_iter()
                    .map(|face| FaceId::new(part.clone(), face))
                    .collect(),
                edges: deleted
                    .edges
                    .into_iter()
                    .map(|edge| EdgeId::new(part.clone(), edge))
                    .collect(),
                vertices: deleted
                    .vertices
                    .into_iter()
                    .map(|vertex| VertexId::new(part.clone(), vertex))
                    .collect(),
                journal: ChangeJournal::from_raw(part.clone(), journal),
                body: body.clone(),
            })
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
