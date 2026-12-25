//! Reasons of draft, move-face, replace-face and delete-face refusals.

use kernel::{BodyEmbeddingFault, FaceId, LocalOpRefusal, Point3};

/// Why the facade's draft, face move, replacement or deletion built nothing; one
/// variant per [`LocalOpRefusal`] kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LocalOpReason {
    /// The target is not a solid the neutral form holds.
    OutsideDomain,
    /// A resolved face is not a face of the target.
    FaceNotInBody,
    /// A face is listed twice (two names resolve to one face).
    DuplicateFace,
    /// The pull direction is zero or not finite.
    InvalidPull,
    /// The draft angle is not finite or not inside `(-pi/2, pi/2)`.
    InvalidAngle,
    /// The neutral plane is not normal to the pull direction.
    NeutralNotNormalToPull,
    /// A drafted face is not parallel to the pull direction.
    NotParallelToPull,
    /// A drafted face is neither planar nor cylindrical.
    NotDraftable,
    /// The motion scales or reflects.
    NotRigid,
    /// The motion's image is not representable.
    InvalidMotion,
    /// The new surface's dimensions are invalid.
    InvalidSurface,
    /// The new surface faces the other way along the face's boundary.
    FacesOtherWay,
    /// An edge's length or arc vanishes.
    EdgeCollapses,
    /// An edge's ends overtake each other.
    EdgeReverses,
    /// Faces that were tangent along an edge no longer touch along it.
    TangencyLost,
    /// Faces that crossed along an edge would touch along it.
    TangencyGained,
    /// New faces meet in a curve outside lines, circles and ellipses.
    NonRepresentableMeeting,
    /// The new faces of an edge no longer meet.
    FacesNoLongerMeet,
    /// The new faces around a vertex no longer pass through one point.
    VertexUnresolved,
    /// A conical face would reach its carrier's apex.
    ApexInFace,
    /// The boundary of a planar face would cross itself.
    BoundaryCrosses,
    /// Every face of the target was to be deleted.
    NothingLeft,
    /// The faces around the named deleted one do not close the gap it
    /// leaves.
    GapNotClosed,
    /// The faces around the named deleted one close the gap in more than one
    /// way.
    GapAmbiguous,
    /// A face's loops reversed, or the volume is no longer positive.
    Inverted,
    /// A guarded comparison landed in the guard band.
    AmbiguousGeometry,
    /// The new boundary violates the neutral-form conventions.
    InvalidResult,
    /// The new boundary would pass through or touch itself.
    NotEmbedded(BodyEmbeddingFault),
    /// Whether the new boundary meets itself could not be decided.
    EmbeddingUndecided,
    /// The result could not be lowered into checked topology.
    LoweringRejected,
    /// The lowered candidate failed Fast validation.
    CandidateTopologyInvalid {
        /// Proven topology fault count.
        fault_count: usize,
    },
    /// Full checking proved a fault in the candidate.
    FullValidationRejected,
    /// A refusal kind this crate does not know yet.
    Unrecognized,
}

impl LocalOpReason {
    /// Reason of a facade refusal, the face it names (if any) and the
    /// model-space point it names (if any).
    pub fn of(refusal: &LocalOpRefusal) -> (LocalOpReason, Option<&FaceId>, Option<Point3>) {
        use LocalOpReason as R;
        use LocalOpRefusal as L;
        let plain = |reason| (reason, None, None);
        match refusal {
            L::OutsideDomain => plain(R::OutsideDomain),
            L::FaceNotInBody { face } => (R::FaceNotInBody, Some(face), None),
            L::DuplicateFace { face } => (R::DuplicateFace, Some(face), None),
            L::InvalidPull => plain(R::InvalidPull),
            L::InvalidAngle => plain(R::InvalidAngle),
            L::NeutralNotNormalToPull => plain(R::NeutralNotNormalToPull),
            L::NotParallelToPull { face } => (R::NotParallelToPull, Some(face), None),
            L::NotDraftable { face } => (R::NotDraftable, Some(face), None),
            L::NotRigid => plain(R::NotRigid),
            L::InvalidMotion => plain(R::InvalidMotion),
            L::InvalidSurface => plain(R::InvalidSurface),
            L::FacesOtherWay { face } => (R::FacesOtherWay, Some(face), None),
            L::EdgeCollapses { at } => (R::EdgeCollapses, None, Some(*at)),
            L::EdgeReverses { at } => (R::EdgeReverses, None, Some(*at)),
            L::TangencyLost { at } => (R::TangencyLost, None, Some(*at)),
            L::TangencyGained { at } => (R::TangencyGained, None, Some(*at)),
            L::NonRepresentableMeeting { at } => (R::NonRepresentableMeeting, None, Some(*at)),
            L::FacesNoLongerMeet { at } => (R::FacesNoLongerMeet, None, Some(*at)),
            L::VertexUnresolved { at } => (R::VertexUnresolved, None, Some(*at)),
            L::ApexInFace { face } => (R::ApexInFace, Some(face), None),
            L::BoundaryCrosses { face } => (R::BoundaryCrosses, Some(face), None),
            L::NothingLeft => plain(R::NothingLeft),
            L::GapNotClosed { face } => (R::GapNotClosed, Some(face), None),
            L::GapAmbiguous { face } => (R::GapAmbiguous, Some(face), None),
            L::Inverted => plain(R::Inverted),
            L::AmbiguousGeometry { at } => (R::AmbiguousGeometry, None, Some(*at)),
            L::InvalidResult => plain(R::InvalidResult),
            L::NotEmbedded(found) => (
                R::NotEmbedded(found.fault()),
                super::first_face(found.entities()),
                Some(found.witness()),
            ),
            L::EmbeddingUndecided(gap) => (
                R::EmbeddingUndecided,
                super::first_face(gap.entities()),
                gap.near(),
            ),
            L::LoweringRejected => plain(R::LoweringRejected),
            L::CandidateTopologyInvalid { fault_count } => plain(R::CandidateTopologyInvalid {
                fault_count: *fault_count,
            }),
            L::FullValidationRejected { .. } => plain(R::FullValidationRejected),
            _ => plain(R::Unrecognized),
        }
    }
}
