//! Geometric inquiry on a regenerated model: inertia, tight bounding boxes,
//! and plane sections of live (final) bodies.
//!
//! Planes and box frames are given as [`Placement`]s, evaluated like a
//! feature's: expressions read the model's parameters, and an `OnFace` base
//! resolves a persistent face name on a live body, so a query follows the
//! model through parameter edits. Values are the facade's floating-point
//! evaluations of exact forms; every facade refusal is a [`QueryError`].

use kernel::{
    BodyBounds, BodyBoundsOutcome, BodyBoundsRefusal, BodyBoundsRequest, BodyInertia,
    BodyMeasureRefusal, Frame, MeasureBodyRequest, PlaneSection, PlaneSectionOutcome,
    PlaneSectionRefusal, PlaneSectionRequest,
};

use crate::feature::{BodyRef, Placement, PlacementBase};
use crate::regen::{QueryError, RegenResult};

impl RegenResult {
    /// The model-space frame of a placement, with the model's parameters
    /// and live bodies.
    pub fn placement_frame(&self, placement: &Placement) -> Result<Frame, QueryError> {
        if let PlacementBase::OnFace(face) = &placement.base {
            self.built(face.body)?;
        }
        self.view()
            .frame(placement)
            .map_err(|failure| QueryError::Placement(Box::new(failure)))
    }

    /// Unit-density inertia of a live body: tensors about the world origin
    /// and the centroid, principal moments and axes.
    pub fn inertia(&self, body: BodyRef) -> Result<BodyInertia, QueryError> {
        let id = self.built(body)?.body.clone();
        let part = self.session().part(self.part_id())?;
        let outcome = part
            .measure_body(MeasureBodyRequest::new(id))?
            .into_result()?;
        match outcome.measure() {
            Some(measure) => measure
                .inertia()
                .copied()
                .ok_or(QueryError::ZeroVolume(body)),
            None => Err(QueryError::MeasureRefused(
                outcome
                    .refusal()
                    .copied()
                    .unwrap_or(BodyMeasureRefusal::OutsideDomain),
            )),
        }
    }

    /// Tight box of a live body along the world axes.
    pub fn bounds(&self, body: BodyRef) -> Result<BodyBounds, QueryError> {
        self.bounds_along(body, Frame::world())
    }

    /// Tight box of a live body in the coordinates of a placement's frame.
    pub fn bounds_in(
        &self,
        body: BodyRef,
        placement: &Placement,
    ) -> Result<BodyBounds, QueryError> {
        self.bounds_along(body, self.placement_frame(placement)?)
    }

    fn bounds_along(&self, body: BodyRef, frame: Frame) -> Result<BodyBounds, QueryError> {
        let id = self.built(body)?.body.clone();
        let part = self.session().part(self.part_id())?;
        let outcome = part
            .body_bounds(BodyBoundsRequest::new(id).in_frame(frame))?
            .into_result()?;
        match outcome {
            BodyBoundsOutcome::Bounded(bounds) => Ok(bounds),
            BodyBoundsOutcome::Refused(refusal) => Err(QueryError::BoundsRefused(refusal)),
            _ => Err(QueryError::BoundsRefused(BodyBoundsRefusal::OutsideDomain)),
        }
    }

    /// Section of a live body by the local `x, y` plane of `plane`, in that
    /// plane's coordinates; a plane that misses the body gives an empty
    /// section.
    pub fn section(&self, body: BodyRef, plane: &Placement) -> Result<PlaneSection, QueryError> {
        let id = self.built(body)?.body.clone();
        let frame = self.placement_frame(plane)?;
        let part = self.session().part(self.part_id())?;
        let outcome = part
            .section_body(PlaneSectionRequest::new(id, frame))?
            .into_result()?;
        match outcome {
            PlaneSectionOutcome::Sectioned(section) => Ok(section),
            PlaneSectionOutcome::Refused(refusal) => Err(QueryError::SectionRefused(refusal)),
            _ => Err(QueryError::SectionRefused(
                PlaneSectionRefusal::OutsideDomain,
            )),
        }
    }
}
