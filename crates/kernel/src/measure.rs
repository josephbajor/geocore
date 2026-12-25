//! Closed-form solid measurement through the neutral modeling layer.
//!
//! [`Part::body_properties`] returns proof-carrying enclosures and refuses a
//! body whose Full check is not valid. This query evaluates the exact
//! boundary integrals of a solid bounded by planes and cylinders in floating
//! point instead: it measures every such solid, and its values carry no
//! error bound.

use kcore::operation::OperationScope;
use kgraph::EvalBudgetProfile;

use crate::error::Result;
use crate::operation::{OperationOutcome, OperationSettings};
use crate::session::Part;
use crate::{BodyId, FaceId, Point3};

/// Typed request for closed-form solid volume, area, and centroid.
#[derive(Debug, Clone, PartialEq)]
pub struct MeasureBodyRequest {
    body: BodyId,
    settings: OperationSettings,
}

impl MeasureBodyRequest {
    /// Construct a request using default operation settings.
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

    /// Body being measured.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// Floating-point values of a solid's exact boundary integrals.
#[derive(Debug, Clone, PartialEq)]
pub struct BodyMeasure {
    body: BodyId,
    volume: f64,
    surface_area: f64,
    centroid: Option<Point3>,
    face_areas: Vec<(FaceId, f64)>,
}

impl BodyMeasure {
    /// Measured body.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    /// Enclosed volume, with cavities subtracted.
    pub const fn volume(&self) -> f64 {
        self.volume
    }

    /// Total boundary area.
    pub const fn surface_area(&self) -> f64 {
        self.surface_area
    }

    /// Centroid of the enclosed volume, absent when the volume is zero.
    pub const fn centroid(&self) -> Option<Point3> {
        self.centroid
    }

    /// Area of every face, in the body's face order.
    pub fn face_areas(&self) -> &[(FaceId, f64)] {
        &self.face_areas
    }

    /// Area of one face of the body.
    pub fn face_area(&self, face: &FaceId) -> Option<f64> {
        self.face_areas
            .iter()
            .find(|(candidate, _)| candidate == face)
            .map(|&(_, area)| area)
    }
}

/// Why a body has no closed-form measure.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BodyMeasureRefusal {
    /// The body is not a solid bounded by planes and cylinders with line and
    /// circle edges.
    OutsideDomain,
}

/// Complete value outcome of a closed-form measurement.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BodyMeasureOutcome {
    /// The boundary integrals were evaluated.
    Measured(BodyMeasure),
    /// Nothing was measured; the reason is explicit.
    Refused(BodyMeasureRefusal),
}

impl BodyMeasureOutcome {
    /// Measured values, absent after a refusal.
    pub const fn measure(&self) -> Option<&BodyMeasure> {
        match self {
            Self::Measured(measure) => Some(measure),
            Self::Refused(_) => None,
        }
    }

    /// Refusal, absent after success.
    pub const fn refusal(&self) -> Option<&BodyMeasureRefusal> {
        match self {
            Self::Measured(_) => None,
            Self::Refused(refusal) => Some(refusal),
        }
    }
}

impl Part<'_> {
    /// Evaluate one solid's volume, surface area, centroid, and face areas
    /// from its exact boundary integrals.
    ///
    /// The values are floating-point evaluations without an error bound and
    /// do not depend on the body's Full check; use
    /// [`Part::body_properties`] for proof-carrying enclosures.
    pub fn measure_body(
        &self,
        request: MeasureBodyRequest,
    ) -> Result<OperationOutcome<BodyMeasureOutcome>> {
        let MeasureBodyRequest { body, settings } = request;
        self.body(body.clone())?;
        let context = settings
            .context(self.policy)?
            .with_family_budget_defaults(EvalBudgetProfile::v1_defaults());
        let scope = OperationScope::new(&context);
        let refused = BodyMeasureOutcome::Refused(BodyMeasureRefusal::OutsideDomain);
        let result = (|| -> Result<BodyMeasureOutcome> {
            let Ok(brep) = kmodel::extract::extract_solid(&self.state.store, body.raw()) else {
                return Ok(refused);
            };
            let mut volume = 0.0;
            let mut surface_area = 0.0;
            let mut moment = [0.0; 3];
            let mut face_areas = Vec::with_capacity(brep.faces.len());
            for (index, face) in brep.faces.iter().enumerate() {
                let (Ok(terms), [source]) =
                    (kmodel::measure::face_terms(&brep, index), &face.sources[..])
                else {
                    return Ok(refused);
                };
                volume += terms.volume;
                surface_area += terms.area;
                for (total, term) in moment.iter_mut().zip(terms.moment) {
                    *total += term;
                }
                face_areas.push((FaceId::new(self.id.clone(), *source), terms.area));
            }
            let centroid = (volume > 0.0)
                .then(|| Point3::new(moment[0] / volume, moment[1] / volume, moment[2] / volume));
            Ok(BodyMeasureOutcome::Measured(BodyMeasure {
                body,
                volume,
                surface_area,
                centroid,
                face_areas,
            }))
        })();
        Ok(scope.finish_typed(result))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        BlockRequest, BodyPropertiesRequest, BooleanBodiesRequest, BooleanOperation,
        BooleanOutcome, BooleanResult, BooleanStrategy, CylinderRequest, Frame, Kernel, Vec3,
    };

    const PI: f64 = core::f64::consts::PI;

    fn close(actual: f64, expected: f64) -> bool {
        (actual - expected).abs() <= 1e-12 * expected.abs().max(1.0)
    }

    #[test]
    fn closed_form_measure_matches_certified_enclosures_and_closed_forms() {
        let mut session = Kernel::new().create_session();
        let part_id = session.create_part();
        let frame = Frame::new(
            Point3::new(1.0, -2.0, 0.5),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let block = session
            .edit_part(part_id.clone())
            .unwrap()
            .create_block(BlockRequest::new(frame, [4.0, 3.0, 2.0]))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let cylinder = session
            .edit_part(part_id.clone())
            .unwrap()
            .create_cylinder(CylinderRequest::new(frame, 1.5, 3.0))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let part = session.part(part_id).unwrap();
        // (body, volume, area, centroid, face areas sorted)
        let cases = [
            (
                block,
                24.0,
                52.0,
                Point3::new(1.0, -2.0, 0.5),
                vec![6.0, 6.0, 8.0, 8.0, 12.0, 12.0],
            ),
            (
                cylinder,
                PI * 2.25 * 3.0,
                2.0 * PI * 2.25 + 2.0 * PI * 1.5 * 3.0,
                Point3::new(1.0, -2.0, 2.0),
                vec![PI * 2.25, PI * 2.25, 2.0 * PI * 1.5 * 3.0],
            ),
        ];
        for (body, volume, area, centroid, mut faces) in cases {
            let outcome = part
                .measure_body(MeasureBodyRequest::new(body.clone()))
                .unwrap()
                .into_result()
                .unwrap();
            let measure = outcome.measure().expect("measured");
            assert!(close(measure.volume(), volume), "{}", measure.volume());
            assert!(close(measure.surface_area(), area));
            let at = measure.centroid().unwrap();
            assert!((at - centroid).norm() <= 1e-12, "{at:?}");

            let mut areas: Vec<f64> = measure.face_areas().iter().map(|&(_, a)| a).collect();
            areas.sort_by(f64::total_cmp);
            faces.sort_by(f64::total_cmp);
            assert_eq!(areas.len(), faces.len());
            assert!(areas.iter().zip(&faces).all(|(a, e)| close(*a, *e)));
            let listed: Vec<FaceId> = part.body(body.clone()).unwrap().faces().unwrap().collect();
            assert!(listed.iter().all(|face| measure.face_area(face).is_some()));

            // The proof-carrying enclosures contain the closed-form values.
            let certified = part
                .body_properties(BodyPropertiesRequest::new(body))
                .unwrap()
                .into_result()
                .unwrap();
            let certified = certified.properties().expect("certified");
            let slack = |bound: f64| bound + 1e-12;
            assert!(
                (certified.volume().value() - measure.volume()).abs()
                    <= slack(certified.volume().error_bound())
            );
            assert!(
                (certified.surface_area().value() - measure.surface_area()).abs()
                    <= slack(certified.surface_area().error_bound())
            );
            assert!(
                (certified.centroid().value() - at).norm()
                    <= slack(certified.centroid().error_bound())
            );
        }
    }

    #[test]
    fn bodies_without_a_full_proof_are_still_measured() {
        let mut session = Kernel::new().create_session();
        let part_id = session.create_part();
        let low = Frame::new(
            Point3::new(0.0, 0.0, -1.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let outer = session
            .edit_part(part_id.clone())
            .unwrap()
            .create_cylinder(CylinderRequest::new(Frame::world(), 2.0, 4.0))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let bore = session
            .edit_part(part_id.clone())
            .unwrap()
            .create_cylinder(CylinderRequest::new(low, 1.0, 6.0))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let outcome = session
            .edit_part(part_id.clone())
            .unwrap()
            .boolean_bodies(
                BooleanBodiesRequest::new(BooleanOperation::Subtract, outer, bore)
                    .with_strategy(BooleanStrategy::General),
            )
            .unwrap()
            .into_result()
            .unwrap();
        let BooleanOutcome::Success(BooleanResult::Created(created)) = outcome else {
            panic!("tube was not created: {outcome:?}");
        };
        let tube = created.bodies()[0].clone();
        let part = session.part(part_id).unwrap();
        // The tube's Full check is indeterminate, so nothing is certified.
        assert!(
            part.body_properties(BodyPropertiesRequest::new(tube.clone()))
                .unwrap()
                .into_result()
                .unwrap()
                .properties()
                .is_none()
        );
        let outcome = part
            .measure_body(MeasureBodyRequest::new(tube))
            .unwrap()
            .into_result()
            .unwrap();
        let measure = outcome.measure().expect("measured");
        assert!(close(measure.volume(), 12.0 * PI));
        assert!(close(measure.surface_area(), 2.0 * 3.0 * PI + 24.0 * PI));
        assert!((measure.centroid().unwrap() - Point3::new(0.0, 0.0, 2.0)).norm() <= 1e-12);
    }
}
