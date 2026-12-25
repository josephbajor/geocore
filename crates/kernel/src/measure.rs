//! Closed-form solid measurement through the neutral modeling layer.
//!
//! [`Part::body_properties`] returns proof-carrying enclosures and refuses a
//! body whose Full check is not valid. This query evaluates the exact
//! boundary integrals of a solid in floating point instead (planes,
//! cylinders, cones, spheres and tori bounded by lines, circles and
//! ellipses): volume, area, centroid and the unit-density inertia tensor,
//! with values that carry no error bound.

use kcore::operation::OperationScope;
use kgraph::EvalBudgetProfile;

use crate::error::Result;
use crate::operation::{OperationOutcome, OperationSettings};
use crate::session::Part;
use crate::{BodyId, FaceId, Point3, Vec3};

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
    inertia: Option<Box<BodyInertia>>,
}

/// Unit-density inertia of a solid's enclosed volume.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BodyInertia {
    about_origin: [[f64; 3]; 3],
    about_centroid: [[f64; 3]; 3],
    principal_moments: [f64; 3],
    principal_axes: [Option<Vec3>; 3],
}

impl BodyInertia {
    /// Inertia tensor about the world origin,
    /// `I_ij = ∫ (|x|² δ_ij − x_i x_j) dV`.
    pub const fn about_origin(&self) -> [[f64; 3]; 3] {
        self.about_origin
    }

    /// Inertia tensor about the centroid.
    pub const fn about_centroid(&self) -> [[f64; 3]; 3] {
        self.about_centroid
    }

    /// Principal moments about the centroid, ascending.
    pub const fn principal_moments(&self) -> [f64; 3] {
        self.principal_moments
    }

    /// Unit axis of each principal moment; `None` when the moment
    /// coincides with another one and its axis is not unique.
    pub const fn principal_axes(&self) -> [Option<Vec3>; 3] {
        self.principal_axes
    }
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

    /// Unit-density inertia, absent when the volume is zero.
    pub fn inertia(&self) -> Option<&BodyInertia> {
        self.inertia.as_deref()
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
    /// The body is not a solid whose boundary integrals are evaluated: faces
    /// on planes, cylinders, cones, spheres and tori with line, circle and
    /// ellipse edges.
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
    /// Evaluate one solid's volume, surface area, centroid, face areas and
    /// inertia from its exact boundary integrals.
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
            let mut second = [0.0; 6];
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
                let Ok(second_terms) = kmodel::measure::face_second_moments(&brep, index) else {
                    return Ok(refused);
                };
                for (total, term) in second.iter_mut().zip(second_terms) {
                    *total += term;
                }
                face_areas.push((FaceId::new(self.id.clone(), *source), terms.area));
            }
            let centroid = (volume > 0.0)
                .then(|| Point3::new(moment[0] / volume, moment[1] / volume, moment[2] / volume));
            let inertia = centroid.map(|c| Box::new(inertia_of(volume, c, second)));
            Ok(BodyMeasureOutcome::Measured(BodyMeasure {
                body,
                volume,
                surface_area,
                centroid,
                face_areas,
                inertia,
            }))
        })();
        Ok(scope.finish_typed(result))
    }
}

/// Tensors about the origin and the centroid from the second moments
/// `[xx, yy, zz, xy, yz, zx]`.
fn inertia_of(volume: f64, centroid: Point3, s: [f64; 6]) -> BodyInertia {
    let about = |m: [[f64; 3]; 3]| {
        let trace = m[0][0] + m[1][1] + m[2][2];
        let mut out = [[0.0; 3]; 3];
        for (i, row) in out.iter_mut().enumerate() {
            for (j, value) in row.iter_mut().enumerate() {
                *value = if i == j { trace } else { 0.0 } - m[i][j];
            }
        }
        out
    };
    let second = [[s[0], s[3], s[5]], [s[3], s[1], s[4]], [s[5], s[4], s[2]]];
    let c = centroid.to_array();
    let mut central = second;
    for (i, row) in central.iter_mut().enumerate() {
        for (j, value) in row.iter_mut().enumerate() {
            *value -= volume * c[i] * c[j];
        }
    }
    let about_centroid = about(central);
    let principal = kmodel::measure::principal_inertia(&about_centroid);
    BodyInertia {
        about_origin: about(second),
        about_centroid,
        principal_moments: principal.moments,
        principal_axes: principal.axes,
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

    /// Check a measured inertia against a local closed form: centroid
    /// `centroid` and central tensor `diag(central)` in `frame`'s axes.
    fn expect_inertia(
        what: &str,
        measure: &BodyMeasure,
        frame: &Frame,
        centroid: [f64; 3],
        central: [f64; 3],
    ) {
        let inertia = measure.inertia().expect("inertia");
        let axes = [frame.x(), frame.y(), frame.z()].map(|a| a.to_array());
        let c = frame
            .point_at(centroid[0], centroid[1], centroid[2])
            .to_array();
        let c2 = c[0] * c[0] + c[1] * c[1] + c[2] * c[2];
        let scale = central.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        let (about_c, about_o) = (inertia.about_centroid(), inertia.about_origin());
        for i in 0..3 {
            for j in 0..3 {
                // R·diag·Rᵀ, then the parallel-axis shift.
                let rotated: f64 = (0..3).map(|k| axes[k][i] * central[k] * axes[k][j]).sum();
                let shift = measure.volume() * (if i == j { c2 } else { 0.0 } - c[i] * c[j]);
                assert!(
                    (about_c[i][j] - rotated).abs() <= 1e-11 * scale,
                    "{what}: central {i}{j}: {} vs {rotated}",
                    about_c[i][j]
                );
                assert!(
                    (about_o[i][j] - rotated - shift).abs() <= 1e-11 * (scale + shift.abs()),
                    "{what}: origin {i}{j}"
                );
            }
        }
        let mut sorted = central;
        sorted.sort_by(f64::total_cmp);
        for (found, expected) in inertia.principal_moments().iter().zip(sorted) {
            assert!(
                (found - expected).abs() <= 1e-11 * scale,
                "{what}: principal"
            );
        }
    }

    #[test]
    fn created_and_combined_bodies_report_closed_form_inertia() {
        use crate::{
            ConeRequest, PlanarRegion, Point2, RevolveExtent, RevolveRegionRequest, SphereRequest,
            TorusRequest,
        };
        let frame = Frame::new(
            Point3::new(3.0, -1.2, 2.5),
            Vec3::new(0.36, 0.48, 0.8),
            Vec3::new(0.8, -0.6, 0.0),
        )
        .unwrap();
        let mut session = Kernel::new().create_session();
        let part_id = session.create_part();
        let mut edit = session.edit_part(part_id.clone()).unwrap();
        let block = edit
            .create_block(BlockRequest::new(frame, [2.0, 3.0, 5.0]))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let cylinder = edit
            .create_cylinder(CylinderRequest::new(frame, 1.5, 4.0))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let sphere = edit
            .create_sphere(SphereRequest::new(frame, 1.3))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let torus = edit
            .create_torus(TorusRequest::new(frame, 3.0, 0.75))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let cone = edit
            .create_cone(ConeRequest::new(frame, 2.0, 0.5, 3.0))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        // A rectangle `x ∈ [0.6, 1.4]`, `y ∈ [-0.3, 0.8]` turned about the
        // frame's `y` axis: a tube along `y`.
        let ring = PlanarRegion::polygon(&[
            Point2::new(0.6, -0.3),
            Point2::new(1.4, -0.3),
            Point2::new(1.4, 0.8),
            Point2::new(0.6, 0.8),
        ]);
        let revolved = edit
            .revolve_region(RevolveRegionRequest::new(
                frame,
                ring,
                [Point2::new(0.0, 0.0), Point2::new(0.0, 1.0)],
                RevolveExtent::Full,
            ))
            .unwrap()
            .into_result()
            .unwrap()
            .body()
            .expect("revolved");
        let bore = edit
            .create_cylinder(CylinderRequest::new(
                frame.with_origin(frame.point_at(0.0, 0.0, -1.0)),
                0.7,
                6.0,
            ))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let outcome = edit
            .boolean_bodies(
                BooleanBodiesRequest::new(BooleanOperation::Subtract, cylinder.clone(), bore)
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
        let measure = |body: BodyId| {
            part.measure_body(MeasureBodyRequest::new(body))
                .unwrap()
                .into_result()
                .unwrap()
                .measure()
                .expect("measured")
                .clone()
        };

        let v = 30.0;
        let blk = [9.0 + 25.0, 4.0 + 25.0, 4.0 + 9.0].map(|q| v * q / 12.0);
        expect_inertia("block", &measure(block), &frame, [0.0; 3], blk);
        let cyl = |r1: f64, r2: f64, h: f64| {
            let v = PI * (r2 * r2 - r1 * r1) * h;
            let q = r1 * r1 + r2 * r2;
            [
                v * (3.0 * q + h * h) / 12.0,
                v * (3.0 * q + h * h) / 12.0,
                v * q / 2.0,
            ]
        };
        expect_inertia(
            "cylinder",
            &measure(cylinder),
            &frame,
            [0.0, 0.0, 2.0],
            cyl(0.0, 1.5, 4.0),
        );
        expect_inertia(
            "tube",
            &measure(tube),
            &frame,
            [0.0, 0.0, 2.0],
            cyl(0.7, 1.5, 4.0),
        );
        let r: f64 = 1.3;
        let ball = 0.4 * (4.0 / 3.0 * PI * r.powi(3)) * r * r;
        expect_inertia("sphere", &measure(sphere), &frame, [0.0; 3], [ball; 3]);
        let (big, small) = (3.0_f64, 0.75_f64);
        let vt = 2.0 * PI * PI * big * small * small;
        let side = vt * (0.5 * big * big + 0.625 * small * small);
        let axial = vt * (big * big + 0.75 * small * small);
        expect_inertia(
            "torus",
            &measure(torus),
            &frame,
            [0.0; 3],
            [side, side, axial],
        );
        let [tx, ty, tz] = cyl(0.6, 1.4, 1.1);
        expect_inertia(
            "revolved tube",
            &measure(revolved),
            &frame,
            [0.0, 0.25, 0.0],
            [tx, tz, ty],
        );
        // Frustum `ρ = 2 − z/2` on `z ∈ [0, 3]`, by slabs: polynomial
        // moments of `ρ²` and `ρ⁴`, integrated term by term.
        let integral = |p: &[f64]| -> f64 {
            p.iter()
                .enumerate()
                .map(|(k, c)| c * 3.0_f64.powi(k as i32 + 1) / (k as f64 + 1.0))
                .sum()
        };
        let rho2 = [4.0, -2.0, 0.25];
        let rho4 = [16.0, -16.0, 6.0, -1.0, 0.0625];
        let vc = PI * integral(&rho2);
        let zc = PI * integral(&[0.0, 4.0, -2.0, 0.25]) / vc;
        let szz = PI * integral(&[0.0, 0.0, 4.0, -2.0, 0.25]);
        let sxx = PI / 4.0 * integral(&rho4);
        let central_zz = szz - vc * zc * zc;
        expect_inertia(
            "frustum",
            &measure(cone),
            &frame,
            [0.0, 0.0, zc],
            [sxx + central_zz, sxx + central_zz, 2.0 * sxx],
        );
    }
}
