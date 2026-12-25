//! Checked analytic primitive construction at the supported facade boundary.
//!
//! Curved primitives live here rather than enlarging the already broad
//! operation adapter. Each constructor owns one operation scope, delegates
//! failure-atomic topology creation to `ktopo`, and returns only opaque facade
//! identity plus the committed journal.

use kcore::operation::OperationScope;

use crate::operation::{BodyCreated, ChangeJournal, OperationOutcome, OperationSettings};
use crate::{BodyId, Frame, PartEdit, Result};

/// Typed request to construct one checked finite solid cylinder.
#[derive(Debug, Clone, PartialEq)]
pub struct CylinderRequest {
    frame: Frame,
    radius: f64,
    height: f64,
    settings: OperationSettings,
}

impl CylinderRequest {
    /// Construct a cylinder request using default operation settings.
    ///
    /// The base disc lies in `frame`'s XY plane and the cylinder extends by
    /// `height` along `frame.z()`.
    pub fn new(frame: Frame, radius: f64, height: f64) -> Self {
        Self {
            frame,
            radius,
            height,
            settings: OperationSettings::default(),
        }
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Requested placement frame.
    pub const fn frame(&self) -> Frame {
        self.frame
    }

    /// Requested cylinder radius.
    pub const fn radius(&self) -> f64 {
        self.radius
    }

    /// Requested cylinder height along the frame axis.
    pub const fn height(&self) -> f64 {
        self.height
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

impl PartEdit<'_> {
    /// Construct and checked-commit one finite solid cylinder through a
    /// single facade-owned operation context and scope.
    ///
    /// The lower constructor validates finite positive dimensions, creates
    /// exact circle/cylinder/plane geometry with independent pcurves, checks
    /// the completed body, and rolls back all allocation on failure.
    pub fn create_cylinder(
        &mut self,
        request: CylinderRequest,
    ) -> Result<OperationOutcome<BodyCreated>> {
        let CylinderRequest {
            frame,
            radius,
            height,
            settings,
        } = request;
        let context = settings.context(self.policy)?;
        let scope = OperationScope::new(&context);
        let part = self.id.clone();
        let result =
            ktopo::make::cylinder_with_journal(&mut self.state.store, &frame, radius, height)
                .map(|creation| {
                    let (raw_body, raw_journal) = creation.into_parts();
                    BodyCreated::new(
                        BodyId::new(part.clone(), raw_body),
                        ChangeJournal::from_raw(part, raw_journal),
                    )
                })
                .map_err(crate::Error::from);
        Ok(scope.finish_typed(result))
    }
}

/// Typed request to construct one checked solid sphere.
#[derive(Debug, Clone, PartialEq)]
pub struct SphereRequest {
    frame: Frame,
    radius: f64,
    settings: OperationSettings,
}

impl SphereRequest {
    /// Construct a sphere request using default operation settings.
    ///
    /// The sphere is centered at `frame`'s origin; its poles lie on
    /// `frame.z()`.
    pub fn new(frame: Frame, radius: f64) -> Self {
        Self {
            frame,
            radius,
            settings: OperationSettings::default(),
        }
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Requested placement frame.
    pub const fn frame(&self) -> Frame {
        self.frame
    }

    /// Requested radius.
    pub const fn radius(&self) -> f64 {
        self.radius
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// Typed request to construct one checked solid ring torus.
#[derive(Debug, Clone, PartialEq)]
pub struct TorusRequest {
    frame: Frame,
    major_radius: f64,
    minor_radius: f64,
    settings: OperationSettings,
}

impl TorusRequest {
    /// Construct a torus request using default operation settings.
    ///
    /// The spine circle of `major_radius` lies in `frame`'s XY plane about
    /// `frame.z()`; the tube has `minor_radius`, smaller than the major
    /// radius.
    pub fn new(frame: Frame, major_radius: f64, minor_radius: f64) -> Self {
        Self {
            frame,
            major_radius,
            minor_radius,
            settings: OperationSettings::default(),
        }
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Requested placement frame.
    pub const fn frame(&self) -> Frame {
        self.frame
    }

    /// Requested spine radius.
    pub const fn major_radius(&self) -> f64 {
        self.major_radius
    }

    /// Requested tube radius.
    pub const fn minor_radius(&self) -> f64 {
        self.minor_radius
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// Typed request to construct one checked solid cone frustum.
#[derive(Debug, Clone, PartialEq)]
pub struct ConeRequest {
    frame: Frame,
    base_radius: f64,
    top_radius: f64,
    height: f64,
    settings: OperationSettings,
}

impl ConeRequest {
    /// Construct a frustum request using default operation settings.
    ///
    /// The base disc of `base_radius` lies in `frame`'s XY plane and the top
    /// disc of `top_radius` at `height` along `frame.z()`. Both radii are
    /// positive and differ; a cone ending at its apex is not supported.
    pub fn new(frame: Frame, base_radius: f64, top_radius: f64, height: f64) -> Self {
        Self {
            frame,
            base_radius,
            top_radius,
            height,
            settings: OperationSettings::default(),
        }
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Requested placement frame.
    pub const fn frame(&self) -> Frame {
        self.frame
    }

    /// Requested base radius.
    pub const fn base_radius(&self) -> f64 {
        self.base_radius
    }

    /// Requested top radius.
    pub const fn top_radius(&self) -> f64 {
        self.top_radius
    }

    /// Requested height along the frame axis.
    pub const fn height(&self) -> f64 {
        self.height
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

impl PartEdit<'_> {
    fn create_revolved(
        &mut self,
        settings: OperationSettings,
        make: impl FnOnce(&mut ktopo::store::Store) -> kcore::error::Result<ktopo::make::BodyCreation>,
    ) -> Result<OperationOutcome<BodyCreated>> {
        let context = settings.context(self.policy)?;
        let scope = OperationScope::new(&context);
        let part = self.id.clone();
        let result = make(&mut self.state.store)
            .map(|creation| {
                let (raw_body, raw_journal) = creation.into_parts();
                BodyCreated::new(
                    BodyId::new(part.clone(), raw_body),
                    ChangeJournal::from_raw(part, raw_journal),
                )
            })
            .map_err(crate::Error::from);
        Ok(scope.finish_typed(result))
    }

    /// Construct and checked-commit one solid sphere: a single face covering
    /// the whole surface, with no edge.
    pub fn create_sphere(
        &mut self,
        request: SphereRequest,
    ) -> Result<OperationOutcome<BodyCreated>> {
        let SphereRequest {
            frame,
            radius,
            settings,
        } = request;
        self.create_revolved(settings, |store| {
            ktopo::make::sphere_with_journal(store, &frame, radius)
        })
    }

    /// Construct and checked-commit one solid ring torus: a single face
    /// covering the whole surface, with no edge.
    pub fn create_torus(&mut self, request: TorusRequest) -> Result<OperationOutcome<BodyCreated>> {
        let TorusRequest {
            frame,
            major_radius,
            minor_radius,
            settings,
        } = request;
        self.create_revolved(settings, |store| {
            ktopo::make::torus_with_journal(store, &frame, major_radius, minor_radius)
        })
    }

    /// Construct and checked-commit one solid cone frustum.
    pub fn create_cone(&mut self, request: ConeRequest) -> Result<OperationOutcome<BodyCreated>> {
        let ConeRequest {
            frame,
            base_radius,
            top_radius,
            height,
            settings,
        } = request;
        self.create_revolved(settings, |store| {
            ktopo::make::cone_with_journal(store, &frame, base_radius, top_radius, height)
        })
    }
}

#[cfg(test)]
mod revolved_tests {
    use super::*;
    use crate::{
        BodyPropertiesRequest, CheckBodyRequest, CheckLevel, CheckOutcome, Kernel, Point3,
        TessOptions, TessellateBodyRequest, Vec3,
    };

    const PI: f64 = core::f64::consts::PI;

    #[test]
    fn revolved_primitives_are_fast_valid_with_closed_form_volume() {
        let frame = Frame::new(
            Point3::new(0.3, -1.2, 2.5),
            Vec3::new(0.36, 0.48, 0.8),
            Vec3::new(0.8, -0.6, 0.0),
        )
        .unwrap();
        let mut session = Kernel::new().create_session();
        let part_id = session.create_part();
        let mut edit = session.edit_part(part_id.clone()).unwrap();
        let ball = edit
            .create_sphere(SphereRequest::new(frame, 1.5))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let ring = edit
            .create_torus(TorusRequest::new(frame, 3.0, 0.75))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let frustum = edit
            .create_cone(ConeRequest::new(frame, 2.0, 0.5, 3.0))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let part = session.part(part_id).unwrap();
        let slant = (3.0_f64 * 3.0 + 1.5 * 1.5).sqrt();
        // Volume, area, height of the centroid above the frame origin, faces.
        let cases = [
            (
                ball,
                4.0 / 3.0 * PI * 1.5_f64.powi(3),
                4.0 * PI * 2.25,
                0.0,
                1,
            ),
            (
                ring,
                2.0 * PI * PI * 3.0 * 0.75 * 0.75,
                4.0 * PI * PI * 3.0 * 0.75,
                0.0,
                1,
            ),
            (
                frustum,
                PI * 3.0 / 3.0 * (4.0 + 1.0 + 0.25),
                PI * (4.0 + 0.25) + PI * 2.5 * slant,
                3.0 / 4.0 * (4.0 + 2.0 + 0.75) / (4.0 + 1.0 + 0.25),
                3,
            ),
        ];
        for (body, volume, area, height, faces) in cases {
            // Exact boundary integrals through extraction.
            let outcome = part
                .measure_body(crate::MeasureBodyRequest::new(body.clone()))
                .unwrap()
                .into_result()
                .unwrap();
            let measure = outcome
                .measure()
                .unwrap_or_else(|| panic!("{:?}", outcome.refusal()));
            assert!((measure.volume() - volume).abs() <= 1e-11 * volume);
            assert!((measure.surface_area() - area).abs() <= 1e-11 * area);
            let centroid = frame.point_at(0.0, 0.0, height);
            assert!((measure.centroid().unwrap() - centroid).norm() <= 1e-11);
            assert_eq!(
                part.body(body.clone()).unwrap().faces().unwrap().count(),
                faces
            );
            let fast = part
                .check_body(CheckBodyRequest::new(body.clone(), CheckLevel::Fast))
                .unwrap()
                .into_result()
                .unwrap();
            assert_eq!(fast.outcome(), CheckOutcome::Valid);
            // The faceted volume converges on the closed form from below.
            let mesh = part
                .tessellate_body(TessellateBodyRequest::new(
                    body.clone(),
                    TessOptions {
                        chord_tol: 2e-3,
                        max_edge_len: None,
                    },
                ))
                .unwrap()
                .into_result()
                .unwrap();
            let faceted = mesh.enclosed_volume();
            assert!(
                faceted < volume && (volume - faceted) < 5e-3 * volume,
                "faceted {faceted} vs closed form {volume}"
            );
            // Certified properties, where the proof exists, contain it.
            let certified = part
                .body_properties(BodyPropertiesRequest::new(body))
                .unwrap()
                .into_result()
                .unwrap();
            if let Some(properties) = certified.properties() {
                assert!(
                    (properties.volume().value() - volume).abs()
                        <= properties.volume().error_bound() + 1e-12
                );
            }
        }
    }

    #[test]
    fn invalid_revolved_dimensions_fail_without_creating_a_body() {
        let mut session = Kernel::new().create_session();
        let part_id = session.create_part();
        let world = Frame::world();
        let mut edit = session.edit_part(part_id.clone()).unwrap();
        assert!(
            edit.create_sphere(SphereRequest::new(world, 0.0))
                .unwrap()
                .into_result()
                .is_err()
        );
        assert!(
            edit.create_torus(TorusRequest::new(world, 1.0, 1.0))
                .unwrap()
                .into_result()
                .is_err()
        );
        assert!(
            edit.create_cone(ConeRequest::new(world, 1.0, 1.0, 2.0))
                .unwrap()
                .into_result()
                .is_err()
        );
        assert_eq!(session.part(part_id).unwrap().bodies().count(), 0);
    }
}
