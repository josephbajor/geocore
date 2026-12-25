//! Body transforms: mirror, uniform scale, general similarities, and linear
//! and circular patterns.
//!
//! Mirror, scale and general similarity transforms read the source body
//! into the neutral boundary form, map it with [`kmodel::transform`],
//! lower the image into topology and commit it when Full checking finds no
//! fault, like the general Boolean strategy. The Full report of the new
//! body is returned and may be indeterminate; when a Full proof exhausts
//! the operation's work budget the image is committed on its Fast check and
//! no report is returned.
//!
//! Patterns are rigid, so they go through the certified rigid copy (see
//! [`PartEdit::copy_body_rigid`]): every instance is copied with exact
//! `DerivedFrom` lineage in one transaction and committed on its Fast check.
//!
//! Every operation creates new bodies; the source stays live.

use kcore::operation::OperationScope;
use kgraph::{EvalBudgetProfile, EvalLimits};
pub use kmodel::transform::{Transform, TransformError};

use crate::error::Result;
use crate::lower::Lowered;
use crate::operation::{
    BodyCheckReport, ChangeJournal, OperationOutcome, OperationSettings, adapt_transaction_check,
};
use crate::{BodyId, Error, Frame, PartEdit, Point3, Vec3};

/// Most bodies one pattern may create.
pub const MAX_PATTERN_INSTANCES: usize = 4096;

/// Typed request to mirror one body in a plane into a new body.
#[derive(Debug, Clone, PartialEq)]
pub struct MirrorBodyRequest {
    body: BodyId,
    plane_point: Point3,
    plane_normal: Vec3,
    settings: OperationSettings,
}

impl MirrorBodyRequest {
    /// Mirror `body` in the plane through `plane_point` with normal
    /// `plane_normal` (any non-zero length), using default settings.
    pub fn new(body: BodyId, plane_point: Point3, plane_normal: Vec3) -> Self {
        Self {
            body,
            plane_point,
            plane_normal,
            settings: OperationSettings::default(),
        }
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Source body identity.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }
}

/// Typed request to scale one body uniformly about a point into a new body.
#[derive(Debug, Clone, PartialEq)]
pub struct ScaleBodyRequest {
    body: BodyId,
    center: Point3,
    factor: f64,
    settings: OperationSettings,
}

impl ScaleBodyRequest {
    /// Scale `body` by `factor > 0` about `center`, using default settings.
    pub fn new(body: BodyId, center: Point3, factor: f64) -> Self {
        Self {
            body,
            center,
            factor,
            settings: OperationSettings::default(),
        }
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Source body identity.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }
}

/// Typed request to map one body through a general similarity transform
/// (rigid motion, reflection, uniform scale, or a composition) into a new
/// body.
#[derive(Debug, Clone, PartialEq)]
pub struct TransformBodyRequest {
    body: BodyId,
    transform: Transform,
    settings: OperationSettings,
}

impl TransformBodyRequest {
    /// Map `body` through `transform`, using default settings.
    pub fn new(body: BodyId, transform: Transform) -> Self {
        Self {
            body,
            transform,
            settings: OperationSettings::default(),
        }
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Source body identity.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    /// The transform applied.
    pub const fn transform(&self) -> &Transform {
        &self.transform
    }
}

/// Typed request for a linear pattern of one body in one or two directions.
///
/// Instance `(i, j)` is the source translated by `i · spacing · d₁ +
/// j · second_spacing · d₂` with unit directions `d₁`, `d₂`; `(0, 0)` is the
/// source itself, so a `count × second_count` pattern creates one body less
/// than it has instances.
#[derive(Debug, Clone, PartialEq)]
pub struct LinearPatternRequest {
    body: BodyId,
    direction: Vec3,
    spacing: f64,
    count: usize,
    second: Option<(Vec3, f64, usize)>,
    settings: OperationSettings,
}

impl LinearPatternRequest {
    /// `count` instances (the source included) along `direction` (any
    /// non-zero length), `spacing` apart, using default settings.
    pub fn new(body: BodyId, direction: Vec3, spacing: f64, count: usize) -> Self {
        Self {
            body,
            direction,
            spacing,
            count,
            second: None,
            settings: OperationSettings::default(),
        }
    }

    /// Repeat the row `count` times along a second direction.
    pub fn with_second_direction(mut self, direction: Vec3, spacing: f64, count: usize) -> Self {
        self.second = Some((direction, spacing, count));
        self
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Source body identity.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }
}

/// Typed request for a circular pattern of one body about an axis.
///
/// Instance `k` is the source turned by `k · angle_step` radians,
/// right-handed about the axis direction, for `k` in `0..count`; instance
/// `0` is the source itself.
#[derive(Debug, Clone, PartialEq)]
pub struct CircularPatternRequest {
    body: BodyId,
    axis_point: Point3,
    axis_direction: Vec3,
    angle_step: f64,
    count: usize,
    settings: OperationSettings,
}

impl CircularPatternRequest {
    /// `count` instances (the source included) about the axis through
    /// `axis_point` along `axis_direction`, `angle_step` radians apart,
    /// using default settings.
    pub fn new(
        body: BodyId,
        axis_point: Point3,
        axis_direction: Vec3,
        angle_step: f64,
        count: usize,
    ) -> Self {
        Self {
            body,
            axis_point,
            axis_direction,
            angle_step,
            count,
            settings: OperationSettings::default(),
        }
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Source body identity.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }
}

/// Why a pattern request describes no pattern.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum PatternFault {
    /// A direction, axis, spacing or angle is not finite.
    NonFinite,
    /// A direction or axis has zero length.
    ZeroDirection,
    /// A spacing or angle step is zero, so instances would coincide.
    ZeroStep,
    /// The pattern has fewer than two or more than
    /// [`MAX_PATTERN_INSTANCES`] instances.
    CountOutOfRange,
}

/// Why a transform or pattern built nothing.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum TransformRefusal {
    /// The mirror plane, scale factor or transform is invalid.
    InvalidTransform(TransformError),
    /// The pattern parameters are invalid.
    InvalidPattern(PatternFault),
    /// The body has a carrier or boundary form the neutral form does not
    /// hold, so it cannot be read for a mirror or scale.
    OutsideDomain,
    /// The image overflows or underflows the representable range.
    ImageNotRepresentable,
    /// The image could not be lowered into checked topology.
    LoweringRejected,
    /// The image failed Fast validation and was rolled back.
    CandidateTopologyInvalid {
        /// Proven topology fault count.
        fault_count: usize,
    },
    /// Full checking proved a fault in the image; nothing was committed.
    FullValidationRejected {
        /// Full report of every rolled-back body.
        reports: Vec<BodyCheckReport>,
    },
}

/// Bodies created by a transform or pattern, in instance order.
#[derive(Debug)]
pub struct TransformCreated {
    bodies: Vec<BodyId>,
    journal: ChangeJournal,
    reports: Vec<BodyCheckReport>,
}

impl TransformCreated {
    /// Created bodies, in instance order (pattern instance `(0, 0)` and
    /// `0`, the source, excluded).
    pub fn bodies(&self) -> &[BodyId] {
        &self.bodies
    }

    /// Deterministic committed mutation and lineage evidence.
    pub const fn journal(&self) -> &ChangeJournal {
        &self.journal
    }

    /// Full report of every created body; empty for patterns (Fast-checked
    /// rigid copies) and when a Full proof exhausted its work budget.
    pub fn reports(&self) -> &[BodyCheckReport] {
        &self.reports
    }
}

/// Complete value outcome of a transform or pattern.
#[derive(Debug)]
#[non_exhaustive]
pub enum TransformOutcome {
    /// New bodies were committed.
    Created(TransformCreated),
    /// Nothing was committed; the reason is explicit.
    Refused(TransformRefusal),
}

impl TransformOutcome {
    /// Created bodies, empty after a refusal.
    pub fn bodies(&self) -> &[BodyId] {
        match self {
            Self::Created(created) => created.bodies(),
            Self::Refused(_) => &[],
        }
    }

    /// The single created body of a mirror, scale or transform.
    pub fn body(&self) -> Option<BodyId> {
        match self.bodies() {
            [body] => Some(body.clone()),
            _ => None,
        }
    }

    /// Committed result, absent after a refusal.
    pub fn into_created(self) -> Option<TransformCreated> {
        match self {
            Self::Created(created) => Some(created),
            Self::Refused(_) => None,
        }
    }

    /// Refusal, absent after success.
    pub const fn refusal(&self) -> Option<&TransformRefusal> {
        match self {
            Self::Created(_) => None,
            Self::Refused(refusal) => Some(refusal),
        }
    }
}

fn refused(refusal: TransformRefusal) -> TransformOutcome {
    TransformOutcome::Refused(refusal)
}

fn finite(v: Vec3) -> bool {
    v.x.is_finite() && v.y.is_finite() && v.z.is_finite()
}

/// Unit direction of a pattern, or why there is none.
fn pattern_direction(direction: Vec3) -> core::result::Result<Vec3, PatternFault> {
    if !finite(direction) {
        return Err(PatternFault::NonFinite);
    }
    direction.normalized().ok_or(PatternFault::ZeroDirection)
}

fn pattern_step(step: f64) -> core::result::Result<f64, PatternFault> {
    if !step.is_finite() {
        Err(PatternFault::NonFinite)
    } else if step == 0.0 {
        Err(PatternFault::ZeroStep)
    } else {
        Ok(step)
    }
}

/// The placement frame of a rigid transform, as the rigid copy takes it.
fn placement(transform: &Transform) -> Option<Frame> {
    let origin = transform.offset();
    if !finite(origin) {
        return None;
    }
    let z = transform.direction(Vec3::new(0.0, 0.0, 1.0));
    let x = transform.direction(Vec3::new(1.0, 0.0, 0.0));
    Frame::new(origin, z, x).ok()
}

impl PartEdit<'_> {
    /// Mirror one body in a plane into a new, Full-checked body.
    ///
    /// Wrong-part and stale identities are rejected before any work. A zero
    /// or non-finite plane, a body outside the neutral form, a lowering
    /// rejection and a checker fault are refusal values that leave the part
    /// unchanged. The source body stays live.
    pub fn mirror_body(
        &mut self,
        request: MirrorBodyRequest,
    ) -> Result<OperationOutcome<TransformOutcome>> {
        let MirrorBodyRequest {
            body,
            plane_point,
            plane_normal,
            settings,
        } = request;
        let transform = Transform::reflection(plane_point, plane_normal);
        self.commit_image(body, transform, settings)
    }

    /// Scale one body uniformly about a point into a new, Full-checked body.
    ///
    /// Behaves as [`PartEdit::mirror_body`]; a factor that is not finite and
    /// positive is refused.
    pub fn scale_body(
        &mut self,
        request: ScaleBodyRequest,
    ) -> Result<OperationOutcome<TransformOutcome>> {
        let ScaleBodyRequest {
            body,
            center,
            factor,
            settings,
        } = request;
        let transform = Transform::scaling(center, factor);
        self.commit_image(body, transform, settings)
    }

    /// Map one body through a similarity transform into a new, Full-checked
    /// body through the neutral form.
    ///
    /// Behaves as [`PartEdit::mirror_body`]. For a pure rigid copy the
    /// certified [`PartEdit::copy_body_rigid`] also covers bodies outside
    /// the neutral form.
    pub fn transform_body(
        &mut self,
        request: TransformBodyRequest,
    ) -> Result<OperationOutcome<TransformOutcome>> {
        let TransformBodyRequest {
            body,
            transform,
            settings,
        } = request;
        self.commit_image(body, Ok(transform), settings)
    }

    /// Copy one body along one or two directions.
    ///
    /// The created bodies are returned in row-major instance order (first
    /// direction fastest), committed atomically through the certified
    /// rigid copy. Invalid parameters are refusal values.
    pub fn pattern_body_linear(
        &mut self,
        request: LinearPatternRequest,
    ) -> Result<OperationOutcome<TransformOutcome>> {
        let LinearPatternRequest {
            body,
            direction,
            spacing,
            count,
            second,
            settings,
        } = request;
        let instances = (|| {
            let first = pattern_direction(direction)? * pattern_step(spacing)?;
            let (second, rows) = match second {
                Some((direction, spacing, rows)) => {
                    (pattern_direction(direction)? * pattern_step(spacing)?, rows)
                }
                None => (Vec3::new(0.0, 0.0, 0.0), 1),
            };
            let total = count.saturating_mul(rows);
            if count == 0 || rows == 0 || !(2..=MAX_PATTERN_INSTANCES).contains(&total) {
                return Err(PatternFault::CountOutOfRange);
            }
            let mut placements = Vec::with_capacity(total - 1);
            for j in 0..rows {
                for i in 0..count {
                    if (i, j) == (0, 0) {
                        continue;
                    }
                    let offset = first * i as f64 + second * j as f64;
                    if !finite(offset) {
                        return Err(PatternFault::NonFinite);
                    }
                    // World axes at the offset: an exact translation.
                    placements.push(Frame::world().with_origin(offset));
                }
            }
            Ok(placements)
        })();
        self.commit_rigid_copies(body, instances, settings)
    }

    /// Copy one body about an axis.
    ///
    /// Instance `k` turns by `k · angle_step`, computed directly rather
    /// than accumulated. The created bodies are returned in instance order,
    /// committed atomically through the certified rigid copy. Invalid
    /// parameters are refusal values.
    pub fn pattern_body_circular(
        &mut self,
        request: CircularPatternRequest,
    ) -> Result<OperationOutcome<TransformOutcome>> {
        let CircularPatternRequest {
            body,
            axis_point,
            axis_direction,
            angle_step,
            count,
            settings,
        } = request;
        let instances = (|| {
            let axis = pattern_direction(axis_direction)?;
            let step = pattern_step(angle_step)?;
            if !finite(axis_point) {
                return Err(PatternFault::NonFinite);
            }
            if !(2..=MAX_PATTERN_INSTANCES).contains(&count) {
                return Err(PatternFault::CountOutOfRange);
            }
            (1..count)
                .map(|k| {
                    Transform::rotation(axis_point, axis, step * k as f64)
                        .ok()
                        .as_ref()
                        .and_then(placement)
                        .ok_or(PatternFault::NonFinite)
                })
                .collect()
        })();
        self.commit_rigid_copies(body, instances, settings)
    }

    /// Read `body`, map it, lower the image and commit it Full-checked.
    fn commit_image(
        &mut self,
        body: BodyId,
        transform: core::result::Result<Transform, TransformError>,
        settings: OperationSettings,
    ) -> Result<OperationOutcome<TransformOutcome>> {
        self.as_part().body(body.clone())?;
        let tolerances = settings.tolerances();
        let defaults = crate::lower::general_budget_defaults(
            &ktopo::check::CheckBudgetProfile::v1_defaults(ktopo::check::CheckLevel::Full),
        );
        let context = settings
            .context(self.policy)?
            .with_family_budget_defaults(defaults);
        EvalLimits::from_budget_plan(&context.effective_budget())?;
        let mut scope = OperationScope::new(&context);
        let part = self.id.clone();
        let result = (|| -> Result<TransformOutcome> {
            let transform = match transform {
                Ok(transform) => transform,
                Err(error) => return Ok(refused(TransformRefusal::InvalidTransform(error))),
            };
            let Ok(source) = kmodel::extract::extract_solid(&self.state.store, body.raw()) else {
                return Ok(refused(TransformRefusal::OutsideDomain));
            };
            let image = match kmodel::transform::transform(&source, &transform) {
                Ok(image) => image,
                Err(_) => return Ok(refused(TransformRefusal::ImageNotRepresentable)),
            };
            let lowered = crate::lower::commit_lowered(self, &[&image], tolerances, &mut scope)?;
            let adapt = |checks: &[ktopo::transaction::FullBodyCheck]| {
                checks
                    .iter()
                    .map(|check| adapt_transaction_check(&part, check))
                    .collect::<Vec<_>>()
            };
            Ok(match lowered {
                Lowered::Committed {
                    bodies,
                    journal,
                    checks,
                } => TransformOutcome::Created(TransformCreated {
                    bodies: bodies
                        .into_iter()
                        .map(|raw| BodyId::new(part.clone(), raw))
                        .collect(),
                    journal: ChangeJournal::from_raw(part.clone(), journal),
                    reports: adapt(&checks),
                }),
                Lowered::LoweringRejected(_) => refused(TransformRefusal::LoweringRejected),
                Lowered::FastFaults(fault_count) => {
                    refused(TransformRefusal::CandidateTopologyInvalid { fault_count })
                }
                Lowered::FullFaults(checks) => refused(TransformRefusal::FullValidationRejected {
                    reports: adapt(&checks),
                }),
            })
        })();
        Ok(scope.finish_typed(result))
    }

    /// Rigid-copy `body` to every placement in one checked transaction.
    fn commit_rigid_copies(
        &mut self,
        body: BodyId,
        placements: core::result::Result<Vec<Frame>, PatternFault>,
        settings: OperationSettings,
    ) -> Result<OperationOutcome<TransformOutcome>> {
        self.as_part().body(body.clone())?;
        let context = settings.context(self.policy)?.with_family_budget_defaults(
            crate::lower::general_budget_defaults(&EvalBudgetProfile::v1_defaults()),
        );
        EvalLimits::from_budget_plan(&context.effective_budget())?;
        let mut scope = OperationScope::new(&context);
        let part = self.id.clone();
        let placements = match placements {
            Ok(placements) => placements,
            Err(fault) => {
                let result = Ok(refused(TransformRefusal::InvalidPattern(fault)));
                return Ok(scope.finish_typed(result));
            }
        };
        let result = (|| -> ktopo::BodyCopyResult<TransformOutcome> {
            let mut transaction = self.state.store.transaction()?;
            let mut copies = Vec::with_capacity(placements.len());
            for placement in placements {
                copies.push(transaction.copy_body_rigid_with_source(body.raw(), placement)?);
            }
            let journal = transaction.commit_checked_in_scope(&copies, &mut scope, 0)?;
            Ok(TransformOutcome::Created(TransformCreated {
                bodies: copies
                    .into_iter()
                    .map(|raw| BodyId::new(part.clone(), raw))
                    .collect(),
                journal: ChangeJournal::from_raw(part.clone(), journal),
                reports: Vec::new(),
            }))
        })()
        .map_err(Error::from_body_copy);
        Ok(scope.finish_typed(result))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        BooleanBodiesRequest, BooleanOperation, BooleanOutcome, BooleanResult, BooleanStrategy,
        CheckBodyRequest, CheckLevel, CheckOutcome, ConeRequest, CopyBodyRequest,
        DeleteBodyRequest, ExportStepRequest, ExtrudeRegionRequest, ImportStepRequest, Kernel,
        MeasureBodyRequest, PartId, PlanarRegion, Point2, RegionSegment, RevolveExtent,
        RevolveRegionRequest, Session, SphereRequest, TorusRequest,
    };

    const PI: f64 = core::f64::consts::PI;

    fn v3(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z)
    }

    fn frames() -> [(&'static str, Frame); 2] {
        [
            ("world", Frame::world()),
            (
                "tilted",
                Frame::new(v3(0.3, -0.2, 0.1), v3(0.36, 0.48, 0.8), v3(0.8, -0.6, 0.0)).unwrap(),
            ),
        ]
    }

    fn point(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    /// Independent reflection in the plane through `q` with unit normal `n`.
    fn reflect(p: Vec3, q: Vec3, n: Vec3) -> Vec3 {
        p - n * (2.0 * (p - q).dot(n))
    }

    /// Independent right-handed rotation about a unit axis through `c`.
    fn rotate(p: Vec3, c: Vec3, k: Vec3, angle: f64) -> Vec3 {
        let (s, co) = kcore::math::sincos(angle);
        let r = p - c;
        c + r * co + k.cross(r) * s + k * (k.dot(r) * (1.0 - co))
    }

    fn close(actual: f64, expected: f64, rel: f64) -> bool {
        (actual - expected).abs() <= rel * expected.abs().max(1.0)
    }

    type Builder = fn(&mut PartEdit<'_>, Frame) -> BodyId;

    fn solid(outcome: crate::SolidOutcome) -> BodyId {
        outcome
            .body()
            .unwrap_or_else(|| panic!("refused: {:?}", outcome.refusal()))
    }

    fn l_plate(edit: &mut PartEdit<'_>, frame: Frame) -> BodyId {
        let region = PlanarRegion::polygon(&[
            point(0.0, 0.0),
            point(4.0, 0.0),
            point(4.0, 1.5),
            point(1.5, 1.5),
            point(1.5, 3.0),
            point(0.0, 3.0),
        ])
        .with_circle_hole(point(2.8, 0.7), 0.4);
        let request = ExtrudeRegionRequest::new(frame, region, 2.0);
        solid(edit.extrude_region(request).unwrap().into_result().unwrap())
    }

    fn arc_revolve(edit: &mut PartEdit<'_>, frame: Frame) -> BodyId {
        let region = PlanarRegion::new(vec![
            RegionSegment::Line {
                to: point(3.0, 0.0),
            },
            RegionSegment::Arc {
                to: point(3.0, 1.2),
                center: point(3.0, 0.6),
                ccw: true,
            },
            RegionSegment::Line {
                to: point(1.5, 1.2),
            },
            RegionSegment::Line {
                to: point(1.5, 2.0),
            },
            RegionSegment::Line {
                to: point(1.0, 2.0),
            },
            RegionSegment::Line {
                to: point(1.0, 0.0),
            },
        ]);
        let axis = [point(0.0, 0.0), point(0.0, 1.0)];
        let request = RevolveRegionRequest::new(frame, region, axis, RevolveExtent::Angle(2.2));
        solid(edit.revolve_region(request).unwrap().into_result().unwrap())
    }

    fn frustum(edit: &mut PartEdit<'_>, frame: Frame) -> BodyId {
        let request = ConeRequest::new(
            frame.with_origin(frame.point_at(1.0, 0.5, 0.0)),
            1.5,
            0.7,
            2.0,
        );
        edit.create_cone(request)
            .unwrap()
            .into_result()
            .unwrap()
            .body()
    }

    fn ring(edit: &mut PartEdit<'_>, frame: Frame) -> BodyId {
        let request = TorusRequest::new(frame, 3.0, 0.8);
        edit.create_torus(request)
            .unwrap()
            .into_result()
            .unwrap()
            .body()
    }

    fn bored_ball(edit: &mut PartEdit<'_>, frame: Frame) -> BodyId {
        let ball = edit
            .create_sphere(SphereRequest::new(frame, 1.3))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let axis = frame.x() * 0.3 + frame.y() * 0.2 + frame.z();
        let base = frame.origin() - axis * 3.0;
        let drill = edit
            .create_cylinder(crate::CylinderRequest::new(
                Frame::new(base, axis, frame.x()).unwrap(),
                0.45,
                6.0 * axis.norm(),
            ))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let outcome = edit
            .boolean_bodies(
                BooleanBodiesRequest::new(BooleanOperation::Subtract, ball, drill)
                    .with_strategy(BooleanStrategy::General),
            )
            .unwrap()
            .into_result()
            .unwrap();
        let BooleanOutcome::Success(BooleanResult::Created(created)) = outcome else {
            panic!("bored ball: {outcome:?}");
        };
        created.bodies()[0].clone()
    }

    fn oblique_cut(edit: &mut PartEdit<'_>, frame: Frame) -> BodyId {
        let shaft = edit
            .create_cylinder(crate::CylinderRequest::new(frame, 1.1, 4.0))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let slab = Frame::new(
            frame.point_at(0.0, 0.0, 2.0),
            frame.x() * 0.4 + frame.y() * 0.25 + frame.z(),
            frame.x() - frame.z() * 0.4,
        )
        .unwrap();
        let slab = edit
            .create_block(crate::BlockRequest::new(slab, [12.0, 12.0, 1.2]))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let outcome = edit
            .boolean_bodies(
                BooleanBodiesRequest::new(BooleanOperation::Intersect, shaft, slab)
                    .with_strategy(BooleanStrategy::General),
            )
            .unwrap()
            .into_result()
            .unwrap();
        let BooleanOutcome::Success(BooleanResult::Created(created)) = outcome else {
            panic!("oblique cut: {outcome:?}");
        };
        created.bodies()[0].clone()
    }

    fn bodies() -> [(&'static str, Builder); 6] {
        [
            ("oblique-cut cylinder", oblique_cut),
            ("L plate with a hole", l_plate),
            ("partial revolve with an arc", arc_revolve),
            ("frustum", frustum),
            ("torus", ring),
            ("bored ball", bored_ball),
        ]
    }

    /// Volume, area and centroid through the facade.
    fn measure(session: &Session, part: &PartId, body: &BodyId) -> (f64, f64, Vec3) {
        let outcome = session
            .part(part.clone())
            .unwrap()
            .measure_body(MeasureBodyRequest::new(body.clone()))
            .unwrap()
            .into_result()
            .unwrap();
        let measure = outcome
            .measure()
            .unwrap_or_else(|| panic!("{:?}", outcome.refusal()));
        (
            measure.volume(),
            measure.surface_area(),
            measure.centroid().unwrap(),
        )
    }

    fn fast_valid(session: &Session, part: &PartId, body: &BodyId) -> bool {
        session
            .part(part.clone())
            .unwrap()
            .check_body(CheckBodyRequest::new(body.clone(), CheckLevel::Fast))
            .unwrap()
            .into_result()
            .unwrap()
            .outcome()
            == CheckOutcome::Valid
    }

    fn created(outcome: TransformOutcome) -> TransformCreated {
        match outcome {
            TransformOutcome::Created(created) => created,
            TransformOutcome::Refused(refusal) => panic!("refused: {refusal:?}"),
        }
    }

    #[test]
    fn mirrored_and_scaled_bodies_measure_as_their_images_and_keep_the_source() {
        let (q, n) = (v3(0.7, -1.1, 0.4), v3(0.48, 0.6, 0.64));
        let (center, factor) = (v3(2.0, -1.0, 0.5), 1.5);
        for (frame_name, frame) in frames() {
            for (name, build) in bodies() {
                let what = format!("{frame_name} {name}");
                let mut session = Kernel::new().create_session();
                let part = session.create_part();
                let source = build(&mut session.edit_part(part.clone()).unwrap(), frame);
                let (volume, area, centroid) = measure(&session, &part, &source);
                let before = session.part(part.clone()).unwrap().bodies().count();

                let mut edit = session.edit_part(part.clone()).unwrap();
                let mirrored = created(
                    edit.mirror_body(MirrorBodyRequest::new(source.clone(), q, n * 3.0))
                        .unwrap()
                        .into_result()
                        .unwrap(),
                );
                let scaled = created(
                    edit.scale_body(ScaleBodyRequest::new(source.clone(), center, factor))
                        .unwrap()
                        .into_result()
                        .unwrap(),
                );
                for result in [&mirrored, &scaled] {
                    let [body] = result.bodies() else {
                        panic!("{what}: one body expected");
                    };
                    assert!(fast_valid(&session, &part, body), "{what}");
                    // A Full report is returned and never faulted.
                    assert_eq!(result.reports().len(), 1, "{what}");
                    assert_ne!(
                        result.reports()[0].report().outcome(),
                        CheckOutcome::Invalid
                    );
                    assert!(result.journal().mutations().len() > 0, "{what}");
                }
                let (v, a, c) = measure(&session, &part, &mirrored.bodies()[0]);
                assert!(close(v, volume, 1e-10), "{what}: {v} vs {volume}");
                assert!(close(a, area, 1e-10), "{what}: {a} vs {area}");
                assert!((c - reflect(centroid, q, n)).norm() <= 1e-9, "{what}");
                let (v, a, c) = measure(&session, &part, &scaled.bodies()[0]);
                let cube = factor * factor * factor;
                assert!(close(v, volume * cube, 1e-10), "{what}: {v}");
                assert!(close(a, area * factor * factor, 1e-10), "{what}: {a}");
                assert!(
                    (c - (center + (centroid - center) * factor)).norm() <= 1e-9,
                    "{what}"
                );
                // The source stays live and unchanged.
                let view = session.part(part.clone()).unwrap();
                assert!(view.body(source.clone()).is_ok(), "{what}");
                assert_eq!(view.bodies().count(), before + 2, "{what}");
                let (v, _, _) = measure(&session, &part, &source);
                assert_eq!(v, volume, "{what}");
            }
        }
    }

    #[test]
    fn a_general_transform_composes_mirror_scale_and_motion() {
        for (frame_name, frame) in frames() {
            let mut session = Kernel::new().create_session();
            let part = session.create_part();
            let source = arc_revolve(&mut session.edit_part(part.clone()).unwrap(), frame);
            let (volume, area, centroid) = measure(&session, &part, &source);
            let (q, n) = (v3(0.0, 1.0, 0.0), v3(0.0, 0.6, 0.8));
            let (axis_point, axis, angle) = (v3(1.0, 0.0, 0.0), v3(0.0, 0.0, 1.0), 0.7);
            let chain = Transform::reflection(q, n)
                .unwrap()
                .then(&Transform::scaling(v3(0.0, 0.0, 0.0), 0.5).unwrap())
                .unwrap()
                .then(&Transform::rotation(axis_point, axis, angle).unwrap())
                .unwrap();
            let outcome = session
                .edit_part(part.clone())
                .unwrap()
                .transform_body(TransformBodyRequest::new(source, chain))
                .unwrap()
                .into_result()
                .unwrap();
            let body = outcome.body().expect("one body");
            assert!(fast_valid(&session, &part, &body), "{frame_name}");
            let (v, a, c) = measure(&session, &part, &body);
            assert!(close(v, volume * 0.125, 1e-10), "{frame_name}");
            assert!(close(a, area * 0.25, 1e-10), "{frame_name}");
            let image = rotate(reflect(centroid, q, n) * 0.5, axis_point, axis, angle);
            assert!((c - image).norm() <= 1e-9, "{frame_name}");
        }
    }

    #[test]
    fn invalid_transforms_and_patterns_are_typed_refusals_and_commit_nothing() {
        let mut session = Kernel::new().create_session();
        let part = session.create_part();
        let mut edit = session.edit_part(part.clone()).unwrap();
        let body = frustum(&mut edit, Frame::world());
        let o = v3(0.0, 0.0, 0.0);
        let x = v3(1.0, 0.0, 0.0);
        let refusal = |outcome: OperationOutcome<TransformOutcome>| {
            outcome.into_result().unwrap().refusal().cloned()
        };
        let invalid = TransformRefusal::InvalidTransform;
        let pattern = TransformRefusal::InvalidPattern;
        let cases = [
            (
                refusal(
                    edit.mirror_body(MirrorBodyRequest::new(body.clone(), o, o))
                        .unwrap(),
                ),
                invalid(TransformError::ZeroDirection),
            ),
            (
                refusal(
                    edit.mirror_body(MirrorBodyRequest::new(
                        body.clone(),
                        v3(f64::NAN, 0.0, 0.0),
                        x,
                    ))
                    .unwrap(),
                ),
                invalid(TransformError::NonFinite),
            ),
            (
                refusal(
                    edit.scale_body(ScaleBodyRequest::new(body.clone(), o, 0.0))
                        .unwrap(),
                ),
                invalid(TransformError::DegenerateScale),
            ),
            (
                refusal(
                    edit.scale_body(ScaleBodyRequest::new(body.clone(), o, -1.0))
                        .unwrap(),
                ),
                invalid(TransformError::DegenerateScale),
            ),
            (
                refusal(
                    edit.scale_body(ScaleBodyRequest::new(body.clone(), o, 1e308))
                        .unwrap(),
                ),
                TransformRefusal::ImageNotRepresentable,
            ),
            (
                refusal(
                    edit.pattern_body_linear(LinearPatternRequest::new(body.clone(), x, 2.0, 1))
                        .unwrap(),
                ),
                pattern(PatternFault::CountOutOfRange),
            ),
            (
                refusal(
                    edit.pattern_body_linear(
                        LinearPatternRequest::new(body.clone(), x, 2.0, 4)
                            .with_second_direction(x, 1.0, 0),
                    )
                    .unwrap(),
                ),
                pattern(PatternFault::CountOutOfRange),
            ),
            (
                refusal(
                    edit.pattern_body_linear(LinearPatternRequest::new(body.clone(), o, 2.0, 3))
                        .unwrap(),
                ),
                pattern(PatternFault::ZeroDirection),
            ),
            (
                refusal(
                    edit.pattern_body_linear(LinearPatternRequest::new(body.clone(), x, 0.0, 3))
                        .unwrap(),
                ),
                pattern(PatternFault::ZeroStep),
            ),
            (
                refusal(
                    edit.pattern_body_linear(LinearPatternRequest::new(
                        body.clone(),
                        x,
                        f64::INFINITY,
                        3,
                    ))
                    .unwrap(),
                ),
                pattern(PatternFault::NonFinite),
            ),
            (
                refusal(
                    edit.pattern_body_circular(CircularPatternRequest::new(
                        body.clone(),
                        o,
                        v3(0.0, 0.0, 1.0),
                        0.5,
                        MAX_PATTERN_INSTANCES + 1,
                    ))
                    .unwrap(),
                ),
                pattern(PatternFault::CountOutOfRange),
            ),
            (
                refusal(
                    edit.pattern_body_circular(CircularPatternRequest::new(
                        body.clone(),
                        o,
                        v3(0.0, 0.0, 1.0),
                        0.0,
                        3,
                    ))
                    .unwrap(),
                ),
                pattern(PatternFault::ZeroStep),
            ),
        ];
        for (index, (actual, expected)) in cases.into_iter().enumerate() {
            assert_eq!(actual, Some(expected), "case {index}");
        }
        assert_eq!(session.part(part.clone()).unwrap().bodies().count(), 1);

        // Stale and wrong-part identities are errors before any work.
        let mut edit = session.edit_part(part.clone()).unwrap();
        edit.delete_body(DeleteBodyRequest::new(body.clone()))
            .unwrap()
            .into_result()
            .unwrap();
        let stale = edit.mirror_body(MirrorBodyRequest::new(body.clone(), o, x));
        assert!(matches!(stale, Err(Error::StaleEntity { .. })), "{stale:?}");
        let stale = edit.pattern_body_linear(LinearPatternRequest::new(body, x, 1.0, 2));
        assert!(matches!(stale, Err(Error::StaleEntity { .. })), "{stale:?}");
    }

    #[test]
    fn patterns_return_their_bodies_in_instance_order_at_their_placements() {
        for (frame_name, frame) in frames() {
            for (name, build) in bodies() {
                let what = format!("{frame_name} {name}");
                let mut session = Kernel::new().create_session();
                let part = session.create_part();
                let source = build(&mut session.edit_part(part.clone()).unwrap(), frame);
                let (volume, area, centroid) = measure(&session, &part, &source);
                let before = session.part(part.clone()).unwrap().bodies().count();
                let (d1, d2) = (v3(0.6, 0.0, 0.8), v3(0.0, 1.0, 0.0));
                let mut edit = session.edit_part(part.clone()).unwrap();
                let linear = created(
                    edit.pattern_body_linear(
                        LinearPatternRequest::new(source.clone(), d1 * 5.0, 9.0, 3)
                            .with_second_direction(d2 * 0.1, 10.0, 2),
                    )
                    .unwrap()
                    .into_result()
                    .unwrap(),
                );
                let (axis_point, axis) = (v3(-6.0, 1.0, 0.0), v3(0.0, 0.6, 0.8));
                let circular = created(
                    edit.pattern_body_circular(CircularPatternRequest::new(
                        source.clone(),
                        axis_point,
                        axis * 2.0,
                        PI / 3.0,
                        6,
                    ))
                    .unwrap()
                    .into_result()
                    .unwrap(),
                );
                assert_eq!(linear.bodies().len(), 5, "{what}");
                assert_eq!(circular.bodies().len(), 5, "{what}");
                let offsets = [(1, 0), (2, 0), (0, 1), (1, 1), (2, 1)];
                for (body, (i, j)) in linear.bodies().iter().zip(offsets) {
                    let expected =
                        centroid + d1 * (9.0 * f64::from(i)) + d2 * (10.0 * f64::from(j));
                    let (v, a, c) = measure(&session, &part, body);
                    assert!(close(v, volume, 1e-10) && close(a, area, 1e-10), "{what}");
                    assert!((c - expected).norm() <= 1e-9, "{what}: ({i}, {j})");
                    assert!(fast_valid(&session, &part, body), "{what}");
                }
                for (k, body) in circular.bodies().iter().enumerate() {
                    let angle = PI / 3.0 * (k + 1) as f64;
                    let expected = rotate(centroid, axis_point, axis, angle);
                    let (v, a, c) = measure(&session, &part, body);
                    assert!(close(v, volume, 1e-10) && close(a, area, 1e-10), "{what}");
                    assert!((c - expected).norm() <= 1e-9, "{what}: instance {k}");
                    assert!(fast_valid(&session, &part, body), "{what}");
                }
                // Rigid copies record exact lineage to the source.
                assert!(circular.journal().lineage().len() > 0, "{what}");
                assert_eq!(
                    session.part(part).unwrap().bodies().count(),
                    before + 10,
                    "{what}"
                );
            }
        }
    }

    /// The certified rigid copy already covers every curved carrier class,
    /// so patterns need no neutral-form fallback.
    #[test]
    fn rigid_copy_covers_spheres_cones_tori_and_revolved_bodies() {
        let place = Frame::new(v3(5.0, 1.0, -2.0), v3(0.0, 0.6, 0.8), v3(1.0, 0.0, 0.0)).unwrap();
        for (frame_name, frame) in frames() {
            for (name, build) in bodies() {
                let mut session = Kernel::new().create_session();
                let part = session.create_part();
                let source = build(&mut session.edit_part(part.clone()).unwrap(), frame);
                let copy = session
                    .edit_part(part.clone())
                    .unwrap()
                    .copy_body_rigid(CopyBodyRequest::new(source.clone(), place))
                    .unwrap_or_else(|e| panic!("{frame_name} {name}: {e:?}"))
                    .into_result()
                    .unwrap()
                    .body();
                let (v, _, c) = measure(&session, &part, &source);
                let (w, _, d) = measure(&session, &part, &copy);
                assert!(close(w, v, 1e-10), "{frame_name} {name}");
                assert!(
                    (d - place.point_at(c.x, c.y, c.z)).norm() <= 1e-9,
                    "{frame_name} {name}"
                );
            }
        }
    }

    #[test]
    fn a_circular_pattern_of_sectors_unites_into_a_ring_through_the_facade() {
        let (inner, outer, height, count) = (1.0, 2.5, 1.2, 6);
        for (frame_name, frame) in frames() {
            let mut session = Kernel::new().create_session();
            let part = session.create_part();
            let mut edit = session.edit_part(part.clone()).unwrap();
            let region = PlanarRegion::polygon(&[
                point(inner, 0.0),
                point(outer, 0.0),
                point(outer, height),
                point(inner, height),
            ]);
            let axis = [point(0.0, 0.0), point(0.0, 1.0)];
            let step = 2.0 * PI / count as f64;
            let sector = solid(
                edit.revolve_region(RevolveRegionRequest::new(
                    frame,
                    region,
                    axis,
                    RevolveExtent::Angle(step + 0.1),
                ))
                .unwrap()
                .into_result()
                .unwrap(),
            );
            let copies = created(
                edit.pattern_body_circular(CircularPatternRequest::new(
                    sector.clone(),
                    frame.origin(),
                    frame.y(),
                    step,
                    count,
                ))
                .unwrap()
                .into_result()
                .unwrap(),
            );
            let mut ring = sector;
            for copy in copies.bodies() {
                let outcome = edit
                    .boolean_bodies(
                        BooleanBodiesRequest::new(BooleanOperation::Unite, ring, copy.clone())
                            .with_strategy(BooleanStrategy::General),
                    )
                    .unwrap()
                    .into_result()
                    .unwrap();
                let BooleanOutcome::Success(BooleanResult::Created(united)) = outcome else {
                    panic!("{frame_name}: {outcome:?}");
                };
                let [body] = united.bodies() else {
                    panic!("{frame_name}: one body expected");
                };
                ring = body.clone();
            }
            let (v, a, c) = measure(&session, &part, &ring);
            let expected = PI * (outer * outer - inner * inner) * height;
            assert!(close(v, expected, 1e-10), "{frame_name}: {v} vs {expected}");
            let area =
                2.0 * PI * (outer * outer - inner * inner) + 2.0 * PI * (outer + inner) * height;
            assert!(close(a, area, 1e-10), "{frame_name}: {a} vs {area}");
            assert!((c - frame.point_at(0.0, 0.5 * height, 0.0)).norm() <= 1e-9);
        }
    }

    #[test]
    fn mirrored_curved_bodies_round_trip_through_step_with_equal_measures() {
        let (q, n) = (v3(0.7, -1.1, 0.4), v3(0.48, 0.6, 0.64));
        for (frame_name, frame) in frames() {
            for (name, build) in bodies() {
                let what = format!("{frame_name} {name}");
                let mut session = Kernel::new().create_session();
                let part = session.create_part();
                let source = build(&mut session.edit_part(part.clone()).unwrap(), frame);
                let mirrored = session
                    .edit_part(part.clone())
                    .unwrap()
                    .mirror_body(MirrorBodyRequest::new(source, q, n))
                    .unwrap()
                    .into_result()
                    .unwrap()
                    .body()
                    .expect("mirrored");
                let expected = measure(&session, &part, &mirrored);
                let text = session
                    .part(part.clone())
                    .unwrap()
                    .export_step(ExportStepRequest::new(vec![mirrored]))
                    .unwrap()
                    .into_result()
                    .unwrap()
                    .written()
                    .unwrap_or_else(|| panic!("{what}: not written"))
                    .text()
                    .to_owned();
                let target = session.create_part();
                let outcome = session
                    .edit_part(target.clone())
                    .unwrap()
                    .import_step(ImportStepRequest::new(text.as_bytes()))
                    .unwrap()
                    .into_result()
                    .unwrap();
                let imported = outcome
                    .imported()
                    .unwrap_or_else(|| panic!("{what}: {:?}", outcome.refusal()));
                let [body] = imported.bodies() else {
                    panic!("{what}: one body expected");
                };
                let (v, a, c) = measure(&session, &target, body);
                assert!(close(v, expected.0, 1e-9), "{what}: {v} vs {}", expected.0);
                assert!(close(a, expected.1, 1e-9), "{what}: {a} vs {}", expected.1);
                assert!((c - expected.2).norm() <= 1e-9, "{what}");
            }
        }
    }

    /// A 40 x 40 block of the given height about `(0, y, z)` united with a
    /// cylinder along Z, committed.
    fn block_with_cylinder(
        edit: &mut PartEdit<'_>,
        (at, height): (Vec3, f64),
        (base, radius, length): (Vec3, f64, f64),
    ) -> BodyId {
        let block = crate::BlockRequest::new(Frame::world().with_origin(at), [40.0, 40.0, height]);
        let block = edit.create_block(block).unwrap().into_result().unwrap();
        let rod = Frame::world().with_origin(base);
        let rod = crate::CylinderRequest::new(rod, radius, length);
        let rod = edit.create_cylinder(rod).unwrap().into_result().unwrap();
        let unite = BooleanBodiesRequest::new(BooleanOperation::Unite, block.body(), rod.body())
            .with_strategy(BooleanStrategy::General);
        let outcome = edit.boolean_bodies(unite).unwrap().into_result().unwrap();
        let BooleanOutcome::Success(BooleanResult::Created(created)) = outcome else {
            panic!("unite: {outcome:?}");
        };
        created.bodies()[0].clone()
    }

    /// Volumes of the body, its half-size and turned images, and its mirror
    /// image in the plane `z = 22`, each in the units of the body.
    fn image_volumes(session: &mut Session, part: &PartId, body: BodyId) -> [f64; 4] {
        let far = v3(-100.0, 0.0, 0.0);
        let turn = Transform::rotation(far, v3(0.6, 0.0, 0.8), 0.7).unwrap();
        let mut edit = session.edit_part(part.clone()).unwrap();
        let half = edit.scale_body(ScaleBodyRequest::new(body.clone(), far, 0.5));
        let turned = edit.transform_body(TransformBodyRequest::new(body.clone(), turn));
        let plane = (v3(0.0, 0.0, 22.0), v3(0.0, 0.0, 1.0));
        let mirrored = edit.mirror_body(MirrorBodyRequest::new(body.clone(), plane.0, plane.1));
        let image = |outcome: Result<OperationOutcome<TransformOutcome>>| {
            created(outcome.unwrap().into_result().unwrap()).bodies()[0].clone()
        };
        let images = [image(half), image(turned), image(mirrored)];
        let volume = |body: &BodyId| measure(session, part, body).0;
        let [half, turned, mirrored] = images.each_ref().map(volume);
        [volume(&body), 8.0 * half, turned, mirrored]
    }

    /// The mirror reverses the edge maps of the window that the block cuts
    /// into the cylinder wall.
    #[test]
    fn a_cylinder_with_a_block_through_its_wall_mirrors() {
        let mut session = Kernel::new().create_session();
        let part = session.create_part();
        let mut edit = session.edit_part(part.clone()).unwrap();
        let rod = (v3(0.0, 0.0, -5.0), 60.0, 52.0);
        let body = block_with_cylinder(&mut edit, (v3(0.0, 60.0, 11.0), 22.0), rod);
        // The block reaches from the circle to y = 80 over |x| < 20.
        let under = 20.0 * 3200.0_f64.sqrt() + 3600.0 * kcore::math::atan2(20.0, 3200.0_f64.sqrt());
        let expected = PI * 3600.0 * 52.0 + 22.0 * (40.0 * 80.0 - under);
        for found in image_volumes(&mut session, &part, body) {
            assert!(close(found, expected, 1.0e-12), "{found} {expected}");
        }
    }

    /// The top of the block is one loop that passes the vertex under the
    /// tangent ruling twice; a protruding boss and one in a corner are its
    /// neighbours without such a vertex.
    #[test]
    fn a_boss_flush_with_a_side_wall_commits_and_transforms() {
        for (at, radius, length) in [
            ([15.0, 0.0, 10.0], 5.0, 10.0),
            ([15.0, 3.7, 10.0], 5.0, 10.0),
            ([15.0, 15.0, 10.0], 5.0, 10.0),
            ([10.0, 0.0, 10.0], 10.0, 10.0),
            ([15.0, 0.0, -20.0], 5.0, 40.0),
            ([15.0, 0.0, 10.0], 5.01, 10.0),
        ] {
            let mut session = Kernel::new().create_session();
            let part = session.create_part();
            let mut edit = session.edit_part(part.clone()).unwrap();
            let rod = (Vec3::from_array(at), radius, length);
            let body = block_with_cylinder(&mut edit, (Vec3::default(), 20.0), rod);
            let outside = if at[2] < 0.0 { length - 20.0 } else { length };
            let expected = 32_000.0 + PI * radius * radius * outside;
            for found in image_volumes(&mut session, &part, body) {
                assert!(
                    close(found, expected, 1.0e-11),
                    "{at:?}: {found} {expected}"
                );
            }
        }
    }
}
