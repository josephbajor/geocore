//! Read-only geometric inquiries through the neutral modeling layer: tight
//! bounding boxes and plane sections of solids.
//!
//! Both read a committed body, with edges on lines, conics or general
//! intersection curves, into the neutral form and evaluate the exact
//! analytic answer in floating point; neither depends on the body's Full
//! check, and neither changes the part. Every decision that could not be
//! certified is a typed refusal value.

use kcore::operation::OperationScope;
use kgraph::EvalBudgetProfile;
use kmodel::query::{OutlinePiece, QueryError, SurfaceKind};

use crate::error::Result;
use crate::operation::{OperationOutcome, OperationSettings};
use crate::session::Part;
use crate::{BodyId, Frame, Point2, Point3, Vec3};
use kgeom::vec::Vec2;

/// Typed request for the tight axis-aligned box of a solid.
#[derive(Debug, Clone, PartialEq)]
pub struct BodyBoundsRequest {
    body: BodyId,
    frame: Frame,
    settings: OperationSettings,
}

impl BodyBoundsRequest {
    /// Box in the world frame, with default operation settings.
    pub fn new(body: BodyId) -> Self {
        Self {
            body,
            frame: Frame::world(),
            settings: OperationSettings::default(),
        }
    }

    /// Box in the coordinates of `frame` instead.
    pub fn in_frame(mut self, frame: Frame) -> Self {
        self.frame = frame;
        self
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Body being bounded.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    /// Frame whose axes the box is aligned with.
    pub const fn frame(&self) -> Frame {
        self.frame
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// The tight box of a solid in the coordinates of a frame.
#[derive(Debug, Clone, PartialEq)]
pub struct BodyBounds {
    body: BodyId,
    frame: Frame,
    min: Point3,
    max: Point3,
}

impl BodyBounds {
    pub(crate) const fn new(body: BodyId, frame: Frame, min: Point3, max: Point3) -> Self {
        Self {
            body,
            frame,
            min,
            max,
        }
    }

    /// Bounded body.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    /// Frame of the coordinates.
    pub const fn frame(&self) -> Frame {
        self.frame
    }

    /// Smallest frame coordinates of the solid.
    pub const fn min(&self) -> Point3 {
        self.min
    }

    /// Largest frame coordinates of the solid.
    pub const fn max(&self) -> Point3 {
        self.max
    }

    /// Side lengths of the box.
    pub fn extents(&self) -> Vec3 {
        self.max - self.min
    }
}

/// Why a body has no certified box.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BodyBoundsRefusal {
    /// The body is not a solid of the neutral form's carrier classes.
    OutsideDomain,
    /// The frame has a non-finite origin or axis.
    InvalidFrame,
    /// An extreme point of a sphere or torus face lies within the guard band
    /// of the face boundary, where it cannot be placed on or off the face.
    AmbiguousExtreme,
}

/// Complete value outcome of a bounding-box query.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BodyBoundsOutcome {
    /// The box was computed.
    Bounded(BodyBounds),
    /// Nothing was computed; the reason is explicit.
    Refused(BodyBoundsRefusal),
}

impl BodyBoundsOutcome {
    /// The box, absent after a refusal.
    pub const fn bounds(&self) -> Option<&BodyBounds> {
        match self {
            Self::Bounded(bounds) => Some(bounds),
            Self::Refused(_) => None,
        }
    }

    /// Refusal, absent after success.
    pub const fn refusal(&self) -> Option<&BodyBoundsRefusal> {
        match self {
            Self::Bounded(_) => None,
            Self::Refused(refusal) => Some(refusal),
        }
    }
}

/// Typed request for the section of a solid by a plane.
#[derive(Debug, Clone, PartialEq)]
pub struct PlaneSectionRequest {
    body: BodyId,
    plane: Frame,
    settings: OperationSettings,
}

impl PlaneSectionRequest {
    /// Section by the plane through `plane.origin()` normal to `plane.z()`,
    /// reported in the plane's `(x, y)` coordinates.
    pub fn new(body: BodyId, plane: Frame) -> Self {
        Self {
            body,
            plane,
            settings: OperationSettings::default(),
        }
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Body being cut.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    /// Frame of the cutting plane.
    pub const fn plane(&self) -> Frame {
        self.plane
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// An arc of a section outline that is no line, circle or ellipse: the
/// plane's intersection with a cone, a torus or, along an edge, with any
/// surface. It is evaluated exactly, not approximated.
#[derive(Debug, Clone, PartialEq)]
pub struct PlaneSectionCurve {
    piece: OutlinePiece,
    surfaces: [Option<SurfaceKind>; 2],
}

impl PlaneSectionCurve {
    /// The two surfaces the curve is the intersection of; absent only for
    /// values that are not finite.
    pub const fn surfaces(&self) -> [Option<SurfaceKind>; 2] {
        self.surfaces
    }

    /// Point at fraction `s ∈ [0, 1]` of the arc's parameter range.
    pub fn point_at(&self, s: f64) -> Point2 {
        self.piece.point_at(s)
    }

    /// Arc length.
    pub fn length(&self) -> f64 {
        self.piece.length()
    }
}

/// An arc of a section outline on a spline: where the plane cuts a spline
/// face, a curve within the kernel's coincidence threshold of the section,
/// or an edge on a spline in the plane.
#[derive(Debug, Clone, PartialEq)]
pub struct PlaneSectionSpline {
    piece: OutlinePiece,
}

impl PlaneSectionSpline {
    /// Point at fraction `s ∈ [0, 1]` of the arc's parameter range.
    pub fn point_at(&self, s: f64) -> Point2 {
        self.piece.point_at(s)
    }

    /// Arc length.
    pub fn length(&self) -> f64 {
        self.piece.length()
    }
}

/// One piece of a section outline in the plane's `(x, y)` coordinates.
// Plain values, like the neutral form's curves.
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PlaneSectionPiece {
    /// Straight piece.
    Line {
        /// Start point.
        start: Point2,
        /// End point.
        end: Point2,
    },
    /// Circular arc from angle `start_angle` through signed `sweep`.
    Arc {
        /// Center.
        center: Point2,
        /// Radius.
        radius: f64,
        /// Angle of the start point.
        start_angle: f64,
        /// Signed swept angle (negative: clockwise).
        sweep: f64,
    },
    /// Elliptical arc `center + a cos τ·m + b sin τ·m⊥` for `τ` from
    /// `start` through signed `sweep`, `m⊥` the counter-clockwise
    /// perpendicular of the unit major axis `m`.
    EllipseArc {
        /// Center.
        center: Point2,
        /// Unit major axis `m`.
        major_axis: Vec2,
        /// Major radius `a`.
        major_radius: f64,
        /// Minor radius `b`.
        minor_radius: f64,
        /// Start parameter.
        start: f64,
        /// Signed swept parameter.
        sweep: f64,
    },
    /// Arc of a general intersection curve.
    Intersection(PlaneSectionCurve),
    /// Arc of a spline.
    Spline(PlaneSectionSpline),
}

impl PlaneSectionPiece {
    /// `None` for a class this version does not name.
    fn of(piece: &OutlinePiece) -> Option<Self> {
        Some(match *piece {
            OutlinePiece::Intersection { ref curve, .. } => {
                let (a, b) = curve.surfaces();
                Self::Intersection(PlaneSectionCurve {
                    piece: piece.clone(),
                    surfaces: [SurfaceKind::of(&a), SurfaceKind::of(&b)],
                })
            }
            OutlinePiece::Spline { .. } => Self::Spline(PlaneSectionSpline {
                piece: piece.clone(),
            }),
            OutlinePiece::Line { start, end } => Self::Line { start, end },
            OutlinePiece::Arc {
                center,
                radius,
                start_angle,
                sweep,
            } => Self::Arc {
                center,
                radius,
                start_angle,
                sweep,
            },
            OutlinePiece::EllipseArc {
                center,
                major_axis,
                major_radius,
                minor_radius,
                start,
                sweep,
            } => Self::EllipseArc {
                center,
                major_axis,
                major_radius,
                minor_radius,
                start,
                sweep,
            },
            _ => return None,
        })
    }
}

/// One connected region of a section.
#[derive(Debug, Clone, PartialEq)]
pub struct PlaneSectionRegion {
    outer: Vec<PlaneSectionPiece>,
    holes: Vec<Vec<PlaneSectionPiece>>,
    area: f64,
    perimeter: f64,
    centroid: Point2,
}

impl PlaneSectionRegion {
    /// Counter-clockwise outer outline.
    pub fn outer(&self) -> &[PlaneSectionPiece] {
        &self.outer
    }

    /// Clockwise hole outlines.
    pub fn holes(&self) -> &[Vec<PlaneSectionPiece>] {
        &self.holes
    }

    /// Area, holes subtracted.
    pub const fn area(&self) -> f64 {
        self.area
    }

    /// Length of the outer outline and the holes.
    pub const fn perimeter(&self) -> f64 {
        self.perimeter
    }

    /// Centroid in plane coordinates.
    pub const fn centroid(&self) -> Point2 {
        self.centroid
    }
}

/// The section of a solid by a plane.
#[derive(Debug, Clone, PartialEq)]
pub struct PlaneSection {
    body: BodyId,
    plane: Frame,
    regions: Vec<PlaneSectionRegion>,
    area: f64,
    perimeter: f64,
    centroid: Option<Point2>,
}

impl PlaneSection {
    /// `None` for an outline piece of a class this version does not name.
    pub(crate) fn of(body: BodyId, plane: Frame, found: &kmodel::query::Section) -> Option<Self> {
        let outline = |o: &kmodel::query::Outline| -> Option<Vec<PlaneSectionPiece>> {
            o.pieces.iter().map(PlaneSectionPiece::of).collect()
        };
        let regions = found.regions.iter().map(|region| {
            Some(PlaneSectionRegion {
                outer: outline(&region.outer)?,
                holes: region.holes.iter().map(outline).collect::<Option<_>>()?,
                area: region.area,
                perimeter: region.perimeter,
                centroid: region.centroid,
            })
        });
        Some(Self {
            body,
            plane,
            regions: regions.collect::<Option<_>>()?,
            area: found.area,
            perimeter: found.perimeter,
            centroid: found.centroid,
        })
    }

    /// Cut body.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    /// Frame of the cutting plane.
    pub const fn plane(&self) -> Frame {
        self.plane
    }

    /// Regions of the section; empty when the plane misses the solid.
    pub fn regions(&self) -> &[PlaneSectionRegion] {
        &self.regions
    }

    /// Total area.
    pub const fn area(&self) -> f64 {
        self.area
    }

    /// Total perimeter.
    pub const fn perimeter(&self) -> f64 {
        self.perimeter
    }

    /// Centroid in plane coordinates, absent for an empty section.
    pub const fn centroid(&self) -> Option<Point2> {
        self.centroid
    }
}

/// Why a body has no certified section.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum PlaneSectionRefusal {
    /// The body is not a solid of the neutral form's carrier classes.
    OutsideDomain,
    /// The plane frame has a non-finite origin or axis.
    InvalidPlane,
    /// The plane touches the solid tangentially.
    TangentContact,
    /// The plane contains a planar face of the solid.
    CoincidentFace,
    /// A decision of the cut landed in its guard band.
    Ambiguous,
    /// The solid could not be cut. No longer reported: sections are traced
    /// on the solid itself.
    CutRefused,
}

/// Complete value outcome of a plane section.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PlaneSectionOutcome {
    /// The section was computed (possibly empty).
    Sectioned(PlaneSection),
    /// Nothing was computed; the reason is explicit.
    Refused(PlaneSectionRefusal),
}

impl PlaneSectionOutcome {
    /// The section, absent after a refusal.
    pub const fn section(&self) -> Option<&PlaneSection> {
        match self {
            Self::Sectioned(section) => Some(section),
            Self::Refused(_) => None,
        }
    }

    /// Refusal, absent after success.
    pub const fn refusal(&self) -> Option<&PlaneSectionRefusal> {
        match self {
            Self::Sectioned(_) => None,
            Self::Refused(refusal) => Some(refusal),
        }
    }
}

impl Part<'_> {
    /// The tight axis-aligned box of one solid in the world frame or in the
    /// request's frame, from the exact extents of its faces.
    ///
    /// The value carries no error bound beyond rounding; an extreme point of
    /// a sphere or torus face that lies within the guard band of the face
    /// boundary is refused unless the boundary already attains its value
    /// within the guard.
    pub fn body_bounds(
        &self,
        request: BodyBoundsRequest,
    ) -> Result<OperationOutcome<BodyBoundsOutcome>> {
        let BodyBoundsRequest {
            body,
            frame,
            settings,
        } = request;
        self.body(body.clone())?;
        let context = settings
            .context(self.policy)?
            .with_family_budget_defaults(EvalBudgetProfile::v1_defaults());
        let scope = OperationScope::new(&context);
        let result = (|| -> Result<BodyBoundsOutcome> {
            let Ok(brep) = kmodel::extract::extract_solid(&self.state.store, body.raw()) else {
                return Ok(BodyBoundsOutcome::Refused(BodyBoundsRefusal::OutsideDomain));
            };
            Ok(match kmodel::query::bounds_in(&brep, &frame) {
                Ok(found) => BodyBoundsOutcome::Bounded(BodyBounds {
                    body,
                    frame,
                    min: found.min,
                    max: found.max,
                }),
                Err(QueryError::InvalidFrame) => {
                    BodyBoundsOutcome::Refused(BodyBoundsRefusal::InvalidFrame)
                }
                Err(QueryError::Ambiguous { .. }) => {
                    BodyBoundsOutcome::Refused(BodyBoundsRefusal::AmbiguousExtreme)
                }
                Err(_) => BodyBoundsOutcome::Refused(BodyBoundsRefusal::OutsideDomain),
            })
        })();
        Ok(scope.finish_typed(result))
    }

    /// The section of one solid by a plane: closed outlines of line,
    /// circle-arc, ellipse-arc, intersection-curve and spline pieces in the
    /// plane's coordinates, with area, perimeter and centroid.
    ///
    /// The outline is traced on the solid: where the plane cuts each face's
    /// surface, between the points where it passes the face's edges. The
    /// part is not changed. A plane that misses
    /// the solid gives an empty section.
    pub fn section_body(
        &self,
        request: PlaneSectionRequest,
    ) -> Result<OperationOutcome<PlaneSectionOutcome>> {
        let PlaneSectionRequest {
            body,
            plane,
            settings,
        } = request;
        self.body(body.clone())?;
        let context = settings
            .context(self.policy)?
            .with_family_budget_defaults(EvalBudgetProfile::v1_defaults());
        let scope = OperationScope::new(&context);
        let result = (|| -> Result<PlaneSectionOutcome> {
            let refuse = |why| Ok(PlaneSectionOutcome::Refused(why));
            let Ok(brep) = kmodel::extract::extract_solid(&self.state.store, body.raw()) else {
                return refuse(PlaneSectionRefusal::OutsideDomain);
            };
            let found = match kmodel::query::section(&brep, &plane) {
                Ok(found) => found,
                Err(error) => {
                    return refuse(match error {
                        QueryError::InvalidFrame => PlaneSectionRefusal::InvalidPlane,
                        QueryError::Tangent { .. } => PlaneSectionRefusal::TangentContact,
                        QueryError::Coincident { .. } => PlaneSectionRefusal::CoincidentFace,
                        QueryError::Ambiguous { .. } => PlaneSectionRefusal::Ambiguous,
                        QueryError::Boolean(_) => PlaneSectionRefusal::CutRefused,
                        _ => PlaneSectionRefusal::OutsideDomain,
                    });
                }
            };
            Ok(match PlaneSection::of(body, plane, &found) {
                Some(section) => PlaneSectionOutcome::Sectioned(section),
                None => PlaneSectionOutcome::Refused(PlaneSectionRefusal::OutsideDomain),
            })
        })();
        Ok(scope.finish_typed(result))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        BlockRequest, BooleanBodiesRequest, BooleanOperation, BooleanOutcome, BooleanResult,
        BooleanStrategy, ConeRequest, CylinderRequest, Kernel, PartId, PlanarRegion, RevolveExtent,
        RevolveRegionRequest, Session, SphereRequest, TorusRequest,
    };

    const PI: f64 = core::f64::consts::PI;

    fn tilted() -> Frame {
        Frame::new(
            Point3::new(3.0, -1.2, 2.5),
            Vec3::new(0.36, 0.48, 0.8),
            Vec3::new(0.8, -0.6, 0.0),
        )
        .unwrap()
    }

    fn query_frame() -> Frame {
        Frame::new(
            Point3::new(0.7, -0.4, 1.1),
            Vec3::new(0.2, -0.5, 0.84),
            Vec3::new(1.0, 0.3, 0.0),
        )
        .unwrap()
    }

    /// `sqrt(1 − (a·d)²)`.
    fn across(a: Vec3, d: Vec3) -> f64 {
        let c = a.dot(d);
        (1.0 - c * c).max(0.0).sqrt()
    }

    struct Bodies {
        session: Session,
        part: PartId,
        block: BodyId,
        cylinder: BodyId,
        sphere: BodyId,
        torus: BodyId,
        cone: BodyId,
        revolved: BodyId,
        tube: BodyId,
    }

    fn bodies() -> Bodies {
        let frame = tilted();
        let mut session = Kernel::new().create_session();
        let part = session.create_part();
        let mut edit = session.edit_part(part.clone()).unwrap();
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
        // A disc of radius 0.5 about (1.6, 0) turned a quarter turn about
        // the frame's `y` axis: a torus sector.
        let revolved = edit
            .revolve_region(RevolveRegionRequest::new(
                frame,
                PlanarRegion::circle(Point2::new(1.6, 0.0), 0.5),
                [Point2::new(0.0, 0.0), Point2::new(0.0, 1.0)],
                RevolveExtent::Angle(0.5 * PI),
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
        Bodies {
            session,
            part,
            block,
            cylinder,
            sphere,
            torus,
            cone,
            revolved,
            tube,
        }
    }

    #[test]
    fn created_bodies_have_their_closed_form_boxes() {
        let b = bodies();
        let part = b.session.part(b.part.clone()).unwrap();
        let f = tilted();
        let (o, x, y, z) = (f.origin(), f.x(), f.y(), f.z());
        let (big, small) = (3.0, 0.75);
        // Support functions `h(d) = max d·x` of each solid.
        type Support = Box<dyn Fn(Vec3) -> f64>;
        let cases: [(&str, BodyId, Support); 7] = [
            (
                "block",
                b.block.clone(),
                Box::new(move |d| {
                    d.dot(o) + d.dot(x).abs() + 1.5 * d.dot(y).abs() + 2.5 * d.dot(z).abs()
                }),
            ),
            (
                "cylinder",
                b.cylinder.clone(),
                Box::new(move |d| d.dot(o + z * 2.0) + 2.0 * d.dot(z).abs() + 1.5 * across(z, d)),
            ),
            (
                "tube",
                b.tube.clone(),
                Box::new(move |d| d.dot(o + z * 2.0) + 2.0 * d.dot(z).abs() + 1.5 * across(z, d)),
            ),
            (
                "sphere",
                b.sphere.clone(),
                Box::new(move |d| d.dot(o) + 1.3),
            ),
            (
                "torus",
                b.torus.clone(),
                Box::new(move |d| d.dot(o) + big * across(z, d) + small),
            ),
            (
                "cone",
                b.cone.clone(),
                Box::new(move |d| {
                    let s = across(z, d);
                    (d.dot(o) + 2.0 * s).max(d.dot(o + z * 3.0) + 0.5 * s)
                }),
            ),
            (
                "torus sector",
                b.revolved.clone(),
                Box::new(move |d| {
                    // Tube centres `1.6 (cos θ·x − sin θ·z)`, θ ∈ [0, π/2].
                    let (p, q) = (d.dot(x), -d.dot(z));
                    let c = if p >= 0.0 && q >= 0.0 {
                        (p * p + q * q).sqrt()
                    } else {
                        p.max(q)
                    };
                    let along = d.dot(y);
                    d.dot(o) + 1.6 * c + 0.5 * (c * c + along * along).sqrt()
                }),
            ),
        ];
        for (what, body, support) in &cases {
            for q in [Frame::world(), query_frame()] {
                let outcome = part
                    .body_bounds(BodyBoundsRequest::new(body.clone()).in_frame(q))
                    .unwrap()
                    .into_result()
                    .unwrap();
                let found = outcome.bounds().expect("bounded");
                assert_eq!(found.frame(), q);
                let (min, max) = (found.min().to_array(), found.max().to_array());
                for (k, axis) in [q.x(), q.y(), q.z()].into_iter().enumerate() {
                    let shift = q.origin().dot(axis);
                    let (lo, hi) = (-support(-axis) - shift, support(axis) - shift);
                    let tol = 1e-12 * (1.0 + hi.abs().max(lo.abs()));
                    assert!(
                        (min[k] - lo).abs() <= tol && (max[k] - hi).abs() <= tol,
                        "{what} {k}: [{}, {}] vs [{lo}, {hi}]",
                        min[k],
                        max[k]
                    );
                }
            }
        }
        let nan = Frame::world().with_origin(Point3::new(f64::NAN, 0.0, 0.0));
        let outcome = part
            .body_bounds(BodyBoundsRequest::new(b.block).in_frame(nan))
            .unwrap()
            .into_result()
            .unwrap();
        assert_eq!(outcome.refusal(), Some(&BodyBoundsRefusal::InvalidFrame));
    }

    #[test]
    fn created_bodies_have_their_closed_form_sections() {
        let b = bodies();
        let part = b.session.part(b.part.clone()).unwrap();
        let f = tilted();
        let plane = |o: [f64; 3], n: Vec3| {
            Frame::new(f.point_at(o[0], o[1], o[2]), n, f.x() + f.y() * 0.1).unwrap()
        };
        let cut = |body: &BodyId, frame: Frame| {
            part.section_body(PlaneSectionRequest::new(body.clone(), frame))
                .unwrap()
                .into_result()
                .unwrap()
        };
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * b.abs().max(1.0);
        let (sn, cs) = kcore::math::sincos(0.4);
        let tilt = f.x() * sn + f.z() * cs;
        // (what, body, plane, regions, holes, area, perimeter or NaN)
        let cases = [
            ("block", &b.block, plane([0.0; 3], f.z()), 1, 0, 6.0, 10.0),
            (
                "cylinder tilted",
                &b.cylinder,
                plane([0.0, 0.0, 2.0], tilt),
                1,
                0,
                PI * 2.25 / cs,
                f64::NAN,
            ),
            (
                "tube",
                &b.tube,
                plane([0.0, 0.0, 1.0], f.z()),
                1,
                1,
                PI * (2.25 - 0.49),
                2.0 * PI * 2.2,
            ),
            (
                "sphere",
                &b.sphere,
                plane([0.0, 0.0, 0.5], f.z()),
                1,
                0,
                PI * (1.69 - 0.25),
                2.0 * PI * (1.69_f64 - 0.25).sqrt(),
            ),
            (
                "torus",
                &b.torus,
                plane([0.0; 3], f.y()),
                2,
                0,
                2.0 * PI * 0.5625,
                4.0 * PI * 0.75,
            ),
            (
                "cone",
                &b.cone,
                plane([0.0, 0.0, 1.0], f.z()),
                1,
                0,
                PI * 1.5 * 1.5,
                3.0 * PI,
            ),
            // The sector `θ ∈ [0, π/2]` about `y` meets the plane `y = 0` in
            // a quarter annulus of radii 1.1 and 2.1.
            (
                "torus sector",
                &b.revolved,
                plane([0.0; 3], f.y()),
                1,
                0,
                0.25 * PI * (2.1 * 2.1 - 1.1 * 1.1),
                0.5 * PI * (2.1 + 1.1) + 2.0,
            ),
        ];
        for (what, body, frame, regions, holes, area, perimeter) in cases {
            let outcome = cut(body, frame);
            let found = outcome
                .section()
                .unwrap_or_else(|| panic!("{what}: {outcome:?}"));
            assert_eq!(found.regions().len(), regions, "{what}");
            let hole_count: usize = found.regions().iter().map(|r| r.holes().len()).sum();
            assert_eq!(hole_count, holes, "{what}");
            assert!(
                close(found.area(), area),
                "{what}: {} vs {area}",
                found.area()
            );
            if !perimeter.is_nan() {
                assert!(close(found.perimeter(), perimeter), "{what}: perimeter");
            }
        }
        // Refusals and an empty section.
        let touch = cut(&b.sphere, plane([0.0, 0.0, 1.3], f.z()));
        assert_eq!(touch.refusal(), Some(&PlaneSectionRefusal::TangentContact));
        let flush = cut(&b.block, plane([0.0, 0.0, 2.5], f.z()));
        assert_eq!(flush.refusal(), Some(&PlaneSectionRefusal::CoincidentFace));
        let miss = cut(&b.sphere, plane([0.0, 0.0, 5.0], f.z()));
        let empty = miss.section().expect("empty section");
        assert!(empty.regions().is_empty() && empty.centroid().is_none());
    }
}
