//! Sketch entities: plain data records referenced by typed ids.

use crate::id::{ArcId, CircleId, EllipseId, PointId};

/// A sketch point. Its coordinates are solver unknowns; the stored values are
/// the current configuration (and the initial guess of the next solve).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Point {
    /// X coordinate.
    pub x: f64,
    /// Y coordinate.
    pub y: f64,
}

/// A line segment between two distinct points.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Line {
    /// Start point.
    pub start: PointId,
    /// End point.
    pub end: PointId,
    /// Construction geometry is solved but never part of a profile.
    pub construction: bool,
}

/// A full circle: center point plus a radius unknown.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Circle {
    /// Center point.
    pub center: PointId,
    /// Current radius (a solver unknown), strictly positive when added.
    pub radius: f64,
    /// Construction geometry is solved but never part of a profile.
    pub construction: bool,
}

/// A circular arc running counter-clockwise from `start` to `end` about
/// `center`.
///
/// The arc has no radius unknown: its radius is `|start - center|`, and the
/// solver always enforces the implicit constraint
/// `|end - center| = |start - center|`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Arc {
    /// Center point.
    pub center: PointId,
    /// Start point (counter-clockwise sweep begins here).
    pub start: PointId,
    /// End point.
    pub end: PointId,
    /// Construction geometry is solved but never part of a profile.
    pub construction: bool,
}

/// A full ellipse: center, one vertex, and the other semi-axis.
///
/// The vertex is a sketch point, so the first semi-axis's length and
/// direction are constrained like any distance and direction. Either
/// semi-axis may be the longer one.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ellipse {
    /// Center point.
    pub center: PointId,
    /// End of the first semi-axis.
    pub vertex: PointId,
    /// Current length of the semi-axis perpendicular to `vertex - center`
    /// (a solver unknown), strictly positive when added.
    pub minor: f64,
    /// Construction geometry is solved but never part of a profile.
    pub construction: bool,
}

/// An arc of an [`Ellipse`], counter-clockwise from `start` to `end`.
///
/// The solver always keeps both end points on the ellipse. The carrier is
/// usually construction geometry; several arcs may share it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EllipticArc {
    /// The carrier.
    pub ellipse: EllipseId,
    /// Start point (counter-clockwise sweep begins here).
    pub start: PointId,
    /// End point.
    pub end: PointId,
    /// Construction geometry is solved but never part of a profile.
    pub construction: bool,
}

/// How a spline follows its points.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum SplineKind {
    /// Passes through every point (cubic, continuous curvature,
    /// chord-length parameterization), natural at ends without a handle.
    Interpolated,
    /// Uniform cubic B-spline with clamped ends: starts and ends at its end
    /// points, tangent to its control polygon there.
    Control,
}

impl SplineKind {
    /// Fewest points a spline of this kind has.
    #[must_use]
    pub const fn min_points(self) -> usize {
        match self {
            Self::Interpolated => 2,
            Self::Control => 4,
        }
    }
}

/// A cubic spline over sketch points. It has no unknowns of its own.
///
/// The first and last point may be the same (a closed spline, with a corner
/// there unless its end tangents agree); other neighbors must differ.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Spline {
    /// How the points shape the curve.
    pub kind: SplineKind,
    /// Interpolated or control points, in order.
    pub points: Vec<PointId>,
    /// Tangent handle at the start (interpolated splines only): the Bézier
    /// point next to the start, so the curve leaves toward it.
    pub start_handle: Option<PointId>,
    /// Tangent handle at the end: the curve arrives from it.
    pub end_handle: Option<PointId>,
    /// Construction geometry is solved but never part of a profile.
    pub construction: bool,
}

/// Largest number of points of one spline.
pub const MAX_SPLINE_POINTS: usize = 1000;

/// A curve with a center and radius: a circle or an arc's carrier circle.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum CurveId {
    /// A full circle.
    Circle(CircleId),
    /// An arc (its carrier circle).
    Arc(ArcId),
}

impl From<CircleId> for CurveId {
    fn from(id: CircleId) -> Self {
        Self::Circle(id)
    }
}

impl From<ArcId> for CurveId {
    fn from(id: ArcId) -> Self {
        Self::Arc(id)
    }
}
