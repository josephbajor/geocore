//! Sketch entities: plain data records referenced by typed ids.

use crate::id::{ArcId, CircleId, PointId};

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
