//! Geometric and dimensional constraints (plain data).
//!
//! The residual each constraint contributes is documented in
//! [`crate::residual`]. Dimensional constraints carry an `f64` value that can
//! be changed later with [`crate::Sketch::set_dimension`].

use crate::entity::CurveId;
use crate::id::{LineId, PointId};

/// Which tangency a curve/curve tangent constraint enforces.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum TangencyKind {
    /// The curves touch from outside: `|c1 - c2| = r1 + r2`.
    External,
    /// One curve lies inside the other: `|c1 - c2| = |r1 - r2|`.
    Internal,
}

/// A sketch constraint.
///
/// Lengths are in sketch units; angles are in radians.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Constraint {
    /// Two points coincide.
    Coincident {
        /// First point.
        a: PointId,
        /// Second point.
        b: PointId,
    },
    /// A point lies on a line's infinite carrier.
    PointOnLine {
        /// The point.
        point: PointId,
        /// The line.
        line: LineId,
    },
    /// A point lies on a circle or on an arc's carrier circle.
    PointOnCurve {
        /// The point.
        point: PointId,
        /// The circle or arc.
        curve: CurveId,
    },
    /// A point is the midpoint of a line.
    Midpoint {
        /// The point.
        point: PointId,
        /// The line.
        line: LineId,
    },
    /// A line is parallel to the x axis.
    Horizontal {
        /// The line.
        line: LineId,
    },
    /// A line is parallel to the y axis.
    Vertical {
        /// The line.
        line: LineId,
    },
    /// Two points share a y coordinate.
    HorizontalPoints {
        /// First point.
        a: PointId,
        /// Second point.
        b: PointId,
    },
    /// Two points share an x coordinate.
    VerticalPoints {
        /// First point.
        a: PointId,
        /// Second point.
        b: PointId,
    },
    /// Two lines are parallel (same or opposite direction).
    Parallel {
        /// First line.
        a: LineId,
        /// Second line.
        b: LineId,
    },
    /// Two lines are perpendicular.
    Perpendicular {
        /// First line.
        a: LineId,
        /// Second line.
        b: LineId,
    },
    /// Two lines share one infinite carrier.
    Collinear {
        /// First line.
        a: LineId,
        /// Second line.
        b: LineId,
    },
    /// A line's carrier is tangent to a circle or arc carrier.
    TangentLineCurve {
        /// The line.
        line: LineId,
        /// The circle or arc.
        curve: CurveId,
    },
    /// Two circle/arc carriers are tangent.
    TangentCurves {
        /// First curve.
        a: CurveId,
        /// Second curve.
        b: CurveId,
        /// External or internal tangency.
        kind: TangencyKind,
    },
    /// Two curves share a center.
    Concentric {
        /// First curve.
        a: CurveId,
        /// Second curve.
        b: CurveId,
    },
    /// Two lines have equal length.
    EqualLength {
        /// First line.
        a: LineId,
        /// Second line.
        b: LineId,
    },
    /// Two curves have equal radius.
    EqualRadius {
        /// First curve.
        a: CurveId,
        /// Second curve.
        b: CurveId,
    },
    /// `a` and `b` are mirror images about the carrier of `axis`.
    Symmetric {
        /// First point.
        a: PointId,
        /// Second point.
        b: PointId,
        /// Mirror line.
        axis: LineId,
    },
    /// Pins a point at `(x, y)`.
    Fix {
        /// The point.
        point: PointId,
        /// Pinned x.
        x: f64,
        /// Pinned y.
        y: f64,
    },
    /// Euclidean distance between two points (`value > 0`).
    Distance {
        /// First point.
        a: PointId,
        /// Second point.
        b: PointId,
        /// Target distance.
        value: f64,
    },
    /// Unsigned distance from a point to a line's carrier (`value >= 0`).
    DistancePointLine {
        /// The point.
        point: PointId,
        /// The line.
        line: LineId,
        /// Target distance.
        value: f64,
    },
    /// Signed horizontal offset: `b.x - a.x = value`.
    HorizontalDistance {
        /// Reference point.
        a: PointId,
        /// Offset point.
        b: PointId,
        /// Signed target offset.
        value: f64,
    },
    /// Signed vertical offset: `b.y - a.y = value`.
    VerticalDistance {
        /// Reference point.
        a: PointId,
        /// Offset point.
        b: PointId,
        /// Signed target offset.
        value: f64,
    },
    /// Length of a line (`value > 0`).
    Length {
        /// The line.
        line: LineId,
        /// Target length.
        value: f64,
    },
    /// Counter-clockwise angle from direction of `a` to direction of `b`,
    /// in radians (any finite value; taken modulo 2π).
    Angle {
        /// First line.
        a: LineId,
        /// Second line.
        b: LineId,
        /// Target angle in radians.
        value: f64,
    },
    /// Radius of a circle or arc (`value > 0`).
    Radius {
        /// The circle or arc.
        curve: CurveId,
        /// Target radius.
        value: f64,
    },
    /// Diameter of a circle or arc (`value > 0`).
    Diameter {
        /// The circle or arc.
        curve: CurveId,
        /// Target diameter.
        value: f64,
    },
}

/// The admissible range of a dimension value.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ValueRange {
    /// Any finite value.
    Finite,
    /// Finite and `>= 0`.
    NonNegative,
    /// Finite and `> 0`.
    Positive,
}

impl ValueRange {
    pub(crate) fn admits(self, value: f64) -> bool {
        value.is_finite()
            && match self {
                Self::Finite => true,
                Self::NonNegative => value >= 0.0,
                Self::Positive => value > 0.0,
            }
    }
}

impl Constraint {
    /// The dimension value of a dimensional constraint, `None` otherwise.
    pub fn dimension(&self) -> Option<f64> {
        match *self {
            Self::Distance { value, .. }
            | Self::DistancePointLine { value, .. }
            | Self::HorizontalDistance { value, .. }
            | Self::VerticalDistance { value, .. }
            | Self::Length { value, .. }
            | Self::Angle { value, .. }
            | Self::Radius { value, .. }
            | Self::Diameter { value, .. } => Some(value),
            _ => None,
        }
    }

    /// Whether this is a dimensional constraint.
    pub fn is_dimensional(&self) -> bool {
        self.dimension().is_some()
    }

    /// Admissible range for this constraint's dimension, if dimensional.
    pub(crate) fn value_range(&self) -> Option<ValueRange> {
        match self {
            Self::Distance { .. } | Self::Length { .. } => Some(ValueRange::Positive),
            Self::Radius { .. } | Self::Diameter { .. } => Some(ValueRange::Positive),
            Self::DistancePointLine { .. } => Some(ValueRange::NonNegative),
            Self::HorizontalDistance { .. }
            | Self::VerticalDistance { .. }
            | Self::Angle { .. } => Some(ValueRange::Finite),
            _ => None,
        }
    }

    /// Returns a copy with the dimension replaced (`None` if not dimensional).
    pub(crate) fn with_dimension(&self, new: f64) -> Option<Self> {
        let mut out = *self;
        match &mut out {
            Self::Distance { value, .. }
            | Self::DistancePointLine { value, .. }
            | Self::HorizontalDistance { value, .. }
            | Self::VerticalDistance { value, .. }
            | Self::Length { value, .. }
            | Self::Angle { value, .. }
            | Self::Radius { value, .. }
            | Self::Diameter { value, .. } => *value = new,
            _ => return None,
        }
        Some(out)
    }

    /// Whether the dimension is a length (used for the solver's scale).
    pub(crate) fn length_dimension(&self) -> Option<f64> {
        match *self {
            Self::Angle { .. } => None,
            _ => self.dimension().map(f64::abs),
        }
    }

    /// Every entity this constraint references.
    pub(crate) fn references(&self) -> References {
        let mut r = References::default();
        match *self {
            Self::Coincident { a, b }
            | Self::HorizontalPoints { a, b }
            | Self::VerticalPoints { a, b }
            | Self::Distance { a, b, .. }
            | Self::HorizontalDistance { a, b, .. }
            | Self::VerticalDistance { a, b, .. } => r.points = vec![a, b],
            Self::PointOnLine { point, line }
            | Self::Midpoint { point, line }
            | Self::DistancePointLine { point, line, .. } => {
                r.points = vec![point];
                r.lines = vec![line];
            }
            Self::PointOnCurve { point, curve } => {
                r.points = vec![point];
                r.curves = vec![curve];
            }
            Self::Horizontal { line } | Self::Vertical { line } | Self::Length { line, .. } => {
                r.lines = vec![line];
            }
            Self::Parallel { a, b }
            | Self::Perpendicular { a, b }
            | Self::Collinear { a, b }
            | Self::EqualLength { a, b }
            | Self::Angle { a, b, .. } => r.lines = vec![a, b],
            Self::TangentLineCurve { line, curve } => {
                r.lines = vec![line];
                r.curves = vec![curve];
            }
            Self::TangentCurves { a, b, .. }
            | Self::Concentric { a, b }
            | Self::EqualRadius { a, b } => r.curves = vec![a, b],
            Self::Symmetric { a, b, axis } => {
                r.points = vec![a, b];
                r.lines = vec![axis];
            }
            Self::Fix { point, .. } => r.points = vec![point],
            Self::Radius { curve, .. } | Self::Diameter { curve, .. } => r.curves = vec![curve],
        }
        r
    }

    /// Fix coordinates must be finite.
    pub(crate) fn fixed_coordinates_finite(&self) -> bool {
        match *self {
            Self::Fix { x, y, .. } => x.is_finite() && y.is_finite(),
            _ => true,
        }
    }
}

/// Entities referenced by one constraint.
#[derive(Debug, Default)]
pub(crate) struct References {
    pub(crate) points: Vec<PointId>,
    pub(crate) lines: Vec<LineId>,
    pub(crate) curves: Vec<CurveId>,
}
