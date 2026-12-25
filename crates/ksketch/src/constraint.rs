//! Geometric and dimensional constraints (plain data).
//!
//! The residual each constraint contributes is documented in
//! [`crate::residual`]. Dimensional constraints carry an `f64` value that can
//! be changed later with [`crate::Sketch::set_dimension`].

use crate::entity::CurveId;
use crate::id::{ArcId, EllipseId, EllipticArcId, LineId, PointId, SplineId};
use crate::profile::ProfileSource;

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

/// A side of a directed line (start toward end).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum LineSide {
    /// Counter-clockwise of the direction (positive signed distance).
    Left,
    /// Clockwise of the direction (negative signed distance).
    Right,
}

impl LineSide {
    /// `+1` for [`LineSide::Left`], `-1` for [`LineSide::Right`].
    pub(crate) fn sign(self) -> f64 {
        match self {
            Self::Left => 1.0,
            Self::Right => -1.0,
        }
    }
}

/// Constraint kinds beyond [`Constraint`].
///
/// They live in their own enum so that downstream code matching
/// [`Constraint`] exhaustively keeps compiling; they are added with
/// [`crate::Sketch::add_extended_constraint`], share the constraint id space,
/// and are solved, diagnosed, and dimension-edited exactly like
/// [`Constraint`]s. Residuals are documented in [`crate::residual`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ExtendedConstraint {
    /// A point lies on an arc's span: on its carrier circle and within its
    /// counter-clockwise sweep from start to end (endpoints included).
    PointOnArc {
        /// The point.
        point: PointId,
        /// The arc.
        arc: ArcId,
    },
    /// A point lies on a line segment between its endpoints (inclusive).
    PointOnSegment {
        /// The point.
        point: PointId,
        /// The line.
        line: LineId,
    },
    /// Length of an arc: radius times its counter-clockwise sweep in
    /// `(0, 2π]` (`value > 0`).
    ArcLength {
        /// The arc.
        arc: ArcId,
        /// Target length.
        value: f64,
    },
    /// The counter-clockwise angle from `a` to `b` equals the one from `c`
    /// to `d` (directed angles, modulo 2π).
    EqualAngle {
        /// First line of the first angle.
        a: LineId,
        /// Second line of the first angle.
        b: LineId,
        /// First line of the second angle.
        c: LineId,
        /// Second line of the second angle.
        d: LineId,
    },
    /// Signed distance from a point to a line's carrier, positive on the
    /// [`LineSide::Left`] of the line's direction (any finite value).
    SignedDistancePointLine {
        /// The point.
        point: PointId,
        /// The line.
        line: LineId,
        /// Target signed distance.
        value: f64,
    },
    /// `b` is parallel to `a` and its carrier lies at signed distance
    /// `value` to the left of `a`'s direction (any finite value).
    ParallelOffset {
        /// Reference line.
        a: LineId,
        /// Offset line.
        b: LineId,
        /// Signed offset.
        value: f64,
    },
    /// A line's carrier is tangent to a circle or arc carrier, with the
    /// curve's center on the given side of the directed line. Unlike
    /// [`Constraint::TangentLineCurve`] the side is part of the equation, so
    /// it survives dimension changes and large drags.
    TangentLineCurveSided {
        /// The line.
        line: LineId,
        /// The circle or arc.
        curve: CurveId,
        /// Side of the line the curve's center lies on.
        side: LineSide,
    },
    /// Counter-clockwise sweep of an arc in radians (`0 < value < 2π`).
    ArcSweep {
        /// The arc.
        arc: ArcId,
        /// Target sweep in radians.
        value: f64,
    },
    /// Direction of a line, counter-clockwise from the x axis, in radians
    /// (any finite value; taken modulo 2π).
    Direction {
        /// The line.
        line: LineId,
        /// Target angle in radians.
        value: f64,
    },
    /// `r_b - r_a = value` (any finite value): with a shared center, `b` is
    /// `a` offset by `value`.
    RadiusOffset {
        /// Reference circle or arc.
        a: CurveId,
        /// Offset circle or arc.
        b: CurveId,
        /// Signed radius difference.
        value: f64,
    },
    /// `image` is `point` turned about `center` by `value` radians
    /// counter-clockwise (any finite value): one step of a circular pattern
    /// ([`crate::Sketch::space_on_circle`]).
    Rotated {
        /// Center of the turn.
        center: PointId,
        /// Turned point.
        point: PointId,
        /// Its image.
        image: PointId,
        /// Angle in radians.
        value: f64,
    },
    /// `b - a = d - c` as vectors: one step of a linear pattern
    /// ([`crate::Sketch::space_evenly`]).
    EqualOffset {
        /// Start of the first vector.
        a: PointId,
        /// End of the first vector.
        b: PointId,
        /// Start of the second vector.
        c: PointId,
        /// End of the second vector.
        d: PointId,
    },
    /// `point` is halfway between `a` and `b`.
    MidpointOf {
        /// The midpoint.
        point: PointId,
        /// First point.
        a: PointId,
        /// Second point.
        b: PointId,
    },
    /// A point lies on an ellipse.
    PointOnEllipse {
        /// The point.
        point: PointId,
        /// The ellipse.
        ellipse: EllipseId,
    },
    /// A point lies on an elliptical arc's span (endpoints included).
    PointOnEllipticArc {
        /// The point.
        point: PointId,
        /// The elliptical arc.
        arc: EllipticArcId,
    },
    /// A point lies on a spline (endpoints included).
    PointOnSpline {
        /// The point.
        point: PointId,
        /// The spline.
        spline: SplineId,
    },
    /// Length of an ellipse's first semi-axis (`value > 0`).
    SemiAxis {
        /// The ellipse.
        ellipse: EllipseId,
        /// Target length of `vertex - center`.
        value: f64,
    },
    /// Length of an ellipse's second semi-axis (`value > 0`).
    MinorSemiAxis {
        /// The ellipse.
        ellipse: EllipseId,
        /// Target length.
        value: f64,
    },
    /// A line's carrier is tangent to an ellipse.
    TangentLineEllipse {
        /// The line.
        line: LineId,
        /// The ellipse.
        ellipse: EllipseId,
    },
    /// Two curves of any kind are tangent at a point that other constraints
    /// (shared ends, point-on-curve) keep on both. Where the point is an end
    /// of both, the second curve continues the first (a smooth join, never a
    /// cusp). On a spline the point must be one of its ends.
    TangentAt {
        /// The contact point.
        point: PointId,
        /// First curve.
        a: ProfileSource,
        /// Second curve.
        b: ProfileSource,
    },
    /// Two curves have equal curvature at a point where they are tangent
    /// ([`ExtendedConstraint::TangentAt`]): together, a curvature-continuous
    /// join.
    CurvatureAt {
        /// The contact point.
        point: PointId,
        /// First curve.
        a: ProfileSource,
        /// Second curve.
        b: ProfileSource,
    },
}

/// Any constraint: a [`Constraint`] or an [`ExtendedConstraint`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum AnyConstraint {
    /// A base constraint kind.
    Base(Constraint),
    /// An extended constraint kind.
    Extended(ExtendedConstraint),
}

impl From<Constraint> for AnyConstraint {
    fn from(c: Constraint) -> Self {
        Self::Base(c)
    }
}

impl From<ExtendedConstraint> for AnyConstraint {
    fn from(c: ExtendedConstraint) -> Self {
        Self::Extended(c)
    }
}

impl ExtendedConstraint {
    /// The dimension value of a dimensional constraint, `None` otherwise.
    pub fn dimension(&self) -> Option<f64> {
        match *self {
            Self::ArcLength { value, .. }
            | Self::SignedDistancePointLine { value, .. }
            | Self::ParallelOffset { value, .. }
            | Self::ArcSweep { value, .. }
            | Self::Direction { value, .. }
            | Self::RadiusOffset { value, .. }
            | Self::Rotated { value, .. }
            | Self::SemiAxis { value, .. }
            | Self::MinorSemiAxis { value, .. } => Some(value),
            _ => None,
        }
    }

    fn value_range(&self) -> Option<ValueRange> {
        match self {
            Self::ArcLength { .. } | Self::SemiAxis { .. } | Self::MinorSemiAxis { .. } => {
                Some(ValueRange::Positive)
            }
            Self::ArcSweep { .. } => Some(ValueRange::Turn),
            Self::SignedDistancePointLine { .. }
            | Self::ParallelOffset { .. }
            | Self::Direction { .. }
            | Self::RadiusOffset { .. }
            | Self::Rotated { .. } => Some(ValueRange::Finite),
            _ => None,
        }
    }

    fn with_dimension(&self, new: f64) -> Option<Self> {
        let mut out = *self;
        match &mut out {
            Self::ArcLength { value, .. }
            | Self::SignedDistancePointLine { value, .. }
            | Self::ParallelOffset { value, .. }
            | Self::ArcSweep { value, .. }
            | Self::Direction { value, .. }
            | Self::RadiusOffset { value, .. }
            | Self::Rotated { value, .. }
            | Self::SemiAxis { value, .. }
            | Self::MinorSemiAxis { value, .. } => *value = new,
            _ => return None,
        }
        Some(out)
    }

    fn references(&self) -> References {
        let mut r = References::default();
        match *self {
            Self::PointOnArc { point, arc } => {
                r.points = vec![point];
                r.curves = vec![CurveId::Arc(arc)];
            }
            Self::PointOnSegment { point, line }
            | Self::SignedDistancePointLine { point, line, .. } => {
                r.points = vec![point];
                r.lines = vec![line];
            }
            Self::ArcLength { arc, .. } => r.curves = vec![CurveId::Arc(arc)],
            Self::EqualAngle { a, b, c, d } => r.lines = vec![a, b, c, d],
            Self::ParallelOffset { a, b, .. } => r.lines = vec![a, b],
            Self::TangentLineCurveSided { line, curve, .. } => {
                r.lines = vec![line];
                r.curves = vec![curve];
            }
            Self::ArcSweep { arc, .. } => r.curves = vec![CurveId::Arc(arc)],
            Self::Direction { line, .. } => r.lines = vec![line],
            Self::RadiusOffset { a, b, .. } => r.curves = vec![a, b],
            Self::Rotated {
                center,
                point,
                image,
                ..
            } => r.points = vec![center, point, image],
            Self::EqualOffset { a, b, c, d } => r.points = vec![a, b, c, d],
            Self::MidpointOf { point, a, b } => r.points = vec![point, a, b],
            Self::PointOnEllipse { point, ellipse } => {
                r.points = vec![point];
                r.ellipses = vec![ellipse];
            }
            Self::PointOnEllipticArc { point, arc } => {
                r.points = vec![point];
                r.elliptic_arcs = vec![arc];
            }
            Self::PointOnSpline { point, spline } => {
                r.points = vec![point];
                r.splines = vec![spline];
            }
            Self::SemiAxis { ellipse, .. } | Self::MinorSemiAxis { ellipse, .. } => {
                r.ellipses = vec![ellipse];
            }
            Self::TangentLineEllipse { line, ellipse } => {
                r.lines = vec![line];
                r.ellipses = vec![ellipse];
            }
            Self::TangentAt { point, a, b } | Self::CurvatureAt { point, a, b } => {
                r.points = vec![point];
                r.add(a);
                r.add(b);
            }
        }
        r
    }

    /// Whether the dimension is a length (else an angle).
    fn is_length(&self) -> bool {
        !matches!(
            self,
            Self::ArcSweep { .. } | Self::Direction { .. } | Self::Rotated { .. }
        )
    }
}

impl AnyConstraint {
    /// The dimension value of a dimensional constraint, `None` otherwise.
    pub fn dimension(&self) -> Option<f64> {
        match self {
            Self::Base(c) => c.dimension(),
            Self::Extended(c) => c.dimension(),
        }
    }

    pub(crate) fn value_range(&self) -> Option<ValueRange> {
        match self {
            Self::Base(c) => c.value_range(),
            Self::Extended(c) => c.value_range(),
        }
    }

    pub(crate) fn with_dimension(&self, new: f64) -> Option<Self> {
        match self {
            Self::Base(c) => c.with_dimension(new).map(Self::Base),
            Self::Extended(c) => c.with_dimension(new).map(Self::Extended),
        }
    }

    /// Whether the dimension is a length (used for the solver's scale).
    pub(crate) fn length_dimension(&self) -> Option<f64> {
        match self {
            Self::Base(c) => c.length_dimension(),
            Self::Extended(c) => c.dimension().filter(|_| c.is_length()).map(f64::abs),
        }
    }

    pub(crate) fn references(&self) -> References {
        match self {
            Self::Base(c) => c.references(),
            Self::Extended(c) => c.references(),
        }
    }

    pub(crate) fn fixed_coordinates_finite(&self) -> bool {
        match self {
            Self::Base(c) => c.fixed_coordinates_finite(),
            Self::Extended(_) => true,
        }
    }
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
    /// Strictly between 0 and 2π.
    Turn,
}

impl ValueRange {
    pub(crate) fn admits(self, value: f64) -> bool {
        value.is_finite()
            && match self {
                Self::Finite => true,
                Self::NonNegative => value >= 0.0,
                Self::Positive => value > 0.0,
                Self::Turn => value > 0.0 && value < 2.0 * core::f64::consts::PI,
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
    pub(crate) ellipses: Vec<EllipseId>,
    pub(crate) elliptic_arcs: Vec<EllipticArcId>,
    pub(crate) splines: Vec<SplineId>,
}

impl References {
    fn add(&mut self, source: ProfileSource) {
        match source {
            ProfileSource::Line(id) => self.lines.push(id),
            ProfileSource::Arc(id) => self.curves.push(CurveId::Arc(id)),
            ProfileSource::Circle(id) => self.curves.push(CurveId::Circle(id)),
            ProfileSource::Ellipse(id) => self.ellipses.push(id),
            ProfileSource::EllipticArc(id) => self.elliptic_arcs.push(id),
            ProfileSource::Spline(id) => self.splines.push(id),
        }
    }
}
