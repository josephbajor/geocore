//! Profiles with ellipses and splines, and their validation.
//!
//! Every segment becomes a [`Part`]: a carrier in profile coordinates (the
//! plane `z = 0`), a parameter range and a direction of travel. All
//! decisions are made on enclosures of the carriers over subintervals: parts
//! that share no joint are certified farther apart than the guard band
//! ([`EPS_OFF`]); at a joint, the parts are certified to leave it into
//! opposite half-planes, which excludes a second meeting nearby, and are
//! kept apart elsewhere; a spline is certified simple; the orientation of a
//! loop is the sign of its enclosed area. Undecided cases are refused.

use std::sync::Arc as Shared;

use core::f64::consts::TAU;

use kcore::math::{atan2, sincos};
use kcore::predicates::{Orientation, orient2d};
use kcore::tolerance::LINEAR_RESOLUTION;
use kgeom::curve::{Circle, Ellipse, Line};
use kgeom::frame::Frame;
use kgeom::nurbs::{NurbsCurve, interpolate};
use kgeom::vec::{Point2, Point3, Vec2, Vec3};

use super::{BuildError, Profile, ProfileSegment};
use crate::brep::BrepCurve;
use crate::freeform::arc::Arc;
use crate::freeform::quad2::Step;
use crate::freeform::{FreeformError, SplineCurve, make};
use crate::numeric::EPS_OFF;
use crate::ssi::num::Iv;

/// Points one interpolating segment may take: the open interpolation solves
/// a dense system.
const MAX_THROUGH: usize = 512;

/// One segment of a closed profile loop, starting where the previous
/// segment (cyclically, the last one) ends. The closed kinds must be the
/// only segment of their loop.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CurveSegment {
    /// Straight segment to `to`.
    Line {
        /// End point in profile coordinates.
        to: Point2,
    },
    /// Circular arc about `center` from the previous point to `to`.
    Arc {
        /// End point; must be at the start point's distance from `center`.
        to: Point2,
        /// Arc center.
        center: Point2,
        /// Counter-clockwise (positive) traversal in profile coordinates.
        ccw: bool,
    },
    /// Arc of an ellipse from the previous point to `to`.
    EllipticArc {
        /// End point; must lie on the ellipse, like the start point.
        to: Point2,
        /// Center.
        center: Point2,
        /// Major half axis.
        major: Vec2,
        /// Minor over major half axis, in `(0, 1]`.
        ratio: f64,
        /// Counter-clockwise traversal.
        ccw: bool,
    },
    /// Interpolating spline from the previous point through every listed
    /// point, ending at the last one.
    Through {
        /// Points after the start.
        points: Vec<Point2>,
        /// Degree, at most the number of points.
        degree: usize,
    },
    /// Spline in control-point form from the previous point.
    Control {
        /// Degree.
        degree: usize,
        /// Clamped knots of all control points, the start included.
        knots: Vec<f64>,
        /// Control points after the start; the last is the end.
        points: Vec<Point2>,
        /// Positive weights of all control points, the start included;
        /// `None` for a polynomial spline.
        weights: Option<Vec<f64>>,
    },
    /// A whole circle.
    Circle {
        /// Center.
        center: Point2,
        /// Radius.
        radius: f64,
    },
    /// A whole ellipse.
    Ellipse {
        /// Center.
        center: Point2,
        /// Major half axis.
        major: Vec2,
        /// Minor over major half axis, in `(0, 1]`.
        ratio: f64,
    },
    /// Closed cubic spline with continuous curvature through the points, in
    /// order and back to the first (which is not repeated).
    ClosedThrough {
        /// At least three points.
        points: Vec<Point2>,
    },
    /// Closed spline in control-point form; first and last control point
    /// are equal, and the tangents there agree.
    ClosedControl {
        /// Degree.
        degree: usize,
        /// Clamped knots.
        knots: Vec<f64>,
        /// All control points.
        points: Vec<Point2>,
        /// Positive weights; `None` for a polynomial spline.
        weights: Option<Vec<f64>>,
    },
}

/// A planar region bounded by [`CurveSegment`]s: one outer loop and holes.
/// Orientation is normalized during validation.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct CurveProfile {
    /// Outer boundary.
    pub outer: Vec<CurveSegment>,
    /// Hole boundaries, each strictly inside the outer one and disjoint.
    pub holes: Vec<Vec<CurveSegment>>,
}

impl From<&Profile> for CurveProfile {
    fn from(profile: &Profile) -> Self {
        let convert = |segments: &Vec<ProfileSegment>| {
            segments
                .iter()
                .map(|segment| match *segment {
                    ProfileSegment::Line { to } => CurveSegment::Line { to },
                    ProfileSegment::Arc { to, center, ccw } => {
                        CurveSegment::Arc { to, center, ccw }
                    }
                    ProfileSegment::Circle { center, radius } => {
                        CurveSegment::Circle { center, radius }
                    }
                })
                .collect()
        };
        CurveProfile {
            outer: convert(&profile.outer),
            holes: profile.holes.iter().map(convert).collect(),
        }
    }
}

/// What a part's carrier is.
#[derive(Debug, Clone)]
pub(super) enum Shape {
    /// A line.
    Line(Line),
    /// A circle, counter-clockwise from the profile's `x`.
    Circle(Circle),
    /// An ellipse, counter-clockwise from its major axis.
    Ellipse(Ellipse),
    /// A spline.
    Spline(Shared<SplineCurve>),
}

/// A validated segment in profile coordinates.
#[derive(Debug, Clone)]
pub(super) struct Part {
    pub(super) shape: Shape,
    pub(super) range: (f64, f64),
    /// Whether the loop runs along increasing parameters.
    pub(super) forward: bool,
    /// Start and end in the loop's direction; `None` for a closed curve.
    pub(super) ends: Option<(Point2, Point2)>,
    arc: Arc,
}

pub(super) fn lift(p: Point2) -> Point3 {
    Point3::new(p.x, p.y, 0.0)
}

impl Part {
    fn new(shape: Shape, range: (f64, f64), forward: bool, ends: Option<(Point2, Point2)>) -> Part {
        let conic = |f: &Frame, a: f64, b: f64| Arc::Conic {
            o: f.origin(),
            x: f.x() * a,
            y: f.y() * b,
        };
        let arc = match &shape {
            Shape::Line(l) => Arc::Line {
                o: l.origin(),
                d: l.dir(),
            },
            Shape::Circle(c) => conic(c.frame(), c.radius(), c.radius()),
            Shape::Ellipse(e) => conic(e.frame(), e.major_radius(), e.minor_radius()),
            Shape::Spline(s) => Arc::Spline(s.clone()),
        };
        Part {
            shape,
            range,
            forward,
            ends,
            arc,
        }
    }

    /// The carrier, unless it is a spline.
    pub(super) fn analytic(&self) -> Option<BrepCurve> {
        Some(match &self.shape {
            Shape::Line(l) => BrepCurve::Line(*l),
            Shape::Circle(c) => BrepCurve::Circle(*c),
            Shape::Ellipse(e) => BrepCurve::Ellipse(*e),
            Shape::Spline(_) => return None,
        })
    }

    /// The part as a spline over its range.
    pub(super) fn spline(&self) -> Result<Shared<SplineCurve>, FreeformError> {
        match (&self.shape, &self.arc) {
            (Shape::Spline(s), _) => Ok(s.clone()),
            (_, Arc::Conic { o, x, y }) => make::conic(*o, *x, *y, self.range).map(Shared::new),
            _ => {
                let (a, b) = (self.arc.eval(self.range.0), self.arc.eval(self.range.1));
                make::segment(a, b).map(Shared::new)
            }
        }
    }

    /// The path through profile coordinates.
    pub(super) fn arc(&self) -> &Arc {
        &self.arc
    }

    fn reversed(mut self) -> Part {
        self.forward = !self.forward;
        self.ends = self.ends.map(|(a, b)| (b, a));
        self
    }

    fn step(&self) -> Step {
        Step {
            arc: self.arc.clone(),
            range: self.range,
            forward: self.forward,
        }
    }

    /// Part of the range, `share` of it, next to the end (or the start) in
    /// the loop's direction, and what is left.
    fn split(range: (f64, f64), high: bool, share: f64) -> ((f64, f64), Option<(f64, f64)>) {
        let (lo, hi) = range;
        if share >= 1.0 {
            return (range, None);
        }
        if high {
            let cut = hi - (hi - lo) * share;
            ((cut, hi), Some((lo, cut)))
        } else {
            let cut = lo + (hi - lo) * share;
            ((lo, cut), Some((cut, hi)))
        }
    }
}

/// A validated loop.
#[derive(Debug, Clone)]
pub(super) struct Loop {
    /// Parts in normalized order.
    pub(super) parts: Vec<Part>,
    /// Whether that order reverses the caller's.
    pub(super) reversed: bool,
}

/// Validate a profile: the outer loop counter-clockwise first, then the
/// holes clockwise; all reversed when seen from behind (`mirrored`).
pub(super) fn loops(profile: &CurveProfile, mirrored: bool) -> Result<Vec<Loop>, BuildError> {
    let mut loops: Vec<Loop> = Vec::with_capacity(1 + profile.holes.len());
    for (loop_index, raw) in core::iter::once(&profile.outer)
        .chain(&profile.holes)
        .enumerate()
    {
        let parts = parse(raw, loop_index)?;
        check_simple(&parts, loop_index)?;
        let steps = vec![parts.iter().map(Part::step).collect()];
        let area = crate::measure::freeform::plane_area(&steps)
            .map_err(|_| BuildError::DegenerateLoop { loop_index })?;
        if area.has_zero() || !area.is_finite() {
            return Err(BuildError::DegenerateLoop { loop_index });
        }
        let ccw = area.lo() > 0.0;
        let reversed = ccw != ((loop_index == 0) != mirrored);
        let parts = if reversed {
            parts.into_iter().rev().map(Part::reversed).collect()
        } else {
            parts
        };
        loops.push(Loop { parts, reversed });
    }
    for first in 0..loops.len() {
        for second in first + 1..loops.len() {
            let clear = loops[first].parts.iter().all(|s| {
                loops[second]
                    .parts
                    .iter()
                    .all(|t| apart((&s.arc, s.range), (&t.arc, t.range)))
            });
            if !clear {
                return Err(BuildError::LoopsIntersect {
                    first_loop: first,
                    second_loop: second,
                });
            }
        }
    }
    for hole in 1..loops.len() {
        if !encloses(&loops, 0, hole)? {
            return Err(BuildError::HoleOutsideOuter { hole: hole - 1 });
        }
        for other in hole + 1..loops.len() {
            if encloses(&loops, other, hole)? || encloses(&loops, hole, other)? {
                return Err(BuildError::NestedHoles {
                    first: hole - 1,
                    second: other - 1,
                });
            }
        }
    }
    Ok(loops)
}

/// Whether loop `inside`, certified apart from loop `outside`, is in it.
fn encloses(loops: &[Loop], outside: usize, inside: usize) -> Result<bool, BuildError> {
    let undecided = BuildError::UndecidedNesting {
        first_loop: outside,
        second_loop: inside,
    };
    let part = loops[inside].parts.first().ok_or(undecided)?;
    let p = part.arc.eval(part.range.0);
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let mut total = 0.0;
    for part in &loops[outside].parts {
        let (turn, _) = part.arc.turning(part.range, p, x, y).ok_or(undecided)?;
        total += if part.forward { turn } else { -turn };
    }
    Ok((total / TAU).round() != 0.0)
}

fn finite(p: Point2) -> bool {
    p.x.is_finite() && p.y.is_finite()
}

fn end_of(segment: &CurveSegment) -> Option<Point2> {
    match segment {
        CurveSegment::Line { to }
        | CurveSegment::Arc { to, .. }
        | CurveSegment::EllipticArc { to, .. } => Some(*to),
        CurveSegment::Through { points, .. } | CurveSegment::Control { points, .. } => {
            points.last().copied()
        }
        _ => None,
    }
}

/// Parts of a loop in the caller's order.
fn parse(raw: &[CurveSegment], loop_index: usize) -> Result<Vec<Part>, BuildError> {
    if raw.is_empty() {
        return Err(BuildError::EmptyLoop { loop_index });
    }
    let whole = |s: &CurveSegment| {
        matches!(
            s,
            CurveSegment::Circle { .. }
                | CurveSegment::Ellipse { .. }
                | CurveSegment::ClosedThrough { .. }
                | CurveSegment::ClosedControl { .. }
        )
    };
    if let Some(segment) = raw.iter().position(whole) {
        return match raw {
            [alone] => closed_part(alone, loop_index).map(|part| vec![part]),
            _ => Err(BuildError::CircleNotAlone {
                loop_index,
                segment,
            }),
        };
    }
    if raw.len() < 2 {
        return Err(BuildError::TooFewSegments { loop_index });
    }
    let end = |segment: usize| {
        end_of(&raw[segment]).ok_or(BuildError::DegenerateSegment {
            loop_index,
            segment,
        })
    };
    let mut from = end(raw.len() - 1)?;
    let mut parts = Vec::with_capacity(raw.len());
    for (segment, item) in raw.iter().enumerate() {
        parts.push(open_part(item, from, loop_index, segment)?);
        from = end(segment)?;
    }
    Ok(parts)
}

/// Placement of an ellipse, its half axes and their vectors.
fn ellipse(center: Point2, major: Vec2, ratio: f64) -> Option<Ellipse> {
    let long = major.norm();
    let short = long * ratio;
    if !(finite(center) && long.is_finite() && ratio <= 1.0 && short > LINEAR_RESOLUTION) {
        return None;
    }
    let frame = Frame::new(lift(center), Vec3::new(0.0, 0.0, 1.0), lift(major)).ok()?;
    Ellipse::new(frame, long, short).ok()
}

fn circle(center: Point2, radius: f64) -> Option<Circle> {
    if !(finite(center) && radius.is_finite() && radius > LINEAR_RESOLUTION) {
        return None;
    }
    let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    Circle::new(Frame::new(lift(center), z, x).ok()?, radius).ok()
}

fn control(
    degree: usize,
    knots: &[f64],
    points: Vec<Point3>,
    weights: Option<&Vec<f64>>,
) -> Result<SplineCurve, FreeformError> {
    NurbsCurve::new(degree, knots.to_vec(), points, weights.cloned())
        .map_err(|_| FreeformError::Invalid("spline data"))
        .and_then(SplineCurve::new)
}

fn closed_part(item: &CurveSegment, loop_index: usize) -> Result<Part, BuildError> {
    let segment = 0;
    let degenerate = BuildError::DegenerateSegment {
        loop_index,
        segment,
    };
    let spline = match item {
        CurveSegment::Circle { center, radius } => {
            let circle = circle(*center, *radius).ok_or(degenerate)?;
            return Ok(Part::new(Shape::Circle(circle), (0.0, TAU), true, None));
        }
        CurveSegment::Ellipse {
            center,
            major,
            ratio,
        } => {
            let ellipse = ellipse(*center, *major, *ratio).ok_or(degenerate)?;
            return Ok(Part::new(Shape::Ellipse(ellipse), (0.0, TAU), true, None));
        }
        CurveSegment::ClosedThrough { points } => closed_through(points),
        CurveSegment::ClosedControl {
            degree,
            knots,
            points,
            weights,
        } => control(
            *degree,
            knots,
            points.iter().map(|&p| lift(p)).collect(),
            weights.as_ref(),
        ),
        _ => return Err(BuildError::TooFewSegments { loop_index }),
    }
    .map_err(|reason| BuildError::Spline {
        loop_index,
        segment,
        reason,
    })?;
    if spline.period().is_none() {
        return Err(BuildError::OpenSpline {
            loop_index,
            segment,
        });
    }
    let range = spline.domain();
    Ok(Part::new(
        Shape::Spline(Shared::new(spline)),
        range,
        true,
        None,
    ))
}

fn open_part(
    item: &CurveSegment,
    from: Point2,
    loop_index: usize,
    segment: usize,
) -> Result<Part, BuildError> {
    let degenerate = BuildError::DegenerateSegment {
        loop_index,
        segment,
    };
    let to = end_of(item).ok_or(degenerate)?;
    if !finite(from) || !finite(to) {
        return Err(BuildError::NonFinite {
            loop_index,
            segment,
        });
    }
    if (to - from).norm() <= LINEAR_RESOLUTION {
        return Err(degenerate);
    }
    let ends = Some((from, to));
    // An arc between two points of a conic with half axes `x` and `y`.
    let turn = |center: Point2, x: Vec3, y: Vec3, ccw: bool| {
        let angle = |p: Point2| {
            let d = lift(p - center);
            atan2(d.dot(y) / y.norm_sq(), d.dot(x) / x.norm_sq())
        };
        let on = |p: Point2| {
            let (sin, cos) = sincos(angle(p));
            (lift(p - center) - x * cos - y * sin).norm() <= 0.25 * LINEAR_RESOLUTION
        };
        if !on(from) || !on(to) {
            return Err(BuildError::ArcRadiusMismatch {
                loop_index,
                segment,
            });
        }
        let (a, b) = if ccw { (from, to) } else { (to, from) };
        let lo = angle(a).rem_euclid(TAU);
        let sweep = (angle(b) - lo).rem_euclid(TAU);
        if sweep > 0.0 && lo < TAU {
            Ok((lo, lo + sweep))
        } else {
            Err(degenerate)
        }
    };
    let spline = match item {
        CurveSegment::Line { .. } => {
            let (a, b) = (lift(from), lift(to));
            let line = Line::new(a, b - a).map_err(|_| degenerate)?;
            let range = (0.0, (b - a).norm());
            return Ok(Part::new(Shape::Line(line), range, true, ends));
        }
        CurveSegment::Arc { center, ccw, .. } => {
            let circle = circle(*center, (from - *center).norm()).ok_or(degenerate)?;
            let (f, r) = (circle.frame(), circle.radius());
            let range = turn(*center, f.x() * r, f.y() * r, *ccw)?;
            return Ok(Part::new(Shape::Circle(circle), range, *ccw, ends));
        }
        CurveSegment::EllipticArc {
            center,
            major,
            ratio,
            ccw,
            ..
        } => {
            let e = ellipse(*center, *major, *ratio).ok_or(degenerate)?;
            let f = e.frame();
            let (x, y) = (f.x() * e.major_radius(), f.y() * e.minor_radius());
            let range = turn(*center, x, y, *ccw)?;
            return Ok(Part::new(Shape::Ellipse(e), range, *ccw, ends));
        }
        CurveSegment::Through { points, degree } => {
            if points.len() >= MAX_THROUGH {
                Err(FreeformError::Limit("points of an interpolating spline"))
            } else if !points.iter().all(|&p| finite(p)) {
                Err(FreeformError::Invalid("point of an interpolating spline"))
            } else {
                let all: Vec<Point3> = core::iter::once(from)
                    .chain(points.iter().copied())
                    .map(lift)
                    .collect();
                interpolate(&all, *degree)
                    .map_err(|_| FreeformError::Invalid("interpolation data"))
                    .and_then(SplineCurve::new)
            }
        }
        CurveSegment::Control {
            degree,
            knots,
            points,
            weights,
        } => {
            let all = core::iter::once(from)
                .chain(points.iter().copied())
                .map(lift)
                .collect();
            control(*degree, knots, all, weights.as_ref())
        }
        _ => {
            return Err(BuildError::CircleNotAlone {
                loop_index,
                segment,
            });
        }
    }
    .map_err(|reason| BuildError::Spline {
        loop_index,
        segment,
        reason,
    })?;
    let range = spline.domain();
    Ok(Part::new(
        Shape::Spline(Shared::new(spline)),
        range,
        true,
        ends,
    ))
}

/// The closed cubic spline with continuous second derivative through
/// `points`, chord-length parametrized, as Bézier pieces.
fn closed_through(points: &[Point2]) -> Result<SplineCurve, FreeformError> {
    let n = points.len();
    if n < 3 {
        return Err(FreeformError::Invalid(
            "closed interpolation needs three points",
        ));
    }
    let next = |i: usize| (i + 1) % n;
    let before = |i: usize| (i + n - 1) % n;
    let h: Vec<f64> = (0..n)
        .map(|i| (points[next(i)] - points[i]).norm())
        .collect();
    if !h.iter().all(|h| h.is_finite() && *h > LINEAR_RESOLUTION) {
        return Err(FreeformError::Invalid(
            "interpolation points must be finite and distinct in sequence",
        ));
    }
    // h_i m_{i−1} + 2 (h_{i−1} + h_i) m_i + h_{i−1} m_{i+1} = r_i: rows are
    // dominant by a factor two, so each sweep at least halves the error.
    let secant = |i: usize| (points[next(i)] - points[i]) * (1.0 / h[i]);
    let right: Vec<Vec2> = (0..n)
        .map(|i| (secant(before(i)) * h[i] + secant(i) * h[before(i)]) * 3.0)
        .collect();
    let mut m: Vec<Vec2> = (0..n).map(secant).collect();
    for _ in 0..64 {
        for i in 0..n {
            let (a, b) = (h[before(i)], h[i]);
            m[i] = (right[i] - m[before(i)] * b - m[next(i)] * a) * (0.5 / (a + b));
        }
    }
    let mut knots = vec![0.0; 4];
    let mut controls = vec![lift(points[0])];
    let mut t = 0.0;
    for i in 0..n {
        t += h[i];
        let third = h[i] / 3.0;
        controls.extend([
            lift(points[i] + m[i] * third),
            lift(points[next(i)] - m[next(i)] * third),
            lift(points[next(i)]),
        ]);
        knots.extend([t; 3]);
    }
    knots.push(t);
    control(3, &knots, controls, None)
}

/// Loops are simple: parts are simple and meet at their joints only.
fn check_simple(parts: &[Part], loop_index: usize) -> Result<(), BuildError> {
    let crossing = |first: usize, second: usize| BuildError::SelfIntersection {
        loop_index,
        first,
        second,
    };
    for (index, part) in parts.iter().enumerate() {
        if let Shape::Spline(s) = &part.shape
            && !s.is_simple(part.range)
        {
            return Err(crossing(index, index));
        }
    }
    let count = parts.len();
    for first in 0..count {
        for second in first + 1..count {
            let (s, t) = (&parts[first], &parts[second]);
            let forward = second == first + 1;
            let wrap = first == 0 && second == count - 1;
            if (forward || wrap) && one_carrier(s, t) {
                return Err(BuildError::CollinearJoin {
                    loop_index,
                    segment: second,
                });
            }
            let simple = match (forward, wrap) {
                (true, true) => joined(s, t, &[true, false]),
                (true, false) => joined(s, t, &[true]),
                (false, true) => joined(s, t, &[false]),
                (false, false) => apart((&s.arc, s.range), (&t.arc, t.range)),
            };
            if !simple {
                return Err(crossing(first, second));
            }
        }
    }
    Ok(())
}

/// Lines or circular arcs that continue each other.
fn one_carrier(s: &Part, t: &Part) -> bool {
    match (&s.shape, &t.shape, s.ends, t.ends) {
        (Shape::Line(_), Shape::Line(_), Some((a, b)), Some((c, d))) => {
            let far = if c == b { d } else { c };
            orient2d([a.x, a.y], [b.x, b.y], [far.x, far.y]) == Orientation::Zero
        }
        (Shape::Circle(c), Shape::Circle(d), ..) => {
            (c.frame().origin() - d.frame().origin()).norm() <= LINEAR_RESOLUTION
                && (c.radius() - d.radius()).abs() <= LINEAR_RESOLUTION
        }
        _ => false,
    }
}

/// Whether two parts are certified to meet only at joints: `true` in
/// `joints` for the end of `s` on the start of `t`, `false` for the start
/// of `s` on the end of `t`.
fn joined(s: &Part, t: &Part, joints: &[bool]) -> bool {
    let largest = if joints.len() == 1 { 1.0 } else { 0.5 };
    let mut windows = Vec::new();
    let (mut rest_s, mut rest_t) = (Some(s.range), Some(t.range));
    for &forward in joints {
        // Whether each part has the joint at the upper end of its range.
        let (high_s, high_t) = (s.forward == forward, t.forward != forward);
        let mut share = largest;
        let found = loop {
            let (a, _) = Part::split(s.range, high_s, share);
            let (b, _) = Part::split(t.range, high_t, share);
            if leave_apart((&s.arc, a, high_s), (&t.arc, b, high_t)) {
                break Some((a, b));
            }
            share *= 0.5;
            if share < 1e-7 {
                break None;
            }
        };
        let Some(pair) = found else {
            return false;
        };
        let without = |rest: Option<(f64, f64)>, taken: (f64, f64)| {
            rest.and_then(|(lo, hi)| {
                let (lo, hi) = if taken.0 <= lo {
                    (taken.1, hi)
                } else {
                    (lo, taken.0)
                };
                (lo < hi).then_some((lo, hi))
            })
        };
        rest_s = without(rest_s, pair.0);
        rest_t = without(rest_t, pair.1);
        windows.push(pair);
    }
    let clear = |a: Option<(f64, f64)>, b: Option<(f64, f64)>| match (a, b) {
        (Some(a), Some(b)) => apart((&s.arc, a), (&t.arc, b)),
        _ => true,
    };
    clear(rest_s, rest_t)
        && windows.iter().enumerate().all(|(i, (a, b))| {
            clear(Some(*a), rest_t)
                && clear(rest_s, Some(*b))
                && windows
                    .iter()
                    .enumerate()
                    .all(|(j, (_, other))| i == j || clear(Some(*a), Some(*other)))
        })
}

/// Whether two pieces that share an end leave it into opposite open
/// half-planes, so that they have no other point in common.
fn leave_apart(s: (&Arc, (f64, f64), bool), t: (&Arc, (f64, f64), bool)) -> bool {
    let away = |(arc, range, high): (&Arc, (f64, f64), bool)| -> [Iv; 2] {
        let mut hull: Option<[Iv; 2]> = None;
        for span in arc.spans(range) {
            let d = arc.over(&span, Iv::new(span.lo, span.hi))[1];
            let d = [0, 1].map(|k| if high { -d[k] } else { d[k] });
            hull = Some(hull.map_or(d, |h| [0, 1].map(|k| h[k].hull(d[k]))));
        }
        hull.unwrap_or([Iv::WHOLE; 2])
    };
    let (a, b) = (away(s), away(t));
    let unit = |d: &[Iv; 2]| {
        let d = Vec2::new(d[0].mid(), d[1].mid());
        let length = d.norm();
        (length > 0.0 && length.is_finite()).then(|| d * (1.0 / length))
    };
    let (Some(u), Some(v)) = (unit(&a), unit(&b)) else {
        return false;
    };
    let n = u - v;
    let along = |d: &[Iv; 2]| d[0] * Iv::pt(n.x) + d[1] * Iv::pt(n.y);
    along(&a).lo() > 0.0 && along(&b).hi() < 0.0
}

/// Whether a closed outline and its translate are certified farther apart
/// than the guard band. Neither can hold the other, so their insides are
/// disjoint then.
pub(super) fn shifted_apart(parts: &[Part], shift: Vec2) -> bool {
    parts
        .iter()
        .all(|s| (parts.iter()).all(|t| apart_by((&s.arc, s.range), (&t.arc, t.range), shift)))
}

/// Whether two paths are certified farther apart than the guard band.
fn apart(s: (&Arc, (f64, f64)), t: (&Arc, (f64, f64))) -> bool {
    apart_by(s, t, Vec2::new(0.0, 0.0))
}

/// The same with the second path moved.
fn apart_by(s: (&Arc, (f64, f64)), t: (&Arc, (f64, f64)), shift: Vec2) -> bool {
    const PAIRS: usize = 200_000;
    let mut stack = vec![(s.1, t.1)];
    let mut count = 0;
    while let Some((a, b)) = stack.pop() {
        count += 1;
        let (p, q) = (s.0.place(a), t.0.place(b));
        if (0..2).any(|k| (p[k] - q[k] - Iv::pt([shift.x, shift.y][k])).mig() > EPS_OFF) {
            continue;
        }
        let size = |p: &[Iv; 3]| p[0].width().max(p[1].width());
        let (m, n) = (0.5 * (a.0 + a.1), 0.5 * (b.0 + b.1));
        if count > PAIRS || !(a.0 < m && m < a.1 && b.0 < n && n < b.1) {
            return false;
        }
        if size(&p) >= size(&q) {
            stack.extend([((a.0, m), b), ((m, a.1), b)]);
        } else {
            stack.extend([(a, (b.0, n)), (a, (n, b.1))]);
        }
    }
    true
}
