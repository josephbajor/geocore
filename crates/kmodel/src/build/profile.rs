//! Validation and orientation normalization of line/arc/circle profiles.
//!
//! Decisions on pure line geometry use exact `kcore::predicates`. Decisions
//! involving arcs solve the closed-form line/circle and circle/circle
//! intersection equations in floating point; contacts within
//! [`JOIN_WINDOW`] (relative to the profile scale) of a vertex shared by two
//! consecutive segments are attributed to that join, which is what admits
//! tangent line/arc joins.

use kcore::math::atan2;
use kcore::predicates::{Orientation, orient2d, polygon_orientation2d};
use kcore::tolerance::LINEAR_RESOLUTION;
use kgeom::vec::{Point2, Vec2};

use super::{BuildError, Profile, ProfileSegment};
use crate::check::FULL_TURN;

/// Relative radius of the neighbourhood of a shared join vertex in which
/// contacts between consecutive segments are attributed to the join.
const JOIN_WINDOW: f64 = 1.0e-6;
/// Relative slack for parameter and angle membership tests.
const MEMBERSHIP_SLACK: f64 = 1.0e-9;

/// A normalized profile segment with explicit start and end.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Seg {
    /// Straight segment from `a` to `b`.
    Line {
        /// Start.
        a: Point2,
        /// End.
        b: Point2,
    },
    /// Circular arc from `a` to `b` about `center`.
    Arc {
        /// Start.
        a: Point2,
        /// End.
        b: Point2,
        /// Center.
        center: Point2,
        /// Radius measured at `a`.
        radius: f64,
        /// Counter-clockwise traversal.
        ccw: bool,
        /// Start angle in `[0, 2π)`.
        start: f64,
        /// Positive swept angle, strictly below a full turn.
        sweep: f64,
    },
    /// A complete circle; `ccw` is its normalized traversal.
    Circle {
        /// Center.
        center: Point2,
        /// Radius.
        radius: f64,
        /// Counter-clockwise traversal.
        ccw: bool,
    },
}

impl Seg {
    fn reversed(self) -> Self {
        match self {
            Seg::Line { a, b } => Seg::Line { a: b, b: a },
            Seg::Arc {
                a,
                b,
                center,
                radius,
                ccw,
                sweep,
                ..
            } => Seg::Arc {
                a: b,
                b: a,
                center,
                radius,
                ccw: !ccw,
                start: angle_of(b - center),
                sweep,
            },
            Seg::Circle {
                center,
                radius,
                ccw,
            } => Seg::Circle {
                center,
                radius,
                ccw: !ccw,
            },
        }
    }

    /// Start and end points; `None` for a complete circle.
    pub(crate) fn ends(self) -> Option<(Point2, Point2)> {
        match self {
            Seg::Line { a, b } | Seg::Arc { a, b, .. } => Some((a, b)),
            Seg::Circle { .. } => None,
        }
    }
}

/// Angle of a vector in `[0, 2π)`.
pub(crate) fn angle_of(vector: Vec2) -> f64 {
    let angle = atan2(vector.y, vector.x);
    if angle < 0.0 {
        angle + FULL_TURN
    } else {
        angle
    }
}

fn finite2(point: Point2) -> bool {
    point.x.is_finite() && point.y.is_finite()
}

/// Validate `profile` and return its loops, outer counter-clockwise first,
/// then holes clockwise.
pub(crate) fn normalize(profile: &Profile) -> Result<Vec<Vec<Seg>>, BuildError> {
    let mut loops = Vec::with_capacity(1 + profile.holes.len());
    for (loop_index, raw) in core::iter::once(&profile.outer)
        .chain(&profile.holes)
        .enumerate()
    {
        let mut segs = parse_loop(raw, loop_index)?;
        let want_ccw = loop_index == 0;
        if loop_is_ccw(&segs, loop_index)? != want_ccw {
            segs = segs.into_iter().rev().map(Seg::reversed).collect();
        }
        loops.push(segs);
    }
    let scale = profile_scale(&loops);
    for (index, segs) in loops.iter().enumerate() {
        check_loop_simple(segs, index, scale)?;
    }
    for first in 0..loops.len() {
        for second in first + 1..loops.len() {
            if loops_touch(&loops[first], &loops[second], scale) {
                return Err(BuildError::LoopsIntersect {
                    first_loop: first,
                    second_loop: second,
                });
            }
        }
    }
    for hole in 1..loops.len() {
        if winding(&loops[0], sample_point(&loops[hole])) == 0 {
            return Err(BuildError::HoleOutsideOuter { hole: hole - 1 });
        }
        for other in hole + 1..loops.len() {
            if winding(&loops[other], sample_point(&loops[hole])) != 0
                || winding(&loops[hole], sample_point(&loops[other])) != 0
            {
                return Err(BuildError::NestedHoles {
                    first: hole - 1,
                    second: other - 1,
                });
            }
        }
    }
    Ok(loops)
}

fn parse_loop(raw: &[ProfileSegment], loop_index: usize) -> Result<Vec<Seg>, BuildError> {
    let Some(last) = raw.last() else {
        return Err(BuildError::EmptyLoop { loop_index });
    };
    if let ProfileSegment::Circle { center, radius } = *last {
        if raw.len() != 1 {
            return Err(BuildError::CircleNotAlone {
                loop_index,
                segment: raw.len() - 1,
            });
        }
        if !finite2(center) || !radius.is_finite() {
            return Err(BuildError::NonFinite {
                loop_index,
                segment: 0,
            });
        }
        if radius <= LINEAR_RESOLUTION {
            return Err(BuildError::DegenerateSegment {
                loop_index,
                segment: 0,
            });
        }
        return Ok(vec![Seg::Circle {
            center,
            radius,
            ccw: true,
        }]);
    }
    if raw.len() < 2 {
        return Err(BuildError::TooFewSegments { loop_index });
    }
    let mut previous = segment_end(last);
    let mut segs = Vec::with_capacity(raw.len());
    for (segment, item) in raw.iter().enumerate() {
        let seg = parse_segment(*item, previous, loop_index, segment)?;
        previous = segment_end(item);
        segs.push(seg);
    }
    Ok(segs)
}

fn segment_end(segment: &ProfileSegment) -> Point2 {
    match *segment {
        ProfileSegment::Line { to } | ProfileSegment::Arc { to, .. } => to,
        ProfileSegment::Circle { center, .. } => center,
    }
}

fn parse_segment(
    item: ProfileSegment,
    from: Point2,
    loop_index: usize,
    segment: usize,
) -> Result<Seg, BuildError> {
    let non_finite = BuildError::NonFinite {
        loop_index,
        segment,
    };
    let degenerate = BuildError::DegenerateSegment {
        loop_index,
        segment,
    };
    match item {
        ProfileSegment::Circle { .. } => Err(BuildError::CircleNotAlone {
            loop_index,
            segment,
        }),
        ProfileSegment::Line { to } => {
            if !finite2(to) || !finite2(from) {
                return Err(non_finite);
            }
            if (to - from).norm() <= LINEAR_RESOLUTION {
                return Err(degenerate);
            }
            Ok(Seg::Line { a: from, b: to })
        }
        ProfileSegment::Arc { to, center, ccw } => {
            if !finite2(to) || !finite2(from) || !finite2(center) {
                return Err(non_finite);
            }
            let radius = (from - center).norm();
            if !radius.is_finite() {
                return Err(non_finite);
            }
            if radius <= LINEAR_RESOLUTION || (to - from).norm() <= LINEAR_RESOLUTION {
                return Err(degenerate);
            }
            if ((to - center).norm() - radius).abs() > 0.25 * LINEAR_RESOLUTION {
                return Err(BuildError::ArcRadiusMismatch {
                    loop_index,
                    segment,
                });
            }
            let start = angle_of(from - center);
            let end = angle_of(to - center);
            let raw = if ccw { end - start } else { start - end };
            let sweep = if raw <= 0.0 { raw + FULL_TURN } else { raw };
            if !(sweep > 0.0 && sweep < FULL_TURN) {
                return Err(degenerate);
            }
            Ok(Seg::Arc {
                a: from,
                b: to,
                center,
                radius,
                ccw,
                start,
                sweep,
            })
        }
    }
}

/// Orientation of one loop: exact for polygons, signed area with arcs.
fn loop_is_ccw(segs: &[Seg], loop_index: usize) -> Result<bool, BuildError> {
    if let [Seg::Circle { ccw, .. }] = segs {
        return Ok(*ccw);
    }
    if segs.iter().all(|seg| matches!(seg, Seg::Line { .. })) {
        let points: Vec<[f64; 2]> = segs
            .iter()
            .filter_map(|seg| seg.ends().map(|(a, _)| [a.x, a.y]))
            .collect();
        return match polygon_orientation2d(&points) {
            Orientation::Positive => Ok(true),
            Orientation::Negative => Ok(false),
            Orientation::Zero => Err(BuildError::DegenerateLoop { loop_index }),
        };
    }
    let mut area = 0.0;
    let mut scale: f64 = 0.0;
    for seg in segs {
        if let Seg::Arc {
            a,
            b,
            radius,
            ccw,
            sweep,
            ..
        } = *seg
        {
            let (sin, _) = kcore::math::sincos(sweep);
            let segment = 0.5 * radius * radius * (sweep - sin);
            area += 0.5 * a.cross(b) + if ccw { segment } else { -segment };
            scale = scale.max(radius * radius);
        }
        if let Seg::Line { a, b } = *seg {
            area += 0.5 * a.cross(b);
        }
        if let Some((a, b)) = seg.ends() {
            scale = scale.max(a.norm_sq()).max(b.norm_sq());
        }
    }
    if !area.is_finite() || area.abs() <= 1.0e-12 * scale.max(1.0) {
        return Err(BuildError::DegenerateLoop { loop_index });
    }
    Ok(area > 0.0)
}

fn profile_scale(loops: &[Vec<Seg>]) -> f64 {
    let mut scale: f64 = 1.0;
    for seg in loops.iter().flatten() {
        let points = match *seg {
            Seg::Line { a, b } => [a, b, a],
            Seg::Arc { a, b, center, .. } => [a, b, center],
            Seg::Circle { center, radius, .. } => {
                [center, center + Vec2::new(radius, radius), center]
            }
        };
        for point in points {
            scale = scale.max(point.x.abs()).max(point.y.abs());
        }
    }
    scale
}

/// Contact set of two segments.
#[derive(Debug, Default)]
struct Contacts {
    points: Vec<Point2>,
    overlap: bool,
}

fn check_loop_simple(segs: &[Seg], loop_index: usize, scale: f64) -> Result<(), BuildError> {
    let count = segs.len();
    for first in 0..count {
        for second in first + 1..count {
            let adjacent_forward = second == first + 1;
            let adjacent_wrap = first == 0 && second == count - 1;
            let error = BuildError::SelfIntersection {
                loop_index,
                first,
                second,
            };
            let (s, t) = (segs[first], segs[second]);
            if !(adjacent_forward || adjacent_wrap) {
                if segments_touch(s, t, scale) {
                    return Err(error);
                }
                continue;
            }
            let ordered = if adjacent_forward { (s, t) } else { (t, s) };
            if same_carrier(ordered.0, ordered.1) {
                return Err(BuildError::CollinearJoin {
                    loop_index,
                    segment: second,
                });
            }
            let mut joins = Vec::new();
            if let (Some((_, s_end)), Some((_, t_end))) = (s.ends(), t.ends()) {
                if adjacent_forward {
                    joins.push(s_end);
                    if count == 2 {
                        joins.push(t_end);
                    }
                } else {
                    joins.push(t_end);
                }
            }
            let window = JOIN_WINDOW * scale;
            let contacts = contacts(s, t, scale);
            if contacts.overlap
                || contacts
                    .points
                    .iter()
                    .any(|p| joins.iter().all(|join| (*p - *join).norm() > window))
            {
                return Err(error);
            }
        }
    }
    Ok(())
}

/// Consecutive segments on one carrier (collinear lines or one circle).
fn same_carrier(s: Seg, t: Seg) -> bool {
    match (s, t) {
        (Seg::Line { a, b }, Seg::Line { b: c, .. }) => {
            orient2d([a.x, a.y], [b.x, b.y], [c.x, c.y]) == Orientation::Zero
        }
        (
            Seg::Arc {
                center: c1,
                radius: r1,
                ..
            },
            Seg::Arc {
                center: c2,
                radius: r2,
                ..
            },
        ) => (c1 - c2).norm() <= LINEAR_RESOLUTION && (r1 - r2).abs() <= LINEAR_RESOLUTION,
        _ => false,
    }
}

fn loops_touch(first: &[Seg], second: &[Seg], scale: f64) -> bool {
    first
        .iter()
        .any(|s| second.iter().any(|t| segments_touch(*s, *t, scale)))
}

fn segments_touch(s: Seg, t: Seg, scale: f64) -> bool {
    if let (Seg::Line { a, b }, Seg::Line { a: c, b: d }) = (s, t) {
        return lines_touch_exact(a, b, c, d);
    }
    let contacts = contacts(s, t, scale);
    contacts.overlap || !contacts.points.is_empty()
}

fn sign(o: Orientation) -> i8 {
    o.as_i8()
}

fn on_segment_collinear(a: Point2, b: Point2, p: Point2) -> bool {
    p.x >= a.x.min(b.x) && p.x <= a.x.max(b.x) && p.y >= a.y.min(b.y) && p.y <= a.y.max(b.y)
}

/// Exact closed-segment contact test.
fn lines_touch_exact(a: Point2, b: Point2, c: Point2, d: Point2) -> bool {
    let p = |v: Point2| [v.x, v.y];
    let o1 = sign(orient2d(p(a), p(b), p(c)));
    let o2 = sign(orient2d(p(a), p(b), p(d)));
    let o3 = sign(orient2d(p(c), p(d), p(a)));
    let o4 = sign(orient2d(p(c), p(d), p(b)));
    if o1 * o2 < 0 && o3 * o4 < 0 {
        return true;
    }
    (o1 == 0 && on_segment_collinear(a, b, c))
        || (o2 == 0 && on_segment_collinear(a, b, d))
        || (o3 == 0 && on_segment_collinear(c, d, a))
        || (o4 == 0 && on_segment_collinear(c, d, b))
}

/// Whether `point` (assumed on the carrier circle) lies on the arc.
fn on_arc(seg: Seg, point: Point2) -> bool {
    match seg {
        Seg::Arc {
            center,
            ccw,
            start,
            sweep,
            ..
        } => {
            let angle = angle_of(point - center);
            let raw = if ccw { angle - start } else { start - angle };
            let offset = if raw < 0.0 { raw + FULL_TURN } else { raw };
            offset <= sweep + MEMBERSHIP_SLACK || offset >= FULL_TURN - MEMBERSHIP_SLACK
        }
        Seg::Circle { .. } => true,
        Seg::Line { .. } => false,
    }
}

fn circle_of(seg: Seg) -> Option<(Point2, f64)> {
    match seg {
        Seg::Arc { center, radius, .. } | Seg::Circle { center, radius, .. } => {
            Some((center, radius))
        }
        Seg::Line { .. } => None,
    }
}

/// Approximate contact points between two segments of which at least one
/// is curved (lines are handled too, for adjacency filtering).
fn contacts(s: Seg, t: Seg, scale: f64) -> Contacts {
    match (circle_of(s), circle_of(t)) {
        (None, None) => line_line_contacts(s, t),
        (None, Some(_)) => line_circle_contacts(s, t, scale),
        (Some(_), None) => line_circle_contacts(t, s, scale),
        (Some(_), Some(_)) => circle_circle_contacts(s, t, scale),
    }
}

fn line_line_contacts(s: Seg, t: Seg) -> Contacts {
    let (Some((a, b)), Some((c, d))) = (s.ends(), t.ends()) else {
        return Contacts::default();
    };
    let mut out = Contacts::default();
    let r = b - a;
    let q = d - c;
    let denom = r.cross(q);
    if denom == 0.0 {
        let p = |v: Point2| [v.x, v.y];
        if orient2d(p(a), p(b), p(c)) == Orientation::Zero {
            let overlap = [c, d]
                .iter()
                .filter(|v| on_segment_collinear(a, b, **v))
                .count()
                + [a, b]
                    .iter()
                    .filter(|v| on_segment_collinear(c, d, **v))
                    .count();
            // Sharing exactly one endpoint counts as two memberships.
            out.overlap = overlap > 2;
            for v in [a, b] {
                if on_segment_collinear(c, d, v) {
                    out.points.push(v);
                }
            }
        }
        return out;
    }
    let u = (c - a).cross(q) / denom;
    let v = (c - a).cross(r) / denom;
    let slack = MEMBERSHIP_SLACK;
    if (-slack..=1.0 + slack).contains(&u) && (-slack..=1.0 + slack).contains(&v) {
        out.points.push(a + r * u);
    }
    out
}

fn line_circle_contacts(line: Seg, curve: Seg, scale: f64) -> Contacts {
    let mut out = Contacts::default();
    let (Some((a, b)), Some((center, radius))) = (line.ends(), circle_of(curve)) else {
        return out;
    };
    let d = b - a;
    let f = a - center;
    let qa = d.norm_sq();
    let qb = 2.0 * d.dot(f);
    let qc = f.norm_sq() - radius * radius;
    let mut disc = qb * qb - 4.0 * qa * qc;
    let magnitude = qb * qb + (4.0 * qa * qc).abs();
    if disc < 0.0 && disc >= -1.0e-10 * magnitude {
        disc = 0.0;
    }
    if disc.is_nan() || disc < 0.0 || qa <= 0.0 {
        return out;
    }
    let root = disc.sqrt();
    let slack = MEMBERSHIP_SLACK * scale / qa.sqrt();
    for s in [(-qb - root) / (2.0 * qa), (-qb + root) / (2.0 * qa)] {
        if (-slack..=1.0 + slack).contains(&s) {
            let point = a + d * s;
            if on_arc(curve, point) {
                out.points.push(point);
            }
        }
    }
    out
}

fn circle_circle_contacts(s: Seg, t: Seg, scale: f64) -> Contacts {
    let mut out = Contacts::default();
    let (Some((c1, r1)), Some((c2, r2))) = (circle_of(s), circle_of(t)) else {
        return out;
    };
    let delta = c2 - c1;
    let distance = delta.norm();
    if distance <= LINEAR_RESOLUTION {
        if (r1 - r2).abs() <= LINEAR_RESOLUTION {
            out.overlap = arcs_overlap(s, t);
        }
        return out;
    }
    let along = (r1 * r1 - r2 * r2 + distance * distance) / (2.0 * distance);
    let mut height_sq = r1 * r1 - along * along;
    if height_sq < 0.0 && height_sq >= -1.0e-10 * (r1 * r1 + along * along + scale) {
        height_sq = 0.0;
    }
    if height_sq.is_nan() || height_sq < 0.0 {
        return out;
    }
    let unit = delta / distance;
    let height = height_sq.sqrt();
    let base = c1 + unit * along;
    for point in [base + unit.perp() * height, base - unit.perp() * height] {
        if on_arc(s, point) && on_arc(t, point) {
            out.points.push(point);
        }
    }
    out
}

/// Two arcs of one circle share more than isolated points.
fn arcs_overlap(s: Seg, t: Seg) -> bool {
    let window = |seg: Seg| match seg {
        Seg::Arc {
            ccw, start, sweep, ..
        } => {
            if ccw {
                Some((start, sweep))
            } else {
                let lo = start - sweep;
                Some((if lo < 0.0 { lo + FULL_TURN } else { lo }, sweep))
            }
        }
        _ => None,
    };
    let (Some((s0, sw)), Some((t0, tw))) = (window(s), window(t)) else {
        return true;
    };
    let contains = |lo: f64, width: f64, angle: f64| {
        let offset = angle - lo;
        let offset = if offset < 0.0 {
            offset + FULL_TURN
        } else {
            offset
        };
        offset > MEMBERSHIP_SLACK && offset < width - MEMBERSHIP_SLACK
    };
    contains(s0, sw, t0)
        || contains(t0, tw, s0)
        || contains(s0, sw, t0 + 0.5 * tw)
        || contains(t0, tw, s0 + 0.5 * sw)
}

/// A point on the loop boundary used for containment tests.
fn sample_point(segs: &[Seg]) -> Point2 {
    match segs.first() {
        Some(Seg::Line { a, .. }) | Some(Seg::Arc { a, .. }) => *a,
        Some(Seg::Circle { center, radius, .. }) => *center + Vec2::new(*radius, 0.0),
        None => Vec2::new(0.0, 0.0),
    }
}

/// Signed angle from `u` to `v` in `(-π, π]`.
fn turn(u: Vec2, v: Vec2) -> f64 {
    atan2(u.cross(v), u.dot(v))
}

/// Winding number of a closed loop around `point` (not on the loop).
fn winding(segs: &[Seg], point: Point2) -> i64 {
    let mut total = 0.0;
    for seg in segs {
        match *seg {
            Seg::Circle {
                center,
                radius,
                ccw,
            } => {
                if (point - center).norm() < radius {
                    total += if ccw { FULL_TURN } else { -FULL_TURN };
                }
            }
            Seg::Line { a, b } => total += turn(a - point, b - point),
            Seg::Arc {
                a,
                b,
                center,
                radius,
                ccw,
                ..
            } => {
                total += turn(a - point, b - point);
                let side = orient2d([a.x, a.y], [b.x, b.y], [point.x, point.y]);
                let arc_side = if ccw {
                    Orientation::Negative
                } else {
                    Orientation::Positive
                };
                if (point - center).norm() < radius && side == arc_side {
                    total += if ccw { FULL_TURN } else { -FULL_TURN };
                }
            }
        }
    }
    (total / FULL_TURN).round() as i64
}
