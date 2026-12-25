//! Validation and orientation normalization of line/arc/circle profiles.
//!
//! Contacts and nesting are decided by the certified predicates of
//! [`super::planar`] on the actual curves. Two loops, or two segments of a
//! loop that share no joint, must be certified farther apart than the
//! modelling guard band ([`crate::numeric::EPS_OFF`]); crossing, touching
//! and undecided pairs are refused alike. Two segments that share a joint
//! may meet only there: their carriers' other intersection must be certified
//! off one of them, or lie within [`JOIN_WINDOW`] (relative to the profile
//! scale) of the joint while the curves stay within the resolution of each
//! other, which is what admits joins tangent up to rounding. The orientation
//! of a loop is the certified sign of its area.

use kcore::math::atan2;
use kcore::predicates::{Orientation, orient2d, polygon_orientation2d};
use kcore::tolerance::LINEAR_RESOLUTION;
use kgeom::vec::{Point2, Vec2};

use super::planar::{apart, doubled_area, point_gap, samples, second_contact, winding};
use super::{BuildError, Profile, ProfileSegment};
use crate::check::FULL_TURN;
use crate::numeric::EPS_OFF;

/// Relative radius of the neighbourhood of a shared join vertex in which
/// contacts between consecutive segments are attributed to the join.
const JOIN_WINDOW: f64 = 1.0e-6;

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
    pub(super) fn reversed(self) -> Self {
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

/// The caller's form of a segment.
pub(super) fn to_segment(seg: Seg) -> ProfileSegment {
    match seg {
        Seg::Line { b, .. } => ProfileSegment::Line { to: b },
        Seg::Arc { b, center, ccw, .. } => ProfileSegment::Arc { to: b, center, ccw },
        Seg::Circle { center, radius, .. } => ProfileSegment::Circle { center, radius },
    }
}

/// One validated loop and how it was traversed by the caller.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Outline {
    /// Segments in normalized order.
    pub(crate) segs: Vec<Seg>,
    /// Whether the normalized order reverses the caller's.
    pub(crate) reversed: bool,
}

impl Outline {
    /// Caller's index of normalized segment `index`.
    fn segment(&self, index: usize) -> usize {
        caller_index(index, self.segs.len(), self.reversed)
    }
}

/// Index in the caller's order of item `index` of a loop of `count`.
pub(super) fn caller_index(index: usize, count: usize, reversed: bool) -> usize {
    if reversed {
        count.saturating_sub(1 + index)
    } else {
        index
    }
}

/// Validate `profile` and return its loops, outer counter-clockwise first,
/// then holes clockwise.
pub(crate) fn normalize(profile: &Profile) -> Result<Vec<Vec<Seg>>, BuildError> {
    Ok(outlines(profile)?
        .into_iter()
        .map(|outline| outline.segs)
        .collect())
}

/// [`normalize`], with the correspondence to the caller's segments.
pub(crate) fn outlines(profile: &Profile) -> Result<Vec<Outline>, BuildError> {
    let mut loops = Vec::with_capacity(1 + profile.holes.len());
    for (loop_index, raw) in core::iter::once(&profile.outer)
        .chain(&profile.holes)
        .enumerate()
    {
        let mut segs = parse_loop(raw, loop_index)?;
        let want_ccw = loop_index == 0;
        let reversed = loop_is_ccw(&segs, loop_index)? != want_ccw;
        if reversed {
            segs = segs.into_iter().rev().map(Seg::reversed).collect();
        }
        loops.push(Outline { segs, reversed });
    }
    let scale = profile_scale(loops.iter().flat_map(|outline| &outline.segs));
    for (index, outline) in loops.iter().enumerate() {
        check_loop_simple(outline, index, scale)?;
    }
    for first in 0..loops.len() {
        for second in first + 1..loops.len() {
            if loops_touch(&loops[first].segs, &loops[second].segs) {
                return Err(BuildError::LoopsIntersect {
                    first_loop: first,
                    second_loop: second,
                });
            }
        }
    }
    let encloses = |outside: usize, inside: usize| {
        encloses(&loops[outside].segs, &loops[inside].segs).ok_or(BuildError::UndecidedNesting {
            first_loop: outside,
            second_loop: inside,
        })
    };
    for hole in 1..loops.len() {
        if !encloses(0, hole)? {
            return Err(BuildError::HoleOutsideOuter { hole: hole - 1 });
        }
        for other in hole + 1..loops.len() {
            if encloses(other, hole)? || encloses(hole, other)? {
                return Err(BuildError::NestedHoles {
                    first: hole - 1,
                    second: other - 1,
                });
            }
        }
    }
    Ok(loops)
}

/// Whether loop `inner`, certified apart from loop `outer`, lies inside it;
/// `None` when no tried point of `inner` decides.
pub(crate) fn encloses(outer: &[Seg], inner: &[Seg]) -> Option<bool> {
    inner
        .iter()
        .flat_map(|seg| samples(*seg))
        .find_map(|point| winding(outer.iter(), point, EPS_OFF))
        .map(|count| count != 0)
}

/// Parse the segments of a closed loop, in the caller's order.
pub(super) fn parse_loop(
    raw: &[ProfileSegment],
    loop_index: usize,
) -> Result<Vec<Seg>, BuildError> {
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

/// Parse an open path of bounded segments from `start`.
pub(super) fn parse_chain(start: Point2, path: &[ProfileSegment]) -> Result<Vec<Seg>, BuildError> {
    if path.is_empty() {
        return Err(BuildError::EmptyLoop { loop_index: 0 });
    }
    let mut previous = start;
    path.iter()
        .enumerate()
        .map(|(segment, item)| {
            let seg = parse_segment(*item, previous, 0, segment)?;
            previous = segment_end(item);
            Ok(seg)
        })
        .collect()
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

/// Orientation of one loop: exact for polygons, the certified sign of an
/// enclosure of the area with arcs.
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
    match doubled_area(segs).sign() {
        Some(1) => Ok(true),
        Some(-1) => Ok(false),
        _ => Err(BuildError::DegenerateLoop { loop_index }),
    }
}

pub(super) fn profile_scale<'a>(segs: impl Iterator<Item = &'a Seg>) -> f64 {
    let mut scale: f64 = 1.0;
    for seg in segs {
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

fn check_loop_simple(outline: &Outline, loop_index: usize, scale: f64) -> Result<(), BuildError> {
    let segs = &outline.segs;
    let count = segs.len();
    for first in 0..count {
        for second in first + 1..count {
            let (s, t) = (segs[first], segs[second]);
            let adjacent_forward = second == first + 1;
            let adjacent_wrap = first == 0 && second == count - 1;
            let ordered = if adjacent_forward { (s, t) } else { (t, s) };
            let simple = if !(adjacent_forward || adjacent_wrap) {
                apart(s, t, EPS_OFF)
            } else if same_carrier(ordered.0, ordered.1) {
                return Err(BuildError::CollinearJoin {
                    loop_index,
                    segment: outline.segment(second).max(outline.segment(first)),
                });
            } else {
                joined_simply(ordered.0, ordered.1, count == 2, JOIN_WINDOW * scale)
            };
            if !simple {
                let (s, t) = (outline.segment(first), outline.segment(second));
                return Err(BuildError::SelfIntersection {
                    loop_index,
                    first: s.min(t),
                    second: s.max(t),
                });
            }
        }
    }
    Ok(())
}

/// Whether `s` and `t`, which starts where `s` ends (and also ends where
/// `s` starts when `both`), are certified to meet at their joints only.
fn joined_simply(s: Seg, t: Seg, both: bool, window: f64) -> bool {
    let (Some((s_start, joint)), Some((_, t_end))) = (s.ends(), t.ends()) else {
        return false;
    };
    let joints = [joint, s_start];
    if both {
        return !second_contact(s, t, &joints, window);
    }
    point_gap(s_start, t).lo() > EPS_OFF
        && point_gap(t_end, s).lo() > EPS_OFF
        && !second_contact(s, t, &joints[..1], window)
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

/// Whether two loops are not certified apart.
pub(crate) fn loops_touch(first: &[Seg], second: &[Seg]) -> bool {
    first
        .iter()
        .any(|s| second.iter().any(|t| !apart(*s, *t, EPS_OFF)))
}
