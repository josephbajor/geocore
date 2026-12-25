//! Certified distances and winding numbers of profile segments.
//!
//! Every quantity is an outward-rounded enclosure evaluated on the actual
//! curves: the straight segment, and the part of the carrier circle between
//! an arc's ends. No decision rests on a chord or on a sampled distance.
//!
//! * [`gap`] encloses the distance between two segments. It is the least of
//!   the end-to-segment distances, the distances at the common normals, and
//!   zero when the carriers meet at a point of both; a candidate that may or
//!   may not lie on both segments lowers the lower bound only.
//! * [`second_contact`] decides whether two segments that share a joint
//!   meet anywhere else, from the closed form of the other intersection of
//!   their carriers.
//! * [`winding`] counts the crossings of a horizontal ray with the
//!   height-monotone pieces of the curves. A height too close to a piece's
//!   end is not decided there; the caller moves the point.

use kcore::interval::Interval;
use kcore::predicates::{Orientation, orient2d};
use kgeom::vec::{Point2, Vec2};

use super::profile::Seg;
use crate::check::FULL_TURN;
use crate::numeric::{EPS_OFF, EPS_ON, iabs, imin, ipt, isqrt};

/// A point or vector with interval coordinates.
#[derive(Debug, Clone, Copy)]
pub(super) struct I2 {
    x: Interval,
    y: Interval,
}

impl I2 {
    pub(super) fn of(p: Point2) -> I2 {
        I2 {
            x: ipt(p.x),
            y: ipt(p.y),
        }
    }

    /// Every point within `by` of a point of this box.
    fn widened(self, by: f64) -> I2 {
        let pad = Interval::new(-by, by);
        I2 {
            x: self.x + pad,
            y: self.y + pad,
        }
    }

    fn sub(self, o: I2) -> I2 {
        I2 {
            x: self.x - o.x,
            y: self.y - o.y,
        }
    }

    fn add(self, o: I2) -> I2 {
        I2 {
            x: self.x + o.x,
            y: self.y + o.y,
        }
    }

    fn scale(self, s: Interval) -> I2 {
        I2 {
            x: self.x * s,
            y: self.y * s,
        }
    }

    fn perp(self) -> I2 {
        I2 {
            x: -self.y,
            y: self.x,
        }
    }

    fn dot(self, o: I2) -> Interval {
        self.x * o.x + self.y * o.y
    }

    fn cross(self, o: I2) -> Interval {
        self.x * o.y - self.y * o.x
    }

    fn norm(self) -> Interval {
        isqrt(self.x.square() + self.y.square())
    }
}

/// Whether a candidate lies on a segment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum On {
    Yes,
    No,
    Maybe,
}

impl On {
    /// On when `value` is not positive.
    fn below(value: Interval) -> On {
        if value.hi() <= 0.0 {
            On::Yes
        } else if value.lo() > 0.0 {
            On::No
        } else {
            On::Maybe
        }
    }

    fn within_unit(t: Interval) -> On {
        if t.lo() >= 0.0 && t.hi() <= 1.0 {
            On::Yes
        } else if t.hi() < 0.0 || t.lo() > 1.0 {
            On::No
        } else {
            On::Maybe
        }
    }

    fn and(self, o: On) -> On {
        match (self, o) {
            (On::No, _) | (_, On::No) => On::No,
            (On::Yes, On::Yes) => On::Yes,
            _ => On::Maybe,
        }
    }
}

/// Running enclosure of a least distance over candidates.
#[derive(Debug, Clone, Copy)]
struct Least(Interval);

impl Least {
    fn new() -> Least {
        Least(ipt(f64::INFINITY))
    }

    fn take(&mut self, distance: Interval, on: On) {
        let distance = Interval::new(distance.lo().max(0.0), distance.hi().max(0.0));
        match on {
            On::Yes => self.0 = imin(self.0, distance),
            On::Maybe => {
                self.0 = Interval::new(self.0.lo().min(distance.lo()), self.0.hi());
            }
            On::No => {}
        }
    }
}

/// A segment prepared for enclosure arithmetic.
#[derive(Debug, Clone, Copy)]
enum Piece {
    Line {
        a: I2,
        b: I2,
    },
    /// Counter-clockwise from `ends[0]` to `ends[1]`; a whole circle without
    /// ends. The ends enclose the points of the circle at the arc's end
    /// angles.
    Round {
        center: I2,
        radius: Interval,
        ends: Option<[I2; 2]>,
    },
}

/// How far `p` is from the circle.
fn mismatch(p: Point2, center: I2, radius: Interval) -> f64 {
    iabs(I2::of(p).sub(center).norm() - radius).hi()
}

impl Piece {
    fn of(seg: Seg) -> Piece {
        match seg {
            Seg::Line { a, b } => Piece::Line {
                a: I2::of(a),
                b: I2::of(b),
            },
            Seg::Circle { center, radius, .. } => Piece::Round {
                center: I2::of(center),
                radius: ipt(radius),
                ends: None,
            },
            Seg::Arc {
                a,
                b,
                center,
                radius,
                ccw,
                ..
            } => {
                let (center, radius) = (I2::of(center), ipt(radius));
                let end = |p: Point2| I2::of(p).widened(mismatch(p, center, radius));
                let (from, to) = if ccw { (a, b) } else { (b, a) };
                Piece::Round {
                    center,
                    radius,
                    ends: Some([end(from), end(to)]),
                }
            }
        }
    }

    fn ends(&self) -> Option<[I2; 2]> {
        match *self {
            Piece::Line { a, b } => Some([a, b]),
            Piece::Round { ends, .. } => ends,
        }
    }

    /// Distance from the point `p`.
    fn distance(&self, p: I2) -> Interval {
        let mut least = Least::new();
        for end in self.ends().into_iter().flatten() {
            least.take(p.sub(end).norm(), On::Yes);
        }
        match *self {
            Piece::Line { a, b } => {
                let d = b.sub(a);
                let length = d.norm();
                if let (Some(t), Some(h)) = (
                    p.sub(a).dot(d).checked_div(length.square()),
                    p.sub(a).cross(d).checked_div(length),
                ) {
                    least.take(iabs(h), On::within_unit(t));
                } else {
                    least.take(ipt(0.0), On::Maybe);
                }
            }
            Piece::Round { center, radius, .. } => {
                let v = p.sub(center);
                least.take(iabs(v.norm() - radius), self.toward(v));
            }
        }
        least.0
    }

    /// Whether the round piece has a point in direction `v` from its
    /// centre. Points of the circle right of the chord from the first to
    /// the second end are the ones on the counter-clockwise arc.
    fn toward(&self, v: I2) -> On {
        match *self {
            Piece::Round {
                center,
                radius,
                ends: Some([from, to]),
            } => {
                let chord = to.sub(from);
                On::below(v.norm() * chord.cross(center.sub(from)) + radius * chord.cross(v))
            }
            Piece::Round { ends: None, .. } => On::Yes,
            Piece::Line { .. } => On::No,
        }
    }

    /// Whether the point `p` of the carrier circle is on the piece.
    fn holds(&self, p: I2) -> On {
        match *self {
            Piece::Round {
                ends: Some([from, to]),
                ..
            } => On::below(to.sub(from).cross(p.sub(from))),
            Piece::Round { ends: None, .. } => On::Yes,
            Piece::Line { .. } => On::No,
        }
    }
}

/// Coordinate bounds of a segment (of its whole circle, for an arc).
fn bounds(seg: Seg) -> [f64; 4] {
    match seg {
        Seg::Line { a, b } => [a.x.min(b.x), a.y.min(b.y), a.x.max(b.x), a.y.max(b.y)],
        Seg::Arc { center, radius, .. } | Seg::Circle { center, radius, .. } => [
            center.x - radius,
            center.y - radius,
            center.x + radius,
            center.y + radius,
        ],
    }
}

/// Whether the segments are certified farther apart than `room`, which must
/// be at least [`EPS_OFF`].
pub(super) fn apart(s: Seg, t: Seg, room: f64) -> bool {
    let (p, q) = (bounds(s), bounds(t));
    // The rounding of the bounds is far below the resolution.
    let far = room + EPS_ON;
    if q[0] - p[2] > far || p[0] - q[2] > far || q[1] - p[3] > far || p[1] - q[3] > far {
        return true;
    }
    gap(s, t).lo() > room
}

/// Enclosure of the distance between a point and a segment.
pub(super) fn point_gap(p: Point2, seg: Seg) -> Interval {
    Piece::of(seg).distance(I2::of(p))
}

/// Enclosure of the distance between two segments.
pub(super) fn gap(s: Seg, t: Seg) -> Interval {
    let (s, t) = (Piece::of(s), Piece::of(t));
    let mut least = Least::new();
    match (s, t) {
        (Piece::Line { .. }, Piece::Line { .. }) => meet_lines(&s, &t, &mut least),
        (Piece::Line { .. }, Piece::Round { .. }) => meet_line_round(&s, &t, &mut least),
        (Piece::Round { .. }, Piece::Line { .. }) => meet_line_round(&t, &s, &mut least),
        (
            Piece::Round {
                center: c1,
                radius: r1,
                ..
            },
            Piece::Round {
                center: c2,
                radius: r2,
                ends,
            },
        ) => {
            let shift = c2.sub(c1);
            let offset = shift.norm();
            if offset.hi() <= EPS_ON {
                // Moving the second circle onto the first's centre changes
                // no distance by more than the shift.
                let t = Piece::Round {
                    center: c1,
                    radius: r2,
                    ends: ends.map(|ends| ends.map(|end| end.sub(shift))),
                };
                let mut overlap = On::No;
                for (piece, other) in [(&s, &t), (&t, &s)] {
                    match other.ends() {
                        None => overlap = On::Yes,
                        Some(ends) => {
                            for end in ends {
                                match piece.toward(end.sub(c1)) {
                                    On::Yes => overlap = On::Yes,
                                    On::Maybe if overlap == On::No => overlap = On::Maybe,
                                    _ => {}
                                }
                            }
                        }
                    }
                }
                least.take(iabs(r1 - r2), overlap);
                take_ends(&s, &t, &mut least);
                return least.0 + Interval::new(-offset.hi(), offset.hi());
            }
            meet_rounds(&s, &t, shift, offset, &mut least);
        }
    }
    take_ends(&s, &t, &mut least);
    least.0
}

fn take_ends(s: &Piece, t: &Piece, least: &mut Least) {
    for (piece, other) in [(s, t), (t, s)] {
        for end in piece.ends().into_iter().flatten() {
            least.take(other.distance(end), On::Yes);
        }
    }
}

/// Take a zero distance unless some direction separates the lines.
fn meet_lines(s: &Piece, t: &Piece, least: &mut Least) {
    let (Piece::Line { a, b }, Piece::Line { a: c, b: d }) = (*s, *t) else {
        return;
    };
    let sign = |v: Interval| v.sign().unwrap_or(0);
    let opposite = |u: Interval, v: Interval| sign(u) * sign(v) < 0;
    for (p, q, r, w) in [(a, b, c, d), (c, d, a, b)] {
        let along = q.sub(p);
        let sides = [along.cross(r.sub(p)), along.cross(w.sub(p))];
        if sign(sides[0]) * sign(sides[1]) > 0 {
            return;
        }
        let (u, v) = (along.dot(r.sub(p)), along.dot(w.sub(p)));
        let length = along.dot(along);
        if (u.hi() < 0.0 && v.hi() < 0.0) || (u.lo() > length.hi() && v.lo() > length.hi()) {
            return;
        }
    }
    let crossing = [(a, b, c, d), (c, d, a, b)].iter().all(|&(p, q, r, w)| {
        let along = q.sub(p);
        opposite(along.cross(r.sub(p)), along.cross(w.sub(p)))
    });
    least.take(ipt(0.0), if crossing { On::Yes } else { On::Maybe });
}

fn meet_line_round(line: &Piece, round: &Piece, least: &mut Least) {
    let (Piece::Line { a, b }, Piece::Round { center, radius, .. }) = (*line, *round) else {
        return;
    };
    let d = b.sub(a);
    let length = d.norm();
    let (Some(foot), Some(height)) = (
        center.sub(a).dot(d).checked_div(length.square()),
        center.sub(a).cross(d).checked_div(length),
    ) else {
        least.take(ipt(0.0), On::Maybe);
        return;
    };
    // The common normal through the centre: the line lies toward
    // `perp · height` from it.
    let away = d.perp().scale(height);
    least.take(
        iabs(iabs(height) - radius),
        On::within_unit(foot).and(round.toward(away)),
    );
    let half_sq = radius.square() - height.square();
    if half_sq.hi() < 0.0 {
        return;
    }
    let Some(half) = isqrt(half_sq).checked_div(length) else {
        least.take(ipt(0.0), On::Maybe);
        return;
    };
    let real = if half_sq.lo() >= 0.0 {
        On::Yes
    } else {
        On::Maybe
    };
    for t in [foot - half, foot + half] {
        let on = On::within_unit(t).and(round.holds(a.add(d.scale(t))));
        least.take(ipt(0.0), on.and(real));
    }
}

fn meet_rounds(s: &Piece, t: &Piece, shift: I2, offset: Interval, least: &mut Least) {
    let (
        Piece::Round {
            center: c1,
            radius: r1,
            ..
        },
        Piece::Round { radius: r2, .. },
    ) = (*s, *t)
    else {
        return;
    };
    let one = ipt(1.0);
    for (k1, k2) in [(one, one), (one, -one), (-one, one), (-one, -one)] {
        least.take(
            iabs(offset + k2 * r2 - k1 * r1),
            s.toward(shift.scale(k1)).and(t.toward(shift.scale(k2))),
        );
    }
    let two = ipt(2.0);
    let along = ((r1 - r2) * (r1 + r2)).checked_div(offset).map(|q| {
        let sum = q + offset;
        sum * ipt(0.5)
    });
    let (Some(along), Some(unit)) = (along, one.checked_div(offset)) else {
        least.take(ipt(0.0), On::Maybe);
        return;
    };
    // Height of the crossings over the centre line, by Heron's form.
    let four_sq = (r1 + r2 + offset) * (r1 + r2 - offset) * (offset + r1 - r2) * (offset + r2 - r1);
    if four_sq.hi() < 0.0 {
        return;
    }
    let real = if four_sq.lo() >= 0.0 {
        On::Yes
    } else {
        On::Maybe
    };
    let Some(half) = isqrt(four_sq).checked_div(two * offset) else {
        least.take(ipt(0.0), On::Maybe);
        return;
    };
    let unit = shift.scale(unit);
    for side in [half, -half] {
        let p = c1.add(unit.scale(along)).add(unit.perp().scale(side));
        least.take(ipt(0.0), real.and(s.holds(p)).and(t.holds(p)));
    }
}

/// Whether `s` and `t`, which share the joint `joints[0]`, may meet at a
/// point that is not at a joint. The other intersection of the carriers is
/// attributed to a joint within `window` of it, provided the curves stay
/// within the resolution of each other up to there.
pub(super) fn second_contact(s: Seg, t: Seg, joints: &[Point2], window: f64) -> bool {
    let Some(&joint) = joints.first() else {
        return true;
    };
    let (p, q) = (Piece::of(s), Piece::of(t));
    let at = |pieces: [&Piece; 2]| {
        let off = pieces
            .iter()
            .map(|piece| match **piece {
                Piece::Round { center, radius, .. } => mismatch(joint, center, radius),
                Piece::Line { .. } => 0.0,
            })
            .fold(0.0, f64::max);
        I2::of(joint).widened(off)
    };
    let (other, on, least_radius) = match (p, q) {
        (Piece::Line { .. }, Piece::Line { .. }) => return false,
        (Piece::Line { a, b }, Piece::Round { center, radius, .. })
        | (Piece::Round { center, radius, .. }, Piece::Line { a, b }) => {
            let round = if matches!(p, Piece::Round { .. }) {
                p
            } else {
                q
            };
            let start = at([&round, &round]);
            let d = b.sub(a);
            let Some(run) = (ipt(2.0) * center.sub(start).dot(d)).checked_div(d.norm().square())
            else {
                return true;
            };
            let other = start.add(d.scale(run));
            let t = other.sub(a).dot(d).checked_div(d.norm().square());
            let on = t.map_or(On::Maybe, On::within_unit).and(round.holds(other));
            (other, on, radius.lo())
        }
        (
            Piece::Round {
                center: c1,
                radius: r1,
                ..
            },
            Piece::Round {
                center: c2,
                radius: r2,
                ..
            },
        ) => {
            let start = at([&p, &q]);
            let shift = c2.sub(c1);
            let normal = shift.perp();
            let Some(run) =
                (ipt(-2.0) * start.sub(c1).dot(normal)).checked_div(shift.norm().square())
            else {
                return true;
            };
            let other = start.add(normal.scale(run));
            let on = p.holds(other).and(q.holds(other));
            (other, on, r1.lo().min(r2.lo()))
        }
    };
    if on == On::No {
        return false;
    }
    !joints.iter().any(|&joint| {
        let reach = other.sub(I2::of(joint)).norm().hi();
        reach <= window && reach * reach <= 4.0 * EPS_ON * least_radius
    })
}

/// Winding number of closed loops about `p`, whose distance from them must
/// exceed `room`; `None` when `p` and the points tried around it, all closer
/// than `room` to it, share a height with an end of every tried ray's
/// pieces.
pub(super) fn winding<'a>(
    segs: impl Iterator<Item = &'a Seg> + Clone,
    p: Point2,
    room: f64,
) -> Option<i64> {
    let steps = [0.0, 0.5, -0.5, 0.25, -0.25, 0.375, -0.375, 0.125, -0.125];
    steps.into_iter().find_map(|step| {
        let moved = Point2::new(p.x, p.y + step * room);
        crossings(segs.clone().copied(), moved).or_else(|| {
            // The same count with the axes exchanged, which turns every
            // loop over.
            let moved = Point2::new(p.y, p.x + step * room);
            crossings(segs.clone().map(|seg| transposed(*seg)), moved).map(|count| -count)
        })
    })
}

fn transposed(seg: Seg) -> Seg {
    let swap = |p: Point2| Point2::new(p.y, p.x);
    match seg {
        Seg::Line { a, b } => Seg::Line {
            a: swap(a),
            b: swap(b),
        },
        Seg::Arc {
            a,
            b,
            center,
            radius,
            ccw,
            start,
            sweep,
        } => Seg::Arc {
            a: swap(a),
            b: swap(b),
            center: swap(center),
            radius,
            ccw: !ccw,
            start: (0.25 * FULL_TURN - start).rem_euclid(FULL_TURN),
            sweep,
        },
        Seg::Circle {
            center,
            radius,
            ccw,
        } => Seg::Circle {
            center: swap(center),
            radius,
            ccw: !ccw,
        },
    }
}

/// Signed crossings of the ray from `p` along `+x`: up counts `+1`, down
/// `-1`. `None` when `p` is within the guard band of the height of a
/// piece's end or its side of a piece is not certified.
fn crossings(segs: impl Iterator<Item = Seg>, p: Point2) -> Option<i64> {
    let mut total = 0;
    for seg in segs {
        match seg {
            Seg::Line { a, b } => {
                let right = || {
                    let side = orient2d([a.x, a.y], [b.x, b.y], [p.x, p.y]);
                    match (side, b.y > a.y) {
                        (Orientation::Zero, _) => None,
                        (side, up) => Some((side == Orientation::Positive) == up),
                    }
                };
                total += crossing(a.y, b.y, p.y, right)?;
            }
            Seg::Circle {
                center,
                radius,
                ccw,
            } => {
                let (low, high) = (center.y - radius, center.y + radius);
                for (from, to) in [(low, high), (high, low)] {
                    let right = (to > from) == ccw;
                    total += crossing(from, to, p.y, || beside(center, radius, right, p))?;
                }
            }
            Seg::Arc {
                a,
                b,
                center,
                radius,
                ccw,
                start,
                sweep,
            } => {
                // The poles the arc passes, in order; one at an end adds a
                // piece without height.
                let mut poles = [(0.25, radius), (0.75, -radius)].map(|(turn, rise)| {
                    let pole = turn * FULL_TURN;
                    let turned = if ccw { pole - start } else { start - pole };
                    (turned.rem_euclid(FULL_TURN), center.y + rise)
                });
                if poles[1].0 < poles[0].0 {
                    poles.swap(0, 1);
                }
                let mut from = a.y;
                let ends = poles
                    .iter()
                    .filter(|(turned, _)| *turned <= sweep)
                    .map(|&(_, height)| height)
                    .chain([b.y]);
                for to in ends {
                    let right = (to > from) == ccw;
                    total += crossing(from, to, p.y, || beside(center, radius, right, p))?;
                    from = to;
                }
            }
        }
    }
    Some(total)
}

/// Contribution of a piece between two heights; `right` decides whether it
/// passes the ray's height on the ray's side.
fn crossing(from: f64, to: f64, y: f64, right: impl Fn() -> Option<bool>) -> Option<i64> {
    let guard = 0.1 * EPS_OFF;
    if (y - from).abs() <= guard || (y - to).abs() <= guard {
        return None;
    }
    if (from < y) == (to < y) {
        return Some(0);
    }
    Some(match (right()?, to > from) {
        (false, _) => 0,
        (true, true) => 1,
        (true, false) => -1,
    })
}

/// Whether the right (or left) half of the circle passes `p`'s height to
/// the right of `p`.
fn beside(center: Point2, radius: f64, right: bool, p: Point2) -> Option<bool> {
    if right && p.x < center.x {
        return Some(true);
    }
    if !right && p.x >= center.x {
        return Some(false);
    }
    let v = I2::of(p).sub(I2::of(center));
    let outside = (v.x.square() + v.y.square() - ipt(radius).square()).sign()?;
    match outside {
        0 => None,
        outside => Some((outside > 0) != right),
    }
}

/// Enclosure of twice the signed area of a loop of bounded segments, about
/// its first vertex.
pub(super) fn doubled_area(segs: &[Seg]) -> Interval {
    let mut total = ipt(0.0);
    let Some((origin, _)) = segs.first().and_then(|seg| seg.ends()) else {
        return total;
    };
    let origin = I2::of(origin);
    for seg in segs {
        let Some((a, b)) = seg.ends() else { continue };
        total = total + I2::of(a).sub(origin).cross(I2::of(b).sub(origin));
        if let Seg::Arc {
            radius, ccw, sweep, ..
        } = *seg
        {
            // The sweep carries the rounding of two angles.
            let pad = 8.0 * f64::EPSILON * FULL_TURN;
            let sweep = ipt(sweep) + Interval::new(-pad, pad);
            let (sin, _) = crate::numeric::isincos(sweep);
            let cap = ipt(radius).square() * (sweep - sin);
            total = if ccw { total + cap } else { total - cap };
        }
    }
    total
}

/// Points of a segment at fixed fractions of it, its start first.
pub(super) fn samples(seg: Seg) -> impl Iterator<Item = Point2> {
    [0.0, 0.5, 0.25, 0.75, 0.125, 0.625]
        .into_iter()
        .map(move |f| along(seg, f))
}

/// The point at fraction `f` of a segment.
pub(super) fn along(seg: Seg, f: f64) -> Point2 {
    let polar = |center: Point2, radius: f64, angle: f64| {
        let (sin, cos) = kcore::math::sincos(angle);
        center + Vec2::new(radius * cos, radius * sin)
    };
    match seg {
        Seg::Line { a, b } => a + (b - a) * f,
        Seg::Arc { a, .. } if f == 0.0 => a,
        Seg::Arc {
            center,
            radius,
            ccw,
            start,
            sweep,
            ..
        } => polar(
            center,
            radius,
            if ccw {
                start + f * sweep
            } else {
                start - f * sweep
            },
        ),
        Seg::Circle { center, radius, .. } => polar(center, radius, f * FULL_TURN),
    }
}
