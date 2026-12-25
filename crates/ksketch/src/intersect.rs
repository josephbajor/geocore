//! Where two sketch curves meet, certified.
//!
//! Both curves are chains of smooth pieces ([`crate::profile`]). Pairs of
//! parameter intervals are subdivided until each is settled by one of three
//! proofs:
//!
//! * **Apart.** The chords are farther from each other than both curves'
//!   deviation from them plus the tolerance.
//! * **One crossing.** The cones of the two curves' directions over the
//!   intervals share no line. Then `a(u) - b(v)` vanishes at most once:
//!   Newton's method finds the place, and the residual there divided by the
//!   sine of the smallest angle between the cones bounds the distance to the
//!   true crossing. A place outside the intervals (with the proof extended
//!   to it) shows that they hold none.
//! * **One contact.** The directions may agree but the ranges of signed
//!   curvature do not overlap. Then the signed gap between the curves is
//!   strictly convex or concave, with one stationary pair of points; if the
//!   gap there is within tolerance the curves touch, and nowhere else over
//!   these intervals.
//!
//! Ends that lie on the other curve within tolerance are found first and
//! their neighborhoods settled by the same proofs one side at a time, so a
//! shared corner, a smooth join, and a T-junction are each one meeting.
//!
//! Whatever is settled by none of these (curves that overlap, or osculate:
//! touch with equal curvature) is refused with
//! [`SketchError::AmbiguousIntersection`] naming the place.

use core::f64::consts::PI;

use kcore::math::{atan2, sincos};

use crate::error::SketchError;
use crate::profile::ProfileSource;
use crate::profile::free::{
    MAX_HALVINGS, Piece, along, chords, cone, conic_pieces, disjoint, length, noise, point_chord,
    second_axis,
};
use crate::profile::geom::{Pt, cross, dist, dot, sub};
use crate::sketch::Sketch;
use crate::spline::evaluate;
use crate::system::sketch_scale;

/// Tolerance of a contact, relative to the size of the sketch: ten times
/// what the solver leaves.
pub const INTERSECTION_TOLERANCE: f64 = 1e-9;

/// How two curves meet at a point.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MeetingKind {
    /// Their directions there differ. (At an end of either curve this is a
    /// corner or a T-junction rather than a passage.)
    Crossing,
    /// They share a tangent there.
    Tangent,
}

/// One end of a curve.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CurveEnd {
    /// Parameter 0.
    Start,
    /// Parameter 1.
    End,
}

/// A point where two curves meet.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Meeting {
    /// The point, halfway between the two curves' own.
    pub point: [f64; 2],
    /// The curves truly meet within this distance of `point` (for a tangent
    /// contact: are both within it).
    pub bound: f64,
    /// Crossing or contact.
    pub kind: MeetingKind,
    /// Parameter on each curve, in the order they were given
    /// ([`Sketch::curve_point`]).
    pub at: [f64; 2],
    /// The end of each curve that lies there, if any.
    pub ends: [Option<CurveEnd>; 2],
}

/// Directions with a smaller sine between them are parallel.
const PARALLEL: f64 = 1e-6;

/// Interval length, relative to the size of the sketch, at which a pair no
/// proof has settled is given up.
const FINEST: f64 = 1e-7;

/// Interval pairs examined before giving up.
const MAX_CELLS: usize = 100_000;

/// Slack in a piece's parameter when deciding what lies on it.
const SLOP: f64 = 1e-9;

/// How far beyond its interval `[0, 1]` a piece is ever evaluated.
const REACH: f64 = 0.4;

/// A place on a chain: piece and parameter in it.
pub(crate) type Place = (usize, f64);

/// A curve as consecutive pieces.
#[derive(Debug, Clone)]
pub(crate) struct Chain {
    pub(crate) pieces: Vec<Piece>,
    /// Parameter at the start of each piece, and 1.
    breaks: Vec<f64>,
    /// The end continues at the start.
    pub(crate) closed: bool,
}

impl Chain {
    pub(crate) fn new(pieces: Vec<Piece>, closed: bool) -> Self {
        let n = pieces.len().max(1) as f64;
        let breaks = (0..=pieces.len()).map(|k| k as f64 / n).collect();
        Self {
            pieces,
            breaks,
            closed,
        }
    }

    pub(crate) fn parameter(&self, (piece, u): Place) -> f64 {
        let at = |k: usize| self.breaks.get(k).copied().unwrap_or(1.0);
        let (from, to) = (at(piece), at(piece + 1));
        if u >= 1.0 { to } else { from + u * (to - from) }
    }

    pub(crate) fn place(&self, t: f64) -> Place {
        let last = self.pieces.len().saturating_sub(1);
        let piece = self.breaks.partition_point(|&b| b <= t);
        let piece = piece.saturating_sub(1).min(last);
        let at = |k: usize| self.breaks.get(k).copied().unwrap_or(1.0);
        let u = (t - at(piece)) / (at(piece + 1) - at(piece));
        (piece, u.clamp(0.0, 1.0))
    }

    pub(crate) fn point(&self, (piece, u): Place) -> Pt {
        let p = self.pieces.get(piece);
        p.map_or([f64::NAN; 2], |p| p.point(u))
    }

    /// Direction of travel (not a unit vector).
    pub(crate) fn direction(&self, (piece, u): Place) -> Pt {
        let p = self.pieces.get(piece);
        p.map_or([f64::NAN; 2], |p| derivatives(p, u)[1])
    }

    /// The nearest place to `p`.
    pub(crate) fn nearest(&self, p: Pt) -> Place {
        let mut best = ((0, 0.0), dist(self.point((0, 0.0)), p));
        for (piece, shape) in self.pieces.iter().enumerate() {
            let mut stack = vec![(0.0, 1.0)];
            while let Some((from, to)) = stack.pop() {
                for u in [from, to, foot(shape, p, 0.5 * (from + to))] {
                    let d = dist(shape.point(u), p);
                    if d < best.1 {
                        best = ((piece, u), d);
                    }
                }
                let (a, b) = (shape.point(from), shape.point(to));
                let least = point_chord(p, a, b) - shape.deviation(from, to);
                if least < best.1 * (1.0 - 1e-12) && to - from > 1e-6 {
                    let mid = 0.5 * (from + to);
                    stack.extend([(mid, to), (from, mid)]);
                }
            }
        }
        best.0
    }

    /// Every place within `tol` of `p`, one per passage.
    fn places_at(&self, p: Pt, tol: f64) -> Vec<Place> {
        let mut out: Vec<Place> = Vec::new();
        for (piece, shape) in self.pieces.iter().enumerate() {
            let size = shape.corners();
            let size = dist(size[0], size[1]);
            let mut stack = vec![(0.0, 1.0)];
            while let Some((from, to)) = stack.pop() {
                let (a, b) = (shape.point(from), shape.point(to));
                if point_chord(p, a, b) - shape.deviation(from, to) > tol {
                    continue;
                }
                if to - from > 1e-2 && dist(a, b) + shape.deviation(from, to) > 1e-3 * size {
                    let mid = 0.5 * (from + to);
                    stack.extend([(mid, to), (from, mid)]);
                    continue;
                }
                let u = foot(shape, p, 0.5 * (from + to));
                let (gap, u) = [u, from, to]
                    .into_iter()
                    .map(|u| (dist(shape.point(u), p), u))
                    .fold((f64::INFINITY, u), |m, e| if e.0 < m.0 { e } else { m });
                let near =
                    |q: &Place| dist(self.point(*q), p) <= tol && self.joined(*q, (piece, u));
                if gap <= tol && !out.iter().any(near) {
                    out.push((piece, u));
                }
            }
        }
        out
    }

    /// Whether two places are next to each other along the chain.
    fn joined(&self, a: Place, b: Place) -> bool {
        let d = (self.parameter(a) - self.parameter(b)).abs();
        let near = 0.1 / self.pieces.len().max(1) as f64;
        d <= near || (self.closed && d >= 1.0 - near)
    }

    fn end(&self, at: CurveEnd) -> Place {
        match at {
            CurveEnd::Start => (0, 0.0),
            CurveEnd::End => (self.pieces.len().saturating_sub(1), 1.0),
        }
    }

    /// The parameter intervals leaving a place, one per direction of travel.
    fn sides(&self, (piece, u): Place, cuts: &[Vec<f64>]) -> Vec<Side> {
        let n = self.pieces.len();
        let empty = Vec::new();
        let cuts = |k: usize| cuts.get(k).unwrap_or(&empty);
        let mut out = Vec::new();
        let after = if u < 1.0 {
            Some((piece, u))
        } else if piece + 1 < n {
            Some((piece + 1, 0.0))
        } else {
            self.closed.then_some((0, 0.0))
        };
        let before = if u > 0.0 {
            Some((piece, u))
        } else if piece > 0 {
            Some((piece - 1, 1.0))
        } else {
            (self.closed && n > 0).then(|| (n - 1, 1.0))
        };
        if let Some((piece, from)) = after {
            let to = cuts(piece).iter().copied().find(|c| *c > from);
            out.push(Side {
                span: Span {
                    piece,
                    from,
                    to: to.unwrap_or(1.0),
                },
                backward: false,
            });
        }
        if let Some((piece, to)) = before {
            let from = cuts(piece).iter().rev().copied().find(|c| *c < to);
            out.push(Side {
                span: Span {
                    piece,
                    from: from.unwrap_or(0.0),
                    to,
                },
                backward: true,
            });
        }
        out
    }
}

/// A parameter interval of one piece.
#[derive(Debug, Clone, Copy)]
struct Span {
    piece: usize,
    from: f64,
    to: f64,
}

impl Span {
    fn mid(&self) -> f64 {
        0.5 * (self.from + self.to)
    }

    fn halves(&self) -> [Self; 2] {
        let mid = self.mid();
        [Self { to: mid, ..*self }, Self { from: mid, ..*self }]
    }

    fn within(&self, other: &Self) -> bool {
        self.piece == other.piece && self.from >= other.from && self.to <= other.to
    }

    fn holds(&self, u: f64) -> bool {
        u >= self.from - SLOP && u <= self.to + SLOP
    }

    /// The smallest interval with `u` in it as well; `None` too far out.
    fn reaching(&self, u: f64) -> Option<Self> {
        (-REACH..=1.0 + REACH).contains(&u).then(|| Self {
            from: self.from.min(u),
            to: self.to.max(u),
            ..*self
        })
    }
}

/// An interval left from one of its ends.
#[derive(Debug, Clone, Copy)]
struct Side {
    span: Span,
    backward: bool,
}

/// Point and first two derivatives.
fn derivatives(piece: &Piece, u: f64) -> [Pt; 3] {
    match piece {
        Piece::Line(a, b) => [piece.point(u), sub(*b, *a), [0.0; 2]],
        Piece::Conic {
            center,
            a,
            b,
            from,
            turn,
        } => {
            let (s, c) = sincos(from + turn * u);
            let r = along(along([0.0; 2], c, *a), s, *b);
            let d = along(along([0.0; 2], c, *b), -s, *a);
            [
                along(*center, 1.0, r),
                [turn * d[0], turn * d[1]],
                [-turn * turn * r[0], -turn * turn * r[1]],
            ]
        }
        Piece::Cubic(b) => evaluate(b, u),
    }
}

/// The parameter in `[0, 1]` nearest to `p` by Newton's method from `u`.
fn foot(piece: &Piece, p: Pt, mut u: f64) -> f64 {
    for _ in 0..40 {
        let [q, d, dd] = derivatives(piece, u);
        let v = sub(q, p);
        let speed = dot(d, d);
        let slope = speed + dot(v, dd);
        let slope = if slope > 0.1 * speed { slope } else { speed };
        if slope.is_nan() || slope <= 0.0 {
            break;
        }
        let next = (u - dot(v, d) / slope).clamp(0.0, 1.0);
        let step = (next - u).abs();
        u = next;
        if step <= 1e-16 {
            break;
        }
    }
    u
}

/// Lower and upper bound of the signed curvature over an interval (in the
/// direction of growing parameter).
fn curvatures(piece: &Piece, from: f64, to: f64) -> Option<(f64, f64)> {
    match piece {
        Piece::Line(..) => Some((0.0, 0.0)),
        Piece::Conic {
            a,
            b,
            from: t0,
            turn,
            ..
        } => {
            // |a||b| / |c'|^3 with |c'|^2 = |a|^2 sin^2 + |b|^2 cos^2,
            // monotone between multiples of a quarter turn.
            let (ra, rb) = (length(*a), length(*b));
            let (x, y) = (t0 + turn * from, t0 + turn * to);
            let (lo, hi) = (x.min(y), x.max(y));
            let speed = |t: f64| {
                let (s, c) = sincos(t);
                (ra * ra * s * s + rb * rb * c * c).sqrt()
            };
            let (mut slow, mut fast) = (speed(lo).min(speed(hi)), speed(lo).max(speed(hi)));
            let quarter = (lo / (0.5 * PI)).ceil();
            for k in 0..4 {
                let t = (quarter + f64::from(k)) * 0.5 * PI;
                if t <= hi {
                    (slow, fast) = (slow.min(speed(t)), fast.max(speed(t)));
                }
            }
            let sign = (cross(*a, *b) * turn).signum();
            let bend = |v: f64| sign * ra * rb / (v * v * v);
            let (p, q) = (bend(slow), bend(fast));
            Some((p.min(q), p.max(q)))
        }
        Piece::Cubic(b) => {
            let [_, d0, dd0] = evaluate(b, from);
            let [_, d1, dd1] = evaluate(b, to);
            let w = to - from;
            // Bézier points of the derivative over the interval, and of the
            // quadratic b' x b''.
            let hull = [d0, along(d0, 0.5 * w, dd0), d1];
            let [_, dm, ddm] = evaluate(b, 0.5 * (from + to));
            let (n0, nm, n1) = (cross(d0, dd0), cross(dm, ddm), cross(d1, dd1));
            let middle = 2.0 * nm - 0.5 * (n0 + n1);
            let (lo, hi) = (n0.min(n1).min(middle), n0.max(n1).max(middle));
            let sum = [
                hull.iter().map(|v| v[0]).sum::<f64>(),
                hull.iter().map(|v| v[1]).sum::<f64>(),
            ];
            let size = length(sum);
            let slow = hull
                .iter()
                .fold(f64::INFINITY, |m, v| m.min(dot(*v, sum) / size));
            let fast = hull.iter().fold(0.0, |m, v| f64::max(m, length(*v)));
            if slow.is_nan() || slow <= 0.0 {
                return None;
            }
            let cube = |v: f64| v * v * v;
            let least = if lo < 0.0 { cube(slow) } else { cube(fast) };
            let most = if hi > 0.0 { cube(slow) } else { cube(fast) };
            Some((lo / least, hi / most))
        }
    }
}

fn flipped((right, left): (Pt, Pt)) -> (Pt, Pt) {
    let turn = |v: Pt| [-v[0], -v[1]];
    (turn(right), turn(left))
}

/// A meeting found, by places.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Hit {
    pub(crate) point: Pt,
    pub(crate) bound: f64,
    pub(crate) kind: MeetingKind,
    pub(crate) places: [Place; 2],
    pub(crate) ends: [Option<CurveEnd>; 2],
}

/// How two intervals were settled.
enum Settled {
    Hit(Hit),
    Clear,
    Open,
}

struct Search<'a> {
    a: &'a Chain,
    b: &'a Chain,
    tol: f64,
    noise: f64,
    finest: f64,
}

impl Search<'_> {
    fn shapes(&self, a: &Span, b: &Span) -> Option<(&Piece, &Piece)> {
        Some((self.a.pieces.get(a.piece)?, self.b.pieces.get(b.piece)?))
    }

    /// Smallest sine between directions over the two intervals; `None` if
    /// they may share a line.
    fn angle(&self, a: &Span, b: &Span) -> Option<f64> {
        let (pa, pb) = self.shapes(a, b)?;
        let ca = cone(&pa.directions(a.from, a.to))?;
        let cb = cone(&pb.directions(b.from, b.to))?;
        (disjoint(ca, cb) && disjoint(ca, flipped(cb))).then(|| {
            let sine = |x: Pt, y: Pt| cross(x, y).abs() / (length(x) * length(y));
            sine(ca.0, cb.0)
                .min(sine(ca.0, cb.1))
                .min(sine(ca.1, cb.0))
                .min(sine(ca.1, cb.1))
        })
    }

    /// Whether the signed curvatures stay apart over the two intervals,
    /// `b`'s taken along `a`'s direction. Both must turn little enough for
    /// "along" to have a meaning.
    fn curves_apart(&self, a: &Span, b: &Span, opposite: bool) -> bool {
        let Some((pa, pb)) = self.shapes(a, b) else {
            return false;
        };
        let cones = [
            cone(&pa.directions(a.from, a.to)),
            cone(&pb.directions(b.from, b.to)),
        ];
        let narrow = cones
            .iter()
            .all(|c| c.is_some_and(|(r, l)| dot(r, l) > 0.5 * length(r) * length(l)));
        let bends = curvatures(pa, a.from, a.to).zip(curvatures(pb, b.from, b.to));
        let Some(((a0, a1), (b0, b1))) = bends.filter(|_| narrow) else {
            return false;
        };
        let (b0, b1) = if opposite { (-b1, -b0) } else { (b0, b1) };
        let size = a0.abs().max(a1.abs()).max(b0.abs()).max(b1.abs());
        a0 - b1 > 1e-9 * size || b0 - a1 > 1e-9 * size
    }

    fn hit(&self, a: Place, b: Place, bound: f64, kind: MeetingKind) -> Hit {
        let (p, q) = (self.a.point(a), self.b.point(b));
        Hit {
            point: [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1])],
            bound,
            kind,
            places: [a, b],
            ends: [None, None],
        }
    }

    /// The one crossing of two intervals whose directions share no line.
    fn crossing(&self, a: &Span, b: &Span) -> Settled {
        let Some((pa, pb)) = self.shapes(a, b) else {
            return Settled::Clear;
        };
        let (mut u, mut v) = (a.mid(), b.mid());
        let mut residual = f64::INFINITY;
        for _ in 0..30 {
            let ([p, d, _], [q, e, _]) = (derivatives(pa, u), derivatives(pb, v));
            let r = sub(q, p);
            let now = length(r);
            if now <= self.noise || (now <= 64.0 * self.noise && now >= residual) {
                residual = now;
                break;
            }
            residual = now;
            let det = cross(d, e);
            let (du, dv) = (cross(r, e) / det, cross(r, d) / det);
            (u, v) = (u + du, v + dv);
            if !(u.abs() <= 3.0 && v.abs() <= 3.0) {
                return Settled::Open;
            }
        }
        if residual > 64.0 * self.noise {
            return Settled::Open;
        }
        let hull = a.reaching(u).zip(b.reaching(v));
        let Some(sine) = hull.and_then(|(a, b)| self.angle(&a, &b)) else {
            return Settled::Open;
        };
        if !(a.holds(u) && b.holds(v)) {
            return Settled::Clear;
        }
        let places = [(a.piece, u.clamp(0.0, 1.0)), (b.piece, v.clamp(0.0, 1.0))];
        let bound = (residual + 2.0 * self.noise) / sine;
        let kind = if sine > PARALLEL {
            MeetingKind::Crossing
        } else {
            MeetingKind::Tangent
        };
        Settled::Hit(self.hit(places[0], places[1], bound, kind))
    }

    /// The one contact of two intervals whose curvatures stay apart.
    fn contact(&self, a: &Span, b: &Span) -> Settled {
        let Some((pa, pb)) = self.shapes(a, b) else {
            return Settled::Clear;
        };
        let (mut u, mut v) = (a.mid(), b.mid());
        let mut settled = false;
        for _ in 0..30 {
            let ([p, d, dd], [q, e, ee]) = (derivatives(pa, u), derivatives(pb, v));
            let r = sub(p, q);
            // The gap is normal to `a`, and the directions agree.
            let (f, g) = (dot(r, d), cross(d, e));
            let (fu, fv) = (dot(d, d) + dot(r, dd), -dot(e, d));
            let (gu, gv) = (cross(dd, e), cross(d, ee));
            let det = fu * gv - fv * gu;
            let (du, dv) = ((f * gv - fv * g) / det, (fu * g - f * gu) / det);
            (u, v) = (u - du, v - dv);
            if !(u.abs() <= 3.0 && v.abs() <= 3.0) {
                return Settled::Open;
            }
            if du.abs() + dv.abs() <= 1e-13 {
                settled = true;
                break;
            }
        }
        let hull = a.reaching(u).zip(b.reaching(v));
        let opposite = dot(derivatives(pa, u)[1], derivatives(pb, v)[1]) < 0.0;
        if !settled || !hull.is_some_and(|(a, b)| self.curves_apart(&a, &b, opposite)) {
            return Settled::Open;
        }
        let gap = dist(pa.point(u), pb.point(v));
        if gap > self.tol {
            return Settled::Open;
        }
        if !(a.holds(u) && b.holds(v)) {
            return Settled::Clear;
        }
        let places = [(a.piece, u.clamp(0.0, 1.0)), (b.piece, v.clamp(0.0, 1.0))];
        let bound = gap + 2.0 * self.noise;
        Settled::Hit(self.hit(places[0], places[1], bound, MeetingKind::Tangent))
    }

    /// Intervals leaving a meeting over which the curves meet only there.
    fn cover(&self, a: Side, b: Side) -> Option<(Span, Span)> {
        let (pa, pb) = self.shapes(&a.span, &b.span)?;
        let leaving = |piece: &Piece, side: &Side| {
            let c = cone(&piece.directions(side.span.from, side.span.to))?;
            Some(if side.backward { flipped(c) } else { c })
        };
        let shrunk = |side: Side| {
            let [first, second] = side.span.halves();
            let span = if side.backward { second } else { first };
            Side { span, ..side }
        };
        let (mut a, mut b) = (a, b);
        for _ in 0..MAX_HALVINGS {
            let cones = leaving(pa, &a).zip(leaving(pb, &b));
            if cones.is_some_and(|(ca, cb)| disjoint(ca, cb))
                || self.curves_apart(&a.span, &b.span, a.backward != b.backward)
            {
                return Some((a.span, b.span));
            }
            (a, b) = (shrunk(a), shrunk(b));
        }
        None
    }

    /// Meetings at ends of either curve.
    fn at_ends(&self) -> Vec<Hit> {
        let mut out: Vec<Hit> = Vec::new();
        for (own, other, k) in [(self.a, self.b, 0), (self.b, self.a, 1)] {
            for end in [CurveEnd::Start, CurveEnd::End] {
                if own.closed {
                    continue;
                }
                let at = own.end(end);
                for place in other.places_at(own.point(at), self.tol) {
                    let (a, b) = if k == 0 { (at, place) } else { (place, at) };
                    let (d, e) = (self.a.direction(a), self.b.direction(b));
                    let sine = cross(d, e).abs() / (length(d) * length(e));
                    let kind = if sine > PARALLEL {
                        MeetingKind::Crossing
                    } else {
                        MeetingKind::Tangent
                    };
                    let gap = dist(self.a.point(a), self.b.point(b));
                    let bound = match kind {
                        MeetingKind::Crossing => (gap + 2.0 * self.noise) / sine,
                        MeetingKind::Tangent => gap + 2.0 * self.noise,
                    };
                    let mut hit = self.hit(a, b, bound, kind);
                    if let Some(slot) = hit.ends.get_mut(k) {
                        *slot = Some(end);
                    }
                    let known = out.iter_mut().find(|h| self.same(h, &hit));
                    match known {
                        None => out.push(hit),
                        Some(h) => {
                            // An end of both: exactly at both ends.
                            for i in 0..2 {
                                if h.ends[i].is_none() && hit.ends[i].is_some() {
                                    h.ends[i] = hit.ends[i];
                                    h.places[i] = hit.places[i];
                                }
                            }
                        }
                    }
                }
            }
        }
        out
    }

    fn same(&self, p: &Hit, q: &Hit) -> bool {
        dist(p.point, q.point) <= 8.0 * self.tol + p.bound + q.bound
            && self.a.joined(p.places[0], q.places[0])
            && self.b.joined(p.places[1], q.places[1])
    }

    /// Every meeting, or a place that could not be settled.
    fn run(&self) -> Result<Vec<Hit>, Pt> {
        let mut hits = self.at_ends();
        let mut cuts = [
            vec![Vec::new(); self.a.pieces.len()],
            vec![Vec::new(); self.b.pieces.len()],
        ];
        for hit in &hits {
            for (cuts, (piece, u)) in cuts.iter_mut().zip(hit.places) {
                if let Some(list) = cuts.get_mut(piece) {
                    list.push(u);
                }
            }
        }
        for list in cuts.iter_mut().flatten() {
            list.sort_by(f64::total_cmp);
            list.dedup();
        }
        let mut covered = Vec::new();
        for hit in &hits {
            for a in self.a.sides(hit.places[0], &cuts[0]) {
                for b in self.b.sides(hit.places[1], &cuts[1]) {
                    covered.push(self.cover(a, b).ok_or(hit.point)?);
                }
            }
        }
        let spans = |cuts: &[Vec<f64>]| {
            let mut out = Vec::new();
            for (piece, cuts) in cuts.iter().enumerate() {
                let mut from = 0.0;
                for to in cuts.iter().copied().chain([1.0]) {
                    if to > from {
                        out.push(Span { piece, from, to });
                        from = to;
                    }
                }
            }
            out
        };
        let (of_a, of_b) = (spans(&cuts[0]), spans(&cuts[1]));
        let mut stack: Vec<(Span, Span)> = of_a
            .iter()
            .rev()
            .flat_map(|a| of_b.iter().rev().map(move |b| (*a, *b)))
            .collect();
        let mut examined = 0;
        while let Some((a, b)) = stack.pop() {
            let known = |(ca, cb): &(Span, Span)| a.within(ca) && b.within(cb);
            let Some((pa, pb)) = self.shapes(&a, &b) else {
                continue;
            };
            if covered.iter().any(known) {
                continue;
            }
            let ca = [pa.point(a.from), pa.point(a.to)];
            let cb = [pb.point(b.from), pb.point(b.to)];
            let (da, db) = (pa.deviation(a.from, a.to), pb.deviation(b.from, b.to));
            let (gap, _) = chords(ca, cb);
            if gap - da - db - 2.0 * self.noise > self.tol {
                continue;
            }
            let settled = if self.angle(&a, &b).is_some() {
                self.crossing(&a, &b)
            } else {
                match [false, true]
                    .into_iter()
                    .find(|&opposite| self.curves_apart(&a, &b, opposite))
                {
                    Some(_) => self.contact(&a, &b),
                    None => Settled::Open,
                }
            };
            match settled {
                Settled::Clear => continue,
                Settled::Hit(hit) => {
                    if !hits.iter().any(|h| self.same(h, &hit)) {
                        hits.push(hit);
                    }
                    continue;
                }
                Settled::Open => {}
            }
            examined += 1;
            let (la, lb) = (dist(ca[0], ca[1]) + da, dist(cb[0], cb[1]) + db);
            let large = la.max(lb);
            if large.is_nan() || large <= self.finest || examined > MAX_CELLS {
                return Err(along(ca[0], 0.5, sub(ca[1], ca[0])));
            }
            for k in [1, 0] {
                stack.push(if la >= lb {
                    (a.halves()[k], b)
                } else {
                    (a, b.halves()[k])
                });
            }
        }
        let key = |h: &Hit| h.places;
        hits.sort_by(|p, q| {
            let ([a, b], [c, d]) = (key(p), key(q));
            let order = |x: Place, y: Place| x.0.cmp(&y.0).then(x.1.total_cmp(&y.1));
            order(a, c).then(order(b, d))
        });
        Ok(hits)
    }
}

/// Every meeting of two chains; `Err` names a place that is undecided.
pub(crate) fn meetings(a: &Chain, b: &Chain, scale: f64) -> Result<Vec<Hit>, Pt> {
    let search = Search {
        a,
        b,
        tol: INTERSECTION_TOLERANCE * scale,
        noise: noise(&[&a.pieces, &b.pieces]),
        finest: FINEST * scale,
    };
    search.run()
}

impl Sketch {
    /// The curve as a chain of pieces over its span.
    pub(crate) fn chain(&self, curve: ProfileSource) -> Result<Chain, SketchError> {
        let at = |p| self.point(p).map(|p| [p.x, p.y]);
        let round = |center: Pt, a: Pt, b: Pt, start: Pt, end: Pt| {
            let frame = |p: Pt| {
                let v = sub(p, center);
                [dot(v, a) / dot(a, a), dot(v, b) / dot(b, b)]
            };
            let (u, v) = (frame(start), frame(end));
            let sweep = atan2(cross(u, v), dot(u, v));
            let sweep = if sweep <= 0.0 {
                sweep + 2.0 * PI
            } else {
                sweep
            };
            Chain::new(conic_pieces(center, a, b, atan2(u[1], u[0]), sweep), false)
        };
        let full =
            |center: Pt, a: Pt, b: Pt| Chain::new(conic_pieces(center, a, b, 0.0, 2.0 * PI), true);
        let axes = |id| {
            let e = self.ellipse(id)?;
            let center = at(e.center)?;
            let axis = sub(at(e.vertex)?, center);
            Ok::<_, SketchError>((center, axis, second_axis(axis, e.minor)))
        };
        Ok(match curve {
            ProfileSource::Line(id) => {
                let l = self.line(id)?;
                Chain::new(vec![Piece::Line(at(l.start)?, at(l.end)?)], false)
            }
            ProfileSource::Circle(id) => {
                let c = self.circle(id)?;
                full(at(c.center)?, [c.radius, 0.0], [0.0, c.radius])
            }
            ProfileSource::Arc(id) => {
                let arc = self.arc(id)?;
                let (c, s, e) = (at(arc.center)?, at(arc.start)?, at(arc.end)?);
                let r = dist(c, s);
                round(c, [r, 0.0], [0.0, r], s, e)
            }
            ProfileSource::Ellipse(id) => {
                let (center, a, b) = axes(id)?;
                full(center, a, b)
            }
            ProfileSource::EllipticArc(id) => {
                let arc = self.elliptic_arc(id)?;
                let (center, a, b) = axes(arc.ellipse)?;
                round(center, a, b, at(arc.start)?, at(arc.end)?)
            }
            ProfileSource::Spline(id) => {
                let ends = self.spline(id)?.points.clone();
                let curve = self.spline_curve(id)?;
                let total = curve.breaks.last().copied().unwrap_or(1.0);
                let mut chain = Chain::new(
                    curve.pieces.iter().map(|b| Piece::Cubic(*b)).collect(),
                    ends.first() == ends.last(),
                );
                chain.breaks = curve.breaks.iter().map(|t| t / total).collect();
                chain
            }
        })
    }

    pub(crate) fn size(&self) -> f64 {
        sketch_scale(self)
    }

    /// The point of a curve at `t` in `[0, 1]`: along a line; by
    /// counter-clockwise angle along arcs, and along circles and ellipses
    /// from the x axis or the vertex (the ellipse's angle is that of the
    /// circle it is stretched from); along a spline by its own parameter.
    pub fn curve_point(&self, curve: ProfileSource, t: f64) -> Result<[f64; 2], SketchError> {
        if !(0.0..=1.0).contains(&t) {
            return Err(SketchError::InvalidValue { value: t });
        }
        let chain = self.chain(curve)?;
        Ok(chain.point(chain.place(t)))
    }

    /// The parameter of the point of a curve nearest to `near`
    /// ([`Self::curve_point`]).
    pub fn nearest_parameter(
        &self,
        curve: ProfileSource,
        near: [f64; 2],
    ) -> Result<f64, SketchError> {
        if let Some(&value) = near.iter().find(|v| !v.is_finite()) {
            return Err(SketchError::InvalidValue { value });
        }
        let chain = self.chain(curve)?;
        Ok(chain.parameter(chain.nearest(near)))
    }

    /// Every point where two curves meet within their spans, in order along
    /// `a` ([`crate::intersect`]). Refused with
    /// [`SketchError::AmbiguousIntersection`] where they overlap or touch
    /// too closely to tell.
    pub fn intersections(
        &self,
        a: ProfileSource,
        b: ProfileSource,
    ) -> Result<Vec<Meeting>, SketchError> {
        if a == b {
            return Err(SketchError::DegenerateReference);
        }
        let (ca, cb) = (self.chain(a)?, self.chain(b)?);
        let hits =
            meetings(&ca, &cb, self.size()).map_err(|near| SketchError::AmbiguousIntersection {
                first: a,
                second: b,
                near,
            })?;
        Ok(hits
            .into_iter()
            .map(|h| Meeting {
                point: h.point,
                bound: h.bound,
                kind: h.kind,
                at: [ca.parameter(h.places[0]), cb.parameter(h.places[1])],
                ends: h.ends,
            })
            .collect())
    }
}
