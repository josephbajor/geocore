//! Certified decisions for pairs of segments where one is an ellipse arc or
//! a spline.
//!
//! A segment is a chain of *pieces*: a line, an arc of an ellipse of at
//! most a quarter turn, or a cubic. Over any parameter interval a piece lies
//! within a computed *deviation* of its chord (the sagitta of the circle arc
//! it is the affine image of, or `max |B''| w^2 / 8`), so the distance of
//! two chords minus both deviations bounds the distance of the pieces from
//! below. Two segments are clear when subdivision proves every pair of
//! intervals more than `tol` apart.
//!
//! Near a shared junction they are not. There the derivatives over an
//! interval next to it span a cone; when the cones in which the two pieces
//! leave the junction meet only at zero, the pieces meet nowhere else over
//! those intervals (`a(u) - b(v)` is a difference of cone elements), however
//! acute the corner. A smooth join leaves in opposite directions, so it is
//! covered too; a cusp (both leave the same way) is refused.
//!
//! What cannot be proven clear is a conflict: [`Contact::Crossing`] when two
//! chords cross by more than `tol` beyond both deviations, otherwise
//! [`Contact::Near`].

use core::f64::consts::PI;

use kcore::math::{atan2, sincos};

use super::contact::Contact;
use super::geom::{Pt, Seg, Shape, cross, dist, dot, sub};
use crate::spline::{chord_deviation, evaluate};

/// One smooth piece over the parameter interval `[0, 1]`.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Piece {
    Line(Pt, Pt),
    /// `center + a cos t + b sin t`, `t = from + turn * u`, `a ⟂ b`,
    /// `|turn| <= π / 2`.
    Conic {
        center: Pt,
        a: Pt,
        b: Pt,
        from: f64,
        turn: f64,
    },
    Cubic([Pt; 4]),
}

pub(crate) fn along(a: Pt, k: f64, d: Pt) -> Pt {
    [a[0] + k * d[0], a[1] + k * d[1]]
}

pub(crate) fn length(v: Pt) -> f64 {
    dot(v, v).sqrt()
}

impl Piece {
    pub(crate) fn point(&self, u: f64) -> Pt {
        match self {
            Self::Line(a, b) => along(*a, u, sub(*b, *a)),
            Self::Conic {
                center,
                a,
                b,
                from,
                turn,
            } => {
                let (s, c) = sincos(from + turn * u);
                along(along(*center, c, *a), s, *b)
            }
            Self::Cubic(b) => evaluate(b, u)[0],
        }
    }

    /// Bound on the distance of any point over `[u0, u1]` from the chord.
    pub(crate) fn deviation(&self, u0: f64, u1: f64) -> f64 {
        match self {
            Self::Line(..) => 0.0,
            Self::Conic { a, b, turn, .. } => {
                // 1 - cos x = 2 sin^2 (x / 2)
                let (s, _) = sincos(0.25 * turn * (u1 - u0));
                length(*a).max(length(*b)) * 2.0 * s * s
            }
            Self::Cubic(b) => chord_deviation(b, u0, u1),
        }
    }

    /// Vectors whose cone holds every derivative over `[u0, u1]`.
    pub(crate) fn directions(&self, u0: f64, u1: f64) -> Vec<Pt> {
        match self {
            Self::Line(a, b) => vec![sub(*b, *a)],
            Self::Conic {
                a, b, from, turn, ..
            } => [u0, u1]
                .into_iter()
                .map(|u| {
                    let (s, c) = sincos(from + turn * u);
                    let k = if *turn < 0.0 { -1.0 } else { 1.0 };
                    [k * (c * b[0] - s * a[0]), k * (c * b[1] - s * a[1])]
                })
                .collect(),
            Self::Cubic(b) => {
                // The derivative is quadratic: its Bézier points over the
                // interval are the end values and the end tangents' meet.
                let [_, d0, dd0] = evaluate(b, u0);
                let [_, d1, _] = evaluate(b, u1);
                vec![d0, along(d0, 0.5 * (u1 - u0), dd0), d1]
            }
        }
    }

    fn split(&self) -> [Self; 2] {
        match self {
            Self::Line(a, b) => {
                let m = along(*a, 0.5, sub(*b, *a));
                [Self::Line(*a, m), Self::Line(m, *b)]
            }
            Self::Conic {
                center,
                a,
                b,
                from,
                turn,
            } => [0.0, 0.5].map(|k| Self::Conic {
                center: *center,
                a: *a,
                b: *b,
                from: from + k * turn,
                turn: 0.5 * turn,
            }),
            Self::Cubic([p, q, r, s]) => {
                let mid = |a: Pt, b: Pt| [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
                let (pq, qr, rs) = (mid(*p, *q), mid(*q, *r), mid(*r, *s));
                let (l, k) = (mid(pq, qr), mid(qr, rs));
                let m = mid(l, k);
                [Self::Cubic([*p, pq, l, m]), Self::Cubic([m, k, rs, *s])]
            }
        }
    }

    /// Twice the area swept from the origin: `∫ p × dp`.
    pub(crate) fn sweep_area(&self) -> f64 {
        match self {
            Self::Line(a, b) => cross(*a, *b),
            Self::Conic {
                center, a, b, turn, ..
            } => cross(*a, *b) * turn + cross(*center, sub(self.point(1.0), self.point(0.0))),
            Self::Cubic([p, q, r, s]) => {
                0.6 * (cross(*p, *q) + cross(*r, *s))
                    + 0.3 * (cross(*p, *r) + cross(*q, *r) + cross(*q, *s))
                    + 0.1 * cross(*p, *s)
            }
        }
    }

    /// Corners of a box around the piece.
    pub(crate) fn corners(&self) -> [Pt; 2] {
        match self {
            Self::Line(a, b) => [*a, *b],
            Self::Conic { center, a, b, .. } => {
                let r = [0, 1].map(|k| (a[k] * a[k] + b[k] * b[k]).sqrt());
                [along(*center, -1.0, r), along(*center, 1.0, r)]
            }
            Self::Cubic(b) => {
                let bound = |k: usize, f: fn(f64, f64) -> f64| {
                    b.iter().map(|p| p[k]).reduce(f).unwrap_or(f64::NAN)
                };
                [
                    [bound(0, f64::min), bound(1, f64::min)],
                    [bound(0, f64::max), bound(1, f64::max)],
                ]
            }
        }
    }
}

/// The pieces of the ellipse arc from angle `from` through `sweep` (of
/// either sign).
pub(crate) fn conic_pieces(center: Pt, a: Pt, b: Pt, from: f64, sweep: f64) -> Vec<Piece> {
    let n = (sweep.abs() / (0.5 * PI)).ceil().clamp(1.0, 4.0) as usize;
    let turn = sweep / n as f64;
    (0..n)
        .map(|k| Piece::Conic {
            center,
            a,
            b,
            from: from + turn * k as f64,
            turn,
        })
        .collect()
}

/// The pieces of a segment in traversal order.
pub(crate) fn pieces(seg: &Seg) -> Vec<Piece> {
    let round = |center: Pt, a: Pt, b: Pt, ccw: bool| {
        let frame = |p: Pt| {
            let v = sub(p, center);
            [dot(v, a) / dot(a, a), dot(v, b) / dot(b, b)]
        };
        let (u, v) = (frame(seg.start), frame(seg.end));
        let from = atan2(u[1], u[0]);
        let mut sweep = atan2(cross(u, v), dot(u, v));
        if ccw && sweep <= 0.0 {
            sweep += 2.0 * PI;
        } else if !ccw && sweep >= 0.0 {
            sweep -= 2.0 * PI;
        }
        conic_pieces(center, a, b, from, sweep)
    };
    let full = |center: Pt, a: Pt, b: Pt, ccw: bool| {
        conic_pieces(center, a, b, 0.0, if ccw { 2.0 * PI } else { -2.0 * PI })
    };
    match seg.shape {
        Shape::Line => vec![Piece::Line(seg.start, seg.end)],
        Shape::Arc {
            center,
            radius,
            ccw,
        } => round(center, [radius, 0.0], [0.0, radius], ccw),
        Shape::Circle {
            center,
            radius,
            ccw,
        } => full(center, [radius, 0.0], [0.0, radius], ccw),
        Shape::EllipticArc {
            center,
            axis,
            minor,
            ccw,
        } => round(center, axis, second_axis(axis, minor), ccw),
        Shape::Ellipse {
            center,
            axis,
            minor,
            ccw,
        } => full(center, axis, second_axis(axis, minor), ccw),
        Shape::Spline => seg
            .curve
            .iter()
            .flat_map(|c| c.pieces.iter().map(|b| Piece::Cubic(*b)))
            .collect(),
    }
}

/// The semi-axis a quarter turn counter-clockwise from `axis`.
pub(crate) fn second_axis(axis: Pt, minor: f64) -> Pt {
    let k = minor / length(axis);
    [-axis[1] * k, axis[0] * k]
}

pub(crate) fn point_chord(p: Pt, a: Pt, b: Pt) -> f64 {
    let d = sub(b, a);
    let len2 = dot(d, d);
    if len2 == 0.0 {
        return dist(p, a);
    }
    dist(p, along(a, (dot(sub(p, a), d) / len2).clamp(0.0, 1.0), d))
}

/// Signed distances of `p` and `q` from the carrier of chord `a b`.
fn sides(a: Pt, b: Pt, p: Pt, q: Pt) -> [f64; 2] {
    let d = sub(b, a);
    let n = length(d);
    [cross(d, sub(p, a)) / n, cross(d, sub(q, a)) / n]
}

/// Distance of two chords, and by how much they cross (each chord's ends on
/// both sides of the other's carrier), zero if they do not.
pub(crate) fn chords(a: [Pt; 2], b: [Pt; 2]) -> (f64, f64) {
    let [s0, s1] = sides(a[0], a[1], b[0], b[1]);
    let [t0, t1] = sides(b[0], b[1], a[0], a[1]);
    if s0 * s1 < 0.0 && t0 * t1 < 0.0 {
        let depth = s0.abs().min(s1.abs()).min(t0.abs()).min(t1.abs());
        return (0.0, depth);
    }
    let gap = point_chord(a[0], b[0], b[1])
        .min(point_chord(a[1], b[0], b[1]))
        .min(point_chord(b[0], a[0], a[1]))
        .min(point_chord(b[1], a[0], a[1]));
    (gap, 0.0)
}

/// Relative slack of cone comparisons.
const CONE_SLACK: f64 = 1e-12;

/// Boundary rays `(clockwise, counter-clockwise)` of the cone spanned by
/// `v`; `None` unless it is narrower than a half turn.
pub(crate) fn cone(v: &[Pt]) -> Option<(Pt, Pt)> {
    let after = |a: Pt, b: Pt| cross(a, b) >= -CONE_SLACK * length(a) * length(b);
    let extreme = |ahead: &dyn Fn(Pt, Pt) -> bool| {
        v.iter()
            .copied()
            .find(|&a| length(a) > 0.0 && v.iter().all(|&b| ahead(a, b)))
    };
    let right = extreme(&after)?;
    let left = extreme(&|a, b| after(b, a))?;
    let forward = v
        .iter()
        .all(|&a| length(a) > 0.0 && dot(a, right) > -0.99 * length(a) * length(right));
    forward.then_some((right, left))
}

/// Whether two cones meet at zero only.
pub(crate) fn disjoint(a: (Pt, Pt), b: (Pt, Pt)) -> bool {
    let inside = |x: Pt, (r, l): (Pt, Pt)| {
        let slack = |v: Pt| CONE_SLACK * length(x) * length(v);
        // A cone of one ray holds only that direction, not its opposite.
        cross(r, x) >= -slack(r)
            && cross(x, l) >= -slack(l)
            && dot(x, r) / length(r) + dot(x, l) / length(l) > 0.0
    };
    !(inside(a.0, b) || inside(a.1, b) || inside(b.0, a) || inside(b.1, a))
}

/// A parameter interval of one piece of a chain.
#[derive(Debug, Clone, Copy)]
struct Span {
    piece: usize,
    from: f64,
    to: f64,
}

impl Span {
    fn within(&self, other: &Span) -> bool {
        self.piece == other.piece && self.from >= other.from && self.to <= other.to
    }

    fn halves(&self) -> [Self; 2] {
        let mid = 0.5 * (self.from + self.to);
        [Self { to: mid, ..*self }, Self { from: mid, ..*self }]
    }
}

/// Interval halvings tried before a junction or a self-check gives up.
pub(crate) const MAX_HALVINGS: usize = 40;

/// Interval pairs examined before a pair of segments counts as unresolved.
const MAX_CELLS: usize = 200_000;

/// Intervals next to a shared junction over which the chains provably meet
/// only there. `end_a` tells whether the junction ends `a` (else starts it).
fn junction(a: &[Piece], b: &[Piece], end_a: bool, end_b: bool) -> Option<(Span, Span)> {
    let leaving = |chain: &[Piece], end: bool, width: f64| {
        let piece = if end { chain.len().checked_sub(1)? } else { 0 };
        let span = if end {
            Span {
                piece,
                from: 1.0 - width,
                to: 1.0,
            }
        } else {
            Span {
                piece,
                from: 0.0,
                to: width,
            }
        };
        let k = if end { -1.0 } else { 1.0 };
        let rays: Vec<Pt> = chain
            .get(piece)?
            .directions(span.from, span.to)
            .into_iter()
            .map(|d| [k * d[0], k * d[1]])
            .collect();
        Some((span, cone(&rays)))
    };
    let mut width = 1.0;
    for _ in 0..MAX_HALVINGS {
        let (sa, ca) = leaving(a, end_a, width)?;
        let (sb, cb) = leaving(b, end_b, width)?;
        if let (Some(ca), Some(cb)) = (ca, cb)
            && disjoint(ca, cb)
        {
            return Some((sa, sb));
        }
        width *= 0.5;
    }
    None
}

/// How two chains meet away from the given shared ends (`(true, false)`:
/// the end of `a` is the start of `b`).
fn chains(a: &[Piece], b: &[Piece], joints: &[(bool, bool)], tol: f64, noise: f64) -> Contact {
    let mut covered = Vec::with_capacity(joints.len());
    for &(end_a, end_b) in joints {
        match junction(a, b, end_a, end_b) {
            Some(spans) => covered.push(spans),
            None => return Contact::Near,
        }
    }
    let whole = |piece| Span {
        piece,
        from: 0.0,
        to: 1.0,
    };
    let mut stack: Vec<(Span, Span)> = (0..a.len())
        .rev()
        .flat_map(|i| (0..b.len()).rev().map(move |j| (whole(i), whole(j))))
        .collect();
    let mut examined = 0;
    while let Some((sa, sb)) = stack.pop() {
        if covered
            .iter()
            .any(|(ca, cb)| sa.within(ca) && sb.within(cb))
        {
            continue;
        }
        let (Some(pa), Some(pb)) = (a.get(sa.piece), b.get(sb.piece)) else {
            continue;
        };
        let ca = [pa.point(sa.from), pa.point(sa.to)];
        let cb = [pb.point(sb.from), pb.point(sb.to)];
        let (da, db) = (
            pa.deviation(sa.from, sa.to) + noise,
            pb.deviation(sb.from, sb.to) + noise,
        );
        let (gap, depth) = chords(ca, cb);
        if gap - da - db > tol {
            continue;
        }
        if depth > da + db + tol {
            return Contact::Crossing;
        }
        examined += 1;
        let (la, lb) = (dist(ca[0], ca[1]), dist(cb[0], cb[1]));
        // Also catches non-finite data: not provably clear.
        let resolvable = la.max(lb) > 0.5 * tol && la.is_finite() && lb.is_finite();
        if !resolvable || examined > MAX_CELLS {
            return Contact::Near;
        }
        // Halve what hides the most: the larger deviation while it matters,
        // then the longer chord.
        let first = if da.max(db) > 0.1 * tol + noise {
            da > db || (da == db && la >= lb)
        } else {
            la >= lb
        };
        for k in [1, 0] {
            stack.push(if first {
                (sa.halves()[k], sb)
            } else {
                (sa, sb.halves()[k])
            });
        }
    }
    Contact::Clear
}

/// Rounding allowance of one evaluated point, relative to its magnitude.
const POINT_NOISE: f64 = 32.0 * f64::EPSILON;

pub(crate) fn noise(chains: &[&[Piece]]) -> f64 {
    let reach = chains
        .iter()
        .flat_map(|c| c.iter())
        .flat_map(Piece::corners)
        .fold(0.0_f64, |m, p| m.max(p[0].abs()).max(p[1].abs()));
    POINT_NOISE * reach
}

/// Classifies how two segments meet away from their shared junctions.
pub(crate) fn classify(a: &Seg, b: &Seg, tol: f64) -> Contact {
    let mut joints = Vec::new();
    if let (Some(na), Some(nb)) = (a.nodes, b.nodes) {
        for (end_a, i) in [(false, na.0), (true, na.1)] {
            for (end_b, j) in [(false, nb.0), (true, nb.1)] {
                if i == j {
                    joints.push((end_a, end_b));
                }
            }
        }
    }
    let (pa, pb) = (pieces(a), pieces(b));
    chains(&pa, &pb, &joints, tol, noise(&[&pa, &pb]))
}

/// Whether a spline segment provably neither crosses nor touches itself
/// (its two ends may be one junction).
pub(crate) fn is_simple(seg: &Seg, tol: f64) -> bool {
    // Split until every part turns by less than a half turn, so that it is
    // injective: then only pairs of parts remain.
    let mut parts: Vec<Piece> = Vec::new();
    let mut stack: Vec<(Piece, usize)> = pieces(seg).into_iter().rev().map(|p| (p, 0)).collect();
    while let Some((piece, depth)) = stack.pop() {
        if cone(&piece.directions(0.0, 1.0)).is_some() {
            parts.push(piece);
        } else if depth >= MAX_HALVINGS {
            return false;
        } else {
            let [first, second] = piece.split();
            stack.push((second, depth + 1));
            stack.push((first, depth + 1));
        }
    }
    let closed = seg.nodes.is_some_and(|(a, b)| a == b);
    let noise = noise(&[&parts]);
    let boxes: Vec<[Pt; 2]> = parts.iter().map(Piece::corners).collect();
    let last = parts.len().saturating_sub(1);
    for (i, a) in parts.iter().enumerate() {
        for (j, b) in parts.iter().enumerate().skip(i + 1) {
            let mut joints = Vec::new();
            if j == i + 1 {
                joints.push((true, false));
            }
            if closed && i == 0 && j == last {
                joints.push((false, true));
            }
            let apart = joints.is_empty()
                && boxes
                    .get(i)
                    .zip(boxes.get(j))
                    .is_some_and(|(p, q)| boxes_apart(p, q, tol + 2.0 * noise));
            if !apart
                && chains(
                    core::slice::from_ref(a),
                    core::slice::from_ref(b),
                    &joints,
                    tol,
                    noise,
                ) != Contact::Clear
            {
                return false;
            }
        }
    }
    true
}

/// Whether two boxes (lower and upper corner in any order) are more than
/// `margin` apart along an axis.
pub(crate) fn boxes_apart(p: &[Pt; 2], q: &[Pt; 2], margin: f64) -> bool {
    (0..2).any(|k| {
        let (p0, p1) = (p[0][k].min(p[1][k]), p[0][k].max(p[1][k]));
        let (q0, q1) = (q[0][k].min(q[1][k]), q[0][k].max(q[1][k]));
        q0 - p1 > margin || p0 - q1 > margin
    })
}

/// Angle subtended at `q` along the piece (`q` off the piece): chords
/// replace the piece once `q` is farther from them than their deviation.
pub(crate) fn subtended(piece: &Piece, q: Pt) -> f64 {
    let mut total = 0.0;
    let mut stack = vec![(0.0, 1.0, 0)];
    while let Some((u0, u1, depth)) = stack.pop() {
        let (a, b) = (piece.point(u0), piece.point(u1));
        if point_chord(q, a, b) > piece.deviation(u0, u1) || depth >= MAX_HALVINGS {
            let (v, w) = (sub(a, q), sub(b, q));
            total += atan2(cross(v, w), dot(v, w));
        } else {
            let mid = 0.5 * (u0 + u1);
            stack.push((mid, u1, depth + 1));
            stack.push((u0, mid, depth + 1));
        }
    }
    total
}
