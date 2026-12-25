//! Pairwise contact classification of profile segments: lines, arcs, and
//! circles in closed form (pairs with an ellipse or a spline are decided in
//! [`super::free`]).
//!
//! The decision is distance based. For two bounded pieces (line segments or
//! counter-clockwise arc intervals; a circle is a full interval) the
//! distance function between them has its local minima among a finite set
//! of closed-form *candidate pairs* `(p on a, q on b)`:
//!
//! * an endpoint of one piece and its closest point on the other;
//! * carrier intersections lying on both pieces (*roots*);
//! * carrier normal pairs (line foot / circle point along the normal
//!   through the center; circle / circle points on the center line) lying
//!   on both pieces.
//!
//! Membership in a piece is decided without tolerance; boundary cases are
//! covered by the endpoint candidates, so the minimum is continuous in the
//! input. Only candidates with `|p - q| <= tol` are contacts.
//!
//! A contact is *attributed to a shared junction* `J` when both sub-pieces
//! from `J` to the contact (`J..p` on `a`, `J..q` on `b`) stay within `tol`
//! of the other segment's carrier: the contact is then the junction itself
//! seen through the tolerance band (transversal corners, G1 joins, and
//! tangent cusps alike), because no point between `J` and the contact
//! provably separates the segments. Contacts at non-shared endpoints are
//! never attributed. Every remaining contact is a conflict:
//! [`Contact::Crossing`] when it is a carrier root whose crossing depth
//! exceeds `tol` and that lies farther than `tol` from every piece end, or
//! when the segments share a carrier over a length above `tol`; otherwise
//! [`Contact::Near`] (touching or an ambiguous near-contact).

use core::f64::consts::PI;

use kcore::predicates::orient2d;

use super::geom::{Pt, Seg, Shape, angle_from, ccw_sweep, cross, dist, dot, sub};

/// How two profile segments meet away from their shared junctions.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Contact {
    /// They stay more than `tol` apart away from shared junctions.
    Clear,
    /// They provably cross, or overlap along a shared carrier.
    Crossing,
    /// They come within `tol` without provably crossing.
    Near,
}

/// A bounded piece: a segment, or a counter-clockwise arc interval from
/// `s` through `sweep` to `e` (`sweep = 2π` and `s = e` for a circle).
#[derive(Debug, Clone, Copy)]
enum Piece {
    Line {
        a: Pt,
        b: Pt,
    },
    Arc {
        c: Pt,
        r: f64,
        s: Pt,
        e: Pt,
        sweep: f64,
    },
}

#[derive(Debug, Clone, Copy)]
enum Carrier {
    /// Point and unit direction.
    Line {
        o: Pt,
        d: Pt,
    },
    Circle {
        c: Pt,
        r: f64,
    },
}

fn add(a: Pt, b: Pt) -> Pt {
    [a[0] + b[0], a[1] + b[1]]
}

fn scale(a: Pt, k: f64) -> Pt {
    [a[0] * k, a[1] * k]
}

fn norm(a: Pt) -> f64 {
    dot(a, a).sqrt()
}

/// Unit vector, or `None` for a zero (or non-finite-length) vector.
fn unit(a: Pt) -> Option<Pt> {
    let n = norm(a);
    (n > 0.0 && n.is_finite()).then(|| scale(a, 1.0 / n))
}

fn point_segment_distance(p: Pt, a: Pt, b: Pt) -> f64 {
    let d = sub(b, a);
    let len2 = dot(d, d);
    if len2 == 0.0 {
        return dist(p, a);
    }
    let t = (dot(sub(p, a), d) / len2).clamp(0.0, 1.0);
    dist(p, add(a, scale(d, t)))
}

impl Piece {
    fn of(seg: &Seg) -> Self {
        match seg.shape {
            Shape::Circle { center, radius, .. } => {
                let s = [center[0] + radius, center[1]];
                Self::Arc {
                    c: center,
                    r: radius,
                    s,
                    e: s,
                    sweep: 2.0 * PI,
                }
            }
            Shape::Arc {
                center,
                radius,
                ccw,
            } => {
                let (s, e) = if ccw {
                    (seg.start, seg.end)
                } else {
                    (seg.end, seg.start)
                };
                Self::Arc {
                    c: center,
                    r: radius,
                    s,
                    e,
                    sweep: ccw_sweep(center, s, e),
                }
            }
            _ => Self::Line {
                a: seg.start,
                b: seg.end,
            },
        }
    }

    fn carrier(self) -> Option<Carrier> {
        match self {
            Self::Line { a, b } => unit(sub(b, a)).map(|d| Carrier::Line { o: a, d }),
            Self::Arc { c, r, .. } => Some(Carrier::Circle { c, r }),
        }
    }

    fn is_full(self) -> bool {
        matches!(self, Self::Arc { sweep, .. } if sweep >= 2.0 * PI)
    }

    /// The real ends (none for a full circle).
    fn ends(self) -> Vec<Pt> {
        match self {
            Self::Line { a, b } => vec![a, b],
            Self::Arc { .. } if self.is_full() => Vec::new(),
            Self::Arc { s, e, .. } => vec![s, e],
        }
    }

    /// Whether a point of the carrier lies on the piece (no tolerance).
    fn contains(self, p: Pt) -> bool {
        match self {
            Self::Line { a, b } => {
                let d = sub(b, a);
                let len2 = dot(d, d);
                if len2 == 0.0 {
                    return false;
                }
                let t = dot(sub(p, a), d) / len2;
                (0.0..=1.0).contains(&t)
            }
            Self::Arc { c, s, sweep, .. } => sweep >= 2.0 * PI || angle_from(c, s, p) <= sweep,
        }
    }

    /// Closest point of the piece to `x`.
    fn closest(self, x: Pt) -> Pt {
        match self {
            Self::Line { a, b } => {
                let d = sub(b, a);
                let len2 = dot(d, d);
                if len2 == 0.0 {
                    return a;
                }
                let t = (dot(sub(x, a), d) / len2).clamp(0.0, 1.0);
                add(a, scale(d, t))
            }
            Self::Arc { c, r, s, e, .. } => {
                let Some(u) = unit(sub(x, c)) else {
                    return s;
                };
                let q = add(c, scale(u, r));
                if self.contains(q) {
                    q
                } else if dist(x, s) <= dist(x, e) {
                    s
                } else {
                    e
                }
            }
        }
    }

    /// The sub-piece from the piece end `from` (the counter-clockwise start
    /// when `from_start`) to the piece point `to`.
    fn sub_piece(self, from_start: bool, to: Pt) -> Self {
        match self {
            Self::Line { a, b } => Self::Line {
                a: if from_start { a } else { b },
                b: to,
            },
            Self::Arc { c, r, s, e, sweep } => {
                let phi = angle_from(c, s, to).clamp(0.0, sweep);
                if from_start {
                    Self::Arc {
                        c,
                        r,
                        s,
                        e: to,
                        sweep: phi,
                    }
                } else {
                    Self::Arc {
                        c,
                        r,
                        s: to,
                        e,
                        sweep: sweep - phi,
                    }
                }
            }
        }
    }

    /// Largest distance from a point of the piece to `carrier`.
    fn deviation(self, carrier: Carrier) -> f64 {
        match (self, carrier) {
            (Self::Line { a, b }, Carrier::Line { o, d }) => {
                cross(d, sub(a, o)).abs().max(cross(d, sub(b, o)).abs())
            }
            (Self::Line { a, b }, Carrier::Circle { c, r }) => {
                let far = dist(a, c).max(dist(b, c));
                let near = point_segment_distance(c, a, b);
                (far - r).max(r - near)
            }
            (Self::Arc { c, r, s, e, .. }, Carrier::Line { o, d }) => {
                let n = [-d[1], d[0]];
                let mut points = vec![s, e];
                points.extend(
                    [add(c, scale(n, r)), sub(c, scale(n, r))]
                        .into_iter()
                        .filter(|&p| self.contains(p)),
                );
                points
                    .into_iter()
                    .map(|p| cross(d, sub(p, o)).abs())
                    .fold(0.0, f64::max)
            }
            (Self::Arc { c, r, s, e, .. }, Carrier::Circle { c: c2, r: r2 }) => {
                let mut points = vec![s, e];
                if let Some(u) = unit(sub(c2, c)) {
                    points.extend(
                        [add(c, scale(u, r)), sub(c, scale(u, r))]
                            .into_iter()
                            .filter(|&p| self.contains(p)),
                    );
                }
                let rho: Vec<f64> = points.into_iter().map(|p| dist(p, c2)).collect();
                let far = rho.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                let near = rho.iter().copied().fold(f64::INFINITY, f64::min);
                (far - r2).max(r2 - near)
            }
        }
    }
}

/// A candidate closest pair `(p on a, q on b)`.
#[derive(Debug, Clone, Copy)]
struct Candidate {
    p: Pt,
    q: Pt,
    /// Crossing depth for carrier roots, `None` otherwise.
    root_depth: Option<f64>,
    /// Whether the pair may be attributed to a shared junction.
    attributable: bool,
}

impl Candidate {
    fn normal(p: Pt, q: Pt) -> Self {
        Self {
            p,
            q,
            root_depth: None,
            attributable: true,
        }
    }

    fn root(p: Pt, depth: f64) -> Self {
        Self {
            p,
            q: p,
            root_depth: Some(depth),
            attributable: true,
        }
    }
}

/// Classifies how `a` and `b` meet away from their shared junctions.
pub(crate) fn classify(a: &Seg, b: &Seg, tol: f64) -> Contact {
    if a.is_free() || b.is_free() {
        return super::free::classify(a, b, tol);
    }
    let (pa, pb) = (Piece::of(a), Piece::of(b));
    let shared = shared_nodes(a, b);
    let mut candidates = Vec::new();
    for (seg, other, on_a) in [(a, pb, true), (b, pa, false)] {
        for (node, end) in node_ends(seg) {
            if shared.contains(&node) {
                continue;
            }
            let near = other.closest(end);
            let (p, q) = if on_a { (end, near) } else { (near, end) };
            candidates.push(Candidate {
                p,
                q,
                root_depth: None,
                attributable: false,
            });
        }
    }
    match same_carrier_overlap(pa, pb, tol) {
        Some(overlap) if overlap > tol => return Contact::Crossing,
        Some(_) => {}
        None => interior_candidates(pa, pb, &mut candidates),
    }
    let mut result = Contact::Clear;
    for cand in candidates {
        let gap = dist(cand.p, cand.q);
        if gap.is_nan() {
            // Not expected for finite input; fail closed.
            result = Contact::Near;
            continue;
        }
        if gap > tol {
            continue;
        }
        if cand.attributable
            && shared
                .iter()
                .any(|&n| attributed(a, b, (pa, pb), n, &cand, tol))
        {
            continue;
        }
        let clear_of_ends = pa
            .ends()
            .into_iter()
            .chain(pb.ends())
            .all(|e| dist(e, cand.p) > tol);
        if cand.root_depth.is_some_and(|d| d > tol) && clear_of_ends {
            return Contact::Crossing;
        }
        result = Contact::Near;
    }
    result
}

/// Whether the contact is the shared junction `node` seen through the
/// tolerance band (see the module docs).
fn attributed(
    a: &Seg,
    b: &Seg,
    pieces: (Piece, Piece),
    node: usize,
    cand: &Candidate,
    tol: f64,
) -> bool {
    let (pa, pb) = pieces;
    let (Some(from_a), Some(from_b), Some(ca), Some(cb)) = (
        from_ccw_start(a, node),
        from_ccw_start(b, node),
        pa.carrier(),
        pb.carrier(),
    ) else {
        return false;
    };
    pa.sub_piece(from_a, cand.p).deviation(cb) <= tol
        && pb.sub_piece(from_b, cand.q).deviation(ca) <= tol
}

/// Whether junction `node` is the counter-clockwise start of the piece of
/// `seg` (for lines: its start), `None` if `node` is not an end of `seg`.
fn from_ccw_start(seg: &Seg, node: usize) -> Option<bool> {
    let (n0, n1) = seg.nodes?;
    let at_start = if n0 == node {
        true
    } else if n1 == node {
        false
    } else {
        return None;
    };
    Some(match seg.shape {
        Shape::Arc { ccw: false, .. } => !at_start,
        _ => at_start,
    })
}

fn node_ends(seg: &Seg) -> Vec<(usize, Pt)> {
    match seg.nodes {
        Some((n0, n1)) => vec![(n0, seg.start), (n1, seg.end)],
        None => Vec::new(),
    }
}

fn shared_nodes(a: &Seg, b: &Seg) -> Vec<usize> {
    let (Some((a0, a1)), Some((b0, b1))) = (a.nodes, b.nodes) else {
        return Vec::new();
    };
    let mut out: Vec<usize> = [a0, a1]
        .into_iter()
        .filter(|n| *n == b0 || *n == b1)
        .collect();
    out.dedup();
    out
}

/// Overlap length when both pieces lie on one carrier within `tol`.
fn same_carrier_overlap(pa: Piece, pb: Piece, tol: f64) -> Option<f64> {
    match (pa, pb) {
        (Piece::Line { a, b }, Piece::Line { a: c, b: d }) => {
            let (Some(Carrier::Line { o: o1, d: d1 }), Some(Carrier::Line { o: o2, d: d2 })) =
                (pa.carrier(), pb.carrier())
            else {
                return None;
            };
            let off = |o: Pt, u: Pt, p: Pt| cross(u, sub(p, o)).abs();
            let on = off(o1, d1, c) <= tol
                && off(o1, d1, d) <= tol
                && off(o2, d2, a) <= tol
                && off(o2, d2, b) <= tol;
            if !on {
                return None;
            }
            let len = dist(a, b);
            let (t0, t1) = (dot(sub(c, a), d1), dot(sub(d, a), d1));
            let lo = t0.min(t1).max(0.0);
            let hi = t0.max(t1).min(len);
            Some((hi - lo).max(0.0))
        }
        (
            Piece::Arc {
                c: c1,
                r: r1,
                s: s1,
                sweep: w1,
                ..
            },
            Piece::Arc {
                c: c2,
                r: r2,
                s: s2,
                sweep: w2,
                ..
            },
        ) => {
            if dist(c1, c2) > tol || (r1 - r2).abs() > tol {
                return None;
            }
            let phi = angle_from(c1, s1, s2);
            let meet = |lo: f64, hi: f64| (w1.min(hi) - lo.max(0.0)).max(0.0);
            let measure = meet(phi, phi + w2) + meet(phi - 2.0 * PI, phi + w2 - 2.0 * PI);
            Some(r1.min(r2) * measure)
        }
        _ => None,
    }
}

/// Root and normal-pair candidates of two pieces on distinct carriers.
fn interior_candidates(pa: Piece, pb: Piece, out: &mut Vec<Candidate>) {
    match (pa, pb) {
        (Piece::Line { a, b }, Piece::Line { a: c, b: d }) => {
            let o = [
                orient2d(a, b, c).as_i8(),
                orient2d(a, b, d).as_i8(),
                orient2d(c, d, a).as_i8(),
                orient2d(c, d, b).as_i8(),
            ];
            if o[0] * o[1] < 0 && o[2] * o[3] < 0 {
                let (u, v) = (sub(b, a), sub(d, c));
                let t = cross(sub(c, a), v) / cross(u, v);
                out.push(Candidate::root(add(a, scale(u, t)), f64::INFINITY));
            }
        }
        (Piece::Line { .. }, Piece::Arc { .. }) => line_arc(pa, pb, false, out),
        (Piece::Arc { .. }, Piece::Line { .. }) => line_arc(pb, pa, true, out),
        (Piece::Arc { c: c1, r: r1, .. }, Piece::Arc { c: c2, r: r2, .. }) => {
            let dd = dist(c1, c2);
            let Some(u) = unit(sub(c2, c1)) else {
                return;
            };
            if dd > (r1 - r2).abs() && dd < r1 + r2 {
                let x = (dd * dd + r1 * r1 - r2 * r2) / (2.0 * dd);
                let h = (r1 * r1 - x * x).max(0.0).sqrt();
                let base = add(c1, scale(u, x));
                let n = [-u[1], u[0]];
                let depth = (r1 + r2 - dd).min(dd - (r1 - r2).abs());
                for p in [add(base, scale(n, h)), sub(base, scale(n, h))] {
                    if pa.contains(p) && pb.contains(p) {
                        out.push(Candidate::root(p, depth));
                    }
                }
            }
            for s1 in [1.0, -1.0] {
                for s2 in [1.0, -1.0] {
                    let p = add(c1, scale(u, s1 * r1));
                    let q = add(c2, scale(u, s2 * r2));
                    if pa.contains(p) && pb.contains(q) {
                        out.push(Candidate::normal(p, q));
                    }
                }
            }
        }
    }
}

/// Line/arc roots and normal pair; `swap` when the line is piece `b`.
fn line_arc(line: Piece, arc: Piece, swap: bool, out: &mut Vec<Candidate>) {
    let (Some(Carrier::Line { o, d }), Piece::Arc { c, r, .. }) = (line.carrier(), arc) else {
        return;
    };
    let t0 = dot(sub(c, o), d);
    let foot = add(o, scale(d, t0));
    let h = dist(foot, c);
    if h < r {
        let w = (r * r - h * h).max(0.0).sqrt();
        for p in [add(foot, scale(d, -w)), add(foot, scale(d, w))] {
            if line.contains(p) && arc.contains(p) {
                out.push(Candidate::root(p, r - h));
            }
        }
    }
    if let Some(n) = unit(sub(foot, c)) {
        let q = add(c, scale(n, r));
        if line.contains(foot) && arc.contains(q) {
            out.push(if swap {
                Candidate::normal(q, foot)
            } else {
                Candidate::normal(foot, q)
            });
        }
    }
}
