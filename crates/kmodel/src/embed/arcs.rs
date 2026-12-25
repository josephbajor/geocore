//! Two edges of one surface of which at least one runs on an intersection
//! curve: do they meet away from the vertices they share?
//!
//! Both parameter ranges are subdivided together. A pair of pieces is
//! dropped when some direction separates the two, each taken as its tangent
//! segment and a bound of its sag, so arcs that run beside each other at a
//! distance `d` are decided by pieces of length `√d`. Two pieces that leave
//! a shared vertex are never separated; they are dropped when a plane
//! through the vertex has all tangents of one on its upper side and all of
//! the other on its lower side: the arcs then stay on their sides of it. A
//! common point is sought by Newton steps and certified on both edges.

use kgeom::vec::Vec3;

use super::Unsure;
use super::scene::Scene;
use super::track::Edge;
use crate::numeric::{EPS_OFF, EPS_ON, Mag};
use crate::ssi::num::{Iv, jdot, jvec};

/// Most pairs of pieces examined for two edges.
const MAX_PAIRS: usize = 40_000;
/// Newton steps toward a common point.
const STEPS: usize = 8;

/// A piece `mid ± half` of an edge.
#[derive(Clone, Copy)]
struct Piece {
    mid: f64,
    half: f64,
    /// Its middle, and half its tangent segment.
    c: Vec3,
    along: Vec3,
    /// Largest distance from the tangent segment.
    sag: f64,
}

impl Piece {
    fn of(edge: &Edge, mid: f64, half: f64) -> Piece {
        let (_, bow) = edge.rates(mid, half);
        Piece {
            mid,
            half,
            c: edge.eval(mid),
            along: edge.slope(mid) * half,
            sag: 0.5 * bow * half * half,
        }
    }

    fn reach(&self) -> f64 {
        self.along.norm() + self.sag
    }

    fn halves(&self, edge: &Edge) -> [Piece; 2] {
        let h = 0.5 * self.half;
        [-h, h].map(|s| Piece::of(edge, self.mid + s, h))
    }

    /// Whether the piece runs up to parameter `t`, an end of the edge.
    fn ends_at(&self, t: f64) -> bool {
        (self.mid - t).abs() <= self.half * (1.0 + 1e-9)
    }
}

/// A common point of two edges away from the shared vertices. The caller has
/// certified that no other vertex of either lies on the other edge.
pub(super) fn meeting(
    scene: &Scene<'_>,
    e: &Edge,
    g: &Edge,
    shared: &[usize],
) -> Result<Option<Vec3>, Unsure> {
    let size = (e.bx.1 - e.bx.0).norm() + (g.bx.1 - g.bx.0).norm() + e.bx.0.norm();
    let noise = 64.0 * f64::EPSILON * size;
    let whole = |x: &Edge| Piece::of(x, 0.5 * (x.t0 + x.t1), 0.5 * (x.t1 - x.t0));
    // The parameters at which both leave a shared vertex, with the senses.
    let mut starts = Vec::new();
    for &v in shared {
        for a in e.leaves(v) {
            starts.extend(g.leaves(v).map(|b| [a, b]));
        }
    }
    let mut stack = vec![(whole(e), whole(g))];
    let mut count = 0;
    while let Some((a, b)) = stack.pop() {
        count += 1;
        if separate(&a, &b, noise) {
            continue;
        }
        if count > MAX_PAIRS {
            return Err(Unsure::at("distance of two edges: too many pieces", a.c));
        }
        let from = starts
            .iter()
            .find(|[(s, _), (t, _)]| a.ends_at(*s) && b.ends_at(*t));
        if let Some(from) = from
            && part_ways([(e, &a), (g, &b)], *from)
        {
            continue;
        }
        if let Some(p) = common([(e, &a), (g, &b)]) {
            match scene.among(shared, p) {
                Mag::On => {}
                Mag::Off => return Ok(Some(p)),
                Mag::Ambiguous => {
                    return Err(Unsure::at("edges meet near a shared vertex", p));
                }
            }
        }
        let (ra, rb) = (a.reach(), b.reach());
        if ra.max(rb) <= 0.25 * EPS_ON {
            return Err(Unsure::at("edges of one surface near each other", a.c));
        }
        if ra >= rb {
            stack.extend(a.halves(e).map(|a| (a, b)));
        } else {
            stack.extend(b.halves(g).map(|b| (a, b)));
        }
    }
    Ok(None)
}

/// Whether some direction keeps two pieces farther than `EPS_OFF` apart.
fn separate(a: &Piece, b: &Piece, noise: f64) -> bool {
    let w = b.c - a.c;
    let across = |d: Vec3| {
        let square = d.norm_sq();
        (square > 0.0).then(|| w - d * (w.dot(d) / square))
    };
    let slack = a.sag + b.sag + EPS_OFF + noise;
    let apart = |n: Vec3| {
        n.normalized()
            .is_some_and(|n| w.dot(n).abs() - a.along.dot(n).abs() - b.along.dot(n).abs() > slack)
    };
    apart(w)
        || across(a.along).is_some_and(apart)
        || across(b.along).is_some_and(apart)
        || apart(a.along.cross(b.along))
}

/// Whether two pieces that leave one vertex, at the parameters `from` and
/// with the senses given there, have no other common point.
fn part_ways([(e, a), (g, b)]: [(&Edge, &Piece); 2], from: [(f64, f64); 2]) -> bool {
    let [(s, along), (t, back)] = from;
    let (Some(p), Some(q)) = (e.heading(s), g.heading(t)) else {
        return false;
    };
    let Some(n) = (p * along - q * back).normalized() else {
        return false;
    };
    let climb = |x: &Edge, piece: &Piece, way: f64| -> Iv {
        let over = x.jets::<2>(Iv::new(piece.mid - piece.half, piece.mid + piece.half));
        jdot(&over, &jvec(n.to_array())).c[1] * Iv::pt(way)
    };
    climb(e, a, along).lo() > 0.0 && climb(g, b, back).hi() < 0.0
}

/// A point of both edges, sought from the middles of two pieces and no
/// farther off than a few times their size.
fn common([(e, a), (g, b)]: [(&Edge, &Piece); 2]) -> Option<Vec3> {
    let (mut s, mut t) = (a.mid, b.mid);
    for _ in 0..STEPS {
        let (p, q) = (e.eval(s), g.eval(t));
        let w = q - p;
        if w.norm() <= 0.1 * EPS_ON {
            return (e.near(p) == Mag::On && g.near(p) == Mag::On).then_some(p);
        }
        // Least squares for `p + u ds = q + v dt`.
        let (u, v) = (e.slope(s), g.slope(t));
        let (uu, uv, vv) = (u.dot(u), u.dot(v), v.dot(v));
        let det = uu * vv - uv * uv;
        if det <= 1e-12 * uu * vv {
            return None;
        }
        s += (w.dot(u) * vv - w.dot(v) * uv) / det;
        t += (w.dot(u) * uv - w.dot(v) * uu) / det;
        let inside = (s - a.mid).abs() <= 2.0 * a.half && (t - b.mid).abs() <= 2.0 * b.half;
        if !inside || !e.has(s) || !g.has(t) {
            return None;
        }
    }
    None
}
