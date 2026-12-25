//! Whole-component questions a caller choosing among components asks: does
//! this one keep clear of a point, where are its nodes, and which part of an
//! open one lies within a model's reach.

use kgeom::vec::Point3;

use super::curve::{Domain, Prepared, SsiCurve, wrap};
use super::num::{Iv, Num};
use super::section::preimages;
use crate::ssi::Branch;

/// Cells one question may visit.
const BUDGET: usize = 20_000;

/// Part of an open domain next to an asymptote below which cells are no
/// longer cut.
const ASYMPTOTE: f64 = 1.0e-9;

/// Whether every point of the component is certified farther than `bound`
/// from `point`; `false` when some point is nearer or nothing resolves.
///
/// Cells are enclosed by intervals. Next to an asymptote no enclosure is
/// finite: the last `1e-9` of an open domain counts as clear when its near
/// end is already a thousand times farther off than `bound`, the point
/// running off along the ruling from there.
pub fn farther_than(prep: &Prepared, point: Point3, bound: f64) -> bool {
    let (lo, hi) = match prep.curve().domain {
        Domain::Periodic { period } => (0.0, period),
        Domain::Open { lo, hi } => (lo, hi),
    };
    if !(lo.is_finite() && hi.is_finite() && lo < hi && bound.is_finite()) {
        return false;
    }
    let open = !prep.curve().is_closed();
    let at = |k: u32| lo + (hi - lo) * (f64::from(k) / 16.0);
    let mut stack: Vec<(f64, f64)> = (0..16).map(|k| (at(k), at(k + 1))).collect();
    if let Some(last) = stack.last_mut() {
        last.1 = hi;
    }
    for _ in 0..BUDGET {
        let Some((a, b)) = stack.pop() else {
            return true;
        };
        let x = prep.cell_box(Iv::new(a, b));
        let p = point.to_array();
        let square = (0..3)
            .map(|i| (x[i] - Iv::pt(p[i])).sqr())
            .fold(Iv::pt(0.0), |acc, v| acc + v);
        if square.sqrt().lo() > bound {
            continue;
        }
        let m = 0.5 * (a + b);
        let off = |t: f64| (prep.eval(t) - point).norm();
        if open && b - a <= ASYMPTOTE * (hi - lo) {
            let near = if a <= lo { b } else { a };
            if (a <= lo || b >= hi) && off(near) > 1e3 * bound.max(1e-3) {
                continue;
            }
            return false;
        }
        if !(a < m && m < b) || off(m) <= bound {
            return false;
        }
        stack.push((a, m));
        stack.push((m, b));
    }
    false
}

/// Parameters at which the component passes a tangency node.
pub fn node_parameters(c: &SsiCurve) -> Vec<f64> {
    let nodes = match c.branch {
        Branch::Root { nodes, .. } | Branch::Loop { nodes, .. } => nodes,
        Branch::Graph { .. } => return Vec::new(),
    };
    let mut out = Vec::new();
    for &u in nodes.list() {
        for zeta in preimages(c, u) {
            let t = c.t_of(zeta);
            match c.domain {
                Domain::Periodic { period } => out.push(wrap(t, 0.0, period)),
                Domain::Open { lo, hi } if lo < t && t < hi => out.push(t),
                Domain::Open { .. } => {}
            }
        }
    }
    out
}

/// The interval around parameter `from` in which an open component stays
/// within `reach` of `point`, as far as halving steps towards the
/// asymptotes find; one period centred on `from` for a closed component.
pub fn window(prep: &Prepared, from: f64, point: Point3, reach: f64) -> (f64, f64) {
    match prep.curve().domain {
        Domain::Periodic { period } => (from - 0.5 * period, from + 0.5 * period),
        Domain::Open { lo, hi } => {
            let towards = |end: f64| {
                let mut step = 1.0e-9;
                while step < 1.0 {
                    let t = end + (from - end) * step;
                    if (prep.eval(t) - point).norm() <= reach {
                        return t;
                    }
                    step *= 2.0;
                }
                end + (from - end) * 0.5
            };
            (towards(lo), towards(hi))
        }
    }
}

/// A box certified to hold the arc `[t0, t1]`, from enclosures of its
/// pieces: coarser than [`super::query::arc_box`] and far cheaper, for
/// setting distant things aside. `None` where the arc runs off to infinity.
pub fn coarse_box(c: &SsiCurve, t0: f64, t1: f64) -> Option<(Point3, Point3)> {
    const PIECES: u32 = 48;
    let prep = c.prepare();
    let at = |k: u32| t0 + (t1 - t0) * (f64::from(k) / f64::from(PIECES));
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for k in 0..PIECES {
        let end = if k + 1 == PIECES { t1 } else { at(k + 1) };
        let x = prep.cell_box(Iv::new(at(k), end));
        for i in 0..3 {
            lo[i] = lo[i].min(x[i].lo());
            hi[i] = hi[i].max(x[i].hi());
        }
    }
    let finite = lo.iter().chain(&hi).all(|v| v.is_finite());
    let point = |v: [f64; 3]| Point3::new(v[0], v[1], v[2]);
    finite.then(|| (point(lo), point(hi)))
}
