//! The least distance between two arcs whose critical pairs have no
//! one-parameter form: an ellipse or an intersection curve against another.
//!
//! Branch and bound over the parameter rectangle. A cell is dropped when its
//! distance is certainly no better than the best found, or when the squared
//! distance is strictly monotone in one parameter over it (its least value
//! then lies on the cell's rim, in a neighbour, or at an arc end, which the
//! vertex pairs cover). Newton's method from the best of a coarse grid gives
//! the bound that prunes from the start.

use super::cover::{Angles, Trig, along};
use super::critical::{Conic, Pair, Skeleton};
use super::nearest::{Search, Side};
use crate::numeric::{EPS_ON, IVec3, ipt, ispan};
use crate::ssi::model::Model;
use crate::ssi::num::Iv;
use kcore::interval::Interval;
use kgeom::vec::Vec3;

/// Work cap of a two-parameter subdivision, in cells.
const CELLS: usize = 60_000;
/// Distances between arcs are resolved to this.
const RESOLVED: f64 = 1e-3 * EPS_ON;
/// Cells per arc to start with.
const STEPS: i32 = 8;

/// One arc, in the frame of the search.
enum Arc<'a> {
    Conic {
        conic: &'a Conic,
        /// Components of the position and of the derivative.
        parts: Box<[[Trig; 3]; 2]>,
    },
    Section {
        model: &'a Model,
        origin: Vec3,
        axes: [Vec3; 3],
    },
}

impl<'a> Arc<'a> {
    fn of(s: &'a Skeleton, origin: Vec3, axes: [Vec3; 3]) -> Option<Arc<'a>> {
        match s {
            Skeleton::Conic(conic) => {
                let parts = axes.map(|d| {
                    let [o, a, b] = along(conic.o, conic.a, conic.b, origin, d);
                    Trig::first(o, a, b)
                });
                let slopes = parts.each_ref().map(Trig::deriv);
                Some(Arc::Conic {
                    conic,
                    parts: Box::new([parts, slopes]),
                })
            }
            Skeleton::Section(model) => Some(Arc::Section {
                model,
                origin,
                axes,
            }),
            _ => None,
        }
    }

    fn range(&self) -> (f64, f64) {
        match self {
            Arc::Conic { conic, .. } => conic.range,
            Arc::Section { model, .. } => model.range(),
        }
    }

    fn speed(&self) -> f64 {
        match self {
            Arc::Conic { conic, .. } => conic.speed(),
            Arc::Section { model, .. } => model.speed(),
        }
    }

    fn at(&self, t: f64) -> Vec3 {
        match self {
            Arc::Conic { conic, .. } => conic.at(t),
            Arc::Section { model, .. } => model.eval(t),
        }
    }

    /// First and second derivative.
    fn slopes(&self, t: f64) -> (Vec3, Vec3) {
        match self {
            Arc::Conic { conic, .. } => (conic.tangent(t), conic.o - conic.at(t)),
            Arc::Section { model, .. } => (model.deriv(t), model.second(t)),
        }
    }

    /// Components of the position and of the derivative over a cell.
    fn over(&self, t: Interval) -> [[Interval; 3]; 2] {
        match self {
            Arc::Conic { parts, .. } => {
                let a = Angles::of(t);
                parts.each_ref().map(|p| p.each_ref().map(|c| c.at(&a)))
            }
            Arc::Section {
                model,
                origin,
                axes,
            } => {
                let j = model.jets::<2>(Iv::of(t));
                let v = |k: usize| IVec3 {
                    x: j[0].c[k].to_interval(),
                    y: j[1].c[k].to_interval(),
                    z: j[2].c[k].to_interval(),
                };
                let p = v(0).sub(IVec3::of(*origin));
                let d = v(1);
                [
                    axes.map(|x| p.dot(IVec3::of(x))),
                    axes.map(|x| d.dot(IVec3::of(x))),
                ]
            }
        }
    }
}

/// Whether the pair needs this search.
pub(super) fn two_parameter(a: &Skeleton, b: &Skeleton) -> bool {
    let free = |s: &Skeleton| match s {
        Skeleton::Section(_) => 2,
        Skeleton::Conic(c) if !c.circle => 1,
        _ => 0,
    };
    free(a) > 0 && free(b) > 0
}

/// Offer the least distance between two arcs to the search.
pub(super) fn least(
    (sa, a): (Side<'_>, &Skeleton),
    (sb, b): (Side<'_>, &Skeleton),
    bound: f64,
    search: &mut Search,
) {
    // Differences in the frame of an ellipse, where arcs of parallel
    // ellipses keep a constant normal offset.
    let (origin, axes) = match (a, b) {
        (_, Skeleton::Conic(q)) | (Skeleton::Conic(q), _) => {
            let (x, y) = (q.a * (1.0 / q.a.norm()), q.b * (1.0 / q.b.norm()));
            (q.o, [x, y, x.cross(y)])
        }
        _ => (
            Vec3::new(0.0, 0.0, 0.0),
            [
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            ],
        ),
    };
    let (Some(p), Some(q)) = (Arc::of(a, origin, axes), Arc::of(b, origin, axes)) else {
        return;
    };
    seed(&p, &q, &mut |x, y| {
        let pair = Pair {
            a: x,
            b: y,
            slack: 0.0,
        };
        search.offer(sa, sb, pair);
    });
    let mut stack = Vec::new();
    let at = |r: (f64, f64), k: i32| r.0 + (r.1 - r.0) * f64::from(k) / f64::from(STEPS);
    for i in 0..STEPS {
        for j in 0..STEPS {
            stack.push((
                (at(p.range(), i), at(p.range(), i + 1)),
                (at(q.range(), j), at(q.range(), j + 1)),
            ));
        }
    }
    let (vp, vq) = (p.speed(), q.speed());
    let mut work = 0;
    while let Some((s, t)) = stack.pop() {
        work += 1;
        if work > CELLS {
            search.unresolved(bound, p.at(p.range().0));
            return;
        }
        search.blur(RESOLVED);
        let (hs, ht) = (0.5 * (s.1 - s.0), 0.5 * (t.1 - t.0));
        let (ms, mt) = (s.0 + hs, t.0 + ht);
        let [x, dx] = p.over(ispan(s.0, s.1));
        let [y, dy] = q.over(ispan(t.0, t.1));
        let mut d2 = ipt(0.0);
        let mut ds = d2;
        let mut dt = d2;
        for k in 0..3 {
            let w = x[k] - y[k];
            d2 = d2 + w.square();
            ds = ds + w * dx[k];
            dt = dt - w * dy[k];
        }
        let floor = d2.lo().max(0.0).sqrt();
        if search.beyond(floor) {
            continue;
        }
        if !ds.contains_zero() || !dt.contains_zero() {
            continue;
        }
        let (x, y) = (p.at(ms), q.at(mt));
        let middle = (x - y).dot(x - y);
        let spread = |i: Interval| i.lo().abs().max(i.hi().abs());
        // Mean value: d² changes by at most 2|∂|·h over the half-cell.
        let mean = middle - 2.0 * (spread(ds) * hs + spread(dt) * ht);
        if mean > 0.0 && search.beyond(mean.sqrt() * (1.0 - 1e-14) + RESOLVED) {
            continue;
        }
        let blur = hs * vp + ht * vq;
        search.offer(
            sa,
            sb,
            Pair {
                a: x,
                b: y,
                slack: 0.0,
            },
        );
        if blur <= RESOLVED {
            continue;
        }
        if hs * vp >= ht * vq {
            stack.push(((s.0, ms), t));
            stack.push(((ms, s.1), t));
        } else {
            stack.push((s, (t.0, mt)));
            stack.push((s, (mt, t.1)));
        }
    }
}

/// Local minima from a grid of starting pairs.
fn seed(p: &Arc<'_>, q: &Arc<'_>, offer: &mut dyn FnMut(Vec3, Vec3)) {
    const GRID: i32 = 24;
    let grid = |c: &Arc<'_>| -> Vec<(f64, Vec3)> {
        let (a, b) = c.range();
        (0..GRID)
            .map(|k| {
                let t = a + (b - a) * (f64::from(k) + 0.5) / f64::from(GRID);
                (t, c.at(t))
            })
            .collect()
    };
    let (gp, gq) = (grid(p), grid(q));
    // The best partner of every start on the first arc.
    let mut starts: Vec<(f64, f64, f64)> = gp
        .iter()
        .filter_map(|&(s, x)| {
            gq.iter()
                .map(|&(t, y)| (x.dist(y), s, t))
                .min_by(|a, b| a.0.total_cmp(&b.0))
        })
        .collect();
    starts.sort_by(|a, b| a.0.total_cmp(&b.0));
    let clamp = |t: f64, r: (f64, f64)| t.clamp(r.0, r.1);
    for &(_, mut s, mut t) in starts.iter().take(3) {
        for _ in 0..40 {
            let w = p.at(s) - q.at(t);
            let ((u, uu), (v, vv)) = (p.slopes(s), q.slopes(t));
            let (gs, gt) = (w.dot(u), -w.dot(v));
            let (mut a, b, mut c) = (u.dot(u) + w.dot(uu), -u.dot(v), v.dot(v) - w.dot(vv));
            if a <= 0.0 || c <= 0.0 || a * c - b * b <= 1e-12 * a * c {
                // Away from a minimum: steps along each arc by itself.
                (a, c) = (2.0 * u.dot(u), 2.0 * v.dot(v));
            }
            let det = a * c - b * b;
            let (ds, dt) = ((c * gs - b * gt) / det, (a * gt - b * gs) / det);
            if !(ds.is_finite() && dt.is_finite()) {
                break;
            }
            let (ns, nt) = (
                clamp(s - ds.clamp(-0.3, 0.3), p.range()),
                clamp(t - dt.clamp(-0.3, 0.3), q.range()),
            );
            let step = (ns - s).abs() + (nt - t).abs();
            (s, t) = (ns, nt);
            if step <= 1e-15 {
                break;
            }
        }
        offer(p.at(s), q.at(t));
    }
}
