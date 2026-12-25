//! An edge on a spline curve, prepared for certified work: the counterpart
//! of [`crate::ssi::model::Model`] on a carrier that is a polynomial already.

use crate::freeform::SplineCurve;
use crate::freeform::arc::Arc;
use crate::freeform::form::Form;
use crate::geom::Surface;
use crate::numeric::{EPS_OFF, EPS_ON, Mag};
use crate::ssi::num::Iv;
use kgeom::vec::{Point3, Vec3};
use std::sync::Arc as Shared;

/// Cells any one search may visit.
const BUDGET: usize = 100_000;
/// Cells a polynomial piece is prepared in.
const PARTS: usize = 4;

/// The part of a spline curve an edge covers.
#[derive(Debug, Clone)]
pub(crate) struct Thread {
    curve: Shared<SplineCurve>,
    range: (f64, f64),
    ring: bool,
    /// Consecutive cells over the range with their boxes.
    cells: Vec<((f64, f64), [Iv; 3])>,
    speed: f64,
}

/// `d · v` for an enclosed vector.
fn along(d: Vec3, v: &[Iv; 3]) -> Iv {
    let d = d.to_array();
    v[0] * Iv::pt(d[0]) + v[1] * Iv::pt(d[1]) + v[2] * Iv::pt(d[2])
}

/// Lower and upper bound of the distance of a point from a box.
fn away(v: &[Iv; 3], p: Vec3) -> (f64, f64) {
    let p = p.to_array();
    let square = (0..3).fold(Iv::ZERO, |sum, k| sum + (v[k] - Iv::pt(p[k])).sqr());
    let root = |x: f64| x.max(0.0).sqrt();
    (root(square.lo()).next_down(), root(square.hi()).next_up())
}

impl Thread {
    /// `None` when the range is not a proper arc of the curve.
    pub(crate) fn new(
        curve: &Shared<SplineCurve>,
        range: (f64, f64),
        ring: bool,
    ) -> Option<Thread> {
        let (t0, t1) = range;
        if !(t0.is_finite() && t1.is_finite() && t0 < t1) {
            return None;
        }
        let (lo, hi) = curve.domain();
        let slack = 1e-9 * (hi - lo);
        let fits = match curve.period() {
            Some(period) => t1 - t0 <= period + slack,
            None => !ring && t0 >= lo - slack && t1 <= hi + slack,
        };
        if !fits {
            return None;
        }
        let mut cells = Vec::new();
        let mut speed = 0.0_f64;
        for (a, b, ..) in curve.spans_from(range) {
            let at = |k: usize| {
                if k == PARTS {
                    b
                } else {
                    a + (b - a) * k as f64 / PARTS as f64
                }
            };
            for k in 0..PARTS {
                let cell = (at(k), at(k + 1));
                if cell.0 >= cell.1 {
                    continue;
                }
                let [p, d, _] = curve.enclose(Iv::new(cell.0, cell.1));
                speed = speed.max(crate::freeform::ring::norm(&d).hi());
                cells.push((cell, p));
            }
        }
        (speed.is_finite() && !cells.is_empty()).then(|| Thread {
            curve: curve.clone(),
            range,
            ring,
            cells,
            speed,
        })
    }

    pub(crate) fn curve(&self) -> &Shared<SplineCurve> {
        &self.curve
    }

    pub(crate) fn range(&self) -> (f64, f64) {
        self.range
    }

    /// Upper bound of the speed.
    pub(crate) fn speed(&self) -> f64 {
        self.speed
    }

    /// Parameter length after which the curve repeats, when it is closed.
    pub(crate) fn period(&self) -> Option<f64> {
        self.curve.period()
    }

    pub(crate) fn eval(&self, t: f64) -> Point3 {
        self.curve.eval(t)
    }

    pub(crate) fn deriv(&self, t: f64) -> Vec3 {
        self.curve.eval_derivs(t, 1).d[1]
    }

    pub(crate) fn second(&self, t: f64) -> Vec3 {
        self.curve.eval_derivs(t, 2).d[2]
    }

    /// Enclosures of the position and two derivatives.
    pub(crate) fn over(&self, t: Iv) -> [[Iv; 3]; 3] {
        self.curve.enclose(t)
    }

    /// Consecutive cells of a range, which a ring may start anywhere.
    pub(crate) fn pieces(&self, range: (f64, f64)) -> Vec<(f64, f64)> {
        let spans = self.curve.spans_from(range);
        spans
            .iter()
            .flat_map(|s| {
                let mid = 0.5 * (s.0 + s.1);
                [(s.0, mid), (mid, s.1)]
            })
            .filter(|c| c.0 < c.1)
            .collect()
    }

    /// Whether every point is within the coincidence threshold of a
    /// surface.
    pub(crate) fn follows(&self, surface: &Surface, nappe: f64, range: (f64, f64)) -> bool {
        let form = Form::of_class(surface, nappe);
        let near = |t: f64| form.distance(self.over(Iv::pt(t))[0]).mig() <= EPS_ON;
        let probes = [0.21, 0.5, 0.83].map(|s| range.0 + (range.1 - range.0) * s);
        probes.into_iter().all(near)
            && form
                .deviation(&Arc::Spline(self.curve.clone()), range, 0.1 * EPS_ON)
                .is_some_and(|d| d <= EPS_ON)
    }

    /// Certified smallest and largest value of `d·P`, outward by rounding.
    pub(crate) fn extremes(&self, d: Vec3) -> (f64, f64) {
        (-self.greatest(-d), self.greatest(d))
    }

    fn greatest(&self, d: Vec3) -> f64 {
        let value = |t: f64| self.curve.enclose_along(Iv::pt(t), d)[0];
        let mut best = value(self.range.0).lo().max(value(self.range.1).lo());
        let mut most = value(self.range.0).hi().max(value(self.range.1).hi());
        let mut stack: Vec<((f64, f64), f64)> = self
            .cells
            .iter()
            .map(|(cell, _)| {
                (
                    *cell,
                    self.curve.enclose_along(Iv::new(cell.0, cell.1), d)[0].hi(),
                )
            })
            .collect();
        stack.sort_by(|a, b| a.1.total_cmp(&b.1));
        let size = self.curve.reach() * d.norm();
        let mut work = 0;
        while let Some(((a, b), up)) = stack.pop() {
            work += 1;
            if up <= best + 4096.0 * f64::EPSILON * size || work > BUDGET {
                most = most.max(up);
                continue;
            }
            let m = 0.5 * (a + b);
            let [height, slope, _] = self.curve.enclose_along(Iv::new(a, b), d);
            if !slope.has_zero() {
                // Greatest at an end of the cell: the range's own ends are
                // counted, others belong to the neighbouring cell too.
                let end = value(if slope.lo() > 0.0 { b } else { a });
                best = best.max(end.lo());
                most = most.max(end.hi());
                continue;
            }
            let middle = value(m);
            best = best.max(middle.lo());
            most = most.max(middle.hi());
            let half = Iv::new(-0.5, 0.5) * Iv::pt((b - a).next_up());
            let up = height.hi().min((middle + slope * half).hi());
            if !(a < m && m < b) {
                most = most.max(up);
                continue;
            }
            stack.push(((a, m), up));
            stack.push(((m, b), up));
        }
        most
    }

    /// Newton's method for the nearest point from `t`, kept in the range.
    fn polish(&self, p: Point3, mut t: f64) -> f64 {
        let (lo, hi) = self.range;
        for _ in 0..40 {
            let d = self.curve.eval_derivs(t, 2).d;
            let x = d[0] - p;
            let (g, square) = (x.dot(d[1]), d[1].norm_sq());
            let curved = square + x.dot(d[2]);
            let most = 0.1 * (hi - lo);
            let step = (g / if curved > 0.0 { curved } else { square }).clamp(-most, most);
            if !step.is_finite() {
                break;
            }
            let mut next = t - step;
            if !self.ring {
                next = next.clamp(lo, hi);
            } else if next < lo {
                next += hi - lo;
            } else if next > hi {
                next -= hi - lo;
            }
            let done = (next - t).abs() <= 1e-16 * (1.0 + t.abs());
            t = next;
            if done {
                break;
            }
        }
        t
    }

    /// Parameter of a point near `p` at which the distance is least among
    /// those Newton's method reaches from the nearest cells, and that
    /// distance.
    pub(crate) fn nearest(&self, p: Point3) -> (f64, f64) {
        let mut order: Vec<(f64, f64)> = self
            .cells
            .iter()
            .map(|((a, b), place)| (away(place, p).0, 0.5 * (a + b)))
            .collect();
        order.sort_by(|a, b| a.0.total_cmp(&b.0));
        let starts = order.iter().take(3).map(|x| self.polish(p, x.1));
        starts
            .chain([self.range.0, self.range.1])
            .map(|t| (t, p.dist(self.eval(t))))
            .fold((self.range.0, f64::INFINITY), |best, x| {
                if x.1 < best.1 { x } else { best }
            })
    }

    /// Certified three-way distance of `p` from the arc.
    pub(crate) fn meets(&self, p: Point3) -> Mag {
        let mut stack: Vec<(f64, f64)> = self
            .cells
            .iter()
            .filter(|(_, place)| away(place, p).0 <= EPS_OFF)
            .map(|x| x.0)
            .collect();
        for &(a, b) in &stack {
            let t = self.polish(p, 0.5 * (a + b));
            if away(&self.over(Iv::pt(t))[0], p).1 <= EPS_ON {
                return Mag::On;
            }
        }
        let mut work = 0;
        while let Some((a, b)) = stack.pop() {
            work += 1;
            let m = 0.5 * (a + b);
            if away(&self.over(Iv::new(a, b))[0], p).0 > EPS_OFF {
                continue;
            }
            if work > BUDGET || (b - a) * self.speed <= 0.01 * EPS_ON || !(a < m && m < b) {
                return Mag::Ambiguous;
            }
            stack.push((m, b));
            stack.push((a, m));
        }
        Mag::Off
    }

    /// Parameters at which the arc passes the plane through `c` with unit
    /// normal `n`, with the arc's ends when they come within `guard` of it.
    /// `None` when the arc runs along the plane or touches it within
    /// `guard` at a point that `matters`.
    pub(crate) fn plane_roots(
        &self,
        c: Point3,
        n: Vec3,
        guard: f64,
        matters: &dyn Fn(Point3) -> bool,
    ) -> Option<Vec<f64>> {
        let level = Iv::pt(1.0) * along(n, &c.to_array().map(Iv::pt));
        let height = |t: Iv| {
            let [p, v, _] = self.curve.enclose_along(t, n);
            (p - level, v)
        };
        let mut out: Vec<f64> = Vec::new();
        if !self.ring {
            let ends = [self.range.0, self.range.1];
            out.extend(
                ends.into_iter()
                    .filter(|t| n.dot(self.eval(*t) - c).abs() <= guard),
            );
        }
        let mut work = 0;
        for ((a, b), place) in &self.cells {
            if !(along(n, place) - level).inflate(guard).has_zero() {
                continue;
            }
            let mut stack = vec![(*a, *b)];
            while let Some((a, b)) = stack.pop() {
                work += 1;
                if work > BUDGET {
                    return None;
                }
                let m = 0.5 * (a + b);
                let (g, slope) = height(Iv::new(a, b));
                let at = height(Iv::pt(m)).0;
                let half = Iv::new(-0.5, 0.5) * Iv::pt((b - a).next_up());
                let g = g.meet(at + slope * half).unwrap_or(g);
                if !g.has_zero() {
                    continue;
                }
                if g.mag() <= guard && matters(self.eval(m)) {
                    return None;
                }
                if !slope.has_zero() {
                    let sign = |t: f64| {
                        let g = height(Iv::pt(t)).0;
                        i32::from(g.lo() > 0.0) - i32::from(g.hi() < 0.0)
                    };
                    if sign(a) * sign(b) <= 0 {
                        out.push(root(
                            &|t| height(Iv::pt(t)).0.mid(),
                            (a, b),
                            slope.lo() > 0.0,
                        ));
                    }
                    continue;
                }
                if (b - a) * self.speed <= 1e-3 * guard || !(a < m && m < b) {
                    // A touch: whatever it is, it is this near the plane.
                    if matters(self.eval(m)) {
                        return None;
                    }
                    continue;
                }
                stack.push((m, b));
                stack.push((a, m));
            }
        }
        out.sort_by(f64::total_cmp);
        // One root on the joint of two cells is found from both.
        let same = 1e-12 * (self.range.1 - self.range.0);
        out.dedup_by(|b, a| *b - *a <= same);
        if let (true, [first, .., last]) = (self.ring, &out[..])
            && first + (self.range.1 - self.range.0) - last <= same
        {
            out.pop();
        }
        Some(out)
    }
}

/// The zero of a monotone function between two ends, by bisection.
fn root(f: &dyn Fn(f64) -> f64, (mut lo, mut hi): (f64, f64), rising: bool) -> f64 {
    if (f(lo) >= 0.0) == rising {
        return lo;
    }
    if (f(hi) <= 0.0) == rising {
        return hi;
    }
    loop {
        let m = 0.5 * (lo + hi);
        if !(lo < m && m < hi) {
            return m;
        }
        if (f(m) > 0.0) == rising {
            hi = m
        } else {
            lo = m
        }
    }
}
