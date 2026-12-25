//! A certified piecewise polynomial model of one arc of an intersection
//! curve or a spline, for the inquiries that evaluate a curve thousands of times.
//!
//! The arc's range is cut into cells. On each, the curve is its Taylor
//! polynomial about the cell's middle with interval coefficients
//! (Taylor jets of the curve in [`Ball`] arithmetic) and the top coefficient enclosed over the whole
//! cell (the remainder), so the polynomial encloses the curve and, formally
//! differentiated, its derivatives. Cells are cut until the remainder is at
//! rounding level. Evaluating the model costs a few dozen multiplications;
//! the error of the floating-point value of every derivative is bounded once
//! per cell, so an enclosure costs little more than a value.

use kgeom::vec::{Point3, Vec3};

use super::ball::Ball;
use super::curve::{Domain, Prepared, SsiCurve};
use super::fiber::Quad;
use super::num::{Iv, JV, Jet, Num};
use crate::freeform::arc::{Arc, Span};
use crate::numeric::{EPS_OFF, EPS_ON, Mag};

/// Number of Taylor coefficients, the last one the remainder.
pub(crate) const ORDER: usize = 12;
/// Cells of a range tried first.
const START: f64 = 12.0;
/// Most cells of one arc.
const MAX_CELLS: usize = 4096;
/// Remainder, relative to the arc's coordinates, at which a cell is kept.
const REMAINDER: f64 = 4e-16;
/// Cells any one search may visit.
const BUDGET: usize = 50_000;

/// `C(k, j)` for `k < ORDER`.
const BINOMIAL: [[f64; ORDER]; ORDER] = {
    let mut c = [[0.0; ORDER]; ORDER];
    let mut k = 0;
    while k < ORDER {
        c[k][0] = 1.0;
        let mut j = 1;
        while j <= k {
            c[k][j] = c[k - 1][j - 1] + c[k - 1][j];
            j += 1;
        }
        k += 1;
    }
    c
};

/// One cell: the arc over `|t − mid| ≤ half`.
#[derive(Debug, Clone)]
struct Cell {
    mid: f64,
    half: f64,
    /// Taylor coefficients at `mid`; the last encloses that coefficient
    /// over the cell.
    at: [[Iv; 3]; ORDER],
    /// Midpoints of `at`.
    value: [[f64; 3]; ORDER],
    /// Bound of the error of the floating-point `j`-th coefficient at any
    /// point of the cell.
    error: [f64; ORDER],
    /// The `j`-th coefficient over the whole cell.
    over: [[Iv; 3]; ORDER],
    /// Bound of its length.
    size: [f64; ORDER],
}

impl Cell {
    /// The cell of a curve given by its Taylor coefficients at `mid`, the
    /// last one over all of `mid ± half`.
    fn new(
        mid: f64,
        half: f64,
        reach: f64,
        taylor: impl Fn(f64) -> [[Iv; 3]; ORDER],
    ) -> Option<Cell> {
        // Cover the rounding of the parameters that select the cell.
        let half = half * (1.0 + 1e-12) + 16.0 * f64::EPSILON * reach;
        let at = taylor(half);
        if !at.iter().flatten().all(|c| c.is_finite()) {
            return None;
        }
        let value = at.map(|row| row.map(Iv::mid));
        // |s|^k over the cell, rounded up.
        let mut power = [1.0; ORDER];
        for k in 1..ORDER {
            power[k] = (power[k - 1] * half).next_up();
        }
        let mut over = at;
        let mut size = [0.0; ORDER];
        let mut error = [0.0; ORDER];
        let length = |v: [f64; 3]| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        for j in 0..ORDER {
            let (mut spread, mut width, mut sum) = ([0.0; 3], [0.0; 3], [0.0; 3]);
            for k in j..ORDER {
                let factor = BINOMIAL[k][j] * power[k - j];
                for i in 0..3 {
                    let c = at[k][i];
                    if k > j {
                        spread[i] += factor * c.mag();
                    }
                    width[i] += factor * 0.5 * c.width();
                    sum[i] += factor * c.mag();
                }
            }
            for i in 0..3 {
                over[j][i] = at[j][i].inflate(spread[i] * (1.0 + 1e-12));
            }
            size[j] = length(over[j].map(Iv::mag)) * (1.0 + 1e-12);
            // Horner's rounding, and the coefficients' own widths.
            error[j] = (length(width) + 64.0 * f64::EPSILON * length(sum)) * (1.0 + 1e-12);
        }
        // The offset `t − mid` is off by rounding of the parameter.
        for j in 0..ORDER - 1 {
            error[j] += 8.0 * f64::EPSILON * reach * (j as f64 + 1.0) * size[j + 1];
        }
        Some(Cell {
            mid,
            half,
            at,
            value,
            error,
            over,
            size,
        })
    }

    /// Bound of what the remainder adds.
    fn remainder(&self) -> f64 {
        let top = self.at[ORDER - 1].map(Iv::mag);
        let top = (top[0] * top[0] + top[1] * top[1] + top[2] * top[2]).sqrt();
        top * self.half.powi(ORDER as i32 - 1)
    }

    /// The `j`-th Taylor coefficient at offset `s`, off by at most
    /// `self.error[j]`.
    fn coefficient(&self, j: usize, s: f64) -> Vec3 {
        let mut out = [0.0; 3];
        for k in (j..ORDER).rev() {
            for (x, c) in out.iter_mut().zip(self.value[k]) {
                *x = *x * s + BINOMIAL[k][j] * c;
            }
        }
        Vec3::from_array(out)
    }

    /// Enclosure of the first `K` coefficients over offsets `s ± w`.
    fn jets<const K: usize>(&self, s: f64, w: f64) -> JV<Iv, K> {
        let mut out: JV<Iv, K> = [Jet::cst(Iv::pt(0.0)); 3];
        let step = Iv::new(-w, w);
        let mut above = if K < ORDER {
            self.over[K]
        } else {
            [Iv::pt(0.0); 3]
        };
        for j in (0..K.min(ORDER)).rev() {
            let c = self.coefficient(j, s).to_array();
            let slope = Iv::pt(j as f64 + 1.0);
            for i in 0..3 {
                let v = Iv::pt(c[i]).inflate(self.error[j]);
                let v = if w > 0.0 {
                    v + above[i] * slope * step
                } else {
                    v
                };
                let v = v.meet(self.over[j][i]).unwrap_or(v);
                out[i].c[j] = v;
                above[i] = v;
            }
        }
        out
    }
}

/// The coordinate `d·(P − c)` over a cell as a polynomial.
struct Height {
    c: [f64; ORDER],
    /// Bounds of the errors of its Taylor coefficients.
    noise: [f64; ORDER],
}

impl Height {
    fn of(cell: &Cell, d: Vec3, from: Vec3) -> Height {
        let length = d.norm() * (1.0 + 4.0 * f64::EPSILON);
        let mut c = cell.value.map(|v| d.dot(Vec3::from_array(v)));
        c[0] = d.dot(Vec3::from_array(cell.value[0]) - from);
        let mut noise = [0.0; ORDER];
        for (j, x) in noise.iter_mut().enumerate() {
            *x = length * (cell.error[j] + 8.0 * f64::EPSILON * cell.size[j]);
        }
        noise[0] += length * 8.0 * f64::EPSILON * from.norm();
        Height { c, noise }
    }

    /// Taylor coefficients about the offset `s`.
    fn at(&self, s: f64) -> [f64; ORDER] {
        let mut a = self.c;
        for first in 0..ORDER - 1 {
            for k in (first..ORDER - 1).rev() {
                a[k] += s * a[k + 1];
            }
        }
        a
    }

    /// Bound of the change per unit of parameter over `± w`.
    fn slope(&self, a: &[f64; ORDER], w: f64) -> f64 {
        let term = |k: usize| a[k].abs() + self.noise[k];
        (1..ORDER).rev().fold(0.0, |sum, k| sum * w + term(k)) * (1.0 + 1e-12)
    }

    /// Whether the derivative keeps its sign over `± w`.
    fn steep(&self, a: &[f64; ORDER], w: f64) -> bool {
        let term = |k: usize| k as f64 * (a[k].abs() + self.noise[k]);
        let rest = (2..ORDER).rev().fold(0.0, |sum, k| sum * w + term(k)) * w;
        a[1].abs() > self.noise[1] + rest * (1.0 + 1e-12)
    }
}

/// The model of an arc, with what it was made from.
#[derive(Debug, Clone)]
pub(crate) struct Model<S = Prepared> {
    prep: S,
    range: (f64, f64),
    /// Period when the arc is the complete closed curve.
    ring: Option<f64>,
    cells: Vec<Cell>,
}

/// A scalar function of the curve point, in jets.
pub(crate) type Scalar<'a> = &'a dyn Fn(&JV<Ball, ORDER>) -> Jet<Ball, ORDER>;

impl Model {
    /// The model of `curve` over `range`, the complete closed curve when
    /// `ring`; `None` when the range is not a proper arc of the curve or no
    /// finite enclosure exists there.
    pub(crate) fn new(curve: &SsiCurve, range: (f64, f64), ring: bool) -> Option<Model> {
        let (t0, t1) = range;
        if !(t0.is_finite() && t1.is_finite() && t0 < t1 && curve.is_finite()) {
            return None;
        }
        match curve.domain {
            Domain::Periodic { period } => {
                let slack = 1e-9 * period;
                if t1 - t0 > period + slack || ring && t1 - t0 < period - slack {
                    return None;
                }
            }
            Domain::Open { lo, hi } => {
                if ring || t0 <= lo || t1 >= hi {
                    return None;
                }
            }
        }
        let prep = curve.prepare();
        let reach = t0.abs().max(t1.abs()) + (t1 - t0);
        let mut cells = Vec::new();
        cover(range, (START, reach), &mut cells, |mid, half| {
            let point = prep.point_t::<Ball, ORDER>(Jet::var(Ball::about(mid, 0.0)));
            let whole = prep.point_t::<Ball, ORDER>(Jet::var(Ball::about(mid, half)));
            core::array::from_fn(|j| {
                let from = if j + 1 == ORDER { &whole } else { &point };
                [0, 1, 2].map(|k| from[k].c[j].interval())
            })
        })?;
        Some(Model {
            prep,
            range,
            ring: ring.then_some(t1 - t0),
            cells,
        })
    }

    /// The curve.
    pub(crate) fn curve(&self) -> &SsiCurve {
        self.prep.curve()
    }

    /// The model alone.
    pub(crate) fn bare(self) -> Model<()> {
        Model {
            prep: (),
            range: self.range,
            ring: self.ring,
            cells: self.cells,
        }
    }
}

/// Cut a range into cells whose remainder is at rounding level.
fn cover(
    (t0, t1): (f64, f64),
    (start, reach): (f64, f64),
    cells: &mut Vec<Cell>,
    taylor: impl Fn(f64, f64) -> [[Iv; 3]; ORDER],
) -> Option<()> {
    let mut from = t0;
    let mut step = (t1 - t0) / start;
    while from < t1 {
        // Equal shares of the rest once it is only a few steps long.
        let rest = t1 - from;
        let share = (rest / step).ceil().max(1.0);
        let last = share <= 1.0;
        let width = if share <= 3.0 { rest / share } else { step };
        let to = if last { t1 } else { from + width };
        if cells.len() >= MAX_CELLS || to <= from {
            return None;
        }
        let half = 0.5 * (to - from);
        let mid = from + half;
        let cell = Cell::new(from + half, half, reach, |half| taylor(mid, half));
        let tiny = width <= 1e-6 * (t1 - t0);
        let remainder = cell
            .as_ref()
            .map_or(f64::INFINITY, |c| c.remainder() / c.size[0].max(1.0));
        match cell {
            Some(cell) if remainder <= REMAINDER || tiny => {
                cells.push(cell);
                from = to;
                // The remainder goes with the eleventh power of the width.
                if remainder <= 0.05 * REMAINDER {
                    step = width * 1.25;
                }
            }
            None if tiny => return None,
            _ if remainder <= 100.0 * REMAINDER => step = width * 0.7,
            _ => step = width * 0.5,
        }
    }
    Some(())
}

impl Model<()> {
    /// The model of a spline over `range`, the complete closed curve when
    /// `ring`; `None` when no finite enclosure exists.
    pub(crate) fn of_spline(arc: &Arc, range: (f64, f64), ring: bool) -> Option<Model<()>> {
        if !(range.0.is_finite() && range.1.is_finite() && range.0 < range.1) {
            return None;
        }
        let reach = range.0.abs().max(range.1.abs()) + (range.1 - range.0);
        let mut cells = Vec::new();
        // The curve is analytic between its knots only.
        for span in arc.spans(range) {
            let taylor = |mid: f64, half: f64| -> [[Iv; 3]; ORDER] {
                // In `x` with `t = mid + half x`.
                let along = |x: Iv| arc.about::<ORDER>(&span, mid, mid + half, Jet::var(x));
                let (point, whole) = (along(Iv::ZERO), along(Iv::new(-1.0, 1.0)));
                let step = Iv::pt(mid + half) - Iv::pt(mid);
                let mut power = Iv::pt(1.0);
                core::array::from_fn(|j| {
                    let from = if j + 1 == ORDER { &whole } else { &point };
                    let row = [0, 1, 2].map(|k| from[k].c[j].div(power));
                    power = power * step;
                    row
                })
            };
            let Span { lo, hi, .. } = span;
            cover((lo, hi), (1.0, reach), &mut cells, taylor)?;
        }
        Some(Model {
            prep: (),
            range,
            ring: ring.then_some(range.1 - range.0),
            cells,
        })
    }
}

impl<S> Model<S> {
    /// The arc's parameter range.
    pub(crate) fn range(&self) -> (f64, f64) {
        self.range
    }

    /// Index of the cell holding `t`, and `t` moved into the range.
    fn find(&self, t: f64) -> (usize, f64) {
        let t = match self.ring {
            Some(period) => super::curve::wrap(t, self.range.0, period),
            None => t,
        };
        let k = self.cells.partition_point(|c| c.mid + c.half < t);
        (k.min(self.cells.len() - 1), t)
    }

    /// Position at `t`.
    pub(crate) fn eval(&self, t: f64) -> Point3 {
        let (k, t) = self.find(t);
        let c = &self.cells[k];
        c.coefficient(0, t - c.mid)
    }

    /// First derivative at `t`.
    pub(crate) fn deriv(&self, t: f64) -> Vec3 {
        let (k, t) = self.find(t);
        let c = &self.cells[k];
        c.coefficient(1, t - c.mid)
    }

    /// Second derivative at `t`.
    pub(crate) fn second(&self, t: f64) -> Vec3 {
        let (k, t) = self.find(t);
        let c = &self.cells[k];
        c.coefficient(2, t - c.mid) * 2.0
    }

    /// Enclosure of the first `K` Taylor coefficients at every parameter of
    /// `t`.
    pub(crate) fn jets<const K: usize>(&self, t: Iv) -> JV<Iv, K> {
        let width = t.width();
        if width.is_nan() || width == f64::INFINITY {
            return [Jet { c: [Iv::WHOLE; K] }; 3];
        }
        let (mut k, a) = self.find(t.lo());
        let mut out: Option<JV<Iv, K>> = None;
        let (mut from, mut left) = (a, width);
        for _ in 0..=2 * self.cells.len() {
            let c = &self.cells[k];
            let end = c.mid + c.half;
            let last = k + 1 == self.cells.len();
            let to = (from + left).min(if last && self.ring.is_none() {
                f64::INFINITY
            } else {
                end
            });
            // The middle, and a half width that reaches both ends.
            let s = 0.5 * ((from - c.mid) + (to - c.mid));
            let w = if to > from {
                (0.5 * (to - from)).next_up() + 4.0 * f64::EPSILON * c.half
            } else {
                0.0
            };
            let part = c.jets::<K>(s, w);
            out = Some(match out {
                None => part,
                Some(mut all) => {
                    for i in 0..3 {
                        for j in 0..K {
                            all[i].c[j] = all[i].c[j].hull(part[i].c[j]);
                        }
                    }
                    all
                }
            });
            left -= to - from;
            if left <= 0.0 || to < end {
                break;
            }
            k += 1;
            from = end;
            if last {
                k = 0;
                from = self.range.0;
            }
        }
        out.unwrap_or([Jet { c: [Iv::WHOLE; K] }; 3])
    }

    /// The cells as parameter intervals clipped to `range`, which a ring may
    /// start anywhere.
    pub(crate) fn pieces(&self, range: (f64, f64)) -> Vec<(f64, f64)> {
        let mut cuts = vec![range.0];
        let turns: &[f64] = match self.ring {
            Some(period) => &[-period, 0.0, period],
            None => &[0.0],
        };
        for shift in turns {
            let ends = self.cells.iter().map(|c| c.mid + c.half + shift);
            cuts.extend(ends.filter(|t| *t > range.0 && *t < range.1));
        }
        cuts.push(range.1);
        cuts.windows(2)
            .filter(|w| w[0] < w[1])
            .map(|w| (w[0], w[1]))
            .collect()
    }

    /// Bound of the speed over the cells meeting `t`.
    pub(crate) fn speed(&self) -> f64 {
        self.cells.iter().map(|c| c.size[1]).fold(0.0, f64::max)
    }

    /// Enclosure of a scalar function over the whole arc by its Taylor
    /// series on every cell: rounding level where the function is constant.
    /// `derived` takes the function's derivative instead.
    pub(crate) fn series(&self, f: Scalar<'_>, derived: bool) -> Option<Iv> {
        let mut all: Option<Iv> = None;
        for c in &self.cells {
            let jet = |rows: &[[Iv; 3]; ORDER]| -> Jet<Ball, ORDER> {
                let x = [0, 1, 2].map(|i| Jet {
                    c: core::array::from_fn(|j| Ball::around(rows[j][i])),
                });
                f(&x)
            };
            let (at, over) = (jet(&c.at), jet(&c.over));
            let first = usize::from(derived);
            let factor = |k: usize| if derived { k as f64 } else { 1.0 };
            let (mut spread, mut power) = (0.0, 1.0);
            for k in first + 1..ORDER {
                power *= c.half;
                let coefficient = if k + 1 == ORDER { over.c[k] } else { at.c[k] };
                spread += factor(k) * coefficient.mag() * power;
            }
            let part = at.c[first].interval().inflate(spread * (1.0 + 1e-12));
            if !part.is_finite() {
                return None;
            }
            all = Some(all.map_or(part, |a| a.hull(part)));
        }
        all
    }

    /// Whether the arc keeps within [`EPS_ON`] of a carrier.
    pub(crate) fn follows(&self, surface: &Quad) -> bool {
        let near = self.cells.iter().all(|c| {
            let p = c.value[0];
            surface.dist_iv(p).mig() <= EPS_ON
        });
        near && self
            .series(&|x| surface.dist(x), false)
            .is_some_and(|d| d.mag() <= EPS_ON)
    }

    /// Certified smallest and largest value of `d·P` over the arc, outward
    /// by rounding only.
    pub(crate) fn extremes(&self, d: Vec3) -> (f64, f64) {
        let (low, high) = (self.greatest(-d), self.greatest(d));
        (-low, high)
    }

    /// Certified upper bound of `d·P`, attained to rounding.
    fn greatest(&self, d: Vec3) -> f64 {
        let length = d.norm() * (1.0 + 4.0 * f64::EPSILON);
        let lines: Vec<Height> = self
            .cells
            .iter()
            .map(|c| Height::of(c, d, Vec3::new(0.0, 0.0, 0.0)))
            .collect();
        // Upper bound over `s ± w` of a cell and the value at its middle.
        let bound = |k: usize, s: f64, w: f64| {
            let a = lines[k].at(s);
            let noise = lines[k].noise[0];
            (a[0] + noise + w * lines[k].slope(&a, w), a[0] - noise)
        };
        let mut best = f64::NEG_INFINITY;
        let mut stack: Vec<(usize, f64, f64, f64)> = Vec::with_capacity(self.cells.len());
        for (k, c) in self.cells.iter().enumerate() {
            let (up, value) = bound(k, 0.0, c.half);
            best = best.max(value);
            stack.push((k, 0.0, c.half, up));
        }
        for t in [self.range.0, self.range.1] {
            let (k, t) = self.find(t);
            best = best.max(bound(k, t - self.cells[k].mid, 0.0).1);
        }
        stack.sort_by(|a, b| a.3.total_cmp(&b.3));
        let mut most = best;
        let mut work = 0;
        while let Some((k, s, w, up)) = stack.pop() {
            let c = &self.cells[k];
            let slack = length * (4.0 * c.error[0] + 32.0 * f64::EPSILON * c.size[0]);
            work += 1;
            if up <= best + slack || work > BUDGET || w <= f64::EPSILON * c.half {
                most = most.max(up);
                continue;
            }
            for s in [s - 0.5 * w, s + 0.5 * w] {
                let (up, value) = bound(k, s, 0.5 * w);
                // Only points of the range count towards the value.
                let t = c.mid + s;
                if self.ring.is_some() || t >= self.range.0 && t <= self.range.1 {
                    best = best.max(value);
                }
                stack.push((k, s, 0.5 * w, up));
            }
        }
        most
    }

    /// Parameter of a point of the arc near `p` at which the distance is
    /// least among those Newton's method reaches from the nearest cells, and
    /// that distance.
    pub(crate) fn nearest(&self, p: Point3) -> (f64, f64) {
        let mut order: Vec<(f64, f64)> = self
            .cells
            .iter()
            .map(|c| (p.dist(Vec3::from_array(c.value[0])), c.mid))
            .collect();
        order.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut best = (self.range.0, p.dist(self.eval(self.range.0)));
        let end = p.dist(self.eval(self.range.1));
        if end < best.1 {
            best = (self.range.1, end);
        }
        for &(_, t) in order.iter().take(3) {
            let t = self.polish(p, t);
            let d = p.dist(self.eval(t));
            if d < best.1 {
                best = (t, d);
            }
        }
        best
    }

    /// Newton's method for the nearest point from `t`, kept in the range.
    pub(crate) fn polish(&self, p: Point3, mut t: f64) -> f64 {
        for _ in 0..30 {
            let (k, u) = self.find(t);
            let c = &self.cells[k];
            let s = u - c.mid;
            let (x, v, a) = (
                c.coefficient(0, s) - p,
                c.coefficient(1, s),
                c.coefficient(2, s) * 2.0,
            );
            let (g, square) = (x.dot(v), v.norm_sq());
            let curvature = square + x.dot(a);
            let h = if curvature > 0.0 { curvature } else { square };
            let step = (g / h).clamp(-0.3, 0.3);
            if !step.is_finite() {
                break;
            }
            let next = match self.ring {
                Some(_) => t - step,
                None => (t - step).clamp(self.range.0, self.range.1),
            };
            if (next - t).abs() <= 1e-16 * (1.0 + t.abs()) {
                break;
            }
            t = next;
        }
        self.find(t).1
    }

    /// Certified three-way distance of `p` from the arc.
    pub(crate) fn meets(&self, p: Point3) -> Mag {
        let gap = |c: &Cell, s: f64, w: f64| {
            let x = c.coefficient(0, s);
            let noise = c.error[0] + 8.0 * f64::EPSILON * (c.size[0] + p.norm());
            let d = x.dist(p);
            (d - noise - w * c.size[1], d + noise)
        };
        let mut stack: Vec<(usize, f64, f64)> = Vec::new();
        for (k, c) in self.cells.iter().enumerate() {
            if gap(c, 0.0, c.half).0 <= EPS_OFF {
                stack.push((k, 0.0, c.half));
            }
        }
        if stack.is_empty() {
            return Mag::Off;
        }
        for &(k, ..) in &stack {
            let t = self.polish(p, self.cells[k].mid);
            let (k, t) = self.find(t);
            let c = &self.cells[k];
            if gap(c, t - c.mid, 0.0).1 <= EPS_ON {
                return Mag::On;
            }
        }
        let mut work = 0;
        while let Some((k, s, w)) = stack.pop() {
            let c = &self.cells[k];
            work += 1;
            if work > BUDGET || w * c.size[1] <= 0.01 * EPS_ON {
                return Mag::Ambiguous;
            }
            for s in [s - 0.5 * w, s + 0.5 * w] {
                if gap(c, s, 0.5 * w).0 <= EPS_OFF {
                    stack.push((k, s, 0.5 * w));
                }
            }
        }
        Mag::Off
    }

    /// Whether every point of the arc is certified farther than `bound` from
    /// `p`.
    pub(crate) fn clears(&self, p: Point3, bound: f64) -> bool {
        let mut stack: Vec<(usize, f64, f64)> = Vec::new();
        stack.extend(self.cells.iter().enumerate().map(|(k, c)| (k, 0.0, c.half)));
        let mut work = 0;
        while let Some((k, s, w)) = stack.pop() {
            let c = &self.cells[k];
            let noise = c.error[0] + 8.0 * f64::EPSILON * (c.size[0] + p.norm());
            let d = c.coefficient(0, s).dist(p) - noise;
            if d - w * c.size[1] > bound {
                continue;
            }
            work += 1;
            if d <= bound || work > BUDGET {
                return false;
            }
            stack.push((k, s - 0.5 * w, 0.5 * w));
            stack.push((k, s + 0.5 * w, 0.5 * w));
        }
        true
    }

    /// Certified lower bound, attained to rounding, of `d·P` over the points
    /// of the arc that `keep` admits; `None` when it admits none. `keep` is
    /// asked about pieces, as a parameter with a half width and a ball
    /// around the piece, and may refuse one only when no point of it counts.
    pub(crate) fn least_where(
        &self,
        d: Vec3,
        keep: &dyn Fn((f64, f64), (Point3, f64)) -> bool,
    ) -> Option<f64> {
        let length = d.norm() * (1.0 + 4.0 * f64::EPSILON);
        let (mut best, mut least) = (f64::INFINITY, f64::INFINITY);
        let mut work = 0;
        for c in &self.cells {
            let mut line = None;
            let slack = length * (4.0 * c.error[0] + 32.0 * f64::EPSILON * c.size[0]);
            let blur = c.error[0] + 8.0 * f64::EPSILON * c.size[0];
            let mut stack = vec![(0.0, c.half)];
            while let Some((s, w)) = stack.pop() {
                let (t, x) = (c.mid + s, c.coefficient(0, s));
                if !keep((t, w), (x, w * c.size[1] + blur)) {
                    continue;
                }
                let line = line.get_or_insert_with(|| Height::of(c, d, Vec3::default()));
                let a = line.at(s);
                let low = a[0] - line.noise[0] - w * line.slope(&a, w);
                if keep((t, 0.0), (x, 0.0)) {
                    best = best.min(a[0] + line.noise[0]);
                }
                work += 1;
                if low >= best - slack || work > BUDGET || w <= f64::EPSILON * c.half {
                    least = least.min(low);
                    continue;
                }
                stack.push((s + 0.5 * w, 0.5 * w));
                stack.push((s - 0.5 * w, 0.5 * w));
            }
        }
        (least < f64::INFINITY).then_some(least)
    }

    /// Parameters at which the arc passes the plane through `c` with unit
    /// normal `n`, with the arc's ends when they come within `guard` of it.
    /// `None` when the arc runs along the plane or touches it within `guard`
    /// at a point that `matters`.
    pub(crate) fn plane_roots(
        &self,
        c: Point3,
        n: Vec3,
        guard: f64,
        matters: &dyn Fn(Point3) -> bool,
    ) -> Option<Vec<f64>> {
        let mut out: Vec<f64> = Vec::new();
        if self.ring.is_none() {
            for t in [self.range.0, self.range.1] {
                if n.dot(self.eval(t) - c).abs() <= guard {
                    out.push(t);
                }
            }
        }
        let mut work = 0;
        for cell in &self.cells {
            let line = Height::of(cell, n, c);
            let level = |s: f64| line.at(s)[0];
            let noise = line.noise[0];
            let mut stack = vec![(0.0, cell.half)];
            while let Some((s, w)) = stack.pop() {
                work += 1;
                if work > BUDGET {
                    return None;
                }
                let a = line.at(s);
                let (g, reach) = (a[0], w * line.slope(&a, w));
                if g.abs() > noise + reach {
                    continue;
                }
                if g.abs() + noise + reach <= guard && matters(cell.coefficient(0, s)) {
                    return None;
                }
                if line.steep(&a, w) {
                    let (lo, hi) = (level(s - w), level(s + w));
                    let sign = |g: f64| {
                        if g > noise {
                            1
                        } else if g < -noise {
                            -1
                        } else {
                            0
                        }
                    };
                    if sign(lo) * sign(hi) <= 0 {
                        out.push(cell.mid + self.root(&level, (s - w, s + w), a[1] > 0.0));
                    }
                    continue;
                }
                if w * cell.size[1] <= 1e-3 * guard {
                    if g.abs() <= guard && matters(cell.coefficient(0, s)) {
                        return None;
                    }
                    if g.abs() <= noise {
                        continue;
                    }
                }
                if w <= 1e-15 * (1.0 + cell.mid.abs()) {
                    continue;
                }
                stack.push((s + 0.5 * w, 0.5 * w));
                stack.push((s - 0.5 * w, 0.5 * w));
            }
        }
        let inside = |t: f64| t.clamp(self.range.0, self.range.1);
        let mut out: Vec<f64> = out.into_iter().map(inside).collect();
        out.sort_by(f64::total_cmp);
        // One root on the joint of two cells is found from both.
        let same = 1e-13 * (1.0 + self.range.0.abs().max(self.range.1.abs()));
        out.dedup_by(|b, a| *b - *a <= same);
        if let (Some(period), [first, .., last]) = (self.ring, &out[..])
            && first + period - last <= same
        {
            out.pop();
        }
        Some(out)
    }

    /// Bisection with a secant start for the sign change of a monotone
    /// function; an end where the function vanishes to rounding counts.
    fn root(&self, f: &dyn Fn(f64) -> f64, (mut lo, mut hi): (f64, f64), rising: bool) -> f64 {
        let (mut flo, mut fhi) = (f(lo), f(hi));
        if (flo >= 0.0) == rising {
            return lo;
        }
        if (fhi <= 0.0) == rising {
            return hi;
        }
        for k in 0..100 {
            // Alternate the secant with bisection so that the bracket
            // always shrinks.
            let m = if k % 3 == 2 {
                0.5 * (lo + hi)
            } else {
                lo - flo * (hi - lo) / (fhi - flo)
            };
            if !(m > lo && m < hi) {
                break;
            }
            let g = f(m);
            if g == 0.0 {
                return m;
            }
            if (g > 0.0) == rising {
                (hi, fhi) = (m, g);
            } else {
                (lo, flo) = (m, g);
            }
        }
        if flo.abs() < fhi.abs() { lo } else { hi }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::brep::BrepCurve;
    use crate::ssi::solids;

    fn models() -> Vec<(&'static str, Model)> {
        let mut out = Vec::new();
        for place in solids::placements() {
            for solid in solids::all(&place) {
                for e in &solid.brep.edges {
                    let BrepCurve::Intersection(c) = &solid.brep.curves[e.curve.0] else {
                        continue;
                    };
                    let (range, ring) = match e.span {
                        crate::brep::EdgeSpan::Ring => ((0.0, c.period().unwrap()), true),
                        crate::brep::EdgeSpan::Bounded { range, .. } => (range, false),
                    };
                    out.push((solid.name, Model::new(c, range, ring).unwrap()));
                }
            }
        }
        out
    }

    /// Against the curve's own evaluation, which the model does not call
    /// between its cell middles.
    #[test]
    fn models_enclose_the_curve_and_its_derivatives() {
        for (name, m) in models() {
            let (t0, t1) = m.range;
            for k in 0..=97 {
                let t = t0 + (t1 - t0) * f64::from(k) / 97.0;
                let d = m.prep.derivs(t, 2).d;
                assert!((m.eval(t) - d[0]).norm() < 2e-14, "{name} {t}");
                assert!(
                    (m.deriv(t) - d[1]).norm() < 2e-12 * (1.0 + d[1].norm()),
                    "{name} {t}"
                );
                for w in [0.0, 1e-9, 1e-3, 0.2] {
                    let hi = if m.ring.is_some() {
                        t + w
                    } else {
                        (t + w).min(t1)
                    };
                    let jets = m.jets::<3>(Iv::new(t, hi));
                    let tight = 1e-11 + 40.0 * w * m.speed().max(1.0);
                    for u in [t, 0.5 * (t + hi), hi] {
                        let d = m.prep.derivs(u, 2).d;
                        for (i, jet) in jets.iter().enumerate() {
                            let slack = 1e-14;
                            let want = [d[0], d[1], d[2] * 0.5].map(|v| v.to_array()[i]);
                            for (j, x) in want.into_iter().enumerate() {
                                let c = jet.c[j].inflate(slack * 10f64.powi(j as i32));
                                assert!(
                                    c.lo() <= x && x <= c.hi(),
                                    "{name} {t} {w} {j}: {c:?} {x}"
                                );
                            }
                            let width = jet.c[0].width();
                            assert!(width < tight, "{name} {t} {w} {width:e}");
                        }
                    }
                }
            }
        }
    }

    /// Against a dense sampling with the curve's own evaluation.
    #[test]
    fn extremes_roots_and_distances_match_dense_samples() {
        let n = Vec3::new(0.36, 0.48, 0.8);
        for (name, m) in models() {
            let (t0, t1) = m.range;
            let points: Vec<Vec3> = (0..=2000)
                .map(|k| m.prep.eval(t0 + (t1 - t0) * f64::from(k) / 2000.0))
                .collect();
            let (lo, hi) = m.extremes(n);
            let values: Vec<f64> = points.iter().map(|p| p.dot(n)).collect();
            let most = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let least = values.iter().copied().fold(f64::INFINITY, f64::min);
            assert!(hi >= most && hi - most < 1e-5, "{name} {hi} {most}");
            assert!(lo <= least && least - lo < 1e-5, "{name} {lo} {least}");
            for share in [0.13, 0.5, 0.81] {
                let c = n * (lo + (hi - lo) * share);
                let roots = m.plane_roots(c, n, 1e-9, &|_| true).unwrap();
                let changes = values
                    .windows(2)
                    .filter(|w| (w[0] < c.dot(n)) != (w[1] < c.dot(n)))
                    .count();
                assert_eq!(roots.len(), changes, "{name} {share}");
                for t in roots {
                    assert!((m.prep.eval(t) - c).dot(n).abs() < 1e-13, "{name}");
                }
            }
            let p = points[700] + Vec3::new(0.02, -0.05, 0.03);
            let (t, d) = m.nearest(p);
            let sampled = points
                .iter()
                .map(|q| q.dist(p))
                .fold(f64::INFINITY, f64::min);
            assert!(d <= sampled && sampled - d < 1e-4, "{name} {d} {sampled}");
            assert!((m.prep.eval(t).dist(p) - d).abs() < 1e-13);
            assert_eq!(m.meets(p), Mag::Off);
            assert_eq!(m.meets(points[333]), Mag::On);
            assert!(m.clears(p, 0.999 * d) && !m.clears(p, d + 1e-12), "{name}");
            let reach = 0.3 * (hi - lo) + d;
            let near = points.iter().filter(|q| q.dist(p) <= reach);
            let sampled = near.map(|q| q.dot(n)).fold(f64::INFINITY, f64::min);
            let least = m
                .least_where(n, &|_, (x, r)| x.dist(p) - r <= reach)
                .unwrap();
            assert!(
                least <= sampled && sampled - least < 1e-2,
                "{name} {least} {sampled}"
            );
            let none = m.least_where(n, &|_, (x, r)| x.dist(p) - r <= 0.9 * d);
            assert_eq!(none, None, "{name}");
            let v = m.prep.derivs(t0 + 0.35 * (t1 - t0), 1).d[1];
            let side = v.cross(n).normalized().unwrap();
            assert_eq!(m.meets(points[700] + side * 5e-8), Mag::Ambiguous, "{name}");
            assert_eq!(m.meets(points[700] + side * 3e-7), Mag::Off, "{name}");
        }
    }
}
