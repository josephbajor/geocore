//! Splines as homogeneous Bézier pieces, and back.
//!
//! The operations that make splines compatible with each other (common
//! breaks, a common degree, a change of parameter, a common factor of the
//! homogeneous coordinates) are local to a polynomial piece. A
//! [`Piecewise`] holds the pieces with the order of continuity known at
//! every break, and [`Piecewise::spline`] writes them as one clamped
//! B-spline whose knots have just the multiplicity that continuity needs.
//! Every operation is exact up to rounding.

use super::knots::KnotVector;
use super::ncurve::NurbsCurve;
use super::ops::Hpt;
use crate::vec::Point3;
use kcore::error::{Error, Result};

/// A homogeneous row `(w x, w y, w z, w)`.
pub type Row = [f64; 4];

fn mix(a: &Row, b: &Row, s: f64) -> Row {
    core::array::from_fn(|k| a[k] * (1.0 - s) + b[k] * s)
}

fn invalid<T>(reason: &'static str) -> Result<T> {
    Err(Error::InvalidGeometry { reason })
}

/// `n` over `k`, exact for the degrees in use.
fn binomial(n: usize, k: usize) -> f64 {
    (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64)
}

/// Product of two Bernstein forms, one of them scalar.
fn product(a: &[Row], b: &[f64]) -> Vec<Row> {
    let (m, n) = (a.len() - 1, b.len() - 1);
    (0..=m + n)
        .map(|k| {
            let mut sum = [0.0; 4];
            for i in k.saturating_sub(n)..=k.min(m) {
                let share = binomial(m, i) * binomial(n, k - i) / binomial(m + n, k);
                for (s, x) in sum.iter_mut().zip(a[i]) {
                    *s += share * x * b[k - i];
                }
            }
            sum
        })
        .collect()
}

/// The multi-affine form of a Bernstein piece at one argument per degree.
fn blossom(c: &[Row], args: impl Iterator<Item = f64>) -> Row {
    let mut d = c.to_vec();
    for s in args {
        for i in 0..d.len() - 1 {
            d[i] = mix(&d[i], &d[i + 1], s);
        }
        d.pop();
    }
    d[0]
}

/// A piecewise quadratic scalar function on `[0, 1]` with a continuous
/// first derivative, in Bernstein form.
#[derive(Debug, Clone, PartialEq)]
pub struct Quadratic {
    breaks: Vec<f64>,
    pieces: Vec<[f64; 3]>,
}

impl Quadratic {
    /// The increasing map of `[0, 1]` onto itself with these end slopes,
    /// both in `(0, 2]` and not both `2`.
    pub fn reparametrization(slopes: [f64; 2]) -> Result<Quadratic> {
        let [a, b] = slopes;
        if !(a > 0.0 && b > 0.0 && a <= 2.0 && b <= 2.0 && a + b < 4.0) {
            return invalid("end slopes of a reparametrization");
        }
        // The slope is linear on either half; its integral is one.
        let middle = 0.25 * (a + 0.5 * (4.0 - a - b));
        Ok(Quadratic {
            breaks: vec![0.0, 0.5, 1.0],
            pieces: vec![[0.0, 0.25 * a, middle], [middle, 1.0 - 0.25 * b, 1.0]],
        })
    }

    /// A positive function with these positive end values and end slopes.
    pub fn positive(values: [f64; 2], slopes: [f64; 2]) -> Result<Quadratic> {
        if !(values.iter().all(|v| *v > 0.0) && slopes.iter().all(|s| s.is_finite())) {
            return invalid("end values of a positive function");
        }
        // Towards the inside the function falls to half its end value at
        // the most over the first part of its length.
        let part = |value: f64, fall: f64| {
            if fall * 0.5 <= value {
                0.5
            } else {
                value / fall
            }
        };
        let (p, q) = (part(values[0], -slopes[0]), part(values[1], slopes[1]));
        let near = values[0] + 0.5 * p * slopes[0];
        let far = values[1] - 0.5 * q * slopes[1];
        if p + q == 1.0 {
            let middle = 0.5 * (near + far);
            return Ok(Quadratic {
                breaks: vec![0.0, 0.5, 1.0],
                pieces: vec![[values[0], near, middle], [middle, far, values[1]]],
            });
        }
        let level = 0.5 * (near + far);
        let length = 1.0 - p - q;
        let joint = |x: f64, share: f64| (x * length + level * share) / (length + share);
        let (a, b) = (joint(near, p), joint(far, q));
        Ok(Quadratic {
            breaks: vec![0.0, p, 1.0 - q, 1.0],
            pieces: vec![[values[0], near, a], [a, level, b], [b, far, values[1]]],
        })
    }

    /// Breaks, ends included.
    pub fn breaks(&self) -> &[f64] {
        &self.breaks
    }

    fn piece_of(&self, t: f64) -> usize {
        self.breaks
            .partition_point(|&b| b <= t)
            .clamp(1, self.pieces.len())
            - 1
    }

    /// Value.
    pub fn eval(&self, t: f64) -> f64 {
        let k = self.piece_of(t);
        self.polar(k, t, t)
    }

    fn polar(&self, k: usize, s: f64, t: f64) -> f64 {
        let (a, b) = (self.breaks[k], self.breaks[k + 1]);
        let [x, y, z] = self.pieces[k];
        let (s, t) = ((s - a) / (b - a), (t - a) / (b - a));
        let (p, q) = (x * (1.0 - s) + y * s, y * (1.0 - s) + z * s);
        p * (1.0 - t) + q * t
    }

    /// Bernstein coefficients on a part of one piece.
    fn over(&self, a: f64, b: f64) -> [f64; 3] {
        let k = self.piece_of(0.5 * (a + b));
        [
            self.polar(k, a, a),
            self.polar(k, a, b),
            self.polar(k, b, b),
        ]
    }

    /// Where an increasing function takes a value of its range.
    fn inverse(&self, value: f64) -> f64 {
        let k = (0..self.pieces.len() - 1)
            .find(|&k| value <= self.pieces[k][2])
            .unwrap_or(self.pieces.len() - 1);
        let [x, y, z] = self.pieces[k];
        // x + 2 (y − x) s + (x − 2y + z) s² = value, the root in [0, 1].
        let (half, curve, rise) = (y - x, x - 2.0 * y + z, value - x);
        let root = (half * half + curve * rise).max(0.0).sqrt();
        let s = if rise <= 0.0 {
            0.0
        } else {
            (rise / (half + root)).min(1.0)
        };
        self.breaks[k] + (self.breaks[k + 1] - self.breaks[k]) * s
    }
}

/// A spline curve as homogeneous Bézier pieces.
#[derive(Debug, Clone, PartialEq)]
pub struct Piecewise {
    degree: usize,
    breaks: Vec<f64>,
    pieces: Vec<Vec<Row>>,
    /// Order of continuity at every inner break.
    orders: Vec<usize>,
}

impl Piecewise {
    /// The pieces of a clamped spline.
    pub fn of(curve: &NurbsCurve) -> Result<Piecewise> {
        let kv = curve.knots();
        if !kv.is_clamped() {
            return invalid("the pieces of a spline need clamped knots");
        }
        let (p, knots) = (curve.degree(), kv.as_slice());
        let rows: Vec<Row> = (curve.points().iter().enumerate())
            .map(|(i, &q)| {
                let h = Hpt::lift(q, curve.weights().map_or(1.0, |w| w[i]));
                [h.x, h.y, h.z, h.w]
            })
            .collect();
        let mut breaks = vec![knots[p]];
        let (mut pieces, mut orders) = (Vec::new(), Vec::new());
        for r in (p..rows.len()).filter(|&r| knots[r] < knots[r + 1]) {
            let (a, b) = (knots[r], knots[r + 1]);
            if !pieces.is_empty() {
                orders.push(p.saturating_sub(kv.multiplicity(a)));
            }
            pieces.push(
                (0..=p)
                    .map(|j| {
                        let mut d = rows[r - p..=r].to_vec();
                        for k in 1..=p {
                            let x = if k <= p - j { a } else { b };
                            for i in (k..=p).rev() {
                                let (lo, hi) = (knots[r - p + i], knots[r + 1 + i - k]);
                                d[i] = mix(&d[i - 1], &d[i], (x - lo) / (hi - lo));
                            }
                        }
                        d[p]
                    })
                    .collect(),
            );
            breaks.push(b);
        }
        Ok(Piecewise {
            degree: p,
            breaks,
            pieces,
            orders,
        })
    }

    /// From pieces with their breaks and orders of continuity at the inner
    /// ones. The caller vouches for the orders.
    pub fn new(breaks: Vec<f64>, pieces: Vec<Vec<Row>>, orders: Vec<usize>) -> Result<Piecewise> {
        let count = pieces.first().map_or(0, Vec::len);
        if count < 2
            || pieces.iter().any(|c| c.len() != count)
            || breaks.len() != pieces.len() + 1
            || orders.len() + 1 != pieces.len()
            || !breaks.windows(2).all(|w| w[0] < w[1])
        {
            return invalid("inconsistent Bézier pieces");
        }
        Ok(Piecewise {
            degree: count - 1,
            breaks,
            pieces,
            orders,
        })
    }

    /// Degree.
    pub fn degree(&self) -> usize {
        self.degree
    }

    /// Breaks, ends included.
    pub fn breaks(&self) -> &[f64] {
        &self.breaks
    }

    /// Orders of continuity at the inner breaks.
    pub fn orders(&self) -> &[usize] {
        &self.orders
    }

    /// Homogeneous Bernstein coefficients of every piece.
    pub fn pieces(&self) -> &[Vec<Row>] {
        &self.pieces
    }

    /// The parameter mapped affinely onto `[0, 1]`.
    pub fn on_unit(mut self) -> Piecewise {
        let last = self.breaks.len() - 1;
        let (a, b) = (self.breaks[0], self.breaks[last]);
        for x in &mut self.breaks {
            *x = (*x - a) / (b - a);
        }
        self.breaks[0] = 0.0;
        self.breaks[last] = 1.0;
        self
    }

    /// The curve on `[0, 1]` traversed backwards.
    pub fn reversed(mut self) -> Piecewise {
        self.breaks = self.breaks.iter().rev().map(|x| 1.0 - x).collect();
        self.orders.reverse();
        self.pieces.reverse();
        for c in &mut self.pieces {
            c.reverse();
        }
        self
    }

    /// The part between two parameters.
    pub fn between(&self, a: f64, b: f64) -> Result<Piecewise> {
        let last = self.breaks[self.breaks.len() - 1];
        if !(self.breaks[0] <= a && a < b && b <= last) {
            return invalid("part outside a spline");
        }
        let whole = self.with_breaks(&[a, b], 0.0);
        let at = |x: f64| whole.breaks.partition_point(|&k| k < x);
        let (i, j) = (at(a), at(b));
        Ok(Piecewise {
            degree: self.degree,
            breaks: whole.breaks[i..=j].to_vec(),
            pieces: whole.pieces[i..j].to_vec(),
            orders: whole.orders[i..j - 1].to_vec(),
        })
    }

    /// Followed by another curve that starts where this one ends, joined
    /// with an order of continuity; the parameter runs on.
    pub fn followed_by(mut self, next: &Piecewise, order: usize) -> Result<Piecewise> {
        if next.degree != self.degree {
            return invalid("joined curves of different degrees");
        }
        let end = self.breaks[self.breaks.len() - 1];
        let shift = end - next.breaks[0];
        self.breaks
            .extend(next.breaks[1..].iter().map(|b| b + shift));
        self.orders.push(order);
        self.orders.extend(&next.orders);
        self.pieces.extend(next.pieces.iter().cloned());
        Ok(self)
    }

    /// Cut at further parameters; one within `same` of a break is that
    /// break. The curve is unchanged and analytic at the new breaks.
    pub fn with_breaks(&self, at: &[f64], same: f64) -> Piecewise {
        let mut out = self.clone();
        for &x in at {
            let k = out.breaks.partition_point(|&b| b <= x);
            if k == 0
                || k == out.breaks.len()
                || x - out.breaks[k - 1] <= same
                || out.breaks[k] - x <= same
            {
                continue;
            }
            let (a, b) = (out.breaks[k - 1], out.breaks[k]);
            let s = (x - a) / (b - a);
            let c = &out.pieces[k - 1];
            let part = |low: bool| -> Vec<Row> {
                (0..=self.degree)
                    .map(|j| {
                        let ones = if low { 0 } else { j };
                        let cuts = if low { j } else { self.degree - j };
                        let zeros = self.degree - ones - cuts;
                        let args = core::iter::repeat_n(0.0, zeros)
                            .chain(core::iter::repeat_n(1.0, ones))
                            .chain(core::iter::repeat_n(s, cuts));
                        blossom(c, args)
                    })
                    .collect()
            };
            let (low, high) = (part(true), part(false));
            out.pieces.splice(k - 1..k, [low, high]);
            out.breaks.insert(k, x);
            out.orders.insert(k - 1, usize::MAX);
        }
        out
    }

    /// Written with a higher degree.
    pub fn elevated(mut self, degree: usize) -> Piecewise {
        if degree > self.degree {
            let ones = vec![1.0; degree - self.degree + 1];
            for c in &mut self.pieces {
                let ends = (c[0], c[self.degree]);
                *c = product(c, &ones);
                (c[0], c[degree]) = ends;
            }
            self.degree = degree;
        }
        self
    }

    /// The homogeneous coordinates times a function on `[0, 1]`, the domain
    /// of the curve: the same points, the degree two higher.
    pub fn times(&self, factor: &Quadratic) -> Piecewise {
        let mut out = self.with_breaks(&factor.breaks, 0.0);
        out.lower_orders(&factor.breaks);
        for (c, w) in out.pieces.iter_mut().zip(self::spans(&out.breaks)) {
            *c = product(c, &factor.over(w.0, w.1));
        }
        out.degree += 2;
        out
    }

    /// The breaks of a [`Quadratic`] join with a continuous slope only.
    fn lower_orders(&mut self, breaks: &[f64]) {
        for (order, b) in self.orders.iter_mut().zip(&self.breaks[1..]) {
            if breaks.contains(b) {
                *order = (*order).min(1);
            }
        }
    }

    /// The curve on `[0, 1]` after an increasing map of `[0, 1]` onto
    /// itself: `C(g(t))`, of twice the degree.
    pub fn after(&self, g: &Quadratic) -> Piecewise {
        // Preimages of the breaks, and the breaks of the map.
        let last = self.breaks.len() - 1;
        let mut breaks: Vec<(f64, f64, usize)> = (self.breaks.iter().enumerate())
            .map(|(k, &b)| {
                let t = match k {
                    0 => 0.0,
                    k if k == last => 1.0,
                    _ => g.inverse(b),
                };
                let order = if k == 0 || k == last {
                    0
                } else {
                    self.orders[k - 1]
                };
                (t, b, order)
            })
            .collect();
        for &t in &g.breaks[1..g.breaks.len() - 1] {
            match breaks.iter_mut().find(|b| (b.0 - t).abs() <= 1e-12) {
                Some(b) => {
                    b.0 = t;
                    b.2 = b.2.min(1);
                }
                None => breaks.push((t, g.eval(t), 1)),
            }
        }
        breaks.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut pieces = Vec::with_capacity(breaks.len() - 1);
        for w in breaks.windows(2) {
            let ((s, x, _), (t, y, _)) = (w[0], w[1]);
            let middle = 0.5 * (x + y);
            let k = self.breaks.partition_point(|&b| b <= middle) - 1;
            let (a, b) = (self.breaks[k], self.breaks[k + 1]);
            let [_, m, _] = g.over(s, t);
            let local = [x, m, y].map(|v| (v - a) / (b - a));
            // De Casteljau's steps with a polynomial in place of a number.
            let rest = local.map(|v| 1.0 - v);
            let mut level: Vec<Vec<Row>> = self.pieces[k].iter().map(|c| vec![*c]).collect();
            while level.len() > 1 {
                level = level
                    .windows(2)
                    .map(|pair| {
                        let (p, q) = (product(&pair[0], &rest), product(&pair[1], &local));
                        (p.iter().zip(&q))
                            .map(|(p, q)| core::array::from_fn(|k| p[k] + q[k]))
                            .collect()
                    })
                    .collect();
            }
            pieces.push(level.swap_remove(0));
        }
        Piecewise {
            degree: 2 * self.degree,
            orders: breaks[1..breaks.len() - 1].iter().map(|b| b.2).collect(),
            breaks: breaks.iter().map(|b| b.0).collect(),
            pieces,
        }
    }

    /// Give curves on `[0, 1]` one degree, one set of breaks and one order
    /// of continuity at each. Breaks within `same` of each other are one.
    pub fn compatible(curves: &mut [Piecewise], same: f64) {
        let degree = curves.iter().fold(1, |d, c| d.max(c.degree));
        let mut all: Vec<f64> = curves
            .iter()
            .flat_map(|c| c.breaks.iter().copied())
            .collect();
        all.sort_by(f64::total_cmp);
        let mut breaks: Vec<f64> = Vec::new();
        for b in all {
            if breaks.last().is_none_or(|last| b - last > same) {
                breaks.push(b);
            }
        }
        if let Some(last) = breaks.last_mut() {
            *last = 1.0;
        }
        for c in curves.iter_mut() {
            *c = c.with_breaks(&breaks, same).elevated(degree);
        }
        let orders: Vec<usize> = (0..breaks.len().saturating_sub(2))
            .map(|k| {
                (curves.iter())
                    .filter_map(|c| c.orders.get(k).copied())
                    .min()
                    .unwrap_or(0)
            })
            .collect();
        for c in curves.iter_mut().filter(|c| c.breaks.len() == breaks.len()) {
            c.breaks.clone_from(&breaks);
            c.orders.clone_from(&orders);
        }
    }

    /// Knots and homogeneous controls of the spline, each inner break with
    /// the multiplicity its order of continuity needs, or with that of
    /// `orders`, which must not exceed it.
    pub fn spline(&self, orders: &[usize]) -> Result<(Vec<f64>, Vec<Row>)> {
        let p = self.degree;
        if orders.len() != self.orders.len() {
            return invalid("one order of continuity for every inner break");
        }
        let last = self.breaks.len() - 1;
        let mut knots = vec![self.breaks[0]; p + 1];
        for (b, order) in self.breaks[1..].iter().zip(orders) {
            // An analytic break keeps one knot, so that it stays a break.
            knots.extend(core::iter::repeat_n(*b, p - (*order).min(p - 1)));
        }
        knots.extend(vec![self.breaks[last]; p + 1]);
        let count = knots.len() - p - 1;
        let controls = (0..count)
            .map(|i| {
                // The control is the blossom of any piece in its support;
                // the most central one extrapolates least.
                let centre = 2 * i + p;
                let r = (i.max(p)..=(i + p).min(count - 1))
                    .filter(|&r| knots[r] < knots[r + 1])
                    .min_by_key(|&r| (2 * r).abs_diff(centre))?;
                let k = self.breaks.partition_point(|&b| b <= knots[r]) - 1;
                let (a, b) = (self.breaks[k], self.breaks[k + 1]);
                let args = knots[i + 1..=i + p]
                    .iter()
                    .map(|x| if *x == b { 1.0 } else { (x - a) / (b - a) });
                Some(blossom(&self.pieces[k], args))
            })
            .collect::<Option<Vec<Row>>>()
            .ok_or(Error::InvalidGeometry {
                reason: "a spline control without support",
            })?;
        Ok((knots, controls))
    }

    /// The curve as a clamped spline with the fewest knots its known
    /// continuity allows; polynomial when every weight is one.
    pub fn curve(&self) -> Result<NurbsCurve> {
        let (knots, rows) = self.spline(&self.orders)?;
        curve_of(self.degree, knots, &rows)
    }
}

fn spans(breaks: &[f64]) -> Vec<(f64, f64)> {
    breaks.windows(2).map(|w| (w[0], w[1])).collect()
}

/// A spline curve from homogeneous controls, without weights when they are
/// all one.
pub fn curve_of(degree: usize, knots: Vec<f64>, rows: &[Row]) -> Result<NurbsCurve> {
    let (points, weights): (Vec<Point3>, Vec<f64>) = rows.iter().map(project).unzip();
    let plain = weights.iter().all(|&w| w == 1.0);
    NurbsCurve::new(degree, knots, points, (!plain).then_some(weights))
}

/// The point and weight of a homogeneous row.
pub fn project(row: &Row) -> (Point3, f64) {
    let [x, y, z, w] = *row;
    (Hpt { x, y, z, w }).project()
}

impl NurbsCurve {
    /// The same curve written with a higher degree; its continuity at every
    /// knot is kept, so each inner knot gains as many copies.
    pub fn with_degree(&self, degree: usize) -> Result<NurbsCurve> {
        if degree < self.degree() {
            return invalid("the degree of a spline can only be raised");
        }
        Piecewise::of(self)?.elevated(degree).curve()
    }

    /// The same curve with as few copies of every inner knot as leave it
    /// within `tolerance`, and a bound of the distance between the two.
    pub fn with_knots_removed(&self, tolerance: f64) -> Result<(NurbsCurve, f64)> {
        let mut form = Piecewise::of(self)?;
        let rational = self.is_rational();
        let distance = |thin: &NurbsCurve| -> Result<f64> {
            // Both curves over the same pieces: with weights in common the
            // distance is at most that of matching control points.
            let thin = Piecewise::of(thin)?.with_breaks(&form.breaks, 0.0);
            let mut worst = 0.0_f64;
            for (a, b) in form
                .pieces
                .iter()
                .flatten()
                .zip(thin.pieces.iter().flatten())
            {
                let ((p, v), (q, w)) = (project(a), project(b));
                if rational && (v - w).abs() > 1e-14 * v.abs() {
                    return Ok(f64::INFINITY);
                }
                worst = worst.max(p.dist(q));
            }
            Ok(worst)
        };
        let mut orders = form.orders.clone();
        let mut bound = 0.0;
        for k in 0..orders.len() {
            while orders[k] + 1 < form.degree {
                let mut trial = orders.clone();
                trial[k] += 1;
                let (knots, rows) = form.spline(&trial)?;
                match distance(&curve_of(form.degree, knots, &rows)?)? {
                    d if d <= tolerance => (orders, bound) = (trial, d),
                    _ => break,
                }
            }
        }
        form.orders = orders;
        Ok((form.curve()?, bound))
    }
}

/// Interpolation of rows at given parameters by a cubic spline with
/// continuous second derivative (of lower degree when there are too few
/// conditions), the same linear map for every column of data.
#[derive(Debug, Clone, PartialEq)]
pub struct Interpolation {
    degree: usize,
    knots: Vec<f64>,
    /// Controls from the data: the values, then the prescribed slopes.
    map: Vec<Vec<f64>>,
}

/// Conditions one interpolation may take.
const MAX_CONDITIONS: usize = 512;

impl Interpolation {
    /// Open interpolation. At an end without a prescribed slope the first
    /// two pieces are one polynomial.
    pub fn open(params: &[f64], slopes: [bool; 2]) -> Result<Interpolation> {
        let last = params.len().wrapping_sub(1);
        if params.len() < 2 || !params.windows(2).all(|w| w[0] < w[1]) {
            return invalid("interpolation parameters must increase");
        }
        let count = params.len() + slopes.iter().filter(|s| **s).count();
        if count > MAX_CONDITIONS {
            return invalid("too many interpolation conditions");
        }
        let degree = 3.min(count - 1);
        let mut knots = vec![params[0]; degree + 1];
        let from = 1 + usize::from(!slopes[0]);
        knots.extend((from..).take(count - degree - 1).map(|k| params[k]));
        knots.extend(vec![params[last]; degree + 1]);
        let kv = KnotVector::new(degree, knots.clone())?;
        let mut rows = Vec::with_capacity(count);
        let mut row = |t: f64, order: usize| {
            let span = kv.find_span(t);
            let values = super::basis::ders_basis_funs(&kv, span, t, order);
            let mut row = vec![0.0; count];
            row[span - degree..=span].copy_from_slice(&values[order]);
            rows.push(row);
        };
        params.iter().for_each(|&t| row(t, 0));
        if slopes[0] {
            row(params[0], 1);
        }
        if slopes[1] {
            row(params[last], 1);
        }
        let mut map = inverse(rows)?;
        // The ends are interpolated without rounding.
        for (control, value) in [(0, 0), (count - 1, last)] {
            map[control] = (0..count)
                .map(|k| f64::from(u8::from(k == value)))
                .collect();
        }
        Ok(Interpolation { degree, knots, map })
    }

    /// Closed interpolation: `params` ends with the parameter where the
    /// first value returns.
    pub fn closed(params: &[f64]) -> Result<Interpolation> {
        let n = params.len().wrapping_sub(1);
        if params.len() < 4 || n > MAX_CONDITIONS || !params.windows(2).all(|w| w[0] < w[1]) {
            return invalid("closed interpolation needs three increasing parameters");
        }
        let (next, before) = (|i: usize| (i + 1) % n, |i: usize| (i + n - 1) % n);
        let h: Vec<f64> = params.windows(2).map(|w| w[1] - w[0]).collect();
        // h_i m_{i−1} + 2 (h_{i−1} + h_i) m_i + h_{i−1} m_{i+1} = r_i.
        let mut system = vec![vec![0.0; n]; n];
        for (i, row) in system.iter_mut().enumerate() {
            let (a, b) = (h[before(i)], h[i]);
            row[before(i)] += b;
            row[i] += 2.0 * (a + b);
            row[next(i)] += a;
        }
        let solve = inverse(system)?;
        let columns = (0..n)
            .map(|column| {
                let value = |i: usize| f64::from(u8::from(i % n == column));
                let secant = |i: usize| (value(i + 1) - value(i)) / h[i];
                let right: Vec<f64> = (0..n)
                    .map(|i| 3.0 * (secant(before(i)) * h[i] + secant(i) * h[before(i)]))
                    .collect();
                let slope: Vec<f64> = (solve.iter())
                    .map(|row| row.iter().zip(&right).map(|(a, b)| a * b).sum())
                    .collect();
                let pieces = (0..n)
                    .map(|i| {
                        let third = h[i] / 3.0;
                        let (a, b) = (value(i), value(i + 1));
                        [a, a + slope[i] * third, b - slope[next(i)] * third, b]
                            .map(|x| [x, 0.0, 0.0, 1.0])
                            .to_vec()
                    })
                    .collect();
                Piecewise::new(params.to_vec(), pieces, vec![2; n - 1])?.spline(&vec![2; n - 1])
            })
            .collect::<Result<Vec<_>>>()?;
        let count = columns[0].1.len();
        let map = (0..count)
            .map(|i| columns.iter().map(|c| c.1[i][0]).collect())
            .collect();
        Ok(Interpolation {
            degree: 3,
            knots: columns[0].0.clone(),
            map,
        })
    }

    /// Degree of the spline.
    pub fn degree(&self) -> usize {
        self.degree
    }

    /// Its knots.
    pub fn knots(&self) -> &[f64] {
        &self.knots
    }

    /// Controls for the values at the parameters, followed by the
    /// prescribed slopes.
    pub fn controls(&self, data: &[Row]) -> Vec<Row> {
        self.map
            .iter()
            .map(|row| {
                // A row that picks one value gives it back unchanged.
                if let Some(k) = row.iter().position(|&x| x == 1.0)
                    && row.iter().filter(|x| **x != 0.0).count() == 1
                {
                    return data[k];
                }
                let mut sum = [0.0; 4];
                for (a, x) in row.iter().zip(data) {
                    for (s, x) in sum.iter_mut().zip(x) {
                        *s += a * x;
                    }
                }
                sum
            })
            .collect()
    }
}

/// The inverse of a small matrix by elimination with partial pivoting.
fn inverse(mut a: Vec<Vec<f64>>) -> Result<Vec<Vec<f64>>> {
    let n = a.len();
    let mut b: Vec<Vec<f64>> = (0..n)
        .map(|i| (0..n).map(|j| f64::from(u8::from(i == j))).collect())
        .collect();
    for col in 0..n {
        let size = |row: &Vec<f64>| row[col].abs();
        let pivot = (col..n).fold(col, |best, r| {
            if size(&a[r]) > size(&a[best]) {
                r
            } else {
                best
            }
        });
        let least = f64::MIN_POSITIVE.max(1e-14 * a[pivot].iter().fold(0.0, |m, x| x.abs().max(m)));
        if size(&a[pivot]) <= least {
            return invalid("singular interpolation system");
        }
        a.swap(col, pivot);
        b.swap(col, pivot);
        let (row_a, row_b) = (a[col].clone(), b[col].clone());
        for r in (0..n).filter(|&r| r != col) {
            let factor = a[r][col] / row_a[col];
            if factor != 0.0 {
                for (x, y) in a[r].iter_mut().zip(&row_a) {
                    *x -= factor * y;
                }
                for (x, y) in b[r].iter_mut().zip(&row_b) {
                    *x -= factor * y;
                }
            }
        }
    }
    for (row, a) in b
        .iter_mut()
        .zip(&a)
        .enumerate()
        .map(|(i, (b, a))| (b, a[i]))
    {
        for x in row {
            *x /= a;
        }
    }
    Ok(b)
}

/// The closed cubic spline with continuous second derivative through
/// `points`, in order and back to the first (which is not repeated),
/// parametrized by chord length.
pub fn interpolate_closed(points: &[Point3]) -> Result<NurbsCurve> {
    let n = points.len();
    let mut params = vec![0.0];
    let mut t = 0.0;
    for i in 0..n {
        let chord = points[i].dist(points[(i + 1) % n]);
        if !(chord > 0.0 && chord.is_finite()) {
            return invalid("interpolation points must be pairwise distinct in sequence");
        }
        t += chord;
        params.push(t);
    }
    let map = Interpolation::closed(&params)?;
    let data: Vec<Row> = points.iter().map(|p| [p.x, p.y, p.z, 1.0]).collect();
    let points = map.controls(&data);
    let points = points
        .iter()
        .map(|r| Point3::new(r[0], r[1], r[2]))
        .collect();
    NurbsCurve::new(3, map.knots, points, None)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::Curve;

    fn wavy() -> NurbsCurve {
        let points = [
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.5],
            [2.5, 1.0, -1.0],
            [4.0, 3.0, 0.0],
            [5.0, 0.5, 2.0],
            [6.0, 0.0, 1.0],
        ];
        NurbsCurve::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 0.3, 0.6, 1.0, 1.0, 1.0, 1.0],
            points.map(Point3::from_array).to_vec(),
            Some(vec![1.0, 0.7, 1.4, 1.0, 2.0, 1.3]),
        )
        .unwrap()
    }

    #[track_caller]
    fn same(a: &NurbsCurve, b: &NurbsCurve, map: impl Fn(f64) -> f64) {
        for k in 0..=200 {
            let t = f64::from(k) / 200.0;
            let d = a.eval(t).dist(b.eval(map(t)));
            assert!(d < 1e-13, "{t}: {d:e}");
        }
    }

    #[test]
    fn a_spline_survives_its_piecewise_form() {
        let c = wavy();
        let form = Piecewise::of(&c).unwrap();
        assert_eq!(form.orders(), [2, 2]);
        let back = form.curve().unwrap();
        assert_eq!(back.knots(), c.knots());
        same(&back, &c, |t| t);
        for (p, q) in back.points().iter().zip(c.points()) {
            assert!(p.dist(*q) < 1e-13);
        }
        same(&form.clone().reversed().curve().unwrap(), &c, |t| 1.0 - t);
        let part = form.between(0.2, 0.7).unwrap().on_unit().curve().unwrap();
        same(&part, &c, |t| 0.2 + 0.5 * t);
        let ends = [
            form.between(0.0, 0.45).unwrap(),
            form.between(0.45, 1.0).unwrap(),
        ];
        let [first, second] = ends;
        same(
            &first.followed_by(&second, 2).unwrap().curve().unwrap(),
            &c,
            |t| t,
        );
    }

    #[test]
    fn a_higher_degree_and_removed_knots_keep_the_curve() {
        let c = wavy();
        let up = c.with_degree(6).unwrap();
        assert_eq!((up.degree(), up.points().len()), (6, 15));
        same(&up, &c, |t| t);
        assert!(up.with_degree(5).is_err());
        let fine = c.with_knots_refined(&[0.1, 0.3, 0.5, 0.5, 0.9]).unwrap();
        let (thin, bound) = fine.with_knots_removed(1e-12).unwrap();
        assert_eq!(thin.points().len(), c.points().len() + 3);
        assert!(bound < 1e-13);
        same(&thin, &c, |t| t);
    }

    #[test]
    fn compatible_curves_keep_their_points() {
        let c = wavy();
        let line = [Point3::new(0.0, 1.0, 0.0), Point3::new(3.0, 1.0, 2.0)];
        let line = NurbsCurve::new(1, vec![0.0, 0.0, 1.0, 1.0], line.to_vec(), None).unwrap();
        let other = interpolate_closed(&c.points()[..5]).unwrap();
        let width = other.param_range().hi;
        let mut all = [&c, &line, &other].map(|c| Piecewise::of(c).unwrap().on_unit());
        Piecewise::compatible(&mut all, 1e-12);
        let made = all.map(|c| c.curve().unwrap());
        assert_eq!(made[0].knots(), made[1].knots());
        assert_eq!(made[0].knots(), made[2].knots());
        // Three ends of the cubic pieces of each, joined twice smoothly.
        assert_eq!(made[0].points().len(), 4 + 2 + 4);
        same(&made[0], &c, |t| t);
        same(&made[1], &line, |t| t);
        same(&made[2], &other, |t| t * width);
    }

    #[test]
    fn factors_and_changes_of_parameter_keep_the_points() {
        let c = wavy();
        let form = Piecewise::of(&c).unwrap();
        for (values, slopes) in [([1.0, 1.0 / 1.3], [0.9, 0.2]), ([2.0, 0.5], [-30.0, 9.0])] {
            let factor = Quadratic::positive(values, slopes).unwrap();
            let step = 1e-7;
            assert!((factor.eval(0.0) - values[0]).abs() < 1e-15);
            assert!((factor.eval(1.0) - values[1]).abs() < 1e-15);
            assert!(((factor.eval(step) - values[0]) / step - slopes[0]).abs() < 1e-4);
            assert!(((values[1] - factor.eval(1.0 - step)) / step - slopes[1]).abs() < 1e-4);
            for b in &factor.breaks()[1..factor.breaks().len() - 1] {
                let rise = |a: f64, b: f64| (factor.eval(b) - factor.eval(a)) / step;
                assert!((rise(b - step, *b) - rise(*b, b + step)).abs() < 1e-4);
            }
            let scaled = form.times(&factor).curve().unwrap();
            assert_eq!(scaled.degree(), 5);
            assert!(scaled.weights().unwrap().iter().all(|w| *w > 0.0));
            same(&scaled, &c, |t| t);
        }
        for slopes in [[0.3, 1.9], [1.0, 1.0], [1.9, 1.9]] {
            let g = Quadratic::reparametrization(slopes).unwrap();
            let moved = form.after(&g).curve().unwrap();
            assert_eq!(moved.degree(), 6);
            same(&moved, &c, |t| g.eval(t));
            let ratio = moved.eval_derivs(0.0, 1).d[1].norm() / c.eval_derivs(0.0, 1).d[1].norm();
            assert!((ratio - slopes[0]).abs() < 1e-12);
        }
        assert!(Quadratic::reparametrization([2.0, 2.0]).is_err());
        assert!(Quadratic::positive([0.0, 1.0], [0.0, 0.0]).is_err());
    }

    /// A cubic is its own interpolant whatever the end rule.
    #[test]
    fn interpolation_reproduces_cubics() {
        let f = |t: f64| [1.0 + t * (2.0 - t * (3.0 - t)), t * t * t, 1.0 - t, 1.0];
        let slope = |t: f64| [2.0 - t * (6.0 - 3.0 * t), 3.0 * t * t, -1.0, 0.0];
        for params in [vec![0.0, 0.3, 0.5, 1.2, 2.0], vec![0.0, 0.1, 0.9, 2.0]] {
            for slopes in [[false, false], [true, false], [false, true], [true, true]] {
                let map = Interpolation::open(&params, slopes).unwrap();
                let mut data: Vec<Row> = params.iter().map(|&t| f(t)).collect();
                data.extend(slopes[0].then(|| slope(0.0)));
                data.extend(slopes[1].then(|| slope(2.0)));
                let c = map.controls(&data);
                let c = curve_of(map.degree(), map.knots().to_vec(), &c);
                // The weight column stays one up to rounding.
                let c = c.unwrap();
                for k in 0..=40 {
                    let t = f64::from(k) / 20.0;
                    let [x, y, z, _] = f(t);
                    assert!(c.eval(t).dist(Point3::new(x, y, z)) < 1e-12);
                }
            }
        }
        // Two values and a slope give a parabola, two values a line.
        for (slopes, degree) in [([false, false], 1), ([true, false], 2), ([true, true], 3)] {
            let map = Interpolation::open(&[0.0, 1.0], slopes).unwrap();
            assert_eq!(map.degree(), degree);
        }
        assert!(Interpolation::open(&[0.0, 0.0], [false, false]).is_err());
    }

    /// Points of a circle: fourth-order convergence and smooth closure.
    #[test]
    fn closed_interpolation_approaches_a_circle() {
        let error = |n: u32| {
            let points: Vec<Point3> = (0..n)
                .map(|k| {
                    let t = core::f64::consts::TAU * f64::from(k) / f64::from(n);
                    let (s, c) = kcore::math::sincos(t);
                    Point3::new(c, s, 0.0)
                })
                .collect();
            let c = interpolate_closed(&points).unwrap();
            assert_eq!(c.points()[0], c.points()[c.points().len() - 1]);
            let r = c.param_range();
            for order in 1..=2 {
                let (a, b) = (c.eval_derivs(r.lo, order), c.eval_derivs(r.hi, order));
                assert!((a.d[order] - b.d[order]).norm() < 1e-10);
            }
            (0..=500).fold(0.0_f64, |worst, k| {
                let t = r.lo + (r.hi - r.lo) * f64::from(k) / 500.0;
                worst.max((c.eval(t).norm() - 1.0).abs())
            })
        };
        let (coarse, fine) = (error(16), error(32));
        assert!(coarse < 1e-3 && fine < coarse / 12.0, "{coarse:e} {fine:e}");
        assert!(interpolate_closed(&[Point3::new(0.0, 0.0, 0.0); 4]).is_err());
    }
}
