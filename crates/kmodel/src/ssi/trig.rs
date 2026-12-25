//! Trigonometric polynomials of degree at most four and their certified
//! root isolation on the circle.
//!
//! Along a one-parameter family of fibers (the rulings of a cylinder or a
//! cone, the minor circles of a torus) the equation of a quadric or a plane
//! has coefficients that are trigonometric polynomials in the family angle
//! `u`. They are obtained exactly (up to the arithmetic of `T`) by sampling
//! the coefficient functions at nine equispaced angles and taking the
//! discrete Fourier transform, which is exact for degree ≤ 4.

use core::f64::consts::TAU;

use super::num::{Cx, Iv, Jet, Num};

/// Number of coefficients: constant, then `cos ku, sin ku` for `k = 1..=4`.
pub const NC: usize = 9;

/// `c[0] + Σ_k c[2k-1] cos(ku) + c[2k] sin(ku)`, `k = 1..=4`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Trig<T> {
    /// Coefficients.
    pub c: [T; NC],
}

/// `(sin ku, cos ku)`, `k = 1..=4`, at one argument: what several
/// polynomials evaluated there have in common, and most of their cost.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Harmonics<T, const N: usize>([(Jet<T, N>, Jet<T, N>); 4]);

impl<T: Num, const N: usize> Harmonics<T, N> {
    /// The harmonics of `u`.
    pub fn of(u: Jet<T, N>) -> Self {
        Self([1.0, 2.0, 3.0, 4.0].map(|k| u.scale(k).sincos()))
    }
}

impl<T: Num> Trig<T> {
    /// The zero polynomial.
    pub fn zero() -> Self {
        Trig {
            c: [T::cst(0.0); NC],
        }
    }

    /// The constant polynomial.
    pub fn constant(x: T) -> Self {
        let mut p = Self::zero();
        p.c[0] = x;
        p
    }

    /// Coefficients from samples `f(cos u_j, sin u_j)` at `u_j = 2πj/9`.
    pub fn from_samples(mut f: impl FnMut(T, T) -> T) -> Self {
        let mut sc = [(T::cst(0.0), T::cst(1.0)); NC];
        for (m, x) in sc.iter_mut().enumerate() {
            *x = T::turn(m, NC);
        }
        let mut vals = [T::cst(0.0); NC];
        for (j, v) in vals.iter_mut().enumerate() {
            *v = f(sc[j].1, sc[j].0);
        }
        let mut c = [T::cst(0.0); NC];
        let inv = 1.0 / NC as f64;
        let mut acc = T::cst(0.0);
        for v in vals {
            acc = acc + v;
        }
        c[0] = acc.scale(inv);
        for k in 1..=4 {
            let mut ac = T::cst(0.0);
            let mut as_ = T::cst(0.0);
            for (j, v) in vals.iter().enumerate() {
                let (s, co) = sc[(k * j) % NC];
                ac = ac + *v * co;
                as_ = as_ + *v * s;
            }
            c[2 * k - 1] = ac.scale(2.0 * inv);
            c[2 * k] = as_.scale(2.0 * inv);
        }
        Trig { c }
    }

    /// Value and derivatives at a jet argument.
    pub fn at<const N: usize>(&self, u: Jet<T, N>) -> Jet<T, N> {
        self.on(&Harmonics::of(u))
    }

    /// [`Self::at`] the argument `h` was made of.
    pub fn on<const N: usize>(&self, h: &Harmonics<T, N>) -> Jet<T, N> {
        let mut r = Jet::cst(self.c[0]);
        for (k, (s, c)) in h.0.iter().enumerate() {
            let (a, b) = (self.c[2 * k + 1], self.c[2 * k + 2]);
            r = r + c.mul_s(a) + s.mul_s(b);
        }
        r
    }

    /// Value at a scalar argument.
    pub fn at1(&self, u: T) -> T {
        self.at::<1>(Jet::cst(u)).v()
    }

    /// Exact derivative polynomial.
    pub fn deriv(&self) -> Self {
        let mut d = Self::zero();
        for k in 1..=4 {
            let kf = k as f64;
            d.c[2 * k - 1] = self.c[2 * k].scale(kf);
            d.c[2 * k] = (-self.c[2 * k - 1]).scale(kf);
        }
        d
    }

    /// Pointwise combination of coefficients.
    pub fn map2(&self, o: &Self, f: impl Fn(T, T) -> T) -> Self {
        let mut c = self.c;
        for (x, y) in c.iter_mut().zip(o.c) {
            *x = f(*x, y);
        }
        Trig { c }
    }
}

impl Trig<f64> {
    /// Interval enclosure of the float coefficients.
    pub fn iv(&self) -> Trig<Iv> {
        let mut c = [Iv::pt(0.0); NC];
        for (x, y) in c.iter_mut().zip(self.c) {
            *x = Iv::pt(y);
        }
        Trig { c }
    }

    /// Highest harmonic with a nonzero coefficient.
    pub fn degree(&self) -> usize {
        (1..=4)
            .rev()
            .find(|&k| self.c[2 * k - 1] != 0.0 || self.c[2 * k] != 0.0)
            .unwrap_or(0)
    }

    /// Sum of coefficient magnitudes: a bound on `max |p|`.
    pub fn amp(&self) -> f64 {
        self.c.iter().map(|x| x.abs()).sum()
    }

    /// Complex coefficients `d_k` (`k = -K..=K`, stored at `k + K`) with
    /// `p(u) = Σ d_k e^{iku}`.
    pub fn to_cx(&self, deg: usize) -> Vec<Cx> {
        let mut d = vec![Cx { re: 0.0, im: 0.0 }; 2 * deg + 1];
        d[deg] = Cx {
            re: self.c[0],
            im: 0.0,
        };
        for k in 1..=deg {
            let h = Cx {
                re: 0.5 * self.c[2 * k - 1],
                im: -0.5 * self.c[2 * k],
            };
            d[deg + k] = h;
            d[deg - k] = h.conj();
        }
        d
    }

    /// Real polynomial from complex coefficients `g` (`k = -K..=K` at
    /// `k + K`) multiplied by `factor`; the Hermitian part is kept.
    pub fn from_cx(g: &[Cx], factor: Cx) -> Trig<f64> {
        let deg = (g.len() - 1) / 2;
        let gk = |k: isize| g[(k + deg as isize) as usize].mul(factor);
        let mut p = Trig::<f64>::zero();
        p.c[0] = gk(0).re;
        for k in 1..=deg.min(4) {
            let a = gk(k as isize);
            let b = gk(-(k as isize)).conj();
            let h = a.add(b).scale(0.5);
            p.c[2 * k - 1] = 2.0 * h.re;
            p.c[2 * k] = -2.0 * h.im;
        }
        p
    }

    /// Value at `u`.
    pub fn val(&self, u: f64) -> f64 {
        self.at1(u)
    }
}

/// Deflate known roots from a trigonometric polynomial.
///
/// `p = F · q` where `F` is the product of the factors
/// `2(1 - cos(u - r))` for each double root `r` in `doubles` and, when
/// `pair` is `Some((u0, u1))`, `cos(u - m) - cos h` with `m, h` the midpoint
/// and half-width of `[u0, u1]`. Returns `q`, of degree reduced by the
/// number of removed root pairs. The division remainder is dropped: it
/// vanishes when the roots are exact and is of rounding size for accurate
/// roots.
pub fn deflate_roots(p: &Trig<f64>, doubles: &[f64], pair: Option<(f64, f64)>) -> Trig<f64> {
    let deg = 4;
    // P(z) = z^K Σ d_k z^k, coefficients of z^j at j.
    let mut poly = p.to_cx(deg);
    // Accumulated factor so that p = F(u) · z^{-K'} Q(z) · factor.
    let mut factor = Cx { re: 1.0, im: 0.0 };
    for &r in doubles {
        let w = Cx::cis(r);
        poly = super::num::deflate(&poly, w);
        poly = super::num::deflate(&poly, w);
        // 2(1 - cos(u - r)) = -z^{-1} w^{-1} (z - w)^2.
        factor = factor.mul(w).scale(-1.0);
    }
    if let Some((u0, u1)) = pair {
        poly = super::num::deflate(&poly, Cx::cis(u0));
        poly = super::num::deflate(&poly, Cx::cis(u1));
        // cos(u - m) - cos h = e^{-im} (z - w0)(z - w1) / (2z).
        let m = 0.5 * (u0 + u1);
        factor = factor.mul(Cx::cis(m)).scale(2.0);
    }
    // poly now has length 2K' + 1 and represents z^{K'} q(u) / factor.
    let kk = (poly.len().saturating_sub(1)) / 2;
    if poly.len() != 2 * kk + 1 || poly.is_empty() {
        return Trig::zero();
    }
    Trig::from_cx(&poly, factor)
}

/// One cell of a certified root isolation on the circle.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Cell {
    /// Certified positive (beyond the band, or monotone without a root).
    Pos(f64, f64),
    /// Certified negative.
    Neg(f64, f64),
    /// Exactly one simple root, with the sign change `rising` (− to +).
    Root(f64, f64, bool),
    /// Unresolved: a value inside the band where the derivative may vanish.
    Crit(f64, f64),
}

impl Cell {
    /// Parameter bounds.
    pub fn span(&self) -> (f64, f64) {
        match *self {
            Cell::Pos(a, b) | Cell::Neg(a, b) | Cell::Crit(a, b) | Cell::Root(a, b, _) => (a, b),
        }
    }
}

/// Failure of an isolation: the cell budget ran out.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Budget;

/// Interval value of `p` over `u` by the mean-value form intersected with
/// the direct enclosure, and the derivative enclosure.
pub fn enclose(p: &Trig<Iv>, u: Iv) -> (Iv, Iv) {
    let j = p.at::<2>(Jet::var(u));
    let m = Iv::pt(u.mid());
    let fm = p.at1(m);
    let mv = fm + j.c[1] * (u - m);
    let v = j.c[0].meet(mv).unwrap_or(j.c[0]);
    (v, j.c[1])
}

/// Certified root isolation of `p` on `[start, start + 2π)`.
///
/// A cell is classified positive or negative when its enclosure clears
/// `band(cell)` (an upper bound of the guard band in the units of `p`), or
/// when `p` is certified monotone on it with both endpoint signs certified
/// equal. It holds a simple root when `p` is monotone with certified
/// opposite endpoint signs. Cells narrower than `floor` that remain
/// undecided are critical; adjacent critical cells merge into clusters, and
/// adjacent cells of one sign merge. The list is ordered and covers the
/// whole period.
pub fn isolate(
    p: &Trig<Iv>,
    band: &dyn Fn(Iv) -> f64,
    start: f64,
    floor: f64,
    budget: usize,
) -> Result<Vec<Cell>, Budget> {
    let mut out: Vec<Cell> = Vec::new();
    // Initial split into 16 cells so that broad structure resolves early.
    let mut stack = Vec::new();
    let n0 = 16;
    for i in (0..n0).rev() {
        let a = start + TAU * i as f64 / n0 as f64;
        let b = start + TAU * (i + 1) as f64 / n0 as f64;
        stack.push((a, b));
    }
    let mut used = 0usize;
    let sign = |x: Iv| -> Option<bool> {
        if x.lo() > 0.0 {
            Some(true)
        } else if x.hi() < 0.0 {
            Some(false)
        } else {
            None
        }
    };
    let dp = p.deriv();
    while let Some((a, b)) = stack.pop() {
        used += 1;
        if used > budget {
            return Err(Budget);
        }
        let u = Iv::new(a, b);
        let (v, d1) = enclose(p, u);
        let (d2, _) = enclose(&dp, u);
        let d = d1.meet(d2).unwrap_or(d2);
        let bd = band(u);
        let cell = if v.lo() > bd {
            Some(Cell::Pos(a, b))
        } else if v.hi() < -bd {
            Some(Cell::Neg(a, b))
        } else if !d.has_zero() {
            let fa = p.at1(Iv::pt(a));
            let fb = p.at1(Iv::pt(b));
            match (sign(fa), sign(fb)) {
                (Some(true), Some(true)) => Some(Cell::Pos(a, b)),
                (Some(false), Some(false)) => Some(Cell::Neg(a, b)),
                (Some(false), Some(true)) => Some(Cell::Root(a, b, true)),
                (Some(true), Some(false)) => Some(Cell::Root(a, b, false)),
                _ => None,
            }
        } else if b - a < 1e-4 && bd.is_finite() && v.mag() <= bd {
            // Inside the band over a narrow cell, not monotone: finer cells
            // would stay in the band. (Wide cells are split first: `band`
            // is an upper bound over the cell and may be very loose.)
            Some(Cell::Crit(a, b))
        } else {
            None
        };
        // Indistinguishable from the rounding of the coefficients: splitting
        // cannot decide more.
        let cell = cell.or_else(|| {
            (b - a < 1e-4 && v.mag() <= 4.0 * p.at1(Iv::pt(u.mid())).width())
                .then_some(Cell::Crit(a, b))
        });
        match cell {
            Some(c) => push_merged(&mut out, c),
            None if b - a < floor => push_merged(&mut out, Cell::Crit(a, b)),
            None => {
                let m = a + (b - a) * 0.498_76;
                stack.push((m, b));
                stack.push((a, m));
            }
        }
    }
    Ok(out)
}

fn push_merged(out: &mut Vec<Cell>, c: Cell) {
    if let Some(last) = out.last_mut() {
        match (*last, c) {
            (Cell::Pos(a, _), Cell::Pos(_, b)) => {
                *last = Cell::Pos(a, b);
                return;
            }
            (Cell::Neg(a, _), Cell::Neg(_, b)) => {
                *last = Cell::Neg(a, b);
                return;
            }
            (Cell::Crit(a, _), Cell::Crit(_, b)) => {
                *last = Cell::Crit(a, b);
                return;
            }
            _ => {}
        }
    }
    out.push(c);
}

/// Refine a simple root of `p` inside `[a, b]` (where `p` changes sign) to
/// full precision by safeguarded Newton steps; deterministic.
pub fn refine_root(p: &Trig<f64>, a: f64, b: f64) -> f64 {
    let dp = p.deriv();
    let (mut lo, mut hi) = (a, b);
    let flo = p.val(lo);
    let rising = flo < 0.0;
    let mut x = 0.5 * (lo + hi);
    for _ in 0..100 {
        let fx = p.val(x);
        if fx == 0.0 {
            return x;
        }
        if (fx < 0.0) == rising {
            lo = x;
        } else {
            hi = x;
        }
        let d = dp.val(x);
        let mut nx = if d != 0.0 { x - fx / d } else { f64::NAN };
        if !(nx > lo && nx < hi) {
            nx = 0.5 * (lo + hi);
        }
        if (nx - x).abs() <= 4.0 * f64::EPSILON * x.abs().max(1.0) || hi - lo <= f64::EPSILON {
            return nx;
        }
        x = nx;
    }
    x
}

/// Locate the extremum of `p` (zero of `p'`) inside `[a, b]` by bisection
/// on the sign of `p'`, falling back to the midpoint when `p'` keeps one
/// sign; deterministic.
pub fn refine_extremum(p: &Trig<f64>, a: f64, b: f64) -> f64 {
    let dp = p.deriv();
    let (fa, fb) = (dp.val(a), dp.val(b));
    if fa == 0.0 {
        return a;
    }
    if fb == 0.0 {
        return b;
    }
    if (fa < 0.0) == (fb < 0.0) {
        // Widen the search: the extremum may sit just outside the cluster.
        let w = (b - a).max(1e-9);
        let (a2, b2) = (a - 4.0 * w, b + 4.0 * w);
        let (ga, gb) = (dp.val(a2), dp.val(b2));
        if (ga < 0.0) != (gb < 0.0) {
            return refine_root(&dp, a2, b2);
        }
        return 0.5 * (a + b);
    }
    refine_root(&dp, a, b)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn trig(c: [f64; NC]) -> Trig<f64> {
        Trig { c }
    }

    #[test]
    fn samples_recover_coefficients_exactly() {
        let p = trig([0.3, -1.0, 2.0, 0.5, -0.25, 0.0, 0.125, 1.5, -0.75]);
        let q = Trig::<f64>::from_samples(|c, s| {
            let u = kcore::math::atan2(s, c);
            p.val(u)
        });
        for (a, b) in p.c.iter().zip(q.c) {
            assert!((a - b).abs() < 1e-14, "{a} {b}");
        }
        // Interval sampling encloses the exact coefficients.
        let pi = p.iv();
        let qi = Trig::<Iv>::from_samples(|c, s| {
            // p evaluated from the interval cos/sin through angle addition.
            let mut r = pi.c[0];
            let (mut ck, mut sk) = (c, s);
            for k in 1..=4 {
                r = r + pi.c[2 * k - 1] * ck + pi.c[2 * k] * sk;
                let n = ck * c - sk * s;
                sk = sk * c + ck * s;
                ck = n;
            }
            r
        });
        for (a, b) in p.c.iter().zip(qi.c) {
            assert!(b.lo() <= *a && *a <= b.hi() && b.width() < 1e-12);
        }
    }

    #[test]
    fn isolation_finds_simple_roots_and_flags_double_ones() {
        // (cos u - 0.3)(sin u + 0.2) has four simple roots.
        let p = Trig::<f64>::from_samples(|c, s| (c - 0.3) * (s + 0.2));
        let cells = isolate(&p.iv(), &|_| 0.0, 0.1, 1e-9, 100_000).unwrap();
        let roots: Vec<_> = cells
            .iter()
            .filter(|c| matches!(c, Cell::Root(..)))
            .collect();
        assert_eq!(roots.len(), 4);
        for c in &roots {
            let (a, b) = c.span();
            let r = refine_root(&p, a, b);
            assert!(p.val(r).abs() < 1e-14);
        }
        // (cos u - 1)² · 1 = double root at u = 0 (and the band at 1e-12).
        let q = Trig::<f64>::from_samples(|c, _| (c - 1.0) * (c - 1.0));
        let cells = isolate(&q.iv(), &|_| 1e-12, 0.1, 1e-6, 100_000).unwrap();
        // Critical cells only near u = 2π (the period starts at 0.1).
        for c in &cells {
            if let Cell::Crit(a, b) = c {
                assert!(
                    (a - TAU).abs() < 1e-2 && (b - TAU).abs() < 1e-2,
                    "{cells:?}"
                );
            }
        }
        assert!(cells.iter().any(|c| matches!(c, Cell::Crit(..))));
        assert!(!cells.iter().any(|c| matches!(c, Cell::Root(..))));
    }

    #[test]
    fn deflation_divides_out_roots() {
        // p = (cos(u - 0.4) - cos 0.9) · 2(1 - cos(u - 2.5)) · (1.5 + sin u).
        let (m, h, r) = (0.4, 0.9, 2.5);
        let f = |u: f64| {
            (kcore::math::cos(u - m) - kcore::math::cos(h))
                * 2.0
                * (1.0 - kcore::math::cos(u - r))
                * (1.5 + kcore::math::sin(u))
        };
        let p = Trig::<f64>::from_samples(|c, s| f(kcore::math::atan2(s, c)));
        let q = deflate_roots(&p, &[r], Some((m - h, m + h)));
        for k in 0..50 {
            let u = 0.13 * k as f64;
            let expect = 1.5 + kcore::math::sin(u);
            assert!(
                (q.val(u) - expect).abs() < 1e-13,
                "{u}: {} {expect}",
                q.val(u)
            );
        }
    }
}
