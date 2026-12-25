//! Self-contained numeric kernels for surface/surface intersection.
//!
//! * [`Iv`] — an outward-rounded interval that never panics: NaN results
//!   widen to the whole line and `0 · ∞` is taken as `0`, so enclosures stay
//!   valid through divisions by near-zero quantities.
//! * [`Num`] — the scalar protocol implemented by `f64` (evaluation) and
//!   [`Iv`] (certification). Every curve formula is written once, generic
//!   over it, so the certified enclosures are enclosures of exactly the
//!   function that `eval` computes.
//! * [`Jet`] — truncated Taylor series (normalized coefficients
//!   `f^(k)/k!`) with the arithmetic, square root and sine/cosine
//!   recurrences of automatic differentiation. A jet over an [`Iv`]
//!   argument encloses every derivative over the whole interval.
//! * [`Cx`] — the few complex operations polynomial deflation needs.

use core::ops::{Add, Mul, Neg, Sub};

use kcore::interval::Interval;

/// A closed interval `[lo, hi]`; `(-∞, ∞)` stands for "unknown".
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Iv {
    lo: f64,
    hi: f64,
}

impl Iv {
    /// The whole line.
    pub const WHOLE: Iv = Iv {
        lo: f64::NEG_INFINITY,
        hi: f64::INFINITY,
    };

    /// The point `0`.
    pub const ZERO: Iv = Iv { lo: 0.0, hi: 0.0 };

    /// Interval from two bounds in either order; NaN gives the whole line.
    pub fn new(a: f64, b: f64) -> Iv {
        if a.is_nan() || b.is_nan() {
            Iv::WHOLE
        } else if a <= b {
            Iv { lo: a, hi: b }
        } else {
            Iv { lo: b, hi: a }
        }
    }

    /// Point interval; NaN gives the whole line.
    pub fn pt(x: f64) -> Iv {
        Iv::new(x, x)
    }

    /// Lower bound.
    pub fn lo(self) -> f64 {
        self.lo
    }

    /// Upper bound.
    pub fn hi(self) -> f64 {
        self.hi
    }

    /// Midpoint (finite whenever both bounds are finite).
    pub fn mid(self) -> f64 {
        if self.lo.is_finite() && self.hi.is_finite() {
            0.5 * self.lo + 0.5 * self.hi
        } else if self.lo.is_finite() {
            self.lo
        } else if self.hi.is_finite() {
            self.hi
        } else {
            0.0
        }
    }

    /// Width `hi - lo`.
    pub fn width(self) -> f64 {
        self.hi - self.lo
    }

    /// Largest magnitude of a member.
    pub fn mag(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }

    /// Smallest magnitude of a member.
    pub fn mig(self) -> f64 {
        if self.lo > 0.0 {
            self.lo
        } else if self.hi < 0.0 {
            -self.hi
        } else {
            0.0
        }
    }

    /// Whether `0` is a member.
    pub fn has_zero(self) -> bool {
        self.lo <= 0.0 && self.hi >= 0.0
    }

    /// Whether both bounds are finite.
    pub fn is_finite(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite()
    }

    /// Smallest interval holding both.
    pub fn hull(self, o: Iv) -> Iv {
        Iv {
            lo: self.lo.min(o.lo),
            hi: self.hi.max(o.hi),
        }
    }

    /// Intersection, or `None` when disjoint.
    pub fn meet(self, o: Iv) -> Option<Iv> {
        let lo = self.lo.max(o.lo);
        let hi = self.hi.min(o.hi);
        (lo <= hi).then_some(Iv { lo, hi })
    }

    /// Bounds widened by `r ≥ 0` on both sides.
    pub fn inflate(self, r: f64) -> Iv {
        Iv::new(self.lo - r, self.hi + r)
    }

    /// Conversion to the kernel interval type.
    pub fn to_interval(self) -> Interval {
        if self.lo.is_nan() || self.hi.is_nan() {
            Interval::new(f64::NEG_INFINITY, f64::INFINITY)
        } else {
            Interval::new(self.lo, self.hi)
        }
    }

    /// Conversion from the kernel interval type.
    pub fn of(i: Interval) -> Iv {
        Iv::new(i.lo(), i.hi())
    }

    fn widened(lo: f64, hi: f64) -> Iv {
        if lo.is_nan() || hi.is_nan() {
            Iv::WHOLE
        } else {
            Iv {
                lo: lo.next_down(),
                hi: hi.next_up(),
            }
        }
    }

    /// Enclosure of `x²` (tighter than `x · x`).
    pub fn sqr(self) -> Iv {
        let (a, b) = (self.mig(), self.mag());
        Iv::widened(a * a, b * b).max0()
    }

    fn max0(self) -> Iv {
        Iv {
            lo: self.lo.max(0.0),
            hi: self.hi.max(0.0),
        }
    }

    /// Enclosure of `|x|`.
    pub fn abs(self) -> Iv {
        Iv {
            lo: self.mig(),
            hi: self.mag(),
        }
    }
}

fn prod(a: f64, b: f64) -> f64 {
    if a == 0.0 || b == 0.0 { 0.0 } else { a * b }
}

impl Add for Iv {
    type Output = Iv;
    fn add(self, o: Iv) -> Iv {
        Iv::widened(self.lo + o.lo, self.hi + o.hi)
    }
}

impl Sub for Iv {
    type Output = Iv;
    fn sub(self, o: Iv) -> Iv {
        Iv::widened(self.lo - o.hi, self.hi - o.lo)
    }
}

impl Neg for Iv {
    type Output = Iv;
    fn neg(self) -> Iv {
        Iv {
            lo: -self.hi,
            hi: -self.lo,
        }
    }
}

impl Mul for Iv {
    type Output = Iv;
    fn mul(self, o: Iv) -> Iv {
        let p = [
            prod(self.lo, o.lo),
            prod(self.lo, o.hi),
            prod(self.hi, o.lo),
            prod(self.hi, o.hi),
        ];
        let mut lo = p[0];
        let mut hi = p[0];
        for &v in &p[1..] {
            lo = lo.min(v);
            hi = hi.max(v);
        }
        Iv::widened(lo, hi)
    }
}

/// Scalar protocol shared by plain evaluation (`f64`) and certification
/// ([`Iv`]).
pub trait Num:
    Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Neg<Output = Self>
{
    /// The exact constant `x`.
    fn cst(x: f64) -> Self;
    /// Quotient; for intervals the whole line when the divisor holds zero.
    fn div(self, o: Self) -> Self;
    /// Square root of the non-negative part.
    fn sqrt(self) -> Self;
    /// `(sin x, cos x)` from the deterministic kernel routines.
    fn sincos(self) -> (Self, Self);
    /// A representative value (the value itself, or an interval midpoint).
    fn mid(self) -> f64;
    /// Whether an enclosure contains zero (always `false` for floats).
    fn straddles_zero(self) -> bool {
        false
    }
    /// Product with an exact constant.
    fn scale(self, k: f64) -> Self {
        self * Self::cst(k)
    }
    /// Square.
    fn sq(self) -> Self {
        self * self
    }
    /// `(sin, cos)` of the angle `2πm/n` (enclosed for intervals).
    fn turn(m: usize, n: usize) -> (Self, Self);
}

impl Num for f64 {
    fn cst(x: f64) -> f64 {
        x
    }
    fn div(self, o: f64) -> f64 {
        self / o
    }
    fn sqrt(self) -> f64 {
        self.max(0.0).sqrt()
    }
    fn sincos(self) -> (f64, f64) {
        kcore::math::sincos(self)
    }
    fn mid(self) -> f64 {
        self
    }
    fn turn(m: usize, n: usize) -> (f64, f64) {
        kcore::math::sincos(core::f64::consts::TAU * m as f64 / n as f64)
    }
}

impl Num for Iv {
    fn cst(x: f64) -> Iv {
        Iv::pt(x)
    }
    fn div(self, o: Iv) -> Iv {
        if o.has_zero() || !o.is_finite() || !self.is_finite() {
            return Iv::WHOLE;
        }
        let r = Iv::widened(1.0 / o.hi, 1.0 / o.lo);
        self * r
    }
    fn sqrt(self) -> Iv {
        if self.lo.is_nan() || self.hi.is_nan() {
            return Iv::new(0.0, f64::INFINITY);
        }
        let lo = if self.lo <= 0.0 {
            0.0
        } else {
            self.lo.sqrt().next_down().max(0.0)
        };
        let hi = if self.hi <= 0.0 {
            0.0
        } else {
            self.hi.sqrt().next_up()
        };
        Iv { lo, hi }
    }
    fn sincos(self) -> (Iv, Iv) {
        if !self.is_finite() {
            return (Iv::new(-1.0, 1.0), Iv::new(-1.0, 1.0));
        }
        let (s, c) = crate::numeric::isincos(self.to_interval());
        (Iv::of(s), Iv::of(c))
    }
    fn mid(self) -> f64 {
        Iv::mid(self)
    }
    fn straddles_zero(self) -> bool {
        self.has_zero()
    }
    fn sq(self) -> Iv {
        self.sqr()
    }
    fn turn(m: usize, n: usize) -> (Iv, Iv) {
        let tau = core::f64::consts::TAU;
        let t = Iv::new(tau.next_down(), tau.next_up()) * Iv::pt(m as f64);
        t.div(Iv::pt(n as f64)).sincos()
    }
}

/// Truncated Taylor series of order `N - 1`: `c[k] = f^(k)(t₀) / k!`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Jet<T, const N: usize> {
    /// Normalized Taylor coefficients.
    pub c: [T; N],
}

impl<T: Num, const N: usize> Jet<T, N> {
    /// The constant `x`.
    pub fn cst(x: T) -> Self {
        let mut c = [T::cst(0.0); N];
        c[0] = x;
        Jet { c }
    }

    /// The constant `x`, from a float.
    pub fn f(x: f64) -> Self {
        Self::cst(T::cst(x))
    }

    /// The independent variable at `x`.
    pub fn var(x: T) -> Self {
        let mut j = Self::cst(x);
        if N > 1 {
            j.c[1] = T::cst(1.0);
        }
        j
    }

    /// Value.
    pub fn v(&self) -> T {
        self.c[0]
    }

    /// The `k`-th derivative (`c[k] · k!`).
    pub fn d(&self, k: usize) -> T {
        if k >= N {
            return T::cst(0.0);
        }
        let mut f = 1.0;
        for i in 2..=k {
            f *= i as f64;
        }
        self.c[k].scale(f)
    }

    /// Product with an exact constant.
    pub fn scale(self, k: f64) -> Self {
        let mut c = self.c;
        for x in &mut c {
            *x = x.scale(k);
        }
        Jet { c }
    }

    /// Product with a scalar.
    pub fn mul_s(self, k: T) -> Self {
        let mut c = self.c;
        for x in &mut c {
            *x = *x * k;
        }
        Jet { c }
    }

    /// Sum with a scalar.
    pub fn add_s(self, k: T) -> Self {
        let mut c = self.c;
        c[0] = c[0] + k;
        Jet { c }
    }

    /// Quotient `self / y` (a named method, like the [`Num`] one, so that
    /// generic code reads the same for scalars and jets).
    #[allow(clippy::should_implement_trait)]
    pub fn div(self, y: Self) -> Self {
        let mut q = [T::cst(0.0); N];
        for k in 0..N {
            let mut acc = self.c[k];
            for j in 1..=k {
                acc = acc - y.c[j] * q[k - j];
            }
            q[k] = acc.div(y.c[0]);
        }
        Jet { c: q }
    }

    /// Square root (the argument's value must be positive for derivatives).
    pub fn sqrt(self) -> Self {
        let mut y = [T::cst(0.0); N];
        y[0] = self.c[0].sqrt();
        let two_y0 = y[0].scale(2.0);
        for k in 1..N {
            let mut acc = self.c[k];
            for j in 1..k {
                acc = acc - y[j] * y[k - j];
            }
            y[k] = acc.div(two_y0);
        }
        Jet { c: y }
    }

    /// `(sin, cos)` of the jet.
    pub fn sincos(self) -> (Self, Self) {
        let mut s = [T::cst(0.0); N];
        let mut c = [T::cst(0.0); N];
        let (s0, c0) = self.c[0].sincos();
        s[0] = s0;
        c[0] = c0;
        for k in 1..N {
            let mut as_ = T::cst(0.0);
            let mut ac = T::cst(0.0);
            for j in 1..=k {
                let jx = self.c[j].scale(j as f64);
                as_ = as_ + jx * c[k - j];
                ac = ac + jx * s[k - j];
            }
            let inv = 1.0 / k as f64;
            s[k] = as_.scale(inv);
            c[k] = (-ac).scale(inv);
        }
        (Jet { c: s }, Jet { c })
    }

    /// Square.
    pub fn sq(self) -> Self {
        self * self
    }

    /// The jet of the derivative, one order shorter (top coefficient zero).
    pub fn deriv(self) -> Self {
        let mut c = [T::cst(0.0); N];
        for (k, ck) in c.iter_mut().enumerate().take(N.saturating_sub(1)) {
            *ck = self.c[k + 1].scale((k + 1) as f64);
        }
        Jet { c }
    }
}

impl<T: Num, const N: usize> Add for Jet<T, N> {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        let mut c = self.c;
        for (x, y) in c.iter_mut().zip(o.c) {
            *x = *x + y;
        }
        Jet { c }
    }
}

impl<T: Num, const N: usize> Sub for Jet<T, N> {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        let mut c = self.c;
        for (x, y) in c.iter_mut().zip(o.c) {
            *x = *x - y;
        }
        Jet { c }
    }
}

impl<T: Num, const N: usize> Neg for Jet<T, N> {
    type Output = Self;
    fn neg(self) -> Self {
        let mut c = self.c;
        for x in &mut c {
            *x = -*x;
        }
        Jet { c }
    }
}

impl<T: Num, const N: usize> Mul for Jet<T, N> {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        let mut c = [T::cst(0.0); N];
        for (k, ck) in c.iter_mut().enumerate() {
            let mut acc = self.c[0] * o.c[k];
            for j in 1..=k {
                acc = acc + self.c[j] * o.c[k - j];
            }
            *ck = acc;
        }
        Jet { c }
    }
}

/// A three-vector of jets.
pub type JV<T, const N: usize> = [Jet<T, N>; 3];

/// Dot product of jet vectors.
pub fn jdot<T: Num, const N: usize>(a: &JV<T, N>, b: &JV<T, N>) -> Jet<T, N> {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Cross product of jet vectors.
pub fn jcross<T: Num, const N: usize>(a: &JV<T, N>, b: &JV<T, N>) -> JV<T, N> {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Constant jet vector from a float vector.
pub fn jvec<T: Num, const N: usize>(v: [f64; 3]) -> JV<T, N> {
    [Jet::f(v[0]), Jet::f(v[1]), Jet::f(v[2])]
}

/// A complex number (polynomial deflation only).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cx {
    /// Real part.
    pub re: f64,
    /// Imaginary part.
    pub im: f64,
}

impl Cx {
    /// `e^{iθ}`.
    pub fn cis(t: f64) -> Cx {
        let (s, c) = kcore::math::sincos(t);
        Cx { re: c, im: s }
    }

    /// Sum.
    #[allow(clippy::should_implement_trait)]
    pub fn add(self, o: Cx) -> Cx {
        Cx {
            re: self.re + o.re,
            im: self.im + o.im,
        }
    }

    /// Difference.
    #[allow(clippy::should_implement_trait)]
    pub fn sub(self, o: Cx) -> Cx {
        Cx {
            re: self.re - o.re,
            im: self.im - o.im,
        }
    }

    /// Product.
    #[allow(clippy::should_implement_trait)]
    pub fn mul(self, o: Cx) -> Cx {
        Cx {
            re: self.re * o.re - self.im * o.im,
            im: self.re * o.im + self.im * o.re,
        }
    }

    /// Product with a real.
    pub fn scale(self, k: f64) -> Cx {
        Cx {
            re: self.re * k,
            im: self.im * k,
        }
    }

    /// Complex conjugate.
    pub fn conj(self) -> Cx {
        Cx {
            re: self.re,
            im: -self.im,
        }
    }
}

/// Divide the polynomial `Σ p[j] z^j` by `(z - r)` and return the quotient
/// (the remainder, which is negligible for an accurate root, is dropped).
pub fn deflate(p: &[Cx], r: Cx) -> Vec<Cx> {
    let n = p.len();
    if n < 2 {
        return Vec::new();
    }
    // Synthetic division from the leading coefficient down.
    let mut q = vec![Cx { re: 0.0, im: 0.0 }; n - 1];
    let mut acc = p[n - 1];
    q[n - 2] = acc;
    for j in (1..n - 1).rev() {
        acc = p[j].add(acc.mul(r));
        q[j - 1] = acc;
    }
    q
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interval_jets_enclose_float_jets() {
        // f(t) = sqrt(1 + t²) · sin(3t) / (2 + cos t), derivatives to order 4.
        fn f<T: Num>(t: Jet<T, 5>) -> Jet<T, 5> {
            let (s3, _) = t.scale(3.0).sincos();
            let (_, c) = t.sincos();
            (t.sq().add_s(T::cst(1.0))).sqrt() * s3.div(c.add_s(T::cst(2.0)))
        }
        for k in 0..40 {
            let t0 = -2.0 + 0.1 * f64::from(k);
            let jf = f::<f64>(Jet::var(t0));
            let ji = f::<Iv>(Jet::var(Iv::new(t0 - 1e-3, t0 + 1e-3)));
            for o in 0..5 {
                assert!(
                    ji.c[o].lo() <= jf.c[o] && jf.c[o] <= ji.c[o].hi(),
                    "order {o} at {t0}"
                );
            }
            // Finite differences of order 2 against the jet derivative.
            let h = 1e-4;
            let v = |t: f64| f::<f64>(Jet::var(t)).v();
            let d1 = (v(t0 + h) - v(t0 - h)) / (2.0 * h);
            assert!((d1 - jf.d(1)).abs() < 1e-6 * (1.0 + d1.abs()));
        }
    }

    #[test]
    fn deflation_removes_a_known_root() {
        // (z - 2)(z - i)(z + 1) = z³ - (1+i) z² ... expand by multiplication.
        let roots = [
            Cx { re: 2.0, im: 0.0 },
            Cx { re: 0.0, im: 1.0 },
            Cx { re: -1.0, im: 0.0 },
        ];
        let mut p = vec![Cx { re: 1.0, im: 0.0 }];
        for r in roots {
            let mut n = vec![Cx { re: 0.0, im: 0.0 }; p.len() + 1];
            for (j, c) in p.iter().enumerate() {
                n[j + 1] = n[j + 1].add(*c);
                n[j] = n[j].sub(c.mul(r));
            }
            p = n;
        }
        let q = deflate(&p, roots[1]);
        // Quotient is (z - 2)(z + 1) = z² - z - 2.
        let expect = [-2.0, -1.0, 1.0];
        for (c, e) in q.iter().zip(expect) {
            assert!((c.re - e).abs() < 1e-14 && c.im.abs() < 1e-14);
        }
    }
}
