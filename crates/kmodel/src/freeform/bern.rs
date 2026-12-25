//! Bernstein pieces with interval coefficients.
//!
//! A clamped B-spline is, span by span, a polynomial in homogeneous
//! coordinates. Its Bernstein coefficients on any subinterval are values of
//! the blossom, computed here in outward-rounded arithmetic from the stored
//! knots, points and weights, so a piece encloses exactly the stored
//! spline: no rounded refinement stands between the two.

use super::ring::Ring;
use crate::ssi::num::{Iv, Num};

/// Highest degree in one parameter.
pub const MAX_DEGREE: usize = 9;

/// Coefficients in one direction.
pub const ORDER: usize = MAX_DEGREE + 1;

/// A homogeneous point `(wx, wy, wz, w)`.
pub type H = [Iv; 4];

/// The homogeneous origin.
pub const H0: H = [Iv::ZERO; 4];

/// `(1 − s) a + s b`.
pub fn mix(a: &H, b: &H, s: Iv) -> H {
    let r = Iv::pt(1.0) - s;
    core::array::from_fn(|k| a[k] * r + b[k] * s)
}

/// Bernstein coefficients on `[a, b]` of the span `[knots[r], knots[r+1]]`
/// of a B-spline of degree `p`, `control(i)` giving homogeneous controls.
pub fn span_coefficients(
    knots: &[f64],
    p: usize,
    r: usize,
    (a, b): (f64, f64),
    control: impl Fn(usize) -> H,
) -> [H; ORDER] {
    let base: [H; ORDER] = core::array::from_fn(|i| if i <= p { control(r - p + i) } else { H0 });
    core::array::from_fn(|j| {
        if j > p {
            return H0;
        }
        let mut d = base;
        for k in 1..=p {
            let x = Iv::pt(if k <= p - j { a } else { b });
            for i in (k..=p).rev() {
                let (lo, hi) = (knots[r - p + i], knots[r + 1 + i - k]);
                let alpha = (x - Iv::pt(lo)).div(Iv::pt(hi) - Iv::pt(lo));
                d[i] = mix(&d[i - 1], &d[i], alpha);
            }
        }
        d[p]
    })
}

/// Coefficients on `[s0, s1]` of a Bernstein form of degree `n` on `[0, 1]`.
pub fn restrict(c: &[H; ORDER], n: usize, s0: Iv, s1: Iv) -> [H; ORDER] {
    let mut out = [H0; ORDER];
    let mut level = *c;
    for (j, slot) in out.iter_mut().enumerate().take(n + 1) {
        // `level` has had `j` steps at `s1`; finish with steps at `s0`.
        let mut d = level;
        for k in 1..=n - j {
            for i in 0..=n - j - k {
                d[i] = mix(&d[i], &d[i + 1], s0);
            }
        }
        *slot = d[0];
        if j < n {
            for i in 0..n - j {
                level[i] = mix(&level[i], &level[i + 1], s1);
            }
        }
    }
    out
}

/// Power coefficients in `x`, `s = m + (e − m) x`, of a Bernstein form of
/// degree `n`. About the middle of an interval they fall off geometrically
/// with its size, so that evaluation over `x ∈ [−1, 1]` stays tight where
/// the Bernstein basis over a wide `s` does not.
pub fn powers(c: &[H; ORDER], n: usize, m: Iv, e: Iv) -> [H; ORDER] {
    // Differences over the longer side of `m` and then a change of scale:
    // differences over a short step would drown in rounding.
    let far = Iv::pt(if m.mid() < 0.5 { 1.0 } else { 0.0 });
    let ratio = (e - m).div(far - m);
    let mut d = restrict(c, n, m, far);
    let mut binomial = Iv::pt(1.0);
    for i in 1..=n {
        // `d[j]`, `j ≥ i`, become differences of order `i`.
        for j in (i..=n).rev() {
            d[j] = core::array::from_fn(|k| d[j][k] - d[j - 1][k]);
        }
    }
    for (i, h) in d.iter_mut().enumerate().take(n + 1) {
        *h = h.map(|x| x * binomial);
        binomial = (binomial * ratio)
            .scale((n - i) as f64)
            .div(Iv::pt((i + 1) as f64));
    }
    d
}

/// `Σ c_i x^i`.
pub fn horner<T: Ring>(c: &[H; ORDER], n: usize, x: T) -> [T; 4] {
    core::array::from_fn(|k| {
        (0..n)
            .rev()
            .fold(T::of(c[n][k]), |acc, i| acc * x + T::of(c[i][k]))
    })
}

/// Bernstein basis values and their first and second derivatives at `s`
/// (derivatives with respect to the local parameter).
pub fn basis<T: Ring>(n: usize, s: T) -> [[T; ORDER]; 3] {
    let zero = T::of(Iv::pt(0.0));
    let one = T::of(Iv::pt(1.0));
    let r = one - s;
    let mut b = [zero; ORDER];
    b[0] = one;
    let mut lower = [[zero; ORDER]; 2];
    for k in 1..=n {
        // Before this step `b` holds the basis of degree `k − 1`.
        if k + 1 == n {
            lower[1] = b;
        }
        if k == n {
            lower[0] = b;
        }
        let mut next = [zero; ORDER];
        next[0] = b[0] * r;
        for i in 1..k {
            next[i] = b[i] * r + b[i - 1] * s;
        }
        next[k] = b[k - 1] * s;
        b = next;
    }
    let mut out = [b, [zero; ORDER], [zero; ORDER]];
    let first = Iv::pt(n as f64);
    for i in 0..=n {
        let left = if i > 0 { lower[0][i - 1] } else { zero };
        let right = if i < n { lower[0][i] } else { zero };
        out[1][i] = (left - right).times(first);
        if n >= 2 {
            let at = |k: isize| {
                usize::try_from(k)
                    .ok()
                    .filter(|&k| k <= n - 2)
                    .map_or(zero, |k| lower[1][k])
            };
            let i = i as isize;
            let second = at(i - 2) - at(i - 1).times(Iv::pt(2.0)) + at(i);
            out[2][i as usize] = second.times(Iv::pt((n * (n - 1)) as f64));
        }
    }
    out
}

/// Hull of the coefficient range `from ..= to`.
pub fn hull(c: impl Iterator<Item = Iv>) -> Iv {
    c.reduce(Iv::hull).unwrap_or(Iv::WHOLE)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ssi::num::Jet;

    #[test]
    fn basis_values_and_derivatives_match_the_monomial_forms() {
        // Σ (i/n) B_i = s and Σ i(i−1)/(n(n−1)) B_i = s².
        for n in 1..=MAX_DEGREE {
            for s in [0.0, 0.2, 0.7, 1.0] {
                let b = basis::<Iv>(n, Iv::pt(s));
                let sum = |d: usize, w: &dyn Fn(usize) -> f64| {
                    (0..=n).fold(0.0, |acc, i| acc + b[d][i].mid() * w(i))
                };
                let line = |i: usize| i as f64 / n as f64;
                assert!((sum(0, &line) - s).abs() < 1e-13);
                assert!((sum(1, &line) - 1.0).abs() < 1e-12);
                assert!(sum(2, &line).abs() < 1e-11);
                if n >= 2 {
                    let square = |i: usize| (i * i.max(1) - i) as f64 / (n * (n - 1)) as f64;
                    assert!((sum(0, &square) - s * s).abs() < 1e-13);
                    assert!((sum(1, &square) - 2.0 * s).abs() < 1e-12);
                    assert!((sum(2, &square) - 2.0).abs() < 1e-11);
                }
            }
        }
        // The jet of the basis carries the same derivatives.
        let j = basis::<Jet<Iv, 3>>(4, Jet::var(Iv::pt(0.3)));
        let b = basis::<Iv>(4, Iv::pt(0.3));
        for i in 0..=4 {
            assert!((j[0][i].d(1).mid() - b[1][i].mid()).abs() < 1e-13);
            assert!((j[0][i].d(2).mid() - b[2][i].mid()).abs() < 1e-12);
        }
    }

    #[test]
    fn restriction_and_span_extraction_keep_the_polynomial() {
        // One cubic span [1, 2] inside a non-uniform knot vector.
        let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 5.0, 5.0, 5.0, 5.0];
        let control = |i: usize| {
            let x = i as f64;
            [
                Iv::pt(x * x - 2.0),
                Iv::pt(3.0 - x),
                Iv::pt(0.5 * x),
                Iv::pt(1.0),
            ]
        };
        let whole = span_coefficients(&knots, 3, 4, (1.0, 2.0), control);
        let part = span_coefficients(&knots, 3, 4, (1.25, 1.5), control);
        let cut = restrict(&whole, 3, Iv::pt(0.25), Iv::pt(0.5));
        for (p, q) in part.iter().zip(&cut).take(4) {
            for k in 0..4 {
                assert!(p[k].meet(q[k]).is_some());
                assert!(p[k].width() < 1e-13 && q[k].width() < 1e-13);
            }
        }
    }
}
