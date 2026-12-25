//! Deterministic Gauss–Legendre quadrature for vector-valued integrands.
//!
//! Every integrand met here is analytic on its interval (trigonometric and
//! polynomial expressions of conic parameters), so the 8-point rule
//! converges geometrically under bisection. Only arithmetic and the
//! caller's deterministic functions are used.

/// Abscissae of the 8-point Gauss–Legendre rule on `[-1, 1]` (positive half).
pub(crate) const NODES: [f64; 4] = [
    0.183_434_642_495_649_8,
    0.525_532_409_916_329,
    0.796_666_477_413_626_7,
    0.960_289_856_497_536_3,
];

/// Weights matching [`NODES`].
pub(crate) const WEIGHTS: [f64; 4] = [
    0.362_683_783_378_362,
    0.313_706_645_877_887_3,
    0.222_381_034_453_374_48,
    0.101_228_536_290_376_26,
];

/// How often one starting panel may be halved before the integral is
/// declared unresolved.
const MAX_DEPTH: u32 = 24;

/// The 8-point rule on `[a, b]` (either order).
pub(crate) fn gauss8<const K: usize>(
    f: &mut impl FnMut(f64) -> Option<[f64; K]>,
    a: f64,
    b: f64,
) -> Option<[f64; K]> {
    let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
    let mut sum = [0.0; K];
    for (node, weight) in NODES.iter().zip(WEIGHTS) {
        let (lo, hi) = (f(mid - half * node)?, f(mid + half * node)?);
        for k in 0..K {
            sum[k] += weight * (lo[k] + hi[k]);
        }
    }
    Some(sum.map(|value| value * half))
}

/// The 8-point rule on `panels` equal parts of `[a, b]`.
pub(crate) fn composite<const K: usize>(
    f: &mut impl FnMut(f64) -> Option<[f64; K]>,
    a: f64,
    b: f64,
    panels: usize,
) -> Option<[f64; K]> {
    let panels = panels.max(1);
    let step = (b - a) / panels as f64;
    let mut sum = [0.0; K];
    for index in 0..panels {
        let lo = a + step * index as f64;
        let part = gauss8(f, lo, lo + step)?;
        for k in 0..K {
            sum[k] += part[k];
        }
    }
    Some(sum)
}

/// Adaptive integral over `[a, b]` (either order).
///
/// Starts from `panels` equal parts and halves a part until the rule on it
/// agrees with the sum over its halves within `tolerance[k]` in every
/// component; the halves' sum is then accepted. For an analytic integrand
/// that difference overestimates the accepted sum's error by about `2^16`.
/// `None` when the integrand refuses a point or a part is still unresolved
/// after [`MAX_DEPTH`] halvings.
pub(crate) fn adaptive<const K: usize>(
    f: &mut impl FnMut(f64) -> Option<[f64; K]>,
    a: f64,
    b: f64,
    panels: usize,
    tolerance: [f64; K],
) -> Option<[f64; K]> {
    let panels = panels.max(1);
    let step = (b - a) / panels as f64;
    let mut sum = [0.0; K];
    // Depth-first with an explicit stack keeps the summation order fixed.
    let mut stack: Vec<(f64, f64, [f64; K], u32)> = Vec::new();
    for index in (0..panels).rev() {
        let lo = a + step * index as f64;
        let hi = lo + step;
        stack.push((lo, hi, gauss8(f, lo, hi)?, 0));
    }
    while let Some((lo, hi, whole, depth)) = stack.pop() {
        let mid = 0.5 * (lo + hi);
        let (left, right) = (gauss8(f, lo, mid)?, gauss8(f, mid, hi)?);
        let resolved = (0..K).all(|k| (whole[k] - (left[k] + right[k])).abs() <= tolerance[k]);
        if resolved {
            for k in 0..K {
                sum[k] += left[k] + right[k];
            }
        } else if depth >= MAX_DEPTH {
            return None;
        } else {
            stack.push((mid, hi, right, depth + 1));
            stack.push((lo, mid, left, depth + 1));
        }
    }
    Some(sum)
}

#[cfg(test)]
mod tests {
    use super::*;
    use kcore::math::sincos;

    #[test]
    fn rule_is_exact_for_degree_fifteen_and_adaptive_resolves_peaks() {
        // Degree 15 is the rule's exactness limit: one panel suffices.
        let exact = gauss8(&mut |t: f64| Some([t.powi(15) + t.powi(14)]), -1.0, 2.0).unwrap();
        let expected = (2.0_f64.powi(16) - 1.0) / 16.0 + (2.0_f64.powi(15) + 1.0) / 15.0;
        assert!((exact[0] - expected).abs() < 1e-11 * expected);

        // A narrow Lorentzian: the antiderivative is `atan`, in closed form.
        let width = 1e-3;
        let peak = adaptive(
            &mut |t: f64| Some([width / (t * t + width * width)]),
            -1.0,
            1.0,
            1,
            [1e-12],
        )
        .unwrap();
        let expected = 2.0 * kcore::math::atan(1.0 / width);
        assert!(
            (peak[0] - expected).abs() < 1e-12,
            "{} vs {expected}",
            peak[0]
        );

        // Reversed limits flip the sign; components are independent.
        let trig = adaptive(
            &mut |t: f64| {
                let (s, c) = sincos(t);
                Some([s, c * c])
            },
            3.0,
            0.5,
            2,
            [1e-12; 2],
        )
        .unwrap();
        let (s3, c3) = sincos(3.0);
        let (s5, c5) = sincos(0.5);
        assert!((trig[0] - (c3 - c5)).abs() < 1e-14);
        let anti = |t: f64, s: f64, c: f64| 0.5 * (t + s * c);
        assert!((trig[1] - (anti(0.5, s5, c5) - anti(3.0, s3, c3))).abs() < 1e-14);

        // A refused point and an unresolvable integrand are both `None`.
        assert!(gauss8(&mut |_| None::<[f64; 1]>, 0.0, 1.0).is_none());
        let jump = adaptive(
            &mut |t: f64| Some([if t < 0.3 { 0.0 } else { 1.0 }]),
            0.0,
            1.0,
            1,
            [1e-15],
        );
        assert!(jump.is_none());
    }
}
