//! Exact moments of planar regions bounded by lines and conic arcs.
//!
//! By Green's theorem `∬ uᵃ vᵇ du dv = ∮ uᵃ⁺¹ vᵇ / (a + 1) dv`. Along a
//! straight piece the integrand is a polynomial of degree at most `4` in
//! the piece parameter, integrated exactly by the three-point
//! Gauss–Legendre rule. Along a conic arc `c₀ + c₁ cos t + c₂ sin t` (a
//! circle or an ellipse in any parameterization) it is a polynomial of
//! degree at most `5` in `cos t` and `sin t`, integrated exactly by the
//! reduction formulas for `∫ cosᵐ t sinⁿ t dt`. Only arithmetic, `sqrt` and
//! [`sincos`] at the arc ends are used.

#![allow(clippy::needless_range_loop)]

use kcore::math::sincos;

/// Highest total degree of the moments.
pub(crate) const DEGREE: usize = 3;

/// One directed boundary piece in chart coordinates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Piece2 {
    /// Straight piece from `a` to `b`.
    Line {
        /// Start point.
        a: [f64; 2],
        /// End point.
        b: [f64; 2],
    },
    /// Conic arc `c0 + c1 cos t + c2 sin t` for `t` from `t0` to `t1`.
    Conic {
        /// Center.
        c0: [f64; 2],
        /// Coefficient of `cos t`.
        c1: [f64; 2],
        /// Coefficient of `sin t`.
        c2: [f64; 2],
        /// Start parameter.
        t0: f64,
        /// End parameter.
        t1: f64,
    },
    /// A piece whose boundary integrals are already known.
    Integrated(Moments),
}

/// `m[a][b] = ∬ uᵃ vᵇ du dv` for `a + b ≤ 3`, signed by the boundary's
/// orientation (positive for counter-clockwise outer boundaries).
pub(crate) type Moments = [[f64; DEGREE + 1]; DEGREE + 1];

/// Moments of the region bounded by `pieces`.
pub(crate) fn moments(pieces: &[Piece2]) -> Moments {
    let mut out = [[0.0; DEGREE + 1]; DEGREE + 1];
    for piece in pieces {
        let add = match *piece {
            Piece2::Line { a, b } => line_moments(a, b),
            Piece2::Conic { c0, c1, c2, t0, t1 } => conic_moments(c0, c1, c2, t0, t1),
            Piece2::Integrated(moments) => moments,
        };
        for (row, extra) in out.iter_mut().zip(add) {
            for (value, term) in row.iter_mut().zip(extra) {
                *value += term;
            }
        }
    }
    out
}

/// Three-point Gauss–Legendre rule on `[0, 1]`, exact to degree five.
fn line_moments(a: [f64; 2], b: [f64; 2]) -> Moments {
    let offset = 0.5 * (0.6_f64).sqrt();
    let rule = [
        (0.5 - offset, 5.0 / 18.0),
        (0.5, 8.0 / 18.0),
        (0.5 + offset, 5.0 / 18.0),
    ];
    let (du, dv) = (b[0] - a[0], b[1] - a[1]);
    let mut out = [[0.0; DEGREE + 1]; DEGREE + 1];
    for (s, w) in rule {
        let (u, v) = (a[0] + s * du, a[1] + s * dv);
        let mut up = u;
        for (power, row) in out.iter_mut().enumerate() {
            let mut vp = 1.0;
            for (index, value) in row.iter_mut().enumerate() {
                if power + index <= DEGREE {
                    *value += w * up * vp / (power as f64 + 1.0) * dv;
                }
                vp *= v;
            }
            up *= u;
        }
    }
    out
}

/// Polynomials in `(cos t, sin t)` of total degree at most five:
/// `p[m][n]` is the coefficient of `cosᵐ t sinⁿ t`.
type Trig = [[f64; 6]; 6];

fn trig_linear(c0: f64, c1: f64, c2: f64) -> Trig {
    let mut p = [[0.0; 6]; 6];
    p[0][0] = c0;
    p[1][0] = c1;
    p[0][1] = c2;
    p
}

fn trig_mul(p: &Trig, q: &Trig) -> Trig {
    let mut out = [[0.0; 6]; 6];
    for m in 0..6 {
        for n in 0..6 - m {
            if p[m][n] == 0.0 {
                continue;
            }
            for i in 0..6 - m - n {
                for j in 0..6 - m - n - i {
                    out[m + i][n + j] += p[m][n] * q[i][j];
                }
            }
        }
    }
    out
}

/// `table[m][n] = ∫_{t0}^{t1} cosᵐ t sinⁿ t dt` for `m + n ≤ 5`.
fn trig_table(t0: f64, t1: f64) -> Trig {
    let (s0, c0) = sincos(t0);
    let (s1, c1) = sincos(t1);
    // `[cosᵐ sinⁿ]` from `t0` to `t1`.
    let power = |x: f64, k: usize| (0..k).fold(1.0, |acc, _| acc * x);
    let bracket = |m: usize, n: usize| power(c1, m) * power(s1, n) - power(c0, m) * power(s0, n);
    let mut table = [[0.0; 6]; 6];
    for degree in 0..6 {
        for m in 0..=degree {
            let n = degree - m;
            let total = degree as f64;
            table[m][n] = if n >= 2 {
                -bracket(m + 1, n - 1) / total + (n as f64 - 1.0) / total * table[m][n - 2]
            } else if m >= 2 {
                bracket(m - 1, n + 1) / total + (m as f64 - 1.0) / total * table[m - 2][n]
            } else {
                match (m, n) {
                    (0, 0) => t1 - t0,
                    (1, 0) => s1 - s0,
                    (0, 1) => -(c1 - c0),
                    _ => 0.5 * (s1 * s1 - s0 * s0),
                }
            };
        }
    }
    table
}

fn conic_moments(c0: [f64; 2], c1: [f64; 2], c2: [f64; 2], t0: f64, t1: f64) -> Moments {
    let u = trig_linear(c0[0], c1[0], c2[0]);
    let v = trig_linear(c0[1], c1[1], c2[1]);
    // dv/dt = −c1ᵥ sin t + c2ᵥ cos t.
    let dv = trig_linear(0.0, c2[1], -c1[1]);
    let table = trig_table(t0, t1);
    let integrate = |p: &Trig| {
        let mut sum = 0.0;
        for m in 0..6 {
            for n in 0..6 - m {
                sum += p[m][n] * table[m][n];
            }
        }
        sum
    };
    let mut out = [[0.0; DEGREE + 1]; DEGREE + 1];
    // `u^{a+1} dv`, then times `vᵇ`.
    let mut up = trig_mul(&u, &dv);
    for (power, row) in out.iter_mut().enumerate() {
        let mut term = up;
        for (index, value) in row.iter_mut().enumerate() {
            if power + index > DEGREE {
                break;
            }
            *value = integrate(&term) / (power as f64 + 1.0);
            term = trig_mul(&term, &v);
        }
        up = trig_mul(&up, &u);
    }
    out
}

/// `∬ L₁ L₂ L₃` (or of fewer factors) of affine forms `l = [c, cᵤ, cᵥ]`
/// meaning `c + cᵤ u + cᵥ v`, from the region's moments.
pub(crate) fn affine_product(m: &Moments, factors: &[[f64; 3]]) -> f64 {
    // Polynomial coefficients `p[a][b]` of `uᵃ vᵇ`.
    let mut p = [[0.0; DEGREE + 1]; DEGREE + 1];
    p[0][0] = 1.0;
    for l in factors {
        let mut next = [[0.0; DEGREE + 1]; DEGREE + 1];
        for a in 0..=DEGREE {
            for b in 0..=DEGREE - a {
                let c = p[a][b];
                if c == 0.0 {
                    continue;
                }
                next[a][b] += c * l[0];
                if a < DEGREE - b {
                    next[a + 1][b] += c * l[1];
                    next[a][b + 1] += c * l[2];
                }
            }
        }
        p = next;
    }
    let mut sum = 0.0;
    for a in 0..=DEGREE {
        for b in 0..=DEGREE - a {
            sum += p[a][b] * m[a][b];
        }
    }
    sum
}

#[cfg(test)]
mod tests {
    use super::*;

    const PI: f64 = core::f64::consts::PI;

    #[test]
    fn moments_of_polygons_discs_and_ellipses_match_closed_forms() {
        // Unit square [0,1]²: ∬uᵃvᵇ = 1/((a+1)(b+1)).
        let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let pieces: Vec<Piece2> = (0..4)
            .map(|k| Piece2::Line {
                a: square[k],
                b: square[(k + 1) % 4],
            })
            .collect();
        let m = moments(&pieces);
        for a in 0..=DEGREE {
            for b in 0..=DEGREE - a {
                let expected = 1.0 / ((a as f64 + 1.0) * (b as f64 + 1.0));
                assert!((m[a][b] - expected).abs() < 1e-15, "{a} {b}");
            }
        }
        // Ellipse with semi-axes 3, 2 rotated by 30° about (1, -2), traversed
        // from t = 0.4 through a full turn: ∬1 = 6π, ∬(u-1)² = π·3³·2/4·cos²
        // + π·3·2³/4·sin², about its center.
        let (s, c) = sincos(PI / 6.0);
        let conic = Piece2::Conic {
            c0: [1.0, -2.0],
            c1: [3.0 * c, 3.0 * s],
            c2: [-2.0 * s, 2.0 * c],
            t0: 0.4,
            t1: 0.4 + 2.0 * PI,
        };
        let m = moments(&[conic]);
        let area = 6.0 * PI;
        assert!((m[0][0] - area).abs() < 1e-13);
        assert!((m[1][0] - area).abs() < 1e-13);
        assert!((m[0][1] + 2.0 * area).abs() < 1e-13);
        let (ia, ib) = (PI * 27.0 * 2.0 / 4.0, PI * 3.0 * 8.0 / 4.0);
        let central_uu = ia * c * c + ib * s * s;
        let uu = affine_product(&m, &[[-1.0, 1.0, 0.0], [-1.0, 1.0, 0.0]]);
        assert!((uu - central_uu).abs() < 1e-12, "{uu} vs {central_uu}");
        let central_uv = (ia - ib) * s * c;
        let uv = affine_product(&m, &[[-1.0, 1.0, 0.0], [2.0, 0.0, 1.0]]);
        assert!((uv - central_uv).abs() < 1e-12);
        // Odd central third moments of a centrally symmetric region vanish.
        let uuv = affine_product(&m, &[[-1.0, 1.0, 0.0], [-1.0, 1.0, 0.0], [2.0, 0.0, 1.0]]);
        assert!(uuv.abs() < 1e-11, "{uuv}");
        // Half disc of radius 2 above the u axis: ∬v³ = ∫∫ r⁴ sin³ = 32/5·4/3.
        let half = [
            Piece2::Conic {
                c0: [0.0, 0.0],
                c1: [2.0, 0.0],
                c2: [0.0, 2.0],
                t0: 0.0,
                t1: PI,
            },
            Piece2::Line {
                a: [-2.0, 0.0],
                b: [2.0, 0.0],
            },
        ];
        let m = moments(&half);
        assert!((m[0][0] - 2.0 * PI).abs() < 1e-14);
        assert!((m[0][3] - 32.0 / 5.0 * 4.0 / 3.0).abs() < 1e-13);
        assert!((m[0][1] - 16.0 / 3.0).abs() < 1e-14);
        assert!(m[3][0].abs() < 1e-13 && m[1][2].abs() < 1e-13);
    }
}
