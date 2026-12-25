//! A patch as power series about the middle of a parameter rectangle.
//!
//! Evaluating a Bernstein form over a wide interval, or over a complex box,
//! loses much of its accuracy to the dependence between `s` and `1 − s`.
//! About the middle the coefficients fall off with the size of the
//! rectangle and no such loss occurs. The expansion is made once and then
//! evaluated at many points.

use super::bern::{H, H0, ORDER, powers};
use super::curve::local;
use super::ring::{Field, Ring, cross};
use super::surface::{Local, Net, Patch};
use crate::ssi::num::{Iv, Num};

/// `Σ c_ij x^i y^j` with its scales.
#[derive(Debug, Clone)]
struct Series {
    n: [usize; 2],
    c: Vec<H>,
}

impl Series {
    fn of(net: &Net, m: [Iv; 2], e: [Iv; 2]) -> Series {
        let [nu, nv] = net.n;
        let mut c = net.c.clone();
        for j in 0..=nv {
            let col = core::array::from_fn(|i| if i <= nu { c[i * (nv + 1) + j] } else { H0 });
            for (i, h) in powers(&col, nu, m[0], e[0]).iter().enumerate().take(nu + 1) {
                c[i * (nv + 1) + j] = *h;
            }
        }
        for row in c.chunks_mut(nv + 1) {
            let line: [H; ORDER] = core::array::from_fn(|j| row.get(j).copied().unwrap_or(H0));
            row.copy_from_slice(&powers(&line, nv, m[1], e[1])[..=nv]);
        }
        Series { n: net.n, c }
    }

    /// Value and the two partial derivatives in `x` and `y`.
    fn at<T: Ring>(&self, x: [T; 2]) -> [[T; 4]; 3] {
        let [nu, nv] = self.n;
        let zero = T::of(Iv::ZERO);
        core::array::from_fn::<_, 4, _>(|k| {
            let (mut f, mut fu, mut fv) = (zero, zero, zero);
            for i in (0..=nu).rev() {
                let (mut g, mut gv) = (zero, zero);
                for j in (0..=nv).rev() {
                    gv = gv * x[1] + g;
                    g = g * x[1] + T::of(self.c[i * (nv + 1) + j][k]);
                }
                fu = fu * x[0] + f;
                f = f * x[0] + g;
                fv = fv * x[0] + gv;
            }
            [f, fu, fv]
        })
        .into_iter()
        .enumerate()
        .fold([[zero; 4]; 3], |mut out, (k, part)| {
            for (d, value) in part.into_iter().enumerate() {
                out[d][k] = value;
            }
            out
        })
    }
}

/// `(axis, high, pole, factor series, λ at the middle, λ per unit x)`.
type Pole = (usize, bool, [Iv; 3], Series, [Iv; 2]);

/// Position and reduced normal of a patch about a rectangle.
#[derive(Debug, Clone)]
pub struct Expansion {
    full: Series,
    /// The factored pole, when the patch has one.
    pole: Option<Pole>,
    /// Reciprocal half widths: derivatives are per parameter.
    rate: [Iv; 2],
    /// Middle and half width.
    middle: [f64; 2],
    half: [Iv; 2],
    width: [Iv; 2],
}

impl Expansion {
    /// Expand about the rectangle; a degenerate side gets a small width.
    pub fn new(patch: &Patch, uv: [(f64, f64); 2]) -> Expansion {
        let middle = uv.map(|(lo, hi)| 0.5 * (lo + hi));
        let end: [f64; 2] = core::array::from_fn(|k| {
            let least = 1e-6 * (patch.b[k] - patch.a[k]);
            uv[k].1.max(middle[k] + least)
        });
        let at = |k: usize, t: f64| local(Iv::pt(t), patch.a[k], patch.b[k]);
        let m = [at(0, middle[0]), at(1, middle[1])];
        let e = [at(0, end[0]), at(1, end[1])];
        let half: [Iv; 2] = core::array::from_fn(|k| Iv::pt(end[k]) - Iv::pt(middle[k]));
        let pole = patch.pole_net().map(|(axis, high, q, net)| {
            let slope = e[axis] - m[axis];
            let lambda = if high {
                [Iv::pt(1.0) - m[axis], -slope]
            } else {
                [m[axis], slope]
            };
            (axis, high, q, Series::of(net, m, e), lambda)
        });
        Expansion {
            full: Series::of(&patch.net, m, e),
            pole,
            rate: half.map(|h| Iv::pt(1.0).div(h)),
            middle,
            half,
            width: core::array::from_fn(|k| Iv::pt(patch.b[k]) - Iv::pt(patch.a[k])),
        }
    }

    /// The series variable of a parameter.
    pub fn variable<T: Ring>(&self, k: usize, t: T) -> T {
        (t - T::of(Iv::pt(self.middle[k]))).times(Iv::pt(1.0).div(self.half[k]))
    }

    /// Position and reduced normal at series variables.
    pub fn local<T: Field>(&self, x: [T; 2]) -> Local<T> {
        let h = self.full.at(x);
        let quotient = |top: &[[T; 4]; 3]| {
            let w = h[0][3];
            let p: [T; 3] = core::array::from_fn(|k| top[0][k].over(w));
            let d: [[T; 3]; 2] = core::array::from_fn(|a| {
                core::array::from_fn(|k| {
                    (top[1 + a][k] - p[k] * h[1 + a][3])
                        .over(w)
                        .times(self.rate[a])
                })
            });
            (p, d)
        };
        let Some((axis, high, q, series, lambda)) = &self.pole else {
            let (p, d) = quotient(&h);
            return Local {
                p,
                m: cross(&d[0], &d[1]),
                lambda: T::of(Iv::pt(1.0)),
            };
        };
        let (r, d) = quotient(&series.at(x));
        let lambda = T::of(lambda[0]) + x[*axis].times(lambda[1]);
        let one = Iv::pt(1.0).div(self.width[*axis]);
        let slope = if *high { -one } else { one };
        let p = core::array::from_fn(|k| T::of(q[k]) + lambda * r[k]);
        let across: [T; 3] = core::array::from_fn(|k| r[k].times(slope) + lambda * d[*axis][k]);
        let m = if *axis == 1 {
            cross(&d[0], &across)
        } else {
            cross(&across, &d[1])
        };
        Local { p, m, lambda }
    }
}
