//! Boundary integrals of torus faces whose loops run around the torus in
//! any way: around the axis, around the tube, or both at once (the circles
//! of a bitangent plane).
//!
//! Neither angle of the chart is single valued along such loops, so no
//! potential in one of them serves. The density `F(u, v)` is split by its
//! means instead:
//!
//! ```text
//! F = (F − G) + (G − c) + c,   G(u) = mean of F over v,   c = mean of G.
//! ```
//!
//! `F − G` has a potential `P` in `v` and `G − c` a potential `H` in `u`,
//! both periodic in both angles, so
//!
//! ```text
//! ∬F = ∮ −P du + ∮ H dv + c·S
//! ```
//!
//! over loops of any winding, with `S` the area of the face in the chart.
//! Cut the face open and lift it to the plane: loops with turns `aᵢ` around
//! the axis that start at meridian angle `vᵢ` give
//! `S = Σ (∮ u dv − 2π aᵢ vᵢ)` when the turns of all loops cancel, up to
//! whole multiples of `4π²` for the sheets the loops are lifted to. A
//! multiple of `4π²·c` is a multiple of the integral over the whole torus,
//! which the caller settles from the area.
//!
//! Every density is a trigonometric polynomial, so its coefficients follow
//! exactly from samples on a grid and the potentials are closed forms.

use super::quad::adaptive;
use super::revolved::{Boundary, Density, Meridian, chart_point, panels_of};
use crate::geom::Fr;
use kcore::math::sincos;

const TAU: f64 = core::f64::consts::TAU;

/// Highest harmonic of a density in either angle: three coordinates and the
/// normal's two factors.
const HARMONICS: usize = 5;
/// Samples per turn that separate them.
const GRID: usize = 2 * HARMONICS + 2;

/// `cos k·t, sin k·t` for `k = 0 ..= HARMONICS`.
fn multiples(sin: f64, cos: f64) -> [[f64; 2]; HARMONICS + 1] {
    let mut out = [[1.0, 0.0]; HARMONICS + 1];
    for k in 1..=HARMONICS {
        let [c, s] = out[k - 1];
        out[k] = [c * cos - s * sin, s * cos + c * sin];
    }
    out
}

/// `F = Σ c[m][n][p][q] · trig_p(m v) · trig_q(n u)` with `trig₀ = cos`,
/// `trig₁ = sin`, one table for every component.
struct Harmonics<const K: usize>(Vec<[[[[f64; 2]; 2]; HARMONICS + 1]; HARMONICS + 1]>);

impl<const K: usize> Harmonics<K> {
    fn of(f: Density<K>, m: &Meridian, fr: &Fr) -> Self {
        let mut out = vec![[[[[0.0; 2]; 2]; HARMONICS + 1]; HARMONICS + 1]; K];
        let turn: Vec<(f64, f64)> = (0..GRID)
            .map(|k| sincos(TAU * k as f64 / GRID as f64))
            .collect();
        for (iv, &(sv, cv)) in turn.iter().enumerate() {
            let v = TAU * iv as f64 / GRID as f64;
            let in_v = multiples(sv, cv);
            for &(su, cu) in &turn {
                let in_u = multiples(su, cu);
                let value = f(m, fr, cu, su, v);
                for (table, value) in out.iter_mut().zip(value) {
                    for (row, mv) in table.iter_mut().zip(in_v) {
                        for (cell, nu) in row.iter_mut().zip(in_u) {
                            for p in 0..2 {
                                for q in 0..2 {
                                    cell[p][q] += value * mv[p] * nu[q];
                                }
                            }
                        }
                    }
                }
            }
        }
        for table in &mut out {
            for (m, row) in table.iter_mut().enumerate() {
                for (n, cell) in row.iter_mut().enumerate() {
                    let norm = [m, n].map(|k| if k == 0 { 1.0 } else { 2.0 } / GRID as f64);
                    for value in cell.iter_mut().flatten() {
                        *value *= norm[0] * norm[1];
                    }
                }
            }
        }
        Harmonics(out)
    }

    /// The means `c`.
    fn means(&self) -> [f64; K] {
        core::array::from_fn(|k| self.0[k][0][0][0][0])
    }

    /// The potentials `(P, H)` at chart angles given by sine and cosine.
    fn potentials(&self, u: (f64, f64), v: (f64, f64)) -> ([f64; K], [f64; K]) {
        let (in_u, in_v) = (multiples(u.0, u.1), multiples(v.0, v.1));
        // Antiderivatives: cos kt → sin kt / k, sin kt → −cos kt / k.
        let primitive = |[c, s]: [f64; 2], k: usize| [s / k as f64, -c / k as f64];
        let (mut p, mut h) = ([0.0; K], [0.0; K]);
        for (k, table) in self.0.iter().enumerate() {
            for (m, row) in table.iter().enumerate() {
                for (n, cell) in row.iter().enumerate() {
                    let (a, b, into) = match (m, n) {
                        (0, 0) => continue,
                        (0, _) => (in_v[0], primitive(in_u[n], n), &mut h[k]),
                        _ => (primitive(in_v[m], m), in_u[n], &mut p[k]),
                    };
                    for i in 0..2 {
                        for j in 0..2 {
                            *into += cell[i][j] * a[i] * b[j];
                        }
                    }
                }
            }
        }
        (p, h)
    }
}

/// `∬ F du dv` over the face left of the lifted loops, up to a multiple of
/// the integral over the whole torus. `None` when the loops' turns do not
/// cancel (they bound no region) or an integral does not resolve.
pub(super) fn integral<const K: usize>(
    f: Density<K>,
    m: &Meridian,
    fr: &Fr,
    edge: &Boundary,
    tolerance: [f64; K],
) -> Option<[f64; K]> {
    let turns = edge
        .windings
        .iter()
        .fold((0, 0), |sum, turn| (sum.0 + turn.0, sum.1 + turn.1));
    if turns != (0, 0) {
        return None;
    }
    let first = edge.uses.first()?;
    let (u0, v0) = (first.u[0], first.v[0]);
    let harmonics = Harmonics::of(f, m, fr);
    let means = harmonics.means();
    // Constants in the potentials cancel over loops whose turns do; taking
    // their values at a boundary point keeps the integrand of a small face
    // small.
    let (p0, h0) = harmonics.potentials(sincos(u0), sincos(v0));
    let mut raw = [0.0; K];
    for lifted in &edge.uses {
        let part = adaptive(
            &mut |t| {
                let point = chart_point(m, fr, &lifted.path, t)?;
                let u = lifted.lift(&lifted.u, point.u, t) - u0;
                let (p, h) = harmonics.potentials((point.su, point.cu), sincos(point.v));
                Some(core::array::from_fn(|k| {
                    (h[k] - h0[k] + means[k] * u) * point.dv - (p[k] - p0[k]) * point.du
                }))
            },
            lifted.ts,
            lifted.te,
            panels_of(&lifted.path, lifted.ts, lifted.te),
            tolerance,
        )?;
        for k in 0..K {
            raw[k] += part[k];
        }
    }
    for (&(around, _), start) in edge.windings.iter().zip(&edge.starts) {
        for k in 0..K {
            raw[k] -= means[k] * TAU * around as f64 * (start.1 - v0);
        }
    }
    Some(raw)
}
