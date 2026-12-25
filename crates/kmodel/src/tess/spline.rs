//! Charts of faces on spline surfaces.
//!
//! # Layout
//!
//! One parameter runs *around*, the other *along*. The direction around is
//! the one a pole side collapses, else a closed one, else `u`. Unless
//! neither exists, the face is laid out in polar form: the parameter around
//! becomes the angle and the one along the radius, so that a closed
//! direction needs no seam and a pole is a single point, the centre. A
//! surface with two poles is cut along a parameter line into two discs, a
//! surface closed both ways along one into an annulus; the two copies of the
//! cut are joined again by the mesher ([`super::sheet`]). A surface with
//! neither is laid out as a rectangle.
//!
//! Angles and radii are stretched by *densities*, sampled sizes of the cells
//! a triangle of the wanted deviation can span, so that such cells are near
//! squares everywhere in the layout. Densities only shape the mesh; what is
//! accepted rests on the bounds below.
//!
//! # Chord bound
//!
//! Let `T` be a flat triangle with corners `S(q_i)`, `X = Σ l_i S(q_i)` one
//! of its points and `q = Σ l_i q_i`. By Taylor's formula
//! `X − S(q) = ½ Σ l_i D²S(ξ_i)[q_i − q]²`, so with `A, B, C` bounds of
//! `|S_uu|, |S_uv|, |S_vv|` over the triangle's parameter box and any
//! `r > 0`, `|X − S(q)| ≤ ½ Σ l_i |q_i − q|²_G ≤ m²/2` for
//! `G = diag(A + rB, C + B/r)`, `m` the radius of the smallest disc holding
//! the parameter triangle in the metric `G`. That is the *full* bound. It
//! also counts how unevenly the parameters run along the surface. The
//! *normal* bound does not. Take a unit vector `n` near the normals, two
//! directions `a, b` across it near `S_u, S_v`, and their dual vectors. The
//! gap `X − S(q)` has along `n`, `a` and `b` the same bounds with the parts
//! of the second derivatives in those directions. Walk on the surface from
//! `S(q)` in `u` and `v` until the parts along `a` and `b` are made up: the
//! matrix of the parts of `S_u, S_v` along `a, b` is near the identity, and
//! its enclosure bounds how far that is, what is climbed along `n` on the
//! way, and, when only one parameter moves, what is left in the other
//! direction. If the parameter box enlarged by the walk, with the enclosures
//! taken over the enlarged box, stays inside the domain (or runs on over a
//! closed direction), the walk gets there and the distance is at most what
//! remains. Otherwise the full bound stands. Distances of the mesh points
//! from `S(q_i)` are added to either.

use core::f64::consts::PI;
use std::sync::Arc;

use kcore::math::{atan2, sincos};
use kgeom::surface::SurfaceDerivs;
use kgeom::vec::Vec3;
use ktopo::entity::Sense;

use super::surface::{Limits, TAU, disc_radius_sq, facing_points};
use crate::freeform::ring::{cross, dot, norm, point};
use crate::freeform::surface::Ders;
use crate::freeform::trace::Trace;
use crate::freeform::{SplineSurface, trace};
use crate::numeric::ipt;
use crate::ssi::num::{Iv, Num};

/// Relative guard on bounds put together in plain arithmetic.
const GUARD: f64 = 1.0 + 1.0e-12;
/// Fraction of the tolerance the cells aim at: room for the widths of the
/// enclosures and the third-order terms.
const AIM: f64 = 0.92;
/// Largest bow of a cell's side within the surface, as a share of the cell's
/// depth: triangles between a deeper bow and its chord would turn over.
const BOW: f64 = 0.2;
/// Cells each way of the second look at a triangle.
const FINER: usize = 4;
/// Widest turn of a parameter line one cell may span.
const TURN: f64 = PI / 3.0;
/// Largest exponent of the layout's radii: one sheet, and one of two.
const DEPTH: [f64; 2] = [140.0, 24.0];
/// Distance from a cut or pole side, relative to the domain, that is on it.
const ON_SIDE: f64 = 1.0e-9;
/// Distance between the centres of two discs of radius one.
const APART: f64 = 3.0;

/// A strictly increasing piecewise linear map onto `[0, total]`.
#[derive(Debug, Clone)]
struct Warp {
    at: Vec<f64>,
    sum: Vec<f64>,
}

impl Warp {
    /// From densities on the cells between `at`. A floor keeps the map
    /// invertible where the density vanishes.
    fn new(at: &[f64], density: &[f64]) -> Warp {
        let width = at[at.len() - 1] - at[0];
        let cells = || at.windows(2).map(|w| w[1] - w[0]);
        let total: f64 = cells().zip(density).map(|(w, d)| w * d).sum();
        let floor = 1e-3 * total.max(1e-3) / width;
        let mut sum = vec![0.0];
        let mut last = 0.0;
        for (w, d) in cells().zip(density) {
            last += w * d.max(floor);
            sum.push(last);
        }
        Warp {
            at: at.to_vec(),
            sum,
        }
    }

    fn total(&self) -> f64 {
        self.sum[self.sum.len() - 1]
    }

    fn map(from: &[f64], to: &[f64], x: f64) -> f64 {
        let k = from.partition_point(|a| *a <= x).clamp(1, from.len() - 1);
        let part = ((x - from[k - 1]) / (from[k] - from[k - 1])).clamp(0.0, 1.0);
        to[k - 1] + (to[k] - to[k - 1]) * part
    }

    fn sum(&self, x: f64) -> f64 {
        Warp::map(&self.at, &self.sum, x)
    }

    fn inverse(&self, sum: f64) -> f64 {
        Warp::map(&self.sum, &self.at, sum)
    }
}

/// What bounds a sheet along the parameter lines.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum End {
    /// The border of the domain.
    Border,
    /// A pole, the centre of the sheet.
    Pole,
    /// A copy of the cut.
    Cut,
}

/// A connected piece of the layout.
#[derive(Debug, Clone)]
pub(super) struct Sheet {
    /// Range of the parameter along.
    pub range: [f64; 2],
    /// What lies at the low and the high end.
    pub ends: [End; 2],
    /// Lattice rows from the inside out: parameter along, and radius.
    rows: Vec<(f64, f64)>,
    /// Cells around each row.
    counts: Vec<f64>,
    /// Position of the centre.
    centre: f64,
    /// Sense in which the angle grows.
    spin: f64,
}

impl Sheet {
    /// Whether the parameter along grows outwards.
    fn grows(&self) -> bool {
        self.rows[0].0 < self.rows[self.rows.len() - 1].0
    }

    fn radius(&self, along: f64) -> f64 {
        let up = self.grows();
        let k = self
            .rows
            .partition_point(|r| if up { r.0 <= along } else { r.0 >= along })
            .clamp(1, self.rows.len() - 1);
        let (a, b) = (self.rows[k - 1], self.rows[k]);
        a.1 + (b.1 - a.1) * ((along - a.0) / (b.0 - a.0)).clamp(0.0, 1.0)
    }

    fn along(&self, radius: f64) -> f64 {
        let k = self
            .rows
            .partition_point(|r| r.1 <= radius)
            .clamp(1, self.rows.len() - 1);
        let (a, b) = (self.rows[k - 1], self.rows[k]);
        a.0 + (b.0 - a.0) * ((radius - a.1) / (b.1 - a.1)).clamp(0.0, 1.0)
    }

    /// Lattice rows off the border and the cut: index and number of points.
    pub fn lattice(&self) -> impl Iterator<Item = (usize, f64)> + '_ {
        let last = self.rows.len() - 1;
        let first = usize::from(self.rows[0].1 > 0.0 || !self.has_pole());
        (first..last).map(move |k| {
            let count = if k == 0 && self.has_pole() {
                1.0
            } else {
                self.counts[k]
            };
            (k, count.ceil())
        })
    }

    fn has_pole(&self) -> bool {
        self.ends.contains(&End::Pole)
    }
}

/// A mesh point as the chart sees it.
#[derive(Debug, Clone, Copy)]
pub(super) struct Corner {
    pub p: Vec3,
    /// Surface parameters; the one along lies in the range of its sheet.
    pub uv: [f64; 2],
    /// Outward unit normal.
    pub n: Vec3,
    /// Whether the point is a pole, where the parameter around is void.
    pub pole: bool,
}

/// Which limit a triangle exceeds, and the sizes of its edges, each
/// opposite the corner of the same index, for choosing the one to split.
#[derive(Debug, Clone, Copy)]
pub(super) struct Excess {
    pub sizes: [f64; 3],
    /// Every edge is far smaller than admissible: splitting will not help.
    pub stalled: bool,
}

/// The chart of a face on a spline.
#[derive(Debug, Clone)]
pub(super) struct SplineChart {
    surface: Arc<SplineSurface>,
    outward: f64,
    limits: Limits,
    /// Axis of the parameter around.
    around: usize,
    /// Angle of the whole range around; zero for a rectangle.
    angle: f64,
    warp: Warp,
    /// Width of a rectangle in cells.
    width: f64,
    pub sheets: Vec<Sheet>,
    /// Parameter along of the cut.
    pub cut: Option<f64>,
    /// Shares of the tolerance spent on the two directions.
    share: [f64; 2],
    reach: f64,
}

/// Sampled needs of the surface on a grid of cells.
struct Needs {
    /// Cell borders of the directions around and along.
    at: [Vec<f64>; 2],
    /// Per cell, around first: the squared curvature terms for a unit
    /// share, and the least densities whatever the share.
    cells: Vec<([f64; 2], [f64; 2])>,
}

impl Needs {
    /// Densities for `share`: around as a common shape with the number of
    /// cells per row, and along.
    fn densities(&self, share: [f64; 2]) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let (n, m) = (self.at[0].len() - 1, self.at[1].len() - 1);
        let need = |i: usize, j: usize, k: usize| {
            let (bend, least) = &self.cells[i * m + j];
            (bend[k] / share[k]).sqrt().max(least[k])
        };
        let shape: Vec<f64> = (0..n)
            .map(|i| (0..m).map(|j| need(i, j, 0)).fold(0.0, f64::max))
            .collect();
        let whole: f64 = (0..n)
            .map(|i| shape[i] * (self.at[0][i + 1] - self.at[0][i]))
            .sum();
        let counts = (0..m)
            .map(|j| {
                let ratio = |i: usize| {
                    if shape[i] > 0.0 {
                        need(i, j, 0) / shape[i]
                    } else {
                        0.0
                    }
                };
                whole * (0..n).map(ratio).fold(0.0, f64::max)
            })
            .collect();
        let along = (0..m)
            .map(|j| (0..n).map(|i| need(i, j, 1)).fold(0.0, f64::max))
            .collect();
        (shape, counts, along)
    }
}

/// Borders of the sampling cells: the patch borders and points between.
fn cells(cuts: &[f64]) -> Vec<f64> {
    let parts = (24 / (cuts.len() - 1)).clamp(2, 8);
    let mut out = vec![cuts[0]];
    for w in cuts.windows(2) {
        out.extend((1..parts).map(|k| w[0] + (w[1] - w[0]) * k as f64 / parts as f64));
        out.push(w[1]);
    }
    out
}

impl SplineChart {
    /// The chart of a face bounded by `loops`, sampled in continuous surface
    /// parameters, with vertices at `corners`. `None` when more than
    /// `budget` rows would be needed.
    pub fn new(
        surface: &Arc<SplineSurface>,
        sense: Sense,
        loops: &[Vec<[f64; 2]>],
        corners: &[[f64; 2]],
        limits: Limits,
        budget: usize,
    ) -> Option<SplineChart> {
        let poles = [0, 1].map(|axis| surface.poles(axis));
        let closed = [0, 1].map(|axis| surface.period(axis).is_some());
        let around = match poles.iter().position(|p| p.iter().any(Option::is_some)) {
            Some(axis) => 1 - axis,
            None => usize::from(!closed[0] && closed[1]),
        };
        let along = 1 - around;
        let ends = poles[along].map(|p| if p.is_some() { End::Pole } else { End::Border });
        let polar = closed[around] || ends.contains(&End::Pole);
        let mut chart = SplineChart {
            surface: surface.clone(),
            outward: if sense == Sense::Forward { 1.0 } else { -1.0 },
            limits,
            around,
            angle: if closed[around] { TAU } else { 0.0 },
            warp: Warp {
                at: Vec::new(),
                sum: Vec::new(),
            },
            width: 1.0,
            sheets: Vec::new(),
            cut: None,
            share: [0.5; 2],
            reach: surface.reach(),
        };
        if polar && !closed[around] {
            chart.angle = chart.opening(ends[0] == End::Pole);
        }
        let needs = chart.needs();
        let (_, counts, rows) = needs.densities([1.0; 2]);
        let most = counts.iter().copied().fold(0.0, f64::max);
        let tall = Warp::new(&needs.at[1], &rows).total();
        // A direction that hardly bends leaves the tolerance to the other.
        chart.share = if tall <= 0.3 {
            [0.9, 0.1]
        } else if most <= 0.3 {
            [0.1, 0.9]
        } else {
            [0.5; 2]
        };
        let (shape, counts, rows) = needs.densities(chart.share);
        chart.warp = Warp::new(&needs.at[0], &shape);
        let rows = Warp::new(&needs.at[1], &rows);
        let [lo, hi] = [needs.at[1][0], needs.at[1][needs.at[1].len() - 1]];
        let count = |x: f64| {
            let mids: Vec<f64> = needs.at[1]
                .windows(2)
                .map(|w| 0.5 * (w[0] + w[1]))
                .collect();
            let x = chart
                .surface
                .period(along)
                .map_or(x, |p| lo + (x - lo).rem_euclid(p));
            if mids.len() < 2 {
                counts[0]
            } else {
                Warp::map(&mids, &counts, x)
            }
        };
        chart.width = counts.iter().copied().fold(1.0, f64::max);
        let two = ends == [End::Pole; 2];
        let pieces: Vec<([f64; 2], [End; 2])> = if two {
            let cut = chart.choose_cut(loops, corners);
            chart.cut = Some(cut);
            vec![
                ([lo, cut], [End::Pole, End::Cut]),
                ([cut, hi], [End::Cut, End::Pole]),
            ]
        } else if closed[along] {
            let cut = chart.choose_cut(loops, corners);
            chart.cut = Some(cut);
            vec![([cut, cut + (hi - lo)], [End::Cut; 2])]
        } else {
            vec![([lo, hi], ends)]
        };
        let mut sheets = Vec::with_capacity(pieces.len());
        for (index, (range, ends)) in pieces.into_iter().enumerate() {
            sheets.push(chart.sheet(range, ends, &rows, &count, (index, two), budget)?);
        }
        chart.sheets = sheets;
        Some(chart)
    }

    fn axes<T: Copy>(&self, around: T, along: T) -> [T; 2] {
        if self.around == 0 {
            [around, along]
        } else {
            [along, around]
        }
    }

    /// The angle under which the parameter lines leave a pole of a surface
    /// that is not closed around it.
    fn opening(&self, low: bool) -> f64 {
        const STEPS: u32 = 32;
        let domain = self.surface.domain();
        let (range, side) = (domain[self.around], domain[1 - self.around]);
        let side = if low { side.0 } else { side.1 };
        let spoke = |k: u32| {
            let at = range.0 + (range.1 - range.0) * f64::from(k) / f64::from(STEPS);
            let d = self.surface.eval_derivs(self.axes(at, side), 1);
            [d.du, d.dv][1 - self.around]
        };
        let turn: f64 = (0..STEPS)
            .map(|k| {
                let (a, b) = (spoke(k), spoke(k + 1));
                atan2(a.cross(b).norm(), a.dot(b))
            })
            .sum();
        turn.clamp(0.2, 1.8 * PI)
    }

    fn needs(&self) -> Needs {
        let at = [self.around, 1 - self.around].map(|axis| cells(&self.surface.cuts()[axis]));
        let mids = [0, 1].map(|k: usize| -> Vec<f64> {
            at[k].windows(2).map(|w| 0.5 * (w[0] + w[1])).collect()
        });
        let goal = 8.0 * AIM * self.limits.chord;
        let mut out = Vec::with_capacity(mids[0].len() * mids[1].len());
        for &x in &mids[0] {
            for &y in &mids[1] {
                let d = self.surface.eval_derivs(self.axes(x, y), 2);
                let n = d.du.cross(d.dv).normalized().unwrap_or_default();
                let [first, second] = if self.around == 0 {
                    [(d.du, d.duu), (d.dv, d.dvv)]
                } else {
                    [(d.dv, d.dvv), (d.du, d.duu)]
                };
                let speeds = [first.0.norm(), second.0.norm()];
                let twist = d.duv.dot(n).abs();
                let ratio = (speeds[0] / speeds[1]).max(1e-3);
                let bends = [
                    first.1.dot(n).abs() + twist * ratio,
                    second.1.dot(n).abs() + twist / ratio,
                ];
                // Cell sides at even shares.
                let depth = [0, 1].map(|k: usize| speeds[k] / (2.0 * bends[k] / goal).sqrt());
                let least = |k: usize, (v, a): (Vec3, Vec3)| {
                    let bow = v.cross(a).dot(n).abs() / speeds[k];
                    let bowed = (bow / (8.0 * BOW * depth[1 - k])).sqrt();
                    let turning = v.cross(a).norm() / v.norm_sq() / TURN;
                    let long = speeds[k] / (0.7 * self.limits.length);
                    let tilt = bends[k] / speeds[k] / (0.6 * self.limits.angle);
                    let most = turning.max(long).max(bowed);
                    let most = if self.limits.angle < PI {
                        most.max(tilt)
                    } else {
                        most
                    };
                    if most.is_finite() { most } else { 0.0 }
                };
                out.push((bends.map(|b| b / goal), [least(0, first), least(1, second)]));
            }
        }
        Needs { at, cells: out }
    }

    /// The parameter along of the cut: away from vertices and from where a
    /// loop turns back or runs along the parameter lines, so that every
    /// crossing is clean.
    fn choose_cut(&self, loops: &[Vec<[f64; 2]>], corners: &[[f64; 2]]) -> f64 {
        const TRIED: usize = 64;
        let along = 1 - self.around;
        let (lo, hi) = self.surface.domain()[along];
        let width = hi - lo;
        let period = self.surface.period(along);
        let fold = |x: f64| period.map_or(x, |p| lo + (x - lo).rem_euclid(p));
        let mut avoid: Vec<f64> = corners.iter().map(|uv| fold(uv[along])).collect();
        for samples in loops {
            let count = samples.len();
            for k in 0..count {
                let at = |i: usize| samples[i % count][along];
                let step = |a: f64, b: f64| {
                    let d = b - a;
                    period.map_or(d, |p| d - p * (d / p).round())
                };
                let (before, after) = (step(at(k + count - 1), at(k)), step(at(k), at(k + 1)));
                if before * after <= 1e-12 * width * width / (count as f64) {
                    avoid.push(fold(at(k)));
                }
            }
        }
        avoid.sort_by(f64::total_cmp);
        avoid.dedup();
        let mut best = (-1.0, lo);
        for k in 0..TRIED {
            // From the middle outwards.
            let step = k.div_ceil(2) as f64 / TRIED as f64 * if k % 2 == 1 { 1.0 } else { -1.0 };
            let share = 0.5 + step * if period.is_some() { 1.0 } else { 0.8 };
            let at = lo + width * share;
            let after = avoid.partition_point(|a| *a < at);
            let near = [avoid.get(after), avoid.get(after.wrapping_sub(1))]
                .into_iter()
                .flatten()
                .map(|a| (a - at).abs())
                .fold(0.1 * width, f64::min);
            let around = match (period, avoid.first(), avoid.last()) {
                (Some(p), Some(a), Some(b)) => (a + p - at).abs().min((at + p - b).abs()),
                _ => f64::INFINITY,
            };
            let clearance = near.min(around);
            if clearance > best.0 * (1.0 + 1e-9) {
                best = (clearance, at);
            }
        }
        best.1
    }

    /// Lay out one sheet.
    fn sheet(
        &self,
        range: [f64; 2],
        ends: [End; 2],
        rows: &Warp,
        count: &dyn Fn(f64) -> f64,
        (index, two): (usize, bool),
        budget: usize,
    ) -> Option<Sheet> {
        let (lo, hi) = (rows.at[0], rows.at[rows.at.len() - 1]);
        // Beyond the domain the densities repeat.
        let fold = |x: f64| if x > hi { x - (hi - lo) } else { x };
        let sum = |x: f64| rows.sum(fold(x)) + if x > hi { rows.total() } else { 0.0 };
        let (from, to) = (sum(range[0]), sum(range[1]));
        let need = (to - from).ceil().max(1.0);
        if need.is_nan() || need > budget as f64 {
            return None;
        }
        let steps = need as usize;
        let level = |k: usize| {
            let goal = from + (to - from) * (k as f64 / steps as f64);
            match k {
                0 => range[0],
                _ if k == steps => range[1],
                _ if goal > rows.total() => rows.inverse(goal - rows.total()) + (hi - lo),
                _ => rows.inverse(goal),
            }
        };
        let mut levels: Vec<f64> = (0..=steps).map(level).collect();
        levels.dedup_by(|b, a| *b <= *a);
        let inward = ends[1] == End::Pole;
        if inward {
            levels.reverse();
        }
        let steps = levels.len() - 1;
        let least = if self.angle > 0.0 {
            (self.angle / TURN).ceil()
        } else {
            1.0
        };
        let counts: Vec<f64> = levels.iter().map(|x| count(*x).max(least)).collect();
        // The positive sense of (around, along) seen from outside.
        let sense = self.outward * if self.around == 0 { 1.0 } else { -1.0 };
        let mut radii = vec![0.0; steps + 1];
        let mut centre = 0.0;
        let mut spin = sense;
        if self.angle > 0.0 {
            spin = if inward { sense } else { -sense };
            let pole = ends.contains(&End::Pole);
            let first = usize::from(pole);
            let parts: Vec<f64> = (first..steps)
                .map(|k| {
                    let middle = count(0.5 * (levels[k] + levels[k + 1])).max(least);
                    self.angle / middle
                })
                .collect();
            let whole: f64 = parts.iter().sum();
            let squeeze = (DEPTH[usize::from(two)] / whole).min(1.0);
            // Outer radius one, going inwards.
            radii[steps] = 1.0;
            for k in (first..steps).rev() {
                let part = 1.0 + parts[k - first] * squeeze / 16.0;
                let square = part * part;
                let fourth = square * square;
                let eighth = fourth * fourth;
                radii[k] = radii[k + 1] / (eighth * eighth);
            }
            centre = APART * index as f64;
        } else {
            for (k, r) in radii.iter_mut().enumerate() {
                *r = k as f64;
            }
        }
        Some(Sheet {
            range,
            ends,
            rows: levels.into_iter().zip(radii).collect(),
            counts,
            centre,
            spin,
        })
    }

    /// Share of the range around at a parameter.
    fn part(&self, around: f64) -> f64 {
        let (lo, hi) = self.surface.domain()[self.around];
        let x = match self.surface.period(self.around) {
            Some(p) if !(lo..=hi).contains(&around) => lo + (around - lo).rem_euclid(p),
            _ => around,
        };
        self.warp.sum(x) / self.warp.total()
    }

    /// Triangulated coordinates of parameters on a sheet.
    pub fn xy(&self, sheet: usize, uv: [f64; 2]) -> [f64; 2] {
        let sheet = &self.sheets[sheet];
        let radius = sheet.radius(uv[1 - self.around]);
        let part = self.part(uv[self.around]);
        if self.angle == 0.0 {
            return [sheet.spin * part * self.width, radius];
        }
        if radius == 0.0 {
            return [sheet.centre, 0.0];
        }
        let (s, c) = sincos(sheet.spin * part * self.angle);
        [sheet.centre + radius * c, radius * s]
    }

    /// The sheet and parameters of triangulated coordinates.
    pub fn uv(&self, xy: [f64; 2]) -> (usize, [f64; 2]) {
        if self.angle == 0.0 {
            let sheet = &self.sheets[0];
            let part = sheet.spin * xy[0] / self.width;
            let around = self.warp.inverse(part * self.warp.total());
            return (0, self.axes(around, sheet.along(xy[1])));
        }
        let index = usize::from(self.sheets.len() > 1 && xy[0] > 0.5 * APART);
        let sheet = &self.sheets[index];
        let x = xy[0] - sheet.centre;
        let radius = (x * x + xy[1] * xy[1]).sqrt();
        let mut turn = (sheet.spin * atan2(xy[1], x)).rem_euclid(TAU);
        if turn > self.angle {
            // Beyond a sector: its nearer side.
            turn = if turn - self.angle < TAU - turn {
                self.angle
            } else {
                0.0
            };
        }
        let around = self.warp.inverse(turn / self.angle * self.warp.total());
        (index, self.axes(around, sheet.along(radius)))
    }

    /// Whether triangulated coordinates lie on a sheet, not beyond its inner
    /// rim, which the chords of that rim cut off.
    pub fn holds(&self, xy: [f64; 2]) -> bool {
        if self.angle == 0.0 {
            return true;
        }
        let index = usize::from(self.sheets.len() > 1 && xy[0] > 0.5 * APART);
        let sheet = &self.sheets[index];
        let x = xy[0] - sheet.centre;
        (x * x + xy[1] * xy[1]).sqrt() >= sheet.rows[0].1
    }

    /// Triangulated coordinates of the mean of some corners' parameters.
    pub fn mean(&self, corners: &[Corner]) -> Option<[f64; 2]> {
        let base = corners.iter().find(|c| !c.pole)?;
        let mut sum = [0.0; 2];
        for c in corners {
            let mut h = self.step(base.uv, c.uv);
            // On a sheet the parameter along has no jumps.
            h[1 - self.around] = c.uv[1 - self.around] - base.uv[1 - self.around];
            if c.pole {
                h[self.around] = 0.0;
            }
            sum = [sum[0] + h[0], sum[1] + h[1]];
        }
        let uv = [0, 1].map(|k| base.uv[k] + sum[k] / corners.len() as f64);
        let index = self
            .sheets
            .iter()
            .position(|s| s.range[0] <= uv[1 - self.around] && uv[1 - self.around] <= s.range[1])?;
        Some(self.xy(index, uv))
    }

    /// The outward unit normal at surface parameters.
    fn normal(&self, uv: [f64; 2]) -> Vec3 {
        self.surface.normal(uv).unwrap_or_default() * self.outward
    }

    /// The mesh point `p`, or the surface point, at parameters `uv` on a
    /// sheet.
    pub fn corner(&self, uv: [f64; 2], p: Option<Vec3>) -> Corner {
        Corner {
            p: p.unwrap_or_else(|| self.surface.eval(uv)),
            uv,
            n: self.normal(uv),
            pole: self.pole_at(uv[1 - self.around]).is_some(),
        }
    }

    /// The sheet whose centre lies at this parameter along.
    fn pole_at(&self, along: f64) -> Option<usize> {
        let (lo, hi) = self.surface.domain()[1 - self.around];
        let near = ON_SIDE * (hi - lo);
        self.sheets.iter().position(|s| {
            s.ends[0] == End::Pole && along - lo <= near
                || s.ends[1] == End::Pole && hi - along <= near
        })
    }

    /// Where a point with parameters `uv` lies when `middle` is a point
    /// beside it in the same sheet: its sheet, its parameters moved into
    /// that sheet, and which copy of the cut it is on, if any. `None` when
    /// the two are on different sheets.
    pub fn settle(&self, uv: [f64; 2], middle: [f64; 2]) -> Option<(usize, [f64; 2], u8)> {
        let along = 1 - self.around;
        let (lo, hi) = self.surface.domain()[along];
        let near = ON_SIDE * (hi - lo);
        let mut out = uv;
        let Some(cut) = self.cut else {
            out[along] = uv[along].clamp(lo, hi);
            return Some((0, out, 0));
        };
        let fold = |x: f64| match self.surface.period(along) {
            Some(p) => cut + (x - cut).rem_euclid(p),
            None => x,
        };
        let (x, m) = (fold(uv[along]), fold(middle[along]));
        let sheet = self
            .sheets
            .iter()
            .position(|s| s.range[0] <= m && m <= s.range[1])?;
        let [low, high] = self.sheets[sheet].range;
        let closed = self.surface.period(along).is_some();
        let on = (x - cut).abs() <= near || closed && high - x <= near;
        if !on {
            out[along] = x;
            return (low - near <= x && x <= high + near).then_some((sheet, out, 0));
        }
        let up = if closed {
            m - low > high - m
        } else {
            sheet == 0
        };
        out[along] = if up { high } else { low };
        Some((sheet, out, if up { 1 } else { 2 }))
    }

    /// Points around the cut: how many cells it takes.
    pub fn cut_cells(&self) -> f64 {
        let ring = |s: &Sheet| {
            let inner = s.ends[usize::from(!s.grows())] == End::Cut;
            let outer = s.ends[usize::from(s.grows())] == End::Cut;
            let [a, b] = [(inner, 0), (outer, s.counts.len() - 1)];
            [a, b]
                .into_iter()
                .filter(|x| x.0)
                .map(|x| s.counts[x.1])
                .fold(0.0, f64::max)
        };
        self.sheets.iter().map(ring).fold(1.0, f64::max).ceil()
    }

    /// Whether the direction around is closed.
    pub fn closes(&self) -> bool {
        self.surface.period(self.around).is_some()
    }

    /// Position around of parameters, as a share of the whole.
    pub fn position(&self, uv: [f64; 2]) -> f64 {
        self.part(uv[self.around])
    }

    /// The parameter along.
    pub fn along(&self, uv: [f64; 2]) -> f64 {
        uv[1 - self.around]
    }

    /// The parameters at a share of the way around, on the cut.
    pub fn on_cut(&self, share: f64, copy: u8) -> (usize, [f64; 2]) {
        let around = self.warp.inverse(share.rem_euclid(1.0) * self.warp.total());
        let sheet = if copy == 1 { 0 } else { self.sheets.len() - 1 };
        let along = self.sheets[sheet].range[usize::from(copy == 1)];
        (sheet, self.axes(around, along))
    }

    /// Whether going up around the cut keeps the inside of the sheet that
    /// has the given copy on the left.
    pub fn cut_runs_up(&self, copy: u8) -> bool {
        let sense = self.outward * if self.around == 0 { 1.0 } else { -1.0 };
        (sense > 0.0) == (copy == 2)
    }

    /// Parameters and spacing in the layout of point `k` of `count` in a
    /// lattice row.
    pub fn row_point(&self, sheet: usize, row: usize, count: f64, k: usize) -> ([f64; 2], f64) {
        let s = &self.sheets[sheet];
        let (along, radius) = s.rows[row];
        let shift = if self.closes() && row.is_multiple_of(2) {
            0.0
        } else {
            0.5
        };
        let share = (k as f64 + shift) / count;
        let around = self.warp.inverse(share * self.warp.total());
        let unit = if self.angle == 0.0 {
            (self.width / count).min(1.0)
        } else if radius == 0.0 {
            s.rows[1].1
        } else {
            radius * self.angle / count
        };
        (self.axes(around, along), unit)
    }

    /// Difference of two parameter pairs, the short way round.
    fn step(&self, from: [f64; 2], to: [f64; 2]) -> [f64; 2] {
        [0, 1].map(|k| {
            let d = to[k] - from[k];
            self.surface
                .period(k)
                .map_or(d, |p| d - p * (d / p).round())
        })
    }

    /// Size of a boundary segment between two parameter pairs, with the pair
    /// half-way: at most one when the triangles on it can meet the limits.
    pub fn size(&self, ends: [[f64; 2]; 2], middle: [f64; 2]) -> f64 {
        let along = 1 - self.around;
        let [a, b] = ends;
        let at = |uv: [f64; 2]| self.surface.eval_derivs(uv, 2);
        let d: [SurfaceDerivs; 3] = [at(a), at(middle), at(b)];
        let most =
            |f: &dyn Fn(&SurfaceDerivs) -> Vec3| d.iter().map(|d| f(d).norm()).fold(0.0, f64::max);
        let bends = [most(&|d| d.duu), most(&|d| d.duv), most(&|d| d.dvv)];
        let void = [a, b].map(|uv| self.pole_at(uv[along]).is_some());
        let mut h = self.step(a, b);
        if void.contains(&true) {
            h[self.around] = 0.0;
        }
        let share = [0, 1].map(|k| self.share[usize::from(k != self.around)]);
        let bow = bends[0] * h[0] * h[0] / share[0]
            + 2.0 * bends[1] * (h[0] * h[1]).abs() / 0.5
            + bends[2] * h[1] * h[1] / share[1];
        let curved = (bow / (8.0 * AIM * self.limits.chord)).sqrt();
        let bowed = d
            .iter()
            .map(|d| self.bowed(d, h))
            .filter(|x| x.is_finite())
            .fold(0.0, f64::max);
        let wide = if self.angle > 0.0 && !void.contains(&true) {
            let d = self.part(b[self.around]) - self.part(a[self.around]);
            let d = if self.closes() { d - d.round() } else { d };
            d.abs() * self.angle / TURN
        } else {
            0.0
        };
        let turn = if self.limits.angle < PI {
            let n = [a, middle, b].map(|uv| self.normal(uv));
            let turn = |m: Vec3, n: Vec3| atan2(m.cross(n).norm(), m.dot(n));
            (turn(n[0], n[1]) + turn(n[1], n[2])) / self.limits.angle
        } else {
            0.0
        };
        let long = (d[2].p - d[0].p).norm() / self.limits.length;
        // Segments across the cut have been parted before.
        let least = match (self.settle(a, middle), self.settle(b, middle)) {
            (Some((sheet, a, _)), Some((_, b, _))) => self.least(sheet, [a, b], middle),
            _ => 0.0,
        };
        curved.max(bowed).max(wide).max(turn).max(long).max(least)
    }

    /// Size of a cut segment between two shares of the way around, on
    /// either side of the cut.
    pub fn cut_size(&self, from: f64, to: f64) -> f64 {
        [1, 2]
            .map(|copy| {
                let on = |share: f64| self.on_cut(share, copy).1;
                let (sheet, middle) = self.on_cut(0.5 * (from + to), copy);
                let (a, b) = (on(from), on(to));
                let bow = self.bowed(&self.surface.eval_derivs(middle, 2), self.step(a, b));
                let bow = if bow.is_finite() { bow } else { 0.0 };
                bow.max(self.least(sheet, [a, b], middle))
            })
            .into_iter()
            .fold(0.0, f64::max)
    }

    /// Size of a segment by the bound of the flattest triangle on it, which
    /// no splitting inside the face can bring down.
    fn least(&self, sheet: usize, [a, b]: [[f64; 2]; 2], middle: [f64; 2]) -> f64 {
        let (x, y) = (self.xy(sheet, a), self.xy(sheet, b));
        let between = [0, 1].map(|k| 0.5 * (x[k] + y[k]));
        let apex = if self.holds(between) {
            self.uv(between).1
        } else {
            middle
        };
        let t = [a, b, apex].map(|uv| self.corner(uv, None));
        let Some(q) = self.unrolled(&t) else {
            return 2.0;
        };
        (self.deviation(&t, &q, &mut [0.0; 3]) / (0.98 * self.limits.chord)).sqrt()
    }

    /// Size of a segment with parameter step `h` for the bow it cuts off
    /// within the surface, against the depth of the cells beside it.
    fn bowed(&self, d: &SurfaceDerivs, h: [f64; 2]) -> f64 {
        let n = d.du.cross(d.dv).normalized().unwrap_or_default();
        let along = d.du * h[0] + d.dv * h[1];
        let bend = d.duu * (h[0] * h[0]) + d.duv * (2.0 * h[0] * h[1]) + d.dvv * (h[1] * h[1]);
        let bow = along.cross(bend).dot(n).abs() / along.norm() / 8.0;
        let goal = 4.0 * AIM * self.limits.chord;
        let depth = [(d.du, d.duu), (d.dv, d.dvv)]
            .map(|(v, a)| v.cross(along).norm() / along.norm() / (a.dot(n).abs() / goal).sqrt());
        (bow / (BOW * depth[0].max(depth[1]))).sqrt()
    }

    /// Enclosures over a parameter box that may run on over closed
    /// directions.
    fn over(&self, cell: [Iv; 2], second: bool) -> Ders<Iv> {
        let domain = self.surface.domain();
        let parts = [0, 1].map(|k| -> Vec<Iv> {
            let (lo, hi) = domain[k];
            let x = cell[k];
            let Some(p) = self.surface.period(k) else {
                return vec![Iv::new(x.lo().clamp(lo, hi), x.hi().clamp(lo, hi))];
            };
            if x.width() >= p {
                return vec![Iv::new(lo, hi)];
            }
            let turns = ((x.lo() - lo) / p).floor();
            // Widened by the rounding of the shift.
            let slack = 4.0 * f64::EPSILON * (x.mag() + p);
            let a = (x.lo() - turns * p - slack).clamp(lo, hi);
            let b = x.hi() - turns * p + slack;
            if b <= hi {
                vec![Iv::new(a, b)]
            } else {
                vec![Iv::new(a, hi), Iv::new(lo, (b - p).clamp(lo, hi))]
            }
        });
        let mut out: Option<Ders<Iv>> = None;
        for u in &parts[0] {
            for v in &parts[1] {
                let next = self.surface.enclose([*u, *v], second);
                out = Some(out.map_or(next, |old| old.hull(&next)));
            }
        }
        out.unwrap_or_else(|| self.surface.enclose(cell, second))
    }

    /// Parameters of a triangle's corners without jumps, the void parameter
    /// at a pole put between the others. `None` for a triangle spread too
    /// wide around to be read off its corners.
    fn unrolled(&self, t: &[Corner; 3]) -> Option<[[f64; 2]; 3]> {
        let mut out = t.map(|c| c.uv);
        let base = t.iter().position(|c| !c.pole)?;
        let part = |i: usize| self.part(t[i].uv[self.around]);
        let origin = part(base);
        let (mut low, mut high) = (0.0_f64, 0.0_f64);
        let (mut near, mut far) = (out[base][self.around], out[base][self.around]);
        for i in (0..3).filter(|&i| !t[i].pole) {
            let mut d = part(i) - origin;
            if let Some(p) = self.surface.period(self.around) {
                let whole = d.round();
                d -= whole;
                // The parameter follows the share.
                let x = &mut out[i][self.around];
                let gap = *x - t[base].uv[self.around];
                let turns = ((gap - d * p) / p).round();
                *x -= turns * p;
            }
            (low, high) = (low.min(d), high.max(d));
            (near, far) = (near.min(out[i][self.around]), far.max(out[i][self.around]));
        }
        for i in (0..3).filter(|&i| t[i].pole) {
            out[i][self.around] = 0.5 * (near + far);
        }
        (self.angle == 0.0 || (high - low) * self.angle <= 1.01 * 2.0 * TURN).then_some(out)
    }

    /// The limit a triangle exceeds, if any.
    pub fn excess(&self, t: &[Corner; 3]) -> Option<Excess> {
        let long = |i: usize| (t[(i + 1) % 3].p - t[(i + 2) % 3].p).norm();
        let Some(q) = self.unrolled(t) else {
            return Some(Excess {
                sizes: [0, 1, 2].map(long),
                stalled: false,
            });
        };
        let mut bends = [0.0; 3];
        let points = t.map(|c| c.p);
        // Negated so that undefined bounds count as exceeded.
        let near = self.deviation(t, &q, &mut bends) <= self.limits.chord;
        let turned = |i: usize, j: usize| {
            let (m, n) = (t[i].n, t[j].n);
            atan2(m.cross(n).norm(), m.dot(n)) > self.limits.angle
        };
        let steep = self.limits.angle < PI && (turned(0, 1) || turned(1, 2) || turned(2, 0));
        let bow = |i: usize| {
            let (a, b) = (q[(i + 1) % 3], q[(i + 2) % 3]);
            let (h, k) = (b[0] - a[0], b[1] - a[1]);
            bends[0] * h * h + 2.0 * bends[1] * (h * k).abs() + bends[2] * k * k
        };
        if !near || steep || !facing_points(&points, &t.map(|c| c.n)) {
            let sizes = [0, 1, 2].map(bow);
            let most = sizes.iter().copied().fold(0.0, f64::max);
            let flat = most.is_nan() || most <= 1e-9 * self.limits.chord;
            return Some(Excess {
                sizes: if flat { [0, 1, 2].map(long) } else { sizes },
                stalled: !steep && most < 1e-4 * self.limits.chord,
            });
        }
        let sizes = [0, 1, 2].map(long);
        sizes
            .iter()
            .any(|x| *x > self.limits.length)
            .then_some(Excess {
                sizes,
                stalled: false,
            })
    }

    /// Certified upper bound of the distance from the flat triangle to the
    /// surface; see the module documentation. Stores the bounds of the
    /// second derivatives used.
    fn deviation(&self, t: &[Corner; 3], q: &[[f64; 2]; 3], bends: &mut [f64; 3]) -> f64 {
        let slack = 1e-14 * self.reach;
        let off = t
            .iter()
            .zip(q)
            .map(|(c, uv)| (c.p - self.surface.eval(*uv)).norm() + slack)
            .fold(0.0, f64::max);
        let cell = [0, 1].map(|k| {
            let [a, b, c] = q.map(|x| x[k]);
            Iv::new(a.min(b).min(c), a.max(b).max(c))
        });
        let sum = t[0].n + t[1].n + t[2].n;
        let n = sum
            .normalized()
            .map(|n| point(n * self.outward))
            .unwrap_or([Iv::ZERO; 3]);
        let mut bound = f64::INFINITY;
        for parts in [1, FINER] {
            bound = bound.min(self.apart(cell, q, &n, parts, bends)) + off;
            // Finer cells only take off the widths of the enclosures.
            let hopeless = bound.is_nan() || bound > 4.0 * self.limits.chord;
            if bound <= self.limits.chord || hopeless {
                break;
            }
        }
        bound
    }

    /// The bound without the corner offsets, `n` a unit vector near the
    /// normals, with the second derivatives enclosed over `parts` cells each
    /// way.
    fn apart(
        &self,
        cell: [Iv; 2],
        q: &[[f64; 2]; 3],
        n: &[Iv; 3],
        parts: usize,
        bends: &mut [f64; 3],
    ) -> f64 {
        let pieces = cell.map(|x| -> Vec<Iv> {
            let count = if x.width() > 0.0 { parts } else { 1 };
            let at = |k: usize| {
                if k == count {
                    x.hi()
                } else {
                    x.lo() + x.width() * k as f64 / count as f64
                }
            };
            (0..count).map(|k| Iv::new(at(k), at(k + 1))).collect()
        });
        let mids = cell.map(|x| 0.5 * (x.lo() + x.hi()));
        let base = self.over(mids.map(Iv::pt), false).d;
        let walls = Walls::new(&base, n);
        let duals = walls.as_ref().map_or([[Iv::ZERO; 3]; 2], |w| w.duals);
        let mut whole: Option<Ders<Iv>> = None;
        // Second derivatives by length, and along the frame's directions.
        let (mut most, mut parts) = ([0.0_f64; 3], [[0.0_f64; 3]; 3]);
        for u in &pieces[0] {
            for v in &pieces[1] {
                let d = self.over([*u, *v], true);
                for k in 0..3 {
                    most[k] = most[k].max(norm(&d.dd[k]).hi());
                    for (part, w) in parts.iter_mut().zip(duals.iter().chain([n])) {
                        part[k] = part[k].max(dot(&d.dd[k], w).mag());
                    }
                }
                whole = Some(whole.map_or(d, |old| old.hull(&d)));
            }
        }
        *bends = most;
        let full = half_disc(most, q) * GUARD;
        if full <= 0.5 * self.limits.chord {
            return full;
        }
        let (Some(whole), Some(walls)) = (whole, walls) else {
            return full;
        };
        let gaps = parts.map(|bends| half_disc(bends, q) * GUARD);
        let mut bound = full;
        for moves in [[true, true], [true, false], [false, true]] {
            bound = bound.min(self.walk(cell, &whole, n, &walls, gaps, moves));
        }
        if bound < full {
            // Split by what counts.
            *bends = parts[2];
        }
        bound
    }

    /// Bound of the distance of a triangle's point from the surface after a
    /// walk on the surface in the directions that may move, from its
    /// parameters, that makes up its `gaps` along the frame's directions;
    /// infinite when the walk may leave the domain or may not get there.
    fn walk(
        &self,
        cell: [Iv; 2],
        d: &Ders<Iv>,
        n: &[Iv; 3],
        walls: &Walls,
        gaps: [f64; 3],
        moves: [bool; 2],
    ) -> f64 {
        // How far each parameter moves and what is left over in the end.
        let steps = |d: &Ders<Iv>| -> Option<([f64; 2], f64)> {
            let j = walls.duals.map(|w| [dot(&d.d[0], &w), dot(&d.d[1], &w)]);
            let climbs = [0, 1].map(|k| dot(&d.d[k], n).mag());
            let far = match moves {
                [true, true] => {
                    let across = [j[0][1].mag(), j[1][0].mag()];
                    let det = j[0][0].lo() * j[1][1].lo() / GUARD - across[0] * across[1] * GUARD;
                    if !(j[0][0].lo() > 0.0 && j[1][1].lo() > 0.0 && det > 0.0) {
                        return None;
                    }
                    [
                        (j[1][1].hi() * gaps[0] + across[0] * gaps[1]) / det * GUARD,
                        (j[0][0].hi() * gaps[1] + across[1] * gaps[0]) / det * GUARD,
                    ]
                }
                _ => {
                    let k = usize::from(moves[1]);
                    if j[k][k].lo() <= 0.0 {
                        return None;
                    }
                    let mut far = [0.0; 2];
                    far[k] = gaps[k] / j[k][k].lo() * GUARD;
                    far
                }
            };
            let mut left = gaps[2] + far[0] * climbs[0] + far[1] * climbs[1];
            for k in (0..2).filter(|&k| !moves[k]) {
                left += (gaps[k] + far[1 - k] * j[k][1 - k].mag()) * walls.sizes[k];
            }
            (left.is_finite() && far.iter().all(|x| x.is_finite())).then_some((far, left * GUARD))
        };
        let Some((far, _)) = steps(d) else {
            return f64::INFINITY;
        };
        let room = far.map(|x| 1.5 * x);
        for k in (0..2).filter(|&k| moves[k]) {
            let (lo, hi) = self.surface.domain()[k];
            let inside = cell[k].lo() - room[k] >= lo && cell[k].hi() + room[k] <= hi;
            if !inside && self.surface.period(k).is_none() {
                return f64::INFINITY;
            }
        }
        let wide = [0, 1].map(|k| cell[k].inflate(room[k]));
        match steps(&self.over(wide, false)) {
            Some((far, left)) if far[0] <= room[0] && far[1] <= room[1] => left,
            _ => f64::INFINITY,
        }
    }
}

/// Two tangent directions across a unit vector `n`, by the vectors dual to
/// them and `n`: any vector is the sum of its products with the duals times
/// the directions, and of its part along `n`.
struct Walls {
    duals: [[Iv; 3]; 2],
    /// Lengths of the directions.
    sizes: [f64; 2],
}

impl Walls {
    /// `None` when the directions are not certainly independent.
    fn new(d: &[[Iv; 3]; 2], n: &[Iv; 3]) -> Option<Walls> {
        let flat = d.map(|v| {
            let up = dot(&v, n);
            [0, 1, 2].map(|k| v[k] - n[k] * up)
        });
        let area = dot(&cross(&flat[0], &flat[1]), n);
        let over = |v: [Iv; 3]| v.map(|x| x.div(area));
        let out = Walls {
            duals: [over(cross(&flat[1], n)), over(cross(n, &flat[0]))],
            sizes: flat.map(|v| norm(&v).hi()),
        };
        let finite = out.duals.iter().flatten().all(|x| x.is_finite());
        (finite && !area.has_zero()).then_some(out)
    }
}

/// `m²/2` for the smallest disc holding a parameter triangle in the metric
/// that dominates second derivatives bounded by `[A, B, C]`.
fn half_disc([a, b, c]: [f64; 3], q: &[[f64; 2]; 3]) -> f64 {
    let extent = |k: usize| {
        let x = q.map(|q| q[k]);
        x[0].max(x[1]).max(x[2]) - x[0].min(x[1]).min(x[2])
    };
    let (h, k) = (extent(0), extent(1));
    let (along, across) = if h > 0.0 && k > 0.0 {
        (a + b * (k / h), c + b * (h / k))
    } else {
        // One coordinate is constant: no mixed term.
        (a, c)
    };
    let (g0, g1) = (ipt(along * GUARD), ipt(across * GUARD));
    let d = |i: usize, j: usize| [0, 1].map(|k| ipt(q[j][k]) - ipt(q[i][k]));
    let (x, y, z) = (d(0, 1), d(0, 2), d(1, 2));
    let size = |w: &[kcore::interval::Interval; 2]| w[0].square() * g0 + w[1].square() * g1;
    let cross = x[0] * y[1] - x[1] * y[0];
    0.5 * disc_radius_sq(size(&x), size(&y), size(&z), cross.square() * g0 * g1) * GUARD
}

/// An edge as a path in the parameters of a face on a spline.
#[derive(Debug, Clone)]
pub(super) struct Track {
    panels: Vec<trace::Panel>,
    range: (f64, f64),
}

impl Track {
    pub fn new(trace: Trace, range: (f64, f64)) -> Track {
        Track {
            panels: trace.panels,
            range,
        }
    }

    /// Surface parameters at an edge parameter, which on a ring may run on
    /// beyond the range; continuous within the range up to whole periods.
    pub fn at(&self, t: f64) -> [f64; 2] {
        let (lo, hi) = self.range;
        let t = if t > hi { t - (hi - lo) } else { t };
        let k = self
            .panels
            .partition_point(|p| p.b < t)
            .min(self.panels.len() - 1);
        let p = &self.panels[k];
        let s = ((t - p.a) / (p.b - p.a)).clamp(0.0, 1.0);
        p.q.map(|q| {
            let mut c = q;
            for level in (1..c.len()).rev() {
                for i in 0..level {
                    c[i] = c[i] * (1.0 - s) + c[i + 1] * s;
                }
            }
            c[0]
        })
    }

    /// Parameters of samples along the edge, ends included.
    pub fn samples(&self) -> Vec<f64> {
        const PARTS: u32 = 4;
        let mut out = vec![self.range.0];
        for p in &self.panels {
            out.extend((1..PARTS).map(|k| p.a + (p.b - p.a) * f64::from(k) / f64::from(PARTS)));
            out.push(p.b);
        }
        out
    }
}

/// An edge of a face on a spline.
pub(super) struct Lane<'a> {
    pub chart: &'a SplineChart,
    pub track: &'a Track,
}

impl Lane<'_> {
    /// Size of the segment over `s..t` for this face.
    pub fn size(&self, s: f64, t: f64) -> f64 {
        // Beside a pole the parameter around is read just off it.
        let middle = self.track.at(0.5 * (s + t));
        self.chart
            .size([self.track.at(s), self.track.at(t)], middle)
    }

    /// Edge parameters where the edge crosses the cut of the chart.
    pub fn crossings(&self, out: &mut Vec<f64>) {
        let Some(cut) = self.chart.cut else {
            return;
        };
        let along = 1 - self.chart.around;
        let period = self.chart.surface.period(along);
        let height = |t: f64| {
            let d = self.track.at(t)[along] - cut;
            period.map_or(d, |p| d - p * (d / p).round())
        };
        let jump = period.map_or(f64::INFINITY, |p| 0.25 * p);
        let samples = self.track.samples();
        let mut last = height(samples[0]);
        for w in samples.windows(2) {
            let next = height(w[1]);
            let crosses = (last < 0.0) != (next < 0.0);
            if crosses && (next - last).abs() < jump {
                let (mut lo, mut hi) = (w[0], w[1]);
                loop {
                    let mid = 0.5 * (lo + hi);
                    if !(lo < mid && mid < hi) {
                        break;
                    }
                    if (height(mid) < 0.0) == (last < 0.0) {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                out.push(lo);
            }
            last = next;
        }
    }
}
