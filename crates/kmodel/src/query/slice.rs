//! The complete meeting of a spline surface with a plane.
//!
//! On a polynomial patch the height above the plane, times the weight, is a
//! polynomial `g` of the two parameters in Bernstein form; its coefficients
//! bound it and its derivatives on every part of the patch. The patch is
//! divided until each cell is free of zeros or `g` rises or falls along one
//! parameter throughout; there the zeros are a graph over a range of the
//! other parameter, and nothing else. A side of a patch that lies in the
//! plane as a whole (a pole, or a parameter line) is a factor of `g`: it is
//! divided out, so that the remaining zeros are again a clean curve, and a
//! line of the surface counts as an arc of its own. Arcs join at common end
//! points, each with exactly one partner except on the border of the
//! surface.
//!
//! A component is carried by a spline of degree five through points of the
//! meeting with their tangents and curvatures. It lies in the plane; its
//! distance from the surface is bounded on every piece by Taylor forms of
//! the difference to the surface along a path in the parameter plane, and a
//! piece above the tolerance is divided, alone.
//!
//! A tangency never settles and is refused.

use super::QueryError;
use crate::freeform::surface::Patch;
use crate::freeform::{SplineCurve, SplineSurface};
use crate::ssi::num::{Iv, Jet, Num};
use kgeom::nurbs::NurbsCurve;
use kgeom::vec::Vec3;

/// Work cap, in cells.
const CELLS: usize = 200_000;
/// Cells smaller than this share of a patch are not divided.
const SMALL: f64 = 1e-7;
/// Heights that count as on the plane, as a share of the surface's reach.
const LEVEL: f64 = 1e-10;
/// End points of arcs this close, as a share of the reach, are one.
const SAME: f64 = 1e-8;
/// Arcs shorter than this share of a patch are left out.
const NONE: f64 = 1e-11;
/// Shortest piece of a carrier, as a share of the reach: the direction of a
/// shorter one drowns in rounding.
const SHORT: f64 = 5e-6;
/// Most pieces of a carrier.
const PIECES: usize = 4000;
/// Taylor coefficients in the bound of a piece.
const TAYLOR: usize = 8;

fn tangent(at: Vec3) -> QueryError {
    QueryError::Tangent { at: at.to_array() }
}

fn unsure(what: &'static str, at: Vec3) -> QueryError {
    QueryError::Ambiguous {
        what,
        at: at.to_array(),
    }
}

/// A polynomial on the unit square by its Bernstein coefficients.
#[derive(Debug, Clone)]
struct Poly {
    n: [usize; 2],
    c: Vec<Iv>,
}

impl Poly {
    fn at(&self, i: usize, j: usize) -> Iv {
        self.c[i * (self.n[1] + 1) + j]
    }

    /// The coefficients in the direction `k` at position `line` across it.
    fn row(&self, k: usize, line: usize) -> Vec<Iv> {
        let get = |i| {
            if k == 0 {
                self.at(i, line)
            } else {
                self.at(line, i)
            }
        };
        (0..=self.n[k]).map(get).collect()
    }

    fn from_rows(k: usize, rows: &[Vec<Iv>]) -> Poly {
        let (along, across) = (rows[0].len(), rows.len());
        let n = if k == 0 {
            [along - 1, across - 1]
        } else {
            [across - 1, along - 1]
        };
        let c = if k == 0 {
            (0..along)
                .flat_map(|i| rows.iter().map(move |row| row[i]))
                .collect()
        } else {
            rows.concat()
        };
        Poly { n, c }
    }

    fn rows(&self, k: usize) -> Vec<Vec<Iv>> {
        (0..=self.n[1 - k]).map(|line| self.row(k, line)).collect()
    }

    /// The parts on the two sides of `t` in the direction `k`.
    fn split(&self, k: usize, t: f64) -> [Poly; 2] {
        let (s, t) = (Iv::pt(1.0) - Iv::pt(t), Iv::pt(t));
        let (mut low, mut high) = (Vec::new(), Vec::new());
        for row in self.rows(k) {
            let n = row.len() - 1;
            let (mut c, mut first) = (row, Vec::with_capacity(n + 1));
            for level in 0..=n {
                first.push(c[0]);
                for i in 0..n - level {
                    c[i] = c[i] * s + c[i + 1] * t;
                }
            }
            low.push(first);
            high.push(c);
        }
        [Poly::from_rows(k, &low), Poly::from_rows(k, &high)]
    }

    fn sign(&self) -> f64 {
        sign(self.c.iter().copied())
    }

    /// Sign of the derivative in the direction `k` when it has one.
    fn slope(&self, k: usize) -> f64 {
        let rows = self.rows(k);
        sign(rows.iter().flat_map(|r| r.windows(2).map(|w| w[1] - w[0])))
    }

    /// Coefficients on a side of the direction `k`.
    fn side(&self, k: usize, high: bool) -> Vec<Iv> {
        self.row(1 - k, if high { self.n[k] } else { 0 })
    }

    /// The quotient by the distance from a side on which it vanishes.
    fn without(&self, k: usize, high: bool) -> Poly {
        let n = self.n[k];
        let rows: Vec<Vec<Iv>> = self
            .rows(k)
            .into_iter()
            .map(|row| {
                let part = |i: usize| {
                    let (c, m) = if high {
                        (row[i], n - i)
                    } else {
                        (row[i + 1], i + 1)
                    };
                    c.scale(n as f64) * Iv::pt(1.0 / m as f64).inflate(1e-16)
                };
                (0..n).map(part).collect()
            })
            .collect();
        Poly::from_rows(k, &rows)
    }

    /// Value, first and second derivatives (`uu`, `uv`, `vv`) at a point.
    fn eval(&self, x: [f64; 2]) -> [f64; 6] {
        let rows: Vec<[f64; 3]> = (0..=self.n[0])
            .map(|i| {
                taylor(
                    &self.row(1, i).iter().map(|c| c.mid()).collect::<Vec<_>>(),
                    x[1],
                )
            })
            .collect();
        let column = |d: usize| taylor(&rows.iter().map(|r| r[d]).collect::<Vec<_>>(), x[0]);
        let (a, b, c) = (column(0), column(1), column(2));
        [a[0], a[1], b[0], a[2], b[1], c[0]]
    }
}

fn sign(c: impl Iterator<Item = Iv>) -> f64 {
    let (lo, hi) = c.fold((f64::INFINITY, f64::NEG_INFINITY), |r, x| {
        (r.0.min(x.lo()), r.1.max(x.hi()))
    });
    f64::from(i8::from(lo > 0.0) - i8::from(hi < 0.0))
}

/// Value and two derivatives of a Bernstein polynomial.
fn taylor(c: &[f64], t: f64) -> [f64; 3] {
    let n = c.len() - 1;
    let mut c = c.to_vec();
    let mut out = [0.0; 3];
    for level in 0..=n {
        let left = n - level;
        if left == 2 {
            out[2] = (n * (n - 1)) as f64 * (c[2] - 2.0 * c[1] + c[0]);
        }
        if left == 1 {
            out[1] = n as f64 * (c[1] - c[0]);
        }
        for i in 0..left {
            c[i] = c[i] * (1.0 - t) + c[i + 1] * t;
        }
    }
    out[0] = c[0];
    out
}

/// Where a side function that rises (or keeps its sign) passes zero, as a
/// share of its range; `None` when it may do so more than once.
fn passes(c: &[Iv]) -> Option<f64> {
    match sign(c.iter().copied()) {
        s if s > 0.0 => return Some(0.0),
        s if s < 0.0 => return Some(1.0),
        _ => {}
    }
    if sign(c.windows(2).map(|w| w[1] - w[0])) <= 0.0 {
        return None;
    }
    let c: Vec<f64> = c.iter().map(|x| x.mid()).collect();
    let (mut lo, mut hi) = (0.0, 1.0);
    if c[0] >= 0.0 {
        return Some(lo);
    }
    if c[c.len() - 1] <= 0.0 {
        return Some(hi);
    }
    loop {
        let m = 0.5 * (lo + hi);
        if !(lo < m && m < hi) {
            return Some(m);
        }
        if taylor(&c, m)[0] > 0.0 {
            hi = m
        } else {
            lo = m
        }
    }
}

/// One arc: over the range `w` of parameter `over` of a patch the other
/// parameter is a function, inside `cell`.
struct Arc {
    patch: usize,
    /// Index of the polynomial it is a zero of; `None` for a side of the
    /// patch, whose place is `cell[1 − over].0`.
    poly: Option<usize>,
    over: usize,
    w: [f64; 2],
    cell: [(f64, f64); 2],
    /// The other parameter at the ends.
    z: [f64; 2],
    /// Points from end to end, for lengths.
    line: [Vec3; 9],
}

/// A place on a run: arc, direction along it, parameter.
#[derive(Debug, Clone, Copy)]
struct Place {
    arc: usize,
    way: f64,
    w: f64,
    /// Whole periods to add to the parameters.
    turns: [f64; 2],
}

/// Position and derivatives in arc length, in space and in the parameters.
#[derive(Debug, Clone, Copy)]
struct Node {
    p: Vec3,
    t: Vec3,
    k: Vec3,
    uv: [f64; 2],
    d: [f64; 2],
    dd: [f64; 2],
}

/// Consecutive arcs carried together.
#[derive(Default)]
struct Run {
    /// Arc, direction, start, turns.
    arcs: Vec<(usize, f64, f64, [f64; 2])>,
    length: f64,
}

struct Slicer<'a> {
    surface: &'a SplineSurface,
    n: Vec3,
    level: f64,
    reach: f64,
    tol: f64,
    polys: Vec<Poly>,
    arcs: Vec<Arc>,
}

/// The components of the meeting of `surface` with the plane through `o`
/// with unit normal `n`, each a curve in the plane within `tol` of the
/// surface.
pub(super) fn slice(
    surface: &SplineSurface,
    o: Vec3,
    n: Vec3,
    tol: f64,
) -> Result<Vec<SplineCurve>, QueryError> {
    let mut s = Slicer {
        surface,
        n,
        level: n.dot(o),
        reach: surface.reach().max(o.norm()).max(1.0),
        tol,
        polys: Vec::new(),
        arcs: Vec::new(),
    };
    for patch in 0..surface.patches().len() {
        s.divide(patch)?;
    }
    s.measure();
    let chains = s.chain()?;
    chains
        .iter()
        .map(|(chain, closed)| s.carry(chain, *closed))
        .collect()
}

impl Slicer<'_> {
    fn patch(&self, index: usize) -> &Patch {
        &self.surface.patches()[index]
    }

    /// Surface parameters of a place in a patch.
    fn uv(&self, patch: usize, x: [f64; 2]) -> [f64; 2] {
        let p = self.patch(patch);
        core::array::from_fn(|k| {
            if x[k] == 1.0 {
                p.b[k]
            } else {
                p.a[k] + (p.b[k] - p.a[k]) * x[k]
            }
        })
    }

    fn point(&self, patch: usize, x: [f64; 2]) -> Vec3 {
        let p = self.patch(patch).point(self.uv(patch, x).map(Iv::pt));
        Vec3::from_array(p.map(Iv::mid))
    }

    /// Whether a side of a patch is on the border of the domain.
    fn outer(&self, patch: usize, k: usize, high: bool) -> bool {
        let (p, d) = (self.patch(patch), self.surface.domain()[k]);
        if high { p.b[k] == d.1 } else { p.a[k] == d.0 }
    }

    /// Whether a side of a patch is a pole.
    fn polar(&self, patch: usize, k: usize, high: bool) -> bool {
        self.outer(patch, k, high) && self.surface.poles(k)[usize::from(high)].is_some()
    }

    fn divide(&mut self, patch: usize) -> Result<(), QueryError> {
        let (n, c) = self.patch(patch).heights(self.n, self.level);
        let mut poly = Poly { n, c };
        if poly.sign() != 0.0 {
            return Ok(());
        }
        for k in 0..2 {
            for high in [false, true] {
                let on = LEVEL * self.reach;
                if poly.n[k] == 0 || poly.side(k, high).iter().any(|c| c.mag() > on) {
                    continue;
                }
                poly = poly.without(k, high);
                // The line belongs to one of the patches beside it.
                let mine = !high || self.outer(patch, k, true) && self.surface.period(k).is_none();
                if mine && !self.polar(patch, k, high) {
                    let z = f64::from(u8::from(high));
                    let mut cell = [(0.0, 1.0); 2];
                    cell[k] = (z, z);
                    self.push(patch, None, 1 - k, [0.0, 1.0], cell, [z, z]);
                }
            }
        }
        let index = self.polys.len();
        self.polys.push(poly.clone());
        let mut stack = vec![(poly, [(0.0, 1.0); 2])];
        let mut work = 0;
        while let Some((g, cell)) = stack.pop() {
            work += 1;
            let size = cell.map(|c| c.1 - c.0);
            let middle = cell.map(|c| 0.5 * (c.0 + c.1));
            if work > CELLS {
                let at = self.point(patch, middle);
                return Err(unsure("section of a spline surface", at));
            }
            if g.sign() != 0.0 {
                continue;
            }
            // The steeper direction first.
            let rise = [0, 1].map(|k| g.slope(k));
            if [1, 0].into_iter().any(|over| {
                let up = rise[1 - over];
                up != 0.0 && self.graph(&g, up, over, cell, (patch, index))
            }) {
                continue;
            }
            let k = usize::from(size[1] > size[0]);
            if size[k] < SMALL {
                return Err(tangent(self.point(patch, middle)));
            }
            let m = cell[k].0 + 0.487_3 * size[k];
            let [a, b] = g.split(k, 0.487_3);
            let (mut low, mut high) = (cell, cell);
            low[k].1 = m;
            high[k].0 = m;
            stack.push((b, high));
            stack.push((a, low));
        }
        Ok(())
    }

    /// Take the arc of a cell on which the polynomial rises (`up`) across
    /// `over`; whether it could be told.
    fn graph(
        &mut self,
        g: &Poly,
        up: f64,
        over: usize,
        cell: [(f64, f64); 2],
        (patch, poly): (usize, usize),
    ) -> bool {
        let z = 1 - over;
        // Zeros lie where the lower side is below the plane and the upper
        // side above it: `w` for which `f ≥ 0`, for both.
        let mut range = [0.0_f64, 1.0_f64];
        let mut from = [None; 2];
        for (high, s) in [(false, -up), (true, up)] {
            let f: Vec<Iv> = g.side(z, high).iter().map(|c| c.scale(s)).collect();
            let falls = sign(f.windows(2).map(|w| w[1] - w[0])) < 0.0;
            if falls {
                let back: Vec<Iv> = f.iter().rev().copied().collect();
                let Some(t) = passes(&back) else { return false };
                if 1.0 - t < range[1] {
                    range[1] = 1.0 - t;
                    from[1] = Some(high);
                }
            } else {
                let Some(t) = passes(&f) else { return false };
                if t > range[0] {
                    range[0] = t;
                    from[0] = Some(high);
                }
            }
        }
        if range[1] - range[0] <= NONE {
            return true;
        }
        let (lo, hi) = cell[over];
        let w = range.map(|t| if t == 1.0 { hi } else { lo + (hi - lo) * t });
        let at = [0, 1].map(|end| match from[end] {
            Some(high) => [cell[z].0, cell[z].1][usize::from(high)],
            None => self.solve(poly, over, w[end], cell[z]),
        });
        self.push(patch, Some(poly), over, w, cell, at);
        true
    }

    fn push(
        &mut self,
        patch: usize,
        poly: Option<usize>,
        over: usize,
        w: [f64; 2],
        cell: [(f64, f64); 2],
        z: [f64; 2],
    ) {
        let line = [Vec3::new(0.0, 0.0, 0.0); 9];
        self.arcs.push(Arc {
            patch,
            poly,
            over,
            w,
            cell,
            z,
            line,
        });
    }

    /// The zero of a polynomial across `over`, by Newton's method inside a
    /// bracket.
    fn solve(&self, poly: usize, over: usize, w: f64, (mut lo, mut hi): (f64, f64)) -> f64 {
        let g = &self.polys[poly];
        let value = |z: f64| {
            let mut x = [w; 2];
            x[1 - over] = z;
            let e = g.eval(x);
            (e[0], e[2 - over])
        };
        let up = value(hi).0 >= value(lo).0;
        let mut z = 0.5 * (lo + hi);
        for _ in 0..80 {
            let (f, d) = value(z);
            if f == 0.0 {
                break;
            }
            if (f > 0.0) == up {
                hi = z
            } else {
                lo = z
            }
            let step = z - f / d;
            let next = if step >= lo && step <= hi {
                step
            } else {
                0.5 * (lo + hi)
            };
            let done = (next - z).abs() <= 1e-16;
            z = next;
            if done {
                break;
            }
        }
        z
    }

    /// Place of an arc's parameter in its patch.
    fn on(&self, arc: &Arc, w: f64) -> [f64; 2] {
        let mut x = [w; 2];
        x[1 - arc.over] = if w == arc.w[0] {
            arc.z[0]
        } else if w == arc.w[1] {
            arc.z[1]
        } else if let Some(poly) = arc.poly {
            self.solve(poly, arc.over, w, arc.cell[1 - arc.over])
        } else {
            arc.z[0]
        };
        x
    }

    fn measure(&mut self) {
        for i in 0..self.arcs.len() {
            let arc = &self.arcs[i];
            let line = core::array::from_fn(|k| {
                let w = if k == 8 {
                    arc.w[1]
                } else {
                    arc.w[0] + (arc.w[1] - arc.w[0]) * k as f64 / 8.0
                };
                self.point(arc.patch, self.on(arc, w))
            });
            self.arcs[i].line = line;
        }
    }

    /// The pole at an arc's end: direction and side.
    fn pole(&self, arc: &Arc, end: usize) -> Option<(usize, bool)> {
        let x = self.on(arc, arc.w[end]);
        (0..2)
            .flat_map(|k| [(k, false), (k, true)])
            .find(|&(k, high)| x[k] == f64::from(u8::from(high)) && self.polar(arc.patch, k, high))
    }

    /// Whether an arc ends on the border of the surface.
    fn border(&self, arc: &Arc, end: usize) -> bool {
        let x = self.on(arc, arc.w[end]);
        (0..2).any(|k| {
            [false, true].into_iter().any(|high| {
                x[k] == f64::from(u8::from(high))
                    && self.outer(arc.patch, k, high)
                    && self.surface.period(k).is_none()
                    && !self.polar(arc.patch, k, high)
            })
        })
    }

    /// Join the arcs: chains of arcs with their directions, and whether
    /// each closes.
    #[expect(clippy::type_complexity, reason = "one use")]
    fn chain(&self) -> Result<Vec<(Vec<(usize, f64)>, bool)>, QueryError> {
        let count = 2 * self.arcs.len();
        let place = |i: usize| self.arcs[i / 2].line[8 * (i % 2)];
        let mut order: Vec<usize> = (0..count).collect();
        order.sort_by(|&a, &b| place(a).x.total_cmp(&place(b).x).then(a.cmp(&b)));
        let same = SAME * self.reach;
        // Alike in the parameters too: the surface may meet itself.
        let width = self.surface.domain().map(|d| d.1 - d.0);
        let ends: Vec<_> = (0..count)
            .map(|i| {
                let arc = &self.arcs[i / 2];
                let uv = self.uv(arc.patch, self.on(arc, arc.w[i % 2]));
                (uv, self.pole(arc, i % 2))
            })
            .collect();
        let alike = |a: usize, b: usize| {
            let ((p, k), (q, l)) = (ends[a], ends[b]);
            k == l
                && (k.is_some()
                    || (0..2).all(|k| {
                        let gap = (p[k] - q[k]).abs() / width[k];
                        gap < 1e-3 || self.surface.period(k).is_some() && gap > 1.0 - 1e-3
                    }))
        };
        let mut partner: Vec<Option<usize>> = vec![None; count];
        for (n, &i) in order.iter().enumerate() {
            for &j in order[n + 1..]
                .iter()
                .take_while(|&&j| place(j).x - place(i).x <= same)
            {
                if place(i).dist(place(j)) > same || !alike(i, j) {
                    continue;
                }
                if partner[i].is_some() || partner[j].is_some() {
                    return Err(tangent(place(i)));
                }
                (partner[i], partner[j]) = (Some(j), Some(i));
            }
            if partner[i].is_none() && !self.border(&self.arcs[i / 2], i % 2) {
                return Err(unsure("crossings of a section too close", place(i)));
            }
        }
        let mut used = vec![false; self.arcs.len()];
        let mut out = Vec::new();
        let open = (0..count).filter(|&i| partner[i].is_none());
        for start in open.chain((0..self.arcs.len()).map(|a| 2 * a)) {
            if used[start / 2] {
                continue;
            }
            let (mut chain, mut at, mut closed) = (Vec::new(), start, false);
            loop {
                used[at / 2] = true;
                chain.push((at / 2, if at % 2 == 0 { 1.0 } else { -1.0 }));
                match partner[at ^ 1] {
                    Some(next) if next == start => {
                        closed = true;
                        break;
                    }
                    Some(next) => at = next,
                    None => break,
                }
            }
            out.push((chain, closed));
        }
        Ok(out)
    }

    /// Divide a chain where it changes patches or passes a pole; pieces too
    /// short to stand alone stay with the one before.
    fn runs(&self, chain: &[(usize, f64)]) -> Vec<Run> {
        let mut out: Vec<Run> = Vec::new();
        let mut last: Option<(usize, f64)> = None;
        let mut turns = [0.0; 2];
        let end = |way: f64, leave: bool| usize::from((way > 0.0) == leave);
        for &(a, way) in chain {
            let arc = &self.arcs[a];
            let length: f64 = arc.line.windows(2).map(|w| w[0].dist(w[1])).sum();
            let mut fresh = true;
            if let (Some(before), Some(run)) = (last, out.last()) {
                let old = &self.arcs[before.0];
                let (i, j) = (end(before.1, true), end(way, false));
                let short = SHORT * self.reach;
                let pole = self.pole(old, i).is_some();
                fresh = pole || old.patch != arc.patch && run.length > short && length > short;
                // The seam: the parameters go on where they were.
                let p = self.uv(old.patch, self.on(old, old.w[i]));
                let q = self.uv(arc.patch, self.on(arc, arc.w[j]));
                for k in 0..2 {
                    if let Some(period) = self.surface.period(k) {
                        turns[k] += ((p[k] - q[k]) / period).round();
                    }
                }
            }
            if fresh {
                turns = [0.0; 2];
                out.push(Run::default());
            }
            if let Some(run) = out.last_mut() {
                run.arcs.push((a, way, run.length, turns));
                run.length += length;
            }
            last = Some((a, way));
        }
        out
    }

    /// The place at a distance from the start of a run.
    fn place(&self, run: &Run, s: f64) -> Place {
        let index = run.arcs.partition_point(|a| a.2 <= s).max(1) - 1;
        let (arc, way, from, turns) = run.arcs[index];
        let a = &self.arcs[arc];
        let mut left = s - from;
        if way < 0.0 {
            let length: f64 = a.line.windows(2).map(|w| w[0].dist(w[1])).sum();
            left = length - left;
        }
        let mut share = 1.0;
        for (k, pair) in a.line.windows(2).enumerate() {
            let step = pair[0].dist(pair[1]);
            if left < step {
                share = (k as f64 + (left / step).max(0.0)) / 8.0;
                break;
            }
            left -= step;
        }
        let w = if share >= 1.0 {
            a.w[1]
        } else {
            a.w[0] + (a.w[1] - a.w[0]) * share
        };
        Place { arc, way, w, turns }
    }

    /// Position, tangent and curvature of the meeting at a place.
    fn node(&self, place: &Place) -> Result<Node, QueryError> {
        let arc = &self.arcs[place.arc];
        let patch = self.patch(arc.patch);
        let x = self.on(arc, place.w);
        let mut uv = self.uv(arc.patch, x);
        let scale: [f64; 2] = core::array::from_fn(|k| patch.b[k] - patch.a[k]);
        let e = patch.ders(uv.map(Iv::pt), true);
        let v = |d: [Iv; 3], by: f64| Vec3::from_array(d.map(Iv::mid)) * by;
        let first = [v(e.d[0], scale[0]), v(e.d[1], scale[1])];
        let second = [
            v(e.dd[0], scale[0] * scale[0]),
            v(e.dd[1], scale[0] * scale[1]),
            v(e.dd[2], scale[1] * scale[1]),
        ];
        // Over one parameter the other has slope `a` and second rate `b`.
        let pole = (0..2).find(|&k| {
            [false, true]
                .into_iter()
                .any(|high| x[k] == f64::from(u8::from(high)) && self.polar(arc.patch, k, high))
        });
        let (over, a, b) = match arc.poly {
            None => (arc.over, 0.0, 0.0),
            Some(poly) => {
                let g = self.polys[poly].eval(x);
                let over = pole.unwrap_or(usize::from(g[1].abs() >= g[2].abs()));
                let z = 1 - over;
                let a = -g[1 + over] / g[1 + z];
                let b = -(g[3 + 2 * over] + 2.0 * g[4] * a + g[3 + 2 * z] * a * a) / g[1 + z];
                (over, a, b)
            }
        };
        let z = 1 - over;
        let d = first[over] + first[z] * a;
        let dd = second[2 * over] + second[1] * (2.0 * a) + second[2 * z] * (a * a) + first[z] * b;
        let forward = place.way * if over == arc.over { 1.0 } else { a };
        let speed = d.norm() * if forward < 0.0 { -1.0 } else { 1.0 };
        let flat = |v: Vec3| v - self.n * v.dot(self.n);
        let p = Vec3::from_array(e.p.map(Iv::mid));
        let t = flat(d / speed).normalized().ok_or_else(|| tangent(p))?;
        let bend = dd / (speed * speed);
        let slow = -t.dot(bend) / speed;
        let k = flat(bend - t * t.dot(bend));
        let (mut rate, mut rate2) = ([0.0; 2], [0.0; 2]);
        (rate[over], rate[z]) = (1.0 / speed, a / speed);
        (rate2[over], rate2[z]) = (slow, b / (speed * speed) + a * slow);
        for i in 0..2 {
            rate[i] *= scale[i];
            rate2[i] *= scale[i];
            uv[i] += place.turns[i] * self.surface.period(i).unwrap_or(0.0);
        }
        let finite = k.norm().is_finite() && rate2.iter().all(|x| x.is_finite());
        finite
            .then_some(Node {
                p,
                t,
                k,
                uv,
                d: rate,
                dd: rate2,
            })
            .ok_or_else(|| tangent(p))
    }

    fn carry(&self, chain: &[(usize, f64)], closed: bool) -> Result<SplineCurve, QueryError> {
        let mut knots = vec![0.0; 6];
        let mut points: Vec<Vec3> = Vec::new();
        let mut at = 0.0;
        for run in self.runs(chain) {
            let start = self.node(&self.place(&run, 0.0))?;
            if points.is_empty() {
                points.push(start.p);
            }
            let mut from = (0.0, start);
            let mut stack = vec![(run.length, self.node(&self.place(&run, run.length))?)];
            while let Some(&(s, to)) = stack.last() {
                if points.len() > 5 * PIECES {
                    return Err(unsure("section of a spline surface", to.p));
                }
                let (a, length) = (from.1, s - from.0);
                let turn = length * a.k.norm().max(to.k.norm()) + (to.t - a.t).norm();
                if turn < 1.0
                    && let Some((h, c)) = self.piece(&a, &to)
                {
                    points.extend(&c[1..]);
                    at += h;
                    knots.extend([at; 5]);
                    from = (s, to);
                    stack.pop();
                    continue;
                }
                if length < 2.0 * SHORT * self.reach {
                    return Err(tangent(to.p));
                }
                let middle = 0.5 * (from.0 + s);
                stack.push((middle, self.node(&self.place(&run, middle))?));
            }
        }
        knots.push(at);
        if closed {
            let last = points.len() - 1;
            points[last] = points[0];
        }
        let near = points[0];
        NurbsCurve::new(5, knots, points, None)
            .ok()
            .and_then(|c| SplineCurve::new(c).ok())
            .filter(|c| c.period().is_some() == closed)
            .ok_or_else(|| unsure("section of a spline surface", near))
    }

    /// The piece between two nodes, with its length, when it is certified
    /// to keep to the surface.
    fn piece(&self, a: &Node, b: &Node) -> Option<(f64, [Vec3; 6])> {
        let h = span(a, b);
        if !(h.is_finite() && h > 0.0) {
            return None;
        }
        let c = [
            a.p,
            a.p + a.t * (h / 5.0),
            a.p + a.t * (0.4 * h) + a.k * (h * h / 20.0),
            b.p - b.t * (0.4 * h) + b.k * (h * h / 20.0),
            b.p - b.t * (h / 5.0),
            b.p,
        ];
        let q = [0, 1].map(|k| {
            let (r, s) = (a.d[k] * h, b.d[k] * h);
            let (rr, ss) = (a.dd[k] * h * h, b.dd[k] * h * h);
            [
                a.uv[k],
                a.uv[k] + r / 5.0,
                a.uv[k] + 0.4 * r + rr / 20.0,
                b.uv[k] - 0.4 * s + ss / 20.0,
                b.uv[k] - s / 5.0,
                b.uv[k],
            ]
        });
        let mut stack = vec![((0.0, 1.0), 0)];
        while let Some(((lo, hi), depth)) = stack.pop() {
            if self.apart(&c, &q, lo, hi) <= self.tol {
                continue;
            }
            // Off the surface at a point: no division helps.
            let m = 0.5 * (lo + hi);
            if depth >= 24 || self.apart(&c, &q, m, m) > 0.5 * self.tol {
                return None;
            }
            // Halving a clean piece is for the caller, who gains more.
            if depth == 0 && self.patches(&q, lo, hi).len() == 1 {
                return None;
            }
            stack.push(((m, hi), depth + 1));
            stack.push(((lo, m), depth + 1));
        }
        Some((h, c))
    }

    /// The patches a path may pass on a range, with the periods to take off
    /// its parameters there.
    fn patches(&self, q: &[[f64; 6]; 2], lo: f64, hi: f64) -> Vec<(usize, [f64; 2])> {
        let axes = [0, 1].map(|k| {
            let j = bezier::<1>(&q[k], Jet::cst(Iv::new(lo, hi))).c[0];
            let (from, to) = self.surface.domain()[k];
            let mut out: Vec<(usize, f64)> = Vec::new();
            let mut add = |a: f64, b: f64, turn: f64| {
                for i in self.surface.cell_at(k, a)..=self.surface.cell_at(k, b) {
                    out.push((i, turn));
                }
            };
            match self.surface.period(k) {
                None => add(j.lo().clamp(from, to), j.hi().clamp(from, to), 0.0),
                Some(p) => {
                    let turn = |x: f64| ((x - from) / p).floor();
                    let (mut t, last) = (turn(j.lo()), turn(j.hi()).min(turn(j.lo()) + 2.0));
                    while t <= last {
                        let on = |x: f64| (x - t * p).clamp(from, to);
                        add(on(j.lo()), on(j.hi()), t * p);
                        t += 1.0;
                    }
                }
            }
            out
        });
        let mut out = Vec::new();
        for &(i, s) in &axes[0] {
            for &(j, t) in &axes[1] {
                out.push((self.surface.patch_index([i, j]), [s, t]));
            }
        }
        out
    }

    /// Bound of the distance of a piece from the surface on a range.
    fn apart(&self, c: &[Vec3; 6], q: &[[f64; 6]; 2], lo: f64, hi: f64) -> f64 {
        let (m, r) = (
            0.5 * (lo + hi),
            Iv::new(-0.5, 0.5) * Iv::pt((hi - lo).next_up()),
        );
        let mut worst = 0.0_f64;
        for (patch, turn) in self.patches(q, lo, hi) {
            let patch = self.patch(patch);
            let differ = |x: Iv| -> [Jet<Iv, TAYLOR>; 3] {
                let x = Jet::<Iv, TAYLOR>::var(x);
                let uv = [0, 1].map(|k| bezier(&q[k], x).add_s(-Iv::pt(turn[k])));
                let s = patch.point(uv);
                core::array::from_fn(|k| s[k] - bezier(&c.map(|p| p.to_array()[k]), x))
            };
            let here = differ(Iv::pt(m));
            let size = if lo == hi {
                here.map(|j| j.c[0])
            } else {
                let over = differ(Iv::new(lo, hi));
                core::array::from_fn(|k| {
                    let top = over[k].c[TAYLOR - 1];
                    (0..TAYLOR - 1)
                        .rev()
                        .fold(top, |sum, i| sum * r + here[k].c[i])
                })
            };
            let square = size[0].sqr() + size[1].sqr() + size[2].sqr();
            worst = worst.max(square.hi().sqrt());
        }
        if worst.is_nan() { f64::INFINITY } else { worst }
    }
}

/// A Bézier polynomial of degree five on `[0, 1]`.
fn bezier<const N: usize>(c: &[f64; 6], x: Jet<Iv, N>) -> Jet<Iv, N> {
    // Newton's form of the powers, from differences about the start.
    let mut d = c.map(Iv::pt);
    let mut out = Jet::cst(Iv::ZERO);
    let binomial = [1.0, 5.0, 10.0, 10.0, 5.0, 1.0];
    let mut powers = [Iv::ZERO; 6];
    for k in 0..6 {
        powers[k] = d[0].scale(binomial[k]);
        for i in 0..5 - k {
            d[i] = d[i + 1] - d[i];
        }
    }
    for p in powers.iter().rev() {
        out = out * x + Jet::cst(*p);
    }
    out
}

/// Step for which the quintic between two nodes keeps unit speed in the
/// middle.
fn span(a: &Node, b: &Node) -> f64 {
    let chord = b.p - a.p;
    let mut h = chord.norm();
    for _ in 0..20 {
        let d = chord * (1.875 / h) - (a.t + b.t) * 0.4375 + (b.k - a.k) * (h / 32.0);
        let next = h * (1.0 + (d.norm() - 1.0) / 1.875);
        if !(next.is_finite() && next > 0.0) {
            break;
        }
        let done = (next - h).abs() <= 1e-15 * h;
        h = next;
        if done {
            break;
        }
    }
    h
}
