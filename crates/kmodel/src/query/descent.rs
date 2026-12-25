//! Least values over faces on splines: the nearest points of such a face
//! and a point, an edge or another face, and its extent in a direction.
//!
//! All of them minimize one smooth function `f` of one to four parameters.
//! Where the minimum lies inside the faces and edges, the gradient of `f`
//! vanishes; minima on their rims belong to the edges and vertices, which
//! are searched by themselves. The search is a branch and bound, the cell
//! with the least lower bound first. A cell is dropped
//!
//! * when it lies outside a face, or its lower bound (from the boxes, and
//!   from the mean-value form) is no better than the best known value;
//! * when a component of the gradient has one sign on it;
//! * when Newton's interval operator maps it off itself: it then holds no
//!   critical point. A cell mapped into itself holds exactly one, which
//!   Newton's method finds and the caller locates on the faces.
//!
//! What is left over are cells at critical points where the chart or the
//! Hessian degenerates (a pole, a flat minimum) or that lie on a border.
//! There the mean-value form closes in on the value quadratically, and a
//! cell is settled when the two differ by less than [`BLUR`]. A continuum
//! of equal minima never settles that cheaply; it exhausts the budget and
//! is reported as undecided, with the bound reached.

use super::critical::Pair;
use super::nearest::{Search, Side};
use super::skin::{Cell, Fence, Skin};
use super::track::Track;
use crate::freeform::form::Form;
use crate::freeform::surface::Ders;
use crate::numeric::ispan;
use crate::ssi::num::{Iv, Jet, Num};
use kgeom::vec::Vec3;
use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::rc::Rc;

/// Values are resolved to this where no critical point is isolated.
pub(super) const BLUR: f64 = 1e-10;
/// Work cap, in cells.
const CELLS: usize = 40_000;
/// Cells smaller than this are settled at their middle.
const TINY: f64 = 1e-11;
/// Most parameters.
const MOST: usize = 4;

type Point = [f64; MOST];
type Rows<T> = [[T; MOST]; MOST];

/// What a face is measured against.
pub(super) enum Target<'a> {
    /// The largest `d · x`.
    Height(Vec3),
    /// Distance from a point.
    Point(Vec3),
    /// Distance from an analytic carrier.
    Form(&'a Form),
    /// Distance from an edge.
    Edge(&'a Track, (f64, f64)),
    /// Distance from another face.
    Skin(&'a Skin),
}

/// The caller's side of a search.
pub(super) trait Judge {
    /// Values from here on are of no interest.
    fn limit(&self) -> f64;
    /// A critical value at these parameters; the true one is less by no
    /// more than `slack`.
    fn offer(&mut self, x: Point, value: f64, slack: f64);
    /// Cells with values down to `low` were left undecided.
    fn stuck(&mut self, low: f64, x: Point);
}

/// A part of an edge.
#[derive(Debug, Clone)]
struct Arc {
    t: Iv,
    /// Position and two derivatives.
    x: [[Iv; 3]; 3],
}

#[derive(Debug, Clone)]
enum Part {
    Skin(Cell),
    Arc(Arc),
}

struct Node {
    low: f64,
    order: usize,
    parts: Vec<Part>,
}

impl PartialEq for Node {
    fn eq(&self, other: &Node) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Node {}
impl PartialOrd for Node {
    fn partial_cmp(&self, other: &Node) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Node {
    /// The least bound is the greatest node.
    fn cmp(&self, other: &Node) -> Ordering {
        let by = other.low.total_cmp(&self.low);
        by.then(other.order.cmp(&self.order))
    }
}

/// The function with its derivatives over a cell.
struct Field {
    f: Iv,
    g: [Iv; MOST],
    h: Rows<Iv>,
}

fn dot(a: &[Iv; 3], b: &[Iv; 3]) -> Iv {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn vector(v: Vec3) -> [Iv; 3] {
    v.to_array().map(Iv::pt)
}

fn apart(a: &[Iv; 3], b: &[Iv; 3]) -> [Iv; 3] {
    core::array::from_fn(|k| a[k] - b[k])
}

/// Both enclose the same number.
fn narrower(a: Iv, b: Iv) -> Iv {
    a.meet(b).unwrap_or(a)
}

/// Gradient of the distance from a carrier over a box.
fn slope(form: &Form, p: &[Iv; 3]) -> [Iv; 3] {
    core::array::from_fn(|k| {
        let x = core::array::from_fn(|i| Jet::<Iv, 2> {
            c: [p[i], Iv::pt(f64::from(u8::from(i == k)))],
        });
        form.distance(x).c[1]
    })
}

/// Orthonormal axes, the last one along `n`.
fn across_of(n: [f64; 3]) -> Option<[Vec3; 3]> {
    let z = Vec3::from_array(n).normalized()?;
    let size = n.map(f64::abs);
    let least = (0..3).min_by(|&i, &j| size[i].total_cmp(&size[j]))?;
    let unit = Vec3::from_array(core::array::from_fn(|k| f64::from(u8::from(k == least))));
    let x = unit.cross(z).normalized()?;
    Some([x, z.cross(x), z])
}

/// Index of a second derivative in [`Ders::dd`].
fn second(i: usize, j: usize) -> usize {
    i + j
}

fn arc(track: &Track, t: Iv) -> Arc {
    let x = track.enclose(ispan(t.lo(), t.hi()));
    Arc { t, x }
}

struct Problem<'a> {
    skin: &'a Skin,
    target: &'a Target<'a>,
    /// Number of parameters.
    n: usize,
}

impl Problem<'_> {
    fn start(&self) -> Vec<Vec<Part>> {
        let root = Part::Skin(self.skin.root());
        match self.target {
            Target::Edge(track, range) => track
                .cells(*range)
                .into_iter()
                .map(|(a, b)| vec![root.clone(), Part::Arc(arc(track, Iv::new(a, b)))])
                .collect(),
            Target::Skin(other) => vec![vec![root, Part::Skin(other.root())]],
            _ => vec![vec![root]],
        }
    }

    /// The value a function value stands for.
    fn measure(&self, f: Iv) -> Iv {
        match self.target {
            Target::Height(_) => f,
            Target::Form(_) => f.abs(),
            _ => <Iv as Num>::sqrt(Iv::new((2.0 * f.lo()).max(0.0), (2.0 * f.hi()).max(0.0))),
        }
    }

    /// Lower bound of the value from the boxes of a cell.
    fn bound(&self, parts: &[Part]) -> f64 {
        let place = |p: &Part| match p {
            Part::Skin(cell) => cell.place,
            Part::Arc(arc) => arc.x[0],
        };
        let p = place(&parts[0]);
        let low = match self.target {
            Target::Height(d) => (-dot(&p, &vector(*d))).lo(),
            Target::Form(form) => form.distance(p).mig(),
            Target::Point(q) => super::skin::away(&p, *q).0,
            Target::Edge(..) | Target::Skin(_) => {
                let q = place(&parts[1]);
                let w: [Iv; 3] = core::array::from_fn(|k| p[k] - q[k]);
                let square = w[0].sqr() + w[1].sqr() + w[2].sqr();
                square.lo().max(0.0).sqrt().next_down()
            }
        };
        if low.is_nan() { f64::NEG_INFINITY } else { low }
    }

    /// The function over the cell with the derivatives `a` of the face and
    /// `b` of its partner, given in the coordinates along `axes`.
    fn field(&self, a: &Ders<Iv>, b: Option<&Ders<Iv>>, axes: Option<&[Vec3; 3]>) -> Field {
        let zero = Iv::ZERO;
        let local = |v: Vec3| match axes {
            Some(axes) => axes.map(|x| dot(&vector(v), &vector(x))),
            None => vector(v),
        };
        let mut out = Field {
            f: zero,
            g: [zero; MOST],
            h: [[zero; MOST]; MOST],
        };
        match self.target {
            Target::Height(d) => {
                let d = local(-*d);
                out.f = dot(&a.p, &d);
                for i in 0..2 {
                    out.g[i] = dot(&a.d[i], &d);
                    for j in 0..2 {
                        out.h[i][j] = dot(&a.dd[second(i, j)], &d);
                    }
                }
            }
            Target::Form(form) => {
                // Along both parameters and along their sum.
                let along = |d: [Iv; 3], dd: [Iv; 3]| {
                    form.distance(core::array::from_fn(|k| Jet::<Iv, 3> {
                        c: [a.p[k], d[k], dd[k] * Iv::pt(0.5)],
                    }))
                };
                let sum = |x: &[Iv; 3], y: &[Iv; 3]| core::array::from_fn(|k| x[k] + y[k]);
                let (u, v) = (along(a.d[0], a.dd[0]), along(a.d[1], a.dd[2]));
                let twice = sum(&a.dd[1], &a.dd[1]);
                let both = along(sum(&a.d[0], &a.d[1]), sum(&sum(&a.dd[0], &a.dd[2]), &twice));
                out.f = u.c[0];
                (out.g[0], out.g[1]) = (u.c[1], v.c[1]);
                let two = Iv::pt(2.0);
                (out.h[0][0], out.h[1][1]) = (u.c[2] * two, v.c[2] * two);
                let mixed = both.c[2] - u.c[2] - v.c[2];
                (out.h[0][1], out.h[1][0]) = (mixed, mixed);
            }
            Target::Point(q) => {
                let q = local(*q);
                self.pair(a, &q, None, &mut out);
            }
            Target::Edge(..) | Target::Skin(_) => {
                if let Some(b) = b {
                    self.pair(a, &b.p, Some(b), &mut out);
                }
            }
        }
        out
    }

    /// `½|x − y|²`.
    fn pair(&self, a: &Ders<Iv>, q: &[Iv; 3], b: Option<&Ders<Iv>>, out: &mut Field) {
        let w: [Iv; 3] = core::array::from_fn(|k| a.p[k] - q[k]);
        let half = Iv::pt(0.5);
        out.f = (w[0].sqr() + w[1].sqr() + w[2].sqr()) * half;
        for i in 0..2 {
            out.g[i] = dot(&w, &a.d[i]);
            for j in 0..2 {
                out.h[i][j] = dot(&a.d[i], &a.d[j]) + dot(&w, &a.dd[second(i, j)]);
            }
        }
        let Some(b) = b else { return };
        for i in 2..self.n {
            out.g[i] = -dot(&w, &b.d[i - 2]);
            for j in 2..self.n {
                out.h[i][j] = dot(&b.d[i - 2], &b.d[j - 2]) - dot(&w, &b.dd[second(i - 2, j - 2)]);
            }
            for j in 0..2 {
                let mixed = -dot(&a.d[j], &b.d[i - 2]);
                (out.h[i][j], out.h[j][i]) = (mixed, mixed);
            }
        }
    }

    fn partner(&self, part: Option<&Part>) -> Option<Rc<Ders<Iv>>> {
        match (part, self.target) {
            (Some(Part::Skin(cell)), Target::Skin(skin)) => Some(skin.ders(cell)),
            (Some(Part::Arc(arc)), _) => Some(Rc::new(ders_of(arc))),
            _ => None,
        }
    }

    /// The function over a cell; `None` when its gradient does not vanish
    /// there.
    fn over(&self, parts: &[Part]) -> Option<Field> {
        let Part::Skin(cell) = &parts[0] else {
            return None;
        };
        let steep = |f: &Field| f.g[..self.n].iter().any(|g| !g.has_zero());
        let a = self.skin.ders(cell);
        let b = self.partner(parts.get(1));
        let mut out = self.field(&a, b.as_deref(), None);
        if steep(&out) {
            return None;
        }
        // Once more along the direction the distance is measured in: about a
        // pole the derivatives turn through every direction but that one.
        let across = match self.target {
            Target::Height(d) => vector(*d),
            Target::Form(form) => slope(form, &a.p),
            Target::Point(q) => apart(&a.p, &vector(*q)),
            Target::Edge(..) | Target::Skin(_) => apart(&a.p, &b.as_ref()?.p),
        };
        let Some(axes) = across_of(across.map(Iv::mid)) else {
            return Some(out);
        };
        let turned = |v: &[Iv; 3]| axes.map(|x| dot(v, &vector(x)));
        let a = self.skin.surface().enclose_along(cell.uv, &axes);
        if let Target::Form(form) = self.target {
            let n = turned(&slope(form, &self.skin.ders(cell).p));
            for i in 0..2 {
                out.g[i] = narrower(out.g[i], dot(&n, &a.d[i]));
            }
            return (!steep(&out)).then_some(out);
        }
        let b = match (parts.get(1), self.target) {
            (Some(Part::Skin(cell)), Target::Skin(skin)) => {
                Some(skin.surface().enclose_along(cell.uv, &axes))
            }
            _ => b.map(|b| Ders {
                p: turned(&b.p),
                d: b.d.each_ref().map(turned),
                dd: b.dd.each_ref().map(turned),
            }),
        };
        let more = self.field(&a, b.as_ref(), Some(&axes));
        out.f = narrower(out.f, more.f);
        for i in 0..self.n {
            out.g[i] = narrower(out.g[i], more.g[i]);
            for j in 0..self.n {
                out.h[i][j] = narrower(out.h[i][j], more.h[i][j]);
            }
        }
        (!steep(&out)).then_some(out)
    }

    /// The function at one point.
    fn at(&self, x: &Point) -> Field {
        let a = self
            .skin
            .surface()
            .enclose([Iv::pt(x[0]), Iv::pt(x[1])], true);
        let b = match self.target {
            Target::Edge(track, _) => Some(ders_of(&arc(track, Iv::pt(x[2])))),
            Target::Skin(skin) => {
                let uv = [Iv::pt(x[2]), Iv::pt(x[3])];
                Some(skin.surface().enclose(uv, true))
            }
            _ => None,
        };
        self.field(&a, b.as_ref(), None)
    }

    /// Box of the parameters of a cell.
    fn window(&self, parts: &[Part]) -> [Iv; MOST] {
        let mut out = [Iv::ZERO; MOST];
        let mut k = 0;
        for part in parts {
            match part {
                Part::Skin(cell) => {
                    out[k] = cell.uv[0];
                    out[k + 1] = cell.uv[1];
                    k += 2;
                }
                Part::Arc(arc) => {
                    out[k] = arc.t;
                    k += 1;
                }
            }
        }
        out
    }

    fn is_fine(&self, parts: &[Part]) -> bool {
        parts.iter().enumerate().all(|(k, p)| match (p, k) {
            (Part::Skin(cell), 0) => self.skin.is_fine(cell),
            (Part::Skin(cell), _) => match self.target {
                Target::Skin(skin) => skin.is_fine(cell),
                _ => true,
            },
            (Part::Arc(_), _) => true,
        })
    }

    fn size(part: &Part) -> f64 {
        match part {
            Part::Skin(cell) => cell.size(),
            Part::Arc(arc) => {
                let s = arc.x[0].map(|x| x.width());
                (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt()
            }
        }
    }

    /// Divide the larger part of a cell, or the one with parameter `along`
    /// across it.
    fn split(&self, parts: &[Part], along: Option<usize>) -> Option<[Vec<Part>; 2]> {
        let mut order: Vec<usize> = (0..parts.len()).collect();
        let second = match along {
            Some(i) => i >= 2,
            None => parts.len() > 1 && Self::size(&parts[1]) > Self::size(&parts[0]),
        };
        if second {
            order.reverse();
        }
        for (turn, k) in order.into_iter().enumerate() {
            let axis = along.filter(|_| turn == 0).map(|i| i % 2);
            let halves = match (&parts[k], self.target) {
                (Part::Skin(cell), Target::Skin(skin)) if k == 1 => {
                    skin.split_across(cell, axis).map(|c| c.map(Part::Skin))
                }
                (Part::Skin(cell), _) => self
                    .skin
                    .split_across(cell, axis)
                    .map(|c| c.map(Part::Skin)),
                (Part::Arc(a), Target::Edge(track, _)) => {
                    let m = a.t.mid();
                    (a.t.lo() < m && m < a.t.hi()).then(|| {
                        [(a.t.lo(), m), (m, a.t.hi())]
                            .map(|(x, y)| Part::Arc(arc(track, Iv::new(x, y))))
                    })
                }
                _ => None,
            };
            if let Some(halves) = halves {
                return Some(halves.map(|half| {
                    let mut out = parts.to_vec();
                    out[k] = half;
                    out
                }));
            }
        }
        None
    }

    /// The part of a cell over smaller parameter ranges.
    fn shrink(&self, parts: &[Part], x: &[Iv; MOST]) -> Vec<Part> {
        let mut k = 0;
        parts
            .iter()
            .map(|part| match (part, self.target) {
                (Part::Skin(cell), target) => {
                    let uv = [x[k], x[k + 1]];
                    let skin = match target {
                        Target::Skin(skin) if k > 0 => skin,
                        _ => self.skin,
                    };
                    k += 2;
                    Part::Skin(skin.part(cell, uv))
                }
                (Part::Arc(_), Target::Edge(track, _)) => {
                    k += 1;
                    Part::Arc(arc(track, x[k - 1]))
                }
                (other, _) => other.clone(),
            })
            .collect()
    }

    fn is_outside(parts: &[Part]) -> bool {
        parts
            .iter()
            .any(|p| matches!(p, Part::Skin(c) if matches!(c.fence, Fence::Out)))
    }

    /// Newton's method for a critical point from `x`, kept in `window`.
    fn polish(&self, mut x: Point, window: &[Iv; MOST]) -> (Point, f64) {
        let value = |f: &Field| self.measure(f.f).mid();
        let mut here = self.at(&x);
        let mut best = (x, value(&here));
        for _ in 0..12 {
            let h: Rows<f64> = here.h.map(|r| r.map(Iv::mid));
            let g = here.g.map(Iv::mid);
            let Some(inverse) = invert(&h, self.n) else {
                break;
            };
            let mut moved = 0.0_f64;
            for i in 0..self.n {
                let step: f64 = (0..self.n).map(|j| inverse[i][j] * g[j]).sum();
                let next = (x[i] - step).clamp(window[i].lo(), window[i].hi());
                let width = window[i].width().max(f64::MIN_POSITIVE);
                moved = moved.max((next - x[i]).abs() / width);
                x[i] = next;
            }
            if !x.iter().all(|x| x.is_finite()) {
                break;
            }
            here = self.at(&x);
            let v = value(&here);
            if v < best.1 {
                best = (x, v);
            }
            if moved <= 1e-13 {
                break;
            }
        }
        best
    }
}

impl Problem<'_> {
    /// A common point with the target near `x`, where the distance is zero:
    /// least steps on the difference itself, whose square has no isolated
    /// minimum along a crossing.
    fn meeting(&self, mut x: Point) -> Option<Point> {
        let good = 1e-13 * (1.0 + self.skin.surface().reach());
        let on = |skin: &Skin, x: [f64; 2]| {
            let surface = skin.surface();
            let d = surface.domain();
            let inside = |k: usize| {
                if surface.period(k).is_some() {
                    x[k]
                } else {
                    x[k].clamp(d[k].0, d[k].1)
                }
            };
            surface.wrapped([inside(0), inside(1)])
        };
        for _ in 0..20 {
            let a = self.skin.surface().eval_derivs([x[0], x[1]], 1);
            let mut j = [a.du, a.dv, Vec3::default(), Vec3::default()];
            let mut step = [0.0; MOST];
            let gap = if let Target::Form(_) = self.target {
                let f = self.at(&x);
                let g = [f.g[0].mid(), f.g[1].mid()];
                let square = g[0] * g[0] + g[1] * g[1];
                (step[0], step[1]) = (f.f.mid() * g[0] / square, f.f.mid() * g[1] / square);
                f.f.mid().abs()
            } else {
                let q = match self.target {
                    Target::Skin(skin) => {
                        let b = skin.surface().eval_derivs([x[2], x[3]], 1);
                        (j[2], j[3]) = (-b.du, -b.dv);
                        b.p
                    }
                    Target::Edge(track, _) => {
                        let (q, d) = track.first(x[2]);
                        j[2] = -d;
                        q
                    }
                    _ => return None,
                };
                let w = a.p - q;
                // `(J Jᵀ) y = w`, the step `Jᵀ y`.
                let e = [0, 1, 2].map(|k| {
                    let row = |v: Vec3| v * v.to_array()[k];
                    row(j[0]) + row(j[1]) + row(j[2]) + row(j[3])
                });
                let det = e[0].dot(e[1].cross(e[2]));
                let y = (e[1].cross(e[2]) * w.x + e[2].cross(e[0]) * w.y + e[0].cross(e[1]) * w.z)
                    / det;
                step = j.map(|v| v.dot(y));
                w.norm()
            };
            if gap <= good {
                return Some(x);
            }
            if !step.iter().all(|s| s.is_finite()) {
                return None;
            }
            for k in 0..self.n {
                x[k] -= step[k];
            }
            [x[0], x[1]] = on(self.skin, [x[0], x[1]]);
            match self.target {
                Target::Skin(skin) => [x[2], x[3]] = on(skin, [x[2], x[3]]),
                Target::Edge(_, range) => x[2] = x[2].clamp(range.0, range.1),
                _ => {}
            }
        }
        None
    }
}

fn ders_of(arc: &Arc) -> Ders<Iv> {
    let zero = [Iv::ZERO; 3];
    Ders {
        p: arc.x[0],
        d: [arc.x[1], zero],
        dd: [arc.x[2], zero, zero],
    }
}

/// Inverse of the leading `n × n` block.
fn invert(m: &Rows<f64>, n: usize) -> Option<Rows<f64>> {
    let mut a = *m;
    let mut out = [[0.0; MOST]; MOST];
    for (i, row) in out.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    for k in 0..n {
        let p = (k..n).max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs()))?;
        if a[p][k] == 0.0 || !a[p][k].is_finite() {
            return None;
        }
        a.swap(k, p);
        out.swap(k, p);
        let pivot = a[k][k];
        for j in 0..n {
            a[k][j] /= pivot;
            out[k][j] /= pivot;
        }
        for i in (0..n).filter(|&i| i != k) {
            let f = a[i][k];
            for j in 0..n {
                a[i][j] -= f * a[k][j];
                out[i][j] -= f * out[k][j];
            }
        }
    }
    out.iter().flatten().all(|x| x.is_finite()).then_some(out)
}

/// What Newton's interval operator tells about a cell.
enum Verdict {
    /// No critical point.
    Empty,
    /// Exactly one.
    One,
    /// All of them lie in this part.
    Within([Iv; MOST]),
}

/// `m − Y g(m) + (1 − Y H)(X − m)` against `X`.
fn newton(g: &[Iv; MOST], h: &Rows<Iv>, x: &[Iv; MOST], m: &Point, n: usize) -> Option<Verdict> {
    let y = invert(&h.map(|r| r.map(Iv::mid)), n)?;
    let (mut inside, mut out) = (true, *x);
    for i in 0..n {
        let mut sum = Iv::pt(m[i]);
        for j in 0..n {
            sum = sum - Iv::pt(y[i][j]) * g[j];
            let mut e = Iv::pt(f64::from(u8::from(i == j)));
            for k in 0..n {
                e = e - Iv::pt(y[i][k]) * h[k][j];
            }
            sum = sum + e * (x[j] - Iv::pt(m[j]));
        }
        if !(sum.lo().is_finite() && sum.hi().is_finite()) {
            return None;
        }
        inside &= sum.lo() > x[i].lo() && sum.hi() < x[i].hi();
        match x[i].meet(sum) {
            Some(both) => out[i] = both,
            None => return Some(Verdict::Empty),
        }
    }
    Some(if inside {
        Verdict::One
    } else {
        Verdict::Within(out)
    })
}

/// Minimize over the inside of the face and its partner.
pub(super) fn descend(skin: &Skin, target: &Target<'_>, judge: &mut dyn Judge) {
    let n = match target {
        Target::Edge(..) => 3,
        Target::Skin(_) => 4,
        _ => 2,
    };
    let problem = Problem { skin, target, n };
    let mut heap = BinaryHeap::new();
    let mut order = 0;
    let mut push = |heap: &mut BinaryHeap<Node>, parts: Vec<Part>, floor: f64, limit: f64| {
        if Problem::is_outside(&parts) {
            return;
        }
        let low = problem.bound(&parts).max(floor);
        if low < limit {
            order += 1;
            heap.push(Node { low, order, parts });
        }
    };
    for parts in problem.start() {
        push(&mut heap, parts, f64::NEG_INFINITY, judge.limit());
    }
    // The first cells only serve to find a good value early.
    let mut seeds = 3;
    let mut work = 0;
    while let Some(Node { low, parts, .. }) = heap.pop() {
        if low + BLUR >= judge.limit() {
            break;
        }
        let x = problem.window(&parts);
        let m = x.map(Iv::mid);
        work += 1;
        if work > CELLS {
            judge.stuck(low, m);
            return;
        }
        // The two may cross, along a curve of zeros that no search for
        // isolated minima settles: one common point ends it.
        if low <= 0.0
            && !matches!(target, Target::Height(_) | Target::Point(_))
            && work.is_power_of_two()
            && let Some(x) = problem.meeting(m)
        {
            judge.offer(x, 0.0, 0.0);
        }
        let mut floor = low;
        let mut along = None;
        if problem.is_fine(&parts) {
            let Some(over) = problem.over(&parts) else {
                continue;
            };
            let at = problem.at(&m);
            let mut centred = at.f;
            for i in 0..n {
                centred = centred + over.g[i] * (x[i] - Iv::pt(m[i]));
            }
            let value = problem.measure(over.f.meet(centred).unwrap_or(over.f));
            if value.lo() > floor {
                floor = value.lo();
            }
            if floor + BLUR >= judge.limit() {
                continue;
            }
            match newton(&at.g, &over.h, &x, &m, n) {
                Some(Verdict::Empty) => continue,
                Some(Verdict::One) => {
                    let (p, v) = problem.polish(m, &x);
                    judge.offer(p, v, 0.0);
                    continue;
                }
                Some(Verdict::Within(part)) => {
                    let share = |k: usize| part[k].width() / x[k].width().max(f64::MIN_POSITIVE);
                    if (0..n).any(|k| share(k) < 0.5) {
                        let parts = problem.shrink(&parts, &part);
                        push(&mut heap, parts, floor, judge.limit());
                        continue;
                    }
                }
                None => {}
            }
            // Divide where the function varies most: it may be level along
            // the others. Where it is not bounded yet, the longer side.
            let smear = |k: usize| over.g[k].mag() * x[k].width();
            along = (0..n)
                .max_by(|&i, &j| smear(i).total_cmp(&smear(j)).then(j.cmp(&i)))
                .filter(|&k| smear(k) > 0.0 && (0..n).all(|i| smear(i).is_finite()));
            let size: f64 = parts.iter().map(Problem::size).sum();
            let middle = problem.measure(at.f);
            if seeds > 0 || middle.hi() - floor <= 100.0 * BLUR || size <= TINY {
                seeds -= i32::from(seeds > 0);
                let (p, v) = problem.polish(m, &x);
                let settled = v - floor <= BLUR || size <= TINY;
                judge.offer(p, v, if settled { (v - floor).max(0.0) } else { 0.0 });
                if settled {
                    continue;
                }
            }
        }
        match problem.split(&parts, along) {
            Some(halves) => {
                for half in halves {
                    push(&mut heap, half, floor, judge.limit());
                }
            }
            None => judge.stuck(floor, m),
        }
    }
}

/// A search for the nearest pair with a face on a spline as one side.
struct Pairs<'a, 'b> {
    search: &'a mut Search,
    skin: &'a Skin,
    target: &'a Target<'a>,
    /// Nearest point of an analytic partner.
    foot: &'a dyn Fn(Vec3) -> Vec3,
    /// The sides in the order of the search; the face is the second one
    /// when `swapped`.
    sides: (Side<'b>, Side<'b>),
    swapped: bool,
}

impl Pairs<'_, '_> {
    fn points(&self, x: &Point) -> (Vec3, Vec3) {
        let p = self.skin.surface().eval([x[0], x[1]]);
        let q = match self.target {
            Target::Point(q) => *q,
            Target::Edge(track, _) => track.eval(x[2]),
            Target::Skin(skin) => skin.surface().eval([x[2], x[3]]),
            Target::Form(_) | Target::Height(_) => (self.foot)(p),
        };
        (p, q)
    }
}

impl Judge for Pairs<'_, '_> {
    fn limit(&self) -> f64 {
        self.search.value
    }

    fn offer(&mut self, x: Point, _: f64, slack: f64) {
        let (p, q) = self.points(&x);
        let (a, b) = if self.swapped { (q, p) } else { (p, q) };
        self.search
            .offer(self.sides.0, self.sides.1, Pair { a, b, slack });
    }

    fn stuck(&mut self, low: f64, x: Point) {
        let at = self.points(&x).0;
        self.search.unresolved(low.max(0.0), at);
    }
}

/// Offer the nearest pairs of a face on a spline and `target` to a search.
pub(super) fn nearest<'b>(
    skin: &Skin,
    target: &Target<'_>,
    foot: &dyn Fn(Vec3) -> Vec3,
    sides: (Side<'b>, Side<'b>),
    swapped: bool,
    search: &mut Search,
) {
    search.blur(BLUR);
    let mut pairs = Pairs {
        search,
        skin,
        target,
        foot,
        sides,
        swapped,
    };
    descend(skin, target, &mut pairs);
}
