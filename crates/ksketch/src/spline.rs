//! Cubic splines through or controlled by sketch points.
//!
//! A spline has no unknowns of its own: its curve is a function of its
//! points' coordinates, evaluated here as one cubic Bézier piece per span.
//!
//! * [`SplineKind::Interpolated`]: the twice continuously differentiable
//!   cubic through the points with chord-length knots (`h_i = |P_i+1 - P_i|`).
//!   Its span derivatives `D_i` solve a tridiagonal system. An end with a
//!   tangent handle `H` has `H` as the Bézier point next to it (direction of
//!   the end tangent, a third of its length); an end without one is natural
//!   (zero curvature).
//! * [`SplineKind::Control`]: the uniform cubic B-spline with clamped ends
//!   whose control points are the sketch points.
//!
//! Gradients of any function of one piece's Bézier points are pulled back to
//! the sketch points by the adjoint of the same formulas ([`Shape::pullback`]).

use crate::entity::SplineKind;

pub(crate) type Pt = [f64; 2];
/// Bézier points of one cubic piece.
pub(crate) type Cubic = [Pt; 4];

fn axpy(y: &mut Pt, k: f64, x: Pt) {
    y[0] += k * x[0];
    y[1] += k * x[1];
}

fn sub(a: Pt, b: Pt) -> Pt {
    [a[0] - b[0], a[1] - b[1]]
}

fn dot(a: Pt, b: Pt) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn at(v: &[Pt], i: usize) -> Pt {
    v.get(i).copied().unwrap_or([f64::NAN; 2])
}

/// A sketch point a spline depends on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Source {
    Point(usize),
    StartHandle,
    EndHandle,
}

/// A spline evaluated at given coordinates.
#[derive(Debug, Clone)]
pub(crate) struct Shape {
    kind: SplineKind,
    points: Vec<Pt>,
    handles: [Option<Pt>; 2],
    /// Span lengths (all 1 for control splines).
    h: Vec<f64>,
    /// First derivatives at the points (interpolated splines).
    d: Vec<Pt>,
}

/// Tridiagonal system rows `(sub, diagonal, super)`.
type Tri = Vec<[f64; 3]>;

/// Solves a diagonally dominant tridiagonal system (no pivoting needed).
fn solve_tri(rows: &Tri, rhs: &mut [Pt]) {
    let n = rows.len();
    let mut upper = vec![0.0; n];
    for i in 0..n {
        let [a, b, c] = rows.get(i).copied().unwrap_or([0.0, 1.0, 0.0]);
        let (before, u) = match i.checked_sub(1) {
            Some(k) => (at(rhs, k), upper.get(k).copied().unwrap_or(0.0)),
            None => ([0.0; 2], 0.0),
        };
        let a = if i == 0 { 0.0 } else { a };
        let pivot = b - a * u;
        if let (Some(slot), Some(r)) = (upper.get_mut(i), rhs.get_mut(i)) {
            *slot = c / pivot;
            *r = [
                (r[0] - a * before[0]) / pivot,
                (r[1] - a * before[1]) / pivot,
            ];
        }
    }
    for i in (0..n.saturating_sub(1)).rev() {
        let next = at(rhs, i + 1);
        let u = upper.get(i).copied().unwrap_or(0.0);
        if let Some(r) = rhs.get_mut(i) {
            axpy(r, -u, next);
        }
    }
}

/// Weights of the four active control points in Bézier point `k` of piece
/// `j` of the uniform clamped cubic with `m` pieces (its blossom value).
fn control_weights(m: usize, j: usize, k: usize) -> [f64; 4] {
    let knot = |i: usize| (i.saturating_sub(3)).min(m) as f64;
    let mut w = [[0.0; 4]; 4];
    for (l, row) in w.iter_mut().enumerate() {
        row[l] = 1.0;
    }
    for r in 1..4 {
        let x = if r <= k { j + 1 } else { j } as f64;
        for l in (r..4).rev() {
            let i = j + l;
            let (lo, hi) = (knot(i), knot(i + 4 - r));
            let t = (x - lo) / (hi - lo);
            let below = w[l - 1];
            for (entry, b) in w[l].iter_mut().zip(below) {
                *entry = (1.0 - t) * b + t * *entry;
            }
        }
    }
    w[3]
}

impl Shape {
    /// Evaluates a spline; `None` for too few points, coincident
    /// neighbors of an interpolated spline, or non-finite data.
    pub(crate) fn new(kind: SplineKind, points: Vec<Pt>, handles: [Option<Pt>; 2]) -> Option<Self> {
        let n = points.len();
        if n < kind.min_points() {
            return None;
        }
        let mut shape = Self {
            kind,
            points,
            handles,
            h: vec![1.0; n.saturating_sub(3)],
            d: Vec::new(),
        };
        if kind == SplineKind::Interpolated {
            shape.h = shape
                .points
                .windows(2)
                .map(|w| {
                    let v = sub(at(w, 1), at(w, 0));
                    dot(v, v).sqrt()
                })
                .collect();
            if !shape.h.iter().all(|&h| h > 0.0 && h.is_finite()) {
                return None;
            }
            let (rows, mut rhs) = shape.system();
            solve_tri(&rows, &mut rhs);
            shape.d = rhs;
        }
        let finite = (0..shape.pieces())
            .flat_map(|j| shape.bezier(j))
            .all(|p| p[0].is_finite() && p[1].is_finite());
        finite.then_some(shape)
    }

    fn h(&self, i: usize) -> f64 {
        self.h.get(i).copied().unwrap_or(f64::NAN)
    }

    /// The derivative system `T D = R`.
    fn system(&self) -> (Tri, Vec<Pt>) {
        let n = self.points.len();
        let mut rows = Vec::with_capacity(n);
        let mut rhs = Vec::with_capacity(n);
        for i in 0..n {
            let p = at(&self.points, i);
            if i == 0 || i + 1 == n {
                let start = i == 0;
                let h = self.h(if start { 0 } else { n - 2 });
                let neighbor = at(&self.points, if start { 1 } else { n - 2 });
                let (row, to) = match self.handles[usize::from(!start)] {
                    Some(handle) => ([0.0, 1.0, 0.0], handle),
                    None if start => ([0.0, 2.0, 1.0], neighbor),
                    None => ([1.0, 2.0, 0.0], neighbor),
                };
                let k = if start { 3.0 } else { -3.0 } / h;
                let v = sub(to, p);
                rows.push(row);
                rhs.push([k * v[0], k * v[1]]);
            } else {
                let (h0, h1) = (self.h(i - 1), self.h(i));
                let (v0, v1) = (
                    sub(p, at(&self.points, i - 1)),
                    sub(at(&self.points, i + 1), p),
                );
                let mut r = [0.0; 2];
                axpy(&mut r, 3.0 * h1 / h0, v0);
                axpy(&mut r, 3.0 * h0 / h1, v1);
                rows.push([h1, 2.0 * (h0 + h1), h0]);
                rhs.push(r);
            }
        }
        (rows, rhs)
    }

    /// Number of cubic pieces.
    pub(crate) fn pieces(&self) -> usize {
        self.h.len()
    }

    /// Parameter breaks, one more than the pieces.
    pub(crate) fn breaks(&self) -> Vec<f64> {
        let mut t = vec![0.0];
        let mut sum = 0.0;
        for h in &self.h {
            sum += h;
            t.push(sum);
        }
        t
    }

    /// Bézier points of piece `j`.
    pub(crate) fn bezier(&self, j: usize) -> Cubic {
        match self.kind {
            SplineKind::Interpolated => {
                let (p, q) = (at(&self.points, j), at(&self.points, j + 1));
                let k = self.h(j) / 3.0;
                let (mut b1, mut b2) = (p, q);
                axpy(&mut b1, k, at(&self.d, j));
                axpy(&mut b2, -k, at(&self.d, j + 1));
                [p, b1, b2, q]
            }
            SplineKind::Control => {
                let mut out = [[0.0; 2]; 4];
                for (k, b) in out.iter_mut().enumerate() {
                    for (l, w) in control_weights(self.pieces(), j, k).into_iter().enumerate() {
                        axpy(b, w, at(&self.points, j + l));
                    }
                }
                // The curve ends exactly at its end points.
                if j == 0 {
                    out[0] = at(&self.points, 0);
                }
                if j + 1 == self.pieces() {
                    out[3] = at(&self.points, j + 3);
                }
                out
            }
        }
    }

    /// Gradient with respect to the sketch points of a scalar whose
    /// gradient with respect to the Bézier points of piece `j` is `g`.
    pub(crate) fn pullback(&self, j: usize, g: Cubic) -> Vec<(Source, Pt)> {
        let mut out = Vec::new();
        if self.kind == SplineKind::Control {
            let mut acc = [[0.0; 2]; 4];
            for (k, gk) in g.into_iter().enumerate() {
                for (a, w) in acc.iter_mut().zip(control_weights(self.pieces(), j, k)) {
                    axpy(a, w, gk);
                }
            }
            out.extend(
                acc.into_iter()
                    .enumerate()
                    .map(|(l, a)| (Source::Point(j + l), a)),
            );
            return out;
        }
        let n = self.points.len();
        let mut gp = vec![[0.0; 2]; n];
        let mut gd = vec![[0.0; 2]; n];
        let mut gh = vec![0.0; n - 1];
        let add = |v: &mut [Pt], i: usize, k: f64, x: Pt| {
            if let Some(slot) = v.get_mut(i) {
                axpy(slot, k, x);
            }
        };
        let third = self.h(j) / 3.0;
        add(&mut gp, j, 1.0, g[0]);
        add(&mut gp, j, 1.0, g[1]);
        add(&mut gp, j + 1, 1.0, g[2]);
        add(&mut gp, j + 1, 1.0, g[3]);
        add(&mut gd, j, third, g[1]);
        add(&mut gd, j + 1, -third, g[2]);
        if let Some(slot) = gh.get_mut(j) {
            *slot += (dot(g[1], at(&self.d, j)) - dot(g[2], at(&self.d, j + 1))) / 3.0;
        }
        // Adjoint of the derivative system: T^T l = dg/dD.
        let (rows, rhs) = self.system();
        let entry = |i: usize, k: usize| rows.get(i).map_or(0.0, |r| r[k]);
        let transposed: Tri = (0..n)
            .map(|i| {
                [
                    if i > 0 { entry(i - 1, 2) } else { 0.0 },
                    entry(i, 1),
                    entry(i + 1, 0),
                ]
            })
            .collect();
        solve_tri(&transposed, &mut gd);
        let mut ends = [[0.0; 2]; 2];
        for i in 0..n {
            let l = at(&gd, i);
            if i == 0 || i + 1 == n {
                let start = i == 0;
                let span = if start { 0 } else { n - 2 };
                let k = if start { 3.0 } else { -3.0 } / self.h(span);
                add(&mut gp, i, -k, l);
                if self.handles[usize::from(!start)].is_some() {
                    axpy(&mut ends[usize::from(!start)], k, l);
                } else {
                    add(&mut gp, if start { 1 } else { n - 2 }, k, l);
                }
                if let Some(slot) = gh.get_mut(span) {
                    *slot -= dot(l, at(&rhs, i)) / self.h(span);
                }
            } else {
                let (h0, h1) = (self.h(i - 1), self.h(i));
                let p = at(&self.points, i);
                let v0 = sub(p, at(&self.points, i - 1));
                let v1 = sub(at(&self.points, i + 1), p);
                let (up, down) = (3.0 * h1 / h0, 3.0 * h0 / h1);
                add(&mut gp, i - 1, -up, l);
                add(&mut gp, i, up - down, l);
                add(&mut gp, i + 1, down, l);
                let (dm, d, dp) = (at(&self.d, i - 1), at(&self.d, i), at(&self.d, i + 1));
                let g0 = 3.0 * (dot(l, v1) / h1 - h1 / (h0 * h0) * dot(l, v0))
                    - 2.0 * dot(l, d)
                    - dot(l, dp);
                let g1 = 3.0 * (dot(l, v0) / h0 - h0 / (h1 * h1) * dot(l, v1))
                    - dot(l, dm)
                    - 2.0 * dot(l, d);
                for (k, g) in [(i - 1, g0), (i, g1)] {
                    if let Some(slot) = gh.get_mut(k) {
                        *slot += g;
                    }
                }
            }
        }
        for (k, g) in gh.into_iter().enumerate() {
            let v = sub(at(&self.points, k + 1), at(&self.points, k));
            add(&mut gp, k + 1, g / self.h(k), v);
            add(&mut gp, k, -g / self.h(k), v);
        }
        out.extend(
            gp.into_iter()
                .enumerate()
                .map(|(i, g)| (Source::Point(i), g)),
        );
        for (handle, (source, g)) in self
            .handles
            .iter()
            .zip([(Source::StartHandle, ends[0]), (Source::EndHandle, ends[1])])
        {
            if handle.is_some() {
                out.push((source, g));
            }
        }
        out
    }
}

/// Bernstein weights of degree 3 at `s`.
pub(crate) fn bernstein(s: f64) -> [f64; 4] {
    let r = 1.0 - s;
    [r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s]
}

/// Point, first, and second derivative of a cubic at `s`.
pub(crate) fn evaluate(b: &Cubic, s: f64) -> [Pt; 3] {
    let mut out = [[0.0; 2]; 3];
    for (w, p) in bernstein(s).into_iter().zip(b) {
        axpy(&mut out[0], w, *p);
    }
    let r = 1.0 - s;
    let e = [sub(b[1], b[0]), sub(b[2], b[1]), sub(b[3], b[2])];
    for (w, v) in [r * r, 2.0 * r * s, s * s].into_iter().zip(e) {
        axpy(&mut out[1], 3.0 * w, v);
    }
    axpy(&mut out[2], 6.0 * r, sub(e[1], e[0]));
    axpy(&mut out[2], 6.0 * s, sub(e[2], e[1]));
    out
}

/// Bound on the distance between the cubic over `[s0, s1]` and its chord
/// there, parameter by parameter: `max |B''| (s1 - s0)^2 / 8`, the second
/// derivative being linear.
pub(crate) fn chord_deviation(b: &Cubic, s0: f64, s1: f64) -> f64 {
    let w = s1 - s0;
    let second = |s| {
        let v = evaluate(b, s)[2];
        dot(v, v).sqrt()
    };
    second(s0).max(second(s1)) * w * w / 8.0
}

fn chord_distance(p: Pt, a: Pt, b: Pt) -> f64 {
    let d = sub(b, a);
    let len2 = dot(d, d);
    let t = if len2 > 0.0 {
        (dot(sub(p, a), d) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let mut q = a;
    axpy(&mut q, t, d);
    let v = sub(p, q);
    dot(v, v).sqrt()
}

/// Parameter width at which the search for the closest point hands over to
/// Newton's method.
const CLOSEST_WIDTH: f64 = 1.0 / 64.0;

/// Piece and local parameter of the curve point closest to `p`, by bounded
/// subdivision (chords and their deviation bounds) and Newton's method from
/// every interval that survives; ties go to the smallest parameter.
pub(crate) fn closest(pieces: &[Cubic], p: Pt) -> Option<(usize, f64)> {
    let gap = |q: Pt| {
        let v = sub(q, p);
        dot(v, v).sqrt()
    };
    let mut upper = pieces
        .iter()
        .flat_map(|b| [gap(b[0]), gap(b[3])])
        .fold(f64::INFINITY, f64::min);
    let mut live: Vec<(usize, f64, f64)> = (0..pieces.len()).map(|j| (j, 0.0, 1.0)).collect();
    let mut width = 1.0;
    while width > CLOSEST_WIDTH {
        width *= 0.5;
        let mut next: Vec<(usize, f64, f64, f64)> = Vec::new();
        for (j, s0, s1) in live {
            let Some(b) = pieces.get(j) else { continue };
            let mid = 0.5 * (s0 + s1);
            upper = upper.min(gap(evaluate(b, mid)[0]));
            for (a, c) in [(s0, mid), (mid, s1)] {
                let near = chord_distance(p, evaluate(b, a)[0], evaluate(b, c)[0]);
                next.push((j, a, c, near - chord_deviation(b, a, c)));
            }
        }
        live = next
            .into_iter()
            .filter(|e| e.3 <= upper)
            .map(|(j, a, c, _)| (j, a, c))
            .collect();
    }
    let mut best: Option<(usize, f64, f64)> = None;
    for (j, s0, s1) in live {
        let Some(b) = pieces.get(j) else { continue };
        let mut s = 0.5 * (s0 + s1);
        for _ in 0..32 {
            let [q, d, dd] = evaluate(b, s);
            let v = sub(q, p);
            let speed = dot(d, d);
            let mut slope = speed + dot(v, dd);
            if slope <= 0.0 {
                slope = speed;
            }
            if slope <= 0.0 {
                break;
            }
            let next = (s - dot(v, d) / slope).clamp(0.0, 1.0);
            let step = (next - s).abs();
            s = next;
            if step <= 1e-16 {
                break;
            }
        }
        for s in [s, s0, s1] {
            let g = gap(evaluate(b, s)[0]);
            if best.is_none_or(|(_, _, old)| g < old) {
                best = Some((j, s, g));
            }
        }
    }
    best.map(|(j, s, _)| (j, s))
}

/// An evaluated sketch spline: consecutive cubic Bézier pieces.
#[derive(Debug, Clone, PartialEq)]
pub struct SplineCurve {
    /// Parameter breaks (one more than `pieces`), starting at zero.
    pub breaks: Vec<f64>,
    /// Bézier points of each piece; each piece starts at the exact point the
    /// previous one ends.
    pub pieces: Vec<[[f64; 2]; 4]>,
}

/// A non-rational B-spline description of a [`SplineCurve`].
#[derive(Debug, Clone, PartialEq)]
pub struct BSplineForm {
    /// Polynomial degree (3).
    pub degree: usize,
    /// Knots with multiplicity: ends clamped, interior knots simple.
    pub knots: Vec<f64>,
    /// Control points, `knots.len() - degree - 1` of them.
    pub control_points: Vec<[f64; 2]>,
}

impl SplineCurve {
    pub(crate) fn from_shape(shape: &Shape) -> Self {
        let mut pieces: Vec<Cubic> = (0..shape.pieces()).map(|j| shape.bezier(j)).collect();
        let mut end: Option<Pt> = None;
        for b in &mut pieces {
            if let Some(e) = end {
                b[0] = e;
            }
            end = Some(b[3]);
        }
        Self {
            breaks: shape.breaks(),
            pieces,
        }
    }

    fn locate(&self, t: f64) -> Option<(&Cubic, f64, f64)> {
        let last = self.pieces.len().checked_sub(1)?;
        let j = self
            .breaks
            .partition_point(|&b| b <= t)
            .saturating_sub(1)
            .min(last);
        let (t0, t1) = (*self.breaks.get(j)?, *self.breaks.get(j + 1)?);
        let h = t1 - t0;
        Some((self.pieces.get(j)?, ((t - t0) / h).clamp(0.0, 1.0), h))
    }

    /// Point at parameter `t` (clamped to the curve's range).
    #[must_use]
    pub fn point(&self, t: f64) -> [f64; 2] {
        self.locate(t)
            .map_or([f64::NAN; 2], |(b, s, _)| evaluate(b, s)[0])
    }

    /// First derivative with respect to the parameter at `t`.
    #[must_use]
    pub fn derivative(&self, t: f64) -> [f64; 2] {
        self.locate(t).map_or([f64::NAN; 2], |(b, s, h)| {
            let d = evaluate(b, s)[1];
            [d[0] / h, d[1] / h]
        })
    }

    /// Signed curvature at `t` (positive turning counter-clockwise).
    #[must_use]
    pub fn curvature(&self, t: f64) -> f64 {
        self.locate(t).map_or(f64::NAN, |(b, s, _)| {
            let [_, d, dd] = evaluate(b, s);
            let speed = dot(d, d).sqrt();
            (d[0] * dd[1] - d[1] * dd[0]) / (speed * speed * speed)
        })
    }

    /// The same curve traversed backwards.
    #[must_use]
    pub fn reversed(&self) -> Self {
        let end = self.breaks.last().copied().unwrap_or(0.0);
        Self {
            breaks: self.breaks.iter().rev().map(|t| end - t).collect(),
            pieces: self
                .pieces
                .iter()
                .rev()
                .map(|b| [b[3], b[2], b[1], b[0]])
                .collect(),
        }
    }

    /// The B-spline form: simple interior knots, since the pieces join with
    /// continuous curvature and parameterization.
    #[must_use]
    pub fn bspline(&self) -> BSplineForm {
        let end = self.breaks.last().copied().unwrap_or(0.0);
        let mut knots = vec![0.0; 3];
        knots.extend(&self.breaks);
        knots.extend([end; 3]);
        let mut control_points = Vec::with_capacity(self.pieces.len() + 3);
        if let Some(first) = self.pieces.first() {
            control_points.extend([first[0], first[1]]);
        }
        for (j, b) in self.pieces.iter().enumerate() {
            let t = |k: usize| self.breaks.get(k).copied();
            match (t(j), t(j + 1), t(j + 2)) {
                // The blossom at (t_j, t_j+1, t_j+2), affine in its last
                // argument: b1 at t_j, b2 at t_j+1.
                (Some(t0), Some(t1), Some(t2)) => {
                    let k = (t2 - t1) / (t1 - t0);
                    let mut c = b[2];
                    axpy(&mut c, k, sub(b[2], b[1]));
                    control_points.push(c);
                }
                _ => control_points.extend([b[2], b[3]]),
            }
        }
        BSplineForm {
            degree: 3,
            knots,
            control_points,
        }
    }
}

impl crate::Sketch {
    /// The curve of a spline at the current coordinates, with its first and
    /// last point bit-identical to the sketch points. Refused with
    /// [`crate::SketchError::DegenerateSpline`] when neighboring points of
    /// an interpolated spline coincide.
    pub fn spline_curve(&self, id: crate::SplineId) -> Result<SplineCurve, crate::SketchError> {
        let spline = self.spline(id)?;
        let at = |p| self.point(p).map(|p| [p.x, p.y]);
        let points = spline
            .points
            .iter()
            .map(|&p| at(p))
            .collect::<Result<_, _>>()?;
        let handles = [
            spline.start_handle.map(at).transpose()?,
            spline.end_handle.map(at).transpose()?,
        ];
        Shape::new(spline.kind, points, handles)
            .map(|shape| SplineCurve::from_shape(&shape))
            .ok_or(crate::SketchError::DegenerateSpline(id))
    }
}
