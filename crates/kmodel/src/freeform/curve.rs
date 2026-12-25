//! Spline carrier curves in canonical form.

use kgeom::curve::{Curve, CurveDerivs};
use kgeom::nurbs::NurbsCurve;
use kgeom::vec::{Point3, Vec3};

use super::FreeformError;
use super::bern::{H, MAX_DEGREE, ORDER, basis, horner, hull, powers, restrict, span_coefficients};
use super::ring::{Field, Ring, dot, norm};
use crate::ssi::num::{Iv, Num};

/// Most polynomial pieces one carrier may have (per direction).
pub const MAX_PIECES: usize = 4096;

/// Relative mismatch below which two pieces join smoothly.
pub(super) const SMOOTH: f64 = 1e-9;

/// Cells a regularity proof may visit.
const REGULARITY_CELLS: usize = 1 << 14;

/// One polynomial piece on `[a, b]`.
#[derive(Debug, Clone, PartialEq)]
pub struct Piece {
    /// Start parameter.
    pub a: f64,
    /// End parameter.
    pub b: f64,
    /// Degree.
    pub n: usize,
    /// Homogeneous Bernstein coefficients.
    pub c: [H; ORDER],
}

impl Piece {
    /// The piece with the component along `d` as each of its coordinates.
    fn turned(&self, d: Vec3) -> Piece {
        let d = d.to_array().map(Iv::pt);
        let mut out = self.clone();
        for h in &mut out.c {
            let x = h[0] * d[0] + h[1] * d[1] + h[2] * d[2];
            *h = [x, x, x, h[3]];
        }
        out
    }

    /// The local parameter in `[0, 1]` of a curve parameter.
    pub fn local<T: Ring>(&self, t: T) -> T {
        local(t, self.a, self.b)
    }

    /// Homogeneous value and first two derivatives in the curve parameter.
    pub fn homogeneous<T: Ring>(&self, t: T) -> [[T; 4]; 3] {
        let basis = basis(self.n, self.local(t));
        let rate = Iv::pt(1.0).div(Iv::pt(self.b) - Iv::pt(self.a));
        let mut scale = Iv::pt(1.0);
        core::array::from_fn(|d| {
            let row = core::array::from_fn(|k| {
                (0..=self.n)
                    .fold(T::of(Iv::ZERO), |acc, i| {
                        acc + basis[d][i].times(self.c[i][k])
                    })
                    .times(scale)
            });
            scale = scale * rate;
            row
        })
    }

    /// Position.
    pub fn point<T: Field>(&self, t: T) -> [T; 3] {
        project(&self.homogeneous(t))[0]
    }

    /// Position at `m + (e − m) x`.
    pub(super) fn about<T: Field>(&self, m: Iv, e: Iv, x: T) -> [T; 3] {
        let c = powers(&self.c, self.n, self.local(m), self.local(e));
        let h = horner(&c, self.n, x);
        core::array::from_fn(|k| h[k].over(h[3]))
    }

    /// Position and first two derivatives over a parameter interval inside
    /// the piece, from the coefficients of the restricted piece.
    pub fn over(&self, t: Iv) -> [[Iv; 3]; 3] {
        let mut c = restrict(
            &self.c,
            self.n,
            self.local(Iv::pt(t.lo())),
            self.local(Iv::pt(t.hi())),
        );
        let (n, width) = (self.n, Iv::pt(t.hi()) - Iv::pt(t.lo()));
        // Derivatives about a point of the piece, where `X − cw` is small.
        let p: [Iv; 3] = core::array::from_fn(|k| hull((0..=n).map(|i| c[i][k].div(c[i][3]))));
        let centre = p.map(|x| Iv::pt(x.mid()));
        for h in &mut c[..=n] {
            for k in 0..3 {
                h[k] = h[k] - centre[k] * h[3];
            }
        }
        let mut d = [[Iv::ZERO; 4]; 3];
        for k in 0..4 {
            d[0][k] = hull((0..=n).map(|i| c[i][k]));
            d[1][k] = hull((0..n).map(|i| c[i + 1][k] - c[i][k]))
                .scale(n as f64)
                .div(width);
            if n >= 2 {
                d[2][k] = hull((0..n - 1).map(|i| c[i + 2][k] - c[i + 1][k].scale(2.0) + c[i][k]))
                    .scale((n * (n - 1)) as f64)
                    .div(width.sqr());
            }
        }
        let near = core::array::from_fn(|k| p[k] - centre[k]);
        let [_, d1, d2] = derivatives(near, &d);
        [p, d1, d2]
    }
}

/// `(t − a) / (b − a)`.
pub(super) fn local<T: Ring>(t: T, a: f64, b: f64) -> T {
    let rate = Iv::pt(1.0).div(Iv::pt(b) - Iv::pt(a));
    (t - T::of(Iv::pt(a))).times(rate)
}

/// Quotient rule: value and two derivatives of `X / w`.
fn project<T: Field>(h: &[[T; 4]; 3]) -> [[T; 3]; 3] {
    derivatives(core::array::from_fn(|k| h[0][k].over(h[0][3])), h)
}

/// The quotient rule given the position (a rational piece lies in the hull
/// of its projected controls, which is tighter than a quotient of hulls).
fn derivatives<T: Field>(p: [T; 3], h: &[[T; 4]; 3]) -> [[T; 3]; 3] {
    let w = h[0][3];
    let two = Iv::pt(2.0);
    let d: [T; 3] = core::array::from_fn(|k| (h[1][k] - p[k] * h[1][3]).over(w));
    let dd =
        core::array::from_fn(|k| (h[2][k] - (d[k] * h[1][3]).times(two) - p[k] * h[2][3]).over(w));
    [p, d, dd]
}

/// The homogeneous control `i`.
fn control(curve: &NurbsCurve, i: usize) -> H {
    lift(curve.points()[i], curve.weights().map(|w| w[i]))
}

/// Homogeneous interval lift of one control point.
pub(super) fn lift(p: Point3, w: Option<f64>) -> H {
    match w {
        None => [Iv::pt(p.x), Iv::pt(p.y), Iv::pt(p.z), Iv::pt(1.0)],
        Some(w) => {
            let w = Iv::pt(w);
            [Iv::pt(p.x) * w, Iv::pt(p.y) * w, Iv::pt(p.z) * w, w]
        }
    }
}

/// As [`lift`], in coordinates about `centre`. Taken before the weights come
/// in, the difference keeps the digits a product with a distant coordinate
/// would lose; what is decided about a joint then does not depend on how far
/// from the model's origin it is.
pub(super) fn lift_about(p: Point3, w: Option<f64>, centre: Point3) -> H {
    let w = Iv::pt(w.unwrap_or(1.0));
    let (p, c) = (p.to_array(), centre.to_array());
    core::array::from_fn(|k| {
        if k < 3 {
            (Iv::pt(p[k]) - Iv::pt(c[k])) * w
        } else {
            w
        }
    })
}

/// Index of the knot span that starts at `a`.
pub(super) fn span_at(knots: &[f64], a: f64) -> usize {
    knots.partition_point(|&k| k <= a) - 1
}

/// Whether homogeneous control rows `(before, at, after)` around a
/// position-continuous knot join with one tangent direction: there are
/// `α > 0` and `β` with `after − at = α (at − before) + β at` in every row,
/// which makes the projected one-sided derivatives positive multiples of
/// each other everywhere along the knot. The condition holds or fails about
/// any origin alike; rows about a point near the knot ([`lift_about`]) let
/// it be decided to the full precision of the stored controls.
pub(super) fn joins_smoothly(rows: &[[H; 3]]) -> bool {
    // Least squares for (α, β) on midpoints, then a certified residual.
    let (mut m, mut rhs) = ([[0.0_f64; 2]; 2], [0.0_f64; 2]);
    let mut size = 0.0_f64;
    for [before, at, after] in rows {
        for k in 0..4 {
            let (u, v) = ((at[k] - before[k]).mid(), at[k].mid());
            let y = (after[k] - at[k]).mid();
            m[0][0] += u * u;
            m[0][1] += u * v;
            m[1][1] += v * v;
            rhs[0] += u * y;
            rhs[1] += v * y;
        }
        size = size.max((0..3).fold(0.0, |s, k| {
            s.max((at[k] - before[k]).mag())
                .max((after[k] - at[k]).mag())
        }));
    }
    let det = m[0][0] * m[1][1] - m[0][1] * m[0][1];
    let (alpha, beta) = if det > 1e-24 * m[0][0] * m[1][1] {
        (
            (rhs[0] * m[1][1] - rhs[1] * m[0][1]) / det,
            (rhs[1] * m[0][0] - rhs[0] * m[0][1]) / det,
        )
    } else if m[0][0] > 0.0 {
        (rhs[0] / m[0][0], 0.0)
    } else {
        return false;
    };
    if !(alpha.is_finite() && beta.is_finite() && alpha > 0.0) {
        return false;
    }
    let (alpha, beta) = (Iv::pt(alpha), Iv::pt(beta));
    rows.iter().all(|[before, at, after]| {
        (0..4).all(|k| {
            let miss = (after[k] - at[k]) - alpha * (at[k] - before[k]) - beta * at[k];
            miss.mag() <= SMOOTH * size
        })
    })
}

/// A B-spline or NURBS carrier in canonical form.
///
/// Clamped knots, degree at most [`MAX_DEGREE`], positive weights, one
/// tangent direction at every point (a kink is a vertex, so a kinked spline
/// is two carriers) and a speed certified away from zero. The parameter is
/// the spline's own. A spline whose ends coincide exactly with one tangent
/// is closed: its parameter wraps with the period `P` of its domain width.
#[derive(Debug, Clone, PartialEq)]
pub struct SplineCurve {
    nurbs: NurbsCurve,
    pieces: Vec<Piece>,
    closed: bool,
    slowest: f64,
}

impl SplineCurve {
    /// Validate a spline as a carrier.
    pub fn new(nurbs: NurbsCurve) -> Result<Self, FreeformError> {
        let p = nurbs.degree();
        let knots = nurbs.knots().as_slice();
        if p > MAX_DEGREE {
            return Err(FreeformError::Invalid("spline degree above the limit"));
        }
        if !nurbs.knots().is_clamped() {
            return Err(FreeformError::Invalid("spline knots are not clamped"));
        }
        let last = nurbs.points().len() - 1;
        let pieces: Vec<Piece> = (p..=last)
            .filter(|&r| knots[r] < knots[r + 1])
            .take(MAX_PIECES + 1)
            .map(|r| Piece {
                a: knots[r],
                b: knots[r + 1],
                n: p,
                c: span_coefficients(knots, p, r, (knots[r], knots[r + 1]), |i| {
                    control(&nurbs, i)
                }),
            })
            .collect();
        if pieces.len() > MAX_PIECES {
            return Err(FreeformError::Limit("spline pieces"));
        }
        // The controls next to the joint of two pieces, about the joint.
        let joint = |before: &Piece, after: &Piece| {
            let centre = nurbs.eval(after.a);
            let about = |piece: &Piece| {
                span_coefficients(knots, p, span_at(knots, piece.a), (piece.a, piece.b), |i| {
                    lift_about(nurbs.points()[i], nurbs.weights().map(|w| w[i]), centre)
                })
            };
            let next = about(after);
            [[about(before)[p - 1], next[0], next[1]]]
        };
        for pair in pieces.windows(2) {
            let sharp = nurbs.knots().multiplicity(pair[1].a) >= p;
            if sharp && !joins_smoothly(&joint(&pair[0], &pair[1])) {
                return Err(FreeformError::Crease { at: pair[1].a });
            }
        }
        let weights = nurbs.weights();
        let closed = nurbs.points()[0] == nurbs.points()[last]
            && weights.is_none_or(|w| w[0] == w[last])
            && joins_smoothly(&joint(&pieces[pieces.len() - 1], &pieces[0]));
        let mut curve = Self {
            nurbs,
            pieces,
            closed,
            slowest: 0.0,
        };
        curve.slowest = curve.least_speed()?;
        Ok(curve)
    }

    /// The stored spline.
    pub fn nurbs(&self) -> &NurbsCurve {
        &self.nurbs
    }

    /// Polynomial pieces in parameter order.
    pub fn pieces(&self) -> &[Piece] {
        &self.pieces
    }

    /// Parameter domain; a closed curve repeats beyond it.
    pub fn domain(&self) -> (f64, f64) {
        let d = self.nurbs.param_range();
        (d.lo, d.hi)
    }

    /// Period of a closed curve.
    pub fn period(&self) -> Option<f64> {
        let (lo, hi) = self.domain();
        self.closed.then_some(hi - lo)
    }

    /// Certified positive lower bound of `|dC/dt|`.
    pub fn slowest(&self) -> f64 {
        self.slowest
    }

    /// Whole periods to subtract so that `t` falls in the domain.
    pub fn turns(&self, t: f64) -> f64 {
        let (lo, hi) = self.domain();
        match self.period() {
            Some(period) if !(lo..=hi).contains(&t) => ((t - lo) / period).floor(),
            _ => 0.0,
        }
    }

    fn wrapped(&self, t: f64) -> f64 {
        let (lo, hi) = self.domain();
        (t - self.turns(t) * (hi - lo)).clamp(lo, hi)
    }

    /// Position.
    pub fn eval(&self, t: f64) -> Point3 {
        self.nurbs.eval(self.wrapped(t))
    }

    /// Position and derivatives to `order` (at most 3).
    pub fn eval_derivs(&self, t: f64, order: usize) -> CurveDerivs {
        self.nurbs.eval_derivs(self.wrapped(t), order)
    }

    /// Index of the piece holding `t` (a break belongs to the later one).
    pub fn piece_at(&self, t: f64) -> usize {
        let t = self.wrapped(t);
        self.pieces
            .partition_point(|piece| piece.a <= t)
            .saturating_sub(1)
    }

    /// Cut a range at the carrier's breaks: maximal spans on which the curve
    /// is one polynomial piece, as `(lo, hi, piece, turns)`. The piece is
    /// evaluated at `t − turns · P`.
    pub fn spans(&self, (lo, hi): (f64, f64)) -> Vec<(f64, f64, usize, f64)> {
        let (start, end) = self.domain();
        let width = end - start;
        let mut out: Vec<(f64, f64, usize, f64)> = Vec::new();
        let first = self.turns(lo);
        let turns = if self.closed {
            (self.turns(hi) - first).clamp(0.0, 2.0) as usize
        } else {
            0
        };
        for turn in 0..=turns {
            let turn = first + turn as f64;
            let shift = turn * width;
            for (index, piece) in self.pieces.iter().enumerate() {
                let a = (piece.a + shift).max(lo);
                let b = (piece.b + shift).min(hi);
                if a < b {
                    let a = out.last().map_or(lo, |last| last.1);
                    if a < b {
                        out.push((a, b, index, turn));
                    }
                }
            }
        }
        if let Some(last) = out.last_mut() {
            last.1 = hi;
        }
        out
    }

    /// [`SplineCurve::spans`] found from the piece holding `lo` on, at a cost
    /// that depends only on the number of spans returned. A range beyond the
    /// domain of an open curve belongs to its end pieces.
    pub fn spans_from(&self, (lo, hi): (f64, f64)) -> Vec<(f64, f64, usize, f64)> {
        let width = self.domain().1 - self.domain().0;
        let mut index = self.piece_at(lo);
        let mut turn = self.turns(lo);
        let mut out = Vec::new();
        let mut at = lo;
        loop {
            let last = !self.closed && index + 1 == self.pieces.len();
            let end = self.pieces[index].b + turn * width;
            if last || end >= hi || at >= hi || out.len() > 3 * self.pieces.len() {
                out.push((at, hi, index, turn));
                return out;
            }
            if end > at {
                out.push((at, end, index, turn));
                at = end;
            }
            index += 1;
            if index == self.pieces.len() {
                index = 0;
                turn += 1.0;
            }
        }
    }

    /// [`SplineCurve::over`] at a cost that depends only on the number of
    /// pieces the interval meets.
    pub fn enclose(&self, t: Iv) -> [[Iv; 3]; 3] {
        self.enclose_in(t, None)
    }

    /// Value and two derivatives of `d · P` over a parameter interval, with
    /// the cancellation between the coordinates carried out first.
    pub fn enclose_along(&self, t: Iv, d: Vec3) -> [Iv; 3] {
        self.enclose_in(t, Some(d)).map(|x| x[0])
    }

    /// [`SplineCurve::enclose`], or in place of the coordinates the
    /// component along `d`, three times.
    fn enclose_in(&self, t: Iv, d: Option<Vec3>) -> [[Iv; 3]; 3] {
        let width = Iv::pt(self.domain().1) - Iv::pt(self.domain().0);
        let mut out: Option<[[Iv; 3]; 3]> = None;
        for (a, b, index, turn) in self.spans_from((t.lo(), t.hi())) {
            let turned = d.map(|d| self.pieces[index].turned(d));
            let piece = turned.as_ref().unwrap_or(&self.pieces[index]);
            let on = |t: f64| {
                if turn == 0.0 {
                    Iv::pt(t)
                } else {
                    Iv::pt(t) - Iv::pt(turn) * width
                }
            };
            let lo = on(a).lo().clamp(piece.a, piece.b);
            let hi = on(b).hi().clamp(piece.a, piece.b);
            let least = super::surface::SLIVER * (piece.b - piece.a);
            let part = if hi - lo >= least {
                piece.over(Iv::new(lo, hi))
            } else if lo < hi {
                // Differences over a sliver would drown in rounding.
                let wide = Iv::new(
                    (lo - 0.5 * least).max(piece.a),
                    (hi + 0.5 * least).min(piece.b),
                );
                let second = piece.over(wide)[2];
                let m = 0.5 * (lo + hi);
                let away = Iv::new(lo, hi) - Iv::pt(m);
                let slope = project(&piece.homogeneous(Iv::pt(m)))[1];
                let first = core::array::from_fn(|k| slope[k] + second[k] * away);
                [piece.over(Iv::new(lo, hi))[0], first, second]
            } else {
                project(&piece.homogeneous(Iv::pt(lo)))
            };
            out = Some(match out {
                None => part,
                Some(old) => {
                    core::array::from_fn(|d| core::array::from_fn(|k| old[d][k].hull(part[d][k])))
                }
            });
        }
        out.unwrap_or([[Iv::WHOLE; 3]; 3])
    }

    /// Enclosure of position and two derivatives over a parameter interval.
    pub fn over(&self, t: Iv) -> [[Iv; 3]; 3] {
        let width = self.domain().1 - self.domain().0;
        let mut out: Option<[[Iv; 3]; 3]> = None;
        let mut join = |part: [[Iv; 3]; 3]| {
            out = Some(match out {
                None => part,
                Some(old) => {
                    core::array::from_fn(|d| core::array::from_fn(|k| old[d][k].hull(part[d][k])))
                }
            });
        };
        if t.lo() == t.hi() {
            let piece = &self.pieces[self.piece_at(t.lo())];
            let shift = Iv::pt(self.turns(t.lo())) * Iv::pt(width);
            join(project(&piece.homogeneous(t - shift)));
        }
        for (a, b, index, turn) in self.spans((t.lo(), t.hi())) {
            let piece = &self.pieces[index];
            let shift = Iv::pt(turn) * Iv::pt(width);
            let (a, b) = (Iv::pt(a) - shift, Iv::pt(b) - shift);
            join(piece.over(Iv::new(a.lo().max(piece.a), b.hi().min(piece.b))));
        }
        out.unwrap_or([[Iv::WHOLE; 3]; 3])
    }

    /// The image under a point map, reversed when the map reverses
    /// orientation: the image point at `t` is then the source point at `−t`.
    pub fn image(
        &self,
        map: impl Fn(Point3) -> Point3,
        reverses: bool,
    ) -> Result<Self, FreeformError> {
        let mut knots = self.nurbs.knots().as_slice().to_vec();
        let mut points: Vec<Point3> = self.nurbs.points().iter().map(|&p| map(p)).collect();
        let mut weights = self.nurbs.weights().map(<[f64]>::to_vec);
        if reverses {
            knots = knots.iter().rev().map(|k| -k).collect();
            points.reverse();
            if let Some(w) = &mut weights {
                w.reverse();
            }
        }
        NurbsCurve::new(self.nurbs.degree(), knots, points, weights)
            .map_err(|_| FreeformError::Invalid("spline image"))
            .and_then(Self::new)
    }

    /// The parameter reversed, points unchanged.
    pub fn reversed(&self) -> Result<Self, FreeformError> {
        self.image(|p| p, true)
    }

    /// Certified lower bound of the speed, or a refusal naming where the
    /// derivative could not be kept away from zero.
    fn least_speed(&self) -> Result<f64, FreeformError> {
        let mut least = f64::INFINITY;
        let mut cells = 0;
        for piece in &self.pieces {
            let mut stack = vec![(piece.a, piece.b)];
            while let Some((a, b)) = stack.pop() {
                cells += 1;
                let d = piece.over(Iv::new(a, b))[1];
                // One direction all derivatives have a positive part along
                // is a sharper test than the box's distance from zero.
                let mid = Vec3::new(d[0].mid(), d[1].mid(), d[2].mid());
                let along = mid.normalized().map_or(0.0, |u| {
                    let u = super::ring::point(u);
                    dot(&d, &u).div(norm(&u)).lo()
                });
                let floor = along.max(norm(&d).lo());
                if floor > 0.0 && floor > 0.25 * norm(&d).hi() {
                    least = least.min(floor);
                    continue;
                }
                let m = 0.5 * (a + b);
                if cells >= REGULARITY_CELLS || !(a < m && m < b) {
                    return Err(FreeformError::Irregular { at: [m, 0.0] });
                }
                stack.push((m, b));
                stack.push((a, m));
            }
        }
        if least.is_finite() && least > 0.0 {
            Ok(least)
        } else {
            Err(FreeformError::Irregular {
                at: [self.domain().0, 0.0],
            })
        }
    }

    /// Whether a range visits every point once, certified: any two parts
    /// have disjoint boxes, or adjoin with tangents in one half-space. A
    /// range of a whole period may meet itself at its ends only. `false`
    /// also when the proof exceeds its budget.
    pub fn is_simple(&self, (lo, hi): (f64, f64)) -> bool {
        const PAIRS: usize = 200_000;
        let spans: Vec<(f64, f64)> = self.spans((lo, hi)).iter().map(|s| (s.0, s.1)).collect();
        let ring = self.period().is_some_and(|p| hi - lo >= p * (1.0 - 1e-12));
        let arc = super::arc::Arc::Spline(std::sync::Arc::new(self.clone()));
        let slope = |range: (f64, f64)| {
            let mut out: Option<[Iv; 3]> = None;
            for span in arc.spans(range) {
                let d = arc.over(&span, Iv::new(span.lo, span.hi))[1];
                out = Some(out.map_or(d, |o| core::array::from_fn(|k| o[k].hull(d[k]))));
            }
            out.unwrap_or([Iv::WHOLE; 3])
        };
        // All tangents of the parts within a half-space: no chord closes.
        let one_way = |parts: &[[Iv; 3]]| {
            let sum = parts.iter().fold(Vec3::new(0.0, 0.0, 0.0), |s, d| {
                s + Vec3::new(d[0].mid(), d[1].mid(), d[2].mid())
            });
            let w = super::ring::point(sum);
            parts.iter().all(|d| dot(d, &w).lo() > 0.0)
        };
        let mut stack: Vec<((f64, f64), (f64, f64))> = Vec::new();
        for (i, a) in spans.iter().enumerate() {
            stack.extend(spans[i..].iter().map(|b| (*a, *b)));
        }
        let mut count = stack.len();
        while let Some((a, b)) = stack.pop() {
            let same = a == b;
            let middle = |r: (f64, f64)| 0.5 * (r.0 + r.1);
            if same {
                if one_way(&[slope(a)]) {
                    continue;
                }
                let m = middle(a);
                stack.extend([
                    ((a.0, m), (a.0, m)),
                    ((m, a.1), (m, a.1)),
                    ((a.0, m), (m, a.1)),
                ]);
                count += 3;
            } else {
                let (p, q) = (arc.place(a), arc.place(b));
                if (0..3).any(|k| p[k].meet(q[k]).is_none()) {
                    continue;
                }
                let adjoin = a.1 == b.0 || (ring && a.0 == lo && b.1 == hi);
                if adjoin && one_way(&[slope(a), slope(b)]) {
                    continue;
                }
                let (m, n) = (middle(a), middle(b));
                if !(a.0 < m && m < a.1 && b.0 < n && n < b.1) {
                    return false;
                }
                if a.1 - a.0 >= b.1 - b.0 {
                    stack.extend([((a.0, m), b), ((m, a.1), b)]);
                } else {
                    stack.extend([(a, (b.0, n)), (a, (n, b.1))]);
                }
                count += 2;
            }
            if count > PAIRS {
                return false;
            }
        }
        true
    }

    /// Largest coordinate magnitude of the control points.
    pub fn reach(&self) -> f64 {
        reach(self.nurbs.points())
    }
}

pub(super) fn reach(points: &[Point3]) -> f64 {
    points.iter().fold(0.0, |acc, p| {
        acc.max(p.x.abs()).max(p.y.abs()).max(p.z.abs())
    })
}
