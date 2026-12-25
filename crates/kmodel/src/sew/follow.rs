//! How far one curve strays from another, whatever their classes.
//!
//! [`follow`] walks along a curve `A` and keeps the nearest parameter `s` on
//! `B`: on every cell `s` is a cubic in the parameter of `A`, inside one
//! analytic piece of `B`, and `|A(t) − B(s(t))|` is bounded for *every* `t`
//! of the cell by interval Taylor forms. The cells join, so the bound proves
//! that `A` stays within it of a connected stretch of `B`, and that stretch
//! of `A`. The values of `s` come from uncertified Newton steps; only the
//! bound decides.

use kgeom::vec::Point3;

use crate::freeform::arc::{Arc, Span};
use crate::ssi::num::{Iv, Jet, Num};

/// Taylor coefficients in the bound.
const TERMS: usize = 8;
/// Cells one walk may take.
const CELLS: usize = 1 << 14;
/// Share of a parameter range within which a parameter is a border.
const ON_BORDER: f64 = 1e-12;

/// A curve to walk on, with the extent of its parameter.
#[derive(Clone, Copy)]
pub(super) struct Track<'a> {
    pub arc: &'a Arc,
    /// Ends of the parameter of a curve that is bounded.
    pub domain: Option<(f64, f64)>,
}

impl Track<'_> {
    fn clamp(&self, s: f64) -> f64 {
        self.domain.map_or(s, |(lo, hi)| s.clamp(lo, hi))
    }

    /// The parameter near `s` of the point nearest `p`.
    pub fn refine(&self, p: Point3, mut s: f64) -> f64 {
        for _ in 0..16 {
            let (q, d) = self.arc.eval_1(s);
            let next = self.clamp(s + (p - q).dot(d) / d.norm_sq());
            let moved = (next - s).abs();
            s = next;
            if moved.is_nan() || moved <= 1e-16 * (1.0 + s.abs()) {
                break;
            }
        }
        s
    }

    /// The borders of analytic pieces strictly between two parameters, from
    /// the first towards the second.
    fn border(&self, from: f64, to: f64) -> Option<f64> {
        let Arc::Spline(_) = self.arc else {
            return None;
        };
        let (lo, hi) = (from.min(to), from.max(to));
        let near = ON_BORDER * (1.0 + lo.abs().max(hi.abs()));
        let spans = self.arc.spans((lo, hi));
        let inner = spans.iter().skip(1).map(|s| s.lo);
        let mut inner = inner.filter(|k| k - lo > near && hi - k > near);
        if from <= to {
            inner.next()
        } else {
            inner.next_back()
        }
    }
}

/// A stretch of `A` on one analytic piece, with the parameters on `B` at
/// its ends.
#[derive(Clone, Copy)]
struct Cell {
    span: Span,
    t: [f64; 2],
    s: [f64; 2],
}

/// Certified bound on the distance of `a` over `range` from `b`, walked from
/// parameter `start` of `b`; `None` when it is not proved to be at most
/// `limit`. Cells are halved until they add less than `aim` to what the
/// curves are apart.
pub(super) fn follow(
    a: &Arc,
    range: (f64, f64),
    b: Track<'_>,
    start: f64,
    (limit, aim): (f64, f64),
) -> Option<f64> {
    let whole = range.1 - range.0;
    let mut worst = 0.0_f64;
    let mut cells = 0;
    let mut at = b.refine(a.eval(range.0), start);
    for span in a.spans(range) {
        // A first division, for steps that Newton's method follows.
        const FIRST: u32 = 8;
        for k in 0..FIRST {
            let mark = |k: u32| {
                if k == FIRST {
                    span.hi
                } else {
                    span.lo + (span.hi - span.lo) * f64::from(k) / f64::from(FIRST)
                }
            };
            let t = [mark(k), mark(k + 1)];
            let (d, e) = (a.eval_1(t[0]).1, b.arc.eval_1(at).1);
            let guess = b.clamp(at + d.dot(e) / e.norm_sq() * (t[1] - t[0]));
            let next = b.refine(a.eval(t[1]), guess);
            let mut stack = vec![Cell {
                span,
                t,
                s: [at, next],
            }];
            at = next;
            while let Some(cell) = stack.pop() {
                cells += 1;
                let [t0, t1] = cell.t;
                let mid = 0.5 * (t0 + t1);
                let here = a.eval(mid).dist(
                    b.arc
                        .eval(b.refine(a.eval(mid), 0.5 * (cell.s[0] + cell.s[1]))),
                );
                if cells > CELLS || here.is_nan() || here > limit {
                    return None;
                }
                let bound = match b.border(cell.s[0], cell.s[1]) {
                    // Not on one piece of `b`: only as a point of it.
                    Some(_) => resting(a, &cell, b),
                    None => running(a, &cell, b).min(resting(a, &cell, b)),
                };
                if bound <= aim + 1.01 * here && bound <= limit {
                    worst = worst.max(bound);
                    continue;
                }
                if !(t0 < mid && mid < t1) || t1 - t0 <= 1e-13 * whole {
                    return None;
                }
                let (t, s) = match b.border(cell.s[0], cell.s[1]) {
                    Some(k) => {
                        let share = (k - cell.s[0]) / (cell.s[1] - cell.s[0]);
                        let on = Track {
                            arc: a,
                            domain: Some((t0, t1)),
                        };
                        let t = on.refine(b.arc.eval(k), t0 + share * (t1 - t0));
                        let near = 1e-13 * whole;
                        if t - t0 <= near || t1 - t <= near {
                            // The border is at an end of the cell.
                            let mut s = cell.s;
                            s[usize::from(t1 - t <= near)] = k;
                            let moved = (s[0] - cell.s[0]).abs() + (s[1] - cell.s[1]).abs();
                            let slack = moved * b.arc.eval_1(k).1.norm() * 1.01;
                            if slack > aim {
                                return None;
                            }
                            worst += slack;
                            stack.push(Cell { s, ..cell });
                            continue;
                        }
                        (t, k)
                    }
                    None => (mid, b.refine(a.eval(mid), 0.5 * (cell.s[0] + cell.s[1]))),
                };
                stack.push(Cell {
                    t: [t, t1],
                    s: [s, cell.s[1]],
                    ..cell
                });
                stack.push(Cell {
                    t: [t0, t],
                    s: [cell.s[0], s],
                    ..cell
                });
            }
        }
    }
    (worst <= limit).then_some(worst)
}

/// Largest distance of a cell of `a` from one point of `b`.
fn resting(a: &Arc, cell: &Cell, b: Track<'_>) -> f64 {
    let q = b.arc.eval(0.5 * (cell.s[0] + cell.s[1])).to_array();
    let p = a.over(&cell.span, Iv::new(cell.t[0], cell.t[1]))[0];
    let square = (0..3).fold(Iv::ZERO, |sum, k| sum + (p[k] - Iv::pt(q[k])).sqr());
    upper(Num::sqrt(square))
}

fn upper(x: Iv) -> f64 {
    let hi = x.hi();
    if hi.is_nan() { f64::INFINITY } else { hi }
}

/// Largest distance of a cell of `a` from the point of `b` running with it.
fn running(a: &Arc, cell: &Cell, b: Track<'_>) -> f64 {
    let [t0, t1] = cell.t;
    let [s0, s1] = cell.s;
    let mid = 0.5 * (t0 + t1);
    if s0 == s1 || !(t0 < mid && mid < t1) {
        return f64::INFINITY;
    }
    // The cubic with these values at `x = −1, −1/3, 1/3, 1`.
    let inner = |share: f64| {
        let p = a.eval(t0 + share * (t1 - t0));
        b.refine(p, s0 + share * (s1 - s0))
    };
    let (m, r) = (0.5 * (s0 + s1), 0.5 * (s1 - s0));
    // Offsets from the chord; differences of nearby numbers.
    let bend = |share: f64| (inner(share) - m) - r * (2.0 * share - 1.0);
    let (p, q) = (bend(1.0 / 3.0), bend(2.0 / 3.0));
    // `(1 − x²)(c + d x)`: 8/9 (c ∓ d/3) at the inner nodes.
    let c = (p + q) * (9.0 / 16.0);
    let d = (q - p) * (27.0 / 16.0);
    // Monotone, so on `[s0, s1]`: the derivative is `r` and a part of at
    // most `2|c| + 2|d|`.
    let steady = 2.01 * (c.abs() + d.abs()) < r.abs();
    if !steady {
        return f64::INFINITY;
    }
    let spans = b.arc.spans((s0.min(s1), s0.max(s1)));
    let Some(span) = spans.iter().find(|k| k.lo <= m && m <= k.hi) else {
        return f64::INFINITY;
    };
    // Rounding may leave a sliver of the stretch beyond the piece; there the
    // piece runs on, away from the curve by no more than twice its speed.
    let beyond = (span.lo - s0.min(s1)).max(s0.max(s1) - span.hi).max(0.0);
    let far = if beyond > 0.0 {
        2.1 * beyond * b.arc.speed((span.lo, span.hi))
    } else {
        0.0
    };
    let e = m + r.abs();
    let half = Iv::pt(e) - Iv::pt(m);
    if half.lo() <= 0.0 {
        return f64::INFINITY;
    }
    let gap = |x: Iv| -> [Jet<Iv, TERMS>; 3] {
        let x = Jet::<Iv, TERMS>::var(x);
        let wave = (Jet::cst(Iv::pt(1.0)) - x * x) * x.mul_s(Iv::pt(d)).add_s(Iv::pt(c));
        let y = (x.mul_s(Iv::pt(r)) + wave).mul_s(Iv::pt(1.0).div(half));
        let on = b.arc.about(span, m, e, y);
        let off = a.about(&cell.span, mid, t1, x);
        core::array::from_fn(|k| on[k] - off[k])
    };
    let low = (Iv::pt(t0) - Iv::pt(mid)).div(Iv::pt(t1) - Iv::pt(mid));
    let low = low.lo().min(-1.0);
    let (centre, all) = (gap(Iv::ZERO), gap(Iv::new(low, 1.0)));
    // Powers of `|low|` exceed one by rounding alone.
    let slack = Iv::pt(low).sqr().sqr().sqr();
    let bound = (0..3).fold(Iv::ZERO, |total, k| {
        let sum = (0..TERMS).fold(Iv::ZERO, |sum, i| {
            let c = if i + 1 == TERMS { &all } else { &centre };
            sum + Iv::pt(c[k].c[i].mag())
        });
        total + (sum * slack).sqr()
    });
    upper(Num::sqrt(bound)) + far
}
