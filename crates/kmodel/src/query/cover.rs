//! Certified covers of the zeros of a function of one parameter, and the
//! trigonometric polynomials the critical-point equations are made of.

use crate::numeric::{ipt, isincos, ispan};
use kcore::interval::Interval;
use kgeom::vec::Vec3;

/// Work cap in cells.
const BUDGET: usize = 20_000;

/// `c0 + c1 cos t + s1 sin t + c2 cos 2t + s2 sin 2t` with enclosed
/// coefficients.
#[derive(Debug, Clone, Copy)]
pub(super) struct Trig(pub [Interval; 5]);

impl Trig {
    /// `o + a cos t + b sin t`.
    pub(super) fn first(o: Interval, a: Interval, b: Interval) -> Trig {
        let z = ipt(0.0);
        Trig([o, a, b, z, z])
    }

    /// `|o + a cos t + b sin t|²` for vectors given by the components `o`,
    /// `a`, `b`.
    pub(super) fn square_norm(parts: &[[Interval; 3]]) -> Trig {
        let mut out = [ipt(0.0); 5];
        let half = ipt(0.5);
        for &[o, a, b] in parts {
            let (aa, bb) = (a.square(), b.square());
            out[0] = out[0] + o.square() + (aa + bb) * half;
            out[1] = out[1] + o * a * ipt(2.0);
            out[2] = out[2] + o * b * ipt(2.0);
            out[3] = out[3] + (aa - bb) * half;
            out[4] = out[4] + a * b;
        }
        Trig(out)
    }

    /// Derivative.
    pub(super) fn deriv(&self) -> Trig {
        let c = &self.0;
        let two = ipt(2.0);
        Trig([ipt(0.0), c[2], -c[1], c[4] * two, -(c[3] * two)])
    }

    /// Enclosure over the angles `(sin t, cos t, sin 2t, cos 2t)`.
    pub(super) fn at(&self, a: &Angles) -> Interval {
        let c = &self.0;
        c[0] + c[1] * a.c1 + c[2] * a.s1 + c[3] * a.c2 + c[4] * a.s2
    }
}

/// Sines and cosines of a parameter cell.
pub(super) struct Angles {
    s1: Interval,
    c1: Interval,
    s2: Interval,
    c2: Interval,
}

impl Angles {
    pub(super) fn of(t: Interval) -> Angles {
        let (s1, c1) = isincos(t);
        let (s2, c2) = isincos(t * ipt(2.0));
        Angles { s1, c1, s2, c2 }
    }
}

/// A cover of a zero set.
#[derive(Debug, Clone, PartialEq)]
pub(super) enum Cover {
    /// The function vanishes identically to rounding.
    All,
    /// Every zero lies within `half` of one of the centres `(t, half)`.
    Cells(Vec<(f64, f64)>),
    /// The zeros could not be enclosed within the budget.
    Unresolved,
}

/// Cover the zeros of `f` on `[t0, t1]`. `f` returns enclosures of the
/// value and the derivative over a cell; `flat` is the magnitude below
/// which the function counts as identically zero, `floor` the half-width at
/// which cells stop splitting.
pub(super) fn cover(
    f: &dyn Fn(Interval) -> (Interval, Interval),
    (t0, t1): (f64, f64),
    start: usize,
    flat: f64,
    floor: f64,
) -> Cover {
    if !(t0.is_finite() && t1.is_finite() && t0 < t1) {
        return Cover::Cells(Vec::new());
    }
    let at = |k: usize| {
        if k == start {
            t1
        } else {
            t0 + (t1 - t0) * (k as f64) / (start as f64)
        }
    };
    let cells: Vec<(f64, f64)> = (0..start).rev().map(|k| (at(k), at(k + 1))).collect();
    if cells.iter().all(|&(a, b)| {
        let v = f(ispan(a, b)).0;
        v.lo() >= -flat && v.hi() <= flat
    }) {
        return Cover::All;
    }
    cover_cells(f, &|_| false, cells, floor)
}

/// Cover the zeros of `f` on the given cells, except where `skip` holds.
pub(super) fn cover_cells(
    f: &dyn Fn(Interval) -> (Interval, Interval),
    skip: &dyn Fn(Interval) -> bool,
    cells: Vec<(f64, f64)>,
    floor: f64,
) -> Cover {
    let mut stack = cells;
    let mut out: Vec<(f64, f64)> = Vec::new();
    let mut work = 0;
    while let Some((a, b)) = stack.pop() {
        work += 1;
        if work > BUDGET {
            return Cover::Unresolved;
        }
        let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
        let (v, d) = f(ispan(a, b));
        if v.lo() > 0.0 || v.hi() < 0.0 || skip(ispan(a, b)) {
            continue;
        }
        let bounded = d.lo().is_finite() && d.hi().is_finite();
        if bounded {
            let centred = f(ipt(m)).0 + d * ispan(-h, h);
            if centred.lo() > 0.0 || centred.hi() < 0.0 {
                continue;
            }
        }
        if h <= floor || m <= a || m >= b {
            out.push((m, h));
            continue;
        }
        if bounded && !d.contains_zero() {
            // One zero at most: narrow the bracket.
            if let Some(cell) = narrow(f, a, b, d.lo() > 0.0, floor) {
                out.push(cell);
            }
            continue;
        }
        stack.push((m, b));
        stack.push((a, m));
    }
    Cover::Cells(out)
}

/// The zero of a monotone function on `[a, b]`, as a cell no wider than
/// `floor` (or than rounding allows).
fn narrow(
    f: &dyn Fn(Interval) -> (Interval, Interval),
    a: f64,
    b: f64,
    rising: bool,
    floor: f64,
) -> Option<(f64, f64)> {
    let below = |v: Interval| if rising { v.hi() < 0.0 } else { v.lo() > 0.0 };
    let above = |v: Interval| if rising { v.lo() > 0.0 } else { v.hi() < 0.0 };
    if above(f(ipt(a)).0) || below(f(ipt(b)).0) {
        return None;
    }
    let (mut lo, mut hi) = (a, b);
    let mut t = 0.5 * (lo + hi);
    for _ in 0..200 {
        let (v, d) = f(ipt(t));
        if below(v) {
            lo = t;
        } else if above(v) {
            hi = t;
        } else {
            // Zero to rounding here: a certified bracket around it.
            let mut grow = 1.0;
            while grow <= 1e9 {
                let (x, y) = ((t - grow * floor).max(lo), (t + grow * floor).min(hi));
                grow *= 8.0;
                if (x <= lo || below(f(ipt(x)).0)) && (y >= hi || above(f(ipt(y)).0)) {
                    return Some((0.5 * (x + y), 0.5 * (y - x)));
                }
            }
            return Some((0.5 * (lo + hi), 0.5 * (hi - lo)));
        }
        if hi - lo <= 2.0 * floor {
            break;
        }
        let step = v.lo().midpoint(v.hi()) / d.lo().midpoint(d.hi());
        let next = t - step;
        // Newton lands close to the zero; stepping just past it brackets
        // the zero from both sides.
        let next = next - step.signum() * 0.9 * floor;
        t = if next > lo && next < hi {
            next
        } else {
            0.5 * (lo + hi)
        };
        if t <= lo || t >= hi {
            break;
        }
    }
    Some((0.5 * (lo + hi), 0.5 * (hi - lo)))
}

/// Components `[o·d, a·d, b·d]` of a conic along a direction, relative to
/// the origin `from`.
pub(super) fn along(o: Vec3, a: Vec3, b: Vec3, from: Vec3, d: Vec3) -> [Interval; 3] {
    use crate::numeric::IVec3;
    let d = IVec3::of(d);
    [
        IVec3::diff(o, from).dot(d),
        IVec3::of(a).dot(d),
        IVec3::of(b).dot(d),
    ]
}
