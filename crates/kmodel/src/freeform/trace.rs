//! The path of an edge on a spline surface, with a certified distance.
//!
//! An edge curve `C` over a parameter range is followed on a surface `S` by
//! panels: on each, both surface parameters are polynomials `q` of degree 5
//! in the edge parameter, inside one patch, and `|S(q(t)) − C(t)|` is
//! bounded for *every* `t` of the panel by interval Taylor forms. The panels
//! join continuously, so a trace proves that the whole edge lies within
//! [`Trace::deviation`] of the surface along one connected path, and it is
//! the boundary of the face in the parameter plane that measures integrate
//! over.
//!
//! The nodes of `q` come from uncertified Newton steps; only the bound
//! decides.

use kgeom::vec::{Point3, Vec3};

use super::arc::{Arc, Span};
use super::bern::{H, ORDER, basis, powers};
use super::curve::SplineCurve;
use super::invert::on_surface;
use super::ring::norm;
use super::surface::Patch;
use super::{FreeformError, SplineSurface};
use crate::ssi::num::{Iv, Jet, Num};

/// Degree of a panel.
pub const DEGREE: usize = 5;

/// Taylor coefficients in the incidence bound.
const TAYLOR: usize = 10;

/// Panels one trace may have.
const PANELS: usize = 20_000;

/// Chebyshev–Lobatto nodes on `[0, 1]`.
const NODES: [f64; 6] = [
    0.0,
    0.095_491_502_812_526_27,
    0.345_491_502_812_526_3,
    0.654_508_497_187_473_7,
    0.904_508_497_187_473_7,
    1.0,
];

/// Distance to a patch border, relative to the domain, that counts as on it.
const ON_CUT: f64 = 1e-12;

/// One polynomial piece of a trace.
#[derive(Debug, Clone, PartialEq)]
pub struct Panel {
    /// Edge parameter at the start.
    pub a: f64,
    /// Edge parameter at the end.
    pub b: f64,
    /// Column and row of the patch.
    pub cell: [usize; 2],
    /// Bernstein coefficients of `u` and `v` in the local parameter.
    pub q: [[f64; DEGREE + 1]; 2],
    /// Whole periods between `q` and the continuous lifted path.
    pub turns: [f64; 2],
    /// Pole `(axis, high side)` at the start and at the end: the parameter
    /// around the pole jumps there.
    pub poles: [Option<(usize, bool)>; 2],
    /// Certified bound of `|S(q(t)) − C(t)|`.
    pub deviation: f64,
}

/// A certified path of an edge on a surface.
#[derive(Debug, Clone, PartialEq)]
pub struct Trace {
    /// Panels in edge order.
    pub panels: Vec<Panel>,
    /// Certified bound of the distance over the whole range.
    pub deviation: f64,
}

impl Panel {
    /// The surface parameters at a local parameter in `[0, 1]`.
    pub fn at<const N: usize>(&self, s: Jet<Iv, N>) -> [Jet<Iv, N>; 2] {
        let b = basis(DEGREE, s)[0];
        self.combine(&b)
    }

    fn combine<const N: usize>(&self, b: &[Jet<Iv, N>; ORDER]) -> [Jet<Iv, N>; 2] {
        self.q
            .map(|q| (0..=DEGREE).fold(Jet::cst(Iv::ZERO), |acc, i| acc + b[i].mul_s(Iv::pt(q[i]))))
    }

    /// Power coefficients of `u` and `v` in `x`, where the edge parameter is
    /// `m + (e − m) x`.
    fn powers(&self, m: f64, e: f64) -> [[Iv; DEGREE + 1]; 2] {
        let whole = Iv::pt(self.b) - Iv::pt(self.a);
        let local = |t: f64| (Iv::pt(t) - Iv::pt(self.a)).div(whole);
        let c: [H; ORDER] = core::array::from_fn(|i| {
            let get = |k: usize| self.q[k].get(i).map_or(Iv::ZERO, |&x| Iv::pt(x));
            [get(0), get(1), Iv::ZERO, Iv::ZERO]
        });
        let p = powers(&c, DEGREE, local(m), local(e));
        [0, 1].map(|k| core::array::from_fn(|i| p[i][k]))
    }

    /// Range of each surface parameter: the hull of the coefficients.
    pub fn hull(&self) -> [(f64, f64); 2] {
        self.q.map(|q| {
            q.iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &x| {
                    (lo.min(x), hi.max(x))
                })
        })
    }

    /// Parameters at the start or end.
    pub fn end(&self, last: bool) -> [f64; 2] {
        self.q.map(|q| q[if last { DEGREE } else { 0 }])
    }
}

/// Follow `arc` over `range` on `surface`.
///
/// Panels are refined until they deviate no more than `aim` beyond what the
/// edge itself is off the surface; a panel that cannot reach that is still
/// accepted below `tol`. An edge certified farther than `tol` from the
/// surface somewhere is [`FreeformError::Apart`].
pub fn trace(
    surface: &SplineSurface,
    arc: &Arc,
    range: (f64, f64),
    tol: f64,
    aim: f64,
) -> Result<Trace, FreeformError> {
    trace_as(surface, arc, range, (tol, aim), true)
}

/// [`trace`], or the same path with a deviation that is only sampled, for
/// integrals that are estimated anyway, at a small part of the cost.
pub(super) fn trace_as(
    surface: &SplineSurface,
    arc: &Arc,
    range: (f64, f64),
    (tol, aim): (f64, f64),
    certified: bool,
) -> Result<Trace, FreeformError> {
    if !(range.0 < range.1 && range.1 - range.0 < f64::INFINITY && tol > 0.0) {
        return Err(FreeformError::Invalid("trace range"));
    }
    let walker = Walker {
        surface,
        arc,
        tol,
        aim: aim.min(tol).max(4e-13 * surface.reach().max(1.0)),
        width: surface.domain().map(|d| d.1 - d.0),
        least: 1e-11 * (range.1 - range.0),
        certified,
    };
    let mut panels: Vec<Panel> = Vec::new();
    let mut state = None;
    for (span, poles) in walker.legs(range) {
        if poles[0].is_some() {
            state = None;
        }
        state = walker.leg(&span, poles, state, &mut panels)?;
    }
    let deviation = panels.iter().fold(0.0, |d: f64, p| d.max(p.deviation));
    Ok(Trace { panels, deviation })
}

/// Follow a whole spline curve.
pub fn trace_curve(
    surface: &SplineSurface,
    curve: &SplineCurve,
    tol: f64,
    aim: f64,
) -> Result<Trace, FreeformError> {
    let arc = Arc::Spline(std::sync::Arc::new(curve.clone()));
    trace(surface, &arc, curve.domain(), tol, aim)
}

type Pole = Option<(usize, bool)>;

/// Where the path stands: in-domain parameters and whole turns.
#[derive(Debug, Clone, Copy)]
struct State {
    uv: [f64; 2],
    turns: [f64; 2],
}

struct Walker<'a> {
    surface: &'a SplineSurface,
    arc: &'a Arc,
    tol: f64,
    aim: f64,
    width: [f64; 2],
    least: f64,
    certified: bool,
}

enum Step {
    Panel(Box<Panel>, State),
    /// The path leaves the patch at this edge parameter, where the
    /// coordinate has exactly this value.
    Cut(f64, usize, f64),
    Halve,
}

impl Walker<'_> {
    /// Analytic spans of the range, split where the edge meets a pole.
    fn legs(&self, range: (f64, f64)) -> Vec<(Span, [Pole; 2])> {
        let poles: Vec<(Point3, (usize, bool))> = (0..2)
            .flat_map(|axis| {
                let [low, high] = self.surface.poles(axis);
                [
                    low.map(|p| (p, (axis, false))),
                    high.map(|p| (p, (axis, true))),
                ]
            })
            .flatten()
            .collect();
        let at = |t: f64| {
            let p = self.arc.eval(t);
            poles
                .iter()
                .find(|(q, _)| (*q - p).norm() <= self.tol)
                .map(|(_, side)| *side)
        };
        let mut out = Vec::new();
        for span in self.arc.spans(range) {
            let mut stops = vec![span.lo];
            for (q, _) in &poles {
                stops.extend(self.nearest_stops(&span, *q));
            }
            stops.push(span.hi);
            stops.sort_by(f64::total_cmp);
            stops.dedup_by(|b, a| *b - *a <= self.least);
            if let Some(last) = stops.last_mut() {
                *last = span.hi;
            }
            for pair in stops.windows(2) {
                let part = Span {
                    lo: pair[0],
                    hi: pair[1],
                    ..span
                };
                out.push((part, [at(pair[0]), at(pair[1])]));
            }
        }
        out
    }

    /// Interior parameters where the edge passes within tolerance of `q`.
    fn nearest_stops(&self, span: &Span, q: Point3) -> Vec<f64> {
        const SAMPLES: usize = 64;
        let slope = |t: f64| {
            let (p, d) = self.arc.eval_1(t);
            (p - q).dot(d)
        };
        let step = (span.hi - span.lo) / SAMPLES as f64;
        let mut out = Vec::new();
        for k in 0..SAMPLES {
            let (mut a, mut b) = (span.lo + step * k as f64, span.lo + step * (k + 1) as f64);
            if !(slope(a) <= 0.0 && slope(b) > 0.0) {
                continue;
            }
            for _ in 0..60 {
                let mid = 0.5 * (a + b);
                if slope(mid) <= 0.0 { a = mid } else { b = mid }
            }
            let inside = a - span.lo > self.least && span.hi - a > self.least;
            if inside && (self.arc.eval(a) - q).norm() <= self.tol {
                out.push(a);
            }
        }
        out
    }

    fn leg(
        &self,
        span: &Span,
        poles: [Pole; 2],
        mut state: Option<State>,
        panels: &mut Vec<Panel>,
    ) -> Result<Option<State>, FreeformError> {
        let mut a = span.lo;
        let mut h = span.hi - span.lo;
        let mut fixed: Option<(f64, usize, f64)> = None;
        let mut steps = 0;
        while a < span.hi {
            steps += 1;
            if steps > 4 * PANELS || panels.len() >= PANELS {
                return Err(FreeformError::Limit("edge trace"));
            }
            let start_pole = if a == span.lo { poles[0] } else { None };
            if state.is_none() && start_pole.is_none() {
                state = Some(self.start(a)?);
            }
            let mut b = if span.hi - a <= 1.25 * h {
                span.hi
            } else {
                a + h
            };
            let fix = fixed.take().filter(|f| f.0 <= b);
            if let Some((t, ..)) = fix {
                b = t;
            }
            let end_pole = if b == span.hi { poles[1] } else { None };
            let step = self.attempt(
                span,
                (a, b),
                [start_pole, end_pole],
                state,
                fix.map(|f| (f.1, f.2)),
            )?;
            match step {
                Step::Panel(panel, next) => {
                    // A short panel ends at a border, not for want of accuracy.
                    h = (1.5 * (b - a)).max(2.0 * self.least);
                    panels.push(*panel);
                    state = Some(next);
                    a = b;
                }
                Step::Cut(t, axis, value) => {
                    if t - a <= self.least {
                        // Already on the border: say so and look again.
                        match &mut state {
                            Some(state) if state.uv[axis] != value => state.uv[axis] = value,
                            _ => h = 0.5 * (b - a),
                        }
                    } else {
                        fixed = Some((t, axis, value));
                    }
                }
                Step::Halve => h = 0.5 * (b - a),
            }
            if h < self.least {
                let p = self.arc.eval(a);
                return Err(FreeformError::Ambiguous {
                    what: "edge on a spline surface",
                    near: Some(p),
                });
            }
        }
        Ok(state.filter(|_| poles[1].is_none()))
    }

    /// The one place of the surface at the edge point.
    fn start(&self, t: f64) -> Result<State, FreeformError> {
        let p = self.arc.eval(t);
        let feet = on_surface(self.surface, p, self.tol)?;
        match feet[..] {
            [foot] => Ok(State {
                uv: foot.uv,
                turns: [0.0; 2],
            }),
            [] => Err(FreeformError::Apart {
                distance: self.away(p),
            }),
            _ => Err(FreeformError::Ambiguous {
                what: "edge on a surface that meets itself",
                near: Some(p),
            }),
        }
    }

    fn away(&self, p: Point3) -> f64 {
        super::invert::distance(self.surface, p, 0.01 * self.tol).map_or(self.tol, |d| d.lo())
    }

    /// Newton steps to the nearest point; the coordinates may run past the
    /// ends of a closed direction.
    fn nearest(&self, p: Point3, mut uv: [f64; 2]) -> ([f64; 2], f64) {
        let domain = self.surface.domain();
        let closed = [0, 1].map(|k| self.surface.period(k).is_some());
        for _ in 0..12 {
            let d = self.surface.eval_derivs(uv, 2);
            let r = d.p - p;
            let mut g = [r.dot(d.du), r.dot(d.dv)];
            let first = [d.du.dot(d.du), d.du.dot(d.dv), d.dv.dot(d.dv)];
            let mut h = [
                first[0] + r.dot(d.duu),
                first[1] + r.dot(d.duv),
                first[2] + r.dot(d.dvv),
            ];
            if h[0] * h[2] - h[1] * h[1] <= 1e-3 * first[0] * first[2] {
                h = first;
            }
            for k in 0..2 {
                let blocked = !closed[k]
                    && ((uv[k] <= domain[k].0 && g[k] > 0.0)
                        || (uv[k] >= domain[k].1 && g[k] < 0.0));
                if blocked {
                    (g[k], h[1], h[2 * k]) = (0.0, 0.0, 1.0);
                }
            }
            let step = solve(h, g);
            let mut moved = 0.0_f64;
            for k in 0..2 {
                let mut next = uv[k] - step[k].clamp(-0.25 * self.width[k], 0.25 * self.width[k]);
                if !closed[k] {
                    next = next.clamp(domain[k].0, domain[k].1);
                }
                moved = moved.max((next - uv[k]).abs() / self.width[k]);
                uv[k] = next;
            }
            if moved < 1e-15 {
                break;
            }
        }
        (uv, (self.surface.eval(uv) - p).norm())
    }

    /// From parameters at `s` to those at `t`.
    fn follow(&self, s: f64, uv: [f64; 2], t: f64) -> ([f64; 2], f64) {
        let d = self.surface.eval_derivs(uv, 1);
        let c: Vec3 = self.arc.eval_1(s).1 * (t - s);
        let first = [d.du.dot(d.du), d.du.dot(d.dv), d.dv.dot(d.dv)];
        let step = solve(first, [c.dot(d.du), c.dot(d.dv)]);
        let guess: [f64; 2] = core::array::from_fn(|k| {
            uv[k] + step[k].clamp(-0.25 * self.width[k], 0.25 * self.width[k])
        });
        self.nearest(self.arc.eval(t), guess)
    }

    fn attempt(
        &self,
        span: &Span,
        (a, b): (f64, f64),
        poles: [Pole; 2],
        state: Option<State>,
        fix: Option<(usize, f64)>,
    ) -> Result<Step, FreeformError> {
        let ts = NODES.map(|s| if s == 1.0 { b } else { a + (b - a) * s });
        let mut x = [[0.0; 2]; 6];
        let mut residual = [0.0; 6];
        let mut turns = [0.0; 2];
        let last = if poles[1].is_some() { 4 } else { 5 };
        let first = usize::from(poles[0].is_some());
        let from = if let Some(state) = state {
            x[0] = state.uv;
            residual[0] = (self.surface.eval(state.uv) - self.arc.eval(a)).norm();
            turns = state.turns;
            0
        } else {
            let feet = on_surface(self.surface, self.arc.eval(ts[3]), self.tol)?;
            match feet[..] {
                [foot] if foot.pole.is_none() => x[3] = foot.uv,
                [] => {
                    return Err(FreeformError::Apart {
                        distance: self.away(self.arc.eval(ts[3])),
                    });
                }
                _ => return Ok(Step::Halve),
            }
            for i in (first..3).rev() {
                (x[i], residual[i]) = self.follow(ts[i + 1], x[i + 1], ts[i]);
            }
            3
        };
        for i in from + 1..=last {
            (x[i], residual[i]) = self.follow(ts[i - 1], x[i - 1], ts[i]);
        }
        if let Some(i) = (0..6).find(|&i| residual[i] > self.tol) {
            let p = self.arc.eval(ts[i]);
            return if on_surface(self.surface, p, self.tol)?.is_empty() {
                Err(FreeformError::Apart {
                    distance: self.away(p),
                })
            } else {
                Ok(Step::Halve)
            };
        }
        for (pole, i) in [(poles[0], 0), (poles[1], 5)] {
            if let Some(side) = pole {
                self.extend_to_pole(&mut x, i, side);
            }
        }
        let mut cell = [0; 2];
        for k in 0..2 {
            cell[k] = match self.strip(&mut x, &mut turns, k, fix) {
                Ok(cell) => cell,
                Err((i, value)) => {
                    // On the pole's own direction and next to a pole the
                    // crossing is found from the regular side.
                    if i == 0 || (poles[0].is_some() && i <= 1) {
                        return Ok(Step::Halve);
                    }
                    let t = self.crossing((ts[i - 1], x[i - 1]), ts[i], k, value);
                    let value = self.in_domain(k, value);
                    return Ok(if state.is_none() && t - a <= self.least {
                        Step::Halve
                    } else {
                        Step::Cut(t, k, value)
                    });
                }
            };
        }
        let mut panel = Panel {
            a,
            b,
            cell,
            q: [0, 1].map(|k| coefficients(x.map(|x| x[k]))),
            turns,
            poles,
            deviation: f64::INFINITY,
        };
        for k in 0..2 {
            // A constant coordinate is exactly constant.
            let (lo, hi) = panel.hull()[k];
            if hi - lo <= ON_CUT * self.width[k] {
                let value = panel.q[k][0];
                panel.q[k] = [value; DEGREE + 1];
            }
        }
        let worst = residual.iter().fold(0.0_f64, |m, r| m.max(*r));
        let small = b - a <= 1e-4 * (span.hi - span.lo);
        let target = if small {
            self.tol
        } else {
            (1.5 * worst + self.aim).min(self.tol)
        };
        // Do not try to prove what sampling already refutes.
        let sampled = NODES.windows(2).fold(worst, |most, pair| {
            let s = 0.5 * (pair[0] + pair[1]);
            let uv = panel.at(Jet::<Iv, 2>::cst(Iv::pt(s))).map(|x| x.c[0].mid());
            most.max((self.surface.eval(uv) - self.arc.eval(a + (b - a) * s)).norm())
        });
        if sampled <= target {
            panel.deviation = if self.certified {
                self.deviation(span, &panel, target)
            } else {
                sampled
            };
        }
        if panel.deviation <= target {
            let end = State {
                uv: panel.end(true),
                turns,
            };
            return Ok(Step::Panel(Box::new(panel), end));
        }
        Ok(Step::Halve)
    }

    /// Parameters at a pole: its own coordinate is the side of the domain,
    /// the one around it continues the polynomial of the other nodes.
    fn extend_to_pole(&self, x: &mut [[f64; 2]; 6], i: usize, (axis, high): (usize, bool)) {
        let bounds = self.surface.domain()[axis];
        // The pole side is never at a closed direction, so no turns.
        x[i][axis] = if high { bounds.1 } else { bounds.0 };
        let around = 1 - axis;
        let known: Vec<usize> = (1..5)
            .chain([5 - i])
            .filter(|&j| j != i && x[j][around].is_finite())
            .collect();
        x[i][around] = known.iter().fold(0.0, |acc, &j| {
            let w = known.iter().filter(|&&k| k != j).fold(1.0, |w, &k| {
                w * (NODES[i] - NODES[k]) / (NODES[j] - NODES[k])
            });
            acc + w * x[j][around]
        });
    }

    /// The strip of patches the nodes run in along direction `k`; the first
    /// node beyond it and the border crossed otherwise. Shifts the nodes by
    /// whole periods so that the strip is in the domain.
    fn strip(
        &self,
        x: &mut [[f64; 2]; 6],
        turns: &mut [f64; 2],
        k: usize,
        fix: Option<(usize, f64)>,
    ) -> Result<usize, (usize, f64)> {
        let eps = ON_CUT * self.width[k];
        let (lo, hi) = self.surface.domain()[k];
        let cuts = &self.surface.cuts()[k];
        let near = |v: f64| cuts.iter().copied().find(|c| (v - c).abs() <= eps);
        if let Some(c) = near(x[0][k]) {
            x[0][k] = c;
        }
        if let Some(period) = self.surface.period(k) {
            // Which way does the path leave the seam?
            let away = x[1..]
                .iter()
                .map(|x| x[k])
                .find(|v| (v - x[0][k]).abs() > eps);
            let turn = match away {
                Some(v) if x[0][k] >= hi && v > hi => 1.0,
                Some(v) if x[0][k] <= lo && v < lo => -1.0,
                _ => 0.0,
            };
            if turn != 0.0 {
                let start = if turn > 0.0 { lo } else { hi };
                for node in x.iter_mut() {
                    node[k] -= turn * period;
                }
                x[0][k] = start;
                turns[k] += turn;
            }
        }
        if let Some((_, value)) = fix.filter(|f| f.0 == k) {
            x[5][k] = value;
        }
        let start = x[0][k];
        let cell = if let Some(c) = near(start) {
            let j = cuts.partition_point(|x| *x < c);
            let away = x[1..]
                .iter()
                .map(|x| x[k])
                .find(|v| (v - start).abs() > eps);
            match away {
                Some(v) if v < start => j.saturating_sub(1),
                Some(_) => j.min(cuts.len() - 2),
                None => j.min(cuts.len() - 2),
            }
        } else {
            self.surface.cell_at(k, start)
        };
        for (i, node) in x.iter().enumerate() {
            for border in [cuts[cell], cuts[cell + 1]] {
                let beyond = if border == cuts[cell] {
                    border - node[k]
                } else {
                    node[k] - border
                };
                if beyond > eps {
                    return Err((i, border));
                }
            }
        }
        for border in [cuts[cell], cuts[cell + 1]] {
            if (x[5][k] - border).abs() <= eps {
                x[5][k] = border;
            }
        }
        Ok(cell)
    }

    fn in_domain(&self, k: usize, value: f64) -> f64 {
        let (lo, hi) = self.surface.domain()[k];
        value.clamp(lo, hi)
    }

    /// Edge parameter in `(from.0, to]` where coordinate `k` is `value`.
    fn crossing(&self, from: (f64, [f64; 2]), to: f64, k: usize, value: f64) -> f64 {
        let (mut a, mut uv) = from;
        let side = |x: f64| x - value;
        let start = side(uv[k]);
        let mut b = to;
        let mut guess = 0.5 * (a + b);
        for _ in 0..90 {
            let (next, _) = self.follow(a, uv, guess);
            let y = side(next[k]);
            if y.abs() <= 1e-15 * self.width[k] {
                return guess;
            }
            if (y > 0.0) == (start > 0.0) && start != 0.0 {
                (a, uv) = (guess, next);
            } else {
                b = guess;
            }
            if b - a <= 1e-15 * a.abs().max(b.abs()) {
                break;
            }
            // Newton in the edge parameter, kept inside the bracket.
            let slope = self.slope(guess, next)[k];
            let newton = guess - y / slope;
            guess = if a < newton && newton < b {
                newton
            } else {
                0.5 * (a + b)
            };
        }
        0.5 * (a + b)
    }

    /// Rates of the surface parameters along the edge.
    fn slope(&self, t: f64, uv: [f64; 2]) -> [f64; 2] {
        let d = self.surface.eval_derivs(uv, 1);
        let c = self.arc.eval_1(t).1;
        solve(
            [d.du.dot(d.du), d.du.dot(d.dv), d.dv.dot(d.dv)],
            [c.dot(d.du), c.dot(d.dv)],
        )
    }

    /// Certified bound of `|S(q(t)) − C(t)|` over the panel, from cells
    /// that are halved while they exceed `target`; infinite when a cell
    /// budget does not suffice.
    fn deviation(&self, span: &Span, panel: &Panel, target: f64) -> f64 {
        const CELLS: usize = 64;
        let patch = &self.surface.patches()[self.surface.patch_index(panel.cell)];
        let mut bound = 0.0_f64;
        let mut cells = 0;
        let mut stack = vec![(panel.a, panel.b)];
        while let Some((a, b)) = stack.pop() {
            cells += 1;
            let here = self.cell_deviation(patch, span, panel, (a, b));
            let m = 0.5 * (a + b);
            if here <= target {
                bound = bound.max(here);
            } else if cells + stack.len() < CELLS && a < m && m < b {
                stack.push((m, b));
                stack.push((a, m));
            } else {
                return f64::INFINITY;
            }
        }
        // Outside its rectangle the patch polynomial is not the surface.
        let mut outside = 0.0_f64;
        for (k, (lo, hi)) in panel.hull().into_iter().enumerate() {
            outside = outside.max((patch.a[k] - lo).max(hi - patch.b[k]).max(0.0) / self.width[k]);
        }
        if outside > 2.0 * ON_CUT {
            // The hull of the coefficients is wider than the path.
            outside = self.excess(panel, patch.a, patch.b);
        }
        if outside > 0.0 {
            if outside > 1e-9 {
                return f64::INFINITY;
            }
            let d = patch.over(patch.domain(), false).d;
            let speed = norm(&d[0]).hi() * self.width[0] + norm(&d[1]).hi() * self.width[1];
            // Twice: the derivative may grow slightly past the border.
            bound += 2.0 * speed * outside;
        }
        if bound.is_nan() { f64::INFINITY } else { bound }
    }

    /// The bound over the edge parameters `[a, b]`: a Taylor polynomial
    /// about the middle with the last coefficient enclosed over the cell.
    fn cell_deviation(&self, patch: &Patch, span: &Span, panel: &Panel, (a, b): (f64, f64)) -> f64 {
        let middle = 0.5 * (a + b);
        // The middle is rounded: the start is not exactly at −1.
        let low = (Iv::pt(a) - Iv::pt(middle))
            .div(Iv::pt(b) - Iv::pt(middle))
            .lo();
        if !(low > -1.0 - 1e-3 && low < 0.0) {
            return f64::INFINITY;
        }
        let q = panel.powers(middle, b);
        // A rectangle around the path as centre and corner.
        let m = q.map(|c| c[0].mid());
        let e: [f64; 2] = core::array::from_fn(|k| {
            let half: f64 = q[k][1..].iter().map(|c| c.mag()).sum();
            let constant = panel.q[k].iter().all(|x| *x == panel.q[k][0]);
            if constant { m[k] } else { m[k] + half }
        });
        let gap = |x: Iv| -> [Jet<Iv, TAYLOR>; 3] {
            let x = Jet::var(x);
            let uv = core::array::from_fn(|k| {
                let half = Iv::pt(e[k]) - Iv::pt(m[k]);
                if e[k] == m[k] {
                    return Jet::cst(Iv::ZERO);
                }
                let mut c = q[k];
                c[0] = c[0] - Iv::pt(m[k]);
                (0..DEGREE)
                    .rev()
                    .fold(Jet::cst(c[DEGREE].div(half)), |acc, i| {
                        (acc * x).add_s(c[i].div(half))
                    })
            });
            let on = patch.about(m, e, uv);
            let off = self.arc.about(span, middle, b, x);
            core::array::from_fn(|k| on[k] - off[k])
        };
        let (centre, whole) = (gap(Iv::ZERO), gap(Iv::new(low, 1.0)));
        let bound: [Iv; 3] = core::array::from_fn(|k| {
            let mut sum = Iv::ZERO;
            for i in 0..TAYLOR {
                let c = if i + 1 == TAYLOR { &whole } else { &centre };
                sum = sum + Iv::pt(c[k].c[i].mag());
            }
            // Powers of `|low|` exceed one by rounding alone.
            let slack = Iv::pt(low.min(-1.0)).sqr().sqr().sqr().sqr();
            Iv::pt((sum * slack).hi())
        });
        let bound = norm(&bound).hi();
        if bound.is_nan() { f64::INFINITY } else { bound }
    }

    /// How far the path itself leaves the rectangle, relative to the domain.
    fn excess(&self, panel: &Panel, a: [f64; 2], b: [f64; 2]) -> f64 {
        const CELLS: usize = 32;
        // About the start of the path: the basis over a cell is wide, and
        // multiplied with the coordinate itself that width would not cancel.
        let base = panel.q.map(|q| q[0]);
        let shifted: [[Iv; DEGREE + 1]; 2] =
            core::array::from_fn(|k| panel.q[k].map(|q| Iv::pt(q) - Iv::pt(base[k])));
        let at = |s: Jet<Iv, 3>| -> [Jet<Iv, 3>; 2] {
            let b = basis(DEGREE, s)[0];
            shifted.map(|q| (0..=DEGREE).fold(Jet::cst(Iv::ZERO), |sum, i| sum + b[i].mul_s(q[i])))
        };
        let mut most = 0.0_f64;
        for i in 0..CELLS {
            let s = Iv::new(i as f64 / CELLS as f64, (i + 1) as f64 / CELLS as f64);
            let mid = at(Jet::var(Iv::pt(s.mid())));
            let all = at(Jet::var(s));
            let h = Iv::new(-0.5, 0.5).scale(1.0 / CELLS as f64);
            for k in 0..2 {
                let x = Iv::pt(base[k]) + mid[k].c[0] + mid[k].c[1] * h + all[k].c[2] * h.sqr();
                most = most.max((a[k] - x.lo()).max(x.hi() - b[k]).max(0.0) / self.width[k]);
            }
        }
        most
    }
}

/// Solve the symmetric system `[h0 h1; h1 h2] x = g`; zero when singular.
fn solve(h: [f64; 3], g: [f64; 2]) -> [f64; 2] {
    let det = h[0] * h[2] - h[1] * h[1];
    if det.is_nan() || det <= 0.0 {
        return [0.0; 2];
    }
    [
        (g[0] * h[2] - g[1] * h[1]) / det,
        (g[1] * h[0] - g[0] * h[1]) / det,
    ]
}

/// Bernstein coefficients of the interpolant at [`NODES`]; the end values
/// are kept exactly.
fn coefficients(y: [f64; 6]) -> [f64; DEGREE + 1] {
    let bernstein = |s: f64| basis(DEGREE, Iv::pt(s))[0].map(Iv::mid);
    let mut m = [[0.0; 5]; 4];
    for (i, row) in m.iter_mut().enumerate() {
        let b = bernstein(NODES[i + 1]);
        row[..4].copy_from_slice(&b[1..5]);
        row[4] = y[i + 1] - b[0] * y[0] - b[5] * y[5];
    }
    // The matrix is diagonally strong; no pivoting is needed.
    for i in 0..4 {
        for j in i + 1..4 {
            let f = m[j][i] / m[i][i];
            let row = m[i];
            for (x, y) in m[j].iter_mut().zip(row).skip(i) {
                *x -= f * y;
            }
        }
    }
    let mut out = [y[0], 0.0, 0.0, 0.0, 0.0, y[5]];
    for i in (0..4).rev() {
        let known: f64 = (i + 1..4).map(|k| m[i][k] * out[k + 1]).sum();
        out[i + 1] = (m[i][4] - known) / m[i][i];
    }
    out
}
