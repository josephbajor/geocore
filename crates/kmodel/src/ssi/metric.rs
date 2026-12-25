//! Certified metric bounds of an arc of an intersection curve: how far it
//! strays from any surface, how close it comes to a point, how far it
//! reaches, how far it bends, and how far an angle turns along it.
//!
//! Every bound is a bound on the curve that [`Prepared::eval`] computes, at
//! every parameter of the arc. The parameter interval is cut into cells and
//! interval Taylor jets ([`Prepared::enclose`]) of the quantity are formed
//! at each cell's middle (low orders, rounding level) and over the whole
//! cell (the top order, the remainder), so a quantity that vanishes along
//! the arc is bounded at rounding level by a few dozen cells instead of the
//! width of a naive enclosure.

use kgeom::vec::{Point3, Vec3};

use super::curve::{Domain, Prepared, SsiCurve};
use super::fiber::{Quad, sub_c};
use super::num::{Iv, JV, Jet, Num, jcross, jdot, jvec};
use crate::brep::BrepSurface;

/// Orders of the Taylor form of a distance: seven at the cell middle and the
/// remainder.
const ORDER: usize = 8;
/// Largest remainder accepted in a distance bound, whatever the arc's size.
const LARGEST_GOAL: f64 = 1.0e-11;
/// Cells any one bound may use.
const BUDGET: usize = 20_000;
/// Intervals of the point sampling that starts a distance bound.
const SAMPLES: u32 = 64;
/// Starting cells of a sweep over a whole arc.
const CELLS: u32 = 8;

/// A parametric curve these bounds can follow: evaluated in floating point
/// and enclosed, with its derivatives, in interval arithmetic.
pub trait Trace {
    /// Whether the curve is defined at `t`.
    fn admits(&self, t: f64) -> bool;
    /// Position at `t`.
    fn point(&self, t: f64) -> Point3;
    /// Enclosure over a cell of the position (as [`Trace::point`] computes
    /// it) and of its Taylor coefficients up to order `N − 1`.
    fn jets<const N: usize>(&self, t: Iv) -> JV<Iv, N>;
    /// Box enclosing the curve over a cell.
    fn cell(&self, t: Iv) -> [Iv; 3] {
        let (over, m) = (self.jets::<2>(t), Iv::pt(t.mid()));
        let at = self.jets::<1>(m);
        [0, 1, 2].map(|i| {
            let direct = over[i].c[0];
            let centred = at[i].c[0] + over[i].c[1] * (t - m);
            direct.meet(centred).unwrap_or(direct)
        })
    }
}

impl Trace for Prepared {
    fn admits(&self, t: f64) -> bool {
        in_domain(self.curve(), t)
    }

    fn point(&self, t: f64) -> Point3 {
        self.eval(t)
    }

    fn jets<const N: usize>(&self, t: Iv) -> JV<Iv, N> {
        self.enclose::<N>(t)
    }

    fn cell(&self, t: Iv) -> [Iv; 3] {
        self.cell_box(t)
    }
}

/// A shared or boxed curve is followed as the curve it holds.
macro_rules! trace_through {
    ($($pointer:ty),*) => {$(
        impl<C: Trace> Trace for $pointer {
            fn admits(&self, t: f64) -> bool {
                (**self).admits(t)
            }

            fn point(&self, t: f64) -> Point3 {
                (**self).point(t)
            }

            fn jets<const N: usize>(&self, t: Iv) -> JV<Iv, N> {
                (**self).jets(t)
            }

            fn cell(&self, t: Iv) -> [Iv; 3] {
                (**self).cell(t)
            }
        }
    )*};
}
trace_through!(Box<C>, std::rc::Rc<C>);

/// The `count` starting cells of `[t0, t1]`, last first; `None` for an interval
/// that is not finite and increasing or leaves an open domain.
fn cells(c: &impl Trace, (t0, t1): (f64, f64), count: u32) -> Option<Vec<(f64, f64)>> {
    if !(t0.is_finite() && t1.is_finite() && t0 <= t1 && c.admits(t0) && c.admits(t1)) {
        return None;
    }
    let at = |i: u32| {
        if i == count {
            t1
        } else {
            t0 + (t1 - t0) * (f64::from(i) / f64::from(count))
        }
    };
    Some((0..count).rev().map(|i| (at(i), at(i + 1))).collect())
}

fn in_domain(c: &SsiCurve, t: f64) -> bool {
    match c.domain {
        Domain::Periodic { .. } => true,
        Domain::Open { lo, hi } => lo < t && t < hi,
    }
}

/// Sweep the cells of an arc: `visit` accepts a cell (`Some(true)`), asks
/// for its halves (`Some(false)`) or gives up (`None`).
fn sweep(
    prep: &impl Trace,
    range: (f64, f64),
    count: u32,
    mut visit: impl FnMut(f64, f64) -> Option<bool>,
) -> Option<()> {
    let mut stack = cells(prep, range, count)?;
    let mut budget = BUDGET;
    while let Some((a, b)) = stack.pop() {
        budget = budget.checked_sub(1)?;
        if visit(a, b)? {
            continue;
        }
        let m = 0.5 * (a + b);
        if !(a < m && m < b) {
            return None;
        }
        stack.push((m, b));
        stack.push((a, m));
    }
    Some(())
}

/// Certified upper bound on the largest distance from the arc over `range`
/// to `surface`; `None` when no finite bound could be formed (an arc
/// touching the axis or apex where the distance is not smooth).
///
/// The bound exceeds the true largest distance by at most a quarter of it
/// plus `1e-11` of the arc's own size (`1e-9` at most) and the rounding of
/// its coordinates, so it settles any incidence at modelling tolerance wherever
/// the arc is placed.
pub fn surface_distance(prep: &Prepared, range: (f64, f64), surface: &BrepSurface) -> Option<f64> {
    let quad = Quad::of(surface);
    let middle = prep.eval(0.5 * (range.0 + range.1));
    let size = extent_about(prep, range, middle)?.max(1.0);
    let goal = (1.0e-13 * size).min(LARGEST_GOAL);
    // The largest distance is at least this; cells are cut until their
    // bounds are close to it.
    let least = (0..=SAMPLES)
        .map(|k| {
            let s = f64::from(k) / f64::from(SAMPLES);
            let t = range.0 + (range.1 - range.0) * s;
            quad.dist_iv(prep.eval(t.clamp(range.0, range.1)).to_array())
                .mig()
        })
        .fold(0.0, f64::max);
    let mut worst = 0.0_f64;
    sweep(prep, range, CELLS, |a, b| {
        let m = 0.5 * (a + b);
        // Half width, rounded up.
        let h = (b - m).max(m - a).next_up();
        let over: Jet<Iv, ORDER> = quad.dist(&prep.enclose::<ORDER>(Iv::new(a, b)));
        let remainder = over.c[ORDER - 1].mag() * h.powi(ORDER as i32 - 1);
        if !(remainder.is_finite() && remainder <= goal) {
            return Some(false);
        }
        let at: Jet<Iv, ORDER> = quad.dist(&prep.enclose::<ORDER>(Iv::pt(m)));
        // Σ |c_k| h^k by Horner, plus the remainder.
        let mut series = 0.0;
        for coefficient in at.c[..ORDER - 1].iter().rev() {
            series = series * h + coefficient.mag();
        }
        let bound = (series + remainder) * (1.0 + 32.0 * f64::EPSILON);
        // Halving a cell removes everything but the rounding of the distance
        // itself.
        if bound > 1.25 * least + 100.0 * goal + 4.0 * at.v().width() {
            return Some(false);
        }
        worst = worst.max(bound);
        Some(true)
    })?;
    worst.is_finite().then_some(worst)
}

/// Certified upper bound on the distance from `point` to the curve at `t`.
pub fn point_distance(prep: &Prepared, t: f64, point: Point3) -> Option<f64> {
    if !(t.is_finite() && in_domain(prep.curve(), t)) {
        return None;
    }
    let x = sub_c(&prep.enclose::<1>(Iv::pt(t)), point.to_array());
    let d = jdot(&x, &x).sqrt().v().hi();
    d.is_finite().then_some(d)
}

/// Certified lower bound on the distance from `point` to the arc, within
/// a tenth of the true distance; `None` when the arc passes through the
/// point or no bound resolves.
pub fn least_distance(prep: &impl Trace, range: (f64, f64), point: Point3) -> Option<f64> {
    let mut least = f64::INFINITY;
    sweep(prep, range, CELLS, |a, b| {
        let x = prep.cell(Iv::new(a, b));
        let p = point.to_array();
        let square = (0..3)
            .map(|i| (x[i] - Iv::pt(p[i])).sqr())
            .fold(Iv::pt(0.0), |acc, v| acc + v);
        let d = square.sqrt();
        if d.lo() > 0.0 && (d.hi() <= 1.1 * d.lo() || d.lo() >= least) {
            least = least.min(d.lo());
            return Some(true);
        }
        Some(false)
    })?;
    (least > 0.0 && least.is_finite()).then_some(least)
}

/// Certified upper bound on the distance of the arc's points from the
/// world origin.
pub fn extent(prep: &impl Trace, range: (f64, f64)) -> Option<f64> {
    extent_about(prep, range, Vec3::default())
}

/// Certified upper bound on the distance of the arc's points from `centre`.
pub fn extent_about(prep: &impl Trace, range: (f64, f64), centre: Point3) -> Option<f64> {
    let c = centre.to_array();
    // The bound, and the largest value seen at a cell middle.
    let (mut most, mut seen) = (0.0_f64, 0.0_f64);
    sweep(prep, range, CELLS, |a, b| {
        let x = prep.cell(Iv::new(a, b));
        let reach = (0..3)
            .map(|i| (x[i] - Iv::pt(c[i])).sqr())
            .fold(Iv::pt(0.0), |acc, v| acc + v)
            .sqrt()
            .hi();
        // Any finite bound serves; only an unresolved cell is cut.
        seen = seen.max((prep.point(0.5 * (a + b)) - centre).norm());
        if reach.is_finite() && reach <= 2.0 * seen.max(1.0) {
            most = most.max(reach);
            return Some(true);
        }
        Some(false)
    })?;
    Some(most)
}

/// Certified upper bound on `|dP/dt|` over the arc.
pub fn speed(prep: &Prepared, range: (f64, f64)) -> Option<f64> {
    // The bound, and the largest value seen at a cell middle.
    let (mut most, mut seen) = (0.0_f64, 0.0_f64);
    sweep(prep, range, CELLS, |a, b| {
        let v = velocity(prep, a, b);
        seen = seen.max(prep.derivs(0.5 * (a + b), 1).d[1].norm());
        if v.is_finite() && v <= 2.0 * seen.max(f64::MIN_POSITIVE) {
            most = most.max(v);
            return Some(true);
        }
        Some(false)
    })?;
    Some(most)
}

fn velocity(prep: &Prepared, a: f64, b: f64) -> f64 {
    let x = prep.enclose::<2>(Iv::new(a, b));
    let d = [x[0].c[1], x[1].c[1], x[2].c[1]];
    d.iter()
        .map(|v| v.sqr())
        .fold(Iv::pt(0.0), |acc, v| acc + v)
        .sqrt()
        .hi()
}

/// An angle that varies along a curve: the longitude about an axis, or the
/// angle around a torus's tube.
#[derive(Debug, Clone, Copy)]
pub enum Angle {
    /// `atan2((P − o)·y, (P − o)·x)`.
    Longitude {
        /// Point on the axis.
        o: Vec3,
        /// Unit direction of angle zero.
        x: Vec3,
        /// Unit direction of angle `π/2`.
        y: Vec3,
    },
    /// `atan2((P − o)·z, ρ − major)`, `ρ` the distance from the axis
    /// `(o, z)`.
    Tube {
        /// Point on the axis.
        o: Vec3,
        /// Unit axis.
        z: Vec3,
        /// Spine radius.
        major: f64,
    },
}

impl Angle {
    fn at(&self, p: Vec3) -> f64 {
        match *self {
            Angle::Longitude { o, x, y } => {
                let q = p - o;
                kcore::math::atan2(q.dot(y), q.dot(x))
            }
            Angle::Tube { o, z, major } => {
                let q = p - o;
                let h = q.dot(z);
                kcore::math::atan2(h, (q - z * h).norm() - major)
            }
        }
    }

    /// Upper bound of the angle's rate of change over a cell.
    fn rate(&self, p: &JV<Iv, 2>) -> f64 {
        let ratio = |cross: Iv, square: Iv| cross.div(square).mag();
        match *self {
            Angle::Longitude { o, x, y } => {
                let q = sub_c(p, o.to_array());
                let (a, b) = (jdot(&q, &jvec(x.to_array())), jdot(&q, &jvec(y.to_array())));
                ratio(
                    a.c[0] * b.c[1] - b.c[0] * a.c[1],
                    a.c[0].sqr() + b.c[0].sqr(),
                )
            }
            Angle::Tube { o, z, major } => {
                let q = sub_c(p, o.to_array());
                let axis: JV<Iv, 2> = jvec(z.to_array());
                let h = jdot(&q, &axis);
                let around = jcross(&q, &axis);
                let w = jdot(&around, &around)
                    .sqrt()
                    .add_s(<Iv as Num>::cst(-major));
                ratio(
                    w.c[0] * h.c[1] - h.c[0] * w.c[1],
                    w.c[0].sqr() + h.c[0].sqr(),
                )
            }
        }
    }
}

/// Signed change of `angle` along the arc from `range.0` to `range.1`, and a
/// certified bound on its total variation.
///
/// Every cell's variation is certified below a radian before its two ends'
/// principal angles are compared, so no revolution can be missed. `None`
/// when the arc meets the axis (or spine) within rounding.
pub fn turning(prep: &impl Trace, range: (f64, f64), angle: Angle) -> Option<(f64, f64)> {
    let (mut change, mut variation) = (0.0, 0.0);
    let mut last = angle.at(prep.point(range.0));
    sweep(prep, range, 1, |a, b| {
        let bound = angle.rate(&prep.jets::<2>(Iv::new(a, b))) * (b - a);
        if bound.is_nan() || bound > 1.0 {
            return Some(false);
        }
        let next = angle.at(prep.point(b));
        let step = next - last;
        let tau = core::f64::consts::TAU;
        change += step - tau * (step / tau).round();
        variation += bound;
        last = next;
        Some(true)
    })?;
    Some((change, variation))
}

/// Certified bounds of how far a short arc bends away from its chord.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bend {
    /// Largest distance of a point of the chord from the arc.
    pub deviation: f64,
    /// Total curvature `∫ |P' × P''| / |P'|² dt`: no two tangents of the arc
    /// differ by more.
    pub turning: f64,
}

/// Certified upper bounds of the bend of the arc over `range`, each at most
/// about a tenth, or its `slack` (deviation, turning), above what the
/// curve's derivatives give; `None` when no bound resolves in a few hundred
/// cells.
///
/// With `h` the length of the interval and `d` the unit vector along the
/// chord, the part `F` of `P(t) − P(t0)` across `d` vanishes at both ends,
/// so each component of it, and hence `|F|`, is at most
/// `h²/8 · max |P'' × d|`. The component along `d` runs continuously over
/// the chord's length, so every chord point has an arc point straight across
/// from it, `|F|` away. Unlike `h²/8 · max |P''|` the bound does not see how
/// unevenly the parameter runs along the curve. An arc whose ends coincide
/// within rounding has no chord direction and gets that weaker bound.
pub fn bend(prep: &Prepared, range: (f64, f64), slack: (f64, f64)) -> Option<Bend> {
    cells(prep, range, 1)?;
    let (p, q) = (
        prep.enclose::<1>(Iv::pt(range.0)),
        prep.enclose::<1>(Iv::pt(range.1)),
    );
    let chord = [0, 1, 2].map(|i| q[i].v() - p[i].v());
    let length = norm(&chord);
    let directed = length.is_finite() && length.lo() > 0.0;
    let along = Vec3::from_array(chord.map(Iv::mid)) / length.mid();
    let h = (range.1 - range.0).next_up();
    let scale = 0.125 * h * h;
    let (mut across, mut seen, mut turning) = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut visits = 0;
    sweep(prep, range, 1, |a, b| {
        visits += 1;
        if visits > SHORT {
            return None;
        }
        let (bow, rate) = bending(prep, a, b, directed.then_some(&chord));
        let bow = if directed { bow.div(length) } else { bow }.mag();
        let rate = rate.mag();
        let at = prep.derivs(0.5 * (a + b), 2).d;
        seen = seen.max(if directed {
            at[2].cross(along).norm()
        } else {
            at[2].norm()
        });
        let sampled = at[1].cross(at[2]).norm() / at[1].norm_sq();
        let close = |bound: f64, value: f64, slack: f64| {
            bound.is_finite() && (bound <= 1.1 * value || bound - value <= slack)
        };
        if !(close(bow, seen, slack.0 / scale) && close(rate, sampled, slack.1 / h)) {
            return Some(false);
        }
        across = across.max(bow);
        turning += rate * (b - a);
        Some(true)
    })?;
    let guard = 1.0 + 1024.0 * f64::EPSILON;
    Some(Bend {
        deviation: scale * across * guard,
        turning: turning * guard,
    })
}

/// Cells the bend of one short arc may use.
const SHORT: usize = 512;

/// Enclosures over a cell of `|P'' × chord|` (`|P''|` without a chord) and
/// of `|P' × P''| / |P'|²`.
///
/// The products are expanded about the cell's middle, with the slopes
/// `P''' × chord` and `P' × P'''` enclosed over the whole cell. Expanding
/// the products and not their factors keeps the common part of `P'` and
/// `P''` out of the width: it is large wherever the parameter runs unevenly,
/// as towards the asymptotes of a hyperbola.
fn bending(prep: &Prepared, a: f64, b: f64, chord: Option<&[Iv; 3]>) -> (Iv, Iv) {
    let m = 0.5 * (a + b);
    let at = prep.enclose::<3>(Iv::pt(m));
    let over = prep.enclose::<4>(Iv::new(a, b));
    let s = Iv::new(a, b) - Iv::pt(m);
    let expand = |value: [Iv; 3], slope: [Iv; 3]| [0, 1, 2].map(|i| value[i] + slope[i] * s);
    let (first, second) = (at.map(|x| x.c[1]), at.map(|x| Iv::pt(2.0) * x.c[2]));
    let third = over.map(|x| Iv::pt(6.0) * x.c[3]);
    let across = match chord {
        Some(chord) => expand(cross(&second, chord), cross(&third, chord)),
        None => expand(second, third),
    };
    let form = expand(first, over.map(|x| Iv::pt(2.0) * x.c[2]));
    let velocity = [0, 1, 2].map(|i| form[i].meet(over[i].c[1]).unwrap_or(form[i]));
    let turn = expand(cross(&first, &second), cross(&velocity, &third));
    let square = velocity.iter().fold(Iv::pt(0.0), |sum, v| sum + v.sqr());
    (norm(&across), norm(&turn).div(square))
}

fn norm(v: &[Iv; 3]) -> Iv {
    v.iter().fold(Iv::pt(0.0), |sum, v| sum + v.sqr()).sqrt()
}

fn cross(a: &[Iv; 3], b: &[Iv; 3]) -> [Iv; 3] {
    [(1, 2), (2, 0), (0, 1)].map(|(i, j)| a[i] * b[j] - a[j] * b[i])
}

impl SsiCurve {
    /// Whether the arc over `range` (one full period for a closed curve at
    /// most) passes twice through one of the curve's tangency nodes, where
    /// it crosses itself.
    pub fn crosses_itself(&self, range: (f64, f64)) -> bool {
        let passes = self.node_passes();
        let inside = |t: f64| match self.domain {
            Domain::Periodic { period } => {
                super::curve::wrap(t, range.0 - SAME_PARAMETER, period) <= range.1 + SAME_PARAMETER
            }
            Domain::Open { .. } => (range.0..=range.1).contains(&t),
        };
        passes.iter().any(|pair| inside(pair[0]) && inside(pair[1]))
    }

    /// The two parameters at which the curve passes each node it visits
    /// twice.
    fn node_passes(&self) -> Vec<[f64; 2]> {
        use super::curve::{Branch, asin};
        use core::f64::consts::{PI, TAU};
        match self.branch {
            Branch::Root { nodes, .. } if nodes.n % 2 == 1 => nodes
                .list()
                .iter()
                .map(|&u| [self.t_of(u), self.t_of(u + TAU)])
                .collect(),
            Branch::Loop { u0, u1, nodes } => {
                let (m, h) = (0.5 * (u0 + u1), 0.5 * (u1 - u0));
                nodes
                    .list()
                    .iter()
                    .map(|&u| {
                        let turned = u + TAU * ((m - u) / TAU).round();
                        let theta = asin((turned - m) / h);
                        [self.t_of(theta), self.t_of(PI - theta)]
                    })
                    .collect()
            }
            Branch::Root { .. } | Branch::Graph { .. } => Vec::new(),
        }
    }
}

/// Parameter slack within which an arc end counts as standing on a node.
const SAME_PARAMETER: f64 = 1.0e-9;
