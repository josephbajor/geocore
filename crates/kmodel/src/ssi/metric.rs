//! Certified metric bounds of an arc of an intersection curve: how far it
//! strays from any surface, how close it comes to a point, how far it
//! reaches, and how far an angle turns along it.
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
/// Cells any one bound may use.
const BUDGET: usize = 20_000;
/// Intervals of the point sampling that starts a distance bound.
const SAMPLES: u32 = 64;
/// Starting cells of a sweep over a whole arc.
const CELLS: u32 = 8;

/// The `count` starting cells of `[t0, t1]`, last first; `None` for an interval
/// that is not finite and increasing or leaves an open domain.
fn cells(c: &SsiCurve, (t0, t1): (f64, f64), count: u32) -> Option<Vec<(f64, f64)>> {
    if !(t0.is_finite() && t1.is_finite() && t0 <= t1 && in_domain(c, t0) && in_domain(c, t1)) {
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
    prep: &Prepared,
    range: (f64, f64),
    count: u32,
    mut visit: impl FnMut(f64, f64) -> Option<bool>,
) -> Option<()> {
    let mut stack = cells(prep.curve(), range, count)?;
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
/// plus about `1e-11` of the arc's extent, so it settles any incidence at
/// modelling tolerance.
pub fn surface_distance(prep: &Prepared, range: (f64, f64), surface: &BrepSurface) -> Option<f64> {
    let quad = Quad::of(surface);
    let scale = extent(prep, range)?.max(1.0);
    let goal = 1.0e-13 * scale;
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
        if bound > 1.25 * least + 100.0 * goal {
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
pub fn least_distance(prep: &Prepared, range: (f64, f64), point: Point3) -> Option<f64> {
    let mut least = f64::INFINITY;
    sweep(prep, range, CELLS, |a, b| {
        let x = prep.cell_box(Iv::new(a, b));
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
pub fn extent(prep: &Prepared, range: (f64, f64)) -> Option<f64> {
    // The bound, and the largest value seen at a cell middle.
    let (mut most, mut seen) = (0.0_f64, 0.0_f64);
    sweep(prep, range, CELLS, |a, b| {
        let x = prep.cell_box(Iv::new(a, b));
        let reach = x
            .iter()
            .map(|v| v.sqr())
            .fold(Iv::pt(0.0), |acc, v| acc + v)
            .sqrt()
            .hi();
        // Any finite bound serves; only an unresolved cell is cut.
        seen = seen.max(prep.eval(0.5 * (a + b)).norm());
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
pub fn turning(prep: &Prepared, range: (f64, f64), angle: Angle) -> Option<(f64, f64)> {
    let (mut change, mut variation) = (0.0, 0.0);
    let mut last = angle.at(prep.eval(range.0));
    sweep(prep, range, 1, |a, b| {
        let bound = angle.rate(&prep.enclose::<2>(Iv::new(a, b))) * (b - a);
        if bound.is_nan() || bound > 1.0 {
            return Some(false);
        }
        let next = angle.at(prep.eval(b));
        let step = next - last;
        let tau = core::f64::consts::TAU;
        change += step - tau * (step / tau).round();
        variation += bound;
        last = next;
        Some(true)
    })?;
    Some((change, variation))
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
