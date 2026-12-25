//! Certified queries on intersection curves: parameter of a point,
//! membership, meetings of an arc with a surface or with another curve,
//! extreme points and tight bounding boxes.
//!
//! Every search runs a certified isolation over parameter cells: interval
//! jets of the curve ([`Prepared::enclose`]) give enclosures of a scalar
//! function and its derivative over each cell; a cell is discarded when the
//! function certainly clears the band, holds exactly one simple root when
//! the function is monotone with a certified sign change, and is bisected
//! otherwise. Roots are refined in floating point inside their certified
//! cell. A cell that stays unresolved at the resolution floor is a
//! tangential (double) meeting and is refused as ambiguous.

use kgeom::aabb::Aabb3;
use kgeom::vec::{Point3, Vec3};

use super::SsiError;
use super::curve::{Domain, Prepared, SsiCurve, wrap};
use super::fiber::Quad;
use super::num::{Iv, JV, Jet};
use super::section::preimages;
use crate::brep::BrepSurface;
use crate::numeric::{EPS_OFF, EPS_ON, Mag, mag};

/// A certified simple meeting of an arc with a surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Meeting {
    /// Refined parameter.
    pub t: f64,
    /// Certified enclosure of the meeting parameter.
    pub enclosure: (f64, f64),
    /// Position at `t`.
    pub point: Point3,
}

/// A scalar function of the curve point, as jets (value and derivative).
pub(crate) type ScalarFn<'a> = &'a dyn Fn(&JV<Iv, 3>) -> Jet<Iv, 3>;
/// The same in floating point.
pub(crate) type ScalarFnF<'a> = &'a dyn Fn(&JV<f64, 3>) -> Jet<f64, 3>;

/// Zeros of `h(t)` on `[t0, t1]`, where `h` is either `f(P(t))` (`deriv`
/// false) or its `t`-derivative (`deriv` true). Cells whose value clears
/// `band` are discarded. Unresolved cells at the floor are refused unless
/// `keep_crit`, in which case their midpoints are reported.
#[allow(clippy::too_many_arguments)]
pub(crate) fn arc_zeros(
    prep: &Prepared,
    t0: f64,
    t1: f64,
    f: ScalarFn<'_>,
    ff: ScalarFnF<'_>,
    deriv: bool,
    band: f64,
    keep_crit: bool,
) -> Result<Vec<(f64, f64, f64)>, SsiError> {
    if !(t0.is_finite() && t1.is_finite() && t0 < t1) {
        return Err(SsiError::OutOfDomain);
    }
    let h = |t: Iv| -> (Iv, Iv) {
        let j = f(&prep.enclose::<3>(t));
        if deriv {
            (j.c[1], j.c[2] * Iv::pt(2.0))
        } else {
            (j.c[0], j.c[1])
        }
    };
    let hf = |t: f64| -> f64 {
        let j = ff(&prep.point_t::<f64, 3>(Jet::var(t)));
        if deriv { j.c[1] } else { j.c[0] }
    };
    let n0 = 32;
    let mut stack: Vec<(f64, f64)> = (0..n0)
        .rev()
        .map(|i| {
            (
                t0 + (t1 - t0) * f64::from(i) / f64::from(n0),
                t0 + (t1 - t0) * f64::from(i + 1) / f64::from(n0),
            )
        })
        .collect();
    let floor = ((t1 - t0) * 1e-12).max(1e-13);
    let mut out = Vec::new();
    let mut budget = 200_000usize;
    while let Some((a, b)) = stack.pop() {
        budget = budget
            .checked_sub(1)
            .ok_or(SsiError::Limit("arc isolation budget"))?;
        let cell = Iv::new(a, b);
        let m = 0.5 * (a + b);
        let (vm, _) = h(Iv::pt(m));
        let (vc, dc) = h(cell);
        let mv = vm + dc * (cell - Iv::pt(m));
        let val = vc.meet(mv).unwrap_or(mv);
        if val.mig() > band && !val.has_zero() {
            continue;
        }
        if !dc.has_zero() {
            let (fa, _) = h(Iv::pt(a));
            let (fb, _) = h(Iv::pt(b));
            let sa = sgn(fa);
            let sb = sgn(fb);
            if let (Some(x), Some(y)) = (sa, sb) {
                if x != y {
                    let t = bisect(&hf, a, b);
                    out.push((a, b, t));
                }
                continue;
            }
        }
        if b - a <= floor {
            if keep_crit {
                out.push((a, b, m));
                continue;
            }
            return Err(SsiError::Ambiguous {
                what: "tangential meeting along the curve",
                near: Some(prep.eval(m)),
            });
        }
        stack.push((m, b));
        stack.push((a, m));
    }
    // Merge adjacent critical reports.
    out.dedup_by(|x, y| (x.0 - y.1).abs() <= floor && keep_crit);
    Ok(out)
}

fn sgn(x: Iv) -> Option<bool> {
    if x.lo() > 0.0 {
        Some(true)
    } else if x.hi() < 0.0 {
        Some(false)
    } else {
        None
    }
}

fn bisect(h: &dyn Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let (mut lo, mut hi) = (a, b);
    let flo = h(lo);
    for _ in 0..200 {
        let m = 0.5 * (lo + hi);
        if m <= lo || m >= hi {
            break;
        }
        let fm = h(m);
        if fm == 0.0 {
            return m;
        }
        if (fm < 0.0) == (flo < 0.0) {
            lo = m;
        } else {
            hi = m;
        }
    }
    0.5 * (lo + hi)
}

/// All meetings of the arc `[t0, t1]` with a surface: certified simple
/// crossings (refusing tangential contact as ambiguous).
pub fn meet_surface(
    c: &SsiCurve,
    t0: f64,
    t1: f64,
    s: &BrepSurface,
) -> Result<Vec<Meeting>, SsiError> {
    let q = Quad::of(s);
    let prep = c.prepare();
    let f = |x: &JV<Iv, 3>| q.dist(x);
    let ff = |x: &JV<f64, 3>| q.dist(x);
    let roots = arc_zeros(&prep, t0, t1, &f, &ff, false, EPS_OFF, false)?;
    Ok(roots
        .into_iter()
        .map(|(a, b, t)| Meeting {
            t,
            enclosure: (a, b),
            point: prep.eval(t),
        })
        .collect())
}

/// Meetings of two curves that lie on a common surface, as parameter
/// pairs `(t on c1, t on c2)` inside both arcs.
pub fn meet_curves(
    c1: &SsiCurve,
    arc1: (f64, f64),
    c2: &SsiCurve,
    arc2: (f64, f64),
) -> Result<Vec<(f64, f64)>, SsiError> {
    let (a1, b1) = (Quad::of(&c1.host), Quad::of(&c1.cutter));
    let (a2, b2) = (Quad::of(&c2.host), Quad::of(&c2.cutter));
    let same = |x: &Quad, y: &Quad| x == y;
    let other = if same(&a2, &a1) || same(&a2, &b1) {
        c2.cutter
    } else if same(&b2, &a1) || same(&b2, &b1) {
        c2.host
    } else {
        return Err(SsiError::NotSupported {
            pair: (a1.class(), a2.class()),
            reason: "curves without a shared carrier surface",
        });
    };
    let oq = Quad::of(&other);
    if same(&oq, &a1) || same(&oq, &b1) {
        return Err(SsiError::Coincident);
    }
    let ms = meet_surface(c1, arc1.0, arc1.1, &other)?;
    let mut out = Vec::new();
    for m in ms {
        match locate(c2, m.point) {
            Ok(t2) => {
                let t2 = into_arc(c2, t2, arc2);
                if let Some(t2) = t2 {
                    out.push((m.t, t2));
                }
            }
            Err(SsiError::OutOfDomain) => {}
            Err(e) => return Err(e),
        }
    }
    Ok(out)
}

/// Move a parameter into an arc by whole periods; `None` when outside.
fn into_arc(c: &SsiCurve, t: f64, arc: (f64, f64)) -> Option<f64> {
    let t = match c.domain {
        Domain::Periodic { period } => wrap(t, arc.0, period),
        Domain::Open { .. } => t,
    };
    (t >= arc.0 && t <= arc.1).then_some(t)
}

/// Parameter of the curve point nearest `p`, when `p` lies on the curve
/// within [`EPS_OFF`]; [`SsiError::OutOfDomain`] when it certainly does not
/// lie on this component.
pub fn param_of(c: &SsiCurve, p: Point3) -> Result<f64, SsiError> {
    locate(c, p)
}

fn locate(c: &SsiCurve, p: Point3) -> Result<f64, SsiError> {
    match nearest(&c.prepare(), p) {
        Some((t, d)) if d <= EPS_OFF => Ok(t),
        _ => Err(SsiError::OutOfDomain),
    }
}

/// Parameter of the nearest point of the curve to `p` that the host chart
/// and Newton refinement find, and its distance: the true nearest point for
/// `p` near the curve, some critical point of the distance otherwise.
/// `None` when an open curve has no candidate at `p`'s chart angle.
pub fn nearest(prep: &Prepared, p: Point3) -> Option<(f64, f64)> {
    let c = prep.curve();
    let (u, _) = c.fibers.chart(p);
    let mut best: Option<(f64, f64)> = None;
    // A cone ruling `s D(u)` with `s < 0` lies at chart angle `u + π`; open
    // graphs live on a sub-interval of the angle that may straddle the
    // chart's cut, so neighbouring turns are tried too.
    let mut us = vec![u];
    if c.fibers.is_cone() {
        us.push(u + core::f64::consts::PI);
    }
    let mut cands: Vec<f64> = Vec::new();
    for u in us {
        for z in preimages(c, u) {
            for k in [-1.0, 0.0, 1.0] {
                cands.push(c.t_of(z + k * core::f64::consts::TAU));
            }
        }
    }
    // Near a turning point the host angle is ill-conditioned along the
    // curve; also try the turning points and the period's samples.
    if let Domain::Periodic { period } = c.domain {
        for k in 0..16 {
            cands.push(period * f64::from(k) / 16.0);
        }
    }
    for t in cands {
        let t = normalize_t(c, t);
        let Some(t) = t else { continue };
        let t = newton(prep, p, t);
        let d = (prep.eval(t) - p).norm();
        if best.is_none_or(|(_, bd)| d < bd) {
            best = Some((t, d));
        }
    }
    best
}

fn normalize_t(c: &SsiCurve, t: f64) -> Option<f64> {
    match c.domain {
        Domain::Periodic { period } => Some(wrap(t, 0.0, period)),
        Domain::Open { lo, hi } => (t > lo && t < hi).then_some(t),
    }
}

fn newton(prep: &Prepared, p: Point3, t: f64) -> f64 {
    let t = refine(prep, p, t);
    match prep.curve().domain {
        Domain::Periodic { period } => wrap(t, 0.0, period),
        Domain::Open { .. } => t,
    }
}

/// The critical point of the distance to `p` reached by Newton steps from
/// parameter `t`, without reduction by the period.
pub fn refine(prep: &Prepared, p: Point3, mut t: f64) -> f64 {
    let c = prep.curve();
    for _ in 0..40 {
        let d = prep.derivs(t, 2);
        let r = d.d[0] - p;
        let g = r.dot(d.d[1]);
        let h = d.d[1].norm_sq() + r.dot(d.d[2]);
        if h <= 0.0 || !h.is_finite() {
            break;
        }
        let step = (g / h).clamp(-0.5, 0.5);
        let nt = t - step;
        let nt = match c.domain {
            Domain::Open { lo, hi } => nt.clamp(lo + 1e-12 * (hi - lo), hi - 1e-12 * (hi - lo)),
            Domain::Periodic { .. } => nt,
        };
        if (nt - t).abs() <= 1e-15 * (1.0 + t.abs()) {
            t = nt;
            break;
        }
        t = nt;
    }
    t
}

/// Certified three-way membership of a point on the component.
///
/// `Off` is certified when the point is farther than [`EPS_OFF`] from
/// either carrier surface, or when the nearest point of this component
/// (found through the host chart and Newton refinement) is farther than
/// [`EPS_OFF`] — the latter search is complete for points near the host
/// away from its axis.
pub fn contains(c: &SsiCurve, p: Point3) -> Mag {
    let (h, k) = (Quad::of(&c.host), Quad::of(&c.cutter));
    let dh = h.dist_iv(p.to_array()).abs();
    let dk = k.dist_iv(p.to_array()).abs();
    if dh.lo() > EPS_OFF || dk.lo() > EPS_OFF {
        return Mag::Off;
    }
    match locate(c, p) {
        Ok(t) => {
            let x = c.prepare().enclose::<1>(Iv::pt(t));
            let d = ((x[0].v() - Iv::pt(p.x)).sqr()
                + (x[1].v() - Iv::pt(p.y)).sqr()
                + (x[2].v() - Iv::pt(p.z)).sqr())
            .sqrt_iv();
            mag(d.to_interval())
        }
        Err(SsiError::OutOfDomain) => {
            if dh.hi() <= EPS_ON && dk.hi() <= EPS_ON {
                // On both surfaces but not on this component: another one.
                Mag::Off
            } else {
                Mag::Ambiguous
            }
        }
        Err(_) => Mag::Ambiguous,
    }
}

impl Iv {
    fn sqrt_iv(self) -> Iv {
        <Iv as super::num::Num>::sqrt(self)
    }
}

/// Parameters of the extreme points of `d · P(t)` on the arc (critical
/// points and the arc ends), and the minimizing / maximizing parameters.
pub fn extremes(c: &SsiCurve, t0: f64, t1: f64, d: Vec3) -> Result<(f64, f64), SsiError> {
    let prep = c.prepare();
    let dj = [Jet::f(d.x), Jet::f(d.y), Jet::f(d.z)];
    let djf = [Jet::f(d.x), Jet::f(d.y), Jet::f(d.z)];
    let f = |x: &JV<Iv, 3>| super::num::jdot(x, &dj);
    let ff = |x: &JV<f64, 3>| super::num::jdot(x, &djf);
    let crit = arc_zeros(&prep, t0, t1, &f, &ff, true, 0.0, true)?;
    let mut ts = vec![t0, t1];
    ts.extend(crit.iter().map(|x| x.2));
    let val = |t: f64| prep.eval(t).dot(d);
    let mut lo = (t0, val(t0));
    let mut hi = lo;
    for t in ts {
        let v = val(t);
        if v < lo.1 {
            lo = (t, v);
        }
        if v > hi.1 {
            hi = (t, v);
        }
    }
    Ok((lo.0, hi.0))
}

/// Tight bounding box of the arc `[t0, t1]` (exact extremes in each axis,
/// widened by rounding).
pub fn arc_box(c: &SsiCurve, t0: f64, t1: f64) -> Result<Aabb3, SsiError> {
    let prep = c.prepare();
    let mut b = Aabb3::empty();
    for axis in [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ] {
        let (a, z) = extremes(c, t0, t1, axis)?;
        b = b.including(prep.eval(a)).including(prep.eval(z));
    }
    let size = (b.max - b.min).norm();
    Ok(b.inflated(1e-14 * (1.0 + size + b.max.norm())))
}
