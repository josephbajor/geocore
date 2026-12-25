//! Carrier curves: parameters, distances and certified deviations.

use core::f64::consts::TAU;

use kgeom::curve::Curve as _;
use kgeom::vec::{Point3, Vec3};

use crate::brep::BrepCurve;
use crate::geom::{Curve, finite3};
use crate::numeric::{EPS_ON, IVec3, ipt, isincos, isqrt, point_distance};
use crate::ssi::canon::{Relation, compare};
use crate::ssi::query::{nearest, refine};
use crate::ssi::{SsiCurve, metric};

/// `t` moved by whole periods into `[base, base + period)`.
pub(super) fn wrap(t: f64, base: f64, period: f64) -> f64 {
    let t = t - period * ((t - base) / period).floor();
    if t < base {
        t + period
    } else if t >= base + period {
        t - period
    } else {
        t
    }
}

/// Unit tangent (zero where the derivative vanishes).
pub(super) fn tangent(c: &BrepCurve, t: f64) -> Vec3 {
    let d = match c {
        BrepCurve::Line(l) => l.dir(),
        BrepCurve::Circle(k) => k.eval_derivs(t, 1).d[1],
        BrepCurve::Ellipse(e) => e.eval_derivs(t, 1).d[1],
        BrepCurve::Intersection(k) => k.tangent(t),
        // Refused on input; no direction.
        BrepCurve::Spline(_) => Vec3::new(0.0, 0.0, 0.0),
    };
    d.normalized().unwrap_or(Vec3::new(0.0, 0.0, 0.0))
}

/// Parameter of the point of the carrier nearest `p` and a certified upper
/// bound on its distance from `p`; `None` when there is none.
pub(super) fn foot(c: &BrepCurve, p: Point3) -> Option<(f64, f64)> {
    let (t, d) = match c {
        BrepCurve::Intersection(k) => {
            let prep = k.prepare();
            let t = nearest(&prep, p)?.0;
            (t, metric::point_distance(&prep, t, p)?)
        }
        _ => {
            let k = Curve::of(c)?;
            let t = match c {
                BrepCurve::Ellipse(_) => ellipse_foot(c, p, k.param(p)),
                _ => k.param(p),
            };
            (t, point_distance(k.eval(t), p).hi())
        }
    };
    (t.is_finite() && d.is_finite()).then_some((t, d))
}

/// The critical point of the distance from `p` to an ellipse reached from
/// parameter `t`.
fn ellipse_foot(c: &BrepCurve, p: Point3, mut t: f64) -> f64 {
    let BrepCurve::Ellipse(e) = c else { return t };
    for _ in 0..12 {
        let d = e.eval_derivs(t, 2).d;
        let r = d[0] - p;
        let slope = d[1].norm_sq() + r.dot(d[2]);
        if slope.is_nan() || slope <= 0.0 {
            break;
        }
        let step = r.dot(d[1]) / slope;
        t -= step.clamp(-0.5, 0.5);
        if step.abs() < 1e-16 {
            break;
        }
    }
    t
}

/// Parameter near `hint` of the carrier point nearest `p`.
pub(super) fn foot_near(c: &BrepCurve, p: Point3, hint: f64) -> Option<f64> {
    match c {
        BrepCurve::Intersection(k) => Some(refine(&k.prepare(), p, hint)),
        _ => {
            let (t, _) = foot(c, p)?;
            Some(match c.period() {
                Some(period) => wrap(t, hint - 0.5 * period, period),
                None => t,
            })
        }
    }
}

/// Certified upper bound on the largest distance from the span of `a` to the
/// whole carrier `b`; `None` when the classes differ or no bound is known.
/// For closed classes the bound holds between the whole curves.
pub(super) fn deviation(a: &BrepCurve, range: (f64, f64), b: &BrepCurve) -> Option<f64> {
    if a == b {
        return Some(0.0);
    }
    let d = match (a, b) {
        (BrepCurve::Line(_), BrepCurve::Line(l)) => {
            // Distance to a line is convex along another line.
            let line = Curve::Line {
                o: l.origin(),
                d: l.dir(),
            };
            let end = |t: f64| line.dist_full(a.eval(t)).hi();
            end(range.0).max(end(range.1))
        }
        (BrepCurve::Intersection(x), BrepCurve::Intersection(y)) => match compare(x, y) {
            Relation::Same { .. } => EPS_ON,
            _ => return None,
        },
        _ => conic_deviation(&conic(a)?, &conic(b)?),
    };
    d.is_finite().then_some(d)
}

/// `center + p cos t + q sin t`.
type Conic = [Vec3; 3];

fn conic(c: &BrepCurve) -> Option<Conic> {
    let (f, a, b) = match c {
        BrepCurve::Circle(k) => (k.frame(), k.radius(), k.radius()),
        BrepCurve::Ellipse(e) => (e.frame(), e.major_radius(), e.minor_radius()),
        _ => return None,
    };
    Some([f.origin(), f.x() * a, f.y() * b])
}

/// Bound on `|A(t) − B(σ t + φ)|` over all `t`, for the direction `σ` and
/// phase `φ` that align the two: any choice gives a valid bound, this one
/// the least sum of squares.
fn conic_deviation(a: &Conic, b: &Conic) -> f64 {
    let ([ca, pa, qa], [cb, pb, qb]) = (*a, *b);
    let along = pa.cross(qa).dot(pb.cross(qb)) >= 0.0;
    let qb = if along { qb } else { -qb };
    let phase = kcore::math::atan2(pa.dot(qb) - qa.dot(pb), pa.dot(pb) + qa.dot(qb));
    let (s, c) = isincos(ipt(phase));
    let (ip, iq) = (IVec3::of(pb), IVec3::of(qb));
    let dp = IVec3::of(pa).sub(ip.scale(c).add(iq.scale(s)));
    let dq = IVec3::of(qa).sub(iq.scale(c).sub(ip.scale(s)));
    let sweep = isqrt(dp.norm2() + dq.norm2());
    (IVec3::diff(ca, cb).norm() + sweep).hi()
}

/// Finite carrier data with positive sizes.
pub(super) fn usable(c: &BrepCurve) -> bool {
    match c {
        BrepCurve::Intersection(k) => k.is_finite() && k.period().is_none_or(|p| p > 0.0),
        _ => Curve::of(c).is_some(),
    }
}

/// Boxes that together contain a span.
pub(super) fn boxes(c: &BrepCurve, range: (f64, f64)) -> Vec<(Vec3, Vec3)> {
    const CELLS: u32 = 16;
    match c {
        BrepCurve::Line(l) => {
            let (a, b) = (l.eval(range.0), l.eval(range.1));
            vec![(a.min(b), a.max(b))]
        }
        BrepCurve::Intersection(k) => section_boxes(k, range, CELLS),
        _ => conic(c)
            .map(|[o, p, q]| {
                let reach = |x: f64, y: f64| (x * x + y * y).sqrt() * (1.0 + 1e-12);
                let r = Vec3::new(reach(p.x, q.x), reach(p.y, q.y), reach(p.z, q.z));
                (o - r, o + r)
            })
            .into_iter()
            .collect(),
    }
}

fn section_boxes(k: &SsiCurve, range: (f64, f64), cells: u32) -> Vec<(Vec3, Vec3)> {
    let prep = k.prepare();
    let at = |i: u32| range.0 + (range.1 - range.0) * f64::from(i) / f64::from(cells);
    let everything = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    (0..cells)
        .map(|i| {
            let b = prep.cell_box(crate::ssi::num::Iv::new(at(i), at(i + 1)));
            let lo = Vec3::new(b[0].lo(), b[1].lo(), b[2].lo());
            let hi = Vec3::new(b[0].hi(), b[1].hi(), b[2].hi());
            if finite3(lo) && finite3(hi) {
                (lo, hi)
            } else {
                (-everything, everything)
            }
        })
        .collect()
}

/// Whether the span may pass within `pad` of a box: never false when it does.
pub(super) fn may_reach(
    c: &BrepCurve,
    range: (f64, f64),
    own: &[(Vec3, Vec3)],
    b: &(Vec3, Vec3),
    pad: f64,
) -> bool {
    let overlap = own.iter().any(|a| {
        a.0.x - pad <= b.1.x
            && b.0.x <= a.1.x + pad
            && a.0.y - pad <= b.1.y
            && b.0.y <= a.1.y + pad
            && a.0.z - pad <= b.1.z
            && b.0.z <= a.1.z + pad
    });
    if !overlap {
        return false;
    }
    let (center, half) = ((b.0 + b.1) * 0.5, (b.1 - b.0).norm() * 0.5);
    let far = match c {
        BrepCurve::Line(l) => {
            let t = (center - l.origin()).dot(l.dir()).clamp(range.0, range.1);
            (l.eval(t) - center).norm()
        }
        BrepCurve::Intersection(_) => return true,
        _ => match Curve::of(c) {
            Some(k) => k.dist_full(center).lo(),
            None => return true,
        },
    };
    far <= (half + pad) * (1.0 + 1e-9) + 1e-12 * center.norm()
}

/// Whether parameter `t` of a carrier lies inside `range`, by whole periods.
pub(super) fn inside(c: &BrepCurve, t: f64, range: (f64, f64)) -> bool {
    let t = c.period().map_or(t, |p| wrap(t, range.0, p));
    range.0 < t && t < range.1
}

/// A full turn, for carriers without a period of their own.
pub(super) fn period(c: &BrepCurve) -> f64 {
    c.period().unwrap_or(TAU)
}
