//! Carrier curves: parameters, distances and certified deviations.

use core::f64::consts::TAU;
use std::sync::Arc;

use kgeom::curve::Curve as _;
use kgeom::vec::{Point3, Vec3};

use super::follow::{Track, follow};
use crate::brep::{BrepCurve, SplineTable};
use crate::freeform::{self, SplineCurve};
use crate::geom::{Curve, finite3};
use crate::numeric::{EPS_ON, IVec3, ipt, isincos, isqrt, point_distance};
use crate::ssi::canon::{Relation, compare};
use crate::ssi::metric;
use crate::ssi::num::Iv;
use crate::ssi::query::{nearest, refine};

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

/// Carrier curves with the table that spline handles refer to.
#[derive(Clone, Copy)]
pub(super) struct Curves<'a>(pub &'a SplineTable);

impl<'a> Curves<'a> {
    fn spline(self, c: &BrepCurve) -> Option<&'a Arc<SplineCurve>> {
        match c {
            BrepCurve::Spline(handle) => self.0.curve(*handle),
            _ => None,
        }
    }

    pub fn eval(self, c: &BrepCurve, t: f64) -> Point3 {
        match self.spline(c) {
            Some(spline) => spline.eval(t),
            None => c.eval(t),
        }
    }

    /// Unit tangent (zero where the derivative vanishes).
    pub fn tangent(self, c: &BrepCurve, t: f64) -> Vec3 {
        let d = match c {
            BrepCurve::Line(l) => l.dir(),
            BrepCurve::Circle(k) => k.eval_derivs(t, 1).d[1],
            BrepCurve::Ellipse(e) => e.eval_derivs(t, 1).d[1],
            BrepCurve::Intersection(k) => k.tangent(t),
            BrepCurve::Spline(_) => self
                .spline(c)
                .map_or(Vec3::new(0.0, 0.0, 0.0), |s| s.eval_derivs(t, 1).d[1]),
        };
        d.normalized().unwrap_or(Vec3::new(0.0, 0.0, 0.0))
    }

    /// Parameter of the point of the carrier nearest `p` and a certified
    /// upper bound on its distance from `p`; `None` when there is none.
    /// (That no other point of a spline is nearer is not certified.)
    pub fn foot(self, c: &BrepCurve, p: Point3) -> Option<(f64, f64)> {
        let (t, d) = match c {
            BrepCurve::Intersection(k) => {
                let prep = k.prepare();
                let t = nearest(&prep, p)?.0;
                (t, metric::point_distance(&prep, t, p)?)
            }
            BrepCurve::Spline(_) => {
                let s = self.spline(c)?;
                let t = spline_foot(s, p);
                (t, point_distance(s.eval(t), p).hi())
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

    /// Parameter near `hint` of the carrier point nearest `p`.
    pub fn foot_near(self, c: &BrepCurve, p: Point3, hint: f64) -> Option<f64> {
        match c {
            BrepCurve::Intersection(k) => Some(refine(&k.prepare(), p, hint)),
            BrepCurve::Spline(_) => {
                let arc = freeform::arc::Arc::Spline(self.spline(c)?.clone());
                let t = self.track(c, &arc).refine(p, hint);
                t.is_finite().then_some(t)
            }
            _ => {
                let (t, _) = self.foot(c, p)?;
                Some(match c.period() {
                    Some(period) => wrap(t, hint - 0.5 * period, period),
                    None => t,
                })
            }
        }
    }

    /// `arc`, the path of `c`, to be walked on.
    fn track<'b>(self, c: &BrepCurve, arc: &'b freeform::arc::Arc) -> Track<'b> {
        let open = self.spline(c).filter(|s| s.period().is_none());
        Track {
            arc,
            domain: open.map(|s| s.domain()),
        }
    }

    /// Certified upper bound on the largest distance from the span of `a` to
    /// the whole carrier `b`; `None` when it is not proved to be at most
    /// `limit` or the classes differ and neither is a spline. For closed
    /// conics the bound holds between the whole curves.
    pub fn deviation(
        self,
        a: &BrepCurve,
        range: (f64, f64),
        b: &BrepCurve,
        limit: f64,
    ) -> Option<f64> {
        if a == b {
            return Some(0.0);
        }
        let d = match (a, b) {
            (BrepCurve::Spline(_), _) | (_, BrepCurve::Spline(_)) => {
                if let (Some(x), Some(y)) = (self.spline(a), self.spline(b))
                    && x == y
                {
                    return Some(0.0);
                }
                let [x, y] = [a, b].map(|c| freeform::arc::Arc::of(c, self.0));
                let (x, y) = (x?, y?);
                let (start, _) = self.foot(b, x.eval(range.0))?;
                follow(&x, range, self.track(b, &y), start, (limit, 1e-3 * limit))?
            }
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
        (d <= limit).then_some(d)
    }

    /// Finite carrier data with positive sizes, and a handle that is held.
    pub fn usable(self, c: &BrepCurve) -> bool {
        match c {
            BrepCurve::Intersection(k) => k.is_finite() && k.period().is_none_or(|p| p > 0.0),
            BrepCurve::Spline(_) => self.spline(c).is_some_and(|s| s.period() == c.period()),
            _ => Curve::of(c).is_some(),
        }
    }

    /// The centre of mass of a closed spline as a wire: the same for every
    /// parametrization and start.
    pub fn centre(self, c: &BrepCurve) -> Vec3 {
        // Gauss's three-point rule on cells of a piece.
        const CELLS: u32 = 32;
        let off = 0.6f64.sqrt();
        let (mut sum, mut length) = (Vec3::new(0.0, 0.0, 0.0), 0.0);
        for piece in self.spline(c).into_iter().flat_map(|s| s.pieces()) {
            let half = 0.5 * (piece.b - piece.a) / f64::from(CELLS);
            for k in 0..CELLS {
                let m = piece.a + half * f64::from(2 * k + 1);
                for (x, w) in [(-off, 5.0), (0.0, 8.0), (off, 5.0)] {
                    let d = self.spline(c).map(|s| s.eval_derivs(m + half * x, 1).d);
                    let Some(d) = d else { continue };
                    let w = w * half * d[1].norm();
                    sum += d[0] * w;
                    length += w;
                }
            }
        }
        sum * (1.0 / length)
    }

    /// Ends of the parameter of a curve that is bounded.
    pub fn domain(self, c: &BrepCurve) -> Option<(f64, f64)> {
        let spline = self.spline(c).filter(|s| s.period().is_none())?;
        Some(spline.domain())
    }

    /// Boxes that together contain a span.
    pub fn boxes(self, c: &BrepCurve, range: (f64, f64)) -> Vec<(Vec3, Vec3)> {
        const CELLS: u32 = 16;
        match c {
            BrepCurve::Line(l) => {
                let (a, b) = (l.eval(range.0), l.eval(range.1));
                vec![(a.min(b), a.max(b))]
            }
            BrepCurve::Intersection(k) => {
                let prep = k.prepare();
                cell_boxes(range, CELLS, |t| prep.cell_box(t))
            }
            BrepCurve::Spline(_) => match self.spline(c) {
                Some(s) => {
                    let arc = freeform::arc::Arc::Spline(s.clone());
                    cell_boxes(range, CELLS, |t| arc.place((t.lo(), t.hi())))
                }
                None => Vec::new(),
            },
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
}

/// The point of a spline nearest `p` as far as samples tell.
fn spline_foot(s: &Arc<SplineCurve>, p: Point3) -> f64 {
    const SAMPLES: usize = 8;
    const TRIED: usize = 3;
    let at = s.pieces().iter().flat_map(|piece| {
        (0..SAMPLES).map(|k| piece.a + (piece.b - piece.a) * k as f64 / SAMPLES as f64)
    });
    let mut near: Vec<(f64, f64)> = at
        .chain([s.domain().1])
        .map(|t| (s.eval(t).dist(p), t))
        .collect();
    near.sort_by(|a, b| a.0.total_cmp(&b.0));
    let arc = freeform::arc::Arc::Spline(s.clone());
    let track = Track {
        arc: &arc,
        domain: s.period().is_none().then(|| s.domain()),
    };
    let refined = near.iter().take(TRIED).map(|&(_, t)| track.refine(p, t));
    let best = refined
        .map(|t| (s.eval(t).dist(p), t))
        .filter(|(d, _)| !d.is_nan())
        .chain(near.first().copied())
        .min_by(|a, b| a.0.total_cmp(&b.0));
    best.map_or(f64::NAN, |(_, t)| t)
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

/// Boxes of the cells of a range.
fn cell_boxes(range: (f64, f64), cells: u32, of: impl Fn(Iv) -> [Iv; 3]) -> Vec<(Vec3, Vec3)> {
    let at = |i: u32| range.0 + (range.1 - range.0) * f64::from(i) / f64::from(cells);
    let everything = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    (0..cells)
        .map(|i| {
            let b = of(Iv::new(at(i), at(i + 1)));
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
        BrepCurve::Intersection(_) | BrepCurve::Spline(_) => return true,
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
