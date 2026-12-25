//! Planar charts of supports and chart-level topology predicates.
//!
//! A plane is charted isometrically by its frame. A cylinder is charted by
//! the orientation-preserving polar map `(θ, h) ↦ (r0 − h)(cos θ, sin θ)`:
//! rulings become radial segments and circles become arcs concentric with
//! the origin, so one planar machinery (rotation systems, signed areas,
//! ray-crossing parity) serves both classes and bands around the axis are
//! ordinary annuli. Chart coordinates of a vertex are a pure function of the
//! support and the canonical vertex, so every curve sharing a vertex sees
//! bit-identical endpoint coordinates, which makes the half-open crossing
//! rule topologically consistent.

use super::model::{Model, NOV};
use super::{BooleanError, internal};
use crate::geom::{Curv, Surf, TAU, norm_angle};
use crate::numeric::ipt;
use kcore::math::{atan2, sincos};
use kcore::predicates::{Orientation, orient2d};
use kgeom::vec::Vec3;

/// A chart point.
pub type P2 = [f64; 2];

/// A segment's image in a support chart.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CCurve {
    /// Straight chart segment from `a` to `b`.
    Seg {
        /// Start.
        a: P2,
        /// End.
        b: P2,
    },
    /// Circular chart arc.
    Arc {
        /// Center.
        c: P2,
        /// Radius.
        r: f64,
        /// Start angle.
        a0: f64,
        /// Signed sweep.
        sw: f64,
        /// Start point (canonical vertex chart point).
        p0: P2,
        /// End point.
        p1: P2,
    },
}

fn dir(a: f64) -> P2 {
    let (s, c) = sincos(a);
    [c, s]
}

fn polar(rho: f64, th: f64) -> P2 {
    let d = dir(th);
    [rho * d[0], rho * d[1]]
}

/// Chart point of a model point on support `s`; `hint` names the carrier
/// the point lies on, if any, so cylinder charts use canonical coordinates.
pub fn pchart(m: &Model, s: usize, p: Vec3, hint: Option<usize>) -> P2 {
    let sp = &m.supports[s];
    match sp.surf {
        Surf::Plane(f) => {
            let l = f.local(p);
            [l.x, l.y]
        }
        Surf::Cyl(f, _) => {
            let mut th = f.angle_of(p);
            let mut h = f.local(p).z;
            if let Some(c) = hint {
                match m.carriers[c].curv {
                    Curv::Line { o, .. } => th = f.angle_of(o),
                    Curv::Circle(cf, _) => h = f.local(cf.o).z,
                }
            }
            polar(sp.r0 - h, th)
        }
    }
}

/// Canonical angle and height of a vertex on a cylinder support.
fn vth(m: &Model, s: usize, v: usize) -> (f64, f64) {
    let sp = &m.supports[s];
    let f = sp.surf.frame();
    let p = m.verts[v].p;
    let th = sp.vtheta.get(&v).copied().unwrap_or_else(|| f.angle_of(p));
    let h = sp.vh.get(&v).copied().unwrap_or_else(|| f.local(p).z);
    (th, h)
}

/// Chart point of a canonical vertex.
pub fn vchart(m: &Model, s: usize, v: usize) -> P2 {
    match m.supports[s].surf {
        Surf::Plane(f) => {
            let l = f.local(m.verts[v].p);
            [l.x, l.y]
        }
        Surf::Cyl(..) => {
            let (th, h) = vth(m, s, v);
            polar(m.supports[s].r0 - h, th)
        }
    }
}

/// Map a chart point back to the model.
pub fn unchart(m: &Model, s: usize, q: P2) -> Vec3 {
    let sp = &m.supports[s];
    match sp.surf {
        Surf::Plane(f) => f.at(q[0], q[1], 0.0),
        Surf::Cyl(f, r) => {
            let rho = (q[0] * q[0] + q[1] * q[1]).sqrt();
            let th = atan2(q[1], q[0]);
            f.o + f.radial(th) * r + f.z * (sp.r0 - rho)
        }
    }
}

/// Image of segment `g` in the chart of support `s`.
pub fn ccurve(m: &Model, s: usize, g: usize) -> Result<CCurve, BooleanError> {
    let sg = &m.segs[g];
    let car = &m.carriers[sg.carrier];
    let sp = &m.supports[s];
    match (car.curv, sp.surf) {
        (Curv::Line { .. }, _) => {
            if sg.ring || sg.v[0] == NOV {
                return Err(internal("line segment without vertices"));
            }
            Ok(CCurve::Seg {
                a: vchart(m, s, sg.v[0]),
                b: vchart(m, s, sg.v[1]),
            })
        }
        (Curv::Circle(cf, r), Surf::Plane(f)) => {
            let sgn = if cf.z.dot(f.z) > 0.0 { 1.0 } else { -1.0 };
            let ax = atan2(cf.x.dot(f.y), cf.x.dot(f.x));
            let l = f.local(cf.o);
            let c = [l.x, l.y];
            let a0 = ax + sgn * sg.t0;
            let sw = sgn * (sg.t1 - sg.t0);
            let (p0, p1) = if sg.ring {
                let d = dir(a0);
                let p = [c[0] + r * d[0], c[1] + r * d[1]];
                (p, p)
            } else {
                (vchart(m, s, sg.v[0]), vchart(m, s, sg.v[1]))
            };
            Ok(CCurve::Arc {
                c,
                r,
                a0,
                sw,
                p0,
                p1,
            })
        }
        (Curv::Circle(cf, _), Surf::Cyl(f, _)) => {
            let sgn = if cf.z.dot(f.z) > 0.0 { 1.0 } else { -1.0 };
            let rho = sp.r0 - f.local(cf.o).z;
            let sw = sgn * (sg.t1 - sg.t0);
            if sg.ring {
                let a0 = f.angle_of(cf.o + cf.x);
                let p = polar(rho, a0);
                Ok(CCurve::Arc {
                    c: [0.0, 0.0],
                    r: rho,
                    a0,
                    sw,
                    p0: p,
                    p1: p,
                })
            } else {
                let (a0, _) = vth(m, s, sg.v[0]);
                Ok(CCurve::Arc {
                    c: [0.0, 0.0],
                    r: rho,
                    a0,
                    sw,
                    p0: vchart(m, s, sg.v[0]),
                    p1: vchart(m, s, sg.v[1]),
                })
            }
        }
    }
}

/// Departure direction angle and signed curvature of a chart curve at its
/// start (`at_start`) or, traversed backwards, at its end.
pub fn dart(cc: &CCurve, at_start: bool) -> (f64, f64) {
    match *cc {
        CCurve::Seg { a, b } => {
            let d = if at_start {
                [b[0] - a[0], b[1] - a[1]]
            } else {
                [a[0] - b[0], a[1] - b[1]]
            };
            (atan2(d[1], d[0]), 0.0)
        }
        CCurve::Arc { r, a0, sw, .. } => {
            let sg = if sw >= 0.0 { 1.0 } else { -1.0 };
            let (ang, k) = if at_start { (a0, sg) } else { (a0 + sw, -sg) };
            let (s, c) = sincos(ang);
            let t = [-s * k, c * k];
            (atan2(t[1], t[0]), k / r)
        }
    }
}

/// Signed-area contribution of a directed chart curve (Green's theorem).
pub fn area_term(cc: &CCurve, fwd: bool) -> f64 {
    match *cc {
        CCurve::Seg { a, b } => {
            let v = 0.5 * (a[0] * b[1] - a[1] * b[0]);
            if fwd { v } else { -v }
        }
        CCurve::Arc { c, r, a0, sw, .. } => {
            let (s, e) = if fwd { (a0, a0 + sw) } else { (a0 + sw, a0) };
            let (ss, cs) = sincos(s);
            let (se, ce) = sincos(e);
            0.5 * (c[0] * r * (se - ss) - c[1] * r * (ce - cs) + r * r * (e - s))
        }
    }
}

/// Chart length of a curve.
pub fn chart_len(cc: &CCurve) -> f64 {
    match *cc {
        CCurve::Seg { a, b } => {
            let (du, dv) = (b[0] - a[0], b[1] - a[1]);
            (du * du + dv * dv).sqrt()
        }
        CCurve::Arc { r, sw, .. } => r * sw.abs(),
    }
}

/// Chart midpoint tangent (unit) of a directed curve.
pub fn mid_tangent(cc: &CCurve, fwd: bool) -> P2 {
    let t = match *cc {
        CCurve::Seg { a, b } => {
            let d = [b[0] - a[0], b[1] - a[1]];
            let n = (d[0] * d[0] + d[1] * d[1]).sqrt();
            if n > 0.0 {
                [d[0] / n, d[1] / n]
            } else {
                [1.0, 0.0]
            }
        }
        CCurve::Arc { a0, sw, .. } => {
            let am = a0 + 0.5 * sw;
            let sg = if sw >= 0.0 { 1.0 } else { -1.0 };
            let (s, c) = sincos(am);
            [-s * sg, c * sg]
        }
    };
    if fwd { t } else { [-t[0], -t[1]] }
}

/// Arc normalized to a positive sweep: `(start angle, sweep, start, end)`.
fn positive_arc(a0: f64, sw: f64, p0: P2, p1: P2) -> (f64, f64, P2, P2) {
    if sw >= 0.0 {
        (a0, sw, p0, p1)
    } else {
        (a0 + sw, -sw, p1, p0)
    }
}

/// Number of crossings of the ray `q + t·(1, 0)`, `t > 0`, with a chart
/// curve, under the half-open rule on endpoint ordinates. `Err` when a
/// crossing side is not certified (the point is on or too near the curve).
pub fn crossings(cc: &CCurve, q: P2) -> Result<usize, ()> {
    match *cc {
        CCurve::Seg { a, b } => {
            if (a[1] > q[1]) == (b[1] > q[1]) {
                return Ok(0);
            }
            let o = orient2d(a, b, q);
            let up = b[1] > a[1];
            match (o, up) {
                (Orientation::Zero, _) => Err(()),
                (Orientation::Positive, true) | (Orientation::Negative, false) => Ok(1),
                _ => Ok(0),
            }
        }
        CCurve::Arc {
            c,
            r,
            a0,
            sw,
            p0,
            p1,
        } => {
            let (a_s, sw, ps, pe) = positive_arc(a0, sw, p0, p1);
            let half = core::f64::consts::FRAC_PI_2;
            let pi = core::f64::consts::PI;
            let mut k = ((a_s - half) / pi).ceil();
            let mut angles = vec![a_s];
            let mut pts = vec![ps];
            loop {
                let beta = half + k * pi;
                if beta >= a_s + sw {
                    break;
                }
                if beta > a_s {
                    angles.push(beta);
                    let up = (k as i64).rem_euclid(2) == 0;
                    pts.push([c[0], if up { c[1] + r } else { c[1] - r }]);
                }
                k += 1.0;
                if angles.len() > 8 {
                    break;
                }
            }
            angles.push(a_s + sw);
            pts.push(pe);
            let du = ipt(q[0]) - ipt(c[0]);
            let dv = ipt(q[1]) - ipt(c[1]);
            let d2 = du.square() + dv.square() - ipt(r).square();
            let mut n = 0;
            for i in 0..angles.len() - 1 {
                let (va, vb) = (pts[i][1], pts[i + 1][1]);
                if (va > q[1]) == (vb > q[1]) {
                    continue;
                }
                let (_, cm) = sincos(0.5 * (angles[i] + angles[i + 1]));
                let right_half = cm > 0.0;
                let hit = if right_half {
                    if du.hi() < 0.0 || d2.hi() < 0.0 {
                        true
                    } else if d2.lo() > 0.0 {
                        false
                    } else {
                        return Err(());
                    }
                } else if du.lo() > 0.0 {
                    false
                } else if d2.lo() > 0.0 {
                    true
                } else if d2.hi() < 0.0 {
                    false
                } else {
                    return Err(());
                };
                if hit {
                    n += 1;
                }
            }
            Ok(n)
        }
    }
}

/// Smallest ray parameter `t > tmin` where `m0 + t·n` meets the curve.
pub fn ray_hit(cc: &CCurve, m0: P2, n: P2, tmin: f64) -> Option<f64> {
    let cross = |a: P2, b: P2| a[0] * b[1] - a[1] * b[0];
    match *cc {
        CCurve::Seg { a, b } => {
            let d = [b[0] - a[0], b[1] - a[1]];
            let den = cross(n, d);
            if den.abs() < 1e-300 {
                return None;
            }
            let am = [a[0] - m0[0], a[1] - m0[1]];
            let t = cross(am, d) / den;
            let u = cross(am, n) / den;
            (t > tmin && (-1e-12..=1.0 + 1e-12).contains(&u)).then_some(t)
        }
        CCurve::Arc {
            c,
            r,
            a0,
            sw,
            p0,
            p1,
        } => {
            let (a_s, sw, _, _) = positive_arc(a0, sw, p0, p1);
            let w = [m0[0] - c[0], m0[1] - c[1]];
            let bq = w[0] * n[0] + w[1] * n[1];
            let cq = w[0] * w[0] + w[1] * w[1] - r * r;
            let disc = bq * bq - cq;
            if disc < 0.0 {
                return None;
            }
            let sq = disc.sqrt();
            let mut best: Option<f64> = None;
            for t in [-bq - sq, -bq + sq] {
                if t <= tmin {
                    continue;
                }
                let p = [w[0] + t * n[0], w[1] + t * n[1]];
                let rel = norm_angle(atan2(p[1], p[0]) - a_s);
                let tol = 1e-12;
                if rel <= sw + tol || rel >= TAU - tol {
                    best = Some(best.map_or(t, |x: f64| x.min(t)));
                }
            }
            best
        }
    }
}
