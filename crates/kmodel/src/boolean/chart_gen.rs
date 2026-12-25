//! Generic chart curves: `t ↦ map(c(t))` for carriers whose chart image is
//! neither a segment nor a circular arc (ellipses, circles on a sphere,
//! general intersection curves everywhere).
//!
//! The topological predicate — the parity of crossings of a horizontal ray
//! — is certified by subdivision with interval enclosures of the chart image
//! of each parameter piece: a piece whose box misses the ray's line, or lies
//! wholly right or left of the query point, contributes the parity of its
//! end ordinates (or nothing) exactly, by the intermediate value theorem;
//! other pieces are split. Since the query point has certified clearance
//! from the curve, the boxes eventually separate; a depth cap turns the
//! remaining cases into an explicit refusal. End points are the canonical
//! vertex chart points, so neighbouring curves see the same ordinates.
//!
//! Departure tangents are evaluated with forward-mode interval derivatives
//! of the chart map ([`dart`]), so their angles carry certified error radii.
//! Signed areas have certified enclosures ([`area_enclosure`]): the Green
//! integral over each parameter piece is an exact chord term plus the
//! enclosure of `½∫(p − o) × p′` from the piece's image and velocity boxes.
//! Curvature (ordering exactly tangent departures), lengths and the ray
//! heuristic are numerical (central differences, Richardson-extrapolated
//! polygons); the area values themselves are only compared numerically.

use super::chart::{CCurve, Kind, P2};
use crate::geom_track::Path;
use crate::numeric::{IVec3, ipt, ispan, isqrt};
use kcore::interval::Interval;
use kgeom::vec::Vec3;

/// Subdivision depth cap of the crossing predicate.
const MAX_DEPTH: u32 = 64;
/// Work cap of the crossing predicate.
const MAX_PIECES: usize = 20_000;

fn point(cc: &CCurve, t: f64) -> P2 {
    match cc {
        &CCurve::Gen {
            ref c,
            kind,
            t0,
            t1,
            p0,
            p1,
        } => {
            if t == t0 {
                p0
            } else if t == t1 {
                p1
            } else {
                kind.map(c.eval(t))
            }
        }
        _ => [0.0, 0.0],
    }
}

fn free_point(cc: &CCurve, t: f64) -> P2 {
    match cc {
        CCurve::Gen { c, kind, .. } => kind.map(c.eval(t)),
        _ => [0.0, 0.0],
    }
}

fn range(cc: &CCurve) -> (f64, f64) {
    match *cc {
        CCurve::Gen { t0, t1, .. } => (t0, t1),
        _ => (0.0, 1.0),
    }
}

/// Chart velocity and acceleration at `t` by central differences.
fn derivs(cc: &CCurve, t: f64) -> (P2, P2) {
    let h = 1e-6;
    let a = free_point(cc, t + h);
    let b = free_point(cc, t - h);
    let d1 = [(a[0] - b[0]) / (2.0 * h), (a[1] - b[1]) / (2.0 * h)];
    let hh = 1e-4;
    let p = free_point(cc, t + hh);
    let q = free_point(cc, t);
    let r = free_point(cc, t - hh);
    let d2 = [
        (p[0] - 2.0 * q[0] + r[0]) / (hh * hh),
        (p[1] - 2.0 * q[1] + r[1]) / (hh * hh),
    ];
    (d1, d2)
}

type I2 = [Interval; 2];

fn rot(f: &crate::geom::Fr, d: IVec3) -> IVec3 {
    IVec3 {
        x: d.dot(IVec3::of(f.x)),
        y: d.dot(IVec3::of(f.y)),
        z: d.dot(IVec3::of(f.z)),
    }
}

/// Polar image `ρ·(x, y)/|(x, y)|` and its derivative.
fn polar_jet(l: IVec3, dl: IVec3, rho: Interval, drho: Interval) -> Option<(I2, I2)> {
    let n = isqrt(l.x.square() + l.y.square());
    let (ux, uy) = (l.x.checked_div(n)?, l.y.checked_div(n)?);
    let dn = (l.x * dl.x + l.y * dl.y).checked_div(n)?;
    let dux = (dl.x - ux * dn).checked_div(n)?;
    let duy = (dl.y - uy * dn).checked_div(n)?;
    Some((
        [rho * ux, rho * uy],
        [drho * ux + rho * dux, drho * uy + rho * duy],
    ))
}

/// Enclosures of the chart image and chart velocity of a point in box `x`
/// moving with velocity in box `dx` (forward-mode interval derivative of
/// the chart maps that host generic curves); `None` when not enclosable.
pub fn ijet(kind: &Kind, x: IVec3, dx: IVec3) -> Option<(I2, I2)> {
    match kind {
        Kind::Plane(f) => {
            let (l, dl) = (f.ilocal(x), rot(f, dx));
            Some(([l.x, l.y], [dl.x, dl.y]))
        }
        Kind::Polar {
            f, r0, cone: None, ..
        } => {
            let (l, dl) = (f.ilocal(x), rot(f, dx));
            polar_jet(l, dl, ipt(*r0) - l.z, -dl.z)
        }
        Kind::Polar {
            r0, cone: Some(c), ..
        } => {
            let (l, dl) = (c.f.ilocal(x), rot(&c.f, dx));
            let ca = ipt(c.ca);
            let v = l.z.checked_div(ca)?;
            let dv = dl.z.checked_div(ca)?;
            let s = ipt(c.r) + v * ipt(c.sa);
            let sg = if s.lo() > 0.0 {
                ipt(1.0)
            } else if s.hi() < 0.0 {
                ipt(-1.0)
            } else {
                return None;
            };
            polar_jet(l, dl, (ipt(*r0) - v) * sg, -(dv * sg))
        }
        Kind::Stereo { o, rad, p, e1, e2 } => {
            let inv = ipt(1.0).checked_div(ipt(*rad))?;
            let w = x.sub(IVec3::of(*o)).scale(inv);
            let dw = dx.scale(inv);
            let pp = IVec3::of(*p);
            let den = ipt(1.0) - w.dot(pp);
            if den.lo() <= 0.0 {
                return None;
            }
            let dden = -dw.dot(pp);
            let r = ipt(*rad);
            let q = |e: Vec3, sg: f64| -> Option<(Interval, Interval)> {
                let ee = IVec3::of(e);
                let (a, da) = (w.dot(ee), dw.dot(ee));
                let val = (r * a).checked_div(den)? * ipt(sg);
                let d = (r * (da * den - a * dden)).checked_div(den.square())? * ipt(sg);
                Some((val, d))
            };
            let (u, du) = q(*e1, 1.0)?;
            let (v, dv) = q(*e2, -1.0)?;
            Some(([u, v], [du, dv]))
        }
        Kind::TorusU { f, big, .. } | Kind::TorusV { f, big, .. } => {
            let (p, v) = torus_polar(kind, f, *big, x, Some(dx))?;
            Some((p, v?))
        }
    }
}

/// Enclosure of the angle `atan2(y, x)` over a box off the origin that lies
/// in an open half plane, as a representative angle and the deviations from
/// it.
pub fn iangle(x: Interval, y: Interval) -> Option<(f64, Interval)> {
    let at = kcore::math::atan2(mid(y), mid(x));
    let (s, c) = kcore::math::sincos(at);
    // The box turned by about `−at`; the turn is exact as a linear map.
    let along = x * ipt(c) + y * ipt(s);
    let across = y * ipt(c) - x * ipt(s);
    if along.lo() <= 0.0 {
        return None;
    }
    let tan = across.checked_div(along)?;
    let (a, b) = (
        kcore::math::atan2(tan.lo(), 1.0),
        kcore::math::atan2(tan.hi(), 1.0),
    );
    // The vector `(c, s)` points along `at` within rounding.
    let slack = 8.0 * f64::EPSILON;
    (a.is_finite() && b.is_finite()).then(|| (at, ispan(a - slack, b + slack)))
}

/// Image of a box in a torus chart, and the velocity's when given: the chart
/// is polar about one angle, its radius linear in the other counted from the
/// cut. `None` for a box that crosses the cut or is too long to enclose.
pub fn torus_polar(
    kind: &Kind,
    f: &crate::geom::Fr,
    big: f64,
    x: IVec3,
    dx: Option<IVec3>,
) -> Option<(I2, Option<I2>)> {
    let (rho0, k, cut) = kind.torus_radius()?;
    let l = f.ilocal(x);
    let dl = dx.map(|d| rot(f, d));
    // The distance from the axis and its rate.
    let r = isqrt(l.x.square() + l.y.square());
    let dr = match dl {
        Some(d) => Some((l.x * d.x + l.y * d.y).checked_div(r)?),
        None => None,
    };
    let flat = ipt(0.0);
    let around = |v: IVec3| IVec3 { z: flat, ..v };
    let tube = |x: Interval, y: Interval| IVec3 { x, y, z: flat };
    let (axis, cross) = (around(l), tube(r - ipt(big), l.z));
    let (daxis, dcross) = (dl.map(around), dl.zip(dr).map(|(d, dr)| tube(dr, d.z)));
    // Chart angle and radial angle, each as a planar vector.
    let ((p, dp), (q, dq)) = if matches!(kind, Kind::TorusU { .. }) {
        ((axis, daxis), (cross, dcross))
    } else {
        ((cross, dcross), (axis, daxis))
    };
    let (at, dev) = iangle(q.x, q.y)?;
    let w = ipt(crate::geom::norm_angle(at - cut)) + dev + ispan(-1e-15, 1e-15);
    if w.lo() <= 0.0 || w.hi() >= crate::geom::TAU {
        return None;
    }
    let rho = ipt(rho0) + ipt(k) * w;
    let (Some(dp), Some(dq)) = (dp, dq) else {
        let n = isqrt(p.x.square() + p.y.square());
        return Some(([rho * p.x.checked_div(n)?, rho * p.y.checked_div(n)?], None));
    };
    let rate = (q.x * dq.y - q.y * dq.x).checked_div(q.x.square() + q.y.square())?;
    let (image, velocity) = polar_jet(p, dp, rho, ipt(k) * rate)?;
    Some((image, Some(velocity)))
}

fn mid(i: Interval) -> f64 {
    i.lo().midpoint(i.hi())
}

/// Departure angle and signed curvature at the start, or backwards at the
/// end, with the certified error radius of the angle (`∞` when the chart
/// velocity is not enclosable or not certified nonzero). The curvature is
/// numerical.
pub fn dart(cc: &CCurve, at_start: bool) -> (f64, f64, f64) {
    let (t0, t1) = range(cc);
    let t = if at_start { t0 } else { t1 };
    let (_, d2) = derivs(cc, t);
    let mut radius = f64::INFINITY;
    let mut d1 = derivs(cc, t).0;
    if let CCurve::Gen { c, kind, .. } = cc
        && let Some((_, v)) = ijet(kind, c.ieval(ipt(t)), c.ideriv(ipt(t)))
    {
        let (vm, wid) = (
            [mid(v[0]), mid(v[1])],
            (v[0].width() * v[0].width() + v[1].width() * v[1].width()).sqrt(),
        );
        let n = (vm[0] * vm[0] + vm[1] * vm[1]).sqrt();
        if wid.is_finite() && n > 2.0 * wid {
            // The true velocity lies within `wid` of `vm`: its direction
            // within `asin(wid / n) ≤ 2·wid / n`.
            d1 = vm;
            radius = 2.0 * wid / n;
        }
    }
    let n = (d1[0] * d1[0] + d1[1] * d1[1]).sqrt();
    let k = if n > 0.0 {
        (d1[0] * d2[1] - d1[1] * d2[0]) / (n * n * n)
    } else {
        0.0
    };
    if at_start {
        (kcore::math::atan2(d1[1], d1[0]), k, radius)
    } else {
        (kcore::math::atan2(-d1[1], -d1[0]), -k, radius)
    }
}

/// Unit tangent at share `at` of the parameters, in curve direction.
pub fn tangent(cc: &CCurve, at: f64) -> P2 {
    let (t0, t1) = range(cc);
    let (d, _) = derivs(cc, share(t0, t1, at));
    let n = (d[0] * d[0] + d[1] * d[1]).sqrt();
    if n > 0.0 {
        [d[0] / n, d[1] / n]
    } else {
        [1.0, 0.0]
    }
}

/// Parameter at share `at` of `[t0, t1]`.
pub fn share(t0: f64, t1: f64, at: f64) -> f64 {
    if at == 0.5 {
        0.5 * (t0 + t1)
    } else {
        t0 + (t1 - t0) * at
    }
}

fn polygon(cc: &CCurve, n: usize) -> Vec<P2> {
    let (t0, t1) = range(cc);
    (0..=n)
        .map(|k| {
            if k == 0 {
                point(cc, t0)
            } else if k == n {
                point(cc, t1)
            } else {
                point(cc, t0 + (t1 - t0) * (k as f64) / (n as f64))
            }
        })
        .collect()
}

fn poly_area(pts: &[P2]) -> f64 {
    pts.windows(2)
        .map(|w| 0.5 * (w[0][0] * w[1][1] - w[0][1] * w[1][0]))
        .sum()
}

/// Green's-theorem area term `½∫(u dv − v du)` of the directed curve.
pub fn area_term(cc: &CCurve, fwd: bool) -> f64 {
    let a1 = poly_area(&polygon(cc, 48));
    let a2 = poly_area(&polygon(cc, 96));
    let a = (4.0 * a2 - a1) / 3.0;
    if fwd { a } else { -a }
}

fn icross(a: I2, b: I2) -> Interval {
    a[0] * b[1] - a[1] * b[0]
}

/// Certified enclosure of the Green term `½∮ p × dp` of the directed curve
/// closed up to its canonical end points (by straight connectors from and
/// to them), over `n` parameter pieces; `None` when not enclosable.
pub fn area_enclosure(cc: &CCurve, fwd: bool, n: usize) -> Option<Interval> {
    let (t0, t1) = range(cc);
    let mut total = connectors(cc)?;
    let mut a = t0;
    for i in 1..=n.max(1) {
        let b = if i >= n {
            t1
        } else {
            t0 + (t1 - t0) * (i as f64) / (n as f64)
        };
        total = total + green(cc, a, b)?;
        a = b;
    }
    if !(total.lo().is_finite() && total.hi().is_finite()) {
        return None;
    }
    Some(if fwd { total } else { -total })
}

fn image(cc: &CCurve, t: f64) -> Option<I2> {
    match cc {
        CCurve::Gen { c, kind, .. } => kind.ibox(c.ieval(ipt(t))),
        _ => None,
    }
}

fn pin(p: P2) -> I2 {
    [ipt(p[0]), ipt(p[1])]
}

/// Green terms of the connectors at both ends.
fn connectors(cc: &CCurve) -> Option<Interval> {
    let &CCurve::Gen { t0, t1, p0, p1, .. } = cc else {
        return None;
    };
    let half = ipt(0.5);
    Some(half * icross(pin(p0), image(cc, t0)?) + half * icross(image(cc, t1)?, pin(p1)))
}

/// Green term over the parameter piece `[a, b]`.
fn green(cc: &CCurve, a: f64, b: f64) -> Option<Interval> {
    let CCurve::Gen { c, kind, .. } = cc else {
        return None;
    };
    let half = ipt(0.5);
    let sub = |a: I2, b: I2| [a[0] - b[0], a[1] - b[1]];
    let (pa, pb) = (image(cc, a)?, image(cc, b)?);
    let o = pin([mid(pa[0]), mid(pa[1])]);
    let tt = ispan(a, b);
    let (bx, v) = ijet(kind, c.ieval(tt), c.ideriv(tt))?;
    Some(half * icross(o, sub(pb, pa)) + half * icross(sub(bx, o), v) * (ipt(b) - ipt(a)))
}

/// Pieces of an adaptive area enclosure.
const AREA_PIECES: usize = 12_000;

/// Certified sign of the sum of the Green terms of directed generic curves
/// and the term `rest` of the others, by splitting the pieces that
/// contribute most to the uncertainty: a curve that turns sharply somewhere
/// (surfaces nearly tangent near a point of it) needs short pieces only
/// there.
pub fn area_sign_adaptive(curves: &[(&CCurve, bool)], rest: Interval) -> Option<bool> {
    struct Piece {
        curve: usize,
        a: f64,
        b: f64,
        term: Option<Interval>,
    }
    let weight = |p: &Piece| match p.term {
        Some(x) if x.width().is_finite() => x.width(),
        _ => f64::INFINITY,
    };
    let term = |k: usize, a: f64, b: f64| {
        let (cc, fwd) = curves[k];
        let x = green(cc, a, b)?;
        Some(if fwd { x } else { -x })
    };
    let mut fixed = rest;
    let mut pieces = Vec::new();
    for (k, &(cc, fwd)) in curves.iter().enumerate() {
        let x = connectors(cc)?;
        fixed = fixed + if fwd { x } else { -x };
        let (t0, t1) = range(cc);
        for i in 0..32 {
            let at = |i: u32| t0 + (t1 - t0) * f64::from(i) / 32.0;
            let (a, b) = (at(i), if i == 31 { t1 } else { at(i + 1) });
            pieces.push(Piece {
                curve: k,
                a,
                b,
                term: term(k, a, b),
            });
        }
    }
    while pieces.len() < AREA_PIECES {
        let total = pieces.iter().try_fold(fixed, |sum, p| {
            let x = p.term?;
            x.width().is_finite().then(|| sum + x)
        });
        if let Some(sum) = total {
            if sum.lo() > 0.0 {
                return Some(true);
            }
            if sum.hi() < 0.0 {
                return Some(false);
            }
        }
        // Split every piece within a factor of the widest.
        let widest = pieces.iter().map(weight).fold(0.0, f64::max);
        let before = pieces.len();
        let mut next = Vec::with_capacity(2 * before);
        for p in pieces {
            let m = 0.5 * (p.a + p.b);
            if weight(&p) < 0.1 * widest || m <= p.a || m >= p.b {
                next.push(p);
                continue;
            }
            for (a, b) in [(p.a, m), (m, p.b)] {
                next.push(Piece {
                    curve: p.curve,
                    a,
                    b,
                    term: term(p.curve, a, b),
                });
            }
        }
        if next.len() == before {
            return None;
        }
        pieces = next;
    }
    None
}

/// Chart length.
pub fn chart_len(cc: &CCurve) -> f64 {
    polygon(cc, 16)
        .windows(2)
        .map(|w| ((w[1][0] - w[0][0]).powi(2) + (w[1][1] - w[0][1]).powi(2)).sqrt())
        .sum()
}

/// Certified crossing parity of the horizontal ray from `q` (see the module
/// documentation).
pub fn crossings(cc: &CCurve, q: P2) -> Result<usize, ()> {
    let &CCurve::Gen {
        ref c,
        kind,
        t0,
        t1,
        p0,
        p1,
    } = cc
    else {
        return Err(());
    };
    let mut stack: Vec<(f64, f64, P2, P2, u32)> = vec![(t0, t1, p0, p1, 0)];
    let mut n = 0usize;
    let mut work = 0usize;
    while let Some((a, b, pa, pb, depth)) = stack.pop() {
        work += 1;
        if work > MAX_PIECES {
            return Err(());
        }
        let bx = kind.ibox(c.ieval(ispan(a, b)));
        let split = |stack: &mut Vec<(f64, f64, P2, P2, u32)>| -> Result<(), ()> {
            if depth >= MAX_DEPTH {
                return Err(());
            }
            let m = 0.5 * (a + b);
            if m <= a || m >= b {
                return Err(());
            }
            let pm = kind.map(c.eval(m));
            stack.push((m, b, pm, pb, depth + 1));
            stack.push((a, m, pa, pm, depth + 1));
            Ok(())
        };
        let Some([bu, bv]) = bx else {
            split(&mut stack)?;
            continue;
        };
        let umin = bu.lo().min(pa[0]).min(pb[0]);
        let umax = bu.hi().max(pa[0]).max(pb[0]);
        let vmin = bv.lo().min(pa[1]).min(pb[1]);
        let vmax = bv.hi().max(pa[1]).max(pb[1]);
        if !(umin.is_finite() && umax.is_finite() && vmin.is_finite() && vmax.is_finite()) {
            split(&mut stack)?;
            continue;
        }
        if vmax <= q[1] || vmin > q[1] || umax < q[0] {
            continue;
        }
        if umin > q[0] {
            if (pa[1] > q[1]) != (pb[1] > q[1]) {
                n += 1;
            }
            continue;
        }
        split(&mut stack)?;
    }
    Ok(n)
}

/// Smallest `t > tmin` where the ray `m0 + t·n` meets the curve's polygon
/// (a sampling heuristic; callers verify the result). For the curve the ray
/// starts from (at share `own` of its parameters), chords near the start
/// are skipped.
pub fn ray_hit(cc: &CCurve, m0: P2, n: P2, tmin: f64, own: Option<f64>) -> Option<f64> {
    let cross = |a: P2, b: P2| a[0] * b[1] - a[1] * b[0];
    let k = 64;
    let pts = polygon(cc, k);
    let mut best: Option<f64> = None;
    for (i, w) in pts.windows(2).enumerate() {
        if let Some(at) = own {
            let start = (at * k as f64) as usize;
            if i + 6 >= start && i <= start + 5 {
                continue;
            }
        }
        let (a, b) = (w[0], w[1]);
        let d = [b[0] - a[0], b[1] - a[1]];
        let den = cross(n, d);
        if den.abs() < 1e-300 {
            continue;
        }
        let am = [a[0] - m0[0], a[1] - m0[1]];
        let t = cross(am, d) / den;
        let u = cross(am, n) / den;
        // A ray through a vertex of the polygon must not slip between two
        // chords by rounding.
        if t > tmin && (-1e-9..=1.0 + 1e-9).contains(&u) {
            best = Some(best.map_or(t, |x: f64| x.min(t)));
        }
    }
    best
}
