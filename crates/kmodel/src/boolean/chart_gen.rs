//! Generic chart curves: `t ↦ map(c(t))` for carriers whose chart image is
//! neither a segment nor a circular arc (ellipses, circles on a sphere).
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
//! Tangents, curvature, areas and lengths are numerical (central
//! differences, Richardson-extrapolated polygons): they order departures and
//! signs of macroscopic areas, which only need accuracy far below the
//! angular and area tie thresholds.

use super::chart::{CCurve, P2};
use crate::numeric::ispan;

/// Subdivision depth cap of the crossing predicate.
const MAX_DEPTH: u32 = 64;
/// Work cap of the crossing predicate.
const MAX_PIECES: usize = 20_000;

fn point(cc: &CCurve, t: f64) -> P2 {
    match *cc {
        CCurve::Gen {
            c,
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
    match *cc {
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

/// Departure angle and signed curvature at the start, or backwards at the
/// end.
pub fn dart(cc: &CCurve, at_start: bool) -> (f64, f64) {
    let (t0, t1) = range(cc);
    let t = if at_start { t0 } else { t1 };
    let (d1, d2) = derivs(cc, t);
    let n = (d1[0] * d1[0] + d1[1] * d1[1]).sqrt();
    let k = if n > 0.0 {
        (d1[0] * d2[1] - d1[1] * d2[0]) / (n * n * n)
    } else {
        0.0
    };
    if at_start {
        (kcore::math::atan2(d1[1], d1[0]), k)
    } else {
        (kcore::math::atan2(-d1[1], -d1[0]), -k)
    }
}

/// Unit tangent at the parameter midpoint, in curve direction.
pub fn mid_tangent(cc: &CCurve) -> P2 {
    let (t0, t1) = range(cc);
    let (d, _) = derivs(cc, 0.5 * (t0 + t1));
    let n = (d[0] * d[0] + d[1] * d[1]).sqrt();
    if n > 0.0 {
        [d[0] / n, d[1] / n]
    } else {
        [1.0, 0.0]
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
    let CCurve::Gen {
        c,
        kind,
        t0,
        t1,
        p0,
        p1,
    } = *cc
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
/// starts from, chords near its parameter midpoint are skipped.
pub fn ray_hit(cc: &CCurve, m0: P2, n: P2, tmin: f64, own: bool) -> Option<f64> {
    let cross = |a: P2, b: P2| a[0] * b[1] - a[1] * b[0];
    let k = 64;
    let pts = polygon(cc, k);
    let mut best: Option<f64> = None;
    for (i, w) in pts.windows(2).enumerate() {
        if own && (i + 6 >= k / 2 && i <= k / 2 + 5) {
            continue;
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
        if t > tmin && (0.0..=1.0).contains(&u) {
            best = Some(best.map_or(t, |x: f64| x.min(t)));
        }
    }
    best
}
