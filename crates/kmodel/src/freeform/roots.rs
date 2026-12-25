//! Every meeting of an edge curve with a surface.
//!
//! Both searches are exhaustive: a parameter cell is dropped only when it is
//! certified to hold no meeting, and settled only when it is certified to
//! hold exactly one. A tangency, or a meeting at the very end of the range,
//! is refused.

use super::arc::{Arc, Span};
use super::form::Form;
use super::ring::norm;
use super::{FreeformError, SplineSurface};
use crate::ssi::num::{Iv, Jet, Num};

const CELLS: usize = 100_000;

/// A transversal meeting of an edge with a surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Root {
    /// Enclosure of the edge parameter.
    pub t: Iv,
    /// Enclosure of the surface parameters, for a spline surface.
    pub uv: Option<[Iv; 2]>,
    /// Sign of the edge's rate along the natural normal, or of the form's
    /// rate along the edge.
    pub rising: bool,
}

/// Isolate the zeros of a function given by an enclosure of value and first
/// derivative over intervals; `false` for a zero with falling sign.
pub(super) fn zeros(
    f: impl Fn(Iv) -> [Iv; 2],
    (lo, hi): (f64, f64),
) -> Result<Vec<(Iv, bool)>, FreeformError> {
    let sign = |t: f64| -> i32 {
        let v = f(Iv::pt(t))[0];
        i32::from(v.lo() > 0.0) - i32::from(v.hi() < 0.0)
    };
    let refuse = Err(FreeformError::Ambiguous {
        what: "tangency or a meeting at an end",
        near: None,
    });
    let mut out: Vec<(Iv, bool)> = Vec::new();
    let mut stack = vec![(lo, hi)];
    let mut cells = 0;
    while let Some((a, b)) = stack.pop() {
        cells += 1;
        if cells > CELLS {
            return Err(FreeformError::Limit("root isolation"));
        }
        let [value, slope] = f(Iv::new(a, b));
        let half = Iv::new(-0.5, 0.5) * (Iv::pt(b) - Iv::pt(a)).scale(1.0 + 1e-12);
        let mid = 0.5 * (a + b);
        let centred = f(Iv::pt(mid))[0] + slope * half;
        if !value.has_zero() || !centred.has_zero() {
            continue;
        }
        if !slope.has_zero() {
            let (sa, sb) = (sign(a), sign(b));
            if sa * sb > 0 {
                continue;
            }
            if sa * sb < 0 {
                let (mut a, mut b) = (a, b);
                for _ in 0..80 {
                    let m = 0.5 * (a + b);
                    let s = sign(m);
                    if !(a < m && m < b) || s == 0 {
                        break;
                    }
                    if s == sa { a = m } else { b = m }
                }
                // The middle's sign may be unknown: tighten by Newton.
                let m = 0.5 * (a + b);
                let step = f(Iv::pt(m))[0].div(f(Iv::new(a, b))[1]);
                let t = Iv::new(a, b)
                    .meet(Iv::pt(m) - step)
                    .unwrap_or(Iv::new(a, b));
                out.push((t, slope.lo() > 0.0));
                continue;
            }
            if (sa == 0 && a == lo) || (sb == 0 && b == hi) {
                return refuse;
            }
        }
        // An uneven split keeps a zero off the division points.
        let m = a + 0.487_3 * (b - a);
        if !(b - a > 1e-14 * (hi - lo) && a < m && m < b) {
            return refuse;
        }
        stack.push((m, b));
        stack.push((a, m));
    }
    out.sort_by(|x, y| x.0.lo().total_cmp(&y.0.lo()));
    // A zero on a division point is seen from both sides.
    out.dedup_by(|b, a| a.0.hi() >= b.0.lo() && a.1 == b.1);
    Ok(out)
}

/// Every meeting of an edge range with an analytic surface.
pub fn arc_form(arc: &Arc, range: (f64, f64), form: &Form) -> Result<Vec<Root>, FreeformError> {
    let mut out = Vec::new();
    let spans = arc.spans(range);
    // Zeros at the joints of spans are looked for in one function.
    let locate = |t: f64| spans.iter().find(|s| s.lo <= t && t <= s.hi);
    let f = |t: Iv| -> [Iv; 2] {
        let mut sum: Option<[Iv; 2]> = None;
        for span in spans.iter().filter(|s| s.lo <= t.hi() && t.lo() <= s.hi) {
            let part = Iv::new(t.lo().max(span.lo), t.hi().min(span.hi));
            let j = form.value(arc.jet(span, Jet::<Iv, 2>::var(part)));
            sum = Some(sum.map_or(j.c, |s| [s[0].hull(j.c[0]), s[1].hull(j.c[1])]));
        }
        sum.unwrap_or([Iv::WHOLE; 2])
    };
    for (t, rising) in zeros(f, range)? {
        let Some(span) = locate(t.mid()) else {
            continue;
        };
        let side = form.nappe(arc.over(span, Iv::pt(t.mid()))[0]);
        if side.has_zero() {
            return Err(FreeformError::Ambiguous {
                what: "edge through a cone's apex",
                near: Some(arc.eval(t.mid())),
            });
        }
        if side.lo() > 0.0 {
            out.push(Root {
                t,
                uv: None,
                rising,
            });
        }
    }
    Ok(out)
}

/// Every meeting of an edge range with a spline surface. Meetings on the
/// boundary of the surface's domain are refused.
pub fn arc_surface(
    arc: &Arc,
    range: (f64, f64),
    surface: &SplineSurface,
) -> Result<Vec<Root>, FreeformError> {
    let mut stack: Vec<(Span, [Iv; 3])> = Vec::new();
    for span in arc.spans(range) {
        for patch in surface.patches() {
            let [u, v] = patch.domain();
            stack.push((span, [u, v, Iv::new(span.lo, span.hi)]));
        }
    }
    let domain = surface.domain();
    let bounds = [domain[0], domain[1], range];
    let mut out: Vec<Root> = Vec::new();
    let mut boxes: Vec<[Iv; 3]> = Vec::new();
    let mut cells = 0;
    while let Some((span, x)) = stack.pop() {
        cells += 1;
        if cells > CELLS {
            return Err(FreeformError::Limit("edge and spline surface"));
        }
        let s = surface.over([x[0], x[1]], false);
        let c = arc.over(&span, x[2]);
        if (0..3).any(|k| !(s.p[k] - c[0][k]).has_zero()) {
            continue;
        }
        if boxes
            .iter()
            .any(|b| (0..3).all(|k| b[k].lo() <= x[k].lo() && x[k].hi() <= b[k].hi()))
        {
            continue;
        }
        if let Some(found) = settle(arc, &span, surface, x, bounds) {
            if let Some((root, cell)) = found {
                let same = |r: &Root| {
                    let near = |a: Iv, b: Iv, period: Option<f64>, k: usize| {
                        let gap = (a.mid() - b.mid()).abs();
                        let width = bounds[k].1 - bounds[k].0;
                        gap < 1e-9 * width || period.is_some_and(|p| (gap - p).abs() < 1e-9 * p)
                    };
                    let (Some(a), Some(b)) = (r.uv, root.uv) else {
                        return false;
                    };
                    near(r.t, root.t, None, 2)
                        && (0..2).all(|k| near(a[k], b[k], surface.period(k), k))
                };
                if !out.iter().any(same) {
                    out.push(root);
                }
                boxes.push(cell);
            }
            continue;
        }
        let long = [
            norm(&s.d[0]).hi() * x[0].width(),
            norm(&s.d[1]).hi() * x[1].width(),
            norm(&c[1]).hi() * x[2].width(),
        ];
        let k = (0..3).fold(0, |m, k| if long[k] > long[m] { k } else { m });
        let m = x[k].lo() + 0.487_3 * x[k].width();
        let size = bounds[k].1 - bounds[k].0;
        if !(x[k].width() > 1e-13 * size && x[k].lo() < m && m < x[k].hi()) {
            return Err(FreeformError::Ambiguous {
                what: "tangency or a meeting at an end",
                near: Some(arc.eval(x[2].mid())),
            });
        }
        let (mut low, mut high) = (x, x);
        low[k] = Iv::new(x[k].lo(), m);
        high[k] = Iv::new(m, x[k].hi());
        stack.push((span, high));
        stack.push((span, low));
    }
    out.sort_by(|a, b| a.t.lo().total_cmp(&b.t.lo()));
    Ok(out)
}

/// Interval Newton (Krawczyk) on `S(u, v) − C(t)`: `Some(None)` when the box
/// holds no meeting, `Some(Some(..))` when a neighbourhood holds exactly one
/// and it is inside the bounds.
#[allow(clippy::type_complexity)]
fn settle(
    arc: &Arc,
    span: &Span,
    surface: &SplineSurface,
    x: [Iv; 3],
    bounds: [(f64, f64); 3],
) -> Option<Option<(Root, [Iv; 3])>> {
    // Widen, so that a root on the box border is still interior.
    let cell: [Iv; 3] = core::array::from_fn(|k| {
        let w = 0.25 * x[k].width();
        let (lo, hi) = if k == 2 {
            (span.lo, span.hi)
        } else {
            bounds[k]
        };
        Iv::new((x[k].lo() - w).max(lo), (x[k].hi() + w).min(hi))
    });
    let jacobian = |x: [Iv; 3]| {
        let s = surface.over([x[0], x[1]], false).d;
        let c = arc.over(span, x[2])[1];
        [s[0], s[1], c.map(|c| -c)]
    };
    let mut y = x.map(Iv::mid);
    for _ in 0..12 {
        let j = jacobian(y.map(Iv::pt)).map(|c| c.map(Iv::mid));
        let gap = surface.eval([y[0], y[1]]) - arc.eval(y[2]);
        let step = cramer(&j, gap.to_array())?;
        for k in 0..3 {
            y[k] = (y[k] - step[k]).clamp(cell[k].lo(), cell[k].hi());
        }
    }
    let enclose = |cell: [Iv; 3]| -> Option<[Iv; 3]> {
        // The mean-value form needs the segment to `y` as well.
        let j = jacobian(core::array::from_fn(|i| cell[i].hull(Iv::pt(y[i]))));
        let p = jacobian(y.map(Iv::pt)).map(|c| c.map(Iv::mid));
        let inverse: [[f64; 3]; 3] = {
            let cols = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
            let mut out = [[0.0; 3]; 3];
            for (k, e) in cols.into_iter().enumerate() {
                let c = cramer(&p, e)?;
                for i in 0..3 {
                    out[i][k] = c[i];
                }
            }
            out
        };
        let s = surface.over([Iv::pt(y[0]), Iv::pt(y[1])], false).p;
        let c = arc.over(span, Iv::pt(y[2]))[0];
        Some(core::array::from_fn(|i| {
            let mut z = Iv::pt(y[i]);
            for k in 0..3 {
                z = z - (s[k] - c[k]) * Iv::pt(inverse[i][k]);
            }
            for l in 0..3 {
                let mut e = Iv::pt(if i == l { 1.0 } else { 0.0 });
                for k in 0..3 {
                    e = e - j[l][k] * Iv::pt(inverse[i][k]);
                }
                z = z + e * (cell[l] - Iv::pt(y[l]));
            }
            z
        }))
    };
    let k = enclose(cell)?;
    if (0..3).any(|i| k[i].meet(cell[i]).is_none()) {
        return Some(None);
    }
    if !(0..3).all(|i| cell[i].lo() < k[i].lo() && k[i].hi() < cell[i].hi()) {
        return None;
    }
    // Contract a few times for a tight enclosure.
    let mut tight = k;
    for _ in 0..12 {
        let next = enclose(tight)?;
        let met: [Option<Iv>; 3] = core::array::from_fn(|i| next[i].meet(tight[i]));
        let [Some(a), Some(b), Some(c)] = met else {
            break;
        };
        let before = tight[2].width();
        tight = [a, b, c];
        if tight[2].width() > 0.5 * before {
            break;
        }
    }
    let j = jacobian(cell);
    let normal = super::ring::cross(&j[0], &j[1]);
    let rate = super::ring::dot(&normal, &j[2]);
    if rate.has_zero() {
        return None;
    }
    Some(Some((
        Root {
            t: tight[2],
            uv: Some([tight[0], tight[1]]),
            rising: rate.hi() < 0.0,
        },
        cell,
    )))
}

/// Solve `[a b c] x = g` with columns `a, b, c`.
fn cramer(m: &[[f64; 3]; 3], g: [f64; 3]) -> Option<[f64; 3]> {
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let bc = cross(m[1], m[2]);
    let det = dot(m[0], bc);
    if det == 0.0 || !det.is_finite() {
        return None;
    }
    Some([
        dot(g, bc) / det,
        dot(g, cross(m[2], m[0])) / det,
        dot(g, cross(m[0], m[1])) / det,
    ])
}
