//! Certified point inversion and distance on spline carriers.
//!
//! The search subdivides the parameter box and drops every cell whose
//! position enclosure stays farther from the point than asked. A cell is
//! settled when `½|S − p|²` is certified strictly convex over a
//! neighbourhood of it: the neighbourhood then holds exactly one nearest
//! point, whose distance is enclosed by strong convexity. No cell is dropped
//! undecided; a search that runs out of budget is refused.

use kgeom::vec::Point3;

use super::ring::{dot, minus, norm, point};
use super::{FreeformError, SplineCurve, SplineSurface};
use crate::ssi::num::{Iv, Num};

/// Cells one inversion may visit.
const CELLS: usize = 200_000;

/// Neighbourhood sizes tried, in cell widths added on each side.
const REACHES: [f64; 3] = [0.5, 4.0, 32.0];

/// A nearest point of a surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Foot {
    /// Its parameters. At a pole the parameter around it is arbitrary.
    pub uv: [f64; 2],
    /// The box in which it is the only nearest point.
    pub cell: [Iv; 2],
    /// Enclosure of the least distance over the box, which ends at the seam
    /// of a closed direction.
    pub distance: Iv,
    /// The pole the point lies at: direction and side.
    pub pole: Option<(usize, bool)>,
}

/// Every place where the surface comes within `reach` of `p`: any surface
/// point that near lies in the `cell` of one returned foot, or in a box
/// across a seam from it whose nearest point is that same foot. An empty list certifies a distance above `reach`.
pub fn on_surface(
    surface: &SplineSurface,
    p: Point3,
    reach: f64,
) -> Result<Vec<Foot>, FreeformError> {
    if !(reach > 0.0 && reach.is_finite() && p.norm().is_finite()) {
        return Err(FreeformError::Invalid("inversion input"));
    }
    let q = point(p);
    let mut feet: Vec<Foot> = Vec::new();
    // Near a pole the chart degenerates while the surface does not: points
    // within a few `reach` of a pole that is itself that near count as it.
    let mut poles = Vec::new();
    for axis in 0..2 {
        for (side, pole) in surface.poles(axis).into_iter().enumerate() {
            let Some(pole) = pole else { continue };
            let away = norm(&minus(&point(pole), &q));
            if away.lo() <= 2.0 * reach {
                let mut uv = surface.domain().map(|d| d.0);
                let bounds = surface.domain()[axis];
                uv[axis] = [bounds.0, bounds.1][side];
                poles.push((point(pole), away, uv, (axis, side == 1), false));
            }
        }
    }
    let mut cells = 0;
    let mut stack: Vec<[Iv; 2]> = surface.patches().iter().rev().map(|p| p.domain()).collect();
    while let Some(uv) = stack.pop() {
        cells += 1;
        if cells > CELLS {
            return Err(FreeformError::Limit("point inversion"));
        }
        let ders = surface.over(uv, false);
        if norm(&minus(&ders.p, &q)).lo() > reach {
            continue;
        }
        let inside = |cell: &[Iv; 2]| {
            (0..2).all(|k| cell[k].lo() <= uv[k].lo() && uv[k].hi() <= cell[k].hi())
        };
        if feet.iter().any(|foot| inside(&foot.cell)) {
            continue;
        }
        if let Some(pole) = poles
            .iter_mut()
            .find(|pole| norm(&minus(&ders.p, &pole.0)).hi() <= 4.0 * reach)
        {
            pole.4 = true;
            continue;
        }
        let settled = REACHES
            .iter()
            .find_map(|&extra| settle(surface, uv, extra, p));
        if let Some(foot) = settled {
            if foot.distance.lo() <= reach {
                feet.push(foot);
            }
            continue;
        }
        let long: [f64; 2] = core::array::from_fn(|k| norm(&ders.d[k]).hi() * uv[k].width());
        let k = usize::from(long[1] > long[0]);
        let mid = uv[k].mid();
        if !(uv[k].lo() < mid && mid < uv[k].hi()) {
            return Err(FreeformError::Ambiguous {
                what: "nearest point of a surface",
                near: Some(p),
            });
        }
        let (mut low, mut high) = (uv, uv);
        low[k] = Iv::new(uv[k].lo(), mid);
        high[k] = Iv::new(mid, uv[k].hi());
        stack.push(high);
        stack.push(low);
    }
    for (_, distance, uv, side, met) in poles {
        if met {
            feet.push(Foot {
                uv,
                cell: uv.map(Iv::pt),
                distance,
                pole: Some(side),
            });
        }
    }
    drop_held_at_seam(surface, &mut feet);
    drop_seam_copies(surface, &mut feet);
    Ok(feet)
}

/// Drop the feet of a box that ends at the seam of a closed direction where
/// the nearest point lies across it. Such a foot is held at the seam by the
/// domain's border only: its distance is the least one of its own box and
/// truly larger than that of the foot beyond, however exactly both are
/// enclosed, so comparing distances does not tell. But the seam point is
/// also a point of the box beyond, which holds exactly one nearest point.
fn drop_held_at_seam(surface: &SplineSurface, feet: &mut Vec<Foot>) {
    let domain = surface.domain();
    // The other parameter of a point at the seam.
    let across = |k: usize, x: f64| match surface.period(k) {
        Some(_) if x == domain[k].0 => Some(domain[k].1),
        Some(_) if x == domain[k].1 => Some(domain[k].0),
        _ => None,
    };
    let holds = |cell: Iv, x: f64| cell.lo() <= x && x <= cell.hi();
    // From the last: of two feet at the seam itself the first stays.
    for i in (0..feet.len()).rev() {
        let foot = feet[i];
        let beyond = |other: &Foot| {
            let other_side =
                |k: usize| across(k, foot.uv[k]).is_some_and(|x| holds(other.cell[k], x));
            other.pole.is_none()
                && (0..2).any(other_side)
                && (0..2).all(|k| other_side(k) || holds(other.cell[k], foot.uv[k]))
        };
        let held = foot.pole.is_none()
            && (feet.iter().enumerate()).any(|(j, other)| j != i && beyond(other));
        if held {
            feet.remove(i);
        }
    }
}

/// A foot on the seam of a closed direction is found from both sides.
fn drop_seam_copies(surface: &SplineSurface, feet: &mut Vec<Foot>) {
    let domain = surface.domain();
    let mut kept: Vec<Foot> = Vec::with_capacity(feet.len());
    for foot in feet.iter() {
        let copy = |other: &Foot| {
            (0..2).all(|k| {
                let width = domain[k].1 - domain[k].0;
                let gap = (foot.uv[k] - other.uv[k]).abs();
                let near = 1e-7 * width;
                gap <= near || (surface.period(k).is_some() && (gap - width).abs() <= near)
            }) && foot.distance.meet(other.distance).is_some()
        };
        if !kept.iter().any(copy) {
            kept.push(*foot);
        }
    }
    *feet = kept;
}

/// The unique nearest point of the neighbourhood `uv` widened by `extra`
/// widths, when convexity is certified there and the point is not cut off by
/// the neighbourhood's own border.
fn settle(surface: &SplineSurface, uv: [Iv; 2], extra: f64, p: Point3) -> Option<Foot> {
    let domain = surface.domain();
    let cell: [Iv; 2] = core::array::from_fn(|k| {
        let w = extra * uv[k].width();
        Iv::new(
            (uv[k].lo() - w).max(domain[k].0),
            (uv[k].hi() + w).min(domain[k].1),
        )
    });
    let least = convexity(surface, cell, p)?;
    let mut x = uv.map(Iv::mid);
    for _ in 0..40 {
        let d = surface.eval_derivs(x, 2);
        let r = d.p - p;
        let mut g = [r.dot(d.du), r.dot(d.dv)];
        let mut h = [
            d.du.dot(d.du) + r.dot(d.duu),
            d.du.dot(d.dv) + r.dot(d.duv),
            d.dv.dot(d.dv) + r.dot(d.dvv),
        ];
        // Hold a coordinate that presses against the border.
        for k in 0..2 {
            let blocked =
                (x[k] <= cell[k].lo() && g[k] > 0.0) || (x[k] >= cell[k].hi() && g[k] < 0.0);
            if blocked {
                g[k] = 0.0;
                h[1] = 0.0;
                h[2 * k] = 1.0;
            }
        }
        let det = h[0] * h[2] - h[1] * h[1];
        if det.is_nan() || det <= 0.0 {
            return None;
        }
        let step = [
            (g[0] * h[2] - g[1] * h[1]) / det,
            (g[1] * h[0] - g[0] * h[1]) / det,
        ];
        let next: [f64; 2] =
            core::array::from_fn(|k| (x[k] - step[k]).clamp(cell[k].lo(), cell[k].hi()));
        let moved = (0..2).fold(0.0_f64, |m, k| {
            m.max((next[k] - x[k]).abs() / (domain[k].1 - domain[k].0))
        });
        x = next;
        if moved < 1e-16 {
            break;
        }
    }
    let on_own_border = |k: usize| {
        (x[k] <= cell[k].lo() && cell[k].lo() > domain[k].0)
            || (x[k] >= cell[k].hi() && cell[k].hi() < domain[k].1)
    };
    if on_own_border(0) || on_own_border(1) {
        return None;
    }
    // f ≥ f(x) − |g|²/2μ, with the outward gradient at a domain side dropped.
    let d = surface.over(x.map(Iv::pt), false);
    let r = minus(&d.p, &point(p));
    let mut slack = Iv::ZERO;
    for k in 0..2 {
        let g = dot(&r, &d.d[k]);
        let g = if x[k] <= domain[k].0 {
            Iv::new(g.lo().min(0.0), g.hi().min(0.0))
        } else if x[k] >= domain[k].1 {
            Iv::new(g.lo().max(0.0), g.hi().max(0.0))
        } else {
            g
        };
        slack = slack + g.sqr();
    }
    let square = dot(&r, &r);
    let low = (Iv::pt(square.lo()) - slack.div(Iv::pt(least)))
        .lo()
        .max(0.0);
    Some(Foot {
        uv: x,
        cell,
        distance: Iv::new(Num::sqrt(Iv::pt(low)).lo(), norm(&r).hi()),
        pole: None,
    })
}

/// A certified positive lower bound of the Hessian of `½|S − p|²`.
fn convexity(surface: &SplineSurface, cell: [Iv; 2], p: Point3) -> Option<f64> {
    let d = surface.over(cell, true);
    let r = minus(&d.p, &point(p));
    let a = dot(&d.d[0], &d.d[0]) + dot(&r, &d.dd[0]);
    let b = dot(&d.d[0], &d.d[1]) + dot(&r, &d.dd[1]);
    let c = dot(&d.d[1], &d.d[1]) + dot(&r, &d.dd[2]);
    let det = a * c - b.sqr();
    if !(a.lo() > 0.0 && c.lo() > 0.0 && det.lo() > 0.0) {
        return None;
    }
    let least = Iv::pt(det.lo()).div(Iv::pt(a.hi()) + Iv::pt(c.hi())).lo();
    (least > 0.0 && least.is_finite()).then_some(least)
}

/// Every place where the curve comes within `reach` of `p`, as
/// `(parameter, cell, distance)`; the counterpart of [`on_surface`].
pub fn on_curve(
    curve: &SplineCurve,
    p: Point3,
    reach: f64,
) -> Result<Vec<(f64, Iv, Iv)>, FreeformError> {
    if !(reach > 0.0 && reach.is_finite() && p.norm().is_finite()) {
        return Err(FreeformError::Invalid("inversion input"));
    }
    let q = point(p);
    let (start, end) = curve.domain();
    let mut feet: Vec<(f64, Iv, Iv)> = Vec::new();
    let mut stack: Vec<Iv> = curve
        .pieces()
        .iter()
        .rev()
        .map(|piece| Iv::new(piece.a, piece.b))
        .collect();
    let mut cells = 0;
    while let Some(t) = stack.pop() {
        cells += 1;
        if cells > CELLS {
            return Err(FreeformError::Limit("point inversion"));
        }
        if norm(&minus(&curve.over(t)[0], &q)).lo() > reach
            || feet
                .iter()
                .any(|(_, cell, _)| cell.lo() <= t.lo() && t.hi() <= cell.hi())
        {
            continue;
        }
        let settled = REACHES.iter().find_map(|&extra| {
            let w = extra * t.width();
            let cell = Iv::new((t.lo() - w).max(start), (t.hi() + w).min(end));
            settle_1(curve, t.mid(), cell, p)
        });
        if let Some(foot) = settled {
            let holds = |cell: &Iv, t: f64| cell.lo() <= t && t <= cell.hi();
            // A cell holds one nearest point: another one in it is the same.
            let known = |f: &(f64, Iv, Iv)| holds(&foot.1, f.0) || holds(&f.1, foot.0);
            if foot.2.lo() <= reach && !feet.iter().any(known) {
                feet.push(foot);
            }
            continue;
        }
        let mid = t.mid();
        if !(t.lo() < mid && mid < t.hi()) {
            return Err(FreeformError::Ambiguous {
                what: "nearest point of a curve",
                near: Some(p),
            });
        }
        stack.push(Iv::new(mid, t.hi()));
        stack.push(Iv::new(t.lo(), mid));
    }
    if let Some(period) = curve.period() {
        // The start of a closed curve is found again at its end.
        let near = 1e-7 * period;
        let first = feet.iter().any(|f| f.0 - start <= near);
        feet.retain(|f| !(first && end - f.0 <= near));
    }
    Ok(feet)
}

fn settle_1(curve: &SplineCurve, from: f64, cell: Iv, p: Point3) -> Option<(f64, Iv, Iv)> {
    let q = point(p);
    let (start, end) = curve.domain();
    let d = curve.over(cell);
    let bend = dot(&d[1], &d[1]) + dot(&minus(&d[0], &q), &d[2]);
    if bend.lo().is_nan() || bend.lo() <= 0.0 {
        return None;
    }
    let mut t = from;
    for _ in 0..40 {
        let d = curve.eval_derivs(t, 2).d;
        let r = d[0] - p;
        let h = d[1].dot(d[1]) + r.dot(d[2]);
        if h.is_nan() || h <= 0.0 {
            return None;
        }
        let next = (t - r.dot(d[1]) / h).clamp(cell.lo(), cell.hi());
        let moved = (next - t).abs();
        t = next;
        if moved <= 1e-16 * (end - start) {
            break;
        }
    }
    if (t <= cell.lo() && cell.lo() > start) || (t >= cell.hi() && cell.hi() < end) {
        return None;
    }
    let d = curve.over(Iv::pt(t));
    let r = minus(&d[0], &q);
    let g = dot(&r, &d[1]);
    let g = if t <= start {
        Iv::new(g.lo().min(0.0), g.hi().min(0.0))
    } else if t >= end {
        Iv::new(g.lo().max(0.0), g.hi().max(0.0))
    } else {
        g
    };
    let low = (Iv::pt(dot(&r, &r).lo()) - g.sqr().div(Iv::pt(bend.lo())))
        .lo()
        .max(0.0);
    let distance = Iv::new(Num::sqrt(Iv::pt(low)).lo(), norm(&r).hi());
    Some((t, cell, distance))
}

/// Enclosure of the distance from `p` to the whole surface, no wider than
/// `width` (absolute).
pub fn distance(surface: &SplineSurface, p: Point3, width: f64) -> Result<Iv, FreeformError> {
    if !(width > 0.0 && p.norm().is_finite()) {
        return Err(FreeformError::Invalid("distance input"));
    }
    let q = point(p);
    let patches = surface.patches();
    // Distance along the direction to the middle of the cell: its error is
    // of second order in the cell size.
    let low = |k: usize, uv: [Iv; 2]| {
        let away = surface.eval(uv.map(Iv::mid)) - p;
        let Some(n) = away.normalized() else {
            return 0.0;
        };
        let n = point(n);
        (patches[k].height_over(uv, &q, &n).div(norm(&n)))
            .lo()
            .max(0.0)
    };
    let at = |uv: [Iv; 2]| {
        let mid = uv.map(|x| Iv::pt(x.mid()));
        norm(&minus(&surface.over(mid, false).p, &q)).hi()
    };
    let mut above = f64::INFINITY;
    let mut open: Vec<(usize, [Iv; 2], f64)> = Vec::new();
    for (k, patch) in patches.iter().enumerate() {
        let uv = patch.domain();
        above = above.min(at(uv));
        open.push((k, uv, low(k, uv)));
    }
    let mut below = f64::INFINITY;
    let mut cells = 0;
    let mut settled: Vec<[Iv; 2]> = Vec::new();
    while let Some((patch, uv, least)) = open.pop() {
        cells += 1;
        if cells > CELLS {
            return Err(FreeformError::Limit("distance to a surface"));
        }
        if least >= above - width {
            below = below.min(least);
            continue;
        }
        let inside = |cell: &[Iv; 2]| {
            (0..2).all(|k| cell[k].lo() <= uv[k].lo() && uv[k].hi() <= cell[k].hi())
        };
        if settled.iter().any(inside) {
            continue;
        }
        if let Some(foot) = settle(surface, uv, REACHES[0], p) {
            above = above.min(foot.distance.hi());
            below = below.min(foot.distance.lo());
            settled.push(foot.cell);
            continue;
        }
        let d = surface.over(uv, false);
        let long: [f64; 2] = core::array::from_fn(|k| norm(&d.d[k]).hi() * uv[k].width());
        let k = usize::from(long[1] > long[0]);
        let mid = uv[k].mid();
        if !(uv[k].lo() < mid && mid < uv[k].hi()) {
            below = below.min(least);
            continue;
        }
        let mut parts = [uv, uv];
        parts[0][k] = Iv::new(uv[k].lo(), mid);
        parts[1][k] = Iv::new(mid, uv[k].hi());
        let mut parts = parts.map(|part| {
            above = above.min(at(part));
            (patch, part, low(patch, part))
        });
        // Nearer half last, so that it is searched first.
        if parts[0].2 < parts[1].2 {
            parts.swap(0, 1);
        }
        open.extend(parts);
    }
    if above - below > width {
        return Err(FreeformError::Limit("distance to a surface"));
    }
    Ok(Iv::new(below.min(above), above))
}
