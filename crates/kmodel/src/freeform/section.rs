//! The complete meeting of a spline surface with an analytic surface.
//!
//! On the parameter domain the meeting is the zero set of the scalar
//! `g(u, v) = F(S(u, v))`. The domain is divided until every cell either is
//! certified free of zeros, or has one partial derivative of `g` of certified
//! sign and at most one, certified transversal, zero on each side. In such a
//! cell the zero set is a graph over the other parameter, so consecutive
//! crossings of its sides are joined by exactly one arc and there is nothing
//! else. The arcs are chained over the cells; every crossing must be shared
//! by exactly two arcs or lie on the border of the surface.
//!
//! A singular point of the meeting (tangency) never settles and is refused.
//!
//! The components are carried by [`SplineCurve`]s ([`fit`]): the surfaces
//! have no closed-form fibre that a small exact carrier could store, while a
//! spline with a certified distance from both surfaces is what every
//! consumer of an edge needs. No further edge class is therefore needed.

use kgeom::nurbs::NurbsCurve;
use kgeom::vec::{Point3, Vec3};

use super::arc::Arc;
use super::form::Form;
use super::ring::Ring;
use super::roots::zeros;
use super::trace::{Trace, trace_curve};
use super::{FreeformError, SplineCurve, SplineSurface};
use crate::ssi::num::{Iv, Jet};

const CELLS: usize = 200_000;

/// Parameters that far apart, relative to the domain, are one crossing.
const SAME: f64 = 1e-10;

/// One connected component of the meeting.
#[derive(Debug, Clone, PartialEq)]
pub struct Component {
    /// Points of the component in order, as in-domain surface parameters;
    /// between two of them the component is a monotone graph inside `cells`.
    pub points: Vec<[f64; 2]>,
    /// The cell of each arc between consecutive points.
    pub cells: Vec<[Iv; 2]>,
    /// Whether the last point joins the first.
    pub closed: bool,
}

/// Every component of the meeting of `surface` with the form's surface.
pub fn section(surface: &SplineSurface, form: &Form) -> Result<Vec<Component>, FreeformError> {
    let g = Scalar { surface, form };
    let mut arcs: Vec<([[f64; 2]; 2], [Iv; 2])> = Vec::new();
    let mut stack: Vec<[Iv; 2]> = surface.patches().iter().map(|p| p.domain()).collect();
    let domain = surface.domain();
    let width = domain.map(|d| d.1 - d.0);
    let mut cells = 0;
    while let Some(cell) = stack.pop() {
        cells += 1;
        if cells > CELLS {
            return Err(FreeformError::Limit("surface section"));
        }
        let [value, gu, gv] = g.over(cell);
        let at = g.over(cell.map(|x| Iv::pt(x.mid())))[0];
        let half = cell.map(|x| Iv::new(-0.5, 0.5) * Iv::pt(x.width() * (1.0 + 1e-12)));
        let centred = at + gu * half[0] + gv * half[1];
        if !value.has_zero() || !centred.has_zero() {
            continue;
        }
        let across = [gv, gu].iter().position(|d| !d.has_zero());
        if let Some(over) = across
            && let Some(found) = g.arcs(cell, over)
        {
            arcs.extend(found.into_iter().map(|ends| (ends, cell)));
            continue;
        }
        let k = usize::from(cell[1].width() / width[1] > cell[0].width() / width[0]);
        let m = cell[k].lo() + 0.487_3 * cell[k].width();
        if cell[k].width() < 1e-7 * width[k] {
            return Err(FreeformError::Ambiguous {
                what: "singular point of a section",
                near: Some(surface.eval(cell.map(Iv::mid))),
            });
        }
        let (mut low, mut high) = (cell, cell);
        low[k] = Iv::new(cell[k].lo(), m);
        high[k] = Iv::new(m, cell[k].hi());
        stack.push(high);
        stack.push(low);
    }
    let components = chain(surface, arcs)?;
    let mut out = Vec::with_capacity(components.len());
    for component in components {
        // A component never changes nappe: it would pass the apex, where
        // the form is singular.
        let p = component.points[0];
        let side = form.nappe(surface.over(p.map(Iv::pt), false).p);
        if side.has_zero() {
            return Err(FreeformError::Ambiguous {
                what: "section through a cone's apex",
                near: Some(surface.eval(p)),
            });
        }
        if side.lo() > 0.0 {
            out.push(component);
        }
    }
    Ok(out)
}

struct Scalar<'a> {
    surface: &'a SplineSurface,
    form: &'a Form,
}

impl Scalar<'_> {
    /// `g, g_u, g_v` over a cell.
    fn over(&self, uv: [Iv; 2]) -> [Iv; 3] {
        let d = self.surface.over(uv, false);
        let along = |k: usize| {
            let p = core::array::from_fn(|i| {
                let mut j = Jet::<Iv, 2>::of(d.p[i]);
                j.c[1] = d.d[k][i];
                j
            });
            self.form.value(p)
        };
        let (u, v) = (along(0), along(1));
        [u.c[0], u.c[1], v.c[1]]
    }

    /// The arcs of a cell in which the zero set is a graph over parameter
    /// `over`; `None` when a side is not decided.
    fn arcs(&self, cell: [Iv; 2], over: usize) -> Option<Vec<[[f64; 2]; 2]>> {
        let mut found: Vec<[f64; 2]> = Vec::new();
        for axis in 0..2 {
            for end in [cell[axis].lo(), cell[axis].hi()] {
                let f = |t: Iv| {
                    let mut uv = [Iv::pt(end); 2];
                    uv[1 - axis] = t;
                    let g = self.over(uv);
                    [g[0], g[2 - axis]]
                };
                let range = (cell[1 - axis].lo(), cell[1 - axis].hi());
                for (t, _) in side_zeros(f, range)? {
                    let mut uv = [end; 2];
                    uv[1 - axis] = t;
                    found.push(uv);
                }
            }
        }
        if found.len() % 2 == 1 {
            return None;
        }
        found.sort_by(|a, b| a[over].total_cmp(&b[over]));
        Some(found.chunks(2).map(|c| [c[0], c[1]]).collect())
    }
}

/// Zeros on a side of a cell. The ends must have certified signs.
fn side_zeros(f: impl Fn(Iv) -> [Iv; 2], range: (f64, f64)) -> Option<Vec<(f64, bool)>> {
    if f(Iv::pt(range.0))[0].has_zero() || f(Iv::pt(range.1))[0].has_zero() {
        return None;
    }
    let [value, slope] = f(Iv::new(range.0, range.1));
    let half = Iv::new(-0.5, 0.5) * Iv::pt((range.1 - range.0) * (1.0 + 1e-12));
    let centred = f(Iv::pt(0.5 * (range.0 + range.1)))[0] + slope * half;
    if !value.has_zero() || !centred.has_zero() {
        return Some(Vec::new());
    }
    if slope.has_zero() {
        // Not monotone yet: a further division of the cell is cheaper than
        // an isolation here.
        return None;
    }
    let found = zeros(f, range).ok()?;
    Some(found.into_iter().map(|(t, up)| (t.mid(), up)).collect())
}

/// Join arcs that share a crossing.
fn chain(
    surface: &SplineSurface,
    arcs: Vec<([[f64; 2]; 2], [Iv; 2])>,
) -> Result<Vec<Component>, FreeformError> {
    let domain = surface.domain();
    let width = domain.map(|d| d.1 - d.0);
    let near = |a: [f64; 2], b: [f64; 2]| {
        (0..2).all(|k| {
            let gap = (a[k] - b[k]).abs();
            gap <= SAME * width[k]
                || surface.period(k).is_some() && (gap - width[k]).abs() <= SAME * width[k]
        })
    };
    let border = |p: [f64; 2]| {
        (0..2).any(|k| {
            surface.period(k).is_none()
                && surface.poles(k).iter().all(Option::is_none)
                && (p[k] == domain[k].0 || p[k] == domain[k].1)
        })
    };
    // Partner of every arc end, found through a sort on the first parameter
    // folded over the seam.
    let mut ends: Vec<(f64, usize)> = arcs
        .iter()
        .enumerate()
        .flat_map(|(i, (e, _))| [(e[0], 2 * i), (e[1], 2 * i + 1)])
        .map(|(p, i)| {
            let x = if surface.period(0).is_some() && domain[0].1 - p[0] <= SAME * width[0] {
                domain[0].0
            } else {
                p[0]
            };
            (x, i)
        })
        .collect();
    ends.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let point = |i: usize| arcs[i / 2].0[i % 2];
    let mut partner: Vec<Option<usize>> = vec![None; ends.len()];
    let unsure = |p: [f64; 2]| FreeformError::Ambiguous {
        what: "crossings of a section too close to tell apart",
        near: Some(surface.eval(p)),
    };
    for (n, &(x, i)) in ends.iter().enumerate() {
        for &(y, j) in ends[n + 1..]
            .iter()
            .take_while(|e| e.0 - x <= SAME * width[0])
        {
            let _ = y;
            if near(point(i), point(j)) {
                if partner[i].is_some() || partner[j].is_some() {
                    return Err(unsure(point(i)));
                }
                (partner[i], partner[j]) = (Some(j), Some(i));
            }
        }
        if partner[i].is_none() && !border(point(i)) {
            return Err(unsure(point(i)));
        }
    }
    let mut used = vec![false; arcs.len()];
    let mut out = Vec::new();
    let free: Vec<usize> = (0..partner.len())
        .filter(|&i| partner[i].is_none())
        .collect();
    let starts = free.into_iter().chain((0..arcs.len()).map(|i| 2 * i));
    for start in starts {
        if used[start / 2] {
            continue;
        }
        let mut component = Component {
            points: vec![point(start)],
            cells: Vec::new(),
            closed: false,
        };
        let mut at = start;
        loop {
            used[at / 2] = true;
            component.cells.push(arcs[at / 2].1);
            let leave = at ^ 1;
            match partner[leave] {
                Some(next) if next == start => {
                    component.closed = true;
                    break;
                }
                Some(next) => {
                    component.points.push(point(next));
                    at = next;
                }
                None => {
                    component.points.push(point(leave));
                    break;
                }
            }
        }
        out.push(component);
    }
    Ok(out)
}

/// A component as an edge carrier.
#[derive(Debug, Clone, PartialEq)]
pub struct Fitted {
    /// The carrier; closed when the component is.
    pub curve: SplineCurve,
    /// Its path on the spline surface.
    pub trace: Trace,
    /// Certified bound of its distance from the analytic surface.
    pub form_deviation: f64,
}

/// Carry a component by a quintic spline that passes through points of the
/// meeting with its tangent and curvature, refined until its certified
/// distance from both surfaces is at most `tol`. The parameter is arc
/// length up to the fit error.
pub fn fit(
    surface: &SplineSurface,
    form: &Form,
    component: &Component,
    tol: f64,
) -> Result<Fitted, FreeformError> {
    const MOST: usize = 1024;
    let mut nodes = Vec::with_capacity(component.points.len() + 1);
    let cuts = surface.cuts();
    let count = component.cells.len();
    for (i, &p) in component.points.iter().enumerate() {
        // The patches before and after may bend differently.
        let after = component.cells[i.min(count - 1)];
        let before = match (i, component.closed) {
            (0, true) => component.cells[count - 1],
            (0, false) => after,
            _ => component.cells[i - 1],
        };
        let mut node = Node::at(surface, form, p, after.map(Iv::mid))?;
        node.k[0] = Node::at(surface, form, p, before.map(Iv::mid))?.k[1];
        node.keep = (0..2).any(|k| cuts[k].contains(&p[k]));
        nodes.push(node);
    }
    if component.closed {
        nodes.push(nodes[0]);
    }
    for i in 1..nodes.len() {
        let chord = nodes[i].p - nodes[i - 1].p;
        if nodes[i].t.dot(chord) < 0.0 {
            nodes[i].t = -nodes[i].t;
        }
        if i == 1 && nodes[0].t.dot(chord) < 0.0 {
            nodes[0].t = -nodes[0].t;
        }
    }
    let mut nodes = spread(surface, form, nodes)?;
    loop {
        if component.closed {
            let last = nodes.len() - 1;
            nodes[last] = nodes[0];
        }
        let curve = hermite(&nodes)?;
        let arc = Arc::Spline(std::sync::Arc::new(curve.clone()));
        let form_deviation = form.deviation(&arc, curve.domain(), 0.25 * tol);
        if let Some(form_deviation) = form_deviation.filter(|d| *d <= tol)
            && let Ok(trace) = trace_curve(surface, &curve, tol, 0.1 * tol)
        {
            return Ok(Fitted {
                curve,
                trace,
                form_deviation,
            });
        }
        if nodes.len() > MOST {
            return Err(FreeformError::Limit("carrier of a section"));
        }
        let mut finer = Vec::with_capacity(2 * nodes.len());
        for pair in nodes.windows(2) {
            finer.push(pair[0]);
            finer.push(between(surface, form, &pair[0], &pair[1])?);
        }
        finer.extend(nodes.last());
        nodes = finer;
    }
}

/// A point of the meeting with unit tangent and the curvature vectors on
/// the two sides of it.
#[derive(Debug, Clone, Copy)]
struct Node {
    uv: [f64; 2],
    p: Point3,
    t: Vec3,
    k: [Vec3; 2],
    /// On a patch border, where the carrier may only be once smooth.
    keep: bool,
}

impl Node {
    /// The node at `uv` as seen from the patch that holds `inside`.
    fn at(
        surface: &SplineSurface,
        form: &Form,
        uv: [f64; 2],
        inside: [f64; 2],
    ) -> Result<Node, FreeformError> {
        let cell = core::array::from_fn(|k| surface.cell_at(k, inside[k]));
        let patch = &surface.patches()[surface.patch_index(cell)];
        // A seam crossing belongs to both ends of the domain.
        let at: [f64; 2] = core::array::from_fn(|k| {
            let (lo, hi) = surface.domain()[k];
            let far = surface.period(k).is_some() && (uv[k] - inside[k]).abs() > 0.5 * (hi - lo);
            let x = if !far {
                uv[k]
            } else if uv[k] > inside[k] {
                lo
            } else {
                hi
            };
            x.clamp(patch.a[k], patch.b[k])
        });
        let e = patch.ders(at.map(Iv::pt), true);
        let v = |x: [Iv; 3]| Vec3::new(x[0].mid(), x[1].mid(), x[2].mid());
        let d = kgeom::surface::SurfaceDerivs {
            p: v(e.p),
            du: v(e.d[0]),
            dv: v(e.d[1]),
            duu: v(e.dd[0]),
            duv: v(e.dd[1]),
            dvv: v(e.dd[2]),
        };
        let n = d.du.cross(d.dv);
        // Gradient and second rate of the form from jets along lines.
        let p = d.p.to_array().map(Iv::pt);
        let along = |v: Vec3| {
            let v = v.to_array();
            let line = core::array::from_fn(|k| {
                let mut j = Jet::<Iv, 3>::of(p[k]);
                j.c[1] = Iv::pt(v[k]);
                j
            });
            form.value(line)
        };
        let unit = |k: usize| Vec3::from_array(core::array::from_fn(|i| f64::from(i == k)));
        let m = Vec3::from_array(core::array::from_fn(|k| along(unit(k)).c[1].mid()));
        let singular = FreeformError::Ambiguous {
            what: "singular point of a section",
            near: Some(d.p),
        };
        let t = n.cross(m).normalized().ok_or(singular)?;
        // t = a S_u + b S_v.
        let (e, f, g) = (d.du.dot(d.du), d.du.dot(d.dv), d.dv.dot(d.dv));
        let det = e * g - f * f;
        let (x, y) = (t.dot(d.du), t.dot(d.dv));
        let (a, b) = ((x * g - y * f) / det, (y * e - x * f) / det);
        let bend = (d.duu * (a * a) + d.duv * (2.0 * a * b) + d.dvv * (b * b)).dot(n);
        let other = -2.0 * along(t).c[2].mid();
        // k ⟂ t, n·k = bend, m·k = other.
        let volume = t.dot(n.cross(m));
        let k = (m.cross(t) * bend + t.cross(n) * other) / volume;
        if !(k.norm().is_finite() && det > 0.0) {
            return Err(singular);
        }
        Ok(Node {
            uv,
            p: d.p,
            t,
            k: [k; 2],
            keep: false,
        })
    }
}

/// The meeting point halfway between two neighbours: on the plane through
/// the middle of their chord.
fn between(
    surface: &SplineSurface,
    form: &Form,
    a: &Node,
    b: &Node,
) -> Result<Node, FreeformError> {
    let lost = FreeformError::Ambiguous {
        what: "carrier of a section",
        near: Some(a.p),
    };
    let chord = (b.p - a.p).normalized().ok_or(lost)?;
    let middle = (a.p + b.p) * 0.5;
    let mut uv: [f64; 2] = core::array::from_fn(|k| {
        let mut gap = b.uv[k] - a.uv[k];
        if let Some(period) = surface.period(k) {
            gap -= (gap / period).round() * period;
        }
        a.uv[k] + 0.5 * gap
    });
    for _ in 0..30 {
        let d = surface.eval_derivs(uv, 1);
        let value = |v: Vec3| {
            let line = core::array::from_fn(|k| {
                let mut j = Jet::<Iv, 2>::of(Iv::pt(d.p.to_array()[k]));
                j.c[1] = Iv::pt(v.to_array()[k]);
                j
            });
            form.value(line)
        };
        let (gu, gv) = (value(d.du), value(d.dv));
        let f = [gu.c[0].mid(), (d.p - middle).dot(chord)];
        let m = [
            [gu.c[1].mid(), gv.c[1].mid()],
            [d.du.dot(chord), d.dv.dot(chord)],
        ];
        let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
        let step = [
            (f[0] * m[1][1] - f[1] * m[0][1]) / det,
            (f[1] * m[0][0] - f[0] * m[1][0]) / det,
        ];
        if !(step[0].is_finite() && step[1].is_finite()) {
            return Err(lost);
        }
        let mut moved = 0.0_f64;
        for k in 0..2 {
            let (lo, hi) = surface.domain()[k];
            uv[k] -= step[k];
            if surface.period(k).is_none() {
                uv[k] = uv[k].clamp(lo, hi);
            }
            moved = moved.max(step[k].abs() / (hi - lo));
        }
        if moved < 1e-15 {
            break;
        }
    }
    let uv = surface.wrapped(uv);
    let mut node = Node::at(surface, form, uv, uv)?;
    let half = 0.5 * (b.p - a.p).norm();
    if (node.p - middle).norm() > half {
        return Err(lost);
    }
    if node.t.dot(chord) < 0.0 {
        node.t = -node.t;
    }
    Ok(node)
}

/// Even out the spacing: cells leave crossings arbitrarily close together,
/// and long arcs without any.
fn spread(
    surface: &SplineSurface,
    form: &Form,
    nodes: Vec<Node>,
) -> Result<Vec<Node>, FreeformError> {
    let turn = |a: &Node, b: &Node| {
        let h = (b.p - a.p).norm();
        h * a.k[1].norm().max(b.k[0].norm()) + (b.t - a.t).norm()
    };
    let mut fine: Vec<Node> = Vec::with_capacity(nodes.len());
    let mut stack: Vec<Node> = nodes.into_iter().rev().collect();
    fine.extend(stack.pop());
    while let (Some(&a), Some(&b)) = (fine.last(), stack.last()) {
        if fine.len() + stack.len() > 100_000 {
            return Err(FreeformError::Limit("carrier of a section"));
        }
        if turn(&a, &b) > 0.8 {
            stack.push(between(surface, form, &a, &b)?);
        } else {
            fine.push(b);
            stack.pop();
        }
    }
    // Drop nodes while the joined step stays moderate.
    let total: f64 = fine.windows(2).map(|w| (w[1].p - w[0].p).norm()).sum();
    let mut out: Vec<Node> = vec![fine[0]];
    for i in 1..fine.len() {
        let last = out[out.len() - 1];
        let end = i + 1 == fine.len();
        let far = |n: &Node| turn(&last, n) > 0.4 || (n.p - last.p).norm() > 0.1 * total;
        if end || fine[i].keep || far(&fine[i]) || far(&fine[i + 1]) {
            out.push(fine[i]);
        }
    }
    // A last step much shorter than its neighbour.
    let n = out.len();
    if n > 3
        && !out[n - 2].keep
        && (out[n - 1].p - out[n - 2].p).norm() < 0.1 * (out[n - 2].p - out[n - 3].p).norm()
    {
        out.remove(n - 2);
    }
    Ok(out)
}

/// The quintic Hermite spline through the nodes in arc-length measure.
fn hermite(nodes: &[Node]) -> Result<SplineCurve, FreeformError> {
    let mut knots = vec![0.0; 6];
    let mut points = vec![nodes[0].p];
    let mut at = 0.0;
    for pair in nodes.windows(2) {
        let (a, b) = (&pair[0], &pair[1]);
        let h = arc_length(a, b);
        points.extend([
            a.p + a.t * (h / 5.0),
            a.p + a.t * (2.0 * h / 5.0) + a.k[1] * (h * h / 20.0),
            b.p - b.t * (2.0 * h / 5.0) + b.k[0] * (h * h / 20.0),
            b.p - b.t * (h / 5.0),
            b.p,
        ]);
        at += h;
        knots.extend([at; 5]);
    }
    knots.push(at);
    NurbsCurve::new(5, knots, points, None)
        .map_err(|_| FreeformError::Invalid("carrier of a section"))
        .and_then(SplineCurve::new)
}

/// Length between two nodes: the step for which the quintic keeps unit
/// speed in the middle.
fn arc_length(a: &Node, b: &Node) -> f64 {
    let mut h = (b.p - a.p).norm();
    for _ in 0..20 {
        // Mid derivative of the quintic Hermite segment.
        let d = (b.p - a.p) * (1.875 / h) - (a.t + b.t) * 0.4375 + (b.k[0] - a.k[1]) * (h / 32.0);
        let next = h * (1.0 + (d.norm() - 1.0) / 1.875);
        if !(next.is_finite() && next > 0.0) {
            break;
        }
        let done = (next - h).abs() <= 1e-15 * h;
        h = next;
        if done {
            break;
        }
    }
    h
}
