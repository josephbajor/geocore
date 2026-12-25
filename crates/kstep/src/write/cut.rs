//! Seams through windows: cutting a face along whole parameter lines.
//!
//! [`super::seam`] first looks for one uninterrupted seam. When every
//! position is blocked by a window of the face (staggered slots around a
//! tube), or the position is not free to choose (the outer equator of a
//! torus), the face is cut here along the stretches of a parameter line that
//! lie inside it: the seam runs from a boundary to a window, continues on
//! the window's far side, and so on. Inserting a stretch joins the two loops
//! it connects, or divides the loop it connects to itself.
//!
//! Which stretches lie inside is decided at their ends: a direction enters
//! the face when it falls strictly inside the corner that the face's
//! interior fills between the boundary arriving at the vertex and the one
//! leaving it, compared as angles in the `(u, v)` parameters.

use super::plan::{PBound, PUse, Plan, wrap};
use super::seam::{Crossing, Iso, Kind, Trace, crossings, edge_loops, uv, wrapped_diff};
use kgeom::frame::Frame;
use kmodel::brep::BrepCurve;

const PI: f64 = core::f64::consts::PI;
const TAU: f64 = core::f64::consts::TAU;

/// Angle within which a direction runs along a boundary, not into the face.
const ALONG: f64 = 1e-6;

/// The parameterization of the face being cut.
#[derive(Clone, Copy)]
pub(super) struct Chart {
    pub kind: Kind,
    pub frame: Frame,
    /// Face sense.
    pub sign: f64,
    /// Length of one unit of `v` relative to one radian of `u`.
    pub scale: f64,
}

/// Creates the seam edge on a parameter line between two vertices, in the
/// direction of increasing parameter.
pub(super) type MakeSeam<'f> = dyn Fn(&mut Plan<'_>, Iso, usize, usize) -> Option<usize> + 'f;

/// Direction of increasing parameter along an iso-line, as an angle.
fn direction(iso: Iso) -> f64 {
    match iso {
        Iso::U(_) => 0.5 * PI,
        Iso::V(_) => 0.0,
    }
}

impl Chart {
    /// Angle in the parameter plane, mirrored on a reversed face so that the
    /// interior is always on the left, of a use leaving its start
    /// (`forward`) or, looking back, arriving at its end.
    fn heading(&self, plan: &Plan<'_>, u: PUse, leaving: bool) -> f64 {
        let (ta, tb) = plan.window(u);
        let (from, to) = if leaving { (ta, tb) } else { (tb, ta) };
        let at = |t: f64| uv(self.kind, &self.frame, plan.eval(u.edge, t));
        let (u0, v0) = at(from);
        let (u1, v1) = at(from + 1e-6 * (to - from));
        let dv = match self.kind {
            Kind::Axial => (v1 - v0) / self.scale,
            _ => wrapped_diff(v1, v0),
        };
        self.sign * kcore::math::atan2(dv, wrapped_diff(u1, u0))
    }

    /// Position `(loop, use)` of the corner at vertex `h` that direction
    /// `angle` enters.
    fn corner(
        &self,
        plan: &Plan<'_>,
        loops: &[Vec<PUse>],
        h: usize,
        angle: f64,
    ) -> Option<(usize, usize)> {
        for (l, uses) in loops.iter().enumerate() {
            for (i, &out) in uses.iter().enumerate() {
                if plan.use_start(out) != Some(h) {
                    continue;
                }
                let into = uses[(i + uses.len() - 1) % uses.len()];
                let leaving = self.heading(plan, out, true);
                let width = wrap(self.heading(plan, into, false) - leaving);
                // The end of a seam that stops there: open all around.
                let width = if width <= ALONG { TAU } else { width };
                let at = wrap(self.sign * angle - leaving);
                if at > ALONG && at < width - ALONG {
                    return Some((l, i));
                }
            }
        }
        None
    }
}

/// Crossings in order along the line, each at a vertex of the plan.
fn nodes(
    plan: &mut Plan<'_>,
    fx: usize,
    mut found: Vec<Crossing>,
    periodic: bool,
) -> Vec<(usize, f64)> {
    if periodic {
        for c in &mut found {
            c.along = wrap(c.along);
        }
    }
    found.sort_by(|a, b| a.along.total_cmp(&b.along));
    let mut out: Vec<(usize, f64)> = Vec::new();
    for c in found {
        let edge = current_edge(plan, fx, &c);
        let h = plan.vertex_at(edge, c.t);
        if !out.iter().any(|n| n.0 == h) {
            out.push((h, c.along));
        }
    }
    out
}

/// The piece of a crossing's edge that holds it now (earlier crossings may
/// have split the edge).
fn current_edge(plan: &Plan<'_>, fx: usize, c: &Crossing) -> usize {
    let curve = plan.edges[c.edge].curve;
    let line = matches!(plan.curve(curve), BrepCurve::Line(_));
    edge_loops(plan, fx)
        .iter()
        .flatten()
        .map(|u| u.edge)
        .find(|&e| {
            let edge = &plan.edges[e];
            let (t0, t1) = edge.range;
            let t = if line { c.t } else { t0 + wrap(c.t - t0) };
            edge.curve == curve && (edge.ends.is_none() || (t >= t0 && t <= t1))
        })
        .unwrap_or(c.edge)
}

fn seam_use(edge: usize, forward: bool) -> PUse {
    PUse { edge, forward }
}

/// Insert the stretch from `a` to `b` on `iso` into the face's loops when it
/// lies inside the face; with `join_only`, not when it would divide a loop.
/// `None` when its edge cannot be made.
fn insert(
    plan: &mut Plan<'_>,
    fx: usize,
    chart: &Chart,
    iso: Iso,
    [a, b]: [usize; 2],
    join_only: bool,
    make: &MakeSeam<'_>,
) -> Option<()> {
    let mut loops = edge_loops(plan, fx);
    let ahead = direction(iso);
    let Some((la, ia)) = chart.corner(plan, &loops, a, ahead) else {
        return Some(());
    };
    let far = chart.corner(plan, &loops, b, ahead + PI);
    let on_boundary = loops
        .iter()
        .flatten()
        .any(|&u| plan.use_start(u) == Some(b));
    if far.is_none() && on_boundary || join_only && far.is_some_and(|f| f.0 == la) {
        return Some(());
    }
    let seam = make(plan, iso, a, b)?;
    let (go, back) = (seam_use(seam, true), seam_use(seam, false));
    let from = |uses: &[PUse], i: usize| [&uses[i..], &uses[..i]].concat();
    match far {
        // A free end: there and back.
        None => {
            loops[la].splice(ia..ia, [go, back]);
        }
        Some((lb, ib)) if lb != la => {
            let mut joined = from(&loops[la], ia);
            joined.push(go);
            joined.extend(from(&loops[lb], ib));
            joined.push(back);
            loops[la] = joined;
            loops.remove(lb);
        }
        Some((_, ib)) => {
            let around = from(&loops[la], ia);
            let n = around.len();
            let k = (ib + n - ia) % n;
            let mut first = around[..k].to_vec();
            first.push(back);
            let mut second = around[k..].to_vec();
            second.push(go);
            loops[la] = first;
            loops.push(second);
        }
    }
    plan.faces[fx].bounds = loops.into_iter().map(PBound::Edges).collect();
    Some(())
}

/// Join the two winding loops of a band (`ends`: an edge of each) through
/// the windows on `iso`. `None` when the stretches inside the face do not
/// connect them; `plan` is then partly edited.
pub(super) fn band(
    plan: &mut Plan<'_>,
    fx: usize,
    chart: &Chart,
    traces: &[Trace],
    iso: Iso,
    ends: [usize; 2],
    make: &MakeSeam<'_>,
) -> Option<()> {
    let periodic = !matches!(chart.kind, Kind::Axial);
    let found = crossings(plan, traces, chart.kind, &chart.frame, iso);
    let nodes = nodes(plan, fx, found, periodic);
    let last = nodes.len().checked_sub(1)?;
    for i in 0..nodes.len() {
        if i == last && !periodic {
            break;
        }
        let pair = [nodes[i].0, nodes[(i + 1) % nodes.len()].0];
        insert(plan, fx, chart, iso, pair, true, make)?;
    }
    let holds = |l: &[PUse], e: usize| l.iter().any(|u| u.edge == e);
    edge_loops(plan, fx)
        .iter()
        .any(|l| holds(l, ends[0]) && holds(l, ends[1]))
        .then_some(())
}

/// Cut a torus face with no winding loop along the outer equator and the
/// meridian at `u0`. `None` when their crossing is not inside the face or
/// the cut does not leave one piece; `plan` is then partly edited.
pub(super) fn whole_torus(
    plan: &mut Plan<'_>,
    fx: usize,
    chart: &Chart,
    traces: &[Trace],
    u0: f64,
    crossing: kgeom::vec::Point3,
    make: &MakeSeam<'_>,
) -> Option<()> {
    let old = plan.edges.len();
    let (equator, meridian) = (Iso::V(0.0), Iso::U(u0));
    let on_equator = crossings(plan, traces, chart.kind, &chart.frame, equator);
    let on_meridian = crossings(plan, traces, chart.kind, &chart.frame, meridian);
    let clear = |from: f64, c: &Crossing| wrapped_diff(c.along, from).abs() > 1e-6;
    if !on_equator.iter().all(|c| clear(u0, c)) || !on_meridian.iter().all(|c| clear(0.0, c)) {
        return None;
    }
    let x = plan.add_vertex(crossing);
    let mut seams = Vec::new();
    let before = nodes(plan, fx, on_equator, true);
    if before.is_empty() {
        let e = make(plan, equator, x, x)?;
        seams.push(e);
        for forward in [true, false] {
            let around = PBound::Edges(vec![seam_use(e, forward)]);
            plan.faces[fx].bounds.push(around);
        }
    } else {
        // Once around from the last crossing before the meridian.
        let u0 = wrap(u0);
        let start = before.iter().rposition(|n| n.1 < u0);
        let start = start.unwrap_or(before.len() - 1);
        let mut order = vec![before[start].0, x];
        order.extend((1..=before.len()).map(|k| before[(start + k) % before.len()].0));
        // The crossing of the two seams must be inside the face.
        chart.corner(plan, &edge_loops(plan, fx), order[0], 0.0)?;
        for w in order.windows(2) {
            insert(plan, fx, chart, equator, [w[0], w[1]], false, make)?;
        }
    }
    let mut order = vec![x];
    order.extend(nodes(plan, fx, on_meridian, true).iter().map(|n| n.0));
    order.push(x);
    for w in order.windows(2) {
        insert(plan, fx, chart, meridian, [w[0], w[1]], false, make)?;
    }
    // One piece: a single loop holds every seam. Seams are the edges on
    // curves of the plan's own; pieces of split boundary edges are not.
    seams.extend(
        (old..plan.edges.len())
            .filter(|&e| matches!(plan.edges[e].curve, super::plan::CurveRef::Own(_))),
    );
    let holding = edge_loops(plan, fx)
        .iter()
        .filter(|l| l.iter().any(|u| seams.contains(&u.edge)))
        .count();
    (holding == 1).then_some(())
}
