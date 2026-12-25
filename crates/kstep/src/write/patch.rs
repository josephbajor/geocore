//! Seams of faces on closed spline surfaces.
//!
//! A spline surface may close in one or both parameter directions, and an
//! open direction may end in poles, so the cases are those of
//! [`super::seam`]: a band between two winding loops, a cap around a pole,
//! a face around both poles, a face around both directions, and a disc. The
//! parameters here are inverted from points, with the closed direction as
//! `u`, scaled to one turn, whichever of the surface's own it is.
//!
//! A B-spline surface has its parameter seam where its control net starts,
//! and nothing may cross it. The face therefore gets a copy of the surface
//! whose net starts at the seam (or, for a disc, somewhere outside the
//! face): the net is cut there by knot insertion and its two halves change
//! places, which keeps the surface.

use std::sync::Arc;

use kgeom::curve::Curve;
use kgeom::frame::Frame;
use kgeom::nurbs::{KnotVector, NurbsCurve, NurbsSurface};
use kgeom::param::ParamRange;
use kgeom::surface::Dir;
use kgeom::vec::Point3;
use kmodel::brep::SplineSurfaceRef;
use kmodel::freeform::{FreeformError, SplineCurve, SplineSurface, invert};

use super::cut::{self, Chart};
use super::plan::{PBound, PUse, Plan, SurfaceRef, wrap};
use super::seam::{
    Iso, Kind, Sample, SphereCase, Trace, crossings, edge_loops, extent, fail, join, pick_band,
    pick_pole, sphere_case, u_candidates, wrapped_diff,
};
use crate::error::StepWriteError;

const TAU: f64 = core::f64::consts::TAU;

/// Distances from the surface within which boundary points are looked for.
const REACH: [f64; 4] = [1e-7, 1e-6, 1e-5, 1e-4];

/// Share of a parameter range within which a parameter is a knot.
const ON_KNOT: f64 = 1e-11;

/// Turn within which a boundary touches a parameter line without crossing.
const TOUCH: f64 = 1e-9;

/// The parameters of a closed spline surface.
#[derive(Debug)]
pub(super) struct Grid {
    surface: Arc<SplineSurface>,
    /// The direction of the surface taken as `u`; it is closed.
    axis: usize,
}

impl Grid {
    /// Whether the other direction is closed too.
    pub fn both(&self) -> bool {
        self.surface.period(1 - self.axis).is_some()
    }

    /// Angle of a parameter of a closed direction.
    fn angle(&self, axis: usize, x: f64) -> f64 {
        let (lo, hi) = self.surface.domain()[axis];
        TAU * (x - lo) / (hi - lo)
    }

    /// Parameters of the nearest point; no `u` (NaN) at a pole, NaN twice
    /// away from the surface.
    pub fn uv(&self, p: Point3) -> (f64, f64) {
        let foot = REACH.iter().find_map(|&reach| {
            let feet = invert::on_surface(&self.surface, p, reach).ok()?;
            feet.into_iter()
                .min_by(|a, b| a.distance.mid().total_cmp(&b.distance.mid()))
        });
        let Some(foot) = foot else {
            return (f64::NAN, f64::NAN);
        };
        let other = 1 - self.axis;
        let v = foot.uv[other];
        let v = if self.both() { self.angle(other, v) } else { v };
        let u = match foot.pole {
            Some(_) => f64::NAN,
            None => self.angle(self.axis, foot.uv[self.axis]),
        };
        (u, v)
    }

    /// Whether `v` is at the high end of the open direction.
    fn is_high(&self, v: f64) -> bool {
        let (lo, hi) = self.surface.domain()[1 - self.axis];
        v > 0.5 * (lo + hi)
    }

    /// Sample a loop; between samples the parameters move by less than 0.3
    /// of a radian. A loop through a pole moves along the pole's side of the
    /// parameter rectangle, with the face on its left.
    fn trace(&self, plan: &Plan<'_>, uses: &[PUse], sign: f64) -> Option<Trace> {
        struct Raw {
            edge: usize,
            t: f64,
            u: f64,
            v: f64,
        }
        let both = self.both();
        let mut raw: Vec<Raw> = Vec::new();
        for &use_ in uses {
            let (ta, tb) = plan.window(use_);
            let at = |t: f64| {
                let (u, v) = self.uv(plan.eval(use_.edge, t));
                Raw {
                    edge: use_.edge,
                    t,
                    u,
                    v,
                }
            };
            let mut row: Vec<Raw> = (0..=32)
                .map(|k| at(ta + (tb - ta) * (f64::from(k) / 32.0)))
                .collect();
            for _ in 0..12 {
                let mut out: Vec<Raw> = Vec::with_capacity(2 * row.len());
                let mut changed = false;
                for next in row {
                    if let Some(last) = out.last() {
                        // Not across a pole, where `u` jumps.
                        let far = wrapped_diff(next.u, last.u).abs() > 0.3
                            || both && wrapped_diff(next.v, last.v).abs() > 0.3;
                        if far && next.u.is_finite() && last.u.is_finite() {
                            out.push(at(0.5 * (last.t + next.t)));
                            changed = true;
                        }
                    }
                    out.push(next);
                }
                row = out;
                if !changed || row.len() > 1 << 14 {
                    break;
                }
            }
            raw.extend(row);
        }
        if raw.iter().any(|r| !r.v.is_finite()) {
            return None;
        }
        // Start away from the poles.
        let start = raw.iter().position(|r| r.u.is_finite())?;
        let order = (start..raw.len()).chain(if start > 0 { 0..start + 1 } else { 0..0 });
        let mut samples: Vec<Sample> = Vec::with_capacity(raw.len() + 4);
        let mut at_pole = false;
        for r in order.map(|k| &raw[k]) {
            let push = |samples: &mut Vec<Sample>, u: f64, v: f64, jump: bool| {
                samples.push(Sample {
                    u,
                    v,
                    edge: r.edge,
                    t: r.t,
                    jump,
                });
            };
            let Some(last) = samples.last().copied() else {
                push(&mut samples, r.u, r.v, false);
                continue;
            };
            if r.u.is_nan() {
                if !at_pole {
                    push(&mut samples, last.u, r.v, true);
                }
                at_pole = true;
                continue;
            }
            let v = if both {
                last.v + wrapped_diff(r.v, last.v)
            } else {
                r.v
            };
            let mut u = last.u + wrapped_diff(r.u, last.u);
            if at_pole {
                let back = self.is_high(last.v) == (sign > 0.0);
                let gap = if back {
                    wrap(last.u - r.u)
                } else {
                    wrap(r.u - last.u)
                };
                if gap > TOUCH && gap < TAU - TOUCH {
                    u = if back { last.u - gap } else { last.u + gap };
                }
                push(&mut samples, u, last.v, true);
                at_pole = false;
                push(&mut samples, u, v, true);
                continue;
            }
            push(&mut samples, u, v, false);
        }
        Trace::of(samples, sign, 1.0)
    }
}

/// Whether a closed boundary changes sides at angle zero. It may do so at a
/// sample, or after running along the line for a while.
fn passes_origin(samples: &[Sample], of: &impl Fn(&Sample) -> f64) -> bool {
    let mut side = 0.0;
    // Twice around, for the side the first samples were reached from.
    let round = samples.windows(2).chain(samples.windows(2));
    for w in round {
        let (a, b) = (of(&w[0]), of(&w[1]));
        let (from, to) = (wrapped_diff(a, 0.0), wrapped_diff(b, 0.0));
        if w[1].jump && a != b {
            // A jump may be long; it passes every angle between.
            let onward = (b - a).signum();
            let turns = |x: f64| (x / TAU).floor();
            let clear = from.abs() > TOUCH && to.abs() > TOUCH;
            let leaves = from.abs() <= TOUCH && side != 0.0 && side != onward;
            if clear && turns(a) != turns(b) || leaves {
                return true;
            }
            side = if to.abs() <= TOUCH {
                -onward
            } else {
                to.signum()
            };
            continue;
        }
        if to.abs() <= TOUCH {
            continue;
        }
        let next = to.signum();
        // Signs also change half a turn away.
        if side != 0.0 && next != side && to.abs() < 1.0 {
            return true;
        }
        side = next;
    }
    false
}

/// An angle that no boundary passes: zero when it may stay, else the middle
/// of the widest gap.
fn free(traces: &[Trace], of: impl Fn(&Sample) -> f64) -> Option<f64> {
    let mut covered: Vec<(f64, f64)> = Vec::new();
    for trace in traces {
        for w in trace.samples.windows(2) {
            let (a, b) = (of(&w[0]), of(&w[1]));
            let (lo, hi) = (a.min(b), a.max(b));
            if hi - lo >= TAU {
                return None;
            }
            let start = wrap(lo);
            covered.push((start, start + (hi - lo)));
        }
    }
    if !traces.iter().any(|t| passes_origin(&t.samples, &of)) {
        return Some(0.0);
    }
    covered.sort_by(|a, b| a.0.total_cmp(&b.0));
    let first = covered.first()?.0;
    let mut end = f64::NEG_INFINITY;
    let mut best: Option<(f64, f64)> = None;
    let mut consider = |from: f64, to: f64| {
        if to - from > 1e3 * TOUCH && best.is_none_or(|(w, _)| to - from > w) {
            best = Some((to - from, 0.5 * (from + to)));
        }
    };
    for &(lo, hi) in &covered {
        if end.is_finite() {
            consider(end, lo);
        }
        end = end.max(hi);
    }
    consider(end, first + TAU);
    best.map(|(_, middle)| wrap(middle))
}

fn invalid<E>(_: E) -> FreeformError {
    FreeformError::Invalid("spline cannot be cut")
}

/// A parameter, or the knot it is at up to rounding.
fn settle(knots: &KnotVector, x: f64) -> f64 {
    let domain = knots.domain();
    let near = |k: &&f64| (**k - x).abs() <= ON_KNOT * domain.width();
    knots.as_slice().iter().find(near).copied().unwrap_or(x)
}

/// The knots of two halves in exchanged order, joined.
fn exchanged(first: &KnotVector, second: &KnotVector, period: f64) -> Vec<f64> {
    let p = first.degree();
    let head = first.as_slice();
    let mut out = head[..head.len() - 1].to_vec();
    out.extend(second.as_slice()[p + 1..].iter().map(|k| k + period));
    out
}

/// A closed curve with its origin moved to `at` (inside its domain).
fn reopened(curve: &NurbsCurve, at: f64) -> Result<NurbsCurve, FreeformError> {
    let at = settle(curve.knots(), at);
    let domain = curve.param_range();
    if at <= domain.lo || at >= domain.hi {
        return Ok(curve.clone());
    }
    let (low, high) = curve.split_at(at).map_err(invalid)?;
    let mut points = high.points().to_vec();
    points.extend_from_slice(&low.points()[1..]);
    let last = points.len() - 1;
    points[last] = points[0];
    let weights = high.weights().zip(low.weights()).map(|(h, l)| {
        let mut w = h.to_vec();
        w.extend_from_slice(&l[1..]);
        w[last] = w[0];
        w
    });
    let knots = exchanged(high.knots(), low.knots(), domain.width());
    NurbsCurve::new(curve.degree(), knots, points, weights).map_err(invalid)
}

/// A curve of its own for an edge on a closed spline; `None` when the edge
/// is the curve from its origin or the spline is not closed.
pub(super) fn stretch(
    curve: &SplineCurve,
    range: (f64, f64),
) -> Result<Option<SplineCurve>, FreeformError> {
    let Some(period) = curve.period() else {
        return Ok(None);
    };
    let (lo, _) = curve.domain();
    let start = settle(
        curve.nurbs().knots(),
        range.0 - curve.turns(range.0) * period,
    );
    let start = if start >= lo + period { lo } else { start };
    let width = range.1 - range.0;
    let whole = width >= period * (1.0 - ON_KNOT);
    if whole && start == lo {
        return Ok(None);
    }
    let mut made = reopened(curve.nurbs(), start)?;
    if !whole {
        let end = settle(made.knots(), start + width);
        made = made
            .restricted_to(ParamRange::new(start, end))
            .map_err(invalid)?;
    }
    SplineCurve::new(made).map(Some)
}

/// The surface with the origin of a closed direction moved to `at`.
fn reframed(surface: &NurbsSurface, axis: usize, at: f64) -> Result<NurbsSurface, FreeformError> {
    let dir = [Dir::U, Dir::V][axis];
    let at = settle(surface.knots(dir), at);
    let domain = surface.knots(dir).domain();
    if at <= domain.lo || at >= domain.hi {
        return Ok(surface.clone());
    }
    let (low, high) = surface.split_at(dir, at).map_err(invalid)?;
    let along = |s: &NurbsSurface| [s.net_size().0, s.net_size().1][axis];
    let (count, across) = (along(&high), {
        let (nu, nv) = surface.net_size();
        [nv, nu][axis]
    });
    let total = count + along(&low) - 1;
    // Control `i` along the direction, `j` across it.
    let source = |i: usize, j: usize| {
        let i = if i + 1 == total { 0 } else { i };
        let (s, i) = if i < count {
            (&high, i)
        } else {
            (&low, i - count + 1)
        };
        let at = if axis == 0 {
            i * s.net_size().1 + j
        } else {
            j * s.net_size().1 + i
        };
        (s.points()[at], s.weights().map_or(1.0, |w| w[at]))
    };
    let (rows, columns) = if axis == 0 {
        (total, across)
    } else {
        (across, total)
    };
    let net =
        (0..rows).flat_map(|r| (0..columns).map(move |c| if axis == 0 { (r, c) } else { (c, r) }));
    let (points, weights): (Vec<Point3>, Vec<f64>) = net.map(|(i, j)| source(i, j)).unzip();
    let moved = exchanged(high.knots(dir), low.knots(dir), domain.width());
    let other = surface.knots([Dir::V, Dir::U][axis]).as_slice().to_vec();
    let (ku, kv) = if axis == 0 {
        (moved, other)
    } else {
        (other, moved)
    };
    NurbsSurface::new(
        surface.degree_u(),
        surface.degree_v(),
        ku,
        kv,
        points,
        surface.weights().map(|_| weights),
    )
    .map_err(invalid)
}

/// The curve at the low end of a direction, along the other one.
fn border(surface: &SplineSurface, axis: usize) -> Result<SplineCurve, FreeformError> {
    let s = surface.nurbs();
    let (nu, nv) = s.net_size();
    let at: Vec<usize> = if axis == 0 {
        (0..nv).collect()
    } else {
        (0..nu).map(|i| i * nv).collect()
    };
    let (degree, dir) = if axis == 0 {
        (s.degree_v(), Dir::V)
    } else {
        (s.degree_u(), Dir::U)
    };
    let points = at.iter().map(|&i| s.points()[i]).collect();
    let weights = s.weights().map(|w| at.iter().map(|&i| w[i]).collect());
    NurbsCurve::new(degree, s.knots(dir).as_slice().to_vec(), points, weights)
        .map_err(invalid)
        .and_then(SplineCurve::new)
}

/// The surface of one face, with its seams along the origins.
struct Framed {
    surface: SplineSurface,
    axis: usize,
}

impl Framed {
    /// `u` and, where it closes, `v` start at these angles.
    fn new(grid: &Grid, u0: f64, v0: f64) -> Result<Framed, FreeformError> {
        let s = &grid.surface;
        let mut nurbs = s.nurbs().clone();
        for (axis, angle) in [(grid.axis, u0), (1 - grid.axis, v0)] {
            if let Some(period) = s.period(axis)
                && wrap(angle) != 0.0
            {
                let lo = s.domain()[axis].0;
                nurbs = reframed(&nurbs, axis, lo + period * wrap(angle) / TAU)?;
            }
        }
        Ok(Framed {
            surface: SplineSurface::new(nurbs)?,
            axis: grid.axis,
        })
    }

    /// Add the stretch of the `u` seam between two vertices at these `v`.
    fn seam(
        &self,
        plan: &mut Plan<'_>,
        [ha, hb]: [usize; 2],
        [va, vb]: [f64; 2],
    ) -> Result<usize, FreeformError> {
        let curve = border(&self.surface, self.axis)?;
        let (curve, range) = if va <= vb {
            (curve, (va, vb))
        } else {
            (curve.reversed()?, (-va, -vb))
        };
        let carrier = plan.splines.add_curve(curve);
        Ok(plan.add_edge(carrier, [ha, hb], range))
    }

    fn give(self, plan: &mut Plan<'_>, fx: usize) {
        let carrier = plan.splines.add_surface(self.surface);
        plan.faces[fx].surface = SurfaceRef::Own(carrier);
    }
}

/// Plan the seams of face `fx` on a spline surface.
pub(super) fn plan_face(
    plan: &mut Plan<'_>,
    fx: usize,
    sign: f64,
    handle: SplineSurfaceRef,
) -> Result<(), StepWriteError> {
    let Some(surface) = plan.splines.surface(handle).cloned() else {
        return Ok(());
    };
    let refused = |_: FreeformError| fail(fx, "spline surface cannot be cut at its seam");
    let closed = [0, 1].map(|k| surface.period(k).is_some());
    let first = match closed {
        [false, false] => return Ok(()),
        [true, _] => 0,
        [false, true] => 1,
    };
    let loops = edge_loops(plan, fx);
    let traced = |axis: usize| {
        let grid = Grid {
            surface: surface.clone(),
            axis,
        };
        // Taking `v` for `u` mirrors the parameter plane.
        let sign = if axis == 0 { sign } else { -sign };
        let traces: Option<Vec<Trace>> = loops.iter().map(|l| grid.trace(plan, l, sign)).collect();
        traces.map(|t| (grid, sign, t))
    };
    let untraced = || fail(fx, "boundary cannot be traced");
    let mut found = traced(first).ok_or_else(untraced)?;
    if found.2.iter().any(|t| t.kv != 0) {
        if found.2.iter().any(|t| t.ku != 0) {
            return Err(fail(fx, "a loop winds around both directions"));
        }
        found = traced(1 - first).ok_or_else(untraced)?;
    }
    let (grid, sign, traces) = found;
    let both = grid.both();
    let kind = Kind::Spline(&grid);
    let frame = Frame::world();
    let open = surface.domain()[1 - grid.axis];
    let poles = surface.poles(1 - grid.axis);
    let v_free = if both {
        free(&traces, |s| s.v)
    } else {
        Some(0.0)
    };
    let case = sphere_case(&traces).ok_or(fail(fx, "loops do not bound a face"))?;
    let interest: Vec<&[PUse]> = match case {
        SphereCase::Band(a, b) => vec![&loops[a], &loops[b]],
        SphereCase::Pole(a, _) => vec![&loops[a]],
        _ => Vec::new(),
    };
    let mut candidates = u_candidates(plan, &interest, kind, &frame);
    candidates.retain(|u| u.is_finite());
    match case {
        SphereCase::Disc => {
            let u0 = free(&traces, |s| s.u).ok_or(fail(fx, "a face winds around its surface"))?;
            let v0 = v_free.ok_or(fail(fx, "a face winds around its surface"))?;
            if u0 != 0.0 || v0 != 0.0 {
                Framed::new(&grid, u0, v0).map_err(refused)?.give(plan, fx);
            }
            Ok(())
        }
        SphereCase::Band(a, b) => {
            for &u0 in &candidates {
                let cr = crossings(plan, &traces, kind, &frame, Iso::U(u0));
                let Some((ia, ib)) = pick_band(&cr, a, b, 1.0, both) else {
                    continue;
                };
                // Where `v` closes, its origin goes behind the band.
                let (from, to) = (cr[ia].along, cr[ib].along);
                let v0 = if both {
                    let Some(v0) = v_free else { break };
                    v0
                } else {
                    0.0
                };
                let framed = Framed::new(&grid, u0, v0).map_err(refused)?;
                let place = |angle: f64| {
                    if both {
                        let (lo, hi) = framed.surface.domain()[1 - grid.axis];
                        lo + (hi - lo) * wrap(angle - v0) / TAU
                    } else {
                        angle
                    }
                };
                let at = [place(from), place(to)];
                if at[0] >= at[1] {
                    continue;
                }
                let ha = plan.vertex_at(cr[ia].edge, cr[ia].t);
                let hb = plan.vertex_at(cr[ib].edge, cr[ib].t);
                let seam = framed.seam(plan, [ha, hb], at).map_err(refused)?;
                join(plan, fx, a, Some(b), ha, hb, seam)?;
                framed.give(plan, fx);
                return Ok(());
            }
            if both {
                return Err(fail(fx, "no seam joins the ends of the band"));
            }
            let chart = Chart {
                kind,
                frame,
                sign,
                scale: extent(&traces),
            };
            let ends = [loops[a][0].edge, loops[b][0].edge];
            for &u0 in &candidates {
                let framed = Framed::new(&grid, u0, 0.0).map_err(refused)?;
                let make = |plan: &mut Plan<'_>, _: Iso, ha: usize, hb: usize| {
                    let at = [ha, hb].map(|h| grid.uv(plan.vertices[h]).1);
                    framed.seam(plan, [ha, hb], at).ok()
                };
                let mut trial = plan.clone();
                let done = cut::band(&mut trial, fx, &chart, &traces, Iso::U(u0), ends, &make);
                if done.is_some() {
                    *plan = trial;
                    framed.give(plan, fx);
                    return Ok(());
                }
            }
            Err(fail(fx, "no seam joins the ends of the band"))
        }
        SphereCase::Pole(a, dir) => {
            let (side, end) = if dir > 0.0 { (1, open.1) } else { (0, open.0) };
            let pole = poles[side].ok_or(fail(fx, "a face has an end without a boundary"))?;
            for &u0 in &candidates {
                let cr = crossings(plan, &traces, kind, &frame, Iso::U(u0));
                let Some(ia) = pick_pole(&cr, a, dir) else {
                    continue;
                };
                let framed = Framed::new(&grid, u0, 0.0).map_err(refused)?;
                let from = cr[ia].along;
                let ha = plan.vertex_at(cr[ia].edge, cr[ia].t);
                let hp = plan.add_vertex(pole);
                let seam = framed.seam(plan, [ha, hp], [from, end]).map_err(refused)?;
                join(plan, fx, a, None, ha, hp, seam)?;
                framed.give(plan, fx);
                return Ok(());
            }
            Err(fail(fx, "no seam position avoids the other loops"))
        }
        SphereCase::BothPoles => {
            let u0 = free(&traces, |s| s.u);
            let blocked = || fail(fx, "no seam position avoids the other loops");
            let (u0, v0) = u0.zip(v_free).ok_or_else(blocked)?;
            let framed = Framed::new(&grid, u0, v0).map_err(refused)?;
            let uses = if both {
                let corner = framed.surface.domain().map(|d| d.0);
                let x = plan.add_vertex(framed.surface.eval(corner));
                let (lo, hi) = framed.surface.domain()[1 - grid.axis];
                let along_v = framed.seam(plan, [x, x], [lo, hi]).map_err(refused)?;
                let ring = border(&framed.surface, 1 - grid.axis).map_err(refused)?;
                let range = ring.domain();
                let ring = plan.splines.add_curve(ring);
                let along_u = plan.add_edge(ring, [x, x], range);
                // `+u, +v, −u, −v` on a forward face, else the mirror.
                if sign > 0.0 {
                    vec![
                        (along_u, true),
                        (along_v, true),
                        (along_u, false),
                        (along_v, false),
                    ]
                } else {
                    vec![
                        (along_v, true),
                        (along_u, true),
                        (along_v, false),
                        (along_u, false),
                    ]
                }
            } else {
                let [Some(south), Some(north)] = poles else {
                    return Err(fail(fx, "a face has an end without a boundary"));
                };
                let (south, north) = (plan.add_vertex(south), plan.add_vertex(north));
                let seam = framed
                    .seam(plan, [south, north], [open.0, open.1])
                    .map_err(refused)?;
                vec![(seam, true), (seam, false)]
            };
            let uses = uses
                .into_iter()
                .map(|(edge, forward)| PUse { edge, forward });
            let mut bounds = vec![PBound::Edges(uses.collect())];
            bounds.extend(loops.iter().cloned().map(PBound::Edges));
            plan.faces[fx].bounds = bounds;
            framed.give(plan, fx);
            Ok(())
        }
    }
}
