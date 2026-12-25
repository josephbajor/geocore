//! Carriers of the components of a meeting.
//!
//! A chain of tubes is carried by a quintic spline through points of the
//! component with its tangents and one-sided curvatures there, refined
//! until its traces on both surfaces are certified within the tolerance.
//! The traces then prove which tube the curve is in at every parameter, so
//! it is the chain's own component that it follows, and how close.

use kgeom::nurbs::NurbsCurve;
use kgeom::surface::Dir;
use kgeom::vec::Vec3;

use super::arc::Arc;
use super::bern::{H0, ORDER, powers};
use super::meet::{Chain, MeetCurve, MeetEnd, MeetError, level, ridge};
use super::meet_chart::{Axes, Chart, Core, Pair, Spot, Tube, outward};
use super::ring::{cross, norm};
use super::trace::{Panel, Trace, trace_curve};
use super::{FreeformError, SplineCurve};
use crate::ssi::num::{Iv, Jet, Num};

/// Most nodes of one carrier.
const NODES: usize = 4000;

/// A component this near to a pole is carried through it.
const POLE: f64 = 1e-11;

#[derive(Debug, Clone, Copy)]
struct Node {
    spot: Spot,
    /// Step for differences near it.
    d: f64,
    /// Curvature before and after.
    k: [Vec3; 2],
    /// Not to be dropped.
    keep: bool,
}

struct Carrier<'a, 'b> {
    pair: Pair<'a, 'b>,
    touch: bool,
    scale: f64,
    /// Contacts at the ends whose gap is not zero.
    pins: Vec<(Vec3, f64, Vec3)>,
}

pub(super) fn carry(
    pair: Pair,
    chain: &Chain,
    cores: &[Core],
    scale: f64,
    tolerance: f64,
) -> Result<MeetCurve, MeetError> {
    let mut pins = Vec::new();
    let mut own: Vec<&Core> = Vec::new();
    for (end, _) in chain.ends.iter().flatten() {
        if let MeetEnd::Contact(k) = end {
            let core = &cores[*k];
            own.push(core);
            pins.push((core.spot.p, core.gap.mid(), core.spot.n[0]));
        }
    }
    let tolerance = own
        .iter()
        .fold(tolerance, |m, c| m.max(tolerance + c.gap.mag()));
    let carrier = Carrier {
        pair,
        touch: chain.touch,
        scale,
        pins,
    };
    let lost = || MeetError::Ambiguous {
        what: "carrier of a meeting",
        near: outward(chain.tubes[0].spot.p, pair[0].centre),
    };
    let mut nodes = carrier.nodes(chain, &own).ok_or_else(lost)?;
    for round in 0..3 {
        // A curve along a patch border is only traced when it keeps to the
        // border far better than the tolerance asks.
        let aim = 0.2 * tolerance * [1.0, 1e-2, 1e-3][round];
        carrier.refine(&mut nodes, aim)?;
        if chain.ends.is_none() {
            // The seam is one node.
            let last = nodes.len() - 1;
            nodes[0].k[0] = nodes[last].k[0];
            nodes[last] = nodes[0];
        }
        let mut curve = hermite(&nodes, pair[0].centre).map_err(MeetError::Carrier)?;
        if chain.ends.is_none() && curve.period().is_none() {
            // The spline class judges the seam by the size of the segments
            // next to it.
            move_seam(&mut nodes);
            curve = hermite(&nodes, pair[0].centre).map_err(MeetError::Carrier)?;
            if curve.period().is_none() {
                return Err(MeetError::Carrier(FreeformError::Crease { at: 0.0 }));
            }
        }
        // A smaller aim than the tolerance may halve a span ten thousand times.
        let traces = [0, 1].map(|i| trace_curve(pair[i].surface, &curve, tolerance, tolerance));
        if let [Ok(a), Ok(b)] = traces {
            let traces = [a, b];
            let offset = inside(pair, &curve, &traces, chain, &own).ok_or_else(lost)?;
            return Ok(MeetCurve {
                curve,
                traces,
                ends: chain.ends.map(|e| e.map(|(end, _)| end)),
                touch: chain.touch,
                offset,
            });
        }
        if round == 2 {
            return Err(MeetError::Carrier(match traces {
                [Err(e), _] | [_, Err(e)] => e,
                _ => FreeformError::Limit("carrier of a meeting"),
            }));
        }
    }
    Err(lost())
}

impl Carrier<'_, '_> {
    /// The point at a share of the chord between two others.
    fn halfway(&self, a: &Spot, b: &Spot, share: f64) -> Option<Spot> {
        let chord = b.p - a.p;
        let near = if share < 0.5 { a } else { b };
        // At a contact take the frame from the other end.
        let lean = if near.sine < a.sine.max(b.sine) * 0.1 {
            if a.sine > b.sine { a } else { b }
        } else {
            near
        };
        let o = a.p + chord * share;
        let axes = Axes::new(o, chord, lean.axes(self.touch)?.w)?;
        let reach = chord.norm();
        if self.touch {
            return ridge(
                self.pair,
                &axes,
                0.0,
                lean.uv,
                reach,
                (1e-4 * self.scale).min(0.1 * reach),
            );
        }
        self.solve(&axes, 0.0, near, lean, reach)
    }

    fn solve(&self, axes: &Axes, x: f64, near: &Spot, lean: &Spot, reach: f64) -> Option<Spot> {
        let o = axes.o + axes.t * x;
        let aim = self.aim(o, axes.w);
        let mut spot = [near, lean]
            .into_iter()
            .find_map(|s| level(self.pair, axes, [x, 0.0], s.uv, reach, aim))
            .and_then(|g| Spot::of(&g))?;
        if spot.t.dot(lean.t) < 0.0 && spot.sine < 1e-3 {
            spot.t = -spot.t;
        }
        Some(spot)
    }

    /// Height difference to keep near a contact with a gap, so that the
    /// curve runs through its middle.
    fn aim(&self, p: Vec3, w: Vec3) -> f64 {
        self.pins.iter().fold(0.0, |sum, (q, g, n)| {
            let x = ((p - *q).norm() / (0.05 * self.scale)).min(1.0);
            let fade = 1.0 - x * x * x * (10.0 - x * (15.0 - 6.0 * x));
            sum + g * fade * if n.dot(w) < 0.0 { -1.0 } else { 1.0 }
        })
    }

    /// The point a distance along the tangent.
    fn along(&self, s: &Spot, x: f64) -> Option<Spot> {
        let axes = s.axes(self.touch)?;
        let reach = 3.0 * x.abs();
        if self.touch {
            return ridge(self.pair, &axes, x, s.uv, reach, 1e-4 * self.scale);
        }
        self.solve(&axes, x, s, s, reach)
    }

    fn node(&self, spot: Spot, d: f64, keep: bool) -> Option<Node> {
        // One-sided, since the second derivatives may jump there.
        let side = |way: f64| {
            let (a, b) = (
                self.along(&spot, way * d)?,
                self.along(&spot, 2.0 * way * d)?,
            );
            let (h, l) = ((a.p - spot.p).norm(), (b.p - a.p).norm());
            // Newton form of the quadratic through three tangents.
            let first = (a.t - spot.t) / h;
            let second = ((b.t - a.t) / l - first) / (h + l);
            Some((first - second * h) * way)
        };
        let (before, after) = (side(-1.0), side(1.0));
        let k = [before.or(after)?, after.or(before)?];
        Some(Node { spot, d, k, keep })
    }

    /// The node at a contact, continued from the branch beyond `next`.
    fn pinned(&self, core: &Core, next: &Spot, d: f64) -> Option<Node> {
        let mut spot = core.spot;
        spot.sine = 0.0;
        let far = (next.p - spot.p).norm();
        let share = (d / far).min(0.3);
        let s: [Option<Spot>; 3] =
            core::array::from_fn(|i| self.halfway(&spot, next, share * (i + 1) as f64));
        let [Some(a), Some(b), Some(c)] = s else {
            return None;
        };
        let x = [a, b, c].map(|s| (s.p - spot.p).norm());
        let away = if a.t.dot(a.p - spot.p) < 0.0 {
            -1.0
        } else {
            1.0
        };
        // Quadratic through the three tangents, at zero.
        let (f, g) = ((b.t - a.t) / (x[1] - x[0]), (c.t - b.t) / (x[2] - x[1]));
        let second = (g - f) / (x[2] - x[0]);
        spot.t = (a.t - f * x[0] + second * (x[0] * x[1])).normalized()?;
        let k = (f - second * (x[0] + x[1])) * away;
        Some(Node {
            spot,
            d,
            k: [k; 2],
            keep: true,
        })
    }

    fn between(&self, a: &Node, b: &Node, share: f64) -> Option<Node> {
        let spot = self.halfway(&a.spot, &b.spot, share)?;
        let apart = (b.spot.p - a.spot.p).norm();
        self.node(spot, a.d.max(b.d).min(0.05 * apart), false)
    }

    /// First nodes: a thinned selection of the tubes' centres, the ends, and
    /// the places where a curvature may jump.
    fn nodes(&self, chain: &Chain, own: &[&Core]) -> Option<Vec<Node>> {
        let step = |t: &Tube| (1e-3 * self.scale).min(0.02 * t.chart.half[0]);
        let mut spots: Vec<(Spot, f64)> = chain.tubes.iter().map(|t| (t.spot, step(t))).collect();
        let mut out: Vec<Node> = Vec::with_capacity(spots.len() + 2);
        let mut last = None;
        if let Some([start, end]) = &chain.ends {
            let count = spots.len();
            let mut pins = own.iter();
            for (at_end, (end, spot)) in [(false, start), (true, end)] {
                let node = if matches!(end, MeetEnd::Contact(_)) {
                    let core = pins.next()?;
                    // Tubes about the contact are tiny: continue from
                    // farther out.
                    let far = |s: &&(Spot, f64)| (s.0.p - core.spot.p).norm() > 4e-3 * self.scale;
                    let next = if at_end {
                        spots.iter().rev().find(far).or(spots.first())?.0
                    } else {
                        spots.iter().find(far).or(spots.last())?.0
                    };
                    self.pinned(core, &next, 1e-3 * self.scale)?
                } else {
                    let d = if at_end {
                        spots[count - 1].1
                    } else {
                        spots[0].1
                    };
                    self.node(*spot, d, true)?
                };
                if at_end {
                    last = Some(node);
                } else {
                    out.push(node);
                }
            }
            // Centres beyond nothing: all lie between the ends; those too
            // near a contact add nothing.
            for core in own {
                spots.retain(|s| (s.0.p - core.spot.p).norm() > 2e-3 * self.scale);
            }
        } else {
            let first = spots.remove(0);
            let node = self.node(first.0, first.1, true)?;
            out.push(node);
            last = Some(node);
        }
        let last = last?;
        for (spot, d) in spots {
            let near = |n: &Node| (n.spot.p - spot.p).norm() < 1e-6 * self.scale;
            if near(&last) || out.last().is_some_and(near) {
                continue;
            }
            let node = self.node(spot, d, false)?;
            self.cross_cuts(&mut out, &node);
            out.push(node);
        }
        self.cross_cuts(&mut out, &last);
        out.push(last);
        // Drop what the curve does not need, then even it out.
        let total: f64 = out
            .windows(2)
            .map(|w| (w[1].spot.p - w[0].spot.p).norm())
            .sum();
        let mut thin: Vec<Node> = vec![out[0]];
        for i in 1..out.len() {
            let from = thin[thin.len() - 1];
            let far =
                |n: &Node| turn(&from, n) > 0.5 || (n.spot.p - from.spot.p).norm() > 0.2 * total;
            if i + 1 == out.len() || out[i].keep || far(&out[i]) || far(&out[i + 1]) {
                thin.push(out[i]);
            }
        }
        self.through_poles(&mut thin);
        Some(thin)
    }

    /// Put a node on every pole that the component runs through: a trace
    /// passes a pole exactly or well clear of it.
    fn through_poles(&self, nodes: &mut Vec<Node>) {
        let poles = self.pair.iter().flat_map(|sheet| {
            (0..2).flat_map(|k| {
                sheet
                    .surface
                    .poles(k)
                    .into_iter()
                    .flatten()
                    .map(|q| q - sheet.centre)
            })
        });
        for q in poles {
            for i in 0..nodes.len() - 1 {
                let (a, b) = (nodes[i], nodes[i + 1]);
                let chord = b.spot.p - a.spot.p;
                let size = chord.dot(chord);
                let mut x = (q - a.spot.p).dot(chord) / size;
                let aside = (a.spot.p + chord * x - q).norm();
                if !(-1e-3..=1.001).contains(&x) || aside > 0.3 * size.sqrt() {
                    continue;
                }
                if let Some(end) = [i, i + 1]
                    .into_iter()
                    .find(|&j| (nodes[j].spot.p - q).norm() < POLE)
                {
                    nodes[end].spot.p = q;
                    break;
                }
                let mut found = None;
                for _ in 0..4 {
                    found = self.halfway(&a.spot, &b.spot, x);
                    let Some(s) = found else { break };
                    x += (q - s.p).dot(chord) / size;
                }
                if let Some(mut spot) = found
                    && (spot.p - q).norm() < POLE
                    && let Some(mut node) = self.node(spot, a.d.max(b.d), true)
                {
                    spot.p = q;
                    node.spot = spot;
                    nodes.insert(i + 1, node);
                    break;
                }
            }
        }
        // A closed chain begins and ends in one node.
        let last = nodes.len() - 1;
        if (nodes[0].spot.p - nodes[last].spot.p).norm() < POLE {
            nodes[last].spot.p = nodes[0].spot.p;
        }
    }

    /// Add nodes where a curve from the last node to `next` crosses a patch
    /// border over which second derivatives jump.
    fn cross_cuts(&self, out: &mut Vec<Node>, next: &Node) {
        let Some(from) = out.last().copied() else {
            return;
        };
        let mut found: Vec<(f64, Node)> = Vec::new();
        for i in 0..2 {
            let sheet = &self.pair[i];
            for k in 0..2 {
                let (dir, degree) = if k == 0 {
                    (Dir::U, sheet.surface.nurbs().degree_u())
                } else {
                    (Dir::V, sheet.surface.nurbs().degree_v())
                };
                let (a, b) = (from.spot.uv[i][k], next.spot.uv[i][k]);
                let width = sheet.domain[k].1 - sheet.domain[k].0;
                if (b - a).abs() > 0.5 * width {
                    continue;
                }
                for &cut in &sheet.surface.cuts()[k] {
                    let inner = cut > sheet.domain[k].0 && cut < sheet.domain[k].1;
                    let seam = sheet.period[k].is_some() && cut == sheet.domain[k].0;
                    let rough = sheet.surface.nurbs().knots(dir).multiplicity(cut) + 1 >= degree;
                    if !((inner && rough) || seam) {
                        continue;
                    }
                    let cut = match sheet.period[k] {
                        Some(p) => cut + ((0.5 * (a + b) - cut) / p).round() * p,
                        None => cut,
                    };
                    let margin = 1e-9 * width;
                    if !((a < cut - margin && cut + margin < b)
                        || (b < cut - margin && cut + margin < a))
                    {
                        continue;
                    }
                    let (mut lo, mut hi) = (0.0, 1.0);
                    let mut spot = None;
                    for _ in 0..50 {
                        let m = 0.5 * (lo + hi);
                        let Some(s) = self.halfway(&from.spot, &next.spot, m) else {
                            break;
                        };
                        let x = s.uv[i][k];
                        spot = Some((m, s));
                        if (x < cut) == (a < cut) {
                            lo = m
                        } else {
                            hi = m
                        }
                        if (x - cut).abs() < 1e-15 * width {
                            break;
                        }
                    }
                    if let Some((m, s)) = spot
                        && let Some(node) = self.node(s, from.d.min(next.d), true)
                    {
                        found.push((m, node));
                    }
                }
            }
        }
        found.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (_, node) in found {
            let near = |n: &Node| (n.spot.p - node.spot.p).norm() < 1e-7 * self.scale;
            if !near(next) && !out.last().is_some_and(near) {
                out.push(node);
            }
        }
    }

    /// Halve the segments that are off the surfaces.
    fn refine(&self, nodes: &mut Vec<Node>, aim: f64) -> Result<(), MeetError> {
        let mut out: Vec<Node> = vec![nodes[0]];
        let mut stack: Vec<Node> = nodes[1..].iter().rev().copied().collect();
        while let (Some(&a), Some(&b)) = (out.last(), stack.last()) {
            if out.len() + stack.len() > NODES {
                return Err(MeetError::Limit("nodes of a carrier"));
            }
            let short = (b.spot.p - a.spot.p).norm() < 1e-7 * self.scale;
            if short || (turn(&a, &b) < 0.9 && self.error(&a, &b) < aim) {
                out.push(b);
                stack.pop();
                continue;
            }
            let Some(m) = self.between(&a, &b, 0.5) else {
                return Err(MeetError::Ambiguous {
                    what: "carrier of a meeting",
                    near: outward(a.spot.p, self.pair[0].centre),
                });
            };
            stack.push(m);
        }
        *nodes = out;
        Ok(())
    }

    /// Distance of a segment from the surfaces, sampled.
    fn error(&self, a: &Node, b: &Node) -> f64 {
        let c = segment(a, b, arc_length(a, b));
        let mut worst = 0.0_f64;
        for s in [0.2, 0.5, 0.8] {
            let p = casteljau(c, s);
            let near = if s < 0.5 { a } else { b };
            for i in 0..2 {
                let n = near.spot.n[i];
                let Some(axes) = Axes::new(p, super::meet_sheet::across(n), n) else {
                    return f64::INFINITY;
                };
                let Some(on) =
                    super::meet_chart::above(&self.pair[i], &axes, [0.0, 0.0], near.spot.uv[i])
                else {
                    return f64::INFINITY;
                };
                let tilt = (1.0 + on.slope[0] * on.slope[0] + on.slope[1] * on.slope[1]).sqrt();
                worst = worst.max(on.z.abs() / tilt);
            }
        }
        worst
    }
}

/// Put the seam of a closed chain between its longest segments, but not on a
/// patch border, where its first direction would be undecided.
fn move_seam(nodes: &mut Vec<Node>) {
    nodes.pop();
    let count = nodes.len();
    let step = |i: usize| (nodes[(i + 1) % count].spot.p - nodes[i % count].spot.p).norm();
    let best = (0..count).fold((0, 0.0), |best, i| {
        let least = step(i).min(step(i + count - 1));
        if !(nodes[i].keep && i > 0) && least > 1.001 * best.1 {
            (i, least)
        } else {
            best
        }
    });
    nodes.rotate_left(best.0);
    nodes.push(nodes[0]);
}

fn turn(a: &Node, b: &Node) -> f64 {
    let h = (b.spot.p - a.spot.p).norm();
    h * a.k[1].norm().max(b.k[0].norm()) + (b.spot.t - a.spot.t).norm()
}

/// Bézier points of the quintic Hermite segment of arc length about `h`.
fn segment(a: &Node, b: &Node, h: f64) -> [Vec3; 6] {
    let (p, q) = (a.spot.p, b.spot.p);
    let (s, t) = (a.spot.t, b.spot.t);
    [
        p,
        p + s * (h / 5.0),
        p + s * (2.0 * h / 5.0) + a.k[1] * (h * h / 20.0),
        q - t * (2.0 * h / 5.0) + b.k[0] * (h * h / 20.0),
        q - t * (h / 5.0),
        q,
    ]
}

fn casteljau(mut c: [Vec3; 6], s: f64) -> Vec3 {
    for k in 1..6 {
        for i in 0..6 - k {
            c[i] = c[i] * (1.0 - s) + c[i + 1] * s;
        }
    }
    c[0]
}

/// The step for which the quintic keeps unit speed in the middle.
fn arc_length(a: &Node, b: &Node) -> f64 {
    let gap = b.spot.p - a.spot.p;
    let mut h = gap.norm();
    for _ in 0..20 {
        let d = gap * (1.875 / h) - (a.spot.t + b.spot.t) * 0.4375 + (b.k[0] - a.k[1]) * (h / 32.0);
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

fn hermite(nodes: &[Node], centre: Vec3) -> Result<SplineCurve, FreeformError> {
    let parts: Vec<(f64, [Vec3; 6])> = nodes
        .windows(2)
        .map(|pair| {
            let h = arc_length(&pair[0], &pair[1]);
            (h, segment(&pair[0], &pair[1], h))
        })
        .collect();
    // Unit tangents join the segments with one derivative: the inner nodes
    // are implied by their neighbours, and fourfold knots say so exactly,
    // however short the segments are.
    let last = parts.len() - 1;
    let mut knots = vec![0.0; 6];
    let mut points = vec![outward(parts[0].1[0], centre)];
    let mut at = 0.0;
    for (i, (h, c)) in parts.iter().enumerate() {
        points.extend(c[1..5].iter().map(|p| outward(*p, centre)));
        at += h;
        if i < last {
            knots.extend([at; 4]);
        }
    }
    points.push(outward(parts[last].1[5], centre));
    knots.extend([at; 6]);
    NurbsCurve::new(5, knots, points, None)
        .map_err(|_| FreeformError::Invalid("carrier of a meeting"))
        .and_then(SplineCurve::new)
}

/// Prove that every part of the curve runs in a chart of its own chain, and
/// bound its distance from the exact component there.
fn inside(
    pair: Pair,
    curve: &SplineCurve,
    traces: &[Trace; 2],
    chain: &Chain,
    own: &[&Core],
) -> Option<f64> {
    const CELLS: usize = 200_000;
    let arc = Arc::Spline(std::sync::Arc::new(curve.clone()));
    let mut breaks: Vec<f64> = traces
        .iter()
        .flat_map(|t| t.panels.iter().map(|p| p.a))
        .chain(curve.pieces().iter().map(|p| p.a))
        .collect();
    let (start, end) = curve.domain();
    breaks.push(end);
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    let mut stack: Vec<(f64, f64)> = breaks
        .windows(2)
        .rev()
        .map(|w| (w[0], w[1]))
        .filter(|r| r.0 >= start)
        .collect();
    let away = Iv::new(-1.0, 1.0) * Iv::pt(traces[0].deviation.max(traces[1].deviation));
    let sum = traces[0].deviation + traces[1].deviation;
    let centre = super::ring::point(pair[0].centre);
    let (mut worst, mut cells, mut hint) = (0.0_f64, 0, 0);
    while let Some((a, b)) = stack.pop() {
        cells += 1;
        if cells > CELLS {
            return None;
        }
        let m = 0.5 * (a + b);
        let paths = [0, 1].map(|i| path(&traces[i], a, b));
        if let [Some(p), Some(q)] = paths {
            let at = arc.place((a, b));
            let at: [Iv; 3] = core::array::from_fn(|k| at[k] - centre[k] + away);
            let count = chain.tubes.len();
            let holds = |chart: &Chart| {
                let o = super::ring::point(chart.axes.o);
                let d: [Iv; 3] = core::array::from_fn(|k| at[k] - o[k]);
                let over = [chart.axes.t, chart.axes.e].map(|x| {
                    let r = super::ring::dot(&d, &super::ring::point(x));
                    (r.lo(), r.hi())
                });
                chart.holds(pair, [p, q], over)
            };
            let tube = (0..count)
                .map(|i| (hint + i) % count)
                .find(|&i| holds(&chain.tubes[i].chart));
            if let Some(i) = tube {
                hint = i;
                let tube = &chain.tubes[i];
                let height = sum * tube.lean;
                if !chain.touch {
                    let side = height / tube.steep;
                    worst = worst.max((side + height) * tube.lean * (1.0 + 1e-12));
                    continue;
                }
                if let Some(sine) = parallel(pair, traces, a, b)
                    && let s = 2.0 * sine * tube.lean * tube.lean
                    && s * s < height * tube.steep
                {
                    // `|g| ≤ height` and `|g_e| ≤ s` on the curve.
                    let least = height + s * s / tube.steep;
                    let band = s / tube.steep + (2.0 * least / tube.steep).sqrt();
                    worst = worst.max((band + height) * tube.lean * (1.0 + 1e-12));
                    continue;
                }
            } else if own.iter().any(|core| holds(&core.chart)) {
                continue;
            }
        }
        if !(a < m && m < b && b - a > 1e-12 * (end - start)) {
            return None;
        }
        stack.push((m, b));
        stack.push((a, m));
    }
    Some(worst)
}

fn panel(trace: &Trace, m: f64) -> Option<&Panel> {
    let i = trace.panels.partition_point(|p| p.a <= m).checked_sub(1)?;
    trace.panels.get(i)
}

/// Hull of the surface parameters over a part of one panel.
fn path(trace: &Trace, a: f64, b: f64) -> Option<[Iv; 2]> {
    let panel = panel(trace, 0.5 * (a + b))?;
    let at = |t: f64| (Iv::pt(t) - Iv::pt(panel.a)).div(Iv::pt(panel.b) - Iv::pt(panel.a));
    let (lo, hi) = (at(a).lo().max(0.0), at(b).hi().min(1.0));
    let s = Iv::new(lo, hi);
    let mid = panel.at(Jet::<Iv, 3>::var(Iv::pt(s.mid())));
    let all = panel.at(Jet::<Iv, 3>::var(s));
    let h = Iv::new(-0.5, 0.5) * Iv::pt(s.width() * (1.0 + 1e-12));
    let hull = panel.hull();
    Some(core::array::from_fn(|k| {
        let x = mid[k].c[0] + mid[k].c[1] * h + all[k].c[2] * h.sqr();
        // The coefficients bound the path as well.
        x.meet(Iv::new(hull[k].0, hull[k].1)).unwrap_or(x)
    }))
}

/// Bound of the sine of the angle between the normals along both traces.
fn parallel(pair: Pair, traces: &[Trace; 2], a: f64, b: f64) -> Option<f64> {
    const TERMS: usize = 7;
    let m = 0.5 * (a + b);
    let half = (b - m).max(m - a) * (1.0 + 1e-12);
    let mut paths = [[[Iv::ZERO; ORDER]; 2]; 2];
    let mut patches = Vec::with_capacity(2);
    for (i, slot) in paths.iter_mut().enumerate() {
        let p = panel(&traces[i], m)?;
        let whole = Iv::pt(p.b) - Iv::pt(p.a);
        let at = |t: Iv| (t - Iv::pt(p.a)).div(whole);
        let (from, to) = (at(Iv::pt(m)), at(Iv::pt(m) + Iv::pt(half)));
        for (k, q) in p.q.iter().enumerate() {
            // Power coefficients about the middle.
            let mut c = [H0; ORDER];
            for (c, x) in c.iter_mut().zip(q) {
                c[0] = Iv::pt(*x);
            }
            let series = powers(&c, q.len() - 1, from, to);
            slot[k] = core::array::from_fn(|j| if j < q.len() { series[j][0] } else { Iv::ZERO });
        }
        patches.push(&pair[i].surface.patches()[pair[i].surface.patch_index(p.cell)]);
    }
    let along = |x: Iv| {
        let x = Jet::<Iv, TERMS>::var(x);
        let n = [0, 1].map(|i| {
            let uv = paths[i].map(|c| {
                c.iter()
                    .rev()
                    .fold(Jet::cst(Iv::ZERO), |acc, c| acc * x + Jet::cst(*c))
            });
            patches[i].local(uv).m
        });
        (cross(&n[0], &n[1]), n)
    };
    let (mid, _) = along(Iv::ZERO);
    let (all, n) = along(Iv::new(-1.0, 1.0));
    let bound: [Iv; 3] = core::array::from_fn(|k| {
        let mut sum = Iv::ZERO;
        for i in 0..TERMS {
            let c = if i + 1 == TERMS { &all } else { &mid };
            sum = sum + Iv::pt(c[k].c[i].mag());
        }
        sum
    });
    let size = n.map(|n| norm(&[n[0].c[0], n[1].c[0], n[2].c[0]]));
    let sine = norm(&bound).div(size[0] * size[1]).hi();
    sine.is_finite().then_some(sine)
}
