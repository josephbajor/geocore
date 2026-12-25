//! Two faces next to what they share.
//!
//! Around a shared edge or vertex no search of cells ever ends: the faces do
//! meet there. A *zone* is a rectangle of each face, given as parameters,
//! for which the faces are certified to meet in nothing but the shared edge
//! or vertex. The argument does not depend on the carriers or on the angle.
//!
//! *Along an edge.* Let `E(t)` be the edge and `ν` a direction of the
//! parameter plane, into the face. When the path of the edge crosses every
//! line along `ν` through the rectangle once, always the same way, every
//! point of the surface there is `E(t) + λ G` with `G` in the box of the
//! derivatives along `ν`, and `λ ≥ 0` for points of the face when no other
//! path comes near.
//! A common point of both faces gives
//!
//! `(t − s) D + λ G − μ H = 0`, `λ, μ ≥ 0`, `D` in the box of `E'`.
//!
//! A direction `w` across the edge with `w·G > 0 > w·H` over the boxes, and
//! `w·D` small against them, leaves only `λ = μ = 0`: the edge itself. Such a
//! `w` exists unless the faces fold back on each other; faces that continue
//! each other smoothly are the easiest case.
//!
//! Faces that cross at a clear angle need less: when no `D`, `G`, `H` of the
//! boxes are linearly dependent, the zero solution is the only one with any
//! signs, and it does not matter which other parts of the faces come near.
//!
//! *At a vertex.* The part of a face between two of its edges is a sector,
//! cut into sectors of less than about a hundred degrees. Two sectors that do
//! not run along the same shared edge must be separated by a plane through
//! the vertex; two that do are compared as along an edge.

use core::f64::consts::TAU;

use kgeom::vec::Vec3;

use super::scene::Scene;
use super::sheet::{Sheet, enters, length, moved, strip};
use super::track::Edge;
use crate::freeform::embed_pole::spokes;
use crate::freeform::ring::{cross, dot, point};
use crate::geom::norm_angle;
use crate::numeric::EPS_ON;
use crate::ssi::num::Iv;

type Box3 = [Iv; 3];

/// Halvings of the radius of a vertex zone.
const SHRINKS: usize = 26;
/// Pieces of an edge examined.
const PIECES: usize = 4000;
/// Largest angle of a sector taken whole.
const SECTOR: f64 = 1.7;

/// A rectangle of each face; either may run past a seam.
pub(super) struct Zone {
    pub rects: [[Iv; 2]; 2],
}

fn within(small: &[Iv; 2], big: &[Iv; 2], moves: &[[f64; 2]]) -> bool {
    moves.iter().any(|m| {
        (0..2).all(|k| big[k].lo() <= small[k].lo() + m[k] && small[k].hi() + m[k] <= big[k].hi())
    })
}

/// The zones of a pair of faces.
pub(super) struct Seals {
    zones: Vec<Zone>,
    moves: [Vec<[f64; 2]>; 2],
}

impl Seals {
    /// Whether the faces are known to meet over two rectangles only in what
    /// they share.
    pub fn hold(&self, a: &[Iv; 2], b: &[Iv; 2]) -> bool {
        self.zones.iter().any(|z| {
            within(a, &z.rects[0], &self.moves[0]) && within(b, &z.rects[1], &self.moves[1])
        })
    }

    /// Certify what can be of the surroundings of all shared vertices and
    /// edges of two different faces.
    pub fn new(scene: &Scene<'_>, pair: [&Sheet; 2]) -> Seals {
        let mut out = Seals {
            zones: Vec::new(),
            moves: pair.map(Sheet::moves),
        };
        let [f, g] = pair.map(|s| s.face);
        for v in scene.shared_vertices(f, g) {
            out.zones.extend(vertex_zone(scene, pair, v));
        }
        let corners = out.zones.len();
        for e in scene.shared_edges(f, g) {
            out.along(scene, pair, e, corners);
        }
        out
    }

    fn along(&mut self, scene: &Scene<'_>, pair: [&Sheet; 2], e: usize, corners: usize) {
        let edge = &scene.edges[e];
        let sides = pair.map(|s| s.passes.iter().position(|p| p.edge == e));
        let [Some(a), Some(b)] = sides else { return };
        let passes = [a, b];
        const START: usize = 8;
        let at = |k: usize| {
            if k == START {
                edge.t1
            } else {
                edge.t0 + (edge.t1 - edge.t0) * k as f64 / START as f64
            }
        };
        let mut stack: Vec<(f64, f64)> = (0..START).map(|k| (at(k), at(k + 1))).collect();
        let least = 1e-8 * (edge.t1 - edge.t0);
        let mut work = 0;
        while let Some((a, b)) = stack.pop() {
            work += 1;
            if work > PIECES {
                return;
            }
            let hulls = [0, 1].map(|x| run(pair[x], passes[x], edge, (a, b)).map(|r| r.0));
            if let [Some(p), Some(q)] = &hulls
                && self.zones[..corners].iter().any(|z| {
                    within(p, &z.rects[0], &self.moves[0]) && within(q, &z.rects[1], &self.moves[1])
                })
            {
                continue;
            }
            if let Some(zone) = edge_zone(pair, passes, edge, (a, b)) {
                self.zones.push(zone);
            } else if b - a > least {
                let m = 0.5 * (a + b);
                stack.push((m, b));
                stack.push((a, m));
            }
        }
    }
}

/// Values and rates of a path over a range of edge parameters, lifted to one
/// continuous path; a range of a ring may run past its ends.
fn run(sheet: &Sheet, pass: usize, edge: &Edge, (a, b): (f64, f64)) -> Option<([Iv; 2], [Iv; 2])> {
    let panels = &sheet.passes[pass].panels;
    let (first, last) = (panels.first()?, panels.last()?);
    let turn = edge.t1 - edge.t0;
    let period = [0, 1].map(|k| sheet.period(k));
    // What a whole turn of a ring adds to the parameters.
    let wind = [0, 1].map(|k| {
        let run =
            last.end(true)[k] - first.end(false)[k] + (last.turns[k] - first.turns[k]) * period[k];
        if period[k] > 0.0 {
            (run / period[k]).round() * period[k]
        } else {
            0.0
        }
    });
    let rounds: &[f64] = if edge.ring { &[-1.0, 0.0, 1.0] } else { &[0.0] };
    let mut out: Option<([Iv; 2], [Iv; 2])> = None;
    for &r in rounds {
        let (lo, hi) = (a - r * turn, b - r * turn);
        for panel in panels.iter().filter(|p| p.a < hi && lo < p.b) {
            let (value, rate) = strip(panel, (lo.max(panel.a), hi.min(panel.b)));
            let value =
                [0, 1].map(|k| moved(moved(value[k], panel.turns[k] * period[k]), r * wind[k]));
            out = Some(out.map_or((value, rate), |(v, d)| {
                (
                    [0, 1].map(|k| v[k].hull(value[k])),
                    [0, 1].map(|k| d[k].hull(rate[k])),
                )
            }));
        }
    }
    out
}

/// Whether the paths keep out of a rectangle but for given parts: a pass and
/// the range of edge parameters excused.
fn lonely(sheet: &Sheet, rect: &[Iv; 2], excused: &[(usize, (f64, f64), Option<f64>)]) -> bool {
    let moves = sheet.moves();
    let margin = sheet.width.map(|w| 1e-12 * w);
    sheet.passes.iter().enumerate().all(|(index, pass)| {
        pass.panels.iter().all(|panel| {
            let mut parts = vec![(panel.a, panel.b)];
            for &(p, (a, b), turn) in excused {
                if p != index {
                    continue;
                }
                let turns: Vec<f64> = turn.map_or(vec![0.0], |t| vec![-t, 0.0, t]);
                for t in turns {
                    parts = parts
                        .into_iter()
                        .flat_map(|(x, y)| [(x, y.min(a + t)), (x.max(b + t), y)])
                        .filter(|(x, y)| x < y)
                        .collect();
                }
            }
            parts.into_iter().all(|(x, y)| {
                let mut stack = vec![(x, y, 10)];
                while let Some((x, y, depth)) = stack.pop() {
                    let whole = x == panel.a && y == panel.b;
                    let near = if whole {
                        moves.iter().any(|m| enters(&panel.q, *m, rect, margin))
                    } else {
                        let (v, _) = strip(panel, (x, y));
                        moves.iter().any(|m| {
                            (0..2).all(|k| {
                                v[k].lo() + m[k] <= rect[k].hi() + margin[k]
                                    && v[k].hi() + m[k] >= rect[k].lo() - margin[k]
                            })
                        })
                    };
                    if !near {
                        continue;
                    }
                    if whole || depth == 0 {
                        return false;
                    }
                    let m = 0.5 * (x + y);
                    stack.push((x, m, depth - 1));
                    stack.push((m, y, depth - 1));
                }
                true
            })
        })
    })
}

fn cross2(a: [Iv; 2], b: [f64; 2]) -> Iv {
    a[0] * Iv::pt(b[1]) - a[1] * Iv::pt(b[0])
}

/// The parameter direction of a tangent vector.
fn pull([su, sv]: [Vec3; 2], g: Vec3) -> Option<[f64; 2]> {
    let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let det = a * c - b * b;
    let (p, q) = (g.dot(su), g.dot(sv));
    (det > 1e-14 * a * c).then(|| [(p * c - q * b) / det, (q * a - p * b) / det])
}

fn along(d: &[Box3; 2], nu: [f64; 2]) -> Box3 {
    core::array::from_fn(|k| d[0][k] * Iv::pt(nu[0]) + d[1][k] * Iv::pt(nu[1]))
}

fn middle(b: &Box3) -> Vec3 {
    Vec3::new(b[0].mid(), b[1].mid(), b[2].mid())
}

/// Whether `x D + λ G − μ H = 0` with `λ, μ ≥ 0` has the zero solution only,
/// for all vectors of the boxes; and by how much the least of `w·G` and
/// `−w·H` exceeds zero.
fn wedge(g: &Box3, h: &Box3, d: &Box3) -> Option<f64> {
    let along = middle(d).normalized()?;
    let across = |b: &Box3| {
        let v = middle(b);
        (v - along * v.dot(along)).normalized()
    };
    let w = across(g)? - across(h)?;
    if w.norm() < 1e-3 {
        return None;
    }
    let (w, axis) = (point(w.normalized()?), point(along));
    let (a, b) = (dot(&w, g).lo(), -dot(&w, h).hi());
    let (drift, pace) = (dot(&w, d).mag(), dot(&axis, d).lo());
    let (p, q) = (dot(&axis, g).mag(), dot(&axis, h).mag());
    let sure = a > 0.0 && b > 0.0 && pace > 0.0;
    (sure && 2.0 * drift * p < a * pace && 2.0 * drift * q < b * pace).then_some(a.min(b))
}

/// What a face contributes along an edge: the rectangle and the box of the
/// derivatives into the face.
struct Border {
    rect: [Iv; 2],
    inward: Box3,
    /// No other path comes near: the face lies on the inner side only.
    alone: bool,
}

fn border(
    sheet: &Sheet,
    pass: usize,
    edge: &Edge,
    (a, b): (f64, f64),
    room: f64,
) -> Option<Border> {
    let h = b - a;
    let (hull, _) = run(sheet, pass, edge, (a, b))?;
    let wide = (a - room * h, b + room * h);
    let (reach, rate) = run(sheet, pass, edge, wide)?;
    let mid = [0, 1].map(|k| hull[k].mid());
    let ders = sheet.surface.eval_derivs(mid, 1);
    let (axes, n) = ([ders.du, ders.dv], sheet.normal(mid)?);
    let d = edge.heading(0.5 * (a + b))?;
    let way = if sheet.passes[pass].forward {
        1.0
    } else {
        -1.0
    };
    let nu = pull(axes, n.cross(d) * way)?;
    let size = edge.slope(0.5 * (a + b)).norm() * h;
    let domain = sheet.surface.domain();
    let rect = [0, 1].map(|k| {
        let m = size / axes[k].norm();
        let (lo, hi) = (hull[k].lo() - m, hull[k].hi() + m);
        if sheet.period(k) > 0.0 {
            Iv::new(lo, hi)
        } else {
            Iv::new(lo.max(domain[k].0), hi.min(domain[k].1))
        }
    });
    let full = [0, 1].map(|k| rect[k].hull(reach[k]));
    if (0..2).any(|k| {
        !full[k].is_finite() || full[k].width() > 0.45 * sheet.width[k] && sheet.period(k) > 0.0
    }) {
        return None;
    }
    // The path crosses the lines along `nu` one way, and all of those that
    // meet the rectangle.
    let sense = Iv::pt(way);
    if (cross2(rate, nu) * sense).lo() <= 0.0 {
        return None;
    }
    let rank = |uv: [Iv; 2]| cross2(uv, nu) * sense;
    let ends = [wide.0, wide.1].map(|t| {
        let step = 1e-9 * h;
        let part = if t < b { (t, t + step) } else { (t - step, t) };
        run(sheet, pass, edge, part).map(|r| rank(r.0))
    });
    let [Some(first), Some(last)] = ends else {
        return None;
    };
    let all = rank(rect);
    if !(first.hi() < all.lo() && all.hi() < last.lo()) {
        return None;
    }
    let turn = edge.ring.then_some(edge.t1 - edge.t0);
    // The path beyond the wide range leaves the rectangle it covers through
    // its corners; a little more of it is known to run on the same way.
    let far = (a - (room + 1.0) * h, b + (room + 1.0) * h);
    let (_, rate) = run(sheet, pass, edge, far)?;
    if (cross2(rate, nu) * sense).lo() <= 0.0 {
        return None;
    }
    Some(Border {
        rect,
        inward: self::along(&sheet.over(full)?.d, nu),
        alone: lonely(sheet, &full, &[(pass, far, turn)]),
    })
}

fn edge_zone(
    pair: [&Sheet; 2],
    passes: [usize; 2],
    edge: &Edge,
    (a, b): (f64, f64),
) -> Option<Zone> {
    const ROOM: f64 = 4.0;
    let h = b - a;
    let far = (a - (ROOM + 1.0) * h, b + (ROOM + 1.0) * h);
    let fits = if edge.ring {
        far.1 - far.0 < 0.9 * (edge.t1 - edge.t0)
    } else {
        far.0 >= edge.t0 && far.1 <= edge.t1
    };
    if !fits {
        return None;
    }
    let f = border(pair[0], passes[0], edge, (a, b), ROOM)?;
    let g = border(pair[1], passes[1], edge, (a, b), ROOM)?;
    let d = edge.jets::<2>(Iv::new(far.0, far.1)).map(|x| x.c[1]);
    // The paths are off the edge by their deviations; the faces may meet as
    // far from the edge as that takes them.
    let off = pair[0].passes[passes[0]].deviation + pair[1].passes[passes[1]].deviation;
    // What a form tolerates between an edge and its faces is no contact.
    let still = EPS_ON.max(4.0 * off);
    let (p, q) = (length(&f.inward), length(&g.inward));
    let volume = dot(&cross(&f.inward, &g.inward), &d).mig();
    let across = volume > 0.0 && 2.0 * off * p * q * length(&d) / volume <= still;
    let folded = || {
        let sure = wedge(&f.inward, &g.inward, &d)?;
        (4.0 * off * p.max(q) / sure <= still).then_some(())
    };
    (across || f.alone && g.alone && folded().is_some()).then_some(Zone {
        rects: [f.rect, g.rect],
    })
}

/// A part of a face at a vertex: directions whose positive combinations hold
/// all of its points as seen from the vertex.
struct Sector {
    spokes: [Box3; 2],
    /// The edge it runs along and the box of the derivatives away from it.
    beside: Option<(usize, Box3)>,
}

/// A face at a vertex.
struct Corner {
    rect: [Iv; 2],
    sectors: Vec<Sector>,
    /// Edge parameters used at each edge end there.
    used: Vec<(usize, (f64, f64))>,
}

/// An edge of a face at a vertex.
struct End {
    pass: usize,
    /// Parameter at the vertex and the sense away from it.
    t: f64,
    way: f64,
}

/// The pairs of edge ends between which the face lies at `v`: the end left
/// by the loop, then the one it arrives at. The face lies to the left of the
/// first, seen from the vertex.
fn turns_at(scene: &Scene<'_>, sheet: &Sheet, v: usize) -> Vec<[End; 2]> {
    let mut out = Vec::new();
    let count = sheet.passes.len();
    for i in 0..count {
        let p = &sheet.passes[i];
        // The next pass of the same loop.
        let next = if i + 1 < count && sheet.passes[i + 1].lp == p.lp {
            i + 1
        } else {
            match sheet.passes.iter().position(|q| q.lp == p.lp) {
                Some(first) => first,
                None => continue,
            }
        };
        let end = |pass: usize, arrives: bool| {
            let edge = &scene.edges[sheet.passes[pass].edge];
            let high = sheet.passes[pass].forward == arrives;
            let (t, way) = if high {
                (edge.t1, -1.0)
            } else {
                (edge.t0, 1.0)
            };
            let vertex = edge.verts.map(|w| w[usize::from(high)]);
            (vertex, End { pass, t, way })
        };
        let ((a, arrive), (b, leave)) = (end(i, true), end(next, false));
        if a == Some(v) && b == Some(v) {
            out.push([leave, arrive]);
        }
    }
    out
}

fn vertex_zone(scene: &Scene<'_>, pair: [&Sheet; 2], v: usize) -> Option<Zone> {
    let ends = pair.map(|s| turns_at(scene, s, v));
    if ends.iter().any(Vec::is_empty) {
        return None;
    }
    let shortest = pair
        .iter()
        .zip(&ends)
        .flat_map(|(s, e)| e.iter().flatten().map(|x| s.passes[x.pass].edge))
        .map(|e| {
            let edge = &scene.edges[e];
            edge.slope(0.5 * (edge.t0 + edge.t1)).norm() * (edge.t1 - edge.t0)
        })
        .fold(f64::INFINITY, f64::min);
    let mut r = 0.15 * shortest;
    for _ in 0..SHRINKS {
        let corners = [0, 1].map(|x| corner(scene, pair[x], &ends[x], r));
        if let [Some(f), Some(g)] = &corners
            && parted(scene, f, g)
        {
            return Some(Zone {
                rects: [f.rect, g.rect],
            });
        }
        r *= 0.5;
    }
    None
}

/// Whether the parts of two faces at a vertex meet only there and in shared
/// edges.
fn parted(scene: &Scene<'_>, f: &Corner, g: &Corner) -> bool {
    f.sectors.iter().all(|a| {
        g.sectors.iter().all(|b| {
            if let (Some((e, p)), Some((h, q))) = (&a.beside, &b.beside)
                && e == h
            {
                let range = f
                    .used
                    .iter()
                    .chain(&g.used)
                    .filter(|(x, _)| x == e)
                    .map(|(_, r)| *r)
                    .reduce(|x, y| (x.0.min(y.0), x.1.max(y.1)));
                let Some((lo, hi)) = range else { return false };
                let d = scene.edges[*e].jets::<2>(Iv::new(lo, hi)).map(|x| x.c[1]);
                return wedge(p, q, &d).is_some();
            }
            divided(&a.spokes, &b.spokes)
        })
    })
}

/// Whether a plane through the vertex has both directions of `a` strictly on
/// one side and both of `b` on the other: the nearest point to the origin of
/// the hull of `a` and `−b` is its normal.
fn divided(a: &[Box3; 2], b: &[Box3; 2]) -> bool {
    let dirs: Option<Vec<Vec3>> = a
        .iter()
        .map(|x| middle(x).normalized())
        .chain(b.iter().map(|x| middle(x).normalized().map(|v| -v)))
        .collect();
    let Some(p) = dirs else { return false };
    let mut candidates: Vec<Vec3> = p.clone();
    for i in 0..4 {
        for j in i + 1..4 {
            let d = p[j] - p[i];
            let s = -p[i].dot(d) / d.norm_sq();
            if (0.0..=1.0).contains(&s) {
                candidates.push(p[i] + d * s);
            }
            for k in j + 1..4 {
                let n = d.cross(p[k] - p[i]);
                if n.norm_sq() > 0.0 {
                    candidates.push(n * (n.dot(p[i]) / n.norm_sq()));
                }
            }
        }
    }
    let least = |w: &Vec3| p.iter().map(|x| x.dot(*w)).fold(f64::INFINITY, f64::min);
    let best = candidates
        .iter()
        .filter_map(|w| w.normalized())
        .max_by(|x, y| least(x).total_cmp(&least(y)));
    let Some(w) = best else { return false };
    let w = point(w);
    a.iter().all(|x| dot(&w, x).lo() > 0.0) && b.iter().all(|x| dot(&w, x).hi() < 0.0)
}

fn corner(scene: &Scene<'_>, sheet: &Sheet, ends: &[[End; 2]], r: f64) -> Option<Corner> {
    let first = &ends[0][0];
    let panels = &sheet.passes[first.pass].panels;
    let panel = if first.way > 0.0 {
        panels.first()?
    } else {
        panels.last()?
    };
    let start = usize::from(first.way < 0.0);
    if let Some(side) = panel.poles[start] {
        return polar(scene, sheet, ends, side, r);
    }
    let at = panel.end(first.way < 0.0);
    let ders = sheet.surface.eval_derivs(at, 1);
    let axes = [ders.du, ders.dv];
    let n = sheet.normal(at)?;
    let x = axes[0].normalized()?;
    let y = n.cross(x);
    let domain = sheet.surface.domain();
    let around = |f: f64| {
        [0, 1].map(|k| {
            let m = f * r / axes[k].norm();
            let (lo, hi) = (at[k] - m, at[k] + m);
            if sheet.period(k) > 0.0 {
                Iv::new(lo, hi)
            } else {
                Iv::new(lo.max(domain[k].0), hi.min(domain[k].1))
            }
        })
    };
    let (rect, full) = (around(1.0), around(2.5));
    if (0..2).any(|k| sheet.period(k) > 0.0 && full[k].width() > 0.45 * sheet.width[k]) {
        return None;
    }
    let slopes = sheet.over(full)?.d;
    let mut used = Vec::new();
    let mut excused = Vec::new();
    let mut leave = |end: &End| -> Option<[Iv; 2]> {
        let e = sheet.passes[end.pass].edge;
        let edge = &scene.edges[e];
        let far = end.t + end.way * 5.0 * r / edge.slope(end.t).norm();
        if !edge.has(far) {
            return None;
        }
        let range = (end.t.min(far), end.t.max(far));
        let (_, rate) = run(sheet, end.pass, edge, range)?;
        excused.push((end.pass, range, None));
        used.push((e, range));
        Some(rate.map(|x| x * Iv::pt(end.way)))
    };
    let mut sectors = Vec::new();
    for [out, back] in ends {
        let (p, q) = (leave(out)?, leave(back)?);
        let turn = |d: &[Iv; 2]| {
            let v = axes[0] * d[0].mid() + axes[1] * d[1].mid();
            kcore::math::atan2(v.dot(y), v.dot(x))
        };
        let from = turn(&p);
        let angle = norm_angle(turn(&q) - from);
        if !(1e-3..=TAU - 1e-3).contains(&angle) {
            return None;
        }
        let count = ((angle / SECTOR).ceil() as usize).max(2);
        // Directions between the two edges, in parameters.
        let inner: Option<Vec<[f64; 2]>> = (1..count)
            .map(|i| {
                let (s, c) = kcore::math::sincos(from + angle * i as f64 / count as f64);
                pull(axes, x * c + y * s)
            })
            .collect();
        let inner = inner?;
        let (low, high) = (inner[0], inner[inner.len() - 1]);
        // Counterclockwise from either edge into the face.
        if cross2(p, low).lo() <= 0.0 || cross2(q, high).hi() >= 0.0 {
            return None;
        }
        let box_of = |d: &[Iv; 2]| -> Box3 {
            core::array::from_fn(|k| slopes[0][k] * d[0] + slopes[1][k] * d[1])
        };
        let mut spokes = vec![box_of(&p)];
        spokes.extend(inner.iter().map(|&d| along(&slopes, d)));
        spokes.push(box_of(&q));
        for i in 0..count {
            let beside = if i == 0 {
                Some((sheet.passes[out.pass].edge, along(&slopes, low)))
            } else if i + 1 == count {
                Some((sheet.passes[back.pass].edge, along(&slopes, high)))
            } else {
                None
            };
            sectors.push(Sector {
                spokes: [spokes[i], spokes[i + 1]],
                beside,
            });
        }
    }
    lonely(sheet, &full, &excused).then_some(Corner {
        rect,
        sectors,
        used,
    })
}

/// [`corner`] at a pole: the face lies between two values of the parameter
/// around it.
fn polar(
    scene: &Scene<'_>,
    sheet: &Sheet,
    ends: &[[End; 2]],
    (axis, high): (usize, bool),
    r: f64,
) -> Option<Corner> {
    let [[out, back]] = ends else { return None };
    let other = 1 - axis;
    let domain = sheet.surface.domain();
    // The parameter depth of `r`, along the edge that leaves.
    let edge = &scene.edges[sheet.passes[out.pass].edge];
    let step = r / edge.slope(out.t).norm();
    let (near, _) = run(
        sheet,
        out.pass,
        edge,
        (
            (out.t).min(out.t + out.way * step),
            out.t.max(out.t + out.way * step),
        ),
    )?;
    let depth = near[axis].width();
    let mut rect = domain.map(|(lo, hi)| Iv::new(lo, hi));
    rect[axis] = if high {
        Iv::new(domain[axis].1 - depth, domain[axis].1)
    } else {
        Iv::new(domain[axis].0, domain[axis].0 + depth)
    };
    let mut used = Vec::new();
    let mut excused = Vec::new();
    let mut side = |end: &End| -> Option<Iv> {
        let e = sheet.passes[end.pass].edge;
        let edge = &scene.edges[e];
        let far = end.t + end.way * 3.0 * step;
        if !edge.has(far) {
            return None;
        }
        let range = (end.t.min(far), end.t.max(far));
        let (value, rate) = run(sheet, end.pass, edge, range)?;
        // Steadily away from the pole, past the depth of the rectangle.
        if rate[axis].has_zero() || value[axis].width() <= 1.5 * depth {
            return None;
        }
        excused.push((end.pass, range, None));
        used.push((e, range));
        Some(value[other])
    };
    let (from, to) = (side(out)?, side(back)?);
    // Left of the edge that leaves: a quarter turn from its direction.
    let leaving = if high { -1.0 } else { 1.0 };
    let way = if axis == 0 { leaving } else { -leaving };
    let period = sheet.period(other);
    let mut span = (to.mid() - from.mid()) * way;
    if period > 0.0 && span <= 0.0 {
        span += period;
    }
    if span <= 1e-6 * sheet.width[other] {
        return None;
    }
    let count = ((8.0 * span / sheet.width[other]).ceil() as usize).max(2);
    let mut sectors = Vec::new();
    for i in 0..count {
        let at = |i: usize| from.mid() + way * span * i as f64 / count as f64;
        let (a, b) = (at(i), at(i + 1));
        let mut u = Iv::new(a.min(b), a.max(b));
        if i == 0 {
            u = u.hull(from);
        }
        if i + 1 == count {
            let shift = ((b - to.mid()) / sheet.width[other]).round() * period;
            u = u.hull(to + Iv::pt(shift));
        }
        // In the domain, in up to two parts.
        let mut found: Option<crate::freeform::embed_pole::Spokes> = None;
        for m in [-period, 0.0, period] {
            let (lo, hi) = (
                (u.lo() + m).max(domain[other].0),
                (u.hi() + m).min(domain[other].1),
            );
            if lo >= hi {
                continue;
            }
            let next = spokes(&sheet.surface, (axis, high), Iv::new(lo, hi), depth)?;
            let hull = |a: Box3, b: Box3| core::array::from_fn(|k| a[k].hull(b[k]));
            found = Some(found.map_or(next, |f| crate::freeform::embed_pole::Spokes {
                out: hull(f.out, next.out),
                around: hull(f.around, next.around),
            }));
            if period == 0.0 {
                break;
            }
        }
        let found = found?;
        let away = |way: f64| found.around.map(|x| x * Iv::pt(way));
        let beside = if i == 0 {
            Some((sheet.passes[out.pass].edge, away(way)))
        } else if i + 1 == count {
            Some((sheet.passes[back.pass].edge, away(-way)))
        } else {
            None
        };
        sectors.push(Sector {
            spokes: [found.out; 2],
            beside,
        });
    }
    lonely(sheet, &rect, &excused).then_some(Corner {
        rect,
        sectors,
        used,
    })
}
