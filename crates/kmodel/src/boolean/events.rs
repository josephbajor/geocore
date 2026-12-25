//! Stage 2: events, canonical vertices, and elementary segments.
//!
//! Event points on every carrier are its operand vertices and its crossings
//! with every support that does not contain it. All points are clustered
//! globally into canonical vertices with the certified three-way point
//! comparison, so a geometric point has one identity everywhere. Carriers
//! are then split into elementary segments between consecutive events; the
//! same geometric segment therefore has one identity on every support that
//! contains it, which makes sewing purely combinatorial.

use super::model::{CVert, Model, NOV, Seg, box_union, boxes_overlap, in_box};
use super::{BooleanError, Operand, ambiguous, internal};
use crate::geom::{Curv, TAU};
use crate::geom_meet::{CurveMeet, PointKind, curve_meet};
use crate::numeric::{EPS_OFF, Mag, mag, same_point};
use kgeom::vec::Vec3;
use std::collections::BTreeMap;

/// Grid cell size for the point-clustering index (far above `EPS_OFF`).
const GRID: f64 = 1e-4;

type Key = (i64, i64, i64);

fn key(p: Vec3) -> Option<Key> {
    let f = |x: f64| {
        let k = (x / GRID).floor();
        (k.is_finite() && k.abs() < 1e15).then_some(k as i64)
    };
    Some((f(p.x)?, f(p.y)?, f(p.z)?))
}

/// Global clustering of points into canonical vertices.
struct Clusters {
    grid: BTreeMap<Key, Vec<usize>>,
}

impl Clusters {
    fn find_or_add(
        &mut self,
        m: &mut Model,
        p: Vec3,
        source: Option<ktopo::entity::VertexId>,
    ) -> Result<usize, BooleanError> {
        let k = key(p).ok_or(ambiguous("non-finite event point", p))?;
        let mut hit = None;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let kk = (k.0 + dx, k.1 + dy, k.2 + dz);
                    if let Some(list) = self.grid.get(&kk) {
                        for &v in list {
                            match same_point(m.verts[v].p, p) {
                                Mag::On => {
                                    if hit.is_none_or(|h| v < h) {
                                        hit = Some(v);
                                    }
                                }
                                Mag::Off => {}
                                Mag::Ambiguous => return Err(ambiguous("point coincidence", p)),
                            }
                        }
                    }
                }
            }
        }
        if let Some(v) = hit {
            return Ok(v);
        }
        m.verts.push(CVert { p, source });
        let id = m.verts.len() - 1;
        self.grid.entry(k).or_default().push(id);
        Ok(id)
    }
}

/// Union of the boxes of the faces on a carrier's supports.
fn carrier_box(m: &Model, c: usize) -> Option<(Vec3, Vec3)> {
    let mut out: Option<(Vec3, Vec3)> = None;
    for &s in &m.carriers[c].supports {
        for &f in &m.supports[s].faces {
            let b = m.faces[f].bbox;
            out = Some(out.map_or(b, |o| box_union(o, b)));
        }
    }
    out
}

/// Run stage 2 on a model built by stage 1.
pub fn run(m: &mut Model) -> Result<(), BooleanError> {
    let mut cl = Clusters {
        grid: BTreeMap::new(),
    };
    m.raw_canon.clear();
    for i in 0..m.raw.len() {
        let (p, src) = (m.raw[i].p, m.raw[i].source);
        let v = cl.find_or_add(m, p, src)?;
        m.raw_canon.push(v);
    }
    let boxes: Vec<_> = (0..m.carriers.len()).map(|c| carrier_box(m, c)).collect();
    let mut on: Vec<Vec<usize>> = vec![Vec::new(); m.carriers.len()];
    for c in 0..m.carriers.len() {
        let Some(cb) = boxes[c] else { continue };
        for s in 0..m.supports.len() {
            if m.carriers[c].supports.contains(&s) {
                continue;
            }
            let fboxes: Vec<_> = m.supports[s]
                .faces
                .iter()
                .map(|&f| m.faces[f].bbox)
                .collect();
            if !fboxes.iter().any(|b| boxes_overlap(*b, cb, EPS_OFF)) {
                continue;
            }
            let at = m.carriers[c].curv.eval(0.0);
            match curve_meet(&m.carriers[c].curv, &m.supports[s].surf, &m.ext) {
                CurveMeet::Points(ps) => {
                    for (p, kind) in ps {
                        if !in_box(p, cb, EPS_OFF) || !fboxes.iter().any(|b| in_box(p, *b, EPS_OFF))
                        {
                            continue;
                        }
                        // A tangential touch becomes an event too: the split
                        // gives the arrangement a vertex where the curves
                        // meet, and the rotation system orders the tangent
                        // departures by curvature.
                        let _ = matches!(kind, PointKind::Tangent);
                        let v = cl.find_or_add(m, p, None)?;
                        on[c].push(v);
                    }
                }
                CurveMeet::NonRepresentable(what) => {
                    return Err(BooleanError::NonRepresentableIntersection {
                        what,
                        at: at.to_array(),
                    });
                }
                CurveMeet::Ambiguous(what) => return Err(ambiguous(what, at)),
            }
        }
    }
    for e in 0..m.edges.len() {
        if !m.edges[e].ring {
            let c = m.edges[e].carrier;
            for k in 0..2 {
                on[c].push(m.raw_canon[m.edges[e].raw_v[k]]);
            }
        }
    }
    // Safety pass: every canonical vertex on a carrier is an event of it.
    for (c, bx) in boxes.iter().enumerate() {
        let Some(cb) = bx else { continue };
        for v in 0..m.verts.len() {
            if !in_box(m.verts[v].p, *cb, EPS_OFF) {
                continue;
            }
            match mag(m.carriers[c].curv.dist_full(m.verts[v].p)) {
                Mag::On => on[c].push(v),
                Mag::Off => {}
                Mag::Ambiguous => return Err(ambiguous("vertex on carrier", m.verts[v].p)),
            }
        }
    }
    for (c, mut vs) in on.into_iter().enumerate() {
        vs.sort_unstable();
        vs.dedup();
        order_events(m, &mut cl, c, vs)?;
    }
    split_carriers(m);
    map_edges(m)?;
    map_faces(m)?;
    charts(m);
    Ok(())
}

fn order_events(
    m: &mut Model,
    cl: &mut Clusters,
    c: usize,
    vs: Vec<usize>,
) -> Result<(), BooleanError> {
    let curv = m.carriers[c].curv;
    let mut ev: Vec<(f64, usize)> = vs.iter().map(|&v| (curv.param(m.verts[v].p), v)).collect();
    if curv.is_circle() && ev.len() == 1 {
        // A circle needs two vertices to be split into proper arcs.
        let t = ev[0].0 + 0.5 * TAU;
        let p = curv.eval(t);
        let v = cl.find_or_add(m, p, None)?;
        if v == ev[0].1 {
            return Err(internal("antipodal vertex coincides"));
        }
        ev.push((curv.param(p), v));
    }
    ev.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    for w in ev.windows(2) {
        if w[1].0 - w[0].0 <= 0.0 {
            return Err(ambiguous("event order on carrier", m.verts[w[0].1].p));
        }
    }
    if curv.is_circle() && ev.len() >= 2 {
        let (first, last) = (ev[0].0, ev[ev.len() - 1].0);
        if first + TAU - last <= 0.0 {
            return Err(ambiguous("event order on circle", m.verts[ev[0].1].p));
        }
    }
    m.carriers[c].events = ev;
    Ok(())
}

fn split_carriers(m: &mut Model) {
    for c in 0..m.carriers.len() {
        let ev = m.carriers[c].events.clone();
        let circle = m.carriers[c].curv.is_circle();
        let mut segs = Vec::new();
        let mut push = |m: &mut Model, s: Seg| {
            m.segs.push(s);
            segs.push(m.segs.len() - 1);
        };
        if circle && ev.is_empty() {
            push(
                m,
                Seg {
                    carrier: c,
                    t0: 0.0,
                    t1: TAU,
                    v: [NOV, NOV],
                    ring: true,
                },
            );
        } else {
            for w in ev.windows(2) {
                push(
                    m,
                    Seg {
                        carrier: c,
                        t0: w[0].0,
                        t1: w[1].0,
                        v: [w[0].1, w[1].1],
                        ring: false,
                    },
                );
            }
            if circle && ev.len() >= 2 {
                let (l, f) = (ev[ev.len() - 1], ev[0]);
                push(
                    m,
                    Seg {
                        carrier: c,
                        t0: l.0,
                        t1: f.0 + TAU,
                        v: [l.1, f.1],
                        ring: false,
                    },
                );
            }
        }
        m.carriers[c].segs = segs;
    }
}

fn invalid_edge(m: &Model, e: usize, reason: &'static str) -> BooleanError {
    BooleanError::InvalidOperand {
        operand: if m.edges[e].op == 0 {
            Operand::A
        } else {
            Operand::B
        },
        reason,
        index: e,
    }
}

fn map_edges(m: &mut Model) -> Result<(), BooleanError> {
    for e in 0..m.edges.len() {
        let c = m.edges[e].carrier;
        let segs = m.carriers[c].segs.clone();
        if m.edges[e].ring {
            m.edges[e].segs = segs;
            continue;
        }
        let ed = &m.edges[e];
        let (mut a, mut b) = (m.raw_canon[ed.raw_v[0]], m.raw_canon[ed.raw_v[1]]);
        if ed.rev {
            core::mem::swap(&mut a, &mut b);
        }
        if a == b {
            return Err(invalid_edge(
                m,
                e,
                "edge shorter than the linear resolution",
            ));
        }
        let ev = &m.carriers[c].events;
        let ia = ev
            .iter()
            .position(|x| x.1 == a)
            .ok_or(internal("edge start not an event"))?;
        let ib = ev
            .iter()
            .position(|x| x.1 == b)
            .ok_or(internal("edge end not an event"))?;
        let n = ev.len();
        let idx: Vec<usize> = if m.carriers[c].curv.is_circle() {
            let k = (ib + n - ia) % n;
            (0..k).map(|j| (ia + j) % n).collect()
        } else if ia < ib {
            (ia..ib).collect()
        } else {
            return Err(invalid_edge(
                m,
                e,
                "edge direction inconsistent with its range",
            ));
        };
        let walked: f64 = idx
            .iter()
            .map(|&i| m.segs[segs[i]].t1 - m.segs[segs[i]].t0)
            .sum();
        let tol = match m.carriers[c].curv {
            Curv::Line { .. } => 1e-6,
            Curv::Circle(_, r) => 1e-6 / r.min(1.0),
        };
        if (walked - m.edges[e].sweep).abs() > tol {
            return Err(invalid_edge(
                m,
                e,
                "edge range inconsistent with its vertices",
            ));
        }
        m.edges[e].segs = idx.into_iter().map(|i| segs[i]).collect();
    }
    Ok(())
}

fn map_faces(m: &mut Model) -> Result<(), BooleanError> {
    for f in 0..m.faces.len() {
        let mut bnd = Vec::new();
        let mut set = BTreeMap::new();
        for lp in &m.faces[f].loops {
            let mut hes = Vec::new();
            for &(e, fwd) in lp {
                let ed = &m.edges[e];
                let cf = fwd != ed.rev;
                if cf {
                    hes.extend(ed.segs.iter().map(|&s| (s, true)));
                } else {
                    hes.extend(ed.segs.iter().rev().map(|&s| (s, false)));
                }
            }
            if !m.faces[f].pos {
                hes.reverse();
                for h in &mut hes {
                    h.1 = !h.1;
                }
            }
            let n = hes.len();
            for k in 0..n {
                let (h, g) = (hes[k], hes[(k + 1) % n]);
                if m.segs[h.0].ring {
                    if n != 1 {
                        return Err(internal("ring segment in a multi-segment loop"));
                    }
                } else if m.he_end(h) != m.he_start(g) {
                    return Err(BooleanError::InvalidOperand {
                        operand: if m.faces[f].op == 0 {
                            Operand::A
                        } else {
                            Operand::B
                        },
                        reason: "face loop does not close after vertex clustering",
                        index: f,
                    });
                }
                if set.insert(h.0, h.1).is_some() {
                    return Err(internal("face uses a segment twice"));
                }
            }
            bnd.push(hes);
        }
        m.faces[f].bnd = bnd;
        m.faces[f].bnd_set = set;
    }
    Ok(())
}

/// Canonical cylinder chart data: vertices on rulings share the ruling's
/// angle and vertices on circles share the circle's height, so rulings are
/// exactly radial and circles exactly concentric in the polar chart.
fn charts(m: &mut Model) {
    for s in 0..m.supports.len() {
        let crate::geom::Surf::Cyl(fr, r) = m.supports[s].surf else {
            continue;
        };
        let mut hmax = f64::NEG_INFINITY;
        let mut vt = BTreeMap::new();
        let mut vh = BTreeMap::new();
        for &c in &m.supports[s].carriers {
            let car = &m.carriers[c];
            match car.curv {
                Curv::Line { o, .. } => {
                    let th = fr.angle_of(o);
                    for &(_, v) in &car.events {
                        vt.entry(v).or_insert(th);
                        hmax = hmax.max(fr.local(m.verts[v].p).z);
                    }
                }
                Curv::Circle(cf, _) => {
                    let h = fr.local(cf.o).z;
                    hmax = hmax.max(h);
                    for &(_, v) in &car.events {
                        vh.entry(v).or_insert(h);
                    }
                }
            }
        }
        if !hmax.is_finite() {
            hmax = 0.0;
        }
        let sp = &mut m.supports[s];
        sp.vtheta = vt;
        sp.vh = vh;
        sp.hmax = hmax;
        sp.r0 = hmax + 2.0 * r;
    }
}
