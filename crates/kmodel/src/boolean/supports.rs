//! Stage 1: supports and carriers.
//!
//! Every surface of every operand is clustered into a *support* (a class of
//! certified-coincident surfaces). Every edge curve is clustered into a
//! *carrier*; the intersection curves of every pair of supports that carry
//! meeting faces of different operands are added as carriers too. Each
//! carrier then records the supports that contain it.

use super::model::{
    Carrier, Contact, Model, OpEdge, OpFace, RawVert, Support, box_union, boxes_overlap, curve_box,
    in_box,
};
use super::{BooleanError, Operand, ambiguous, internal};
use crate::brep::{Brep, BrepCurve, EdgeSpan};
use crate::geom::{Curve, Surface, TAU};
use crate::geom_meet::{
    Extent, Rel, SurfMeet, Tangency, curve_in_surface, same_curve, same_surface, surface_meet,
};
use crate::numeric::EPS_OFF;
use kgeom::curve::{Circle, Ellipse, Line};
use kgeom::frame::Frame;
use kgeom::vec::Vec3;
use ktopo::entity::Sense;
use std::collections::BTreeMap;

fn invalid(op: usize, reason: &'static str, index: usize) -> BooleanError {
    BooleanError::InvalidOperand {
        operand: if op == 0 { Operand::A } else { Operand::B },
        reason,
        index,
    }
}

fn extent(ops: &[&Brep]) -> Extent {
    let mut bx: Option<(Vec3, Vec3)> = None;
    let mut grow = |b: (Vec3, Vec3)| {
        bx = Some(match bx {
            None => b,
            Some(o) => box_union(o, b),
        });
    };
    for b in ops {
        for v in &b.vertices {
            grow((v.point, v.point));
        }
        for c in &b.curves {
            if let Some(cv) = Curve::of(c).filter(Curve::is_closed) {
                grow(curve_box(&cv, 0.0, 0.0, true));
            }
        }
        for s in &b.surfaces {
            if let Some(bx) = Surface::of(s).and_then(|s| s.closed_box()) {
                grow(bx);
            }
        }
    }
    match bx {
        None => Extent {
            center: Vec3::new(0.0, 0.0, 0.0),
            len: 1.0,
        },
        Some((lo, hi)) => Extent {
            center: (lo + hi) * 0.5,
            len: (hi - lo).norm().max(1e-3),
        },
    }
}

/// Build supports and carriers for the given operands.
pub fn build(ops: &[&Brep]) -> Result<Model, BooleanError> {
    let ext = extent(ops);
    let mut m = Model {
        ext,
        nops: ops.len(),
        supports: Vec::new(),
        carriers: Vec::new(),
        raw: Vec::new(),
        raw_canon: Vec::new(),
        verts: Vec::new(),
        segs: Vec::new(),
        edges: Vec::new(),
        faces: Vec::new(),
        contacts: Vec::new(),
        pending: Vec::new(),
    };
    for (op, b) in ops.iter().enumerate() {
        ingest(&mut m, op, b)?;
    }
    intersection_carriers(&mut m)?;
    containment(&mut m)?;
    Ok(m)
}

fn add_support(
    m: &mut Model,
    s: Surface,
    out: crate::brep::BrepSurface,
) -> Result<usize, BooleanError> {
    for (i, sp) in m.supports.iter().enumerate() {
        match same_surface(&sp.surf, &s, &m.ext) {
            Rel::Yes => return Ok(i),
            Rel::No => {}
            Rel::Ambiguous(what) => return Err(ambiguous(what, s.frame().o)),
        }
    }
    m.supports.push(Support {
        surf: s,
        out,
        faces: Vec::new(),
        carriers: Vec::new(),
        vtheta: BTreeMap::new(),
        vh: BTreeMap::new(),
        hmax: 0.0,
        r0: 0.0,
    });
    Ok(m.supports.len() - 1)
}

/// Cluster a curve into a carrier; returns `(carrier, reversed)`.
fn add_carrier(m: &mut Model, c: Curve, out: BrepCurve) -> Result<(usize, bool), BooleanError> {
    for (i, cr) in m.carriers.iter().enumerate() {
        match same_curve(&cr.curv, &c, &m.ext) {
            Rel::Yes => {
                let rev = match (&cr.curv, &c) {
                    (Curve::Line { d, .. }, Curve::Line { d: d2, .. }) => d.dot(*d2) < 0.0,
                    (Curve::Circle(f, _), Curve::Circle(g, _))
                    | (Curve::Ellipse(f, ..), Curve::Ellipse(g, ..)) => f.z.dot(g.z) < 0.0,
                    _ => return Err(internal("carrier class mismatch")),
                };
                return Ok((i, rev));
            }
            Rel::No => {}
            Rel::Ambiguous(what) => return Err(ambiguous(what, c.eval(0.0))),
        }
    }
    m.carriers.push(Carrier {
        curv: c,
        out,
        supports: Vec::new(),
        events: Vec::new(),
        segs: Vec::new(),
    });
    Ok((m.carriers.len() - 1, false))
}

fn ingest(m: &mut Model, op: usize, b: &Brep) -> Result<(), BooleanError> {
    let vbase = m.raw.len();
    for v in &b.vertices {
        m.raw.push(RawVert {
            p: v.point,
            source: v.source,
        });
    }
    let mut curve_memo: BTreeMap<usize, (usize, bool)> = BTreeMap::new();
    let ebase = m.edges.len();
    for (i, e) in b.edges.iter().enumerate() {
        let ci = e.curve.0;
        let (carrier, crev) = match curve_memo.get(&ci) {
            Some(x) => *x,
            None => {
                let bc = b.curves.get(ci).ok_or(invalid(op, "edge curve index", i))?;
                let c = Curve::of(bc).ok_or(invalid(op, "non-finite curve", ci))?;
                let x = add_carrier(m, c, *bc)?;
                curve_memo.insert(ci, x);
                x
            }
        };
        let own = Curve::of(&b.curves[ci]).ok_or(invalid(op, "non-finite curve", ci))?;
        let (ring, raw_v, sweep, bbox, span) = match e.span {
            EdgeSpan::Ring => (
                true,
                [usize::MAX; 2],
                TAU,
                curve_box(&own, 0.0, TAU, true),
                (0.0, TAU),
            ),
            EdgeSpan::Bounded { range, vertices } => (
                false,
                [vbase + vertices[0].0, vbase + vertices[1].0],
                range.1 - range.0,
                curve_box(&own, range.0, range.1, false),
                range,
            ),
        };
        m.edges.push(OpEdge {
            op,
            carrier,
            rev: crev,
            ring,
            raw_v,
            sweep,
            bbox,
            own: (own, span.0, span.1),
            sources: e.sources.clone(),
            segs: Vec::new(),
        });
    }
    let mut surf_memo: BTreeMap<usize, usize> = BTreeMap::new();
    for (fi, f) in b.faces.iter().enumerate() {
        let si = f.surface.0;
        let bs = b
            .surfaces
            .get(si)
            .ok_or(invalid(op, "face surface index", fi))?;
        let s = Surface::of(bs).ok_or(invalid(op, "non-finite surface", si))?;
        let sup = match surf_memo.get(&si) {
            Some(x) => *x,
            None => {
                let x = add_support(m, s, *bs)?;
                surf_memo.insert(si, x);
                x
            }
        };
        let agree = match (&m.supports[sup].surf, &s) {
            (Surface::Plane(a), Surface::Plane(c)) => a.z.dot(c.z) > 0.0,
            _ => true,
        };
        let pos = agree == (f.sense == Sense::Forward);
        let mut loops = Vec::new();
        let mut bbox: Option<(Vec3, Vec3)> = None;
        for lp in &f.loops {
            let mut l = Vec::new();
            for u in &lp.uses {
                let e = ebase + u.edge.0;
                let oe = m.edges.get(e).ok_or(invalid(op, "edge use index", fi))?;
                let eb = oe.bbox;
                bbox = Some(bbox.map_or(eb, |x| box_union(x, eb)));
                l.push((e, u.sense == Sense::Forward));
            }
            loops.push(l);
        }
        // Faces of a sphere or torus may hold interior extremes of the
        // surface: their box is the surface's.
        let bbox = match (s.closed_box(), bbox) {
            (Some(sb), Some(eb)) => box_union(sb, eb),
            (Some(sb), None) => sb,
            (None, Some(eb)) => eb,
            (None, None) => return Err(invalid(op, "face without edges", fi)),
        };
        m.supports[sup].faces.push(m.faces.len());
        m.faces.push(OpFace {
            op,
            support: sup,
            pos,
            loops,
            sources: f.sources.clone(),
            bnd: Vec::new(),
            bnd_set: BTreeMap::new(),
            bbox,
            chart: None,
            flip: false,
        });
    }
    Ok(())
}

fn neutral_curve(c: &Curve) -> Result<(Curve, BrepCurve), BooleanError> {
    let frame = |f: &crate::geom::Fr| {
        Frame::new(f.o, f.z, f.x).map_err(|_| internal("degenerate curve frame"))
    };
    let out = match c {
        Curve::Line { o, d } => {
            BrepCurve::Line(Line::new(*o, *d).map_err(|_| internal("degenerate line"))?)
        }
        Curve::Circle(f, r) => BrepCurve::Circle(
            Circle::new(frame(f)?, *r).map_err(|_| internal("degenerate circle"))?,
        ),
        Curve::Ellipse(f, a, b) => BrepCurve::Ellipse(
            Ellipse::new(frame(f)?, *a, *b).map_err(|_| internal("degenerate ellipse"))?,
        ),
    };
    let cv = Curve::of(&out).ok_or(internal("non-finite intersection curve"))?;
    Ok((cv, out))
}

/// Parameter interval of a line inside a box inflated by `pad`.
fn line_in_box(o: Vec3, d: Vec3, b: (Vec3, Vec3), pad: f64) -> Option<(f64, f64)> {
    let (o, d) = (o.to_array(), d.to_array());
    let (lo, hi) = (b.0.to_array(), b.1.to_array());
    let mut t0 = f64::NEG_INFINITY;
    let mut t1 = f64::INFINITY;
    for k in 0..3 {
        if d[k].abs() < 1e-300 {
            if o[k] < lo[k] - pad || o[k] > hi[k] + pad {
                return None;
            }
        } else {
            let a = (lo[k] - pad - o[k]) / d[k];
            let c = (hi[k] + pad - o[k]) / d[k];
            t0 = t0.max(a.min(c));
            t1 = t1.min(a.max(c));
        }
    }
    (t0 <= t1).then_some((t0, t1))
}

fn intersection_carriers(m: &mut Model) -> Result<(), BooleanError> {
    if m.nops < 2 {
        return Ok(());
    }
    let ns = m.supports.len();
    for s in 0..ns {
        for t in (s + 1)..ns {
            // Meeting face pairs from different operands.
            let mut pairs = Vec::new();
            for &f in &m.supports[s].faces {
                for &g in &m.supports[t].faces {
                    let (ff, gg) = (&m.faces[f], &m.faces[g]);
                    if ff.op != gg.op
                        && boxes_overlap(ff.bbox, gg.bbox, EPS_OFF)
                        && overlap_in(m, f, g, s)
                        && overlap_in(m, f, g, t)
                    {
                        pairs.push((f, g));
                    }
                }
            }
            if pairs.is_empty() {
                continue;
            }
            let (f0, g0) = pairs[0];
            let at = (m.faces[f0].bbox.0.max(m.faces[g0].bbox.0)
                + m.faces[f0].bbox.1.min(m.faces[g0].bbox.1))
                * 0.5;
            let (curves, tangents) =
                match surface_meet(&m.supports[s].surf, &m.supports[t].surf, &m.ext) {
                    SurfMeet::Meet { curves, tangents } => (curves, tangents),
                    SurfMeet::NonRepresentable(what) => {
                        let mut checks = Vec::new();
                        let mut apart = true;
                        for &(f, g) in &pairs {
                            match super::apart::faces_apart(m, f, g) {
                                Some(c) => checks.extend(c),
                                None => apart = false,
                            }
                        }
                        if apart {
                            // Interior extremes of sphere and torus faces are
                            // checked once faces can locate points.
                            for c in checks {
                                m.pending.push((c, what, at));
                            }
                            continue;
                        }
                        return Err(BooleanError::NonRepresentableIntersection {
                            what,
                            at: at.to_array(),
                        });
                    }
                    SurfMeet::Ambiguous(what) => return Err(ambiguous(what, at)),
                };
            for c in curves {
                let (cv, out) = neutral_curve(&c)?;
                add_carrier(m, cv, out)?;
            }
            for tg in tangents {
                tangency(m, &pairs, tg)?;
            }
        }
    }
    Ok(())
}

/// Exact box of face `f` in the local coordinates of frame `g`: its edges'
/// boxes (extremes of linear functions over plane, cylinder and cone faces
/// lie on their boundary), and the whole surface for spheres and tori.
pub(super) fn face_box_in(m: &Model, f: usize, g: &crate::geom::Fr) -> (Vec3, Vec3) {
    let face = &m.faces[f];
    let bx = m.supports[face.support]
        .surf
        .closed_in_frame(g)
        .and_then(|s| s.closed_box());
    let eb = edge_box_in(m, f, g);
    match (bx, eb) {
        (Some(b), Some(e)) => box_union(b, e),
        (Some(b), None) => b,
        (None, Some(e)) => e,
        (None, None) => face.bbox,
    }
}

/// Exact box of the edges of face `f` in the local coordinates of frame
/// `g` (`None` for a face without edges).
pub(super) fn edge_box_in(m: &Model, f: usize, g: &crate::geom::Fr) -> Option<(Vec3, Vec3)> {
    let face = &m.faces[f];
    let mut bx: Option<(Vec3, Vec3)> = None;
    for &(e, _) in face.loops.iter().flatten() {
        let oe = &m.edges[e];
        let (c, t0, t1) = oe.own;
        let eb = curve_box(&c.in_frame(g), t0, t1, oe.ring);
        bx = Some(bx.map_or(eb, |x| box_union(x, eb)));
    }
    bx
}

/// Whether faces `f` and `g` may meet, judged by their boxes in the frame
/// of support `s` (a frame aligned with a support's axis or plane separates
/// faces that world-axis boxes cannot).
fn overlap_in(m: &Model, f: usize, g: usize, s: usize) -> bool {
    let fr = *m.supports[s].surf.frame();
    boxes_overlap(face_box_in(m, f, &fr), face_box_in(m, g, &fr), EPS_OFF)
}

/// A tangential contact of two supports where faces of both operands may
/// reach it is recorded as a [`Contact`]; a contact along a curve becomes
/// a carrier too, so events split it and location tells which of its
/// pieces lie on both operands' faces. A contact along an existing edge
/// carrier (a G1 junction reused from an earlier result) is decided by that
/// edge and needs no record.
fn tangency(m: &mut Model, pairs: &[(usize, usize)], tg: Tangency) -> Result<(), BooleanError> {
    let ordered = |m: &Model, (f, g): (usize, usize)| {
        if m.faces[f].op == 0 { (f, g) } else { (g, f) }
    };
    match tg {
        Tangency::Point(p) => {
            let hits: Vec<(usize, usize)> = pairs
                .iter()
                .filter(|&&(f, g)| {
                    in_box(p, m.faces[f].bbox, EPS_OFF) && in_box(p, m.faces[g].bbox, EPS_OFF)
                })
                .map(|&pr| ordered(m, pr))
                .collect();
            if !hits.is_empty() {
                m.contacts.push(Contact {
                    at: p,
                    carrier: None,
                    pairs: hits,
                });
            }
            Ok(())
        }
        Tangency::Curve(c) => {
            for cr in &m.carriers {
                match same_curve(&cr.curv, &c, &m.ext) {
                    Rel::Yes => return Ok(()),
                    Rel::No => {}
                    Rel::Ambiguous(what) => return Err(ambiguous(what, c.eval(0.0))),
                }
            }
            let mut hits = Vec::new();
            let mut at = None;
            for &(f, g) in pairs {
                let hit = match c {
                    Curve::Line { o, d } => {
                        let a = line_in_box(o, d, m.faces[f].bbox, EPS_OFF);
                        let b = line_in_box(o, d, m.faces[g].bbox, EPS_OFF);
                        match (a, b) {
                            (Some(a), Some(b)) if a.1.min(b.1) - a.0.max(b.0) > 3.0 * EPS_OFF => {
                                Some(c.eval(0.5 * (a.0.max(b.0) + a.1.min(b.1))))
                            }
                            _ => None,
                        }
                    }
                    _ => {
                        let cb = curve_box(&c, 0.0, TAU, true);
                        (boxes_overlap(cb, m.faces[f].bbox, EPS_OFF)
                            && boxes_overlap(cb, m.faces[g].bbox, EPS_OFF))
                        .then(|| c.eval(0.0))
                    }
                };
                if let Some(p) = hit {
                    at.get_or_insert(p);
                    hits.push(ordered(m, (f, g)));
                }
            }
            let Some(at) = at else { return Ok(()) };
            let (cv, out) = neutral_curve(&c)?;
            let (carrier, _) = add_carrier(m, cv, out)?;
            m.contacts.push(Contact {
                at,
                carrier: Some(carrier),
                pairs: hits,
            });
            Ok(())
        }
    }
}

fn containment(m: &mut Model) -> Result<(), BooleanError> {
    for c in 0..m.carriers.len() {
        for s in 0..m.supports.len() {
            match curve_in_surface(&m.carriers[c].curv, &m.supports[s].surf, &m.ext) {
                Rel::Yes => {
                    m.carriers[c].supports.push(s);
                    m.supports[s].carriers.push(c);
                }
                Rel::No => {}
                Rel::Ambiguous(what) => {
                    return Err(ambiguous(what, m.carriers[c].curv.eval(0.0)));
                }
            }
        }
    }
    for (fi, f) in m.faces.iter().enumerate() {
        for lp in &f.loops {
            for &(e, _) in lp {
                let c = m.edges[e].carrier;
                if !m.carriers[c].supports.contains(&f.support) {
                    return Err(invalid(
                        f.op,
                        "edge carrier not certified on its face surface",
                        fi,
                    ));
                }
            }
        }
    }
    Ok(())
}
