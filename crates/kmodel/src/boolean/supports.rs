//! Stage 1: supports and carriers.
//!
//! Every surface of every operand is clustered into a *support* (a class of
//! certified-coincident surfaces). Every edge curve is clustered into a
//! *carrier*; the intersection curves of every pair of supports that carry
//! meeting faces of different operands are added as carriers too. Each
//! carrier then records the supports that contain it.

use super::cull::{Anchors, OffSurface, Tree, line_in_box};
use super::model::{
    Carrier, Contact, Model, OpEdge, OpFace, RawVert, Support, box_union, boxes_overlap, curve_box,
    in_box,
};
use super::{BooleanError, Operand, ambiguous, internal};
use crate::brep::{Brep, BrepCurve, EdgeSpan};
use crate::geom::{Curve, Surface};
use crate::geom_meet::{Extent, Rel, SurfMeet, Tangency, same_surface, surface_meet};
use crate::geom_track::{Path, Track};
use crate::numeric::EPS_OFF;
use crate::ssi::{self, Branch, Component, Singular, SsiCurve, SsiError};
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

pub(super) fn extent(ops: &[&Brep]) -> Extent {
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
            if let BrepCurve::Intersection(c) = c {
                if let Some(period) = c.period() {
                    grow(c.reach_box((0.0, period)));
                }
            } else if let Some(cv) = Curve::of(c).filter(Curve::is_closed) {
                grow(curve_box(&cv, 0.0, 0.0, true));
            }
        }
        for e in &b.edges {
            // Arcs of open curves may bulge beyond their ends.
            if let (Some(BrepCurve::Intersection(c)), EdgeSpan::Bounded { range, .. }) =
                (b.curves.get(e.curve.0), &e.span)
            {
                grow(c.reach_box(*range));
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
    build_with(ops, false)
}

/// [`build`]; an `exact` run intersects the supports of faces whose
/// separation could only be proven by side checks owed until
/// [`super::apart::verify`].
pub fn build_with(ops: &[&Brep], exact: bool) -> Result<Model, BooleanError> {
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
        crossings: Vec::new(),
        known_surfs: Anchors::default(),
        known_curves: Anchors::default(),
        local: super::model::LocalBoxes::default(),
    };
    for (op, b) in ops.iter().enumerate() {
        ingest(&mut m, op, b)?;
    }
    intersection_carriers(&mut m, exact)?;
    containment(&mut m)?;
    Ok(m)
}

fn add_support(
    m: &mut Model,
    s: Surface,
    out: crate::brep::BrepSurface,
) -> Result<usize, BooleanError> {
    for i in m.known_surfs.surfaces_like(&s, &m.ext) {
        match same_surface(&m.supports[i].surf, &s, &m.ext) {
            Rel::Yes => return Ok(i),
            Rel::No => {}
            Rel::Ambiguous(what) => return Err(ambiguous(what, s.frame().o)),
        }
    }
    m.known_surfs.add_surface(&s, &m.ext);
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

/// Carriers that may coincide with `c`. Where an ellipse is involved the
/// coincidence test compares sample points: carriers whose first sample is
/// farther than `EPS_OFF` from the box of `c` are certainly distinct.
fn curves_like(m: &Model, c: &Track) -> Vec<usize> {
    let mut out = m.known_curves.curves_like(c, &m.ext);
    if c.closed() && out.len() > 4 {
        let bx = c.rough_box(&m.ext);
        out.retain(|&i| {
            let k = &m.carriers[i].curv;
            k.closed() && in_box(k.any_point(), bx, 10.0 * EPS_OFF)
        });
    }
    out
}

/// Cluster a curve into a carrier; returns `(carrier, reversed)`.
fn add_carrier(m: &mut Model, c: Track, out: BrepCurve) -> Result<(usize, bool), BooleanError> {
    for i in curves_like(m, &c) {
        match m.carriers[i].curv.same(&c, &m.ext) {
            (Rel::Yes, rev) => return Ok((i, rev)),
            (Rel::No, _) => {}
            (Rel::Ambiguous(what), _) => return Err(ambiguous(what, c.any_point())),
        }
    }
    m.known_curves.add_curve(&c, &m.ext);
    m.carriers.push(Carrier {
        curv: c,
        out,
        supports: Vec::new(),
        events: Vec::new(),
        segs: Vec::new(),
    });
    Ok((m.carriers.len() - 1, false))
}

/// The curve of an operand edge, ready for the arrangement.
fn track(m: &Model, op: usize, c: &BrepCurve, index: usize) -> Result<Track, BooleanError> {
    if let BrepCurve::Intersection(s) = c
        && has_nodes(s)
    {
        return Err(BooleanError::NonRepresentableIntersection {
            what: "edge on an intersection curve through a tangency of its surfaces",
            at: s.eval(0.5).to_array(),
        });
    }
    Track::of(c, &m.ext).ok_or(invalid(op, "unusable curve", index))
}

/// Whether an intersection curve passes a point where its surfaces touch:
/// it may cross itself there, so points no longer name parameters.
fn has_nodes(c: &SsiCurve) -> bool {
    match c.branch() {
        Branch::Root { nodes, .. } | Branch::Loop { nodes, .. } => !nodes.list().is_empty(),
        Branch::Graph { .. } => false,
    }
}

fn ingest(m: &mut Model, op: usize, b: &Brep) -> Result<(), BooleanError> {
    let vbase = m.raw.len();
    for v in &b.vertices {
        m.raw.push(RawVert {
            p: v.point,
            source: v.source,
        });
    }
    // One prepared curve serves its carrier and all its edges.
    let mut curve_memo: BTreeMap<usize, (usize, bool, Track)> = BTreeMap::new();
    let ebase = m.edges.len();
    for (i, e) in b.edges.iter().enumerate() {
        let ci = e.curve.0;
        let (carrier, crev, own) = match curve_memo.get(&ci) {
            Some(x) => x.clone(),
            None => {
                let bc = b.curves.get(ci).ok_or(invalid(op, "edge curve index", i))?;
                let c = track(m, op, bc, ci)?;
                let (carrier, crev) = add_carrier(m, c.clone(), *bc)?;
                curve_memo.insert(ci, (carrier, crev, c.clone()));
                (carrier, crev, c)
            }
        };
        let (ring, raw_v, sweep, bbox, span) = match e.span {
            EdgeSpan::Ring => {
                let (t0, t1) = own.window(&m.ext);
                (
                    true,
                    [usize::MAX; 2],
                    t1 - t0,
                    own.bounds(t0, t1, true),
                    (t0, t1),
                )
            }
            EdgeSpan::Bounded { range, vertices } => (
                false,
                [vbase + vertices[0].0, vbase + vertices[1].0],
                range.1 - range.0,
                own.bounds(range.0, range.1, false),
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
            index: Default::default(),
        });
    }
    Ok(())
}

fn neutral_curve(c: &Curve) -> Result<(Track, BrepCurve), BooleanError> {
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
    Ok((cv.into(), out))
}

/// Face pairs of different operands on different supports whose boxes
/// overlap, in model axes and in the frames of both supports, grouped by
/// support pair `(s, t)` with `s < t`; each pair lists the face on `s`
/// first.
type MeetingPairs = BTreeMap<(usize, usize), Vec<(usize, usize)>>;

fn meeting_pairs(m: &Model) -> MeetingPairs {
    let mut out = MeetingPairs::new();
    let (few, many) = {
        let (a, b) = (m.op_faces(0), m.op_faces(1));
        if a.len() <= b.len() { (a, b) } else { (b, a) }
    };
    let tree = Tree::new(many.into_iter().map(|g| (g, m.faces[g].bbox)).collect());
    for f in few {
        let fb = m.faces[f].bbox;
        for g in tree.query(|b| boxes_overlap(fb, *b, EPS_OFF)) {
            let (s, t) = (m.faces[f].support, m.faces[g].support);
            if s == t {
                continue;
            }
            let (key, pair) = if s < t {
                ((s, t), (f, g))
            } else {
                ((t, s), (g, f))
            };
            if overlap_in(m, f, g, key.0) && overlap_in(m, f, g, key.1) {
                out.entry(key).or_default().push(pair);
            }
        }
    }
    for pairs in out.values_mut() {
        pairs.sort_unstable();
    }
    out
}

fn intersection_carriers(m: &mut Model, exact: bool) -> Result<(), BooleanError> {
    if m.nops < 2 {
        return Ok(());
    }
    for ((s, t), mut pairs) in meeting_pairs(m) {
        let (f0, g0) = pairs[0];
        let at = (m.faces[f0].bbox.0.max(m.faces[g0].bbox.0)
            + m.faces[f0].bbox.1.min(m.faces[g0].bbox.1))
            * 0.5;
        let mut meet = surface_meet(&m.supports[s].surf, &m.supports[t].surf, &m.ext);
        if !matches!(meet, SurfMeet::Meet { .. }) {
            // No closed form, or none that is certain: neither matters where
            // the supports do not meet inside the faces at all.
            pairs.retain(|&(f, g)| !super::separate::apart(m, f, g));
            if pairs.is_empty() {
                continue;
            }
        }
        if let SurfMeet::NonRepresentable(what) = meet {
            // Alternative proofs per pair; the side checks they owe for
            // sphere and torus faces are discharged once faces can locate
            // points. In an `exact` run one of those failed.
            let proofs: Vec<_> = pairs
                .iter()
                .map(|&(f, g)| super::apart::faces_apart(m, f, g))
                .collect();
            let settled = |p: &Vec<Vec<super::model::SideCheck>>| {
                if exact {
                    p.iter().any(Vec::is_empty)
                } else {
                    !p.is_empty()
                }
            };
            if proofs.iter().all(settled) {
                m.pending.extend(proofs.into_iter().map(|p| (p, what, at)));
                continue;
            }
            match general_meet(m, (s, t), &pairs, what, at)? {
                Some(conics) => meet = conics,
                None => continue,
            }
        }
        let (curves, tangents, crossings) = match meet {
            SurfMeet::Meet {
                curves,
                tangents,
                crossings,
            } => (curves, tangents, crossings),
            SurfMeet::NonRepresentable(what) => {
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
        m.crossings.extend(crossings.into_iter().map(|p| (p, s, t)));
    }
    Ok(())
}

/// Where faces `f` and `g` can have common points: their boxes in model
/// axes and in the frames of both supports.
fn common_cell(m: &Model, f: usize, g: usize) -> crate::geom_roots::Cell {
    let mut cell = vec![(None, m.faces[f].bbox), (None, m.faces[g].bbox)];
    for s in [m.faces[f].support, m.faces[g].support] {
        let fr = Some(*m.supports[s].surf.frame());
        cell.push((fr, m.local_box(s, f)));
        cell.push((fr, m.local_box(s, g)));
    }
    cell
}

/// Carriers of the certified components of the meeting of two supports that
/// has no closed form ([`crate::ssi`]). Components and tangencies that stay
/// away from every face pair are dropped; isolated contact points are
/// returned as tangencies. A tangency on a component that does come near,
/// and every position `ssi` does not certify, is a typed refusal.
fn general_meet(
    m: &mut Model,
    (s, t): (usize, usize),
    pairs: &[(usize, usize)],
    what: &'static str,
    at: Vec3,
) -> Result<Option<SurfMeet>, BooleanError> {
    let section = match ssi::components(&m.supports[s].out, &m.supports[t].out) {
        Ok(section) => section,
        Err(SsiError::Ambiguous { what, near }) => {
            return Err(ambiguous(what, near.unwrap_or(at)));
        }
        Err(SsiError::NotSupported { .. }) => {
            return Err(BooleanError::NonRepresentableIntersection {
                what,
                at: at.to_array(),
            });
        }
        Err(_) => return Err(ambiguous("general surface intersection", at)),
    };
    let cells: Vec<_> = pairs.iter().map(|&(f, g)| common_cell(m, f, g)).collect();
    let holds = |p: Vec3| {
        cells.iter().any(|cell| {
            cell.iter()
                .all(|(fr, b)| in_box(fr.map_or(p, |f: crate::geom::Fr| f.local(p)), *b, EPS_OFF))
        })
    };
    let mut touching = Vec::new();
    let mut tangents = Vec::new();
    for x in &section.singular {
        match x {
            Singular::Node { point, .. } if holds(*point) => {
                return Err(BooleanError::TangentContact {
                    what: "surfaces tangent at a point of their intersection curve",
                    at: point.to_array(),
                });
            }
            Singular::Isolated { point } if holds(*point) => {
                tangents.push(Tangency::Point(*point));
            }
            Singular::Touch { component } => touching.push(*component),
            Singular::Node { .. } | Singular::Isolated { .. } => {}
        }
    }
    let ext = m.ext;
    for (i, c) in section.components.iter().enumerate() {
        let out = match c {
            Component::Line(l) => BrepCurve::Line(*l),
            Component::Circle(k) => BrepCurve::Circle(*k),
            Component::Ellipse(e) => BrepCurve::Ellipse(*e),
            Component::Curve(k) => BrepCurve::Intersection(*k),
        };
        let cv = Track::of(&out, &ext).ok_or(ambiguous("unbounded intersection curve", at))?;
        if crate::geom_roots::avoids(&cv, cv.window(&ext), &cells) {
            continue;
        }
        if touching.contains(&i) {
            return Err(BooleanError::TangentContact {
                what: "surfaces tangent along an intersection curve",
                at: cv.any_point().to_array(),
            });
        }
        if let Component::Curve(k) = c
            && has_nodes(k)
        {
            return Err(BooleanError::TangentContact {
                what: "intersection curve through a tangency of its surfaces",
                at: cv.any_point().to_array(),
            });
        }
        add_carrier(m, cv, out)?;
    }
    Ok((!tangents.is_empty()).then_some(SurfMeet::Meet {
        curves: Vec::new(),
        tangents,
        crossings: Vec::new(),
    }))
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
        let (c, t0, t1) = &oe.own;
        let eb = c.bounds_in(g, *t0, *t1, oe.ring);
        bx = Some(bx.map_or(eb, |x| box_union(x, eb)));
    }
    bx
}

/// Whether faces `f` and `g` may meet, judged by their boxes in the frame
/// of support `s` (a frame aligned with a support's axis or plane separates
/// faces that world-axis boxes cannot).
fn overlap_in(m: &Model, f: usize, g: usize, s: usize) -> bool {
    boxes_overlap(m.local_box(s, f), m.local_box(s, g), EPS_OFF)
}

/// A tangential contact of two supports where faces of both operands may
/// reach it is recorded as a [`Contact`]; a contact along a curve becomes
/// a carrier too, so events split it and location tells which of its
/// pieces lie inside faces of both operands. Pieces that are edges of a
/// face (a G1 junction reused from an earlier result) are decided by the
/// arrangement.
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
                        let cb = curve_box(&c, 0.0, crate::geom::TAU, true);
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
    let scale = m.ext.center.norm() + m.ext.len;
    let filter = OffSurface::new(m.supports.iter().map(|s| &s.surf), scale);
    for c in 0..m.carriers.len() {
        for s in filter.candidates(&m.carriers[c].curv, &m.ext, scale) {
            match m.carriers[c]
                .curv
                .in_surface(&m.supports[s].surf, &m.supports[s].out, &m.ext)
            {
                Rel::Yes => {
                    m.carriers[c].supports.push(s);
                    m.supports[s].carriers.push(c);
                }
                Rel::No => {}
                Rel::Ambiguous(what) => {
                    return Err(ambiguous(what, m.carriers[c].curv.any_point()));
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
