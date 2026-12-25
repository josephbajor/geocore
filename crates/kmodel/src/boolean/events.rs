//! Stage 2: events, canonical vertices, and elementary segments.
//!
//! Event points on every carrier are its operand vertices and its crossings
//! with every support that does not contain it. All points are clustered
//! globally into canonical vertices with the certified three-way point
//! comparison, so a geometric point has one identity everywhere. Carriers
//! are then split into elementary segments between consecutive events; the
//! same geometric segment therefore has one identity on every support that
//! contains it, which makes sewing purely combinatorial.

use super::model::{CVert, Model, NOV, Seg, box_union, in_box};
use super::{BooleanError, Operand, ambiguous, internal};
use crate::geom::{Curve, Fr, Surface, TAU, norm_angle};
use crate::geom_meet::{CurveMeet, PointKind, curve_meet_at, curve_meet_in};
use crate::geom_roots::Cell;
use crate::numeric::{EPS_OFF, Mag, iabs, mag, same_point};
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
    // Crossings of two intersection curves of one support pair are
    // vertices wherever the curves can be events (inside the box of the
    // pair's faces); the safety pass below makes them events of both. The
    // surfaces touch there, so they are also the known contacts that let
    // root isolation certify curves touching a surface at them.
    for k in 0..m.crossings.len() {
        let (p, s, t) = m.crossings[k];
        let reach = m.supports[s]
            .faces
            .iter()
            .chain(&m.supports[t].faces)
            .map(|&f| m.faces[f].bbox)
            .reduce(box_union)
            .is_some_and(|b| in_box(p, b, EPS_OFF));
        if reach {
            cl.find_or_add(m, p, None)?;
        }
    }
    let boxes: Vec<_> = (0..m.carriers.len()).map(|c| carrier_box(m, c)).collect();
    // Exact boxes of every face in the frame of every support.
    let local: Vec<Vec<(Vec3, Vec3)>> = (0..m.supports.len())
        .map(|s| {
            let fr = *m.supports[s].surf.frame();
            (0..m.faces.len())
                .map(|f| super::supports::face_box_in(m, f, &fr))
                .collect()
        })
        .collect();
    let mut on: Vec<Vec<usize>> = vec![Vec::new(); m.carriers.len()];
    let mut deferred: Vec<(usize, usize, Region)> = Vec::new();
    for c in 0..m.carriers.len() {
        let Some(cb) = boxes[c] else { continue };
        for s in 0..m.supports.len() {
            if m.carriers[c].supports.contains(&s) {
                continue;
            }
            let Some(region) = region(m, &local, c, s, cb) else {
                continue;
            };
            match curve_meet_in(
                &m.carriers[c].curv,
                &m.supports[s].surf,
                &m.ext,
                &region.cells,
                crate::geom_roots::QUICK_PIECES,
            ) {
                CurveMeet::Points(ps) => add_crossings(m, &mut cl, &mut on[c], ps, &region)?,
                CurveMeet::Ambiguous(_) => deferred.push((c, s, region)),
            }
        }
    }
    // Crossings that plain isolation cannot certify (double roots) are
    // retried once every well-conditioned event exists: a contact at a
    // canonical vertex on both the carrier and the support (where a curve
    // ends on, or crosses, a smooth junction of the other operand) is
    // certified by a contact core, and the rest is isolated around it.
    for (c, s, region) in deferred {
        let curv = m.carriers[c].curv;
        let surf = m.supports[s].surf;
        let mut known = Vec::new();
        for v in &m.verts {
            if region.holds(v.p)
                && mag(curv.dist_full(v.p)) == Mag::On
                && mag(iabs(surf.signed_dist(v.p))) == Mag::On
            {
                known.push(v.p);
            }
        }
        // A curve touches a surface typically where it crosses a curve of
        // that surface (a smooth junction, or the line along which a plane
        // holding the curve is tangent to the surface): crossings of the
        // support's other carriers with the supports holding this one, on
        // this carrier, are candidate contacts too.
        let mut candidates: Vec<Vec3> = Vec::new();
        for &k in &m.supports[s].carriers {
            if k == c {
                continue;
            }
            let other = m.carriers[k].curv;
            let mut cross = |with: &Surface| {
                if let CurveMeet::Points(ps) = curve_meet_in(
                    &other,
                    with,
                    &m.ext,
                    &region.cells,
                    crate::geom_roots::QUICK_PIECES,
                ) {
                    candidates.extend(ps.into_iter().map(|(p, _)| p));
                }
            };
            for &sp in &m.carriers[c].supports {
                if !m.carriers[k].supports.contains(&sp) {
                    cross(&m.supports[sp].surf);
                } else if let Some(wall) = wall_over(&curv, &m.supports[sp].surf) {
                    // Both curves lie in one plane, tangent to the surface
                    // along the other: they cross where this one meets the
                    // other, in the plane.
                    cross(&wall);
                }
            }
        }
        for p in candidates {
            if region.holds(p)
                && mag(curv.dist_full(p)) == Mag::On
                && mag(iabs(surf.signed_dist(p))) == Mag::On
                && !known.iter().any(|&q| same_point(p, q) != Mag::Off)
            {
                known.push(p);
            }
        }
        let at = curv.eval(0.0);
        match curve_meet_at(&curv, &surf, &m.ext, &known, &region.cells) {
            CurveMeet::Points(ps) => add_crossings(m, &mut cl, &mut on[c], ps, &region)?,
            CurveMeet::Ambiguous(what) => return Err(ambiguous(what, at)),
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
    face_charts(m)
}

/// The surface standing on a line or circle perpendicular to a plane that
/// holds it: another curve of the plane crosses the curve exactly where it
/// crosses this surface, a transversal question with a closed form.
fn wall_over(c: &Curve, plane: &Surface) -> Option<Surface> {
    let Surface::Plane(f) = plane else {
        return None;
    };
    match c {
        Curve::Line { o, d } => Some(Surface::Plane(Fr {
            o: *o,
            x: *d,
            y: f.z,
            z: d.cross(f.z).normalized()?,
        })),
        Curve::Circle(g, r) => Some(Surface::Cyl(*g, *r)),
        Curve::Ellipse(..) => None,
    }
}

/// Where crossings of a carrier with a support can matter: inside the
/// carrier's box (its supports' faces) and a face of the support, each
/// judged both in model coordinates and in the support's own frame, where
/// boxes stay tight however the model is placed. One cell per face of the
/// support; `None` when no face can meet the carrier.
struct Region {
    cells: Vec<Cell>,
}

impl Region {
    /// Whether `p` lies in some cell (boxes inflated by `EPS_OFF`).
    fn holds(&self, p: Vec3) -> bool {
        self.cells.iter().any(|cell| {
            cell.iter().all(|(fr, b)| {
                let q = fr.map_or(p, |f| f.local(p));
                in_box(q, *b, EPS_OFF)
            })
        })
    }
}

fn region(
    m: &Model,
    local: &[Vec<(Vec3, Vec3)>],
    c: usize,
    s: usize,
    cb: (Vec3, Vec3),
) -> Option<Region> {
    let fr = *m.supports[s].surf.frame();
    // The carrier's box in the support's frame.
    let mut cbl: Option<(Vec3, Vec3)> = None;
    for &sp in &m.carriers[c].supports {
        for &f in &m.supports[sp].faces {
            let b = local[s][f];
            cbl = Some(cbl.map_or(b, |o| box_union(o, b)));
        }
    }
    let cbl = cbl?;
    let pad = Vec3::new(EPS_OFF, EPS_OFF, EPS_OFF);
    let clip = |b: (Vec3, Vec3), by: (Vec3, Vec3)| {
        let out = ((b.0 - pad).max(by.0 - pad), (b.1 + pad).min(by.1 + pad));
        (out.0.x <= out.1.x && out.0.y <= out.1.y && out.0.z <= out.1.z).then_some(out)
    };
    let cells: Vec<Cell> = m.supports[s]
        .faces
        .iter()
        .filter_map(|&g| {
            let world = clip(m.faces[g].bbox, cb)?;
            let own = clip(local[s][g], cbl)?;
            Some(vec![(None, world), (Some(fr), own)])
        })
        .collect();
    (!cells.is_empty()).then_some(Region { cells })
}

/// Cluster the crossings of a carrier that fall inside the region of the
/// crossed support into events of the carrier. A tangential touch becomes
/// an event too: the split gives the arrangement a vertex where the curves
/// meet, and the rotation system orders tangent departures by curvature.
fn add_crossings(
    m: &mut Model,
    cl: &mut Clusters,
    on: &mut Vec<usize>,
    ps: Vec<(Vec3, PointKind)>,
    region: &Region,
) -> Result<(), BooleanError> {
    for (p, _kind) in ps {
        if !region.holds(p) {
            continue;
        }
        let v = cl.find_or_add(m, p, None)?;
        on.push(v);
    }
    Ok(())
}

/// Charts and unbounded-region flags of the operand faces.
fn face_charts(m: &mut Model) -> Result<(), BooleanError> {
    for f in 0..m.faces.len() {
        let segs: Vec<usize> = m.faces[f].bnd_set.keys().copied().collect();
        let ch = super::chart::pick_chart(m, m.faces[f].support, &segs)?;
        let flip = if ch.closed() {
            if m.faces[f].bnd.is_empty() {
                true
            } else {
                let loops: Vec<&[super::model::He]> =
                    m.faces[f].bnd.iter().map(|l| l.as_slice()).collect();
                match super::arrange::area_sign(m, &ch, &loops)? {
                    Some(positive) => !positive,
                    None => {
                        return Err(ambiguous(
                            "face region orientation",
                            m.verts
                                .first()
                                .map_or(m.supports[m.faces[f].support].surf.frame().o, |v| v.p),
                        ));
                    }
                }
            }
        } else {
            false
        };
        m.faces[f].chart = Some(ch);
        m.faces[f].flip = flip;
    }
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
    if curv.is_closed() && ev.len() == 1 {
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
    if curv.is_closed() && ev.len() >= 2 {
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
        let circle = m.carriers[c].curv.is_closed();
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
        let idx: Vec<usize> = if m.carriers[c].curv.is_closed() {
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
            Curve::Line { .. } => 1e-6,
            ref cv => 1e-6 / cv.radius_scale().min(1.0),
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

/// Canonical chart data of parametric supports. On cylinders and cones,
/// vertices on rulings share the ruling's angle and vertices on circles the
/// circle's height (slant parameter on cones), so rulings are exactly radial
/// and circles exactly concentric in the polar chart. On tori, vertices on
/// meridians share the meridian's `u` and vertices on parallels the
/// parallel's `v`.
fn charts(m: &mut Model) {
    for s in 0..m.supports.len() {
        let surf = m.supports[s].surf;
        let mut hmax = f64::NEG_INFINITY;
        let mut vt = BTreeMap::new();
        let mut vh = BTreeMap::new();
        // Height of a point in the polar chart (slant parameter on cones),
        // and the polar radius scale.
        let (zdir, zo, per, scale) = match surf {
            Surface::Cyl(fr, r) => (fr.z, fr.o, 1.0, r),
            Surface::Cone(c) => (c.f.z, c.f.o, c.ca, c.r),
            Surface::Torus(fr, ..) => (fr.z, fr.o, 1.0, 0.0),
            _ => continue,
        };
        let height = |p: kgeom::vec::Vec3| (p - zo).dot(zdir) / per;
        for &c in &m.supports[s].carriers {
            let car = &m.carriers[c];
            match (surf, car.curv) {
                (Surface::Cyl(fr, _), Curve::Line { o, .. }) => {
                    let th = fr.angle_of(o);
                    for &(_, v) in &car.events {
                        vt.entry(v).or_insert(th);
                        hmax = hmax.max(height(m.verts[v].p));
                    }
                }
                (Surface::Cone(cn), Curve::Line { d, .. }) => {
                    let sg = if d.dot(cn.f.z) >= 0.0 { 1.0 } else { -1.0 };
                    let th = norm_angle(kcore::math::atan2(sg * d.dot(cn.f.y), sg * d.dot(cn.f.x)));
                    for &(_, v) in &car.events {
                        vt.entry(v).or_insert(th);
                        hmax = hmax.max(height(m.verts[v].p));
                    }
                }
                (Surface::Torus(fr, big, _), Curve::Circle(cf, r)) => {
                    if cf.z.cross(fr.z).norm() < 0.5 {
                        let v = norm_angle(kcore::math::atan2(fr.local(cf.o).z, r - big));
                        for &(_, x) in &car.events {
                            vh.entry(x).or_insert(v);
                        }
                    } else {
                        let u = fr.angle_of(cf.o);
                        for &(_, x) in &car.events {
                            vt.entry(x).or_insert(u);
                        }
                    }
                }
                (Surface::Torus(..), _) => {}
                (_, Curve::Circle(cf, _)) => {
                    let h = height(cf.o);
                    hmax = hmax.max(h);
                    for &(_, v) in &car.events {
                        vh.entry(v).or_insert(h);
                    }
                }
                (_, Curve::Ellipse(ef, a, b)) => {
                    // Highest point of the ellipse along the axis.
                    let (ka, kb) = (a * ef.x.dot(zdir), b * ef.y.dot(zdir));
                    let reach = (ka * ka + kb * kb).sqrt();
                    hmax = hmax.max(height(ef.o) + reach / per);
                    for &(_, v) in &car.events {
                        hmax = hmax.max(height(m.verts[v].p));
                    }
                }
                _ => {}
            }
        }
        if !hmax.is_finite() {
            hmax = 0.0;
        }
        let sp = &mut m.supports[s];
        sp.vtheta = vt;
        sp.vh = vh;
        sp.hmax = hmax;
        sp.r0 = hmax + 2.0 * scale;
    }
}
