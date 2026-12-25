//! The loops of one face: simple, mutually disjoint, bounding one region.
//!
//! Once no two edges of a face meet away from shared vertices, and no
//! vertex is passed twice, the loops are disjoint simple closed curves on
//! the carrier. In the carrier's chart ([`crate::boolean::chart`]) each has
//! a certified orientation. The loops bound one region on their left
//! exactly when
//!
//! * at most one is positive (the outer loop) — exactly one on an open
//!   carrier, whose chart's unbounded part no bounded face reaches;
//! * every negative loop lies inside the positive one and inside no other
//!   negative one (one parity count each: were holes nested, the outermost
//!   nested one would be inside exactly one other);
//! * on a cylinder or cone the chart's centre, the carrier's other infinite
//!   end, is not in the region.
//!
//! Two cases are traced instead: the engine's rotation system splits the
//! chart into regions and one of them must be bounded by exactly the face's
//! half-edges. A torus chart is cut along a circle and glued; and loops may
//! touch themselves or each other in a vertex they share, as long as the
//! face stays one region (a hole tangent to the foot of a boss).
//!
//! The faces around every vertex must form one fan, so that the boundary is
//! a surface there.

use std::collections::BTreeSet;

use kgeom::vec::Vec3;
use ktopo::entity::Sense;

use super::meet::edge_edge;
use super::scene::{Scene, edge_entity, face_entity, refused, vertex_entity};
use super::{EmbedError, Entity, Findings, Unsure, ViolationKind, violation};
use crate::boolean::arrange::{area_sign, inside_loops, trace_regions};
use crate::boolean::chart::Kind;
use crate::boolean::model::{He, NOV, in_box};
use crate::brep::FaceIx;
use crate::geom::{Curve, Fr, Surface};
use crate::numeric::{EPS_OFF, EPS_ON};

/// Every vertex is surrounded by one fan of faces.
fn check_fans(scene: &Scene<'_>) -> Result<(), EmbedError> {
    // Edge ends at every vertex, joined where a loop passes through.
    let ends =
        |e: usize, v: usize| 2 * e + usize::from(scene.edges[e].verts.map(|w| w[1]) == Some(v));
    let mut parent: Vec<usize> = (0..2 * scene.edges.len()).collect();
    fn root(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    for (f, face) in scene.faces.iter().enumerate() {
        for (l, edges) in face.loops.iter().enumerate() {
            for (k, &e) in edges.iter().enumerate() {
                let Some(v) = scene.exit(f, l, k) else {
                    continue;
                };
                let next = edges[(k + 1) % edges.len()];
                let (a, b) = (
                    root(&mut parent, ends(e, v)),
                    root(&mut parent, ends(next, v)),
                );
                parent[a.max(b)] = a.min(b);
            }
        }
    }
    let mut fan: Vec<Option<usize>> = vec![None; scene.points.len()];
    for (e, edge) in scene.edges.iter().enumerate() {
        for v in edge.verts.into_iter().flatten() {
            let r = root(&mut parent, ends(e, v));
            if *fan[v].get_or_insert(r) != r {
                return Err(violation(
                    ViolationKind::VertexPinch,
                    vertex_entity(v),
                    edge_entity(e),
                    scene.points[v],
                ));
            }
        }
    }
    Ok(())
}

/// Check every face by itself.
pub(super) fn check_faces(scene: &Scene<'_>) -> Result<(), EmbedError> {
    check_fans(scene)?;
    let mut findings = Findings::default();
    for f in 0..scene.faces.len() {
        check_face(scene, f, &mut findings)?;
    }
    findings.finish()
}

fn check_face(scene: &Scene<'_>, f: usize, findings: &mut Findings) -> Result<(), EmbedError> {
    let face = &scene.faces[f];
    let own = face_entity(f);
    if face.loops.is_empty() {
        return Ok(());
    }
    let mut certain = true;
    for (e, g) in candidate_pairs(scene, &face.edges) {
        match edge_edge(scene, e, g, &face.surf) {
            Ok(None) => {}
            Ok(Some(hit)) => {
                return Err(violation(
                    ViolationKind::LoopsCross,
                    edge_entity(e),
                    edge_entity(g),
                    hit.at,
                ));
            }
            Err(u) => {
                certain = false;
                findings.unsure(u.with(edge_entity(e), edge_entity(g)));
            }
        }
    }
    if !certain {
        return Ok(());
    }
    match misplaced_loop(scene, f) {
        Ok(None) => Ok(()),
        Ok(Some((l, at))) => Err(violation(
            ViolationKind::LoopLayout,
            own,
            Entity::Loop {
                face: FaceIx(f),
                loop_index: l,
            },
            at,
        )),
        Err(u) => {
            findings.unsure(u.with(own, own));
            Ok(())
        }
    }
}

/// Pairs of the given edges whose boxes overlap, by a sweep along x.
fn candidate_pairs(scene: &Scene<'_>, edges: &[usize]) -> Vec<(usize, usize)> {
    let mut order: Vec<usize> = edges.to_vec();
    order.sort_by(|&a, &b| {
        let x = |e: usize| scene.edges[e].bx.0.x;
        x(a).total_cmp(&x(b)).then(a.cmp(&b))
    });
    let mut out = Vec::new();
    for (i, &a) in order.iter().enumerate() {
        let ba = scene.edges[a].bx;
        for &b in &order[i + 1..] {
            let bb = scene.edges[b].bx;
            if bb.0.x > ba.1.x + EPS_OFF {
                break;
            }
            if crate::boolean::model::boxes_overlap(ba, bb, EPS_OFF) {
                out.push((a.min(b), a.max(b)));
            }
        }
    }
    out.sort_unstable();
    out
}

/// Whether every circle on a torus is a parallel or a meridian, the only
/// ones its charts represent.
fn torus_grid(scene: &Scene<'_>, f: usize, fr: &Fr, big: f64, small: f64) -> bool {
    scene.faces[f].edges.iter().all(|&e| {
        let Curve::Circle(c, r) = scene.edges[e].curve else {
            return false;
        };
        let across = c.z.cross(fr.z).norm();
        across <= 1e-6 || (across >= 1.0 - 1e-6 && (r - small).abs() <= EPS_OFF && r < big)
    })
}

/// The answer of [`misplaced_loop`] for a planar face with one loop of lines
/// and circles through no vertex twice, from the sign of its area alone and
/// without a locating model. `None` for any other face, and when rounding
/// could change the sign.
fn lone_loop(scene: &Scene<'_>, f: usize) -> Option<Option<(usize, Vec3)>> {
    let face = &scene.faces[f];
    let (Surface::Plane(fr), [edges]) = (&face.surf, &face.loops[..]) else {
        return None;
    };
    // A simple loop has as many vertices as edges (a ring has none).
    let rings = edges.iter().filter(|&&e| scene.edges[e].ring).count();
    if face.verts.len() + rings != edges.len() {
        return None;
    }
    let normal = if face.forward { fr.z } else { fr.z * -1.0 };
    let origin = scene.edges[edges[0]].curve.eval(scene.edges[edges[0]].t0);
    let mut area = 0.0;
    let mut size: f64 = 0.0;
    for (&e, u) in edges.iter().zip(&scene.brep.faces[f].loops[0].uses) {
        let edge = &scene.edges[e];
        let [a, b] = edge.ends().map(|p| p - origin);
        // Twice the area swept from the origin along the edge.
        let swept = match edge.curve {
            Curve::Line { .. } => a.cross(b).dot(normal),
            Curve::Circle(c, r) => {
                let turn = r * r * (edge.t1 - edge.t0) * c.z.dot(normal);
                size = size.max(r);
                (c.o - origin).cross(b - a).dot(normal) + turn
            }
            Curve::Ellipse(..) => return None,
        };
        size = size.max(a.norm()).max(b.norm());
        area += if u.sense == Sense::Forward {
            swept
        } else {
            -swept
        };
    }
    // Ends of consecutive edges agree within `EPS_ON`; rounding is far less
    // than the second term.
    let n = edges.len() as f64;
    let doubt = 8.0 * n * size * EPS_ON + 1e-12 * n * size * size;
    (area.abs() > doubt).then(|| (area < 0.0).then(|| (0, scene.edges[edges[0]].mid())))
}

/// A loop that keeps the loops of face `f` from bounding one region, with a
/// point of it.
fn misplaced_loop(scene: &Scene<'_>, f: usize) -> Result<Option<(usize, Vec3)>, Unsure> {
    let face = &scene.faces[f];
    if let Surface::Torus(fr, big, small) = &face.surf
        && !torus_grid(scene, f, fr, *big, *small)
    {
        return Err(Unsure::at(
            "torus edge that is no parallel or meridian",
            fr.o,
        ));
    }
    if let Some(found) = lone_loop(scene, f) {
        return Ok(found);
    }
    let m = scene.model(f)?;
    let record = &m.faces[0];
    let chart = record
        .chart
        .ok_or(Unsure::at("face without a chart", face.bx.0))?;
    let loops: Vec<&[He]> = record.bnd.iter().map(Vec::as_slice).collect();
    let point = |l: usize| m.seg_mid(loops[l][0].0);
    let mut vertices: Vec<usize> = record
        .bnd
        .iter()
        .flatten()
        .map(|&h| m.he_start(h))
        .filter(|&v| v != NOV)
        .collect();
    vertices.sort_unstable();
    let passed_twice = vertices.windows(2).any(|w| w[0] == w[1]);
    let far_end = |l: usize| -> Result<Option<(usize, Vec3)>, Unsure> {
        if !matches!(chart.kind, Kind::Polar { .. }) {
            return Ok(None);
        }
        let reached =
            inside_loops(m, &chart, &loops, [0.0, 0.0], point(l)).map_err(|e| refused(&e))?;
        Ok(reached.then(|| (l, point(l))))
    };
    if chart.kind.glued() || passed_twice {
        let own: BTreeSet<He> = loops.iter().flat_map(|l| l.iter().copied()).collect();
        let both: BTreeSet<He> = own.iter().flat_map(|&(g, d)| [(g, d), (g, !d)]).collect();
        let traced = trace_regions(m, &chart, &both).map_err(|e| refused(&e))?;
        let bounds = traced.regions.iter().any(|(outer, holes)| {
            let region: BTreeSet<He> = outer
                .iter()
                .chain(holes)
                .flat_map(|&l| traced.loops[l].iter().copied())
                .collect();
            region == own && (outer.is_some() || chart.closed())
        });
        return if bounds {
            far_end(0)
        } else {
            Ok(Some((0, point(0))))
        };
    }
    let mut outer = None;
    for (l, lp) in loops.iter().enumerate() {
        let positive = area_sign(m, &chart, &[lp])
            .map_err(|e| refused(&e))?
            .ok_or(Unsure::at("orientation of a loop", point(l)))?;
        if positive && outer.replace(l).is_some() {
            return Ok(Some((l, point(l))));
        }
    }
    if outer.is_none() && !chart.closed() {
        return Ok(Some((0, point(0))));
    }
    // Charts of planes are isometric: a point outside a loop's box is
    // outside the loop.
    let planar = matches!(chart.kind, Kind::Plane(_));
    let reach: Vec<_> = face
        .loops
        .iter()
        .map(|l| {
            l.iter()
                .map(|&e| scene.edges[e].bx)
                .reduce(crate::boolean::model::box_union)
        })
        .collect();
    for l in (0..loops.len()).filter(|&l| Some(l) != outer) {
        let p = point(l);
        let q = chart.pt(m, p, Some(m.segs[loops[l][0].0].carrier));
        let others: Vec<&[He]> = (0..loops.len())
            .filter(|&k| k != l)
            .filter(|&k| !planar || reach[k].is_none_or(|b| in_box(p, b, EPS_OFF)))
            .map(|k| loops[k])
            .collect();
        if inside_loops(m, &chart, &others, q, p).map_err(|e| refused(&e))? != outer.is_some() {
            return Ok(Some((l, p)));
        }
    }
    far_end(outer.unwrap_or(0))
}
