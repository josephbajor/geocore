//! Vertices and edge spans after a carrier substitution.
//!
//! A moved vertex is the meeting point of its edges. Of the incident edges
//! and the faces around the vertex not containing that edge, the pair whose
//! old tangent and normal are the most transverse is intersected (Newton
//! along the new edge carrier from the old vertex), and the point is then
//! required to lie on every face around the vertex and every incident edge
//! carrier. A vertex whose faces no longer pass through one point (four
//! planes that stop being concurrent) is refused.

use kgeom::vec::Vec3;

use super::carrier::{
    ambiguous, curve_distance, curve_eval, curve_radius, decide, distance, project,
};
use super::{FaceChange, Hint, ResurfaceError, not_resolved};
use crate::brep::{Brep, BrepCurve, BrepEdge, BrepVertex, EdgeIx, EdgeSpan, FaceIx, VertexIx};
use crate::numeric::{ANGLE_DISTINCT, Side};

const TAU: f64 = core::f64::consts::TAU;

/// `a` reduced into `[0, 2π)`.
pub(super) fn turn(a: f64) -> f64 {
    let r = a - TAU * (a / TAU).floor();
    if (0.0..TAU).contains(&r) { r } else { 0.0 }
}

/// Newton on the signed distance to `surface` along `curve`, from the
/// parameter nearest `start`.
fn curve_surface_root(
    curve: &BrepCurve,
    surface: &crate::brep::BrepSurface,
    start: Vec3,
    scale: f64,
) -> Option<Vec3> {
    let mut t = project(curve, start);
    let radius = curve_radius(curve);
    for _ in 0..64 {
        let (p, d) = curve_eval(curve, t);
        let (f, n) = distance(surface, p)?;
        let slope = n.dot(d);
        if slope == 0.0 || !slope.is_finite() || !f.is_finite() {
            return None;
        }
        let step = f / slope;
        t -= step;
        if (step * radius).abs() <= 1e-16 * scale {
            break;
        }
    }
    Some(curve_eval(curve, t).0)
}

/// Inputs shared by the vertex and span passes.
pub(super) struct Solving<'a> {
    pub(super) brep: &'a Brep,
    pub(super) users: &'a [[FaceIx; 2]],
    pub(super) changes: &'a [FaceChange],
    pub(super) curves: &'a [BrepCurve],
    pub(super) hint: &'a Hint,
    pub(super) scale: f64,
}

/// Require `deviation` certified zero; a certified miss is `miss`.
fn on(deviation: f64, scale: f64, at: Vec3, miss: ResurfaceError) -> Result<(), ResurfaceError> {
    match decide(deviation, scale) {
        Side::On => Ok(()),
        Side::Ambiguous => Err(ambiguous("vertex incidence after substitution", at)),
        Side::Pos | Side::Neg => Err(miss),
    }
}

/// Every vertex after the substitution.
pub(super) fn vertices(m: &Solving<'_>) -> Result<Vec<BrepVertex>, ResurfaceError> {
    let mut incident: Vec<Vec<(EdgeIx, f64)>> = vec![Vec::new(); m.brep.vertices.len()];
    for (index, edge) in m.brep.edges.iter().enumerate() {
        if let EdgeSpan::Bounded {
            range,
            vertices: [start, end],
        } = edge.span
        {
            incident[start.0].push((EdgeIx(index), range.0));
            incident[end.0].push((EdgeIx(index), range.1));
        }
    }
    let mut out = Vec::with_capacity(m.brep.vertices.len());
    for (index, vertex) in m.brep.vertices.iter().enumerate() {
        let edges = &incident[index];
        let mut faces: Vec<FaceIx> = edges.iter().flat_map(|(e, _)| m.users[e.0]).collect();
        faces.sort();
        faces.dedup();
        if faces.iter().all(|f| !m.changes[f.0].changed) {
            out.push(vertex.clone());
            continue;
        }
        let point = solve(m, VertexIx(index), vertex.point, edges, &faces)?;
        out.push(BrepVertex {
            point,
            source: None,
        });
    }
    Ok(out)
}

fn solve(
    m: &Solving<'_>,
    vertex: VertexIx,
    old: Vec3,
    edges: &[(EdgeIx, f64)],
    faces: &[FaceIx],
) -> Result<Vec3, ResurfaceError> {
    let unresolved = ResurfaceError::VertexUnresolved { vertex };
    let mut best: Option<(f64, EdgeIx, FaceIx)> = None;
    for &(edge, t) in edges {
        let curve = &m.brep.curves[m.brep.edges[edge.0].curve.0];
        let Some(tangent) = curve_eval(curve, t).1.normalized() else {
            continue;
        };
        for &face in faces {
            if m.users[edge.0].contains(&face) {
                continue;
            }
            let Some((_, normal)) = distance(&m.changes[face.0].old, old) else {
                continue;
            };
            let weight = tangent.dot(normal).abs();
            if best.is_none_or(|(w, _, _)| weight > w) {
                best = Some((weight, edge, face));
            }
        }
    }
    let start = m.hint.point(old);
    let point = match best {
        Some((weight, edge, face)) if weight >= ANGLE_DISTINCT => {
            curve_surface_root(&m.curves[edge.0], &m.changes[face.0].new, start, m.scale)
                .ok_or_else(|| unresolved.clone())?
        }
        _ if faces.len() == 2 => {
            let Some(&(edge, _)) = edges.first() else {
                return Err(unresolved);
            };
            let curve = &m.curves[edge.0];
            curve_eval(curve, project(curve, start)).0
        }
        _ => return Err(ambiguous("transversality at a moved vertex", old)),
    };
    for &face in faces {
        let Some((d, _)) = distance(&m.changes[face.0].new, point) else {
            return Err(ambiguous("vertex on a carrier axis", point));
        };
        on(d.abs(), m.scale, point, unresolved.clone())?;
    }
    for &(edge, _) in edges {
        on(
            curve_distance(&m.curves[edge.0], point),
            m.scale,
            point,
            unresolved.clone(),
        )?;
    }
    Ok(point)
}

/// The span of an edge on its new carrier between its new vertices.
pub(super) fn span(
    m: &Solving<'_>,
    index: usize,
    edge: &BrepEdge,
    vertices: &[BrepVertex],
) -> Result<EdgeSpan, ResurfaceError> {
    let EdgeSpan::Bounded {
        range,
        vertices: [start, end],
    } = edge.span
    else {
        return Ok(EdgeSpan::Ring);
    };
    let edge_ix = EdgeIx(index);
    let curve = &m.curves[index];
    let old_curve = &m.brep.curves[edge.curve.0];
    if *curve == *old_curve
        && vertices[start.0].point == m.brep.vertices[start.0].point
        && vertices[end.0].point == m.brep.vertices[end.0].point
    {
        return Ok(edge.span);
    }
    let (p0, p1) = (vertices[start.0].point, vertices[end.0].point);
    let length = |value: f64, at: Vec3| match decide(value, m.scale) {
        Side::Pos => Ok(()),
        Side::On => Err(ResurfaceError::EdgeCollapses { edge: edge_ix }),
        Side::Neg => Err(ResurfaceError::EdgeReverses { edge: edge_ix }),
        Side::Ambiguous => Err(ambiguous("length of a moved edge", at)),
    };
    let t0 = project(curve, p0);
    let t1 = project(curve, p1);
    let new_range = match curve {
        BrepCurve::Line(_) => {
            length(t1 - t0, p0)?;
            (t0, t1)
        }
        BrepCurve::Circle(_) | BrepCurve::Ellipse(_) => {
            length(p0.dist(p1), p0)?;
            let t0 = turn(t0);
            let sweep = turn(t1 - t0);
            // The old midpoint must stay inside the new arc: an arc whose
            // ends overtook each other would contain its complement.
            let middle = m
                .hint
                .point(curve_eval(old_curve, 0.5 * (range.0 + range.1)).0);
            let inside = turn(project(curve, middle) - t0);
            let radius = curve_radius(curve);
            length((sweep - inside) * radius, middle)?;
            length(inside * radius, middle)?;
            (t0, t0 + sweep)
        }
        BrepCurve::Intersection(_) => return Err(not_resolved(edge_ix)),
    };
    Ok(EdgeSpan::Bounded {
        range: new_range,
        vertices: [start, end],
    })
}
