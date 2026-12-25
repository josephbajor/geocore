//! Vertices and edge spans after a carrier substitution.
//!
//! A moved vertex is the meeting point of its edges. Of the incident edges
//! and the faces around the vertex not containing that edge, the pair whose
//! old tangent and normal are the most transverse is intersected, at the
//! crossing certified to continue the old vertex (see [`super::roots`]);
//! where every face is tangent to every edge (a ball's patch running out
//! into fillets) two edges crossing each other are taken instead. The point
//! is then required to lie on every face around the vertex and every
//! incident edge carrier. A vertex whose faces no longer pass through one
//! point (four planes that stop being concurrent) is refused.

use kgeom::frame::Frame;
use kgeom::surface::Plane;
use kgeom::vec::Vec3;

use super::carrier::{advance, ambiguous, curve_distance, curve_eval, decide, distance, project};
use super::image::{self, Sweep};
use super::roots::continuation;
use super::weave::Weave;
use super::{FaceChange, Hint, ResurfaceError, not_resolved};
use crate::brep::{
    BrepCurve, BrepEdge, BrepSurface, BrepVertex, EdgeIx, EdgeSpan, FaceIx, VertexIx,
};
use crate::numeric::{ANGLE_DISTINCT, Side};

const TAU: f64 = core::f64::consts::TAU;

/// `a` reduced into `[0, 2π)`.
pub(super) fn turn(a: f64) -> f64 {
    reduced(a, TAU)
}

/// `a` reduced into `[0, period)`.
pub(super) fn reduced(a: f64, period: f64) -> f64 {
    let r = a - period * (a / period).floor();
    if (0.0..period).contains(&r) { r } else { 0.0 }
}

/// Inputs shared by the vertex and span passes.
pub(super) struct Solving<'a> {
    /// Current topology over source geometry.
    pub(super) weave: &'a Weave,
    pub(super) users: &'a [[FaceIx; 2]],
    pub(super) changes: &'a [FaceChange],
    /// The new curve of every live edge that has one.
    pub(super) curves: &'a [Option<BrepCurve>],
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

/// Every vertex after the substitution: `None` where no live edge ends or
/// an incident edge has no curve, and the refusal of each other vertex that
/// cannot be placed. Undecided geometry refuses at once.
pub(super) fn vertices(
    m: &Solving<'_>,
) -> Result<Vec<Option<Result<BrepVertex, ResurfaceError>>>, ResurfaceError> {
    let brep = &m.weave.brep;
    let mut incident: Vec<Vec<(EdgeIx, f64)>> = vec![Vec::new(); brep.vertices.len()];
    for (index, edge) in brep.edges.iter().enumerate() {
        if let EdgeSpan::Bounded {
            range,
            vertices: [start, end],
        } = edge.span
            && m.weave.edges[index]
        {
            incident[start.0].push((EdgeIx(index), range.0));
            incident[end.0].push((EdgeIx(index), range.1));
        }
    }
    let mut out = Vec::with_capacity(brep.vertices.len());
    for (index, vertex) in brep.vertices.iter().enumerate() {
        let edges = &incident[index];
        let mut faces: Vec<FaceIx> = edges.iter().flat_map(|(e, _)| m.users[e.0]).collect();
        faces.sort();
        faces.dedup();
        let touched = m.weave.vertex_touched[index];
        if !touched && faces.iter().all(|f| !m.changes[f.0].changed) {
            out.push(Some(Ok(vertex.clone())));
            continue;
        }
        if edges.is_empty() || edges.iter().any(|(e, _)| m.curves[e.0].is_none()) {
            out.push(None);
            continue;
        }
        let solved = solve(m, VertexIx(index), vertex.point, edges, &faces, touched);
        if let Err(refusal @ ResurfaceError::AmbiguousGeometry { .. }) = solved {
            return Err(refusal);
        }
        out.push(Some(solved.map(|point| BrepVertex {
            point,
            source: None,
        })));
    }
    Ok(out)
}

/// A curve and a surface whose crossing places a vertex.
struct Crossing {
    /// How transverse the two are (the cosine of tangent and normal).
    weight: f64,
    edge: EdgeIx,
    surface: BrepSurface,
    /// Which way the edge curve passed the surface at the old vertex, when
    /// the vertex had the same faces there.
    way: Option<f64>,
}

/// Keep the more transverse of two crossings, the earlier on a tie.
fn offer(best: &mut Option<Crossing>, crossing: Crossing) {
    if best.as_ref().is_none_or(|b| crossing.weight > b.weight) {
        *best = Some(crossing);
    }
}

fn solve(
    m: &Solving<'_>,
    vertex: VertexIx,
    old: Vec3,
    edges: &[(EdgeIx, f64)],
    faces: &[FaceIx],
    touched: bool,
) -> Result<Vec3, ResurfaceError> {
    let unresolved = ResurfaceError::VertexUnresolved { vertex };
    let start = m.hint.carried(old, faces.iter().map(|f| &m.changes[f.0]));
    let new_curve = |edge: EdgeIx| m.curves[edge.0].ok_or_else(|| unresolved.clone());
    // Tangent of an edge at the vertex: the old one while the vertex keeps
    // its faces, otherwise that of the new curve near the expected place.
    let tangent = |edge: EdgeIx, t: f64| -> Result<Option<(Vec3, Vec3)>, ResurfaceError> {
        let (point, along) = if touched {
            let curve = new_curve(edge)?;
            curve_eval(&curve, project(&curve, start))
        } else {
            let (_, along) = curve_eval(&m.weave.brep.curves[edge.0], t);
            (old, along)
        };
        Ok(along.normalized().map(|along| (point, along)))
    };
    let mut best: Option<Crossing> = None;
    for &(edge, t) in edges {
        let Some((point, along)) = tangent(edge, t)? else {
            continue;
        };
        for &face in faces {
            if m.users[edge.0].contains(&face) {
                continue;
            }
            let change = &m.changes[face.0];
            let carrier = if touched { &change.new } else { &change.old };
            let Some((_, normal)) = distance(carrier, point) else {
                continue;
            };
            let cosine = along.dot(normal);
            offer(
                &mut best,
                Crossing {
                    weight: cosine.abs(),
                    edge,
                    surface: change.new,
                    way: (!touched).then_some(cosine),
                },
            );
        }
    }
    let crosses = |c: &Option<Crossing>| c.as_ref().is_some_and(|c| c.weight >= ANGLE_DISTINCT);
    if !crosses(&best) {
        // Every face is tangent to every edge here (blends that run out
        // into one another): two of the edges still cross, and one of them
        // crosses a plane through the other.
        best = None;
        for &(edge, t) in edges {
            for &(other, s) in edges {
                if let (true, Some((_, along)), Some((_, across))) =
                    (edge != other, tangent(edge, t)?, tangent(other, s)?)
                    && let Some((old_normal, plane)) = plane_through(
                        &m.weave.brep.curves[other.0],
                        &new_curve(other)?,
                        &new_curve(edge)?,
                        (along, across),
                        start,
                    )
                {
                    let normal = if touched {
                        plane.frame().z()
                    } else {
                        old_normal
                    };
                    let cosine = along.dot(normal);
                    offer(
                        &mut best,
                        Crossing {
                            weight: cosine.abs(),
                            edge,
                            surface: BrepSurface::Plane(plane),
                            way: (!touched).then_some(cosine),
                        },
                    );
                }
            }
        }
    }
    let point = match best {
        Some(c) if c.weight >= ANGLE_DISTINCT => {
            let curve = new_curve(c.edge)?;
            let was = &m.weave.brep.curves[c.edge.0];
            let sides = m.users[c.edge.0].map(|f| &m.changes[f.0]);
            let from = image::carried(sides, m.hint, (was, &curve), old).filter(|_| !touched);
            continuation(&curve, &c.surface, from.unwrap_or(start), c.way, m.scale)?
                .ok_or_else(|| unresolved.clone())?
        }
        _ if faces.len() == 2 => {
            let Some(&(edge, _)) = edges.first() else {
                return Err(unresolved);
            };
            let curve = new_curve(edge)?;
            curve_eval(&curve, project(&curve, start)).0
        }
        _ => return Err(ambiguous("transversality at a moved vertex", old)),
    };
    for &face in faces {
        let carrier = &m.changes[face.0].new;
        let Some((d, _)) = distance(carrier, point) else {
            return Err(match carrier {
                BrepSurface::Cone(_) => ResurfaceError::ApexInFace { face },
                _ => ambiguous("vertex on a carrier axis", point),
            });
        };
        on(d.abs(), m.scale, point, unresolved.clone())?;
    }
    for &(edge, _) in edges {
        let miss = curve_distance(&new_curve(edge)?, point);
        on(miss, m.scale, point, unresolved.clone())?;
    }
    Ok(point)
}

/// A plane containing the curve `new` and crossed by the curve `edge`: the
/// plane of a circle or ellipse, or the plane through a line that `edge`
/// crosses most squarely. Also its normal on the old curve; `(along,
/// across)` are the unit tangents of the two curves at the vertex.
pub(super) fn plane_through(
    old: &BrepCurve,
    new: &BrepCurve,
    edge: &BrepCurve,
    (along, across): (Vec3, Vec3),
    start: Vec3,
) -> Option<(Vec3, Plane)> {
    let flat = |curve: &BrepCurve| match curve {
        BrepCurve::Circle(circle) => Some(*circle.frame()),
        BrepCurve::Ellipse(ellipse) => Some(*ellipse.frame()),
        _ => None,
    };
    if let BrepCurve::Line(line) = new {
        let square = |a: Vec3, b: Vec3| (a - b * a.dot(b)).normalized();
        let direction = curve_eval(edge, project(edge, start)).1.normalized()?;
        let normal = square(direction, line.dir())?;
        let frame = Frame::from_z(line.origin(), normal).ok()?;
        return Some((square(along, across)?, Plane::new(frame)));
    }
    let frame = flat(new)?;
    let before = flat(old).map_or(frame.z(), |f| f.z());
    Some((before, Plane::new(frame)))
}

/// What became of an edge between its new vertices.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Extent {
    /// A span of positive length.
    Span(EdgeSpan),
    /// The ends are one point: certified zero length.
    Zero,
    /// The ends have passed each other.
    Reversed,
}

/// The span of an edge on its new carrier between its new vertices.
pub(super) fn span(
    m: &Solving<'_>,
    index: usize,
    edge: &BrepEdge,
    curve: &BrepCurve,
    vertices: &[Option<Result<BrepVertex, ResurfaceError>>],
) -> Result<Option<Extent>, ResurfaceError> {
    let EdgeSpan::Bounded {
        range,
        vertices: [start, end],
    } = edge.span
    else {
        return Ok(Some(Extent::Span(EdgeSpan::Ring)));
    };
    let brep = &m.weave.brep;
    let old_curve = &brep.curves[edge.curve.0];
    let (Some(Ok(v0)), Some(Ok(v1))) = (&vertices[start.0], &vertices[end.0]) else {
        return Ok(None);
    };
    let (p0, p1) = (v0.point, v1.point);
    if *curve == *old_curve
        && !m.weave.edge_touched[index]
        && p0 == brep.vertices[start.0].point
        && p1 == brep.vertices[end.0].point
    {
        return Ok(Some(Extent::Span(edge.span)));
    }
    let sign = |value: f64, at: Vec3| match decide(value, m.scale) {
        Side::Ambiguous => Err(ambiguous("length of a moved edge", at)),
        side => Ok(side),
    };
    let t0 = project(curve, p0);
    let t1 = project(curve, p1);
    let new_range = match (curve, curve.period()) {
        (BrepCurve::Line(_), _) => match sign(t1 - t0, p0)? {
            Side::Pos => (t0, t1),
            Side::On => return Ok(Some(Extent::Zero)),
            _ => return Ok(Some(Extent::Reversed)),
        },
        (BrepCurve::Spline(_), _) => return Err(not_resolved(EdgeIx(index))),
        // An open branch: one way between two points.
        (_, None) => match sign(p0.dist(p1), p0)? {
            Side::On => return Ok(Some(Extent::Zero)),
            _ if t0 < t1 => (t0, t1),
            _ => return Ok(Some(Extent::Reversed)),
        },
        (_, Some(period)) => {
            if start == end || sign(p0.dist(p1), p0)? == Side::On {
                // An arc of at most half a turn has shrunk; a longer one
                // may as well have closed up.
                let turn = old_curve.period().unwrap_or(f64::INFINITY);
                return if range.1 - range.0 <= 0.5 * turn && start != end {
                    Ok(Some(Extent::Zero))
                } else {
                    Err(ResurfaceError::EdgeCollapses {
                        edge: EdgeIx(index),
                    })
                };
            }
            let t0 = reduced(t0, period);
            let sweep_of = reduced(t1 - t0, period);
            if !m.weave.fresh[index]
                && let Some(sweep) = image::sweep(
                    m.users[index].map(|f| &m.changes[f.0]),
                    m.hint,
                    (old_curve, range),
                    (curve, [t0, t1]),
                )
            {
                return match sweep {
                    Sweep::Forward => Ok(Some(Extent::Span(EdgeSpan::Bounded {
                        range: (t0, t0 + sweep_of),
                        vertices: [start, end],
                    }))),
                    Sweep::Passed => Ok(Some(Extent::Reversed)),
                    Sweep::Overlaps => Err(ResurfaceError::EdgeReverses {
                        edge: EdgeIx(index),
                    }),
                    Sweep::Undecided => Err(ambiguous("way round of a moved arc", p0)),
                };
            }
            // The old midpoint must stay inside the new arc: an arc whose
            // ends overtook each other would contain its complement.
            let middle = m.hint.carried(
                curve_eval(old_curve, 0.5 * (range.0 + range.1)).0,
                m.users[index].iter().map(|f| &m.changes[f.0]),
            );
            let foot = project(curve, middle);
            let far = curve_eval(curve, foot + 0.5 * period).0;
            let foot_at = curve_eval(curve, foot).0;
            let near = foot_at.dist(middle) < 0.25 * foot_at.dist(far);
            let inside = reduced(foot - t0, period);
            for rest in [(t0 + inside, t0 + sweep_of), (t0, t0 + inside)] {
                match sign(advance(curve, rest.0, rest.1), middle)? {
                    Side::Pos => {}
                    // From too far off, no side of the arc is the right one.
                    _ if !near => return Err(ambiguous("way round of a moved arc", p0)),
                    _ => return Ok(Some(Extent::Reversed)),
                }
            }
            (t0, t0 + sweep_of)
        }
    };
    Ok(Some(Extent::Span(EdgeSpan::Bounded {
        range: new_range,
        vertices: [start, end],
    })))
}
