//! Which closed set of faces lies inside which.

use std::collections::BTreeMap;

use kgeom::vec::Point3;

use super::curve::Curves;
use crate::boolean::cull::{Bx, Tree};
use crate::brep::{
    Brep, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, CurveIx, EdgeIx,
    EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use crate::geom::Surface;
use crate::query::{Inquiry, PointClass};

/// Points of a body tried until one is certified off the other body.
const POINTS: usize = 24;

/// The place of a body among the others.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Around {
    /// The innermost body around it.
    pub parent: Option<usize>,
    /// Inside an odd number of bodies: the boundary of a cavity.
    pub cavity: bool,
}

/// Nest `bodies`, all with outward normals. `Err`: two bodies whose relation
/// is undecided.
pub(super) fn parents(
    brep: &Brep,
    bodies: &[Vec<FaceIx>],
    tolerance: f64,
) -> Result<Vec<Around>, [usize; 2]> {
    let alone = Around {
        parent: None,
        cavity: false,
    };
    if bodies.len() < 2 {
        return Ok(vec![alone; bodies.len()]);
    }
    let boxed = bodies.iter().map(|b| body_box(brep, b)).enumerate();
    let tree = Tree::new(boxed.collect());
    let mut inquiries: BTreeMap<usize, Option<Inquiry>> = BTreeMap::new();
    let mut containing: Vec<Vec<usize>> = Vec::with_capacity(bodies.len());
    for (k, body) in bodies.iter().enumerate() {
        let points = points(brep, body);
        // A body inside another has all its points in the other's box.
        let around = tree.query(|b| points.iter().all(|p| holds(b, *p, tolerance)));
        let mut own = Vec::new();
        for j in around.into_iter().filter(|&j| j != k) {
            let inquiry = inquiries
                .entry(j)
                .or_insert_with(|| Inquiry::new(&excerpt(brep, &bodies[j])).ok());
            let inquiry = inquiry.as_ref().ok_or([k, j])?;
            let class = points.iter().find_map(|p| match inquiry.classify(*p) {
                Ok(PointClass::Inside) => Some(true),
                Ok(PointClass::Outside) => Some(false),
                _ => None,
            });
            if class.ok_or([k, j])? {
                own.push(j);
            }
        }
        containing.push(own);
    }
    // The innermost body around another is itself inside all the others.
    let depth: Vec<usize> = containing.iter().map(Vec::len).collect();
    Ok(containing
        .iter()
        .map(|own| Around {
            parent: own.iter().copied().max_by_key(|&j| (depth[j], j)),
            cavity: own.len() % 2 == 1,
        })
        .collect())
}

fn holds(b: &Bx, p: Point3, pad: f64) -> bool {
    let (lo, hi, p) = (b.0.to_array(), b.1.to_array(), p.to_array());
    (0..3).all(|i| lo[i] - pad <= p[i] && p[i] <= hi[i] + pad)
}

fn edges(brep: &Brep, body: &[FaceIx]) -> impl Iterator<Item = usize> {
    body.iter()
        .flat_map(|f| &brep.faces[f.0].loops)
        .flat_map(|l| &l.uses)
        .map(|u| u.edge.0)
}

fn range(brep: &Brep, edge: usize) -> (f64, f64) {
    match brep.edges[edge].span {
        EdgeSpan::Bounded { range, .. } => range,
        EdgeSpan::Ring => {
            let curve = &brep.curves[brep.edges[edge].curve.0];
            (0.0, super::curve::period(curve))
        }
    }
}

/// A box around a body: its edges, and the whole of its closed carriers.
fn body_box(brep: &Brep, body: &[FaceIx]) -> Bx {
    let edges = edges(brep, body).flat_map(|e| {
        Curves(&brep.splines).boxes(&brep.curves[brep.edges[e].curve.0], range(brep, e))
    });
    let closed = body
        .iter()
        .filter_map(|f| closed_box(brep, &brep.surfaces[brep.faces[f.0].surface.0]));
    edges
        .chain(closed)
        .reduce(|a, b| (a.0.min(b.0), a.1.max(b.1)))
        .unwrap_or_default()
}

/// A box around a surface without boundary.
fn closed_box(brep: &Brep, surface: &BrepSurface) -> Option<Bx> {
    let BrepSurface::Spline(handle) = surface else {
        return Surface::of(surface)?.closed_box();
    };
    let spline = brep.splines.surface(*handle).filter(|s| s.is_closed())?;
    let points = spline.nurbs().points().iter();
    points
        .map(|p| (*p, *p))
        .reduce(|a, b| (a.0.min(b.0), a.1.max(b.1)))
}

/// Points spread over the edges of a body, or one on a closed face.
fn points(brep: &Brep, body: &[FaceIx]) -> Vec<Point3> {
    let all: Vec<usize> = edges(brep, body).collect();
    if all.is_empty() {
        return body
            .iter()
            .filter_map(|f| {
                let surface = &brep.surfaces[brep.faces[f.0].surface.0];
                if let BrepSurface::Spline(handle) = surface {
                    let s = brep.splines.surface(*handle)?;
                    let at = |share: f64| s.domain().map(|(lo, hi)| lo + share * (hi - lo));
                    return Some([0.37, 0.71].map(|share| s.eval(at(share))));
                }
                let s = Surface::of(&brep.surfaces[brep.faces[f.0].surface.0])?;
                let frame = *s.frame();
                Some([1.0, -1.0].map(|k| s.project(frame.o + (frame.x + frame.z * 0.3) * k)))
            })
            .flatten()
            .collect();
    }
    let step = all.len().div_ceil(POINTS);
    all.iter()
        .step_by(step)
        .map(|&e| {
            let (lo, hi) = range(brep, e);
            let curve = &brep.curves[brep.edges[e].curve.0];
            Curves(&brep.splines).eval(curve, 0.5 * (lo + hi))
        })
        .collect()
}

/// One body as a form of its own.
fn excerpt(brep: &Brep, body: &[FaceIx]) -> Brep {
    let mut out = Brep {
        splines: brep.splines.clone(),
        ..Brep::default()
    };
    let mut edge_at: BTreeMap<usize, usize> = BTreeMap::new();
    let mut vertex_at: BTreeMap<usize, usize> = BTreeMap::new();
    for f in body {
        let face = &brep.faces[f.0];
        let mut loops = Vec::with_capacity(face.loops.len());
        for l in &face.loops {
            let mut uses = Vec::with_capacity(l.uses.len());
            for u in &l.uses {
                let edge = *edge_at.entry(u.edge.0).or_insert_with(|| {
                    let e = &brep.edges[u.edge.0];
                    let span = match e.span {
                        EdgeSpan::Ring => EdgeSpan::Ring,
                        EdgeSpan::Bounded { range, vertices } => EdgeSpan::Bounded {
                            range,
                            vertices: vertices.map(|v| {
                                VertexIx(*vertex_at.entry(v.0).or_insert_with(|| {
                                    out.vertices.push(brep.vertices[v.0].clone());
                                    out.vertices.len() - 1
                                }))
                            }),
                        },
                    };
                    out.curves.push(brep.curves[e.curve.0]);
                    out.edges.push(BrepEdge {
                        curve: CurveIx(out.curves.len() - 1),
                        span,
                        sources: Vec::new(),
                    });
                    out.edges.len() - 1
                });
                uses.push(EdgeUse {
                    edge: EdgeIx(edge),
                    sense: u.sense,
                });
            }
            loops.push(BrepLoop { uses });
        }
        out.surfaces.push(brep.surfaces[face.surface.0]);
        out.faces.push(BrepFace {
            surface: SurfaceIx(out.surfaces.len() - 1),
            sense: face.sense,
            loops,
            sources: Vec::new(),
        });
    }
    out.solids.push(BrepSolid {
        outer: BrepShell {
            faces: (0..out.faces.len()).map(FaceIx).collect(),
        },
        cavities: Vec::new(),
    });
    out
}
