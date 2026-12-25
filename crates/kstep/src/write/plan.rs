//! The STEP topology of a neutral form: what the writer emits.
//!
//! The neutral form has no seams, no vertex on a ring, and no pole vertex.
//! STEP consumers expect the boundary of a face on a periodic carrier to be
//! a closed walk in the carrier's parameter rectangle: [`super::seam`] adds
//! seam edges, pole vertices, and vertex loops, splits edges where a seam
//! meets them, and re-frames carriers so seams lie on their parameter seams.
//! This module holds the mutable plan those edits act on.

use std::rc::Rc;

use kcore::tolerance::LINEAR_RESOLUTION;
use kgeom::curve::Curve;
use kgeom::vec::Point3;
use kmodel::brep::{Brep, BrepCurve, BrepSurface, EdgeSpan, SplineTable};
use kmodel::ssi::Prepared;
use ktopo::entity::Sense;

const TAU: f64 = core::f64::consts::TAU;

/// Distance (metres) within which two points are one: a seam end this near
/// an existing vertex is that vertex, not a new split point. It is the
/// uncertainty the file states and the least tolerance a reader applies, so
/// an edge between two vertices this near would be none to the reader.
pub(super) const SNAP: f64 = LINEAR_RESOLUTION;

/// Wrap an angle into `[0, 2π)`.
pub(super) fn wrap(a: f64) -> f64 {
    wrap_by(a, TAU)
}

/// Wrap a parameter into `[0, period)`.
fn wrap_by(a: f64, period: f64) -> f64 {
    let mut a = a % period;
    if a < 0.0 {
        a += period;
    }
    if a >= period { a - period } else { a }
}

/// Where an edge's geometry comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum CurveRef {
    /// A neutral carrier curve (`Brep::curves` index).
    Carrier(usize),
    /// A curve created for a seam (`Plan::curves` index).
    Own(usize),
}

/// One STEP edge: runs along its curve from `ends[0]` to `ends[1]`.
#[derive(Debug, Clone)]
pub(super) struct PEdge {
    pub curve: CurveRef,
    /// Start and end vertex; `None` for a ring whose vertex is not chosen
    /// yet.
    pub ends: Option<[usize; 2]>,
    /// Increasing parameter window on the curve from start to end.
    pub range: (f64, f64),
}

/// One directed use of a plan edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct PUse {
    pub edge: usize,
    pub forward: bool,
}

/// One face bound.
#[derive(Debug, Clone)]
pub(super) enum PBound {
    /// An `EDGE_LOOP`, interior on the left seen from outside.
    Edges(Vec<PUse>),
    /// A `VERTEX_LOOP`.
    Vertex(usize),
}

/// Where a face's surface comes from.
#[derive(Debug, Clone, Copy)]
pub(super) enum SurfaceRef {
    /// A neutral carrier (`Brep::surfaces` index), written once.
    Carrier(usize),
    /// A re-framed copy of a periodic carrier, written for this face.
    Own(BrepSurface),
}

/// One STEP face.
#[derive(Debug, Clone)]
pub(super) struct PFace {
    pub surface: SurfaceRef,
    pub sense: Sense,
    pub bounds: Vec<PBound>,
}

/// The mutable STEP topology.
#[derive(Clone)]
pub(super) struct Plan<'a> {
    pub brep: &'a Brep,
    pub vertices: Vec<Point3>,
    pub curves: Vec<BrepCurve>,
    pub edges: Vec<PEdge>,
    pub faces: Vec<PFace>,
    /// The form's splines and those made for seams and re-framed surfaces.
    pub splines: SplineTable,
    /// The intersection curves among `Brep::curves`, set up for evaluation.
    sections: Rc<Vec<Option<Prepared>>>,
}

impl<'a> Plan<'a> {
    /// The neutral form one-to-one (validated indices assumed).
    pub fn new(brep: &'a Brep) -> Plan<'a> {
        let edges = brep
            .edges
            .iter()
            .map(|e| match e.span {
                EdgeSpan::Bounded { range, vertices } => PEdge {
                    curve: CurveRef::Carrier(e.curve.0),
                    ends: Some([vertices[0].0, vertices[1].0]),
                    range,
                },
                EdgeSpan::Ring => PEdge {
                    curve: CurveRef::Carrier(e.curve.0),
                    ends: None,
                    range: (0.0, brep.curves[e.curve.0].period().unwrap_or(TAU)),
                },
            })
            .collect();
        let faces = brep
            .faces
            .iter()
            .map(|f| PFace {
                surface: SurfaceRef::Carrier(f.surface.0),
                sense: f.sense,
                bounds: f
                    .loops
                    .iter()
                    .map(|l| {
                        PBound::Edges(
                            l.uses
                                .iter()
                                .map(|u| PUse {
                                    edge: u.edge.0,
                                    forward: u.sense == Sense::Forward,
                                })
                                .collect(),
                        )
                    })
                    .collect(),
            })
            .collect();
        Plan {
            brep,
            vertices: brep.vertices.iter().map(|v| v.point).collect(),
            curves: Vec::new(),
            edges,
            faces,
            splines: brep.splines.clone(),
            sections: Rc::new(
                brep.curves
                    .iter()
                    .map(|c| match c {
                        BrepCurve::Intersection(c) => Some(c.prepare()),
                        _ => None,
                    })
                    .collect(),
            ),
        }
    }

    pub fn curve(&self, c: CurveRef) -> &BrepCurve {
        match c {
            CurveRef::Carrier(i) => &self.brep.curves[i],
            CurveRef::Own(i) => &self.curves[i],
        }
    }

    pub fn surface(&self, s: SurfaceRef) -> BrepSurface {
        match s {
            SurfaceRef::Carrier(i) => self.brep.surfaces[i],
            SurfaceRef::Own(s) => s,
        }
    }

    pub fn eval(&self, edge: usize, t: f64) -> Point3 {
        let at = self.edges[edge].curve;
        match (self.curve(at), at) {
            (BrepCurve::Line(l), _) => l.eval(t),
            (BrepCurve::Circle(k), _) => k.eval(t),
            (BrepCurve::Ellipse(e), _) => e.eval(t),
            (BrepCurve::Spline(handle), _) => match self.splines.curve(*handle) {
                Some(c) => c.eval(t),
                None => Point3::new(f64::NAN, f64::NAN, f64::NAN),
            },
            (BrepCurve::Intersection(_), CurveRef::Carrier(i)) => match &self.sections[i] {
                Some(c) => c.eval(t),
                None => Point3::new(f64::NAN, f64::NAN, f64::NAN),
            },
            // Rejected by `validate`; never reached for supported classes.
            _ => Point3::new(f64::NAN, f64::NAN, f64::NAN),
        }
    }

    /// Period of an edge's curve (`None` for a curve that does not close).
    pub fn period(&self, edge: usize) -> Option<f64> {
        self.curve(self.edges[edge].curve).period()
    }

    /// `t` moved by whole periods to at or after the start of `edge`.
    pub fn past_start(&self, edge: usize, t: f64) -> f64 {
        let start = self.edges[edge].range.0;
        match self.period(edge) {
            Some(period) => start + wrap_by(t - start, period),
            None => t,
        }
    }

    /// Parameter window of a use in traversal order.
    pub fn window(&self, u: PUse) -> (f64, f64) {
        let r = self.edges[u.edge].range;
        if u.forward { r } else { (r.1, r.0) }
    }

    /// Start vertex of a use (`None` for an unpinned ring).
    pub fn use_start(&self, u: PUse) -> Option<usize> {
        let ends = self.edges[u.edge].ends?;
        Some(if u.forward { ends[0] } else { ends[1] })
    }

    pub fn add_vertex(&mut self, p: Point3) -> usize {
        self.vertices.push(p);
        self.vertices.len() - 1
    }

    /// Add a seam edge on a new curve, from `start` to `end` over `range`.
    pub fn add_edge(&mut self, curve: BrepCurve, ends: [usize; 2], range: (f64, f64)) -> usize {
        self.curves.push(curve);
        self.edges.push(PEdge {
            curve: CurveRef::Own(self.curves.len() - 1),
            ends: Some(ends),
            range,
        });
        self.edges.len() - 1
    }

    /// The vertex at parameter `t` of `edge`: an existing end within
    /// [`SNAP`], the vertex of a ring pinned there, or a new vertex splitting
    /// the edge (every use in every face is replaced by the two pieces).
    pub fn vertex_at(&mut self, edge: usize, t: f64) -> usize {
        let p = self.eval(edge, t);
        let PEdge { curve, ends, range } = self.edges[edge].clone();
        let Some([start, end]) = ends else {
            let v = self.add_vertex(p);
            let period = self.period(edge).unwrap_or(TAU);
            let t = wrap_by(t, period);
            self.edges[edge].ends = Some([v, v]);
            self.edges[edge].range = (t, t + period);
            return v;
        };
        for v in [start, end] {
            if self.vertices[v].dist(p) <= SNAP {
                return v;
            }
        }
        // Map `t` into the window (periodic carriers).
        let t = self.past_start(edge, t);
        let v = self.add_vertex(p);
        self.edges[edge] = PEdge {
            curve,
            ends: Some([start, v]),
            range: (range.0, t),
        };
        self.edges.push(PEdge {
            curve,
            ends: Some([v, end]),
            range: (t, range.1),
        });
        let piece = self.edges.len() - 1;
        for face in &mut self.faces {
            for b in &mut face.bounds {
                let PBound::Edges(uses) = b else {
                    continue;
                };
                let mut out = Vec::with_capacity(uses.len() + 1);
                for &u in uses.iter() {
                    if u.edge != edge {
                        out.push(u);
                    } else if u.forward {
                        out.push(u);
                        out.push(PUse {
                            edge: piece,
                            forward: true,
                        });
                    } else {
                        out.push(PUse {
                            edge: piece,
                            forward: false,
                        });
                        out.push(u);
                    }
                }
                *uses = out;
            }
        }
        v
    }

    /// Give every ring still without a vertex one at its parameter origin.
    pub fn pin_remaining_rings(&mut self) {
        for e in 0..self.edges.len() {
            if self.edges[e].ends.is_none() {
                self.vertex_at(e, 0.0);
            }
        }
    }
}
