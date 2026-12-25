//! Internal tables shared by the Boolean stages.

use crate::brep::{BrepCurve, BrepSurface};
use crate::geom::{Curv, Surf};
use crate::geom_meet::Extent;
use kgeom::vec::Vec3;
use ktopo::entity::{EdgeId, FaceId, VertexId};
use std::collections::BTreeMap;

/// Marker for "no vertex" (ring segments).
pub const NOV: usize = usize::MAX;

/// A directed use of an elementary segment: `(segment, along carrier)`.
pub type He = (usize, bool);

/// An equivalence class of coincident surfaces.
#[derive(Debug, Clone)]
pub struct Support {
    /// Canonical geometry (the first member's surface).
    pub surf: Surf,
    /// Neutral-form copy of the canonical geometry for output.
    pub out: BrepSurface,
    /// Member operand faces.
    pub faces: Vec<usize>,
    /// Carriers contained in this support.
    pub carriers: Vec<usize>,
    /// Cylinder chart: canonical angle of vertices on rulings.
    pub vtheta: BTreeMap<usize, f64>,
    /// Cylinder chart: canonical height of vertices on circles.
    pub vh: BTreeMap<usize, f64>,
    /// Cylinder chart: largest height of any charted entity.
    pub hmax: f64,
    /// Cylinder chart: polar radius offset (`ρ = r0 − h`).
    pub r0: f64,
}

/// A canonical curve.
#[derive(Debug, Clone)]
pub struct Carrier {
    /// Geometry.
    pub curv: Curv,
    /// Neutral-form copy for output.
    pub out: BrepCurve,
    /// Supports containing the carrier.
    pub supports: Vec<usize>,
    /// Events `(parameter, canonical vertex)` sorted by parameter.
    pub events: Vec<(f64, usize)>,
    /// Elementary segments in parameter order.
    pub segs: Vec<usize>,
}

/// A canonical vertex.
#[derive(Debug, Clone)]
pub struct CVert {
    /// Position (the first clustered point).
    pub p: Vec3,
    /// Lineage of the first operand vertex clustered here.
    pub source: Option<VertexId>,
}

/// An elementary segment of a carrier between consecutive events.
#[derive(Debug, Clone)]
pub struct Seg {
    /// Carrier.
    pub carrier: usize,
    /// Start parameter.
    pub t0: f64,
    /// End parameter (`> t0`).
    pub t1: f64,
    /// Start and end vertex ([`NOV`] for rings).
    pub v: [usize; 2],
    /// Complete circle without vertices.
    pub ring: bool,
}

/// An operand edge.
#[derive(Debug, Clone)]
pub struct OpEdge {
    /// Operand index.
    pub op: usize,
    /// Carrier.
    pub carrier: usize,
    /// Edge direction opposes the carrier direction.
    pub rev: bool,
    /// Complete circle.
    pub ring: bool,
    /// Operand vertex indices (global) at start and end, edge direction.
    pub raw_v: [usize; 2],
    /// Parameter sweep of the edge on its own curve.
    pub sweep: f64,
    /// Exact bounding box.
    pub bbox: (Vec3, Vec3),
    /// Lineage.
    pub sources: Vec<EdgeId>,
    /// Elementary segments in carrier order.
    pub segs: Vec<usize>,
}

/// An operand face.
#[derive(Debug, Clone)]
pub struct OpFace {
    /// Operand index.
    pub op: usize,
    /// Support.
    pub support: usize,
    /// Outward normal agrees with the support's canonical normal.
    pub pos: bool,
    /// Loops of `(global edge, use is forward)`.
    pub loops: Vec<Vec<(usize, bool)>>,
    /// Lineage.
    pub sources: Vec<FaceId>,
    /// Boundary half-edge loops, support orientation (interior on left).
    pub bnd: Vec<Vec<He>>,
    /// Boundary segments with their interior-on-left direction.
    pub bnd_set: BTreeMap<usize, bool>,
    /// Bounding box `(lo, hi)`.
    pub bbox: (Vec3, Vec3),
}

/// An operand vertex before clustering.
#[derive(Debug, Clone)]
pub struct RawVert {
    /// Position.
    pub p: Vec3,
    /// Lineage.
    pub source: Option<VertexId>,
}

/// All tables of one Boolean run.
#[derive(Debug, Clone)]
pub struct Model {
    /// Region of interest.
    pub ext: Extent,
    /// Number of operands.
    pub nops: usize,
    /// Supports.
    pub supports: Vec<Support>,
    /// Carriers.
    pub carriers: Vec<Carrier>,
    /// Operand vertices.
    pub raw: Vec<RawVert>,
    /// Canonical vertex of each operand vertex.
    pub raw_canon: Vec<usize>,
    /// Canonical vertices.
    pub verts: Vec<CVert>,
    /// Elementary segments.
    pub segs: Vec<Seg>,
    /// Operand edges.
    pub edges: Vec<OpEdge>,
    /// Operand faces.
    pub faces: Vec<OpFace>,
}

impl Model {
    /// Model point of a segment's midpoint.
    pub fn seg_mid(&self, s: usize) -> Vec3 {
        let sg = &self.segs[s];
        self.carriers[sg.carrier].curv.eval(0.5 * (sg.t0 + sg.t1))
    }

    /// Start vertex of a half-edge.
    pub fn he_start(&self, h: He) -> usize {
        let v = self.segs[h.0].v;
        if h.1 { v[0] } else { v[1] }
    }

    /// End vertex of a half-edge.
    pub fn he_end(&self, h: He) -> usize {
        let v = self.segs[h.0].v;
        if h.1 { v[1] } else { v[0] }
    }

    /// Faces of one operand.
    pub fn op_faces(&self, op: usize) -> Vec<usize> {
        (0..self.faces.len())
            .filter(|&f| self.faces[f].op == op)
            .collect()
    }
}

/// Whether two boxes overlap after inflating by `pad`.
pub fn boxes_overlap(a: (Vec3, Vec3), b: (Vec3, Vec3), pad: f64) -> bool {
    a.0.x - pad <= b.1.x
        && b.0.x - pad <= a.1.x
        && a.0.y - pad <= b.1.y
        && b.0.y - pad <= a.1.y
        && a.0.z - pad <= b.1.z
        && b.0.z - pad <= a.1.z
}

/// Whether a point lies in a box inflated by `pad`.
pub fn in_box(p: Vec3, b: (Vec3, Vec3), pad: f64) -> bool {
    boxes_overlap((p, p), b, pad)
}

/// Exact bounding box of the span `[t0, t1]` of a curve (the complete
/// circle when `ring`): endpoints plus every axis extreme inside the span.
pub fn curve_box(c: &Curv, t0: f64, t1: f64, ring: bool) -> (Vec3, Vec3) {
    match c {
        Curv::Line { .. } => {
            let (p0, p1) = (c.eval(t0), c.eval(t1));
            (p0.min(p1), p0.max(p1))
        }
        Curv::Circle(f, r) => {
            if ring {
                let ext = |n: f64| *r * (1.0 - n * n).max(0.0).sqrt();
                let e = Vec3::new(ext(f.z.x), ext(f.z.y), ext(f.z.z));
                return (f.o - e, f.o + e);
            }
            let (p0, p1) = (c.eval(t0), c.eval(t1));
            let mut b = (p0.min(p1), p0.max(p1));
            let (x, y) = (f.x.to_array(), f.y.to_array());
            let pi = core::f64::consts::PI;
            for k in 0..3 {
                let base = kcore::math::atan2(y[k], x[k]);
                for n in -4..=4 {
                    let t = base + pi * f64::from(n);
                    if t > t0 && t < t1 {
                        let p = c.eval(t);
                        b = (b.0.min(p), b.1.max(p));
                    }
                }
            }
            b
        }
    }
}

/// Union of two boxes.
pub fn box_union(a: (Vec3, Vec3), b: (Vec3, Vec3)) -> (Vec3, Vec3) {
    (a.0.min(b.0), a.1.max(b.1))
}
