//! Internal tables shared by the Boolean stages.

use super::chart::Chart;
use super::cull::{Anchors, Bx};
use crate::brep::{BrepCurve, BrepSurface};
use crate::geom::{Curve, Surface};
use crate::geom_meet::Extent;
use crate::geom_track::{Path, Track};
use kgeom::vec::Vec3;
use ktopo::entity::{EdgeId, FaceId, VertexId};
use std::cell::{OnceCell, RefCell};
use std::collections::BTreeMap;

/// Marker for "no vertex" (ring segments).
pub const NOV: usize = usize::MAX;

/// A directed use of an elementary segment: `(segment, along carrier)`.
pub type He = (usize, bool);

/// An equivalence class of coincident surfaces.
#[derive(Debug, Clone)]
pub struct Support {
    /// Canonical geometry (the first member's surface).
    pub surf: Surface,
    /// Neutral-form copy of the canonical geometry for output.
    pub out: BrepSurface,
    /// Member operand faces.
    pub faces: Vec<usize>,
    /// Carriers contained in this support.
    pub carriers: Vec<usize>,
    /// Parametric charts: canonical angle of vertices on rulings (cylinder,
    /// cone) or meridians (torus `u`).
    pub vtheta: BTreeMap<usize, f64>,
    /// Parametric charts: canonical height of vertices on circles
    /// (cylinder height, cone slant parameter, torus parallel `v`).
    pub vh: BTreeMap<usize, f64>,
    /// Polar charts: largest height of any charted entity.
    pub hmax: f64,
    /// Polar charts: radius offset (`ρ = r0 − h`).
    pub r0: f64,
}

/// A canonical curve.
#[derive(Debug, Clone)]
pub struct Carrier {
    /// Geometry.
    pub curv: Track,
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
    /// The edge's own curve and parameter range (for boxes in other
    /// frames).
    pub own: (Track, f64, f64),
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
    /// Chart for locating points against the face (set by stage 2).
    pub chart: Option<Chart>,
    /// The face contains the chart's unbounded region (closed supports).
    pub flip: bool,
    /// Index of the boundary, built when points are first located.
    pub index: OnceCell<super::parity::Boundary>,
}

/// A tangential contact between supports of the two operands, reached by
/// faces of both. The contact itself creates no crossing curve; whether
/// the result stays manifold there is decided once the result solids are
/// known (see `super::contact`).
#[derive(Debug, Clone)]
pub struct Contact {
    /// The contact point, or a point of the contact curve.
    pub at: Vec3,
    /// Carrier of a contact along a curve (`None` for a point contact).
    pub carrier: Option<usize>,
    /// Face pairs `(face of A, face of B)` whose boxes reach the contact.
    pub pairs: Vec<(usize, usize)>,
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
    /// Tangential contacts between the operands.
    pub contacts: Vec<Contact>,
    /// Separated face pairs: per pair the alternative proofs, each the side
    /// checks it still owes for sphere and torus faces (see
    /// `super::apart`), with the refusal that stands when none holds.
    pub pending: Vec<(Vec<Vec<SideCheck>>, &'static str, Vec3)>,
    /// Points where two intersection curves of one support pair cross
    /// (the supports touch there), with the pair: vertices of both curves.
    pub crossings: Vec<(Vec3, usize, usize)>,
    /// Index of the supports, for coincidence lookups.
    pub known_surfs: Anchors,
    /// Index of the carriers, for coincidence lookups.
    pub known_curves: Anchors,
    /// Exact face boxes in support frames, computed on demand.
    pub local: LocalBoxes,
}

/// Boxes of operand faces in the frames of supports, computed on demand:
/// only pairs that come close to each other are ever asked for.
#[derive(Debug, Clone, Default)]
pub struct LocalBoxes {
    faces: RefCell<BTreeMap<(usize, usize), Bx>>,
    supports: RefCell<BTreeMap<(usize, usize), Bx>>,
}

impl Model {
    /// Exact box of face `f` in the frame of support `s`.
    pub fn local_box(&self, s: usize, f: usize) -> Bx {
        if let Some(b) = self.local.faces.borrow().get(&(s, f)) {
            return *b;
        }
        let b = super::supports::face_box_in(self, f, self.supports[s].surf.frame());
        self.local.faces.borrow_mut().insert((s, f), b);
        b
    }

    /// Union of the boxes of the faces of support `t` in the frame of
    /// support `s` (`None` when `t` carries no face).
    pub fn local_support_box(&self, s: usize, t: usize) -> Option<Bx> {
        if let Some(b) = self.local.supports.borrow().get(&(s, t)) {
            return Some(*b);
        }
        let b = self.supports[t]
            .faces
            .iter()
            .map(|&f| self.local_box(s, f))
            .reduce(box_union)?;
        self.local.supports.borrow_mut().insert((s, t), b);
        Some(b)
    }
}

/// A separation proof's claim that face `face` lies on one closed side of
/// a plane, proven for its edges and owed for interior extremes.
#[derive(Debug, Clone, Copy)]
pub struct SideCheck {
    /// Face.
    pub face: usize,
    /// The plane (normal `z`).
    pub plane: crate::geom::Fr,
    /// The face lies on the side the normal points to.
    pub above: bool,
    /// The face must stay clear of the plane, not merely on its side.
    pub strict: bool,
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
/// closed curve when `ring`): endpoints plus every axis extreme inside the
/// span.
pub fn curve_box(c: &Curve, t0: f64, t1: f64, ring: bool) -> (Vec3, Vec3) {
    // Semi-axis vectors of a closed curve.
    let (o, ax, ay) = match c {
        Curve::Line { .. } => {
            let (p0, p1) = (c.eval(t0), c.eval(t1));
            return (p0.min(p1), p0.max(p1));
        }
        Curve::Circle(f, r) => (f.o, f.x * *r, f.y * *r),
        Curve::Ellipse(f, a, b) => (f.o, f.x * *a, f.y * *b),
    };
    let (x, y) = (ax.to_array(), ay.to_array());
    if ring {
        if let Curve::Circle(f, r) = c {
            let ext = |n: f64| *r * (1.0 - n * n).max(0.0).sqrt();
            let e = Vec3::new(ext(f.z.x), ext(f.z.y), ext(f.z.z));
            return (f.o - e, f.o + e);
        }
        let e = |k: usize| (x[k] * x[k] + y[k] * y[k]).sqrt();
        let e = Vec3::new(e(0), e(1), e(2));
        return (o - e, o + e);
    }
    let (p0, p1) = (c.eval(t0), c.eval(t1));
    let mut b = (p0.min(p1), p0.max(p1));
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

/// Union of two boxes.
pub fn box_union(a: (Vec3, Vec3), b: (Vec3, Vec3)) -> (Vec3, Vec3) {
    (a.0.min(b.0), a.1.max(b.1))
}
