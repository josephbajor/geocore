//! Topology normalization into the [`crate::brep`] conventions.
//!
//! Other systems describe the same solid with different boundary structure:
//! seam edges on periodic faces, closed edges with one vertex on full circles,
//! edges split at vertices that carry no geometric meaning, and edge ranges in
//! either parameter direction. [`normalize`] rewrites such a boundary by
//! general topological operations into the neutral form's conventions:
//!
//! 1. **Range normalization.** Every bounded edge is re-derived from its vertex
//!    positions: lines run toward increasing arc length, circle arcs get one
//!    continuous increasing window starting in `[0, 2π)`. The sweep direction
//!    of an input circle edge is the sign of `range.1 - range.0` (input
//!    `range.0` belongs to `vertices[0]`); edges whose direction flips get every
//!    use flipped.
//! 2. **Seam removal.** An edge used twice by one face (necessarily in opposite
//!    senses) is deleted and the face's loops are re-linked with the half-edge
//!    rule `next(x) := next(twin(next(x)))`, which splits one loop into two or
//!    joins two loops into one as the seam dictates.
//! 3. **Redundant vertex merge.** A vertex joining exactly two distinct edges
//!    whose geometry continues across it on one carrier is removed and the two
//!    edges become one (on the first edge's carrier) in every loop.
//! 4. **Closed edges.** A full-turn circle edge whose start and end are one
//!    vertex that nothing else uses becomes an [`EdgeSpan::Ring`].
//! 5. **Compaction.** Unused vertices, edges, curves, and surfaces are dropped
//!    preserving the input order of the survivors.
//!
//! The result is validated (manifold edge uses, chained loops) before it is
//! returned; anything that cannot be normalized is a typed [`NormalizeError`].
//! Error indices refer to the input [`Brep`].

use core::fmt;
use std::f64::consts::TAU;

use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepVertex, CurveIx,
    EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use kcore::math;
use kcore::tolerance::Tolerances;
use kgeom::curve::{Circle, Line};
use kgeom::vec::{Point3, Vec3};
use ktopo::entity::Sense;

/// Why a boundary could not be brought into the neutral conventions.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum NormalizeError {
    /// An index in the input refers past the end of its table.
    IndexOutOfRange {
        /// Which table the index refers to.
        table: &'static str,
        /// The offending index.
        index: usize,
    },
    /// A face is not a member of exactly one shell.
    FaceMembership {
        /// The face.
        face: FaceIx,
        /// Number of shells listing it.
        shells: usize,
    },
    /// A coordinate or parameter is not finite.
    NonFinite {
        /// What carried the value.
        what: &'static str,
    },
    /// A bounded edge's vertex is farther from its carrier than the tolerance.
    VertexOffCurve {
        /// The edge.
        edge: EdgeIx,
        /// The vertex.
        vertex: VertexIx,
        /// Distance from the carrier in metres.
        distance: f64,
    },
    /// A bounded edge has (numerically) zero length or coincident vertices.
    DegenerateEdge {
        /// The edge.
        edge: EdgeIx,
    },
    /// An edge's stated range disagrees with its vertex positions.
    InconsistentRange {
        /// The edge.
        edge: EdgeIx,
    },
    /// A straight edge starts and ends at the same vertex.
    ClosedLine {
        /// The edge.
        edge: EdgeIx,
    },
    /// A closed circle edge's vertex is also used by other edges.
    ClosedEdgeShared {
        /// The edge.
        edge: EdgeIx,
        /// Its vertex.
        vertex: VertexIx,
    },
    /// An edge lies on a carrier class normalization does not rewrite yet
    /// (an ellipse).
    CarrierClass {
        /// The edge.
        edge: EdgeIx,
    },
    /// A bounded circle arc (after merging) spans a full turn or more.
    ArcTooLong {
        /// The edge.
        edge: EdgeIx,
    },
    /// An edge is not used exactly twice.
    UseCount {
        /// The edge.
        edge: EdgeIx,
        /// Number of uses found.
        uses: usize,
    },
    /// An edge's two uses have the same sense.
    SameSenseUses {
        /// The edge.
        edge: EdgeIx,
    },
    /// A loop is empty, does not chain end-to-start, or mixes a ring edge
    /// with other edges.
    BrokenLoop {
        /// The face owning the loop.
        face: FaceIx,
    },
    /// A face has no loop left.
    EmptyFace {
        /// The face.
        face: FaceIx,
    },
    /// A degree-two vertex whose edges are not consecutive in some loop.
    MergeMismatch {
        /// The vertex.
        vertex: VertexIx,
    },
}

impl fmt::Display for NormalizeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::IndexOutOfRange { table, index } => {
                write!(f, "index {index} out of range for {table}")
            }
            Self::FaceMembership { face, shells } => {
                write!(f, "face {} is listed by {shells} shells", face.0)
            }
            Self::NonFinite { what } => write!(f, "non-finite {what}"),
            Self::VertexOffCurve {
                edge,
                vertex,
                distance,
            } => write!(
                f,
                "vertex {} lies {distance:e} m off the carrier of edge {}",
                vertex.0, edge.0
            ),
            Self::DegenerateEdge { edge } => write!(f, "edge {} is degenerate", edge.0),
            Self::InconsistentRange { edge } => {
                write!(f, "edge {} range disagrees with its vertices", edge.0)
            }
            Self::ClosedLine { edge } => write!(f, "straight edge {} is closed", edge.0),
            Self::ClosedEdgeShared { edge, vertex } => write!(
                f,
                "closed edge {} shares its vertex {} with other edges",
                edge.0, vertex.0
            ),
            Self::CarrierClass { edge } => {
                write!(
                    f,
                    "edge {} lies on a carrier class that is not normalized",
                    edge.0
                )
            }
            Self::ArcTooLong { edge } => write!(f, "arc edge {} spans a full turn", edge.0),
            Self::UseCount { edge, uses } => {
                write!(f, "edge {} is used {uses} times, expected 2", edge.0)
            }
            Self::SameSenseUses { edge } => {
                write!(f, "edge {} is used twice in the same sense", edge.0)
            }
            Self::BrokenLoop { face } => write!(f, "face {} has a broken loop", face.0),
            Self::EmptyFace { face } => write!(f, "face {} has no loop", face.0),
            Self::MergeMismatch { vertex } => write!(
                f,
                "edges at degree-two vertex {} are not consecutive in a loop",
                vertex.0
            ),
        }
    }
}

impl std::error::Error for NormalizeError {}

/// Bring `brep` into the [`crate::brep`] conventions (see the module docs).
///
/// `tolerances.linear()` bounds vertex-to-carrier distances, coincidence of
/// carriers when merging edges, and agreement of stated ranges.
pub fn normalize(brep: &Brep, tolerances: Tolerances) -> Result<Brep, NormalizeError> {
    validate_indices(brep)?;
    let mut work = Work {
        tol: tolerances.linear(),
        brep,
        edges: brep.edges.clone(),
        alive: vec![true; brep.edges.len()],
        faces: brep.faces.clone(),
    };
    work.normalize_ranges()?;
    work.check_use_counts()?;
    for face in 0..work.faces.len() {
        work.remove_seams(face)?;
    }
    work.merge_redundant_vertices()?;
    work.close_rings()?;
    work.validate()?;
    Ok(work.compact())
}

fn validate_indices(brep: &Brep) -> Result<(), NormalizeError> {
    let oob = |table, index| NormalizeError::IndexOutOfRange { table, index };
    for v in &brep.vertices {
        if !finite3(v.point) {
            return Err(NormalizeError::NonFinite {
                what: "vertex point",
            });
        }
    }
    for e in &brep.edges {
        if e.curve.0 >= brep.curves.len() {
            return Err(oob("curves", e.curve.0));
        }
        if let EdgeSpan::Bounded { range, vertices } = e.span {
            if !range.0.is_finite() || !range.1.is_finite() {
                return Err(NormalizeError::NonFinite { what: "edge range" });
            }
            for v in vertices {
                if v.0 >= brep.vertices.len() {
                    return Err(oob("vertices", v.0));
                }
            }
        }
    }
    for f in &brep.faces {
        if f.surface.0 >= brep.surfaces.len() {
            return Err(oob("surfaces", f.surface.0));
        }
        for l in &f.loops {
            for u in &l.uses {
                if u.edge.0 >= brep.edges.len() {
                    return Err(oob("edges", u.edge.0));
                }
            }
        }
    }
    let mut membership = vec![0usize; brep.faces.len()];
    for solid in &brep.solids {
        for shell in core::iter::once(&solid.outer).chain(&solid.cavities) {
            for f in &shell.faces {
                let slot = membership.get_mut(f.0).ok_or(oob("faces", f.0))?;
                *slot += 1;
            }
        }
    }
    if let Some((face, &shells)) = membership.iter().enumerate().find(|(_, n)| **n != 1) {
        return Err(NormalizeError::FaceMembership {
            face: FaceIx(face),
            shells,
        });
    }
    Ok(())
}

fn finite3(p: Point3) -> bool {
    p.x.is_finite() && p.y.is_finite() && p.z.is_finite()
}

/// Wrap an angle into `[0, 2π)`.
fn wrap_angle(a: f64) -> f64 {
    let mut a = a % TAU;
    if a < 0.0 {
        a += TAU;
    }
    if a >= TAU { a - TAU } else { a }
}

fn line_param(line: &Line, p: Point3) -> f64 {
    (p - line.origin()).dot(line.dir())
}

fn line_distance(line: &Line, p: Point3) -> f64 {
    let t = line_param(line, p);
    (p - (line.origin() + line.dir() * t)).norm()
}

fn circle_angle(circle: &Circle, p: Point3) -> f64 {
    let l = circle.frame().to_local(p);
    wrap_angle(math::atan2(l.y, l.x))
}

fn circle_distance(circle: &Circle, p: Point3) -> f64 {
    let l = circle.frame().to_local(p);
    let rho = (l.x * l.x + l.y * l.y).sqrt();
    let dr = rho - circle.radius();
    (dr * dr + l.z * l.z).sqrt()
}

fn circle_tangent(circle: &Circle, t: f64) -> Vec3 {
    let (s, c) = math::sincos(t);
    circle.frame().y() * c - circle.frame().x() * s
}

fn flip(s: Sense) -> Sense {
    s.flipped()
}

struct Work<'a> {
    tol: f64,
    brep: &'a Brep,
    edges: Vec<BrepEdge>,
    alive: Vec<bool>,
    faces: Vec<BrepFace>,
}

impl Work<'_> {
    fn point(&self, v: VertexIx) -> Point3 {
        self.brep.vertices[v.0].point
    }

    fn curve(&self, c: CurveIx) -> &BrepCurve {
        &self.brep.curves[c.0]
    }

    /// Start and end vertex of a use (`None` for a ring).
    fn use_ends(&self, u: EdgeUse) -> Option<(VertexIx, VertexIx)> {
        match self.edges[u.edge.0].span {
            EdgeSpan::Bounded { vertices, .. } => Some(match u.sense {
                Sense::Forward => (vertices[0], vertices[1]),
                Sense::Reversed => (vertices[1], vertices[0]),
            }),
            EdgeSpan::Ring => None,
        }
    }

    fn flip_uses_of(&mut self, flipped: &[bool]) {
        for face in &mut self.faces {
            for l in &mut face.loops {
                for u in &mut l.uses {
                    if flipped[u.edge.0] {
                        u.sense = flip(u.sense);
                    }
                }
            }
        }
    }

    fn normalize_ranges(&mut self) -> Result<(), NormalizeError> {
        let mut flipped = vec![false; self.edges.len()];
        #[allow(clippy::needless_range_loop)] // `self` is borrowed mutably inside.
        for ix in 0..self.edges.len() {
            let EdgeSpan::Bounded { range, vertices } = self.edges[ix].span else {
                continue;
            };
            let edge = EdgeIx(ix);
            let curve = *self.curve(self.edges[ix].curve);
            for v in vertices {
                let p = self.point(v);
                let distance = match &curve {
                    BrepCurve::Line(l) => line_distance(l, p),
                    BrepCurve::Circle(c) => circle_distance(c, p),
                    BrepCurve::Ellipse(_) => return Err(NormalizeError::CarrierClass { edge }),
                };
                if distance > self.tol {
                    return Err(NormalizeError::VertexOffCurve {
                        edge,
                        vertex: v,
                        distance,
                    });
                }
            }
            let (span, flip) = match &curve {
                BrepCurve::Line(l) => self.line_span(edge, l, range, vertices)?,
                BrepCurve::Circle(c) => self.circle_span(edge, c, range, vertices)?,
                BrepCurve::Ellipse(_) => return Err(NormalizeError::CarrierClass { edge }),
            };
            self.edges[ix].span = span;
            flipped[ix] = flip;
        }
        self.flip_uses_of(&flipped);
        Ok(())
    }

    fn line_span(
        &self,
        edge: EdgeIx,
        line: &Line,
        range: (f64, f64),
        v: [VertexIx; 2],
    ) -> Result<(EdgeSpan, bool), NormalizeError> {
        if v[0] == v[1] {
            return Err(NormalizeError::ClosedLine { edge });
        }
        let t0 = line_param(line, self.point(v[0]));
        let t1 = line_param(line, self.point(v[1]));
        if (t1 - t0).abs() <= self.tol {
            return Err(NormalizeError::DegenerateEdge { edge });
        }
        let stated = range.1 - range.0;
        if stated != 0.0 && (stated > 0.0) != (t1 > t0) {
            return Err(NormalizeError::InconsistentRange { edge });
        }
        Ok(if t0 < t1 {
            (
                EdgeSpan::Bounded {
                    range: (t0, t1),
                    vertices: v,
                },
                false,
            )
        } else {
            (
                EdgeSpan::Bounded {
                    range: (t1, t0),
                    vertices: [v[1], v[0]],
                },
                true,
            )
        })
    }

    fn circle_span(
        &self,
        edge: EdgeIx,
        circle: &Circle,
        range: (f64, f64),
        v: [VertexIx; 2],
    ) -> Result<(EdgeSpan, bool), NormalizeError> {
        let stated = range.1 - range.0;
        let r = circle.radius();
        let slack = 4.0 * self.tol;
        if stated == 0.0 {
            return Err(NormalizeError::InconsistentRange { edge });
        }
        let reversed = stated < 0.0;
        let (start, end) = if reversed { (v[1], v[0]) } else { (v[0], v[1]) };
        let ts = circle_angle(circle, self.point(start));
        let sweep = if start == end {
            TAU
        } else {
            if self.point(start).dist(self.point(end)) <= self.tol {
                return Err(NormalizeError::DegenerateEdge { edge });
            }
            wrap_angle(circle_angle(circle, self.point(end)) - ts)
        };
        if (stated.abs() - sweep).abs() * r > slack {
            return Err(NormalizeError::InconsistentRange { edge });
        }
        Ok((
            EdgeSpan::Bounded {
                range: (ts, ts + sweep),
                vertices: [start, end],
            },
            reversed,
        ))
    }

    fn check_use_counts(&self) -> Result<(), NormalizeError> {
        let mut counts = vec![(0usize, 0usize); self.edges.len()];
        for face in &self.faces {
            for l in &face.loops {
                for u in &l.uses {
                    let c = &mut counts[u.edge.0];
                    match u.sense {
                        Sense::Forward => c.0 += 1,
                        Sense::Reversed => c.1 += 1,
                    }
                }
            }
        }
        for (ix, &(fwd, rev)) in counts.iter().enumerate() {
            if !self.alive[ix] {
                continue;
            }
            let edge = EdgeIx(ix);
            if fwd + rev != 2 {
                return Err(NormalizeError::UseCount {
                    edge,
                    uses: fwd + rev,
                });
            }
            if fwd != 1 {
                return Err(NormalizeError::SameSenseUses { edge });
            }
        }
        Ok(())
    }

    /// Delete edges used twice by face `fx` and re-link its loops.
    fn remove_seams(&mut self, fx: usize) -> Result<(), NormalizeError> {
        let face = FaceIx(fx);
        let broken = NormalizeError::BrokenLoop { face };
        let mut nodes = Vec::new();
        let mut next = Vec::new();
        for l in &self.faces[fx].loops {
            if l.uses.is_empty() {
                return Err(broken);
            }
            let base = nodes.len();
            for (i, u) in l.uses.iter().enumerate() {
                nodes.push(*u);
                next.push(base + (i + 1) % l.uses.len());
            }
        }
        let n = nodes.len();
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by_key(|&i| (nodes[i].edge, nodes[i].sense == Sense::Reversed));
        let mut twin = vec![usize::MAX; n];
        for pair in order.windows(2) {
            if nodes[pair[0]].edge == nodes[pair[1]].edge {
                twin[pair[0]] = pair[1];
                twin[pair[1]] = pair[0];
            }
        }
        if twin.iter().all(|&t| t == usize::MAX) {
            return Ok(());
        }
        let is_seam = |i: usize| twin[i] != usize::MAX;
        let mut succ = vec![usize::MAX; n];
        for i in (0..n).filter(|&i| !is_seam(i)) {
            let mut s = next[i];
            let mut guard = 0;
            while is_seam(s) {
                s = next[twin[s]];
                guard += 1;
                if guard > n {
                    return Err(broken);
                }
            }
            succ[i] = s;
        }
        let mut visited = vec![false; n];
        let mut loops = Vec::new();
        for start in (0..n).filter(|&i| !is_seam(i)) {
            if visited[start] {
                continue;
            }
            let mut uses = Vec::new();
            let mut i = start;
            loop {
                if visited[i] {
                    return Err(broken);
                }
                visited[i] = true;
                uses.push(nodes[i]);
                i = succ[i];
                if i == start {
                    break;
                }
            }
            loops.push(BrepLoop { uses });
        }
        for i in (0..n).filter(|&i| is_seam(i)) {
            self.alive[nodes[i].edge.0] = false;
        }
        if loops.is_empty() {
            return Err(NormalizeError::EmptyFace { face });
        }
        self.faces[fx].loops = loops;
        Ok(())
    }

    /// For each vertex, the `(edge, end)` pairs of live bounded edges touching
    /// it (`end` 0 = start, 1 = end).
    fn incidence(&self) -> Vec<Vec<(usize, usize)>> {
        let mut inc = vec![Vec::new(); self.brep.vertices.len()];
        for (ix, e) in self.edges.iter().enumerate() {
            if !self.alive[ix] {
                continue;
            }
            if let EdgeSpan::Bounded { vertices, .. } = e.span {
                inc[vertices[0].0].push((ix, 0));
                inc[vertices[1].0].push((ix, 1));
            }
        }
        inc
    }

    fn edge_faces(&self) -> Vec<Vec<usize>> {
        let mut ef = vec![Vec::new(); self.edges.len()];
        for (fx, face) in self.faces.iter().enumerate() {
            for l in &face.loops {
                for u in &l.uses {
                    let list = &mut ef[u.edge.0];
                    if !list.contains(&fx) {
                        list.push(fx);
                    }
                }
            }
        }
        ef
    }

    fn merge_redundant_vertices(&mut self) -> Result<(), NormalizeError> {
        let mut inc = self.incidence();
        let mut edge_faces = self.edge_faces();
        for v in 0..inc.len() {
            let [(ea, enda), (eb, endb)] = inc[v][..] else {
                continue;
            };
            if ea == eb {
                continue;
            }
            let Some(plan) = self.merge_plan(ea, enda, eb, endb) else {
                continue;
            };
            let vertex = VertexIx(v);
            let far = plan.far;
            self.apply_merge(vertex, ea, eb, &plan, &edge_faces)?;
            // Bookkeeping: the far vertex of `eb` now touches `ea`.
            for entry in &mut inc[far.0] {
                if entry.0 == eb {
                    *entry = (ea, plan.far_end);
                }
            }
            inc[v].clear();
            let moved = core::mem::take(&mut edge_faces[eb]);
            for f in moved {
                if !edge_faces[ea].contains(&f) {
                    edge_faces[ea].push(f);
                }
            }
        }
        Ok(())
    }

    /// Decide whether `eb` continues `ea` across their shared vertex on one
    /// carrier; returns the merged span on `ea`'s carrier.
    fn merge_plan(&self, ea: usize, enda: usize, eb: usize, endb: usize) -> Option<MergePlan> {
        let (a, b) = (&self.edges[ea], &self.edges[eb]);
        let (
            EdgeSpan::Bounded {
                range: ra,
                vertices: va,
            },
            EdgeSpan::Bounded {
                range: rb,
                vertices: vb,
            },
        ) = (a.span, b.span)
        else {
            return None;
        };
        let at = |r: (f64, f64), end: usize| if end == 1 { r.1 } else { r.0 };
        let (ta, tb) = match (self.curve(a.curve), self.curve(b.curve)) {
            (BrepCurve::Line(la), BrepCurve::Line(lb)) => {
                for v in vb {
                    if line_distance(la, self.point(v)) > self.tol {
                        return None;
                    }
                }
                (la.dir(), lb.dir())
            }
            (BrepCurve::Circle(ca), BrepCurve::Circle(cb)) => {
                let (fa, fb) = (ca.frame(), cb.frame());
                let r = ca.radius();
                if fa.origin().dist(fb.origin()) > self.tol
                    || (r - cb.radius()).abs() > self.tol
                    || fa.z().cross(fb.z()).norm() * r > self.tol
                {
                    return None;
                }
                (
                    circle_tangent(ca, at(ra, enda)),
                    circle_tangent(cb, at(rb, endb)),
                )
            }
            _ => return None,
        };
        let out_a = if enda == 1 { ta } else { -ta };
        let into_b = if endb == 0 { tb } else { -tb };
        if out_a.dot(into_b) <= 0.0 {
            return None;
        }
        let length_b = rb.1 - rb.0;
        let far = vb[1 - endb];
        let (range, vertices, far_end) = if enda == 1 {
            ((ra.0, ra.1 + length_b), [va[0], far], 1)
        } else {
            ((ra.0 - length_b, ra.1), [far, va[1]], 0)
        };
        Some(MergePlan {
            range,
            vertices,
            far,
            far_end,
            b_agrees: ta.dot(tb) > 0.0,
        })
    }

    fn apply_merge(
        &mut self,
        vertex: VertexIx,
        ea: usize,
        eb: usize,
        plan: &MergePlan,
        edge_faces: &[Vec<usize>],
    ) -> Result<(), NormalizeError> {
        let mismatch = NormalizeError::MergeMismatch { vertex };
        let mut range = plan.range;
        if let BrepCurve::Circle(c) = self.curve(self.edges[ea].curve) {
            let sweep = range.1 - range.0;
            let closed = plan.vertices[0] == plan.vertices[1];
            let slack = 4.0 * self.tol;
            if closed && (sweep - TAU).abs() * c.radius() > slack {
                return Err(NormalizeError::InconsistentRange { edge: EdgeIx(ea) });
            }
            if !closed && sweep >= TAU {
                return Err(NormalizeError::ArcTooLong { edge: EdgeIx(ea) });
            }
            let start = wrap_angle(range.0);
            range = (start, start + if closed { TAU } else { sweep });
        }
        let mut faces = edge_faces[ea].clone();
        for &f in &edge_faces[eb] {
            if !faces.contains(&f) {
                faces.push(f);
            }
        }
        for f in faces {
            for l in &mut self.faces[f].loops {
                merge_in_loop(l, ea, eb, plan.b_agrees).ok_or(mismatch.clone())?;
            }
        }
        let sources = core::mem::take(&mut self.edges[eb].sources);
        let target = &mut self.edges[ea];
        for s in sources {
            if !target.sources.contains(&s) {
                target.sources.push(s);
            }
        }
        target.span = EdgeSpan::Bounded {
            range,
            vertices: plan.vertices,
        };
        self.alive[eb] = false;
        Ok(())
    }

    fn close_rings(&mut self) -> Result<(), NormalizeError> {
        let inc = self.incidence();
        for ix in 0..self.edges.len() {
            if !self.alive[ix] {
                continue;
            }
            let EdgeSpan::Bounded { vertices, .. } = self.edges[ix].span else {
                continue;
            };
            if vertices[0] != vertices[1] {
                continue;
            }
            let edge = EdgeIx(ix);
            if matches!(self.curve(self.edges[ix].curve), BrepCurve::Line(_)) {
                return Err(NormalizeError::ClosedLine { edge });
            }
            if inc[vertices[0].0].len() != 2 {
                return Err(NormalizeError::ClosedEdgeShared {
                    edge,
                    vertex: vertices[0],
                });
            }
            self.edges[ix].span = EdgeSpan::Ring;
        }
        Ok(())
    }

    fn validate(&self) -> Result<(), NormalizeError> {
        self.check_use_counts()?;
        for (fx, face) in self.faces.iter().enumerate() {
            let broken = NormalizeError::BrokenLoop { face: FaceIx(fx) };
            if face.loops.is_empty() {
                return Err(NormalizeError::EmptyFace { face: FaceIx(fx) });
            }
            for l in &face.loops {
                let n = l.uses.len();
                if n == 0 {
                    return Err(broken);
                }
                for i in 0..n {
                    let (a, b) = (l.uses[i], l.uses[(i + 1) % n]);
                    if !self.alive[a.edge.0] {
                        return Err(broken);
                    }
                    match (self.use_ends(a), self.use_ends(b)) {
                        (None, _) | (_, None) if n != 1 => return Err(broken),
                        (Some((_, end)), Some((start, _))) if end != start => return Err(broken),
                        _ => {}
                    }
                }
            }
        }
        for (ix, e) in self.edges.iter().enumerate() {
            if let (true, EdgeSpan::Bounded { range, .. }) = (self.alive[ix], e.span)
                && range.1 - range.0 >= TAU
            {
                return Err(NormalizeError::ArcTooLong { edge: EdgeIx(ix) });
            }
        }
        Ok(())
    }

    fn compact(self) -> Brep {
        let brep = self.brep;
        let mut edge_map = vec![usize::MAX; self.edges.len()];
        let mut vertex_map = vec![usize::MAX; brep.vertices.len()];
        let mut curve_map = vec![usize::MAX; brep.curves.len()];
        let mut surface_map = vec![usize::MAX; brep.surfaces.len()];
        let mut next_edge = 0;
        for (ix, e) in self.edges.iter().enumerate() {
            if !self.alive[ix] {
                continue;
            }
            edge_map[ix] = next_edge;
            next_edge += 1;
            curve_map[e.curve.0] = 0;
            if let EdgeSpan::Bounded { vertices, .. } = e.span {
                vertex_map[vertices[0].0] = 0;
                vertex_map[vertices[1].0] = 0;
            }
        }
        for f in &self.faces {
            surface_map[f.surface.0] = 0;
        }
        let renumber = |map: &mut Vec<usize>| {
            for (next, slot) in map.iter_mut().filter(|s| **s == 0).enumerate() {
                *slot = next;
            }
        };
        renumber(&mut vertex_map);
        renumber(&mut curve_map);
        renumber(&mut surface_map);
        let keep = |map: &[usize], i: usize| map[i] != usize::MAX;
        let vertices: Vec<BrepVertex> = (0..brep.vertices.len())
            .filter(|&i| keep(&vertex_map, i))
            .map(|i| brep.vertices[i].clone())
            .collect();
        let curves = (0..brep.curves.len())
            .filter(|&i| keep(&curve_map, i))
            .map(|i| brep.curves[i])
            .collect();
        let surfaces = (0..brep.surfaces.len())
            .filter(|&i| keep(&surface_map, i))
            .map(|i| brep.surfaces[i])
            .collect();
        let edges = self
            .edges
            .iter()
            .enumerate()
            .filter(|(ix, _)| self.alive[*ix])
            .map(|(_, e)| BrepEdge {
                curve: CurveIx(curve_map[e.curve.0]),
                span: match e.span {
                    EdgeSpan::Bounded { range, vertices } => EdgeSpan::Bounded {
                        range,
                        vertices: vertices.map(|v| VertexIx(vertex_map[v.0])),
                    },
                    EdgeSpan::Ring => EdgeSpan::Ring,
                },
                sources: e.sources.clone(),
            })
            .collect();
        let faces = self
            .faces
            .iter()
            .map(|f| BrepFace {
                surface: SurfaceIx(surface_map[f.surface.0]),
                sense: f.sense,
                loops: f
                    .loops
                    .iter()
                    .map(|l| BrepLoop {
                        uses: l
                            .uses
                            .iter()
                            .map(|u| EdgeUse {
                                edge: EdgeIx(edge_map[u.edge.0]),
                                sense: u.sense,
                            })
                            .collect(),
                    })
                    .collect(),
                sources: f.sources.clone(),
            })
            .collect();
        let shell = |s: &BrepShell| BrepShell {
            faces: s.faces.clone(),
        };
        let solids = brep
            .solids
            .iter()
            .map(|s| BrepSolid {
                outer: shell(&s.outer),
                cavities: s.cavities.iter().map(shell).collect(),
            })
            .collect();
        Brep {
            surfaces,
            curves,
            vertices,
            edges,
            faces,
            solids,
        }
    }
}

struct MergePlan {
    range: (f64, f64),
    vertices: [VertexIx; 2],
    far: VertexIx,
    far_end: usize,
    /// Whether `eb` runs in the direction of `ea`'s carrier.
    b_agrees: bool,
}

/// Replace the adjacent uses of `ea` and `eb` in `l` by one use of `ea`.
/// Returns `None` when the uses are present but not adjacent and consistent.
fn merge_in_loop(l: &mut BrepLoop, ea: usize, eb: usize, b_agrees: bool) -> Option<()> {
    let n = l.uses.len();
    let ia = l.uses.iter().position(|u| u.edge.0 == ea);
    let ib = l.uses.iter().position(|u| u.edge.0 == eb);
    let (ia, ib) = match (ia, ib) {
        (None, None) => return Some(()),
        (Some(ia), Some(ib)) => (ia, ib),
        _ => return None,
    };
    let a_sense = l.uses[ia].sense;
    let b_sense = if b_agrees {
        l.uses[ib].sense
    } else {
        flip(l.uses[ib].sense)
    };
    if a_sense != b_sense || n < 2 {
        return None;
    }
    // Walking forward along `ea`, the loop meets `ea` then `eb` exactly when
    // the merged use is Forward and `ea` precedes `eb` in the loop.
    let (first, second) = if (ib + 1) % n == ia {
        (ib, ia)
    } else if (ia + 1) % n == ib {
        (ia, ib)
    } else {
        return None;
    };
    l.uses[first] = EdgeUse {
        edge: EdgeIx(ea),
        sense: a_sense,
    };
    l.uses.remove(second);
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::brep::BrepSurface;
    use kgeom::frame::Frame;
    use kgeom::surface::{Cylinder, Plane};

    fn tol() -> Tolerances {
        Tolerances::default()
    }

    fn p(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    fn vertex(point: Point3) -> BrepVertex {
        BrepVertex {
            point,
            source: None,
        }
    }

    fn use_(edge: usize, forward: bool) -> EdgeUse {
        EdgeUse {
            edge: EdgeIx(edge),
            sense: if forward {
                Sense::Forward
            } else {
                Sense::Reversed
            },
        }
    }

    fn face(surface: usize, forward: bool, loops: Vec<Vec<EdgeUse>>) -> BrepFace {
        BrepFace {
            surface: SurfaceIx(surface),
            sense: if forward {
                Sense::Forward
            } else {
                Sense::Reversed
            },
            loops: loops.into_iter().map(|uses| BrepLoop { uses }).collect(),
            sources: Vec::new(),
        }
    }

    fn one_solid(n_faces: usize) -> Vec<BrepSolid> {
        vec![BrepSolid {
            outer: BrepShell {
                faces: (0..n_faces).map(FaceIx).collect(),
            },
            cavities: Vec::new(),
        }]
    }

    /// Planar polyhedron from outward-CCW vertex cycles. With `split`, every
    /// edge is cut at its midpoint into two edges on separate carriers, the
    /// second of which runs against the first.
    fn polyhedron(points: &[Point3], cycles: &[&[usize]], split: bool) -> Brep {
        let mut b = Brep {
            vertices: points.iter().map(|&q| vertex(q)).collect(),
            ..Brep::default()
        };
        let mut pairs: Vec<(usize, usize)> = Vec::new();
        let mut halves: Vec<[usize; 2]> = Vec::new();
        let line_edge = |b: &mut Brep, from: usize, to: usize| {
            let (a, c) = (b.vertices[from].point, b.vertices[to].point);
            b.curves
                .push(BrepCurve::Line(Line::new(a, c - a).expect("line")));
            b.edges.push(BrepEdge {
                curve: CurveIx(b.curves.len() - 1),
                span: EdgeSpan::Bounded {
                    range: (0.0, a.dist(c)),
                    vertices: [VertexIx(from), VertexIx(to)],
                },
                sources: Vec::new(),
            });
            b.edges.len() - 1
        };
        for cycle in cycles {
            let n = cycle.len();
            let (o, q1, q2) = (points[cycle[0]], points[cycle[1]], points[cycle[2]]);
            let normal = (q1 - o).cross(q2 - q1);
            b.surfaces.push(BrepSurface::Plane(Plane::new(
                Frame::new(o, normal, q1 - o).expect("frame"),
            )));
            let mut uses = Vec::new();
            for i in 0..n {
                let (from, to) = (cycle[i], cycle[(i + 1) % n]);
                let key = (from.min(to), from.max(to));
                let k = match pairs.iter().position(|&pq| pq == key) {
                    Some(k) => k,
                    None => {
                        pairs.push(key);
                        let h = if split {
                            let mid = (points[key.0] + points[key.1]) * 0.5;
                            b.vertices.push(vertex(mid));
                            let m = b.vertices.len() - 1;
                            [line_edge(&mut b, key.0, m), line_edge(&mut b, key.1, m)]
                        } else {
                            let e = line_edge(&mut b, key.0, key.1);
                            [e, e]
                        };
                        halves.push(h);
                        pairs.len() - 1
                    }
                };
                let forward = from < to;
                let h = halves[k];
                if !split {
                    uses.push(use_(h[0], forward));
                } else if forward {
                    uses.push(use_(h[0], true));
                    uses.push(use_(h[1], false));
                } else {
                    uses.push(use_(h[1], true));
                    uses.push(use_(h[0], false));
                }
            }
            b.faces.push(face(b.surfaces.len() - 1, true, vec![uses]));
        }
        b.solids = one_solid(b.faces.len());
        b
    }

    fn unit_block_points() -> Vec<Point3> {
        (0..8)
            .map(|i| {
                p(
                    f64::from(i & 1),
                    f64::from((i >> 1) & 1),
                    f64::from((i >> 2) & 1),
                )
            })
            .collect()
    }

    const BLOCK: [&[usize]; 6] = [
        &[0, 2, 3, 1],
        &[4, 5, 7, 6],
        &[0, 1, 5, 4],
        &[2, 6, 7, 3],
        &[0, 4, 6, 2],
        &[1, 3, 7, 5],
    ];

    /// Cylinder of radius `r` from z = 0 to `h` described the way periodic
    /// modelers do: one seam edge and single-vertex closed circle edges.
    fn seamed_cylinder(r: f64, h: f64) -> Brep {
        let bottom = Frame::world();
        let top = Frame::world().with_origin(p(0.0, 0.0, h));
        Brep {
            surfaces: vec![
                BrepSurface::Cylinder(Cylinder::new(bottom, r).expect("cyl")),
                BrepSurface::Plane(Plane::new(bottom)),
                BrepSurface::Plane(Plane::new(top)),
            ],
            curves: vec![
                BrepCurve::Circle(Circle::new(bottom, r).expect("c")),
                BrepCurve::Circle(Circle::new(top, r).expect("c")),
                BrepCurve::Line(Line::new(p(r, 0.0, 0.0), p(0.0, 0.0, 1.0)).expect("l")),
            ],
            vertices: vec![vertex(p(r, 0.0, 0.0)), vertex(p(r, 0.0, h))],
            edges: vec![
                BrepEdge {
                    curve: CurveIx(0),
                    span: EdgeSpan::Bounded {
                        range: (0.0, TAU),
                        vertices: [VertexIx(0), VertexIx(0)],
                    },
                    sources: Vec::new(),
                },
                BrepEdge {
                    curve: CurveIx(1),
                    span: EdgeSpan::Bounded {
                        range: (0.0, TAU),
                        vertices: [VertexIx(1), VertexIx(1)],
                    },
                    sources: Vec::new(),
                },
                BrepEdge {
                    curve: CurveIx(2),
                    span: EdgeSpan::Bounded {
                        range: (0.0, h),
                        vertices: [VertexIx(0), VertexIx(1)],
                    },
                    sources: Vec::new(),
                },
            ],
            faces: vec![
                face(
                    0,
                    true,
                    vec![vec![
                        use_(0, true),
                        use_(2, true),
                        use_(1, false),
                        use_(2, false),
                    ]],
                ),
                face(1, false, vec![vec![use_(0, false)]]),
                face(2, true, vec![vec![use_(1, true)]]),
            ],
            solids: one_solid(3),
        }
    }

    #[test]
    fn seamed_cylinder_becomes_band_with_two_rings() {
        let out = normalize(&seamed_cylinder(0.5, 2.0), tol()).expect("normalize");
        assert_eq!(out.faces.len(), 3);
        assert_eq!(out.edges.len(), 2);
        assert!(out.vertices.is_empty());
        assert!(out.edges.iter().all(|e| e.span == EdgeSpan::Ring));
        assert_eq!(out.curves.len(), 2);
        let band = &out.faces[0];
        assert_eq!(band.loops.len(), 2);
        assert!(band.loops.iter().all(|l| l.uses.len() == 1));
        assert_eq!(band.loops[0].uses[0], use_(0, true));
        assert_eq!(band.loops[1].uses[0], use_(1, false));
        assert_eq!(out.faces[1].loops[0].uses[0], use_(0, false));
    }

    #[test]
    fn plain_block_is_unchanged() {
        let block = polyhedron(&unit_block_points(), &BLOCK, false);
        let out = normalize(&block, tol()).expect("normalize");
        assert_eq!(out, block);
    }

    #[test]
    fn split_block_merges_to_twelve_edges_and_eight_vertices() {
        let block = polyhedron(&unit_block_points(), &BLOCK, true);
        assert_eq!((block.edges.len(), block.vertices.len()), (24, 20));
        let out = normalize(&block, tol()).expect("normalize");
        assert_eq!(out.edges.len(), 12);
        assert_eq!(out.vertices.len(), 8);
        assert_eq!(out.curves.len(), 12);
        for f in &out.faces {
            assert_eq!(f.loops.len(), 1);
            assert_eq!(f.loops[0].uses.len(), 4);
        }
        for e in &out.edges {
            let EdgeSpan::Bounded { range, .. } = e.span else {
                panic!("bounded");
            };
            assert!((range.1 - range.0 - 1.0).abs() < 1e-12);
        }
        // Idempotent.
        assert_eq!(normalize(&out, tol()).expect("again"), out);
    }

    #[test]
    fn reversed_ranges_are_flipped_with_their_uses() {
        let mut block = polyhedron(&unit_block_points(), &BLOCK, false);
        let reference = normalize(&block, tol()).expect("normalize");
        // Describe edge 0 backwards (from its end vertex, decreasing range)
        // and its uses accordingly.
        for f in &mut block.faces {
            for u in &mut f.loops[0].uses {
                if u.edge == EdgeIx(0) {
                    u.sense = u.sense.flipped();
                }
            }
        }
        let e = &mut block.edges[0];
        let EdgeSpan::Bounded { range, vertices } = e.span else {
            panic!("bounded");
        };
        e.span = EdgeSpan::Bounded {
            range: (range.1, range.0),
            vertices: [vertices[1], vertices[0]],
        };
        assert_eq!(normalize(&block, tol()).expect("normalize"), reference);
    }

    #[test]
    fn two_arcs_merge_into_a_ring() {
        // Disc slab: two half-circle arcs per cap joined at two vertices, a
        // seam-free band made of two half bands split by two rulings.
        let r = 1.0;
        let h = 0.5;
        let mut b = seamed_cylinder(r, h);
        // Replace the closed circles by two arcs each, with vertices at 0, π.
        b.vertices = vec![
            vertex(p(r, 0.0, 0.0)),
            vertex(p(-r, 0.0, 0.0)),
            vertex(p(r, 0.0, h)),
            vertex(p(-r, 0.0, h)),
        ];
        let arc = |curve: usize, a: usize, c: usize, t0: f64| BrepEdge {
            curve: CurveIx(curve),
            span: EdgeSpan::Bounded {
                range: (t0, t0 + core::f64::consts::PI),
                vertices: [VertexIx(a), VertexIx(c)],
            },
            sources: Vec::new(),
        };
        b.curves.push(BrepCurve::Line(
            Line::new(p(-r, 0.0, 0.0), p(0.0, 0.0, 1.0)).expect("l"),
        ));
        let ruling = |curve: usize, a: usize, c: usize| BrepEdge {
            curve: CurveIx(curve),
            span: EdgeSpan::Bounded {
                range: (0.0, h),
                vertices: [VertexIx(a), VertexIx(c)],
            },
            sources: Vec::new(),
        };
        b.edges = vec![
            arc(0, 0, 1, 0.0),
            arc(0, 1, 0, core::f64::consts::PI),
            arc(1, 2, 3, 0.0),
            arc(1, 3, 2, core::f64::consts::PI),
            ruling(2, 0, 2),
            ruling(3, 1, 3),
        ];
        // Band split in two faces on the same cylinder: [0, π] and [π, 2π].
        b.faces = vec![
            face(
                0,
                true,
                vec![vec![
                    use_(0, true),
                    use_(5, true),
                    use_(2, false),
                    use_(4, false),
                ]],
            ),
            face(
                0,
                true,
                vec![vec![
                    use_(1, true),
                    use_(4, true),
                    use_(3, false),
                    use_(5, false),
                ]],
            ),
            face(1, false, vec![vec![use_(1, false), use_(0, false)]]),
            face(2, true, vec![vec![use_(2, true), use_(3, true)]]),
        ];
        b.solids = one_solid(4);
        // The rulings keep their vertices, so nothing merges here.
        let out = normalize(&b, tol()).expect("normalize");
        assert_eq!((out.edges.len(), out.vertices.len()), (6, 4));
        // Join the two band faces by deleting ruling 5: one band with a seam
        // (ruling 4) left; normalize must remove it and close both circles.
        b.faces = vec![
            face(
                0,
                true,
                vec![vec![
                    use_(0, true),
                    use_(1, true),
                    use_(4, true),
                    use_(3, false),
                    use_(2, false),
                    use_(4, false),
                ]],
            ),
            face(1, false, vec![vec![use_(1, false), use_(0, false)]]),
            face(2, true, vec![vec![use_(2, true), use_(3, true)]]),
        ];
        b.edges.truncate(5);
        b.curves.truncate(3);
        b.solids = one_solid(3);
        let out = normalize(&b, tol()).expect("normalize");
        assert_eq!(
            (out.faces.len(), out.edges.len(), out.vertices.len()),
            (3, 2, 0)
        );
        assert!(out.edges.iter().all(|e| e.span == EdgeSpan::Ring));
        assert_eq!(out.faces[0].loops.len(), 2);
    }

    #[test]
    fn bridge_edge_on_a_plane_splits_into_outer_and_hole_loops() {
        // Square face with a square hole joined by a bridge edge; the rest of
        // the solid is irrelevant to seam removal, so test the face pass only.
        let pts = [
            p(0.0, 0.0, 0.0),
            p(3.0, 0.0, 0.0),
            p(3.0, 3.0, 0.0),
            p(0.0, 3.0, 0.0),
            p(1.0, 1.0, 0.0),
            p(1.0, 2.0, 0.0),
            p(2.0, 2.0, 0.0),
            p(2.0, 1.0, 0.0),
        ];
        let segs = [
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 0),
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 4),
            (0, 4),
        ];
        let mut b = Brep {
            surfaces: vec![BrepSurface::Plane(Plane::new(Frame::world()))],
            vertices: pts.iter().map(|&q| vertex(q)).collect(),
            ..Brep::default()
        };
        for &(a, c) in &segs {
            let (pa, pc) = (pts[a], pts[c]);
            b.curves
                .push(BrepCurve::Line(Line::new(pa, pc - pa).expect("l")));
            b.edges.push(BrepEdge {
                curve: CurveIx(b.curves.len() - 1),
                span: EdgeSpan::Bounded {
                    range: (0.0, pa.dist(pc)),
                    vertices: [VertexIx(a), VertexIx(c)],
                },
                sources: Vec::new(),
            });
        }
        b.faces = vec![face(
            0,
            true,
            vec![vec![
                use_(0, true),
                use_(1, true),
                use_(2, true),
                use_(3, true),
                use_(8, true),
                use_(4, true),
                use_(5, true),
                use_(6, true),
                use_(7, true),
                use_(8, false),
            ]],
        )];
        let mut work = Work {
            tol: 1e-8,
            brep: &b,
            edges: b.edges.clone(),
            alive: vec![true; b.edges.len()],
            faces: b.faces.clone(),
        };
        work.remove_seams(0).expect("seams");
        let loops = &work.faces[0].loops;
        assert_eq!(loops.len(), 2);
        assert_eq!(loops[0].uses.len(), 4);
        assert_eq!(loops[1].uses.len(), 4);
        assert!(!work.alive[8]);
    }

    #[test]
    fn refusals_are_typed() {
        let mut b = seamed_cylinder(0.5, 2.0);
        b.vertices[1].point = p(0.5, 0.0, 2.0 + 1e-3);
        assert!(matches!(
            normalize(&b, tol()),
            Err(NormalizeError::VertexOffCurve {
                vertex: VertexIx(1),
                ..
            })
        ));
        let mut b = seamed_cylinder(0.5, 2.0);
        b.faces[2].loops[0].uses[0].sense = Sense::Reversed;
        assert!(matches!(
            normalize(&b, tol()),
            Err(NormalizeError::SameSenseUses { edge: EdgeIx(1) })
        ));
        let mut b = seamed_cylinder(0.5, 2.0);
        b.faces[2].loops[0].uses.push(use_(9, true));
        assert!(matches!(
            normalize(&b, tol()),
            Err(NormalizeError::IndexOutOfRange { table: "edges", .. })
        ));
        let mut b = seamed_cylinder(0.5, 2.0);
        b.solids[0].outer.faces.pop();
        assert!(matches!(
            normalize(&b, tol()),
            Err(NormalizeError::FaceMembership { .. })
        ));
        let mut b = polyhedron(&unit_block_points(), &BLOCK, false);
        b.faces[0].loops[0].uses.swap(0, 1);
        assert!(matches!(
            normalize(&b, tol()),
            Err(NormalizeError::BrokenLoop { face: FaceIx(0) })
        ));
        let mut b = seamed_cylinder(0.5, 2.0);
        b.edges[0].span = EdgeSpan::Bounded {
            range: (0.0, 1.0),
            vertices: [VertexIx(0), VertexIx(0)],
        };
        assert!(matches!(
            normalize(&b, tol()),
            Err(NormalizeError::InconsistentRange { edge: EdgeIx(0) })
        ));
        let mut b = seamed_cylinder(0.5, 2.0);
        b.vertices[0].point.x = f64::NAN;
        assert!(matches!(
            normalize(&b, tol()),
            Err(NormalizeError::NonFinite { .. })
        ));
    }
}
