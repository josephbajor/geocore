//! Topology edits on a neutral form whose geometry is still the source's.
//!
//! A [`Weave`] is a copy of the source solid whose loops, edges and vertices
//! are rewired while faces and edges vanish. Its curves and vertex points
//! stay those of the source: they only tell the solver where the new
//! geometry is expected. Tables keep their indices — a vanished face or
//! edge is marked dead, a new edge takes the slot of an edge it replaces —
//! so every refusal names a face, edge or vertex of the source.
//!
//! The edits are purely combinatorial and know nothing of shapes:
//!
//! * [`Weave::contract`] shrinks an edge to a point (a ring edge simply
//!   leaves the loops that use it);
//! * [`Weave::retire`] removes a set of faces and closes the gap by zipping
//!   its two sides together;
//! * [`Weave::fuse`] deletes an edge between two faces on one carrier;
//! * [`Weave::flip`] replaces an edge between two faces by one between the
//!   two faces at its ends;
//! * [`Weave::regroup`] exchanges the closed edges between two faces for
//!   others, fewer or more;
//! * [`Weave::drop_faces`] removes faces together with the closed edges around
//!   them;
//! * [`Weave::pinch`] removes an edge and joins the edges on either side of
//!   it past its two ends;
//! * [`Weave::remove`], [`Weave::push_vertex`], [`Weave::push_edge`],
//!   [`Weave::end_at`], [`Weave::insert_before`], [`Weave::ring`] and
//!   [`Weave::absorb`] take a region out and put new edges in its place;
//! * [`Weave::tidy`] drops faces left without boundary and joins edges
//!   across vertices that lost their third face.

use kgeom::vec::Vec3;
use ktopo::entity::Sense;

use super::vanish::along_spine;
use super::{edge_samples, edge_users, face_changes, tangent_junction};
use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex, CurveIx,
    EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use crate::measure;
use crate::offset::parts::convexity;

/// An edit has no unambiguous outcome; nothing may be built from the weave.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Tangled;

/// The working copy.
#[derive(Debug, Clone)]
pub(super) struct Weave {
    /// Current topology over source geometry.
    pub(super) brep: Brep,
    /// Edges still in use.
    pub(super) edges: Vec<bool>,
    /// Faces still in use.
    pub(super) faces: Vec<bool>,
    /// Edges between faces that did not share them in the source.
    pub(super) fresh: Vec<bool>,
    /// Edges made by [`Weave::flip`]: their direction is read off their
    /// ends.
    pub(super) flipped: Vec<bool>,
    /// Edges whose curve is already the new geometry, not the source's.
    pub(super) placed: Vec<bool>,
    /// Edges whose ends changed.
    pub(super) edge_touched: Vec<bool>,
    /// Vertices whose faces changed.
    pub(super) vertex_touched: Vec<bool>,
    /// How the solid turns along each edge, `1` convex, `-1` concave, where
    /// that is certified. A new edge has the turn of the two edges it
    /// replaces when they agree (see [`turn`]).
    pub(super) turns: Vec<Option<f64>>,
    /// Source vertices merged into each vertex.
    mass: Vec<f64>,
    /// Faces that had no loop in the source.
    boundless: Vec<bool>,
    /// Whether any edit was made.
    pub(super) edited: bool,
}

pub(super) fn opposite(sense: Sense) -> Sense {
    match sense {
        Sense::Forward => Sense::Reversed,
        Sense::Reversed => Sense::Forward,
    }
}

/// Start and end vertex of a use, `None` for a ring.
pub(super) fn ends(brep: &Brep, u: EdgeUse) -> Option<[VertexIx; 2]> {
    match brep.edges[u.edge.0].span {
        EdgeSpan::Ring => None,
        EdgeSpan::Bounded {
            vertices: [a, b], ..
        } => Some(match u.sense {
            Sense::Forward => [a, b],
            Sense::Reversed => [b, a],
        }),
    }
}

/// How the solid turns along an edge of `brep` between `faces`. Along a
/// smooth edge it turns the way the round one of its faces does: a fillet's
/// edges are what is left of the sharp edge it took away.
fn turn(brep: &Brep, edge: EdgeIx, faces: [FaceIx; 2]) -> Option<f64> {
    if let Some(sign) = convexity(brep, edge, faces) {
        return Some(sign);
    }
    let changes = face_changes(brep, &vec![None; brep.faces.len()], None);
    let record = brep.edges.get(edge.0)?;
    let sides = faces.map(|f| changes.get(f.0));
    let [Some(a), Some(b)] = sides else {
        return None;
    };
    if !tangent_junction(edge, &edge_samples(brep, record), [a, b]).ok()? {
        return None;
    }
    let curve = &brep.curves[record.curve.0];
    let mut sign = None;
    for change in [a, b] {
        let round = match &change.old {
            BrepSurface::Plane(_) => continue,
            BrepSurface::Sphere(_) => true,
            surface => along_spine(surface, curve, 1.0).ok()?,
        };
        if !round || sign.is_some_and(|s| s != change.sign) {
            return None;
        }
        sign = Some(change.sign);
    }
    sign
}

impl Weave {
    pub(super) fn of(source: &Brep) -> Weave {
        let mut brep = source.clone();
        // One curve per edge, so that a slot can be rewritten alone.
        brep.curves = source
            .edges
            .iter()
            .map(|edge| source.curves[edge.curve.0])
            .collect();
        for (index, edge) in brep.edges.iter_mut().enumerate() {
            edge.curve = CurveIx(index);
        }
        let (edges, vertices) = (brep.edges.len(), brep.vertices.len());
        let users = edge_users(source).into_iter().enumerate();
        let turns = users.map(|(e, faces)| turn(source, EdgeIx(e), faces));
        Weave {
            turns: turns.collect(),
            edges: vec![true; edges],
            faces: vec![true; brep.faces.len()],
            fresh: vec![false; edges],
            flipped: vec![false; edges],
            placed: vec![false; edges],
            edge_touched: vec![false; edges],
            vertex_touched: vec![false; vertices],
            mass: vec![1.0; vertices],
            boundless: brep.faces.iter().map(|f| f.loops.is_empty()).collect(),
            edited: false,
            brep,
        }
    }

    /// The live faces' uses: face, loop and position.
    pub(super) fn find(&self, edge: EdgeIx, sense: Sense) -> Option<(usize, usize, usize)> {
        let target = EdgeUse { edge, sense };
        for (f, face) in self.brep.faces.iter().enumerate() {
            if !self.faces[f] {
                continue;
            }
            for (l, boundary) in face.loops.iter().enumerate() {
                if let Some(at) = boundary.uses.iter().position(|&u| u == target) {
                    return Some((f, l, at));
                }
            }
        }
        None
    }

    /// The two faces of every live edge, forward use first.
    pub(super) fn users(&self) -> Vec<[FaceIx; 2]> {
        let mut users = vec![[FaceIx(usize::MAX); 2]; self.brep.edges.len()];
        for (f, face) in self.brep.faces.iter().enumerate() {
            if !self.faces[f] {
                continue;
            }
            for u in face.loops.iter().flat_map(|l| &l.uses) {
                let slot = usize::from(u.sense == Sense::Reversed);
                users[u.edge.0][slot] = FaceIx(f);
            }
        }
        users
    }

    /// Merge vertex `b` into `a`; the expected position is the mean of the
    /// source vertices merged so far.
    fn merge(&mut self, a: VertexIx, b: VertexIx) {
        self.vertex_touched[a.0] = true;
        if a == b {
            return;
        }
        let (m, n) = (self.mass[a.0], self.mass[b.0]);
        let (p, q) = (self.brep.vertices[a.0].point, self.brep.vertices[b.0].point);
        self.brep.vertices[a.0].point = (p * m + q * n) / (m + n);
        self.mass[a.0] = m + n;
        for (edge, touched) in self.brep.edges.iter_mut().zip(&mut self.edge_touched) {
            if let EdgeSpan::Bounded { vertices, .. } = &mut edge.span {
                for v in vertices.iter_mut().filter(|v| **v == b) {
                    *v = a;
                    *touched = true;
                }
            }
        }
    }

    /// Take an edge out of every loop and out of use.
    fn unlink(&mut self, edge: EdgeIx) {
        self.edited = true;
        self.edges[edge.0] = false;
        for face in &mut self.brep.faces {
            for boundary in &mut face.loops {
                boundary.uses.retain(|u| u.edge != edge);
            }
            face.loops.retain(|l| !l.uses.is_empty());
        }
    }

    /// Shrink an edge to a point; a ring leaves its loops. Returns the
    /// vertex the ends became.
    pub(super) fn contract(&mut self, edge: EdgeIx) -> Option<VertexIx> {
        let span = self.brep.edges[edge.0].span;
        self.unlink(edge);
        match span {
            EdgeSpan::Ring => None,
            EdgeSpan::Bounded {
                vertices: [a, b], ..
            } => {
                self.merge(a, b);
                Some(a)
            }
        }
    }

    /// Exchange all closed edges between two faces for edges on the given
    /// curves, which are already the new geometry and run the way the first
    /// edge does along both faces. The first slots are kept; more curves
    /// than edges open new ones.
    pub(super) fn regroup(
        &mut self,
        faces: [FaceIx; 2],
        edges: &[EdgeIx],
        curves: &[BrepCurve],
    ) -> Result<(), Tangled> {
        let first = *edges.first().ok_or(Tangled)?;
        let users = self.users()[first.0];
        if !(users == faces || users == [faces[1], faces[0]]) {
            return Err(Tangled);
        }
        let mut sources = Vec::new();
        for &edge in edges {
            self.unlink(edge);
            for source in &self.brep.edges[edge.0].sources {
                if !sources.contains(source) {
                    sources.push(*source);
                }
            }
        }
        for (index, curve) in curves.iter().enumerate() {
            let edge = edges.get(index).copied().unwrap_or_else(|| {
                let slot = EdgeIx(self.brep.edges.len());
                self.brep.edges.push(BrepEdge {
                    curve: CurveIx(slot.0),
                    span: EdgeSpan::Ring,
                    sources: Vec::new(),
                });
                self.brep.curves.push(*curve);
                for flags in [
                    &mut self.edges,
                    &mut self.fresh,
                    &mut self.flipped,
                    &mut self.placed,
                    &mut self.edge_touched,
                ] {
                    flags.push(false);
                }
                self.turns.push(None);
                slot
            });
            self.brep.curves[edge.0] = *curve;
            self.brep.edges[edge.0].sources.clone_from(&sources);
            self.edges[edge.0] = true;
            self.fresh[edge.0] = true;
            self.placed[edge.0] = true;
            self.edge_touched[edge.0] = true;
            for (face, sense) in users.into_iter().zip([Sense::Forward, Sense::Reversed]) {
                self.brep.faces[face.0].loops.push(BrepLoop {
                    uses: vec![EdgeUse { edge, sense }],
                });
            }
        }
        Ok(())
    }

    /// Remove faces and the closed edges around them. A face left without
    /// boundary stays whole when its carrier is closed; on an open one
    /// nothing could bound it.
    pub(super) fn drop_faces(&mut self, gone: &[FaceIx], edges: &[EdgeIx]) -> Result<(), Tangled> {
        for &edge in edges {
            self.unlink(edge);
        }
        for face in gone {
            self.faces[face.0] = false;
            self.brep.faces[face.0].loops.clear();
        }
        for (f, face) in self.brep.faces.iter().enumerate() {
            if self.faces[f] && face.loops.is_empty() && !self.boundless[f] {
                match self.brep.surfaces[face.surface.0] {
                    BrepSurface::Sphere(_) | BrepSurface::Torus(_) => self.boundless[f] = true,
                    _ => return Err(Tangled),
                }
            }
        }
        Ok(())
    }

    /// Take a region out: faces, and the edges in and around it. Loops keep
    /// what is left of them, open where the region was.
    pub(super) fn remove(&mut self, gone: &[bool], edges: &[EdgeIx]) {
        self.edited = true;
        for (f, _) in gone.iter().enumerate().filter(|(_, gone)| **gone) {
            self.faces[f] = false;
            self.brep.faces[f].loops.clear();
        }
        for &edge in edges {
            self.unlink(edge);
        }
    }

    pub(super) fn push_vertex(&mut self, point: Vec3) -> VertexIx {
        self.brep.vertices.push(BrepVertex {
            point,
            source: None,
        });
        self.vertex_touched.push(true);
        self.mass.push(1.0);
        VertexIx(self.brep.vertices.len() - 1)
    }

    /// Open a slot for a new edge whose geometry is already the new one.
    pub(super) fn push_edge(&mut self, curve: BrepCurve, span: EdgeSpan) -> EdgeIx {
        let slot = EdgeIx(self.brep.edges.len());
        self.brep.edges.push(BrepEdge {
            curve: CurveIx(slot.0),
            span,
            sources: Vec::new(),
        });
        self.brep.curves.push(curve);
        for (flags, value) in [
            (&mut self.edges, true),
            (&mut self.fresh, true),
            (&mut self.flipped, false),
            (&mut self.placed, true),
            (&mut self.edge_touched, true),
        ] {
            flags.push(value);
        }
        self.turns.push(None);
        slot
    }

    /// Move one end of an edge to another vertex.
    pub(super) fn end_at(&mut self, edge: EdgeIx, end: usize, vertex: VertexIx) {
        if let EdgeSpan::Bounded { vertices, .. } = &mut self.brep.edges[edge.0].span {
            vertices[end] = vertex;
            self.edge_touched[edge.0] = true;
        }
    }

    /// Put edges into a face's loop just before one it uses.
    pub(super) fn insert_before(
        &mut self,
        face: FaceIx,
        next: EdgeUse,
        path: Vec<EdgeUse>,
    ) -> Result<(), Tangled> {
        let (f, l, at) = self.find(next.edge, next.sense).ok_or(Tangled)?;
        if f != face.0 {
            return Err(Tangled);
        }
        let uses = &mut self.brep.faces[f].loops[l].uses;
        uses.splice(at..at, path);
        Ok(())
    }

    /// Bring back a removed ring as the edge between two other faces, the
    /// first of which uses it the way `u` did.
    pub(super) fn ring(&mut self, u: EdgeUse, faces: [FaceIx; 2]) {
        self.edges[u.edge.0] = true;
        self.fresh[u.edge.0] = true;
        self.edge_touched[u.edge.0] = true;
        self.turns[u.edge.0] = None;
        self.brep.edges[u.edge.0].sources.clear();
        for (face, sense) in faces.into_iter().zip([u.sense, opposite(u.sense)]) {
            let edge = u.edge;
            let uses = vec![EdgeUse { edge, sense }];
            self.brep.faces[face.0].loops.push(BrepLoop { uses });
        }
    }

    /// Make two faces on one carrier one.
    pub(super) fn absorb(&mut self, kept: FaceIx, other: FaceIx) {
        let moved = core::mem::take(&mut self.brep.faces[other.0].loops);
        let sources = core::mem::take(&mut self.brep.faces[other.0].sources);
        self.faces[other.0] = false;
        let kept = &mut self.brep.faces[kept.0];
        kept.loops.extend(moved);
        for source in sources {
            if !kept.sources.contains(&source) {
                kept.sources.push(source);
            }
        }
    }

    /// [`Weave::tidy`] where no face may be lost: one left without boundary
    /// is whole on a closed carrier and an error on another.
    pub(super) fn tidied(&mut self) -> Result<(), Tangled> {
        self.drop_faces(&[], &[])?;
        self.tidy()
    }

    /// Remove an edge between `faces` whose ends lie on one third face, and
    /// join what it kept apart: the two edges of the third face with one of
    /// `faces`, and the two with the other. Each end carries three edges.
    pub(super) fn pinch(&mut self, edge: EdgeIx, faces: [FaceIx; 2]) -> Result<(), Tangled> {
        let EdgeSpan::Bounded {
            vertices: [x, y], ..
        } = self.brep.edges[edge.0].span
        else {
            return Err(Tangled);
        };
        if x == y || self.degree(x) != 3 || self.degree(y) != 3 {
            return Err(Tangled);
        }
        self.unlink(edge);
        // `x` takes the edges of the first face, `y` those of the second.
        let users = self.users();
        for (e, record) in self.brep.edges.iter_mut().enumerate() {
            let EdgeSpan::Bounded { vertices, .. } = &mut record.span else {
                continue;
            };
            if !self.edges[e] || !vertices.iter().any(|v| *v == x || *v == y) {
                continue;
            }
            let to = match faces.map(|f| users[e].contains(&f)) {
                [true, false] => x,
                [false, true] => y,
                _ => return Err(Tangled),
            };
            for v in vertices.iter_mut().filter(|v| **v == x || **v == y) {
                *v = to;
            }
            self.edge_touched[e] = true;
        }
        self.vertex_touched[x.0] = true;
        self.vertex_touched[y.0] = true;
        self.part()?;
        self.tidy()
    }

    /// Part loops that no longer run from vertex to vertex: an edge that
    /// kept two stretches of a boundary together is gone, and each closes on
    /// itself.
    fn part(&mut self) -> Result<(), Tangled> {
        for f in 0..self.brep.faces.len() {
            if !self.faces[f] {
                continue;
            }
            let mut loops = Vec::new();
            for boundary in &self.brep.faces[f].loops {
                let uses = &boundary.uses;
                let joined =
                    |a: EdgeUse, b: EdgeUse| match (ends(&self.brep, a), ends(&self.brep, b)) {
                        (Some(a), Some(b)) => a[1] == b[0],
                        _ => true,
                    };
                let count = uses.len();
                let breaks: Vec<usize> = (0..count)
                    .filter(|&i| !joined(uses[(i + count - 1) % count], uses[i]))
                    .collect();
                if breaks.is_empty() {
                    loops.push(boundary.clone());
                }
                for (k, &from) in breaks.iter().enumerate() {
                    let to = breaks[(k + 1) % breaks.len()];
                    let length = (to + count - from - 1) % count + 1;
                    let part: Vec<EdgeUse> =
                        (0..length).map(|i| uses[(from + i) % count]).collect();
                    if !joined(part[length - 1], part[0]) {
                        return Err(Tangled);
                    }
                    loops.push(BrepLoop { uses: part });
                }
            }
            self.brep.faces[f].loops = loops;
        }
        Ok(())
    }

    /// Delete an edge whose two faces lie on one carrier: the faces become
    /// one, or the loops of one face are joined or split along it.
    pub(super) fn fuse(&mut self, edge: EdgeIx) -> Result<(), Tangled> {
        let mut pending = vec![edge];
        while let Some(edge) = pending.pop() {
            let (Some(p), Some(q)) = (
                self.find(edge, Sense::Forward),
                self.find(edge, Sense::Reversed),
            ) else {
                return Err(Tangled);
            };
            if let EdgeSpan::Bounded { vertices, .. } = self.brep.edges[edge.0].span {
                for v in vertices {
                    self.vertex_touched[v.0] = true;
                }
            }
            self.edited = true;
            self.edges[edge.0] = false;
            // A loop from just after position `at` round to just before it.
            let open = |uses: &[EdgeUse], at: usize| -> Vec<EdgeUse> {
                uses[at + 1..].iter().chain(&uses[..at]).copied().collect()
            };
            let mut made = Vec::new();
            if (p.0, p.1) == (q.0, q.1) {
                let mut uses = open(&self.brep.faces[p.0].loops[p.1].uses, p.2);
                let twin = uses.iter().position(|u| u.edge == edge).ok_or(Tangled)?;
                let tail = uses.split_off(twin + 1);
                uses.pop();
                made.extend([uses, tail]);
                self.brep.faces[p.0].loops.remove(p.1);
            } else {
                let mut uses = open(&self.brep.faces[p.0].loops[p.1].uses, p.2);
                uses.extend(open(&self.brep.faces[q.0].loops[q.1].uses, q.2));
                made.push(uses);
                if p.0 == q.0 {
                    let (first, second) = (p.1.max(q.1), p.1.min(q.1));
                    self.brep.faces[p.0].loops.remove(first);
                    self.brep.faces[p.0].loops.remove(second);
                } else {
                    self.brep.faces[p.0].loops.remove(p.1);
                    self.brep.faces[q.0].loops.remove(q.1);
                    let moved = core::mem::take(&mut self.brep.faces[q.0].loops);
                    let sources = core::mem::take(&mut self.brep.faces[q.0].sources);
                    self.faces[q.0] = false;
                    let kept = &mut self.brep.faces[p.0];
                    kept.loops.extend(moved);
                    for source in sources {
                        if !kept.sources.contains(&source) {
                            kept.sources.push(source);
                        }
                    }
                    // Other edges between the two are now inside one face.
                    let uses = || self.brep.faces[p.0].loops.iter().flat_map(|l| &l.uses);
                    let inner = uses()
                        .filter(|u| u.sense == Sense::Forward)
                        .map(|u| u.edge)
                        .filter(|&e| uses().any(|u| u.edge == e && u.sense == Sense::Reversed));
                    pending.extend(inner);
                    pending.sort();
                    pending.dedup();
                }
            }
            let loops = &mut self.brep.faces[p.0].loops;
            loops.extend(
                made.into_iter()
                    .filter(|uses| !uses.is_empty())
                    .map(|uses| BrepLoop { uses }),
            );
            pending.retain(|&e| self.edges[e.0]);
        }
        Ok(())
    }

    /// Remove the faces of `gone`, whose shrinking edges have already been
    /// contracted to the vertices in `poles`, and close what they leave.
    ///
    /// Faces of `gone` still sharing an edge form one region. Each boundary
    /// loop of a region must have shrunk to a sliver with two sides that
    /// meet at two poles; one side has one edge, and its face becomes the
    /// neighbour of every face along the other side. A region between two
    /// rings is such a sliver too. A region left without boundary leaves no
    /// trace.
    pub(super) fn retire(&mut self, gone: &[bool], poles: &[VertexIx]) -> Result<(), Tangled> {
        self.edited = true;
        let users = self.users();
        let inner = |e: EdgeIx| users[e.0].iter().all(|f| gone.get(f.0) == Some(&true));
        // Regions: faces of `gone` connected through edges between them.
        let mut region: Vec<usize> = (0..self.brep.faces.len()).collect();
        loop {
            let mut settled = true;
            for (index, live) in self.edges.iter().enumerate() {
                if !live || !inner(EdgeIx(index)) {
                    continue;
                }
                let [a, b] = users[index].map(|f| f.0);
                let low = region[a].min(region[b]);
                if region[a] != low || region[b] != low {
                    (region[a], region[b]) = (low, low);
                    settled = false;
                }
            }
            if settled {
                break;
            }
        }
        // Boundary loops, walked across the inner edges.
        let mut outlines: Vec<(usize, Vec<EdgeUse>)> = Vec::new();
        let mut seen: Vec<EdgeUse> = Vec::new();
        for f in (0..gone.len()).filter(|&f| gone[f] && self.faces[f]) {
            for boundary in &self.brep.faces[f].loops {
                for &first in &boundary.uses {
                    if inner(first.edge) || seen.contains(&first) {
                        continue;
                    }
                    let mut outline = Vec::new();
                    let mut at = first;
                    loop {
                        outline.push(at);
                        seen.push(at);
                        at = self.after(at)?;
                        let mut steps = 0;
                        while inner(at.edge) {
                            at = self.after(EdgeUse {
                                edge: at.edge,
                                sense: opposite(at.sense),
                            })?;
                            steps += 1;
                            if steps > 2 * self.edges.len() {
                                return Err(Tangled);
                            }
                        }
                        if at == first {
                            break;
                        }
                        if outline.len() > 2 * self.edges.len() {
                            return Err(Tangled);
                        }
                    }
                    outlines.push((region[f], outline));
                }
            }
        }
        for (index, users) in users.iter().enumerate() {
            if self.edges[index] && users.iter().all(|f| gone.get(f.0) == Some(&true)) {
                self.edges[index] = false;
            }
        }
        for (f, &gone) in gone.iter().enumerate() {
            if gone {
                self.faces[f] = false;
                self.brep.faces[f].loops.clear();
            }
        }
        let mut rings: Vec<(usize, EdgeUse)> = Vec::new();
        for (region, outline) in outlines {
            self.close(region, outline, poles, &mut rings)?;
        }
        while let Some((region, one)) = rings.pop() {
            let mates: Vec<usize> = (0..rings.len()).filter(|&i| rings[i].0 == region).collect();
            let [mate] = mates[..] else {
                return Err(Tangled);
            };
            let (_, other) = rings.remove(mate);
            // The lower slot is kept, whatever the order of discovery.
            let (keep, drop) = if one.edge < other.edge {
                (one, other)
            } else {
                (other, one)
            };
            self.zip(drop, vec![keep])?;
        }
        Ok(())
    }

    /// The use following `u` in its loop.
    pub(super) fn after(&self, u: EdgeUse) -> Result<EdgeUse, Tangled> {
        let (f, l, at) = self.find(u.edge, u.sense).ok_or(Tangled)?;
        let uses = &self.brep.faces[f].loops[l].uses;
        Ok(uses[(at + 1) % uses.len()])
    }

    /// Close one boundary loop of a removed region.
    fn close(
        &mut self,
        region: usize,
        mut outline: Vec<EdgeUse>,
        poles: &[VertexIx],
        rings: &mut Vec<(usize, EdgeUse)>,
    ) -> Result<(), Tangled> {
        // Where one face borders the region along two edges in a row, the
        // region is a slit into that face: its lips are one.
        while outline.len() > 2 {
            let n = outline.len();
            let twin = |u: EdgeUse| EdgeUse {
                edge: u.edge,
                sense: opposite(u.sense),
            };
            let slit = (0..n).find(|&i| {
                let (u, v) = (outline[i], outline[(i + 1) % n]);
                self.after(twin(v)) == Ok(twin(u))
            });
            let Some(i) = slit else { break };
            let (u, v) = (outline[i], outline[(i + 1) % n]);
            let (Some([a, _]), Some([_, b])) = (ends(&self.brep, u), ends(&self.brep, v)) else {
                return Err(Tangled);
            };
            self.unlink(u.edge);
            self.unlink(v.edge);
            self.merge(a, b);
            outline.retain(|w| *w != u && *w != v);
        }
        if let [only] = outline[..] {
            match self.brep.edges[only.edge.0].span {
                EdgeSpan::Ring => rings.push((region, only)),
                EdgeSpan::Bounded { vertices, .. } if vertices[0] == vertices[1] => {
                    self.contract(only.edge);
                }
                EdgeSpan::Bounded { .. } => return Err(Tangled),
            }
            return Ok(());
        }
        // The two sides: runs of uses between poles.
        let n = outline.len();
        let mut starts = Vec::new();
        for (i, &u) in outline.iter().enumerate() {
            let [from, _] = ends(&self.brep, u).ok_or(Tangled)?;
            if n == 2 || poles.contains(&from) {
                starts.push(i);
            }
        }
        let [a, b] = starts[..] else {
            return Err(Tangled);
        };
        let one: Vec<EdgeUse> = outline[a..b].to_vec();
        let two: Vec<EdgeUse> = outline[b..].iter().chain(&outline[..a]).copied().collect();
        match (&one[..], &two[..]) {
            (_, [single]) => self.zip(*single, one),
            ([single], _) => self.zip(*single, two),
            _ => Err(Tangled),
        }
    }

    /// Put the edges `side` of a removed sliver in the place of its other
    /// side, the single edge `single`: the face beyond `single` becomes the
    /// neighbour of the faces beyond `side`. Both are given as the uses the
    /// removed region made of them.
    fn zip(&mut self, single: EdgeUse, side: Vec<EdgeUse>) -> Result<(), Tangled> {
        let (f, l, at) = self
            .find(single.edge, opposite(single.sense))
            .ok_or(Tangled)?;
        self.edges[single.edge.0] = false;
        let uses = &mut self.brep.faces[f].loops[l].uses;
        uses.splice(at..=at, side.iter().copied());
        for u in side {
            if self.turns[u.edge.0] != self.turns[single.edge.0] {
                self.turns[u.edge.0] = None;
            }
            self.fresh[u.edge.0] = true;
            self.edge_touched[u.edge.0] = true;
            self.brep.edges[u.edge.0].sources.clear();
            if let Some(ends) = ends(&self.brep, u) {
                for v in ends {
                    self.vertex_touched[v.0] = true;
                }
            }
            let twin = self.find(u.edge, opposite(u.sense)).ok_or(Tangled)?;
            if twin.0 == f {
                self.fuse(u.edge)?;
            }
        }
        Ok(())
    }

    /// Replace `edge`, between two faces and ending on two others, by the
    /// edge between those others. Returns, for each of the four edges that
    /// ended on it, the edge and which end of it moved from which end
    /// (`0` start, `1` end of `edge`) — the start keeps the edges of the
    /// face on the reversed side.
    pub(super) fn flip(&mut self, edge: EdgeIx) -> Result<[Shortened; 4], Tangled> {
        let EdgeSpan::Bounded {
            vertices: [x, y], ..
        } = self.brep.edges[edge.0].span
        else {
            return Err(Tangled);
        };
        let forward = EdgeUse {
            edge,
            sense: Sense::Forward,
        };
        let backward = EdgeUse {
            edge,
            sense: Sense::Reversed,
        };
        // Around the edge: `f` uses it forward, `t` reversed.
        let from_y_f = self.after(forward)?;
        let from_x_t = self.after(backward)?;
        let to_x_f = self.before(forward)?;
        let to_y_t = self.before(backward)?;
        let valence = |v: VertexIx| {
            self.brep
                .edges
                .iter()
                .zip(&self.edges)
                .filter(|(_, live)| **live)
                .filter_map(|(e, _)| match e.span {
                    EdgeSpan::Bounded { vertices, .. } => Some(vertices),
                    EdgeSpan::Ring => None,
                })
                .flatten()
                .filter(|&w| w == v)
                .count()
        };
        if x == y || valence(x) != 3 || valence(y) != 3 {
            return Err(Tangled);
        }
        let four = [from_y_f, from_x_t, to_x_f, to_y_t].map(|u| u.edge);
        if (0..4).any(|i| four[i + 1..].contains(&four[i])) {
            return Err(Tangled);
        }
        let twin = |u: EdgeUse| EdgeUse {
            edge: u.edge,
            sense: opposite(u.sense),
        };
        self.unlink(edge);
        self.edges[edge.0] = true;
        // `x` now belongs to `t` and the end faces, `y` to `f`.
        let mut moved = [Shortened {
            edge,
            end: 0,
            was: 0,
        }; 4];
        for (slot, (u, at_start, was, new)) in [
            (from_y_f, true, y, y),
            (from_x_t, true, x, x),
            (to_x_f, false, x, y),
            (to_y_t, false, y, x),
        ]
        .into_iter()
        .enumerate()
        {
            let end = usize::from(at_start != (u.sense == Sense::Forward));
            if let EdgeSpan::Bounded { vertices, .. } = &mut self.brep.edges[u.edge.0].span {
                vertices[end] = new;
            }
            self.edge_touched[u.edge.0] = true;
            moved[slot] = Shortened {
                edge: u.edge,
                end,
                was: was.0,
            };
        }
        self.vertex_touched[x.0] = true;
        self.vertex_touched[y.0] = true;
        // At the start the end face comes in along the edge it shares with
        // one of `f`, `t` and leaves along the other.
        for (arrive, leave, sense) in [
            // End face at `x`: from `t` to `f` is from `x` to `y`.
            (twin(from_x_t), twin(to_x_f), Sense::Forward),
            // End face at `y`: from `f` to `t` is from `y` to `x`.
            (twin(from_y_f), twin(to_y_t), Sense::Reversed),
        ] {
            let (f, l, at) = self.find(arrive.edge, arrive.sense).ok_or(Tangled)?;
            let uses = &mut self.brep.faces[f].loops[l].uses;
            if uses[(at + 1) % uses.len()] != leave {
                return Err(Tangled);
            }
            uses.insert(at + 1, EdgeUse { edge, sense });
        }
        self.fresh[edge.0] = true;
        self.turns[edge.0] = None;
        self.flipped[edge.0] = true;
        self.edge_touched[edge.0] = true;
        self.brep.edges[edge.0].sources.clear();
        let users = self.users();
        if users[edge.0][0] == users[edge.0][1] {
            return Err(Tangled);
        }
        Ok(moved)
    }

    /// The use preceding `u` in its loop.
    pub(super) fn before(&self, u: EdgeUse) -> Result<EdgeUse, Tangled> {
        let (f, l, at) = self.find(u.edge, u.sense).ok_or(Tangled)?;
        let uses = &self.brep.faces[f].loops[l].uses;
        Ok(uses[(at + uses.len() - 1) % uses.len()])
    }

    /// Drop open faces left without boundary, and join the two edges of
    /// every changed vertex that no third face reaches any more. A closed
    /// carrier that lost its boundary could be either side of it: tangled.
    pub(super) fn tidy(&mut self) -> Result<(), Tangled> {
        for (f, face) in self.brep.faces.iter().enumerate() {
            if !self.faces[f] || !face.loops.is_empty() || self.boundless[f] {
                continue;
            }
            match self.brep.surfaces[face.surface.0] {
                BrepSurface::Sphere(_) | BrepSurface::Torus(_) => return Err(Tangled),
                _ => self.faces[f] = false,
            }
        }
        for v in 0..self.brep.vertices.len() {
            if !self.vertex_touched[v] {
                continue;
            }
            let mut incident = Vec::new();
            for (e, edge) in self.brep.edges.iter().enumerate() {
                if let EdgeSpan::Bounded { vertices, .. } = edge.span
                    && self.edges[e]
                {
                    incident.extend((0..2).filter(|&k| vertices[k].0 == v).map(|k| (e, k)));
                }
            }
            let [(one, end), (two, far)] = incident[..] else {
                continue;
            };
            if one == two {
                self.brep.edges[one].span = EdgeSpan::Ring;
                self.edge_touched[one] = true;
                continue;
            }
            let EdgeSpan::Bounded { vertices, .. } = self.brep.edges[two].span else {
                return Err(Tangled);
            };
            self.unlink(EdgeIx(two));
            let beyond = vertices[1 - far];
            let sources = self.brep.edges[two].sources.clone();
            let mut closed = false;
            if let EdgeSpan::Bounded { vertices, .. } = &mut self.brep.edges[one].span {
                vertices[end] = beyond;
                closed = vertices[0] == vertices[1];
            }
            if closed && self.degree(beyond) == 2 {
                self.brep.edges[one].span = EdgeSpan::Ring;
            }
            for source in sources {
                if !self.brep.edges[one].sources.contains(&source) {
                    self.brep.edges[one].sources.push(source);
                }
            }
            self.edge_touched[one] = true;
        }
        Ok(())
    }

    /// Number of live edge ends at a vertex.
    fn degree(&self, v: VertexIx) -> usize {
        let live = self.brep.edges.iter().zip(&self.edges);
        live.filter(|(_, live)| **live)
            .map(|(edge, _)| match edge.span {
                EdgeSpan::Bounded { vertices, .. } => vertices.iter().filter(|&&w| w == v).count(),
                EdgeSpan::Ring => 0,
            })
            .sum()
    }

    /// The form with solved geometry: dead entries dropped, the rest in
    /// order, and the solids rebuilt when faces vanished. `surfaces` holds
    /// one carrier per face, `spans` and `curves` one entry per edge and
    /// `vertices` one per vertex; entries of dead slots are ignored.
    pub(super) fn finish(
        &self,
        surfaces: &[BrepSurface],
        curves: &[BrepCurve],
        spans: &[EdgeSpan],
        vertices: &[BrepVertex],
    ) -> Result<Brep, Tangled> {
        let mut out = Brep::default();
        let mut used = vec![!self.edited; self.brep.vertices.len()];
        for (span, live) in spans.iter().zip(&self.edges) {
            if let (EdgeSpan::Bounded { vertices, .. }, true) = (span, *live) {
                for v in vertices {
                    used[v.0] = true;
                }
            }
        }
        let numbered = |live: &[bool]| -> Vec<usize> {
            let mut next = 0;
            live.iter()
                .map(|&live| {
                    next += usize::from(live);
                    next.wrapping_sub(1)
                })
                .collect()
        };
        let (vertex, edge, face) = (
            numbered(&used),
            numbered(&self.edges),
            numbered(&self.faces),
        );
        let kept = vertices.iter().zip(&used).filter(|(_, used)| **used);
        out.vertices = kept.map(|(vertex, _)| vertex.clone()).collect();
        for (index, old) in self.brep.edges.iter().enumerate() {
            if !self.edges[index] {
                continue;
            }
            out.curves.push(curves[index]);
            let span = match spans[index] {
                EdgeSpan::Ring => EdgeSpan::Ring,
                EdgeSpan::Bounded { range, vertices } => EdgeSpan::Bounded {
                    range,
                    vertices: vertices.map(|v| VertexIx(vertex[v.0])),
                },
            };
            out.edges.push(BrepEdge {
                curve: CurveIx(edge[index]),
                span,
                sources: old.sources.clone(),
            });
        }
        for (index, old) in self.brep.faces.iter().enumerate() {
            if !self.faces[index] {
                continue;
            }
            out.surfaces.push(surfaces[index]);
            let mut record = old.clone();
            record.surface = SurfaceIx(face[index]);
            for u in record.loops.iter_mut().flat_map(|l| &mut l.uses) {
                u.edge = EdgeIx(edge[u.edge.0]);
            }
            out.faces.push(record);
        }
        for solid in &self.brep.solids {
            self.solid(solid, &face, &mut out)?;
        }
        Ok(out)
    }

    /// Append what is left of one solid to `out`. Its shells are regrouped:
    /// removed faces may have cut one off another (a closed vent leaves a
    /// cavity, a vanished neck two solids).
    fn solid(&self, solid: &BrepSolid, face: &[usize], out: &mut Brep) -> Result<(), Tangled> {
        let live = |shell: &BrepShell| BrepShell {
            faces: shell
                .faces
                .iter()
                .filter(|f| self.faces[f.0])
                .map(|f| FaceIx(face[f.0]))
                .collect(),
        };
        if !self.edited {
            out.solids.push(BrepSolid {
                outer: live(&solid.outer),
                cavities: solid.cavities.iter().map(live).collect(),
            });
            return Ok(());
        }
        let shells: Vec<BrepShell> = core::iter::once(&solid.outer)
            .chain(&solid.cavities)
            .map(live)
            .collect();
        let solids = regroup(out, shells.iter().map(|s| &s.faces[..])).ok_or(Tangled)?;
        out.solids.extend(solids);
        Ok(())
    }
}

/// The solids bounded by the given sets of faces of `brep`: each connected
/// piece of positive volume bounds one from outside, each of negative
/// volume a cavity. `None` when there is no solid, when cavities would have
/// to be shared out among several, or when a piece cannot be measured.
pub(crate) fn regroup<'a>(
    brep: &Brep,
    shells: impl Iterator<Item = &'a [FaceIx]>,
) -> Option<Vec<BrepSolid>> {
    let (mut outer, mut cavities) = (Vec::new(), Vec::new());
    for shell in shells {
        for part in pieces(brep, shell) {
            let volume = measure::shell_volume(brep, &part).ok()?;
            let shell = BrepShell { faces: part };
            if volume > 0.0 {
                outer.push(shell);
            } else {
                cavities.push(shell);
            }
        }
    }
    match (outer.len(), cavities.len()) {
        (1, _) => Some(vec![BrepSolid {
            outer: outer.remove(0),
            cavities,
        }]),
        (2.., 0) => Some(
            outer
                .into_iter()
                .map(|outer| BrepSolid {
                    outer,
                    cavities: Vec::new(),
                })
                .collect(),
        ),
        _ => None,
    }
}

/// An edge a flip shortened: which end of it moved, and the vertex that end
/// was on.
#[derive(Debug, Clone, Copy)]
pub(super) struct Shortened {
    pub(super) edge: EdgeIx,
    pub(super) end: usize,
    pub(super) was: usize,
}

/// The connected pieces of a set of faces, in face order.
fn pieces(brep: &Brep, faces: &[FaceIx]) -> Vec<Vec<FaceIx>> {
    let mut left: Vec<FaceIx> = faces.to_vec();
    left.sort();
    let mut out = Vec::new();
    while !left.is_empty() {
        let mut piece = vec![left.remove(0)];
        let mut at = 0;
        while at < piece.len() {
            let edges = |f: FaceIx| {
                let uses = brep.faces[f.0].loops.iter().flat_map(|l| &l.uses);
                uses.map(|u| u.edge).collect::<Vec<_>>()
            };
            let own = edges(piece[at]);
            let (near, far): (Vec<_>, Vec<_>) = left
                .into_iter()
                .partition(|&f| edges(f).iter().any(|e| own.contains(e)));
            piece.extend(near);
            left = far;
            at += 1;
        }
        piece.sort();
        out.push(piece);
    }
    out
}
