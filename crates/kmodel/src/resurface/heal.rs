//! Deleting faces: the neighbours grow until the gap is closed.
//!
//! [`delete_faces`] is a substitution in which no carrier changes and the
//! listed faces have vanished. Deleted faces that share edges form a
//! *region*; every region is healed by itself, each on the result of the
//! ones before. The solid's boundary around a region falls into *outlines*,
//! and the region is replaced in one of these ways:
//!
//! * **each outline by itself.** An outline that is a whole loop of one face
//!   is dropped: the face covers what the loop kept out (a hole, a pocket, a
//!   boss). An outline along several faces is closed by them (a blend, a
//!   notch in an edge; see [`super::gap`]).
//! * **over a hub.** Where that fails, one face with a whole loop at the
//!   region (the face a fillet chain runs around, the plate around a
//!   countersink) closes every other outline: single faces along a closed
//!   edge, or by becoming one with them when both lie on one carrier (a
//!   groove), several faces as one more of them. Where that fails too, all
//!   outlines are closed together (every edge of a solid blended).
//!
//! A region that heals in no such way is healed piece by piece, the rest of
//! it taking part as neighbours.
//!
//! What this builds is only a proposal for the topology. Its curves, points
//! and spans are solved from the carriers and certified like those of any
//! substitution, and the result passes the same gates; a proposal that
//! would lose one more face, turn an edge the wrong way round or take ground
//! from a neighbour along the region is dropped.
//! If two proposals pass and differ, the deletion is refused. The finished
//! solid is certified as embedded.

use kcore::tolerance::Tolerances;
use kgeom::curve::Line;
use kgeom::vec::Vec3;
use ktopo::entity::Sense;

use super::carrier::{curve_eval, project};
use super::gap::{Closing, Filler, Memo, NewEdge, Rim, Side, Stub, Work};
use super::vanish::{Attempt, Meeting, Settling};
use super::vertex::{Extent, reduced};
use super::weave::{Tangled, Weave, ends, opposite};
use super::{
    FaceChange, Hint, ResurfaceError, assemble, carrier, edge_params, face_changes, listed,
    model_scale, not_embedded, refuse_splines,
};
use crate::brep::{
    Brep, BrepCurve, BrepLoop, BrepSurface, EdgeIx, EdgeSpan, EdgeUse, FaceIx, VertexIx,
};
use crate::check::check_brep;
use crate::embed::Unfit;
use crate::measure;

/// Proposals solved and certified for one region.
const PROPOSALS: usize = 24;

/// Crossings, meeting curves and proposals solved for one deletion, however
/// many regions it has. The deletions of the tests that succeed take at most
/// 1,100; a unit takes up to some 2 ms on intersection curves.
pub(crate) const WORK: usize = 20_000;

/// Remove faces and close the gaps by extending their neighbours.
///
/// The carriers of all other faces stay. Refused when the neighbours do not
/// close the gap ([`ResurfaceError::GapNotClosed`]), when they do in more
/// than one way ([`ResurfaceError::GapAmbiguous`]), and when what they make
/// is not certified as a solid. Faces that come to lie on one carrier side
/// by side become one. Lineage is kept for the faces and edges that remain;
/// a moved vertex has no source.
pub fn delete_faces(brep: &Brep, faces: &[FaceIx]) -> Result<Brep, ResurfaceError> {
    delete_tracked(brep, faces, WORK).map(|(out, _)| out)
}

/// [`delete_faces`], with the face of the result each input face became
/// (`None` for a deleted face and one absorbed by another), spending at most
/// `work` (see [`WORK`]).
pub(crate) fn delete_tracked(
    brep: &Brep,
    faces: &[FaceIx],
    work: usize,
) -> Result<(Brep, Vec<Option<FaceIx>>), ResurfaceError> {
    check_brep(brep, Tolerances::default()).map_err(ResurfaceError::InvalidInput)?;
    let marks: Vec<(FaceIx, ())> = faces.iter().map(|&f| (f, ())).collect();
    let marked = listed(brep, &marks)?;
    if marked.iter().all(Option::is_some) {
        return Err(ResurfaceError::NothingLeft);
    }
    refuse_splines(brep)?;
    let mut out = brep.clone();
    let mut track: Vec<Option<FaceIx>> = (0..brep.faces.len()).map(|f| Some(FaceIx(f))).collect();
    let mut left: Vec<FaceIx> = faces.to_vec();
    left.sort();
    if !can_enclose(brep, &marked) {
        return Err(ResurfaceError::GapNotClosed { face: left[0] });
    }
    let work = &Work::new(work);
    while !left.is_empty() {
        // A region that does not heal may do so once another is gone, or
        // piece by piece.
        let whole = regions_of(&left, |f| edges_of(&out, &track, f));
        let parts = whole.iter().flat_map(|region| pieces(&out, &track, region));
        let parts: Vec<Vec<FaceIx>> = parts.collect();
        let (mut first, count) = (None, left.len());
        for (index, part) in whole.iter().chain(&parts).enumerate() {
            if index == whole.len() && left.len() < count {
                break;
            }
            if !part.iter().all(|f| left.contains(f)) {
                continue;
            }
            let (next, moved) = match heal(&out, &track, part, work) {
                Ok(done) => done,
                Err(refusal) => {
                    first = first.or(Some(refusal));
                    continue;
                }
            };
            left.retain(|f| !part.contains(f));
            for at in &mut track {
                *at = at.and_then(|f| moved[f.0]);
            }
            if let Some(&face) = left.iter().find(|f| track[f.0].is_none()) {
                return Err(ResurfaceError::GapNotClosed { face });
            }
            out = next;
        }
        if left.len() == count {
            let face = left[0];
            if work.exhausted() {
                return Err(ResurfaceError::SearchExhausted { face });
            }
            return Err(first.unwrap_or(ResurfaceError::GapNotClosed { face }));
        }
    }
    crate::embed::certify(&out).map_err(|unfit| not_embedded(unfit, &track))?;
    Ok((out, track))
}

/// Whether the faces not marked may bound a solid by themselves. Planes
/// alone bound none if there are fewer than four: nothing is searched then.
fn can_enclose(brep: &Brep, marked: &[Option<()>]) -> bool {
    let kept = brep.faces.iter().zip(marked).filter(|(_, m)| m.is_none());
    let mut planes = 0;
    for (face, _) in kept {
        match brep.surfaces[face.surface.0] {
            BrepSurface::Plane(_) => planes += 1,
            _ => return true,
        }
    }
    planes >= 4
}

/// The edges of a deleted face in the current form.
fn edges_of(brep: &Brep, track: &[Option<FaceIx>], face: FaceIx) -> Vec<EdgeIx> {
    let loops = track[face.0].map(|f| &brep.faces[f.0].loops);
    let uses = loops.into_iter().flatten().flat_map(|l| &l.uses);
    uses.map(|u| u.edge).collect()
}

/// The listed faces of a form, by connected region.
pub(super) fn regions(brep: &Brep, faces: &[FaceIx]) -> Vec<Vec<FaceIx>> {
    regions_of(faces, |f| {
        let uses = brep.faces[f.0].loops.iter().flat_map(|l| &l.uses);
        uses.map(|u| u.edge).collect()
    })
}

/// The faces `left`, by region; `edges` gives those of a face.
fn regions_of(left: &[FaceIx], edges: impl Fn(FaceIx) -> Vec<EdgeIx>) -> Vec<Vec<FaceIx>> {
    let mut rest = left.to_vec();
    let mut out = Vec::new();
    while !rest.is_empty() {
        let mut region = vec![rest.remove(0)];
        let mut at = 0;
        while at < region.len() {
            let own = edges(region[at]);
            let (near, far): (Vec<_>, Vec<_>) = rest
                .into_iter()
                .partition(|&f| edges(f).iter().any(|e| own.contains(e)));
            region.extend(near);
            rest = far;
            at += 1;
        }
        out.push(region);
    }
    out
}

/// Parts of a region to heal first, with the rest of it still in place:
/// each face alone, then each face with its neighbours in the region.
fn pieces(brep: &Brep, track: &[Option<FaceIx>], region: &[FaceIx]) -> Vec<Vec<FaceIx>> {
    let alone = region.iter().map(|&f| vec![f]);
    let star = |&f: &FaceIx| {
        let own = edges_of(brep, track, f);
        let near = |g: &FaceIx| edges_of(brep, track, *g).iter().any(|e| own.contains(e));
        let others = region.iter().copied().filter(|&g| g != f && near(&g));
        core::iter::once(f).chain(others).collect::<Vec<_>>()
    };
    let whole = |piece: &Vec<FaceIx>| piece.len() == region.len();
    let all = alone.chain(region.iter().map(star));
    all.filter(|piece| !whole(piece)).collect()
}

/// One stretch of the solid's boundary around a region.
enum Outline {
    /// A whole loop of one face: the region's uses of its edges.
    Loop(FaceIx, Vec<EdgeUse>),
    /// Several faces: per side its face, the region's uses of its edges
    /// (none for a face that only touches the region in a vertex), and the
    /// use its face makes of the stub before it; and the stubs, each after
    /// its side.
    Sides(Vec<(FaceIx, Vec<EdgeUse>, EdgeUse)>, Vec<Stub>),
}

/// The face of a side, and the use of its stub its new edges come before.
type Seam = (FaceIx, Option<EdgeUse>);

/// How the outlines of a region are closed.
#[derive(Debug, Clone, Copy)]
enum Plan {
    /// Each by itself.
    Apart,
    /// Each by the one face of the given outline.
    Hub(usize),
    /// All together.
    Joined,
}

fn twin(u: EdgeUse) -> EdgeUse {
    EdgeUse {
        edge: u.edge,
        sense: opposite(u.sense),
    }
}

struct Healing<'a> {
    source: &'a Brep,
    gone: Vec<bool>,
    changes: Vec<FaceChange>,
    scale: f64,
    /// The outlines' and the region's own edges.
    edges: Vec<EdgeIx>,
    work: &'a Work,
    memo: Memo,
}

/// Heal one region, given by input faces; returns the new form and the face
/// of it each current face became.
fn heal(
    brep: &Brep,
    track: &[Option<FaceIx>],
    region: &[FaceIx],
    work: &Work,
) -> Result<(Brep, Vec<Option<FaceIx>>), ResurfaceError> {
    let mut gone = vec![false; brep.faces.len()];
    for face in region.iter().filter_map(|f| track[f.0]) {
        gone[face.0] = true;
    }
    let named = |refusal: ResurfaceError| -> ResurfaceError {
        // Refusals name input faces; edges and vertices of a proposal mean
        // nothing to the caller.
        let input = |f: FaceIx| FaceIx(track.iter().position(|t| *t == Some(f)).unwrap_or(f.0));
        match refusal {
            ResurfaceError::NotEmbedded { kind, faces, at } => ResurfaceError::NotEmbedded {
                kind,
                faces: faces.map(input),
                at,
            },
            ResurfaceError::EmbeddingUndecided { what, faces, near } => {
                ResurfaceError::EmbeddingUndecided {
                    what,
                    faces: faces.map(input),
                    near,
                }
            }
            ResurfaceError::AmbiguousGeometry { .. } => refusal,
            _ => ResurfaceError::GapNotClosed { face: region[0] },
        }
    };
    let changes = face_changes(brep, &vec![None; brep.faces.len()], None);
    let extents = changes.iter().map(|c| carrier::surface_extent(&c.new));
    let scale = extents.fold(model_scale(brep), f64::max);
    let mut healing = Healing {
        source: brep,
        gone,
        changes,
        scale,
        edges: Vec::new(),
        work,
        memo: Memo::default(),
    };
    let weave = Weave::of(brep);
    let outlines = healing.outlines(&weave).map_err(|_| Tangled);
    let Ok(outlines) = outlines else {
        return Err(ResurfaceError::GapNotClosed { face: region[0] });
    };
    let mut found: Vec<(Brep, Vec<Option<FaceIx>>)> = Vec::new();
    let mut first = None;
    let mut budget = PROPOSALS;
    let hubs = (0..outlines.len()).filter(|&i| matches!(outlines[i], Outline::Loop(..)));
    let mut plans = vec![Plan::Apart];
    if outlines.len() > 1 {
        plans.extend(hubs.map(Plan::Hub));
        plans.push(Plan::Joined);
    }
    for plan in plans {
        let mut sizes: Vec<[f64; 2]> = Vec::new();
        let mut solved: Vec<Vec<usize>> = Vec::new();
        for (drawing, proposal) in healing.proposals(&weave, &outlines, plan) {
            if budget == 0 || !work.spend() {
                break;
            }
            if solved.contains(&drawing) {
                continue;
            }
            budget -= 1;
            let made = healing.solved(proposal);
            if made.is_ok() {
                solved.push(drawing);
            }
            match made {
                Ok(done) => {
                    let size = [measure::volume(&done.0), measure::area(&done.0)];
                    let size = size.map(|x| x.unwrap_or(f64::NAN));
                    let mut known = found.iter().zip(&sizes);
                    if !known.any(|(k, s)| same((&k.0, s), (&done.0, &size))) {
                        found.push(done);
                        sizes.push(size);
                    }
                }
                Err(refusal) => first = first.or(Some(refusal)),
            }
        }
        // A proposal that is all but certified is left to the gate on the
        // finished solid, unless there are others.
        let alone = found.len() == 1;
        found.retain(|(out, track)| match crate::embed::certify(out) {
            Ok(()) => true,
            Err(Unfit::Undecided { .. }) if alone => true,
            Err(unfit) => {
                first = first.take().or(Some(not_embedded(unfit, track)));
                false
            }
        });
        if !found.is_empty() {
            break;
        }
    }
    let mut found = found.into_iter();
    match (found.next(), found.next()) {
        (Some(_), Some(_)) => Err(ResurfaceError::GapAmbiguous { face: region[0] }),
        (Some(done), None) => Ok(done),
        (None, _) => Err(match first {
            // A neighbour that lost its outline and got no other.
            None
            | Some(ResurfaceError::NotEmbedded {
                kind: crate::embed::ViolationKind::LoopLayout,
                ..
            }) => ResurfaceError::GapNotClosed { face: region[0] },
            Some(refusal) => named(refusal),
        }),
    }
}

/// Whether two healed forms, with their volumes and areas, are one solid.
fn same((a, p): (&Brep, &[f64; 2]), (b, q): (&Brep, &[f64; 2])) -> bool {
    let near = |x: f64, y: f64| (x - y).abs() <= 1e-9 * x.abs().max(y.abs());
    a.faces.len() == b.faces.len()
        && a.edges.len() == b.edges.len()
        && a.vertices.len() == b.vertices.len()
        && near(p[0], q[0])
        && near(p[1], q[1])
}

impl Healing<'_> {
    fn is_gone(&self, face: usize) -> bool {
        self.gone[face]
    }

    /// Walk the boundary of the region.
    fn outlines(&mut self, weave: &Weave) -> Result<Vec<Outline>, Tangled> {
        let users = weave.users();
        let inner = |e: EdgeIx| users[e.0].iter().all(|f| self.gone[f.0]);
        let mut edges = Vec::new();
        let mut out = Vec::new();
        let mut seen: Vec<EdgeUse> = Vec::new();
        let mut touched: Vec<VertexIx> = Vec::new();
        let limit = 2 * users.len() + 2;
        for f in (0..self.gone.len()).filter(|&f| self.gone[f]) {
            let uses = weave.brep.faces[f].loops.iter().flat_map(|l| &l.uses);
            for &first in uses {
                edges.push(first.edge);
                if inner(first.edge) || seen.contains(&first) {
                    continue;
                }
                let mut walk = Vec::new();
                let mut at = first;
                loop {
                    walk.push(at);
                    seen.push(at);
                    at = weave.after(at)?;
                    let mut steps = 0;
                    while inner(at.edge) {
                        at = weave.after(twin(at))?;
                        steps += 1;
                        if steps > limit {
                            return Err(Tangled);
                        }
                    }
                    if at == first {
                        break;
                    }
                    if walk.len() > limit {
                        return Err(Tangled);
                    }
                }
                out.push(self.outline(weave, &walk, &mut touched)?);
            }
        }
        edges.sort();
        edges.dedup();
        self.edges = edges;
        Ok(out)
    }

    /// The sides and stubs along one walk around the region.
    fn outline(
        &self,
        weave: &Weave,
        walk: &[EdgeUse],
        touched: &mut Vec<VertexIx>,
    ) -> Result<Outline, Tangled> {
        let brep = &weave.brep;
        let face_of = |u: EdgeUse| weave.find(u.edge, u.sense).map(|at| FaceIx(at.0));
        let n = walk.len();
        // Per walked edge, the faces and stubs at the vertex after it.
        let mut fans: Vec<Vec<(EdgeUse, FaceIx)>> = Vec::with_capacity(n);
        for (i, &u) in walk.iter().enumerate() {
            let mut fan = Vec::new();
            if let Some([_, v]) = ends(brep, u) {
                if touched.contains(&v) {
                    // The region touches itself here.
                    return Err(Tangled);
                }
                touched.push(v);
                let next = twin(walk[(i + 1) % n]);
                let mut at = twin(u);
                loop {
                    // The edge by which the face beyond arrives at `v`.
                    let arrives = weave.before(at)?;
                    if arrives == next {
                        break;
                    }
                    at = twin(arrives);
                    let beyond = face_of(at).ok_or(Tangled)?;
                    if self.is_gone(beyond.0) || fan.len() > brep.edges.len() {
                        return Err(Tangled);
                    }
                    fan.push((arrives, beyond));
                }
            }
            fans.push(fan);
        }
        let own = |i: usize| face_of(twin(walk[i])).ok_or(Tangled);
        let Some(start) = fans.iter().position(|fan| !fan.is_empty()) else {
            return Ok(Outline::Loop(own(0)?, walk.to_vec()));
        };
        // From just after the first fan, side by side.
        let mut sides: Vec<(FaceIx, Vec<EdgeUse>, EdgeUse)> = Vec::new();
        let mut stubs = Vec::new();
        let last = fans[start].last().ok_or(Tangled)?.0;
        let mut open = (own((start + 1) % n)?, Vec::new(), twin(last));
        for k in 1..=n {
            let i = (start + k) % n;
            open.1.push(walk[i]);
            for &(arrives, beyond) in &fans[i] {
                let curve = brep.curves[arrives.edge.0];
                let end = usize::from(arrives.sense == Sense::Forward);
                let EdgeSpan::Bounded { vertices, .. } = brep.edges[arrives.edge.0].span else {
                    return Err(Tangled);
                };
                stubs.push(Stub {
                    faces: [open.0, beyond],
                    end: super::gap::End::Old(arrives.edge, end),
                    curve: Some(curve),
                    from: brep.vertices[vertices[end].0].point,
                    toward: None,
                    beside: None,
                });
                sides.push(core::mem::replace(
                    &mut open,
                    (beyond, Vec::new(), twin(arrives)),
                ));
            }
        }
        // What was opened last is the side the walk began with.
        if sides.first().is_none_or(|s| s.0 != open.0) {
            return Err(Tangled);
        }
        Ok(Outline::Sides(sides, stubs))
    }

    /// The middle of an edge.
    fn middle(&self, edge: EdgeIx) -> Vec3 {
        let record = &self.source.edges[edge.0];
        let curve = &self.source.curves[record.curve.0];
        curve_eval(curve, edge_params(curve, record)[1]).0
    }

    /// A side of a gap along the given edges.
    fn side(&self, face: FaceIx, uses: &[EdgeUse]) -> Side {
        Side::new(face, uses.iter().map(|u| self.middle(u.edge)).collect())
    }

    /// The outlines as the search wants them, and where each of its sides
    /// goes: before a use of its face, or, for an island, into a new loop.
    fn fronts(&self, outlines: &[&Outline]) -> (Vec<Rim>, Vec<Seam>) {
        let mut fronts = Vec::new();
        let mut seams = Vec::new();
        for outline in outlines {
            match outline {
                Outline::Loop(face, uses) => {
                    fronts.push((vec![self.side(*face, uses)], Vec::new()));
                    seams.push((*face, None));
                }
                Outline::Sides(sides, stubs) => {
                    let along = sides.iter().map(|s| self.side(s.0, &s.1));
                    fronts.push((along.collect(), stubs.clone()));
                    seams.extend(sides.iter().map(|s| (s.0, Some(s.2))));
                }
            }
        }
        (fronts, seams)
    }

    /// Islands that border the same deleted face, and a point of the first
    /// there.
    fn seeds(&self, weave: &Weave, outlines: &[&Outline]) -> Vec<([usize; 2], Vec3)> {
        let beside = |outline: &Outline| -> Vec<(usize, EdgeUse)> {
            let Outline::Loop(_, uses) = outline else {
                return Vec::new();
            };
            let of = |u: &EdgeUse| weave.find(u.edge, u.sense).map(|at| (at.0, *u));
            uses.iter().filter_map(of).collect()
        };
        let beside: Vec<Vec<(usize, EdgeUse)>> = outlines.iter().map(|o| beside(o)).collect();
        let mut seeds = Vec::new();
        for (a, own) in beside.iter().enumerate() {
            for (b, others) in beside.iter().enumerate().skip(a + 1) {
                for (face, u) in own {
                    if others.iter().any(|(g, _)| g == face) {
                        seeds.push(([a, b], self.middle(u.edge)));
                    }
                }
            }
        }
        seeds
    }

    /// The topologies to try. Those with the same numbers draw the same
    /// edges.
    fn proposals(
        &self,
        weave: &Weave,
        outlines: &[Outline],
        plan: Plan,
    ) -> Vec<(Vec<usize>, Weave)> {
        let mut base = weave.clone();
        base.remove(&self.gone, &self.edges);
        let mut open = vec![(Vec::new(), base)];
        let hub = match plan {
            Plan::Hub(h) => Some((h, &outlines[h])),
            _ => None,
        };
        let mut gaps: Vec<Vec<&Outline>> = Vec::new();
        for (index, outline) in outlines.iter().enumerate() {
            match (outline, hub) {
                _ if matches!(plan, Plan::Joined) => match gaps.first_mut() {
                    Some(gap) => gap.push(outline),
                    None => gaps.push(vec![outline]),
                },
                (_, Some((h, _))) if h == index => {}
                (Outline::Loop(face, uses), Some((_, Outline::Loop(cap, _)))) => {
                    self.cover(&mut open, *cap, *face, uses);
                }
                (Outline::Loop(..), _) => {}
                (_, Some((_, cap))) => gaps.push(vec![outline, cap]),
                (_, None) => gaps.push(vec![outline]),
            }
        }
        for mut gap in gaps {
            // Joined to islands, not from them.
            gap.sort_by_key(|o| matches!(o, Outline::Loop(..)));
            let known = (self.work, &self.memo);
            let mut filler = Filler::new(&self.changes, self.scale, self.edges[0], known);
            let (fronts, seams) = self.fronts(&gap);
            filler.run(fronts, &self.seeds(weave, &gap));
            let mut next = Vec::new();
            let slack = 1e-9 * self.scale;
            for (drawing, weave) in &open {
                for closing in &filler.found {
                    let mut others = filler.found.iter();
                    let first = others.position(|c| closing.alike(c, slack));
                    let mut weave = weave.clone();
                    if self.apply(&mut weave, &seams, closing).is_ok() {
                        let mut drawing = drawing.clone();
                        drawing.extend(first);
                        next.push((drawing, weave));
                    }
                }
            }
            open = next;
        }
        open.retain_mut(|(_, weave)| weave.tidied().is_ok());
        open
    }

    /// Close an outline along `face` alone by the face `cap`: along a ring,
    /// or by making the two one.
    fn cover(
        &self,
        open: &mut Vec<(Vec<usize>, Weave)>,
        cap: FaceIx,
        face: FaceIx,
        uses: &[EdgeUse],
    ) {
        let known = (self.work, &self.memo);
        let filler = Filler::new(&self.changes, self.scale, uses[0].edge, known);
        let joined = filler.coincide(face, cap, self.middle(uses[0].edge));
        let ring = match uses {
            [u] if self.source.edges[u.edge.0].span == EdgeSpan::Ring => Some(*u),
            _ => None,
        };
        open.retain_mut(|(_, weave)| match ring {
            _ if face == cap => true,
            _ if joined => {
                weave.absorb(cap, face);
                true
            }
            Some(u) => {
                weave.ring(u, [cap, face]);
                true
            }
            None => false,
        });
    }

    /// Put a closed gap into a weave the region was removed from.
    fn apply(&self, weave: &mut Weave, seams: &[Seam], closing: &Closing) -> Result<(), Tangled> {
        let points = closing.points.iter().map(|&p| weave.push_vertex(p));
        let points: Vec<VertexIx> = points.collect();
        let mut slots = Vec::new();
        for edge in &closing.edges {
            let (curve, range) = stretch(edge, &closing.points).ok_or(Tangled)?;
            let span = EdgeSpan::Bounded {
                range,
                vertices: edge.ends.map(|p| points[p]),
            };
            slots.push(weave.push_edge(curve, span));
        }
        for &(edge, end, point) in &closing.ends {
            weave.end_at(edge, end, points[point]);
        }
        for (side, (face, leaves)) in seams.iter().enumerate() {
            let sense = |forward| match forward {
                true => Sense::Forward,
                false => Sense::Reversed,
            };
            let path = closing.path(side).into_iter().map(|(e, forward)| EdgeUse {
                edge: slots[e],
                sense: sense(forward),
            });
            let uses: Vec<EdgeUse> = path.collect();
            match leaves {
                // A side's new edges end where the stub before it begins.
                Some(leaves) => weave.insert_before(*face, *leaves, uses)?,
                None => weave.brep.faces[face.0].loops.push(BrepLoop { uses }),
            }
        }
        Ok(())
    }

    /// The healed solid of one proposal, when it passes every gate but the
    /// embedding check.
    fn solved(&self, mut weave: Weave) -> Result<(Brep, Vec<Option<FaceIx>>), ResurfaceError> {
        let hint = Hint(None);
        let settling = Settling {
            changes: &self.changes,
            hint: &hint,
            scale: self.scale,
        };
        let refused = |edge: usize| ResurfaceError::EdgeReverses { edge: EdgeIx(edge) };
        let settled = loop {
            let attempt = settling.attempt(&weave)?;
            // Faces side by side on one carrier become one.
            let joined = |m: &Option<Meeting>| matches!(m, Some(Meeting::Coincide));
            if let Some(edge) = attempt.meetings.iter().position(joined) {
                weave.fuse(EdgeIx(edge)).map_err(|_| refused(edge))?;
                weave.tidied().map_err(|_| refused(edge))?;
                continue;
            }
            let Some(obstacle) = attempt.obstacle() else {
                break settling.settled(weave, attempt, None)?;
            };
            // More than three faces may meet in one point: edges between
            // two of them have no length.
            let Some(edge) = pointlike(&attempt) else {
                return Err(obstacle);
            };
            weave.contract(EdgeIx(edge));
            weave.tidied().map_err(|_| obstacle)?;
        };
        let mut live = 0;
        let track = settled.weave.faces.iter().map(|&kept| {
            live += usize::from(kept);
            kept.then(|| FaceIx(live - 1))
        });
        let track: Vec<Option<FaceIx>> = track.collect();
        let out = assemble(self.source, &self.changes, &settled, self.scale)?;
        if let Some(face) = self.shrunk(&out, &track) {
            return Err(ResurfaceError::FaceInverted { face });
        }
        Ok((out, track))
    }

    /// A face around the region that does not reach over its old boundary
    /// there. The same carriers may bound another solid, in which some faces
    /// lie elsewhere (four lines bound a convex and a reflex quadrilateral);
    /// it is no extension of this one.
    fn shrunk(&self, out: &Brep, track: &[Option<FaceIx>]) -> Option<FaceIx> {
        let area = |b: &Brep, f: FaceIx| measure::face_terms(b, f.0).map(|t| t.area);
        let slack = 1e-9 * self.scale * self.scale;
        let faces = (0..track.len()).filter(|&f| !self.gone[f]).map(FaceIx);
        for face in faces {
            let Some(now) = track[face.0] else { continue };
            let uses = self.source.faces[face.0].loops.iter().flat_map(|l| &l.uses);
            let along: Vec<EdgeUse> = uses
                .filter(|u| self.edges.binary_search(&u.edge).is_ok())
                .copied()
                .collect();
            if along.is_empty() {
                continue;
            }
            let smaller = match (area(self.source, face), area(out, now)) {
                (Ok(old), Ok(new)) => new < old - slack,
                _ => true,
            };
            let left = |u: &EdgeUse| super::winding(out, now, self.middle(u.edge)) == Some(0.0);
            if smaller || along.iter().any(left) {
                return Some(face);
            }
        }
        None
    }
}

/// The first edge without length, when that is the only kind of obstacle.
fn pointlike(attempt: &Attempt) -> Option<usize> {
    let refused = |m: &Option<Meeting>| matches!(m, Some(Meeting::Refused(_) | Meeting::Closed));
    let unplaced = attempt.vertices.iter().any(|v| matches!(v, Some(Err(_))));
    let turned = |x: &Option<Extent>| *x == Some(Extent::Reversed);
    if attempt.meetings.iter().any(refused) || unplaced || attempt.extents.iter().any(turned) {
        return None;
    }
    let zero = |x: &Option<Extent>| *x == Some(Extent::Zero);
    attempt.extents.iter().position(zero)
}

/// The curve of a new edge, running from its first point to its second, and
/// its range: of two arcs the one that passes the guide.
fn stretch(edge: &NewEdge, points: &[Vec3]) -> Option<(BrepCurve, (f64, f64))> {
    let [p, q] = edge.ends.map(|i| points[i]);
    let Some(curve) = edge.curve else {
        // Between faces on one carrier: about to go.
        let line = Line::new(p, Vec3::new(0.0, 0.0, 1.0)).ok()?;
        return Some((BrepCurve::Line(line), (0.0, 1.0)));
    };
    let at = |c: &BrepCurve| [p, edge.guide.unwrap_or((p + q) * 0.5), q].map(|x| project(c, x));
    let turned = |c: BrepCurve| {
        let back = -curve_eval(&c, at(&c)[0]).1;
        super::orient(EdgeIx(0), c, back, p).ok()
    };
    let [t0, middle, t1] = at(&curve);
    if p.dist(q) <= 1e-9 {
        return Some((curve, (t0, t0)));
    }
    let Some(period) = curve.period() else {
        let curve = if t0 < t1 { curve } else { turned(curve)? };
        let [t0, _, t1] = at(&curve);
        return Some((curve, (t0, t1)));
    };
    let turn = |from: f64, to: f64| reduced(to - from, period);
    let curve = if turn(t0, middle) < turn(t0, t1) {
        curve
    } else {
        turned(curve)?
    };
    let [t0, _, t1] = at(&curve);
    Some((curve, (t0, t0 + turn(t0, t1))))
}
