//! Translation of neutral-form `sources` into assembler lineage declarations.
//!
//! * one source shared by no other entity: derived-from;
//! * one source shared by exactly two entities that the assembler sees in one
//!   call (faces) or one shell (bounded edges): an ordered binary split, the
//!   lower index being the first piece;
//! * one source shared otherwise: refused (left to the general tier) unless
//!   the sharers are ring edges, which derive each;
//! * two sources: a face merge, a ring-edge merge, or a bounded-edge
//!   two-source derivation;
//! * more than two sources: refused, because assembler lineage is binary;
//!   the general tier then lowers the form.
//!
//! Vertex lineage is recorded after certified assembly through the
//! assembly lineage seam.
//!
//! The general tier ([`general_events`]) records lineage faithfully instead,
//! through `Transaction::record_assembly_lineage`:
//!
//! * one source named by no other entity: derived-from;
//! * one source named alone by two or more entities (and in no
//!   multi-source list): one split whose pieces are those entities in index
//!   order, across bodies; ring edges never split (each derives instead);
//! * two or more distinct sources: a merge for faces and ring edges, and one
//!   derived-from per source for bounded edges, as in the certified tier;
//! * vertices: derived-from their source.
//!
//! Faces are recorded first, then edges, then vertices, each in index order.

use std::collections::{HashMap, HashSet};
use std::hash::Hash;

use ktopo::analytic_shell::{
    AnalyticEdgeSplitPiece, AnalyticFaceSplitPiece, AnalyticShellClosedEdge, AnalyticShellEdge,
    AnalyticShellFace,
};
use ktopo::entity::{EdgeId, EntityRef, FaceId};
use ktopo::transaction::LineageEvent;

use super::general::Handles;
use crate::brep::{Brep, EdgeIx, EdgeSpan, FaceIx};

#[derive(Debug, Clone, Copy, PartialEq)]
enum Lineage<T> {
    None,
    Source(T),
    Split(T, bool),
    Pair([T; 2]),
}

/// Lineage decision for every face and edge of one form.
pub(super) struct Plan {
    faces: Vec<Lineage<FaceId>>,
    edges: Vec<Lineage<EdgeId>>,
}

/// Per-entity decision. The maps below are lookup-only: each is filled in
/// index order and never iterated, so results do not depend on hashing.
fn decide<T: Copy + Eq + Hash>(
    sources: &[Vec<T>],
    may_split: impl Fn(usize, usize) -> bool,
    splittable: impl Fn(usize) -> bool,
) -> Result<Vec<Lineage<T>>, usize> {
    let mut single: HashMap<T, Vec<usize>> = HashMap::new();
    let mut merged: HashSet<T> = HashSet::new();
    for (index, list) in sources.iter().enumerate() {
        match list.as_slice() {
            [source] => single.entry(*source).or_default().push(index),
            [a, b] if a != b => {
                merged.insert(*a);
                merged.insert(*b);
            }
            _ => {}
        }
    }
    let mut out = Vec::with_capacity(sources.len());
    for (index, list) in sources.iter().enumerate() {
        let decision = match list.as_slice() {
            [] => Lineage::None,
            [a, b] if a == b => Lineage::Source(*a),
            [a, b] => Lineage::Pair([*a, *b]),
            [source] => match single.get(source).map(Vec::as_slice) {
                Some([first, second]) if !merged.contains(source) && may_split(*first, *second) => {
                    Lineage::Split(*source, index == *first)
                }
                // A split the assembler cannot express (more than two
                // pieces, or pieces in different calls) is left to the
                // general tier, which records it faithfully.
                Some(pieces)
                    if pieces.len() >= 2 && !merged.contains(source) && splittable(index) =>
                {
                    return Err(index);
                }
                _ => Lineage::Source(*source),
            },
            _ => return Err(index),
        };
        out.push(decision);
    }
    Ok(out)
}

/// Decide lineage; `owner[face]` is the face's (assembly call, component).
/// `None` when a list is longer than the certified assembler can express.
pub(super) fn plan(brep: &Brep, owner: &[(usize, usize)]) -> Option<Plan> {
    let face_sources: Vec<Vec<FaceId>> = brep.faces.iter().map(|f| f.sources.clone()).collect();
    let faces = decide(
        &face_sources,
        |a, b| owner.get(a).map(|o| o.0) == owner.get(b).map(|o| o.0),
        |_| true,
    )
    .ok()?;

    let mut edge_owner = vec![None; brep.edges.len()];
    for (face_index, face) in brep.faces.iter().enumerate() {
        for use_ in face.loops.iter().flat_map(|l| &l.uses) {
            if let Some(slot) = edge_owner.get_mut(use_.edge.0) {
                slot.get_or_insert(owner.get(face_index).copied());
            }
        }
    }
    let bounded = |index: usize| {
        brep.edges
            .get(index)
            .is_some_and(|edge| matches!(edge.span, EdgeSpan::Bounded { .. }))
    };
    let edge_sources: Vec<Vec<EdgeId>> = brep.edges.iter().map(|e| e.sources.clone()).collect();
    let edges = decide(
        &edge_sources,
        |a, b| bounded(a) && bounded(b) && edge_owner.get(a) == edge_owner.get(b),
        bounded,
    )
    .ok()?;
    Some(Plan { faces, edges })
}

impl Plan {
    pub(super) fn face(&self, face: FaceIx, declared: AnalyticShellFace) -> AnalyticShellFace {
        match self.faces.get(face.0).copied().unwrap_or(Lineage::None) {
            Lineage::None => declared,
            Lineage::Source(source) => declared.with_source(EntityRef::Face(source)),
            Lineage::Split(source, first) => declared.with_split_lineage(
                EntityRef::Face(source),
                if first {
                    AnalyticFaceSplitPiece::First
                } else {
                    AnalyticFaceSplitPiece::Second
                },
            ),
            Lineage::Pair(sources) => declared.with_merge_sources(sources.map(EntityRef::Face)),
        }
    }

    pub(super) fn edge(&self, edge: EdgeIx, declared: AnalyticShellEdge) -> AnalyticShellEdge {
        match self.edges.get(edge.0).copied().unwrap_or(Lineage::None) {
            Lineage::None => declared,
            Lineage::Source(source) => declared.with_source(EntityRef::Edge(source)),
            Lineage::Split(source, first) => declared.with_split_lineage(
                EntityRef::Edge(source),
                if first {
                    AnalyticEdgeSplitPiece::First
                } else {
                    AnalyticEdgeSplitPiece::Second
                },
            ),
            Lineage::Pair(sources) => declared.with_derived_sources(sources.map(EntityRef::Edge)),
        }
    }

    pub(super) fn closed_edge(
        &self,
        edge: EdgeIx,
        declared: AnalyticShellClosedEdge,
    ) -> AnalyticShellClosedEdge {
        match self.edges.get(edge.0).copied().unwrap_or(Lineage::None) {
            Lineage::None => declared,
            Lineage::Source(source) | Lineage::Split(source, _) => {
                declared.with_source(EntityRef::Edge(source))
            }
            Lineage::Pair(sources) => declared.with_merge_sources(sources.map(EntityRef::Edge)),
        }
    }
}

/// Order-preserving deduplication.
fn distinct<T: Copy + Eq>(list: &[T]) -> Vec<T> {
    let mut out: Vec<T> = Vec::with_capacity(list.len());
    for item in list {
        if !out.contains(item) {
            out.push(*item);
        }
    }
    out
}

/// Faithful events for one entity class. `results[i]` is the store entity
/// created for neutral entity `i`; `merges(i)` says whether a multi-source
/// entity is a merge (otherwise one derivation per source); `splits(i)`
/// whether it may be a split piece.
fn class_events<T: Copy + Eq + Hash>(
    sources: &[Vec<T>],
    results: &[Option<EntityRef>],
    wrap: fn(T) -> EntityRef,
    merges: impl Fn(usize) -> bool,
    splits: impl Fn(usize) -> bool,
    out: &mut Vec<LineageEvent>,
) {
    let lists: Vec<Vec<T>> = sources.iter().map(|list| distinct(list)).collect();
    let mut single: HashMap<T, Vec<usize>> = HashMap::new();
    let mut merged: HashSet<T> = HashSet::new();
    for (index, list) in lists.iter().enumerate() {
        match list.as_slice() {
            [source] => single.entry(*source).or_default().push(index),
            many => merged.extend(many.iter().copied()),
        }
    }
    for (index, list) in lists.iter().enumerate() {
        let Some(Some(result)) = results.get(index).copied() else {
            continue;
        };
        match list.as_slice() {
            [] => {}
            [source] => {
                let pieces = single.get(source).map_or(&[][..], Vec::as_slice);
                let split = pieces.len() >= 2
                    && !merged.contains(source)
                    && pieces.iter().all(|piece| splits(*piece));
                if !split {
                    out.push(LineageEvent::DerivedFrom {
                        derived: result,
                        source: wrap(*source),
                    });
                } else if pieces.first() == Some(&index) {
                    let pieces: Vec<EntityRef> = pieces
                        .iter()
                        .filter_map(|piece| results.get(*piece).copied().flatten())
                        .collect();
                    out.push(LineageEvent::Split {
                        source: wrap(*source),
                        pieces,
                    });
                }
            }
            many if merges(index) => out.push(LineageEvent::Merge {
                sources: many.iter().copied().map(wrap).collect(),
                result,
            }),
            many => out.extend(many.iter().map(|source| LineageEvent::DerivedFrom {
                derived: result,
                source: wrap(*source),
            })),
        }
    }
}

/// Lineage events of a general-tier assembly, in recording order. `cut` is
/// the form as assembled when its edges were divided further: the pieces of
/// an edge keep its sources and follow the edges of `neutral`.
pub(super) fn general_events(
    neutral: &Brep,
    cut: Option<&Brep>,
    handles: &Handles,
) -> Vec<LineageEvent> {
    let brep = cut.unwrap_or(neutral);
    let mut out = Vec::new();
    let faces: Vec<Option<EntityRef>> = handles
        .faces
        .iter()
        .map(|face| face.map(EntityRef::Face))
        .collect();
    let face_sources: Vec<Vec<FaceId>> = brep.faces.iter().map(|f| f.sources.clone()).collect();
    class_events(
        &face_sources,
        &faces,
        EntityRef::Face,
        |_| true,
        |_| true,
        &mut out,
    );

    let ring = |index: usize| {
        neutral
            .edges
            .get(index)
            .is_some_and(|edge| matches!(edge.span, EdgeSpan::Ring))
    };
    let edges: Vec<Option<EntityRef>> = handles
        .edges
        .iter()
        .map(|edge| edge.map(EntityRef::Edge))
        .collect();
    let edge_sources: Vec<Vec<EdgeId>> = brep.edges.iter().map(|e| e.sources.clone()).collect();
    class_events(
        &edge_sources,
        &edges,
        EntityRef::Edge,
        ring,
        |i| !ring(i),
        &mut out,
    );

    let vertices: Vec<Option<EntityRef>> = handles
        .vertices
        .iter()
        .map(|vertex| vertex.map(EntityRef::Vertex))
        .collect();
    let vertex_sources: Vec<Vec<ktopo::entity::VertexId>> = brep
        .vertices
        .iter()
        .map(|vertex| vertex.source.into_iter().collect())
        .collect();
    class_events(
        &vertex_sources,
        &vertices,
        EntityRef::Vertex,
        |_| false,
        |_| false,
        &mut out,
    );
    out
}
