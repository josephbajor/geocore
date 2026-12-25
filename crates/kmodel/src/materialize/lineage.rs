//! Translation of neutral-form `sources` into assembler lineage declarations.
//!
//! * one source shared by no other entity: derived-from;
//! * one source shared by exactly two entities that the assembler sees in one
//!   call (faces) or one shell (bounded edges): an ordered binary split, the
//!   lower index being the first piece;
//! * one source shared otherwise: derived-from on every piece;
//! * two sources: a face merge, a ring-edge merge, or a bounded-edge
//!   two-source derivation;
//! * more than two sources: refused, because assembler lineage is binary.

use std::collections::{HashMap, HashSet};
use std::hash::Hash;

use ktopo::analytic_shell::{
    AnalyticEdgeSplitPiece, AnalyticFaceSplitPiece, AnalyticShellClosedEdge, AnalyticShellEdge,
    AnalyticShellFace,
};
use ktopo::entity::{EdgeId, EntityRef, FaceId};

use super::MaterializeError;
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
                _ => Lineage::Source(*source),
            },
            _ => return Err(index),
        };
        out.push(decision);
    }
    Ok(out)
}

/// Decide lineage; `owner[face]` is the face's (assembly call, component).
pub(super) fn plan(brep: &Brep, owner: &[(usize, usize)]) -> Result<Plan, MaterializeError> {
    let face_sources: Vec<Vec<FaceId>> = brep.faces.iter().map(|f| f.sources.clone()).collect();
    let faces = decide(&face_sources, |a, b| {
        owner.get(a).map(|o| o.0) == owner.get(b).map(|o| o.0)
    })
    .map_err(|index| MaterializeError::FaceLineage(FaceIx(index)))?;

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
    let edges = decide(&edge_sources, |a, b| {
        bounded(a) && bounded(b) && edge_owner.get(a) == edge_owner.get(b)
    })
    .map_err(|index| MaterializeError::EdgeLineage(EdgeIx(index)))?;
    Ok(Plan { faces, edges })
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
