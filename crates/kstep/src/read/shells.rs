//! Combinatorial checks of imported shells: how often edges are used and
//! whether a shell's faces are connected. Both are linear in the form.

use std::collections::BTreeMap;

use kmodel::brep::{Brep, BrepEdge, BrepShell, EdgeIx, EdgeSpan};

/// A zero-length edge on one vertex (a `VERTEX_LOOP` or a pole edge).
pub(super) fn is_point(e: &BrepEdge) -> bool {
    matches!(e.span, EdgeSpan::Bounded { range, vertices }
        if range.0 == range.1 && vertices[0] == vertices[1])
}

/// The first edge used more than twice, with its number of uses. Point edges
/// are exempt: normalization deletes them whatever uses them.
pub(crate) fn overused_edge(brep: &Brep) -> Option<(EdgeIx, usize)> {
    let mut counts = vec![0usize; brep.edges.len()];
    let loops = brep.faces.iter().flat_map(|f| &f.loops);
    for u in loops.flat_map(|l| &l.uses) {
        if let Some(count) = counts.get_mut(u.edge.0) {
            *count += 1;
        }
    }
    counts
        .into_iter()
        .zip(&brep.edges)
        .enumerate()
        .find(|(_, (count, e))| *count > 2 && !is_point(e))
        .map(|(ix, (count, _))| (EdgeIx(ix), count))
}

/// Number of sets of faces of `shell` connected through shared edges.
pub(crate) fn pieces(brep: &Brep, shell: &BrepShell) -> usize {
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let mut parent: Vec<usize> = (0..shell.faces.len()).collect();
    let mut owner: BTreeMap<EdgeIx, usize> = BTreeMap::new();
    let mut pieces = parent.len();
    for (i, f) in shell.faces.iter().enumerate() {
        let loops = brep.faces.get(f.0).map_or(&[][..], |f| &f.loops);
        for u in loops.iter().flat_map(|l| &l.uses) {
            let other = *owner.entry(u.edge).or_insert(i);
            let (a, b) = (root(&mut parent, i), root(&mut parent, other));
            if a != b {
                parent[a.max(b)] = a.min(b);
                pieces -= 1;
            }
        }
    }
    pieces
}
