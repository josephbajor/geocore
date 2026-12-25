//! Bound orientations recovered from edge sharing.
//!
//! In a closed manifold shell every edge is used exactly twice, once in each
//! direction. Some writers emit `FACE_BOUND.orientation` flags that break
//! this while the loops as listed are right: OpenCascade does for faces on
//! carriers whose placement it holds left-handed (an `AXIS2_PLACEMENT_3D` is
//! always right-handed, so the written bound flag is inverted), and its own
//! reader repairs the wires afterwards.
//!
//! Each bound is either kept or reversed. Two uses of one edge by bounds `a`
//! and `b` require `flip(a) ⊕ flip(b) = (sense_a = sense_b)`; these parity
//! constraints are solved per connected set of bounds by propagation. When
//! the constraints are satisfiable the assignment reversing the fewest bounds
//! of each set is applied (none when the file is consistent); on a tie, or
//! when an edge is not used exactly twice or the constraints contradict, the
//! bounds are left as read and [`kmodel::normalize`] reports the defect.
//! The result is still subject to the reader's geometric orientation checks
//! (face areas and closed-face signs), so a repair cannot invert a solid.

use std::collections::{BTreeMap, VecDeque};

use kmodel::brep::Brep;

use super::shells::is_point;

/// Reverse the bounds of `brep` that edge sharing proves reversed; returns
/// how many were reversed.
pub(crate) fn orient_bounds(brep: &mut Brep) -> usize {
    // Bound ids in face order.
    let mut bounds: Vec<(usize, usize)> = Vec::new();
    // Uses per edge: (bound, forward).
    let mut uses: BTreeMap<usize, Vec<(usize, bool)>> = BTreeMap::new();
    for (fx, f) in brep.faces.iter().enumerate() {
        for (lx, l) in f.loops.iter().enumerate() {
            let b = bounds.len();
            bounds.push((fx, lx));
            for u in &l.uses {
                uses.entry(u.edge.0)
                    .or_default()
                    .push((b, u.sense == ktopo::entity::Sense::Forward));
            }
        }
    }
    // Parity graph: neighbour bound and required parity.
    let mut graph: Vec<Vec<(usize, bool)>> = vec![Vec::new(); bounds.len()];
    for (&edge, list) in &uses {
        let point = brep.edges.get(edge).is_some_and(is_point);
        if point && list.len() == 1 {
            // A `VERTEX_LOOP`'s point edge has no direction.
            continue;
        }
        let [(a, sa), (b, sb)] = list[..] else {
            return 0;
        };
        let parity = sa == sb;
        if a == b {
            if parity {
                return 0;
            }
            continue;
        }
        graph[a].push((b, parity));
        graph[b].push((a, parity));
    }
    let mut flip: Vec<Option<bool>> = vec![None; bounds.len()];
    let mut reverse = vec![false; bounds.len()];
    for root in 0..bounds.len() {
        if flip[root].is_some() {
            continue;
        }
        flip[root] = Some(false);
        let mut members = vec![root];
        let mut queue = VecDeque::from([root]);
        while let Some(b) = queue.pop_front() {
            let fb = flip[b].unwrap_or(false);
            for &(n, parity) in &graph[b] {
                let want = fb != parity;
                match flip[n] {
                    None => {
                        flip[n] = Some(want);
                        members.push(n);
                        queue.push_back(n);
                    }
                    Some(have) if have != want => return 0,
                    Some(_) => {}
                }
            }
        }
        let flipped = members.iter().filter(|&&m| flip[m] == Some(true)).count();
        let kept = members.len() - flipped;
        if flipped == kept && flipped > 0 {
            return 0;
        }
        // Reverse the minority.
        let minority = flipped > kept;
        for m in members {
            reverse[m] = flip[m] != Some(minority);
        }
    }
    let mut count = 0;
    for (b, &(fx, lx)) in bounds.iter().enumerate() {
        if !reverse[b] {
            continue;
        }
        count += 1;
        let l = &mut brep.faces[fx].loops[lx];
        l.uses.reverse();
        for u in &mut l.uses {
            u.sense = u.sense.flipped();
        }
    }
    count
}
