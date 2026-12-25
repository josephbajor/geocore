//! Stage 6: maximal faces and the manifold condition.
//!
//! Selected cells are grouped per support and result orientation. Segments
//! used in both directions inside a group separate two selected cells of
//! one future face; they are cancelled, the cells are united, and the
//! remaining half-edges are re-traced into one region per united class, so
//! result faces are maximal. The manifold condition is verified purely
//! combinatorially: every segment is used exactly once in each direction,
//! and the faces around every vertex form a single fan. Segments and
//! vertices that vanish inside a united face are watched too: another face
//! using one of them touches that face there ([`sew`]).

use super::arrange::{Cell, trace_regions};
use super::chart::pick_chart;
use super::classify::Selected;
use super::contact::Touch;
use super::model::{He, Model};
use super::{BooleanError, internal};
use kgeom::vec::Vec3;
use ktopo::entity::FaceId;
use std::collections::{BTreeMap, BTreeSet};

/// A result face.
#[derive(Debug, Clone)]
pub struct RFace {
    /// Support.
    pub support: usize,
    /// Outward normal agrees with the support normal.
    pub pos: bool,
    /// Loops in support orientation (region on the left of `+n`).
    pub region: Vec<Vec<He>>,
    /// Loops in output orientation (region on the left seen from outside).
    pub loops: Vec<Vec<He>>,
    /// Lineage.
    pub sources: Vec<FaceId>,
    /// A cell inside the face (index into the cell list).
    pub cell: usize,
    /// Indices of the selected cells merged into this face.
    pub members: Vec<usize>,
}

fn find(p: &mut [usize], mut x: usize) -> usize {
    while p[x] != x {
        p[x] = p[p[x]];
        x = p[x];
    }
    x
}

fn union(p: &mut [usize], a: usize, b: usize) {
    let (ra, rb) = (find(p, a), find(p, b));
    if ra != rb {
        p[ra.max(rb)] = ra.min(rb);
    }
}

fn push_unique(v: &mut Vec<FaceId>, ids: &[FaceId]) {
    for id in ids {
        if !v.contains(id) {
            v.push(*id);
        }
    }
}

/// Whether a cell with `kept` surviving half-edges is a face region as
/// traced: nothing was cancelled, and the chart does not depend on the
/// segments (on closed supports it does, and with it the loop order).
fn is_region(c: &Cell, kept: usize) -> bool {
    c.size() == kept && !c.chart.closed()
}

/// The one region bounded by the surviving half-edges of united cells.
fn merged_region(m: &Model, sup: usize, hes: &BTreeSet<He>) -> Result<Vec<Vec<He>>, BooleanError> {
    let segs: Vec<usize> = hes.iter().map(|h| h.0).collect();
    let ch = pick_chart(m, sup, &segs)?;
    let mut tr = trace_regions(m, &ch, hes)?;
    // On a closed chart the unbounded region is always reported; a
    // merged face with boundary is the one region holding loops.
    if !hes.is_empty() {
        tr.regions
            .retain(|(o, holes)| o.is_some() || !holes.is_empty());
    }
    if tr.regions.len() != 1 {
        return Err(internal("merged cells do not form one region"));
    }
    let (outer, holes) = &tr.regions[0];
    if outer.is_none() && !ch.closed() {
        return Err(internal("merged region without outer loop"));
    }
    let mut region: Vec<Vec<He>> = outer.iter().map(|&o| tr.loops[o].clone()).collect();
    region.extend(holes.iter().map(|&h| tr.loops[h].clone()));
    Ok(region)
}

/// Merge selected cells into maximal faces and verify manifoldness.
///
/// Uniting cells removes the segments and vertices between them. Where
/// another cell still uses one, it touches the united face from outside;
/// these pairs are returned, for whether they are allowed depends on the
/// solids the faces end up in.
pub fn sew(
    m: &Model,
    cells: &[Cell],
    sel: &[Selected],
) -> Result<(Vec<RFace>, Vec<Touch>), BooleanError> {
    let mut groups: BTreeMap<(usize, bool), Vec<usize>> = BTreeMap::new();
    for (i, s) in sel.iter().enumerate() {
        let sup = m.faces[cells[s.cell].face].support;
        groups.entry((sup, s.pos)).or_default().push(i);
    }
    let users = Users::new(m, cells, sel);
    let mut touches = Vec::new();
    let mut out = Vec::new();
    for ((sup, pos), members) in groups {
        let mut owner: BTreeMap<He, usize> = BTreeMap::new();
        for (k, &i) in members.iter().enumerate() {
            for &h in cells[sel[i].cell].loops.iter().flatten() {
                if owner.insert(h, k).is_some() {
                    return Err(internal("two selected cells on one side of a segment"));
                }
            }
        }
        let mut parent: Vec<usize> = (0..members.len()).collect();
        for (&(g, d), &k) in &owner {
            if d && let Some(&k2) = owner.get(&(g, false)) {
                union(&mut parent, k, k2);
            }
        }
        let mut classes: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for k in 0..members.len() {
            let r = find(&mut parent, k);
            classes.entry(r).or_default().push(k);
        }
        for ks in classes.values() {
            let mut hes = BTreeSet::new();
            let mut inner = BTreeSet::new();
            let mut dropped = BTreeSet::new();
            for &k in ks {
                for &h in cells[sel[members[k]].cell].loops.iter().flatten() {
                    if !owner.contains_key(&(h.0, !h.1)) {
                        hes.insert(h);
                    }
                }
            }
            let ends = |h: &He| m.segs[h.0].v.into_iter();
            let kept: BTreeSet<usize> = hes.iter().flat_map(ends).collect();
            let all = ks
                .iter()
                .flat_map(|&k| cells[sel[members[k]].cell].loops.iter().flatten());
            for h in all {
                if owner.contains_key(&(h.0, !h.1)) {
                    dropped.insert(h.0);
                }
                inner.extend(ends(h).filter(|v| *v != usize::MAX && !kept.contains(v)));
            }
            let own: BTreeSet<usize> = ks.iter().map(|&k| members[k]).collect();
            let of_segs = dropped.iter().map(|g| (&users.segs[g], m.seg_mid(*g)));
            let of_verts = inner.iter().map(|v| (&users.verts[v], m.verts[*v].p));
            for (around, at) in of_segs.chain(of_verts) {
                let others = around.difference(&own);
                touches.extend(others.map(|&k| Touch {
                    sel: [members[ks[0]], k],
                    at,
                }));
            }
            let region = match ks[..] {
                // A cell that lost no segment is a traced region already.
                [k] if is_region(&cells[sel[members[k]].cell], hes.len()) => {
                    cells[sel[members[k]].cell].loops.clone()
                }
                _ => merged_region(m, sup, &hes)?,
            };
            let loops = if pos {
                region.clone()
            } else {
                region
                    .iter()
                    .map(|l| l.iter().rev().map(|&(g, d)| (g, !d)).collect())
                    .collect()
            };
            let mut sources = Vec::new();
            for &k in ks {
                let s = &sel[members[k]];
                push_unique(&mut sources, &m.faces[cells[s.cell].face].sources);
                if let Some(g) = s.coincident {
                    push_unique(&mut sources, &m.faces[g].sources);
                }
            }
            out.push(RFace {
                support: sup,
                pos,
                region,
                loops,
                sources,
                cell: sel[members[ks[0]]].cell,
                members: ks.iter().map(|&k| members[k]).collect(),
            });
        }
    }
    manifold(m, &out)?;
    Ok((out, touches))
}

fn nonmanifold(what: &'static str, at: Vec3) -> BooleanError {
    BooleanError::NonManifoldResult {
        what,
        at: at.to_array(),
    }
}

/// The selected cells bounded by each segment and vertex.
struct Users {
    segs: BTreeMap<usize, BTreeSet<usize>>,
    verts: BTreeMap<usize, BTreeSet<usize>>,
}

impl Users {
    fn new(m: &Model, cells: &[Cell], sel: &[Selected]) -> Self {
        let mut out = Self {
            segs: BTreeMap::new(),
            verts: BTreeMap::new(),
        };
        for (i, s) in sel.iter().enumerate() {
            for &(g, _) in cells[s.cell].loops.iter().flatten() {
                out.segs.entry(g).or_default().insert(i);
                for v in m.segs[g].v {
                    out.verts.entry(v).or_default().insert(i);
                }
            }
        }
        out
    }
}

fn manifold(m: &Model, faces: &[RFace]) -> Result<(), BooleanError> {
    let mut uses: BTreeMap<usize, [usize; 2]> = BTreeMap::new();
    let mut corners: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
    for f in faces {
        for lp in &f.loops {
            let n = lp.len();
            for k in 0..n {
                let (g, d) = lp[k];
                uses.entry(g).or_insert([0, 0])[usize::from(d)] += 1;
                if !m.segs[g].ring {
                    let nx = lp[(k + 1) % n];
                    corners.entry(m.he_end(lp[k])).or_default().push((g, nx.0));
                }
            }
        }
    }
    for (&g, u) in &uses {
        if u[0] != 1 || u[1] != 1 {
            return Err(nonmanifold(
                "edge not shared by exactly two faces",
                m.seg_mid(g),
            ));
        }
    }
    for (&v, cs) in &corners {
        let mut ids: Vec<usize> = cs.iter().flat_map(|c| [c.0, c.1]).collect();
        ids.sort_unstable();
        ids.dedup();
        let idx = |g: usize| ids.binary_search(&g).unwrap_or(0);
        let mut p: Vec<usize> = (0..ids.len()).collect();
        for &(a, b) in cs {
            union(&mut p, idx(a), idx(b));
        }
        let r0 = find(&mut p, 0);
        if (0..ids.len()).any(|i| find(&mut p, i) != r0) {
            return Err(nonmanifold(
                "faces around a vertex form several fans",
                m.verts[v].p,
            ));
        }
    }
    Ok(())
}
