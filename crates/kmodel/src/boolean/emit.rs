//! Stage 7: edges, shells, solids, lineage.
//!
//! Elementary segments joined at a vertex that has exactly two incident
//! result segments on the same carrier are chained into one edge (a circle
//! with no remaining vertex becomes a ring edge; a circle keeps at least two
//! vertices otherwise). Faces are partitioned into edge-connected shells;
//! shells with positive signed volume are exteriors, the others cavities,
//! each assigned to the innermost exterior containing it by a certified
//! point-in-shell test. The caller re-validates every convention.

use super::arrange::Cell;
use super::cull::Tree;
use super::locate::{Region, Shell, shell_is_exterior};
use super::model::{He, Model, NOV, in_box};
use super::sew::RFace;
use super::{BooleanError, internal};
use crate::brep::{
    Brep, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepVertex, CurveIx, EdgeIx,
    EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use crate::geom_track::Path;
use crate::measure;
use ktopo::entity::{EdgeId, Sense};
use std::collections::{BTreeMap, BTreeSet};

/// A chain of segments forming one output edge.
struct Chain {
    carrier: usize,
    segs: Vec<usize>,
    ring: bool,
}

fn chains(m: &Model, faces: &[RFace]) -> Result<Vec<Chain>, BooleanError> {
    let mut used: BTreeSet<usize> = BTreeSet::new();
    for f in faces {
        for &(g, _) in f.loops.iter().flatten() {
            used.insert(g);
        }
    }
    let mut incident: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
    for &g in &used {
        for v in m.segs[g].v {
            if v != NOV {
                incident.entry(v).or_default().insert(g);
            }
        }
    }
    let droppable = |v: usize| {
        incident.get(&v).is_some_and(|s| {
            s.len() == 2 && {
                let mut it = s.iter();
                match (it.next(), it.next()) {
                    (Some(&a), Some(&b)) => m.segs[a].carrier == m.segs[b].carrier,
                    _ => false,
                }
            }
        })
    };
    let mut out = Vec::new();
    for (c, car) in m.carriers.iter().enumerate() {
        let segs: Vec<usize> = car
            .segs
            .iter()
            .copied()
            .filter(|g| used.contains(g))
            .collect();
        if segs.is_empty() {
            continue;
        }
        if m.segs[segs[0]].ring {
            out.push(Chain {
                carrier: c,
                segs,
                ring: true,
            });
            continue;
        }
        let period = car.curv.period();
        let circle = period.is_some();
        let mut keep: BTreeSet<usize> = segs
            .iter()
            .flat_map(|&g| m.segs[g].v)
            .filter(|&v| !droppable(v))
            .collect();
        if let Some(period) = period
            && segs.len() == car.segs.len()
        {
            if keep.is_empty() {
                out.push(Chain {
                    carrier: c,
                    segs,
                    ring: true,
                });
                continue;
            }
            if keep.len() == 1 {
                // Keep the vertex farthest (in angle) from the only kept one.
                let k = *keep.iter().next().ok_or(internal("kept vertex"))?;
                let tk = car.events.iter().find(|e| e.1 == k).map_or(0.0, |e| e.0);
                let far = car
                    .events
                    .iter()
                    .filter(|e| e.1 != k)
                    .map(|e| {
                        let d = (e.0 - tk).rem_euclid(period);
                        ((d - 0.5 * period).abs(), e.1)
                    })
                    .min_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)))
                    .ok_or(internal("circle without second vertex"))?;
                keep.insert(far.1);
            }
        }
        // Rotate circles so the walk starts at a chain boundary.
        let n = segs.len();
        let start = if circle {
            (0..n)
                .find(|&i| {
                    let prev = segs[(i + n - 1) % n];
                    keep.contains(&m.segs[segs[i]].v[0])
                        || m.segs[prev].v[1] != m.segs[segs[i]].v[0]
                })
                .ok_or(internal("circle chain without boundary"))?
        } else {
            0
        };
        let mut cur: Vec<usize> = Vec::new();
        for k in 0..n {
            let g = segs[(start + k) % n];
            let begins = match cur.last() {
                None => true,
                Some(&p) => m.segs[p].v[1] != m.segs[g].v[0] || keep.contains(&m.segs[g].v[0]),
            };
            if begins && !cur.is_empty() {
                out.push(Chain {
                    carrier: c,
                    segs: core::mem::take(&mut cur),
                    ring: false,
                });
            }
            cur.push(g);
        }
        if !cur.is_empty() {
            out.push(Chain {
                carrier: c,
                segs: cur,
                ring: false,
            });
        }
    }
    Ok(out)
}

fn push_edge_ids(v: &mut Vec<EdgeId>, ids: &[EdgeId]) {
    for id in ids {
        if !v.contains(id) {
            v.push(*id);
        }
    }
}

/// Emit the result form.
pub fn emit(m: &Model, cells: &[Cell], faces: &[RFace]) -> Result<Brep, BooleanError> {
    let chains = chains(m, faces)?;
    let mut b = Brep::default();
    let mut seg_src: BTreeMap<usize, Vec<EdgeId>> = BTreeMap::new();
    for e in &m.edges {
        for &g in &e.segs {
            push_edge_ids(seg_src.entry(g).or_default(), &e.sources);
        }
    }
    // Curves, vertices, edges.
    let mut curve_ix: BTreeMap<usize, usize> = BTreeMap::new();
    let mut vert_ix: BTreeMap<usize, usize> = BTreeMap::new();
    let mut seg_edge: BTreeMap<usize, (usize, usize)> = BTreeMap::new();
    let mut vertex = |b: &mut Brep, v: usize| -> usize {
        *vert_ix.entry(v).or_insert_with(|| {
            b.vertices.push(BrepVertex {
                point: m.verts[v].p,
                source: m.verts[v].source,
            });
            b.vertices.len() - 1
        })
    };
    for ch in &chains {
        let ci = *curve_ix.entry(ch.carrier).or_insert_with(|| {
            b.curves.push(m.carriers[ch.carrier].out);
            b.curves.len() - 1
        });
        let mut sources = Vec::new();
        for &g in &ch.segs {
            if let Some(s) = seg_src.get(&g) {
                push_edge_ids(&mut sources, s);
            }
        }
        let span = if ch.ring {
            EdgeSpan::Ring
        } else {
            let first = &m.segs[ch.segs[0]];
            let last = &m.segs[ch.segs[ch.segs.len() - 1]];
            let t0 = first.t0;
            let sweep: f64 = ch.segs.iter().map(|&g| m.segs[g].t1 - m.segs[g].t0).sum();
            let v0 = vertex(&mut b, first.v[0]);
            let v1 = vertex(&mut b, last.v[1]);
            EdgeSpan::Bounded {
                range: (t0, t0 + sweep),
                vertices: [VertexIx(v0), VertexIx(v1)],
            }
        };
        let ei = b.edges.len();
        for (k, &g) in ch.segs.iter().enumerate() {
            seg_edge.insert(g, (ei, k));
        }
        b.edges.push(BrepEdge {
            curve: CurveIx(ci),
            span,
            sources,
        });
    }
    let chain_len: Vec<usize> = chains.iter().map(|c| c.segs.len()).collect();
    // Surfaces and faces.
    let mut surf_ix: BTreeMap<usize, usize> = BTreeMap::new();
    for f in faces {
        let si = *surf_ix.entry(f.support).or_insert_with(|| {
            b.surfaces.push(m.supports[f.support].out);
            b.surfaces.len() - 1
        });
        let mut loops = Vec::new();
        for lp in &f.loops {
            loops.push(BrepLoop {
                uses: loop_uses(lp, &seg_edge, &chain_len)?,
            });
        }
        let agree = match (
            &m.supports[f.support].surf,
            crate::geom::Surface::of(&m.supports[f.support].out),
        ) {
            (crate::geom::Surface::Plane(a), Some(crate::geom::Surface::Plane(o))) => {
                a.z.dot(o.z) > 0.0
            }
            _ => true,
        };
        b.faces.push(BrepFace {
            surface: SurfaceIx(si),
            sense: if f.pos == agree {
                Sense::Forward
            } else {
                Sense::Reversed
            },
            loops,
            sources: f.sources.clone(),
        });
    }
    b.solids = solids(m, cells, faces, &b)?;
    Ok(b)
}

fn loop_uses(
    lp: &[He],
    seg_edge: &BTreeMap<usize, (usize, usize)>,
    chain_len: &[usize],
) -> Result<Vec<EdgeUse>, BooleanError> {
    let n = lp.len();
    let info = |h: He| {
        seg_edge
            .get(&h.0)
            .copied()
            .ok_or(internal("segment without edge"))
    };
    // A half-edge starts a use when it is the first segment of its chain in
    // traversal order.
    let starts = |h: He| -> Result<bool, BooleanError> {
        let (e, k) = info(h)?;
        Ok(if h.1 { k == 0 } else { k + 1 == chain_len[e] })
    };
    let mut first = None;
    for (i, &h) in lp.iter().enumerate() {
        if starts(h)? {
            first = Some(i);
            break;
        }
    }
    let first = first.ok_or(internal("loop without a use boundary"))?;
    let mut uses: Vec<EdgeUse> = Vec::new();
    for k in 0..n {
        let h = lp[(first + k) % n];
        let (e, _) = info(h)?;
        let sense = if h.1 { Sense::Forward } else { Sense::Reversed };
        if starts(h)? || uses.last().is_none_or(|u| u.edge.0 != e) {
            uses.push(EdgeUse {
                edge: EdgeIx(e),
                sense,
            });
        }
    }
    Ok(uses)
}

fn solids(
    m: &Model,
    cells: &[Cell],
    faces: &[RFace],
    b: &Brep,
) -> Result<Vec<BrepSolid>, BooleanError> {
    let nf = b.faces.len();
    let mut parent: Vec<usize> = (0..nf).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    let mut by_edge: BTreeMap<usize, usize> = BTreeMap::new();
    for (fi, f) in b.faces.iter().enumerate() {
        for u in f.loops.iter().flat_map(|l| l.uses.iter()) {
            if let Some(&g) = by_edge.get(&u.edge.0) {
                let (ra, rb) = (find(&mut parent, g), find(&mut parent, fi));
                if ra != rb {
                    parent[ra.max(rb)] = ra.min(rb);
                }
            } else {
                by_edge.insert(u.edge.0, fi);
            }
        }
    }
    let mut shells: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for f in 0..nf {
        let r = find(&mut parent, f);
        shells.entry(r).or_default().push(f);
    }
    // The signed volume decides each shell's role when its faces are
    // measurable; otherwise a certified ray parity from a face sample along
    // its outward normal does. Exteriors are ordered for nesting by volume,
    // or by box volume (monotone under nesting) when any is unmeasured.
    let mut outers: Vec<(Vec<usize>, f64, f64)> = Vec::new();
    let mut outer_boxes = Vec::new();
    let mut cavities: Vec<Vec<usize>> = Vec::new();
    let mut all_measured = true;
    for fs in shells.into_values() {
        let ix: Vec<FaceIx> = fs.iter().map(|&f| FaceIx(f)).collect();
        let bx = fs
            .iter()
            .map(|&f| region_box(m, faces[f].support, &faces[f].region))
            .reduce(super::model::box_union)
            .unwrap_or_default();
        let d = bx.1 - bx.0;
        let box_volume = d.x.abs() * d.y.abs() * d.z.abs();
        match measure::shell_volume(b, &ix) {
            Ok(v) => {
                if !v.is_finite() || v.abs() < 1e-18 {
                    return Err(internal("result shell with zero volume"));
                }
                if v > 0.0 {
                    outers.push((fs, v, box_volume));
                    outer_boxes.push(bx);
                } else {
                    cavities.push(fs);
                }
            }
            Err(_) => {
                all_measured = false;
                let shell = shell_of(m, faces, &fs)?;
                let f0 = &faces[fs[0]];
                let p = cells[f0.cell].sample(m)?;
                let n = m.supports[f0.support].surf.normal_at(p) * if f0.pos { 1.0 } else { -1.0 };
                if shell_is_exterior(m, &shell, 0, p, n)? {
                    outers.push((fs, box_volume, box_volume));
                    outer_boxes.push(bx);
                } else {
                    cavities.push(fs);
                }
            }
        }
    }
    let outers: Vec<(Vec<usize>, f64)> = outers
        .into_iter()
        .map(|(fs, v, bv)| (fs, if all_measured { v } else { bv }))
        .collect();
    let mut solids: Vec<BrepSolid> = outers
        .iter()
        .map(|(fs, _)| BrepSolid {
            outer: BrepShell {
                faces: fs.iter().map(|&f| FaceIx(f)).collect(),
            },
            cavities: Vec::new(),
        })
        .collect();
    // Exterior shells near a cavity, indexed on first use.
    let boxes = Tree::new(outer_boxes.into_iter().enumerate().collect());
    let mut shells: BTreeMap<usize, Shell<'_>> = BTreeMap::new();
    for cav in cavities {
        let p = cells[faces[cav[0]].cell].sample(m)?;
        let mut best: Option<(f64, usize)> = None;
        for oi in boxes.query(|b| in_box(p, *b, 1e-6)) {
            let (fs, v) = &outers[oi];
            if let std::collections::btree_map::Entry::Vacant(e) = shells.entry(oi) {
                e.insert(shell_of(m, faces, fs)?);
            }
            if shells[&oi].contains(m, p)? && best.is_none_or(|bb| *v < bb.0) {
                best = Some((*v, oi));
            }
        }
        let (_, oi) = best.ok_or(internal("cavity outside every exterior shell"))?;
        solids[oi].cavities.push(BrepShell {
            faces: cav.into_iter().map(FaceIx).collect(),
        });
    }
    Ok(solids)
}

fn shell_of<'a>(m: &Model, faces: &'a [RFace], fs: &[usize]) -> Result<Shell<'a>, BooleanError> {
    let regions: Vec<Region<'a>> = fs
        .iter()
        .map(|&f| {
            Region::new(
                m,
                faces[f].support,
                &faces[f].region,
                region_box(m, faces[f].support, &faces[f].region),
            )
        })
        .collect::<Result<_, _>>()?;
    Ok(Shell::new(regions))
}

fn region_box(m: &Model, support: usize, lps: &[Vec<He>]) -> (kgeom::vec::Vec3, kgeom::vec::Vec3) {
    let mut bx: Option<(kgeom::vec::Vec3, kgeom::vec::Vec3)> =
        m.supports[support].surf.closed_box();
    for &(g, _) in lps.iter().flatten() {
        let sg = &m.segs[g];
        let c = &m.carriers[sg.carrier].curv;
        let e = c.bounds(sg.t0, sg.t1, sg.ring);
        bx = Some(bx.map_or(e, |x| super::model::box_union(x, e)));
    }
    bx.unwrap_or_default()
}
