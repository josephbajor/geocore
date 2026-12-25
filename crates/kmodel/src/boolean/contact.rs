//! Tangential contacts between the operands.
//!
//! Supports that touch without crossing (at a point, or along a curve that
//! is no edge of either operand) create no arrangement curve: the faces
//! meeting there keep their cells, and classification decides each cell
//! from a sample away from the contact. Whether the result is manifold at
//! the contact depends on what survives there:
//!
//! * if at most one operand's faces bound the result at the contact, the
//!   contact is interior to a face or to the material and nothing is left
//!   of it;
//! * if surviving faces of both operands meet there, the result boundary
//!   touches itself. Two different result solids touching at a point or
//!   along a curve share no edge and are a valid solid set; boundaries of
//!   one solid touching (a cavity or pocket touching the outer skin, a
//!   solid touching itself) are non-manifold and refused.
//!
//! Supports that do cross can still touch in the faces: a rim touches a
//! wall in one point. Such a point is a vertex of the arrangement inside a
//! cell of the touched face ([`touching`] looks for them too).
//!
//! A point contact that is a vertex of the arrangement in both touching
//! cells is represented: the sewn result has a vertex joining the faces,
//! and its fan is checked like any other (a sphere face whose corner rests
//! on a plane). Every other containment decision is a certified chart
//! parity; a contact on or too near a cell boundary is refused as a [`BooleanError::TangentContact`].

use super::arrange::{Cell, inside_region};
use super::classify::Selected;
use super::locate::{Loc, Locs};
use super::model::{Model, NOV};
use super::sew::RFace;
use super::{BooleanError, internal};
use crate::brep::Brep;
use crate::numeric::{EPS_OFF, Mag, same_point};
use kgeom::vec::Vec3;
use std::collections::{BTreeMap, BTreeSet};

/// Two selected cells touching at `at`.
#[derive(Debug, Clone, Copy)]
pub struct Touch {
    /// Indices into the selected-cell list.
    pub sel: [usize; 2],
    /// A point of the contact.
    pub at: Vec3,
}

fn on_boundary(at: Vec3) -> BooleanError {
    BooleanError::TangentContact {
        what: "tangential contact on a face boundary",
        at: at.to_array(),
    }
}

/// Selected cells (by selected index) of face `f` containing point `p`,
/// each with whether `p` is a vertex of the cell's boundary (an event of
/// the arrangement, where the sewn result joins the faces explicitly).
fn cells_at(
    m: &Model,
    cells: &[Cell],
    sel: &[Selected],
    of_face: &[usize],
    p: Vec3,
) -> Result<Vec<(usize, bool)>, BooleanError> {
    let mut out = Vec::new();
    for &i in of_face {
        let c = &cells[sel[i].cell];
        let mut vertex = false;
        for &(s, _) in c.loops.iter().flatten() {
            for v in m.segs[s].v {
                if v != NOV {
                    match same_point(m.verts[v].p, p) {
                        Mag::On => vertex = true,
                        Mag::Off => {}
                        Mag::Ambiguous => return Err(on_boundary(p)),
                    }
                }
            }
        }
        let inside = vertex || c.loops.is_empty() || {
            let q = c.chart.pt(m, p, None);
            inside_region(m, &c.chart, &c.loops, c.flip, q, p).map_err(|_| on_boundary(p))?
        };
        if inside {
            out.push((i, vertex));
        }
    }
    Ok(out)
}

/// Touching pairs among cells of the two faces at a point: a pair where
/// the point is a vertex of both cells is joined explicitly by the sewn
/// result (whose vertex fans are checked by `sew`) and does not count.
fn pairs_at(out: &mut Vec<Touch>, a: &[(usize, bool)], b: &[(usize, bool)], at: Vec3) {
    for &(x, vx) in a {
        for &(y, vy) in b {
            if !(vx && vy) {
                out.push(Touch { sel: [x, y], at });
            }
        }
    }
}

/// Selected cells that a vertex of other selected cells lies inside: the
/// rim of a hole's end touching a wall, a corner resting on a face. The
/// supports there may cross transversally, so no contact is recorded, but
/// the vertex is an event on a carrier of the touched support.
fn pierced(
    m: &Model,
    cells: &[Cell],
    sel: &[Selected],
    by_face: &BTreeMap<usize, Vec<usize>>,
) -> Result<Vec<Touch>, BooleanError> {
    let mut users: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
    for (i, s) in sel.iter().enumerate() {
        for &(g, _) in cells[s.cell].loops.iter().flatten() {
            for v in m.segs[g].v {
                if v != NOV {
                    users.entry(v).or_default().insert(i);
                }
            }
        }
    }
    let support = |i: usize| m.faces[cells[sel[i].cell].face].support;
    let mut through: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
    for c in &m.carriers {
        for (_, v) in &c.events {
            if users.contains_key(v) {
                through.entry(*v).or_default().extend(&c.supports);
            }
        }
    }
    let mut out = Vec::new();
    for (v, supports) in &through {
        let p = m.verts[*v].p;
        let around = &users[v];
        for &s in supports {
            if around.iter().any(|&i| support(i) == s) {
                continue;
            }
            for f in &m.supports[s].faces {
                let (Some(of_face), (lo, hi)) = (by_face.get(f), m.faces[*f].bbox) else {
                    continue;
                };
                let off = (lo - p).max(p - hi);
                if off.x.max(off.y).max(off.z) > EPS_OFF {
                    continue;
                }
                for (i, vertex) in cells_at(m, cells, sel, of_face, p)? {
                    if !vertex {
                        out.extend(around.iter().map(|&k| Touch { sel: [k, i], at: p }));
                    }
                }
            }
        }
    }
    Ok(out)
}

/// Pairs of selected cells that touch without sharing an edge or vertex.
pub fn touching(
    m: &Model,
    loc: &Locs,
    cells: &[Cell],
    sel: &[Selected],
) -> Result<Vec<Touch>, BooleanError> {
    let mut by_face: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (i, s) in sel.iter().enumerate() {
        by_face.entry(cells[s.cell].face).or_default().push(i);
    }
    let none = Vec::new();
    let mut out = pierced(m, cells, sel, &by_face)?;
    for ct in &m.contacts {
        for &(f, g) in &ct.pairs {
            let (sf, sg) = (
                by_face.get(&f).unwrap_or(&none),
                by_face.get(&g).unwrap_or(&none),
            );
            if sf.is_empty() || sg.is_empty() {
                continue;
            }
            match ct.carrier {
                None => {
                    let a = cells_at(m, cells, sel, sf, ct.at)?;
                    let b = cells_at(m, cells, sel, sg, ct.at)?;
                    pairs_at(&mut out, &a, &b, ct.at);
                }
                Some(c) => {
                    // Pieces of the contact curve inside both faces touch
                    // the cells containing their midpoints.
                    for &seg in &m.carriers[c].segs {
                        let on = |f: usize| {
                            loc[seg]
                                .iter()
                                .any(|&(ff, k)| ff == f && k == Loc::Interior)
                        };
                        if !(on(f) && on(g)) {
                            continue;
                        }
                        let mid = m.seg_mid(seg);
                        let a = cells_at(m, cells, sel, sf, mid)?;
                        let b = cells_at(m, cells, sel, sg, mid)?;
                        pairs_at(&mut out, &a, &b, mid);
                    }
                }
            }
        }
    }
    Ok(out)
}

/// Refuse results whose faces touch inside one solid.
pub fn separate(faces: &[RFace], out: &Brep, touches: &[Touch]) -> Result<(), BooleanError> {
    if touches.is_empty() {
        return Ok(());
    }
    let mut face_of_sel: BTreeMap<usize, usize> = BTreeMap::new();
    for (fi, f) in faces.iter().enumerate() {
        for &k in &f.members {
            face_of_sel.insert(k, fi);
        }
    }
    let mut solid_of_face: BTreeMap<usize, usize> = BTreeMap::new();
    for (si, s) in out.solids.iter().enumerate() {
        for shell in core::iter::once(&s.outer).chain(s.cavities.iter()) {
            for f in &shell.faces {
                solid_of_face.insert(f.0, si);
            }
        }
    }
    for t in touches {
        let solid = |k: usize| {
            face_of_sel
                .get(&k)
                .and_then(|f| solid_of_face.get(f))
                .copied()
                .ok_or(internal("touching cell without a result solid"))
        };
        if solid(t.sel[0])? == solid(t.sel[1])? {
            return Err(BooleanError::NonManifoldResult {
                what: "result boundary touches itself",
                at: t.at.to_array(),
            });
        }
    }
    Ok(())
}
