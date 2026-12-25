//! Stage 5: cell classification without special cases.
//!
//! For a cell on support `S` (canonical normal `n`) of a face of operand
//! `X`, the material of `X` just above (`+n`) and below (`−n`) the cell is
//! known from the face's sense. For the other operand `Y`: if the cell's
//! sample lies inside a `Y` face on the same support, `Y`'s material on each
//! side comes from that face's sense; otherwise both sides take a certified
//! point-in-solid test of the sample against `Y`. The result has material
//! `op(a, b)` on each side; the cell bounds the result iff the two sides
//! differ, oriented from material to empty. Coincident cells are emitted
//! once, from operand `A`.
//!
//! The point-in-solid test runs once per connected patch of cells: two
//! cells of `X` sharing a segment that no face of `Y` contains lie on the
//! same side of `Y`'s boundary, and neither coincides with a `Y` face.

use super::arrange::Cell;
use super::cull::Tree;
use super::locate::{Loc, Locs, Shell, point_in_face};
use super::model::{Model, in_box};
use super::{BoolOp, BooleanError, ambiguous, internal};
use crate::numeric::EPS_OFF;
use kgeom::vec::Vec3;
use std::collections::BTreeMap;

/// A cell on the result boundary.
#[derive(Debug, Clone)]
pub struct Selected {
    /// Index into the cell list.
    pub cell: usize,
    /// Result outward normal agrees with the support normal.
    pub pos: bool,
    /// Faces of the other operand coinciding with the cell.
    pub coincident: Option<usize>,
}

/// Patches of cells on one side of the other operand's boundary: per cell
/// the patch representative, and whether the cell has a boundary segment off
/// the other operand (so it coincides with none of its faces).
struct Patches {
    root: Vec<usize>,
    free: Vec<bool>,
}

fn patches(m: &Model, loc: &Locs, cells: &[Cell]) -> Patches {
    let mut parent: Vec<usize> = (0..cells.len()).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    let mut free = vec![false; cells.len()];
    let mut owner: Vec<[Option<usize>; 2]> = vec![[None; 2]; m.segs.len()];
    for (ci, c) in cells.iter().enumerate() {
        let x = m.faces[c.face].op;
        for &(g, _) in c.loops.iter().flatten() {
            if loc[g].iter().any(|&(f, _)| m.faces[f].op != x) {
                continue;
            }
            free[ci] = true;
            match owner[g][x] {
                None => owner[g][x] = Some(ci),
                Some(k) => {
                    let (a, b) = (find(&mut parent, k), find(&mut parent, ci));
                    parent[a.max(b)] = a.min(b);
                }
            }
        }
    }
    let root = (0..cells.len()).map(|i| find(&mut parent, i)).collect();
    Patches { root, free }
}

/// Side of each patch against the other operand, decided once from the
/// sample of its smallest cell that yields one.
struct Sides<'a> {
    shells: [Shell<'a>; 2],
    members: BTreeMap<usize, Vec<usize>>,
    known: BTreeMap<usize, bool>,
}

impl<'a> Sides<'a> {
    fn new(m: &'a Model, cells: &[Cell], p: &Patches) -> Result<Sides<'a>, BooleanError> {
        let mut members: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (i, &r) in p.root.iter().enumerate() {
            members.entry(r).or_default().push(i);
        }
        for v in members.values_mut() {
            v.sort_by_key(|&i| (cells[i].size(), i));
        }
        Ok(Sides {
            shells: [
                Shell::of_faces(m, &m.op_faces(0))?,
                Shell::of_faces(m, &m.op_faces(1))?,
            ],
            members,
            known: BTreeMap::new(),
        })
    }

    /// Whether the patch of `root` lies inside operand `y`.
    fn inside(
        &mut self,
        m: &Model,
        cells: &[Cell],
        root: usize,
        y: usize,
    ) -> Result<bool, BooleanError> {
        if let Some(&k) = self.known.get(&root) {
            return Ok(k);
        }
        let mut refusal = None;
        for &i in self.members.get(&root).into_iter().flatten().take(TRIES) {
            let side = cells[i]
                .sample(m)
                .and_then(|p| self.shells[y].contains(m, p));
            match side {
                Ok(k) => {
                    self.known.insert(root, k);
                    return Ok(k);
                }
                Err(e) => {
                    refusal.get_or_insert(e);
                }
            }
        }
        Err(refusal.unwrap_or(internal("empty patch")))
    }
}

/// Cells of a patch tried before its classification is refused.
const TRIES: usize = 8;

/// Select the result-boundary cells.
pub fn select(
    m: &Model,
    loc: &Locs,
    cells: &[Cell],
    op: BoolOp,
) -> Result<Vec<Selected>, BooleanError> {
    if m.nops != 2 {
        return Err(internal("Boolean needs two operands"));
    }
    let patches = patches(m, loc, cells);
    let mut sides = Sides::new(m, cells, &patches)?;
    let faces = [0, 1].map(|op| {
        let of = m.op_faces(op).into_iter();
        Tree::new(of.map(|f| (f, m.faces[f].bbox)).collect())
    });
    // Supports carrying faces of both operands.
    let shared: Vec<bool> = m
        .supports
        .iter()
        .map(|s| {
            let op = |f: &usize| m.faces[*f].op;
            s.faces.iter().any(|f| op(f) != op(&s.faces[0]))
        })
        .collect();
    let mut out = Vec::new();
    for (ci, c) in cells.iter().enumerate() {
        let f = &m.faces[c.face];
        let x = f.op;
        let y = 1 - x;
        let (x_above, x_below) = (!f.pos, f.pos);
        let co = if patches.free[ci] || !shared[f.support] {
            None
        } else {
            coincident(m, &faces[y], f.support, c)?
        };
        let (y_above, y_below) = match co {
            Some(g) => {
                if x == 1 {
                    continue;
                }
                (!m.faces[g].pos, m.faces[g].pos)
            }
            None => {
                let inside = sides.inside(m, cells, patches.root[ci], y)?;
                (inside, inside)
            }
        };
        let eval = |xm: bool, ym: bool| {
            if x == 0 {
                op.apply(xm, ym)
            } else {
                op.apply(ym, xm)
            }
        };
        let above = eval(x_above, y_above);
        let below = eval(x_below, y_below);
        if above != below {
            out.push(Selected {
                cell: ci,
                pos: below,
                coincident: co,
            });
        }
    }
    Ok(out)
}

/// The face of the other operand (indexed by `faces`) on the cell's support
/// that covers the cell.
fn coincident(
    m: &Model,
    faces: &Tree,
    support: usize,
    c: &Cell,
) -> Result<Option<usize>, BooleanError> {
    let p: Vec3 = c.sample(m)?;
    let mut co = None;
    for g in faces.query(|b| in_box(p, *b, 10.0 * EPS_OFF)) {
        if m.faces[g].support != support {
            continue;
        }
        match point_in_face(m, g, p, None)? {
            Loc::Interior => {
                if co.is_some() {
                    return Err(ambiguous("overlapping coincident faces", p));
                }
                co = Some(g);
            }
            Loc::Boundary => {
                return Err(ambiguous("cell sample on a coincident face boundary", p));
            }
            Loc::Outside => {}
        }
    }
    Ok(co)
}
