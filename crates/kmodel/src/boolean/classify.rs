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

use super::arrange::Cell;
use super::locate::{Loc, point_in_face, point_in_solid};
use super::model::Model;
use super::{BoolOp, BooleanError, ambiguous, internal};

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

/// Select the result-boundary cells.
pub fn select(m: &Model, cells: &[Cell], op: BoolOp) -> Result<Vec<Selected>, BooleanError> {
    if m.nops != 2 {
        return Err(internal("Boolean needs two operands"));
    }
    let faces_of = [m.op_faces(0), m.op_faces(1)];
    let mut out = Vec::new();
    for (ci, c) in cells.iter().enumerate() {
        let f = &m.faces[c.face];
        let x = f.op;
        let y = 1 - x;
        let (x_above, x_below) = (!f.pos, f.pos);
        let mut co = None;
        for &g in &m.supports[f.support].faces {
            if m.faces[g].op != y {
                continue;
            }
            match point_in_face(m, g, c.sample, None)? {
                Loc::Interior => {
                    if co.is_some() {
                        return Err(ambiguous("overlapping coincident faces", c.sample));
                    }
                    co = Some(g);
                }
                Loc::Boundary => {
                    return Err(ambiguous(
                        "cell sample on a coincident face boundary",
                        c.sample,
                    ));
                }
                Loc::Outside => {}
            }
        }
        let (y_above, y_below) = match co {
            Some(g) => {
                if x == 1 {
                    continue;
                }
                (!m.faces[g].pos, m.faces[g].pos)
            }
            None => {
                let inside = point_in_solid(m, &faces_of[y], c.sample)?;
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
