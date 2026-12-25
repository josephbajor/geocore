//! Walls between two nested boundaries that share their open faces.
//!
//! A shell's wall lies between the solid and a copy of it whose kept faces
//! moved by the thickness and whose open faces stayed. The two boundaries
//! touch exactly along the open faces: on each open face's carrier the
//! inner copy covers a part of the outer one, and what is left is the rim.
//! [`sew`] therefore builds the wall without intersecting anything: the
//! outer faces, the inner faces turned over, and on every open face the
//! outer loops together with the turned inner loops, divided into faces by
//! which loop lies inside which. The parts the two boundaries fall into are
//! regrouped into shells by the sign of their volume.
//!
//! That needs the inner loops of an open face to lie clear inside the outer
//! ones, which rules out open faces that share an edge or a vertex; nesting
//! of more than one loop each is decided on planes only. The two sides of
//! the wall must also be certified clear of each other (see
//! [`super::clear`]). [`sew`] returns `None` where any of that fails.

use kcore::tolerance::Tolerances;
use ktopo::entity::Sense;

use super::clear::clear;
use crate::brep::{Brep, BrepFace, BrepLoop, BrepSolid, BrepSurface, EdgeSpan, EdgeUse, FaceIx};
use crate::check::{check_brep, check_orientation};
use crate::measure;
use crate::resurface::{nested, regroup};

/// A face or loop seen from the other side.
fn turned(boundary: &BrepLoop) -> BrepLoop {
    let back = |u: &EdgeUse| EdgeUse {
        edge: u.edge,
        sense: flip(u.sense),
    };
    BrepLoop {
        uses: boundary.uses.iter().rev().map(back).collect(),
    }
}

fn flip(sense: Sense) -> Sense {
    match sense {
        Sense::Forward => Sense::Reversed,
        Sense::Reversed => Sense::Forward,
    }
}

/// Whether two of the listed faces share an edge or a vertex.
fn adjacent(brep: &Brep, faces: &[FaceIx]) -> bool {
    let touches = |f: FaceIx| {
        let uses = brep.faces[f.0].loops.iter().flat_map(|l| &l.uses);
        let edges: Vec<usize> = uses.map(|u| u.edge.0).collect();
        let ends = edges.iter().flat_map(|&e| match brep.edges[e].span {
            EdgeSpan::Bounded { vertices, .. } => vertices.map(|v| v.0).to_vec(),
            EdgeSpan::Ring => Vec::new(),
        });
        (ends.collect::<Vec<_>>(), edges)
    };
    let all: Vec<_> = faces.iter().map(|&f| touches(f)).collect();
    all.iter().enumerate().any(|(i, (ends, edges))| {
        all[i + 1..].iter().any(|(other_ends, other_edges)| {
            ends.iter().any(|v| other_ends.contains(v))
                || edges.iter().any(|e| other_edges.contains(e))
        })
    })
}

/// The rim faces an open face leaves: `outer` with its own loops and the
/// turned loops `inner`, all on the tables of `brep`.
fn rims(brep: &Brep, outer: &BrepFace, inner: Vec<BrepLoop>) -> Option<Vec<BrepFace>> {
    let face = |loops: Vec<BrepLoop>| BrepFace {
        loops,
        ..outer.clone()
    };
    if let ([_], [_]) = (&outer.loops[..], &inner[..]) {
        return Some(vec![face([outer.loops.clone(), inner].concat())]);
    }
    if !matches!(brep.surfaces[outer.surface.0], BrepSurface::Plane(_)) {
        return None;
    }
    // One face for every loop that bounds from outside, with the loops
    // directly inside it.
    let alone = |loops: Vec<BrepLoop>| Brep {
        faces: vec![face(loops)],
        solids: Vec::new(),
        ..brep.clone()
    };
    let mut parts: Vec<(f64, Vec<BrepLoop>)> = Vec::new();
    let mut holes = Vec::new();
    for boundary in outer.loops.iter().cloned().chain(inner) {
        let area = measure::face_terms(&alone(vec![boundary.clone()]), 0)
            .ok()?
            .area;
        if area > 0.0 {
            parts.push((area, vec![boundary]));
        } else if area < 0.0 {
            holes.push(boundary);
        } else {
            return None;
        }
    }
    parts.sort_by(|a, b| a.0.total_cmp(&b.0));
    for hole in holes {
        let mut home = None;
        for (index, (_, loops)) in parts.iter().enumerate() {
            if nested(&alone(vec![loops[0].clone(), hole.clone()]))? {
                home = Some(index);
                break;
            }
        }
        parts[home?].1.push(hole);
    }
    Some(parts.into_iter().map(|(_, loops)| face(loops)).collect())
}

/// The solid between the boundaries `outer` and `inner`; `open` pairs the
/// open faces of the two, on the same carriers. `None` when the wall is
/// outside what sewing decides or fails a gate.
pub(super) fn sew(outer: &Brep, inner: &Brep, open: &[(FaceIx, FaceIx)]) -> Option<Brep> {
    let (outside, within): (Vec<FaceIx>, Vec<FaceIx>) = open.iter().copied().unzip();
    if adjacent(outer, &outside) || adjacent(inner, &within) {
        return None;
    }
    let mut both = outer.clone();
    both.append(inner);
    let shift = outer.faces.len();
    let mut faces: Vec<BrepFace> = Vec::with_capacity(both.faces.len());
    let mut split = 0;
    for (index, record) in both.faces.iter().enumerate() {
        if let Some(inner_index) = index.checked_sub(shift) {
            if !within.contains(&FaceIx(inner_index)) {
                faces.push(BrepFace {
                    sense: flip(record.sense),
                    loops: record.loops.iter().map(turned).collect(),
                    ..record.clone()
                });
            }
            continue;
        }
        match outside.iter().position(|&f| f == FaceIx(index)) {
            None => faces.push(record.clone()),
            Some(slot) => {
                let lid = &both.faces[shift + within[slot].0];
                let inner = lid.loops.iter().map(turned).collect();
                faces.extend(rims(&both, record, inner)?);
            }
        }
        split = faces.len();
    }
    both.faces = faces;
    let every: Vec<FaceIx> = (0..both.faces.len()).map(FaceIx).collect();
    let solids: Vec<BrepSolid> = regroup(&both, core::iter::once(&every[..]))?;
    both.solids = solids;
    let tolerances = Tolerances::default();
    check_brep(&both, tolerances).ok()?;
    check_orientation(&both, tolerances).ok()?;
    (nested(&both)? && clear(&both, split)).then_some(both)
}
