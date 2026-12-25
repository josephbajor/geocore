//! Offset solids whose walls run into each other.
//!
//! Moving every face at once is a substitution with the topology of the
//! source. Where the walls around two features overlap (two pockets nearer
//! than two thicknesses, a blind hole whose wall reaches the far side's) its
//! boundary passes through itself, although the solid the walls leave is
//! well defined. This module builds it from substitutions that do not.
//!
//! # The construction
//!
//! Call two moved faces *bound* when they meet along an edge where moving
//! one alone would leave a gap in the wall between them: for a wall inside
//! the solid every edge not certified convex, for one outside every edge
//! not certified concave. Bound faces, transitively, form a *group*. At any
//! other edge the wall along both faces is the union of the walls along
//! each. So with `Sᵢ` the solid with only the faces of group `i` moved,
//!
//! * walls inside leave the intersection of all `Sᵢ`,
//! * walls outside end at the union of all `Sᵢ`.
//!
//! Groups are moved together as far as their substitution is certified: one
//! refused because faces of two groups meet, or because the outlines on one
//! face cross, keeps those groups apart and the parts are divided again.
//! Faces of one group that meet have no such way out, and the refusal
//! stands. A part that still meets a feature another part moves is made on
//! the solid without that feature ([`without`]). The parts are combined by the general Boolean engine.

use kgeom::vec::Vec3;
use ktopo::entity::Sense;

use super::{OffsetError, offset_tracked};
use crate::boolean::{BoolOp, boolean};
use crate::brep::{Brep, EdgeIx, FaceIx};
use crate::measure::volume;
use crate::numeric::ANGLE_DISTINCT;
use crate::resurface::carrier::{curve_eval, distance};
use crate::resurface::heal::delete_tracked;
use crate::resurface::{edge_params, edge_users, sense_sign};

/// `+1` for an edge certified convex, `-1` for one certified concave, at
/// each of its samples; `None` for any other.
pub(crate) fn convexity(brep: &Brep, edge: EdgeIx, faces: [FaceIx; 2]) -> Option<f64> {
    let record = &brep.edges[edge.0];
    let curve = &brep.curves[record.curve.0];
    let normal = |f: FaceIx, p: Vec3| {
        let face = &brep.faces[f.0];
        let (_, n) = distance(&brep.surfaces[face.surface.0], p)?;
        Some(n * sense_sign(face.sense))
    };
    // A face lies to the left of the edges it uses, seen from outside.
    let uses = brep.faces[faces[0].0].loops.iter().flat_map(|l| &l.uses);
    let forward = uses.clone().find(|u| u.edge == edge)?.sense == Sense::Forward;
    let mut sign = None;
    for t in edge_params(curve, record) {
        let (p, along) = curve_eval(curve, t);
        let along = along.normalized()? * if forward { 1.0 } else { -1.0 };
        let into = normal(faces[0], p)?.cross(along);
        let rise = into.dot(normal(faces[1], p)?);
        if rise.abs() < ANGLE_DISTINCT || sign.is_some_and(|s| s != -rise.signum()) {
            return None;
        }
        sign = Some(-rise.signum());
    }
    sign
}

/// The smallest member of each moved face's group; `None` for other faces.
fn groups(brep: &Brep, moved: &[bool], free: f64) -> Vec<Option<usize>> {
    let mut group: Vec<Option<usize>> = (0..moved.len()).map(|f| moved[f].then_some(f)).collect();
    let bound: Vec<[usize; 2]> = edge_users(brep)
        .into_iter()
        .enumerate()
        .filter(|&(e, [a, b])| {
            moved[a.0] && moved[b.0] && convexity(brep, EdgeIx(e), [a, b]) != Some(free)
        })
        .map(|(_, faces)| faces.map(|f| f.0))
        .collect();
    loop {
        let before = group.clone();
        for &[a, b] in &bound {
            let low = group[a].min(group[b]);
            (group[a], group[b]) = (low, low);
        }
        if group == before {
            return group;
        }
    }
}

/// The faces `own` moved on the solid without those of the features `others`
/// (each given by its faces) that can be deleted.
///
/// Where another part moves the walls of a hole inward it takes the hole
/// away too, so this part may as well be made on the solid that never had
/// it, and does not meet the hole as it was. The same holds for a boss and
/// walls outside. A feature stays unless healing only adds material inside,
/// or only takes it away outside.
fn without(
    brep: &Brep,
    others: &[Vec<FaceIx>],
    own: &[(FaceIx, f64)],
    inward: bool,
) -> Option<Brep> {
    let mut plain = brep.clone();
    let mut track: Vec<Option<FaceIx>> = (0..brep.faces.len()).map(|f| Some(FaceIx(f))).collect();
    for feature in others {
        let now: Option<Vec<FaceIx>> = feature.iter().map(|f| track[f.0]).collect();
        let healed = now.and_then(|faces| delete_tracked(&plain, &faces).ok());
        let Some((healed, moved)) = healed else {
            continue;
        };
        if one_way(&plain, &healed, inward) == Some(true) {
            plain = healed;
            for at in &mut track {
                *at = at.and_then(|f| moved[f.0]);
            }
        }
    }
    let own: Option<Vec<_>> = own.iter().map(|&(f, d)| Some((track[f.0]?, d))).collect();
    offset_tracked(&plain, &own?).ok().map(|(part, _)| part)
}

/// Whether `after` contains `before`, or with `grown` false is contained in
/// it, by volume.
fn one_way(before: &Brep, after: &Brep, grown: bool) -> Option<bool> {
    let (less, more) = if grown {
        (before, after)
    } else {
        (after, before)
    };
    let between = boolean(more, less, BoolOp::Subtract).ok()?;
    let [between, less, more] = [&between, less, more].map(|b| volume(b).ok());
    let (between, less, more) = (between?, less?, more?);
    Some((more - less - between).abs() <= 1e-9 * more)
}

/// The solid with every face of `moves` moved by its distance, all inward
/// or all outward, combined from parts that do not cross themselves;
/// `None` when there is none.
pub(super) fn combined(
    brep: &Brep,
    moves: &[(FaceIx, f64)],
    refusal: &OffsetError,
) -> Option<Brep> {
    let inward = moves.iter().all(|&(_, d)| d < 0.0);
    let mut moved = vec![false; brep.faces.len()];
    for &(face, _) in moves {
        moved[face.0] = true;
    }
    let group = groups(brep, &moved, if inward { 1.0 } else { -1.0 });
    let mut names: Vec<usize> = group.iter().flatten().copied().collect();
    names.sort_unstable();
    names.dedup();
    let users = edge_users(brep);
    // Groups that meet along an edge of the source.
    let adjacent = |a: usize, b: usize| {
        let pair = |[f, g]: [FaceIx; 2]| (group[f.0], group[g.0]);
        users
            .iter()
            .map(|&u| pair(u))
            .any(|p| p == (Some(a), Some(b)) || p == (Some(b), Some(a)))
    };
    let mut apart: Vec<(usize, usize)> = Vec::new();
    // Record what a refusal says about which groups cannot move together.
    let learn = |apart: &mut Vec<(usize, usize)>, refusal: &OffsetError| {
        let known = apart.len();
        let mut add = |a: usize, b: usize| {
            if a != b && !apart.contains(&(a.min(b), a.max(b))) {
                apart.push((a.min(b), a.max(b)));
            }
        };
        match refusal {
            OffsetError::NotEmbedded { faces, .. } => {
                if let [Some(a), Some(b)] = faces.map(|f| group[f.0]) {
                    add(a, b);
                }
            }
            OffsetError::BoundaryCrosses { face } => {
                let near = users.iter().filter(|u| u.contains(face));
                let mut near: Vec<usize> = near
                    .flatten()
                    .filter(|f| *f != face)
                    .filter_map(|f| group[f.0])
                    .collect();
                near.sort_unstable();
                near.dedup();
                for (i, &a) in near.iter().enumerate() {
                    for &b in near[i + 1..].iter().filter(|&&b| !adjacent(a, b)) {
                        add(a, b);
                    }
                }
            }
            _ => {}
        }
        apart.len() > known
    };
    if !learn(&mut apart, refusal) {
        return None;
    }
    let mut parts: Vec<(Vec<usize>, Brep)> = Vec::new();
    'divide: loop {
        // Every group joins the first part it is not kept apart from.
        let mut shares: Vec<Vec<usize>> = Vec::new();
        for &name in &names {
            let fits = |share: &Vec<usize>| {
                let clash = |&other: &usize| apart.contains(&(name.min(other), name.max(other)));
                !share.iter().any(clash)
            };
            match shares.iter().position(fits) {
                Some(index) => shares[index].push(name),
                None => shares.push(vec![name]),
            }
        }
        parts.retain(|(share, _)| shares.contains(share));
        for share in shares {
            if parts.iter().any(|(known, _)| *known == share) {
                continue;
            }
            let own = |f: FaceIx| group[f.0].is_some_and(|g| share.contains(&g));
            let own: Vec<_> = moves.iter().copied().filter(|&(f, _)| own(f)).collect();
            match offset_tracked(brep, &own) {
                Ok((part, _)) => parts.push((share, part)),
                Err(refusal) if learn(&mut apart, &refusal) => continue 'divide,
                Err(_) => {
                    let of = |name: usize| {
                        let own = |f: &usize| group[*f] == Some(name);
                        (0..group.len()).filter(own).map(FaceIx).collect()
                    };
                    let others = names.iter().filter(|&name| !share.contains(name));
                    let others: Vec<Vec<FaceIx>> = others.map(|&name| of(name)).collect();
                    parts.push((share, without(brep, &others, &own, inward)?));
                }
            }
        }
        break;
    }
    let op = if inward {
        BoolOp::Intersect
    } else {
        BoolOp::Unite
    };
    let mut parts = parts.into_iter().map(|(_, part)| part);
    let first = parts.next()?;
    let whole = parts.try_fold(first, |whole, part| boolean(&whole, &part, op).ok())?;
    (!whole.solids.is_empty() && volume(&whole).is_ok_and(|v| v > 0.0)).then_some(whole)
}
