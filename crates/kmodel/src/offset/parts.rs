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
//! face cross, keeps those groups apart and the parts are divided again. The
//! argument does not depend on why the whole was refused, so any other
//! refusal divides them too, by the groups it names or else into halves.
//! A group refused by itself has no such way out, and the refusal stands. A
//! part that still meets a feature another part moves is made on the solid
//! without that feature ([`without`]). The parts are combined by the general
//! Boolean engine.

use kgeom::vec::Vec3;
use ktopo::entity::Sense;

use super::{OffsetError, moved};
use crate::boolean::{BoolOp, boolean};
use crate::brep::{Brep, EdgeIx, EdgeSpan, FaceIx};
use crate::measure::volume;
use crate::numeric::ANGLE_DISTINCT;
use crate::resurface::carrier::{curve_eval, distance};
use crate::resurface::heal::delete_tracked;
use crate::resurface::{edge_params, edge_users, sense_sign};

/// What deleting one feature may spend (see
/// [`crate::resurface::heal::WORK`]): little at first, so that those that
/// come off easily go before a wall is tried that does not.
const WORK: [usize; 2] = [50, 2_000];

/// Substitutions tried for the parts of one solid.
const ATTEMPTS: usize = 256;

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

/// The groups of moved faces, and what is known about which of them cannot be
/// moved together.
struct Division {
    /// The faces of each edge.
    users: Vec<[FaceIx; 2]>,
    /// The faces around each vertex.
    around: Vec<Vec<FaceIx>>,
    /// The group of each moved face, named by its first face.
    group: Vec<Option<usize>>,
    names: Vec<usize>,
    /// Pairs of groups kept apart, the lower first.
    apart: Vec<(usize, usize)>,
}

impl Division {
    fn new(brep: &Brep, moved: &[bool], free: f64) -> Division {
        let group = groups(brep, moved, free);
        let mut names: Vec<usize> = group.iter().flatten().copied().collect();
        names.sort_unstable();
        names.dedup();
        let users = edge_users(brep);
        let mut around = vec![Vec::new(); brep.vertices.len()];
        for (edge, faces) in brep.edges.iter().zip(&users) {
            if let EdgeSpan::Bounded { vertices, .. } = edge.span {
                for v in vertices {
                    around[v.0].extend(faces);
                }
            }
        }
        Division {
            users,
            around,
            group,
            names,
            apart: Vec::new(),
        }
    }

    fn faces(&self, name: usize) -> Vec<FaceIx> {
        let own = |f: &usize| self.group[*f] == Some(name);
        (0..self.group.len()).filter(own).map(FaceIx).collect()
    }

    /// The groups of the given faces, each once.
    fn of<'a>(&self, faces: impl IntoIterator<Item = &'a FaceIx>) -> Vec<usize> {
        let mut out: Vec<usize> = faces.into_iter().filter_map(|f| self.group[f.0]).collect();
        out.sort_unstable();
        out.dedup();
        out
    }

    /// Whether two groups meet along an edge of the source.
    fn adjacent(&self, a: usize, b: usize) -> bool {
        self.users.iter().any(|pair| {
            let pair = pair.map(|f| self.group[f.0]);
            pair == [Some(a), Some(b)] || pair == [Some(b), Some(a)]
        })
    }

    fn part(&mut self, a: usize, b: usize) -> bool {
        let pair = (a.min(b), a.max(b));
        let new = a != b && !self.apart.contains(&pair);
        if new {
            self.apart.push(pair);
        }
        new
    }

    /// The groups a refusal names, and those among them that it says run
    /// into each other.
    fn named(&self, refusal: &OffsetError) -> (Vec<usize>, Vec<[usize; 2]>) {
        use OffsetError as E;
        let pairs = |near: &[usize]| {
            let pair = |(i, &a): (usize, &usize)| near[i + 1..].iter().map(move |&b| [a, b]);
            near.iter().enumerate().flat_map(pair).collect::<Vec<_>>()
        };
        match refusal {
            E::NotEmbedded { faces, .. } | E::EmbeddingUndecided { faces, .. } => {
                let named = self.of(faces);
                let pairs = pairs(&named);
                (named, pairs)
            }
            E::BoundaryCrosses { face } => {
                let near = self.users.iter().filter(|u| u.contains(face));
                let near = self.of(near.flatten().filter(|f| *f != face));
                let mut pairs = pairs(&near);
                pairs.retain(|&[a, b]| !self.adjacent(a, b));
                (near, pairs)
            }
            E::EdgeCollapses { edge }
            | E::EdgeReverses { edge }
            | E::TangencyGained { edge }
            | E::NonRepresentableMeeting { edge, .. }
            | E::FacesNoLongerMeet { edge } => {
                let faces = self.users.get(edge.0).map_or(&[][..], |u| &u[..]);
                (self.of(faces), Vec::new())
            }
            E::VertexUnresolved { vertex } => {
                let faces = self.around.get(vertex.0).map_or(&[][..], |v| &v[..]);
                (self.of(faces), Vec::new())
            }
            E::FaceInverted { face } | E::SurfaceCollapses { face } => {
                (self.of([face]), Vec::new())
            }
            _ => (Vec::new(), Vec::new()),
        }
    }

    /// Keep the groups apart that a refusal says run into each other;
    /// `false` when it says so of none that were not.
    fn learn(&mut self, refusal: &OffsetError) -> bool {
        let (_, pairs) = self.named(refusal);
        let new = pairs.into_iter().filter(|&[a, b]| self.part(a, b)).count();
        new > 0
    }

    /// Divide the groups `share`, refused together: those named from the
    /// others, or where all or none are, one half from the other. `false`
    /// for a single group.
    fn divide(&mut self, refusal: &OffsetError, share: &[usize]) -> bool {
        let (named, _) = self.named(refusal);
        let (mut some, mut rest): (Vec<usize>, Vec<usize>) =
            share.iter().copied().partition(|name| named.contains(name));
        if some.is_empty() || rest.is_empty() {
            some.extend(rest);
            some.sort_unstable();
            rest = some.split_off(some.len() / 2);
        }
        let mut new = false;
        for &a in &some {
            for &b in &rest {
                new |= self.part(a, b);
            }
        }
        new
    }

    /// Every group joins the first part it is not kept apart from.
    fn shares(&self) -> Vec<Vec<usize>> {
        let mut shares: Vec<Vec<usize>> = Vec::new();
        for &name in &self.names {
            let clash = |other: &usize| {
                let pair = (name.min(*other), name.max(*other));
                self.apart.contains(&pair)
            };
            match shares.iter().position(|share| !share.iter().any(clash)) {
                Some(index) => shares[index].push(name),
                None => shares.push(vec![name]),
            }
        }
        shares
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
    let mut left: Vec<&Vec<FaceIx>> = others.iter().collect();
    for work in WORK {
        let mut kept = Vec::new();
        for feature in left {
            let now: Option<Vec<FaceIx>> = feature.iter().map(|f| track[f.0]).collect();
            let healed = now.and_then(|faces| delete_tracked(&plain, &faces, work).ok());
            let healed = healed.filter(|(healed, _)| one_way(&plain, healed, inward) == Some(true));
            let Some((healed, places)) = healed else {
                kept.push(feature);
                continue;
            };
            plain = healed;
            for at in &mut track {
                *at = at.and_then(|f| places[f.0]);
            }
            let own: Option<Vec<_>> = own.iter().map(|&(f, d)| Some((track[f.0]?, d))).collect();
            if let Ok((part, _)) = moved(&plain, &own?, true) {
                return Some(part);
            }
        }
        left = kept;
    }
    None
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
) -> Result<Option<Brep>, OffsetError> {
    let Some(parts) = divided(brep, moves, refusal)? else {
        return Ok(None);
    };
    let op = if moves.iter().all(|&(_, d)| d < 0.0) {
        BoolOp::Intersect
    } else {
        BoolOp::Unite
    };
    let mut parts = parts.into_iter();
    let Some(first) = parts.next() else {
        return Ok(None);
    };
    let whole = parts.try_fold(first, |whole, part| boolean(&whole, &part, op).ok());
    let solid = |whole: &Brep| !whole.solids.is_empty() && volume(whole).is_ok_and(|v| v > 0.0);
    Ok(whole.filter(solid))
}

/// The parts of [`combined`]. Refused only at the limit of the search.
fn divided(
    brep: &Brep,
    moves: &[(FaceIx, f64)],
    refusal: &OffsetError,
) -> Result<Option<Vec<Brep>>, OffsetError> {
    let inward = moves.iter().all(|&(_, d)| d < 0.0);
    let mut listed = vec![false; brep.faces.len()];
    for &(face, _) in moves {
        listed[face.0] = true;
    }
    let mut kinds = Division::new(brep, &listed, if inward { 1.0 } else { -1.0 });
    let whole = kinds.names.clone();
    if !kinds.learn(refusal) && !kinds.divide(refusal, &whole) {
        return Ok(None);
    }
    let mut attempts = 0;
    let mut parts: Vec<(Vec<usize>, Brep)> = Vec::new();
    'divide: loop {
        let shares = kinds.shares();
        parts.retain(|(share, _)| shares.contains(share));
        for share in shares {
            if parts.iter().any(|(known, _)| *known == share) {
                continue;
            }
            let own = |f: FaceIx| kinds.group[f.0].is_some_and(|g| share.contains(&g));
            let own: Vec<_> = moves.iter().copied().filter(|&(f, _)| own(f)).collect();
            attempts += 1;
            if attempts > ATTEMPTS {
                let face = own.first().map_or(FaceIx(0), |&(face, _)| face);
                return Err(OffsetError::SearchExhausted { face });
            }
            let part = match moved(brep, &own, false) {
                Ok((part, _)) => part,
                Err(refusal) if kinds.learn(&refusal) => continue 'divide,
                Err(refusal) => {
                    // Made on a solid without what it meets, or cut anew;
                    // else its groups may do better one by one.
                    let foreign = kinds.named(&refusal).0;
                    let foreign = foreign.iter().any(|name| !share.contains(name));
                    let single = share.len() == 1;
                    let mut part = None;
                    if single {
                        part = moved(brep, &own, true).ok().map(|(part, _)| part);
                    }
                    if part.is_none() && (single || foreign) {
                        let others = kinds.names.iter().filter(|name| !share.contains(name));
                        let others: Vec<_> = others.map(|&name| kinds.faces(name)).collect();
                        part = without(brep, &others, &own, inward);
                    }
                    match part {
                        Some(part) => part,
                        None if kinds.divide(&refusal, &share) => continue 'divide,
                        None => return Ok(None),
                    }
                }
            };
            parts.push((share, part));
        }
        return Ok(Some(parts.into_iter().map(|(_, part)| part).collect()));
    }
}
