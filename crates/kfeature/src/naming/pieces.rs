//! Names of the pieces a face was split into, and the order of the bodies a
//! result falls into.
//!
//! Counting pieces by where they are ([`PieceNames::ByPosition`]) renumbers
//! them when an edit adds, removes or moves one. [`PieceNames::BySource`]
//! says instead what a piece borders on: [`NameStep::Beside`] holds the names
//! of neighbouring faces that together only this piece has. The piece of a
//! plate's top left of a slot is "the top beside the left side" however many
//! slots there are and wherever they lie.
//!
//! - The pieces of one face are a family: the faces whose names are equal up
//!   to the piece steps at their ends. An operation that splits a member, or
//!   joins two, names the whole family anew from its neighbours in the
//!   result, so the names do not tell in which order the cuts were made. A
//!   family of one has the name of the face.
//! - One neighbour that no other piece has is enough, the least of them by
//!   name (which is of the earliest feature); otherwise the neighbour that
//!   the fewest other pieces have is taken, and so on until none is left
//!   ([`distinguish`]).
//! - Pieces with the same neighbours cannot be told apart by them. They are
//!   counted by position, [`NameStep::Split`], among themselves only.
//!
//! Neighbours are named without their own piece steps, which keeps the names
//! finite. Bodies are ordered in the same way by the faces only they have.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use kernel::{FaceId, Part};

use super::{FaceName, FaceNames, NameStep};
use crate::geom::{GeomError, face_sort_key, lexicographic};

/// How a document names the pieces of split faces and orders the bodies of
/// one result.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Default)]
pub enum PieceNames {
    /// Pieces are numbered, and bodies ordered, by position alone. The rule
    /// of texts before version 8, which keep it.
    ByPosition,
    /// By the faces they border on or have, and by position only where those
    /// are the same. The default of new documents.
    #[default]
    BySource,
}

impl PieceNames {
    /// Every rule in a fixed order.
    pub const ALL: [PieceNames; 2] = [PieceNames::ByPosition, PieceNames::BySource];

    /// Stable spelling used by the text format.
    pub const fn name(self) -> &'static str {
        match self {
            PieceNames::ByPosition => "by-position",
            PieceNames::BySource => "by-source",
        }
    }

    /// Parse the stable spelling.
    pub fn from_name(name: &str) -> Option<PieceNames> {
        PieceNames::ALL.into_iter().find(|rule| rule.name() == name)
    }
}

/// For every set, the elements that together no other set has all of: the
/// least one that is in no other set, else a few chosen greedily, sorted.
/// When another set contains the whole of a set, what can be ruled out is
/// ruled out; equal sets get equal answers, and only they do.
pub(crate) fn distinguish<'a, T: Ord>(sets: &[BTreeSet<&'a T>]) -> Vec<Vec<&'a T>> {
    let mut holders: BTreeMap<&T, Vec<usize>> = BTreeMap::new();
    for (at, set) in sets.iter().enumerate() {
        for element in set {
            holders.entry(element).or_default().push(at);
        }
    }
    let of = |element: &T| holders.get(element).map_or(&[][..], Vec::as_slice);
    let choose = |(at, set): (usize, &BTreeSet<&'a T>)| {
        if let Some(own) = set.iter().find(|element| of(element).len() == 1) {
            return vec![*own];
        }
        let mut rivals: BTreeSet<usize> = (0..sets.len()).filter(|&other| other != at).collect();
        let mut chosen: Vec<&'a T> = Vec::new();
        while !rivals.is_empty() {
            let shared = |element: &T| of(element).iter().filter(|h| rivals.contains(h)).count();
            // The first of equals is the least.
            let Some((left, best)) = (set.iter())
                .map(|&element| (shared(element), element))
                .min_by_key(|(left, _)| *left)
            else {
                break;
            };
            if left == rivals.len() {
                break;
            }
            rivals = (of(best).iter().copied())
                .filter(|h| rivals.contains(h))
                .collect();
            chosen.push(best);
        }
        // An early choice can be made superfluous by the later ones.
        for index in (0..chosen.len()).rev() {
            let others = || (chosen.iter().enumerate()).filter(|(i, _)| *i != index);
            let has_others = |other: &BTreeSet<&T>| others().all(|(_, e)| other.contains(e));
            let still = (0..)
                .zip(sets)
                .filter(|(other, set)| *other != at && has_others(set))
                .count();
            if still == rivals.len() {
                chosen.remove(index);
            }
        }
        chosen.sort();
        chosen
    };
    sets.iter().enumerate().map(choose).collect()
}

/// Faces across the edges of `face`.
fn neighbours(part: &Part<'_>, face: &FaceId) -> Result<Vec<FaceId>, GeomError> {
    let mut out = Vec::new();
    for boundary in part.face(face.clone())?.loops() {
        for fin in part.loop_(boundary)?.fins() {
            for other in part.edge(part.fin(fin)?.edge())?.fins() {
                out.push(part.loop_(part.fin(other)?.loop_())?.face());
            }
        }
    }
    Ok(out)
}

/// The faces a reference to the face called `name` stands for: those that
/// carry the name or a piece of it, else the one face the piece has become
/// part of.
///
/// A piece recorded while its face was cut is not there when the face is
/// whole again. The face stands for it if it has every neighbour that told
/// the piece from the others; a piece told by its number was the first one,
/// as the only piece is. Anything else is unknown, and nothing is found: the
/// face that is left may be another piece, with this one gone.
pub(crate) fn resolve_piece(
    part: &Part<'_>,
    names: &FaceNames,
    name: &FaceName,
) -> Result<Vec<FaceId>, GeomError> {
    let found = names.resolve_pieces(name);
    if !found.is_empty() {
        return Ok(found);
    }
    let mut wholes = names.entries().iter().filter_map(|(face, carried)| {
        let carried = carried.as_ref()?;
        name.is_piece_of(carried).then_some((face, carried))
    });
    let (Some((face, whole)), None) = (wholes.next(), wholes.next()) else {
        return Ok(Vec::new());
    };
    let mut around: Option<BTreeSet<FaceName>> = None;
    for step in name.path.get(whole.path.len()..).unwrap_or_default() {
        let holds = match step {
            NameStep::Beside(witnesses) => {
                if around.is_none() {
                    let faces = neighbours(part, face)?;
                    let named = faces.iter().filter_map(|face| names.name_of(face));
                    around = Some(named.map(FaceName::coarse).collect());
                }
                let around = around.iter().flatten().collect::<BTreeSet<_>>();
                witnesses.iter().all(|witness| around.contains(witness))
            }
            step => *step == NameStep::Split(0),
        };
        if !holds {
            return Ok(Vec::new());
        }
    }
    Ok(vec![face.clone()])
}

/// What a list of references stands for. References to different pieces that
/// have become one face or edge name it once; the same reference twice stays
/// twice, for the facade to refuse.
pub(crate) struct Found<'a, R, T> {
    items: Vec<(&'a R, bool, T)>,
}

impl<'a, R: PartialEq, T: PartialEq> Found<'a, R, T> {
    pub(crate) const fn new() -> Self {
        Found { items: Vec::new() }
    }

    /// Add what `reference` stands for; `joined` if a piece it names is part
    /// of a whole face now.
    pub(crate) fn push(&mut self, reference: &'a R, joined: bool, item: T) {
        let known = |(other, was_joined, found): &(&R, bool, T)| {
            *found == item && *other != reference && (joined || *was_joined)
        };
        if !self.items.iter().any(known) {
            self.items.push((reference, joined, item));
        }
    }

    pub(crate) fn into_items(self) -> Vec<T> {
        self.items.into_iter().map(|(_, _, item)| item).collect()
    }
}

/// The families that names taken over from the operands put two faces of
/// one body into under the same name.
pub(crate) fn collisions(entries: &[(FaceId, Option<FaceName>)]) -> BTreeSet<FaceName> {
    // Lookup only.
    let mut count: HashMap<&FaceName, usize> = HashMap::new();
    let names = || entries.iter().filter_map(|(_, name)| name.as_ref());
    for name in names() {
        *count.entry(name).or_default() += 1;
    }
    names()
        .filter(|name| count.get(name).is_some_and(|&n| n > 1))
        .map(FaceName::whole)
        .collect()
}

/// Name every member of `families` among the faces of one body by what it
/// borders on. Other names stay.
pub(crate) fn name_families(
    part: &Part<'_>,
    entries: &mut [(FaceId, Option<FaceName>)],
    families: &BTreeSet<FaceName>,
) -> Result<(), GeomError> {
    if families.is_empty() {
        return Ok(());
    }
    // Lookup only.
    let place: HashMap<&FaceId, usize> = (entries.iter().enumerate())
        .map(|(at, (face, _))| (face, at))
        .collect();
    let name_at = |at: usize| entries.get(at).and_then(|(_, name)| name.as_ref());
    let mut members: BTreeMap<&FaceName, Vec<(usize, &FaceId)>> = BTreeMap::new();
    for (at, (face, name)) in entries.iter().enumerate() {
        if let Some(family) = name.as_ref().and_then(|name| families.get(&name.whole())) {
            members.entry(family).or_default().push((at, face));
        }
    }
    let mut given: Vec<(usize, FaceName)> = Vec::new();
    for (family, members) in members {
        if let [(only, _)] = members.as_slice() {
            given.push((*only, family.clone()));
            continue;
        }
        let around = (members.iter())
            .map(|(_, face)| {
                Ok((neighbours(part, face)?.iter())
                    .filter_map(|face| name_at(*place.get(face)?))
                    .filter(|name| !name.is_piece_of(family))
                    .map(FaceName::coarse)
                    .collect::<BTreeSet<_>>())
            })
            .collect::<Result<Vec<_>, GeomError>>()?;
        let sets: Vec<BTreeSet<&FaceName>> =
            around.iter().map(|set| set.iter().collect()).collect();
        let mut alike: BTreeMap<Vec<&FaceName>, Vec<(usize, &FaceId)>> = BTreeMap::new();
        for (key, member) in distinguish(&sets).into_iter().zip(&members) {
            alike.entry(key).or_default().push(*member);
        }
        for (key, pieces) in alike {
            let bare = key.is_empty();
            let name = if bare {
                family.clone()
            } else {
                family.with_step(NameStep::Beside(key.into_iter().cloned().collect()))
            };
            if let ([(only, _)], false) = (pieces.as_slice(), bare) {
                given.push((*only, name));
                continue;
            }
            let mut keyed = (pieces.into_iter())
                .map(|(at, face)| Ok((face_sort_key(part, face)?, at)))
                .collect::<Result<Vec<_>, GeomError>>()?;
            keyed.sort_by(|a, b| lexicographic(&a.0, &b.0));
            for (ordinal, (_, at)) in (0..).zip(keyed) {
                given.push((at, name.with_step(NameStep::Split(ordinal))));
            }
        }
    }
    for (at, name) in given {
        if let Some((_, slot)) = entries.get_mut(at) {
            *slot = Some(name);
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// By brute force: the answer rules out every set that can be ruled out,
    /// nothing in it is superfluous, and only equal sets share one.
    #[test]
    fn distinguishing_elements_rule_out_every_other_set() {
        let elements: Vec<u32> = (0..6).collect();
        let mut random = crate::tests::incremental::Random(7);
        for _ in 0..500 {
            let masks: Vec<u32> = (0..2 + random.below(5))
                .map(|_| u32::try_from(random.below(64)).expect("small"))
                .collect();
            let sets: Vec<BTreeSet<&u32>> = (masks.iter())
                .map(|mask| elements.iter().filter(|e| (mask >> **e) & 1 == 1).collect())
                .collect();
            let found = distinguish(&sets);
            for (i, key) in found.iter().enumerate() {
                assert!(key.iter().all(|e| sets[i].contains(e)) && key.is_sorted());
                let left = |key: &[&u32]| {
                    (0..sets.len())
                        .filter(|&j| j != i && key.iter().all(|e| sets[j].contains(e)))
                        .collect::<Vec<_>>()
                };
                let whole: Vec<&u32> = sets[i].iter().copied().collect();
                assert_eq!(left(key), left(&whole), "{masks:?}");
                for drop in 0..key.len() {
                    let mut fewer = key.clone();
                    fewer.remove(drop);
                    assert_ne!(left(&fewer), left(&whole), "{masks:?} {key:?}");
                }
                for (j, other) in found.iter().enumerate() {
                    assert_eq!(key == other, masks[i] == masks[j], "{masks:?}");
                }
            }
        }
    }
}
