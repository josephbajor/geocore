//! Names of the faces of a shelled body.
//!
//! The facade journals exact face lineage for a shell (observed in
//! `tests::shells::facade_lineage_of_new_operations`): every kept face of
//! the source is `Split` into the face on its own surface and the wall
//! face offset from it, and the rim left where an open face was is
//! `DerivedFrom` that face. Each result face takes the name of its source
//! face; a face whose support differs from its source's (the offset wall:
//! the inner wall of an inward shell, the outer wall of an outward one)
//! gets [`NameStep::Shell`] appended, so walls are named by the face they
//! come from. When a support cannot be read, journal piece 0 keeps the
//! name. Faces without lineage use the geometric fallback of
//! [`super::propagate`]; several faces left with one name are
//! told apart as [`PieceNames`] says.

use std::collections::{BTreeSet, HashMap};

use kernel::{BodyId, ChangeJournal, FaceId, Part};

use super::propagate::{Edge, discriminate, face_lineage, geometric_match, same_support};
use super::{FaceName, FaceNames, NameStep, PieceNames};
use crate::feature::FeatureId;
use crate::geom::{GeomError, face_support, tolerance};

/// Name the faces of `body`, made by shell feature `feature` from a body
/// named `source`.
pub fn name_shell(
    part: &Part<'_>,
    rule: PieceNames,
    body: &BodyId,
    journal: &ChangeJournal,
    source: &FaceNames,
    feature: FeatureId,
) -> Result<FaceNames, GeomError> {
    let lineage = face_lineage(journal);
    // Lookup only.
    let mut by_result: HashMap<&FaceId, Vec<&Edge>> = HashMap::new();
    for edge in &lineage {
        by_result.entry(&edge.result).or_default().push(edge);
    }
    let mut base = Vec::new();
    for face in part.body(body.clone())?.faces()? {
        let edges = by_result.get(&face).map_or(&[][..], Vec::as_slice);
        let mut named: Vec<(&FaceName, usize)> = edges
            .iter()
            .enumerate()
            .filter_map(|(i, e)| source.name_of(&e.source).map(|name| (name, i)))
            .collect();
        named.sort();
        let name = match named
            .first()
            .and_then(|&(name, i)| Some((name, edges.get(i)?)))
        {
            Some((name, edge)) => {
                let kept = match (face_support(part, &face), face_support(part, &edge.source)) {
                    (Ok(own), Ok(from)) => same_support(own, from, tolerance(own.scale())),
                    _ => edge.split_index.is_none_or(|piece| piece == 0),
                };
                Some(if kept {
                    name.clone()
                } else {
                    name.with_step(NameStep::Shell(feature))
                })
            }
            None if edges.is_empty() => geometric_match(part, &face, &[source])?,
            None => None,
        };
        base.push((face, name, None));
    }
    Ok(discriminate(part, rule, base, BTreeSet::new(), None)?.0)
}
