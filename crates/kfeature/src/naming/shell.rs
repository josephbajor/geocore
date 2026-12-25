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
//! discriminated by [`NameStep::Split`] in geometric order.

use kernel::{BodyId, ChangeJournal, Part};

use super::propagate::{discriminate, face_lineage, geometric_match, same_support};
use super::{FaceName, FaceNames, NameStep};
use crate::feature::FeatureId;
use crate::geom::{GeomError, face_support, tolerance};

/// Name the faces of `body`, made by shell feature `feature` from a body
/// named `source`.
pub fn name_shell(
    part: &Part<'_>,
    body: &BodyId,
    journal: &ChangeJournal,
    source: &FaceNames,
    feature: FeatureId,
) -> Result<FaceNames, GeomError> {
    let lineage = face_lineage(journal);
    let mut base = Vec::new();
    for face in part.body(body.clone())?.faces()? {
        let edges: Vec<_> = lineage.iter().filter(|e| e.result == face).collect();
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
    discriminate(part, base, None)
}
