//! Names of the faces of a chamfered or filleted body.
//!
//! The facade builds a blend as a new body and says what every face of it
//! comes from. A face the blend trims keeps its name, by [`propagate`] from
//! the journal's lineage, else by the geometric fallback (its support is
//! unchanged). A face made from blended edges is [`FaceRole::Blend`]`(i)` for
//! the first of them in the feature's list; the patch where blends meet at a
//! vertex is named by the first edge ending there, with
//! [`NameStep::Corner`]. Several faces with one name (a blend split by other
//! geometry, the two ends of an edge) are told apart as [`PieceNames`] says.

use std::collections::HashMap;

use kernel::{BlendCreated, BlendSource, EdgeId, FaceId, Part, VertexId};

use super::propagate::{discriminate, propagate};
use super::{FaceName, FaceNames, FaceRole, NameStep, PieceNames};
use crate::feature::FeatureId;
use crate::geom::GeomError;

/// Name the faces of `created`, made by blend feature `feature` from the body
/// named `source`; `edges[i]` is the feature's edge reference `i` there.
pub(crate) fn name_blend(
    part: &Part<'_>,
    rule: PieceNames,
    created: &BlendCreated,
    source: &FaceNames,
    feature: FeatureId,
    edges: &[EdgeId],
) -> Result<FaceNames, GeomError> {
    let inherited = propagate(
        part,
        rule,
        &created.body(),
        created.journal(),
        &[source],
        None,
    )?;
    // Lookup only.
    let mut position: HashMap<&EdgeId, u32> = HashMap::new();
    for (i, edge) in (0..).zip(edges) {
        // References that have come to name one edge: the first counts.
        position.entry(edge).or_insert(i);
    }
    let mut at_vertex: HashMap<VertexId, u32> = HashMap::new();
    for (i, edge) in (0..).zip(edges) {
        for vertex in part.edge(edge.clone())?.vertices().into_iter().flatten() {
            at_vertex.entry(vertex).or_insert(i);
        }
    }
    let made: HashMap<&FaceId, &[BlendSource]> = (created.faces().iter())
        .map(|face| (face.face(), face.sources()))
        .collect();
    let base = (inherited.names.entries().iter())
        .map(|(face, name)| {
            let sources = made.get(face).copied().unwrap_or_default();
            let blend = |i| FaceName::new(feature, FaceRole::Blend(i));
            let edge = sources.iter().filter_map(|source| match source {
                BlendSource::Edge(edge) => position.get(edge).copied(),
                _ => None,
            });
            let corner = sources.iter().filter_map(|source| match source {
                BlendSource::Vertex(vertex) => at_vertex.get(vertex).copied(),
                _ => None,
            });
            let name = name
                .clone()
                .or_else(|| edge.min().map(blend))
                .or_else(|| corner.min().map(|i| blend(i).with_step(NameStep::Corner)));
            (face.clone(), name, None)
        })
        .collect();
    Ok(discriminate(part, rule, base, inherited.families, None)?.0)
}
