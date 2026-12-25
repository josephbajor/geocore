//! Edge and vertex names derived from face names.
//!
//! An edge is named by the sorted set of its adjacent face names; a vertex
//! by the sorted set of face names of its incident edges. When several
//! entities share one set, ordinals follow the lexicographic order of the
//! smallest incident vertex position; entities without vertices (ring
//! edges) sort last and ties keep the facade's deterministic body order.
//! An entity touching an unnamed face is itself unnamed.

use std::collections::HashMap;
use std::fmt;

use kernel::{BodyId, EdgeId, Part, Point3, VertexId};

use super::{EdgeName, FaceName, FaceNames, NameError, VertexName};
use crate::geom::{GeomError, lexicographic};

pub(super) fn join(faces: &[FaceName], f: &mut fmt::Formatter<'_>) -> fmt::Result {
    for (i, face) in faces.iter().enumerate() {
        if i > 0 {
            f.write_str("&")?;
        }
        write!(f, "{face}")?;
    }
    Ok(())
}

impl fmt::Display for EdgeName {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("edge[")?;
        join(&self.faces, f)?;
        write!(f, "]#{}", self.ordinal)
    }
}

impl fmt::Display for VertexName {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("vertex[")?;
        join(&self.faces, f)?;
        write!(f, "]#{}", self.ordinal)
    }
}

type Keyed<T> = (T, Option<Vec<FaceName>>, Option<[f64; 3]>);

fn assign<T, N>(
    items: Vec<Keyed<T>>,
    make: impl Fn(Vec<FaceName>, u32) -> N,
) -> Vec<(T, Option<N>)> {
    // Lookup only: carriers of each face set, in body order.
    let mut groups: HashMap<&[FaceName], Vec<usize>> = HashMap::new();
    for (index, (_, faces, _)) in items.iter().enumerate() {
        if let Some(faces) = faces {
            groups.entry(faces).or_default().push(index);
        }
    }
    let mut ordinals = vec![0; items.len()];
    for mut group in groups.into_values() {
        let key = |&index: &usize| items.get(index).and_then(|item| item.2);
        group.sort_by(|a, b| match (key(a), key(b)) {
            (Some(a), Some(b)) => lexicographic(&a, &b),
            (a, b) => b.is_some().cmp(&a.is_some()),
        });
        for (ordinal, index) in (0..).zip(group) {
            if let Some(slot) = ordinals.get_mut(index) {
                *slot = ordinal;
            }
        }
    }
    (items.into_iter().zip(ordinals))
        .map(|((id, faces, _), ordinal)| (id, faces.map(|faces| make(faces, ordinal))))
        .collect()
}

fn min_position(positions: &[Point3]) -> Option<[f64; 3]> {
    positions
        .iter()
        .map(|p| [p.x, p.y, p.z])
        .min_by(lexicographic)
}

fn edge_faces(
    part: &Part<'_>,
    edge: &EdgeId,
    names: &FaceNames,
) -> Result<Option<Vec<FaceName>>, GeomError> {
    let mut faces = Vec::new();
    for fin in part.edge(edge.clone())?.fins() {
        let face = part.loop_(part.fin(fin)?.loop_())?.face();
        match names.name_of(&face) {
            Some(name) => faces.push(name.clone()),
            None => return Ok(None),
        }
    }
    faces.sort();
    faces.dedup();
    Ok(Some(faces))
}

/// Name every edge of `body`, in body edge order.
pub fn edge_names(
    part: &Part<'_>,
    body: &BodyId,
    names: &FaceNames,
) -> Result<Vec<(EdgeId, Option<EdgeName>)>, GeomError> {
    let mut items = Vec::new();
    for edge in part.body(body.clone())?.edges()? {
        let faces = edge_faces(part, &edge, names)?;
        let mut positions = Vec::new();
        for vertex in part.edge(edge.clone())?.vertices().into_iter().flatten() {
            positions.push(part.vertex(vertex)?.position()?);
        }
        let key = min_position(&positions);
        items.push((edge, faces, key));
    }
    Ok(assign(items, |faces, ordinal| EdgeName { faces, ordinal }))
}

/// Name every vertex of `body`, in body vertex order.
pub fn vertex_names(
    part: &Part<'_>,
    body: &BodyId,
    names: &FaceNames,
) -> Result<Vec<(VertexId, Option<VertexName>)>, GeomError> {
    let mut incident: Vec<(VertexId, Option<Vec<FaceName>>)> = part
        .body(body.clone())?
        .vertices()?
        .map(|vertex| (vertex, Some(Vec::new())))
        .collect();
    // Lookup only.
    let place: HashMap<VertexId, usize> = (incident.iter().enumerate())
        .map(|(at, (vertex, _))| (vertex.clone(), at))
        .collect();
    for edge in part.body(body.clone())?.edges()? {
        let faces = edge_faces(part, &edge, names)?;
        for vertex in part.edge(edge.clone())?.vertices().into_iter().flatten() {
            let slot = place.get(&vertex).and_then(|&at| incident.get_mut(at));
            let Some((_, slot)) = slot else {
                continue;
            };
            match (&faces, slot.as_mut()) {
                (Some(faces), Some(set)) => set.extend(faces.iter().cloned()),
                _ => *slot = None,
            }
        }
    }
    let mut items = Vec::with_capacity(incident.len());
    for (vertex, faces) in incident {
        let faces = faces.map(|mut set| {
            set.sort();
            set.dedup();
            set
        });
        let position = part.vertex(vertex.clone())?.position()?;
        items.push((vertex, faces, Some([position.x, position.y, position.z])));
    }
    Ok(assign(items, |faces, ordinal| VertexName {
        faces,
        ordinal,
    }))
}

/// Resolve a name among `(id, name)` entries to its unique carrier.
pub fn resolve_unique<T: Clone, N: PartialEq + fmt::Display>(
    entries: &[(T, Option<N>)],
    name: &N,
) -> Result<T, NameError> {
    let mut found = entries
        .iter()
        .filter(|(_, carried)| carried.as_ref() == Some(name));
    match (found.next(), found.count()) {
        (Some((id, _)), 0) => Ok(id.clone()),
        (None, _) => Err(NameError::Dangling(name.to_string())),
        (Some(_), extra) => Err(NameError::Ambiguous {
            name: name.to_string(),
            count: extra + 1,
        }),
    }
}
