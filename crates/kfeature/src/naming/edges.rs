//! Persistent edge references for blend features.
//!
//! An [`EdgeRef`] names an edge by the persistent names of the two faces
//! it separates. A face name matches the face carrying it and every split
//! piece of it ([`FaceNames::resolve_pieces`]), so a reference survives an
//! upstream change that splits one of the faces; and the name of a piece
//! matches the whole face once that is no longer split, if the face borders
//! on what told the piece from the others. When the two faces share
//! several edges (the two rims of a hole through a plate face pair, two
//! circles where a revolved groove meets one cylinder), `nth` picks one in
//! a deterministic geometric order: edges sorted lexicographically by a
//! key point in model space (the midpoint of a bounded edge's vertices,
//! the center of a vertex-less ring edge's circle). Keys closer than the
//! model tolerance cannot be ordered and report [`EdgeRefError::Ambiguous`].

use std::collections::HashSet;
use std::fmt;

use kernel::{AnalyticCurve, EdgeId, FaceId, Part, Point3};

use super::pieces::resolve_piece;
use super::{FaceName, FaceNames};
use crate::geom::{GeomError, lexicographic, tolerance};

/// Persistent reference to one edge of a body.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct EdgeRef {
    /// Names of the two faces the edge separates (sorted; equal for a seam
    /// on one face).
    pub faces: [FaceName; 2],
    /// Which of several edges the two faces share, in geometric order;
    /// `None` requires the edge to be the only one.
    pub nth: Option<u32>,
}

impl EdgeRef {
    /// The only edge between faces `a` and `b`.
    pub fn between(a: FaceName, b: FaceName) -> EdgeRef {
        EdgeRef {
            faces: sorted(a, b),
            nth: None,
        }
    }

    /// Edge `nth` (0-based, geometric order) between faces `a` and `b`.
    pub fn nth(a: FaceName, b: FaceName, nth: u32) -> EdgeRef {
        EdgeRef {
            faces: sorted(a, b),
            nth: Some(nth),
        }
    }
}

fn sorted(a: FaceName, b: FaceName) -> [FaceName; 2] {
    if b < a { [b, a] } else { [a, b] }
}

impl fmt::Display for EdgeRef {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let [a, b] = &self.faces;
        write!(f, "edge-ref[{a}&{b}]")?;
        if let Some(nth) = self.nth {
            write!(f, "#{nth}")?;
        }
        Ok(())
    }
}

/// Why an [`EdgeRef`] did not resolve.
#[derive(Debug, Clone, PartialEq)]
pub enum EdgeRefError {
    /// No face of the body carries this name (or a split piece of it).
    NoSuchFace(FaceName),
    /// The faces exist but share fewer edges than the reference needs:
    /// `count` edges, `nth` requested (`None`: any).
    NoSuchEdge {
        /// The reference.
        edge: EdgeRef,
        /// Edges the two faces share.
        count: usize,
    },
    /// Several edges qualify and the reference does not pick one, or two
    /// candidates cannot be ordered (coincident keys).
    Ambiguous {
        /// The reference.
        edge: EdgeRef,
        /// Edges the two faces share.
        count: usize,
    },
    /// A facade geometry read failed.
    Geometry(GeomError),
}

impl fmt::Display for EdgeRefError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for EdgeRefError {}

impl From<GeomError> for EdgeRefError {
    fn from(error: GeomError) -> Self {
        EdgeRefError::Geometry(error)
    }
}

impl From<kernel::Error> for EdgeRefError {
    fn from(error: kernel::Error) -> Self {
        EdgeRefError::Geometry(GeomError::Kernel(error))
    }
}

/// Faces adjacent to an edge through its fins, in fin order.
fn edge_faces(part: &Part<'_>, edge: &EdgeId) -> Result<Vec<FaceId>, EdgeRefError> {
    let mut faces = Vec::new();
    for fin in part.edge(edge.clone())?.fins() {
        faces.push(part.loop_(part.fin(fin)?.loop_())?.face());
    }
    Ok(faces)
}

/// Geometric order key of an edge.
fn edge_key(part: &Part<'_>, edge: &EdgeId) -> Result<[f64; 3], EdgeRefError> {
    let view = part.edge(edge.clone())?;
    let mut positions: Vec<Point3> = Vec::new();
    for vertex in view.vertices().into_iter().flatten() {
        positions.push(part.vertex(vertex)?.position()?);
    }
    match positions.as_slice() {
        [p] => return Ok([p.x, p.y, p.z]),
        [p, q] => {
            let m = (*p + *q) * 0.5;
            return Ok([m.x, m.y, m.z]);
        }
        _ => {}
    }
    let curve = view.curve().ok_or(GeomError::Degenerate)?;
    match part.curve(curve)?.analytic() {
        Some(AnalyticCurve::Circle { frame, .. } | AnalyticCurve::Ellipse { frame, .. }) => {
            let c = frame.origin();
            Ok([c.x, c.y, c.z])
        }
        _ => Err(GeomError::Degenerate.into()),
    }
}

/// Edges between the faces of the body with these `names` that `reference`
/// names, in the geometric order `nth` counts in.
pub fn edges_between(
    part: &Part<'_>,
    names: &FaceNames,
    reference: &EdgeRef,
) -> Result<Vec<EdgeId>, EdgeRefError> {
    let [a, b] = &reference.faces;
    let pieces_a = resolve_piece(part, names, a)?;
    if pieces_a.is_empty() {
        return Err(EdgeRefError::NoSuchFace(a.clone()));
    }
    let pieces_b = resolve_piece(part, names, b)?;
    if pieces_b.is_empty() {
        return Err(EdgeRefError::NoSuchFace(b.clone()));
    }
    // Every edge sought bounds a piece of `a`, so only their loops are
    // walked, not the whole body.
    let mut keyed: Vec<([f64; 3], EdgeId)> = Vec::new();
    let mut seen: HashSet<EdgeId> = HashSet::new();
    for face in &pieces_a {
        for boundary in part.face(face.clone())?.loops() {
            for fin in part.loop_(boundary)?.fins() {
                let edge = part.fin(fin)?.edge();
                if !seen.insert(edge.clone()) {
                    continue;
                }
                let faces = edge_faces(part, &edge)?;
                let [f, g] = faces.as_slice() else { continue };
                let matches = (pieces_a.contains(f) && pieces_b.contains(g))
                    || (pieces_a.contains(g) && pieces_b.contains(f));
                if matches {
                    keyed.push((edge_key(part, &edge)?, edge));
                }
            }
        }
    }
    keyed.sort_by(|x, y| lexicographic(&x.0, &y.0));
    let scale = keyed
        .iter()
        .flat_map(|(key, _)| key.iter())
        .fold(0.0_f64, |m, v| m.max(v.abs()));
    let tol = tolerance(scale);
    let tied = keyed.windows(2).any(|pair| match pair {
        [x, y] => (0..3).all(|i| (x.0[i] - y.0[i]).abs() <= tol),
        _ => false,
    });
    if tied {
        return Err(EdgeRefError::Ambiguous {
            edge: reference.clone(),
            count: keyed.len(),
        });
    }
    Ok(keyed.into_iter().map(|(_, edge)| edge).collect())
}

/// Resolve an [`EdgeRef`] on the body with these `names`.
pub fn resolve_edge_ref(
    part: &Part<'_>,
    names: &FaceNames,
    reference: &EdgeRef,
) -> Result<EdgeId, EdgeRefError> {
    let edges = edges_between(part, names, reference)?;
    let count = edges.len();
    match reference.nth {
        None => {
            let mut edges = edges.into_iter();
            match (edges.next(), edges.next()) {
                (Some(edge), None) => Ok(edge),
                (None, _) => Err(EdgeRefError::NoSuchEdge {
                    edge: reference.clone(),
                    count,
                }),
                (Some(_), Some(_)) => Err(EdgeRefError::Ambiguous {
                    edge: reference.clone(),
                    count,
                }),
            }
        }
        // The count was among the edges of a piece, not of the whole face.
        Some(_)
            if count > 0
                && (reference.faces.iter()).any(|face| names.resolve_pieces(face).is_empty()) =>
        {
            Err(EdgeRefError::Ambiguous {
                edge: reference.clone(),
                count,
            })
        }
        Some(nth) => usize::try_from(nth)
            .ok()
            .and_then(|nth| edges.into_iter().nth(nth))
            .ok_or_else(|| EdgeRefError::NoSuchEdge {
                edge: reference.clone(),
                count,
            }),
    }
}
