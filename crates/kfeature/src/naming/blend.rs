//! Names of the faces of a chamfered or filleted body.
//!
//! The facade builds a blend as a new body; the faces the blend trims are
//! named by [`propagate`] from the journal's face lineage to the source
//! (observed: every trimmed face has one), else by the geometric fallback
//! (their supports are unchanged). Every face left unnamed is a blend
//! face. It is assigned to
//! the blended edge whose two referenced faces (or their split pieces) it
//! shares edges with; when several edges qualify (two edges between the
//! same faces), to the one nearest its domain-center point. A face
//! touching no blended edge's pair, or a tie, stays unnamed. Several faces assigned one edge
//! (a blend split by other geometry) get [`NameStep::Split`]
//! discriminators in geometric order.

use kernel::{AnalyticCurve, BodyId, ChangeJournal, EdgeId, FaceId, Part, Point3, Vec3};

use super::propagate::{discriminate, propagate};
use super::{FaceName, FaceNames, FaceRole};
use crate::feature::FeatureId;
use crate::geom::{GeomError, face_point, tolerance};

/// Model-space shape of a blended edge, read before the blend.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum EdgeShape {
    /// Straight segment between two vertices.
    Segment(Point3, Point3),
    /// Circle (or an arc of it).
    Circle {
        /// Center.
        center: Point3,
        /// Unit normal of the circle's plane.
        normal: Vec3,
        /// Radius.
        radius: f64,
    },
    /// Any other edge, by one point on it.
    Point(Point3),
}

impl EdgeShape {
    /// Shape of a facade edge.
    pub fn of(part: &Part<'_>, edge: &EdgeId) -> Result<EdgeShape, GeomError> {
        let view = part.edge(edge.clone())?;
        let mut ends: Vec<Point3> = Vec::new();
        for vertex in view.vertices().into_iter().flatten() {
            ends.push(part.vertex(vertex)?.position()?);
        }
        let analytic = match view.curve() {
            Some(curve) => part.curve(curve)?.analytic(),
            None => None,
        };
        Ok(match (analytic, ends.as_slice()) {
            (Some(AnalyticCurve::Line { .. }), [p, q]) => EdgeShape::Segment(*p, *q),
            (Some(AnalyticCurve::Circle { frame, radius }), _) => EdgeShape::Circle {
                center: frame.origin(),
                normal: frame.z(),
                radius,
            },
            (Some(AnalyticCurve::Ellipse { frame, .. }), []) => EdgeShape::Point(frame.origin()),
            (_, [p, ..]) => EdgeShape::Point(*p),
            _ => return Err(GeomError::Degenerate),
        })
    }

    /// Distance from `p` to the shape.
    pub fn distance(&self, p: Point3) -> f64 {
        match *self {
            EdgeShape::Segment(a, b) => {
                let ab = b - a;
                let length2 = ab.dot(ab);
                let t = if length2 > 0.0 {
                    ((p - a).dot(ab) / length2).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                (p - (a + ab * t)).norm()
            }
            EdgeShape::Circle {
                center,
                normal,
                radius,
            } => {
                let offset = p - center;
                let height = offset.dot(normal);
                let radial = (offset - normal * height).norm();
                ((radial - radius) * (radial - radius) + height * height).sqrt()
            }
            EdgeShape::Point(q) => (p - q).norm(),
        }
    }
}

/// One blended edge: the names its reference gave and its shape.
#[derive(Debug, Clone)]
pub struct BlendedEdge {
    /// Names of the two faces the edge separated.
    pub faces: [FaceName; 2],
    /// Shape before the blend.
    pub shape: EdgeShape,
}

/// Faces sharing an edge with `face`.
fn neighbours(part: &Part<'_>, face: &FaceId) -> Result<Vec<FaceId>, GeomError> {
    let mut out: Vec<FaceId> = Vec::new();
    for loop_id in part.face(face.clone())?.loops() {
        for fin in part.loop_(loop_id)?.fins() {
            let edge = part.fin(fin)?.edge();
            for other in part.edge(edge)?.fins() {
                let owner = part.loop_(part.fin(other)?.loop_())?.face();
                if &owner != face && !out.contains(&owner) {
                    out.push(owner);
                }
            }
        }
    }
    Ok(out)
}

/// Name the faces of `body`, made by blend feature `feature` from a body
/// named `source`; `edges[i]` is the feature's edge reference `i`.
pub fn name_blend(
    part: &Part<'_>,
    body: &BodyId,
    journal: &ChangeJournal,
    source: &FaceNames,
    feature: FeatureId,
    edges: &[BlendedEdge],
) -> Result<FaceNames, GeomError> {
    let inherited = propagate(part, body, journal, &[source], None)?.names;
    let mut base: Vec<(FaceId, Option<FaceName>, Option<u32>)> = Vec::new();
    for (face, name) in inherited.entries() {
        if name.is_some() {
            base.push((face.clone(), name.clone(), None));
            continue;
        }
        let around = neighbours(part, face)?;
        let touches = |name: &FaceName| {
            inherited
                .resolve_pieces(name)
                .iter()
                .any(|piece| around.contains(piece))
        };
        let candidates: Vec<usize> = (0..edges.len())
            .filter(|&i| edges[i].faces.iter().all(touches))
            .collect();
        let role = match candidates.as_slice() {
            [] => None,
            [only] => Some(*only),
            _ => nearest(part, face, edges, &candidates)?,
        };
        let name = role
            .and_then(|i| u32::try_from(i).ok())
            .map(|i| FaceName::new(feature, FaceRole::Blend(i)));
        base.push((face.clone(), name, None));
    }
    discriminate(part, base, None)
}

/// The candidate edge nearest the face's domain-center point, `None` on a
/// tie within the model tolerance.
fn nearest(
    part: &Part<'_>,
    face: &FaceId,
    edges: &[BlendedEdge],
    candidates: &[usize],
) -> Result<Option<usize>, GeomError> {
    let p = face_point(part, face)?;
    let tol = tolerance(p.x.abs().max(p.y.abs()).max(p.z.abs()));
    let mut scored: Vec<(f64, usize)> = candidates
        .iter()
        .map(|&i| (edges[i].shape.distance(p), i))
        .collect();
    scored.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    Ok(match scored.as_slice() {
        [(_, i)] => Some(*i),
        [(d0, i), (d1, _), ..] if d1 - d0 > tol => Some(*i),
        _ => None,
    })
}
