//! Topology normalization into the [`crate::brep`] conventions.
//!
//! Other systems describe the same solid with different boundary structure:
//! seam edges on periodic faces, closed edges with one vertex on full circles
//! and ellipses, edges split at vertices that carry no geometric meaning,
//! periodic faces split in several pieces, degenerate pole edges and
//! vertex-only loops, and edge ranges in either parameter direction.
//! [`normalize`] rewrites such a boundary by general topological operations
//! into the neutral form's conventions:
//!
//! 1. **Range normalization.** Every bounded edge is re-derived from its vertex
//!    positions: lines run toward increasing arc length, circle and ellipse
//!    arcs get one continuous increasing window starting in `[0, 2π)`. The
//!    sweep direction of an input conic edge is the sign of
//!    `range.1 - range.0` (input `range.0` belongs to `vertices[0]`); edges
//!    whose direction flips get every use flipped. A straight edge whose two
//!    ends are one vertex and whose stated range is empty is a *point edge*
//!    (a degenerate pole edge, or a vertex-only loop as the STEP reader
//!    represents it).
//!    An arc of a general intersection curve keeps its stated window (the
//!    curve may pass through one point twice, so the vertices alone do not
//!    fix it), settled onto its vertices and reduced by the curve's period.
//! 2. **Apex refusal.** A face on a cone that has a vertex at the apex reaches
//!    the apex, which the neutral form cannot hold: typed refusal
//!    [`NormalizeError::ConeApex`].
//! 3. **Point edges** are deleted from their loops; loops left empty (vertex
//!    loops) are dropped.
//! 4. **Split periodic faces.** Two faces of one shell on equal cylinder,
//!    cone, sphere, or torus carriers with the same sense that share an edge
//!    are one face cut by another system; their loops are joined (the shared
//!    edges become seams of the joined face).
//! 5. **Seam removal.** An edge used twice by one face (necessarily in opposite
//!    senses) is deleted and the face's loops are re-linked with the half-edge
//!    rule `next(x) := next(twin(next(x)))`, which splits one loop into two or
//!    joins two loops into one as the seam dictates. A sphere or torus face
//!    left without loops covers its whole carrier.
//! 6. **Redundant vertex merge.** A vertex joining exactly two distinct edges
//!    whose geometry continues across it on one carrier is removed and the two
//!    edges become one (on the first edge's carrier) in every loop. Two
//!    intersection curves are one carrier when [`crate::ssi::canon::compare`]
//!    certifies them the same component, however each is parametrized.
//! 7. **Closed edges.** A full-turn edge on a closed carrier whose start and end
//!    are one vertex that nothing else uses becomes an [`EdgeSpan::Ring`].
//! 8. **Compaction.** Unused vertices, edges, curves, surfaces and merged faces
//!    are dropped preserving the input order of the survivors.
//!
//! The result is validated (manifold edge uses, chained loops, no cone face
//! enclosing its apex) before it is returned; anything that cannot be
//! normalized is a typed [`NormalizeError`]. Error indices refer to the input
//! [`Brep`].

use core::fmt;

use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, EdgeIx, EdgeSpan, EdgeUse, FaceIx, VertexIx,
};
use kcore::tolerance::Tolerances;
use kgeom::vec::Point3;
use ktopo::entity::Sense;

mod curves;
mod faces;
mod finish;
mod freeform;
mod merge;
#[cfg(test)]
mod tests;

/// Why a boundary could not be brought into the neutral conventions.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum NormalizeError {
    /// An index in the input refers past the end of its table.
    IndexOutOfRange {
        /// Which table the index refers to.
        table: &'static str,
        /// The offending index.
        index: usize,
    },
    /// A face is not a member of exactly one shell.
    FaceMembership {
        /// The face.
        face: FaceIx,
        /// Number of shells listing it.
        shells: usize,
    },
    /// A coordinate or parameter is not finite.
    NonFinite {
        /// What carried the value.
        what: &'static str,
    },
    /// A bounded edge's vertex is farther from its carrier than the tolerance.
    VertexOffCurve {
        /// The edge.
        edge: EdgeIx,
        /// The vertex.
        vertex: VertexIx,
        /// Distance from the carrier in metres.
        distance: f64,
    },
    /// A bounded edge has (numerically) zero length or coincident vertices.
    DegenerateEdge {
        /// The edge.
        edge: EdgeIx,
    },
    /// An edge's stated range disagrees with its vertex positions.
    InconsistentRange {
        /// The edge.
        edge: EdgeIx,
    },
    /// A straight edge starts and ends at the same vertex but states a
    /// non-empty range.
    ClosedLine {
        /// The edge.
        edge: EdgeIx,
    },
    /// A closed circle or ellipse edge's vertex is also used by other edges.
    ClosedEdgeShared {
        /// The edge.
        edge: EdgeIx,
        /// Its vertex.
        vertex: VertexIx,
    },
    /// An edge lies on a carrier class normalization does not rewrite.
    CarrierClass {
        /// The edge.
        edge: EdgeIx,
    },
    /// A bounded circle or ellipse arc (after merging) spans a full turn or
    /// more.
    ArcTooLong {
        /// The edge.
        edge: EdgeIx,
    },
    /// An edge is not used exactly twice.
    UseCount {
        /// The edge.
        edge: EdgeIx,
        /// Number of uses found.
        uses: usize,
    },
    /// An edge's two uses have the same sense.
    SameSenseUses {
        /// The edge.
        edge: EdgeIx,
    },
    /// A loop is empty, does not chain end-to-start, or mixes a ring edge
    /// with other edges.
    BrokenLoop {
        /// The face owning the loop.
        face: FaceIx,
    },
    /// A face other than a whole sphere or torus has no loop left.
    EmptyFace {
        /// The face.
        face: FaceIx,
    },
    /// A degree-two vertex whose edges are not consecutive in some loop.
    MergeMismatch {
        /// The vertex.
        vertex: VertexIx,
    },
    /// A cone face reaches its cone's apex (a vertex there, or boundary loops
    /// that enclose it). The neutral form requires cone faces to stay away
    /// from the apex, so full cones cannot be represented yet.
    ConeApex {
        /// The face (an input face index).
        face: FaceIx,
        /// The apex position in metres.
        apex: Point3,
    },
}

impl fmt::Display for NormalizeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::IndexOutOfRange { table, index } => {
                write!(f, "index {index} out of range for {table}")
            }
            Self::FaceMembership { face, shells } => {
                write!(f, "face {} is listed by {shells} shells", face.0)
            }
            Self::NonFinite { what } => write!(f, "non-finite {what}"),
            Self::VertexOffCurve {
                edge,
                vertex,
                distance,
            } => write!(
                f,
                "vertex {} lies {distance:e} m off the carrier of edge {}",
                vertex.0, edge.0
            ),
            Self::DegenerateEdge { edge } => write!(f, "edge {} is degenerate", edge.0),
            Self::InconsistentRange { edge } => {
                write!(f, "edge {} range disagrees with its vertices", edge.0)
            }
            Self::ClosedLine { edge } => write!(f, "straight edge {} is closed", edge.0),
            Self::ClosedEdgeShared { edge, vertex } => write!(
                f,
                "closed edge {} shares its vertex {} with other edges",
                edge.0, vertex.0
            ),
            Self::CarrierClass { edge } => {
                write!(
                    f,
                    "edge {} lies on a carrier class that is not normalized",
                    edge.0
                )
            }
            Self::ArcTooLong { edge } => write!(f, "arc edge {} spans a full turn", edge.0),
            Self::UseCount { edge, uses } => {
                write!(f, "edge {} is used {uses} times, expected 2", edge.0)
            }
            Self::SameSenseUses { edge } => {
                write!(f, "edge {} is used twice in the same sense", edge.0)
            }
            Self::BrokenLoop { face } => write!(f, "face {} has a broken loop", face.0),
            Self::EmptyFace { face } => write!(f, "face {} has no loop", face.0),
            Self::MergeMismatch { vertex } => write!(
                f,
                "edges at degree-two vertex {} are not consecutive in a loop",
                vertex.0
            ),
            Self::ConeApex { face, apex } => write!(
                f,
                "face {} reaches the apex ({}, {}, {}) of its cone, which the neutral form cannot hold",
                face.0, apex.x, apex.y, apex.z
            ),
        }
    }
}

impl std::error::Error for NormalizeError {}

/// A normalized form with the provenance of its faces.
#[derive(Debug, Clone, PartialEq)]
pub struct Normalized {
    /// The form in the neutral conventions.
    pub brep: Brep,
    /// For each output face, the lowest-index input face it was made from
    /// (split periodic faces joined into one face map to their first piece).
    pub face_origin: Vec<FaceIx>,
}

/// Bring `brep` into the [`crate::brep`] conventions (see the module docs).
///
/// `tolerances.linear()` bounds vertex-to-carrier distances, coincidence of
/// carriers when merging edges and faces, and agreement of stated ranges.
pub fn normalize(brep: &Brep, tolerances: Tolerances) -> Result<Brep, NormalizeError> {
    normalize_traced(brep, tolerances).map(|n| n.brep)
}

/// [`normalize`], also reporting which input face each output face comes
/// from.
pub fn normalize_traced(brep: &Brep, tolerances: Tolerances) -> Result<Normalized, NormalizeError> {
    validate_indices(brep)?;
    let mut work = Work {
        tol: tolerances.linear(),
        brep,
        edges: brep.edges.clone(),
        alive: vec![true; brep.edges.len()],
        point: vec![false; brep.edges.len()],
        faces: brep.faces.clone(),
        face_alive: vec![true; brep.faces.len()],
    };
    work.normalize_ranges()?;
    work.check_apex()?;
    work.drop_point_edges()?;
    work.merge_split_faces();
    work.check_use_counts()?;
    for face in 0..work.faces.len() {
        if work.face_alive[face] {
            work.remove_seams(face)?;
        }
    }
    work.merge_redundant_vertices()?;
    work.close_rings()?;
    work.validate()?;
    work.check_cone_windings()?;
    Ok(work.compact())
}

fn validate_indices(brep: &Brep) -> Result<(), NormalizeError> {
    let oob = |table, index| NormalizeError::IndexOutOfRange { table, index };
    for v in &brep.vertices {
        if !finite3(v.point) {
            return Err(NormalizeError::NonFinite {
                what: "vertex point",
            });
        }
    }
    for e in &brep.edges {
        if e.curve.0 >= brep.curves.len() {
            return Err(oob("curves", e.curve.0));
        }
        if let EdgeSpan::Bounded { range, vertices } = e.span {
            if !range.0.is_finite() || !range.1.is_finite() {
                return Err(NormalizeError::NonFinite { what: "edge range" });
            }
            for v in vertices {
                if v.0 >= brep.vertices.len() {
                    return Err(oob("vertices", v.0));
                }
            }
        }
    }
    for f in &brep.faces {
        if f.surface.0 >= brep.surfaces.len() {
            return Err(oob("surfaces", f.surface.0));
        }
        for l in &f.loops {
            for u in &l.uses {
                if u.edge.0 >= brep.edges.len() {
                    return Err(oob("edges", u.edge.0));
                }
            }
        }
    }
    let mut membership = vec![0usize; brep.faces.len()];
    for solid in &brep.solids {
        for shell in core::iter::once(&solid.outer).chain(&solid.cavities) {
            for f in &shell.faces {
                let slot = membership.get_mut(f.0).ok_or(oob("faces", f.0))?;
                *slot += 1;
            }
        }
    }
    if let Some((face, &shells)) = membership.iter().enumerate().find(|(_, n)| **n != 1) {
        return Err(NormalizeError::FaceMembership {
            face: FaceIx(face),
            shells,
        });
    }
    Ok(())
}

fn finite3(p: Point3) -> bool {
    p.x.is_finite() && p.y.is_finite() && p.z.is_finite()
}

/// Mutable state of one normalization; tables keep input indexing until
/// [`Work::compact`].
struct Work<'a> {
    tol: f64,
    brep: &'a Brep,
    edges: Vec<BrepEdge>,
    alive: Vec<bool>,
    /// Point edges (zero-length straight edges on one vertex).
    point: Vec<bool>,
    faces: Vec<BrepFace>,
    /// Faces not joined into a lower-index face.
    face_alive: Vec<bool>,
}

impl Work<'_> {
    fn point(&self, v: VertexIx) -> Point3 {
        self.brep.vertices[v.0].point
    }

    fn curve(&self, c: crate::brep::CurveIx) -> &BrepCurve {
        &self.brep.curves[c.0]
    }

    /// Start and end vertex of a use (`None` for a ring).
    fn use_ends(&self, u: EdgeUse) -> Option<(VertexIx, VertexIx)> {
        match self.edges[u.edge.0].span {
            EdgeSpan::Bounded { vertices, .. } => Some(match u.sense {
                Sense::Forward => (vertices[0], vertices[1]),
                Sense::Reversed => (vertices[1], vertices[0]),
            }),
            EdgeSpan::Ring => None,
        }
    }

    fn flip_uses_of(&mut self, flipped: &[bool]) {
        for face in &mut self.faces {
            for l in &mut face.loops {
                for u in &mut l.uses {
                    if flipped[u.edge.0] {
                        u.sense = u.sense.flipped();
                    }
                }
            }
        }
    }
}
