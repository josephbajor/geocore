//! Sewing: closed solids from faces that share nothing.
//!
//! [`sew`] takes faces as plain values — a carrier surface, an orientation
//! and loops of edge uses, each with its own curve and end points — finds
//! which edges and vertices are the same, and returns closed solids in the
//! neutral form, or says what keeps the faces from closing.
//!
//! # What is one edge, one vertex
//!
//! * Points certified within the tolerance of each other are one vertex. The
//!   vertex is then placed where the edges around it meet, and every given
//!   point must lie within the tolerance of that place.
//! * An edge with a vertex of another face in its interior is split there
//!   (a T-junction, or a closed edge started elsewhere). Splits that carry no
//!   meaning disappear again in [`crate::normalize`].
//! * Two edge uses between the same vertices are one edge when their curves
//!   are proved to stay within the tolerance of each other over the whole
//!   span: two lines by their ends, two circles or ellipses by an enclosure
//!   of the largest distance between their aligned parametrizations, two
//!   intersection curves by [`crate::ssi::canon::compare`], and a spline with
//!   a curve of any class by walking along one and bounding its distance from
//!   the other in interval arithmetic. Other curves of different classes are
//!   different.
//! * An edge used by two faces whose surfaces cross is given the exact curve
//!   the surfaces define ([`crate::ssi::components`]); both given curves
//!   must lie within the tolerance of it. Where the surfaces do not fix the
//!   curve (they are tangent along it, are the same surface, or their
//!   meeting is not available, as with every spline surface) the first given
//!   curve that is certified on both surfaces is kept.
//! * A curve known only approximately ([`SewEdge::Approximate`]) is matched
//!   by finding the exact curve it follows with
//!   [`crate::ssi::recover::recover`]. Such an edge is not split, and is not
//!   matched on a spline surface: give the spline itself there.
//!
//! # Edges with more than two uses
//!
//! Faces are first joined through the edges used exactly twice. Where more
//! than two uses meet, each of the bodies so joined that uses the edge
//! exactly twice is closed there by itself, and that is the only way of
//! pairing the uses which leaves every body closed on its own: two blocks
//! touching along an edge are two solids. The neutral form admits solids in
//! contact, and the pairing is confirmed by the embedding check. Anything
//! else (a face given twice, a wall between two rooms, a body touching
//! itself) is refused with [`SewError::Overused`].
//!
//! # What `Ok` certifies
//!
//! Every edge is used once in each direction by the faces of one shell; the
//! outer shells enclose positive volume, the cavities lie inside them; and
//! the form passes [`crate::check::check_brep`],
//! [`crate::check::check_orientation`] and
//! [`crate::embed::check_embedding`] — the last unless the form has a
//! carrier class that check does not read ([`Sewn::embedding`] tells).
//! Whether a body lies inside one with spline carriers is undecided
//! ([`SewError::Nesting`]) when their boxes do not tell them apart.
//!
//! # Cost
//!
//! Matching uses hashed grids and box hierarchies and is near-linear in the
//! number of edge uses. The embedding check is quadratic in the edges of a
//! single face.

use std::sync::Arc;

use kgeom::vec::Point3;
use ktopo::entity::Sense;

use crate::brep::{Brep, BrepCurve, BrepFace, BrepSurface, EdgeSpan, FaceIx, SplineTable};
use crate::check::BrepCheckError;
use crate::embed::EmbedError;
use crate::normalize::NormalizeError;
use crate::ssi::recover::{Approximant, RecoverError};

mod assemble;
mod carrier;
mod cluster;
mod curve;
mod follow;
mod gap;
mod input;
mod nest;
mod pair;

#[cfg(test)]
mod tests;

pub use gap::{FreeEdge, GapReport, NearestEdge};

/// The curve and extent of one edge use, owned by the use.
#[derive(Debug, Clone, PartialEq)]
pub enum SewEdge {
    /// A bounded span of an exact carrier, in the direction of increasing
    /// parameter.
    Arc {
        /// The carrier.
        curve: Box<BrepCurve>,
        /// Increasing parameter interval; one whole period when both ends
        /// are the same point.
        range: (f64, f64),
        /// The points at `range.0` and `range.1`, within the tolerance of
        /// the curve there.
        ends: [Point3; 2],
    },
    /// A complete closed carrier without a marked point.
    Ring {
        /// The carrier.
        curve: Box<BrepCurve>,
    },
    /// A span of an approximation of the curve in which the two faces meet;
    /// closed when both ends are the same point.
    Approximate {
        /// The approximation.
        curve: Arc<Approximant>,
        /// First and last point in the direction of the approximation.
        ends: [Point3; 2],
    },
}

/// One use of an edge by a loop.
#[derive(Debug, Clone, PartialEq)]
pub struct SewUse {
    /// The edge, owned by this use.
    pub edge: SewEdge,
    /// Whether the loop runs along the edge's own direction.
    pub sense: Sense,
}

/// A face that shares nothing with other faces.
#[derive(Debug, Clone, PartialEq)]
pub struct SewFace {
    /// Carrier surface.
    pub surface: BrepSurface,
    /// Side of the surface the face shows: `Forward` along its natural
    /// normal. Sewing may turn a face over.
    pub sense: Sense,
    /// Closed loops with the face on the left seen from that side. Empty for
    /// a whole sphere or torus.
    pub loops: Vec<Vec<SewUse>>,
}

/// Names one edge use of the input.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct UseAt {
    /// Index of the face.
    pub face: usize,
    /// Index of the loop in the face.
    pub loop_index: usize,
    /// Index of the use in the loop.
    pub use_index: usize,
}

/// Whether the result is certified as embedded.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Embedding {
    /// Certified by [`crate::embed::check_embedding`].
    Certified,
    /// The form has spline carriers and the check does not read them.
    NotRead,
}

/// The result of [`sew`].
#[derive(Debug, Clone, PartialEq)]
pub struct Sewn {
    /// The solids, in the order of their first input face.
    pub brep: Brep,
    /// The output face of every input face. Several input faces map to one
    /// where a periodic face was given in pieces.
    pub faces: Vec<FaceIx>,
    /// Input faces that were turned over, ascending.
    pub flipped: Vec<usize>,
    /// Certified bound on the distance of the given curves from the edges
    /// that replace them.
    pub deviation: f64,
    /// Whether the boundary is certified not to meet itself.
    pub embedding: Embedding,
}

/// Why the faces do not make solids.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SewError {
    /// The tolerance is not a positive number of usable size.
    Tolerance,
    /// There is no face.
    NoFaces,
    /// A face's own data is unusable.
    InvalidFace {
        /// The face.
        face: usize,
        /// What is wrong.
        reason: &'static str,
    },
    /// An edge use's own data is unusable.
    InvalidUse {
        /// The use.
        at: UseAt,
        /// What is wrong.
        reason: &'static str,
    },
    /// A loop does not close: a use ends away from the start of the next.
    LoopOpen {
        /// The use whose end is off.
        at: UseAt,
        /// Distance to the start of the next use.
        gap: f64,
    },
    /// Some edges are used by one face only: the faces do not close.
    Free(Box<GapReport>),
    /// An edge is used more than twice and the uses cannot be paired into
    /// bodies that are each closed by themselves.
    Overused {
        /// The uses, ascending.
        uses: Vec<UseAt>,
        /// A point of the edge.
        near: Point3,
    },
    /// The two uses of an edge agree with each other but not with the curve
    /// their surfaces meet in.
    OffIntersection {
        /// The uses.
        uses: [UseAt; 2],
        /// Largest distance measured from the given curves to the nearest
        /// component.
        distance: f64,
    },
    /// An edge is not certified on the surface of a face using it.
    OffSurface {
        /// The use giving the curve.
        at: UseAt,
        /// The face.
        face: usize,
    },
    /// No exact curve was recovered for an edge given approximately.
    EdgeCurve {
        /// The uses.
        uses: [UseAt; 2],
        /// Why.
        error: RecoverError,
    },
    /// The points given for one vertex are not all within the tolerance of
    /// the place where its edges meet.
    VertexSpread {
        /// That place.
        at: Point3,
        /// Largest distance of a given point.
        distance: f64,
        /// The use with that point.
        given: UseAt,
    },
    /// No choice of sides makes the faces agree: the surface is one-sided.
    NotOrientable {
        /// The uses of an edge where the sides contradict.
        uses: [UseAt; 2],
    },
    /// A closed set of faces does not enclose a volume of certain sign.
    NoVolume {
        /// Its first face.
        face: usize,
    },
    /// Whether one closed set of faces lies inside another is undecided.
    Nesting {
        /// First faces of the two sets.
        faces: [usize; 2],
    },
    /// The matched faces could not be brought into the neutral form.
    Normalize {
        /// The refusal; its face indices are input faces, other indices
        /// refer to the matched form.
        error: NormalizeError,
    },
    /// The result violates the neutral form or its orientation rules.
    Form {
        /// The violation, in indices of the rejected form.
        error: BrepCheckError,
        /// The rejected form.
        brep: Box<Brep>,
    },
    /// The result meets itself, or that could not be excluded.
    Embedding {
        /// The finding, in indices of the rejected form.
        error: Box<EmbedError>,
        /// Input faces concerned by it, ascending.
        faces: Vec<usize>,
        /// The rejected form.
        brep: Box<Brep>,
    },
}

impl core::fmt::Display for SewError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        let at = |u: &UseAt| {
            format!(
                "use {} of loop {} of face {}",
                u.use_index, u.loop_index, u.face
            )
        };
        match self {
            Self::Tolerance => write!(f, "the tolerance is not usable"),
            Self::NoFaces => write!(f, "no faces to sew"),
            Self::InvalidFace { face, reason } => write!(f, "face {face}: {reason}"),
            Self::InvalidUse { at: u, reason } => write!(f, "{}: {reason}", at(u)),
            Self::LoopOpen { at: u, gap } => {
                write!(f, "{} ends {gap:e} away from the next use", at(u))
            }
            Self::Free(report) => write!(f, "{report}"),
            Self::Overused { uses, near } => write!(
                f,
                "an edge at {:?} is used {} times, by {}",
                near.to_array(),
                uses.len(),
                uses.iter().map(at).collect::<Vec<_>>().join(", ")
            ),
            Self::OffIntersection { uses, distance } => write!(
                f,
                "{} and {} lie {distance:e} off the intersection of their surfaces",
                at(&uses[0]),
                at(&uses[1])
            ),
            Self::OffSurface { at: u, face } => {
                write!(f, "{} is not on the surface of face {face}", at(u))
            }
            Self::EdgeCurve { uses, error } => {
                write!(f, "{} and {}: {error}", at(&uses[0]), at(&uses[1]))
            }
            Self::VertexSpread {
                at: p,
                distance,
                given,
            } => write!(
                f,
                "an end of {} lies {distance:e} off the vertex {:?}",
                at(given),
                p.to_array()
            ),
            Self::NotOrientable { uses } => write!(
                f,
                "the faces have no consistent sides at {} and {}",
                at(&uses[0]),
                at(&uses[1])
            ),
            Self::NoVolume { face } => {
                write!(f, "the closed faces around face {face} enclose no volume")
            }
            Self::Nesting { faces } => write!(
                f,
                "undecided whether the closed faces around face {} lie inside those around face {}",
                faces[0], faces[1]
            ),
            Self::Normalize { error } => write!(f, "{error}"),
            Self::Form { error, .. } => write!(f, "{error}"),
            Self::Embedding { error, .. } => write!(f, "{error}"),
        }
    }
}

impl std::error::Error for SewError {}

/// Sew `faces` into closed solids (see the module docs). Spline handles of
/// the faces refer to `splines`; the result has a table of its own.
///
/// `tolerance` (metres, at least the kernel's linear resolution) is the
/// largest distance at which points and curves of different faces are the
/// same. Deterministic; never panics.
pub fn sew(faces: &[SewFace], splines: &SplineTable, tolerance: f64) -> Result<Sewn, SewError> {
    let table = input::Table::new(faces, splines, tolerance)?;
    let matched = pair::match_edges(&table)?;
    assemble::assemble(&table, matched)
}

/// How a face stands to the others it closes with ([`sides`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Side {
    /// The connected body, numbered by first face.
    pub body: usize,
    /// Whether the face shows the other side than the first face of its
    /// body.
    pub turned: bool,
}

/// The side every face shows relative to the others, from the matched edges
/// alone. For callers that know more about the sides than [`sew`] does: it
/// turns a face over and keeps the region it covers, where a source may have
/// meant the region on the other side of the loops of a closed carrier.
pub fn sides(
    faces: &[SewFace],
    splines: &SplineTable,
    tolerance: f64,
) -> Result<Vec<Side>, SewError> {
    let table = input::Table::new(faces, splines, tolerance)?;
    let matched = pair::match_edges(&table)?;
    assemble::relative_sides(&table, &matched)
}

/// The faces of a form as independent values, in order: every use gets its
/// own copy of its edge. Spline handles still refer to the form's own table.
/// `None` when an index is out of range.
pub fn explode(brep: &Brep) -> Option<Vec<SewFace>> {
    brep.faces.iter().map(|f| explode_face(brep, f)).collect()
}

fn explode_face(brep: &Brep, face: &BrepFace) -> Option<SewFace> {
    let edge = |index: usize| {
        let edge = brep.edges.get(index)?;
        let curve = Box::new(*brep.curves.get(edge.curve.0)?);
        Some(match edge.span {
            EdgeSpan::Ring => SewEdge::Ring { curve },
            EdgeSpan::Bounded { range, vertices } => {
                let [a, b] = vertices.map(|v| brep.vertices.get(v.0).map(|v| v.point));
                SewEdge::Arc {
                    curve,
                    range,
                    ends: [a?, b?],
                }
            }
        })
    };
    let loops = face.loops.iter().map(|l| {
        let uses = l.uses.iter().map(|u| {
            Some(SewUse {
                edge: edge(u.edge.0)?,
                sense: u.sense,
            })
        });
        uses.collect::<Option<Vec<_>>>()
    });
    Some(SewFace {
        surface: *brep.surfaces.get(face.surface.0)?,
        sense: face.sense,
        loops: loops.collect::<Option<_>>()?,
    })
}
