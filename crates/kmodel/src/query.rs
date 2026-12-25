//! Read-only inquiries on [`Brep`](crate::brep::Brep) solids: tight bounding
//! boxes, plane sections, rays and picking, nearest points, point
//! classification, distances between solids, and the values of single
//! entities.
//!
//! * [`bounds`] / [`bounds_in`] — the tight axis-aligned box of the solid in
//!   the world frame or in a caller's frame, from the exact extents of every
//!   face on its carrier (see [`bounds`](mod@bounds)).
//! * [`section`] — the cross-section of the solid by a plane as closed
//!   outlines of line, circle-arc, ellipse-arc, intersection-curve and
//!   spline pieces in the plane's coordinates, with area, perimeter and
//!   centroid (see [`section`](mod@section)).
//! * [`ray_cast`] — every contact of a ray with the boundary: entity, point,
//!   normal, entering, leaving or grazing (see [`ray`]); [`pick`] — the
//!   vertex, edge or face a selection ray means (see [`mod@pick`]).
//! * [`closest_point`], [`signed_distance`], [`classify`] — the nearest
//!   boundary point and the side a point lies on, with "on the boundary" as
//!   an answer rather than an error (see [`nearest`]).
//! * [`distance`] — the minimum distance of two solids with its witness
//!   points, contact, or interference (see [`clearance`]).
//! * [`Inquiry`] — a solid prepared once for many of these, and the values
//!   of its edges, faces and vertices (see [`entity`]).
//!
//! Edges may lie on lines, circles, ellipses, splines and general
//! intersection curves; the last are worked on through a certified
//! polynomial model of the arc (`ssi::model`), never through sample points.
//! Faces may lie on splines: questions about them are settled by dividing
//! the parameter domain under interval enclosures until every cell is ruled
//! out or holds exactly one root or minimum.
//!
//! Every decision is either certified with an explicit margin or refused
//! with a typed [`QueryError`]; nothing is guessed.

mod along;
mod arcs;
pub mod bounds;
pub mod clearance;
mod contact;
mod cover;
mod critical;
mod cut;
mod descent;
pub mod entity;
mod expansion;
mod index;
pub mod nearest;
mod onface;
pub mod pick;
mod pieces;
mod pierce;
pub mod ray;
pub mod section;
mod skin;
mod slice;
mod thread;
mod track;
mod tree;

#[cfg(test)]
mod tests_bounds;
#[cfg(test)]
mod tests_curved;
#[cfg(test)]
mod tests_distance;
#[cfg(test)]
mod tests_entity;
#[cfg(test)]
mod tests_nearest;
#[cfg(test)]
mod tests_occt;
#[cfg(test)]
mod tests_ray;
#[cfg(test)]
pub(crate) mod tests_region;
#[cfg(test)]
mod tests_section;
#[cfg(test)]
pub(crate) mod tests_spline;
#[cfg(test)]
mod tests_zoo;

use crate::boolean::BooleanError;
use crate::brep::{EdgeIx, FaceIx, VertexIx};
use crate::measure::MeasureError;
use core::fmt;

pub use bounds::{Bounds, bounds, bounds_in};
pub use clearance::{Clearance, Witness, distance};
pub use entity::{CurveKind, EdgeInfo, EdgePoint, FaceInfo, FacePoint, SurfaceKind};
pub use index::Inquiry;
pub use nearest::{Nearest, PointClass, SignedDistance, classify, closest_point, signed_distance};
pub use pick::{Aperture, Pick, pick};
pub use ray::{Crossing, Hit, ray_cast};
pub use section::{Outline, OutlinePiece, Section, SectionRegion, section};

/// A boundary entity of a solid, by its index in the form.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Entity {
    /// A face, away from its boundary.
    Face(FaceIx),
    /// An edge, away from its ends.
    Edge(EdgeIx),
    /// A vertex.
    Vertex(VertexIx),
}

/// Why an inquiry could not be answered.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum QueryError {
    /// The form has no face, so there is nothing to bound or cut.
    Empty,
    /// A point, direction, index or parameter given by the caller is out of
    /// range.
    InvalidInput {
        /// What is wrong with it.
        what: &'static str,
    },
    /// The caller's frame has a non-finite origin or axis.
    InvalidFrame,
    /// An index in the form is out of range or a carrier is not finite.
    InvalidForm {
        /// Index of the offending face.
        face: usize,
    },
    /// An edge of a face on a spline surface could not be followed on the
    /// surface within the guard length.
    SplineCarrier {
        /// Index of the face.
        face: usize,
    },
    /// A point that decides the answer lies within the guard band of a face
    /// boundary, so whether it belongs to the face cannot be certified.
    Ambiguous {
        /// The undecided predicate.
        what: &'static str,
        /// The model-space point.
        at: [f64; 3],
    },
    /// The section plane touches the solid tangentially (at an extreme point
    /// or along a curve of a curved face), where the section degenerates.
    Tangent {
        /// A point near the contact.
        at: [f64; 3],
    },
    /// The section plane contains a planar face of the solid.
    Coincident {
        /// The coincident face.
        face: usize,
    },
    /// A face of the section could not be measured.
    Measure(MeasureError),
    /// The Boolean that decides whether touching solids overlap refused or
    /// failed.
    Boolean(BooleanError),
}

impl fmt::Display for QueryError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "query refused: {self:?}")
    }
}

impl std::error::Error for QueryError {}

/// The finite, non-degenerate check of a caller's frame.
pub(crate) fn finite_frame(frame: &kgeom::frame::Frame) -> Result<crate::geom::Fr, QueryError> {
    let fr = crate::geom::Fr::of(frame);
    let ok = [fr.o, fr.x, fr.y, fr.z]
        .iter()
        .all(|v| crate::geom::finite3(*v));
    ok.then_some(fr).ok_or(QueryError::InvalidFrame)
}
