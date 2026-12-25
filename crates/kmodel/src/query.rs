//! Read-only inquiries on [`Brep`] solids: tight bounding boxes and plane
//! sections.
//!
//! * [`bounds`] / [`bounds_in`] — the tight axis-aligned box of the solid in
//!   the world frame or in a caller's frame, from the exact extents of every
//!   face on its analytic carrier (see [`bounds`](mod@bounds)).
//! * [`section`] — the cross-section of the solid by a plane as closed
//!   outlines of line, circle-arc and ellipse-arc pieces in the plane's
//!   coordinates, with exact area, perimeter and centroid (see
//!   [`section`](mod@section)).
//!
//! Every decision is either certified with an explicit margin or refused
//! with a typed [`QueryError`]; nothing is guessed.

pub mod bounds;
mod onface;
mod pieces;
pub mod section;

#[cfg(test)]
mod tests_bounds;
#[cfg(test)]
mod tests_section;

use crate::boolean::BooleanError;
use crate::measure::MeasureError;
use core::fmt;

pub use bounds::{Bounds, bounds, bounds_in};
pub use section::{Outline, OutlinePiece, Section, SectionRegion, section};

/// Why an inquiry could not be answered.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum QueryError {
    /// The form has no face, so there is nothing to bound or cut.
    Empty,
    /// The caller's frame has a non-finite origin or axis.
    InvalidFrame,
    /// An index in the form is out of range or a carrier is not finite.
    InvalidForm {
        /// Index of the offending face.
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
    /// The Boolean that cuts the solid refused or failed.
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
