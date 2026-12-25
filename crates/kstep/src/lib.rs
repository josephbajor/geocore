//! `kstep` - STEP (ISO 10303-21) interchange over the neutral B-rep form.
//!
//! This crate reads and writes boundary-representation solids as STEP
//! exchange files. It works purely on the plain-value [`kmodel::brep::Brep`]
//! form: export consumes a `Brep`, import produces one, and the store boundary
//! stays in `kmodel`.
//!
//! * [`write_step`] writes an AP214 (`AUTOMOTIVE_DESIGN`) file with product
//!   structure, SI (or millimetre) units, and one `MANIFOLD_SOLID_BREP` /
//!   `BREP_WITH_VOIDS` per solid, adding the seam edges and vertex loops
//!   STEP consumers expect on periodic faces; an edge on an intersection
//!   curve is written as a B-spline; output is byte-deterministic.
//! * [`read_step`] parses any Part 21 file, resolves the solids of the
//!   supported subset (plane, cylinder, cone, sphere, ring-torus and B-spline
//!   faces, and swept surfaces that are one of these; line, circle, ellipse
//!   and B-spline edges; between analytic faces the exact carrier of an edge
//!   given as a B-spline, polyline, hyperbola or parabola is recovered as the
//!   intersection of the two surfaces), scales lengths to metres and
//!   plane angles to radians, places them through assembly transforms,
//!   verifies the geometry against the file's uncertainty, and normalizes
//!   them with [`kmodel::normalize`]. Faces that share no edges (surface
//!   models, duplicated edges) are sewn by [`kmodel::sew`]. Anything else
//!   inside a solid is a typed [`StepReadError`].
//! * [`write_step_document`] and [`read_step_document`] carry a
//!   [`StepDocument`]: products with names, coloured solids, and components
//!   placed by rigid motions, each product written once.

mod curves;
mod document;
mod error;
mod part21;
mod read;
mod write;

#[cfg(test)]
mod tests;
/// Where fixtures shared with `kmodel` expect it.
#[cfg(test)]
use kmodel::brep;

pub use document::{
    DocumentError, Rgb, StepComponent, StepDocument, StepInstance, StepProduct, StepSolid,
};
pub use error::{At, StepReadError, StepWriteError};
pub use read::{
    ImportedSolid, MAX_NESTING_CAP, ReadOptions, StepDocumentImport, StepImport, StepNote,
    read_step, read_step_bytes, read_step_document,
};
pub use write::{
    LengthUnit, WriteOptions, format_real, format_string, write_step, write_step_document,
};
