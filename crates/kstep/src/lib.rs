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
//!   supported analytic subset (plane, cylinder, cone, sphere and ring-torus
//!   faces; line, circle and ellipse edges, and edges given as B-splines,
//!   polylines, hyperbolas or parabolas, whose exact carrier is recovered as
//!   the intersection of the two faces' surfaces), scales lengths to metres and
//!   plane angles to radians, places them through assembly transforms,
//!   verifies the geometry against the file's uncertainty, and normalizes
//!   them with [`kmodel::normalize`]. Anything else inside a solid is a typed
//!   [`StepReadError`].

mod curves;
mod error;
mod part21;
mod read;
mod write;

#[cfg(test)]
mod tests;

pub use error::{At, StepReadError, StepWriteError};
pub use read::{
    ImportedSolid, MAX_NESTING_CAP, ReadOptions, StepImport, StepNote, read_step, read_step_bytes,
};
pub use write::{LengthUnit, WriteOptions, format_real, format_string, write_step};
