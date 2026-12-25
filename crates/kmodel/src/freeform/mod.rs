//! Free-form carriers: spline curves and surfaces with certified queries.
//!
//! One universal class per dimension. [`SplineCurve`] and [`SplineSurface`]
//! hold a clamped B-spline or NURBS in canonical form; extrusions,
//! revolutions, ruled and lofted surfaces are exact members of the class and
//! are built as such ([`make`]). The values live in the side table
//! [`crate::brep::Brep::splines`]; the carrier enums hold a small handle.
//!
//! Every decision stands on enclosures of the *stored* spline: its Bernstein
//! coefficients on any subinterval are blossom values in outward-rounded
//! arithmetic ([`bern`]), and their hull bounds position and derivatives.
//!
//! * [`invert`]: all points of a carrier within a distance of a point;
//! * [`trace`]: the parameter path of an edge on a surface with a certified
//!   bound of the distance between the two at every parameter;
//! * [`roots`]: every meeting of a spline curve with an analytic surface,
//!   and of any edge curve with a spline surface;
//! * [`section`]: the complete meeting of a spline surface with an analytic
//!   surface;
//! * [`meet`]: the complete meeting of two spline surfaces;
//! * [`quad2`]: area, volume and moments of a face with an error bound.

use kgeom::vec::Point3;

pub mod arc;
pub mod bern;
pub mod curve;
pub(crate) mod embed_pole;
pub(crate) mod embed_simple;
pub mod expand;
pub mod form;
pub mod invert;
pub mod make;
pub mod meet;
mod meet_chart;
mod meet_fit;
#[cfg(test)]
mod meet_free_tests;
mod meet_sheet;
#[cfg(test)]
mod meet_tests;
pub mod quad2;
pub mod ring;
pub mod roots;
pub mod section;
pub mod skin_apart;
pub mod surface;
pub mod sweep_motion;
#[cfg(test)]
mod tests;
#[cfg(test)]
mod tests_invert;
#[cfg(test)]
mod tests_meet;
#[cfg(test)]
mod tests_quad;
#[cfg(test)]
mod tests_trace;
pub mod trace;

pub use curve::SplineCurve;
pub use surface::SplineSurface;

/// Typed refusal of a free-form operation.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum FreeformError {
    /// The input is outside the canonical form.
    Invalid(&'static str),
    /// Two pieces meet with different tangents at this parameter.
    Crease {
        /// The knot.
        at: f64,
    },
    /// A derivative (curve) or normal (surface) could not be certified
    /// nonzero near this parameter.
    Irregular {
        /// Parameter (`v` is zero for a curve).
        at: [f64; 2],
    },
    /// A certified search exceeded its budget.
    Limit(&'static str),
    /// A decision fell inside the guard band.
    Ambiguous {
        /// The undecided predicate.
        what: &'static str,
        /// A point near it, when known.
        near: Option<Point3>,
    },
    /// Two geometries that should coincide are certified apart.
    Apart {
        /// A distance found between them.
        distance: f64,
    },
    /// A configuration the class does not cover.
    NotSupported(&'static str),
}

impl core::fmt::Display for FreeformError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for FreeformError {}
