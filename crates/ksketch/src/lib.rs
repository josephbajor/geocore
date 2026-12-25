//! `ksketch` - 2D parametric sketches and a deterministic geometric constraint solver.
//!
//! This crate sits above the modeling kernel. It owns sketch entities (points,
//! lines, circles, arcs, ellipses, elliptical arcs, splines), geometric and
//! dimensional constraints, a
//! deterministic numerical solver with degree-of-freedom diagnostics, and
//! closed-profile extraction for sweep features.
//!
//! * [`Sketch`] - entities and constraints with stable ids, editing, read
//!   access, and exact rebuild through [`SketchSnapshot`].
//! * [`Constraint`] and [`ExtendedConstraint`] - constraint kinds;
//!   residuals are documented in [`residual`].
//! * [`Sketch::solve`] - failure-atomic minimum-norm Levenberg-Marquardt
//!   ([`solve`] documents the convergence contract) that keeps the solution
//!   branch it starts on ([`branch`]).
//! * [`Sketch::drag_points`] - moves points toward targets as far as the
//!   constraints allow ([`drag`]).
//! * [`Sketch::fillet`], [`Sketch::chamfer`], [`Sketch::offset_chain`] -
//!   derived geometry held by ordinary constraints ([`derive`]);
//!   [`Sketch::offset_loops`] - offsets trimmed against themselves
//!   ([`loops`]);
//!   [`Sketch::space_on_circle`] and [`Sketch::space_evenly`] - patterns.
//! * [`Sketch::intersections`] - all meeting points of two curves, with
//!   proven bounds ([`intersect`]); [`Sketch::split`], [`Sketch::trim`],
//!   [`Sketch::extend`] - edits that carry constraints along ([`recut`]).
//! * [`Sketch::measure`] and driven dimensions
//!   ([`Sketch::add_driven_dimension`]) - values that constrain nothing.
//! * [`Sketch::diagnose`] - DOF, redundant and conflicting constraints
//!   ([`diagnose`] documents the procedure).
//! * [`Sketch::profiles`] - closed regions for extrude/revolve
//!   ([`profile`] documents the rules).
//!
//! # Example
//!
//! ```
//! use ksketch::{Constraint, ConstraintStatus, Sketch, SolveOptions, SolveStatus};
//!
//! // A rough quadrilateral, constrained into a 4 x 2 rectangle.
//! let mut s = Sketch::new();
//! let p: Vec<_> = [(0.0, 0.0), (3.5, 0.2), (3.8, 2.4), (0.1, 1.7)]
//!     .iter()
//!     .map(|&(x, y)| s.add_point(x, y).unwrap())
//!     .collect();
//! let l: Vec<_> = (0..4)
//!     .map(|i| s.add_line(p[i], p[(i + 1) % 4], false).unwrap())
//!     .collect();
//! s.fix_point(p[0]).unwrap();
//! for (i, &line) in l.iter().enumerate() {
//!     let c = if i % 2 == 0 {
//!         Constraint::Horizontal { line }
//!     } else {
//!         Constraint::Vertical { line }
//!     };
//!     s.add_constraint(c).unwrap();
//! }
//! let width = s.add_constraint(Constraint::Length { line: l[0], value: 4.0 }).unwrap();
//! s.add_constraint(Constraint::Length { line: l[1], value: 2.0 }).unwrap();
//!
//! let report = s.solve(&SolveOptions::default());
//! assert_eq!(report.status, SolveStatus::Solved);
//! let diagnostics = report.diagnostics.unwrap();
//! assert_eq!(diagnostics.status, ConstraintStatus::FullyConstrained);
//! let corner = s.point(p[2]).unwrap();
//! assert!((corner.x - 4.0).abs() < 1e-9 && (corner.y - 2.0).abs() < 1e-9);
//!
//! // Change a dimension and re-solve; then extract the closed profile.
//! s.set_dimension(width, 5.0).unwrap();
//! assert_eq!(s.solve(&SolveOptions::default()).status, SolveStatus::Solved);
//! let profiles = s.profiles().unwrap();
//! assert_eq!(profiles.len(), 1);
//! assert_eq!(profiles[0].outer.segments.len(), 4);
//! ```

pub mod branch;
mod clusters;
mod constraint;
pub mod derive;
pub mod diagnose;
pub mod drag;
mod dual;
mod entity;
mod error;
mod id;
mod incidence;
pub mod intersect;
mod kkt;
mod linalg;
mod lm;
pub mod loops;
mod measure;
mod parts;
mod pattern;
pub mod profile;
pub mod recut;
pub mod residual;
mod sketch;
pub mod solve;
mod spline;
mod system;

#[cfg(test)]
mod tests;

pub use branch::BranchFlip;
pub use constraint::{AnyConstraint, Constraint, ExtendedConstraint, LineSide, TangencyKind};
pub use derive::{Chamfer, Fillet, OffsetChain};
pub use diagnose::{
    ConstraintStatus, Dependency, Diagnostics, EntityFreedom, PointFreedom, SketchEntity,
};
pub use drag::{DragOutcome, DragReport};
pub use entity::{
    Arc, Circle, CurveId, Ellipse, EllipticArc, Line, MAX_SPLINE_POINTS, Point, Spline, SplineKind,
};
pub use error::{ProfileError, SketchError, error_code};
pub use id::{
    ArcId, CircleId, ConstraintId, DrivenId, EllipseId, EllipticArcId, ID_LIMIT, LineId, PointId,
    SplineId,
};
pub use intersect::{CurveEnd, INTERSECTION_TOLERANCE, Meeting, MeetingKind};
pub use linalg::{RANK_TOLERANCE, STEP_RANK_TOLERANCE};
pub use loops::OffsetLoop;
pub use profile::{
    PROFILE_TOLERANCE, Profile, ProfileLoop, ProfileOptions, ProfileSegment, ProfileSource,
};
pub use recut::{CurveEdit, SplitAt};
pub use sketch::{Sketch, SketchSnapshot};
pub use solve::{
    MAX_SUBSTEP_MOTION, MIN_SUBSTEP, SolveOptions, SolveReport, SolveStatus, StallCause,
};
pub use spline::{BSplineForm, SplineCurve};
