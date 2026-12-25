//! General Boolean operations over the neutral [`Brep`] form.
//!
//! [`boolean`] is one algorithm for every configuration of solids whose
//! faces lie on planes and cylinders and whose edges lie on lines and
//! circles: non-convex operands, flush and coincident faces, coaxial tubes,
//! nested and disjoint operands, cavities, multiple lumps, and results of
//! earlier operations. It is a general cell-complex Boolean:
//!
//! 1. [`supports`] — canonical *supports* (equivalence classes of coincident
//!    surfaces) and *carriers* (canonical curves: original edges plus the
//!    intersection curves of meeting supports);
//! 2. [`events`] — event points on every carrier, global clustering into
//!    canonical vertices, and the split of every carrier into elementary
//!    segments shared by all supports containing it;
//! 3. [`locate`] — certified point-in-face and point-in-solid location;
//! 4. [`arrange`] — per-face arrangements traced into cells;
//! 5. [`classify`] — cell selection from the material on both sides;
//! 6. [`sew`] — maximal faces, manifold verification;
//! 7. [`emit`] — edges, shells, solids, lineage and a self-check;
//!    [`contact`] then refuses results whose surviving faces touch
//!    tangentially inside one solid.
//!
//! Every topological decision is a certified three-way comparison from
//! [`crate::numeric`]; anything not certifiable is a typed
//! [`BooleanError`].

pub(crate) mod apart;
pub(crate) mod arrange;
pub(crate) mod chart;
mod chart_gen;
mod chart_pick;
mod classify;
mod contact;
pub(crate) mod cull;
mod emit;
pub(crate) mod events;
pub(crate) mod locate;
mod many;
pub(crate) mod model;
mod parity;
mod separate;
mod sew;
pub(crate) mod supports;
pub mod validate;

#[cfg(test)]
pub(crate) mod tests;

pub use many::{ManyError, subtract_all, unite_all};

use crate::brep::Brep;
use kgeom::vec::Vec3;

/// The Boolean operation to perform.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum BoolOp {
    /// Union: material of either operand.
    Unite,
    /// Difference: material of `a` not in `b`.
    Subtract,
    /// Intersection: material of both operands.
    Intersect,
}

impl BoolOp {
    /// Result membership from operand memberships.
    pub fn apply(self, a: bool, b: bool) -> bool {
        match self {
            BoolOp::Unite => a || b,
            BoolOp::Subtract => a && !b,
            BoolOp::Intersect => a && b,
        }
    }
}

/// Which operand a diagnostic refers to.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Operand {
    /// The left operand `a`.
    A,
    /// The right operand `b`.
    B,
}

/// Typed refusal or failure of a Boolean operation.
#[derive(Debug, Clone, PartialEq)]
pub enum BooleanError {
    /// An operand violates the [`crate::brep`] conventions.
    InvalidOperand {
        /// Offending operand.
        operand: Operand,
        /// Violated rule.
        reason: &'static str,
        /// Index of the offending entity in its table, when meaningful.
        index: usize,
    },
    /// A certified comparison landed in the guard band.
    AmbiguousGeometry {
        /// The predicate that could not be certified.
        predicate: &'static str,
        /// A model-space point near the ambiguity.
        at: [f64; 3],
    },
    /// The operands touch tangentially where their faces meet.
    TangentContact {
        /// The kind of tangency.
        what: &'static str,
        /// A point on the tangency.
        at: [f64; 3],
    },
    /// Meeting faces intersect in a curve outside lines and circles.
    NonRepresentableIntersection {
        /// The surface/curve class pair.
        what: &'static str,
        /// A point near the meeting faces.
        at: [f64; 3],
    },
    /// The result would not be a manifold solid.
    NonManifoldResult {
        /// The violated condition.
        what: &'static str,
        /// A point on the non-manifold edge or vertex.
        at: [f64; 3],
    },
    /// A result region is too thin to classify with certified clearance.
    DegenerateSliver {
        /// A point in or near the sliver.
        at: [f64; 3],
    },
    /// The engine produced an inconsistent intermediate or result.
    InternalInconsistency {
        /// The violated invariant.
        reason: &'static str,
    },
}

impl core::fmt::Display for BooleanError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            BooleanError::InvalidOperand {
                operand,
                reason,
                index,
            } => write!(f, "invalid operand {operand:?}: {reason} (index {index})"),
            BooleanError::AmbiguousGeometry { predicate, at } => {
                write!(f, "ambiguous geometry: {predicate} near {at:?}")
            }
            BooleanError::TangentContact { what, at } => {
                write!(f, "tangent contact: {what} near {at:?}")
            }
            BooleanError::NonRepresentableIntersection { what, at } => {
                write!(f, "non-representable intersection: {what} near {at:?}")
            }
            BooleanError::NonManifoldResult { what, at } => {
                write!(f, "non-manifold result: {what} near {at:?}")
            }
            BooleanError::DegenerateSliver { at } => write!(f, "degenerate sliver near {at:?}"),
            BooleanError::InternalInconsistency { reason } => {
                write!(f, "internal inconsistency: {reason}")
            }
        }
    }
}

impl std::error::Error for BooleanError {}

pub(crate) fn ambiguous(predicate: &'static str, at: Vec3) -> BooleanError {
    BooleanError::AmbiguousGeometry {
        predicate,
        at: at.to_array(),
    }
}

pub(crate) fn internal(reason: &'static str) -> BooleanError {
    BooleanError::InternalInconsistency { reason }
}

/// Combine two solids with a general Boolean operation.
///
/// Both operands must satisfy the [`crate::brep`] conventions: faces on
/// planes, cylinders, cones, spheres and tori, edges on lines, circles,
/// ellipses and certified intersection curves ([`crate::ssi::SsiCurve`]).
/// The result is a valid [`Brep`] of the same classes (possibly empty,
/// possibly several lumps with cavities) whose faces are maximal, or a
/// typed refusal. The function is deterministic: identical inputs give
/// bit-identical outputs.
pub fn boolean(a: &Brep, b: &Brep, op: BoolOp) -> Result<Brep, BooleanError> {
    validate::validate(a).map_err(|(reason, index)| BooleanError::InvalidOperand {
        operand: Operand::A,
        reason,
        index,
    })?;
    validate::validate(b).map_err(|(reason, index)| BooleanError::InvalidOperand {
        operand: Operand::B,
        reason,
        index,
    })?;
    let mut m = supports::build(&[a, b])?;
    events::run(&mut m)?;
    if apart::verify(&m).is_err() {
        // A separation that only owed checks could prove does not hold: the
        // supports have to be intersected after all.
        m = supports::build_with(&[a, b], true)?;
        events::run(&mut m)?;
        apart::verify(&m)?;
    }
    let loc = locate::locate_segments(&m)?;
    let cells = arrange::arrange_faces(&m, &loc)?;
    let selected = classify::select(&m, &loc, &cells, op)?;
    let mut touches = contact::touching(&m, &loc, &cells, &selected)?;
    let (faces, hidden) = sew::sew(&m, &cells, &selected)?;
    touches.extend(hidden);
    let out = emit::emit(&m, &cells, &faces)?;
    contact::separate(&faces, &out, &touches)?;
    validate::validate(&out).map_err(|(reason, _)| internal(reason))?;
    // A second, independent look at the finished boundary. What it cannot
    // decide is no worse known than before.
    if let Err(crate::embed::Unfit::Meets { at, .. }) = crate::embed::certify(&out) {
        return Err(BooleanError::NonManifoldResult {
            what: "result boundary meets itself",
            at: at.to_array(),
        });
    }
    Ok(out)
}

/// Certified point membership in a solid [`Brep`].
///
/// Returns `Ok(true)` for points certified inside, `Ok(false)` for points
/// certified outside, and a typed error for points on or too near the
/// boundary (or for invalid input).
pub fn point_in_brep(b: &Brep, p: Vec3) -> Result<bool, BooleanError> {
    points_in_brep(b, &[p])?.remove(0)
}

/// [`point_in_brep`] for many points of one solid set, which is prepared
/// once. The outer error is the solid's, the inner ones are the points'.
pub fn points_in_brep(
    b: &Brep,
    points: &[Vec3],
) -> Result<Vec<Result<bool, BooleanError>>, BooleanError> {
    validate::validate(b).map_err(|(reason, index)| BooleanError::InvalidOperand {
        operand: Operand::A,
        reason,
        index,
    })?;
    // Solids of a set may touch each other: each is asked on its own.
    let mut inside = vec![Ok(false); points.len()];
    for k in 0..b.solids.len() {
        let mut m = supports::build(&[&crate::embed::solid_alone(b, k)])?;
        events::run(&mut m)?;
        let faces: Vec<usize> = (0..m.faces.len()).collect();
        for (state, &p) in inside.iter_mut().zip(points) {
            if let Ok(before) = *state {
                *state = locate::point_in_solid(&m, &faces, p).map(|now| before || now);
            }
        }
    }
    Ok(inside)
}
