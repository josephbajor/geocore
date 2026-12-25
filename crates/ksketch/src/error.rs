//! Typed errors for sketch editing and profile extraction.

use core::fmt;

use kcore::error::{ClassifiedError, ErrorClass, ErrorCode};

use crate::id::{ArcId, CircleId, ConstraintId, LineId, PointId};
use crate::profile::ProfileSource;

const fn known_error_code(value: &'static str) -> ErrorCode {
    match ErrorCode::new(value) {
        Ok(code) => code,
        Err(_) => panic!("invalid built-in ksketch error code"),
    }
}

/// Stable machine-readable identities owned by this crate's errors.
pub mod error_code {
    use super::{ErrorCode, known_error_code};

    /// An id does not name a live entity or constraint.
    pub const UNKNOWN_ID: ErrorCode = known_error_code("ksketch.edit.unknown-id");
    /// A coordinate or value is not finite or outside its admissible range.
    pub const INVALID_VALUE: ErrorCode = known_error_code("ksketch.edit.invalid-value");
    /// An entity repeats one point where distinct points are required.
    pub const DEGENERATE_REFERENCE: ErrorCode =
        known_error_code("ksketch.edit.degenerate-reference");
    /// The constraint carries no dimension value.
    pub const NOT_DIMENSIONAL: ErrorCode = known_error_code("ksketch.edit.not-dimensional");
    /// A point is still used by a line, circle, or arc.
    pub const POINT_IN_USE: ErrorCode = known_error_code("ksketch.edit.point-in-use");
    /// A [`crate::Constraint`]-only operation named an extended constraint.
    pub const EXTENDED_CONSTRAINT: ErrorCode = known_error_code("ksketch.edit.extended-constraint");
    /// The per-kind id space is exhausted.
    pub const ID_SPACE_EXHAUSTED: ErrorCode = known_error_code("ksketch.limit.id-space");
    /// A snapshot is not a valid sketch description.
    pub const INVALID_SNAPSHOT: ErrorCode = known_error_code("ksketch.input.invalid-snapshot");
    /// A profile chain ends at a point with one profile edge.
    pub const OPEN_CHAIN: ErrorCode = known_error_code("ksketch.profile.open-chain");
    /// A point has more than two profile edges.
    pub const BRANCHING: ErrorCode = known_error_code("ksketch.profile.branching");
    /// Two profile segments cross, overlap, or touch away from shared ends.
    pub const CROSSING: ErrorCode = known_error_code("ksketch.profile.crossing");
    /// A profile entity has (near) zero length, radius, sweep, or area.
    pub const DEGENERATE_ENTITY: ErrorCode = known_error_code("ksketch.profile.degenerate");
    /// An arc's end point is not on its carrier circle (sketch not solved).
    pub const INCONSISTENT_ARC: ErrorCode = known_error_code("ksketch.profile.inconsistent-arc");
    /// Two profile segments come within tolerance away from shared
    /// junctions without provably crossing (touching or ambiguous).
    pub const NEAR_CONTACT: ErrorCode = known_error_code("ksketch.profile.near-contact");
    /// The profile options' relative tolerance is outside its range.
    pub const INVALID_TOLERANCE: ErrorCode = known_error_code("ksketch.profile.invalid-tolerance");

    /// Every code owned by this crate, in deterministic order.
    pub const ALL: &[ErrorCode] = &[
        UNKNOWN_ID,
        INVALID_VALUE,
        DEGENERATE_REFERENCE,
        NOT_DIMENSIONAL,
        POINT_IN_USE,
        EXTENDED_CONSTRAINT,
        ID_SPACE_EXHAUSTED,
        INVALID_SNAPSHOT,
        OPEN_CHAIN,
        BRANCHING,
        CROSSING,
        DEGENERATE_ENTITY,
        INCONSISTENT_ARC,
        NEAR_CONTACT,
        INVALID_TOLERANCE,
    ];
}

/// Why a sketch edit or rebuild was refused. The sketch is unchanged.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SketchError {
    /// No live point has this id.
    UnknownPoint(PointId),
    /// No live line has this id.
    UnknownLine(LineId),
    /// No live circle has this id.
    UnknownCircle(CircleId),
    /// No live arc has this id.
    UnknownArc(ArcId),
    /// No live constraint has this id.
    UnknownConstraint(ConstraintId),
    /// A coordinate, radius, or dimension is non-finite or out of range.
    InvalidValue {
        /// The rejected value.
        value: f64,
    },
    /// A line or arc names the same point twice.
    DegenerateReference,
    /// The constraint is not dimensional.
    NotDimensional(ConstraintId),
    /// The point is referenced by a line, circle, or arc.
    PointInUse(PointId),
    /// No more ids can be issued for this entity kind.
    IdSpaceExhausted,
    /// The id names an [`crate::ExtendedConstraint`] but the operation only
    /// handles [`crate::Constraint`]s (use the `any_constraint` variants).
    ExtendedConstraint(ConstraintId),
    /// The snapshot has unordered, duplicate, or out-of-range ids.
    InvalidSnapshot,
}

impl fmt::Display for SketchError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnknownPoint(id) => write!(f, "unknown point {id}"),
            Self::UnknownLine(id) => write!(f, "unknown line {id}"),
            Self::UnknownCircle(id) => write!(f, "unknown circle {id}"),
            Self::UnknownArc(id) => write!(f, "unknown arc {id}"),
            Self::UnknownConstraint(id) => write!(f, "unknown constraint {id}"),
            Self::InvalidValue { value } => write!(f, "invalid value {value}"),
            Self::DegenerateReference => f.write_str("entity repeats a point"),
            Self::NotDimensional(id) => write!(f, "constraint {id} has no dimension"),
            Self::PointInUse(id) => write!(f, "point {id} is used by a curve"),
            Self::IdSpaceExhausted => f.write_str("id space exhausted"),
            Self::InvalidSnapshot => f.write_str("invalid sketch snapshot"),
            Self::ExtendedConstraint(id) => write!(f, "constraint {id} is an extended constraint"),
        }
    }
}

impl std::error::Error for SketchError {}

impl ClassifiedError for SketchError {
    fn class(&self) -> ErrorClass {
        match self {
            Self::IdSpaceExhausted => ErrorClass::ResourceLimit,
            _ => ErrorClass::InvalidInput,
        }
    }

    fn code(&self) -> ErrorCode {
        match self {
            Self::UnknownPoint(_)
            | Self::UnknownLine(_)
            | Self::UnknownCircle(_)
            | Self::UnknownArc(_)
            | Self::UnknownConstraint(_) => error_code::UNKNOWN_ID,
            Self::InvalidValue { .. } => error_code::INVALID_VALUE,
            Self::DegenerateReference => error_code::DEGENERATE_REFERENCE,
            Self::NotDimensional(_) => error_code::NOT_DIMENSIONAL,
            Self::PointInUse(_) => error_code::POINT_IN_USE,
            Self::IdSpaceExhausted => error_code::ID_SPACE_EXHAUSTED,
            Self::InvalidSnapshot => error_code::INVALID_SNAPSHOT,
            Self::ExtendedConstraint(_) => error_code::EXTENDED_CONSTRAINT,
        }
    }
}

/// Why closed profiles could not be extracted.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ProfileError {
    /// A chain of profile edges ends at this point (smallest point id of the
    /// dangling junction).
    OpenChain {
        /// The dangling point.
        point: PointId,
    },
    /// More than two profile edges meet at this junction.
    Branching {
        /// Smallest point id of the junction.
        point: PointId,
    },
    /// Two segments cross, overlap, or touch away from a shared end.
    Crossing {
        /// First offending entity (smaller in profile edge order).
        first: ProfileSource,
        /// Second offending entity.
        second: ProfileSource,
    },
    /// A profile entity has (near) zero length, radius, or sweep, or a loop
    /// encloses (near) zero area.
    Degenerate {
        /// The degenerate entity (for a zero-area loop, its first segment).
        source: ProfileSource,
    },
    /// An arc's end point is off its carrier circle beyond tolerance.
    InconsistentArc {
        /// The arc.
        arc: ArcId,
    },
    /// Two segments come within tolerance of each other away from their
    /// shared junctions without provably crossing: tangential touching, or
    /// a near-contact that neither provably crosses nor provably separates.
    NearContact {
        /// First offending entity (smaller in profile edge order).
        first: ProfileSource,
        /// Second offending entity.
        second: ProfileSource,
    },
    /// [`crate::ProfileOptions::relative_tolerance`] is non-finite or
    /// outside its admissible range.
    InvalidTolerance {
        /// The rejected relative tolerance.
        value: f64,
    },
}

impl ProfileError {
    /// The sketch entities this error names, in profile edge order (empty
    /// for [`ProfileError::OpenChain`], [`ProfileError::Branching`], which
    /// name a point: see [`crate::Sketch::junction_entities`], and for
    /// [`ProfileError::InvalidTolerance`]).
    #[must_use]
    pub fn entities(&self) -> Vec<ProfileSource> {
        match *self {
            Self::Crossing { first, second } | Self::NearContact { first, second } => {
                vec![first, second]
            }
            Self::Degenerate { source } => vec![source],
            Self::InconsistentArc { arc } => vec![ProfileSource::Arc(arc)],
            Self::OpenChain { .. } | Self::Branching { .. } | Self::InvalidTolerance { .. } => {
                Vec::new()
            }
        }
    }
}

impl fmt::Display for ProfileError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OpenChain { point } => write!(f, "open profile chain at {point}"),
            Self::Branching { point } => write!(f, "profile branches at {point}"),
            Self::Crossing { first, second } => {
                write!(f, "profile segments {first:?} and {second:?} intersect")
            }
            Self::Degenerate { source } => write!(f, "degenerate profile entity {source:?}"),
            Self::InconsistentArc { arc } => write!(f, "arc {arc} is not on its circle"),
            Self::NearContact { first, second } => write!(
                f,
                "profile segments {first:?} and {second:?} touch within tolerance"
            ),
            Self::InvalidTolerance { value } => {
                write!(f, "invalid profile tolerance {value}")
            }
        }
    }
}

impl std::error::Error for ProfileError {}

impl ClassifiedError for ProfileError {
    fn class(&self) -> ErrorClass {
        ErrorClass::InvalidInput
    }

    fn code(&self) -> ErrorCode {
        match self {
            Self::OpenChain { .. } => error_code::OPEN_CHAIN,
            Self::Branching { .. } => error_code::BRANCHING,
            Self::Crossing { .. } => error_code::CROSSING,
            Self::Degenerate { .. } => error_code::DEGENERATE_ENTITY,
            Self::InconsistentArc { .. } => error_code::INCONSISTENT_ARC,
            Self::NearContact { .. } => error_code::NEAR_CONTACT,
            Self::InvalidTolerance { .. } => error_code::INVALID_TOLERANCE,
        }
    }
}
