//! Why a result boundary did not become a body.
//!
//! The refusal enums of the operations say only *that* lowering or
//! validation refused a result ([`crate::GeneralBooleanRefusal`],
//! [`crate::ShellRefusal`] and the others). The reason, with a point of the
//! model where there is one, is kept on the part edit:
//! [`crate::PartEdit::lowering_failure`].

use core::fmt;

use kgeom::curve::Curve;
use kgeom::vec::Point3;
use kmodel::brep::{Brep, BrepCurve, EdgeIx, EdgeSpan, FaceIx};
use kmodel::materialize::MaterializeError;
use ktopo::check::{Fault, FaultKind};
use ktopo::transaction::FullBodyCheck;

/// Why the last result boundary of a part edit was not committed.
#[derive(Debug, Clone, PartialEq)]
pub struct LoweringFailure {
    solid: Option<usize>,
    reason: LoweringReason,
}

/// What stopped a result boundary.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LoweringReason {
    /// The boundary violates a rule of the neutral form: a broken loop, an
    /// orientation against its shell, an edge off its faces.
    InvalidBoundary {
        /// The rule and the entities, in words.
        detail: String,
    },
    /// A vertex or an edge is farther from its curve or surface than the
    /// linear tolerance, or could not be proven nearer.
    OffCarrier {
        /// A point of the edge.
        at: Option<Point3>,
        /// What is off what, in words.
        detail: String,
    },
    /// A face has no parameter-space description topology can store.
    FaceNotCharted {
        /// A point of the face's boundary.
        at: Option<Point3>,
        /// What is missing, in words.
        detail: String,
    },
    /// The assembled topology failed the Fast check.
    FastCheck {
        /// Proven fault count.
        fault_count: usize,
        /// The kinds of the faults, each once; empty when only the count of
        /// the commit is known.
        kinds: Vec<FaultKind>,
    },
    /// The Full check proved a fault.
    FullCheck {
        /// The kinds of the faults, each once.
        kinds: Vec<FaultKind>,
    },
    /// The store refused an entity, for example outside the size box.
    Store {
        /// The store's reason, in words.
        detail: String,
    },
}

fn kinds<'a>(faults: impl IntoIterator<Item = &'a Fault>) -> Vec<FaultKind> {
    let mut out = Vec::new();
    for fault in faults {
        if !out.contains(&fault.kind) {
            out.push(fault.kind);
        }
    }
    out
}

/// A point of an edge: its start vertex, or a point of a ring.
fn on_edge(brep: &Brep, edge: EdgeIx) -> Option<Point3> {
    let record = brep.edges.get(edge.0)?;
    if let EdgeSpan::Bounded { vertices, .. } = record.span {
        return brep.vertices.get(vertices[0].0).map(|v| v.point);
    }
    Some(match brep.curves.get(record.curve.0)? {
        BrepCurve::Line(line) => line.eval(0.0),
        BrepCurve::Circle(circle) => circle.eval(0.0),
        BrepCurve::Ellipse(ellipse) => ellipse.eval(0.0),
        BrepCurve::Intersection(curve) => curve.eval(0.0),
        _ => return None,
    })
}

fn on_face(brep: &Brep, face: FaceIx) -> Option<Point3> {
    let first = brep.faces.get(face.0)?.loops.first()?.uses.first()?;
    on_edge(brep, first.edge)
}

impl LoweringFailure {
    /// The refusal of the neutral solid number `solid`.
    pub(crate) fn of_form(solid: usize, brep: &Brep, error: &MaterializeError) -> Self {
        use MaterializeError as E;
        let reason = match error {
            E::Check(rule) => LoweringReason::InvalidBoundary {
                detail: rule.to_string(),
            },
            E::FaceSense { face, reason } => LoweringReason::InvalidBoundary {
                detail: format!("face {}: {reason}", face.0),
            },
            E::VertexOffCurve { edge, end } => LoweringReason::OffCarrier {
                at: on_edge(brep, *edge),
                detail: format!("end {end} of edge {} is off its curve", edge.0),
            },
            E::EdgeOffSurface { edge, face } => LoweringReason::OffCarrier {
                at: on_edge(brep, *edge),
                detail: format!("edge {} is off the surface of face {}", edge.0, face.0),
            },
            E::ChartLayout { face, reason } => LoweringReason::FaceNotCharted {
                at: on_face(brep, *face),
                detail: format!("face {}: {reason}", face.0),
            },
            E::Geometry { face, edge, reason } => LoweringReason::FaceNotCharted {
                at: edge.map_or_else(|| on_face(brep, *face), |edge| on_edge(brep, edge)),
                detail: format!("face {}: {reason}", face.0),
            },
            E::FastFaults { faults, .. } => LoweringReason::FastCheck {
                fault_count: faults.len(),
                kinds: kinds(faults),
            },
            E::Assembly { error, .. } => LoweringReason::Store {
                detail: error.to_string(),
            },
            E::Store(error) => LoweringReason::Store {
                detail: error.to_string(),
            },
            other => LoweringReason::InvalidBoundary {
                detail: other.to_string(),
            },
        };
        Self {
            solid: Some(solid),
            reason,
        }
    }

    /// The commit's Fast check failed with `fault_count` faults.
    pub(crate) const fn of_fast_check(fault_count: usize) -> Self {
        Self {
            solid: None,
            reason: LoweringReason::FastCheck {
                fault_count,
                kinds: Vec::new(),
            },
        }
    }

    /// The Full check proved faults.
    pub(crate) fn of_full_check(checks: &[FullBodyCheck]) -> Self {
        let faults = |check: &FullBodyCheck| !check.report().faults.is_empty();
        Self {
            solid: checks.iter().position(faults),
            reason: LoweringReason::FullCheck {
                kinds: kinds(checks.iter().flat_map(|check| &check.report().faults)),
            },
        }
    }

    /// Index of the refused solid among those of the operation's result,
    /// when one is to blame.
    pub const fn solid(&self) -> Option<usize> {
        self.solid
    }

    /// What stopped it.
    pub const fn reason(&self) -> &LoweringReason {
        &self.reason
    }
}

impl fmt::Display for LoweringReason {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let place = |f: &mut fmt::Formatter<'_>, at: &Option<Point3>| match at {
            Some(p) => write!(f, " near ({}, {}, {})", p.x, p.y, p.z),
            None => Ok(()),
        };
        match self {
            Self::InvalidBoundary { detail } => write!(f, "invalid boundary: {detail}"),
            Self::OffCarrier { at, detail } => {
                write!(f, "{detail}")?;
                place(f, at)
            }
            Self::FaceNotCharted { at, detail } => {
                write!(f, "no parameter-space form: {detail}")?;
                place(f, at)
            }
            Self::FastCheck { fault_count, kinds } => {
                write!(f, "{fault_count} faults in the Fast check")?;
                if kinds.is_empty() {
                    Ok(())
                } else {
                    write!(f, ": {kinds:?}")
                }
            }
            Self::FullCheck { kinds } => write!(f, "faults proven by the Full check: {kinds:?}"),
            Self::Store { detail } => write!(f, "refused by the store: {detail}"),
        }
    }
}

impl fmt::Display for LoweringFailure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.solid {
            Some(solid) => write!(f, "solid {solid}: {}", self.reason),
            None => write!(f, "{}", self.reason),
        }
    }
}

impl core::error::Error for LoweringFailure {}

impl crate::PartEdit<'_> {
    /// Why the last operation of this part that built a solid could not
    /// commit it: the reason behind its `LoweringRejected`,
    /// `CandidateTopologyInvalid` or `FullValidationRejected` refusal.
    /// `None` once such an operation commits.
    ///
    /// Read it right after the refusal. Operations that never got as far as
    /// building a solid leave it as it was.
    pub fn lowering_failure(&self) -> Option<&LoweringFailure> {
        self.state.lowering_failure.as_ref()
    }
}
