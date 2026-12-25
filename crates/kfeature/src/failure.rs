//! Typed per-feature regeneration failures.

use std::fmt;

use kernel::{
    BlendEdgeFault, BlendRefusal, BooleanOperand, BooleanRefusal, EdgeId, GeneralBooleanRefusal,
    Point3, RegionFaultKind, SolidRefusal,
};
use ksketch::ProfileSource;

use crate::document::IssueKind;
use crate::expr::EvalError;
use crate::feature::{BodyRef, BooleanOp, FaceRef};
use crate::geom::GeomError;
use crate::naming::NameError;
use crate::naming::classify::ClassifyError;
use crate::naming::edges::{EdgeRef, EdgeRefError};
use crate::sketch::SketchFailure;

/// Invalid evaluated feature input.
#[derive(Debug, Clone, PartialEq)]
pub enum InputError {
    /// A length, radius, or count that must be positive was not.
    NonPositive {
        /// Input description.
        input: &'static str,
        /// Evaluated value.
        value: f64,
    },
    /// A count that must be an integer in `1..=MAX_PATTERN_COUNT` was not.
    InvalidCount(f64),
    /// A frame could not be formed (zero or parallel directions).
    DegenerateFrame,
    /// A direction input had zero length.
    DegenerateDirection(&'static str),
    /// A profile loop had fewer than three points.
    TooFewProfilePoints,
    /// The extrusion distance was zero.
    ZeroDistance,
    /// A pattern seed is not a hole or a combining extrude.
    NotAToolFeature,
    /// A sketch-profile extrude has an `OnFace` placement base; its
    /// placement is relative to the sketch frame.
    OnFaceRelativeToSketch,
    /// The selected entity lies on no outer loop of the sketch's profiles.
    ProfileNotInSketch(ProfileSource),
    /// `Intersect` needs exactly one swept profile (intersecting with
    /// several disjoint tools one after another would empty the target).
    IntersectNeedsOneProfile {
        /// Number of selected profiles.
        count: usize,
    },
    /// A revolve angle evaluated to zero.
    ZeroAngle,
    /// A revolve angle's magnitude exceeds a whole turn (beyond
    /// [`crate::feature::REVOLVE_FULL_TURN_TOLERANCE`]), or is not finite.
    AngleBeyondFullTurn(f64),
    /// A revolve axis given by a sketch line needs a sketch profile (the
    /// line is read from the profile's sketch).
    AxisLineNeedsSketchProfile,
    /// The revolve axis line is not a line of the profile's sketch.
    AxisLineNotInSketch(ksketch::LineId),
    /// A cone's base and top radii are equal (that is a cylinder).
    EqualConeRadii(f64),
    /// A torus tube radius is not below its spine radius.
    TorusTubeTooThick {
        /// Spine radius.
        major: f64,
        /// Tube radius.
        minor: f64,
    },
}

/// Rule a `revolve_region` refusal names; one variant per facade
/// refusal kind, so callers can react without unpacking the facade value.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RevolveReason {
    /// The axis points coincide or are not finite.
    InvalidAxis,
    /// The profile has points on both sides of the axis.
    CrossesAxis,
    /// The profile touches the axis at an isolated point (the solid would
    /// pinch to a point there).
    AxisContact,
    /// A slanted profile line ends on the axis, so its cone would reach
    /// the apex.
    ConeApex,
    /// An arc not centred on the axis lies on a circle reaching the axis
    /// (horn or spindle torus).
    SpindleTorus,
    /// The angle is outside what the facade turns (zero-like or a whole
    /// turn after snapping) or another sweep dimension is invalid.
    InvalidDimension,
    /// Another region rule (self-intersection, loops touching, ...).
    InvalidRegion(RegionFaultKind),
    /// The swept boundary could not be lowered into checked topology.
    AssemblyRejected,
    /// The assembled candidate failed Fast validation.
    CandidateTopologyInvalid {
        /// Proven topology fault count.
        fault_count: usize,
    },
    /// A refusal kind this crate does not know yet.
    Unrecognized,
}

impl RevolveReason {
    /// Reason of a facade refusal.
    pub fn of(refusal: &SolidRefusal) -> RevolveReason {
        match refusal {
            SolidRefusal::InvalidRegion(fault) => match fault.kind() {
                RegionFaultKind::InvalidAxis => RevolveReason::InvalidAxis,
                RegionFaultKind::CrossesAxis => RevolveReason::CrossesAxis,
                RegionFaultKind::AxisContact => RevolveReason::AxisContact,
                RegionFaultKind::ConeApex => RevolveReason::ConeApex,
                RegionFaultKind::SpindleTorus => RevolveReason::SpindleTorus,
                RegionFaultKind::InvalidDimension => RevolveReason::InvalidDimension,
                other => RevolveReason::InvalidRegion(other),
            },
            SolidRefusal::AssemblyRejected => RevolveReason::AssemblyRejected,
            SolidRefusal::CandidateTopologyInvalid { fault_count } => {
                RevolveReason::CandidateTopologyInvalid {
                    fault_count: *fault_count,
                }
            }
            _ => RevolveReason::Unrecognized,
        }
    }
}

/// Reason the general Boolean engine gave for building nothing; one
/// variant per [`GeneralBooleanRefusal`] kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GeneralBooleanReason {
    /// An operand is not bounded by planes and cylinders with line and
    /// circle edges.
    OperandOutsideDomain(BooleanOperand),
    /// An operand violates the neutral boundary form's rules.
    OperandInvalid(BooleanOperand),
    /// A comparison fell between the engine's same and distinct tolerances.
    AmbiguousGeometry,
    /// Faces of the operands touch tangentially.
    TangentContact,
    /// Two faces meet in a curve that is neither a line nor a circle (for
    /// example an oblique plane/cylinder or crossing cylinders).
    NonRepresentableIntersection,
    /// The result would not be a manifold solid.
    NonManifoldResult,
    /// A result region is too thin to classify.
    DegenerateSliver,
    /// The engine found its own intermediate state inconsistent.
    EngineInconsistency,
    /// The result could not be lowered into checked topology.
    LoweringRejected,
    /// A refusal kind this crate does not know yet.
    Unrecognized,
}

impl GeneralBooleanReason {
    /// Reason and model-space point (when the refusal carries one).
    pub fn of(refusal: &GeneralBooleanRefusal) -> (GeneralBooleanReason, Option<Point3>) {
        use GeneralBooleanReason as R;
        match *refusal {
            GeneralBooleanRefusal::OperandOutsideDomain { operand } => {
                (R::OperandOutsideDomain(operand), None)
            }
            GeneralBooleanRefusal::OperandInvalid { operand } => (R::OperandInvalid(operand), None),
            GeneralBooleanRefusal::AmbiguousGeometry { at } => (R::AmbiguousGeometry, Some(at)),
            GeneralBooleanRefusal::TangentContact { at } => (R::TangentContact, Some(at)),
            GeneralBooleanRefusal::NonRepresentableIntersection { at } => {
                (R::NonRepresentableIntersection, Some(at))
            }
            GeneralBooleanRefusal::NonManifoldResult { at } => (R::NonManifoldResult, Some(at)),
            GeneralBooleanRefusal::DegenerateSliver { at } => (R::DegenerateSliver, Some(at)),
            GeneralBooleanRefusal::EngineInconsistency => (R::EngineInconsistency, None),
            GeneralBooleanRefusal::LoweringRejected => (R::LoweringRejected, None),
            _ => (R::Unrecognized, None),
        }
    }
}

/// Why the facade's edge blend built nothing; one variant per
/// [`BlendRefusal`] kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BlendReason {
    /// The feature names no edge.
    NoEdges,
    /// The blend size is not finite and positive.
    InvalidSize,
    /// The target has a carrier or boundary form the blend cannot read.
    BodyOutsideDomain,
    /// A resolved edge is not an edge of the target.
    EdgeNotOnBody,
    /// Two edge references resolve to the same edge.
    DuplicateEdge,
    /// The edge is outside the supported configurations.
    EdgeOutsideDomain(BlendEdgeFault),
    /// The blend's own geometry cannot be generated at this size (it
    /// would reach the axis of a circular edge).
    ToolRejected,
    /// The general Boolean engine refused to apply the edge's blend.
    EngineRefused(GeneralBooleanReason),
    /// The blend is larger than a neighbouring face or runs into other
    /// geometry.
    Interference,
    /// The result boundary could not be lowered into checked topology.
    LoweringRejected,
    /// The lowered candidate failed Fast validation.
    CandidateTopologyInvalid {
        /// Proven topology fault count.
        fault_count: usize,
    },
    /// Full checking proved a fault in the candidate.
    FullValidationRejected,
    /// A refusal kind this crate does not know yet.
    Unrecognized,
}

impl BlendReason {
    /// Reason of a facade refusal, the edge it names (when it names one),
    /// and the engine's model-space point (for engine refusals naming one).
    pub fn of(refusal: &BlendRefusal) -> (BlendReason, Option<&EdgeId>, Option<Point3>) {
        use BlendReason as R;
        match refusal {
            BlendRefusal::NoEdges => (R::NoEdges, None, None),
            BlendRefusal::InvalidSize => (R::InvalidSize, None, None),
            BlendRefusal::BodyOutsideDomain => (R::BodyOutsideDomain, None, None),
            BlendRefusal::EdgeNotOnBody { edge } => (R::EdgeNotOnBody, Some(edge), None),
            BlendRefusal::DuplicateEdge { edge } => (R::DuplicateEdge, Some(edge), None),
            BlendRefusal::EdgeOutsideDomain { edge, fault } => {
                (R::EdgeOutsideDomain(*fault), Some(edge), None)
            }
            BlendRefusal::ToolRejected { edge } => (R::ToolRejected, Some(edge), None),
            BlendRefusal::EngineRefused { edge, reason } => {
                let (reason, at) = GeneralBooleanReason::of(reason);
                (R::EngineRefused(reason), Some(edge), at)
            }
            BlendRefusal::Interference { edge } => (R::Interference, Some(edge), None),
            BlendRefusal::LoweringRejected => (R::LoweringRejected, None, None),
            BlendRefusal::CandidateTopologyInvalid { fault_count } => (
                R::CandidateTopologyInvalid {
                    fault_count: *fault_count,
                },
                None,
                None,
            ),
            BlendRefusal::FullValidationRejected { .. } => (R::FullValidationRejected, None, None),
            _ => (R::Unrecognized, None, None),
        }
    }
}

/// Why one feature could not be built.
#[derive(Debug, Clone, PartialEq)]
pub enum FeatureFailure {
    /// An input expression failed to evaluate.
    Expression {
        /// Expression source.
        source: String,
        /// Evaluation error.
        error: EvalError,
    },
    /// An evaluated input is invalid.
    InvalidInput(InputError),
    /// A structural reference problem (unknown, forward, consumed twice).
    Reference(IssueKind),
    /// A referenced feature exists but has no such output.
    DanglingBody(BodyRef),
    /// A persistent face reference did not resolve.
    DanglingFace {
        /// The reference.
        face: FaceRef,
        /// Resolution failure.
        error: NameError,
    },
    /// The placement face exists but its frame could not be determined
    /// through the facade (e.g. it is not planar).
    PlacementFace(GeomError),
    /// A facade operation returned an error.
    Kernel {
        /// Facade operation name.
        operation: &'static str,
        /// Facade error with its lower-layer source.
        error: kernel::Error,
    },
    /// The general Boolean engine refused: the reason, the model-space
    /// point it names (when it names one), and the facade refusal.
    GeneralBooleanRefused {
        /// Requested operation.
        op: BooleanOp,
        /// Pattern instance (0 outside patterns).
        instance: u32,
        /// Refusal kind.
        reason: GeneralBooleanReason,
        /// Model-space point near the problem, when the engine names one.
        at: Option<Point3>,
        /// Facade refusal.
        refusal: GeneralBooleanRefusal,
    },
    /// The facade Boolean refused, with its typed refusal evidence (any
    /// refusal of the certified pipelines).
    BooleanRefused {
        /// Requested operation.
        op: BooleanOp,
        /// Pattern instance (0 outside patterns).
        instance: u32,
        /// Kernel refusal.
        refusal: BooleanRefusal,
    },
    /// The facade returned an outcome variant this crate does not know;
    /// treated as a failure rather than guessed.
    UnrecognizedOutcome(&'static str),
    /// A pattern instance did not leave exactly one body to continue with.
    PatternBodyCount {
        /// Instance whose combination split or emptied the target.
        instance: u32,
        /// Number of result bodies.
        count: usize,
    },
    /// A combine with several swept profiles left other than one body
    /// before profile `profile` (0-based) could be applied.
    ProfileBodyCount {
        /// Profile about to be combined.
        profile: usize,
        /// Number of current bodies.
        count: usize,
    },
    /// The sketch feature did not regenerate (with the solver's evidence).
    Sketch(Box<SketchFailure>),
    /// `extrude_region` refused to sweep profile `profile` (0-based, in
    /// selection order).
    SweepRefused {
        /// Profile index in selection order.
        profile: usize,
        /// Facade refusal.
        refusal: SolidRefusal,
    },
    /// `revolve_region` refused to turn profile `profile` (0-based, in
    /// selection order).
    RevolveRefused {
        /// Profile index in selection order.
        profile: usize,
        /// Refusal kind.
        reason: RevolveReason,
        /// Facade refusal (with the loop and segment it names).
        refusal: SolidRefusal,
    },
    /// Edge reference `index` of a chamfer or fillet did not resolve on
    /// the regenerated target.
    EdgeUnresolved {
        /// Position in the feature's edge list.
        index: u32,
        /// The reference (boxed: it holds two face names).
        edge: Box<EdgeRef>,
        /// Resolver error.
        error: Box<EdgeRefError>,
    },
    /// The facade refused a chamfer or fillet: the reason, the edge
    /// reference it names (when the facade names an edge), and the facade
    /// refusal.
    BlendRefused {
        /// Position of the named edge in the feature's edge list.
        index: Option<u32>,
        /// The named edge's reference (boxed: it holds two face names).
        edge: Option<Box<EdgeRef>>,
        /// Refusal kind.
        reason: BlendReason,
        /// Model-space point near the problem, when the engine names one.
        at: Option<Point3>,
        /// Facade refusal.
        refusal: BlendRefusal,
    },
    /// Faces of a constructed body could not be named.
    Naming(ClassifyError),
    /// A geometric query needed by the feature failed.
    Geometry(GeomError),
}

impl fmt::Display for FeatureFailure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for FeatureFailure {}

impl From<ClassifyError> for FeatureFailure {
    fn from(error: ClassifyError) -> Self {
        FeatureFailure::Naming(error)
    }
}

impl From<GeomError> for FeatureFailure {
    fn from(error: GeomError) -> Self {
        FeatureFailure::Geometry(error)
    }
}

impl From<SketchFailure> for FeatureFailure {
    fn from(failure: SketchFailure) -> Self {
        FeatureFailure::Sketch(Box::new(failure))
    }
}

impl From<InputError> for FeatureFailure {
    fn from(error: InputError) -> Self {
        FeatureFailure::InvalidInput(error)
    }
}

/// Wrap a facade error with the operation name.
pub(crate) fn kernel(operation: &'static str) -> impl Fn(kernel::Error) -> FeatureFailure {
    move |error| FeatureFailure::Kernel { operation, error }
}
