//! Typed per-feature regeneration failures.

mod local;

use std::fmt;

use kernel::{
    BlendEdgeFault, BlendRefusal, BodyEmbeddingFault, BooleanOperand, BooleanRefusal, CheckEntity,
    EdgeId, FaceId, GeneralBooleanRefusal, LocalOpRefusal, PatternFault, Point3, RegionFaultKind,
    ShellRefusal, SolidRefusal, SweepPathFaultKind, SweepRefusal, TransformError, TransformRefusal,
};
use ksketch::ProfileSource;

pub use local::LocalOpReason;

use crate::document::IssueKind;
use crate::expr::EvalError;
use crate::feature::{BodyRef, BooleanOp, FaceRef};
use crate::geom::GeomError;
use crate::naming::classify::ClassifyError;
use crate::naming::edges::{EdgeRef, EdgeRefError};
use crate::naming::{FaceName, NameError};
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
    /// A distance or thickness that may be zero was negative, or no number.
    Negative {
        /// Input description.
        input: &'static str,
        /// Evaluated value.
        value: f64,
    },
    /// The walls along a profile's outlines run into each other or fill the
    /// profile: there are not as many as outlines.
    WallsMeet {
        /// Outlines of the profile.
        outlines: usize,
        /// Separate walls along them.
        walls: usize,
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
    /// A sweep's profile selects other than exactly one region.
    SweepNeedsOneProfile {
        /// Number of selected profiles.
        count: usize,
    },
    /// A face offset, draft or face move lists no face.
    NoFaces,
    /// A pattern has more than [`crate::MAX_PATTERN_COUNT`] instances.
    TooManyInstances(u64),
    /// A pattern leaves out its seed, instance 0.
    SeedSkipped,
    /// A layout uses more points than it lists.
    TooFewPoints {
        /// Instances asked for.
        count: u32,
        /// Points listed.
        points: usize,
    },
    /// The sketch has no point with this id.
    PointNotInSketch(ksketch::PointId),
    /// A sketch point that places something can still move, and the sketch
    /// does not allow that ([`crate::ConstraintRule`]).
    SketchPointFree(ksketch::PointId),
    /// A layout or a hole list names a point twice.
    RepeatedPoint(ksketch::PointId),
    /// A path lists something other than a line or an arc of its sketch, or
    /// nothing.
    NotAPathSegment(Option<ProfileSource>),
    /// A path segment does not start where the one before it ends.
    PathNotConnected(ProfileSource),
    /// A hole lists no position.
    NoHoles,
    /// A counterbore or countersink is not wider than the bore.
    EntryNotWider {
        /// Diameter of the entry.
        entry: f64,
        /// Diameter of the bore.
        bore: f64,
    },
    /// A counterbore or countersink reaches the full depth of the hole.
    EntryTooDeep {
        /// Depth of the entry.
        entry: f64,
        /// Depth of the full diameter.
        hole: f64,
    },
    /// The included angle of a cone is not between zero and half a turn.
    InvalidConeAngle(f64),
    /// An extrusion through all needs a target to go through.
    ThroughAllNeedsTarget,
    /// The face an extrusion ends at lies in the profile plane or runs
    /// through the profile, or the distance takes the end back to it.
    EndFaceMeetsProfile,
    /// The face an extrusion ends at is parallel to the extrusion.
    EndFaceAlongExtrusion,
    /// A drafted extrusion can end only at a face parallel to its profile.
    DraftToSlantedFace,
    /// The plane of a split leaves the whole body on one side.
    PlaneMissesBody,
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

/// The first face among the entities of a refusal.
fn first_face(entities: &[CheckEntity]) -> Option<&FaceId> {
    entities.iter().find_map(|entity| match entity {
        CheckEntity::Face(face) => Some(face),
        _ => None,
    })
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
    /// The blended boundary would touch or pass through itself.
    NotEmbedded(BodyEmbeddingFault),
    /// Whether the blended boundary meets itself could not be decided.
    EmbeddingUndecided,
    /// The result boundary could not be lowered into checked topology.
    LoweringRejected,
    /// The lowered candidate failed Fast validation.
    CandidateTopologyInvalid {
        /// Proven topology fault count.
        fault_count: usize,
    },
    /// Full checking proved a fault in the candidate.
    FullValidationRejected,
    /// An unequal chamfer came without a reference face.
    NoReferenceFace,
    /// The reference face is not a face of the target.
    FaceNotOnBody,
    /// The edge does not bound the reference face.
    EdgeOffReferenceFace,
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
            BlendRefusal::NotEmbedded(found) => {
                (R::NotEmbedded(found.fault()), None, Some(found.witness()))
            }
            BlendRefusal::EmbeddingUndecided(gap) => (R::EmbeddingUndecided, None, gap.near()),
            BlendRefusal::NoReferenceFace => (R::NoReferenceFace, None, None),
            BlendRefusal::FaceNotOnBody { .. } => (R::FaceNotOnBody, None, None),
            BlendRefusal::EdgeOffReferenceFace { edge } => {
                (R::EdgeOffReferenceFace, Some(edge), None)
            }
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

/// Why the facade's shell or face offset built nothing; one variant per
/// [`ShellRefusal`] kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ShellReason {
    /// The target is not a solid the neutral form holds.
    OutsideDomain,
    /// A resolved face is not a face of the target.
    FaceNotInBody,
    /// A face is listed twice (two names resolve to one face).
    DuplicateFace,
    /// An offset is not finite, or the thickness not positive and finite.
    InvalidDistance,
    /// Every face is open: no wall would remain.
    NothingLeft,
    /// A face's carrier vanishes (a radius reaches zero).
    SurfaceCollapses,
    /// The search for the walls reached its work limit first.
    SearchExhausted,
    /// An edge's length or arc vanishes.
    EdgeCollapses,
    /// An edge's ends overtake each other (a wall thicker than the part).
    EdgeReverses,
    /// The faces of a tangent junction move by different distances.
    UnequalTangentOffsets,
    /// Moved faces meet in a curve outside lines, circles and ellipses.
    NonRepresentableMeeting,
    /// The moved faces of an edge no longer meet.
    FacesNoLongerMeet,
    /// The moved faces around a vertex no longer meet in one point.
    VertexUnresolved,
    /// A face's loops reversed, or the volume is no longer positive.
    Inverted,
    /// A guarded comparison landed in the guard band.
    AmbiguousGeometry,
    /// The moved boundary violates the neutral-form conventions.
    InvalidResult,
    /// The general Boolean that hollows the solid refused.
    BooleanRefused,
    /// The moved boundary would pass through or touch itself.
    NotEmbedded(BodyEmbeddingFault),
    /// Whether the moved boundary meets itself could not be decided.
    EmbeddingUndecided,
    /// The result could not be lowered into checked topology.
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

impl ShellReason {
    /// Reason of a facade refusal, the face it names (if any) and the
    /// model-space point it names (if any).
    pub fn of(refusal: &ShellRefusal) -> (ShellReason, Option<&FaceId>, Option<Point3>) {
        use ShellReason as R;
        match refusal {
            ShellRefusal::OutsideDomain => (R::OutsideDomain, None, None),
            ShellRefusal::FaceNotInBody { face } => (R::FaceNotInBody, Some(face), None),
            ShellRefusal::DuplicateFace { face } => (R::DuplicateFace, Some(face), None),
            ShellRefusal::InvalidDistance => (R::InvalidDistance, None, None),
            ShellRefusal::NothingLeft => (R::NothingLeft, None, None),
            ShellRefusal::SurfaceCollapses { face } => (R::SurfaceCollapses, Some(face), None),
            ShellRefusal::SearchExhausted { face } => (R::SearchExhausted, Some(face), None),
            ShellRefusal::EdgeCollapses { at } => (R::EdgeCollapses, None, Some(*at)),
            ShellRefusal::EdgeReverses { at } => (R::EdgeReverses, None, Some(*at)),
            ShellRefusal::UnequalTangentOffsets { at } => {
                (R::UnequalTangentOffsets, None, Some(*at))
            }
            ShellRefusal::NonRepresentableMeeting { at } => {
                (R::NonRepresentableMeeting, None, Some(*at))
            }
            ShellRefusal::FacesNoLongerMeet { at } => (R::FacesNoLongerMeet, None, Some(*at)),
            ShellRefusal::VertexUnresolved { at } => (R::VertexUnresolved, None, Some(*at)),
            ShellRefusal::Inverted => (R::Inverted, None, None),
            ShellRefusal::AmbiguousGeometry { at } => (R::AmbiguousGeometry, None, Some(*at)),
            ShellRefusal::InvalidResult => (R::InvalidResult, None, None),
            ShellRefusal::BooleanRefused => (R::BooleanRefused, None, None),
            ShellRefusal::NotEmbedded(found) => (
                R::NotEmbedded(found.fault()),
                first_face(found.entities()),
                Some(found.witness()),
            ),
            ShellRefusal::EmbeddingUndecided(gap) => (
                R::EmbeddingUndecided,
                first_face(gap.entities()),
                gap.near(),
            ),
            ShellRefusal::LoweringRejected => (R::LoweringRejected, None, None),
            ShellRefusal::CandidateTopologyInvalid { fault_count } => (
                R::CandidateTopologyInvalid {
                    fault_count: *fault_count,
                },
                None,
                None,
            ),
            ShellRefusal::FullValidationRejected { .. } => (R::FullValidationRejected, None, None),
            _ => (R::Unrecognized, None, None),
        }
    }
}

/// Why the facade's mirror, scale or body pattern built nothing; one
/// variant per [`TransformRefusal`] kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TransformReason {
    /// The mirror plane or scale factor is invalid.
    InvalidTransform(TransformError),
    /// The pattern parameters are invalid.
    InvalidPattern(PatternFault),
    /// The target has a carrier or boundary form the neutral form does
    /// not hold.
    OutsideDomain,
    /// The image overflows or underflows the representable range.
    ImageNotRepresentable,
    /// The image could not be lowered into checked topology.
    LoweringRejected,
    /// The image failed Fast validation.
    CandidateTopologyInvalid {
        /// Proven topology fault count.
        fault_count: usize,
    },
    /// Full checking proved a fault in the image.
    FullValidationRejected,
    /// A refusal kind this crate does not know yet.
    Unrecognized,
}

impl TransformReason {
    /// Reason of a facade refusal.
    pub fn of(refusal: &TransformRefusal) -> TransformReason {
        use TransformReason as R;
        match refusal {
            TransformRefusal::InvalidTransform(error) => R::InvalidTransform(*error),
            TransformRefusal::InvalidPattern(fault) => R::InvalidPattern(*fault),
            TransformRefusal::OutsideDomain => R::OutsideDomain,
            TransformRefusal::ImageNotRepresentable => R::ImageNotRepresentable,
            TransformRefusal::LoweringRejected => R::LoweringRejected,
            TransformRefusal::CandidateTopologyInvalid { fault_count } => {
                R::CandidateTopologyInvalid {
                    fault_count: *fault_count,
                }
            }
            TransformRefusal::FullValidationRejected { .. } => R::FullValidationRejected,
            _ => R::Unrecognized,
        }
    }
}

/// Why the facade's path sweep built nothing; one variant per
/// [`SweepRefusal`] kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SweepReason {
    /// The profile violates a region rule.
    InvalidRegion(RegionFaultKind),
    /// The path violates a path rule.
    InvalidPath(SweepPathFaultKind),
    /// The profile reaches or crosses the axis of a path arc.
    RegionReachesAxis,
    /// Two path pieces sweep overlapping volume.
    SelfIntersection,
    /// The swept boundary would pass through or touch itself.
    NotEmbedded(BodyEmbeddingFault),
    /// Whether the swept boundary meets itself could not be decided.
    EmbeddingUndecided,
    /// The path returns to its start without matching the start frame.
    ClosureMismatch,
    /// The boundary could not be assembled into checked topology.
    AssemblyRejected,
    /// The candidate failed Fast validation.
    CandidateTopologyInvalid {
        /// Proven topology fault count.
        fault_count: usize,
    },
    /// A refusal kind this crate does not know yet.
    Unrecognized,
}

impl SweepReason {
    /// Reason of a facade refusal and the path pieces it names.
    pub fn of(refusal: &SweepRefusal) -> (SweepReason, [Option<u32>; 2]) {
        use SweepReason as R;
        let piece = |i: usize| u32::try_from(i).ok();
        let pieces = |named: &Option<[usize; 2]>| named.map_or([None; 2], |two| two.map(piece));
        match refusal {
            SweepRefusal::InvalidRegion { kind, .. } => (R::InvalidRegion(*kind), [None; 2]),
            SweepRefusal::InvalidPath { kind, segment } => {
                (R::InvalidPath(*kind), [segment.and_then(piece), None])
            }
            SweepRefusal::RegionReachesAxis { segment } => {
                (R::RegionReachesAxis, [piece(*segment), None])
            }
            SweepRefusal::SelfIntersection { first, second } => {
                (R::SelfIntersection, [piece(*first), piece(*second)])
            }
            SweepRefusal::NotEmbedded {
                fault, segments, ..
            } => (R::NotEmbedded(*fault), pieces(segments)),
            SweepRefusal::EmbeddingUndecided { segments, .. } => {
                (R::EmbeddingUndecided, pieces(segments))
            }
            SweepRefusal::ClosureMismatch => (R::ClosureMismatch, [None; 2]),
            SweepRefusal::AssemblyRejected => (R::AssemblyRejected, [None; 2]),
            SweepRefusal::CandidateTopologyInvalid { fault_count } => (
                R::CandidateTopologyInvalid {
                    fault_count: *fault_count,
                },
                [None; 2],
            ),
            _ => (R::Unrecognized, [None; 2]),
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
    /// The reference face of an unequal chamfer is not one face of the
    /// regenerated target.
    ReferenceFaceUnresolved {
        /// The name (boxed: names carry a path).
        face: Box<FaceName>,
        /// Resolution failure.
        error: NameError,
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
    /// Face name `index` of a shell's open list or an offset's face list
    /// resolves to no face of the regenerated target.
    FaceUnresolved {
        /// Position in the feature's face list.
        index: u32,
        /// The name (boxed: names carry a path).
        face: Box<FaceName>,
        /// Resolution failure.
        error: NameError,
    },
    /// The facade refused a shell or face offset: the reason, the listed
    /// face it names (when it names one), the model-space point it names
    /// (when it names one), and the facade refusal.
    ShellRefused {
        /// Refusal kind.
        reason: ShellReason,
        /// Name of the face the facade names, when it is a listed face.
        face: Option<Box<FaceName>>,
        /// Model-space point near the problem.
        at: Option<Point3>,
        /// Facade refusal.
        refusal: ShellRefusal,
    },
    /// The facade refused a draft, face move or face replacement: the
    /// reason, the face and the model-space point it names (when it names
    /// them), and the facade refusal.
    LocalOpRefused {
        /// Refusal kind.
        reason: LocalOpReason,
        /// Name of the face the facade names.
        face: Option<Box<FaceName>>,
        /// Model-space point near the problem.
        at: Option<Point3>,
        /// Facade refusal.
        refusal: LocalOpRefusal,
    },
    /// The facade refused a mirror, scale, or body pattern.
    TransformRefused {
        /// Refusal kind.
        reason: TransformReason,
        /// Facade refusal.
        refusal: TransformRefusal,
    },
    /// The facade refused a path sweep: the reason, the path pieces it
    /// names (0-based), and the facade refusal.
    PathSweepRefused {
        /// Refusal kind.
        reason: SweepReason,
        /// Path pieces the refusal names.
        pieces: [Option<u32>; 2],
        /// Facade refusal.
        refusal: SweepRefusal,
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
