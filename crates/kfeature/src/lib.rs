//! `kfeature` - parametric feature history above the `kernel` facade.
//!
//! This crate owns named parameters and expressions ([`expr`], [`params`]),
//! the ordered feature history ([`feature`], [`document`]), constrained
//! sketches whose solved profiles drive extrusions and revolves
//! ([`sketch`]), primitives (block, cylinder, sphere, cone, torus), persistent
//! topological naming ([`naming`]), deterministic regeneration that rebuilds
//! only what changed ([`incremental`], [`regen`]), and a canonical text
//! format ([`serialize`]). It reaches modeling operations only through the
//! supported `kernel` facade, all from one execution seam (`exec`).
//!
//! A minimal parametric model: a plate with one through hole whose
//! diameter is a parameter.
//!
//! ```
//! use kfeature::{
//!     BodyRef, CombineMode, Document, Expr, FaceName, FaceRole, FeatureKind, FeatureStatus,
//!     HoleDepth, Placement, PolygonProfile, Profile,
//! };
//!
//! let e = |s: &str| Expr::parse(s).unwrap();
//! let mut doc = Document::new();
//! doc.add_parameter("L", "40 mm").unwrap();
//! doc.add_parameter("T", "5 mm").unwrap();
//! doc.add_parameter("D", "8 mm").unwrap();
//! let plate = doc.add_feature(
//!     "plate",
//!     FeatureKind::Extrude {
//!         placement: Placement::world(),
//!         profile: Profile::Polygon(PolygonProfile {
//!             outer: vec![
//!                 [e("0"), e("0")],
//!                 [e("L"), e("0")],
//!                 [e("L"), e("L")],
//!                 [e("0"), e("L")],
//!             ],
//!             holes: vec![],
//!         }),
//!         distance: e("T"),
//!         mode: CombineMode::NewBody,
//!         options: Box::default(),
//!     },
//! );
//! let hole = doc.add_feature(
//!     "hole",
//!     FeatureKind::Hole {
//!         target: BodyRef::first(plate),
//!         placement: Placement::world().with_offset([e("0"), e("0"), e("T")]),
//!         position: [e("L / 2"), e("L / 2")],
//!         diameter: e("D"),
//!         depth: HoleDepth::ThroughAll,
//!     },
//! );
//! let model = doc.regenerate();
//! assert_eq!(model.status(hole), Some(&FeatureStatus::Ok));
//! let [result] = model.final_bodies() else { panic!("one body") };
//! let volume = model.volume(*result).unwrap();
//! let (l, t, r) = (0.04_f64, 0.005_f64, 0.004_f64);
//! let expected = l * l * t - core::f64::consts::PI * r * r * t;
//! assert!((volume.value() - expected).abs() <= 1e-9 * expected);
//! // The top cap keeps its persistent name through the hole cut.
//! let top = FaceName::new(plate, FaceRole::CapEnd);
//! assert!(model.resolve_face(*result, &top).is_ok());
//! ```

mod compare;
mod configuration;
pub mod document;
mod exec;
pub mod expr;
pub mod failure;
pub mod feature;
pub mod geom;
mod history;
pub mod incremental;
mod inquiry;
pub mod naming;
pub mod params;
mod probe;
pub mod regen;
pub mod serialize;
pub mod sketch;

#[cfg(test)]
mod tests;

pub use configuration::{Configuration, MAX_CONFIGURATIONS};
pub use document::{CombineStrategy, DocError, Document, IssueKind, ReferenceIssue};
pub use exec::{BuiltBody, MAX_PATTERN_COUNT};
pub use expr::{EvalError, Expr, ExprError, ExprErrorKind, Scope};
pub use failure::{
    BlendReason, FeatureFailure, GeneralBooleanReason, InputError, LocalOpReason, RevolveReason,
    ShellReason, SweepReason, TransformReason,
};
pub use feature::{
    BodyRef, BodyUse, BooleanOp, ChamferShape, CombineMode, DrillDef, ExtrudeDraft, ExtrudeExtent,
    ExtrudeOptions, ExtrudeWall, FaceRef, FaceSurface, Feature, FeatureId, FeatureKind, HoleDepth,
    HoleEntry, HolePositions, MirrorMode, PathProfile, PathSegment, PatternLayout, Placement,
    PlacementBase, PolygonProfile, Profile, REVOLVE_FULL_TURN_TOLERANCE, RevolveAxis,
    RevolveExtent, RigidMotion, ShellSide, SplitKeep,
};
pub use incremental::{RegenReport, Regenerator};
pub use naming::edges::{EdgeRef, EdgeRefError};
pub use naming::{
    BlockSide, EdgeName, FaceName, FaceNames, FaceRole, NameError, NameStep, PieceNames, VertexName,
};
pub use params::{ParamError, Parameter, ParameterTable};
pub use probe::{BodyProbe, EmbeddingCheck, EntityName, Named, NamedClearance, NamedLocation};
pub use regen::{FeatureRecord, FeatureStatus, Measurement, QueryError, RegenResult};
pub use serialize::{ParseError, ParseErrorKind, parse_document, write_document};
pub use sketch::{
    ConstraintRule, DimensionBinding, ProfileSelection, SketchDef, SketchDiagnosis,
    SketchEditError, SketchFailure, SketchMeasure, SketchProfile, SketchPurpose, SolvedSketch,
};

/// The sketch crate, re-exported so documents can be built without a
/// separate dependency.
pub use ksketch;
