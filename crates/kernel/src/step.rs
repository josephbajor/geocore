//! STEP (ISO 10303-21) exchange of solid bodies.
//!
//! Export reads bodies into the neutral boundary form and writes one AP214
//! file; import parses a file, verifies each solid against the file's own
//! tolerance, lowers it into topology, and commits all solids atomically.
//! The supported subset is the neutral form's: solids bounded by planes,
//! cylinders, cones, spheres, tori and B-spline surfaces along lines,
//! circles, ellipses, B-spline curves and intersection curves. Faces that
//! share no edges are sewn. Model coordinates are metres.
//!
//! [`PartEdit::import_step`] puts every placed solid of a file into one part.
//! [`Session::import_step_document`](crate::Session::import_step_document)
//! keeps the file's structure: one part per product, and the products'
//! placements, names and colours as a [`StepAssembly`], which
//! [`Session::export_step_document`](crate::Session::export_step_document)
//! writes again.

use kcore::operation::OperationScope;
use kcore::tolerance::Tolerances;
use kgraph::EvalLimits;
use kmodel::brep::Brep;
use kmodel::check::BrepCheckError;
use kmodel::embed::EmbedError;
use kmodel::freeform::FreeformError;
use kmodel::normalize::NormalizeError;
use kmodel::sew::SewError;
use kmodel::ssi::{SsiError, recover::RecoverError};
use kstep::{LengthUnit, ReadOptions, StepNote, StepReadError, StepWriteError, WriteOptions};

use crate::error::Result;
use crate::lower::Lowered;
use crate::operation::{
    BodyCheckReport, ChangeJournal, OperationOutcome, OperationSettings, adapt_transaction_check,
};
use crate::session::{Part, PartEdit};
use crate::{BodyId, FaceId};

mod assembly;
mod document;
#[cfg(test)]
mod tests;
#[cfg(test)]
mod tests_document;
#[cfg(test)]
mod tests_spline;

pub use assembly::{
    StepAssembly, StepAssemblyFault, StepBody, StepColour, StepComponent, StepInstance, StepProduct,
};
pub use document::{
    ExportStepDocumentRequest, ImportStepDocumentRequest, ImportStepDocumentResult,
    StepDocumentImportOutcome,
};

/// Length unit declared by an exported STEP file.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum StepLengthUnit {
    /// Metres: coordinates are written unscaled.
    #[default]
    Metre,
    /// Millimetres: coordinates are written scaled by 1000.
    Millimetre,
}

/// Typed request to write solid bodies as one STEP file.
#[derive(Debug, Clone, PartialEq)]
pub struct ExportStepRequest {
    bodies: Vec<BodyId>,
    unit: StepLengthUnit,
    product_name: String,
    settings: OperationSettings,
}

impl ExportStepRequest {
    /// Construct a request for `bodies`, written in metres.
    pub fn new(bodies: Vec<BodyId>) -> Self {
        Self {
            bodies,
            unit: StepLengthUnit::default(),
            product_name: "part".to_owned(),
            settings: OperationSettings::default(),
        }
    }

    /// Declare and scale to another length unit.
    pub fn with_unit(mut self, unit: StepLengthUnit) -> Self {
        self.unit = unit;
        self
    }

    /// Product name recorded in the file.
    pub fn with_product_name(mut self, name: impl Into<String>) -> Self {
        self.product_name = name.into();
        self
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Bodies written, in file order.
    pub fn bodies(&self) -> &[BodyId] {
        &self.bodies
    }

    /// Declared length unit.
    pub const fn unit(&self) -> StepLengthUnit {
        self.unit
    }

    /// Product name recorded in the file.
    pub fn product_name(&self) -> &str {
        &self.product_name
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// Deterministic STEP text.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ExportStepResult {
    text: String,
}

impl ExportStepResult {
    /// Complete Part 21 exchange file.
    pub fn text(&self) -> &str {
        &self.text
    }

    /// The file as bytes (ASCII).
    pub fn bytes(&self) -> &[u8] {
        self.text.as_bytes()
    }

    /// Consume the result into its text.
    pub fn into_text(self) -> String {
        self.text
    }
}

/// Why nothing was written.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StepExportRefusal {
    /// The request names no body.
    NoBodies,
    /// A body is not a solid of the supported subset.
    OutsideDomain {
        /// Offending body.
        body: BodyId,
    },
    /// The products of a [`StepAssembly`] do not form a tree of instances.
    InvalidAssembly {
        /// What is wrong.
        fault: StepAssemblyFault,
    },
    /// A face given a colour is not a face of the body it is listed with.
    ForeignFace {
        /// The body.
        body: BodyId,
        /// The face.
        face: FaceId,
    },
    /// The writer rejected the assembled boundary description.
    WriterRejected {
        /// Writer diagnostic.
        detail: String,
    },
}

/// Complete value outcome of a STEP export.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StepExportOutcome {
    /// The file was written.
    Written(ExportStepResult),
    /// Nothing was written; the reason is explicit.
    Refused(StepExportRefusal),
}

fn write_options(unit: StepLengthUnit) -> WriteOptions {
    WriteOptions {
        length_unit: match unit {
            StepLengthUnit::Metre => LengthUnit::Metre,
            StepLengthUnit::Millimetre => LengthUnit::Millimetre,
        },
        ..WriteOptions::default()
    }
}

impl StepExportOutcome {
    fn of(written: core::result::Result<String, StepWriteError>) -> Self {
        match written {
            Ok(text) => Self::Written(ExportStepResult { text }),
            Err(error) => Self::Refused(StepExportRefusal::WriterRejected {
                detail: error.to_string(),
            }),
        }
    }

    /// Written file, absent after a refusal.
    pub const fn written(&self) -> Option<&ExportStepResult> {
        match self {
            Self::Written(result) => Some(result),
            Self::Refused(_) => None,
        }
    }

    /// Refusal, absent after success.
    pub const fn refusal(&self) -> Option<&StepExportRefusal> {
        match self {
            Self::Written(_) => None,
            Self::Refused(refusal) => Some(refusal),
        }
    }
}

/// Typed request to read the solids of a STEP file into a part.
#[derive(Debug, Clone, PartialEq)]
pub struct ImportStepRequest<'bytes> {
    bytes: &'bytes [u8],
    settings: OperationSettings,
}

impl<'bytes> ImportStepRequest<'bytes> {
    /// Construct a request using default operation settings.
    pub fn new(bytes: &'bytes [u8]) -> Self {
        Self {
            bytes,
            settings: OperationSettings::default(),
        }
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// File content.
    pub const fn bytes(&self) -> &'bytes [u8] {
        self.bytes
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// An entity class present in the file that no solid needed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StepIgnoredEntity {
    name: String,
    count: usize,
}

impl StepIgnoredEntity {
    /// Entity name; the partial names of a complex instance are joined by `+`.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// Number of instances.
    pub const fn count(&self) -> usize {
        self.count
    }
}

/// Something the reader did to the model, or left out, that a client may want
/// to show. Entities of the file are named by their instance number (`#42`
/// is 42).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StepImportNote {
    /// Faces without common edges were sewn into solids.
    Sewn {
        /// The surface model or solid they come from.
        entity: u64,
        /// Number of faces.
        faces: usize,
        /// Number of solids they form.
        solids: usize,
        /// Faces turned over to agree with the others.
        flipped: usize,
        /// Bound in metres on the distance of the file's edge curves from
        /// the edges of the solids.
        deviation: f64,
    },
    /// Loose faces beside the solids of the file do not close and were left
    /// out.
    NotSewn {
        /// The surface model they come from.
        entity: u64,
        /// Reader diagnostic naming the first gap.
        detail: String,
    },
    /// A solid outside any representation context was read in metres.
    AssumedMetres {
        /// The solid.
        entity: u64,
    },
    /// Face bounds that contradicted the sharing of edges were reversed.
    ReversedBounds {
        /// The solid.
        entity: u64,
        /// Number of bounds.
        bounds: usize,
    },
    /// A colour in the file belongs to no imported solid or face, or is not
    /// stated as red, green and blue.
    IgnoredColour {
        /// The styled item.
        entity: u64,
    },
    /// The faces of a committed body could not be told apart by the file's,
    /// so its face colours were left out.
    UnplacedFaceColours {
        /// The body.
        body: BodyId,
        /// Number of coloured faces.
        faces: usize,
    },
}

/// What the reader says about a file, in the facade's terms.
#[derive(Debug, Default)]
struct Notes {
    schema: Vec<String>,
    ignored: Vec<StepIgnoredEntity>,
    notes: Vec<StepImportNote>,
}

impl Notes {
    fn of(read: Vec<StepNote>) -> Self {
        let mut out = Self::default();
        for note in read {
            let note = match note {
                StepNote::Schema(names) => {
                    out.schema = names;
                    continue;
                }
                StepNote::IgnoredEntities { entity, count } => {
                    let name = entity;
                    out.ignored.push(StepIgnoredEntity { name, count });
                    continue;
                }
                StepNote::Sewn {
                    model,
                    faces,
                    solids,
                    flipped,
                    deviation,
                    ..
                } => StepImportNote::Sewn {
                    entity: model,
                    faces,
                    solids,
                    flipped,
                    deviation,
                },
                StepNote::NotSewn { model, error } => StepImportNote::NotSewn {
                    entity: model,
                    detail: error.to_string(),
                },
                StepNote::AssumedUnits { solid } => StepImportNote::AssumedMetres { entity: solid },
                StepNote::ReversedBounds { solid, bounds } => StepImportNote::ReversedBounds {
                    entity: solid,
                    bounds,
                },
                StepNote::IgnoredColour { item } => StepImportNote::IgnoredColour { entity: item },
                // Every placement is a body or an instance of the result.
                _ => continue,
            };
            out.notes.push(note);
        }
        out
    }
}

/// Atomically committed STEP solids with their validation evidence.
#[derive(Debug)]
pub struct ImportStepResult {
    bodies: Vec<BodyId>,
    journal: ChangeJournal,
    reports: Vec<BodyCheckReport>,
    file: Box<Notes>,
}

impl ImportStepResult {
    /// One body per placed solid, in file order.
    pub fn bodies(&self) -> &[BodyId] {
        &self.bodies
    }

    /// Atomic journal that persisted every body together.
    pub const fn journal(&self) -> &ChangeJournal {
        &self.journal
    }

    /// Full reports in the same order as [`Self::bodies`]; a report may be
    /// indeterminate, never faulted. The list is empty when a Full proof
    /// exhausted the work budget and the bodies rest on their Fast check.
    pub fn reports(&self) -> &[BodyCheckReport] {
        &self.reports
    }

    /// Schema identifiers the file declares.
    pub fn schema(&self) -> &[String] {
        &self.file.schema
    }

    /// Entity classes in the file that no solid needed (product structure,
    /// presentation, parameter-space data).
    pub fn ignored(&self) -> &[StepIgnoredEntity] {
        &self.file.ignored
    }

    /// What the reader repaired, assumed or left out, in file order.
    pub fn notes(&self) -> &[StepImportNote] {
        &self.file.notes
    }
}

/// Why nothing was imported.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StepImportRefusal {
    /// The bytes are not a well-formed exchange structure.
    MalformedFile {
        /// Reader diagnostic naming the instance and line.
        detail: String,
    },
    /// The file may be right, but the kernel does not hold its solids: an
    /// entity class outside the supported subset, a spline of too high a
    /// degree or with a crease, an edge whose place on its surfaces could not
    /// be decided, a cone's apex, or faces that do not close.
    OutsideDomain {
        /// Reader diagnostic naming the instance and line.
        detail: String,
    },
    /// A solid's geometry and topology disagree beyond the file's tolerance.
    InconsistentModel {
        /// Reader diagnostic naming the instance and line.
        detail: String,
    },
    /// Units or placements could not be interpreted.
    ContextRejected {
        /// Reader diagnostic naming the instance and line.
        detail: String,
    },
    /// The file contains no solid of the supported subset.
    NoSolids,
    /// A reader bound on nesting or solid count was exceeded.
    LimitExceeded {
        /// Reader diagnostic.
        detail: String,
    },
    /// A solid could not be lowered into checked topology.
    LoweringRejected {
        /// Index of the solid in file order.
        solid: usize,
    },
    /// The assembled candidate failed before Full reports were available.
    CandidateTopologyInvalid {
        /// Proven topology fault count.
        fault_count: usize,
    },
    /// Full validation found a fault and the import was rolled back.
    FullValidationRejected {
        /// Full evidence captured before rollback; the body identities are
        /// stale.
        reports: Vec<BodyCheckReport>,
    },
}

impl StepImportRefusal {
    fn from_reader(error: &StepReadError) -> Self {
        let detail = error.to_string();
        match error {
            StepReadError::NoSolids => Self::NoSolids,
            error if outside(error) => Self::OutsideDomain { detail },
            StepReadError::Sewing { .. }
            | StepReadError::InvalidGeometry { .. }
            | StepReadError::VertexOffCurve { .. }
            | StepReadError::CurveOffSurface { .. }
            | StepReadError::EdgeCurve { .. }
            | StepReadError::Spline { .. }
            | StepReadError::SplineEdge { .. }
            | StepReadError::NotOriented { .. }
            | StepReadError::InconsistentEdge { .. }
            | StepReadError::InconsistentOrientation { .. }
            | StepReadError::DisconnectedShell { .. }
            | StepReadError::Normalize { .. } => Self::InconsistentModel { detail },
            StepReadError::Units { .. } | StepReadError::Placement { .. } => {
                Self::ContextRejected { detail }
            }
            StepReadError::LimitExceeded { .. } | StepReadError::NestingTooDeep { .. } => {
                Self::LimitExceeded { detail }
            }
            _ => Self::MalformedFile { detail },
        }
    }
}

/// Whether the reader refused a model that may well be right: a class the
/// neutral form does not hold, or a question left undecided.
fn outside(error: &StepReadError) -> bool {
    let curve = |e: &RecoverError| {
        matches!(
            e,
            RecoverError::Undecided(_)
                | RecoverError::Section(
                    SsiError::NotSupported { .. }
                        | SsiError::Coincident
                        | SsiError::Ambiguous { .. }
                        | SsiError::Limit(_),
                )
        )
    };
    let check = |e: &BrepCheckError| matches!(e, BrepCheckError::FaceNotMeasurable(_));
    let normal = |e: &NormalizeError| {
        matches!(
            e,
            NormalizeError::ConeApex { .. } | NormalizeError::CarrierClass { .. }
        )
    };
    match error {
        StepReadError::Unsupported { .. } => true,
        StepReadError::Normalize { error, .. } => normal(error),
        StepReadError::EdgeCurve { error, .. } => curve(error),
        // Only curves certified away from their surfaces are wrong.
        StepReadError::SplineEdge { error, .. } => !matches!(
            error,
            FreeformError::Apart { .. } | FreeformError::Invalid(_)
        ),
        // Splines the canonical form does not take, sound or not.
        StepReadError::Spline { .. } => true,
        StepReadError::NotOriented { error, .. } => check(error),
        StepReadError::Sewing { error, .. } => match &**error {
            // Faces that do not close are a surface, not a broken solid.
            SewError::Free(_) | SewError::Nesting { .. } => true,
            SewError::Form { error, .. } => check(error),
            SewError::Embedding { error, .. } => matches!(**error, EmbedError::Indeterminate(_)),
            SewError::EdgeCurve { error, .. } => curve(error),
            _ => false,
        },
        _ => false,
    }
}

/// Complete value outcome of a STEP import.
#[derive(Debug)]
#[non_exhaustive]
pub enum StepImportOutcome {
    /// Every solid of the file was committed.
    Imported(ImportStepResult),
    /// Nothing was committed; the reason is explicit.
    Refused(StepImportRefusal),
}

impl StepImportOutcome {
    /// Committed result, absent after a refusal.
    pub const fn imported(&self) -> Option<&ImportStepResult> {
        match self {
            Self::Imported(result) => Some(result),
            Self::Refused(_) => None,
        }
    }

    /// Refusal, absent after success.
    pub const fn refusal(&self) -> Option<&StepImportRefusal> {
        match self {
            Self::Imported(_) => None,
            Self::Refused(refusal) => Some(refusal),
        }
    }
}

impl Part<'_> {
    /// Deterministically write solid bodies as one AP214 STEP file.
    ///
    /// Wrong-part and stale identities are rejected before any work. Each
    /// body becomes one `MANIFOLD_SOLID_BREP` or `BREP_WITH_VOIDS`; a body
    /// outside the supported subset refuses the whole export.
    pub fn export_step(
        &self,
        request: ExportStepRequest,
    ) -> Result<OperationOutcome<StepExportOutcome>> {
        let ExportStepRequest {
            bodies,
            unit,
            product_name,
            settings,
        } = request;
        for body in &bodies {
            self.body(body.clone())?;
        }
        let context = settings.context(self.policy)?;
        let scope = OperationScope::new(&context);
        let result = (|| -> Result<StepExportOutcome> {
            if bodies.is_empty() {
                return Ok(StepExportOutcome::Refused(StepExportRefusal::NoBodies));
            }
            let mut all = Brep::default();
            for body in bodies {
                match kmodel::extract::extract_solid(&self.state.store, body.raw()) {
                    Ok(brep) => all.append(&brep),
                    Err(_) => {
                        return Ok(StepExportOutcome::Refused(
                            StepExportRefusal::OutsideDomain { body },
                        ));
                    }
                }
            }
            let options = WriteOptions {
                product_name,
                ..write_options(unit)
            };
            Ok(StepExportOutcome::of(kstep::write_step(&all, &options)))
        })();
        Ok(scope.finish_typed(result))
    }
}

impl PartEdit<'_> {
    /// Read every solid of a STEP file into this part atomically.
    ///
    /// The reader verifies vertices against curves and curves against
    /// surfaces within the file's stated uncertainty, applies units and
    /// assembly placements, and brings each boundary into the kernel's form.
    /// All solids are then lowered and committed together when Full checking
    /// finds no fault; any refusal leaves the part unchanged.
    pub fn import_step(
        &mut self,
        request: ImportStepRequest<'_>,
    ) -> Result<OperationOutcome<StepImportOutcome>> {
        let ImportStepRequest { bytes, settings } = request;
        let tolerances = settings.tolerances();
        let defaults = crate::lower::general_budget_defaults(
            &ktopo::check::CheckBudgetProfile::v1_defaults(ktopo::check::CheckLevel::Full),
        );
        let context = settings
            .context(self.policy)?
            .with_family_budget_defaults(defaults);
        EvalLimits::from_budget_plan(&context.effective_budget())?;
        let mut scope = OperationScope::new(&context);
        let result = (|| -> Result<StepImportOutcome> {
            let refused = |refusal| Ok(StepImportOutcome::Refused(refusal));
            let import = match kstep::read_step_bytes(bytes, &ReadOptions::default()) {
                Ok(import) => import,
                Err(error) => return refused(StepImportRefusal::from_reader(&error)),
            };
            let solids: Vec<&Brep> = import.solids.iter().map(|solid| &solid.brep).collect();
            let committed = match commit(self, &solids, 0, tolerances, &mut scope)? {
                Ok(committed) => committed,
                Err(refusal) => return refused(refusal),
            };
            Ok(StepImportOutcome::Imported(ImportStepResult {
                bodies: committed.bodies,
                journal: committed.journal,
                reports: committed.reports,
                file: Box::new(Notes::of(import.notes)),
            }))
        })();
        Ok(scope.finish_typed(result))
    }
}

/// Solids committed to one part.
struct Committed {
    bodies: Vec<BodyId>,
    journal: ChangeJournal,
    reports: Vec<BodyCheckReport>,
}

/// Commit `solids`, the first of which is the `first`-th of the file, to the
/// part atomically.
fn commit(
    edit: &mut PartEdit<'_>,
    solids: &[&Brep],
    first: usize,
    tolerances: Tolerances,
    scope: &mut OperationScope<'_, '_>,
) -> Result<core::result::Result<Committed, StepImportRefusal>> {
    let part = edit.id.clone();
    let adapt = |checks: &[ktopo::transaction::FullBodyCheck]| {
        checks
            .iter()
            .map(|check| adapt_transaction_check(&part, check))
            .collect::<Vec<_>>()
    };
    let lowered = crate::lower::commit_lowered(edit, solids, tolerances, scope)?;
    Ok(match lowered {
        Lowered::Committed {
            bodies,
            journal,
            checks,
        } => Ok(Committed {
            bodies: bodies
                .into_iter()
                .map(|body| BodyId::new(part.clone(), body))
                .collect(),
            journal: ChangeJournal::from_raw(part.clone(), journal),
            reports: adapt(&checks),
        }),
        Lowered::LoweringRejected(solid) => Err(StepImportRefusal::LoweringRejected {
            solid: first + solid,
        }),
        Lowered::FastFaults(fault_count) => {
            Err(StepImportRefusal::CandidateTopologyInvalid { fault_count })
        }
        Lowered::FullFaults(checks) => Err(StepImportRefusal::FullValidationRejected {
            reports: adapt(&checks),
        }),
    })
}
