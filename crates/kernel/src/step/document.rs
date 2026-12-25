//! STEP documents into and out of a session: one part per product.

use kcore::operation::OperationScope;
use kgraph::EvalLimits;
use kmodel::brep::Brep;
use kstep::{ReadOptions, StepReadError};

use super::assembly::{by_index, colour, rgb};
use super::{
    Committed, Notes, StepAssembly, StepAssemblyFault, StepBody, StepComponent, StepExportOutcome,
    StepExportRefusal, StepIgnoredEntity, StepImportNote, StepImportRefusal, StepLengthUnit,
    StepProduct, commit, write_options,
};
use crate::error::Result;
use crate::operation::{BodyCheckReport, ChangeJournal, OperationOutcome, OperationSettings};
use crate::session::Session;
use crate::{FaceId, PartId};

/// Typed request to read a STEP file with its product structure.
#[derive(Debug, Clone, PartialEq)]
pub struct ImportStepDocumentRequest<'bytes> {
    bytes: &'bytes [u8],
    settings: OperationSettings,
}

impl<'bytes> ImportStepDocumentRequest<'bytes> {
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

/// A STEP document in the session.
#[derive(Debug)]
pub struct ImportStepDocumentResult {
    assembly: StepAssembly,
    journals: Vec<ChangeJournal>,
    reports: Vec<BodyCheckReport>,
    file: Box<Notes>,
}

impl ImportStepDocumentResult {
    /// The products with their bodies, names, colours and placements.
    pub const fn assembly(&self) -> &StepAssembly {
        &self.assembly
    }

    /// Consume the result into the assembly.
    pub fn into_assembly(self) -> StepAssembly {
        self.assembly
    }

    /// The commit of each new part, in the order of the products with bodies.
    pub fn journals(&self) -> &[ChangeJournal] {
        &self.journals
    }

    /// Full reports of the bodies, product by product. The bodies of a part
    /// whose Full proof exhausted the work budget rest on their Fast check
    /// and have none.
    pub fn reports(&self) -> &[BodyCheckReport] {
        &self.reports
    }

    /// Schema identifiers the file declares.
    pub fn schema(&self) -> &[String] {
        &self.file.schema
    }

    /// Entity classes in the file that nothing imported needed.
    pub fn ignored(&self) -> &[StepIgnoredEntity] {
        &self.file.ignored
    }

    /// What the reader repaired, assumed or left out, in file order.
    pub fn notes(&self) -> &[StepImportNote] {
        &self.file.notes
    }
}

/// Complete value outcome of a STEP document import.
#[derive(Debug)]
#[non_exhaustive]
pub enum StepDocumentImportOutcome {
    /// Every product of the file is in the session.
    Imported(ImportStepDocumentResult),
    /// The session is unchanged; the reason is explicit. Solids are counted
    /// through the products in order, every one once.
    Refused(StepImportRefusal),
}

impl StepDocumentImportOutcome {
    /// Imported document, absent after a refusal.
    pub const fn imported(&self) -> Option<&ImportStepDocumentResult> {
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

/// Typed request to write an assembly as one STEP file.
#[derive(Debug, Clone, PartialEq)]
pub struct ExportStepDocumentRequest {
    assembly: StepAssembly,
    unit: StepLengthUnit,
    settings: OperationSettings,
}

impl ExportStepDocumentRequest {
    /// Construct a request for `assembly`, written in metres.
    pub fn new(assembly: StepAssembly) -> Self {
        Self {
            assembly,
            unit: StepLengthUnit::default(),
            settings: OperationSettings::default(),
        }
    }

    /// Declare and scale to another length unit.
    pub fn with_unit(mut self, unit: StepLengthUnit) -> Self {
        self.unit = unit;
        self
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// The assembly written.
    pub const fn assembly(&self) -> &StepAssembly {
        &self.assembly
    }

    /// Declared length unit.
    pub const fn unit(&self) -> StepLengthUnit {
        self.unit
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

impl Session {
    /// Read a STEP file into new parts, one per product with solids.
    ///
    /// Every solid is held once, in its product's own coordinates; the
    /// products' placements in each other, names and colours are returned as
    /// data. The checks are those of
    /// [`PartEdit::import_step`](crate::PartEdit::import_step). A refusal or
    /// an error leaves the session's parts as they were.
    pub fn import_step_document(
        &mut self,
        request: ImportStepDocumentRequest<'_>,
    ) -> Result<OperationOutcome<StepDocumentImportOutcome>> {
        let ImportStepDocumentRequest { bytes, settings } = request;
        let tolerances = settings.tolerances();
        let defaults = crate::lower::general_budget_defaults(
            &ktopo::check::CheckBudgetProfile::v1_defaults(ktopo::check::CheckLevel::Full),
        );
        let policy = self.policy().clone();
        let context = settings
            .context(&policy)?
            .with_family_budget_defaults(defaults);
        EvalLimits::from_budget_plan(&context.effective_budget())?;
        let mut scope = OperationScope::new(&context);
        let mut parts: Vec<PartId> = Vec::new();
        let mut result = (|| -> Result<StepDocumentImportOutcome> {
            let refused = |refusal| Ok(StepDocumentImportOutcome::Refused(refusal));
            let read = core::str::from_utf8(bytes)
                .map_err(|e| StepReadError::NotText {
                    offset: e.valid_up_to(),
                })
                .and_then(|text| kstep::read_step_document(text, &ReadOptions::default()));
            let read = match read {
                Ok(read) => read,
                Err(error) => return refused(StepImportRefusal::from_reader(&error)),
            };
            let mut file = Box::new(Notes::of(read.notes));
            let mut assembly = StepAssembly::default();
            let (mut journals, mut reports) = (Vec::new(), Vec::new());
            let mut first = 0;
            for product in read.document.products {
                let components = product.components.into_iter().map(|c| StepComponent {
                    name: c.name,
                    product: c.product,
                    placement: c.placement,
                });
                let mut own = StepProduct {
                    name: product.name,
                    bodies: Vec::with_capacity(product.solids.len()),
                    components: components.collect(),
                };
                if !product.solids.is_empty() {
                    let part = self.create_part();
                    parts.push(part.clone());
                    let mut edit = self.edit_part(part.clone())?;
                    let solids: Vec<&Brep> = product.solids.iter().map(|s| &s.brep).collect();
                    let Committed {
                        bodies,
                        journal,
                        reports: checked,
                    } = match commit(&mut edit, &solids, first, tolerances, &mut scope)? {
                        Ok(committed) => committed,
                        Err(refusal) => return refused(refusal),
                    };
                    first += solids.len();
                    journals.push(journal);
                    reports.extend(checked);
                    for (solid, body) in product.solids.into_iter().zip(bodies) {
                        let mut face_colours = Vec::with_capacity(solid.face_colours.len());
                        if !solid.face_colours.is_empty() {
                            let store = &edit.state.store;
                            match kmodel::build::lowered_entities(&solid.brep, store, body.raw()) {
                                Some(lowered) => {
                                    for (k, c) in solid.face_colours {
                                        if let Some(face) = lowered.faces.get(k) {
                                            let face = FaceId::new(part.clone(), *face);
                                            face_colours.push((face, colour(c)));
                                        }
                                    }
                                }
                                None => file.notes.push(StepImportNote::UnplacedFaceColours {
                                    body: body.clone(),
                                    faces: solid.face_colours.len(),
                                }),
                            }
                        }
                        own.bodies.push(StepBody {
                            body,
                            name: solid.name,
                            colour: solid.colour.map(colour),
                            face_colours,
                        });
                    }
                }
                assembly.products.push(own);
            }
            Ok(StepDocumentImportOutcome::Imported(
                ImportStepDocumentResult {
                    assembly,
                    journals,
                    reports,
                    file,
                },
            ))
        })();
        if !matches!(result, Ok(StepDocumentImportOutcome::Imported(_))) {
            for part in parts {
                if let Err(error) = self.remove_part(part) {
                    result = Err(error);
                }
            }
        }
        Ok(scope.finish_typed(result))
    }

    /// Deterministically write an assembly of this session's bodies as one
    /// AP214 STEP file with products, placements, names and colours.
    ///
    /// Stale and foreign identities are rejected before any work. A body
    /// outside the supported subset refuses the whole export.
    pub fn export_step_document(
        &self,
        request: ExportStepDocumentRequest,
    ) -> Result<OperationOutcome<StepExportOutcome>> {
        let ExportStepDocumentRequest {
            assembly,
            unit,
            settings,
        } = request;
        for body in assembly.products.iter().flat_map(|p| &p.bodies) {
            let part = self.part(body.body.part().clone())?;
            part.body(body.body.clone())?;
            for (face, _) in &body.face_colours {
                self.part(face.part().clone())?.face(face.clone())?;
            }
        }
        let context = settings.context(self.policy())?;
        let scope = OperationScope::new(&context);
        let result = self.written(&assembly, unit);
        Ok(scope.finish_typed(result))
    }

    fn written(&self, assembly: &StepAssembly, unit: StepLengthUnit) -> Result<StepExportOutcome> {
        let refused = |refusal| Ok(StepExportOutcome::Refused(refusal));
        if assembly.products.iter().all(|p| p.bodies.is_empty()) {
            return refused(StepExportRefusal::NoBodies);
        }
        let mut document = assembly.structure();
        if let Err(error) = document.check() {
            return refused(match StepAssemblyFault::of(&error) {
                Some(fault) => StepExportRefusal::InvalidAssembly { fault },
                None => StepExportRefusal::WriterRejected {
                    detail: error.to_string(),
                },
            });
        }
        for (product, out) in assembly.products.iter().zip(&mut document.products) {
            for body in &product.bodies {
                let part = self.part(body.body.part().clone())?;
                let store = &part.state.store;
                let Ok(brep) = kmodel::extract::extract_solid(store, body.body.raw()) else {
                    let body = body.body.clone();
                    return refused(StepExportRefusal::OutsideDomain { body });
                };
                // Extraction names the one store face each face was read from.
                let faces: Vec<_> = (brep.faces.iter())
                    .filter_map(|f| f.sources.first().copied())
                    .collect();
                let face_colours = match by_index(body, &faces) {
                    Ok(face_colours) => face_colours,
                    Err(face) => {
                        let body = body.body.clone();
                        return refused(StepExportRefusal::ForeignFace { body, face });
                    }
                };
                out.solids.push(kstep::StepSolid {
                    name: body.name.clone(),
                    brep,
                    colour: body.colour.map(rgb),
                    face_colours,
                });
            }
        }
        let written = kstep::write_step_document(&document, &write_options(unit));
        Ok(StepExportOutcome::of(written))
    }
}
