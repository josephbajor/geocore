//! General cell-complex Boolean through the neutral modeling layer.
//!
//! The certified pipelines accept only configurations they can prove end to
//! end. This path reads both operands into the neutral boundary form,
//! combines them with the general engine, lowers the result into topology,
//! and commits it when Full checking finds no fault. The Full report of
//! every result body is returned as evidence and may be indeterminate: the
//! engine decides with certified tolerant predicates, but the store's Full
//! proofs do not yet cover every boundary it can produce. When a Full proof
//! exhausts the operation's work budget the result is committed on its Fast
//! check and no report is returned.
//!
//! [`PartEdit::boolean_tools`] applies many tools to one target in one
//! operation: the result is committed once, with one journal.

use kcore::operation::OperationScope;
use kcore::tolerance::Tolerances;
use kmodel::boolean::{BoolOp, BooleanError, Operand};
use kmodel::brep::Brep;

use super::pipeline::validate_operand;
use super::{
    BooleanCreatedResult, BooleanOperand, BooleanOperation, BooleanOutcome, BooleanRefusal,
    BooleanResult,
};
use crate::error::Result;
use crate::lower::Lowered;
use crate::operation::{
    ChangeJournal, OperationOutcome, OperationSettings, adapt_transaction_check,
};
use crate::session::PartEdit;
use crate::{BodyId, Point3};

/// Which algorithm a body/body Boolean runs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum BooleanStrategy {
    /// Only the proof-carrying pipelines. Every result body is Full valid;
    /// configurations outside their coverage are refused.
    #[default]
    Certified,
    /// The general cell-complex engine over planes, cylinders, cones,
    /// spheres and tori, with edges on their certified intersection curves.
    /// Results are Fast valid; their Full reports are returned and
    /// may be indeterminate.
    General,
    /// The certified pipelines first, then the general engine when they
    /// refuse. The refusal of the general engine is reported if both refuse.
    CertifiedThenGeneral,
}

/// Why the general engine built nothing.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum GeneralBooleanRefusal {
    /// An operand has a carrier or boundary form outside the analytic
    /// surfaces and their intersection curves.
    OperandOutsideDomain {
        /// Operand that could not be read.
        operand: BooleanOperand,
    },
    /// An operand violates a structural rule of the neutral boundary form.
    OperandInvalid {
        /// Offending operand.
        operand: BooleanOperand,
    },
    /// A comparison fell between the certified-same and certified-distinct
    /// tolerances.
    AmbiguousGeometry {
        /// Model-space point near the ambiguity.
        at: Point3,
    },
    /// The operands touch tangentially where their faces meet.
    TangentContact {
        /// Point on the tangency.
        at: Point3,
    },
    /// Two faces meet in a curve no edge can lie on: their surfaces are a
    /// pair whose intersection is not certified.
    NonRepresentableIntersection {
        /// Point near the meeting faces.
        at: Point3,
    },
    /// The regularized result is not a manifold solid.
    NonManifoldResult {
        /// Point on the non-manifold edge or vertex.
        at: Point3,
    },
    /// A result region is too thin to classify with certified clearance.
    DegenerateSliver {
        /// Point in or near the sliver.
        at: Point3,
    },
    /// The engine detected an inconsistency in its own intermediate state.
    EngineInconsistency,
    /// The result boundary could not be lowered into checked topology.
    LoweringRejected,
}

impl GeneralBooleanRefusal {
    pub(crate) fn from_engine(error: BooleanError) -> Self {
        let point = |at: [f64; 3]| Point3::new(at[0], at[1], at[2]);
        match error {
            BooleanError::InvalidOperand { operand, .. } => Self::OperandInvalid {
                operand: match operand {
                    Operand::A => BooleanOperand::Left,
                    Operand::B => BooleanOperand::Right,
                },
            },
            BooleanError::AmbiguousGeometry { at, .. } => Self::AmbiguousGeometry { at: point(at) },
            BooleanError::TangentContact { at, .. } => Self::TangentContact { at: point(at) },
            BooleanError::NonRepresentableIntersection { at, .. } => {
                Self::NonRepresentableIntersection { at: point(at) }
            }
            BooleanError::NonManifoldResult { at, .. } => Self::NonManifoldResult { at: point(at) },
            BooleanError::DegenerateSliver { at } => Self::DegenerateSliver { at: point(at) },
            BooleanError::InternalInconsistency { .. } => Self::EngineInconsistency,
        }
    }
}

fn refused(refusal: GeneralBooleanRefusal) -> BooleanOutcome {
    BooleanOutcome::Refused(BooleanRefusal::General(refusal))
}

/// Typed request to subtract many tools from one target, or to unite them
/// with it, with the general engine.
#[derive(Debug, Clone, PartialEq)]
pub struct BooleanToolsRequest {
    operation: BooleanOperation,
    target: BodyId,
    tools: Vec<BodyId>,
    settings: OperationSettings,
}

impl BooleanToolsRequest {
    fn new(operation: BooleanOperation, target: BodyId, tools: Vec<BodyId>) -> Self {
        Self {
            operation,
            target,
            tools,
            settings: OperationSettings::default(),
        }
    }

    /// Remove the material of every tool from the target.
    pub fn subtract(target: BodyId, tools: Vec<BodyId>) -> Self {
        Self::new(BooleanOperation::Subtract, target, tools)
    }

    /// Add the material of every tool to the target.
    pub fn unite(target: BodyId, tools: Vec<BodyId>) -> Self {
        Self::new(BooleanOperation::Unite, target, tools)
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Requested regularized CSG operation: `Subtract` or `Unite`.
    pub const fn operation(&self) -> BooleanOperation {
        self.operation
    }

    /// Target body, retained unchanged by the operation.
    pub fn target(&self) -> BodyId {
        self.target.clone()
    }

    /// Tool bodies, retained unchanged by the operation.
    pub fn tools(&self) -> &[BodyId] {
        &self.tools
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// Complete value outcome of [`PartEdit::boolean_tools`].
#[derive(Debug)]
#[non_exhaustive]
pub enum BooleanToolsOutcome {
    /// The operation succeeded, possibly with an empty result.
    Success(BooleanResult),
    /// Nothing was committed.
    Refused {
        /// Position in the request of the tool the operation stops at when
        /// the tools are applied in order; `None` when the refusal concerns
        /// the target or the finished result.
        tool: Option<usize>,
        /// The refusal. [`BooleanOperand::Left`] is the target (with the
        /// earlier tools applied), [`BooleanOperand::Right`] the tool.
        refusal: BooleanRefusal,
    },
}

impl PartEdit<'_> {
    /// Apply many tools to one target with the general engine, in one
    /// operation: one scope, one atomic commit, one journal.
    ///
    /// The solid is the one the tools give when applied one after another,
    /// but tools certified clear of each other are applied together, and
    /// only the finished result is lowered and checked. Face and body order
    /// may differ from the sequence. The target and the tools stay live; an
    /// empty tool list copies the target. Result bodies meet the same
    /// contract as those of [`BooleanStrategy::General`].
    pub fn boolean_tools(
        &mut self,
        request: BooleanToolsRequest,
    ) -> Result<OperationOutcome<BooleanToolsOutcome>> {
        let BooleanToolsRequest {
            operation,
            target,
            tools,
            settings,
        } = request;
        validate_operand(self, &target)?;
        for tool in &tools {
            validate_operand(self, tool)?;
        }
        in_general_scope(self, settings, |edit, tolerances, scope| {
            let extract = |body: &BodyId, tool: Option<usize>, operand: BooleanOperand| {
                kmodel::extract::extract_solid(&edit.state.store, body.raw()).map_err(|_| {
                    BooleanToolsOutcome::Refused {
                        tool,
                        refusal: BooleanRefusal::General(
                            GeneralBooleanRefusal::OperandOutsideDomain { operand },
                        ),
                    }
                })
            };
            let read = extract(&target, None, BooleanOperand::Left).and_then(|target| {
                let tools = tools
                    .iter()
                    .enumerate()
                    .map(|(i, body)| extract(body, Some(i), BooleanOperand::Right))
                    .collect::<core::result::Result<Vec<_>, _>>()?;
                Ok((target, tools))
            });
            let (target, tools) = match read {
                Ok(read) => read,
                Err(refused) => return Ok(refused),
            };
            let combined = match operation {
                BooleanOperation::Unite => kmodel::boolean::unite_all(&target, &tools),
                _ => kmodel::boolean::subtract_all(&target, &tools),
            };
            let brep = match combined {
                Ok(brep) => brep,
                Err(error) => {
                    return Ok(BooleanToolsOutcome::Refused {
                        tool: error.tool,
                        refusal: BooleanRefusal::General(GeneralBooleanRefusal::from_engine(
                            error.error,
                        )),
                    });
                }
            };
            Ok(match commit_result(edit, &brep, tolerances, scope)? {
                BooleanOutcome::Success(result) => BooleanToolsOutcome::Success(result),
                BooleanOutcome::Refused(refusal) => BooleanToolsOutcome::Refused {
                    tool: None,
                    refusal,
                },
            })
        })
    }
}

/// Open one operation scope with the budget of general solids and run `body`
/// under it.
fn in_general_scope<T>(
    edit: &mut PartEdit<'_>,
    settings: OperationSettings,
    body: impl FnOnce(&mut PartEdit<'_>, Tolerances, &mut OperationScope<'_, '_>) -> Result<T>,
) -> Result<OperationOutcome<T>> {
    let tolerances = settings.tolerances();
    let context = settings.context(edit.policy)?.with_family_budget_defaults(
        crate::lower::general_budget_defaults(&super::BooleanBudgetProfile::v1_defaults()),
    );
    let mut scope = OperationScope::new(&context);
    let result = body(edit, tolerances, &mut scope);
    Ok(scope.finish_typed(result))
}

/// Lower an engine result and commit it atomically.
fn commit_result(
    edit: &mut PartEdit<'_>,
    brep: &Brep,
    tolerances: Tolerances,
    scope: &mut OperationScope<'_, '_>,
) -> Result<BooleanOutcome> {
    if brep.solids.is_empty() {
        return Ok(BooleanOutcome::Success(BooleanResult::ProvenEmpty));
    }
    let part = edit.id.clone();
    let lowered = crate::lower::commit_lowered(edit, &[brep], tolerances, scope)?;
    let (raw_bodies, journal, checks) = match lowered {
        Lowered::Committed {
            bodies,
            journal,
            checks,
        } => (bodies, journal, checks),
        Lowered::LoweringRejected(_) => {
            return Ok(refused(GeneralBooleanRefusal::LoweringRejected));
        }
        Lowered::FastFaults(fault_count) => {
            return Ok(BooleanOutcome::Refused(
                BooleanRefusal::CandidateTopologyInvalid { fault_count },
            ));
        }
        Lowered::FullFaults(checks) => {
            return Ok(BooleanOutcome::Refused(
                BooleanRefusal::FullValidationRejected {
                    reports: checks
                        .iter()
                        .map(|check| adapt_transaction_check(&part, check))
                        .collect(),
                },
            ));
        }
    };
    Ok(BooleanOutcome::Success(BooleanResult::Created(
        BooleanCreatedResult {
            bodies: raw_bodies
                .into_iter()
                .map(|body| BodyId::new(part.clone(), body))
                .collect(),
            journal: ChangeJournal::from_raw(part.clone(), journal),
            reports: checks
                .iter()
                .map(|check| adapt_transaction_check(&part, check))
                .collect(),
        },
    )))
}

/// Validate identities, open one operation scope, and run the general
/// engine under it.
pub(crate) fn execute_general(
    edit: &mut PartEdit<'_>,
    operation: BooleanOperation,
    left: BodyId,
    right: BodyId,
    settings: OperationSettings,
) -> Result<OperationOutcome<BooleanOutcome>> {
    validate_operand(edit, &left)?;
    validate_operand(edit, &right)?;

    in_general_scope(edit, settings, |edit, tolerances, scope| {
        let mut operands = Vec::with_capacity(2);
        for (operand, body) in [
            (BooleanOperand::Left, &left),
            (BooleanOperand::Right, &right),
        ] {
            match kmodel::extract::extract_solid(&edit.state.store, body.raw()) {
                Ok(brep) => operands.push(brep),
                Err(_) => {
                    return Ok(refused(GeneralBooleanRefusal::OperandOutsideDomain {
                        operand,
                    }));
                }
            }
        }
        let operation = match operation {
            BooleanOperation::Unite => BoolOp::Unite,
            BooleanOperation::Intersect => BoolOp::Intersect,
            BooleanOperation::Subtract => BoolOp::Subtract,
        };
        let brep = match kmodel::boolean::boolean(&operands[0], &operands[1], operation) {
            Ok(brep) => brep,
            Err(error) => return Ok(refused(GeneralBooleanRefusal::from_engine(error))),
        };
        commit_result(edit, &brep, tolerances, scope)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        BlockRequest, BooleanBodiesRequest, CheckOutcome, CylinderRequest, DeleteBodyRequest,
        Error, ExtrudeRegionRequest, Frame, Kernel, MeasureBodyRequest, PartId, PlanarRegion,
        Point2, Session, TorusRequest, Vec3,
    };

    const PI: f64 = core::f64::consts::PI;

    fn frame(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
        Frame::new(
            Point3::new(origin[0], origin[1], origin[2]),
            Vec3::new(z[0], z[1], z[2]),
            Vec3::new(x[0], x[1], x[2]),
        )
        .unwrap()
    }

    fn at(origin: [f64; 3]) -> Frame {
        frame(origin, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
    }

    fn block(session: &mut Session, part: &PartId, frame: Frame, extents: [f64; 3]) -> BodyId {
        session
            .edit_part(part.clone())
            .unwrap()
            .create_block(BlockRequest::new(frame, extents))
            .unwrap()
            .into_result()
            .unwrap()
            .body()
    }

    fn cylinder(session: &mut Session, part: &PartId, frame: Frame, r: f64, h: f64) -> BodyId {
        session
            .edit_part(part.clone())
            .unwrap()
            .create_cylinder(CylinderRequest::new(frame, r, h))
            .unwrap()
            .into_result()
            .unwrap()
            .body()
    }

    fn run(
        session: &mut Session,
        part: &PartId,
        strategy: BooleanStrategy,
        operation: BooleanOperation,
        left: &BodyId,
        right: &BodyId,
    ) -> BooleanOutcome {
        session
            .edit_part(part.clone())
            .unwrap()
            .boolean_bodies(
                BooleanBodiesRequest::new(operation, left.clone(), right.clone())
                    .with_strategy(strategy),
            )
            .unwrap()
            .into_result()
            .unwrap()
    }

    fn created(outcome: BooleanOutcome) -> BooleanCreatedResult {
        match outcome {
            BooleanOutcome::Success(BooleanResult::Created(created)) => created,
            other => panic!("expected created bodies: {other:?}"),
        }
    }

    fn volume(session: &Session, part: &PartId, body: &BodyId) -> f64 {
        session
            .part(part.clone())
            .unwrap()
            .measure_body(MeasureBodyRequest::new(body.clone()))
            .unwrap()
            .into_result()
            .unwrap()
            .measure()
            .expect("measured")
            .volume()
    }

    fn close(actual: f64, expected: f64) -> bool {
        (actual - expected).abs() <= 1e-10 * expected.abs().max(1.0)
    }

    #[test]
    fn general_strategy_builds_what_the_certified_pipelines_refuse() {
        let mut session = Kernel::new().create_session();
        let part = session.create_part();
        // Two blocks sharing a face, and a cylinder bored through its axis.
        let left = block(&mut session, &part, at([0.0, 0.0, 0.0]), [2.0, 2.0, 2.0]);
        let right = block(&mut session, &part, at([2.0, 0.0, 0.0]), [2.0, 2.0, 2.0]);
        let shaft = cylinder(&mut session, &part, at([0.0, 10.0, 0.0]), 2.0, 4.0);
        let bore = cylinder(&mut session, &part, at([0.0, 10.0, -1.0]), 1.0, 6.0);
        let cases = [
            (BooleanOperation::Unite, &left, &right, 16.0, 6),
            (BooleanOperation::Subtract, &shaft, &bore, 12.0 * PI, 4),
        ];
        for (operation, a, b, expected, faces) in cases {
            let certified = run(
                &mut session,
                &part,
                BooleanStrategy::Certified,
                operation,
                a,
                b,
            );
            assert!(
                matches!(certified, BooleanOutcome::Refused(_)),
                "the certified pipelines now accept this case; pick another: {certified:?}"
            );

            let result = created(run(
                &mut session,
                &part,
                BooleanStrategy::General,
                operation,
                a,
                b,
            ));
            let [body] = result.bodies() else {
                panic!("expected one body");
            };
            assert_eq!(result.reports().len(), 1);
            assert_eq!(result.reports()[0].body(), *body);
            // Committed results are never faulted; the proof may be incomplete.
            assert_ne!(
                result.reports()[0].report().outcome(),
                CheckOutcome::Invalid
            );
            assert!(close(volume(&session, &part, body), expected));
            let view = session.part(part.clone()).unwrap();
            assert_eq!(
                view.body(body.clone()).unwrap().faces().unwrap().count(),
                faces
            );
            // Operands stay live.
            assert!(view.body(a.clone()).is_ok() && view.body(b.clone()).is_ok());
        }
    }

    #[test]
    fn fallback_keeps_certified_results_and_reaches_the_general_engine_on_refusal() {
        let mut session = Kernel::new().create_session();
        let part = session.create_part();
        let left = block(&mut session, &part, at([0.0, 0.0, 0.0]), [2.0, 2.0, 2.0]);
        let overlapping = block(&mut session, &part, at([1.0, 0.5, 0.25]), [2.0, 2.0, 2.0]);
        let flush = block(&mut session, &part, at([-2.0, 0.0, 0.0]), [2.0, 2.0, 2.0]);

        let certified = created(run(
            &mut session,
            &part,
            BooleanStrategy::CertifiedThenGeneral,
            BooleanOperation::Unite,
            &left,
            &overlapping,
        ));
        assert_eq!(
            certified.reports()[0].report().outcome(),
            CheckOutcome::Valid
        );
        let overlap = 1.0 * 1.5 * 1.75;
        assert!(close(
            volume(&session, &part, &certified.bodies()[0]),
            16.0 - overlap
        ));

        let refused = run(
            &mut session,
            &part,
            BooleanStrategy::Certified,
            BooleanOperation::Unite,
            &left,
            &flush,
        );
        assert!(matches!(refused, BooleanOutcome::Refused(_)), "{refused:?}");
        let general = created(run(
            &mut session,
            &part,
            BooleanStrategy::CertifiedThenGeneral,
            BooleanOperation::Unite,
            &left,
            &flush,
        ));
        assert!(close(volume(&session, &part, &general.bodies()[0]), 16.0));
    }

    #[test]
    fn a_full_proof_that_exhausts_its_budget_commits_on_the_fast_check() {
        use crate::{BudgetPlan, LimitSpec, OperationSettings, StageId};

        let stage = StageId::new("ktopo.check.shell-surgery-work").unwrap();
        let defaults = crate::BooleanBudgetProfile::v1_defaults();
        let spec = defaults
            .limits()
            .iter()
            .find(|limit| limit.stage == stage)
            .expect("the Full profile limits this stage");
        let starved =
            BudgetPlan::new([LimitSpec::new(spec.stage, spec.resource, spec.mode, 1)]).unwrap();

        for (settings, reports) in [
            (OperationSettings::new(), 1),
            (OperationSettings::new().with_budget_overrides(starved), 0),
        ] {
            let mut session = Kernel::new().create_session();
            let part = session.create_part();
            let plate = block(&mut session, &part, at([0.0, 0.0, 0.0]), [10.0, 8.0, 2.0]);
            let drill = cylinder(&mut session, &part, at([1.0, 0.5, -2.0]), 1.5, 4.0);
            let outcome = session
                .edit_part(part.clone())
                .unwrap()
                .boolean_bodies(
                    BooleanBodiesRequest::new(BooleanOperation::Subtract, plate, drill)
                        .with_strategy(BooleanStrategy::General)
                        .with_settings(settings),
                )
                .unwrap();
            let crossed = outcome
                .report()
                .limit_events()
                .iter()
                .any(|event| event.stage == stage);
            assert_eq!(
                crossed,
                reports == 0,
                "limit events: {:?}",
                outcome.report()
            );
            let result = created(outcome.into_result().unwrap());
            assert_eq!(result.bodies().len(), 1);
            assert_eq!(result.reports().len(), reports);
            // The same solid is committed either way.
            assert!(close(
                volume(&session, &part, &result.bodies()[0]),
                160.0 - 4.5 * PI
            ));
            assert_eq!(session.part(part).unwrap().bodies().count(), 3);
        }
    }

    /// A shaft with a cross hole, its edges on the quartic the cylinders
    /// meet in, goes through every facade operation; a second hole then
    /// crosses the first.
    #[test]
    fn a_cross_drilled_shaft_commits_measures_meshes_and_exports() {
        use crate::{ExportStepRequest, ImportStepRequest, MeshBodyRequest, MeshOptions};
        // Volume two perpendicular cylinders with crossing axes share, by
        // the trapezoidal rule on a smooth periodic integrand.
        let shared = |big: f64, small: f64| {
            let n = 64;
            let sum: f64 = (0..n)
                .map(|k| {
                    let (s, c) = kcore::math::sincos(PI * f64::from(k) / f64::from(n));
                    c * c * (big * big - small * small * s * s).sqrt()
                })
                .sum();
            4.0 * small * small * sum * PI / f64::from(n)
        };
        let (big, small, height) = (1.0, 0.5, 6.0);
        for place in [
            at([0.0, 0.0, 0.0]),
            frame([0.3, -0.2, 0.1], [0.36, 0.48, 0.8], [0.8, -0.6, 0.0]),
        ] {
            let mut session = Kernel::new().create_session();
            let part = session.create_part();
            let down = |z: f64| place.with_origin(place.point_at(0.0, 0.0, z));
            let across = Frame::new(place.point_at(-3.0, 0.0, 0.0), place.x(), place.y()).unwrap();
            let shaft = cylinder(&mut session, &part, down(-3.0), big, height);
            let drill = cylinder(&mut session, &part, across, small, 6.0);
            let result = created(run(
                &mut session,
                &part,
                BooleanStrategy::General,
                BooleanOperation::Subtract,
                &shaft,
                &drill,
            ));
            let body = result.bodies()[0].clone();
            for report in result.reports() {
                assert_ne!(report.report().outcome(), CheckOutcome::Invalid);
            }
            let expected = PI * big * big * height - shared(big, small);
            assert!(close(volume(&session, &part, &body), expected));

            let view = session.part(part.clone()).unwrap();
            let request = MeshBodyRequest::new(body.clone(), MeshOptions::new(1e-3));
            let meshed = view.mesh_body(request).unwrap().into_result().unwrap();
            let mesh = meshed.meshed().expect("meshed").mesh();
            let facets = mesh.enclosed_volume();
            // The chords leave the skin by at most the tolerance.
            assert!((facets - expected).abs() < 1e-3 * 60.0, "{facets}");

            let written = view
                .export_step(ExportStepRequest::new(vec![body.clone()]))
                .unwrap()
                .into_result()
                .unwrap();
            let text = written.written().expect("written").text().to_owned();
            assert_eq!(text.matches("ADVANCED_FACE").count(), 4);
            let copy = session.create_part();
            let read = session
                .edit_part(copy)
                .unwrap()
                .import_step(ImportStepRequest::new(text.as_bytes()));
            assert!(read.is_ok());

            // The result is an operand like any other.
            let second = cylinder(
                &mut session,
                &part,
                Frame::new(place.point_at(0.0, -3.0, 0.1), place.y(), place.x()).unwrap(),
                0.3,
                6.0,
            );
            let twice = created(run(
                &mut session,
                &part,
                BooleanStrategy::General,
                BooleanOperation::Subtract,
                &body,
                &second,
            ));
            let left = volume(&session, &part, &twice.bodies()[0]);
            // It removes less than from a solid shaft: the first hole is
            // already gone.
            assert!(left < expected && left > expected - shared(big, 0.3));
        }
    }

    #[test]
    fn general_refusals_are_typed_and_commit_nothing() {
        let mut session = Kernel::new().create_session();
        let part = session.create_part();
        let along_z = cylinder(&mut session, &part, at([0.0, 0.0, -3.0]), 1.0, 6.0);
        // Shifted sideways until the bore touches the shaft from inside.
        let grazing = cylinder(
            &mut session,
            &part,
            frame([-3.0, 0.5, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            0.5,
            6.0,
        );
        let corner = block(&mut session, &part, at([10.0, 0.0, 0.0]), [2.0, 2.0, 2.0]);
        let diagonal = block(&mut session, &part, at([12.0, 2.0, 0.0]), [2.0, 2.0, 2.0]);
        let before = session.part(part.clone()).unwrap().bodies().count();

        let crossing = run(
            &mut session,
            &part,
            BooleanStrategy::General,
            BooleanOperation::Unite,
            &along_z,
            &grazing,
        );
        assert!(
            matches!(
                crossing,
                BooleanOutcome::Refused(BooleanRefusal::General(
                    GeneralBooleanRefusal::TangentContact { .. }
                ))
            ),
            "{crossing:?}"
        );
        // Blocks meeting only along an edge unite to a non-manifold solid.
        let edge_contact = run(
            &mut session,
            &part,
            BooleanStrategy::General,
            BooleanOperation::Unite,
            &corner,
            &diagonal,
        );
        assert!(
            matches!(
                edge_contact,
                BooleanOutcome::Refused(BooleanRefusal::General(
                    GeneralBooleanRefusal::NonManifoldResult { .. }
                ))
            ),
            "{edge_contact:?}"
        );
        assert_eq!(session.part(part).unwrap().bodies().count(), before);
    }

    #[test]
    fn general_strategy_reports_empty_results_and_rejects_stale_operands() {
        let mut session = Kernel::new().create_session();
        let part = session.create_part();
        let left = block(&mut session, &part, at([0.0, 0.0, 0.0]), [2.0, 2.0, 2.0]);
        let same = block(&mut session, &part, at([0.0, 0.0, 0.0]), [2.0, 2.0, 2.0]);
        let far = block(&mut session, &part, at([9.0, 0.0, 0.0]), [2.0, 2.0, 2.0]);
        for (operation, tool) in [
            (BooleanOperation::Subtract, &same),
            (BooleanOperation::Intersect, &far),
        ] {
            let outcome = run(
                &mut session,
                &part,
                BooleanStrategy::General,
                operation,
                &left,
                tool,
            );
            assert!(
                matches!(outcome, BooleanOutcome::Success(BooleanResult::ProvenEmpty)),
                "{outcome:?}"
            );
        }
        // Disjoint operands unite to two bodies in one atomic commit.
        let both = created(run(
            &mut session,
            &part,
            BooleanStrategy::General,
            BooleanOperation::Unite,
            &left,
            &far,
        ));
        assert_eq!(both.bodies().len(), 2);
        assert_eq!(both.reports().len(), 2);

        session
            .edit_part(part.clone())
            .unwrap()
            .delete_body(DeleteBodyRequest::new(far.clone()))
            .unwrap()
            .into_result()
            .unwrap();
        let stale = session.edit_part(part.clone()).unwrap().boolean_bodies(
            BooleanBodiesRequest::new(BooleanOperation::Unite, left, far)
                .with_strategy(BooleanStrategy::General),
        );
        assert!(matches!(stale, Err(Error::StaleEntity { .. })), "{stale:?}");
    }

    /// A cylinder cut by planes oblique to its axis: the sections are whole
    /// ellipses strictly inside every face involved, so no face boundary is
    /// crossed. The certified section stage once reported such pairs as a
    /// complete, empty intersection (a rounding-sized offset of the derived
    /// ellipse frame read as a parallel miss), and the Boolean then returned
    /// the operands as if they were disjoint. Whatever a strategy answers
    /// here, it must not be a wrong solid.
    #[test]
    fn no_strategy_reports_an_oblique_cut_as_disjoint() {
        let (radius, height, thickness) = (1.1, 4.0, 1.2);
        let (sin, cos) = kcore::math::sincos(25.0_f64.to_radians());
        let (sin_a, cos_a) = kcore::math::sincos(40.0_f64.to_radians());
        let normal = [sin * cos_a, sin * sin_a, cos];
        let in_plane = [cos * cos_a, cos * sin_a, -sin];
        // The slab's volume inside the cylinder: an oblique slice of
        // thickness `t` has axial length `t / cos`.
        let wedge = PI * radius * radius * thickness / cos;
        let cylinder_volume = PI * radius * radius * height;
        let slab_volume = 12.0 * 12.0 * thickness;
        let placements = [
            at([0.0, 0.0, 0.0]),
            frame([0.3, -0.2, 0.1], [0.36, 0.48, 0.8], [0.8, -0.6, 0.0]),
        ];
        for placement in placements {
            let slab_frame = Frame::new(
                placement.point_at(0.0, 0.0, 2.0),
                placement.x() * normal[0] + placement.y() * normal[1] + placement.z() * normal[2],
                placement.x() * in_plane[0]
                    + placement.y() * in_plane[1]
                    + placement.z() * in_plane[2],
            )
            .unwrap();
            // The section is evidence or an admitted gap, never a proven miss.
            {
                let mut session = Kernel::new().create_session();
                let part = session.create_part();
                let shaft = cylinder(&mut session, &part, placement, radius, height);
                let slab = block(&mut session, &part, slab_frame, [12.0, 12.0, thickness]);
                let graph = session
                    .part(part.clone())
                    .unwrap()
                    .section_bodies(crate::SectionBodiesRequest::new(shaft, slab))
                    .unwrap()
                    .into_result()
                    .unwrap();
                assert!(
                    graph.completion() == crate::SectionCompletion::Indeterminate
                        || !graph.edges().is_empty(),
                    "an oblique section was reported complete and empty"
                );
            }
            let expectations = [
                (BooleanOperation::Intersect, wedge, 1),
                (
                    BooleanOperation::Unite,
                    cylinder_volume + slab_volume - wedge,
                    1,
                ),
                (BooleanOperation::Subtract, cylinder_volume - wedge, 2),
            ];
            for strategy in [
                BooleanStrategy::Certified,
                BooleanStrategy::General,
                BooleanStrategy::CertifiedThenGeneral,
            ] {
                for (operation, expected, bodies) in expectations {
                    let mut session = Kernel::new().create_session();
                    let part = session.create_part();
                    let shaft = cylinder(&mut session, &part, placement, radius, height);
                    let slab = block(&mut session, &part, slab_frame, [12.0, 12.0, thickness]);
                    match run(&mut session, &part, strategy, operation, &shaft, &slab) {
                        BooleanOutcome::Refused(_) => {}
                        BooleanOutcome::Success(BooleanResult::Created(result)) => {
                            assert_eq!(result.bodies().len(), bodies, "{strategy:?} {operation:?}");
                            let total: f64 = result
                                .bodies()
                                .iter()
                                .map(|body| volume(&session, &part, body))
                                .sum();
                            assert!(
                                (total - expected).abs() <= 1e-9 * expected,
                                "{strategy:?} {operation:?}: volume {total} vs {expected}"
                            );
                        }
                        other => panic!("{strategy:?} {operation:?}: wrong answer {other:?}"),
                    }
                }
            }
        }
    }

    /// Spheres, frusta and tori combine with blocks and cylinders through
    /// the facade: extraction, the general engine, lowering and measurement
    /// agree with closed forms in a world and a tilted placement.
    #[test]
    fn curved_primitives_combine_through_the_general_strategy() {
        use crate::{ConeRequest, SphereRequest, TorusRequest};
        let placements = [
            at([0.0, 0.0, 0.0]),
            frame([0.3, -0.2, 0.1], [0.36, 0.48, 0.8], [0.8, -0.6, 0.0]),
        ];
        let (ball_radius, bore) = (1.3_f64, 0.5_f64);
        let reach = (ball_radius * ball_radius - bore * bore).sqrt();
        let (major, minor, half_slab) = (3.0_f64, 0.75_f64, 0.3_f64);
        let chord = (minor * minor - half_slab * half_slab).sqrt();
        // Area of the tube disc between the two slab faces.
        let disc_slice =
            2.0 * (half_slab * chord + minor * minor * kcore::math::atan2(half_slab, chord));
        let frustum = PI * 3.0 / 3.0 * (4.0 + 1.0 + 0.25);
        for placement in placements {
            let shifted =
                move |x: f64, y: f64, z: f64| placement.with_origin(placement.point_at(x, y, z));
            type Build = Box<dyn Fn(&mut Session, &PartId) -> (BodyId, BodyId)>;
            let ball = move |session: &mut Session, part: &PartId| {
                session
                    .edit_part(part.clone())
                    .unwrap()
                    .create_sphere(SphereRequest::new(placement, ball_radius))
                    .unwrap()
                    .into_result()
                    .unwrap()
                    .body()
            };
            let cases: [(&str, BooleanOperation, Build, f64, usize); 4] = [
                (
                    "bored ball",
                    BooleanOperation::Subtract,
                    Box::new(move |session, part| {
                        let drill = cylinder(session, part, shifted(0.0, 0.0, -3.0), bore, 6.0);
                        (ball(session, part), drill)
                    }),
                    PI * (2.0 * reach).powi(3) / 6.0,
                    1,
                ),
                (
                    "half ball",
                    BooleanOperation::Intersect,
                    Box::new(move |session, part| {
                        let half = block(session, part, shifted(0.0, 0.0, 2.0), [6.0, 6.0, 4.0]);
                        (ball(session, part), half)
                    }),
                    2.0 / 3.0 * PI * ball_radius.powi(3),
                    1,
                ),
                (
                    "frustum with a stem",
                    BooleanOperation::Unite,
                    Box::new(move |session, part| {
                        let cone = session
                            .edit_part(part.clone())
                            .unwrap()
                            .create_cone(ConeRequest::new(placement, 2.0, 0.5, 3.0))
                            .unwrap()
                            .into_result()
                            .unwrap()
                            .body();
                        let stem = cylinder(session, part, shifted(0.0, 0.0, 3.0), 0.5, 1.5);
                        (cone, stem)
                    }),
                    frustum + PI * 0.25 * 1.5,
                    1,
                ),
                (
                    "torus slice",
                    BooleanOperation::Intersect,
                    Box::new(move |session, part| {
                        let ring = session
                            .edit_part(part.clone())
                            .unwrap()
                            .create_torus(TorusRequest::new(placement, major, minor))
                            .unwrap()
                            .into_result()
                            .unwrap()
                            .body();
                        let slab = block(session, part, placement, [9.0, 9.0, 2.0 * half_slab]);
                        (ring, slab)
                    }),
                    2.0 * PI * major * disc_slice,
                    1,
                ),
            ];
            for (name, operation, build, expected, bodies) in cases {
                let mut session = Kernel::new().create_session();
                let part = session.create_part();
                let (left, right) = build(&mut session, &part);
                let outcome = run(
                    &mut session,
                    &part,
                    BooleanStrategy::General,
                    operation,
                    &left,
                    &right,
                );
                let BooleanOutcome::Success(BooleanResult::Created(result)) = outcome else {
                    panic!("{name}: {outcome:?}");
                };
                assert_eq!(result.bodies().len(), bodies, "{name}");
                let total: f64 = result
                    .bodies()
                    .iter()
                    .map(|body| volume(&session, &part, body))
                    .sum();
                assert!(
                    (total - expected).abs() <= 1e-10 * expected,
                    "{name}: volume {total} vs {expected}"
                );
            }
        }
    }

    /// A solid with many faces takes holes one at a time.
    ///
    /// Two limits used to stop this. The Full check listed three to the
    /// power of the hole count role assignments before testing any (twelve
    /// holes needed more than 27 GB). And the fixed graph budget of 4,096
    /// node visits ran out on solids past about a hundred faces, where the
    /// Full attempt consumed it and left the Fast retry nothing.
    ///
    /// The solid is a prism over a regular 120-gon of circumradius `R`,
    /// area `(N / 2) R^2 sin(2 pi / N)`, drilled through by three holes on a
    /// circle of radius `R / 2`: `V = T (area - 3 pi r^2)`.
    #[test]
    fn a_solid_with_many_faces_takes_holes_one_at_a_time() {
        let (sides, holes) = (120_u32, 3_u32);
        let (big, thickness, radius) = (0.05, 0.006, 0.003);
        let step = 2.0 * PI / f64::from(sides);
        let points: Vec<Point2> = (0..sides)
            .map(|i| {
                let (sin, cos) = kcore::math::sincos(step * f64::from(i));
                Point2::new(big * cos, big * sin)
            })
            .collect();
        let mut session = Kernel::new().create_session();
        let part = session.create_part();
        let mut solid = session
            .edit_part(part.clone())
            .unwrap()
            .extrude_region(ExtrudeRegionRequest::new(
                Frame::world(),
                PlanarRegion::polygon(&points),
                thickness,
            ))
            .unwrap()
            .into_result()
            .unwrap()
            .body()
            .expect("prism");
        for i in 0..holes {
            let (sin, cos) = kcore::math::sincos(2.0 * PI * f64::from(i) / f64::from(holes));
            let tool = cylinder(
                &mut session,
                &part,
                at([0.5 * big * cos, 0.5 * big * sin, -0.001]),
                radius,
                thickness + 0.002,
            );
            let made = created(run(
                &mut session,
                &part,
                BooleanStrategy::General,
                BooleanOperation::Subtract,
                &solid,
                &tool,
            ));
            let [next] = made.bodies() else {
                panic!("one body after hole {i}");
            };
            let next = next.clone();
            for spent in [solid, tool] {
                session
                    .edit_part(part.clone())
                    .unwrap()
                    .delete_body(DeleteBodyRequest::new(spent))
                    .unwrap();
            }
            solid = next;
        }
        let area = 0.5 * f64::from(sides) * big * big * kcore::math::sin(step);
        let expected = thickness * (area - f64::from(holes) * PI * radius * radius);
        assert!(close(volume(&session, &part, &solid), expected));
        let view = session.part(part.clone()).unwrap();
        assert_eq!(
            view.body(solid).unwrap().faces().unwrap().len(),
            (sides + 2 + holes) as usize
        );
    }

    fn many(
        session: &mut Session,
        part: &PartId,
        request: BooleanToolsRequest,
    ) -> BooleanToolsOutcome {
        session
            .edit_part(part.clone())
            .unwrap()
            .boolean_tools(request)
            .unwrap()
            .into_result()
            .unwrap()
    }

    /// Volume, area and face count of one body.
    fn size(session: &Session, part: &PartId, body: &BodyId) -> (f64, f64, usize) {
        let view = session.part(part.clone()).unwrap();
        let measured = view
            .measure_body(MeasureBodyRequest::new(body.clone()))
            .unwrap()
            .into_result()
            .unwrap();
        let m = measured.measure().expect("measured");
        let faces = view.body(body.clone()).unwrap().faces().unwrap().count();
        (m.volume(), m.surface_area(), faces)
    }

    /// Many tools in one operation give the solid of the sequence and of the
    /// closed form, in one commit whose journal derives faces from every
    /// tool; operands stay live.
    #[test]
    fn many_tools_commit_once_and_match_the_sequence() {
        let placements = [
            at([0.0, 0.0, 0.0]),
            frame([0.3, -0.2, 0.1], [0.36, 0.48, 0.8], [0.8, -0.6, 0.0]),
        ];
        let (n, r, h) = (6_u32, 0.3_f64, 0.75_f64);
        let count = f64::from(n);
        for placement in placements {
            for operation in [BooleanOperation::Subtract, BooleanOperation::Unite] {
                let mut session = Kernel::new().create_session();
                let part = session.create_part();
                let shifted = |x: f64, z: f64| placement.with_origin(placement.point_at(x, 0.0, z));
                let plate = block(&mut session, &part, placement, [count, 2.0, 1.0]);
                // Through holes, or bosses standing on the top face.
                let (from, height) = match operation {
                    BooleanOperation::Subtract => (-1.0, 2.0),
                    _ => (0.5, h),
                };
                let tools: Vec<BodyId> = (0..n)
                    .map(|i| {
                        let x = f64::from(i) - 0.5 * (count - 1.0);
                        cylinder(&mut session, &part, shifted(x, from), r, height)
                    })
                    .collect();
                let mut one = plate.clone();
                for tool in &tools {
                    let step = created(run(
                        &mut session,
                        &part,
                        BooleanStrategy::General,
                        operation,
                        &one,
                        tool,
                    ));
                    one = step.bodies()[0].clone();
                }
                let request = match operation {
                    BooleanOperation::Subtract => {
                        BooleanToolsRequest::subtract(plate.clone(), tools.clone())
                    }
                    _ => BooleanToolsRequest::unite(plate.clone(), tools.clone()),
                };
                let before = session.part(part.clone()).unwrap().bodies().count();
                let BooleanToolsOutcome::Success(BooleanResult::Created(all)) =
                    many(&mut session, &part, request)
                else {
                    panic!("{operation:?} refused");
                };
                let [body] = all.bodies() else {
                    panic!("one body");
                };
                let (disc, wall) = (count * PI * r * r, count * 2.0 * PI * r);
                let slab = (2.0 * count, 2.0 * (3.0 * count + 2.0));
                let expected = match operation {
                    BooleanOperation::Subtract => (slab.0 - disc, slab.1 - 2.0 * disc + wall),
                    _ => (slab.0 + disc * h, slab.1 + wall * h),
                };
                let faces = match operation {
                    BooleanOperation::Subtract => 6 + n,
                    _ => 6 + 2 * n,
                };
                for solid in [body, &one] {
                    let (v, a, f) = size(&session, &part, solid);
                    assert!(close(v, expected.0) && close(a, expected.1), "{v} {a}");
                    assert_eq!(f, faces as usize);
                }
                // One commit made exactly one body, and every tool gave it a
                // face.
                let view = session.part(part.clone()).unwrap();
                assert_eq!(view.bodies().count(), before + 1);
                for tool in tools.iter().chain([&plate]) {
                    let own: Vec<_> = view.body(tool.clone()).unwrap().faces().unwrap().collect();
                    let derived = all.journal().lineage().any(|event| {
                        matches!(
                            event,
                            crate::LineageView::DerivedFrom {
                                source: crate::JournalEntity::Face(face), ..
                            } if own.contains(&face)
                        )
                    });
                    assert!(derived, "a face derives from every operand");
                }
            }
        }
    }

    #[test]
    fn many_tools_refuse_atomically_and_name_the_tool() {
        let mut session = Kernel::new().create_session();
        let part = session.create_part();
        let plate = block(&mut session, &part, at([0.0, 0.0, 0.0]), [6.0, 6.0, 1.0]);
        let hole = cylinder(&mut session, &part, at([0.0, 0.0, -1.0]), 0.5, 2.0);
        // A ring off the hole's axis has no certified intersection with it.
        let across = {
            let mut edit = session.edit_part(part.clone()).unwrap();
            let ring = TorusRequest::new(at([0.4, 0.0, 0.0]), 0.4, 0.2);
            let made = edit.create_torus(ring).unwrap().into_result().unwrap();
            made.body()
        };
        let before = session.part(part.clone()).unwrap().bodies().count();
        let tools = vec![hole.clone(), across.clone()];
        let refused = many(
            &mut session,
            &part,
            BooleanToolsRequest::subtract(plate.clone(), tools),
        );
        assert!(
            matches!(
                refused,
                BooleanToolsOutcome::Refused {
                    tool: Some(1),
                    refusal: BooleanRefusal::General(
                        GeneralBooleanRefusal::NonRepresentableIntersection { .. }
                    ),
                }
            ),
            "{refused:?}"
        );
        // Everything removed: an empty result, nothing committed.
        let whole = block(&mut session, &part, at([0.0, 0.0, 0.0]), [8.0, 8.0, 3.0]);
        let empty = many(
            &mut session,
            &part,
            BooleanToolsRequest::subtract(plate.clone(), vec![hole.clone(), whole]),
        );
        assert!(
            matches!(
                empty,
                BooleanToolsOutcome::Success(BooleanResult::ProvenEmpty)
            ),
            "{empty:?}"
        );
        assert_eq!(
            session.part(part.clone()).unwrap().bodies().count(),
            before + 1
        );
        session
            .edit_part(part.clone())
            .unwrap()
            .delete_body(DeleteBodyRequest::new(across.clone()))
            .unwrap()
            .into_result()
            .unwrap();
        let stale = session
            .edit_part(part)
            .unwrap()
            .boolean_tools(BooleanToolsRequest::unite(plate, vec![hole, across]));
        assert!(matches!(stale, Err(Error::StaleEntity { .. })), "{stale:?}");
    }
}
