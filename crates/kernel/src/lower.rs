//! Lowering of neutral boundary descriptions into committed bodies.
//!
//! Shared by the operations that build solids through the neutral modeling
//! layer. Candidates are committed atomically: Full-checked when the proofs
//! finish within the operation's work budget, and on the Fast check alone
//! when a Full proof exhausts it. A proven fault always rolls back.

use kcore::error::ErrorClass;
use kcore::operation::{BudgetPlan, OperationScope};
use kcore::tolerance::Tolerances;
use kmodel::brep::Brep;
use ktopo::entity::BodyId as RawBodyId;
use ktopo::transaction::{FullBodyCheck, FullCommitRequirement, Journal};

use crate::error::Result;
use crate::session::PartEdit;

/// Graph node visits an operation on general solids may spend by default.
///
/// The built-in graph budget of 4,096 visits was sized for one query on a
/// small body, and an operation charges it cumulatively: the Fast check of a
/// solid with a few hundred faces needs more, and a Full attempt that runs
/// out leaves the Fast retry nothing. The checks are linear in the size of
/// the solid, so the ceiling here only has to stay out of the way of real
/// models; a session policy can still set a lower limit.
const GENERAL_NODE_VISITS: usize = 1 << 30;

/// `family` with the graph ceiling for operations that commit or read
/// general solids.
pub(crate) fn general_budget_defaults(family: &BudgetPlan) -> BudgetPlan {
    family.overlaid(&kgraph::EvalBudgetProfile::for_limits(
        kgraph::EvalLimits::default().max_dependency_depth,
        GENERAL_NODE_VISITS,
    ))
}

/// What became of a set of neutral solids.
pub(crate) enum Lowered {
    /// Every solid was committed in one transaction.
    Committed {
        /// One body per solid, in input order.
        bodies: Vec<RawBodyId>,
        /// Journal of the commit.
        journal: Journal,
        /// Full evidence per body; empty when a Full proof exhausted its
        /// work budget and the commit rests on the Fast check.
        checks: Vec<FullBodyCheck>,
    },
    /// The description at this input index could not be lowered.
    LoweringRejected(usize),
    /// The candidate failed before Full reports were available.
    FastFaults(usize),
    /// Full checking proved a fault; the evidence names rolled-back bodies.
    FullFaults(Vec<FullBodyCheck>),
}

/// Lower `breps` into the part and commit them atomically.
pub(crate) fn commit_lowered(
    edit: &mut PartEdit<'_>,
    breps: &[&Brep],
    tolerances: Tolerances,
    scope: &mut OperationScope<'_, '_>,
) -> Result<Lowered> {
    // Lowering is deterministic, so the second pass rebuilds the same bodies.
    let mut full = true;
    loop {
        let mut transaction = edit.state.store.transaction()?;
        let mut bodies = Vec::new();
        for (index, brep) in breps.iter().enumerate() {
            match kmodel::materialize::materialize(&mut transaction, brep, tolerances) {
                Ok(lowered) => bodies.extend(lowered),
                Err(_) => {
                    transaction.rollback()?;
                    return Ok(Lowered::LoweringRejected(index));
                }
            }
        }
        if !full {
            return match transaction.commit_checked_in_scope(&bodies, scope, 1) {
                Ok(journal) => Ok(Lowered::Committed {
                    bodies,
                    journal,
                    checks: Vec::new(),
                }),
                Err(kcore::error::Error::TopologyCheckFailed { fault_count }) => {
                    Ok(Lowered::FastFaults(fault_count))
                }
                Err(source) => Err(source.into()),
            };
        }
        match transaction.commit_full_in_scope(
            &bodies,
            FullCommitRequirement::AllowIndeterminate,
            scope,
            0,
        ) {
            Ok(decision) => {
                let (journal, checks) = decision.into_parts();
                return Ok(match journal {
                    Some(journal) => Lowered::Committed {
                        bodies,
                        journal,
                        checks,
                    },
                    None => Lowered::FullFaults(checks),
                });
            }
            Err(kcore::error::Error::TopologyCheckFailed { fault_count }) => {
                return Ok(Lowered::FastFaults(fault_count));
            }
            // A Full proof ran out of work budget: the proof is incomplete,
            // not failed. Retry on the Fast check.
            Err(source) if source.class() == ErrorClass::ResourceLimit => full = false,
            Err(source) => return Err(source.into()),
        }
    }
}

/// Test entry: commit one neutral solid as a body of `part`, under the
/// budgets and the commit policy of the operations above.
///
/// The facade has no operation that takes a neutral solid, by design. Tests
/// of bodies no facade operation builds yet come in here; it exists only in
/// this crate's test build and is not public.
#[cfg(test)]
pub(crate) fn commit_neutral(
    session: &mut crate::Session,
    part: &crate::PartId,
    brep: &Brep,
) -> Result<Lowered> {
    let settings = crate::OperationSettings::new();
    let mut edit = session.edit_part(part.clone())?;
    let defaults = general_budget_defaults(&ktopo::check::CheckBudgetProfile::v1_defaults(
        ktopo::check::CheckLevel::Full,
    ));
    let context = settings
        .context(edit.policy)?
        .with_family_budget_defaults(defaults);
    let mut scope = OperationScope::new(&context);
    commit_lowered(&mut edit, &[brep], settings.tolerances(), &mut scope)
}

#[cfg(test)]
#[path = "lower_tests.rs"]
pub(crate) mod tests;
