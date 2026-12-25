//! Lowering of neutral boundary descriptions into committed bodies.
//!
//! Shared by the operations that build solids through the neutral modeling
//! layer. Candidates are committed atomically: Full-checked when the proofs
//! finish within the operation's work budget, and on the Fast check alone
//! when a Full proof exhausts it. A proven fault always rolls back.
//!
//! Each solid is planned once ([`kmodel::materialize::plan_lowering`]) and
//! assembled in each of the two attempts. The commits run the Fast check;
//! only when one fails are the solids checked one by one, for the culprit
//! and its faults ([`LoweringFailure`]).

use kcore::error::ErrorClass;
use kcore::operation::{BudgetPlan, OperationScope};
use kcore::tolerance::Tolerances;
use kmodel::brep::Brep;
use kmodel::materialize::{Lowering, MaterializeError};
use ktopo::entity::BodyId as RawBodyId;
use ktopo::transaction::{FullBodyCheck, FullCommitRequirement, Journal, Transaction};

use crate::error::Result;
use crate::session::PartEdit;

mod failure;

pub use failure::{LoweringFailure, LoweringReason};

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

/// Lower `breps` into the part and commit them atomically. A failure leaves
/// its reason in [`PartEdit::lowering_failure`].
pub(crate) fn commit_lowered(
    edit: &mut PartEdit<'_>,
    breps: &[&Brep],
    tolerances: Tolerances,
    scope: &mut OperationScope<'_, '_>,
) -> Result<Lowered> {
    edit.state.lowering_failure = None;
    let lowered = plan_and_commit(edit, breps, tolerances, scope)?;
    match &lowered {
        // `LoweringRejected` recorded its error where it was raised.
        Lowered::Committed { .. } | Lowered::LoweringRejected(_) => {}
        Lowered::FastFaults(count) => {
            edit.state.lowering_failure = Some(LoweringFailure::of_fast_check(*count));
        }
        Lowered::FullFaults(checks) => {
            edit.state.lowering_failure = Some(LoweringFailure::of_full_check(checks));
        }
    }
    Ok(lowered)
}

fn plan_and_commit(
    edit: &mut PartEdit<'_>,
    breps: &[&Brep],
    tolerances: Tolerances,
    scope: &mut OperationScope<'_, '_>,
) -> Result<Lowered> {
    let mut plans = Vec::with_capacity(breps.len());
    for (index, brep) in breps.iter().enumerate() {
        match kmodel::materialize::plan_lowering(&edit.state.store, brep, tolerances) {
            Ok(plan) => plans.push(plan),
            Err(error) => return Ok(rejected(edit, index, brep, &error)),
        }
    }
    // Assembly is deterministic, so the second pass rebuilds the same bodies.
    let mut full = true;
    loop {
        let mut transaction = edit.state.store.transaction()?;
        let bodies = match assemble(&plans, &mut transaction) {
            Ok(bodies) => bodies,
            Err((index, error)) => {
                transaction.rollback()?;
                return Ok(rejected(edit, index, breps[index], &error));
            }
        };
        let committed = if full {
            transaction
                .commit_full_in_scope(&bodies, FullCommitRequirement::AllowIndeterminate, scope, 0)
                .map(|decision| decision.into_parts())
        } else {
            transaction
                .commit_checked_in_scope(&bodies, scope, 1)
                .map(|journal| (Some(journal), Vec::new()))
        };
        return Ok(match committed {
            Ok((Some(journal), checks)) => Lowered::Committed {
                bodies,
                journal,
                checks,
            },
            Ok((None, checks)) => Lowered::FullFaults(checks),
            Err(kcore::error::Error::TopologyCheckFailed { fault_count }) => {
                match faulty(edit, breps, tolerances)? {
                    Some((index, error)) => rejected(edit, index, breps[index], &error),
                    None => Lowered::FastFaults(fault_count),
                }
            }
            // A Full proof ran out of work budget: the proof is incomplete,
            // not failed. Retry on the Fast check.
            Err(source) if full && source.class() == ErrorClass::ResourceLimit => {
                full = false;
                continue;
            }
            Err(source) => return Err(source.into()),
        });
    }
}

/// Assemble every plan in order, or name the input that failed.
fn assemble(
    plans: &[Lowering<'_>],
    transaction: &mut Transaction<'_>,
) -> core::result::Result<Vec<RawBodyId>, (usize, MaterializeError)> {
    let mut bodies = Vec::new();
    for (index, plan) in plans.iter().enumerate() {
        let lowered = plan.assemble(transaction).map_err(|error| (index, error))?;
        bodies.extend(lowered.into_iter().map(|lowered| lowered.body));
    }
    Ok(bodies)
}

/// The first input whose own bodies fail the Fast check, found by lowering
/// them again one after another. The commit reports a count only, and it
/// checks the bodies anyway, so they are told apart only once it has failed.
fn faulty(
    edit: &mut PartEdit<'_>,
    breps: &[&Brep],
    tolerances: Tolerances,
) -> Result<Option<(usize, MaterializeError)>> {
    let mut transaction = edit.state.store.transaction()?;
    let found = breps.iter().enumerate().find_map(|(index, brep)| {
        kmodel::materialize::materialize(&mut transaction, brep, tolerances)
            .err()
            .map(|error| (index, error))
    });
    transaction.rollback()?;
    Ok(found)
}

fn rejected(
    edit: &mut PartEdit<'_>,
    index: usize,
    brep: &Brep,
    error: &MaterializeError,
) -> Lowered {
    edit.state.lowering_failure = Some(LoweringFailure::of_form(index, brep, error));
    Lowered::LoweringRejected(index)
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
#[cfg(test)]
mod tests_seams;
