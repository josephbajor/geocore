//! Lowering of neutral boundary descriptions into committed bodies.
//!
//! Shared by the operations that build solids through the neutral modeling
//! layer. Candidates are committed atomically: Full-checked when the proofs
//! finish within the operation's work budget, and on the Fast check alone
//! when a Full proof exhausts it. A proven fault always rolls back.

use kcore::error::ErrorClass;
use kcore::operation::OperationScope;
use kcore::tolerance::Tolerances;
use kmodel::brep::Brep;
use ktopo::entity::BodyId as RawBodyId;
use ktopo::transaction::{FullBodyCheck, FullCommitRequirement, Journal};

use crate::error::Result;
use crate::session::PartEdit;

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
