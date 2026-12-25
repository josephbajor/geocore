//! Degree-of-freedom, redundancy, and conflict diagnostics.
//!
//! # Procedure (deterministic)
//!
//! Equation groups are taken in canonical order: implicit arc groups (arc id
//! order), then constraints (id order).
//!
//! 1. Starting from the evaluation point, the solver is run on all groups.
//!    If it fails, bisection over prefixes (in canonical order, each solve
//!    starting from the last accepted solution) finds the first group `k`
//!    whose addition to the accepted groups makes the system unsolvable;
//!    `k` is reported **conflicting** and dropped, the groups before it are
//!    accepted, and the search resumes after `k`. This costs
//!    `O(conflicts * log groups)` solves. (It assumes prefix solvability is
//!    monotone, which holds for exact solvability; the solver is a
//!    numerical proxy for it.)
//! 2. At the final running configuration the Jacobian rows of the accepted
//!    groups are fed, in the same order, into an incremental orthonormal
//!    row basis (modified Gram-Schmidt, relative tolerance
//!    [`crate::RANK_TOLERANCE`]). A constraint whose rows do not all
//!    raise the rank is **redundant** (consistent, but implied by earlier
//!    groups).
//! 3. `dof = unknowns - rank`. A point is [`PointFreedom::Fixed`] when both
//!    coordinate unit vectors lie in the row space (no first-order motion of
//!    the point is possible).
//!
//! "Conflicting" means the solver could not satisfy the group together with
//! the earlier accepted ones from the running configuration; it is a
//! solver-relative verdict, attributed to the later group in id order.
//! Already-satisfied components are never moved, so diagnosing a solved
//! sketch costs one zero-step solve plus the rank pass.

use crate::id::{CircleId, ConstraintId, PointId};
use crate::linalg::RowBasis;
use crate::solve::{SolveOptions, SolveStatus, eval_active, solve_system};
use crate::system::{Owner, System};

/// Overall constraint status.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ConstraintStatus {
    /// No remaining degrees of freedom and no redundant or conflicting
    /// constraints.
    FullyConstrained,
    /// Degrees of freedom remain; no redundant or conflicting constraints.
    UnderConstrained {
        /// Remaining degrees of freedom.
        dof: usize,
    },
    /// At least one redundant or conflicting constraint.
    OverConstrained,
}

/// Whether a point can still move.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PointFreedom {
    /// Both coordinates are determined to first order.
    Fixed,
    /// Some first-order motion of the point is admissible.
    Free,
}

/// Rank-based constraint diagnostics.
#[derive(Debug, Clone, PartialEq)]
pub struct Diagnostics {
    /// Number of unknowns.
    pub unknowns: usize,
    /// Numerical rank of the accepted equations' Jacobian.
    pub rank: usize,
    /// `unknowns - rank`.
    pub dof: usize,
    /// Summary status.
    pub status: ConstraintStatus,
    /// Consistent constraints implied by earlier ones (id order).
    pub redundant: Vec<ConstraintId>,
    /// Constraints that could not be satisfied with earlier ones (id order).
    pub conflicting: Vec<ConstraintId>,
    /// Per-point freedom in point id order.
    pub points: Vec<(PointId, PointFreedom)>,
    /// Per-circle radius freedom in circle id order: [`PointFreedom::Fixed`]
    /// when the radius unknown is determined to first order.
    pub circles: Vec<(CircleId, PointFreedom)>,
}

/// Runs the diagnostic procedure at configuration `x`.
pub(crate) fn diagnose_system(sys: &System, x: &[f64], opts: &SolveOptions) -> Diagnostics {
    let inner = SolveOptions {
        diagnose: false,
        ..*opts
    };
    let n = sys.groups.len();
    // `accepted[g]`: decided groups that stay; groups at or after `start`
    // are undecided.
    let mut accepted = vec![false; n];
    let mut running = x.to_vec();
    let mut conflicting = Vec::new();
    let mut start = 0;
    while start < n {
        let try_prefix = |end: usize, from: &[f64]| {
            let mut active = accepted.clone();
            for slot in active.iter_mut().take(end).skip(start) {
                *slot = true;
            }
            let out = solve_system(sys, &active, from, None, &inner);
            (out.status == SolveStatus::Solved).then_some(out.x)
        };
        if let Some(solution) = try_prefix(n, &running) {
            running = solution;
            for slot in accepted.iter_mut().skip(start) {
                *slot = true;
            }
            break;
        }
        // Smallest `k` such that the decided set plus `start..=k` fails;
        // `start..lo` is known solvable, `start..=hi` known to fail.
        let (mut lo, mut hi) = (start, n - 1);
        let mut best = None;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            match try_prefix(mid + 1, &running) {
                Some(solution) => {
                    best = Some(solution);
                    lo = mid + 1;
                }
                None => hi = mid,
            }
        }
        let prefix_solution = match best {
            Some(solution) if lo > start => Some(solution),
            _ => try_prefix(lo, &running),
        };
        if let Some(solution) = prefix_solution {
            running = solution;
        }
        for slot in accepted.iter_mut().take(lo).skip(start) {
            *slot = true;
        }
        if let Some(Owner::Constraint(id)) = sys.groups.get(lo).map(|g| g.owner) {
            conflicting.push(id);
        }
        start = lo + 1;
    }
    rank_pass(sys, &accepted, &running, conflicting)
}

fn rank_pass(
    sys: &System,
    active: &[bool],
    x: &[f64],
    conflicting: Vec<ConstraintId>,
) -> Diagnostics {
    let n = sys.x0.len();
    let mut basis = RowBasis::default();
    let mut redundant = Vec::new();
    let rows = eval_active(sys, active, x).unwrap_or_default();
    let mut index = 0;
    while index < rows.len() {
        let Some(&(gi, _)) = rows.get(index) else {
            break;
        };
        let mut all_independent = true;
        while let Some(&(g, row)) = rows.get(index) {
            if g != gi {
                break;
            }
            let mut dense = vec![0.0; n];
            for (var, grad) in row.vars.iter().zip(row.grad).take(row.n) {
                if let Some(slot) = dense.get_mut(*var) {
                    *slot += grad;
                }
            }
            all_independent &= basis.add(&dense);
            index += 1;
        }
        if !all_independent && let Some(Owner::Constraint(id)) = sys.groups.get(gi).map(|g| g.owner)
        {
            redundant.push(id);
        }
    }
    let rank = basis.rank();
    let dof = n.saturating_sub(rank);
    let freedom = |var: usize| {
        let mut e = vec![0.0; n];
        if let Some(slot) = e.get_mut(var) {
            *slot = 1.0;
        }
        basis.contains(&e)
    };
    let points = sys
        .points
        .iter()
        .enumerate()
        .map(|(k, &id)| {
            let fixed = [2 * k, 2 * k + 1].iter().all(|&var| freedom(var));
            (
                id,
                if fixed {
                    PointFreedom::Fixed
                } else {
                    PointFreedom::Free
                },
            )
        })
        .collect();
    let base = 2 * sys.points.len();
    let circles = sys
        .circles
        .iter()
        .enumerate()
        .map(|(k, &id)| {
            let fixed = freedom(base + k);
            (
                id,
                if fixed {
                    PointFreedom::Fixed
                } else {
                    PointFreedom::Free
                },
            )
        })
        .collect();
    let status = if !redundant.is_empty() || !conflicting.is_empty() {
        ConstraintStatus::OverConstrained
    } else if dof == 0 {
        ConstraintStatus::FullyConstrained
    } else {
        ConstraintStatus::UnderConstrained { dof }
    };
    Diagnostics {
        unknowns: n,
        rank,
        dof,
        status,
        redundant,
        conflicting,
        points,
        circles,
    }
}

impl crate::Sketch {
    /// Diagnoses the constraints at the current configuration (see the
    /// module docs for the procedure). Does not modify the sketch.
    pub fn diagnose(&self, opts: &SolveOptions) -> Option<Diagnostics> {
        let sys = System::build(self)?;
        Some(diagnose_system(&sys, &sys.x0, opts))
    }
}
