//! Damped Gauss-Newton (Levenberg-Marquardt) on minimum-norm steps.
//!
//! # Convergence contract
//!
//! Let `S` be the sketch scale: the larger of the bounding-box extent of all
//! points (circles inflated by their diameter) and the largest length
//! dimension, floored at `1e-6`. The absolute tolerance is
//! `tol = SolveOptions::residual_tolerance * S`. A solve is
//! [`SolveStatus::Solved`] only when every residual row (see
//! [`crate::residual`]) satisfies `|r| <= tol` and every circle radius is
//! positive. Otherwise it is [`SolveStatus::NotConverged`] and the sketch is
//! left bit-identical to its pre-solve state.
//!
//! # Algorithm
//!
//! Unknowns are partitioned into connected components through the
//! equations; a component whose rows already satisfy `tol` is not touched,
//! and unknowns no equation references never move. Each remaining component
//! runs Levenberg-Marquardt: the step minimizes
//! `|J dx + F|^2 + lambda |W^(1/2) dx|^2` where `W` is a diagonal weight
//! (all ones except a dragged point). With `lambda = 0` the step is the
//! weighted *minimum-norm* Gauss-Newton step from
//! a complete orthogonal decomposition (column-pivoted Householder QR,
//! pivot ties to the smallest column index, rank cut at
//! [`crate::STEP_RANK_TOLERANCE`]), so under-constrained sketches move as
//! little as possible. A step is accepted only if it strictly lowers
//! `|F|^2`; on rejection `lambda` grows tenfold from
//! `1e-3 * max column norm^2` (up to `1e8` times that), and on acceptance it shrinks tenfold (to zero
//! once below its start value). Every attempted step counts as an iteration.
//!
//! Components with more than 64 unknowns take the same step from a sparse
//! `L D L^T` of the saddle matrix `[I A^T; A -lambda]`, `A = J W^(-1/2)`,
//! in minimum-degree order (rows whose pivot falls below `1e-12` of their
//! squared norm are dropped as dependent; if that step predicts no progress
//! away from a least-squares stationary point the iteration damps instead
//! of stopping). Its cost follows the fill, near-linear for chains and for
//! many dimensions from one datum; [`SolveReport::factorization_ops`]
//! counts every multiply-add of either path.
//!
//! # Continuation
//!
//! With [`SolveOptions::continuation`] (the default) a solve whose start
//! violates constraints follows the homotopy `F(x) - (1 - t) F(x0) = 0`
//! from `t = 0` (the start) to `t = 1`; a drag moves the target from the
//! point's position to the requested one. Each substep runs one damped
//! Gauss-Newton step (predictor) and then LM (corrector) and is accepted
//! only if it converges, no unknown moves more than
//! [`MAX_SUBSTEP_MOTION`]` * S` from the previous solution, and the
//! corrector moves at most twice as far as the predictor. Rejection halves
//! the step in `t`, acceptance doubles it; below [`MIN_SUBSTEP`] the solve
//! is `NotConverged` with the last corrector's cause and the sketch is
//! unchanged. A small edit is accepted in one substep, which is exactly the
//! direct solve.
//!
//! With [`SolveOptions::preserve_branch`] (the default) a substep must also
//! keep the discrete choices of the start configuration (see
//! [`crate::branch`]); a solve that can only end on another branch is
//! `NotConverged` with [`StallCause::BranchFlip`] and
//! [`SolveReport::flips`] says what would have flipped. When continuation
//! fails from a start that violates more than dimensions (a rough sketch),
//! one direct solve is tried and accepted under the same choices.

use crate::branch::{BranchFlip, Witnesses};
use crate::diagnose::Diagnostics;
use crate::lm::{Mode, Outcome, solve_system};
use crate::system::System;

/// Solver limits and tolerances.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolveOptions {
    /// Maximum attempted steps per connected component.
    pub max_iterations: usize,
    /// Residual tolerance relative to the sketch scale.
    pub residual_tolerance: f64,
    /// Whether [`crate::Sketch::solve`] also computes [`Diagnostics`].
    pub diagnose: bool,
    /// Track the solution branch by homotopy continuation (see the module
    /// docs); `false` runs a single solve from the start configuration.
    pub continuation: bool,
    /// Refuse solutions on another branch than the start configuration
    /// (see [`crate::branch`]).
    pub preserve_branch: bool,
}

impl Default for SolveOptions {
    fn default() -> Self {
        Self {
            max_iterations: 100,
            residual_tolerance: 1e-10,
            diagnose: true,
            continuation: true,
            preserve_branch: true,
        }
    }
}

/// Why a solve did not converge.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StallCause {
    /// [`SolveOptions::max_iterations`] was reached.
    IterationLimit,
    /// Damping grew past its limit without lowering the residual (typical of
    /// conflicting constraints).
    NoDescent,
    /// A residual or derivative was not finite (e.g. a zero-length line in a
    /// direction-based constraint).
    NonFinite,
    /// The converged configuration has a non-positive circle radius or
    /// ellipse semi-axis.
    NonPositiveRadius,
    /// Every solution found lies on another branch than the start
    /// ([`SolveReport::flips`]).
    BranchFlip,
}

/// Outcome status of a solve.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SolveStatus {
    /// Every residual is within tolerance; coordinates were updated.
    Solved,
    /// Coordinates were left unchanged.
    NotConverged {
        /// Why.
        cause: StallCause,
    },
}

/// Result of [`crate::Sketch::solve`] or [`crate::Sketch::drag`].
#[derive(Debug, Clone, PartialEq)]
pub struct SolveReport {
    /// Solved or not.
    pub status: SolveStatus,
    /// Attempted steps, summed over components.
    pub iterations: usize,
    /// Largest absolute residual at the final iterate.
    pub max_residual: f64,
    /// Euclidean norm of the residual vector at the final iterate.
    pub residual_norm: f64,
    /// Absolute tolerance used (`residual_tolerance * scale`).
    pub tolerance: f64,
    /// Constraint diagnostics, when requested.
    pub diagnostics: Option<Diagnostics>,
    /// Accepted continuation substeps (1 for a direct solve, 0 when the
    /// start already satisfied every constraint).
    pub substeps: usize,
    /// Multiply-adds spent in step factorizations and solves (a
    /// timing-independent cost measure).
    pub factorization_ops: u64,
    /// With [`StallCause::BranchFlip`], what would have flipped.
    pub flips: Vec<BranchFlip>,
}

/// Builds the public report from an outcome.
pub(crate) fn report(out: &Outcome, sys: &System, opts: &SolveOptions) -> SolveReport {
    SolveReport {
        status: out.status,
        iterations: out.iterations,
        max_residual: out.max_residual,
        residual_norm: out.residual_norm,
        tolerance: opts.residual_tolerance * sys.scale,
        diagnostics: None,
        substeps: out.substeps,
        factorization_ops: out.ops,
        flips: out.flips.clone(),
    }
}

/// Largest accepted motion of any unknown in one continuation substep,
/// relative to the sketch scale.
pub const MAX_SUBSTEP_MOTION: f64 = 0.25;

/// Smallest continuation step in the homotopy parameter before the solve
/// is reported as not converged.
pub const MIN_SUBSTEP: f64 = 1.0 / 65536.0;

/// Continuation step under which a solve with shrinking one-sided rows
/// heads straight for the end.
const SHORT_SUBSTEP: f64 = 1.0 / 64.0;

/// Length of the last substep of a solve with shrinking one-sided rows.
const LAST_SUBSTEP: f64 = 1.0 / 1024.0;

/// Largest accepted ratio of the corrector's motion to the predictor's
/// (both measured from the previous solution, max norm).
const CORRECTION_RATIO: f64 = 2.0;

/// Cap on attempted continuation substeps (accepted plus rejected).
const MAX_SUBSTEP_ATTEMPTS: usize = 4096;

/// The problem solved at homotopy parameter `t`, from the previous
/// accepted solution: start configuration and residual shift.
type Stage<'a> = dyn Fn(f64, &[f64]) -> (Vec<f64>, Vec<[f64; 2]>) + 'a;

/// Adaptive predictor-corrector continuation over `t` in `[0, 1]`.
fn track(
    sys: &System,
    x0: &[f64],
    weights: Option<&[f64]>,
    opts: &SolveOptions,
    stage: &Stage<'_>,
    witnesses: Option<&Witnesses>,
    hinged: bool,
) -> Outcome {
    let active = vec![true; sys.groups.len()];
    let tol = opts.residual_tolerance * sys.scale;
    let max_motion = MAX_SUBSTEP_MOTION * sys.scale;
    let mut x = x0.to_vec();
    let (mut t, mut h) = (0.0_f64, 1.0_f64);
    let (mut iterations, mut ops, mut substeps) = (0, 0, 0);
    let mut last_failure = (StallCause::IterationLimit, f64::INFINITY, f64::INFINITY);
    // Flips seen since the last accepted substep.
    let mut flips = Vec::new();
    let mut attempts = 0;
    while t < 1.0 {
        attempts += 1;
        if h < MIN_SUBSTEP || attempts > MAX_SUBSTEP_ATTEMPTS {
            let (mut cause, max_residual, residual_norm) = last_failure;
            if !flips.is_empty() {
                cause = StallCause::BranchFlip;
            }
            return Outcome {
                x: x0.to_vec(),
                status: SolveStatus::NotConverged { cause },
                iterations,
                max_residual,
                residual_norm,
                ops,
                substeps,
                flips,
            };
        }
        // A one-sided row that shrinks to zero stops wherever the last step
        // overshoots to, so that step is kept small if possible.
        let goal = if hinged && t < 1.0 - LAST_SUBSTEP && h > SHORT_SUBSTEP {
            1.0 - LAST_SUBSTEP
        } else {
            1.0
        };
        let t1 = if t + h >= goal { goal } else { t + h };
        let (start, shift) = stage(t1, &x);
        // Predictor: one damped Gauss-Newton step; corrector: LM from it.
        let pred = solve_system(sys, &active, &start, weights, opts, &shift, Mode::Predict);
        let corr = solve_system(sys, &active, &pred.x, weights, opts, &shift, Mode::Solve);
        iterations += pred.iterations + corr.iterations;
        ops += pred.ops + corr.ops;
        let dist = |a: &[f64], b: &[f64]| {
            a.iter()
                .zip(b)
                .fold(0.0_f64, |m, (p, q)| m.max((p - q).abs()))
        };
        // Measured from the previous solution: a drag start (the target)
        // need not be near the constraint set.
        let motion = dist(&corr.x, &x);
        let predicted = dist(&pred.x, &x);
        let correction = dist(&corr.x, &pred.x);
        let mut accepted = corr.status == SolveStatus::Solved
            && motion <= max_motion
            && correction <= CORRECTION_RATIO * predicted + 10.0 * tol;
        if accepted && let Some(w) = witnesses {
            let found = w.flips(sys, &x, &corr.x);
            if !found.is_empty() {
                accepted = false;
                flips = found;
            }
        }
        if accepted {
            flips.clear();
            x = corr.x;
            t = t1;
            substeps += 1;
            h = (2.0 * h).min(1.0);
        } else {
            let cause = match corr.status {
                SolveStatus::NotConverged { cause } => cause,
                // Converged, but too far or off the predicted branch.
                SolveStatus::Solved => StallCause::IterationLimit,
            };
            last_failure = (cause, corr.max_residual, corr.residual_norm);
            h *= 0.5;
        }
    }
    let mut out = solve_system(sys, &active, &x, weights, opts, &[], Mode::Solve);
    out.iterations += iterations;
    out.ops += ops;
    out.substeps = substeps;
    out
}

/// Residual of every row at `x`, per group (`None` on non-finite data).
fn initial_residuals(sys: &System, x: &[f64]) -> Option<Vec<[f64; 2]>> {
    let mut f = vec![[0.0; 2]; sys.groups.len()];
    let mut rows = Vec::new();
    for (gi, group) in sys.groups.iter().enumerate() {
        rows.clear();
        if !sys.eval_group(group, x, &mut rows) {
            return None;
        }
        if let Some(slot) = f.get_mut(gi) {
            for (k, row) in rows.iter().enumerate() {
                if let Some(v) = slot.get_mut(k) {
                    // An active hinge (positive) shrinks to zero like any
                    // row; an inactive one is zero and stays unshifted.
                    *v = row.value;
                }
            }
        }
    }
    Some(f)
}

/// Weight of a dragged point's coordinates in the step metric: moving the
/// dragged point costs this much more than moving any other unknown.
pub const DRAG_WEIGHT: f64 = 1e3;

impl crate::Sketch {
    /// Solves all constraints from the current configuration.
    ///
    /// Failure-atomic: unless the status is [`SolveStatus::Solved`], every
    /// coordinate and radius is left bit-identical.
    pub fn solve(&mut self, opts: &SolveOptions) -> SolveReport {
        let Some(sys) = System::build(self) else {
            return internal_failure(opts);
        };
        let out = solve_from(&sys, &sys.x0, None, opts);
        self.finish(&sys, out, opts)
    }

    /// Pulls `point` toward `(x, y)` while satisfying every constraint.
    ///
    /// The solve starts from the current configuration with `point` moved to
    /// the target and uses the step metric weighted by [`DRAG_WEIGHT`] on the
    /// dragged point, so the constraints are restored mainly by moving other
    /// geometry. Failure-atomic like [`Self::solve`].
    pub fn drag(
        &mut self,
        point: crate::PointId,
        x: f64,
        y: f64,
        opts: &SolveOptions,
    ) -> Result<SolveReport, crate::SketchError> {
        self.point(point)?;
        for v in [x, y] {
            if !v.is_finite() {
                return Err(crate::SketchError::InvalidValue { value: v });
            }
        }
        let Some(sys) = System::build(self) else {
            return Ok(internal_failure(opts));
        };
        let Some(k) = sys.points.iter().position(|&p| p == point) else {
            return Err(crate::SketchError::UnknownPoint(point));
        };
        let mut weights = vec![1.0; sys.x0.len()];
        for offset in [0, 1] {
            if let Some(slot) = weights.get_mut(2 * k + offset) {
                *slot = DRAG_WEIGHT;
            }
        }
        let from = [
            sys.x0.get(2 * k).copied().unwrap_or(x),
            sys.x0.get(2 * k + 1).copied().unwrap_or(y),
        ];
        let place = |t: f64, prev: &[f64]| {
            let mut start = prev.to_vec();
            for (offset, (a, b)) in [(0, (from[0], x)), (1, (from[1], y))] {
                if let Some(slot) = start.get_mut(2 * k + offset) {
                    *slot = if t >= 1.0 { b } else { a + t * (b - a) };
                }
            }
            (start, Vec::new())
        };
        let witnesses = take_witnesses(&sys, opts);
        let out = if opts.continuation {
            track(
                &sys,
                &sys.x0,
                Some(&weights),
                opts,
                &place,
                witnesses.as_ref(),
                false,
            )
        } else {
            let (start, _) = place(1.0, &sys.x0);
            let active = vec![true; sys.groups.len()];
            let out = solve_system(
                &sys,
                &active,
                &start,
                Some(&weights),
                opts,
                &[],
                Mode::Solve,
            );
            checked(&sys, &sys.x0, out, witnesses.as_ref())
        };
        Ok(self.finish(&sys, out, opts))
    }

    fn finish(&mut self, sys: &System, out: Outcome, opts: &SolveOptions) -> SolveReport {
        let mut rep = report(&out, sys, opts);
        if out.status == SolveStatus::Solved {
            self.write_back(&out.x);
        }
        if opts.diagnose {
            let at = if out.status == SolveStatus::Solved {
                &out.x
            } else {
                &sys.x0
            };
            rep.diagnostics = Some(crate::diagnose::diagnose_system(sys, at, opts));
        }
        rep
    }

    fn write_back(&mut self, x: &[f64]) {
        let point_ids: Vec<crate::PointId> = self.points().map(|(id, _)| id).collect();
        for (k, id) in point_ids.into_iter().enumerate() {
            if let (Some(&px), Some(&py), Some(p)) =
                (x.get(2 * k), x.get(2 * k + 1), self.points.get_mut(id))
            {
                p.x = px;
                p.y = py;
            }
        }
        let base = 2 * self.points.len_live();
        let circle_ids: Vec<crate::CircleId> = self.circles().map(|(id, _)| id).collect();
        for (k, id) in circle_ids.into_iter().enumerate() {
            if let (Some(&r), Some(c)) = (x.get(base + k), self.circles.get_mut(id)) {
                c.radius = r;
            }
        }
        let base = base + self.circles.len_live();
        let ellipse_ids: Vec<crate::EllipseId> = self.ellipses().map(|(id, _)| id).collect();
        for (k, id) in ellipse_ids.into_iter().enumerate() {
            if let (Some(&b), Some(e)) = (x.get(base + k), self.ellipses.get_mut(id)) {
                e.minor = b;
            }
        }
    }
}

/// Solves from `x0`, by continuation when requested and the start is not
/// already a solution.
fn solve_from(sys: &System, x0: &[f64], weights: Option<&[f64]>, opts: &SolveOptions) -> Outcome {
    let active = vec![true; sys.groups.len()];
    let solved = || solve_system(sys, &active, x0, weights, opts, &[], Mode::Solve);
    let tol = opts.residual_tolerance * sys.scale;
    let f0 = initial_residuals(sys, x0);
    if let Some(f0) = &f0
        && f0.iter().flatten().all(|v| v.abs() <= tol)
    {
        // Nothing moves, so nothing can flip.
        let mut out = solved();
        out.substeps = 0;
        return out;
    }
    let witnesses = take_witnesses(sys, opts);
    let direct = || checked(sys, x0, solved(), witnesses.as_ref());
    let Some(f0) = f0.filter(|_| opts.continuation) else {
        return direct();
    };
    let shifted = |t: f64, prev: &[f64]| {
        let keep = 1.0 - t;
        let shift = f0
            .iter()
            .map(|r| {
                if t >= 1.0 {
                    [0.0; 2]
                } else {
                    [r[0] * keep, r[1] * keep]
                }
            })
            .collect();
        (prev.to_vec(), shift)
    };
    let hinged = sys.groups.iter().zip(&f0).any(|(g, f)| {
        let row = g.eq.inequality_row();
        row.and_then(|k| f.get(k)).is_some_and(|v| *v > tol)
    });
    let out = track(sys, x0, weights, opts, &shifted, witnesses.as_ref(), hinged);
    let rough = witnesses.as_ref().is_some_and(|w| !w.edit);
    if out.status == SolveStatus::Solved || !rough {
        return out;
    }
    let mut second = direct();
    second.iterations += out.iterations;
    second.ops += out.ops;
    if second.status == SolveStatus::Solved {
        return second;
    }
    Outcome {
        iterations: second.iterations,
        ops: second.ops,
        ..out
    }
}

fn take_witnesses(sys: &System, opts: &SolveOptions) -> Option<Witnesses> {
    let tol = opts.residual_tolerance * sys.scale;
    opts.preserve_branch
        .then(|| Witnesses::take(sys, &sys.x0, tol))
}

/// Turns a solution on another branch into a failure.
fn checked(sys: &System, x0: &[f64], out: Outcome, witnesses: Option<&Witnesses>) -> Outcome {
    if out.status != SolveStatus::Solved {
        return out;
    }
    let flips = witnesses.map_or_else(Vec::new, |w| w.flips(sys, x0, &out.x));
    if flips.is_empty() {
        return out;
    }
    Outcome {
        x: x0.to_vec(),
        status: SolveStatus::NotConverged {
            cause: StallCause::BranchFlip,
        },
        flips,
        ..out
    }
}

fn internal_failure(opts: &SolveOptions) -> SolveReport {
    SolveReport {
        status: SolveStatus::NotConverged {
            cause: StallCause::NonFinite,
        },
        iterations: 0,
        max_residual: f64::INFINITY,
        residual_norm: f64::INFINITY,
        tolerance: opts.residual_tolerance,
        diagnostics: None,
        substeps: 0,
        factorization_ops: 0,
        flips: Vec::new(),
    }
}
