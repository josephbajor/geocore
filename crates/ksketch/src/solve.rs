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

use crate::diagnose::Diagnostics;
use crate::linalg::min_norm_lstsq;
use crate::system::{Group, Row, System};

/// Solver limits and tolerances.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolveOptions {
    /// Maximum attempted steps per connected component.
    pub max_iterations: usize,
    /// Residual tolerance relative to the sketch scale.
    pub residual_tolerance: f64,
    /// Whether [`crate::Sketch::solve`] also computes [`Diagnostics`].
    pub diagnose: bool,
}

impl Default for SolveOptions {
    fn default() -> Self {
        Self {
            max_iterations: 100,
            residual_tolerance: 1e-10,
            diagnose: true,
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
    /// The converged configuration has a non-positive circle radius.
    NonPositiveRadius,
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
}

/// Internal outcome of one system solve.
#[derive(Debug, Clone)]
pub(crate) struct Outcome {
    pub(crate) x: Vec<f64>,
    pub(crate) status: SolveStatus,
    pub(crate) iterations: usize,
    pub(crate) max_residual: f64,
    pub(crate) residual_norm: f64,
}

/// Evaluates the active groups; `None` on non-finite data.
pub(crate) fn eval_active(sys: &System, active: &[bool], x: &[f64]) -> Option<Vec<(usize, Row)>> {
    let mut rows = Vec::new();
    let mut scratch = Vec::new();
    for (gi, group) in sys.groups.iter().enumerate() {
        if !active.get(gi).copied().unwrap_or(false) {
            continue;
        }
        scratch.clear();
        if !sys.eval_group(group, x, &mut scratch) {
            return None;
        }
        rows.extend(scratch.iter().map(|r| (gi, *r)));
    }
    Some(rows)
}

fn residual_stats(rows: &[(usize, Row)]) -> (f64, f64) {
    let max = rows.iter().fold(0.0_f64, |m, (_, r)| m.max(r.value.abs()));
    let sum: f64 = rows.iter().map(|(_, r)| r.value * r.value).sum();
    (max, sum.sqrt())
}

fn find(parent: &mut [usize], mut i: usize) -> usize {
    while let Some(&p) = parent.get(i) {
        if p == i {
            break;
        }
        let grand = parent.get(p).copied().unwrap_or(p);
        if let Some(slot) = parent.get_mut(i) {
            *slot = grand;
        }
        i = grand;
    }
    i
}

/// Connected components: lists of (group indices, sorted var indices),
/// ordered by smallest var index.
fn components(
    sys: &System,
    active: &[bool],
    rows: &[(usize, Row)],
) -> Vec<(Vec<usize>, Vec<usize>)> {
    let n = sys.x0.len();
    let mut parent: Vec<usize> = (0..n).collect();
    for (_, row) in rows {
        let vars = row.vars.get(..row.n).unwrap_or(&[]);
        if let Some(&first) = vars.first() {
            for &v in vars.iter().skip(1) {
                let (a, b) = (find(&mut parent, first), find(&mut parent, v));
                let (lo, hi) = if a < b { (a, b) } else { (b, a) };
                if let Some(slot) = parent.get_mut(hi) {
                    *slot = lo;
                }
            }
        }
    }
    let mut group_root: Vec<Option<usize>> = vec![None; sys.groups.len()];
    let mut used = vec![false; n];
    for (gi, row) in rows {
        if let Some(&v) = row.vars.get(..row.n).and_then(|s| s.first()) {
            let root = find(&mut parent, v);
            if let Some(slot) = group_root.get_mut(*gi) {
                *slot = Some(root);
            }
            for &var in row.vars.get(..row.n).unwrap_or(&[]) {
                if let Some(u) = used.get_mut(var) {
                    *u = true;
                }
            }
        }
    }
    let mut out: Vec<(usize, Vec<usize>, Vec<usize>)> = Vec::new();
    for var in 0..n {
        if !used.get(var).copied().unwrap_or(false) {
            continue;
        }
        let root = find(&mut parent, var);
        match out.iter_mut().find(|(r, _, _)| *r == root) {
            Some((_, _, vars)) => vars.push(var),
            None => out.push((root, Vec::new(), vec![var])),
        }
    }
    for (gi, root) in group_root.iter().enumerate() {
        if !active.get(gi).copied().unwrap_or(false) {
            continue;
        }
        if let Some(root) = root
            && let Some((_, groups, _)) = out.iter_mut().find(|(r, _, _)| r == root)
        {
            groups.push(gi);
        }
    }
    out.into_iter().map(|(_, g, v)| (g, v)).collect()
}

/// Solves the active groups from `x0`. Unknowns outside any unsatisfied
/// component are returned bit-identical.
pub(crate) fn solve_system(
    sys: &System,
    active: &[bool],
    x0: &[f64],
    weights: Option<&[f64]>,
    opts: &SolveOptions,
) -> Outcome {
    let tol = opts.residual_tolerance * sys.scale;
    let fail = |cause, x: &[f64], iterations| Outcome {
        x: x.to_vec(),
        status: SolveStatus::NotConverged { cause },
        iterations,
        max_residual: f64::INFINITY,
        residual_norm: f64::INFINITY,
    };
    let Some(rows) = eval_active(sys, active, x0) else {
        return fail(StallCause::NonFinite, x0, 0);
    };
    // Rows without unknowns are constant: they either hold or never will.
    if rows.iter().any(|(_, r)| r.n == 0 && r.value.abs() > tol) {
        let (max, norm) = residual_stats(&rows);
        let mut out = fail(StallCause::NoDescent, x0, 0);
        (out.max_residual, out.residual_norm) = (max, norm);
        return out;
    }
    let mut x = x0.to_vec();
    let mut iterations = 0;
    let mut status = SolveStatus::Solved;
    for (groups, vars) in components(sys, active, &rows) {
        let satisfied = rows
            .iter()
            .filter(|(gi, _)| groups.contains(gi))
            .all(|(_, r)| r.value.abs() <= tol);
        if satisfied {
            continue;
        }
        let comp = Component {
            sys,
            groups: &groups,
            vars: &vars,
            weights,
            tol,
        };
        let (result, used) = comp.run(&mut x, opts.max_iterations);
        iterations += used;
        if let Err(cause) = result {
            status = SolveStatus::NotConverged { cause };
            break;
        }
    }
    if status == SolveStatus::Solved && !radii_positive(sys, &x) {
        status = SolveStatus::NotConverged {
            cause: StallCause::NonPositiveRadius,
        };
    }
    let (max_residual, residual_norm) = eval_active(sys, active, &x)
        .map(|r| residual_stats(&r))
        .unwrap_or((f64::INFINITY, f64::INFINITY));
    Outcome {
        x,
        status,
        iterations,
        max_residual,
        residual_norm,
    }
}

fn radii_positive(sys: &System, x: &[f64]) -> bool {
    x.iter().skip(2 * sys.points.len()).all(|&r| r > 0.0)
}

/// A pure Gauss-Newton step whose predicted decrease of `|F|^2` is at most
/// this fraction of `|F|^2` (residual above tolerance) ends the solve as
/// [`StallCause::NoDescent`].
const STATIONARY_DECREASE: f64 = 1e-10;

struct Component<'a> {
    sys: &'a System,
    groups: &'a [usize],
    vars: &'a [usize],
    weights: Option<&'a [f64]>,
    tol: f64,
}

/// Residual vector and column-major Jacobian of one component.
struct Linearization {
    f: Vec<f64>,
    cols: Vec<Vec<f64>>,
}

impl Linearization {
    /// `|F|^2 - |F + J dx|^2`.
    fn predicted_decrease(&self, dx: &[f64]) -> f64 {
        let mut r = self.f.clone();
        for (col, d) in self.cols.iter().zip(dx) {
            for (ri, j) in r.iter_mut().zip(col) {
                *ri += j * d;
            }
        }
        let before: f64 = self.f.iter().map(|v| v * v).sum();
        let after: f64 = r.iter().map(|v| v * v).sum();
        before - after
    }
}

impl Component<'_> {
    fn linearize(&self, x: &[f64]) -> Option<Linearization> {
        let mut rows = Vec::new();
        for &gi in self.groups {
            let group: &Group = self.sys.groups.get(gi)?;
            if !self.sys.eval_group(group, x, &mut rows) {
                return None;
            }
        }
        let mut cols = vec![vec![0.0; rows.len()]; self.vars.len()];
        let mut f = Vec::with_capacity(rows.len());
        for (i, row) in rows.iter().enumerate() {
            f.push(row.value);
            for (var, g) in row.vars.iter().zip(row.grad).take(row.n) {
                if let Ok(j) = self.vars.binary_search(var)
                    && let Some(entry) = cols.get_mut(j).and_then(|c| c.get_mut(i))
                {
                    *entry += g;
                }
            }
        }
        Some(Linearization { f, cols })
    }

    fn sqrt_weight(&self, j: usize) -> f64 {
        let var = self.vars.get(j).copied().unwrap_or(usize::MAX);
        self.weights
            .and_then(|w| w.get(var))
            .copied()
            .unwrap_or(1.0)
            .sqrt()
    }

    fn step(&self, lin: &Linearization, lambda: f64) -> Vec<f64> {
        let m = lin.f.len();
        let mut b: Vec<f64> = lin.f.iter().map(|v| -v).collect();
        let mut cols: Vec<Vec<f64>> = lin
            .cols
            .iter()
            .enumerate()
            .map(|(j, c)| {
                let sw = self.sqrt_weight(j);
                c.iter().map(|v| v / sw).collect()
            })
            .collect();
        if lambda > 0.0 {
            let n = cols.len();
            let sl = lambda.sqrt();
            for (j, col) in cols.iter_mut().enumerate() {
                col.resize(m + n, 0.0);
                if let Some(entry) = col.get_mut(m + j) {
                    *entry = sl;
                }
            }
            b.resize(m + n, 0.0);
        }
        let (dz, _) = min_norm_lstsq(&cols, &b);
        dz.iter()
            .enumerate()
            .map(|(j, v)| v / self.sqrt_weight(j))
            .collect()
    }

    /// Runs LM in place on `x`; returns the result and steps used.
    fn run(&self, x: &mut [f64], max_iterations: usize) -> (Result<(), StallCause>, usize) {
        let Some(mut lin) = self.linearize(x) else {
            return (Err(StallCause::NonFinite), 0);
        };
        let mut cost: f64 = lin.f.iter().map(|v| v * v).sum();
        let mut lambda = 0.0;
        let max_col = lin
            .cols
            .iter()
            .enumerate()
            .map(|(j, c)| {
                let sw = self.sqrt_weight(j);
                c.iter().map(|v| (v / sw) * (v / sw)).sum::<f64>()
            })
            .fold(0.0_f64, f64::max);
        let lambda0 = 1e-3 * max_col;
        let lambda_max = lambda0 * 1e8;
        let mut used = 0;
        loop {
            if lin.f.iter().all(|v| v.abs() <= self.tol) {
                return (Ok(()), used);
            }
            if lambda0 <= 0.0 {
                return (Err(StallCause::NoDescent), used);
            }
            if used >= max_iterations {
                return (Err(StallCause::IterationLimit), used);
            }
            used += 1;
            let dx = self.step(&lin, lambda);
            if lambda == 0.0 && lin.predicted_decrease(&dx) <= STATIONARY_DECREASE * cost {
                // Gauss-Newton predicts no progress with the residual above
                // tolerance: a least-squares minimum of an unsatisfiable
                // system.
                return (Err(StallCause::NoDescent), used);
            }
            let mut trial = x.to_vec();
            for (&var, d) in self.vars.iter().zip(&dx) {
                if let Some(slot) = trial.get_mut(var) {
                    *slot += d;
                }
            }
            let accepted = self.linearize(&trial).and_then(|next| {
                let next_cost: f64 = next.f.iter().map(|v| v * v).sum();
                (next_cost < cost).then_some((next, next_cost))
            });
            match accepted {
                Some((next, next_cost)) => {
                    x.copy_from_slice(&trial);
                    lin = next;
                    cost = next_cost;
                    lambda = if lambda <= lambda0 { 0.0 } else { lambda * 0.1 };
                }
                None => {
                    lambda = if lambda == 0.0 {
                        lambda0
                    } else {
                        lambda * 10.0
                    };
                    if lambda > lambda_max {
                        return (Err(StallCause::NoDescent), used);
                    }
                }
            }
        }
    }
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
    }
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
        let active = vec![true; sys.groups.len()];
        let out = solve_system(&sys, &active, &sys.x0, None, opts);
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
        let mut start = sys.x0.clone();
        let mut weights = vec![1.0; start.len()];
        for (offset, value) in [(0, x), (1, y)] {
            if let Some(slot) = start.get_mut(2 * k + offset) {
                *slot = value;
            }
            if let Some(slot) = weights.get_mut(2 * k + offset) {
                *slot = DRAG_WEIGHT;
            }
        }
        let active = vec![true; sys.groups.len()];
        let out = solve_system(&sys, &active, &start, Some(&weights), opts);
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
    }
}
