//! The Levenberg-Marquardt core shared by solving, continuation, and
//! diagnosis: component decomposition, damped minimum-norm steps (dense QR
//! for small components, a sparse saddle factorization for large ones),
//! and residual shifts for homotopy continuation.

use crate::branch::BranchFlip;
use crate::kkt::{Kkt, SparseRow};
use crate::linalg::min_norm_lstsq_counted;
use crate::solve::{SolveOptions, SolveStatus, StallCause};
use crate::system::{Group, Row, System};

/// Components with more unknowns than this use the sparse step.
pub(crate) const STEP_DENSE_LIMIT: usize = 64;

/// Components with more unknowns than this use the sparse rank analysis.
pub(crate) const DENSE_LIMIT: usize = 200;

/// Relative pivot below which the sparse step drops a (dependent) row.
const SPARSE_DROP_TOLERANCE: f64 = 1e-12;

/// A pure Gauss-Newton step whose predicted decrease of `|F|^2` is at most
/// this fraction of `|F|^2` (residual above tolerance) ends the solve as
/// [`StallCause::NoDescent`].
const STATIONARY_DECREASE: f64 = 1e-10;

/// Internal outcome of one system solve.
#[derive(Debug, Clone)]
pub(crate) struct Outcome {
    pub(crate) x: Vec<f64>,
    pub(crate) status: SolveStatus,
    pub(crate) iterations: usize,
    pub(crate) max_residual: f64,
    pub(crate) residual_norm: f64,
    /// Multiply-adds spent in step factorizations and solves.
    pub(crate) ops: u64,
    /// Continuation substeps (1 for a direct solve).
    pub(crate) substeps: usize,
    pub(crate) flips: Vec<BranchFlip>,
}

impl Outcome {
    /// The present configuration, with its residuals.
    pub(crate) fn solved(sys: &System) -> Self {
        let rows = eval_active(sys, &vec![true; sys.groups.len()], &sys.x0);
        let (max_residual, residual_norm) =
            rows.map_or((f64::INFINITY, f64::INFINITY), |r| residual_stats(&r));
        Self {
            max_residual,
            residual_norm,
            ..Self::nothing(sys)
        }
    }

    /// The present configuration before anything was evaluated.
    pub(crate) fn nothing(sys: &System) -> Self {
        Self {
            x: sys.x0.clone(),
            status: SolveStatus::Solved,
            iterations: 0,
            max_residual: 0.0,
            residual_norm: 0.0,
            ops: 0,
            substeps: 0,
            flips: Vec::new(),
        }
    }
}

/// Per-row residual offsets: the solved system is `F(x) - shift = 0`.
/// Indexed by group, then row within the group; empty means no shift.
pub(crate) type Shift = [[f64; 2]];

/// Evaluates the active groups; `None` on non-finite data.
pub(crate) fn eval_active(sys: &System, active: &[bool], x: &[f64]) -> Option<Vec<(usize, Row)>> {
    eval_shifted(sys, active, x, &[])
}

fn eval_shifted(
    sys: &System,
    active: &[bool],
    x: &[f64],
    shift: &Shift,
) -> Option<Vec<(usize, Row)>> {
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
        apply_shift(&mut scratch, shift.get(gi));
        rows.extend(scratch.drain(..).map(|r| (gi, r)));
    }
    Some(rows)
}

fn apply_shift(rows: &mut [Row], shift: Option<&[f64; 2]>) {
    if let Some(s) = shift {
        for (row, offset) in rows.iter_mut().zip(s) {
            row.value -= offset;
        }
    }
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

/// Where each group's rows lie in a list of rows ordered by group.
pub(crate) struct GroupRanges(Vec<usize>);

impl GroupRanges {
    pub(crate) fn new(rows: &[(usize, Row)], groups: usize) -> Self {
        let mut starts = vec![0; groups + 1];
        for (gi, _) in rows {
            if let Some(slot) = starts.get_mut(gi + 1) {
                *slot += 1;
            }
        }
        let mut sum = 0;
        for slot in &mut starts {
            sum += *slot;
            *slot = sum;
        }
        Self(starts)
    }

    pub(crate) fn of(&self, group: usize) -> std::ops::Range<usize> {
        let at = |k: usize| self.0.get(k).copied().unwrap_or(0);
        at(group)..at(group + 1)
    }
}

/// Connected components: lists of (group indices, sorted var indices),
/// ordered by smallest var index.
pub(crate) fn components(
    sys: &System,
    active: &[bool],
    rows: &[(usize, Row)],
) -> Vec<(Vec<usize>, Vec<usize>)> {
    let n = sys.x0.len();
    let mut parent: Vec<usize> = (0..n).collect();
    for (_, row) in rows {
        let vars = &row.vars;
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
        if let Some(&v) = row.vars.first() {
            let root = find(&mut parent, v);
            if let Some(slot) = group_root.get_mut(*gi) {
                *slot = Some(root);
            }
            for &var in &row.vars {
                if let Some(u) = used.get_mut(var) {
                    *u = true;
                }
            }
        }
    }
    // Component slot per root, in order of the smallest var.
    let mut slot_of_root: Vec<Option<usize>> = vec![None; n];
    let mut out: Vec<(Vec<usize>, Vec<usize>)> = Vec::new();
    for var in 0..n {
        if !used.get(var).copied().unwrap_or(false) {
            continue;
        }
        let root = find(&mut parent, var);
        let slot = match slot_of_root.get(root).copied().flatten() {
            Some(slot) => slot,
            None => {
                out.push((Vec::new(), Vec::new()));
                if let Some(entry) = slot_of_root.get_mut(root) {
                    *entry = Some(out.len() - 1);
                }
                out.len() - 1
            }
        };
        if let Some((_, vars)) = out.get_mut(slot) {
            vars.push(var);
        }
    }
    for (gi, root) in group_root.iter().enumerate() {
        if !active.get(gi).copied().unwrap_or(false) {
            continue;
        }
        if let Some(root) = root
            && let Some(slot) = slot_of_root.get(*root).copied().flatten()
            && let Some((groups, _)) = out.get_mut(slot)
        {
            groups.push(gi);
        }
    }
    out
}

/// How far [`solve_system`] goes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Mode {
    /// To the end, stopping at the first component that fails.
    Solve,
    /// To the end of every component, even after one fails (the returned
    /// `x` is then the last iterate of each).
    Every,
    /// One attempted Gauss-Newton step in every unsatisfied component.
    Predict,
}

/// A system with the options it is solved under, and the factorizations of
/// its components, whose order and pattern the next solve reuses.
pub(crate) struct Solver<'a> {
    sys: &'a System,
    opts: &'a SolveOptions,
    factors: Vec<Option<Kkt>>,
}

impl<'a> Solver<'a> {
    pub(crate) fn new(sys: &'a System, opts: &'a SolveOptions) -> Self {
        Self {
            sys,
            opts,
            factors: Vec::new(),
        }
    }

    /// Solves `F(x) - shift = 0` over the active groups from `x0`. Unknowns
    /// outside any unsatisfied component are returned bit-identical.
    pub(crate) fn solve(
        &mut self,
        active: &[bool],
        x0: &[f64],
        shift: &Shift,
        mode: Mode,
    ) -> Outcome {
        solve_system(self, active, x0, shift, mode)
    }
}

fn solve_system(
    solver: &mut Solver<'_>,
    active: &[bool],
    x0: &[f64],
    shift: &Shift,
    mode: Mode,
) -> Outcome {
    let Solver {
        sys,
        opts,
        ref mut factors,
    } = *solver;
    let tol = opts.residual_tolerance * sys.scale;
    let fail = |cause, x: &[f64], iterations| Outcome {
        x: x.to_vec(),
        status: SolveStatus::NotConverged { cause },
        iterations,
        max_residual: f64::INFINITY,
        residual_norm: f64::INFINITY,
        ops: 0,
        substeps: 1,
        flips: Vec::new(),
    };
    let Some(rows) = eval_shifted(sys, active, x0, shift) else {
        return fail(StallCause::NonFinite, x0, 0);
    };
    // Rows without unknowns are constant: they either hold or never will.
    if rows
        .iter()
        .any(|(_, r)| r.vars.is_empty() && r.value.abs() > tol)
    {
        let (max, norm) = residual_stats(&rows);
        let mut out = fail(StallCause::NoDescent, x0, 0);
        (out.max_residual, out.residual_norm) = (max, norm);
        return out;
    }
    let limit = match mode {
        Mode::Predict => 1,
        _ => opts.max_iterations,
    };
    let ranges = GroupRanges::new(&rows, sys.groups.len());
    let mut x = x0.to_vec();
    let mut iterations = 0;
    let mut ops = 0;
    let mut status = SolveStatus::Solved;
    let parts = components(sys, active, &rows);
    factors.resize_with(parts.len(), || None);
    for ((groups, vars), factor) in parts.into_iter().zip(factors) {
        let satisfied = groups
            .iter()
            .flat_map(|&gi| rows.get(ranges.of(gi)).unwrap_or(&[]))
            .all(|(_, r)| r.value.abs() <= tol);
        if satisfied {
            continue;
        }
        let comp = Component {
            sys,
            groups: &groups,
            vars: &vars,
            tol,
            shift,
        };
        let (result, used, spent) = comp.run(&mut x, limit, factor);
        iterations += used;
        ops += spent;
        if let Err(cause) = result {
            if status == SolveStatus::Solved {
                status = SolveStatus::NotConverged { cause };
            }
            if mode == Mode::Solve {
                break;
            }
        }
    }
    if status == SolveStatus::Solved && !radii_positive(sys, &x) {
        status = SolveStatus::NotConverged {
            cause: StallCause::NonPositiveRadius,
        };
    }
    let (max_residual, residual_norm) = eval_shifted(sys, active, &x, shift)
        .map(|r| residual_stats(&r))
        .unwrap_or((f64::INFINITY, f64::INFINITY));
    Outcome {
        x,
        status,
        iterations,
        max_residual,
        residual_norm,
        ops,
        substeps: 1,
        flips: Vec::new(),
    }
}

fn radii_positive(sys: &System, x: &[f64]) -> bool {
    let at = |v: &usize| x.get(*v).is_some_and(|r| *r > 0.0);
    sys.positive.iter().all(at)
}

/// Size of the displacement of [`nudged`], relative to the coordinates'
/// spread.
const NUDGE: f64 = 1e-2;

/// `x` with every coordinate displaced a little, by a fixed pattern without
/// symmetry: a start off any singular configuration (points in a line)
/// that `x` may be on exactly.
pub(crate) fn nudged(sys: &System, x: &[f64]) -> Vec<f64> {
    let mut length = vec![false; x.len()];
    for &v in &sys.positive {
        if let Some(slot) = length.get_mut(v) {
            *slot = true;
        }
    }
    let coordinates = || x.iter().zip(&length).filter(|(_, l)| !**l).map(|(v, _)| *v);
    let low = coordinates().fold(f64::INFINITY, f64::min);
    let high = coordinates().fold(f64::NEG_INFINITY, f64::max);
    let size = NUDGE * if high > low { high - low } else { sys.scale };
    let mut state = 0x9E37_79B9_u32;
    x.iter()
        .zip(&length)
        .map(|(v, l)| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            let r = f64::from(state >> 8) / f64::from(1_u32 << 24) - 0.5;
            if *l { *v } else { v + size * r }
        })
        .collect()
}

struct Component<'a> {
    sys: &'a System,
    groups: &'a [usize],
    vars: &'a [usize],
    tol: f64,
    shift: &'a Shift,
}

/// Residual vector and sparse Jacobian rows (local columns, unscaled) of
/// one component.
struct Linearization {
    f: Vec<f64>,
    rows: Vec<SparseRow>,
}

impl Linearization {
    /// `|F|^2 - |F + J dx|^2`.
    fn predicted_decrease(&self, dx: &[f64]) -> f64 {
        let mut before = 0.0;
        let mut after = 0.0;
        for (fi, row) in self.f.iter().zip(&self.rows) {
            let mut r = *fi;
            for (c, v) in row.cols.iter().zip(&row.vals) {
                r += v * dx.get(*c).copied().unwrap_or(0.0);
            }
            before += fi * fi;
            after += r * r;
        }
        before - after
    }
}

impl Linearization {
    /// Whether `J^T F` vanishes relative to `|J|_F |F|` (a least-squares
    /// stationary point).
    fn stationary(&self, n: usize) -> bool {
        let mut g = vec![0.0; n];
        let mut jf = 0.0;
        for (fi, row) in self.f.iter().zip(&self.rows) {
            for (&c, v) in row.cols.iter().zip(&row.vals) {
                if let Some(slot) = g.get_mut(c) {
                    *slot += v * fi;
                }
            }
            jf += row.norm2();
        }
        let f2: f64 = self.f.iter().map(|v| v * v).sum();
        let g2: f64 = g.iter().map(|v| v * v).sum();
        g2 <= STATIONARY_GRADIENT * STATIONARY_GRADIENT * jf * f2
    }
}

/// Relative gradient `|J^T F| / (|J|_F |F|)` below which the sparse step
/// treats an unsatisfied system as a least-squares stationary point.
const STATIONARY_GRADIENT: f64 = 1e-9;

impl Component<'_> {
    fn linearize(&self, x: &[f64]) -> Option<Linearization> {
        let mut raw = Vec::new();
        for &gi in self.groups {
            let group: &Group = self.sys.groups.get(gi)?;
            let start = raw.len();
            if !self.sys.eval_group(group, x, &mut raw) {
                return None;
            }
            apply_shift(raw.get_mut(start..)?, self.shift.get(gi));
        }
        let mut f = Vec::with_capacity(raw.len());
        let mut rows = Vec::with_capacity(raw.len());
        for row in &raw {
            f.push(row.value);
            let pairs = row
                .vars
                .iter()
                .zip(&row.grad)
                .filter_map(|(var, g)| self.vars.binary_search(var).ok().map(|j| (j, *g)))
                .collect();
            rows.push(SparseRow::from_pairs(pairs));
        }
        Some(Linearization { f, rows })
    }

    fn step(
        &self,
        lin: &Linearization,
        lambda: f64,
        factor: &mut Option<Kkt>,
        ops: &mut u64,
    ) -> Vec<f64> {
        let n = self.vars.len();
        match self.sparse() {
            true => {
                let again = factor
                    .as_ref()
                    .and_then(|f| f.again(&lin.rows, lambda, &[]));
                let factor = factor.insert(match again {
                    Some(again) => again,
                    None => Kkt::new(&lin.rows, n, lambda, SPARSE_DROP_TOLERANCE, &[]),
                });
                let mut x = vec![0.0; n];
                x.extend(lin.f.iter().map(|v| -v));
                factor.solve(&mut x);
                *ops += factor.ops;
                x.truncate(n);
                x
            }
            false => {
                let m = lin.f.len();
                let mut b: Vec<f64> = lin.f.iter().map(|v| -v).collect();
                let mut cols = vec![vec![0.0; m]; n];
                for (i, row) in lin.rows.iter().enumerate() {
                    for (&c, v) in row.cols.iter().zip(&row.vals) {
                        if let Some(entry) = cols.get_mut(c).and_then(|col| col.get_mut(i)) {
                            *entry = *v;
                        }
                    }
                }
                if lambda > 0.0 {
                    let sl = lambda.sqrt();
                    for (j, col) in cols.iter_mut().enumerate() {
                        col.resize(m + n, 0.0);
                        if let Some(entry) = col.get_mut(m + j) {
                            *entry = sl;
                        }
                    }
                    b.resize(m + n, 0.0);
                }
                let (dz, _, spent) = min_norm_lstsq_counted(&cols, &b);
                *ops += spent;
                dz
            }
        }
    }

    fn sparse(&self) -> bool {
        self.vars.len() > STEP_DENSE_LIMIT
    }

    /// Runs LM in place on `x`; returns the result, steps used, and ops.
    fn run(
        &self,
        x: &mut [f64],
        max_iterations: usize,
        factor: &mut Option<Kkt>,
    ) -> (Result<(), StallCause>, usize, u64) {
        let Some(mut lin) = self.linearize(x) else {
            return (Err(StallCause::NonFinite), 0, 0);
        };
        let mut ops = 0;
        let mut cost: f64 = lin.f.iter().map(|v| v * v).sum();
        let mut lambda = 0.0;
        let mut col_norms = vec![0.0; self.vars.len()];
        for row in &lin.rows {
            for (&c, v) in row.cols.iter().zip(&row.vals) {
                if let Some(slot) = col_norms.get_mut(c) {
                    *slot += v * v;
                }
            }
        }
        let max_col = col_norms.iter().copied().fold(0.0_f64, f64::max);
        let lambda0 = 1e-3 * max_col;
        let lambda_max = lambda0 * 1e8;
        let mut used = 0;
        loop {
            if lin.f.iter().all(|v| v.abs() <= self.tol) {
                return (Ok(()), used, ops);
            }
            if lambda0 <= 0.0 {
                return (Err(StallCause::NoDescent), used, ops);
            }
            if used >= max_iterations {
                return (Err(StallCause::IterationLimit), used, ops);
            }
            used += 1;
            let dx = self.step(&lin, lambda, factor, &mut ops);
            if lambda == 0.0 && lin.predicted_decrease(&dx) <= STATIONARY_DECREASE * cost {
                // Gauss-Newton predicts no progress with the residual above
                // tolerance. The dense step is a least-squares step, so this
                // is a least-squares minimum of an unsatisfiable system; the
                // sparse step ignores dropped (dependent) rows, so it only
                // stops at a stationary point and otherwise damps.
                if !self.sparse() || lin.stationary(self.vars.len()) {
                    return (Err(StallCause::NoDescent), used, ops);
                }
                lambda = lambda0;
                continue;
            }
            let mut before = Vec::with_capacity(self.vars.len());
            for (&var, d) in self.vars.iter().zip(&dx) {
                if let Some(slot) = x.get_mut(var) {
                    before.push(*slot);
                    *slot += d;
                }
            }
            let accepted = self.linearize(x).and_then(|next| {
                let next_cost: f64 = next.f.iter().map(|v| v * v).sum();
                (next_cost < cost).then_some((next, next_cost))
            });
            match accepted {
                Some((next, next_cost)) => {
                    lin = next;
                    cost = next_cost;
                    lambda = if lambda <= lambda0 { 0.0 } else { lambda * 0.1 };
                }
                None => {
                    for (&var, old) in self.vars.iter().zip(before) {
                        if let Some(slot) = x.get_mut(var) {
                            *slot = old;
                        }
                    }
                    lambda = if lambda == 0.0 {
                        lambda0
                    } else {
                        lambda * 10.0
                    };
                    if lambda > lambda_max {
                        return (Err(StallCause::NoDescent), used, ops);
                    }
                }
            }
        }
    }
}
