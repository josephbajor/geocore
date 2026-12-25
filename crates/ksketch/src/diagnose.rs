//! Degree-of-freedom, redundancy, and conflict diagnostics.
//!
//! # Procedure (deterministic)
//!
//! Equation groups are taken in canonical order: implicit arc groups (arc id
//! order), then constraints (id order). Rows are analysed per connected
//! component (the Jacobian is block diagonal over components).
//!
//! 1. All groups are solved from the evaluation point (no continuation);
//!    the last iterate `x*` is kept even when the solve fails. For an
//!    unsatisfiable system it is a least-squares stationary point, where
//!    `J^T F = 0`, so `F` lies in the left null space of `J`.
//! 2. *Rank analysis at `x*`*: rows are fed in canonical order into an
//!    incremental row basis. A row that does not raise the rank is
//!    expressed through the earlier kept rows, `a = sum c_s a_s`; its
//!    *circuit* (the row and the rows with non-negligible `c_s`) is a
//!    minimal linearly dependent set, and `delta = F_a - sum c_s F_s` its
//!    first-order inconsistency. Candidates are sought with the loose
//!    [`CONFLICT_RANK_TOLERANCE`] (the least-squares point is only
//!    approximately reached); circuit members are rows whose term
//!    `|c_s| |a_s|` exceeds the rank tolerance in use times `|a|`. A
//!    dependent group with
//!    `|delta| > tol (1 + sum |c_s|)` is a *conflict candidate*; with small
//!    `delta` it is *redundant* (consistent and implied).
//! 3. If the solve failed, the candidates are set aside, the rest is
//!    re-solved from `x*`, and steps 2-3 repeat until the rest solves or no
//!    candidate remains (each round removes at least one group). Every
//!    set-aside group is then offered back, in canonical order: it is
//!    re-admitted if the system including it solves from the current
//!    solution (it was implied or merely crowded by a true conflict).
//!    Groups still set aside are **conflicting**; each is reported with the
//!    circuit found when it was set aside (a minimal conflicting set at
//!    first order). No prefix-monotonicity assumption is involved, and a
//!    verdict needs a rank certificate, not only a failed solve: an
//!    unsatisfied constraint without one is reported in
//!    [`Diagnostics::unsatisfied`].
//! 4. A final rank analysis of the remaining groups at the final
//!    configuration gives the rank, `dof = unknowns - rank`, the redundant
//!    constraints with their circuits, and per-entity freedom: the rank of
//!    the projector onto the Jacobian's null space restricted to the
//!    entity's unknowns ([`EntityFreedom`]).
//!
//! Components with at most `200` unknowns use a modified Gram-Schmidt basis
//! (relative tolerance [`crate::RANK_TOLERANCE`]; a point or radius is
//! fixed when the null-space projector's diagonal there is at most
//! `RANK_TOLERANCE^2`). Larger components use the envelope `L D L^T`
//! factorization of the row Gram matrix in canonical order (a row is
//! dependent when its pivot is at most [`SPARSE_RANK_TOLERANCE`]`^2` times
//! its squared norm) and its selected inverse for the projector blocks
//! (freedom threshold [`SPARSE_FREEDOM_TOLERANCE`]); the Gram form squares
//! the condition number, hence the looser tolerances.
//!
//! One-sided hinge rows (point on an arc span or segment) that are inactive
//! constrain nothing and are skipped.

use crate::id::{ArcId, CircleId, ConstraintId, LineId, PointId};
use crate::linalg::{RANK_TOLERANCE, TrackedBasis};
use crate::lm::{DENSE_LIMIT, components, eval_active, solve_system};
use crate::solve::{SolveOptions, SolveStatus};
use crate::sparse::{GramFactor, SelectedInverse, SparseRow, adjacency};
use crate::system::{Owner, Row, System};

/// Relative row-residual tolerance of the large-component rank test.
pub const SPARSE_RANK_TOLERANCE: f64 = 1e-5;

/// Relative row-residual tolerance of the conflict-candidate rank test at
/// a (possibly only approximately reached) least-squares point. Loose on
/// purpose: a wrong candidate is re-admitted by step 3.
pub const CONFLICT_RANK_TOLERANCE: f64 = 1e-3;

/// Smallest projector eigenvalue counted as a freedom in large components.
pub const SPARSE_FREEDOM_TOLERANCE: f64 = 1e-8;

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

/// A sketch entity.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum SketchEntity {
    /// A point (unknowns `x, y`).
    Point(PointId),
    /// A line (its two endpoints' coordinates).
    Line(LineId),
    /// A circle (center coordinates and radius).
    Circle(CircleId),
    /// An arc (center, start, and end coordinates).
    Arc(ArcId),
}

/// Remaining first-order freedom of one under-constrained entity.
#[derive(Debug, Clone, PartialEq)]
pub struct EntityFreedom {
    /// The entity.
    pub entity: SketchEntity,
    /// Independent first-order motions of the entity's unknowns (the rank
    /// of the null-space projector restricted to them).
    pub dof: usize,
    /// For a point: an orthonormal basis (unit `[dx, dy]` vectors) of its
    /// admissible first-order motions, `dof` long; empty for other kinds.
    /// Each vector's first non-zero component is positive.
    pub directions: Vec<[f64; 2]>,
}

/// A constraint that depends linearly on earlier equations, with the
/// minimal dependent set (circuit) it closes.
#[derive(Debug, Clone, PartialEq)]
pub struct Dependency {
    /// The dependent constraint (the last of its circuit in canonical
    /// order).
    pub constraint: ConstraintId,
    /// Other constraints of the circuit, in id order.
    pub with: Vec<ConstraintId>,
    /// Arcs whose implicit equal-radius equation is in the circuit.
    pub arcs: Vec<ArcId>,
    /// First-order inconsistency `|delta|` (length units; zero for an
    /// exactly consistent redundancy).
    pub inconsistency: f64,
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
    /// Constraints certified inconsistent with the others (id order).
    pub conflicting: Vec<ConstraintId>,
    /// Per-point freedom in point id order.
    pub points: Vec<(PointId, PointFreedom)>,
    /// Per-circle radius freedom in circle id order: [`PointFreedom::Fixed`]
    /// when the radius unknown is determined to first order.
    pub circles: Vec<(CircleId, PointFreedom)>,
    /// Circuit of each conflicting constraint (same order as
    /// [`Self::conflicting`]).
    pub conflict_sets: Vec<Dependency>,
    /// Circuit of each redundant constraint (same order as
    /// [`Self::redundant`]).
    pub redundancy_sets: Vec<Dependency>,
    /// Constraints left unsatisfied without a rank certificate of conflict
    /// (the solver stalled; id order). Empty whenever the remaining
    /// constraints solved.
    pub unsatisfied: Vec<ConstraintId>,
    /// Entities with remaining freedom (`dof > 0`): points, lines, circles,
    /// arcs, each in id order.
    pub entities: Vec<EntityFreedom>,
}

/// One analysed dependent row.
struct DependentRow {
    group: usize,
    /// Groups of the circuit's other rows (sorted, deduplicated): those
    /// whose term `|c_s| |a_s|` exceeds the rank tolerance times `|a|`.
    circuit: Vec<usize>,
    delta: f64,
    coefficient_sum: f64,
}

/// Projector `J^+ J` of one component.
enum Projector {
    Dense {
        basis: Vec<Vec<f64>>,
    },
    Sparse {
        z: SelectedInverse,
        /// Kept rows touching each local var: `(row, value)`.
        by_var: Vec<Vec<(usize, f64)>>,
    },
}

/// Result of one rank analysis.
struct Analysis {
    rank: usize,
    dependents: Vec<DependentRow>,
    /// Component and local index per global var.
    local: Vec<Option<(usize, usize)>>,
    projectors: Vec<(Projector, f64)>,
}

impl Analysis {
    /// `(J^+ J)_{vw}`.
    fn projector(&self, v: usize, w: usize) -> f64 {
        let (Some(Some((cv, lv))), Some(Some((cw, lw)))) = (self.local.get(v), self.local.get(w))
        else {
            return 0.0;
        };
        if cv != cw {
            return 0.0;
        }
        match self.projectors.get(*cv) {
            Some((Projector::Dense { basis }, _)) => basis
                .iter()
                .map(|q| q.get(*lv).copied().unwrap_or(0.0) * q.get(*lw).copied().unwrap_or(0.0))
                .sum(),
            Some((Projector::Sparse { z, by_var }, _)) => {
                let empty = Vec::new();
                let (rv, rw) = (
                    by_var.get(*lv).unwrap_or(&empty),
                    by_var.get(*lw).unwrap_or(&empty),
                );
                let mut acc = 0.0;
                for &(i, a) in rv {
                    for &(j, b) in rw {
                        acc += a * z.get(i, j).unwrap_or(0.0) * b;
                    }
                }
                acc
            }
            None => 0.0,
        }
    }

    /// Freedom threshold of the component owning `v` (dense default).
    fn threshold(&self, v: usize) -> f64 {
        self.local
            .get(v)
            .copied()
            .flatten()
            .and_then(|(c, _)| self.projectors.get(c))
            .map_or(RANK_TOLERANCE * RANK_TOLERANCE, |(_, t)| *t)
    }
}

/// Rows of one component prepared for analysis.
struct CompRows {
    groups: Vec<usize>,
    f: Vec<f64>,
    rows: Vec<SparseRow>,
}

fn comp_rows(all: &[(usize, Row)], groups: &[usize], vars: &[usize]) -> CompRows {
    let mut out = CompRows {
        groups: Vec::new(),
        f: Vec::new(),
        rows: Vec::new(),
    };
    for (gi, row) in all {
        if groups.binary_search(gi).is_err() {
            continue;
        }
        let pairs: Vec<(usize, f64)> = row
            .vars
            .iter()
            .zip(row.grad)
            .take(row.n)
            .filter_map(|(v, g)| vars.binary_search(v).ok().map(|j| (j, g)))
            .collect();
        if row.inequality && pairs.iter().all(|p| p.1 == 0.0) {
            continue; // inactive hinge
        }
        out.groups.push(*gi);
        out.f.push(row.value);
        out.rows.push(SparseRow::from_pairs(pairs));
    }
    out
}

fn dependent_row(
    cr: &CompRows,
    k: usize,
    coefficients: &[(usize, f64)],
    norms: &[f64],
    rank_tol: f64,
) -> Option<DependentRow> {
    let group = *cr.groups.get(k)?;
    let na = norms.get(k).copied().unwrap_or(0.0);
    let mut delta = cr.f.get(k).copied().unwrap_or(0.0);
    let mut circuit = Vec::new();
    let mut sum = 0.0;
    for &(s, c) in coefficients {
        delta -= c * cr.f.get(s).copied().unwrap_or(0.0);
        sum += c.abs();
        if c.abs() * norms.get(s).copied().unwrap_or(0.0) > rank_tol * na
            && let Some(&g) = cr.groups.get(s)
            && g != group
        {
            circuit.push(g);
        }
    }
    circuit.sort_unstable();
    circuit.dedup();
    Some(DependentRow {
        group,
        circuit,
        delta: delta.abs(),
        coefficient_sum: sum,
    })
}

fn analyse_dense(
    cr: &CompRows,
    n: usize,
    rank_tol: f64,
    out: &mut Vec<DependentRow>,
) -> (usize, Projector) {
    let mut basis = TrackedBasis::default();
    let mut accepted: Vec<usize> = Vec::new();
    let norms: Vec<f64> = cr.rows.iter().map(|r| r.norm2().sqrt()).collect();
    for (k, row) in cr.rows.iter().enumerate() {
        let mut dense = vec![0.0; n];
        for (&c, &v) in row.cols.iter().zip(&row.vals) {
            if let Some(slot) = dense.get_mut(c) {
                *slot = v;
            }
        }
        match basis.add(&dense, rank_tol) {
            None => accepted.push(k),
            Some(c) => {
                let coefficients: Vec<(usize, f64)> = accepted.iter().copied().zip(c).collect();
                out.extend(dependent_row(cr, k, &coefficients, &norms, rank_tol));
            }
        }
    }
    let rank = basis.rank();
    (
        rank,
        Projector::Dense {
            basis: basis.vectors().to_vec(),
        },
    )
}

fn analyse_sparse(
    cr: &CompRows,
    n: usize,
    var_keys: &[Vec<usize>],
    rank_tol: f64,
    out: &mut Vec<DependentRow>,
) -> (usize, Projector) {
    // Coupling keys: rows touching one entity are adjacent, so the
    // projector blocks of every entity lie inside the envelope.
    let keys: Vec<Vec<usize>> = cr
        .rows
        .iter()
        .map(|r| {
            let mut k: Vec<usize> = r
                .cols
                .iter()
                .flat_map(|&c| var_keys.get(c).cloned().unwrap_or_default())
                .collect();
            k.sort_unstable();
            k.dedup();
            k
        })
        .collect();
    let adj = adjacency(&cr.rows, Some(&keys));
    let order: Vec<usize> = (0..cr.rows.len()).collect();
    let tol2 = rank_tol * rank_tol;
    let mut factor = GramFactor::new(&cr.rows, order, &adj, 0.0, tol2);
    let norms: Vec<f64> = cr.rows.iter().map(|r| r.norm2().sqrt()).collect();
    let mut rank = 0;
    let mut ops = 0;
    for k in 0..cr.rows.len() {
        if !factor.dropped_at(k) {
            rank += 1;
            continue;
        }
        let Some(row) = cr.rows.get(k) else { continue };
        let mut rhs = vec![0.0; k];
        for &j in adj.get(k).map_or(&[][..], Vec::as_slice) {
            if j < k
                && !factor.dropped_at(j)
                && let (Some(slot), Some(other)) = (rhs.get_mut(j), cr.rows.get(j))
            {
                *slot = row.dot(other, &mut ops);
            }
        }
        let c = factor.solve_prefix(&rhs, k);
        let coefficients: Vec<(usize, f64)> = c
            .iter()
            .enumerate()
            .filter(|(_, v)| **v != 0.0)
            .map(|(s, v)| (s, *v))
            .collect();
        out.extend(dependent_row(cr, k, &coefficients, &norms, rank_tol));
    }
    let z = factor.selected_inverse();
    let mut by_var: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    for (k, row) in cr.rows.iter().enumerate() {
        if factor.dropped_at(k) {
            continue;
        }
        for (&c, &v) in row.cols.iter().zip(&row.vals) {
            if let Some(list) = by_var.get_mut(c) {
                list.push((k, v));
            }
        }
    }
    (rank, Projector::Sparse { z, by_var })
}

/// Entity coupling keys of every global var.
fn var_keys(sys: &System) -> Vec<Vec<usize>> {
    let mut keys = vec![Vec::new(); sys.x0.len()];
    for (k, (_, vars)) in sys.entities.iter().enumerate() {
        for &v in vars {
            if let Some(list) = keys.get_mut(v) {
                list.push(k);
            }
        }
    }
    keys
}

/// Rank analysis of the active groups at `x`.
/// `relaxed` analyses a least-squares point for conflict candidates with
/// [`CONFLICT_RANK_TOLERANCE`].
fn analyse(sys: &System, active: &[bool], x: &[f64], relaxed: bool) -> Analysis {
    let all = eval_active(sys, active, x).unwrap_or_default();
    let keys = var_keys(sys);
    let mut analysis = Analysis {
        rank: 0,
        dependents: Vec::new(),
        local: vec![None; sys.x0.len()],
        projectors: Vec::new(),
    };
    for (groups, vars) in components(sys, active, &all) {
        let comp = analysis.projectors.len();
        for (j, &v) in vars.iter().enumerate() {
            if let Some(slot) = analysis.local.get_mut(v) {
                *slot = Some((comp, j));
            }
        }
        let cr = comp_rows(&all, &groups, &vars);
        let (rank, projector, threshold) = if vars.len() <= DENSE_LIMIT {
            let tol = if relaxed {
                CONFLICT_RANK_TOLERANCE
            } else {
                RANK_TOLERANCE
            };
            let (r, p) = analyse_dense(&cr, vars.len(), tol, &mut analysis.dependents);
            (r, p, RANK_TOLERANCE * RANK_TOLERANCE)
        } else {
            let local_keys: Vec<Vec<usize>> = vars
                .iter()
                .map(|&v| keys.get(v).cloned().unwrap_or_default())
                .collect();
            let tol = if relaxed {
                CONFLICT_RANK_TOLERANCE
            } else {
                SPARSE_RANK_TOLERANCE
            };
            let (r, p) =
                analyse_sparse(&cr, vars.len(), &local_keys, tol, &mut analysis.dependents);
            (r, p, SPARSE_FREEDOM_TOLERANCE)
        };
        analysis.rank += rank;
        analysis.projectors.push((projector, threshold));
    }
    analysis
        .dependents
        .sort_by_key(|d| (d.group, d.circuit.first().copied()));
    analysis
}

fn is_conflict(d: &DependentRow, tol: f64) -> bool {
    d.delta > tol * (1.0 + d.coefficient_sum)
}

fn dependency(sys: &System, d: &DependentRow) -> Option<Dependency> {
    let Owner::Constraint(constraint) = sys.groups.get(d.group)?.owner else {
        return None;
    };
    let mut with = Vec::new();
    let mut arcs = Vec::new();
    for &g in &d.circuit {
        match sys.groups.get(g).map(|g| g.owner) {
            Some(Owner::Constraint(id)) => with.push(id),
            Some(Owner::Arc(id)) => arcs.push(id),
            None => {}
        }
    }
    Some(Dependency {
        constraint,
        with,
        arcs,
        inconsistency: d.delta,
    })
}

/// Merges the dependent rows of each group (a group is dependent when any
/// of its rows is), keeping the largest inconsistency.
fn per_group(rows: Vec<DependentRow>) -> Vec<DependentRow> {
    let mut out: Vec<DependentRow> = Vec::new();
    for d in rows {
        match out.last_mut() {
            Some(last) if last.group == d.group => {
                last.circuit.extend(d.circuit);
                last.circuit.sort_unstable();
                last.circuit.dedup();
                last.delta = last.delta.max(d.delta);
                last.coefficient_sum = last.coefficient_sum.max(d.coefficient_sum);
            }
            _ => out.push(d),
        }
    }
    out
}

/// Runs the diagnostic procedure at configuration `x`.
pub(crate) fn diagnose_system(sys: &System, x: &[f64], opts: &SolveOptions) -> Diagnostics {
    let inner = SolveOptions {
        diagnose: false,
        continuation: false,
        ..*opts
    };
    let tol = opts.residual_tolerance * sys.scale;
    let n = sys.groups.len();
    let mut active = vec![true; n];
    let solve = |active: &[bool], from: &[f64]| {
        let out = solve_system(sys, active, from, None, &inner, &[], true);
        (out.status == SolveStatus::Solved, out.x)
    };
    let (mut solved, mut running) = solve(&active, x);
    // Set-aside groups with the circuit found when they were set aside.
    let mut aside: Vec<DependentRow> = Vec::new();
    while !solved {
        let candidates: Vec<DependentRow> =
            per_group(analyse(sys, &active, &running, true).dependents)
                .into_iter()
                .filter(|d| {
                    is_conflict(d, tol)
                        && matches!(
                            sys.groups.get(d.group).map(|g| g.owner),
                            Some(Owner::Constraint(_))
                        )
                })
                .collect();
        if candidates.is_empty() {
            break;
        }
        for d in candidates {
            if let Some(slot) = active.get_mut(d.group) {
                *slot = false;
            }
            aside.push(d);
        }
        (solved, running) = solve(&active, &running);
    }
    aside.sort_by_key(|d| d.group);
    let mut conflicts = Vec::new();
    for d in aside {
        if solved {
            let mut trial = active.clone();
            if let Some(slot) = trial.get_mut(d.group) {
                *slot = true;
            }
            let (ok, at) = solve(&trial, &running);
            if ok {
                active = trial;
                running = at;
                continue;
            }
        }
        conflicts.extend(dependency(sys, &d));
    }
    finish(sys, &active, &running, conflicts, solved, tol)
}

fn finish(
    sys: &System,
    active: &[bool],
    x: &[f64],
    conflict_sets: Vec<Dependency>,
    solved: bool,
    tol: f64,
) -> Diagnostics {
    let n = sys.x0.len();
    let analysis = analyse(sys, active, x, false);
    let redundancy_sets: Vec<Dependency> = per_group(
        analysis
            .dependents
            .iter()
            .map(|d| DependentRow {
                group: d.group,
                circuit: d.circuit.clone(),
                delta: d.delta,
                coefficient_sum: d.coefficient_sum,
            })
            .collect(),
    )
    .iter()
    .filter_map(|d| dependency(sys, d))
    .collect();
    let mut unsatisfied = Vec::new();
    if !solved {
        let rows = eval_active(sys, active, x).unwrap_or_default();
        for (gi, row) in rows {
            if row.value.abs() > tol
                && let Some(Owner::Constraint(id)) = sys.groups.get(gi).map(|g| g.owner)
                && unsatisfied.last() != Some(&id)
            {
                unsatisfied.push(id);
            }
        }
    }
    let rank = analysis.rank;
    let dof = n.saturating_sub(rank);
    let fixed_var = |v: usize| 1.0 - analysis.projector(v, v) <= analysis.threshold(v);
    let freedom = |fixed: bool| {
        if fixed {
            PointFreedom::Fixed
        } else {
            PointFreedom::Free
        }
    };
    let points = sys
        .points
        .iter()
        .enumerate()
        .map(|(k, &id)| (id, freedom(fixed_var(2 * k) && fixed_var(2 * k + 1))))
        .collect();
    let base = 2 * sys.points.len();
    let circles = sys
        .circles
        .iter()
        .enumerate()
        .map(|(k, &id)| (id, freedom(fixed_var(base + k))))
        .collect();
    let entities = sys
        .entities
        .iter()
        .filter_map(|(entity, vars)| entity_freedom(&analysis, *entity, vars))
        .collect();
    let redundant: Vec<ConstraintId> = redundancy_sets.iter().map(|d| d.constraint).collect();
    let conflicting: Vec<ConstraintId> = conflict_sets.iter().map(|d| d.constraint).collect();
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
        conflict_sets,
        redundancy_sets,
        unsatisfied,
        entities,
    }
}

fn entity_freedom(a: &Analysis, entity: SketchEntity, vars: &[usize]) -> Option<EntityFreedom> {
    let k = vars.len();
    // M = I - (J^+ J) restricted to the entity: the null-space projector.
    let mut m = vec![vec![0.0; k]; k];
    for (i, &v) in vars.iter().enumerate() {
        for (j, &w) in vars.iter().enumerate() {
            let p = a.projector(v, w);
            if let Some(slot) = m.get_mut(i).and_then(|r| r.get_mut(j)) {
                *slot = if i == j { 1.0 - p } else { -p };
            }
        }
    }
    let threshold = vars.iter().map(|&v| a.threshold(v)).fold(0.0_f64, f64::max);
    let (values, vectors) = jacobi_eigen(m);
    let mut free: Vec<(f64, Vec<f64>)> = values
        .into_iter()
        .zip(vectors)
        .filter(|(l, _)| *l > threshold)
        .collect();
    if free.is_empty() {
        return None;
    }
    free.sort_by(|x, y| y.0.total_cmp(&x.0));
    let directions = match entity {
        SketchEntity::Point(_) => free
            .iter()
            .map(|(_, v)| {
                let d = [
                    v.first().copied().unwrap_or(0.0),
                    v.get(1).copied().unwrap_or(0.0),
                ];
                let len = (d[0] * d[0] + d[1] * d[1]).sqrt();
                let flip = if d[0] < 0.0 || (d[0] == 0.0 && d[1] < 0.0) {
                    -1.0
                } else {
                    1.0
                };
                if len > 0.0 {
                    [flip * d[0] / len, flip * d[1] / len]
                } else {
                    [0.0, 0.0]
                }
            })
            .collect(),
        _ => Vec::new(),
    };
    Some(EntityFreedom {
        entity,
        dof: free.len(),
        directions,
    })
}

/// Eigen-decomposition of a small symmetric matrix by cyclic Jacobi
/// rotations (fixed sweep order; `sqrt` only). Returns eigenvalues and the
/// matching unit eigenvectors.
fn jacobi_eigen(mut a: Vec<Vec<f64>>) -> (Vec<f64>, Vec<Vec<f64>>) {
    let k = a.len();
    let mut v: Vec<Vec<f64>> = (0..k)
        .map(|i| (0..k).map(|j| if i == j { 1.0 } else { 0.0 }).collect())
        .collect();
    let at = |a: &[Vec<f64>], i: usize, j: usize| a.get(i).and_then(|r| r.get(j)).copied();
    for _ in 0..64 {
        let mut off = 0.0;
        for i in 0..k {
            for j in (i + 1)..k {
                let x = at(&a, i, j).unwrap_or(0.0);
                off += x * x;
            }
        }
        if off <= 1e-36 {
            break;
        }
        for p in 0..k {
            for q in (p + 1)..k {
                let apq = at(&a, p, q).unwrap_or(0.0);
                if apq == 0.0 {
                    continue;
                }
                let (app, aqq) = (at(&a, p, p).unwrap_or(0.0), at(&a, q, q).unwrap_or(0.0));
                let theta = (aqq - app) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for r in 0..k {
                    let (arp, arq) = (at(&a, r, p).unwrap_or(0.0), at(&a, r, q).unwrap_or(0.0));
                    if let Some(row) = a.get_mut(r) {
                        if let Some(x) = row.get_mut(p) {
                            *x = c * arp - s * arq;
                        }
                        if let Some(x) = row.get_mut(q) {
                            *x = s * arp + c * arq;
                        }
                    }
                }
                for r in 0..k {
                    let (apr, aqr) = (at(&a, p, r).unwrap_or(0.0), at(&a, q, r).unwrap_or(0.0));
                    if let Some(row) = a.get_mut(p)
                        && let Some(x) = row.get_mut(r)
                    {
                        *x = c * apr - s * aqr;
                    }
                    if let Some(row) = a.get_mut(q)
                        && let Some(x) = row.get_mut(r)
                    {
                        *x = s * apr + c * aqr;
                    }
                }
                for row in v.iter_mut() {
                    let (vp, vq) = (
                        row.get(p).copied().unwrap_or(0.0),
                        row.get(q).copied().unwrap_or(0.0),
                    );
                    if let Some(x) = row.get_mut(p) {
                        *x = c * vp - s * vq;
                    }
                    if let Some(x) = row.get_mut(q) {
                        *x = s * vp + c * vq;
                    }
                }
            }
        }
    }
    let values = (0..k).map(|i| at(&a, i, i).unwrap_or(0.0)).collect();
    // Column i of v is the eigenvector of values[i].
    let vectors = (0..k)
        .map(|i| (0..k).map(|r| at(&v, r, i).unwrap_or(0.0)).collect())
        .collect();
    (values, vectors)
}

impl crate::Sketch {
    /// Diagnoses the constraints at the current configuration (see the
    /// module docs for the procedure). Does not modify the sketch.
    pub fn diagnose(&self, opts: &SolveOptions) -> Option<Diagnostics> {
        let sys = System::build(self)?;
        Some(diagnose_system(&sys, &sys.x0, opts))
    }
}
