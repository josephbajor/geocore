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
//! Independent parts of the sketch go through the procedure one by one. The
//! final analysis of step 4 decides at relative tolerance
//! [`crate::RANK_TOLERANCE`] whatever the size: up to 48 unknowns by one
//! orthonormal basis of the rows, above by orthogonal elimination over
//! nested clusters (dense blocks of the unknowns that meet when one is
//! eliminated), which measures the same distances without squaring them. A
//! point or radius is fixed when the null-space projector's diagonal there
//! is at most `RANK_TOLERANCE^2`. Only where one curve ties hundreds of
//! unknowns into every cluster (splines of many points with many
//! constraints) does the squared-distance analysis below remain
//! ([`SPARSE_RANK_TOLERANCE`], [`SPARSE_FREEDOM_TOLERANCE`]). The search
//! for candidates in step 2 may use it too, since it is loose on purpose:
//! a row is dependent when its squared distance from the others, a pivot
//! of the saddle matrix `[I J^T; J 0]`, is at most the squared tolerance
//! times its squared norm.
//!
//! Before anything is set aside, the solve is repeated from a slightly
//! displaced start, so that a satisfiable sketch drawn exactly on a singular
//! configuration is not called contradictory. A conflict's circuit is then
//! reduced to constraints none of which can be left out: without any one of
//! them the others solve.
//!
//! One-sided hinge rows (point on an arc span or segment) that are inactive
//! constrain nothing and are skipped.

use std::collections::BTreeMap;

use crate::clusters::{Clusters, Relation};
use crate::id::{
    ArcId, CircleId, ConstraintId, EllipseId, EllipticArcId, LineId, PointId, SplineId,
};
use crate::kkt::{Inverse, Kkt, SparseRow};
use crate::linalg::{RANK_TOLERANCE, TrackedBasis};
use crate::lm::{DENSE_LIMIT, GroupRanges, Mode, Solver, components, eval_active, nudged};
use crate::parts::split;
use crate::solve::{SolveOptions, SolveStatus};
use crate::system::{Owner, Row, System};

/// Relative row-residual tolerance of the large-component rank test.
pub const SPARSE_RANK_TOLERANCE: f64 = 1e-5;

/// Relative row-residual tolerance of the conflict-candidate rank test at
/// a (possibly only approximately reached) least-squares point. Loose on
/// purpose: a wrong candidate is re-admitted by step 3.
pub const CONFLICT_RANK_TOLERANCE: f64 = 1e-3;

/// Smallest projector eigenvalue counted as a freedom in large components.
pub const SPARSE_FREEDOM_TOLERANCE: f64 = 1e-8;

/// Components with more unknowns than this get their final analysis from
/// nested clusters instead of one dense basis (same tolerance and verdicts).
const CLUSTER_FROM: usize = 48;

/// Multiply-adds up to which a component without small clusters still gets
/// a dense basis.
const DENSE_WORK: u64 = 2_000_000_000;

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
    /// An ellipse (center, vertex, and second semi-axis).
    Ellipse(EllipseId),
    /// An elliptical arc (its ellipse and both ends).
    EllipticArc(EllipticArcId),
    /// A spline (its points and handles).
    Spline(SplineId),
}

/// Remaining first-order freedom of one under-constrained entity.
#[derive(Debug, Clone, PartialEq)]
pub struct EntityFreedom {
    /// The entity.
    pub entity: SketchEntity,
    /// Independent first-order motions of the entity's unknowns (the rank
    /// of the null-space projector restricted to them). For a spline of more
    /// than 12 points, the sum over its points (an upper bound).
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
    /// Elliptical arcs whose implicit point-on-ellipse equations are in it.
    pub elliptic_arcs: Vec<EllipticArcId>,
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
    /// The same for each ellipse's second semi-axis, in ellipse id order.
    pub ellipses: Vec<(EllipseId, PointFreedom)>,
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
#[derive(Debug, Clone)]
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
    /// Holds `I - J^+ J` (read off the inverse of the saddle matrix).
    Sparse(Box<Inverse>),
    /// Holds factors of `I - J^+ J`.
    Clusters(Box<Clusters>),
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
            Some((Projector::Sparse(null), _)) => {
                (if lv == lw { 1.0 } else { 0.0 }) - null.get(*lv, *lw)
            }
            Some((Projector::Clusters(null), _)) => {
                (if lv == lw { 1.0 } else { 0.0 }) - null.null(*lv, *lw)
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

fn comp_rows(
    all: &[(usize, Row)],
    ranges: &GroupRanges,
    groups: &[usize],
    vars: &[usize],
) -> CompRows {
    let mut out = CompRows {
        groups: Vec::new(),
        f: Vec::new(),
        rows: Vec::new(),
    };
    let rows = groups
        .iter()
        .flat_map(|&gi| all.get(ranges.of(gi)).unwrap_or(&[]));
    for (gi, row) in rows {
        let pairs: Vec<(usize, f64)> = row
            .vars
            .iter()
            .zip(&row.grad)
            .filter_map(|(v, g)| vars.binary_search(v).ok().map(|j| (j, *g)))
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
    couplings: &[Vec<usize>],
    rank_tol: f64,
    out: &mut Vec<DependentRow>,
) -> (usize, Projector) {
    let mut pairs = Vec::new();
    for set in couplings {
        for (k, &a) in set.iter().enumerate() {
            let later = set.iter().skip(k + 1).filter(|&&b| b != a);
            pairs.extend(later.map(|&b| (a, b, 0.0)));
        }
    }
    let mut factor = Kkt::new(&cr.rows, n, 0.0, rank_tol * rank_tol, &pairs);
    let norms: Vec<f64> = cr.rows.iter().map(|r| r.norm2().sqrt()).collect();
    let mut relations = Vec::new();
    for (k, row) in cr.rows.iter().enumerate() {
        if !factor.dropped(k) {
            continue;
        }
        // K [u; c] = [a_k; 0]: a_k = B^T c + u with B u = 0.
        let mut x = vec![0.0; n + cr.rows.len()];
        for (&c, &v) in row.cols.iter().zip(&row.vals) {
            if let Some(slot) = x.get_mut(c) {
                *slot = v;
            }
        }
        factor.solve(&mut x);
        let limit = rank_tol * norms.get(k).copied().unwrap_or(0.0);
        let mut relation: Relation = x
            .iter()
            .skip(n)
            .enumerate()
            .filter(|(s, c)| c.abs() * norms.get(*s).copied().unwrap_or(0.0) > limit)
            .map(|(s, c)| (s, -c))
            .collect();
        relation.insert(k, 1.0);
        relations.push(relation);
    }
    let rank = cr.rows.len() - relations.len();
    blame(cr, relations, &norms, rank_tol, out);
    (rank, Projector::Sparse(Box::new(factor.inverse())))
}

/// Turns relations into dependent rows, each the last of its relation.
fn blame(
    cr: &CompRows,
    relations: Vec<Relation>,
    norms: &[f64],
    rank_tol: f64,
    out: &mut Vec<DependentRow>,
) {
    for (k, relation) in canonical_relations(relations) {
        let coefficients: Vec<(usize, f64)> = relation
            .into_iter()
            .filter(|(s, _)| *s != k)
            .map(|(s, c)| (s, -c))
            .collect();
        out.extend(dependent_row(cr, k, &coefficients, norms, rank_tol));
    }
}

/// How the final rank analysis of a component is done.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Method {
    /// One orthogonal basis of the whole row space (the tests' reference).
    #[cfg_attr(not(test), allow(dead_code))]
    Dense,
    /// Orthogonal elimination over nested clusters.
    Clusters,
    /// By size ([`CLUSTER_FROM`]).
    Best,
}

/// Final analysis at [`RANK_TOLERANCE`]; its freedom threshold comes last.
fn analyse_final(
    cr: &CompRows,
    n: usize,
    couplings: &[Vec<usize>],
    method: Method,
    out: &mut Vec<DependentRow>,
) -> (usize, Projector, f64) {
    let exact = RANK_TOLERANCE * RANK_TOLERANCE;
    if method == Method::Clusters || (method == Method::Best && n > CLUSTER_FROM) {
        if let Some(mut clusters) = Clusters::new(&cr.rows, n, couplings) {
            let norms: Vec<f64> = cr.rows.iter().map(|r| r.norm2().sqrt()).collect();
            let relations = std::mem::take(&mut clusters.relations);
            blame(cr, relations, &norms, RANK_TOLERANCE, out);
            return (
                clusters.rank,
                Projector::Clusters(Box::new(clusters)),
                exact,
            );
        }
        // One curve ties everything together (a spline of many points).
        let m = cr.rows.len() as u64;
        if m * m * n as u64 > DENSE_WORK {
            let (rank, p) = analyse_sparse(cr, n, couplings, SPARSE_RANK_TOLERANCE, out);
            return (rank, p, SPARSE_FREEDOM_TOLERANCE);
        }
    }
    let (rank, p) = analyse_dense(cr, n, RANK_TOLERANCE, out);
    (rank, p, exact)
}

/// Relative size below which an entry of a combined relation is rounding.
const RELATION_NOISE: f64 = 1e-9;

/// `target -= k * other`, dropping entries that cancel.
fn subtract(target: &mut Relation, k: f64, other: &Relation) {
    for (&s, &c) in other {
        let before = target.get(&s).copied().unwrap_or(0.0);
        let after = before - k * c;
        if after.abs() <= RELATION_NOISE * (before.abs() + (k * c).abs()) {
            target.remove(&s);
        } else {
            target.insert(s, after);
        }
    }
}

/// Re-expresses the row relations found in elimination order in canonical
/// order: the result blames exactly the rows an incremental basis fed in
/// row order would reject (the last row of each relation, all distinct),
/// each written through accepted rows only with its own coefficient 1.
fn canonical_relations(relations: Vec<Relation>) -> Vec<(usize, Relation)> {
    let last = |r: &Relation| r.last_key_value().map(|(&k, &c)| (k, c));
    let mut pending: BTreeMap<usize, Vec<Relation>> = BTreeMap::new();
    for r in relations {
        if let Some((k, _)) = last(&r) {
            pending.entry(k).or_default().push(r);
        }
    }
    let mut reduced: Vec<(usize, Relation)> = Vec::new();
    while let Some((k, mut group)) = pending.pop_last() {
        let coefficient = |r: &Relation| r.get(&k).copied().unwrap_or(0.0);
        let mut best = 0;
        for (i, r) in group.iter().enumerate() {
            if group
                .get(best)
                .is_some_and(|b| coefficient(r).abs() > coefficient(b).abs())
            {
                best = i;
            }
        }
        let mut pivot = group.swap_remove(best);
        let scale = coefficient(&pivot);
        for c in pivot.values_mut() {
            *c /= scale;
        }
        for mut r in group {
            let c = coefficient(&r);
            subtract(&mut r, c, &pivot);
            r.remove(&k);
            if let Some((k, _)) = last(&r) {
                pending.entry(k).or_default().push(r);
            }
        }
        reduced.push((k, pivot));
    }
    // Back substitution, smallest blamed row first.
    reduced.reverse();
    let mut done: BTreeMap<usize, Relation> = BTreeMap::new();
    for (k, mut r) in reduced {
        let blamed: Vec<(usize, f64)> = r
            .iter()
            .filter(|(s, _)| done.contains_key(s))
            .map(|(&s, &c)| (s, c))
            .collect();
        for (s, c) in blamed {
            if let Some(other) = done.get(&s) {
                subtract(&mut r, c, other);
                r.remove(&s);
            }
        }
        done.insert(k, r);
    }
    done.into_iter().collect()
}

/// Rank analysis of the active groups at `x`.
/// `relaxed` analyses a least-squares point for conflict candidates with
/// [`CONFLICT_RANK_TOLERANCE`].
fn analyse(sys: &System, active: &[bool], x: &[f64], relaxed: bool, method: Method) -> Analysis {
    let all = eval_active(sys, active, x).unwrap_or_default();
    let ranges = GroupRanges::new(&all, sys.groups.len());
    let mut analysis = Analysis {
        rank: 0,
        dependents: Vec::new(),
        local: vec![None; sys.x0.len()],
        projectors: Vec::new(),
    };
    let parts = components(sys, active, &all);
    for (comp, (_, vars)) in parts.iter().enumerate() {
        for (j, &v) in vars.iter().enumerate() {
            if let Some(slot) = analysis.local.get_mut(v) {
                *slot = Some((comp, j));
            }
        }
    }
    let mut couplings: Vec<Vec<Vec<usize>>> = vec![Vec::new(); parts.len()];
    for (_, vars) in sys.entities.iter().filter(|e| e.1.len() <= BLOCK_LIMIT) {
        let mut here: Vec<(usize, usize)> = vars
            .iter()
            .filter_map(|&v| analysis.local.get(v).copied().flatten())
            .collect();
        here.sort_unstable();
        for part in here.chunk_by(|a, b| a.0 == b.0) {
            if let Some(list) = part.first().and_then(|p| couplings.get_mut(p.0)) {
                list.push(part.iter().map(|p| p.1).collect());
            }
        }
    }
    for ((groups, vars), couplings) in parts.iter().zip(&couplings) {
        let cr = comp_rows(&all, &ranges, groups, vars);
        let (n, found) = (vars.len(), &mut analysis.dependents);
        let (rank, projector, threshold) = if !relaxed {
            analyse_final(&cr, n, couplings, method, found)
        } else if n <= DENSE_LIMIT {
            let (r, p) = analyse_dense(&cr, n, CONFLICT_RANK_TOLERANCE, found);
            (r, p, RANK_TOLERANCE * RANK_TOLERANCE)
        } else {
            let (r, p) = analyse_sparse(&cr, n, couplings, CONFLICT_RANK_TOLERANCE, found);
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
    let mut elliptic_arcs = Vec::new();
    for &g in &d.circuit {
        match sys.groups.get(g).map(|g| g.owner) {
            Some(Owner::Constraint(id)) => with.push(id),
            Some(Owner::Arc(id)) => arcs.push(id),
            Some(Owner::EllipticArc(id)) => elliptic_arcs.push(id),
            None => {}
        }
    }
    Some(Dependency {
        constraint,
        with,
        arcs,
        elliptic_arcs,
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

/// What the procedure found out about one part.
struct Verdict {
    active: Vec<bool>,
    /// Where the accepted equations were analysed.
    x: Vec<f64>,
    solved: bool,
    conflicts: Vec<DependentRow>,
}

/// Steps 1 to 3 of the procedure for one part.
fn examine(sys: &System, x: &[f64], opts: &SolveOptions) -> Verdict {
    let tol = opts.residual_tolerance * sys.scale;
    let mut active = vec![true; sys.groups.len()];
    let mut solver = Solver::new(sys, opts);
    let mut solve = |active: &[bool], from: &[f64]| {
        let out = solver.solve(active, from, &[], Mode::Every);
        (out.status == SolveStatus::Solved, out.x)
    };
    let (mut solved, mut running) = solve(&active, x);
    // Set-aside groups with the circuit found when they were set aside.
    let mut aside: Vec<DependentRow> = Vec::new();
    while !solved {
        let found = analyse(sys, &active, &running, true, Method::Best).dependents;
        let candidates: Vec<DependentRow> = per_group(found)
            .into_iter()
            .filter(|d| is_conflict(d, tol) && is_constraint(sys, d.group))
            .collect();
        if candidates.is_empty() {
            break;
        }
        if aside.is_empty() {
            // The equations may only look contradictory because the start is
            // singular (three points of a triangle in a line).
            let (ok, at) = solve(&active, &nudged(sys, x));
            if ok {
                (solved, running) = (true, at);
                break;
            }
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
    for mut d in aside {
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
        shrink(sys, x, opts, &mut d);
        conflicts.push(d);
    }
    Verdict {
        active,
        x: running,
        solved,
        conflicts,
    }
}

fn is_constraint(sys: &System, group: usize) -> bool {
    let owner = sys.groups.get(group).map(|g| g.owner);
    matches!(owner, Some(Owner::Constraint(_)))
}

/// Largest circuit whose members are checked one by one.
const MAX_SHRINK: usize = 48;

/// Removes from a conflicting circuit every constraint without which the
/// rest still cannot be solved. The circuit was found to first order; a
/// contradiction of several percent can carry members that only bend it.
fn shrink(sys: &System, x: &[f64], opts: &SolveOptions, d: &mut DependentRow) {
    if d.circuit.len() > MAX_SHRINK {
        return;
    }
    let holds = |skip: Option<usize>, circuit: &[usize]| {
        let mut active = vec![false; sys.groups.len()];
        for &g in circuit.iter().chain([&d.group]) {
            if let Some(slot) = active.get_mut(g) {
                *slot = Some(g) != skip;
            }
        }
        [x.to_vec(), nudged(sys, x)].iter().any(|from| {
            let out = Solver::new(sys, opts).solve(&active, from, &[], Mode::Solve);
            out.status == SolveStatus::Solved
        })
    };
    let mut circuit = d.circuit.clone();
    if holds(None, &circuit) {
        return;
    }
    for g in d.circuit.clone() {
        if is_constraint(sys, g) && !holds(Some(g), &circuit) {
            circuit.retain(|&c| c != g);
        }
    }
    d.circuit = circuit;
}

/// Runs the diagnostic procedure at configuration `x`.
pub(crate) fn diagnose_system(sys: &System, x: &[f64], opts: &SolveOptions) -> Diagnostics {
    diagnose_with(sys, x, opts, Method::Best)
}

/// [`diagnose_system`] with a given final rank analysis.
pub(crate) fn diagnose_with(
    sys: &System,
    x: &[f64],
    opts: &SolveOptions,
    method: Method,
) -> Diagnostics {
    let inner = SolveOptions {
        diagnose: false,
        continuation: false,
        ..*opts
    };
    let tol = opts.residual_tolerance * sys.scale;
    let mut active = vec![true; sys.groups.len()];
    let mut at = x.to_vec();
    let mut solved = true;
    let mut conflicts: Vec<DependentRow> = Vec::new();
    let mut analysis = Analysis {
        rank: 0,
        dependents: Vec::new(),
        local: vec![None; sys.x0.len()],
        projectors: Vec::new(),
    };
    for part in split(sys) {
        let global = |g: usize| part.groups.get(g).copied().unwrap_or(usize::MAX);
        let restore = |mut d: DependentRow| {
            d.group = global(d.group);
            d.circuit = d.circuit.into_iter().map(global).collect();
            d
        };
        let verdict = examine(&part.sys, &part.gather(x), &inner);
        solved &= verdict.solved;
        part.scatter(&verdict.x, &mut at);
        for (&g, &a) in part.groups.iter().zip(&verdict.active) {
            if let Some(slot) = active.get_mut(g) {
                *slot = a;
            }
        }
        conflicts.extend(verdict.conflicts.into_iter().map(restore));
        let found = analyse(&part.sys, &verdict.active, &verdict.x, false, method);
        let base = analysis.projectors.len();
        for (&v, place) in part.vars.iter().zip(&found.local) {
            if let (Some(slot), Some((c, l))) = (analysis.local.get_mut(v), place) {
                *slot = Some((base + c, *l));
            }
        }
        analysis.rank += found.rank;
        analysis.projectors.extend(found.projectors);
        let found = found.dependents.into_iter().map(restore);
        analysis.dependents.extend(found);
    }
    conflicts.sort_by_key(|d| d.group);
    analysis.dependents.sort_by_key(|d| d.group);
    let conflict_sets = conflicts
        .iter()
        .filter_map(|d| dependency(sys, d))
        .collect();
    finish(sys, &active, &at, &analysis, conflict_sets, solved, tol)
}

fn finish(
    sys: &System,
    active: &[bool],
    x: &[f64],
    analysis: &Analysis,
    conflict_sets: Vec<Dependency>,
    solved: bool,
    tol: f64,
) -> Diagnostics {
    let n = sys.x0.len();
    let redundancy_sets: Vec<Dependency> = per_group(analysis.dependents.clone())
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
    let base = base + sys.circles.len();
    let ellipses = sys
        .ellipses
        .iter()
        .enumerate()
        .map(|(k, &id)| (id, freedom(fixed_var(base + k))))
        .collect();
    let entities = sys
        .entities
        .iter()
        .filter_map(|(entity, vars)| entity_freedom(analysis, *entity, vars))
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
        ellipses,
        conflict_sets,
        redundancy_sets,
        unsatisfied,
        entities,
    }
}

/// Entities with more unknowns are not analysed as one block (cubic cost):
/// their freedom is summed over their points.
const BLOCK_LIMIT: usize = 24;

fn entity_freedom(a: &Analysis, entity: SketchEntity, vars: &[usize]) -> Option<EntityFreedom> {
    let k = vars.len();
    if k > BLOCK_LIMIT {
        let dof = vars
            .chunks(2)
            .filter_map(|p| entity_freedom(a, entity, p))
            .map(|f| f.dof)
            .sum();
        return (dof > 0).then_some(EntityFreedom {
            entity,
            dof,
            directions: Vec::new(),
        });
    }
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
