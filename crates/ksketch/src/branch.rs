//! Which of several solutions a solve is on.
//!
//! Dimensions rarely determine a sketch uniquely: a triangle from three
//! lengths has a mirror image, a tangent circle fits on either side of a
//! line, an arc between two points can be the short or the long way round.
//! The configuration a solve starts from decides. With
//! [`crate::SolveOptions::preserve_branch`] these *witnesses* are read at
//! the start and must still hold at every accepted continuation substep:
//!
//! * **Sides**: the side of its line on which the point of an unsigned
//!   distance, or the center of a tangent circle, arc, or ellipse lies, and
//!   which radius of an internal tangency is larger.
//! * **Sweeps**: no arc's sweep passes through zero or a full turn (from
//!   one substep to the next it changes by less than half a turn).
//! * **Triangles**: the orientation of three points whose mutual distances
//!   are all dimensioned.
//! * **Blocks**, when the start violates dimensions only (an edit): the sign
//!   of the Jacobian determinant of every irreducible block of a fully
//!   constrained component. Along a branch it can change only where the
//!   constraints are singular, that is where two solutions meet, so this
//!   covers every way of flipping (a linkage passing its dead center) short
//!   of two flips within one block at once.
//!
//! A witness that is undecided at the start (within tolerance of zero) is
//! not taken. Components with more equations than unknowns or a point on a
//! spline, and blocks above [`MAX_BLOCK`] unknowns, have no block witness.

use std::collections::BTreeMap;

use kcore::math::atan2;

use crate::TangencyKind;
use crate::id::{ArcId, ConstraintId, EllipticArcId};
use crate::lm::{components, eval_active};
use crate::system::{Eq, L, Owner, P, Rad, Row, System};

/// A discrete choice that a solve would have had to change.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BranchFlip {
    /// The constraint holds only on the other side.
    Side(ConstraintId),
    /// The arc's sweep passes through zero or a full turn.
    Arc(ArcId),
    /// The same for an elliptical arc.
    EllipticArc(EllipticArcId),
    /// The triangle dimensioned by these constraints is mirrored.
    Triangle([ConstraintId; 3]),
    /// These constraints, which determine their geometry together, pass
    /// from one solution to another (constraint id order).
    Block(Vec<ConstraintId>),
}

/// Blocks with more unknowns than this carry no determinant witness.
pub(crate) const MAX_BLOCK: usize = 64;

/// Pivot ratio under which a determinant's sign is undecided.
const DECIDED_PIVOT: f64 = 1e-9;

/// Residual (relative to the sketch scale) up to which a constraint counts
/// as holding at the start of an edit.
const EDIT_TOLERANCE: f64 = 1e-6;

/// Search steps per Jacobian entry before the block analysis gives up.
const MATCHING_BUDGET: usize = 200;

/// Side witnesses tried one by one to explain a failure.
const MAX_REFLECTIONS: usize = 16;

struct Block {
    /// Group and row within the group.
    rows: Vec<(usize, usize)>,
    vars: Vec<usize>,
    sign: i8,
}

/// The witnesses of one start configuration.
pub(crate) struct Witnesses {
    /// Group and sign.
    sides: Vec<(usize, i8)>,
    /// Owner, points (center, start, end), and the ellipse frame if any.
    arcs: Vec<(BranchFlip, [P; 3], Option<crate::system::E>)>,
    triangles: Vec<([ConstraintId; 3], [P; 3], i8)>,
    blocks: Vec<Block>,
    /// Whether the start violates dimensions only.
    pub(crate) edit: bool,
    tol: f64,
}

fn at(x: &[f64], p: P) -> [f64; 2] {
    [p.0, p.0 + 1].map(|i| x.get(i).copied().unwrap_or(f64::NAN))
}

fn sub(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

fn cross(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn dot(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn norm(a: [f64; 2]) -> f64 {
    dot(a, a).sqrt()
}

/// Signed distance of `p` from the carrier of `l`.
fn side(x: &[f64], p: P, l: L) -> f64 {
    let a = at(x, l.a);
    let d = sub(at(x, l.b), a);
    cross(d, sub(at(x, p), a)) / norm(d)
}

/// The quantity whose sign tells the two solutions of an equation apart.
fn choice(eq: &Eq, x: &[f64]) -> Option<f64> {
    let radius = |r: Rad| match r {
        Rad::Var(i) => x.get(i).copied().unwrap_or(f64::NAN),
        Rad::Arc { center, start } => norm(sub(at(x, start), at(x, center))),
    };
    match *eq {
        Eq::DistancePointLine(p, l, v) if v > 0.0 => Some(side(x, p, l)),
        Eq::TangentLineCurve(l, c) | Eq::TangentLineCurveAt(l, _, c) => Some(side(x, c.center, l)),
        Eq::TangentLineEllipse(l, e) => Some(side(x, e.center, l)),
        Eq::TangentCurves(a, b, TangencyKind::Internal) => {
            Some(radius(a.radius) - radius(b.radius))
        }
        _ => None,
    }
}

/// Counter-clockwise sweep in `(0, 2π]`.
fn sweep(x: &[f64], [c, a, b]: [P; 3], frame: Option<crate::system::E>) -> f64 {
    let c = at(x, c);
    let mut u = sub(at(x, a), c);
    let mut v = sub(at(x, b), c);
    if let Some(e) = frame {
        let axis = sub(at(x, e.vertex), c);
        let k = norm(axis) / x.get(e.minor).copied().unwrap_or(f64::NAN);
        [u, v] = [u, v].map(|w| [dot(axis, w), k * cross(axis, w)]);
    }
    let s = atan2(cross(u, v), dot(u, v));
    if s <= 0.0 {
        s + 2.0 * core::f64::consts::PI
    } else {
        s
    }
}

fn sign(v: f64, tol: f64) -> i8 {
    if v > tol {
        1
    } else if v < -tol {
        -1
    } else {
        0
    }
}

fn height(x: &[f64], [a, b, c]: [P; 3]) -> f64 {
    let (a, b, c) = (at(x, a), at(x, b), at(x, c));
    let (d, e) = (sub(b, a), sub(c, a));
    cross(d, e) / norm(d).max(norm(e))
}

impl Witnesses {
    /// The witnesses that can change along a motion that keeps every
    /// constraint: all but the blocks (nothing fully constrained moves).
    pub(crate) fn of_motion(sys: &System, x: &[f64], tol: f64) -> Self {
        Self::collect(sys, x, tol, false)
    }

    pub(crate) fn take(sys: &System, x: &[f64], tol: f64) -> Self {
        Self::collect(sys, x, tol, true)
    }

    fn collect(sys: &System, x: &[f64], tol: f64, with_blocks: bool) -> Self {
        let mut sides = Vec::new();
        for (gi, group) in sys.groups.iter().enumerate() {
            let s = choice(&group.eq, x).map_or(0, |v| sign(v, tol));
            if s != 0 {
                sides.push((gi, s));
            }
        }
        let mut arcs = Vec::new();
        for group in &sys.groups {
            match (group.owner, group.eq) {
                (Owner::Arc(id), Eq::ArcConsistency { center, start, end }) => {
                    arcs.push((BranchFlip::Arc(id), [center, start, end], None));
                }
                (
                    Owner::EllipticArc(id),
                    Eq::EllipticConsistency {
                        ellipse,
                        start,
                        end,
                    },
                ) => arcs.push((
                    BranchFlip::EllipticArc(id),
                    [ellipse.center, start, end],
                    Some(ellipse),
                )),
                _ => {}
            }
        }
        let rows = with_blocks
            .then(|| eval_active(sys, &vec![true; sys.groups.len()], x))
            .flatten();
        let edit = rows.as_ref().is_some_and(|rows| {
            rows.iter().all(|(gi, r)| {
                r.value.abs() <= EDIT_TOLERANCE * sys.scale
                    || sys.groups.get(*gi).is_some_and(|g| g.valued)
            })
        });
        let blocks = match rows {
            Some(rows) if edit => blocks(sys, &rows),
            _ => Vec::new(),
        };
        Self {
            sides,
            arcs,
            triangles: triangles(sys, x, tol),
            blocks,
            edit,
            tol,
        }
    }

    /// Starts with the point of one side witness each, mirrored in its line.
    pub(crate) fn reflected(&self, sys: &System, x: &[f64]) -> Vec<Vec<f64>> {
        let mirror = |&(gi, _): &(usize, i8)| {
            let (p, l) = match sys.groups.get(gi)?.eq {
                Eq::DistancePointLine(p, l, _) => (p, l),
                Eq::TangentLineCurve(l, c) | Eq::TangentLineCurveAt(l, _, c) => (c.center, l),
                Eq::TangentLineEllipse(l, e) => (e.center, l),
                _ => return None,
            };
            let h = side(x, p, l);
            let d = sub(at(x, l.b), at(x, l.a));
            let k = 2.0 * h / norm(d);
            let mut out = x.to_vec();
            *out.get_mut(p.0)? += k * d[1];
            *out.get_mut(p.0 + 1)? -= k * d[0];
            Some(out)
        };
        self.sides
            .iter()
            .filter_map(mirror)
            .take(MAX_REFLECTIONS)
            .collect()
    }

    /// What differs between the start and `next`, reached in one step from
    /// `prev`.
    pub(crate) fn flips(&self, sys: &System, prev: &[f64], next: &[f64]) -> Vec<BranchFlip> {
        let mut out = Vec::new();
        for &(gi, s) in &self.sides {
            if let Some(group) = sys.groups.get(gi)
                && let Owner::Constraint(id) = group.owner
                && choice(&group.eq, next).map_or(0, |v| sign(v, self.tol)) == -s
            {
                out.push(BranchFlip::Side(id));
            }
        }
        for (flip, points, frame) in &self.arcs {
            let turn = sweep(next, *points, *frame) - sweep(prev, *points, *frame);
            if turn.abs() >= core::f64::consts::PI {
                out.push(flip.clone());
            }
        }
        for (ids, points, s) in &self.triangles {
            if sign(height(next, *points), self.tol) == -s {
                out.push(BranchFlip::Triangle(*ids));
            }
        }
        for block in &self.blocks {
            if determinant_sign(sys, block, next) == -block.sign {
                let mut ids: Vec<ConstraintId> = block
                    .rows
                    .iter()
                    .filter_map(|&(gi, _)| match sys.groups.get(gi)?.owner {
                        Owner::Constraint(id) => Some(id),
                        _ => None,
                    })
                    .collect();
                ids.sort_unstable();
                ids.dedup();
                out.push(BranchFlip::Block(ids));
            }
        }
        out
    }
}

/// Triples of points with three dimensioned distances.
fn triangles(sys: &System, x: &[f64], tol: f64) -> Vec<([ConstraintId; 3], [P; 3], i8)> {
    let mut near: BTreeMap<usize, BTreeMap<usize, ConstraintId>> = BTreeMap::new();
    for group in &sys.groups {
        let (p, q) = match group.eq {
            Eq::Distance(p, q, _) => (p, q),
            Eq::Length(l, _) => (l.a, l.b),
            _ => continue,
        };
        if let Owner::Constraint(id) = group.owner {
            near.entry(p.0).or_default().entry(q.0).or_insert(id);
            near.entry(q.0).or_default().entry(p.0).or_insert(id);
        }
    }
    let mut out = Vec::new();
    for (&a, na) in &near {
        for (&b, &ab) in na.range(a + 1..) {
            let Some(nb) = near.get(&b) else { continue };
            let (few, many) = if na.len() < nb.len() {
                (na, nb)
            } else {
                (nb, na)
            };
            for (&c, &one) in few.range(b + 1..) {
                if let Some(&two) = many.get(&c) {
                    let points = [P(a), P(b), P(c)];
                    let s = sign(height(x, points), tol);
                    if s != 0 {
                        out.push(([ab, one, two], points, s));
                    }
                }
            }
        }
    }
    out
}

/// The irreducible blocks of every square component, with their signs.
fn blocks(sys: &System, rows: &[(usize, Row)]) -> Vec<Block> {
    let mut index = Vec::with_capacity(rows.len());
    for (k, (gi, _)) in rows.iter().enumerate() {
        let first = index.last().map_or(
            0,
            |&(g, r): &(usize, usize)| {
                if g == *gi && k > 0 { r + 1 } else { 0 }
            },
        );
        index.push((*gi, first));
    }
    let mut of_group: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (k, (gi, _)) in rows.iter().enumerate() {
        of_group.entry(*gi).or_default().push(k);
    }
    let active = vec![true; sys.groups.len()];
    let mut out = Vec::new();
    for (groups, vars) in components(sys, &active, rows) {
        let free_form = |gi: &usize| {
            sys.groups
                .get(*gi)
                .is_some_and(|g| matches!(g.eq, Eq::PointOnSpline(..)))
        };
        if groups.iter().any(free_form) {
            continue;
        }
        let equations: Vec<usize> = groups
            .iter()
            .flat_map(|g| of_group.get(g).into_iter().flatten().copied())
            .filter(|&k| rows.get(k).is_some_and(|(_, r)| !r.inequality))
            .filter(|&k| {
                let at = index.get(k);
                at.is_some_and(|&(gi, r)| {
                    let group = sys.groups.get(gi);
                    group.is_some_and(|g| g.implied.get(r) != Some(&true))
                })
            })
            .collect();
        if equations.len() != vars.len() {
            continue;
        }
        let pattern: Vec<Vec<usize>> = equations
            .iter()
            .map(|&k| {
                let mut cols: Vec<usize> = rows
                    .get(k)
                    .into_iter()
                    .flat_map(|(_, r)| r.vars.iter())
                    .filter_map(|v| vars.binary_search(v).ok())
                    .collect();
                cols.sort_unstable();
                cols.dedup();
                cols
            })
            .collect();
        let Some(row_of) = perfect_matching(&pattern) else {
            continue;
        };
        for part in strong_components(&pattern, &row_of) {
            if part.len() > MAX_BLOCK {
                continue;
            }
            let mut block = Block {
                rows: part
                    .iter()
                    .filter_map(|&c| index.get(*equations.get(*row_of.get(c)?)?).copied())
                    .collect(),
                vars: part.iter().filter_map(|&c| vars.get(c).copied()).collect(),
                sign: 0,
            };
            block.sign = determinant_sign(sys, &block, &sys.x0);
            if block.sign != 0 {
                out.push(block);
            }
        }
    }
    out
}

/// Sign of the determinant of a block's Jacobian at `x`; 0 if undecided.
fn determinant_sign(sys: &System, block: &Block, x: &[f64]) -> i8 {
    let n = block.vars.len();
    let mut m = vec![vec![0.0; n]; n];
    let mut scratch = Vec::new();
    for (line, &(gi, r)) in m.iter_mut().zip(&block.rows) {
        scratch.clear();
        let ok = sys
            .groups
            .get(gi)
            .is_some_and(|g| sys.eval_group(g, x, &mut scratch));
        let Some(row) = scratch.get(r).filter(|_| ok) else {
            return 0;
        };
        for (var, g) in row.vars.iter().zip(&row.grad) {
            if let Some(slot) = block
                .vars
                .iter()
                .position(|v| v == var)
                .and_then(|j| line.get_mut(j))
            {
                *slot += g;
            }
        }
    }
    let mut positive = true;
    let (mut least, mut most) = (f64::INFINITY, 0.0_f64);
    let mut rest = m;
    for k in 0..n {
        let Some((best, pivot)) = rest
            .iter()
            .enumerate()
            .map(|(i, r)| (i, r.get(k).copied().unwrap_or(0.0)))
            .max_by(|a, b| a.1.abs().total_cmp(&b.1.abs()).then(b.0.cmp(&a.0)))
        else {
            return 0;
        };
        least = least.min(pivot.abs());
        most = most.max(pivot.abs());
        if pivot.is_nan() || pivot == 0.0 {
            return 0;
        }
        // Taking row `best` out moves it past `best` others.
        positive ^= best % 2 == 1;
        positive ^= pivot < 0.0;
        let top = rest.remove(best);
        for r in &mut rest {
            let f = r.get(k).copied().unwrap_or(0.0) / pivot;
            if f != 0.0 {
                for (v, t) in r.iter_mut().zip(&top).skip(k) {
                    *v -= f * t;
                }
            }
        }
    }
    match (least > DECIDED_PIVOT * most, positive) {
        (false, _) => 0,
        (true, true) => 1,
        (true, false) => -1,
    }
}

/// Assigns every column its own row (augmenting paths, no recursion);
/// `None` if there is no assignment or the search exceeds its budget.
fn perfect_matching(pattern: &[Vec<usize>]) -> Option<Vec<usize>> {
    let n = pattern.len();
    let mut row_of: Vec<Option<usize>> = vec![None; n];
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&r| (pattern.get(r).map_or(0, Vec::len), r));
    let entries: usize = pattern.iter().map(Vec::len).sum();
    let mut budget = MATCHING_BUDGET * (entries + 1);
    let mut seen = vec![usize::MAX; n];
    for (round, &root) in order.iter().enumerate() {
        // Path of (row, next entry to try, column that led to it).
        let mut path: Vec<(usize, usize, usize)> = vec![(root, 0, usize::MAX)];
        let mut end = None;
        while let Some((row, next, _)) = path.last_mut() {
            let cols = pattern.get(*row)?;
            if *next == 0
                && let Some(&c) = cols.iter().find(|&&c| row_of.get(c) == Some(&None))
            {
                end = Some(c);
                break;
            }
            budget = budget.checked_sub(1)?;
            match cols.get(*next) {
                None => {
                    path.pop();
                }
                Some(&c) => {
                    *next += 1;
                    let mark = seen.get_mut(c)?;
                    if *mark != round {
                        *mark = round;
                        path.push((row_of.get(c).copied().flatten()?, 0, c));
                    }
                }
            }
        }
        let mut free = end?;
        while let Some((row, _, via)) = path.pop() {
            *row_of.get_mut(free)? = Some(row);
            free = via;
        }
    }
    row_of.into_iter().collect()
}

/// Strongly connected components of the graph `column c -> columns of its
/// row` (Tarjan with an explicit stack), each sorted.
fn strong_components(pattern: &[Vec<usize>], row_of: &[usize]) -> Vec<Vec<usize>> {
    let n = row_of.len();
    let edges = |c: usize| {
        row_of
            .get(c)
            .and_then(|&r| pattern.get(r))
            .map_or(&[][..], Vec::as_slice)
    };
    const NEW: usize = usize::MAX;
    let mut number = vec![NEW; n];
    let mut low = vec![0; n];
    let mut open = vec![false; n];
    let mut pending = Vec::new();
    let mut count = 0;
    let mut out = Vec::new();
    let get = |v: &[usize], i: usize| v.get(i).copied().unwrap_or(NEW);
    let set = |v: &mut [usize], i: usize, value: usize| {
        if let Some(slot) = v.get_mut(i) {
            *slot = value;
        }
    };
    for root in 0..n {
        if get(&number, root) != NEW {
            continue;
        }
        let mut path = vec![(root, 0)];
        while let Some(&mut (c, ref mut next)) = path.last_mut() {
            if *next == 0 {
                set(&mut number, c, count);
                set(&mut low, c, count);
                count += 1;
                pending.push(c);
                if let Some(slot) = open.get_mut(c) {
                    *slot = true;
                }
            }
            if let Some(&to) = edges(c).get(*next) {
                *next += 1;
                if get(&number, to) == NEW {
                    path.push((to, 0));
                } else if open.get(to) == Some(&true) {
                    let v = get(&low, c).min(get(&number, to));
                    set(&mut low, c, v);
                }
                continue;
            }
            path.pop();
            let mine = get(&low, c);
            if let Some(&(parent, _)) = path.last() {
                let v = get(&low, parent).min(mine);
                set(&mut low, parent, v);
            }
            if mine == get(&number, c) {
                let mut part = Vec::new();
                while let Some(v) = pending.pop() {
                    if let Some(slot) = open.get_mut(v) {
                        *slot = false;
                    }
                    part.push(v);
                    if v == c {
                        break;
                    }
                }
                part.sort_unstable();
                out.push(part);
            }
        }
    }
    out
}
