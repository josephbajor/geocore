//! Dragging points while every constraint holds.
//!
//! [`crate::Sketch::drag_points`] moves the sketch along its constraint set
//! from the current configuration `x0` toward one where the dragged points
//! `D x` are at their targets `t`. Only the independent parts of the sketch
//! that hold a dragged point are touched.
//!
//! 1. **Reach.** Newton's method on `F(x) = 0`, `D x = t` with the
//!    configuration nearest to `x0` as the choice among solutions. A long
//!    way is taken in steps, so the motion is a continuous one.
//! 2. **Approach**, when the constraints keep the points from `t`: minimize
//!    `|D x - t|^2 / 2 + e |x - x0|^2 / 2` on `F(x) = 0`, `e` tiny. Each
//!    step solves the saddle system with the curvature of the constraints
//!    under their present forces, returns to `F = 0` by minimum-norm
//!    corrections, and must lower the objective. The end is
//!    [`DragOutcome::Nearest`] only when the step vanishes and the curvature
//!    is positive along every admissible motion: a strict local minimum of
//!    the distance.
//!
//! One-sided conditions (a point kept on a segment or an arc's span) become
//! equations when a step would break them and are released when the force on
//! them points back inside. A step that would flip a discrete choice of the
//! start ([`crate::branch`]) or make a radius vanish is shortened; if that is
//! what stops the drag, the outcome is [`DragOutcome::Stopped`].

use crate::branch::{BranchFlip, Witnesses};
use crate::error::SketchError;
use crate::id::PointId;
use crate::kkt::{Kkt, SparseRow};
use crate::parts::{Part, split};
use crate::solve::{SolveOptions, SolveStatus, StallCause};
use crate::system::System;

/// How a drag ended.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DragOutcome {
    /// Every dragged point is at its target.
    Reached,
    /// The constraints keep the points from their targets; no admissible
    /// small motion brings them closer.
    Nearest,
    /// Closer than before, but something other than the constraints ended
    /// the motion: a branch that would flip ([`DragReport::flips`]), a radius
    /// that would vanish, or the step limit.
    Stopped(StallCause),
    /// The sketch did not satisfy its constraints and could not be solved;
    /// nothing moved.
    Unsolved(StallCause),
}

/// The result of [`crate::Sketch::drag_points`].
#[derive(Debug, Clone, PartialEq)]
pub struct DragReport {
    /// How the drag ended.
    pub outcome: DragOutcome,
    /// Largest distance left between a dragged point and its target.
    pub gap: f64,
    /// Largest constraint residual afterwards.
    pub max_residual: f64,
    /// Steps taken, every correction counted.
    pub iterations: usize,
    /// Multiply-adds spent in factorizations.
    pub factorization_ops: u64,
    /// With [`StallCause::BranchFlip`], what would have flipped.
    pub flips: Vec<BranchFlip>,
}

/// Weights of the rest's motion against the distance from the target, taken
/// one after the other: the first ones keep the two of one size while there
/// is far to go.
const REST: [f64; 4] = [1e-2, 1e-4, 1e-6, 1e-8];

/// Relative step at which the next weight is taken.
const STAGE_SETTLED: f64 = 1e-3;

/// How near (relative to the scale) a one-sided condition is to its limit
/// when a step across it is taken along the limit instead.
const AT_LIMIT: f64 = 1e-6;

/// Longest step, relative to the sketch scale.
const MAX_STEP: f64 = 0.1;

/// Relative step at which an iteration has settled.
const SETTLED: f64 = 1e-7;

const MAX_STEPS: usize = 100;
const MAX_REACH_STEPS: usize = 14;
const MAX_CORRECTIONS: usize = 8;

/// Rows whose force is below this (relative to the scale, in units of the
/// rest's motion) bend nothing worth following.
const IDLE_FORCE: f64 = 1e-4;

/// Equations naming more unknowns carry no curvature term.
const MAX_CURVED: usize = 24;

/// Times one limit may be released in one drag.
const MAX_RELEASES: usize = 2;

/// Residuals, Jacobian rows, and the group of each row.
struct Rows {
    f: Vec<f64>,
    rows: Vec<SparseRow>,
    groups: Vec<usize>,
}

fn largest(v: &[f64]) -> f64 {
    v.iter().fold(0.0, |m, x| m.max(x.abs()))
}

fn moved(a: &[f64], b: &[f64]) -> f64 {
    a.iter()
        .zip(b)
        .fold(0.0, |m, (p, q)| f64::max(m, (p - q).abs()))
}

fn stepped(x: &[f64], k: f64, dx: &[f64]) -> Vec<f64> {
    x.iter().zip(dx).map(|(a, b)| a + k * b).collect()
}

/// A dragged coordinate: unknown and target.
type Goal = (usize, f64);

struct Drag {
    sys: System,
    x0: Vec<f64>,
    /// What the rest's motion is measured from: the start, then the end once
    /// it is found, which takes the bias of that term out.
    anchor: Vec<f64>,
    /// The present entry of [`REST`].
    rest: f64,
    goals: Vec<Goal>,
    tol: f64,
    witnesses: Option<Witnesses>,
    /// Factorizations kept for their order: corrections, reach, approach.
    correcting: Option<Kkt>,
    reaching: Option<Kkt>,
    approaching: Option<Kkt>,
    releases: Vec<usize>,
    iterations: usize,
    ops: u64,
}

/// Why a step toward a target was not taken.
enum Refused {
    /// The constraints do not allow the direction.
    Blocked,
    /// It did not converge, went too far, or left the branch.
    Failed,
}

impl Drag {
    fn rows(&self, x: &[f64]) -> Option<Rows> {
        let mut raw = Vec::new();
        let mut groups = Vec::new();
        for (gi, group) in self.sys.groups.iter().enumerate() {
            if !self.sys.eval_group(group, x, &mut raw) {
                return None;
            }
            groups.resize(raw.len(), gi);
        }
        let f = raw.iter().map(|r| r.value).collect();
        let rows = raw
            .into_iter()
            .map(|r| SparseRow::from_pairs(r.vars.into_iter().zip(r.grad).collect()))
            .collect();
        Some(Rows { f, rows, groups })
    }

    /// Factors in the order kept in `slot` if it still serves.
    fn factor<'a>(
        slot: &'a mut Option<Kkt>,
        rows: &[SparseRow],
        n: usize,
        block: &[(usize, usize, f64)],
    ) -> &'a mut Kkt {
        let again = slot.as_ref().and_then(|k| k.again(rows, 0.0, block));
        slot.insert(again.unwrap_or_else(|| Kkt::new(rows, n, 0.0, 1e-12, block)))
    }

    /// Returns to the constraint set by minimum-norm corrections.
    fn correct(&mut self, mut x: Vec<f64>) -> Option<Vec<f64>> {
        let n = x.len();
        let mut before = f64::INFINITY;
        for _ in 0..MAX_CORRECTIONS {
            let at = self.rows(&x)?;
            let worst = largest(&at.f);
            if worst <= self.tol {
                return Some(x);
            }
            if worst.is_nan() || worst > 0.9 * before {
                return None;
            }
            before = worst;
            let mut b = vec![0.0; n];
            b.extend(at.f.iter().map(|v| -v));
            let k = Self::factor(&mut self.correcting, &at.rows, n, &[]);
            k.solve(&mut b);
            self.ops += k.ops;
            self.iterations += 1;
            x = stepped(&x, 1.0, &b);
        }
        None
    }

    fn admissible(&self, x: &[f64]) -> bool {
        let at = |v: &usize| x.get(*v).is_some_and(|r| *r > 0.0);
        self.sys.positive.iter().all(at)
    }

    fn flips(&self, from: &[f64], to: &[f64]) -> Vec<BranchFlip> {
        let w = self.witnesses.as_ref();
        w.map_or_else(Vec::new, |w| w.flips(&self.sys, from, to))
    }

    /// The configuration nearest to the start with the dragged coordinates
    /// at `goals`, by Newton's method from `from`.
    fn reach(&mut self, from: &[f64], goals: &[Goal]) -> Result<Vec<f64>, Refused> {
        let n = from.len();
        let mut x = from.to_vec();
        let miss = |x: &[f64]| {
            let each = goals
                .iter()
                .map(|&(v, t)| t - x.get(v).unwrap_or(&f64::NAN));
            each.collect::<Vec<f64>>()
        };
        let span = largest(&miss(&x));
        let mut last = false;
        for step in 0..MAX_REACH_STEPS {
            let mut at = self.rows(&x).ok_or(Refused::Failed)?;
            let gap = miss(&x);
            let holds = largest(&at.f) <= self.tol && largest(&gap) <= self.tol;
            if holds && (last || step + 1 == MAX_REACH_STEPS) {
                break;
            }
            at.rows.extend(goals.iter().map(|&(v, _)| SparseRow {
                cols: vec![v],
                vals: vec![1.0],
            }));
            let mut b: Vec<f64> = self.x0.iter().zip(&x).map(|(a, b)| a - b).collect();
            b.extend(at.f.iter().map(|v| -v));
            b.extend(&gap);
            let k = Self::factor(&mut self.reaching, &at.rows, n, &[]);
            k.solve(&mut b);
            self.ops += k.ops;
            self.iterations += 1;
            b.truncate(n);
            // A target row that depends on the constraints was left out.
            let left = goals.iter().zip(&gap).fold(0.0, |m, (&(v, _), g)| {
                f64::max(m, (g - b.get(v).unwrap_or(&f64::NAN)).abs())
            });
            if left > 1e-3 * span + self.tol {
                return Err(Refused::Blocked);
            }
            let size = largest(&b);
            if size.is_nan() || size > MAX_STEP.max(0.25) * self.sys.scale {
                return Err(Refused::Failed);
            }
            last = size <= 1e-6 * span + self.tol;
            x = stepped(&x, 1.0, &b);
        }
        let at = self.rows(&x).ok_or(Refused::Failed)?;
        let holds = largest(&at.f) <= self.tol && largest(&miss(&x)) <= self.tol;
        let kept = holds && self.admissible(&x) && self.flips(from, &x).is_empty();
        if kept { Ok(x) } else { Err(Refused::Failed) }
    }

    /// Reaches the targets in steps; returns the last configuration reached
    /// and whether it is the final one.
    fn advance(&mut self) -> (Vec<f64>, bool) {
        let mut x = self.x0.clone();
        let from: Vec<f64> = self
            .goals
            .iter()
            .map(|&(v, _)| x.get(v).copied().unwrap_or(f64::NAN))
            .collect();
        let span = self
            .goals
            .iter()
            .zip(&from)
            .fold(0.0, |m, (g, f)| f64::max(m, (g.1 - f).abs()));
        let most = (MAX_STEP * self.sys.scale / span).min(1.0);
        let least = most / 16.0;
        let (mut t, mut h) = (0.0, most);
        while t < 1.0 {
            // The tail joins the last step rather than being its own.
            let next = if t + 1.01 * h >= 1.0 { 1.0 } else { t + h };
            let goals: Vec<Goal> = self
                .goals
                .iter()
                .zip(&from)
                .map(|(&(v, g), f)| (v, if next < 1.0 { f + next * (g - f) } else { g }))
                .collect();
            match self.reach(&x, &goals) {
                Ok(at) => {
                    (x, t) = (at, next);
                    h = (2.0 * h).min(most);
                }
                Err(Refused::Failed) if h > least => h *= 0.5,
                Err(_) => return (x, false),
            }
        }
        (x, true)
    }

    /// Entries of the constraints' second derivatives, each row weighted by
    /// its force, by differences of the Jacobian.
    fn curvature(&self, x: &[f64], at: &Rows, force: &[f64], out: &mut Vec<(usize, usize, f64)>) {
        let idle = IDLE_FORCE * self.sys.scale;
        let h = 1e-6 * self.sys.scale;
        let mut y = x.to_vec();
        let mut raw = Vec::new();
        let mut first = 0;
        while let Some(&gi) = at.groups.get(first) {
            let count = at
                .groups
                .iter()
                .skip(first)
                .take_while(|g| **g == gi)
                .count();
            let here = first..first + count;
            first += count;
            let Some(group) = self.sys.groups.get(gi) else {
                return;
            };
            let forces = force.get(here.clone()).unwrap_or(&[]);
            if group.eq.is_linear() || largest(forces) <= idle {
                continue;
            }
            let rows = at.rows.get(here).unwrap_or(&[]);
            let mut vars: Vec<usize> = rows.iter().flat_map(|r| r.cols.iter().copied()).collect();
            vars.sort_unstable();
            vars.dedup();
            if vars.len() > MAX_CURVED {
                continue;
            }
            let weigh = |rows: &mut dyn Iterator<Item = (&Vec<usize>, &Vec<f64>)>| {
                let mut g = vec![0.0; vars.len()];
                for ((cols, vals), w) in rows.zip(forces) {
                    for (c, v) in cols.iter().zip(vals) {
                        let slot = vars.binary_search(c).ok().and_then(|k| g.get_mut(k));
                        if let Some(slot) = slot {
                            *slot += w * v;
                        }
                    }
                }
                g
            };
            let mut matrix = Vec::with_capacity(vars.len());
            for &v in &vars {
                let mut side = |k: f64| {
                    let keep = y.get(v).copied().unwrap_or(0.0);
                    if let Some(slot) = y.get_mut(v) {
                        *slot = keep + k * h;
                    }
                    raw.clear();
                    let ok = self.sys.eval_group(group, &y, &mut raw);
                    if let Some(slot) = y.get_mut(v) {
                        *slot = keep;
                    }
                    ok.then(|| weigh(&mut raw.iter().map(|r| (&r.vars, &r.grad))))
                };
                let (Some(up), Some(down)) = (side(1.0), side(-1.0)) else {
                    break;
                };
                let slope = |(a, b): (&f64, &f64)| (a - b) / (2.0 * h);
                matrix.push(up.iter().zip(&down).map(slope).collect::<Vec<f64>>());
            }
            let entry = |i: usize, j: usize| {
                let v = matrix.get(i).and_then(|r| r.get(j));
                v.copied().unwrap_or(0.0)
            };
            for (i, &a) in vars.iter().enumerate() {
                for (j, &b) in vars.iter().enumerate().skip(i) {
                    out.push((a, b, 0.5 * (entry(i, j) + entry(j, i))));
                }
            }
        }
    }

    /// The scaled objective, less what the residuals left at `x` are worth
    /// at the present forces.
    fn cost(&self, x: &[f64], force: &[f64]) -> f64 {
        let square = |v: f64| v * v;
        let rest: f64 = x.iter().zip(&self.anchor).map(|(a, b)| square(a - b)).sum();
        let miss = self.goals.iter();
        let miss: f64 = miss
            .map(|&(v, t)| square(t - x.get(v).copied().unwrap_or(f64::NAN)))
            .sum();
        let mut rows = Vec::new();
        for group in &self.sys.groups {
            if !self.sys.eval_group(group, x, &mut rows) {
                return f64::NAN;
            }
        }
        let left: f64 = rows.iter().zip(force).map(|(r, f)| r.value * f).sum();
        0.5 * (miss / self.rest + rest) + left
    }

    /// One saddle solve at `x`: step and forces, damped until the curvature
    /// is positive along the constraint set. Also whether damping was zero.
    fn newton(
        &mut self,
        x: &[f64],
        at: &Rows,
        force: &[f64],
        damping: &mut f64,
    ) -> Option<(Vec<f64>, Vec<f64>, bool)> {
        let n = x.len();
        let mut block: Vec<(usize, usize, f64)> = self
            .goals
            .iter()
            .map(|&(v, _)| (v, v, 1.0 / self.rest))
            .collect();
        self.curvature(x, at, force, &mut block);
        let fixed = block.len();
        let mut b: Vec<f64> = self.anchor.iter().zip(x).map(|(a, b)| a - b).collect();
        for &(v, t) in &self.goals {
            *b.get_mut(v)? += (t - x.get(v)?) / self.rest;
        }
        b.extend(at.f.iter().map(|v| -v));
        for _ in 0..12 {
            block.truncate(fixed);
            if *damping > 0.0 {
                block.extend((0..n).map(|v| (v, v, *damping)));
            }
            let k = Self::factor(&mut self.approaching, &at.rows, n, &block);
            let convex = k.convex();
            self.iterations += 1;
            if convex {
                let mut y = b.clone();
                k.solve(&mut y);
                self.ops += k.ops;
                let forces = y.split_off(n);
                if y.iter().all(|v| v.is_finite()) {
                    return Some((y, forces, *damping == 0.0));
                }
            } else {
                self.ops += k.ops;
            }
            *damping = f64::max(1.0, 16.0 * *damping);
        }
        None
    }

    fn gap(&self, x: &[f64]) -> f64 {
        let miss = |g: &Goal| (g.1 - x.get(g.0).unwrap_or(&f64::NAN)).abs();
        self.goals.iter().fold(0.0, |m, g| f64::max(m, miss(g)))
    }

    /// Closes one-sided conditions that are at their limit at `x` and broken
    /// at `to`; whether there were any. (One still far from its limit is met
    /// by the corrections, which end at the limit.)
    fn close_broken(&mut self, x: &[f64], to: &[f64]) -> bool {
        let mut any = false;
        let mut raw = Vec::new();
        for gi in 0..self.sys.groups.len() {
            let Some(mut group) = self.sys.groups.get(gi).copied() else {
                break;
            };
            let Some(row) = group.eq.inequality_row().filter(|_| group.eq.can_close()) else {
                continue;
            };
            if group.closed || self.releases.get(gi).is_none_or(|&r| r > MAX_RELEASES) {
                continue;
            }
            group.closed = true;
            let mut beyond = |at: &[f64]| {
                raw.clear();
                let ok = self.sys.eval_group(&group, at, &mut raw);
                raw.get(row).filter(|_| ok).map_or(f64::NAN, |r| r.value)
            };
            if beyond(x) > -AT_LIMIT * self.sys.scale && beyond(to) > self.tol {
                if let Some(slot) = self.sys.groups.get_mut(gi) {
                    *slot = group;
                }
                any = true;
            }
        }
        any
    }

    /// Opens the closed condition whose force pulls inside the most.
    fn release(&mut self, at: &Rows, force: &[f64]) -> bool {
        let mut best: Option<(usize, f64)> = None;
        let mut row = 0;
        while let Some(&gi) = at.groups.get(row) {
            let count = at.groups.iter().skip(row).take_while(|g| **g == gi).count();
            let group = self.sys.groups.get(gi).filter(|g| g.closed);
            if let Some(k) = group.and_then(|g| g.eq.inequality_row()) {
                let f = force.get(row + k).copied().unwrap_or(0.0);
                if f < -IDLE_FORCE * self.sys.scale && best.is_none_or(|b| f < b.1) {
                    best = Some((gi, f));
                }
            }
            row += count;
        }
        let Some((gi, _)) = best else { return false };
        if let (Some(group), Some(count)) = (self.sys.groups.get_mut(gi), self.releases.get_mut(gi))
        {
            group.closed = false;
            *count += 1;
        }
        true
    }

    /// Descends to the nearest configuration from the feasible `x`.
    fn approach(&mut self, mut x: Vec<f64>) -> (Vec<f64>, DragOutcome, Vec<BranchFlip>) {
        let scale = self.sys.scale;
        let mut force: Vec<f64> = Vec::new();
        let mut damping = 0.0;
        let mut turned = false;
        let mut found_end = false;
        let mut stop = (StallCause::IterationLimit, Vec::new());
        let mut weights = REST.into_iter();
        self.rest = weights.next().unwrap_or(1.0);
        let mut tried = 1e-2 * scale;
        for _ in 0..MAX_STEPS {
            let gap = self.gap(&x);
            if gap <= tried {
                // Near enough for the target to be reachable after all.
                tried = 0.1 * gap;
                let goals = self.goals.clone();
                if let Ok(y) = self.reach(&x, &goals) {
                    return (y, DragOutcome::Reached, Vec::new());
                }
            }
            let Some(at) = self.rows(&x) else { break };
            let Some((dx, forces, pure)) = self.newton(&x, &at, &force, &mut damping) else {
                stop.0 = StallCause::NoDescent;
                break;
            };
            let fresh = force.is_empty();
            force = forces;
            if self.release(&at, &force) {
                continue;
            }
            let size = largest(&dx);
            if found_end && pure && size <= 1e-6 * scale {
                // Below what the objective resolves: Newton's step decides.
                let y = self.correct(stepped(&x, 1.0, &dx));
                let y = y.filter(|y| self.admissible(y) && self.flips(&x, y).is_empty());
                return (y.unwrap_or(x), DragOutcome::Nearest, Vec::new());
            }
            if pure
                && !fresh
                && size <= STAGE_SETTLED * scale
                && !found_end
                && let Some(next) = weights.next()
            {
                force.iter_mut().for_each(|f| *f *= self.rest / next);
                self.rest = next;
                continue;
            }
            if size <= SETTLED * scale {
                if pure && !fresh {
                    self.anchor.clone_from(&x);
                    found_end = true;
                    continue;
                }
                if pure {
                    continue;
                }
                if turned {
                    stop.0 = StallCause::NoDescent;
                    break;
                }
                // Stationary, but not a minimum: the target lies exactly
                // opposite. Any small motion decides the way round.
                turned = true;
                let aside: Vec<f64> = crate::lm::nudged(&self.sys, &x)
                    .iter()
                    .zip(&x)
                    .map(|(a, b)| 0.1 * (a - b))
                    .collect();
                if let Some(next) = self.correct(stepped(&x, 1.0, &aside)) {
                    x = next;
                }
                continue;
            }
            let mut k = (MAX_STEP * scale / size).min(1.0);
            if self.close_broken(&x, &stepped(&x, k, &dx)) {
                continue;
            }
            // A small step is judged only as far as rounding lets it be.
            let blur = if size <= STAGE_SETTLED * scale {
                1e-14
            } else {
                0.0
            };
            let cost = self.cost(&x, &force) * (1.0 + blur);
            let mut found = Vec::new();
            let mut cause = StallCause::NoDescent;
            let mut next = None;
            while k * size > 0.1 * SETTLED * scale {
                if let Some(y) = self.correct(stepped(&x, k, &dx)) {
                    let flips = self.flips(&x, &y);
                    if !self.admissible(&y) {
                        cause = StallCause::NonPositiveRadius;
                    } else if !flips.is_empty() {
                        (cause, found) = (StallCause::BranchFlip, flips);
                    } else if self.cost(&y, &force) < cost && moved(&x, &y) <= 4.0 * k * size {
                        next = Some(y);
                        break;
                    }
                }
                k *= 0.5;
            }
            let Some(y) = next else {
                if pure && cause == StallCause::NoDescent && size <= 1e-6 * scale {
                    // Rounding is all that is left.
                    self.anchor.clone_from(&x);
                    found_end = true;
                    continue;
                }
                stop = (cause, found);
                break;
            };
            let limited = cause != StallCause::NoDescent;
            let little = moved(&x, &y) <= 1e-6 * scale;
            x = y;
            if limited && little {
                stop = (cause, found);
                break;
            }
            damping = if damping > 2.0 { damping / 16.0 } else { 0.0 };
        }
        (x, DragOutcome::Stopped(stop.0), stop.1)
    }
}

/// Drags one part; its values, how it ended, and what would have flipped.
fn drag_part(
    part: Part,
    goals: Vec<Goal>,
    opts: &SolveOptions,
    report: &mut DragReport,
) -> (Vec<f64>, DragOutcome) {
    let tol = opts.residual_tolerance * part.sys.scale;
    let sys = part.sys;
    let mut drag = Drag {
        x0: sys.x0.clone(),
        anchor: sys.x0.clone(),
        rest: 1.0,
        goals,
        tol,
        witnesses: opts
            .preserve_branch
            .then(|| Witnesses::of_motion(&sys, &sys.x0, tol)),
        correcting: None,
        reaching: None,
        approaching: None,
        releases: vec![0; sys.groups.len()],
        iterations: 0,
        ops: 0,
        sys,
    };
    let (mut x, reached) = drag.advance();
    let mut outcome = DragOutcome::Reached;
    if !reached {
        (x, outcome, report.flips) = drag.approach(x);
    }
    report.iterations += drag.iterations;
    report.factorization_ops += drag.ops;
    (x, outcome)
}

impl crate::Sketch {
    /// Moves points toward targets while every constraint holds: to them if
    /// the constraints allow it, else as near (in the sum of squared
    /// distances) as a continuous motion from the current configuration
    /// gets, everything else moving as little as possible. See
    /// [`crate::drag`] for the method and [`DragOutcome`] for how it can end.
    ///
    /// A sketch that does not satisfy its constraints is solved first; if
    /// that fails nothing moves. Refused for an unknown or repeated point
    /// and for a target that is not finite.
    pub fn drag_points(
        &mut self,
        targets: &[(PointId, [f64; 2])],
        opts: &SolveOptions,
    ) -> Result<DragReport, SketchError> {
        let mut seen: Vec<PointId> = Vec::with_capacity(targets.len());
        for &(point, target) in targets {
            self.point(point)?;
            if let Some(&value) = target.iter().find(|v| !v.is_finite()) {
                return Err(SketchError::InvalidValue { value });
            }
            seen.push(point);
        }
        seen.sort_unstable();
        if seen.windows(2).any(|w| w.first() == w.last()) {
            return Err(SketchError::DegenerateReference);
        }
        let mut report = DragReport {
            outcome: DragOutcome::Reached,
            gap: 0.0,
            max_residual: f64::INFINITY,
            iterations: 0,
            factorization_ops: 0,
            flips: Vec::new(),
        };
        let quiet = SolveOptions {
            diagnose: false,
            ..*opts
        };
        let solved = self.solve(&quiet);
        report.iterations = solved.iterations;
        report.factorization_ops = solved.factorization_ops;
        report.max_residual = solved.max_residual;
        if let SolveStatus::NotConverged { cause } = solved.status {
            report.outcome = DragOutcome::Unsolved(cause);
            report.flips = solved.flips;
            report.gap = self.widest_gap(targets)?;
            return Ok(report);
        }
        let Some(sys) = System::build(self) else {
            report.outcome = DragOutcome::Unsolved(StallCause::NonFinite);
            return Ok(report);
        };
        let mut goals: Vec<Goal> = Vec::new();
        for &(point, target) in targets {
            let k = sys.points.binary_search(&point);
            let k = 2 * k.map_err(|_| SketchError::UnknownPoint(point))?;
            goals.extend([(k, target[0]), (k + 1, target[1])]);
        }
        goals.sort_by_key(|g| g.0);
        let mut x = sys.x0.clone();
        // Coordinates in no equation go where they are asked to.
        for &(v, t) in &goals {
            if let Some(slot) = x.get_mut(v) {
                *slot = t;
            }
        }
        for part in split(&sys) {
            let local: Vec<Goal> = goals
                .iter()
                .filter_map(|&(v, t)| part.vars.binary_search(&v).ok().map(|k| (k, t)))
                .collect();
            if local.is_empty() {
                continue;
            }
            let vars = part.vars.clone();
            let (at, outcome) = drag_part(part, local, &quiet, &mut report);
            for (v, value) in vars.into_iter().zip(at) {
                if let Some(slot) = x.get_mut(v) {
                    *slot = value;
                }
            }
            report.outcome = worse(report.outcome, outcome);
        }
        self.write_back(&x);
        report.gap = self.widest_gap(targets)?;
        report.max_residual = sys.max_residual(&x);
        Ok(report)
    }

    fn widest_gap(&self, targets: &[(PointId, [f64; 2])]) -> Result<f64, SketchError> {
        let mut gap = 0.0_f64;
        for &(point, t) in targets {
            let p = self.point(point)?;
            let (dx, dy) = (t[0] - p.x, t[1] - p.y);
            gap = gap.max((dx * dx + dy * dy).sqrt());
        }
        Ok(gap)
    }
}

fn worse(a: DragOutcome, b: DragOutcome) -> DragOutcome {
    let rank = |o: &DragOutcome| match o {
        DragOutcome::Reached => 0,
        DragOutcome::Nearest => 1,
        DragOutcome::Stopped(_) => 2,
        DragOutcome::Unsolved(_) => 3,
    };
    if rank(&b) > rank(&a) { b } else { a }
}
