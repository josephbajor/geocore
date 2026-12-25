//! Sparse deterministic linear algebra for large components: an `L D L^T`
//! factorization of the saddle matrix
//!
//! ```text
//! K = [ I   A^T    ]      A: the (column-scaled) Jacobian rows,
//!     [ A  -lambda ]      unknowns first, then rows
//! ```
//!
//! eliminated in minimum-degree order (ties to the smallest index).
//! `K [dz; -y] = [0; b]` is the minimum-norm step for `lambda = 0` and the
//! damped step otherwise. Unlike the row Gram matrix `A A^T`, `K` keeps an
//! unknown shared by many rows (a datum every dimension starts from) as one
//! sparse column, which the order leaves for last, so both chains and hubs
//! factor in near-linear work.
//!
//! Unknown pivots are at least 1. A row's pivot is `-dist^2`, its squared
//! distance (over the eliminated unknowns) from the span of the rows
//! eliminated before it. A row whose pivot is small while it still touches
//! live unknowns waits for one of them; once none is left, a pivot of at
//! most `drop_tolerance` times its squared norm proves it numerically
//! dependent and it is *dropped* (treated as absent). All loops run in fixed
//! index order; every multiply-add is counted in [`Kkt::ops`].

use std::collections::{BTreeMap, BTreeSet};

/// Pivot, relative to the row's squared norm, below which a row waits for
/// another of its unknowns to be eliminated.
const WAIT_TOLERANCE: f64 = 1e-3;

/// One sparse row: sorted, distinct local column indices and values.
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct SparseRow {
    pub(crate) cols: Vec<usize>,
    pub(crate) vals: Vec<f64>,
}

impl SparseRow {
    /// Builds a row from unsorted `(column, value)` pairs, summing repeats.
    pub(crate) fn from_pairs(mut pairs: Vec<(usize, f64)>) -> Self {
        pairs.sort_by_key(|p| p.0);
        let mut row = Self::default();
        for (c, v) in pairs {
            if row.cols.last() == Some(&c) {
                if let Some(last) = row.vals.last_mut() {
                    *last += v;
                }
            } else {
                row.cols.push(c);
                row.vals.push(v);
            }
        }
        row
    }

    pub(crate) fn norm2(&self) -> f64 {
        self.vals.iter().map(|v| v * v).sum()
    }
}

/// The factorization. Nodes `0..n` are unknowns, `n..` are rows.
#[derive(Debug, Clone)]
pub(crate) struct Kkt {
    n: usize,
    /// Nodes in elimination order.
    order: Vec<usize>,
    /// Position of each node in `order`.
    position: Vec<usize>,
    /// Pivot per node; `0.0` marks a dropped row.
    pivot: Vec<f64>,
    /// Per node: `(later node, L entry)`, sorted by node.
    lower: Vec<Vec<(usize, f64)>>,
    /// Multiply-adds spent so far (factorization and every solve).
    pub(crate) ops: u64,
}

impl Kkt {
    /// Factors `K` for `rows` over `n` unknowns. `couplings` lists sets of
    /// unknowns whose mutual entries of the inverse will be read
    /// ([`Kkt::inverse`]).
    pub(crate) fn new(
        rows: &[SparseRow],
        n: usize,
        lambda: f64,
        drop_tolerance: f64,
        couplings: &[Vec<usize>],
    ) -> Self {
        let size = n + rows.len();
        let mut adj: Vec<BTreeMap<usize, f64>> = vec![BTreeMap::new(); size];
        let mut link = |a: usize, b: usize, v: f64| {
            for (i, j) in [(a, b), (b, a)] {
                if let Some(list) = adj.get_mut(i) {
                    *list.entry(j).or_insert(0.0) += v;
                }
            }
        };
        let mut diag = vec![1.0; size];
        let mut norms = vec![0.0; size];
        for (r, row) in rows.iter().enumerate() {
            for (&c, &v) in row.cols.iter().zip(&row.vals) {
                link(c, n + r, v);
            }
            if let (Some(d), Some(m)) = (diag.get_mut(n + r), norms.get_mut(n + r)) {
                *d = -lambda;
                *m = row.norm2() + lambda;
            }
        }
        for set in couplings {
            for (k, &a) in set.iter().enumerate() {
                for &b in set.iter().skip(k + 1).filter(|&&b| b != a) {
                    link(a, b, 0.0);
                }
            }
        }
        let mut f = Self {
            n,
            order: Vec::with_capacity(size),
            position: vec![usize::MAX; size],
            pivot: vec![0.0; size],
            lower: vec![Vec::new(); size],
            ops: 0,
        };
        let mut degree: Vec<usize> = adj.iter().map(BTreeMap::len).collect();
        let mut queue: BTreeSet<(usize, usize)> =
            degree.iter().enumerate().map(|(i, &d)| (d, i)).collect();
        while let Some((_, p)) = queue.pop_first() {
            let (Some(list), Some(&d)) = (adj.get(p), diag.get(p)) else {
                continue;
            };
            let mut dropped = false;
            if p >= n {
                let norm = norms.get(p).copied().unwrap_or(0.0);
                let live = list.range(..n).next().is_some();
                let limit = if live { WAIT_TOLERANCE } else { drop_tolerance };
                if d.is_nan() || d.abs() <= limit * norm {
                    if live {
                        continue; // requeued when a neighbor is eliminated
                    }
                    dropped = true;
                }
            }
            let list: Vec<(usize, f64)> = adj
                .get_mut(p)
                .map(std::mem::take)
                .unwrap_or_default()
                .into_iter()
                .collect();
            for &(i, ai) in &list {
                let Some(row) = adj.get_mut(i) else { continue };
                row.remove(&p);
                if !dropped {
                    let li = ai / d;
                    for &(j, aj) in &list {
                        if j != i {
                            *row.entry(j).or_insert(0.0) -= li * aj;
                        }
                    }
                    if let Some(slot) = diag.get_mut(i) {
                        *slot -= li * ai;
                    }
                }
                let new = row.len();
                if let Some(old) = degree.get_mut(i) {
                    queue.remove(&(*old, i));
                    *old = new;
                    queue.insert((new, i));
                }
            }
            if let (Some(pos), Some(pivot), Some(lower)) = (
                f.position.get_mut(p),
                f.pivot.get_mut(p),
                f.lower.get_mut(p),
            ) {
                *pos = f.order.len();
                f.order.push(p);
                if !dropped {
                    *pivot = d;
                    *lower = list.iter().map(|&(i, a)| (i, a / d)).collect();
                    f.ops += (list.len() * (list.len() + 1)) as u64;
                }
            }
        }
        f
    }

    /// Whether `row` was dropped as dependent on the others.
    pub(crate) fn dropped(&self, row: usize) -> bool {
        self.pivot.get(self.n + row).is_none_or(|&d| d == 0.0)
    }

    /// Solves `K x = b` in place, `b` and `x` indexed by node (dropped rows
    /// get zero and their `b` is ignored).
    pub(crate) fn solve(&mut self, x: &mut [f64]) {
        for &p in &self.order {
            let (Some(&d), Some(lower)) = (self.pivot.get(p), self.lower.get(p)) else {
                continue;
            };
            let Some(slot) = x.get_mut(p) else { continue };
            if d == 0.0 {
                *slot = 0.0;
                continue;
            }
            let xp = *slot;
            *slot = xp / d;
            if xp != 0.0 {
                for &(i, l) in lower {
                    if let Some(slot) = x.get_mut(i) {
                        *slot -= l * xp;
                    }
                }
            }
        }
        for &p in self.order.iter().rev() {
            let Some(lower) = self.lower.get(p) else {
                continue;
            };
            let mut acc = 0.0;
            for &(i, l) in lower {
                acc += l * x.get(i).copied().unwrap_or(0.0);
            }
            if let Some(slot) = x.get_mut(p) {
                *slot -= acc;
            }
            self.ops += 2 * lower.len() as u64;
        }
    }

    /// The entries of `K^-1` inside the pattern of `L` (Takahashi's
    /// recurrence `Z_ip = -sum_j Z_ij L_jp`). For `lambda = 0` the block
    /// over the unknowns is the projector onto the null space of `A`.
    pub(crate) fn inverse(&mut self) -> Inverse {
        let size = self.pivot.len();
        let mut inv = Inverse {
            position: self.position.clone(),
            diag: vec![0.0; size],
            off: vec![Vec::new(); size],
        };
        for &p in self.order.iter().rev() {
            let (Some(&d), Some(lower)) = (self.pivot.get(p), self.lower.get(p)) else {
                continue;
            };
            if d == 0.0 {
                continue;
            }
            let mut off = Vec::with_capacity(lower.len());
            let mut diag = 1.0 / d;
            for &(i, li) in lower {
                let mut acc = 0.0;
                for &(j, lj) in lower {
                    acc -= inv.get(i, j) * lj;
                }
                diag -= li * acc;
                off.push((i, acc));
            }
            self.ops += (lower.len() * (lower.len() + 1)) as u64;
            if let (Some(a), Some(b)) = (inv.diag.get_mut(p), inv.off.get_mut(p)) {
                *a = diag;
                *b = off;
            }
        }
        inv
    }
}

/// Entries of `K^-1` (see [`Kkt::inverse`]).
#[derive(Debug, Clone)]
pub(crate) struct Inverse {
    position: Vec<usize>,
    diag: Vec<f64>,
    off: Vec<Vec<(usize, f64)>>,
}

impl Inverse {
    /// Entry between nodes `a` and `b`; zero outside the pattern.
    pub(crate) fn get(&self, a: usize, b: usize) -> f64 {
        if a == b {
            return self.diag.get(a).copied().unwrap_or(0.0);
        }
        let first = if self.position.get(a) < self.position.get(b) {
            (a, b)
        } else {
            (b, a)
        };
        self.off
            .get(first.0)
            .and_then(|list| {
                let k = list.binary_search_by_key(&first.1, |e| e.0).ok()?;
                list.get(k)
            })
            .map_or(0.0, |e| e.1)
    }
}
