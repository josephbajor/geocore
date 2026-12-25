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
//! With the identity block unknown pivots are at least 1. A general
//! symmetric block (the curvature of a drag) may be indefinite: an unknown
//! whose pivot is small is then eliminated together with a row as a 2x2
//! pivot, and the signs of all pivots give the inertia. A row's pivot is `-dist^2`, its squared
//! distance (over the eliminated unknowns) from the span of the rows
//! eliminated before it. A row whose pivot is small while it still touches
//! live unknowns waits for one of them; once none is left, a pivot of at
//! most `drop_tolerance` times its squared norm proves it numerically
//! dependent and it is *dropped* (treated as absent). All loops run in fixed
//! index order; every multiply-add is counted in [`Kkt::ops`].

use std::collections::BTreeSet;

/// Pivot, relative to the row's squared norm, below which a row waits for
/// another of its unknowns to be eliminated.
const WAIT_TOLERANCE: f64 = 1e-3;

/// Square of the entry between an unknown and a row, relative to the row's
/// squared norm, above which the two may be eliminated as a pair.
const PAIR_TOLERANCE: f64 = 1e-8;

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

/// Entries over the unknowns (see [`Kkt::new`]).
pub(crate) type Block = [(usize, usize, f64)];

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
    /// Per node of a pair eliminated together: the other one, and the entry
    /// between them. The two are neighbors in `order`, with one pattern.
    mate: Vec<Option<(usize, f64)>>,
    /// Multiply-adds spent so far (factorization and every solve).
    pub(crate) ops: u64,
}

/// `out = row - k * list`, both ascending, without the nodes in `skip`.
fn merge(
    row: &[(usize, f64)],
    list: &[(usize, f64)],
    k: f64,
    skip: [usize; 2],
    out: &mut Vec<(usize, f64)>,
) {
    out.clear();
    out.reserve(row.len() + list.len());
    let mut rest = row.iter().copied().filter(|e| !skip.contains(&e.0));
    let mut old = rest.next();
    for &(j, v) in list.iter().filter(|e| !skip.contains(&e.0)) {
        while let Some(e) = old.filter(|e| e.0 < j) {
            out.push(e);
            old = rest.next();
        }
        match old.filter(|e| e.0 == j) {
            Some(e) => {
                out.push((j, e.1 - k * v));
                old = rest.next();
            }
            None => out.push((j, -k * v)),
        }
    }
    out.extend(old);
    out.extend(rest);
}

/// Puts `i` back in the queue at its present degree.
fn requeue(
    i: usize,
    adj: &[Vec<(usize, f64)>],
    degree: &mut [usize],
    queue: &mut BTreeSet<(usize, usize)>,
) {
    if let (Some(old), Some(row)) = (degree.get_mut(i), adj.get(i)) {
        queue.remove(&(*old, i));
        *old = row.len();
        queue.insert((*old, i));
    }
}

/// The node to eliminate together with `p`: of the other kind, joined by an
/// entry large enough to divide by, with the fewest neighbors.
fn partner(
    p: usize,
    n: usize,
    adj: &[Vec<(usize, f64)>],
    diag: &[f64],
    norms: &[f64],
) -> Option<(usize, f64)> {
    let d = *diag.get(p)?;
    let list = adj.get(p)?;
    let fits = list.iter().filter(|&&(q, a)| {
        let row = p.max(q);
        let norm = norms.get(row).copied().unwrap_or(f64::NAN);
        let other = diag.get(q).copied().unwrap_or(f64::NAN);
        let kinds = (p < n) != (q < n);
        kinds && a * a > PAIR_TOLERANCE * norm && d * other <= 0.5 * a * a
    });
    let most = fits.clone().fold(0.0, |m, e| f64::max(m, e.1.abs()));
    fits.filter(|e| e.1.abs() >= 0.3 * most)
        .min_by_key(|e| (adj.get(e.0).map(Vec::len), e.0))
        .copied()
}

impl Kkt {
    /// Factors `K` for `rows` over `n` unknowns. `block` lists entries
    /// `(a, b, v)`, `a <= b`, added to the identity over the unknowns: the
    /// curvature of an objective, or zeros where entries of the inverse will
    /// be read ([`Kkt::inverse`]). With values there, a pivot of an unknown
    /// may be small too. A small pivot is then taken together with one of
    /// the other kind (an unknown with a row through it), as one 2 x 2 pivot;
    /// what finds no partner waits, and an elimination in which everything
    /// waits ends unfinished ([`Kkt::finished`]).
    pub(crate) fn new(
        rows: &[SparseRow],
        n: usize,
        lambda: f64,
        drop_tolerance: f64,
        block: &Block,
    ) -> Self {
        let size = n + rows.len();
        // Live neighbors of each node, ascending.
        let mut adj: Vec<Vec<(usize, f64)>> = vec![Vec::new(); size];
        let mut link = |a: usize, b: usize, v: f64| {
            for (i, j) in [(a, b), (b, a)] {
                if let Some(list) = adj.get_mut(i) {
                    list.push((j, v));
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
        for &(a, b, v) in block {
            if a != b {
                link(a, b, v);
            } else if let Some(d) = diag.get_mut(a) {
                *d += v;
            }
            for i in [a, b] {
                if let Some(m) = norms.get_mut(i) {
                    *m = f64::max(*m, v.abs());
                }
            }
        }
        let mut f = Self {
            n,
            order: Vec::with_capacity(size),
            position: vec![usize::MAX; size],
            pivot: vec![0.0; size],
            lower: vec![Vec::new(); size],
            mate: vec![None; size],
            ops: 0,
        };
        for list in &mut adj {
            list.sort_by_key(|e| e.0);
            list.dedup_by(|next, kept| {
                let same = next.0 == kept.0;
                if same {
                    kept.1 += next.1;
                }
                same
            });
        }
        let pairing = block.iter().any(|e| e.2 != 0.0);
        let mut degree: Vec<usize> = adj.iter().map(Vec::len).collect();
        let mut merged: Vec<(usize, f64)> = Vec::new();
        let mut queue: BTreeSet<(usize, usize)> =
            degree.iter().enumerate().map(|(i, &d)| (d, i)).collect();
        while let Some((_, p)) = queue.pop_first() {
            let (Some(list), Some(&d)) = (adj.get(p), diag.get(p)) else {
                continue;
            };
            let mut dropped = false;
            let mut small = false;
            let norm = norms.get(p).copied().unwrap_or(0.0);
            if p >= n {
                let live = list.first().is_some_and(|e| e.0 < n);
                let limit = if live { WAIT_TOLERANCE } else { drop_tolerance };
                if d.is_nan() || d.abs() <= limit * norm {
                    // Waits: requeued when a neighbor is eliminated.
                    small = live;
                    dropped = !live;
                }
            } else if norm > 0.0 {
                let limit = if list.is_empty() {
                    f64::EPSILON
                } else {
                    WAIT_TOLERANCE
                };
                small = d.is_nan() || d.abs() <= limit * norm;
            }
            if small {
                let partner = pairing.then(|| partner(p, n, &adj, &diag, &norms));
                if let Some((q, a)) = partner.flatten() {
                    queue.remove(&(degree.get(q).copied().unwrap_or(0), q));
                    let touched = f.take_pair([p, q], a, &mut adj, &mut diag, &mut merged);
                    for i in touched {
                        requeue(i, &adj, &mut degree, &mut queue);
                    }
                }
                continue;
            }
            let list = adj.get_mut(p).map(std::mem::take).unwrap_or_default();
            for &(i, ai) in &list {
                let Some(row) = adj.get_mut(i) else { continue };
                if dropped {
                    row.retain(|e| e.0 != p);
                } else {
                    let li = ai / d;
                    merge(row, &list, li, [i, p], &mut merged);
                    std::mem::swap(row, &mut merged);
                    if let Some(slot) = diag.get_mut(i) {
                        *slot -= li * ai;
                    }
                }
                requeue(i, &adj, &mut degree, &mut queue);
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

    /// Eliminates two nodes joined by `a` as one pivot; their neighbors.
    fn take_pair(
        &mut self,
        [p, q]: [usize; 2],
        a: f64,
        adj: &mut [Vec<(usize, f64)>],
        diag: &mut [f64],
        merged: &mut Vec<(usize, f64)>,
    ) -> Vec<usize> {
        let mut take = |node: usize, other: usize| {
            let mut list = adj.get_mut(node).map(std::mem::take).unwrap_or_default();
            list.retain(|e| e.0 != other);
            list
        };
        let (of_p, of_q) = (take(p, q), take(q, p));
        let value = |v: &[f64], i: usize| v.get(i).copied().unwrap_or(0.0);
        let (dp, dq) = (value(diag, p), value(diag, q));
        let det = dp * dq - a * a;
        let mut both: Vec<usize> = of_p.iter().chain(&of_q).map(|e| e.0).collect();
        both.sort_unstable();
        both.dedup();
        let entry = |list: &[(usize, f64)], i: usize| {
            let k = list.binary_search_by_key(&i, |e| e.0).ok();
            k.and_then(|k| list.get(k)).map_or(0.0, |e| e.1)
        };
        let mut lower = [Vec::new(), Vec::new()];
        for &i in &both {
            let (ap, aq) = (entry(&of_p, i), entry(&of_q, i));
            let (lp, lq) = ((dq * ap - a * aq) / det, (dp * aq - a * ap) / det);
            if let (Some(row), Some(slot)) = (adj.get_mut(i), diag.get_mut(i)) {
                merge(row, &of_p, lp, [i, p], merged);
                std::mem::swap(row, merged);
                merge(row, &of_q, lq, [i, q], merged);
                std::mem::swap(row, merged);
                *slot -= lp * ap + lq * aq;
            }
            lower[0].push((i, lp));
            lower[1].push((i, lq));
        }
        self.ops += 2 * (both.len() * (both.len() + 1)) as u64;
        for ((node, other, d), lower) in [(p, q, dp), (q, p, dq)].into_iter().zip(lower) {
            if let (Some(pos), Some(pivot), Some(column), Some(mate)) = (
                self.position.get_mut(node),
                self.pivot.get_mut(node),
                self.lower.get_mut(node),
                self.mate.get_mut(node),
            ) {
                *pos = self.order.len();
                self.order.push(node);
                *pivot = d;
                *column = lower;
                *mate = Some((other, a));
            }
        }
        both
    }

    /// Factors `K` for other values of the same rows, in the order and
    /// pattern found before. `None` when the pattern does not hold them or
    /// a pivot there is too small to divide by: factor afresh then.
    pub(crate) fn again(&self, rows: &[SparseRow], lambda: f64, block: &Block) -> Option<Self> {
        let n = self.n;
        let size = self.pivot.len();
        if n + rows.len() != size || !self.finished() {
            return None;
        }
        let mut entries: Vec<Vec<(usize, f64)>> = vec![Vec::new(); size];
        let mut diag = vec![1.0; size];
        let mut norms = vec![0.0; size];
        for (r, row) in rows.iter().enumerate() {
            let q = n + r;
            for (&c, &v) in row.cols.iter().zip(&row.vals) {
                let (first, second) = if self.position.get(c)? < self.position.get(q)? {
                    (c, q)
                } else {
                    (q, c)
                };
                entries.get_mut(first)?.push((second, v));
            }
            *diag.get_mut(q)? = -lambda;
            *norms.get_mut(q)? = row.norm2() + lambda;
        }
        for &(a, b, v) in block {
            if a == b {
                *diag.get_mut(a)? += v;
            } else if self.position.get(a)? < self.position.get(b)? {
                entries.get_mut(a)?.push((b, v));
            } else {
                entries.get_mut(b)?.push((a, v));
            }
            for i in [a, b] {
                let m = norms.get_mut(i)?;
                *m = f64::max(*m, v.abs());
            }
        }
        let mut f = Self {
            n,
            order: self.order.clone(),
            position: self.position.clone(),
            pivot: vec![0.0; size],
            lower: vec![Vec::new(); size],
            mate: vec![None; size],
            ops: 0,
        };
        // Per node: the eliminated pivots whose columns hold it, and where.
        let mut holders: Vec<Vec<(usize, usize)>> = vec![Vec::new(); size];
        let mut work = vec![0.0; size];
        let mut inside = vec![usize::MAX; size];
        for (k, &p) in self.order.iter().enumerate() {
            let pattern = self.lower.get(p)?;
            let mate = self.mate.get(p)?.map(|m| m.0);
            // The first of a pair also carries the entry between the two.
            let first = mate.filter(|&q| self.position.get(q) > self.position.get(p));
            for i in pattern.iter().map(|e| e.0).chain(first) {
                *inside.get_mut(i)? = k;
                *work.get_mut(i)? = 0.0;
            }
            for &(i, v) in entries.get(p)? {
                if inside.get(i) != Some(&k) {
                    return None;
                }
                *work.get_mut(i)? += v;
            }
            let mut d = *diag.get(p)?;
            for &(q, slot) in holders.get(p)? {
                let column = f.lower.get(q)?;
                let l = column.get(slot)?.1;
                let mut scaled = l * f.pivot.get(q)?;
                if let Some((r, a)) = *f.mate.get(q)? {
                    let other = f.lower.get(r)?;
                    let lr = other.get(slot)?.1;
                    scaled += lr * a;
                    let across = l * a + lr * f.pivot.get(r)?;
                    d -= lr * across;
                    for &(i, l) in other {
                        if let Some(x) = work.get_mut(i) {
                            *x -= l * across;
                        }
                    }
                }
                d -= l * scaled;
                for &(i, l) in column {
                    // Entries of nodes already gone are never read again.
                    if let Some(x) = work.get_mut(i) {
                        *x -= l * scaled;
                    }
                }
                f.ops += 2 * column.len() as u64;
            }
            *f.pivot.get_mut(p)? = d;
            let mut column = Vec::with_capacity(pattern.len());
            for &(i, _) in pattern {
                column.push((i, *work.get(i)?));
            }
            if let Some(q) = first {
                *f.mate.get_mut(p)? = Some((q, *work.get(q)?));
                *f.lower.get_mut(p)? = column;
                continue;
            }
            for (slot, &(i, _)) in pattern.iter().enumerate() {
                holders.get_mut(i)?.push((p, slot));
            }
            if let Some(q) = mate {
                // Both columns are complete: divide by the 2 x 2 pivot.
                let a = f.mate.get(q)?.as_ref()?.1;
                *f.mate.get_mut(p)? = Some((q, a));
                let dq = *f.pivot.get(q)?;
                let det = d * dq - a * a;
                let small = a * a <= PAIR_TOLERANCE * norms.get(p.max(q))?;
                if det.is_nan() || small || d * dq > 0.5 * a * a {
                    return None;
                }
                for (own, other) in column.iter_mut().zip(f.lower.get_mut(q)?) {
                    let (ap, aq) = (own.1, other.1);
                    own.1 = (dq * ap - a * aq) / det;
                    other.1 = (d * aq - a * ap) / det;
                }
            } else {
                // An unknown that waited for its last neighbor may be small.
                let last = p < n && pattern.is_empty();
                let least = norms.get(p)? * if last { f64::EPSILON } else { WAIT_TOLERANCE };
                if d.is_nan() || d.abs() <= least {
                    return None;
                }
                for e in &mut column {
                    e.1 /= d;
                }
            }
            *f.lower.get_mut(p)? = column;
        }
        Some(f)
    }

    /// Whether every node was eliminated.
    pub(crate) fn finished(&self) -> bool {
        self.order.len() == self.pivot.len()
    }

    /// Whether the matrix is positive definite on the null space of its
    /// rows: one negative pivot per row kept (Sylvester's law of inertia).
    pub(crate) fn convex(&self) -> bool {
        // A pair is one of each sign. The signs of the others need not
        // follow their kind, only their number does.
        let single = |p: usize| self.mate.get(p).is_none_or(Option::is_none);
        let singles = self.pivot.iter().enumerate().filter(|e| single(e.0));
        let negative = singles.clone().filter(|e| *e.1 < 0.0).count();
        let kept = singles.filter(|e| e.0 >= self.n && *e.1 != 0.0).count();
        self.finished() && negative == kept
    }

    /// Whether `row` was dropped as dependent on the others.
    pub(crate) fn dropped(&self, row: usize) -> bool {
        let p = self.n + row;
        self.pivot.get(p).is_none_or(|&d| d == 0.0) && self.mate.get(p).is_none_or(Option::is_none)
    }

    /// Solves `K x = b` in place, `b` and `x` indexed by node (dropped rows
    /// get zero and their `b` is ignored).
    pub(crate) fn solve(&mut self, x: &mut [f64]) {
        for &p in &self.order {
            let (Some(&d), Some(lower)) = (self.pivot.get(p), self.lower.get(p)) else {
                continue;
            };
            let mate = self.mate.get(p).copied().flatten();
            let Some(slot) = x.get_mut(p) else { continue };
            let xp = *slot;
            if mate.is_none() {
                *slot = if d == 0.0 { 0.0 } else { xp / d };
                if d == 0.0 {
                    continue;
                }
            }
            if xp != 0.0 {
                for &(i, l) in lower {
                    if let Some(slot) = x.get_mut(i) {
                        *slot -= l * xp;
                    }
                }
            }
            // At the second of a pair: divide by the 2 x 2 pivot.
            if let Some((q, a)) = mate.filter(|m| self.position.get(m.0) < self.position.get(p)) {
                let xq = x.get(q).copied().unwrap_or(0.0);
                let dq = self.pivot.get(q).copied().unwrap_or(0.0);
                let det = d * dq - a * a;
                if let Some(slot) = x.get_mut(p) {
                    *slot = (dq * xp - a * xq) / det;
                }
                if let Some(slot) = x.get_mut(q) {
                    *slot = (d * xq - a * xp) / det;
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
