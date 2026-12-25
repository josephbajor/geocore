//! Sparse deterministic linear algebra for large components: an envelope
//! (profile) `L D L^T` factorization of the row Gram matrix
//! `G = A A^T + lambda I`, its solves, and its selected inverse.
//!
//! `A` is the (column-scaled) Jacobian of one component, stored by rows
//! with sorted local column indices. Rows are eliminated in a caller-given
//! order; row `i`'s envelope starts at the earliest earlier row adjacent to
//! it (sharing a column, or a caller-supplied coupling key), so fill stays
//! inside the envelope and the cost is `O(sum of envelope widths^2)`
//! instead of the dense `O(m^3)`. A row whose pivot falls to
//! `<= drop_tolerance * G_ii` is *dropped*: it depends (numerically) on the
//! earlier kept rows, and solves treat it as absent. All loops run in fixed
//! index order; every multiply-add is counted in [`GramFactor::ops`].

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

    pub(crate) fn dot(&self, other: &SparseRow, ops: &mut u64) -> f64 {
        let (mut i, mut j, mut acc) = (0, 0, 0.0);
        while let (Some(&a), Some(&b)) = (self.cols.get(i), other.cols.get(j)) {
            if a == b {
                acc += self.vals.get(i).copied().unwrap_or(0.0)
                    * other.vals.get(j).copied().unwrap_or(0.0);
                *ops += 1;
                i += 1;
                j += 1;
            } else if a < b {
                i += 1;
            } else {
                j += 1;
            }
        }
        acc
    }

    pub(crate) fn norm2(&self) -> f64 {
        self.vals.iter().map(|v| v * v).sum()
    }
}

/// Rows adjacent to each row (sharing a column or a coupling key), sorted,
/// excluding the row itself. `keys[r]` lists extra coupling keys of row `r`.
pub(crate) fn adjacency(rows: &[SparseRow], keys: Option<&[Vec<usize>]>) -> Vec<Vec<usize>> {
    let mut by_key: Vec<(usize, usize)> = Vec::new();
    for (r, row) in rows.iter().enumerate() {
        match keys.and_then(|k| k.get(r)) {
            Some(k) => by_key.extend(k.iter().map(|&key| (key, r))),
            None => by_key.extend(row.cols.iter().map(|&c| (c, r))),
        }
    }
    by_key.sort_unstable();
    by_key.dedup();
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); rows.len()];
    let mut start = 0;
    while start < by_key.len() {
        let key = by_key.get(start).map(|p| p.0);
        let mut end = start;
        while end < by_key.len() && by_key.get(end).map(|p| p.0) == key {
            end += 1;
        }
        let members: Vec<usize> = by_key
            .get(start..end)
            .unwrap_or(&[])
            .iter()
            .map(|p| p.1)
            .collect();
        for &a in &members {
            if let Some(list) = adj.get_mut(a) {
                list.extend(members.iter().copied().filter(|&b| b != a));
            }
        }
        start = end;
    }
    for list in &mut adj {
        list.sort_unstable();
        list.dedup();
    }
    adj
}

/// Reverse Cuthill-McKee order of a graph (deterministic: each connected
/// part starts at its unvisited vertex of smallest degree, ties to the
/// smallest index; neighbors are queued by (degree, index)).
pub(crate) fn rcm(adj: &[Vec<usize>]) -> Vec<usize> {
    let n = adj.len();
    let degree = |v: usize| adj.get(v).map_or(0, Vec::len);
    let mut seeds: Vec<usize> = (0..n).collect();
    seeds.sort_by_key(|&v| (degree(v), v));
    let mut visited = vec![false; n];
    let mut order = Vec::with_capacity(n);
    for seed in seeds {
        if visited.get(seed).copied().unwrap_or(true) {
            continue;
        }
        if let Some(v) = visited.get_mut(seed) {
            *v = true;
        }
        let mut head = order.len();
        order.push(seed);
        while let Some(&v) = order.get(head) {
            head += 1;
            let mut next: Vec<usize> = adj
                .get(v)
                .map(|l| {
                    l.iter()
                        .copied()
                        .filter(|&w| !visited.get(w).copied().unwrap_or(true))
                        .collect()
                })
                .unwrap_or_default();
            next.sort_by_key(|&w| (degree(w), w));
            for w in next {
                if let Some(slot) = visited.get_mut(w) {
                    *slot = true;
                }
                order.push(w);
            }
        }
    }
    order.reverse();
    order
}

/// Envelope `L D L^T` factor of `G = A A^T + lambda I` in a given row order.
#[derive(Debug, Clone)]
pub(crate) struct GramFactor {
    /// `order[k]` is the row eliminated at position `k`.
    pub(crate) order: Vec<usize>,
    /// Envelope start (a position) of each position.
    first: Vec<usize>,
    /// `l[k][j - first[k]]` for positions `first[k] <= j < k` (unit
    /// diagonal implicit).
    l: Vec<Vec<f64>>,
    /// Pivots by position; `0.0` marks a dropped row.
    d: Vec<f64>,
    /// Multiply-adds spent so far (factorization and every solve).
    pub(crate) ops: u64,
}

impl GramFactor {
    /// Factors `A A^T + lambda I` with rows eliminated in `order`;
    /// `adj` must contain every pair of rows sharing a column.
    pub(crate) fn new(
        rows: &[SparseRow],
        order: Vec<usize>,
        adj: &[Vec<usize>],
        lambda: f64,
        drop_tolerance: f64,
    ) -> Self {
        let m = order.len();
        let mut position = vec![usize::MAX; rows.len()];
        for (k, &r) in order.iter().enumerate() {
            if let Some(slot) = position.get_mut(r) {
                *slot = k;
            }
        }
        let mut f = Self {
            order,
            first: Vec::with_capacity(m),
            l: Vec::with_capacity(m),
            d: Vec::with_capacity(m),
            ops: 0,
        };
        let empty = SparseRow::default();
        for k in 0..m {
            let r = f.order.get(k).copied().unwrap_or(0);
            let row = rows.get(r).unwrap_or(&empty);
            let neighbors: Vec<usize> = adj
                .get(r)
                .map(|l| {
                    l.iter()
                        .filter_map(|&q| position.get(q).copied())
                        .filter(|&p| p < k)
                        .collect()
                })
                .unwrap_or_default();
            let first = neighbors.iter().copied().min().unwrap_or(k);
            // t[j - first] = G_kj for the envelope, then eliminated in place.
            let mut t = vec![0.0; k - first];
            for &p in &neighbors {
                let q = f.order.get(p).copied().unwrap_or(0);
                if let Some(slot) = t.get_mut(p - first) {
                    *slot = row.dot(rows.get(q).unwrap_or(&empty), &mut f.ops);
                }
            }
            let gkk = row.norm2() + lambda;
            let mut lk = vec![0.0; k - first];
            let mut dk = gkk;
            for j in first..k {
                let fj = f.first.get(j).copied().unwrap_or(j);
                let lo = first.max(fj);
                let mut acc = t.get(j - first).copied().unwrap_or(0.0);
                if let Some(lj) = f.l.get(j) {
                    for p in lo..j {
                        acc -= t.get(p - first).copied().unwrap_or(0.0)
                            * lj.get(p - fj).copied().unwrap_or(0.0);
                    }
                    f.ops += (j - lo) as u64;
                }
                if let Some(slot) = t.get_mut(j - first) {
                    *slot = acc;
                }
                let dj = f.d.get(j).copied().unwrap_or(0.0);
                let ljk = if dj > 0.0 { acc / dj } else { 0.0 };
                if let Some(slot) = lk.get_mut(j - first) {
                    *slot = ljk;
                }
                dk -= acc * ljk;
                f.ops += 1;
            }
            if dk.is_nan() || dk <= drop_tolerance * gkk {
                dk = 0.0;
                lk.iter_mut().for_each(|v| *v = 0.0);
            }
            f.first.push(first);
            f.l.push(lk);
            f.d.push(dk);
        }
        f
    }

    /// Whether the row eliminated at position `k` was dropped.
    pub(crate) fn dropped_at(&self, k: usize) -> bool {
        self.d.get(k).is_none_or(|&d| d <= 0.0)
    }

    /// Solves `G y = b` over the kept rows (dropped rows get `y = 0` and
    /// their `b` is ignored). `b` and `y` are indexed by row, not position.
    pub(crate) fn solve(&mut self, b: &[f64]) -> Vec<f64> {
        let m = self.order.len();
        let mut z: Vec<f64> = self
            .order
            .iter()
            .map(|&r| b.get(r).copied().unwrap_or(0.0))
            .collect();
        self.solve_positions(&mut z, 0, m);
        let mut y = vec![0.0; b.len()];
        for (k, &r) in self.order.iter().enumerate() {
            if let Some(slot) = y.get_mut(r) {
                *slot = z.get(k).copied().unwrap_or(0.0);
            }
        }
        y
    }

    /// In-place solve in position space restricted to positions `lo..hi`
    /// (the leading block when `lo = 0`).
    fn solve_positions(&mut self, z: &mut [f64], lo: usize, hi: usize) {
        for k in lo..hi {
            if self.dropped_at(k) {
                if let Some(slot) = z.get_mut(k) {
                    *slot = 0.0;
                }
                continue;
            }
            let first = self.first.get(k).copied().unwrap_or(k).max(lo);
            let fk = self.first.get(k).copied().unwrap_or(k);
            let mut acc = z.get(k).copied().unwrap_or(0.0);
            if let Some(lk) = self.l.get(k) {
                for j in first..k {
                    acc -=
                        lk.get(j - fk).copied().unwrap_or(0.0) * z.get(j).copied().unwrap_or(0.0);
                }
            }
            self.ops += (k - first) as u64;
            if let Some(slot) = z.get_mut(k) {
                *slot = acc;
            }
        }
        for k in lo..hi {
            let d = self.d.get(k).copied().unwrap_or(0.0);
            if let Some(slot) = z.get_mut(k) {
                *slot = if d > 0.0 { *slot / d } else { 0.0 };
            }
        }
        for k in (lo..hi).rev() {
            let yk = z.get(k).copied().unwrap_or(0.0);
            let fk = self.first.get(k).copied().unwrap_or(k);
            let first = fk.max(lo);
            if let Some(lk) = self.l.get(k) {
                for j in first..k {
                    if let Some(slot) = z.get_mut(j) {
                        *slot -= lk.get(j - fk).copied().unwrap_or(0.0) * yk;
                    }
                }
            }
            self.ops += (k - first) as u64;
        }
    }

    /// Solves `G_B c = rhs` where `G_B` is the Gram matrix of the kept rows
    /// at positions `< end` (`rhs` indexed by position, length `end`).
    pub(crate) fn solve_prefix(&mut self, rhs: &[f64], end: usize) -> Vec<f64> {
        let mut z = rhs.to_vec();
        z.resize(end, 0.0);
        self.solve_positions(&mut z, 0, end);
        z
    }

    /// Selected inverse: `Z = G_B^+` (the inverse over kept rows, zero on
    /// dropped ones) on the envelope, by the Takahashi recurrence
    /// `Z_ik = delta_ik / d_i - sum_{p > i} L_pi Z_pk`. Entry `(k, j)`,
    /// `j <= k`, is `z[k][j - first[k]]`, defined for `j >= first[k]`.
    pub(crate) fn selected_inverse(&mut self) -> SelectedInverse {
        let m = self.order.len();
        // Column lists: positions p > i with first[p] <= i.
        let mut below: Vec<Vec<usize>> = vec![Vec::new(); m];
        for p in 0..m {
            let fp = self.first.get(p).copied().unwrap_or(p);
            for i in fp..p {
                if let Some(list) = below.get_mut(i) {
                    list.push(p);
                }
            }
        }
        let mut z: Vec<Vec<f64>> = (0..m)
            .map(|k| vec![0.0; k + 1 - self.first.get(k).copied().unwrap_or(k)])
            .collect();
        let first = self.first.clone();
        let get = |z: &[Vec<f64>], a: usize, b: usize| -> f64 {
            let (hi, lo) = if a >= b { (a, b) } else { (b, a) };
            let f = first.get(hi).copied().unwrap_or(hi);
            if lo < f {
                return 0.0;
            }
            z.get(hi)
                .and_then(|row| row.get(lo - f))
                .copied()
                .unwrap_or(0.0)
        };
        let l_at = |l: &[Vec<f64>], p: usize, i: usize| -> f64 {
            let f = first.get(p).copied().unwrap_or(p);
            if i < f {
                return 0.0;
            }
            l.get(p)
                .and_then(|row| row.get(i - f))
                .copied()
                .unwrap_or(0.0)
        };
        for i in (0..m).rev() {
            if self.dropped_at(i) {
                continue;
            }
            let col = below.get(i).cloned().unwrap_or_default();
            // Off-diagonal entries Z_ki, k in col.
            let mut values = Vec::with_capacity(col.len());
            for &k in &col {
                let mut acc = 0.0;
                for &p in &col {
                    acc -= l_at(&self.l, p, i) * get(&z, p, k);
                }
                self.ops += col.len() as u64;
                values.push(acc);
            }
            let mut diag = 1.0 / self.d.get(i).copied().unwrap_or(1.0);
            for (&p, &v) in col.iter().zip(&values) {
                diag -= l_at(&self.l, p, i) * v;
            }
            self.ops += col.len() as u64;
            for (&k, v) in col.iter().zip(values) {
                let f = first.get(k).copied().unwrap_or(k);
                if let Some(slot) = z.get_mut(k).and_then(|row| row.get_mut(i - f)) {
                    *slot = v;
                }
            }
            let f = first.get(i).copied().unwrap_or(i);
            if let Some(slot) = z.get_mut(i).and_then(|row| row.get_mut(i - f)) {
                *slot = diag;
            }
        }
        SelectedInverse {
            first,
            z,
            position: {
                let mut pos = vec![usize::MAX; self.order.len()];
                for (k, &r) in self.order.iter().enumerate() {
                    if let Some(slot) = pos.get_mut(r) {
                        *slot = k;
                    }
                }
                pos
            },
        }
    }
}

/// Envelope entries of `G_B^+` (see [`GramFactor::selected_inverse`]).
#[derive(Debug, Clone)]
pub(crate) struct SelectedInverse {
    first: Vec<usize>,
    z: Vec<Vec<f64>>,
    position: Vec<usize>,
}

impl SelectedInverse {
    /// `Z` between rows `a` and `b` (by row index); `None` outside the
    /// envelope.
    pub(crate) fn get(&self, a: usize, b: usize) -> Option<f64> {
        let (pa, pb) = (*self.position.get(a)?, *self.position.get(b)?);
        let (hi, lo) = if pa >= pb { (pa, pb) } else { (pb, pa) };
        let f = *self.first.get(hi)?;
        if lo < f {
            return None;
        }
        self.z.get(hi)?.get(lo - f).copied()
    }
}
