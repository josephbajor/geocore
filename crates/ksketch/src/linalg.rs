//! Dense deterministic linear algebra: minimum-norm least squares through a
//! complete orthogonal decomposition, and an incremental row-space basis for
//! rank diagnostics.
//!
//! Matrices are stored column-major as `Vec<Vec<f64>>` (one `Vec` per
//! column). All loops run in fixed index order; nothing depends on hashing,
//! threads, or platform math beyond IEEE `sqrt`.

/// Relative pivot threshold of the column-pivoted QR used for solver steps:
/// a remaining column norm `<= STEP_RANK_TOLERANCE * |R[0][0]|` ends the
/// numerical rank.
pub const STEP_RANK_TOLERANCE: f64 = 1e-11;

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

/// A Householder reflector `I - 2 v v^T / (v^T v)` acting on indices
/// `start..` of a vector.
struct Reflector {
    start: usize,
    v: Vec<f64>,
    vv: f64,
}

impl Reflector {
    /// Builds the reflector mapping `x[start..]` onto `alpha * e_start` and
    /// returns `alpha`. `alpha = -sign(x_start) * |x|` with `sign(0) = +1`.
    fn new(x: &[f64], start: usize) -> (Self, f64) {
        let tail = x.get(start..).unwrap_or(&[]);
        let n = norm(tail);
        let x0 = tail.first().copied().unwrap_or(0.0);
        let alpha = if x0 >= 0.0 { -n } else { n };
        let mut v = tail.to_vec();
        if let Some(first) = v.first_mut() {
            *first -= alpha;
        }
        let vv = dot(&v, &v);
        (Self { start, v, vv }, alpha)
    }

    fn apply(&self, y: &mut [f64]) {
        if self.vv == 0.0 {
            return;
        }
        let Some(tail) = y.get_mut(self.start..) else {
            return;
        };
        let k = 2.0 * dot(&self.v, tail) / self.vv;
        for (t, v) in tail.iter_mut().zip(&self.v) {
            *t -= k * v;
        }
    }
}

/// Solves `min |x|` over the minimizers of `|A x - b|` for an `m x n`
/// column-major `A`. Returns the solution and the numerical rank.
///
/// Column-pivoted Householder QR (`A P = Q R`); the pivot is the remaining
/// column of largest norm, recomputed exactly each step, ties broken toward
/// the smallest column index. The trailing block below rank is discarded
/// ([`STEP_RANK_TOLERANCE`]); `[R11 R12]` is then reduced by a second
/// Householder QR of its transpose (complete orthogonal decomposition) and
/// the minimum-norm solution is assembled.
#[cfg(test)]
pub fn min_norm_lstsq(columns: &[Vec<f64>], b: &[f64]) -> (Vec<f64>, usize) {
    let (x, rank, _) = min_norm_lstsq_counted(columns, b);
    (x, rank)
}

/// [`min_norm_lstsq`] that also returns its multiply-add count.
pub(crate) fn min_norm_lstsq_counted(columns: &[Vec<f64>], b: &[f64]) -> (Vec<f64>, usize, u64) {
    let n = columns.len();
    let mut ops: u64 = 0;
    let m = b.len();
    let mut a: Vec<Vec<f64>> = columns.to_vec();
    let mut rhs = b.to_vec();
    let mut perm: Vec<usize> = (0..n).collect();
    let mut rank = 0;
    let mut first_norm = 0.0;
    for k in 0..n.min(m) {
        let mut best = k;
        let mut best_norm = -1.0;
        for (j, col) in a.iter().enumerate().skip(k) {
            let cn = norm(col.get(k..).unwrap_or(&[]));
            if cn > best_norm {
                best_norm = cn;
                best = j;
            }
        }
        if k == 0 {
            first_norm = best_norm;
        }
        // Pivot search plus one reflector applied to the trailing block.
        ops += 2 * ((n - k) * (m - k)) as u64;
        if best_norm <= 0.0 || best_norm <= STEP_RANK_TOLERANCE * first_norm {
            break;
        }
        a.swap(k, best);
        perm.swap(k, best);
        let Some(pivot_col) = a.get(k) else { break };
        let (h, alpha) = Reflector::new(pivot_col, k);
        for col in a.iter_mut().skip(k + 1) {
            h.apply(col);
        }
        h.apply(&mut rhs);
        if let Some(col) = a.get_mut(k) {
            for (i, entry) in col.iter_mut().enumerate().skip(k) {
                *entry = if i == k { alpha } else { 0.0 };
            }
        }
        rank = k + 1;
    }
    let z = solve_trapezoid(&a, &rhs, rank);
    ops += (rank * rank * n) as u64;
    let mut x = vec![0.0; n];
    for (k, &p) in perm.iter().enumerate() {
        if let (Some(slot), Some(&value)) = (x.get_mut(p), z.get(k)) {
            *slot = value;
        }
    }
    (x, rank, ops)
}

/// Minimum-norm solution of `T z = c`, `T = [R11 R12]` the first `rank` rows
/// of the (pivoted) upper-trapezoidal factor stored in `a`.
fn solve_trapezoid(a: &[Vec<f64>], c: &[f64], rank: usize) -> Vec<f64> {
    let n = a.len();
    // Rows of T become columns of T^T (n x rank).
    let mut tt: Vec<Vec<f64>> = (0..rank)
        .map(|i| {
            a.iter()
                .map(|col| col.get(i).copied().unwrap_or(0.0))
                .collect()
        })
        .collect();
    let mut reflectors = Vec::with_capacity(rank);
    for k in 0..rank {
        let Some(col) = tt.get(k) else { break };
        let (h, alpha) = Reflector::new(col, k);
        for later in tt.iter_mut().skip(k + 1) {
            h.apply(later);
        }
        if let Some(col) = tt.get_mut(k) {
            for (i, entry) in col.iter_mut().enumerate().skip(k) {
                *entry = if i == k { alpha } else { 0.0 };
            }
        }
        reflectors.push(h);
    }
    // T^T = Z [S; 0] with S upper triangular, so T = [S^T 0] Z^T and
    // S^T w = c is a forward substitution.
    let mut w = vec![0.0; rank];
    for i in 0..rank {
        let mut acc = c.get(i).copied().unwrap_or(0.0);
        for j in 0..i {
            // (S^T)[i][j] = S[j][i] = tt[i][j]
            let sji = tt.get(i).and_then(|col| col.get(j)).copied().unwrap_or(0.0);
            acc -= sji * w.get(j).copied().unwrap_or(0.0);
        }
        let sii = tt.get(i).and_then(|col| col.get(i)).copied().unwrap_or(0.0);
        if let Some(slot) = w.get_mut(i) {
            *slot = if sii != 0.0 { acc / sii } else { 0.0 };
        }
    }
    let mut z = vec![0.0; n];
    for (slot, value) in z.iter_mut().zip(&w) {
        *slot = *value;
    }
    for h in reflectors.iter().rev() {
        h.apply(&mut z);
    }
    z
}

/// Relative tolerance of the diagnostic rank test: a row whose component
/// orthogonal to the current basis is `<= RANK_TOLERANCE * |row|` is
/// dependent.
pub const RANK_TOLERANCE: f64 = 1e-7;

/// An orthonormal basis of a row space, grown one row at a time
/// (modified Gram-Schmidt, applied twice for stability).
#[cfg(test)]
#[derive(Debug, Clone, Default)]
pub struct RowBasis {
    vectors: Vec<Vec<f64>>,
}

#[cfg(test)]
impl RowBasis {
    /// Number of basis vectors (the rank so far).
    pub fn rank(&self) -> usize {
        self.vectors.len()
    }

    fn residual(&self, row: &[f64]) -> Vec<f64> {
        let mut r = row.to_vec();
        for _ in 0..2 {
            for b in &self.vectors {
                let k = dot(b, &r);
                for (ri, bi) in r.iter_mut().zip(b) {
                    *ri -= k * bi;
                }
            }
        }
        r
    }

    /// Whether `row` lies in the span (within [`RANK_TOLERANCE`]).
    pub fn contains(&self, row: &[f64]) -> bool {
        let n0 = norm(row);
        n0 == 0.0 || norm(&self.residual(row)) <= RANK_TOLERANCE * n0
    }

    /// Adds `row`; returns `true` if it increased the rank.
    pub fn add(&mut self, row: &[f64]) -> bool {
        let n0 = norm(row);
        if n0 == 0.0 {
            return false;
        }
        let r = self.residual(row);
        let nr = norm(&r);
        if nr <= RANK_TOLERANCE * n0 {
            return false;
        }
        self.vectors.push(r.iter().map(|v| v / nr).collect());
        true
    }
}

/// An orthonormal row basis that also tracks how each basis vector is
/// combined from the accepted rows, so a dependent row can be expressed
/// through the accepted rows (its fundamental circuit).
#[derive(Debug, Clone, Default)]
pub(crate) struct TrackedBasis {
    vectors: Vec<Vec<f64>>,
    /// `trans[t][s]`: coefficient of accepted row `s` in basis vector `t`.
    trans: Vec<Vec<f64>>,
    accepted: usize,
}

impl TrackedBasis {
    /// Number of basis vectors (the rank so far).
    pub(crate) fn rank(&self) -> usize {
        self.vectors.len()
    }

    /// Basis vectors (orthonormal).
    pub(crate) fn vectors(&self) -> &[Vec<f64>] {
        &self.vectors
    }

    /// Adds `row` if it raises the rank (relative tolerance `tol`) and
    /// returns `None`; otherwise returns the coefficients `c` (over the
    /// accepted rows, in acceptance order) with `row ~ sum c_s row_s`.
    pub(crate) fn add(&mut self, row: &[f64], tol: f64) -> Option<Vec<f64>> {
        let n0 = norm(row);
        let mut r = row.to_vec();
        let mut coef = vec![0.0; self.vectors.len()];
        if n0 > 0.0 {
            for _ in 0..2 {
                for (b, c) in self.vectors.iter().zip(coef.iter_mut()) {
                    let k = dot(b, &r);
                    for (ri, bi) in r.iter_mut().zip(b) {
                        *ri -= k * bi;
                    }
                    *c += k;
                }
            }
        }
        let mut combined = vec![0.0; self.accepted];
        for (t, c) in self.trans.iter().zip(&coef) {
            for (out, v) in combined.iter_mut().zip(t) {
                *out += c * v;
            }
        }
        let nr = norm(&r);
        if n0 == 0.0 || nr <= tol * n0 {
            return Some(combined);
        }
        let mut t: Vec<f64> = combined.iter().map(|v| -v / nr).collect();
        t.push(1.0 / nr);
        self.vectors.push(r.iter().map(|v| v / nr).collect());
        self.trans.push(t);
        self.accepted += 1;
        None
    }
}
