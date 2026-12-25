//! Rank, dependencies, and freedoms of a large sparse Jacobian by orthogonal
//! elimination over nested clusters.
//!
//! Unknowns are eliminated in minimum-degree order. The unknown `p` and its
//! neighbors `S` at that moment form a small dense *front*; the rows that
//! end there are reduced to at most `|S|` rows over `S`, which the front of
//! the next member of `S` takes over. A sketch of loosely coupled parts has
//! small fronts, so the cost is the sum of small dense blocks.
//!
//! Only Householder reflections touch the rows (each scaled to unit length
//! first), so distances are not squared: a dependency is seen at the same
//! relative tolerance ([`RANK_TOLERANCE`]) as by a dense orthogonal basis.
//!
//! * **Rank**: the unknowns that found a pivot row.
//! * **Dependencies**: a row reduced to zero is a relation between original
//!   rows; its coefficients are traced back through the reflections.
//! * **Freedoms**: the projector onto the null space is the covariance of a
//!   standard normal vector conditioned on `J x = 0`. Going up, each front
//!   also passes the squared norm of what it eliminated as a quadratic form
//!   over `S`; going down, each front gets a factor `M` with `M M^T` the
//!   projector restricted to its unknowns. Which unknowns are free is
//!   decided by the reflections alone, the form only sizes the motions.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use crate::kkt::SparseRow;
use crate::linalg::RANK_TOLERANCE;

/// Fronts wider than this are not attempted.
const MAX_FRONT: usize = 512;

/// A linear relation `sum_s c_s a_s = 0` between rows.
pub(crate) type Relation = BTreeMap<usize, f64>;

/// Dense row vectors.
type Rows = Vec<Vec<f64>>;

/// A reflection `I - 2 v v^T / (v^T v)` of the rows `start..`.
struct Reflection {
    start: usize,
    v: Vec<f64>,
    vv: f64,
}

impl Reflection {
    /// Maps column `col` of `rows[start..]` onto its first entry.
    fn new(rows: &Rows, start: usize, col: usize) -> Self {
        let mut v: Vec<f64> = rows
            .iter()
            .skip(start)
            .map(|r| r.get(col).copied().unwrap_or(0.0))
            .collect();
        let norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if let Some(first) = v.first_mut() {
            *first += if *first >= 0.0 { norm } else { -norm };
        }
        let vv = v.iter().map(|x| x * x).sum();
        Self { start, v, vv }
    }

    fn apply(&self, rows: &mut Rows) {
        if self.vv == 0.0 {
            return;
        }
        let width = rows.first().map_or(0, Vec::len);
        let mut sums = vec![0.0; width];
        for (row, &k) in rows.iter().skip(self.start).zip(&self.v) {
            if k != 0.0 {
                for (s, x) in sums.iter_mut().zip(row) {
                    *s += k * x;
                }
            }
        }
        let scale = 2.0 / self.vv;
        for (row, &k) in rows.iter_mut().skip(self.start).zip(&self.v) {
            if k != 0.0 {
                for (x, s) in row.iter_mut().zip(&sums) {
                    *x -= scale * k * s;
                }
            }
        }
    }

    fn apply_to(&self, y: &mut [f64]) {
        if self.vv == 0.0 {
            return;
        }
        let tail = y.iter().skip(self.start).zip(&self.v);
        let k = 2.0 * tail.map(|(a, b)| a * b).sum::<f64>() / self.vv;
        for (a, b) in y.iter_mut().skip(self.start).zip(&self.v) {
            *a -= k * b;
        }
    }
}

/// Triangularizes `rows[start..]` over the columns `from..`, taking the
/// largest remaining column first while it exceeds `tolerance`; returns the
/// row after the last pivot.
fn reduce(
    rows: &mut Rows,
    mut start: usize,
    from: usize,
    tolerance: f64,
    done: &mut Vec<Reflection>,
) -> usize {
    let width = rows.first().map_or(0, Vec::len);
    let mut open: Vec<usize> = (from..width).collect();
    while start < rows.len() && !open.is_empty() {
        let mut norms = vec![0.0; width];
        for row in rows.iter().skip(start) {
            for (n, x) in norms.iter_mut().zip(row) {
                *n += x * x;
            }
        }
        let norm = |c: usize| norms.get(c).copied().unwrap_or(0.0);
        let mut best = 0;
        for (k, &c) in open.iter().enumerate() {
            if open.get(best).is_some_and(|&b| norm(c) > norm(b)) {
                best = k;
            }
        }
        let col = open.remove(best);
        if norm(col).sqrt() <= tolerance {
            break;
        }
        let h = Reflection::new(rows, start, col);
        h.apply(rows);
        for row in rows.iter_mut().skip(start + 1) {
            if let Some(x) = row.get_mut(col) {
                *x = 0.0;
            }
        }
        done.push(h);
        start += 1;
    }
    start
}

/// Where a row of a front came from.
enum Origin {
    /// Row and the factor that made it a unit row.
    Row(usize, f64),
    /// Output row of an earlier front.
    Front(usize, usize),
}

struct Front {
    /// The eliminated unknown, then its neighbors in ascending order.
    vars: Vec<usize>,
    origins: Vec<Origin>,
    reflections: Vec<Reflection>,
    /// `x_p = -g . x_S`, plus `spread` times an independent unit normal
    /// (zero when a row determines `x_p`).
    g: Vec<f64>,
    spread: f64,
    /// No row determines the unknown.
    free: bool,
}

/// The analysis of one connected component.
pub(crate) struct Clusters {
    pub(crate) rank: usize,
    /// One relation per dependent row, in terms of original rows.
    pub(crate) relations: Vec<Relation>,
    /// Elimination position per unknown.
    position: Vec<usize>,
    /// Per position: the front's unknowns.
    shapes: Vec<Vec<usize>>,
    /// Per position: its factor `M`, one row per unknown (none at all when
    /// nothing is free).
    factors: Vec<Rows>,
}

/// Minimum-degree order and the neighbors of each unknown when it goes;
/// `None` if a front would be too wide.
fn order(rows: &[SparseRow], n: usize, couplings: &[Vec<usize>]) -> Option<Vec<Vec<usize>>> {
    let mut near: Vec<Vec<usize>> = vec![Vec::new(); n];
    for set in rows.iter().map(|r| &r.cols).chain(couplings) {
        if set.len() > MAX_FRONT {
            return None;
        }
        for &a in set {
            if let Some(list) = near.get_mut(a) {
                list.extend(set.iter().filter(|&&b| b != a));
            }
        }
    }
    for list in &mut near {
        list.sort_unstable();
        list.dedup();
    }
    let mut queue: BTreeSet<(usize, usize)> =
        near.iter().enumerate().map(|(i, s)| (s.len(), i)).collect();
    let mut out = Vec::with_capacity(n);
    let mut merged = Vec::new();
    while let Some((degree, p)) = queue.pop_first() {
        if degree >= MAX_FRONT {
            return None;
        }
        let list = std::mem::take(near.get_mut(p)?);
        for &i in &list {
            let set = near.get_mut(i)?;
            let before = set.len();
            union(set, &list, [i, p], &mut merged);
            std::mem::swap(set, &mut merged);
            if set.len() != before {
                queue.remove(&(before, i));
                queue.insert((set.len(), i));
            }
        }
        let mut vars = vec![p];
        vars.extend(list);
        out.push(vars);
    }
    Some(out)
}

/// `out = a ∪ b`, both ascending, without the members of `skip`.
fn union(a: &[usize], b: &[usize], skip: [usize; 2], out: &mut Vec<usize>) {
    out.clear();
    out.reserve(a.len() + b.len());
    let mut rest = a.iter().copied().peekable();
    for &v in b {
        while let Some(u) = rest.next_if(|&u| u < v) {
            out.push(u);
        }
        rest.next_if_eq(&v);
        out.push(v);
    }
    out.extend(rest);
    out.retain(|v| !skip.contains(v));
}

/// Columns of the unknowns `from` in the front `to`, which holds them all.
fn columns(from: &[usize], to: &[usize]) -> Option<Vec<usize>> {
    from.iter().map(|&v| column(to, v)).collect()
}

/// A row whose entries belong into the given columns of `width`.
fn widen(row: &[f64], at: &[usize], width: usize) -> Vec<f64> {
    let mut out = vec![0.0; width];
    for (x, &c) in row.iter().zip(at) {
        if let Some(slot) = out.get_mut(c) {
            *slot = *x;
        }
    }
    out
}

/// Column of an unknown in a front.
fn column(vars: &[usize], v: usize) -> Option<usize> {
    if vars.first() == Some(&v) {
        return Some(0);
    }
    let k = vars.get(1..)?.binary_search(&v).ok()?;
    Some(k + 1)
}

/// What a front hands to the front of its first remaining unknown: row
/// index there and entries over the remaining unknowns.
type Passed = Vec<(usize, Vec<f64>)>;

/// The relation behind row `i` of front `k`, which was reduced to zero:
/// entries below the rank tolerance are rounding and left out.
fn trace(fronts: &[Front], k: usize, i: usize) -> Option<Relation> {
    let unit = |k: usize| {
        let front = fronts.get(k)?;
        Some(vec![0.0; front.origins.len()])
    };
    let mut open: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    let mut first = unit(k)?;
    *first.get_mut(i)? = 1.0;
    open.insert(k, first);
    let mut found: Vec<(usize, f64, f64)> = Vec::new();
    while let Some((k, mut y)) = open.pop_last() {
        let front = fronts.get(k)?;
        for h in front.reflections.iter().rev() {
            h.apply_to(&mut y);
        }
        for (origin, &c) in front.origins.iter().zip(&y) {
            match *origin {
                Origin::Row(r, scale) => found.push((r, c, c * scale)),
                Origin::Front(child, row) if c != 0.0 => {
                    let list = match open.entry(child) {
                        Entry::Occupied(e) => e.into_mut(),
                        Entry::Vacant(e) => e.insert(unit(child)?),
                    };
                    *list.get_mut(row)? = c;
                }
                Origin::Front(..) => {}
            }
        }
    }
    let most = found.iter().fold(0.0_f64, |m, f| m.max(f.1.abs()));
    let kept = found
        .into_iter()
        .filter(|f| f.1.abs() > RANK_TOLERANCE * most);
    Some(kept.map(|(r, _, c)| (r, c)).collect())
}

/// The null-space factor of every front, last eliminated first.
fn descend(fronts: &[Front], parents: &[Option<usize>]) -> Option<Vec<Rows>> {
    let mut factors: Vec<Rows> = vec![Vec::new(); fronts.len()];
    for (k, front) in fronts.iter().enumerate().rev() {
        let rest = front.vars.get(1..)?;
        let mut m: Rows = vec![Vec::new()];
        if let Some(parent) = *parents.get(k)? {
            let above = factors.get(parent)?;
            for c in columns(rest, &fronts.get(parent)?.vars)? {
                m.push(above.get(c)?.clone());
            }
        }
        let width = m.get(1).map_or(0, Vec::len);
        let mut lead = vec![0.0; width];
        for (g, row) in front.g.iter().zip(m.iter().skip(1)) {
            for (x, y) in lead.iter_mut().zip(row) {
                *x -= g * y;
            }
        }
        *m.first_mut()? = lead;
        if front.free {
            for row in m.iter_mut().skip(1) {
                row.push(0.0);
            }
            m.first_mut()?.push(front.spread);
        }
        let width = m.first()?.len();
        if width > 2 * front.vars.len() {
            // M^T = Q R, so M M^T = R^T R.
            let transposed = |m: &Rows, width: usize| -> Rows {
                (0..width)
                    .map(|c| m.iter().map(|r| r.get(c).copied().unwrap_or(0.0)).collect())
                    .collect()
            };
            let mut t = transposed(&m, width);
            let end = reduce(&mut t, 0, 0, 0.0, &mut Vec::new());
            t.truncate(end);
            m = transposed(&t, front.vars.len());
        }
        *factors.get_mut(k)? = m;
    }
    Some(factors)
}

impl Clusters {
    /// Analyses `rows` over `n` unknowns; every set in `couplings` ends up
    /// inside one front, so that [`Clusters::null`] knows its entries.
    /// `None` when the component is too densely coupled for small fronts.
    pub(crate) fn new(rows: &[SparseRow], n: usize, couplings: &[Vec<usize>]) -> Option<Self> {
        let shapes = order(rows, n, couplings)?;
        let mut position = vec![usize::MAX; n];
        for (k, vars) in shapes.iter().enumerate() {
            *position.get_mut(*vars.first()?)? = k;
        }
        let first = |vars: &[usize]| {
            let at = |v: &usize| position.get(*v).copied();
            vars.iter().filter_map(at).min()
        };
        let mut own: Vec<Vec<usize>> = vec![Vec::new(); n];
        let mut relations: Vec<Relation> = Vec::new();
        for (r, row) in rows.iter().enumerate() {
            match first(&row.cols) {
                Some(k) if row.norm2() > 0.0 => own.get_mut(k)?.push(r),
                // A vanishing row depends on nothing.
                _ => relations.push(Relation::from([(r, 1.0)])),
            }
        }
        let parents: Vec<Option<usize>> = shapes
            .iter()
            .map(|vars| first(vars.get(1..).unwrap_or(&[])))
            .collect();
        let mut children: Vec<Vec<usize>> = vec![Vec::new(); n];
        for (k, parent) in parents.iter().enumerate() {
            if let Some(list) = parent.and_then(|p| children.get_mut(p)) {
                list.push(k);
            }
        }
        let mut passed: Vec<Passed> = Vec::with_capacity(n);
        let mut fronts: Vec<Front> = Vec::with_capacity(n);
        let mut rank = 0;
        for (k, vars) in shapes.into_iter().enumerate() {
            let mut front = Front {
                vars,
                origins: Vec::new(),
                reflections: Vec::new(),
                g: Vec::new(),
                spread: 0.0,
                free: false,
            };
            let vars = &front.vars;
            let mut block: Rows = Vec::new();
            for &r in own.get(k)? {
                let row = rows.get(r)?;
                let scale = 1.0 / row.norm2().sqrt();
                let vals: Vec<f64> = row.vals.iter().map(|v| v * scale).collect();
                front.origins.push(Origin::Row(r, scale));
                block.push(widen(&vals, &columns(&row.cols, vars)?, vars.len()));
            }
            for &c in children.get(k)? {
                let to = columns(fronts.get(c)?.vars.get(1..)?, vars)?;
                for (i, row) in std::mem::take(passed.get_mut(c)?) {
                    front.origins.push(Origin::Front(c, i));
                    block.push(widen(&row, &to, vars.len()));
                }
            }
            let (out, dependent) = front.eliminate(&mut block)?;
            rank += usize::from(!front.free);
            passed.push(out);
            fronts.push(front);
            for i in dependent {
                relations.push(trace(&fronts, k, i)?);
            }
        }
        let mut factors = Vec::new();
        if rank < n {
            size_motions(&mut fronts, &children)?;
            factors = descend(&fronts, &parents)?;
        }
        Some(Self {
            rank,
            relations,
            position,
            shapes: fronts.into_iter().map(|f| f.vars).collect(),
            factors,
        })
    }

    /// Entry of the projector onto the null space between two unknowns of
    /// one coupling (or one row); zero for a pair that shares no front.
    pub(crate) fn null(&self, a: usize, b: usize) -> f64 {
        let entry = || {
            let k = *self.position.get(a)?.min(self.position.get(b)?);
            let (vars, m) = (self.shapes.get(k)?, self.factors.get(k)?);
            let (p, q) = (m.get(column(vars, a)?)?, m.get(column(vars, b)?)?);
            Some(p.iter().zip(q).map(|(x, y)| x * y).sum())
        };
        entry().unwrap_or(0.0)
    }
}

impl Front {
    /// Eliminates the front's unknown from its rows. Returns what is left
    /// over the other unknowns and which rows became zero.
    fn eliminate(&mut self, block: &mut Rows) -> Option<(Passed, std::ops::Range<usize>)> {
        let lead = block.iter().filter_map(|r| r.first());
        self.free = lead.map(|x| x * x).sum::<f64>().sqrt() <= RANK_TOLERANCE;
        let skip = usize::from(!self.free);
        if !self.free {
            let h = Reflection::new(block, 0, 0);
            h.apply(block);
            self.reflections.push(h);
            let pivot = block.first()?;
            let lead = *pivot.first()?;
            self.g = pivot.iter().skip(1).map(|x| x / lead).collect();
        }
        let width = self.vars.len() - 1;
        let mut end = block.len();
        // Reducing waits until it halves the rows, which spreads its cost.
        if end - skip > 2 * width {
            end = reduce(block, skip, 1, RANK_TOLERANCE, &mut self.reflections);
        }
        let kept = block.iter_mut().enumerate().take(end).skip(skip);
        let out = kept
            .map(|(i, row)| {
                let mut row = std::mem::take(row);
                row.remove(0);
                (i, row)
            })
            .collect();
        Some((out, end..block.len()))
    }
}

/// Fills in how each free unknown follows the remaining ones when the norm
/// is least, and its spread around that: going up, every front adds the
/// squared norm of its unknown to a quadratic form over the others.
fn size_motions(fronts: &mut [Front], children: &[Vec<usize>]) -> Option<()> {
    let mut forms: Vec<Rows> = vec![Vec::new(); fronts.len()];
    for (k, below) in children.iter().enumerate() {
        let vars = &fronts.get(k)?.vars;
        let mut form = vec![vec![0.0; vars.len()]; vars.len()];
        // The unknown itself; the others' own parts are added at theirs.
        *form.first_mut()?.first_mut()? = 1.0;
        for &c in below {
            let to = columns(fronts.get(c)?.vars.get(1..)?, vars)?;
            for (row, &i) in std::mem::take(forms.get_mut(c)?).iter().zip(&to) {
                let into = form.get_mut(i)?;
                for (x, &j) in row.iter().zip(&to) {
                    *into.get_mut(j)? += x;
                }
            }
        }
        let front = fronts.get_mut(k)?;
        let top = form.remove(0);
        let own = *top.first()?;
        if front.free {
            front.g = top.iter().skip(1).map(|x| x / own).collect();
            front.spread = 1.0 / own.sqrt();
        }
        // The form at x_p = -g . x_S.
        for ((row, &gi), &ei) in form.iter_mut().zip(&front.g).zip(top.iter().skip(1)) {
            row.remove(0);
            for ((x, &gj), &ej) in row.iter_mut().zip(&front.g).zip(top.iter().skip(1)) {
                *x += gi * gj * own - (gi * ej + gj * ei);
            }
        }
        *forms.get_mut(k)? = form;
    }
    Some(())
}
