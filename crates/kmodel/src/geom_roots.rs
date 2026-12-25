//! Certified isolation of the points where a curve crosses a surface.
//!
//! The surface's implicit function `F` (zero exactly on the surface) is
//! composed with the curve's parameterization, `f(t) = F(c(t))`, and the
//! parameter range is subdivided with interval enclosures of `f` and `f'`:
//!
//! * a piece whose enclosure of `f` excludes zero holds no root (certified);
//! * a piece whose enclosure of `f'` excludes zero is strictly monotone and
//!   holds at most one root (certified);
//! * any other piece is split, down to a width floor below which the
//!   configuration is a near-double root (a tangency) and is refused.
//!
//! Adjacent monotone pieces with the same slope sign are merged (the union
//! is monotone), so a root sitting exactly on a split point is counted once.
//! A run holds a root iff the certified signs at its two ends differ; the
//! root is then refined by bisection. No root can be missed, and every
//! reported root is isolated.

use crate::geom::{Fr, Surface};
use crate::geom_track::{Path, wrap};
use crate::numeric::{EPS_OFF, EPS_ON, IVec3, Mag, iabs, ipt, ispan, same_point};
use kgeom::vec::Vec3;

/// One cell of a region of interest: the points inside every one of its
/// boxes, each given in the local coordinates of its frame (`None`: model
/// coordinates). A region is a union of cells; boxes in a frame attached to
/// the geometry (a support's axis or plane) stay tight however the model is
/// placed, where model-axis boxes of tilted geometry grow.
pub type Cell = Vec<(Option<Fr>, (Vec3, Vec3))>;

/// Initial number of uniform pieces.
const START: usize = 32;
/// Width floor of a piece, relative to the range.
const MIN_REL_WIDTH: f64 = 1e-11;
/// Work cap on the number of pieces examined.
pub const MAX_PIECES: usize = 40_000;
/// Work cap of a first, quick attempt whose failure is retried with more
/// information (see `crate::boolean::events`).
pub const QUICK_PIECES: usize = 2_000;

#[derive(Debug, Clone, Copy)]
enum Piece {
    /// No root; certified sign of `f` over the piece.
    Excluded(i8),
    /// Strictly monotone; certified sign of `f'`.
    Monotone(i8),
}

/// Certified sign of `f` at one parameter, `None` within the enclosure.
fn sign_at(c: &impl Path, s: &Surface, t: f64) -> Option<i8> {
    let f = s.implicit(c.ieval(ipt(t))).0;
    if f.lo() > 0.0 {
        Some(1)
    } else if f.hi() < 0.0 {
        Some(-1)
    } else {
        None
    }
}

/// Parameters in `[t0, t1]` where `c` crosses `s`, or `None` when a root
/// cannot be isolated (a tangency or a near-double root). For closed curves
/// pass the full period; roots are then reported in `[0, period)`.
pub fn curve_surface_roots(c: &impl Path, s: &Surface, t0: f64, t1: f64) -> Option<Vec<f64>> {
    if !t0.is_finite() || !t1.is_finite() || t1 <= t0 {
        return None;
    }
    isolate(c, s, t0, t1, whole(c, t0, t1), MAX_PIECES)
}

/// The period when `[t0, t1]` is exactly one of a closed curve.
fn whole(c: &impl Path, t0: f64, t1: f64) -> Option<f64> {
    c.period().filter(|p| (t1 - t0 - p).abs() <= 1e-12)
}

/// Root isolation over `[t0, t1]`; a `period` joins the ends periodically.
fn isolate(
    c: &impl Path,
    s: &Surface,
    t0: f64,
    t1: f64,
    period: Option<f64>,
    budget: usize,
) -> Option<Vec<f64>> {
    let closed = period.is_some();
    let min_w = MIN_REL_WIDTH * (t1 - t0);
    let mut stack: Vec<(f64, f64)> = (0..START)
        .rev()
        .map(|k| {
            let a = t0 + (t1 - t0) * (k as f64) / (START as f64);
            let b = if k + 1 == START {
                t1
            } else {
                t0 + (t1 - t0) * ((k + 1) as f64) / (START as f64)
            };
            (a, b)
        })
        .collect();
    let mut pieces: Vec<(f64, f64, Piece)> = Vec::new();
    let mut seen = 0usize;
    while let Some((a, b)) = stack.pop() {
        seen += 1;
        if seen > budget {
            return None;
        }
        let j = c.jet(a, b);
        let (f, g) = s.implicit(j.span);
        let d = g.dot(j.rate);
        // The centred form `F(c(m)) + F'·[−w/2, w/2]` is far tighter than
        // the direct enclosure where `F` is small and flat (high-order
        // contacts); both enclose `F` over the piece.
        let m = 0.5 * (a + b);
        let half = 0.5 * (b - a);
        let centred = s.implicit(j.mid).0 + d * ispan(-half, half);
        let (lo, hi) = (f.lo().max(centred.lo()), f.hi().min(centred.hi()));
        if lo > 0.0 {
            pieces.push((a, b, Piece::Excluded(1)));
            continue;
        }
        if hi < 0.0 {
            pieces.push((a, b, Piece::Excluded(-1)));
            continue;
        }
        if d.lo() > 0.0 {
            pieces.push((a, b, Piece::Monotone(1)));
            continue;
        }
        if d.hi() < 0.0 {
            pieces.push((a, b, Piece::Monotone(-1)));
            continue;
        }
        if b - a <= min_w {
            return None;
        }
        // Depth-first in parameter order: push the right half first.
        stack.push((m, b));
        stack.push((a, m));
    }
    // The stack discipline emits pieces in increasing parameter order.
    let n = pieces.len();
    if n == 0 {
        return Some(Vec::new());
    }
    // Maximal runs of adjacent monotone pieces with one slope sign.
    let mut runs: Vec<(f64, f64, usize, usize)> = Vec::new(); // (a, b, first, last)
    let mut i = 0;
    while i < n {
        if let Piece::Monotone(ds) = pieces[i].2 {
            let mut j = i;
            while j + 1 < n && matches!(pieces[j + 1].2, Piece::Monotone(e) if e == ds) {
                j += 1;
            }
            runs.push((pieces[i].0, pieces[j].1, i, j));
            i = j + 1;
        } else {
            i += 1;
        }
    }
    // On a closed curve the first and last runs may be one run across the
    // parameter origin.
    let mut wrap_join = false;
    if closed && runs.len() >= 2 {
        let (first, last) = (runs[0], runs[runs.len() - 1]);
        if first.2 == 0
            && last.3 == n - 1
            && matches!((pieces[0].2, pieces[n - 1].2), (Piece::Monotone(a), Piece::Monotone(b)) if a == b)
        {
            wrap_join = true;
        }
    } else if closed && runs.len() == 1 && runs[0].2 == 0 && runs[0].3 == n - 1 {
        // Monotone over the whole period: impossible for a periodic `f`.
        return None;
    }
    if wrap_join {
        let last = runs.pop()?;
        runs[0].0 = last.0 - period?;
        runs[0].2 = last.2;
    }
    // Sign at a run end: certified directly, or from the excluded piece on
    // the other side; a neighbouring run of opposite slope means a near
    // extremum at zero (tangency).
    let neighbour = |idx: usize, left: bool| -> Option<Piece> {
        if left {
            if idx > 0 {
                Some(pieces[idx - 1].2)
            } else if closed {
                Some(pieces[n - 1].2)
            } else {
                None
            }
        } else if idx + 1 < n {
            Some(pieces[idx + 1].2)
        } else if closed {
            Some(pieces[0].2)
        } else {
            None
        }
    };
    let end_sign = |t: f64, idx: usize, left: bool| -> Option<i8> {
        if let Some(sg) = sign_at(c, s, t) {
            return Some(sg);
        }
        match neighbour(idx, left) {
            Some(Piece::Excluded(sg)) => Some(sg),
            _ => None,
        }
    };
    let mut roots = Vec::new();
    for &(a, b, first, last) in &runs {
        let sa = end_sign(a, first, true)?;
        let sb = end_sign(b, last, false)?;
        if sa == sb {
            continue;
        }
        let (mut lo, mut hi) = (a, b);
        for _ in 0..200 {
            let m = 0.5 * (lo + hi);
            if m <= lo || m >= hi {
                break;
            }
            match sign_at(c, s, m) {
                Some(sg) if sg == sa => lo = m,
                Some(_) => hi = m,
                None => {
                    lo = m;
                    hi = m;
                    break;
                }
            }
        }
        let t = 0.5 * (lo + hi);
        roots.push(period.map_or(t, |p| wrap(t, p)));
    }
    roots.sort_by(f64::total_cmp);
    // Two crossings neither the same point nor apart, or between which the
    // curve stays on the surface within the resolution, are a contact that
    // rounding or a depth below resolution split: as undecided as a double
    // root that isolation could not split.
    let pair = |a: f64, b: f64| {
        let m = c.eval(0.5 * (a + b));
        same_point(c.eval(a), c.eval(b)) == Mag::Ambiguous
            || iabs(s.signed_dist(m)).hi() <= 0.5 * EPS_ON
    };
    let around = || match (closed, roots.first(), roots.last()) {
        (true, Some(&a), Some(&b)) if roots.len() > 1 => pair(b, a + (t1 - t0)),
        _ => false,
    };
    if roots.windows(2).any(|w| pair(w[0], w[1])) || around() {
        return None;
    }
    Some(roots)
}

/// A root reported by [`curve_surface_roots_at`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Root {
    /// An isolated crossing at this parameter.
    Isolated(f64),
    /// The known contact with this index: on a certified core around it
    /// the curve stays within half the coincidence threshold of the
    /// surface, so every root there is that contact.
    Known(usize),
}

/// Roots of `c` on `s` over `[t0, t1]` when some are contacts at the known
/// parameters `known` (points certified on both the curve and the surface,
/// typically tangential, where plain isolation meets a double root), and
/// only roots inside the region `relevant` (a union of [`Cell`]s) matter
/// (all of them when empty).
///
/// Around each known parameter a *core* `[t − h, t + h]` is certified by a
/// mean-value bound: `|F(c(t'))| ≤ |F(c(t))| + max|F'|·h` over the core,
/// converted to a distance by a certified lower bound of the gradient
/// along the surface normal over the core's box inflated by `EPS_ON`. A
/// core is accepted when the whole of it lies within `EPS_ON / 2` of the
/// surface: every root inside is the known contact. Parameter pieces whose
/// curve enclosure misses every relevant cell (some box of each, inflated
/// by `EPS_OFF`) are cut out too, unreported. Without cuts this is plain isolation. The gaps
/// between cuts are isolated as open
/// ranges, so the signs at cut ends must be certified; anything else
/// returns `None`. `reach` is the largest core half-length tried, in model
/// units; `budget` caps the pieces of each isolated range.
pub fn curve_surface_roots_at(
    c: &impl Path,
    s: &Surface,
    (t0, t1): (f64, f64),
    known: &[f64],
    reach: f64,
    relevant: &[Cell],
    budget: usize,
) -> Option<Vec<Root>> {
    if !t0.is_finite() || !t1.is_finite() || t1 <= t0 {
        return None;
    }
    let period = whole(c, t0, t1);
    // Cuts `(lo, hi, known indices)` in increasing order, merged where they
    // overlap or touch.
    let mut raw: Vec<(f64, f64, Option<usize>)> = Vec::new();
    for (i, &t) in known.iter().enumerate() {
        let t = period.map_or(t, |p| t0 + wrap(t - t0, p));
        if !(t >= t0 && t <= t1) {
            continue;
        }
        let h = contact_core(c, s, t, reach)?;
        raw.push((t - h, t + h, Some(i)));
    }
    if !relevant.is_empty() {
        irrelevant(c, t0, t1, relevant, &mut raw);
    }
    if raw.is_empty() {
        return Some(
            isolate(c, s, t0, t1, period, budget)?
                .into_iter()
                .map(Root::Isolated)
                .collect(),
        );
    }
    raw.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let mut cuts: Vec<(f64, f64, Vec<usize>)> = Vec::new();
    for (lo, hi, i) in raw {
        match cuts.last_mut() {
            Some(last) if lo <= last.1 => {
                last.1 = last.1.max(hi);
                last.2.extend(i);
            }
            _ => cuts.push((lo, hi, i.into_iter().collect())),
        }
    }
    if let Some(p) = period
        && cuts.len() >= 2
    {
        let n = cuts.len();
        if cuts[n - 1].1 - p >= cuts[0].0 {
            let last = cuts.pop()?;
            cuts[0].0 = cuts[0].0.min(last.0 - p);
            cuts[0].1 = cuts[0].1.max(last.1 - p);
            cuts[0].2.extend(last.2);
        }
    }
    let mut gaps: Vec<(f64, f64)> = Vec::new();
    if let Some(p) = period {
        if cuts[0].1 - cuts[0].0 < p {
            for k in 0..cuts.len() {
                let next = if k + 1 < cuts.len() {
                    cuts[k + 1].0
                } else {
                    cuts[0].0 + p
                };
                gaps.push((cuts[k].1, next));
            }
        }
    } else {
        let mut a = t0;
        for cut in &cuts {
            gaps.push((a, cut.0));
            a = cut.1;
        }
        gaps.push((a, t1));
    }
    let mut out: Vec<Root> = Vec::new();
    for (a, b) in gaps {
        if b <= a {
            continue;
        }
        for t in isolate(c, s, a, b, None, budget)? {
            out.push(Root::Isolated(period.map_or(t, |p| wrap(t, p))));
        }
    }
    for cut in cuts {
        out.extend(cut.2.into_iter().map(Root::Known));
    }
    Some(out)
}

/// A curve, the frame it is given in, and a box in that frame.
type Framed<P> = (P, Option<Fr>, (Vec3, Vec3));

/// The boxes of cells a curve is tested against.
struct Boxes<P> {
    /// Per cell and box: the curve in the coordinates of the box (kept for
    /// lines and conics, whose enclosures are tightest there), the frame,
    /// and the box.
    cells: Vec<Vec<Framed<P>>>,
    /// A general intersection curve is enclosed once, in model
    /// coordinates, and its mean-value form carried into every frame.
    general: Option<P>,
}

impl<P: Path> Boxes<P> {
    fn new(c: &P, cells: &[Cell]) -> Boxes<P> {
        let general = c.plain().is_none().then(|| c.clone());
        let framed = |fr: &Option<Fr>| match (fr, &general) {
            (Some(f), None) => c.in_frame(f),
            _ => c.clone(),
        };
        let cells = cells
            .iter()
            .map(|cell| cell.iter().map(|(fr, b)| (framed(fr), *fr, *b)).collect())
            .collect();
        Boxes { cells, general }
    }

    /// Encloser of the piece `[a, b]` in the coordinates of a box.
    fn local(&self, a: f64, b: f64) -> impl Fn(&P, &Option<Fr>) -> IVec3 {
        let jet = self.general.as_ref().map(|c| c.jet(a, b));
        let m = 0.5 * (a + b);
        let h = (b - m).max(m - a).next_up();
        move |c, fr| {
            let Some(j) = &jet else {
                return c.ieval(ispan(a, b));
            };
            let Some(f) = fr else {
                return j.span;
            };
            let turn = |v: IVec3| IVec3 {
                x: v.dot(IVec3::of(f.x)),
                y: v.dot(IVec3::of(f.y)),
                z: v.dot(IVec3::of(f.z)),
            };
            f.ilocal(j.mid).add(turn(j.rate).scale(ispan(-h, h)))
        }
    }

    /// Whether the piece `[a, b]` certainly misses some box of every cell.
    fn missed(&self, a: f64, b: f64) -> bool {
        let at = self.local(a, b);
        let miss = |b: &IVec3, (lo, hi): (Vec3, Vec3)| {
            b.x.hi() < lo.x - EPS_OFF
                || b.x.lo() > hi.x + EPS_OFF
                || b.y.hi() < lo.y - EPS_OFF
                || b.y.lo() > hi.y + EPS_OFF
                || b.z.hi() < lo.z - EPS_OFF
                || b.z.lo() > hi.z + EPS_OFF
        };
        self.cells
            .iter()
            .all(|cell| cell.iter().any(|(k, fr, bx)| miss(&at(k, fr), *bx)))
    }

    /// Whether the piece `[a, b]` lies in all boxes of some cell, so that
    /// splitting it cannot help. For a general curve the ends and the
    /// middle stand for the piece: boxes of planar faces are flat, and no
    /// enclosure of a curve in the plane ever fits them.
    fn inside(&self, a: f64, b: f64) -> bool {
        let within = |b: &IVec3, (lo, hi): (Vec3, Vec3), slack: f64| {
            b.x.lo() >= lo.x - slack
                && b.x.hi() <= hi.x + slack
                && b.y.lo() >= lo.y - slack
                && b.y.hi() <= hi.y + slack
                && b.z.lo() >= lo.z - slack
                && b.z.hi() <= hi.z + slack
        };
        let holds = |a: f64, b: f64, slack: f64| {
            let at = self.local(a, b);
            self.cells.iter().any(|cell| {
                cell.iter()
                    .all(|(k, fr, bx)| within(&at(k, fr), *bx, slack))
            })
        };
        if self.general.is_none() {
            return holds(a, b, 0.0);
        }
        [a, 0.5 * (a + b), b].iter().all(|&t| holds(t, t, EPS_OFF))
    }
}

/// Whether the curve over a range is certified to stay out of every cell of
/// `relevant` (each inflated by `EPS_OFF`). Ends at the first piece no
/// subdivision settles.
pub fn avoids(c: &impl Path, (t0, t1): (f64, f64), relevant: &[Cell]) -> bool {
    let boxes = Boxes::new(c, relevant);
    let at = |k: usize| t0 + (t1 - t0) * (k as f64) / (START as f64);
    // Points first: one inside ends the matter cheaply.
    if (0..=START).any(|k| {
        let t = at(k).min(t1);
        !boxes.missed(t, t)
    }) {
        return false;
    }
    let mut stack: Vec<(f64, f64, u32)> = (0..START)
        .map(|k| (at(k), if k + 1 == START { t1 } else { at(k + 1) }, 0))
        .collect();
    while let Some((a, b, depth)) = stack.pop() {
        if boxes.missed(a, b) {
            continue;
        }
        let m = 0.5 * (a + b);
        if depth >= 10 || !boxes.missed(m, m) {
            return false;
        }
        stack.push((a, m, depth + 1));
        stack.push((m, b, depth + 1));
    }
    true
}

/// Append to `cuts` the parameter pieces of `[t0, t1]` whose certified
/// curve enclosure misses every cell of `relevant` (misses some box of the
/// cell inflated by `EPS_OFF`).
fn irrelevant(
    c: &impl Path,
    t0: f64,
    t1: f64,
    relevant: &[Cell],
    cuts: &mut Vec<(f64, f64, Option<usize>)>,
) {
    let boxes = Boxes::new(c, relevant);
    let mut stack: Vec<(f64, f64, u32)> = (0..START)
        .rev()
        .map(|k| {
            let a = t0 + (t1 - t0) * (k as f64) / (START as f64);
            let b = if k + 1 == START {
                t1
            } else {
                t0 + (t1 - t0) * ((k + 1) as f64) / (START as f64)
            };
            (a, b, 0)
        })
        .collect();
    while let Some((a, b, depth)) = stack.pop() {
        if boxes.missed(a, b) {
            cuts.push((a, b, None));
        } else if depth < 8 && !boxes.inside(a, b) {
            let m = 0.5 * (a + b);
            stack.push((m, b, depth + 1));
            stack.push((a, m, depth + 1));
        }
    }
}

/// Work cap of one core certification, in pieces. Where a line touches a
/// torus in its flat circle the distance grows with the fourth power, and
/// the pieces that prove the core are about `1e-4` long in a core of 0.1.
/// A core cut short here leaves ends too near the surface to have a sign.
const CORE_PIECES: usize = 1 << 13;

/// Half-length of a certified contact core about parameter `t` (see
/// [`curve_surface_roots_at`]), or `None` when no core down to a
/// thousandth of the linear resolution certifies. The largest core tried
/// first is `reach` long; each candidate is covered by pieces certified
/// with the centred mean-value form `|F(c(m))| + max|F'|·w/2`, so contacts
/// of high order (a line tangent to a circle lying in the surface) get
/// cores as long as the curve really stays on the surface.
fn contact_core(c: &impl Path, s: &Surface, t: f64, reach: f64) -> Option<f64> {
    let speed = c.ideriv(ipt(t)).norm().hi();
    if !(speed.is_finite() && speed > 0.0 && reach.is_finite() && reach > 0.0) {
        return None;
    }
    let gp = s.implicit(c.ieval(ipt(t))).1;
    let mid = |i: kcore::interval::Interval| i.lo().midpoint(i.hi());
    let n = Vec3::new(mid(gp.x), mid(gp.y), mid(gp.z)).normalized()?;
    let grow = |i: kcore::interval::Interval| ispan(i.lo() - EPS_ON, i.hi() + EPS_ON);
    let mut h = reach / speed;
    while h * speed >= 1e-3 * EPS_ON {
        let bx = c.ieval(ispan(t - h, t + h));
        let wide = IVec3 {
            x: grow(bx.x),
            y: grow(bx.y),
            z: grow(bx.z),
        };
        let slope = s.implicit(wide).1.dot(IVec3::of(n)).lo();
        if slope > 0.0 {
            let bound = 0.5 * EPS_ON * slope;
            let mut stack = vec![(t - h, t + h)];
            let mut work = 0usize;
            let mut ok = true;
            while let Some((a, b)) = stack.pop() {
                work += 1;
                let m = 0.5 * (a + b);
                let tt = ispan(a, b);
                let fm = iabs(s.implicit(c.ieval(ipt(m))).0).hi();
                let d = iabs(s.implicit(c.ieval(tt)).1.dot(c.ideriv(tt))).hi();
                if fm + d * 0.5 * (b - a) <= bound {
                    continue;
                }
                // The curve itself leaves the band: no smaller pieces help.
                if fm > bound || work > CORE_PIECES || m <= a || m >= b {
                    ok = false;
                    break;
                }
                stack.push((m, b));
                stack.push((a, m));
            }
            if ok {
                return Some(h);
            }
        }
        h *= 0.5;
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::{ConeG, Curve, Fr, TAU};
    use kgeom::vec::Vec3;

    fn world() -> Fr {
        Fr {
            o: Vec3::new(0.0, 0.0, 0.0),
            x: Vec3::new(1.0, 0.0, 0.0),
            y: Vec3::new(0.0, 1.0, 0.0),
            z: Vec3::new(0.0, 0.0, 1.0),
        }
    }

    #[test]
    fn line_crosses_torus_four_times() {
        let t = Surface::Torus(world(), 3.0, 1.0);
        let l = Curve::Line {
            o: Vec3::new(-10.0, 0.0, 0.0),
            d: Vec3::new(1.0, 0.0, 0.0),
        };
        let r = curve_surface_roots(&l, &t, 0.0, 20.0).unwrap();
        assert_eq!(r.len(), 4);
        for (got, want) in r.iter().zip([6.0, 8.0, 12.0, 14.0]) {
            assert!((got - want).abs() < 1e-12, "{r:?}");
        }
        // A line grazing the outer equator is a near-double root: refused.
        let g = Curve::Line {
            o: Vec3::new(-10.0, 4.0, 0.0),
            d: Vec3::new(1.0, 0.0, 0.0),
        };
        assert!(curve_surface_roots(&g, &t, 0.0, 20.0).is_none());
    }

    #[test]
    fn tilted_circle_crosses_cone_and_sphere() {
        let f = world();
        let cone = Surface::Cone(ConeG {
            f,
            r: 1.0,
            sa: 0.6,
            ca: 0.8,
        });
        // A circle of radius 2 in the plane y = 0 centred at (0, 0, 1): it
        // crosses the cone where its points have ρ = 1 + 0.75 z.
        let c = Curve::Circle(
            Fr {
                o: Vec3::new(0.0, 0.0, 1.0),
                x: Vec3::new(1.0, 0.0, 0.0),
                y: Vec3::new(0.0, 0.0, 1.0),
                z: Vec3::new(0.0, -1.0, 0.0),
            },
            2.0,
        );
        let r = curve_surface_roots(&c, &cone, 0.0, TAU).unwrap();
        assert!(!r.is_empty() && r.len().is_multiple_of(2), "{r:?}");
        for t in &r {
            let p = c.eval(*t);
            assert!(cone.signed_dist(p).lo().abs() < 1e-12, "{p:?}");
        }
        let sphere = Surface::Sphere(f, 1.5);
        let r = curve_surface_roots(&c, &sphere, 0.0, TAU).unwrap();
        assert_eq!(r.len(), 2);
    }
}
