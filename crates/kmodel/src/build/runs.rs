//! Correspondence between the segments of several profile loops.
//!
//! Every loop is cut into the same number of *runs*, so that run `i` of one
//! section corresponds to run `i` of every other:
//!
//! * when all loops have the same number of corners, corner `i` corresponds
//!   to corner `i`, counted from the start of the loop;
//! * otherwise the loops are cut at the union of their corners, each corner
//!   placed by its share of the loop's length from the start. Corners of
//!   different loops whose shares differ by less than [`SAME_SHARE`]
//!   correspond;
//! * closed curves without corners in every section are one closed run.
//!
//! The start is vertex 0 of the loop (the start of the caller's segment 0),
//! or the start of a closed curve's parameter, or a point the caller gives.
//! Within a run, equal shares of the carriers' own parameters correspond.

use std::sync::Arc as Shared;

use core::f64::consts::TAU;

use kcore::math::sincos;
use kgeom::nurbs::{Piecewise, Row};
use kgeom::vec::{Point2, Point3, Vec2};

use super::EdgeSource;
use super::curved::{Loop, Part, Shape, lift};
use super::lineage::LoopOrder;
use super::skin::{Rim, Track};
use crate::freeform::arc::Arc;
use crate::freeform::{FreeformError, make};
use crate::numeric::EPS_ON;
use crate::transform::Transform;

/// Difference of length shares below which corners correspond.
pub(super) const SAME_SHARE: f64 = 1e-6;

/// Part of one segment, in the direction of the loop.
#[derive(Debug, Clone)]
pub(super) struct Run {
    pub(super) part: Part,
    pub(super) range: (f64, f64),
    /// Caller's index of the segment.
    pub(super) segment: usize,
    /// End points; equal for a closed run.
    pub(super) ends: [Point2; 2],
}

/// A cut of a loop, the start of the run of the same index.
#[derive(Debug, Clone, Copy)]
pub(super) struct Corner {
    pub(super) point: Point2,
    /// Caller's index of the vertex, when there is one.
    pub(super) vertex: Option<usize>,
    /// Whether the caller's start point put it there.
    pub(super) start: bool,
}

/// A loop cut into runs; without corners it is one closed run.
#[derive(Debug, Clone)]
pub(super) struct Chain {
    pub(super) runs: Vec<Run>,
    pub(super) corners: Vec<Corner>,
}

fn flat(p: Point3) -> Point2 {
    Point2::new(p.x, p.y)
}

impl Run {
    /// Placed carrier for an edge on a section.
    pub(super) fn track(&self, place: &Transform) -> Result<Track, FreeformError> {
        const FAILED: FreeformError = FreeformError::Invalid("section carrier");
        match (self.part.analytic(), &self.part.shape) {
            (Some(curve), _) => place
                .curve(&curve)
                .map(|c| Track::Analytic(Box::new(c)))
                .map_err(|_| FAILED),
            (None, Shape::Spline(s)) => s
                .image(|p| place.point(p), false)
                .map(|s| Track::Spline(Shared::new(s))),
            _ => Err(FAILED),
        }
    }

    /// The edge of a section over this run.
    pub(super) fn rim(
        &self,
        place: &Transform,
        sources: Vec<EdgeSource>,
    ) -> Result<Rim, FreeformError> {
        // A closed carrier may have been entered beyond its period.
        let period = match (&self.part.shape, self.part.arc()) {
            (Shape::Spline(s), _) => s.period().map(|p| s.turns(self.range.0) * p),
            (Shape::Line(_), _) => None,
            _ => Some((self.range.0 / TAU).floor() * TAU),
        };
        let shift = if self.closed() {
            0.0
        } else {
            period.unwrap_or(0.0)
        };
        Ok(Rim {
            track: self.track(place)?,
            range: (self.range.0 - shift, self.range.1 - shift),
            forward: self.part.forward,
            sources,
        })
    }

    /// The run as homogeneous Bézier pieces in profile coordinates, along
    /// the loop on `[0, 1]`.
    pub(super) fn pieces(&self) -> Result<Piecewise, FreeformError> {
        const FAILED: FreeformError = FreeformError::Invalid("section of a skinned solid");
        let (a, b) = self.range;
        let form = match self.part.arc() {
            Arc::Line { .. } => {
                let [p, q] = self.ends.map(lift);
                return Piecewise::of(make::segment(p, q)?.nurbs()).map_err(|_| FAILED);
            }
            Arc::Conic { o, x, y } if self.closed() => {
                // From the start on, so that a whole turn closes exactly.
                let (sin, cos) = sincos(a);
                let axes = [*x * cos + *y * sin, *y * cos - *x * sin];
                Piecewise::of(make::conic(*o, axes[0], axes[1], (0.0, TAU))?.nurbs())
            }
            Arc::Conic { o, x, y } => Piecewise::of(make::conic(*o, *x, *y, (a, b))?.nurbs()),
            Arc::Spline(s) => {
                let whole = Piecewise::of(s.nurbs()).map_err(|_| FAILED)?;
                let (lo, hi) = s.domain();
                let shift = s.turns(a) * (hi - lo);
                let (a, b) = ((a - shift).max(lo), b - shift);
                if b <= hi + 1e-12 * (hi - lo) {
                    whole.between(a, b.min(hi))
                } else {
                    // Across the seam of a closed spline.
                    let rest = whole.between(lo, (b - (hi - lo)).min(hi));
                    let head = whole.between(a, hi);
                    head.and_then(|h| h.followed_by(&rest?, 0))
                }
            }
            Arc::Section(_) => return Err(FAILED),
        };
        let form = form.map_err(|_| FAILED)?.on_unit();
        Ok(if self.part.forward {
            form
        } else {
            form.reversed()
        })
    }

    pub(super) fn closed(&self) -> bool {
        self.part.ends.is_none() && self.ends[0] == self.ends[1]
    }
}

/// Derivative of a homogeneous curve on `[0, 1]` at one of its ends, in
/// profile coordinates.
pub(super) fn end_slope(form: &Piecewise, last: bool) -> Vec2 {
    let (pieces, breaks) = (form.pieces(), form.breaks());
    let n = form.degree();
    let ((at, near), width) = if last {
        let c = &pieces[pieces.len() - 1];
        (
            (c[n], c[n - 1]),
            breaks[breaks.len() - 1] - breaks[breaks.len() - 2],
        )
    } else {
        ((pieces[0][0], pieces[0][1]), breaks[1] - breaks[0])
    };
    let flat = |r: Row| Point2::new(r[0] / r[3], r[1] / r[3]);
    let d = (flat(near) - flat(at)) * (n as f64 / width * near[3] / at[3]);
    if last { -d } else { d }
}

const NODES: [(f64, f64); 5] = [
    (0.0, 0.568_888_888_888_888_9),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
    (0.906_179_845_938_664, 0.236_926_885_056_189_08),
    (-0.906_179_845_938_664, 0.236_926_885_056_189_08),
];

fn gauss(arc: &Arc, a: f64, b: f64) -> f64 {
    let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
    NODES.iter().fold(0.0, |sum, (x, w)| {
        sum + h * w * arc.eval_1(m + h * x).1.norm()
    })
}

/// Cells of a range with their lengths; one where the speed is constant.
fn lengths(part: &Part, range: (f64, f64)) -> Vec<(f64, f64, f64)> {
    const CELLS: usize = 32;
    let arc = part.arc();
    if matches!(part.shape, Shape::Line(_) | Shape::Circle(_)) {
        return vec![(range.0, range.1, gauss(arc, range.0, range.1))];
    }
    let mut out = Vec::new();
    for span in arc.spans(range) {
        let h = (span.hi - span.lo) / CELLS as f64;
        for k in 0..CELLS {
            let a = span.lo + h * k as f64;
            let b = if k + 1 == CELLS { span.hi } else { a + h };
            out.push((a, b, gauss(arc, a, b)));
        }
    }
    out
}

fn total(cells: &[(f64, f64, f64)]) -> f64 {
    cells.iter().map(|c| c.2).sum()
}

/// The parameter at a length from the lower end of the cells.
fn at_length(part: &Part, cells: &[(f64, f64, f64)], mut length: f64) -> f64 {
    let last = cells.len() - 1;
    for (k, &(a, b, whole)) in cells.iter().enumerate() {
        if length > whole && k < last {
            length -= whole;
            continue;
        }
        if cells.len() == 1 {
            return (a + (b - a) * (length / whole)).clamp(a, b);
        }
        let (mut lo, mut hi) = (a, b);
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            if gauss(part.arc(), a, m) < length {
                lo = m;
            } else {
                hi = m;
            }
        }
        return 0.5 * (lo + hi);
    }
    cells[last].1
}

/// Parameter of the point of a part nearest to `p`, and the distance.
fn nearest(part: &Part, p: Point2) -> (f64, f64) {
    let (arc, p) = (part.arc(), lift(p));
    let distance = |t: f64| arc.eval(t).dist(p);
    let (mut best, mut found) = (part.range.0, f64::INFINITY);
    for span in arc.spans(part.range) {
        for k in 0..=64 {
            let t = span.lo + (span.hi - span.lo) * f64::from(k) / 64.0;
            if distance(t) < found {
                (best, found) = (t, distance(t));
            }
        }
    }
    for _ in 0..40 {
        let (q, d) = arc.eval_1(best);
        let next = (best + (p - q).dot(d) / d.norm_sq()).clamp(part.range.0, part.range.1);
        if distance(next) >= found {
            break;
        }
        (best, found) = (next, distance(next));
    }
    (best, found)
}

impl Chain {
    /// The loop in its normalized order, from `start` on when one is given;
    /// `None` when that point is not on the loop.
    pub(super) fn new(l: &Loop, loop_index: usize, start: Option<Point2>) -> Option<Chain> {
        let order = LoopOrder::new(loop_index, l.parts.len(), l.reversed);
        let mut runs: Vec<Run> = Vec::with_capacity(l.parts.len());
        let mut corners = Vec::with_capacity(l.parts.len());
        for (index, part) in l.parts.iter().enumerate() {
            let ends = match part.ends {
                Some((a, b)) => {
                    corners.push(Corner {
                        point: a,
                        vertex: Some(order.vertex(index)),
                        start: false,
                    });
                    [a, b]
                }
                None => [flat(part.arc().eval(part.range.0)); 2],
            };
            runs.push(Run {
                part: part.clone(),
                range: part.range,
                segment: order.segment(index),
                ends,
            });
        }
        let mut chain = Chain { runs, corners };
        if let Some(p) = start {
            chain.start_at(p)?;
        }
        Some(chain)
    }

    fn start_at(&mut self, p: Point2) -> Option<()> {
        if let Some(k) = self
            .corners
            .iter()
            .position(|c| (c.point - p).norm() <= EPS_ON)
        {
            self.corners.rotate_left(k);
            self.runs.rotate_left(k);
            return Some(());
        }
        let near: Vec<(f64, f64)> = self.runs.iter().map(|r| nearest(&r.part, p)).collect();
        let k = (0..near.len()).min_by(|&a, &b| near[a].1.total_cmp(&near[b].1))?;
        let (t, distance) = near[k];
        let on = distance <= EPS_ON;
        if !on {
            return None;
        }
        if self.corners.is_empty() {
            // A closed curve starts elsewhere; nothing is cut.
            let run = &mut self.runs[0];
            let width = run.range.1 - run.range.0;
            if t < run.range.1 {
                run.range = (t, t + width);
                run.ends = [flat(run.part.arc().eval(t)); 2];
            }
            return Some(());
        }
        self.cut(k, t, None, true);
        self.corners.rotate_left(k + 1);
        self.runs.rotate_left(k + 1);
        Some(())
    }

    /// Cut run `k` at a parameter.
    fn cut(&mut self, k: usize, t: f64, vertex: Option<usize>, start: bool) {
        let run = self.runs[k].clone();
        let point = flat(run.part.arc().eval(t));
        let (mut first, mut second) = (run.clone(), run);
        let (lo, hi) = first.range;
        [first.range, second.range] = if first.part.forward {
            [(lo, t), (t, hi)]
        } else {
            [(t, hi), (lo, t)]
        };
        first.ends[1] = point;
        second.ends[0] = point;
        self.runs.splice(k..=k, [first, second]);
        let corner = Corner {
            point,
            vertex,
            start,
        };
        self.corners.insert(k + 1, corner);
    }

    /// Give a closed curve a corner where it starts.
    fn open(&mut self) {
        if self.corners.is_empty() && self.runs[0].closed() {
            self.corners.push(Corner {
                point: self.runs[0].ends[0],
                vertex: None,
                start: true,
            });
        }
    }

    /// Shares of the loop's length at the corners.
    fn shares(&self) -> Vec<f64> {
        let each: Vec<f64> = (self.runs.iter())
            .map(|r| total(&lengths(&r.part, r.range)))
            .collect();
        let whole: f64 = each.iter().sum();
        let mut from = 0.0;
        each.iter()
            .map(|l| {
                let share = from / whole;
                from += l;
                share
            })
            .collect()
    }

    /// Cut at these shares of the length where no corner corresponds.
    fn cut_at(&mut self, shares: &[f64], own: &[Option<usize>]) {
        for (index, &share) in shares.iter().enumerate() {
            if own[index].is_some() {
                continue;
            }
            // Runs before `index` are done; this one starts at the corner
            // before the share.
            let k = index - 1;
            let run = &self.runs[k];
            let cells = lengths(&run.part, run.range);
            let from = shares[k];
            // The next corner of the chain's own ends the run.
            let to = (index..shares.len())
                .find(|&j| own[j].is_some())
                .map_or(1.0, |j| shares[j]);
            let whole = total(&cells);
            let part = whole * ((share - from) / (to - from)).clamp(0.0, 1.0);
            let length = if run.part.forward { part } else { whole - part };
            let t = at_length(&run.part, &cells, length);
            self.cut(k, t, None, false);
        }
    }
}

/// Cut the loops of all sections into corresponding runs.
pub(super) fn correspond(chains: &mut [Chain]) {
    let count = chains[0].corners.len();
    if chains.iter().all(|c| c.corners.len() == count) {
        return;
    }
    chains.iter_mut().for_each(Chain::open);
    // The union of the corners, each group with the corner every chain has
    // in it.
    let mut all: Vec<(f64, usize, usize)> = Vec::new();
    for (chain, c) in chains.iter().enumerate() {
        all.extend(
            c.shares()
                .into_iter()
                .enumerate()
                .map(|(k, s)| (s, chain, k)),
        );
    }
    all.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut groups: Vec<(f64, Vec<Option<usize>>)> = Vec::new();
    for (share, chain, corner) in all {
        match groups.last_mut() {
            Some((first, own)) if share - *first <= SAME_SHARE && own[chain].is_none() => {
                own[chain] = Some(corner);
            }
            _ => {
                let mut own = vec![None; chains.len()];
                own[chain] = Some(corner);
                groups.push((share, own));
            }
        }
    }
    let shares: Vec<f64> = groups.iter().map(|g| g.0).collect();
    for (index, chain) in chains.iter_mut().enumerate() {
        let own: Vec<Option<usize>> = groups.iter().map(|g| g.1[index]).collect();
        chain.cut_at(&shares, &own);
    }
}
