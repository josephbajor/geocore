//! What keeps faces from closing: the free edges and what is nearest them.

use core::fmt;

use kgeom::vec::{Point3, Vec3};

use super::UseAt;
use super::cluster::{root, union};
use super::curve::{Curves, inside};
use super::input::Table;
use super::pair::Piece;
use crate::brep::BrepCurve;

/// The free edge of another use nearest to one.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NearestEdge {
    /// The use it belongs to.
    pub at: UseAt,
    /// Largest distance from the free edge's start, middle and end to it.
    pub gap: f64,
}

/// An edge, or the part of one between two vertices, used by one face only.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FreeEdge {
    /// The use.
    pub at: UseAt,
    /// Start, middle and end of the free part (the start again, for a ring).
    pub points: [Point3; 3],
    /// Number of the connected boundary this edge belongs to: the free edges
    /// around one missing face share a number.
    pub boundary: usize,
    /// The free edge nearest to it, if there is another one.
    pub nearest: Option<NearestEdge>,
}

/// Every free edge of a set of faces that does not close.
#[derive(Debug, Clone, PartialEq)]
pub struct GapReport {
    /// The free edges, in the order of their uses.
    pub edges: Vec<FreeEdge>,
    /// Number of connected boundaries they form.
    pub boundaries: usize,
}

impl GapReport {
    /// The largest gap between a free edge and the one nearest it.
    pub fn largest_gap(&self) -> Option<f64> {
        let gaps = self.edges.iter().filter_map(|e| e.nearest);
        gaps.map(|n| n.gap).reduce(f64::max)
    }
}

impl fmt::Display for GapReport {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "the faces do not close: {} free edges in {} boundaries",
            self.edges.len(),
            self.boundaries
        )?;
        if let Some(e) = self.edges.first() {
            write!(
                f,
                "; the first is use {} of loop {} of face {} near {:?}",
                e.at.use_index,
                e.at.loop_index,
                e.at.face,
                e.points[1].to_array()
            )?;
            if let Some(n) = e.nearest {
                write!(f, ", {:e} away from face {}", n.gap, n.at.face)?;
            }
        }
        Ok(())
    }
}

struct Free<'a> {
    at: UseAt,
    on: Curves<'a>,
    points: [Point3; 3],
    /// Exact curve and range, when there is one.
    curve: Option<(&'a BrepCurve, (f64, f64))>,
    lo: Vec3,
    hi: Vec3,
}

impl Free<'_> {
    /// Distance from `p` to this edge (measured; to its sample points for an
    /// approximation).
    fn distance(&self, p: Point3) -> f64 {
        let ends = self.points[0].dist(p).min(self.points[2].dist(p));
        match self.curve {
            Some((curve, range)) => match self.on.foot(curve, p) {
                Some((t, d)) if inside(curve, t, range) => d.min(ends),
                _ => ends,
            },
            None => ends.min(self.points[1].dist(p)),
        }
    }

    fn box_distance(&self, o: &Free<'_>) -> f64 {
        let gap = (o.lo - self.hi).max(self.lo - o.hi);
        gap.max(Vec3::new(0.0, 0.0, 0.0)).norm()
    }

    fn gap(&self, o: &Free<'_>) -> f64 {
        self.points
            .iter()
            .map(|p| o.distance(*p))
            .fold(0.0, f64::max)
    }
}

/// Describe the free pieces `free`.
pub(super) fn report(table: &Table<'_>, pieces: &[Piece], free: &[usize]) -> GapReport {
    let items: Vec<Free<'_>> = free
        .iter()
        .map(|&i| {
            let p = &pieces[i];
            let points = [0.0, 0.5, 1.0].map(|s| table.along(p, s));
            let curve = table.exact(p).map(|c| (c, p.range));
            let own = curve.map_or_else(Vec::new, |(c, r)| table.curves.boxes(c, r));
            let every = own.iter().flat_map(|b| [b.0, b.1]).chain(points);
            let (lo, hi) = every.fold((points[0], points[0]), |(lo, hi), p| (lo.min(p), hi.max(p)));
            Free {
                at: table.uses[p.of].at,
                on: table.curves,
                points,
                curve,
                lo,
                hi,
            }
        })
        .collect();
    let (boundary, boundaries) = boundaries(table, pieces, free);
    let edges = nearest(&items)
        .into_iter()
        .enumerate()
        .map(|(k, near)| FreeEdge {
            at: items[k].at,
            points: items[k].points,
            boundary: boundary[k],
            nearest: near.map(|(j, gap)| NearestEdge {
                at: items[j].at,
                gap,
            }),
        })
        .collect();
    GapReport { edges, boundaries }
}

/// Number the sets of free pieces connected through vertices.
fn boundaries(table: &Table<'_>, pieces: &[Piece], free: &[usize]) -> (Vec<usize>, usize) {
    let mut parent: Vec<usize> = (0..free.len()).collect();
    let mut owner = vec![usize::MAX; table.vertices.points.len()];
    for (k, &i) in free.iter().enumerate() {
        for v in pieces[i].ends.into_iter().flatten() {
            if owner[v] == usize::MAX {
                owner[v] = k;
            } else {
                union(&mut parent, k, owner[v]);
            }
        }
    }
    let mut number = vec![usize::MAX; free.len()];
    let mut next = 0;
    let of = (0..free.len())
        .map(|k| {
            let r = root(&mut parent, k);
            if number[r] == usize::MAX {
                number[r] = next;
                next += 1;
            }
            number[r]
        })
        .collect();
    (of, next)
}

/// For every free edge the other one with the smallest gap.
///
/// The gap is at least the distance of the boxes, so candidates are visited
/// by growing separation along the axis on which the edges are spread most,
/// until that separation alone exceeds the best gap.
fn nearest(items: &[Free<'_>]) -> Vec<Option<(usize, f64)>> {
    let mid = |f: &Free<'_>| (f.lo + f.hi) * 0.5;
    let (lo, hi) = items.iter().map(mid).fold(
        (
            Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
            Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
        ),
        |(lo, hi), p| (lo.min(p), hi.max(p)),
    );
    let spread = (hi - lo).to_array();
    let axis = (0..3).fold(0, |a, b| if spread[b] > spread[a] { b } else { a });
    let key = |k: usize| mid(&items[k]).to_array()[axis];
    let mut order: Vec<usize> = (0..items.len()).collect();
    order.sort_by(|&a, &b| key(a).total_cmp(&key(b)).then(a.cmp(&b)));
    let half = |k: usize| 0.5 * (items[k].hi - items[k].lo).to_array()[axis];
    let widest = (0..items.len()).map(half).fold(0.0, f64::max);
    let mut out = vec![None; items.len()];
    for (place, &k) in order.iter().enumerate() {
        let mut best: Option<(usize, f64)> = None;
        let reach = half(k) + widest;
        let mut visit = |j: usize| -> bool {
            let apart = (key(j) - key(k)).abs() - reach;
            if best.is_some_and(|(_, d)| apart > d) {
                return false;
            }
            if best.is_none_or(|(_, d)| items[k].box_distance(&items[j]) <= d) {
                let gap = items[k].gap(&items[j]);
                if best.is_none_or(|(b, d)| gap < d || (gap == d && j < b)) {
                    best = Some((j, gap));
                }
            }
            true
        };
        let mut sides: [Box<dyn Iterator<Item = usize>>; 2] = [
            Box::new(order[place + 1..].iter().copied()),
            Box::new(order[..place].iter().rev().copied()),
        ];
        let mut open = [true, true];
        while open[0] || open[1] {
            for (side, open) in sides.iter_mut().zip(&mut open) {
                if *open {
                    *open = side.next().is_some_and(&mut visit);
                }
            }
        }
        out[k] = best;
    }
    out
}
