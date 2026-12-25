//! Static point/curve incidence used to choose tangency formulations.
//!
//! Points are grouped into classes by [`Constraint::Coincident`] (union-find,
//! the root is the smallest point id). A class is *on* a curve when it holds
//! an endpoint of that arc or a point with a [`Constraint::PointOnCurve`] on
//! it. A tangency whose contact point is such a class is formulated at that
//! point (first-order condition) rather than by distance, because combining
//! "point on curve" with a distance-based tangency makes the contact a
//! double root (the residual is quadratic in the contact position, which
//! both degrades accuracy to `sqrt(tol)` and hides a rank).

use crate::constraint::{AnyConstraint, Constraint, ExtendedConstraint};
use crate::entity::CurveId;
use crate::id::PointId;
use crate::sketch::Sketch;

pub(crate) struct Incidence {
    parent: Vec<usize>,
    /// `(class, curve)`, sorted; and the same by curve.
    on_curve: Vec<(usize, CurveId)>,
    by_curve: Vec<(CurveId, usize)>,
}

impl Incidence {
    pub(crate) fn build(sketch: &Sketch) -> Self {
        let mut inc = Self {
            parent: (0..sketch.points.next_raw() as usize).collect(),
            on_curve: Vec::new(),
            by_curve: Vec::new(),
        };
        for (_, c) in sketch.constraints() {
            if let Constraint::Coincident { a, b } = c {
                let (ra, rb) = (inc.root(a), inc.root(b));
                let (lo, hi) = if ra < rb { (ra, rb) } else { (rb, ra) };
                if let Some(slot) = inc.parent.get_mut(hi) {
                    *slot = lo;
                }
            }
        }
        let mut on = Vec::new();
        for (id, arc) in sketch.arcs() {
            on.push((inc.root(arc.start), CurveId::Arc(id)));
            on.push((inc.root(arc.end), CurveId::Arc(id)));
        }
        for (_, c) in sketch.all_constraints() {
            match c {
                AnyConstraint::Base(Constraint::PointOnCurve { point, curve }) => {
                    on.push((inc.root(point), curve));
                }
                AnyConstraint::Extended(ExtendedConstraint::PointOnArc { point, arc }) => {
                    on.push((inc.root(point), CurveId::Arc(arc)));
                }
                _ => {}
            }
        }
        on.sort();
        on.dedup();
        inc.by_curve = on.iter().map(|&(r, c)| (c, r)).collect();
        inc.by_curve.sort_unstable();
        inc.on_curve = on;
        inc
    }

    fn root(&self, p: PointId) -> usize {
        let mut i = p.raw() as usize;
        while let Some(&next) = self.parent.get(i) {
            if next == i {
                break;
            }
            i = next;
        }
        i
    }

    /// Whether two points are the same or coincident by constraints.
    pub(crate) fn same(&self, p: PointId, q: PointId) -> bool {
        self.root(p) == self.root(q)
    }

    /// Whether `p`'s class is on `curve`.
    pub(crate) fn on(&self, p: PointId, curve: CurveId) -> bool {
        self.on_curve.binary_search(&(self.root(p), curve)).is_ok()
    }

    /// The smallest class (as its root point) on both curves.
    pub(crate) fn shared(&self, a: CurveId, b: CurveId) -> Option<PointId> {
        self.classes(a)
            .find(|r| self.on_curve.binary_search(&(*r, b)).is_ok())
            .and_then(|r| u32::try_from(r).ok())
            .map(PointId::from_raw)
    }

    /// The classes on `curve`, ascending.
    fn classes(&self, curve: CurveId) -> impl Iterator<Item = usize> + '_ {
        let from = self.by_curve.partition_point(|(c, _)| *c < curve);
        self.by_curve
            .iter()
            .skip(from)
            .take_while(move |(c, _)| *c == curve)
            .map(|(_, r)| *r)
    }
}
