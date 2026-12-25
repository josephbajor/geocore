//! Indexed boundaries: ray parity in a chart and clearance in space against
//! many curves at once.
//!
//! Containment of a point in a region counts the crossings of one chart ray
//! (`q + t·(1, 0)`, see [`super::chart::crossings`]) with every boundary
//! curve. A curve whose chart box lies above, below or behind the ray start
//! is crossed an even number of times, with certainty, so only the curves
//! whose box the ray enters are examined. The distance to the boundary is
//! likewise only certified for curves whose box is near the point.

use super::chart::{CCurve, Chart, P2, ccurve, crossings};
use super::cull::{Bx, Tree};
use super::model::{He, Model, in_box};
use super::{BooleanError, ambiguous};
use crate::geom_track::Path;
use crate::numeric::{EPS_OFF, Mag, ispan, mag};
use kgeom::vec::Vec3;

/// Slack of the space culling, far above the guard band of the exact test.
const NEAR: f64 = 10.0 * EPS_OFF;

/// Chart box of a chart curve, as a flat box in space; unbounded when the
/// image cannot be enclosed.
pub fn chart_box(cc: &CCurve) -> Bx {
    let of = |ps: &[P2]| {
        let mut lo = [f64::INFINITY; 2];
        let mut hi = [f64::NEG_INFINITY; 2];
        for p in ps {
            for k in 0..2 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        (Vec3::new(lo[0], lo[1], 0.0), Vec3::new(hi[0], hi[1], 0.0))
    };
    match *cc {
        CCurve::Seg { a, b } => of(&[a, b]),
        CCurve::Arc { c, r, p0, p1, .. } => {
            of(&[p0, p1, [c[0] - r, c[1] - r], [c[0] + r, c[1] + r]])
        }
        CCurve::Gen {
            ref c,
            kind,
            t0,
            t1,
            p0,
            p1,
        } => match kind.ibox(c.ieval(ispan(t0, t1))) {
            Some([u, v]) => of(&[p0, p1, [u.lo(), v.lo()], [u.hi(), v.hi()]]),
            None => of(&[[f64::NEG_INFINITY; 2], [f64::INFINITY; 2]]),
        },
    }
}

/// Whether the ray from `q` may enter a chart box. The slack absorbs the
/// rounding of arc extents.
fn ray_enters(b: &Bx, q: P2) -> bool {
    let s = 1e-9 * (1.0 + q[0].abs() + q[1].abs());
    !(b.0.y > q[1] + s || b.1.y < q[1] - s || b.1.x < q[0] - s)
}

/// A set of chart curves indexed for ray parity.
#[derive(Debug, Clone)]
pub struct Rays {
    curves: Vec<CCurve>,
    tree: Tree,
}

impl Rays {
    /// Index the images of the given segments in chart `ch`.
    pub fn new(
        m: &Model,
        ch: &Chart,
        segs: impl Iterator<Item = usize>,
    ) -> Result<Rays, BooleanError> {
        let curves: Vec<CCurve> = segs.map(|g| ccurve(m, ch, g)).collect::<Result<_, _>>()?;
        let tree = Tree::new(curves.iter().map(chart_box).enumerate().collect());
        Ok(Rays { curves, tree })
    }

    /// Union of the chart boxes.
    pub fn bounds(&self) -> Bx {
        self.curves
            .iter()
            .map(chart_box)
            .reduce(super::model::box_union)
            .unwrap_or_default()
    }

    /// Whether the ray from `q` crosses the curves an odd number of times;
    /// `Err` when a crossing side is not certified.
    pub fn odd(&self, q: P2) -> Result<bool, ()> {
        let mut n = 0;
        for i in self.tree.query(|b| ray_enters(b, q)) {
            n += crossings(&self.curves[i], q)?;
        }
        Ok(n % 2 == 1)
    }
}

/// The boundary of an operand face, indexed for point location.
#[derive(Debug, Clone)]
pub struct Boundary {
    segs: Vec<usize>,
    space: Tree,
    rays: Rays,
}

impl Boundary {
    /// Index boundary loops located in chart `ch`.
    pub fn new(m: &Model, ch: &Chart, bnd: &[Vec<He>]) -> Result<Boundary, BooleanError> {
        let segs: Vec<usize> = bnd.iter().flatten().map(|h| h.0).collect();
        let boxes = segs.iter().map(|&g| {
            let sg = &m.segs[g];
            m.carriers[sg.carrier].curv.bounds(sg.t0, sg.t1, sg.ring)
        });
        let space = Tree::new(boxes.enumerate().collect());
        let rays = Rays::new(m, ch, segs.iter().copied())?;
        Ok(Boundary { segs, space, rays })
    }

    /// Whether `p` is certified on the boundary (`true`) or off it.
    pub fn touches(&self, m: &Model, p: Vec3) -> Result<bool, BooleanError> {
        let near = self.space.query(|b| in_box(p, *b, NEAR));
        on_boundary(m, near.into_iter().map(|i| self.segs[i]), p)
    }

    /// Whether the chart ray from `q` crosses the boundary an odd number of
    /// times.
    pub fn odd(&self, q: P2) -> Result<bool, ()> {
        self.rays.odd(q)
    }
}

/// Whether `p` is certified on one of the segments, or off all of them.
pub fn on_boundary(
    m: &Model,
    segs: impl Iterator<Item = usize>,
    p: Vec3,
) -> Result<bool, BooleanError> {
    for g in segs {
        let sg = &m.segs[g];
        let d = m.carriers[sg.carrier]
            .curv
            .dist_span(p, sg.t0, sg.t1, sg.ring);
        match mag(d) {
            Mag::On => return Ok(true),
            Mag::Off => {}
            Mag::Ambiguous => return Err(ambiguous("point near face boundary", p)),
        }
    }
    Ok(false)
}
