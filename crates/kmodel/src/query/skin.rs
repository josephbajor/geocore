//! A face on a spline surface, prepared for certified work.
//!
//! *Location.* Every edge of the face is followed in the parameter plane by
//! polynomial panels with a certified distance ([`crate::freeform::trace`]).
//! From a parameter point a path of one or two legs along the parameter
//! directions is walked to the border of the domain; at the first panel it
//! crosses, the side it comes from tells whether the point belongs to the
//! face. The crossing must be isolated and transversal, and the path must
//! keep off the joints of the panels; otherwise another path is tried. A
//! point farther from every edge than the panels' distance from it lies on
//! the same side of both, so the answer holds for the face itself.
//!
//! *Cells.* The searches over the face ([`super::descent`],
//! [`super::pierce`]) start from one cell, the domain, and divide it: along a
//! tree over the polynomial patches first, whose boxes are known, then
//! inside a patch. A cell keeps the panels that reach into it; one that no
//! panel reaches is wholly inside or outside the face, and so are its parts.

use crate::freeform::SplineSurface;
use crate::freeform::invert::on_surface;
use crate::freeform::surface::Ders;
use crate::freeform::trace::{DEGREE, Trace};
use crate::numeric::{EPS_OFF, ispan};
use crate::ssi::num::Iv;
use kcore::interval::Interval;
use kgeom::aabb::Aabb3;
use kgeom::vec::Vec3;
use std::rc::Rc;
use std::sync::Arc;

use super::onface::Membership;

/// Parameters this share of the domain apart are not told apart.
const FINE: f64 = 1e-12;
/// Least distance between two events of a path, as a share of the domain.
const APART: f64 = 1e-10;
/// Halvings of a panel while its crossings are isolated.
const DEPTH: u32 = 40;
/// Paths tried before giving up.
const PATHS: usize = 48;
/// Cells a projection may visit.
const VISITS: usize = 4000;

/// Bernstein coefficients of one parameter along a panel.
type Row = [f64; DEGREE + 1];

/// One panel of a face's boundary.
#[derive(Debug, Clone)]
struct Rail {
    q: [Row; 2],
    /// `1` when the loop runs along the panel, else `-1`.
    way: f64,
    hull: [(f64, f64); 2],
}

/// A place where consecutive edges of a loop join: paths keep off it.
#[derive(Debug, Clone, Copy)]
struct Joint {
    lo: [f64; 2],
    hi: [f64; 2],
}

#[derive(Debug, Clone)]
struct Node {
    uv: [Iv; 2],
    place: [Iv; 3],
    parts: Option<[usize; 2]>,
}

/// What is known about a cell's membership.
#[derive(Debug, Clone)]
pub(super) enum Fence {
    /// Wholly inside the face.
    In,
    /// Wholly outside.
    Out,
    /// These panels may pass through it.
    Open(Rc<[u32]>),
}

/// A rectangle of the parameter domain.
#[derive(Debug, Clone)]
pub(super) struct Cell {
    pub uv: [Iv; 2],
    /// Box around its points.
    pub place: [Iv; 3],
    /// The tree node while the cell is one.
    node: Option<usize>,
    /// Enclosures of the derivatives, known inside a patch.
    ders: Option<Rc<Ders<Iv>>>,
    pub fence: Fence,
}

impl Cell {
    /// Length of the diagonal of its box.
    pub(super) fn size(&self) -> f64 {
        let s = self.place.map(|x| x.width());
        (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt()
    }

    pub(super) fn middle(&self) -> [f64; 2] {
        self.uv.map(Iv::mid)
    }
}

/// A prepared face.
#[derive(Debug, Clone)]
pub(crate) struct Skin {
    surface: Arc<SplineSurface>,
    /// Outward normal relative to `S_u × S_v`.
    sign: f64,
    nodes: Vec<Node>,
    rails: Vec<Rail>,
    joints: Vec<Joint>,
    width: [f64; 2],
}

/// Lower and upper bound of the distance of a point from a box.
pub(super) fn away(place: &[Iv; 3], p: Vec3) -> (f64, f64) {
    let p = p.to_array();
    let square = (0..3).fold(Iv::ZERO, |s, k| s + (place[k] - Iv::pt(p[k])).sqr());
    (
        square.lo().max(0.0).sqrt().next_down().max(0.0),
        square.hi().max(0.0).sqrt().next_up(),
    )
}

/// Halve a Bernstein polynomial.
fn halves(c: &Row) -> [Row; 2] {
    let (mut low, mut high) = (*c, *c);
    for level in 1..=DEGREE {
        for i in (level..=DEGREE).rev() {
            low[i] = 0.5 * (low[i - 1] + low[i]);
        }
    }
    for level in 1..=DEGREE {
        for i in 0..=DEGREE - level {
            high[i] = 0.5 * (high[i] + high[i + 1]);
        }
    }
    [low, high]
}

fn value(c: &Row, s: f64) -> f64 {
    let mut c = *c;
    for level in (1..=DEGREE).rev() {
        for i in 0..level {
            c[i] = c[i] * (1.0 - s) + c[i + 1] * s;
        }
    }
    c[0]
}

/// Range of a Bernstein polynomial, to rounding.
fn reach(c: &Row) -> (f64, f64) {
    let ends = |c: &Row| {
        let (a, b) = (c[0], c[DEGREE]);
        (a.min(b), a.max(b))
    };
    let mut out = ends(c);
    let mut stack = vec![(*c, 0)];
    while let Some((c, depth)) = stack.pop() {
        let ((lo, hi), at) = (range_of(&c), ends(&c));
        out = (out.0.min(at.0), out.1.max(at.1));
        let fine = 1e-15 * (1.0 + hi.abs().max(lo.abs()));
        if (lo < out.0 - fine || hi > out.1 + fine) && depth < DEPTH {
            stack.extend(halves(&c).map(|c| (c, depth + 1)));
        }
    }
    out
}

/// Parameters at the end, or at the start, of a trace.
fn end_of(trace: &Trace, last: bool) -> Option<[f64; 2]> {
    let panel = if last {
        trace.panels.last()
    } else {
        trace.panels.first()
    };
    panel.map(|p| p.end(last))
}

fn range_of(c: &Row) -> (f64, f64) {
    c.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |r, &x| {
        (r.0.min(x), r.1.max(x))
    })
}

/// A leg along parameter `axis` from `from` to `to` at the value `level` of
/// the other parameter.
#[derive(Debug, Clone, Copy)]
struct Leg {
    axis: usize,
    level: f64,
    from: f64,
    to: f64,
}

/// Something a leg meets: where along it, and the sign of the slope of the
/// other parameter along the loop when it is a clean crossing.
#[derive(Debug, Clone, Copy)]
struct Event {
    near: f64,
    far: f64,
    slope: Option<f64>,
}

impl Skin {
    /// The face of `surface` inside `loops`, each a chain of traces with
    /// the direction the loop runs along them in. `None` when a face
    /// without loops is not a whole closed surface.
    pub(crate) fn new(
        surface: Arc<SplineSurface>,
        sign: f64,
        loops: &[Vec<(Trace, bool)>],
    ) -> Option<Skin> {
        if loops.is_empty() && !surface.is_closed() {
            return None;
        }
        let width = surface.domain().map(|d| d.1 - d.0);
        let mut skin = Skin {
            surface,
            sign,
            nodes: Vec::new(),
            rails: Vec::new(),
            joints: Vec::new(),
            width,
        };
        for chain in loops {
            for (trace, forward) in chain {
                skin.rails.extend(trace.panels.iter().map(|p| Rail {
                    q: p.q,
                    way: if *forward { 1.0 } else { -1.0 },
                    hull: p.hull(),
                }));
            }
            for (k, (trace, forward)) in chain.iter().enumerate() {
                let (next, ahead) = &chain[(k + 1) % chain.len()];
                let end = end_of(trace, *forward)?;
                let start = end_of(next, !*ahead)?;
                skin.join(end, start);
            }
        }
        let cells = [0, 1].map(|k| (0, skin.surface.cuts()[k].len() - 1));
        skin.grow(cells);
        Some(skin)
    }

    /// Note the joint between two ends of panels.
    fn join(&mut self, a: [f64; 2], b: [f64; 2]) {
        let domain = self.surface.domain();
        let pole = (0..2).any(|k| {
            let at = |x: f64, side: usize| {
                let end = [domain[k].0, domain[k].1][side];
                self.surface.poles(k)[side].is_some() && (x - end).abs() <= FINE * self.width[k]
            };
            (0..2).any(|side| at(a[k], side) && at(b[k], side))
        });
        let gap: [f64; 2] = core::array::from_fn(|k| {
            let mut d = (a[k] - b[k]).abs();
            if self.surface.period(k).is_some() {
                d = d.min((d - self.width[k]).abs());
            }
            d + APART * self.width[k]
        });
        for p in [a, b] {
            let mut joint = Joint {
                lo: core::array::from_fn(|k| p[k] - gap[k]),
                hi: core::array::from_fn(|k| p[k] + gap[k]),
            };
            if pole {
                // The whole side is one point: no path runs along it.
                joint.lo = core::array::from_fn(|k| p[k] - gap[k].min(APART * self.width[k]));
                joint.hi = core::array::from_fn(|k| p[k] + gap[k].min(APART * self.width[k]));
            }
            self.joints.push(joint);
        }
    }

    /// Build the tree over a block of patches; returns its node.
    fn grow(&mut self, [u, v]: [(usize, usize); 2]) -> usize {
        let index = self.nodes.len();
        let cuts = self.surface.cuts();
        let uv = [
            Iv::new(cuts[0][u.0], cuts[0][u.1]),
            Iv::new(cuts[1][v.0], cuts[1][v.1]),
        ];
        self.nodes.push(Node {
            uv,
            place: [Iv::ZERO; 3],
            parts: None,
        });
        let (nu, nv) = (u.1 - u.0, v.1 - v.0);
        if nu * nv == 1 {
            self.nodes[index].place = self.surface.over(uv, false).p;
            return index;
        }
        let halves = if nu >= nv {
            let m = u.0 + nu / 2;
            [[(u.0, m), v], [(m, u.1), v]]
        } else {
            let m = v.0 + nv / 2;
            [[u, (v.0, m)], [u, (m, v.1)]]
        };
        let parts = halves.map(|h| self.grow(h));
        let [a, b] = parts.map(|k| self.nodes[k].place);
        self.nodes[index].place = core::array::from_fn(|k| a[k].hull(b[k]));
        self.nodes[index].parts = Some(parts);
        index
    }

    pub(crate) fn surface(&self) -> &Arc<SplineSurface> {
        &self.surface
    }

    /// Unit natural normal at parameters.
    pub(super) fn normal(&self, uv: [f64; 2]) -> Vec3 {
        self.surface
            .normal(uv)
            .unwrap_or(Vec3::new(f64::NAN, f64::NAN, f64::NAN))
    }

    /// The whole domain.
    pub(super) fn root(&self) -> Cell {
        let fence = if self.rails.is_empty() {
            Fence::In
        } else {
            Fence::Open((0..self.rails.len() as u32).collect())
        };
        Cell {
            uv: self.nodes[0].uv,
            place: self.nodes[0].place,
            node: Some(0),
            ders: None,
            fence,
        }
    }

    /// Whether the cell lies inside one patch.
    pub(super) fn is_fine(&self, cell: &Cell) -> bool {
        cell.node.is_none_or(|n| self.nodes[n].parts.is_none())
    }

    /// Enclosures of the position and two derivatives over a cell.
    pub(super) fn ders(&self, cell: &Cell) -> Rc<Ders<Iv>> {
        cell.ders
            .clone()
            .unwrap_or_else(|| Rc::new(self.surface.enclose(cell.uv, true)))
    }

    /// The fence of a part of a cell with the fence `outer`.
    fn fence(&self, uv: &[Iv; 2], outer: &Fence) -> Fence {
        let Fence::Open(rails) = outer else {
            return outer.clone();
        };
        let near = |r: &u32| {
            let hull = &self.rails[*r as usize].hull;
            (0..2).all(|k| {
                let slack = APART * self.width[k];
                hull[k].0 <= uv[k].hi() + slack && hull[k].1 >= uv[k].lo() - slack
            })
        };
        let left: Rc<[u32]> = rails.iter().copied().filter(near).collect();
        if left.is_empty() {
            match self.member(uv.map(Iv::mid)) {
                Membership::In => return Fence::In,
                Membership::Out => return Fence::Out,
                Membership::Unknown => {}
            }
        }
        Fence::Open(left)
    }

    /// The part of a cell over a smaller rectangle inside one patch.
    pub(super) fn part(&self, cell: &Cell, uv: [Iv; 2]) -> Cell {
        let ders = Rc::new(self.surface.enclose(uv, true));
        Cell {
            uv,
            place: ders.p,
            node: None,
            fence: self.fence(&uv, &cell.fence),
            ders: Some(ders),
        }
    }

    /// Divide a cell: along the tree, then across its longer side. `None`
    /// when it is too small to divide.
    pub(super) fn split(&self, cell: &Cell) -> Option<[Cell; 2]> {
        self.split_across(cell, None)
    }

    /// [`Skin::split`], inside a patch across the parameter `axis` when one
    /// is given.
    pub(super) fn split_across(&self, cell: &Cell, axis: Option<usize>) -> Option<[Cell; 2]> {
        if let Some(parts) = cell.node.and_then(|n| self.nodes[n].parts) {
            return Some(parts.map(|k| {
                let node = &self.nodes[k];
                Cell {
                    uv: node.uv,
                    place: node.place,
                    node: Some(k),
                    ders: None,
                    fence: self.fence(&node.uv, &cell.fence),
                }
            }));
        }
        let first = axis.unwrap_or_else(|| {
            let d = self.ders(cell);
            let length = |k: usize| crate::freeform::ring::norm(&d.d[k]).hi() * cell.uv[k].width();
            usize::from(length(1) > length(0))
        });
        for k in [first, 1 - first] {
            let (lo, hi) = (cell.uv[k].lo(), cell.uv[k].hi());
            let m = 0.5 * (lo + hi);
            if lo < m && m < hi {
                return Some([(lo, m), (m, hi)].map(|(a, b)| {
                    let mut uv = cell.uv;
                    uv[k] = Iv::new(a, b);
                    self.part(cell, uv)
                }));
            }
        }
        None
    }

    /// Whether the face holds the surface point at in-domain parameters
    /// off its edges.
    pub(super) fn member(&self, uv: [f64; 2]) -> Membership {
        if self.rails.is_empty() {
            return Membership::In;
        }
        let domain = self.surface.domain();
        let ray = |at: [f64; 2], axis: usize, up: bool| Leg {
            axis,
            level: at[1 - axis],
            from: at[axis],
            to: if up { domain[axis].1 } else { domain[axis].0 },
        };
        let mut paths = 0;
        for axis in [0, 1] {
            for up in [true, false] {
                match self.walk(&[ray(uv, axis, up)]) {
                    Some(Membership::Unknown) | None => {}
                    Some(found) => return found,
                }
            }
        }
        // By way of a panel, which the second leg then meets.
        let step = (self.rails.len() / 16).max(1);
        for share in [0.5, 0.31, 0.83] {
            for rail in self.rails.iter().step_by(step) {
                let target = rail.q.map(|q| value(&q, share));
                for axis in [0, 1] {
                    let first = Leg {
                        axis,
                        level: uv[1 - axis],
                        from: uv[axis],
                        to: target[axis],
                    };
                    let mut corner = uv;
                    corner[axis] = target[axis];
                    let up = target[1 - axis] > uv[1 - axis];
                    match self.walk(&[first, ray(corner, 1 - axis, up)]) {
                        Some(Membership::Unknown) | None => {}
                        Some(found) => return found,
                    }
                    paths += 1;
                }
            }
            if paths > PATHS {
                break;
            }
        }
        Membership::Unknown
    }

    /// Follow a path to its first crossing: `None` when it meets nothing.
    fn walk(&self, legs: &[Leg]) -> Option<Membership> {
        for (k, leg) in legs.iter().enumerate() {
            let last = k + 1 == legs.len();
            let mut events = Vec::new();
            for rail in &self.rails {
                self.meet(rail, leg, &mut events);
            }
            for joint in &self.joints {
                let (c, k) = (1 - leg.axis, leg.axis);
                let (lo, hi) = (leg.from.min(leg.to), leg.from.max(leg.to));
                if joint.lo[c] <= leg.level
                    && joint.hi[c] >= leg.level
                    && joint.lo[k] <= hi
                    && joint.hi[k] >= lo
                {
                    events.push(leg.event(joint.lo[k], joint.hi[k], None));
                }
            }
            events.sort_by(|a, b| a.near.total_cmp(&b.near));
            let Some(first) = events.first() else {
                continue;
            };
            let apart = APART * self.width[leg.axis];
            // The last leg ends on the border of the domain, where an edge
            // may well run: a crossing there counts.
            let clear = first.near > apart
                && (last || first.far < (leg.to - leg.from).abs() - apart)
                && events.get(1).is_none_or(|e| e.near > first.far + apart);
            let Some(slope) = first.slope.filter(|_| clear) else {
                return Some(Membership::Unknown);
            };
            // Turning from the loop's direction to the path's: negative when
            // the path passes to the right, away from the material.
            let way = if leg.to > leg.from { 1.0 } else { -1.0 };
            let turn = if leg.axis == 0 {
                -slope * way
            } else {
                slope * way
            };
            return Some(if turn * self.sign < 0.0 {
                Membership::In
            } else {
                Membership::Out
            });
        }
        None
    }

    /// The crossings of a leg with a panel.
    fn meet(&self, rail: &Rail, leg: &Leg, events: &mut Vec<Event>) {
        let (k, c) = (leg.axis, 1 - leg.axis);
        let fine = FINE * self.width[c];
        let (lo, hi) = (leg.from.min(leg.to), leg.from.max(leg.to));
        let slack = APART * self.width[k];
        if rail.hull[c].0 > leg.level + fine
            || rail.hull[c].1 < leg.level - fine
            || rail.hull[k].0 > hi + slack
            || rail.hull[k].1 < lo - slack
        {
            return;
        }
        let mut stack = vec![(rail.q[c].map(|x| x - leg.level), rail.q[k], 0)];
        while let Some((f, x, depth)) = stack.pop() {
            let (low, high) = range_of(&f);
            let (left, right) = range_of(&x);
            if low > fine || high < -fine || left > hi + slack || right < lo - slack {
                continue;
            }
            let rising = f.windows(2).all(|w| w[1] > w[0]);
            let falling = f.windows(2).all(|w| w[1] < w[0]);
            let ends = [f[0], f[DEGREE]];
            if (rising || falling) && ends.iter().all(|e| e.abs() > fine) {
                if (ends[0] > 0.0) != (ends[1] > 0.0) {
                    let (mut a, mut b) = (0.0, 1.0);
                    for _ in 0..60 {
                        let m = 0.5 * (a + b);
                        if (value(&f, m) > 0.0) == rising {
                            b = m;
                        } else {
                            a = m;
                        }
                    }
                    let at = value(&x, 0.5 * (a + b));
                    if at >= lo - slack && at <= hi + slack {
                        let slope = if rising { rail.way } else { -rail.way };
                        events.push(leg.event(at, at, Some(slope)));
                    }
                }
                continue;
            }
            // Along the leg, or a touch too fine to divide.
            if depth >= DEPTH || low >= -fine && high <= fine {
                events.push(leg.event(left, right, None));
                continue;
            }
            let ([f0, f1], [x0, x1]) = (halves(&f), halves(&x));
            stack.push((f1, x1, depth + 1));
            stack.push((f0, x0, depth + 1));
        }
    }

    /// The surface point nearest to `p` among those Newton's method reaches
    /// from the nearest cells: its parameters and distance. A point on the
    /// surface is found to rounding.
    pub(super) fn foot(&self, p: Vec3) -> ([f64; 2], f64) {
        let good = 1e-13 * (1.0 + self.surface.reach());
        let domain = self.surface.domain();
        let mut best = (domain.map(|d| 0.5 * (d.0 + d.1)), f64::INFINITY);
        for axis in 0..2 {
            for (side, pole) in self.surface.poles(axis).into_iter().enumerate() {
                if let Some(q) = pole
                    && q.dist(p) < best.1
                {
                    let mut uv = domain.map(|d| 0.5 * (d.0 + d.1));
                    uv[axis] = [domain[axis].0, domain[axis].1][side];
                    best = (uv, q.dist(p));
                }
            }
        }
        let mut open = vec![(away(&self.nodes[0].place, p).0, self.nodes[0].uv, Some(0))];
        for _ in 0..VISITS {
            let Some((low, uv, node)) = open.pop() else {
                break;
            };
            // A nearer point by a small share is one Newton's method missed
            // from here; it is not looked for.
            if best.1 <= good || low >= 0.9 * best.1 {
                break;
            }
            let parts = if let Some(parts) = node.and_then(|n| self.nodes[n].parts) {
                parts.map(|k| (self.nodes[k].place, self.nodes[k].uv, Some(k)))
            } else {
                let found = self.descend(p, uv.map(Iv::mid));
                if found.1 < best.1 {
                    best = found;
                }
                let k = usize::from(uv[1].width() / self.width[1] > uv[0].width() / self.width[0]);
                let m = uv[k].mid();
                if !(uv[k].lo() < m && m < uv[k].hi()) {
                    continue;
                }
                [(uv[k].lo(), m), (m, uv[k].hi())].map(|(a, b)| {
                    let mut part = uv;
                    part[k] = Iv::new(a, b);
                    (self.surface.over(part, false).p, part, None)
                })
            };
            for (place, uv, node) in parts {
                let low = away(&place, p).0;
                if low < best.1 {
                    let at = open.partition_point(|o| o.0 > low);
                    open.insert(at, (low, uv, node));
                }
            }
        }
        best
    }

    /// Enclosure of the distance of `p` from the surface, sharp at the
    /// guard length: below it, or certified above.
    pub(super) fn gap(&self, p: Vec3) -> Interval {
        let most = self.foot(p).1 * (1.0 + 1e-12) + 1e-14 * self.surface.reach();
        let clear = most > EPS_OFF
            && matches!(on_surface(&self.surface, p, EPS_OFF), Ok(feet) if feet.is_empty());
        ispan(if clear { EPS_OFF.next_up() } else { 0.0 }, most)
    }

    /// Newton's method for the nearest point from `uv`.
    fn descend(&self, p: Vec3, mut uv: [f64; 2]) -> ([f64; 2], f64) {
        let domain = self.surface.domain();
        let mut best = (uv, p.dist(self.surface.eval(uv)));
        for _ in 0..30 {
            let d = self.surface.eval_derivs(uv, 2);
            let w = d.p - p;
            let g = [w.dot(d.du), w.dot(d.dv)];
            let (e, f, k) = (d.du.dot(d.du), d.du.dot(d.dv), d.dv.dot(d.dv));
            let (a, b, c) = (e + w.dot(d.duu), f + w.dot(d.duv), k + w.dot(d.dvv));
            let (a, b, c) = if a > 0.0 && c > 0.0 && a * c - b * b > 1e-6 * a * c {
                (a, b, c)
            } else {
                (e, f, k)
            };
            let det = a * c - b * b;
            let step = [(g[0] * c - g[1] * b) / det, (g[1] * a - g[0] * b) / det];
            if !(step[0].is_finite() && step[1].is_finite()) {
                break;
            }
            let mut moved = 0.0_f64;
            for k in 0..2 {
                let most = 0.2 * self.width[k];
                let x = uv[k] - step[k].clamp(-most, most);
                let (lo, hi) = domain[k];
                let x = match self.surface.period(k) {
                    Some(period) if x < lo => x + period,
                    Some(period) if x > hi => x - period,
                    _ => x.clamp(lo, hi),
                };
                moved = moved.max((x - uv[k]).abs() / self.width[k]);
                uv[k] = x;
            }
            let gap = p.dist(self.surface.eval(uv));
            if gap < best.1 {
                best = (uv, gap);
            }
            if moved <= 1e-15 {
                break;
            }
        }
        best
    }

    /// Extent of the face in a parameter. In a closed direction it may run
    /// on past the domain. `None` when undecided.
    pub(super) fn extent(&self, axis: usize) -> Option<(f64, f64)> {
        let domain = self.surface.domain();
        let (lo, hi) = domain[axis];
        let whole = self.width[axis];
        let mut spans: Vec<(f64, f64)> = self.rails.iter().map(|r| reach(&r.q[axis])).collect();
        if spans.is_empty() {
            return Some((lo, hi));
        }
        spans.sort_by(|a, b| a.0.total_cmp(&b.0));
        // The strip of the domain beside no panel lies in the face or not as
        // a whole.
        let inside = |a: f64, b: f64| {
            let mut at = domain.map(|d| d.0.midpoint(d.1));
            at[axis] = a.midpoint(b);
            match self.member(at) {
                Membership::In => Some(true),
                Membership::Out => Some(false),
                Membership::Unknown => None,
            }
        };
        let first = spans[0].0;
        let mut end = spans[0].1;
        let fine = APART * whole;
        let mut widest: Option<(f64, f64)> = None;
        let mut gap = |a: f64, b: f64| -> Option<()> {
            if widest.is_none_or(|w| b - a > w.1 - w.0) && !inside(a, b)? {
                widest = Some((a, b));
            }
            Some(())
        };
        for s in &spans[1..] {
            if self.surface.period(axis).is_some() && s.0 > end + fine {
                gap(end, s.0)?;
            }
            end = end.max(s.1);
        }
        if self.surface.period(axis).is_none() {
            let low = first > lo + fine && inside(lo, first)?;
            let high = end < hi - fine && inside(end, hi)?;
            return Some((if low { lo } else { first }, if high { hi } else { end }));
        }
        // The gap over the seam, tested on its longer side of it.
        let (below, above) = (first - lo, hi - end);
        if below + above > fine
            && widest.is_none_or(|w| below + above > w.1 - w.0)
            && !(if below > above {
                inside(lo, first)
            } else {
                inside(end, hi)
            })?
        {
            return Some((first, end));
        }
        Some(widest.map_or((lo, hi), |(a, b)| (b, a + whole)))
    }

    /// Box around the face: that of cells which are not outside it.
    pub(super) fn bbox(&self) -> Aabb3 {
        let mut out = Aabb3::empty();
        self.visit(&mut |place| {
            let [x, y, z] = place;
            out = out.union(Aabb3::from_points(&[
                Vec3::new(x.lo(), y.lo(), z.lo()),
                Vec3::new(x.hi(), y.hi(), z.hi()),
            ]));
        });
        out
    }

    /// Bounds of `d · x` over the face.
    pub(super) fn span_along(&self, d: Vec3) -> (f64, f64) {
        let d = d.to_array().map(Iv::pt);
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
        self.visit(&mut |p| {
            let h = p[0] * d[0] + p[1] * d[1] + p[2] * d[2];
            low = low.min(h.lo());
            high = high.max(h.hi());
        });
        (low, high)
    }

    /// Boxes of cells that cover the face, small against it.
    fn visit(&self, take: &mut dyn FnMut([Iv; 3])) {
        let small = 0.1 * self.root().size();
        let mut stack = vec![self.root()];
        while let Some(cell) = stack.pop() {
            if matches!(cell.fence, Fence::Out) {
                continue;
            }
            if cell.size() <= small {
                take(cell.place);
                continue;
            }
            match self.split(&cell) {
                Some(parts) => stack.extend(parts),
                None => take(cell.place),
            }
        }
    }
}

impl Leg {
    /// An event between two values of the leg's parameter.
    fn event(&self, a: f64, b: f64, slope: Option<f64>) -> Event {
        let way = if self.to > self.from { 1.0 } else { -1.0 };
        let (x, y) = ((a - self.from) * way, (b - self.from) * way);
        Event {
            near: x.min(y),
            far: x.max(y),
            slope,
        }
    }
}
