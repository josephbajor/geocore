//! Conservative culling: which pairs cannot matter.
//!
//! Every index here answers "which items could possibly satisfy the exact
//! predicate", never "which items do": a query returns a superset, in
//! ascending item order, and the caller still runs the certified predicate
//! on each candidate. Skipping a non-candidate is justified by a bound far
//! wider than the predicate's own guard band, so results do not depend on
//! the index at all.
//!
//! * [`Tree`] — a static hierarchy of boxes, pruned by any monotone box
//!   test (box overlap, a line passing near, a ray).
//! * [`Anchors`] — a growing hash grid of one characteristic point per
//!   surface or curve: coincident carriers have coincident anchors.
//! * [`OffSurface`] — a floating-point filter for "this curve certainly
//!   does not lie in that surface".

use crate::geom::{Curve, Surface, TAU};
use crate::geom_meet::{Extent, foot};
use crate::geom_track::{Path, Track};
use kgeom::vec::Vec3;
use std::collections::BTreeMap;

/// A box `(lo, hi)`.
pub type Bx = (Vec3, Vec3);

/// Items per leaf.
const LEAF: usize = 4;

#[derive(Debug, Clone, Copy)]
struct Node {
    bx: Bx,
    /// Item range of the subtree in `items`.
    from: usize,
    to: usize,
    /// Children, or `None` for a leaf.
    kids: Option<[usize; 2]>,
}

/// A static hierarchy of boxes.
#[derive(Debug, Clone, Default)]
pub struct Tree {
    nodes: Vec<Node>,
    items: Vec<(usize, Bx)>,
}

fn hull(items: &[(usize, Bx)]) -> Bx {
    items
        .iter()
        .map(|i| i.1)
        .reduce(super::model::box_union)
        .unwrap_or_default()
}

impl Tree {
    /// Index `items` (identifier and box).
    pub fn new(items: Vec<(usize, Bx)>) -> Tree {
        let mut t = Tree {
            nodes: Vec::new(),
            items,
        };
        if t.items.is_empty() {
            return t;
        }
        let n = t.items.len();
        t.nodes.push(Node {
            bx: hull(&t.items),
            from: 0,
            to: n,
            kids: None,
        });
        let mut todo = vec![0usize];
        while let Some(i) = todo.pop() {
            let Node { bx, from, to, .. } = t.nodes[i];
            if to - from <= LEAF {
                continue;
            }
            let d = (bx.1 - bx.0).to_array();
            let k = if d[0] >= d[1] && d[0] >= d[2] {
                0
            } else if d[1] >= d[2] {
                1
            } else {
                2
            };
            let key = |b: &Bx| b.0.to_array()[k] + b.1.to_array()[k];
            let half = (to - from) / 2;
            t.items[from..to].select_nth_unstable_by(half, |a, b| {
                key(&a.1).total_cmp(&key(&b.1)).then(a.0.cmp(&b.0))
            });
            let mid = from + half;
            let first = t.nodes.len();
            for (a, b) in [(from, mid), (mid, to)] {
                t.nodes.push(Node {
                    bx: hull(&t.items[a..b]),
                    from: a,
                    to: b,
                    kids: None,
                });
                todo.push(t.nodes.len() - 1);
            }
            t.nodes[i].kids = Some([first, first + 1]);
        }
        t
    }

    /// Identifiers of the items whose box passes `hit`, ascending. `hit`
    /// must be monotone: true for every box containing one it accepts.
    pub fn query(&self, hit: impl Fn(&Bx) -> bool) -> Vec<usize> {
        let mut out = Vec::new();
        if self.nodes.is_empty() {
            return out;
        }
        let mut stack = vec![0usize];
        while let Some(i) = stack.pop() {
            let n = &self.nodes[i];
            if !hit(&n.bx) {
                continue;
            }
            match n.kids {
                Some(k) => stack.extend(k),
                None => out.extend(
                    self.items[n.from..n.to]
                        .iter()
                        .filter(|it| hit(&it.1))
                        .map(|it| it.0),
                ),
            }
        }
        out.sort_unstable();
        out
    }
}

/// Parameter interval of a line inside a box inflated by `pad`.
pub fn line_in_box(o: Vec3, d: Vec3, b: Bx, pad: f64) -> Option<(f64, f64)> {
    let (o, d) = (o.to_array(), d.to_array());
    let (lo, hi) = (b.0.to_array(), b.1.to_array());
    let mut t0 = f64::NEG_INFINITY;
    let mut t1 = f64::INFINITY;
    for k in 0..3 {
        if d[k].abs() < 1e-300 {
            if o[k] < lo[k] - pad || o[k] > hi[k] + pad {
                return None;
            }
        } else {
            let a = (lo[k] - pad - o[k]) / d[k];
            let c = (hi[k] + pad - o[k]) / d[k];
            t0 = t0.max(a.min(c));
            t1 = t1.min(a.max(c));
        }
    }
    (t0 <= t1).then_some((t0, t1))
}

/// Anchors of coincident carriers are closer than this. The coincidence
/// predicates give up on "certainly distinct" only below a few `EPS_OFF`
/// (`1e-7`) of deviation over the extent, which moves an anchor at most
/// [`NEAR`] extents away from the reference point by under `1e-6`.
const ANCHOR_TOL: f64 = 4e-6;
/// Cell size of the anchor grid.
const ANCHOR_CELL: f64 = 2e-5;
/// Anchors farther from the reference point than this many extents have no
/// bounded displacement and are always candidates.
const NEAR: f64 = 4.0;

/// Where a carrier is looked up.
enum Anchor {
    /// By class and point.
    At(u8, Vec3),
    /// Against everything.
    Loose,
}

/// Index of the surfaces (or curves) seen so far by anchor point.
#[derive(Debug, Clone, Default)]
pub struct Anchors {
    grid: BTreeMap<(u8, i64, i64, i64), Vec<usize>>,
    loose: Vec<usize>,
    count: usize,
}

/// A reference point in general position near the centre of the extent, so
/// that carriers through one common point still have distinct anchors.
fn reference(ext: &Extent) -> Vec3 {
    ext.center + Vec3::new(0.137_035_9, 0.271_828_1, 0.161_803_3) * ext.len
}

fn surface_anchor(s: &Surface, ext: &Extent) -> Anchor {
    let r = reference(ext);
    let near = |k: u8, p: Vec3| {
        if (p - r).norm() <= NEAR * ext.len {
            Anchor::At(k, p)
        } else {
            Anchor::Loose
        }
    };
    match s {
        Surface::Plane(f) => near(0, r - f.z * (r - f.o).dot(f.z)),
        Surface::Cyl(f, _) => near(1, foot(f.o, f.z, r)),
        Surface::Sphere(f, _) => near(2, f.o),
        Surface::Cone(c) => near(3, c.apex()),
        Surface::Torus(f, ..) => near(4, f.o),
    }
}

fn curve_anchor(c: &Track, ext: &Extent) -> Anchor {
    let r = reference(ext);
    let Some(c) = c.plain() else {
        return Anchor::Loose;
    };
    match c {
        Curve::Line { o, d } => {
            let p = foot(o, d, r);
            if (p - r).norm() <= NEAR * ext.len {
                Anchor::At(0, p)
            } else {
                Anchor::Loose
            }
        }
        Curve::Circle(f, _) => Anchor::At(1, f.o),
        // Ellipses are compared with circles too, by sampled distances.
        Curve::Ellipse(..) => Anchor::Loose,
    }
}

impl Anchors {
    fn insert(&mut self, a: Anchor) {
        let id = self.count;
        self.count += 1;
        match a {
            Anchor::At(k, p) => match cell_range(p, 0.0) {
                Some((c, _)) => self.grid.entry((k, c[0], c[1], c[2])).or_default().push(id),
                None => self.loose.push(id),
            },
            Anchor::Loose => self.loose.push(id),
        }
    }

    fn candidates(&self, a: Anchor) -> Vec<usize> {
        let Anchor::At(k, p) = a else {
            return (0..self.count).collect();
        };
        let Some((lo, hi)) = cell_range(p, ANCHOR_TOL) else {
            return (0..self.count).collect();
        };
        let mut out = self.loose.clone();
        for x in lo[0]..=hi[0] {
            for y in lo[1]..=hi[1] {
                for z in lo[2]..=hi[2] {
                    if let Some(l) = self.grid.get(&(k, x, y, z)) {
                        out.extend(l);
                    }
                }
            }
        }
        out.sort_unstable();
        out
    }

    /// Register the next surface.
    pub fn add_surface(&mut self, s: &Surface, ext: &Extent) {
        self.insert(surface_anchor(s, ext));
    }

    /// Registered surfaces that may coincide with `s`, ascending.
    pub fn surfaces_like(&self, s: &Surface, ext: &Extent) -> Vec<usize> {
        self.candidates(surface_anchor(s, ext))
    }

    /// Register the next curve.
    pub fn add_curve(&mut self, c: &Track, ext: &Extent) {
        self.insert(curve_anchor(c, ext));
    }

    /// Registered curves that may coincide with `c`, ascending.
    pub fn curves_like(&self, c: &Track, ext: &Extent) -> Vec<usize> {
        self.candidates(curve_anchor(c, ext))
    }
}

/// Grid cells touched by `p` inflated by `pad`.
fn cell_range(p: Vec3, pad: f64) -> Option<([i64; 3], [i64; 3])> {
    let mut lo = [0i64; 3];
    let mut hi = [0i64; 3];
    for (k, x) in p.to_array().into_iter().enumerate() {
        let (a, b) = (
            ((x - pad) / ANCHOR_CELL).floor(),
            ((x + pad) / ANCHOR_CELL).floor(),
        );
        if !(a.abs() < 1e15 && b.abs() < 1e15) {
            return None;
        }
        lo[k] = a as i64;
        hi[k] = b as i64;
    }
    Some((lo, hi))
}

/// A sample point of a curve is off a surface that contains the curve, or
/// that the containment test cannot separate from it, by less than this:
/// the test then bounds the deviation over the extent by a few `EPS_OFF`.
const OFF_TOL: f64 = 2e-6;

/// Planes with one normal: a range of the list of offsets.
#[derive(Debug)]
struct Stack {
    n: Vec3,
    from: usize,
    to: usize,
}

/// Cylinders with one axis direction, seen along it.
#[derive(Debug)]
struct Bundle {
    a: Vec3,
    e: [Vec3; 2],
    /// Per cylinder a point of its axis, its radius and its support.
    cyls: Vec<(Vec3, f64, usize)>,
    /// Boxes of the cylinders' circles in the plane across the axis.
    tree: Tree,
}

/// Filter for `curve_in_surface`: supports grouped by direction, so that one
/// lookup per direction finds those a point lies on.
#[derive(Debug, Default)]
pub struct OffSurface {
    planes: Vec<Stack>,
    /// `(offset, support)`, ascending within each stack.
    offsets: Vec<(f64, usize)>,
    cyls: Vec<Bundle>,
    others: Vec<usize>,
}

/// Bit pattern of a direction, the same for opposite directions.
fn direction_key(d: Vec3) -> [u64; 3] {
    let a = d.to_array();
    let flip = a.iter().find(|x| **x != 0.0).is_some_and(|x| *x < 0.0);
    a.map(|x| ((if flip { -x } else { x }) + 0.0).to_bits())
}

/// The direction shared by a key.
fn direction_of(k: [u64; 3]) -> Vec3 {
    Vec3::from_array(k.map(f64::from_bits))
}

impl OffSurface {
    /// Filter over the given supports, in order. `scale` bounds the
    /// coordinates in play.
    pub fn new<'a>(surfs: impl Iterator<Item = &'a Surface>, scale: f64) -> OffSurface {
        let mut planes: BTreeMap<[u64; 3], Vec<(f64, usize)>> = BTreeMap::new();
        let mut cyls: BTreeMap<[u64; 3], Vec<(Vec3, f64, usize)>> = BTreeMap::new();
        let mut others = Vec::new();
        for (i, s) in surfs.enumerate() {
            match s {
                Surface::Plane(f) => {
                    let k = direction_key(f.z);
                    let at = f.o.dot(direction_of(k));
                    planes.entry(k).or_default().push((at, i));
                }
                Surface::Cyl(f, r) => {
                    cyls.entry(direction_key(f.z))
                        .or_default()
                        .push((f.o, *r, i));
                }
                _ => others.push(i),
            }
        }
        let mut offsets = Vec::new();
        let planes = planes
            .into_iter()
            .map(|(k, mut at)| {
                at.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
                let from = offsets.len();
                offsets.extend(at);
                Stack {
                    n: direction_of(k),
                    from,
                    to: offsets.len(),
                }
            })
            .collect();
        let tol = off_tol(scale);
        let cyls = cyls
            .into_iter()
            .map(|(k, cyls)| {
                let a = direction_of(k);
                let hint = if a.x.abs() < 0.7 {
                    Vec3::new(1.0, 0.0, 0.0)
                } else {
                    Vec3::new(0.0, 1.0, 0.0)
                };
                let e1 = a.cross(hint).normalized().unwrap_or(hint);
                let e = [e1, a.cross(e1)];
                let boxes = cyls.iter().enumerate().map(|(j, &(o, r, _))| {
                    let (c, h) = (across(o, &e), r + tol);
                    (j, (c - Vec3::new(h, h, 0.0), c + Vec3::new(h, h, 0.0)))
                });
                let tree = Tree::new(boxes.collect());
                Bundle { a, e, cyls, tree }
            })
            .collect();
        OffSurface {
            planes,
            offsets,
            cyls,
            others,
        }
    }

    /// Supports that may contain `c`, ascending: those within [`OFF_TOL`]
    /// of two of the points the containment test itself looks at (points of
    /// a line within one extent of the centre, and of a closed curve).
    pub fn candidates(&self, c: &Track, ext: &Extent, scale: f64) -> Vec<usize> {
        let (p, q) = if let Some(two) = c.witnesses() {
            two
        } else if c.closed() {
            (c.eval(0.0), c.eval(TAU * 11.0 / 32.0))
        } else {
            let tc = c.param(ext.center);
            (
                c.eval(tc + ext.len * (3.0 / 8.0 - 1.0)),
                c.eval(tc + ext.len * (14.0 / 8.0 - 1.0)),
            )
        };
        let tol = off_tol(scale);
        let mut out = self.others.clone();
        for s in &self.planes {
            let (hp, hq) = (s.n.dot(p), s.n.dot(q));
            if (hp - hq).abs() > 2.0 * tol {
                continue;
            }
            let at = &self.offsets[s.from..s.to];
            let from = at.partition_point(|x| x.0 < hp - tol);
            let near = at[from..].iter().take_while(|x| x.0 <= hp + tol);
            out.extend(near.map(|x| x.1));
        }
        for b in &self.cyls {
            let (cp, cq) = (across(p, &b.e), across(q, &b.e));
            let inside =
                |x: Vec3, bx: &Bx| x.x >= bx.0.x && x.x <= bx.1.x && x.y >= bx.0.y && x.y <= bx.1.y;
            for j in b.tree.query(|bx| inside(cp, bx) && inside(cq, bx)) {
                let (o, r, i) = b.cyls[j];
                let off = |p: Vec3| {
                    let w = p - o;
                    ((w - b.a * w.dot(b.a)).norm() - r).abs() > tol
                };
                if !(off(p) || off(q)) {
                    out.push(i);
                }
            }
        }
        out.sort_unstable();
        out
    }
}

/// [`OFF_TOL`] plus the rounding of the filter's own arithmetic, which
/// grows with the coordinates.
fn off_tol(scale: f64) -> f64 {
    OFF_TOL + 1e-13 * scale
}

/// Coordinates of a point in the plane spanned by `e`.
fn across(p: Vec3, e: &[Vec3; 2]) -> Vec3 {
    Vec3::new(p.dot(e[0]), p.dot(e[1]), 0.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::boolean::model::boxes_overlap;
    use crate::boolean::tests::fixtures::Lcg;
    use crate::geom::Fr;
    use crate::geom_meet::{Rel, curve_in_surface, same_curve, same_surface};

    fn point(r: &mut Lcg, s: f64) -> Vec3 {
        Vec3::new(r.next() - 0.5, r.next() - 0.5, r.next() - 0.5) * (2.0 * s)
    }

    fn fr(r: &mut Lcg) -> Fr {
        let z = point(r, 1.0).normalized().unwrap();
        let x = z.cross(point(r, 1.0)).normalized().unwrap();
        let o = point(r, 1.0);
        Fr {
            o,
            x,
            y: z.cross(x),
            z,
        }
    }

    #[test]
    fn a_tree_query_is_the_filtered_list() {
        let mut r = Lcg(7);
        for n in [0usize, 1, 4, 5, 63, 200] {
            let boxes: Vec<(usize, Bx)> = (0..n)
                .map(|i| {
                    let (p, d) = (point(&mut r, 5.0), point(&mut r, 0.5));
                    (i, (p.min(p + d), p.max(p + d)))
                })
                .collect();
            let tree = Tree::new(boxes.clone());
            for _ in 0..40 {
                let (p, d) = (point(&mut r, 5.0), point(&mut r, 2.0));
                let q = (p.min(p + d), p.max(p + d));
                let u = d.normalized().unwrap();
                let tests: [&dyn Fn(&Bx) -> bool; 2] = [&|b| boxes_overlap(*b, q, 1e-7), &|b| {
                    line_in_box(p, u, *b, 1e-7).is_some()
                }];
                for hit in tests {
                    let want: Vec<usize> =
                        boxes.iter().filter(|b| hit(&b.1)).map(|b| b.0).collect();
                    assert_eq!(tree.query(hit), want);
                }
            }
        }
    }

    /// The indexes may only drop pairs the certified predicates call
    /// unrelated. Carriers are perturbed copies of each other with offsets
    /// from below the coincidence threshold to beyond the guard band.
    #[test]
    fn culled_carriers_are_certainly_distinct() {
        let mut r = Lcg(11);
        let ext = Extent {
            center: Vec3::new(0.2, -0.1, 0.3),
            len: 3.0,
        };
        let (mut surfs, mut curves) = (Vec::new(), Vec::new());
        for _ in 0..12 {
            let base = fr(&mut r);
            for k in 0..6 {
                let mut f = base;
                f.o += point(&mut r, 1.0) * 3e-9 * 6f64.powi(k);
                let rad = 0.7 + 1e-9 * 5f64.powi(k);
                surfs.push(Surface::Plane(f));
                surfs.push(Surface::Cyl(f, rad));
                surfs.push(Surface::Sphere(f, rad));
                surfs.push(Surface::Torus(f, 2.0 * rad, rad));
                curves.push(Curve::Circle(f, rad));
                curves.push(Curve::Ellipse(f, 1.5 * rad, rad));
                curves.push(Curve::Line { o: f.o, d: f.z });
                curves.push(Curve::Line {
                    o: f.o + f.x * rad,
                    d: f.z,
                });
                curves.push(Curve::Line { o: f.o, d: f.x });
            }
        }
        let (mut known, mut kept, mut total) = (Anchors::default(), 0, 0);
        for (i, s) in surfs.iter().enumerate() {
            let near = known.surfaces_like(s, &ext);
            for (j, t) in surfs[..i].iter().enumerate() {
                assert!(near.contains(&j) || same_surface(t, s, &ext) == Rel::No);
            }
            known.add_surface(s, &ext);
            (kept, total) = (kept + near.len(), total + i);
        }
        assert!(kept * 10 < total, "{kept} of {total}");
        let mut known = Anchors::default();
        for (i, c) in curves.iter().enumerate() {
            let near = known.curves_like(&(*c).into(), &ext);
            for (j, d) in curves[..i].iter().enumerate() {
                assert!(near.contains(&j) || same_curve(d, c, &ext) == Rel::No);
            }
            known.add_curve(&(*c).into(), &ext);
        }
        let scale = 10.0;
        let filter = OffSurface::new(surfs.iter(), scale);
        let (mut kept, mut total) = (0, 0);
        for c in &curves {
            let near = filter.candidates(&(*c).into(), &ext, scale);
            for (j, s) in surfs.iter().enumerate() {
                assert!(near.contains(&j) || curve_in_surface(c, s, &ext) == Rel::No);
            }
            (kept, total) = (kept + near.len(), total + surfs.len());
        }
        // Spheres and tori are always kept.
        assert!(kept * 10 < 6 * total, "{kept} of {total}");
    }
}
