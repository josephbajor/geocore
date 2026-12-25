//! A face as a spline surface with its boundary traced in the parameters.
//!
//! Faces on spline carriers, faces with spline edges, and every analytic
//! face one of them is compared with enter the check in this one form: an
//! analytic carrier has an exact rational copy, off by rounding only. All
//! questions about such faces are then questions about rectangles of the
//! parameter plane, where the loops are certified polynomial paths
//! ([`crate::freeform::trace`]).
//!
//! *Points.* A segment of the parameter plane from a point to a place on a
//! loop stays on the surface, whatever the surface closes on. The first
//! crossing it certifiably has with a path tells on which side the point is.
//!
//! *Cells.* The surface is a tree of rectangles. A cell knows a
//! parallelogram and the distance from it that its points keep, and whether
//! it lies inside the face, outside, or across a path. A path that does not
//! enter a rectangle leaves all of it on one side, so one point decides.

use std::cell::{OnceCell, RefCell};
use std::rc::Rc;
use std::sync::Arc as Shared;

use kgeom::vec::Vec3;
use ktopo::entity::Sense;

use super::Unsure;
use super::chart::follow;
use super::scene::Scene;
use crate::boolean::locate::Loc;
use crate::brep::{Brep, BrepSurface};
use crate::freeform::SplineSurface;
use crate::freeform::arc::Arc;
use crate::freeform::surface::Ders;
use crate::freeform::trace::{DEGREE, Panel, trace};
use crate::measure::freeform::{aim, carrier_sheet};
use crate::numeric::{EPS_OFF, Mag};
use crate::ssi::num::Iv;

/// Distance the paths are refined to: small against the guard band, whose
/// lower end the zones about edges compare it with.
const AIM: f64 = 2e-10;
/// Relative parameter distance below which two crossings are not told apart.
const APART: f64 = 1e-9;
/// Halvings of a path in the test against a rectangle.
const DEPTH: usize = 10;
/// Largest ratio of the sides of a cell.
const NEEDLE: f64 = 16.0;
/// Cells one sheet may have.
const MAX_CELLS: usize = 2_000_000;

/// Bernstein coefficients of one coordinate of a path.
type Row = [f64; DEGREE + 1];

/// One edge use, in the direction that has the face on its left as seen
/// against the natural normal.
pub(super) struct Pass {
    pub edge: usize,
    /// The travel goes along increasing edge parameters.
    pub forward: bool,
    pub lp: usize,
    /// The path in edge order.
    pub panels: Vec<Panel>,
    pub deviation: f64,
}

/// Where a cell lies in its face.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) enum Place {
    Inside,
    Outside,
    Across,
}

/// The place of a cell and the paths, a pass and a panel, that may enter it.
type Lot = (Place, Rc<[(u32, u32)]>);

/// Columns and rows of patches.
type Block = [[usize; 2]; 2];

/// A rectangle of the surface.
pub(super) struct Cell {
    pub rect: [Iv; 2],
    /// Column and row range of the patches it covers.
    span: [[usize; 2]; 2],
    /// Box of its points.
    pub bx: [Iv; 3],
    /// Its middle and half axes, and the distance its points keep from the
    /// parallelogram; one patch only.
    pub flat: Option<Flat>,
    /// Radius about the middle of its box.
    pub reach: f64,
    parent: Option<usize>,
    /// Where it lies, and the paths that may enter it, once asked for.
    lot: OnceCell<Lot>,
    kids: OnceCell<[usize; 2]>,
}

/// First-order form of a cell.
#[derive(Clone, Copy)]
pub(super) struct Flat {
    pub c: Vec3,
    pub ax: [Vec3; 2],
    pub sag: f64,
    /// What the bending along each axis adds to it.
    bow: [f64; 2],
}

pub(super) struct Sheet {
    /// The face.
    pub face: usize,
    pub surface: Shared<SplineSurface>,
    pub passes: Vec<Pass>,
    /// Edges of the face, sorted.
    edges: Vec<usize>,
    pub width: [f64; 2],
    /// Rounding of positions.
    pub noise: f64,
    cells: RefCell<Vec<Rc<Cell>>>,
}

fn middle(p: &[Iv; 3]) -> Vec3 {
    Vec3::new(p[0].mid(), p[1].mid(), p[2].mid())
}

/// Bound of the length of an enclosed vector.
pub(super) fn length(p: &[Iv; 3]) -> f64 {
    let s: f64 = p.iter().map(|x| x.mag() * x.mag()).sum();
    s.sqrt() * (1.0 + 1e-12)
}

/// A range moved along, exactly when it stays.
pub(super) fn moved(range: Iv, by: f64) -> Iv {
    if by == 0.0 { range } else { range + Iv::pt(by) }
}

/// Both halves of a path.
fn halves(q: &[Row; 2]) -> [[Row; 2]; 2] {
    let mut out = [*q, *q];
    for k in 0..2 {
        let mut a = q[k];
        for i in 0..=DEGREE {
            out[0][k][i] = a[0];
            out[1][k][DEGREE - i] = a[DEGREE - i];
            for j in 0..DEGREE - i {
                a[j] = 0.5 * (a[j] + a[j + 1]);
            }
        }
    }
    out
}

/// Whether a path, moved by `shift`, may enter a rectangle.
pub(super) fn enters(q: &[Row; 2], shift: [f64; 2], rect: &[Iv; 2], margin: [f64; 2]) -> bool {
    fn meets(q: &[Row; 2], lo: [f64; 2], hi: [f64; 2], depth: usize) -> bool {
        let mut inside = true;
        for k in 0..2 {
            let a = q[k].iter().copied().fold(f64::INFINITY, f64::min);
            let b = q[k].iter().copied().fold(f64::NEG_INFINITY, f64::max);
            if a > hi[k] || b < lo[k] {
                return false;
            }
            inside &= lo[k] <= a && b <= hi[k];
        }
        let ends = [q[0][0], q[1][0]];
        let starts = (0..2).all(|k| lo[k] <= ends[k] && ends[k] <= hi[k]);
        if inside || starts || depth == 0 {
            return true;
        }
        halves(q).iter().any(|h| meets(h, lo, hi, depth - 1))
    }
    let lo = [0, 1].map(|k| rect[k].lo() - shift[k] - margin[k]);
    let hi = [0, 1].map(|k| rect[k].hi() - shift[k] + margin[k]);
    meets(q, lo, hi, DEPTH)
}

/// A crossing of a segment with a path: its place along the segment, the
/// pass, and whether the segment comes from the left of the loop.
#[derive(Clone, Copy, Debug)]
struct Crossing {
    at: f64,
    pass: usize,
    from_left: bool,
}

/// A place on a path.
#[derive(Clone, Copy)]
struct Anchor {
    uv: [f64; 2],
}

fn cross(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

impl Sheet {
    /// The sheet of a face; undecided when an edge cannot be followed within
    /// `tolerance`.
    pub fn new(brep: &Brep, face: usize, tolerance: f64) -> Result<Sheet, Unsure> {
        let refuse = |what| Unsure { what, near: None };
        let record = &brep.faces[face];
        let surface =
            carrier_sheet(brep, face).ok_or_else(|| refuse("carrier without a spline copy"))?;
        let flat = matches!(brep.surfaces[record.surface.0], BrepSurface::Plane(_));
        let aim = AIM.max(aim(&surface));
        let mut passes = Vec::new();
        for (lp, l) in record.loops.iter().enumerate() {
            let mut own = Vec::new();
            for u in &l.uses {
                let e = &brep.edges[u.edge.0];
                let curve = &brep.curves[e.curve.0];
                let range = crate::check::freeform::range_of(e, curve)
                    .ok_or_else(|| refuse("edge without a range"))?;
                let path = Arc::of(curve, &brep.splines)
                    .and_then(|arc| {
                        let short = flat.then(|| follow(&surface, &arc, range, (tolerance, aim)));
                        let full = || trace(&surface, &arc, range, tolerance, aim).ok();
                        short.flatten().or_else(full)
                    })
                    .ok_or_else(|| refuse("path of an edge on a spline face"))?;
                own.push(Pass {
                    edge: u.edge.0,
                    forward: u.sense == record.sense,
                    lp,
                    panels: path.panels,
                    deviation: path.deviation,
                });
            }
            if record.sense == Sense::Reversed {
                own.reverse();
            }
            passes.extend(own);
        }
        let mut edges: Vec<usize> = passes.iter().map(|p| p.edge).collect();
        edges.sort_unstable();
        let width = surface.domain().map(|d| d.1 - d.0);
        let noise = 256.0 * f64::EPSILON * surface.reach().max(1.0);
        let sheet = Sheet {
            face,
            surface,
            passes,
            edges,
            width,
            noise,
            cells: RefCell::default(),
        };
        let near: Vec<(u32, u32)> = sheet
            .passes
            .iter()
            .enumerate()
            .flat_map(|(i, p)| (0..p.panels.len()).map(move |j| (i as u32, j as u32)))
            .collect();
        let count = [0, 1].map(|k| sheet.surface.cuts()[k].len() - 1);
        let whole = if near.is_empty() {
            Place::Inside
        } else {
            Place::Across
        };
        let root = sheet.cell(count.map(|n| [0, n]), None, None);
        let _ = root.lot.set((whole, Rc::from(near)));
        sheet.cells.borrow_mut().push(Rc::new(root));
        Ok(sheet)
    }

    pub fn eval(&self, uv: [f64; 2]) -> Vec3 {
        self.surface.eval(uv)
    }

    /// Unit natural normal.
    pub fn normal(&self, uv: [f64; 2]) -> Option<Vec3> {
        self.surface.normal(uv)
    }

    /// The period of a direction, zero for an open one.
    pub fn period(&self, k: usize) -> f64 {
        self.surface.period(k).unwrap_or(0.0)
    }

    /// Turned as on a torus: no loop separates the surface by itself.
    fn double(&self) -> bool {
        self.period(0) > 0.0 && self.period(1) > 0.0
    }

    /// Whole-period moves under which a rectangle may meet the domain.
    pub fn moves(&self) -> Vec<[f64; 2]> {
        let along = |k: usize| match self.period(k) {
            0.0 => vec![0.0],
            p => vec![-p, 0.0, p],
        };
        let (us, vs) = (along(0), along(1));
        us.iter()
            .flat_map(|&u| vs.iter().map(move |&v| [u, v]))
            .collect()
    }

    /// Position and derivatives over a rectangle that may run past the seam.
    pub fn over(&self, rect: [Iv; 2]) -> Option<Ders<Iv>> {
        let hull = |a: [Iv; 3], b: [Iv; 3]| core::array::from_fn(|k| a[k].hull(b[k]));
        let parts = [0, 1].map(|k| self.parts(k, rect[k]));
        let mut out: Option<Ders<Iv>> = None;
        for &(i, u) in &parts[0] {
            for &(j, v) in &parts[1] {
                let patch = &self.surface.patches()[self.surface.patch_index([i, j])];
                let next = patch.over([u, v], false);
                out = Some(out.map_or(next, |old| Ders {
                    p: hull(old.p, next.p),
                    d: [hull(old.d[0], next.d[0]), hull(old.d[1], next.d[1])],
                    dd: old.dd,
                }));
            }
        }
        out
    }

    /// The columns or rows of patches a parameter range meets, with its part
    /// in each. Derivatives are quotients by the width of the part, so none
    /// is taken thinner than a millionth of its patch.
    fn parts(&self, k: usize, range: Iv) -> Vec<(usize, Iv)> {
        const THIN: f64 = 1e-6;
        let cuts = &self.surface.cuts()[k];
        let mut out = Vec::new();
        let shifts: &[f64] = if self.period(k) > 0.0 {
            &[-1.0, 0.0, 1.0]
        } else {
            &[0.0]
        };
        for m in shifts {
            let r = moved(range, m * self.period(k));
            for (cell, w) in cuts.windows(2).enumerate() {
                let (lo, hi) = (r.lo().max(w[0]), r.hi().min(w[1]));
                // One point in common with a neighbour adds nothing.
                if lo > hi || lo == hi && range.width() > 0.0 {
                    continue;
                }
                let least = THIN * (w[1] - w[0]);
                out.push(if hi - lo >= least {
                    (cell, Iv::new(lo, hi))
                } else {
                    let from = (lo - 0.5 * least).clamp(w[0], w[1] - least);
                    (
                        cell,
                        Iv::new(from.min(lo), (from + least).max(hi).min(w[1])),
                    )
                });
            }
        }
        out
    }

    fn cell(&self, span: [[usize; 2]; 2], rect: Option<[Iv; 2]>, parent: Option<usize>) -> Cell {
        let cuts = self.surface.cuts();
        let rect =
            rect.unwrap_or([0, 1].map(|k| Iv::new(cuts[k][span[k][0]], cuts[k][span[k][1]])));
        let single = span.iter().all(|s| s[1] == s[0] + 1);
        let (mut bx, mut flat) = (None, None);
        if single {
            let patch = &self.surface.patches()[self.surface.patch_index([span[0][0], span[1][0]])];
            let ders = patch.over(rect, true);
            let mid = rect.map(Iv::mid);
            let at = patch.ders(mid.map(Iv::pt), false);
            let h = [0, 1].map(|k| (rect[k].hi() - mid[k]).max(mid[k] - rect[k].lo()));
            let second = ders.dd.map(|d| length(&d));
            let bend =
                0.5 * (second[0] * h[0] * h[0] + second[2] * h[1] * h[1]) + second[1] * h[0] * h[1];
            flat = Some(Flat {
                c: middle(&at.p),
                ax: [middle(&at.d[0]) * h[0], middle(&at.d[1]) * h[1]],
                sag: bend * (1.0 + 1e-12) + self.noise,
                bow: [second[0] * h[0] * h[0], second[2] * h[1] * h[1]],
            });
            bx = Some(ders.p);
        } else {
            for i in span[0][0]..span[0][1] {
                for j in span[1][0]..span[1][1] {
                    let patch = &self.surface.patches()[self.surface.patch_index([i, j])];
                    let next = patch.over(patch.domain(), false).p;
                    bx = Some(bx.map_or(next, |b: [Iv; 3]| {
                        core::array::from_fn(|k| b[k].hull(next[k]))
                    }));
                }
            }
        }
        let bx = bx.unwrap_or([Iv::WHOLE; 3]);
        let radius = 0.5 * length(&bx.map(|x| Iv::pt(x.width())));
        let reach = flat.map_or(radius, |f: Flat| {
            radius.min(f.ax[0].norm() + f.ax[1].norm() + f.sag)
        });
        Cell {
            rect,
            span,
            bx,
            flat,
            reach,
            parent,
            lot: OnceCell::new(),
            kids: OnceCell::new(),
        }
    }

    /// Where a cell lies in the face.
    pub fn place(&self, index: usize) -> Result<Place, Unsure> {
        Ok(self.lot(index)?.0)
    }

    fn lot(&self, index: usize) -> Result<Lot, Unsure> {
        let cell = self.at(index);
        if let Some(lot) = cell.lot.get() {
            return Ok(lot.clone());
        }
        let (mut place, mut near) = match cell.parent {
            Some(parent) => self.lot(parent)?,
            None => (Place::Across, Rc::from([])),
        };
        if place == Place::Across {
            let margin = self.width.map(|w| 1e-12 * w);
            near = near
                .iter()
                .copied()
                .filter(|&(i, j)| {
                    let q = &self.passes[i as usize].panels[j as usize].q;
                    enters(q, [0.0; 2], &cell.rect, margin)
                })
                .collect();
            if near.is_empty() {
                place = if self.left_of_paths(cell.rect.map(Iv::mid))? {
                    Place::Inside
                } else {
                    Place::Outside
                };
            }
        }
        Ok(cell.lot.get_or_init(|| (place, near)).clone())
    }

    /// A cell by its index; the whole surface is number zero.
    pub fn at(&self, index: usize) -> Rc<Cell> {
        self.cells.borrow()[index].clone()
    }

    /// The halves of a cell, across the side that bends more.
    pub fn split(&self, index: usize) -> Result<[usize; 2], Unsure> {
        let cell = self.at(index);
        if let Some(kids) = cell.kids.get() {
            return Ok(*kids);
        }
        let first = self.cells.borrow().len();
        if first > MAX_CELLS {
            return Err(Unsure::at("spline face: too many cells", middle(&cell.bx)));
        }
        let count = cell.span.map(|s| s[1] - s[0]);
        let parts: [(Block, Option<[Iv; 2]>); 2] = if count == [1, 1] {
            let long = cell.flat.map_or([0.0; 2], |f| f.ax.map(|a| a.norm()));
            // Next to a pole one axis has no length but the cell has width.
            let share = [0, 1].map(|k| cell.rect[k].width() / self.width[k]);
            let k = usize::from(if long[0].max(long[1]) > 1e-3 * cell.reach {
                // The way it bends more, but not into a needle.
                let bow = cell.flat.map_or([0.0; 2], |f| f.bow);
                if long[0].max(long[1]) > NEEDLE * long[0].min(long[1]) || bow[0] == bow[1] {
                    long[1] > long[0]
                } else {
                    bow[1] > bow[0]
                }
            } else {
                share[1] > share[0]
            });
            let mid = cell.rect[k].mid();
            if !(cell.rect[k].lo() < mid && mid < cell.rect[k].hi()) {
                return Err(Unsure::at(
                    "spline face: cells at rounding",
                    middle(&cell.bx),
                ));
            }
            let mut rects = [cell.rect; 2];
            rects[0][k] = Iv::new(cell.rect[k].lo(), mid);
            rects[1][k] = Iv::new(mid, cell.rect[k].hi());
            rects.map(|r| (cell.span, Some(r)))
        } else {
            let k = usize::from(count[1] > count[0]);
            let mid = cell.span[k][0] + count[k] / 2;
            let mut spans = [cell.span; 2];
            spans[0][k][1] = mid;
            spans[1][k][0] = mid;
            spans.map(|s| (s, None))
        };
        for (span, rect) in parts {
            let kid = self.cell(span, rect, Some(index));
            self.cells.borrow_mut().push(Rc::new(kid));
        }
        let kids = [first, first + 1];
        Ok(*cell.kids.get_or_init(|| kids))
    }

    /// Every crossing of the segment from `a` to `b` with the paths, in
    /// order; `None` when some cannot be told.
    fn crossings(&self, a: [f64; 2], b: [f64; 2]) -> Option<Vec<Crossing>> {
        let d = [b[0] - a[0], b[1] - a[1]];
        // Lengths in shares of the domain.
        let size = (d[0] / self.width[0])
            .abs()
            .max((d[1] / self.width[1]).abs());
        if size < APART {
            return None;
        }
        let rect = [0, 1].map(|k| Iv::new(a[k].min(b[k]), a[k].max(b[k])));
        let margin = self.width.map(|w| 1e-12 * w);
        let mut out = Vec::new();
        for (index, pass) in self.passes.iter().enumerate() {
            for panel in &pass.panels {
                let hull = panel.hull();
                if (0..2).any(|k| {
                    hull[k].0 > rect[k].hi() + margin[k] || hull[k].1 < rect[k].lo() - margin[k]
                }) {
                    continue;
                }
                // The distance of the path from the segment's line.
                let f: Row = core::array::from_fn(|i| {
                    cross(d, [panel.q[0][i] - a[0], panel.q[1][i] - a[1]])
                });
                let floor = 1e-14
                    * (d[0].abs() * (self.width[1] + a[1].abs())
                        + d[1].abs() * (self.width[0] + a[0].abs()));
                for (s, rising) in roots(&f, floor)? {
                    let q = [0, 1].map(|k| bernstein(&panel.q[k], s));
                    let along = (0..2).fold((0.0, 0.0), |(top, low), k| {
                        let w = self.width[k] * self.width[k];
                        (top + (q[k] - a[k]) * d[k] / w, low + d[k] * d[k] / w)
                    });
                    let at = along.0 / along.1;
                    let slack = APART / size;
                    if at < -slack || at > 1.0 + slack {
                        continue;
                    }
                    if !(APART..=1.0 - APART).contains(&s) {
                        return None;
                    }
                    // Rising: the path passes to the left of the segment,
                    // whose start is then on its left.
                    out.push(Crossing {
                        at,
                        pass: index,
                        from_left: rising == pass.forward,
                    });
                }
            }
        }
        out.sort_by(|x, y| x.at.total_cmp(&y.at));
        let slack = APART / size;
        out.windows(2)
            .all(|w| w[1].at - w[0].at > slack)
            .then_some(out)
    }

    /// Places on the paths, those of one use first.
    fn anchors(&self, pass: usize) -> impl Iterator<Item = Anchor> + '_ {
        let count = self.passes[pass].panels.len();
        let order = [0.5, 0.31, 0.73, 0.17, 0.87];
        order.into_iter().flat_map(move |s| {
            let picks = [count / 2, count / 5, 4 * count / 5];
            picks.into_iter().map(move |panel| {
                let q = &self.passes[pass].panels[panel].q;
                Anchor {
                    uv: [0, 1].map(|k| bernstein(&q[k], s)),
                }
            })
        })
    }

    /// Whether a point of the parameter plane off all paths is on the left
    /// of the loops.
    fn left_of_paths(&self, uv: [f64; 2]) -> Result<bool, Unsure> {
        let mut order: Vec<Anchor> = (0..self.passes.len())
            .flat_map(|p| self.anchors(p))
            .collect();
        let away = |a: &Anchor| {
            (0..2).fold(0.0, |s, k| {
                let x = (a.uv[k] - uv[k]) / self.width[k];
                s + x * x
            })
        };
        order.sort_by(|a, b| away(a).total_cmp(&away(b)));
        for anchor in order.iter().take(64) {
            if let Some([first, ..]) = self.crossings(uv, anchor.uv).as_deref()
                && first.at > 0.0
            {
                return Ok(first.from_left);
            }
        }
        Err(Unsure::at(
            "point in a spline face: every walk degenerate",
            self.eval(uv),
        ))
    }

    /// Certified location of the surface point `p` with parameters `uv`.
    pub fn locate(&self, scene: &Scene<'_>, uv: [f64; 2], p: Vec3) -> Result<Loc, Unsure> {
        for &e in &self.edges {
            let edge = &scene.edges[e];
            if super::scene::clip((p, p), edge.bx, EPS_OFF).is_none() {
                continue;
            }
            match edge.near(p) {
                Mag::Off => {}
                Mag::On => return Ok(Loc::Boundary),
                Mag::Ambiguous => return Err(Unsure::at("point near a face boundary", p)),
            }
        }
        if self.passes.is_empty() || self.left_of_paths(self.surface.wrapped(uv))? {
            Ok(Loc::Interior)
        } else {
            Ok(Loc::Outside)
        }
    }

    /// A loop that keeps the loops, certified simple and disjoint, from
    /// bounding one region on their left, with a point of it. The argument
    /// is that of [`super::walk`], with segments of the parameter plane.
    pub fn misplaced_loop(&self, scene: &Scene<'_>) -> Result<Option<(usize, Vec3)>, Unsure> {
        if self.passes.is_empty() {
            return Ok(None);
        }
        let face = &scene.faces[self.face];
        let blame = |c: &Crossing, a: [f64; 2], b: [f64; 2]| {
            let uv = [0, 1].map(|k| a[k] + (b[k] - a[k]) * c.at);
            Ok(Some((self.passes[c.pass].lp, self.eval(uv))))
        };
        // Passes of one loop are joined past every vertex met once.
        let mut visits: Vec<usize> = Vec::new();
        for (l, edges) in face.loops.iter().enumerate() {
            visits.extend((0..edges.len()).filter_map(|k| scene.exit(self.face, l, k)));
        }
        visits.sort_unstable();
        let simple = visits.windows(2).all(|w| w[0] != w[1]);
        let mut class: Vec<usize> = (0..self.passes.len()).collect();
        let join = |class: &mut Vec<usize>, a: usize, b: usize| {
            let (a, b) = (class[a], class[b]);
            for c in class.iter_mut().filter(|c| **c == b) {
                *c = a;
            }
        };
        if simple {
            for i in 1..self.passes.len() {
                if self.passes[i].lp == self.passes[i - 1].lp {
                    join(&mut class, i - 1, i);
                }
            }
        }
        for pass in 1..self.passes.len() {
            'walks: for other in 0..pass {
                for from in self.anchors(pass) {
                    for to in self.anchors(other).take(5) {
                        if class[pass] == class[0] {
                            break 'walks;
                        }
                        let Some(met) = self.crossings(from.uv, to.uv) else {
                            continue;
                        };
                        for w in met.windows(2) {
                            match (w[0].from_left, w[1].from_left) {
                                (false, true) => join(&mut class, w[0].pass, w[1].pass),
                                (true, false) => {
                                    let two =
                                        self.passes[w[0].pass].lp != self.passes[w[1].pass].lp;
                                    if two && simple && !self.double() {
                                        return blame(&w[1], from.uv, to.uv);
                                    }
                                }
                                _ => return blame(&w[1], from.uv, to.uv),
                            }
                        }
                    }
                }
            }
            if class[pass] != class[0] {
                let at = self.anchors(pass).next().map(|a| self.eval(a.uv));
                return Err(Unsure {
                    what: "loops of one face not joined",
                    near: at,
                });
            }
        }
        if self.double() {
            return self.turned();
        }
        self.unbounded(scene)
    }

    /// On a surface closed both ways: the loops together must turn in
    /// neither.
    fn turned(&self) -> Result<Option<(usize, Vec3)>, Unsure> {
        let mut sum = [0.0; 2];
        let mut at: Option<[f64; 2]> = None;
        for (i, pass) in self.passes.iter().enumerate() {
            let ends = [pass.panels.first(), pass.panels.last()];
            let [Some(a), Some(b)] = ends else { continue };
            for (k, total) in sum.iter_mut().enumerate() {
                let run =
                    b.end(true)[k] - a.end(false)[k] + (b.turns[k] - a.turns[k]) * self.period(k);
                *total += if pass.forward { run } else { -run };
            }
            at = at.or(self.anchors(i).next().map(|a| a.uv));
        }
        // Loops close up to whole periods.
        let wound = (0..2).any(|k| sum[k].abs() > 0.5 * self.period(k));
        Ok(wound.then(|| (0, at.map_or(Vec3::default(), |uv| self.eval(uv)))))
    }

    /// Whether the region reaches an open side of the surface, on which no
    /// face may end but at its loops.
    fn unbounded(&self, scene: &Scene<'_>) -> Result<Option<(usize, Vec3)>, Unsure> {
        let domain = self.surface.domain();
        for axis in 0..2 {
            if self.period(axis) > 0.0 {
                continue;
            }
            for (end, pole) in self.surface.poles(axis).iter().enumerate() {
                if pole.is_some() {
                    continue;
                }
                let around = 1 - axis;
                let mut decided = false;
                for share in [0.5, 0.29, 0.77, 0.11, 0.93] {
                    let mut uv = [0.0; 2];
                    uv[axis] = [domain[axis].0, domain[axis].1][end];
                    uv[around] = domain[around].0 + share * self.width[around];
                    let p = self.eval(uv);
                    let loc = match self.locate(scene, uv, p) {
                        Ok(loc) => loc,
                        Err(_) => continue,
                    };
                    match loc {
                        Loc::Interior => return Ok(Some((0, p))),
                        Loc::Outside => {}
                        Loc::Boundary => match self.inward(uv, (axis, end)) {
                            Some((_, true)) => {}
                            Some((pass, false)) => return Ok(Some((self.passes[pass].lp, p))),
                            None => continue,
                        },
                    }
                    decided = true;
                    break;
                }
                if !decided {
                    return Err(Unsure {
                        what: "open end of a face",
                        near: None,
                    });
                }
            }
        }
        Ok(None)
    }

    /// The pass that runs along the side of the domain at `uv`, and whether
    /// its left is the inside of the domain.
    fn inward(&self, uv: [f64; 2], (axis, end): (usize, usize)) -> Option<(usize, bool)> {
        let around = 1 - axis;
        let slack = 1e-6 * self.width[axis];
        for (i, pass) in self.passes.iter().enumerate() {
            for panel in &pass.panels {
                let hull = panel.hull();
                let holds = hull[around].0 < uv[around] && uv[around] < hull[around].1;
                let on = (hull[axis].0 - uv[axis])
                    .abs()
                    .max((hull[axis].1 - uv[axis]).abs());
                if !holds || on > slack {
                    continue;
                }
                let run = panel.end(true)[around] - panel.end(false)[around];
                let travel = if pass.forward { run } else { -run };
                // Left of +u is +v, left of +v is −u.
                let left = if around == 0 { travel } else { -travel };
                return Some((i, (left > 0.0) == (end == 0)));
            }
        }
        None
    }
}

/// Value of a Bernstein polynomial.
pub(super) fn bernstein(c: &Row, s: f64) -> f64 {
    let mut a = *c;
    for i in 0..DEGREE {
        for j in 0..DEGREE - i {
            a[j] += (a[j + 1] - a[j]) * s;
        }
    }
    a[0]
}

/// The zeros of a Bernstein polynomial on `[0, 1]` with the sense of their
/// sign change; `None` for one that is not certainly simple. Values below
/// `floor` have no sign.
fn roots(c: &Row, floor: f64) -> Option<Vec<(f64, bool)>> {
    let mut out = Vec::new();
    let mut stack = vec![(*c, 0.0, 1.0)];
    let mut work = 0;
    while let Some((c, a, b)) = stack.pop() {
        let least = c.iter().copied().fold(f64::INFINITY, f64::min);
        let most = c.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if least > floor || most < -floor {
            continue;
        }
        work += 1;
        if work > 400 || least.is_nan() {
            return None;
        }
        let steps: Vec<f64> = c.windows(2).map(|w| w[1] - w[0]).collect();
        let up = steps.iter().all(|x| *x > 0.0);
        let down = steps.iter().all(|x| *x < 0.0);
        let (first, last) = (c[0], c[DEGREE]);
        if (up || down) && first.abs() > floor && last.abs() > floor {
            if (first > 0.0) == (last > 0.0) {
                continue;
            }
            let (mut lo, mut hi) = (0.0, 1.0);
            for _ in 0..60 {
                let m = 0.5 * (lo + hi);
                if (bernstein(&c, m) > 0.0) == up {
                    hi = m;
                } else {
                    lo = m;
                }
            }
            out.push((a + (b - a) * 0.5 * (lo + hi), up));
            continue;
        }
        if b - a < 1e-7 {
            return None;
        }
        let [x, y] = halves(&[c, c]);
        let m = 0.5 * (a + b);
        stack.push((y[0], m, b));
        stack.push((x[0], a, m));
    }
    Some(out)
}

/// Hull of a Bernstein polynomial of degree `D − 1` over `[x, y] ⊂ [0, 1]`:
/// that of its coefficients there, from two subdivisions.
fn hull_over<const D: usize>(c: [f64; D], x: f64, y: f64) -> Iv {
    let mut a = c;
    // The part up to `y`, then the part of that from `x`.
    let mut low = [0.0; D];
    for (i, first) in low.iter_mut().enumerate() {
        *first = a[0];
        for j in 0..D - 1 - i {
            a[j] += (a[j + 1] - a[j]) * y;
        }
    }
    let share = if y > 0.0 { x / y } else { 0.0 };
    let mut out: Option<Iv> = None;
    for i in 0..D {
        let v = Iv::pt(low[D - 1 - i]);
        out = Some(out.map_or(v, |o| o.hull(v)));
        for j in 0..D - 1 - i {
            low[j] += (low[j + 1] - low[j]) * share;
        }
    }
    let size = c.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    out.unwrap_or(Iv::ZERO).inflate(32.0 * f64::EPSILON * size)
}

/// Value and rate of a path between two edge parameters of a panel, without
/// its turns.
pub(super) fn strip(panel: &Panel, (a, b): (f64, f64)) -> ([Iv; 2], [Iv; 2]) {
    let size = panel.b - panel.a;
    let local = |t: f64| ((t - panel.a) / size).clamp(0.0, 1.0);
    let (x, y) = (local(a.min(b)), local(a.max(b)));
    let value = panel.q.map(|q| hull_over(q, x, y));
    let rate = panel.q.map(|q| {
        let d: [f64; DEGREE] = core::array::from_fn(|i| (q[i + 1] - q[i]) * DEGREE as f64 / size);
        hull_over(d, x, y)
    });
    (value, rate)
}
