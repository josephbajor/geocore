//! Certificate that a skinned boundary does not meet itself.
//!
//! The side of a loft or a sweep is, for every profile loop, a tube: a grid
//! of spline faces, `u` along the loop and `v` along the motion, in which
//! neighbours have their common side at equal parameters. The whole tube is
//! thus one continuous, piecewise smooth map of a rectangle (closed in `u`,
//! perhaps in `v`), and it is embedded when that map is injective:
//!
//! * two cells of the parameter grid that touch: the chord between a point
//!   of each is, along a path through the common point, a combination of
//!   mean partial derivatives with coefficients of known sign. When the
//!   enclosures of the derivatives with those signs lie in one open
//!   half-space, no such chord vanishes. A cell against itself is the same
//!   argument. This covers creases between faces and corners of the grid;
//! * two cells that do not touch: boxes farther apart than the guard band;
//! * a cell at a planar cap leaves its plane with a positive rate, any
//!   other keeps off the plane or passes it outside the cap.
//!
//! Undecided cells are halved. Two caps need no test of their own: if they
//! met, the boundary of one of them, which lies on the tubes, would reach
//! the other. A refusal says whether a meeting was proved.

use std::cell::OnceCell;
use std::sync::Arc as Shared;

use core::f64::consts::TAU;

use kgeom::frame::Frame;
use kgeom::nurbs::NurbsCurve;
use kgeom::surface::{Dir, Plane};
use kgeom::vec::{Point3, Vec3};

use super::arc::Arc;
use super::form::Form;
use super::ring::{dot, norm, point};
use super::roots::{arc_form, arc_surface};
use super::surface::Ders;
use super::{SplineCurve, SplineSurface};
use crate::brep::BrepSurface;
use crate::numeric::EPS_OFF;
use crate::ssi::num::{Iv, Num};

/// Cell pairs one certificate may visit.
const PAIRS: usize = 4_000_000;
/// Smallest cell, relative to the domain of its face.
const SMALLEST: f64 = 1e-6;

/// The side faces over one profile loop: `faces[run][piece]`.
#[derive(Debug, Clone)]
pub struct Tube {
    /// The faces; runs follow the loop and close on the first.
    pub faces: Vec<Vec<Shared<SplineSurface>>>,
}

/// An edge of a cap: its curve, its range, and whether the loop runs along
/// increasing parameters.
pub type CapEdge = (Arc, (f64, f64), bool);

/// A planar end.
#[derive(Debug, Clone)]
pub struct Cap {
    /// Its plane, `z` along the motion.
    pub frame: Frame,
    /// Outer boundary and holes: the edges in order.
    pub loops: Vec<Vec<CapEdge>>,
}

/// Why the boundary was not certified.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Trouble {
    /// Whether a meeting is certified rather than undecided.
    pub proved: bool,
    /// Whether a cap is one of the two parts.
    pub cap: bool,
    /// Pieces of the motion the parts belong to, in order.
    pub pieces: [usize; 2],
    /// A point where, or near where, they meet.
    pub at: Point3,
}

#[derive(Debug)]
struct Cell {
    tube: usize,
    /// Run and piece.
    at: [usize; 2],
    patch: usize,
    uv: [Iv; 2],
    ders: Ders<Iv>,
    /// Halves across the longer side, made when first asked for: a cell is
    /// compared with many others.
    halves: OnceCell<Option<Box<[Cell; 2]>>>,
}

/// How the parameter range of one cell lies to that of another in one
/// direction.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Lie {
    over: bool,
    before: bool,
    after: bool,
}

struct Scene<'a> {
    tubes: &'a [Tube],
    closed: bool,
}

/// Certify that the tubes and caps meet along their common edges only.
pub fn certify(tubes: &[Tube], closed: bool, caps: Option<&[Cap; 2]>) -> Result<(), Trouble> {
    let scene = Scene { tubes, closed };
    let mut cells = scene.cells();
    if let Some(caps) = caps {
        for (end, cap) in caps.iter().enumerate() {
            scene.clear_of_cap(&cells, cap, end)?;
        }
    }
    cells.sort_by(|a, b| a.ders.p[0].lo().total_cmp(&b.ders.p[0].lo()));
    let mut budget = PAIRS;
    for (i, a) in cells.iter().enumerate() {
        for b in &cells[i..] {
            if b.ders.p[0].lo() > a.ders.p[0].hi() + 2.0 * EPS_OFF {
                break;
            }
            scene.separate(a, b, i64::from(core::ptr::eq(a, b)) == 1, &mut budget)?;
        }
    }
    Ok(())
}

/// Boxes certified farther apart than the guard band.
fn apart(a: &[Iv; 3], b: &[Iv; 3]) -> bool {
    (0..3).any(|k| (a[k] - b[k]).mig() > EPS_OFF)
}

fn centre(p: &[Iv; 3]) -> Point3 {
    Point3::new(p[0].mid(), p[1].mid(), p[2].mid())
}

/// Whether all boxes of directions lie in one open half-space.
fn one_side(vectors: &[[Iv; 3]]) -> bool {
    let unit: Vec<Option<Vec3>> = vectors.iter().map(|d| centre(d).normalized()).collect();
    let Some(unit) = unit.into_iter().collect::<Option<Vec<Vec3>>>() else {
        return false;
    };
    let mut w = unit.iter().fold(Vec3::new(0.0, 0.0, 0.0), |s, u| s + *u);
    for _ in 0..24 {
        let axis = point(w);
        if vectors.iter().all(|d| dot(d, &axis).lo() > 0.0) {
            return true;
        }
        // Turn towards the direction that is worst off.
        let share = |k: &usize| dot(&vectors[*k], &axis).lo() / norm(&vectors[*k]).hi();
        let Some(worst) = (0..vectors.len()).min_by(|a, b| share(a).total_cmp(&share(b))) else {
            return false;
        };
        let step = 0.5 * w.norm().max(0.1);
        w += unit[worst] * step;
    }
    false
}

impl Scene<'_> {
    fn surface(&self, cell: &Cell) -> &SplineSurface {
        &self.tubes[cell.tube].faces[cell.at[0]][cell.at[1]]
    }

    fn cells(&self) -> Vec<Cell> {
        let mut out = Vec::new();
        for (tube, t) in self.tubes.iter().enumerate() {
            for (run, faces) in t.faces.iter().enumerate() {
                for (piece, surface) in faces.iter().enumerate() {
                    for (patch, p) in surface.patches().iter().enumerate() {
                        out.push(Cell {
                            tube,
                            at: [run, piece],
                            patch,
                            uv: p.domain(),
                            ders: p.over(p.domain(), false),
                            halves: OnceCell::new(),
                        });
                    }
                }
            }
        }
        out
    }

    fn lie(&self, a: &Cell, b: &Cell, k: usize) -> Lie {
        let faces = &self.tubes[a.tube].faces;
        let count = [faces.len(), faces[0].len()][k];
        let cyclic = k == 0 || self.closed;
        let (i, j, x, y) = (a.at[k], b.at[k], a.uv[k], b.uv[k]);
        let follows = |i: usize, j: usize| i + 1 == j || (cyclic && (i + 1) % count == j);
        let end = |c: &Cell| self.surface(c).domain()[k];
        let meets = |c: &Cell, d: &Cell| {
            (c.at[k] == d.at[k] && c.uv[k].hi() == d.uv[k].lo())
                || (follows(c.at[k], d.at[k])
                    && c.uv[k].hi() == end(c).1
                    && d.uv[k].lo() == end(d).0)
        };
        Lie {
            over: i == j && x.lo() < y.hi() && y.lo() < x.hi(),
            before: meets(a, b),
            after: meets(b, a),
        }
    }

    /// Whether the pair needs no further division.
    fn settled(&self, a: &Cell, b: &Cell) -> bool {
        if a.tube == b.tube {
            let lies = [self.lie(a, b, 0), self.lie(a, b, 1)];
            if lies.iter().all(|l| l.over || l.before || l.after) {
                return self.injective(a, b, lies);
            }
        }
        apart(&a.ders.p, &b.ders.p)
    }

    fn injective(&self, a: &Cell, b: &Cell, lies: [Lie; 2]) -> bool {
        // Signs a chord from `a` to `b` may have in each direction; a pair
        // that touches on both sides has to be divided.
        let mut signs = [[false; 2]; 2];
        for (s, l) in signs.iter_mut().zip(lies) {
            if u8::from(l.over) + u8::from(l.before) + u8::from(l.after) != 1 {
                return false;
            }
            *s = [l.over || l.before, l.over || l.after];
        }
        let mut tried = Vec::with_capacity(2);
        for (i, p) in [1.0, -1.0].into_iter().enumerate() {
            for (j, q) in [1.0, -1.0].into_iter().enumerate() {
                // A combination and its opposite are the same question.
                if !(signs[0][i] && signs[1][j]) || tried.contains(&(-p, -q)) {
                    continue;
                }
                tried.push((p, q));
                let mut vectors = Vec::with_capacity(4);
                for cell in [a, b] {
                    vectors.push(cell.ders.d[0].map(|x| x.scale(p)));
                    vectors.push(cell.ders.d[1].map(|x| x.scale(q)));
                }
                if !one_side(&vectors) {
                    return false;
                }
            }
        }
        true
    }

    fn lengths(cell: &Cell) -> [f64; 2] {
        core::array::from_fn(|k| norm(&cell.ders.d[k]).hi() * cell.uv[k].width())
    }

    /// Halves of a cell across its longer side; `None` when too small.
    fn halves<'c>(&self, cell: &'c Cell) -> Option<&'c [Cell; 2]> {
        (cell.halves.get_or_init(|| self.halve(cell).map(Box::new))).as_deref()
    }

    fn halve(&self, cell: &Cell) -> Option<[Cell; 2]> {
        let long = Self::lengths(cell);
        let k = if long[0] >= long[1] { 0 } else { 1 };
        let (lo, hi) = (cell.uv[k].lo(), cell.uv[k].hi());
        let domain = self.surface(cell).domain()[k];
        let m = 0.5 * (lo + hi);
        if hi - lo < SMALLEST * (domain.1 - domain.0) || !(lo < m && m < hi) {
            return None;
        }
        let part = |x: Iv| {
            let mut uv = cell.uv;
            uv[k] = x;
            Cell {
                uv,
                ders: self.surface(cell).patches()[cell.patch].over(uv, false),
                halves: OnceCell::new(),
                ..*cell
            }
        };
        Some([part(Iv::new(lo, m)), part(Iv::new(m, hi))])
    }

    fn separate(&self, a: &Cell, b: &Cell, same: bool, budget: &mut usize) -> Result<(), Trouble> {
        if self.settled(a, b) {
            return Ok(());
        }
        let mut stack = vec![(a, b, same)];
        while let Some((a, b, same)) = stack.pop() {
            if self.settled(a, b) {
                continue;
            }
            *budget = budget.saturating_sub(1);
            let size = |c: &Cell| Self::lengths(c).into_iter().fold(0.0, f64::max);
            let split = if *budget == 0 {
                None
            } else if same || size(a) >= size(b) {
                self.halves(a)
            } else {
                self.halves(b)
            };
            let Some([low, high]) = split else {
                return Err(self.meeting(a, b));
            };
            if same {
                stack.push((low, high, false));
                stack.push((high, high, true));
                stack.push((low, low, true));
            } else if size(a) >= size(b) {
                stack.push((high, b, false));
                stack.push((low, b, false));
            } else {
                stack.push((a, high, false));
                stack.push((a, low, false));
            }
        }
        Ok(())
    }

    /// A line of a surface at a fixed parameter in direction `1 − k`.
    fn line(&self, cell: &Cell, k: usize) -> Option<(Arc, (f64, f64))> {
        let surface = self.surface(cell);
        let n = surface.nurbs();
        let (dir, other) = [(Dir::U, Dir::V), (Dir::V, Dir::U)][k];
        let x = cell.uv[1 - k].mid();
        let kv = n.knots(other);
        let span = kv.find_span(x);
        let basis = kgeom::nurbs::basis::basis_funs(kv, span, x);
        let (nu, nv) = n.net_size();
        let count = [nu, nv][k];
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for i in 0..count {
            let (mut p, mut w) = (Vec3::new(0.0, 0.0, 0.0), 0.0);
            for (j, b) in basis.iter().enumerate() {
                let j = span - kv.degree() + j;
                let at = if k == 0 { i * nv + j } else { j * nv + i };
                let share = b * n.weights().map_or(1.0, |w| w[at]);
                p += n.points()[at] * share;
                w += share;
            }
            points.push(p * (1.0 / w));
            weights.push(w);
        }
        let knots = n.knots(dir).as_slice().to_vec();
        let curve = NurbsCurve::new(n.knots(dir).degree(), knots, points, Some(weights)).ok()?;
        let arc = Arc::Spline(Shared::new(SplineCurve::new(curve).ok()?));
        Some((arc, self.around(cell)[k]))
    }

    /// The parameters of a cell and some more on every side.
    fn around(&self, cell: &Cell) -> [(f64, f64); 2] {
        let domain = self.surface(cell).domain();
        core::array::from_fn(|k| {
            let more = 1.5 * cell.uv[k].width();
            let (lo, hi) = (cell.uv[k].lo() - more, cell.uv[k].hi() + more);
            (lo.max(domain[k].0), hi.min(domain[k].1))
        })
    }

    /// Two small cells that could not be separated: try to prove that they
    /// meet, by a line of one that passes through the other.
    fn meeting(&self, a: &Cell, b: &Cell) -> Trouble {
        let pieces = [a.at[1].min(b.at[1]), a.at[1].max(b.at[1])];
        let undecided = Trouble {
            proved: false,
            cap: false,
            pieces,
            at: centre(&a.ders.p),
        };
        let apart = a.tube != b.tube
            || (0..2).any(|k| {
                let l = self.lie(a, b, k);
                !(l.over || l.before || l.after)
            });
        if !apart {
            return undecided;
        }
        for (one, two) in [(a, b), (b, a)] {
            let [u, v] = self
                .around(two)
                .map(|(lo, hi)| kgeom::param::ParamRange::new(lo, hi));
            let Some(patch) = (self.surface(two).nurbs().restricted_to([u, v]).ok())
                .and_then(|n| SplineSurface::new(n).ok())
            else {
                continue;
            };
            for k in 0..2 {
                let Some((arc, range)) = self.line(one, k) else {
                    continue;
                };
                if let Ok(roots) = arc_surface(&arc, range, &patch)
                    && let Some(root) = roots.first()
                {
                    return Trouble {
                        proved: true,
                        at: arc.eval(root.t.mid()),
                        ..undecided
                    };
                }
            }
        }
        undecided
    }

    fn clear_of_cap(&self, cells: &[Cell], cap: &Cap, end: usize) -> Result<(), Trouble> {
        let (o, z) = (point(cap.frame.origin()), point(cap.frame.z()));
        let region = Region::new(cap);
        let mut stack: Vec<&Cell> = cells.iter().rev().collect();
        while let Some(cell) = stack.pop() {
            let surface = self.surface(cell);
            let pieces = self.tubes[cell.tube].faces[0].len();
            let side = surface.domain()[1];
            let touches = if end == 0 {
                cell.at[1] == 0 && cell.uv[1].lo() == side.0
            } else {
                cell.at[1] + 1 == pieces && cell.uv[1].hi() == side.1
            };
            let fine = if touches {
                dot(&cell.ders.d[1], &z).lo() > 0.0
            } else {
                let height = surface.patches()[cell.patch].height_over(cell.uv, &o, &z);
                height.mig() > EPS_OFF || region.misses(&cell.ders.p)
            };
            if fine {
                continue;
            }
            match self.halves(cell) {
                Some([low, high]) => stack.extend([high, low]),
                None => {
                    let at = [cell.at[1], [0, pieces - 1][end]];
                    let hit = (0..2).find_map(|k| self.through(cell, k, cap, &region));
                    return Err(Trouble {
                        proved: hit.is_some() && !touches,
                        cap: true,
                        pieces: [at[0].min(at[1]), at[0].max(at[1])],
                        at: hit.unwrap_or(centre(&cell.ders.p)),
                    });
                }
            }
        }
        Ok(())
    }

    /// Where a line of a cell passes through a cap.
    fn through(&self, cell: &Cell, k: usize, cap: &Cap, region: &Region) -> Option<Point3> {
        let (arc, range) = self.line(cell, k)?;
        let form = Form::of(&BrepSurface::Plane(Plane::new(cap.frame)))?;
        let roots = arc_form(&arc, range, &form).ok()?;
        let p = arc.eval(roots.first()?.t.mid());
        region.holds(p).then_some(p)
    }
}

/// The planar region of a cap.
struct Region<'a> {
    cap: &'a Cap,
    /// Box of the outer boundary.
    place: [Iv; 3],
}

impl<'a> Region<'a> {
    fn new(cap: &'a Cap) -> Region<'a> {
        let place = (cap.loops.iter().take(1).flatten())
            .map(|(arc, range, _)| arc.place(*range))
            .reduce(|a, b| core::array::from_fn(|k| a[k].hull(b[k])))
            .unwrap_or([Iv::WHOLE; 3]);
        Region { cap, place }
    }

    /// Whether a box is certified to miss the region.
    fn misses(&self, p: &[Iv; 3]) -> bool {
        if apart(p, &self.place) {
            return true;
        }
        let wide = |p: &[Iv; 3]| p.iter().fold(0.0_f64, |m, x| m.max(x.width()));
        wide(p) < 0.1 * wide(&self.place)
            && self.off_boundary(p)
            && self.winding(centre(p)).is_some_and(|inside| !inside)
    }

    /// Whether a point of the plane is certified to lie in the region.
    fn holds(&self, p: Point3) -> bool {
        let place = p.to_array().map(|x| Iv::pt(x).inflate(EPS_OFF));
        self.off_boundary(&place) && self.winding(p) == Some(true)
    }

    fn off_boundary(&self, p: &[Iv; 3]) -> bool {
        (self.cap.loops.iter().flatten()).all(|(arc, range, _)| {
            let mut stack = vec![*range];
            let mut count = 0;
            while let Some((a, b)) = stack.pop() {
                if apart(&arc.place((a, b)), p) {
                    continue;
                }
                count += 1;
                let m = 0.5 * (a + b);
                if count > 200 || !(a < m && m < b) {
                    return false;
                }
                stack.extend([(a, m), (m, b)]);
            }
            true
        })
    }

    /// Whether the boundary winds around the projection of a point, holes
    /// counted off.
    fn winding(&self, p: Point3) -> Option<bool> {
        let (x, y) = (self.cap.frame.x(), self.cap.frame.y());
        let mut inside = true;
        for (index, boundary) in self.cap.loops.iter().enumerate() {
            let mut total = 0.0;
            for (arc, range, forward) in boundary {
                let (turn, _) = arc.turning(*range, p, x, y)?;
                total += if *forward { turn } else { -turn };
            }
            let around = (total / TAU).round() != 0.0;
            inside &= around == (index == 0);
        }
        Some(inside)
    }
}
