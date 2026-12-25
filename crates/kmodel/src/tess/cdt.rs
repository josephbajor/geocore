//! Constrained Delaunay triangulation of one face chart.
//!
//! Incremental insertion with Lawson flips inside an enclosing triangle,
//! constraint recovery by diagonal swapping, and flood labelling of the
//! regions the constraints separate. Every decision is an exact sign of
//! [`orient2d`] or [`incircle`] on the stored coordinates, so the triangles
//! always tile the chart, counter-clockwise and without overlap. Inputs the
//! constraints of which cross, or pass through a vertex, are refused.

use std::collections::VecDeque;

use kcore::predicates::{Orientation, incircle, orient2d};

/// Absent neighbour, outside the enclosing triangle.
pub(super) const NONE: u32 = u32::MAX;
/// Number of vertices of the enclosing triangle, stored first.
pub(super) const FRAME: usize = 3;

/// Region label of a triangle.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Label {
    /// Not reached yet.
    Unknown,
    /// Inside the face.
    In,
    /// Outside the face.
    Out,
}

/// One counter-clockwise triangle. Edge `i` is opposite vertex `i`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Tri {
    /// Vertices.
    pub v: [u32; 3],
    /// Neighbour across edge `i`.
    pub n: [u32; 3],
    /// Whether edge `i` is a constraint.
    pub c: [bool; 3],
    /// Region label.
    pub label: Label,
}

/// Why the chart could not be triangulated.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum CdtError {
    /// Two constraints cross, or one passes through a vertex.
    Overlap,
    /// A structural invariant did not hold or a step bound was exhausted.
    Broken,
}

/// Where a point lies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Place {
    /// Strictly inside a triangle.
    Inside(u32),
    /// On the relative interior of edge `i` of a triangle.
    Edge(u32, usize),
    /// On a vertex.
    Vertex(u32),
}

/// The triangulation.
pub(super) struct Cdt {
    /// Vertex coordinates; the first [`FRAME`] are the enclosing triangle.
    pub pts: Vec<[f64; 2]>,
    /// Triangles, all live.
    pub tris: Vec<Tri>,
    /// Triangles changed since the list was last cleared.
    pub touched: Vec<u32>,
    /// A triangle around each vertex.
    around: Vec<u32>,
    hint: u32,
    stack: Vec<u32>,
}

const fn next(i: usize) -> usize {
    if i == 2 { 0 } else { i + 1 }
}

const fn prev(i: usize) -> usize {
    if i == 0 { 2 } else { i - 1 }
}

impl Cdt {
    /// An empty triangulation able to hold points of the box `lo..hi`.
    pub fn new(lo: [f64; 2], hi: [f64; 2]) -> Cdt {
        let c = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])];
        let k = 16.0 * (hi[0] - lo[0]).max(hi[1] - lo[1]).max(f64::MIN_POSITIVE);
        Cdt {
            pts: vec![
                [c[0] - 3.0 * k, c[1] - k],
                [c[0] + 3.0 * k, c[1] - k],
                [c[0], c[1] + 3.0 * k],
            ],
            tris: vec![Tri {
                v: [0, 1, 2],
                n: [NONE; 3],
                c: [false; 3],
                label: Label::Unknown,
            }],
            touched: Vec::new(),
            around: vec![0; FRAME],
            hint: 0,
            stack: Vec::new(),
        }
    }

    fn p(&self, v: u32) -> [f64; 2] {
        self.pts[v as usize]
    }

    fn slot(&self, t: u32, v: u32) -> Option<usize> {
        self.tris[t as usize].v.iter().position(|&w| w == v)
    }

    /// Locate `x`, walking from the last triangle used.
    pub fn locate(&mut self, x: [f64; 2]) -> Result<Place, CdtError> {
        let mut t = self.hint;
        let mut turn = 0;
        for _ in 0..(1000 + self.tris.len() / 4) {
            let tri = self.tris[t as usize];
            let mut zero = [false; 3];
            let mut moved = false;
            for k in 0..3 {
                let i = (k + turn) % 3;
                match orient2d(self.p(tri.v[next(i)]), self.p(tri.v[prev(i)]), x) {
                    Orientation::Negative => {
                        if tri.n[i] == NONE {
                            return Err(CdtError::Broken);
                        }
                        t = tri.n[i];
                        moved = true;
                        break;
                    }
                    Orientation::Zero => zero[i] = true,
                    Orientation::Positive => {}
                }
            }
            if !moved {
                self.hint = t;
                return Ok(Self::place(t, &tri, zero));
            }
            turn = (turn + 1) % 3;
        }
        // A visibility walk may cycle in a constrained triangulation.
        for (index, tri) in self.tris.iter().enumerate() {
            let sides = [0, 1, 2]
                .map(|i: usize| orient2d(self.p(tri.v[next(i)]), self.p(tri.v[prev(i)]), x));
            if sides.iter().all(|s| *s != Orientation::Negative) {
                let zero = sides.map(|s| s == Orientation::Zero);
                self.hint = index as u32;
                return Ok(Self::place(index as u32, tri, zero));
            }
        }
        Err(CdtError::Broken)
    }

    fn place(t: u32, tri: &Tri, zero: [bool; 3]) -> Place {
        match zero {
            [false, false, false] => Place::Inside(t),
            [true, false, false] => Place::Edge(t, 0),
            [false, true, false] => Place::Edge(t, 1),
            [false, false, true] => Place::Edge(t, 2),
            [true, true, _] => Place::Vertex(tri.v[2]),
            [_, true, true] => Place::Vertex(tri.v[0]),
            [true, _, true] => Place::Vertex(tri.v[1]),
        }
    }

    /// Insert a point located by [`Cdt::locate`] in a triangle or on an
    /// unconstrained edge, and restore the Delaunay property.
    pub fn insert_at(&mut self, x: [f64; 2], place: Place) -> Result<u32, CdtError> {
        let p = self.pts.len() as u32;
        match place {
            Place::Vertex(_) => return Err(CdtError::Overlap),
            Place::Edge(t, i) if self.tris[t as usize].c[i] => return Err(CdtError::Overlap),
            Place::Edge(t, i) if self.tris[t as usize].n[i] == NONE => {
                return Err(CdtError::Broken);
            }
            _ => {}
        }
        self.pts.push(x);
        self.around.push(0);
        match place {
            Place::Inside(t) => self.split_face(t, p),
            Place::Edge(t, i) => self.split_edge(t, i, p)?,
            Place::Vertex(_) => return Err(CdtError::Overlap),
        }
        while let Some(t) = self.stack.pop() {
            let Some(i) = self.slot(t, p) else {
                return Err(CdtError::Broken);
            };
            if self.illegal(t, i) {
                let u = self.flip(t, i);
                self.stack.push(t);
                self.stack.push(u);
            }
        }
        self.hint = self.around[p as usize];
        Ok(p)
    }

    /// Whether unconstrained edge `i` of `t` fails the circle test.
    fn illegal(&self, t: u32, i: usize) -> bool {
        let tri = &self.tris[t as usize];
        let u = tri.n[i];
        if tri.c[i] || u == NONE {
            return false;
        }
        let Some(j) = self.back(u, t) else {
            return false;
        };
        let apex = self.tris[u as usize].v[j];
        incircle(
            self.p(tri.v[0]),
            self.p(tri.v[1]),
            self.p(tri.v[2]),
            self.p(apex),
        ) == Orientation::Positive
    }

    /// The edge of `u` shared with `t`.
    fn back(&self, u: u32, t: u32) -> Option<usize> {
        self.tris[u as usize].n.iter().position(|&w| w == t)
    }

    fn relink(&mut self, tri: u32, old: u32, new: u32) {
        if tri != NONE
            && let Some(j) = self.back(tri, old)
        {
            self.tris[tri as usize].n[j] = new;
        }
    }

    fn push_tri(&mut self, tri: Tri) -> u32 {
        self.tris.push(tri);
        (self.tris.len() - 1) as u32
    }

    fn split_face(&mut self, t: u32, p: u32) {
        let old = self.tris[t as usize];
        let [a, b, c] = old.v;
        let t1 = self.tris.len() as u32;
        let t2 = t1 + 1;
        self.tris[t as usize] = Tri {
            v: [a, b, p],
            n: [t1, t2, old.n[2]],
            c: [false, false, old.c[2]],
            label: old.label,
        };
        self.push_tri(Tri {
            v: [b, c, p],
            n: [t2, t, old.n[0]],
            c: [false, false, old.c[0]],
            label: old.label,
        });
        self.push_tri(Tri {
            v: [c, a, p],
            n: [t, t1, old.n[1]],
            c: [false, false, old.c[1]],
            label: old.label,
        });
        self.relink(old.n[0], t, t1);
        self.relink(old.n[1], t, t2);
        self.around[a as usize] = t;
        self.around[b as usize] = t;
        self.around[p as usize] = t;
        self.around[c as usize] = t1;
        self.stack.extend([t, t1, t2]);
        self.touched.extend([t, t1, t2]);
    }

    fn split_edge(&mut self, t: u32, i: usize, p: u32) -> Result<(), CdtError> {
        let old = self.tris[t as usize];
        let u = old.n[i];
        let j = self.back(u, t).ok_or(CdtError::Broken)?;
        let far = self.tris[u as usize];
        // t = (c, a, b), u = (d, b, a) with the split edge a-b.
        let (c, a, b) = (old.v[i], old.v[next(i)], old.v[prev(i)]);
        let d = far.v[j];
        let t1 = self.tris.len() as u32;
        let u1 = t1 + 1;
        self.tris[t as usize] = Tri {
            v: [c, a, p],
            n: [u1, t1, old.n[prev(i)]],
            c: [false, false, old.c[prev(i)]],
            label: old.label,
        };
        self.push_tri(Tri {
            v: [c, p, b],
            n: [u, old.n[next(i)], t],
            c: [false, old.c[next(i)], false],
            label: old.label,
        });
        self.push_tri(Tri {
            v: [d, p, a],
            n: [t, far.n[next(j)], u],
            c: [false, far.c[next(j)], false],
            label: far.label,
        });
        self.tris[u as usize] = Tri {
            v: [d, b, p],
            n: [t1, u1, far.n[prev(j)]],
            c: [false, false, far.c[prev(j)]],
            label: far.label,
        };
        self.relink(old.n[next(i)], t, t1);
        self.relink(far.n[next(j)], u, u1);
        self.around[c as usize] = t;
        self.around[a as usize] = t;
        self.around[p as usize] = t;
        self.around[b as usize] = t1;
        self.around[d as usize] = u;
        self.stack.extend([t, t1, u, u1]);
        self.touched.extend([t, t1, u, u1]);
        Ok(())
    }

    /// Swap the diagonal shared by `t` (edge `i`) and its neighbour, whose
    /// index is returned; vertex `i` of `t` belongs to both results.
    fn flip(&mut self, t: u32, i: usize) -> u32 {
        let a = self.tris[t as usize];
        let u = a.n[i];
        let b = self.tris[u as usize];
        let j = b.n.iter().position(|&w| w == t).unwrap_or(0);
        // t = (p, q, r), u = (s, r, q).
        let (p, q, r) = (a.v[i], a.v[next(i)], a.v[prev(i)]);
        let s = b.v[j];
        self.tris[t as usize] = Tri {
            v: [p, q, s],
            n: [b.n[next(j)], u, a.n[prev(i)]],
            c: [b.c[next(j)], false, a.c[prev(i)]],
            label: a.label,
        };
        self.tris[u as usize] = Tri {
            v: [s, r, p],
            n: [a.n[next(i)], t, b.n[prev(j)]],
            c: [a.c[next(i)], false, b.c[prev(j)]],
            label: b.label,
        };
        self.relink(b.n[next(j)], u, t);
        self.relink(a.n[next(i)], t, u);
        self.around[p as usize] = t;
        self.around[q as usize] = t;
        self.around[s as usize] = t;
        self.around[r as usize] = u;
        self.touched.extend([t, u]);
        u
    }

    /// Visit the triangles around `v` until `visit` returns a value.
    fn turn_about<T>(&self, v: u32, mut visit: impl FnMut(u32, usize) -> Option<T>) -> Option<T> {
        let start = self.around[v as usize];
        for clockwise in [false, true] {
            let mut t = start;
            for _ in 0..=self.tris.len() {
                let i = self.slot(t, v)?;
                if let Some(found) = visit(t, i) {
                    return Some(found);
                }
                let across = if clockwise { prev(i) } else { next(i) };
                t = self.tris[t as usize].n[across];
                if t == start {
                    return None;
                }
                if t == NONE {
                    break;
                }
            }
        }
        None
    }

    /// The triangle holding directed edge `a -> b` (so lying on its left)
    /// and the index of that edge.
    pub fn edge(&self, a: u32, b: u32) -> Option<(u32, usize)> {
        self.turn_about(a, |t, i| {
            let v = &self.tris[t as usize].v;
            (v[next(i)] == b).then_some((t, prev(i)))
        })
    }

    /// Make segment `a-b` an edge and mark it as a constraint.
    pub fn constrain(&mut self, a: u32, b: u32) -> Result<(), CdtError> {
        if a == b {
            return Err(CdtError::Overlap);
        }
        if self.edge(a, b).is_none() {
            let crossed = self.crossed(a, b)?;
            self.uncross(a, b, crossed)?;
        }
        let (t, i) = self.edge(a, b).ok_or(CdtError::Broken)?;
        let u = self.tris[t as usize].n[i];
        if u == NONE {
            return Err(CdtError::Broken);
        }
        if self.tris[t as usize].c[i] {
            // Two boundary segments with the same ends.
            return Err(CdtError::Overlap);
        }
        let j = self.back(u, t).ok_or(CdtError::Broken)?;
        self.tris[t as usize].c[i] = true;
        self.tris[u as usize].c[j] = true;
        Ok(())
    }

    /// The edges crossed by the open segment `a-b`, right end first.
    fn crossed(&self, a: u32, b: u32) -> Result<VecDeque<(u32, u32)>, CdtError> {
        let (pa, pb) = (self.p(a), self.p(b));
        let side = |v: u32| orient2d(pa, pb, self.p(v));
        let ahead = |v: u32| {
            let p = self.p(v);
            (p[0] - pa[0]) * (pb[0] - pa[0]) + (p[1] - pa[1]) * (pb[1] - pa[1]) > 0.0
        };
        let first = self
            .turn_about(a, |t, i| {
                let v = &self.tris[t as usize].v;
                let (p, q) = (v[next(i)], v[prev(i)]);
                let (sp, sq) = (side(p), side(q));
                if (sp == Orientation::Zero && ahead(p)) || (sq == Orientation::Zero && ahead(q)) {
                    return Some(Err(CdtError::Overlap));
                }
                (sp == Orientation::Negative && sq == Orientation::Positive).then_some(Ok((t, i)))
            })
            .ok_or(CdtError::Broken)??;
        let (mut t, mut i) = first;
        let mut out = VecDeque::new();
        for _ in 0..=self.tris.len() {
            let tri = &self.tris[t as usize];
            if tri.c[i] {
                return Err(CdtError::Overlap);
            }
            out.push_back((tri.v[next(i)], tri.v[prev(i)]));
            let u = tri.n[i];
            if u == NONE {
                return Err(CdtError::Broken);
            }
            let j = self.back(u, t).ok_or(CdtError::Broken)?;
            let apex = self.tris[u as usize].v[j];
            if apex == b {
                return Ok(out);
            }
            // u = (apex, left, right): leave through the edge that keeps
            // one end on each side.
            i = match side(apex) {
                Orientation::Zero => return Err(CdtError::Overlap),
                Orientation::Positive => next(j),
                Orientation::Negative => prev(j),
            };
            t = u;
        }
        Err(CdtError::Broken)
    }

    /// Swap the crossed edges away and restore the Delaunay property.
    fn uncross(
        &mut self,
        a: u32,
        b: u32,
        mut crossed: VecDeque<(u32, u32)>,
    ) -> Result<(), CdtError> {
        let (pa, pb) = (self.p(a), self.p(b));
        let mut fresh = Vec::new();
        let count = crossed.len() + 8;
        let mut budget = count * count * 8;
        while let Some((p, q)) = crossed.pop_front() {
            budget = budget.checked_sub(1).ok_or(CdtError::Broken)?;
            let (t, i) = self.edge(p, q).ok_or(CdtError::Broken)?;
            let u = self.tris[t as usize].n[i];
            let j = self.back(u, t).ok_or(CdtError::Broken)?;
            let (x, y) = (self.tris[t as usize].v[i], self.tris[u as usize].v[j]);
            let sides = (
                orient2d(self.p(x), self.p(y), self.p(p)),
                orient2d(self.p(x), self.p(y), self.p(q)),
            );
            let convex = matches!(
                sides,
                (Orientation::Positive, Orientation::Negative)
                    | (Orientation::Negative, Orientation::Positive)
            );
            if !convex {
                crossed.push_back((p, q));
                continue;
            }
            self.flip(t, i);
            let ends = (orient2d(pa, pb, self.p(x)), orient2d(pa, pb, self.p(y)));
            let shares = x == a || x == b || y == a || y == b;
            if !shares && ends.0 != ends.1 {
                crossed.push_back((x, y));
            } else {
                fresh.push((x, y));
            }
        }
        let mut budget = 64 * count * count + 4096;
        while let Some((x, y)) = fresh.pop() {
            if (x, y) == (a, b) || (y, x) == (a, b) {
                continue;
            }
            budget = budget.checked_sub(1).ok_or(CdtError::Broken)?;
            let Some((t, i)) = self.edge(x, y) else {
                continue;
            };
            if self.illegal(t, i) {
                let u = self.flip(t, i);
                for tri in [t, u] {
                    let v = self.tris[tri as usize].v;
                    // Edge 1 is the new diagonal in both results.
                    fresh.push((v[1], v[2]));
                    fresh.push((v[0], v[1]));
                }
            }
        }
        Ok(())
    }

    /// The label of `t` spread to every triangle reachable without crossing
    /// a constraint, continuing through `portal` where one is given.
    /// `None` when a triangle would get two labels.
    pub fn spread(
        &mut self,
        seeds: &[(u32, Label)],
        portal: impl Fn(&Cdt, u32, usize) -> Option<u32>,
    ) -> Option<()> {
        let mut queue = Vec::with_capacity(seeds.len());
        let assign = |this: &mut Cdt, queue: &mut Vec<u32>, t: u32, label: Label| {
            let slot = &mut this.tris[t as usize].label;
            if *slot == Label::Unknown {
                *slot = label;
                queue.push(t);
                Some(())
            } else {
                (*slot == label).then_some(())
            }
        };
        for &(t, label) in seeds {
            assign(self, &mut queue, t, label)?;
        }
        while let Some(t) = queue.pop() {
            let tri = self.tris[t as usize];
            for i in 0..3 {
                let target = if tri.c[i] {
                    portal(self, t, i)
                } else {
                    (tri.n[i] != NONE).then_some(tri.n[i])
                };
                if let Some(u) = target {
                    assign(self, &mut queue, u, tri.label)?;
                }
            }
        }
        Some(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every triangle is counter-clockwise, neighbours agree, and the areas
    /// add up to the enclosing triangle.
    fn assert_valid(cdt: &Cdt) {
        let mut area = 0.0;
        for (t, tri) in cdt.tris.iter().enumerate() {
            let [a, b, c] = tri.v.map(|v| cdt.p(v));
            assert_eq!(orient2d(a, b, c), Orientation::Positive);
            area += 0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]));
            for i in 0..3 {
                if tri.n[i] == NONE {
                    continue;
                }
                let u = &cdt.tris[tri.n[i] as usize];
                let j = u.n.iter().position(|&w| w == t as u32).unwrap();
                assert_eq!(
                    (tri.v[next(i)], tri.v[prev(i)]),
                    (u.v[prev(j)], u.v[next(j)])
                );
                assert_eq!(tri.c[i], u.c[j]);
                assert!(!cdt.illegal(t as u32, i), "not constrained Delaunay");
            }
        }
        let [a, b, c] = [0, 1, 2].map(|v| cdt.p(v));
        let whole = 0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]));
        assert!((area - whole).abs() <= 1e-9 * whole);
    }

    fn insert(cdt: &mut Cdt, x: [f64; 2]) -> u32 {
        let place = cdt.locate(x).unwrap();
        cdt.insert_at(x, place).unwrap()
    }

    #[test]
    fn grid_with_long_constraints_stays_constrained_delaunay() {
        // An exact lattice: every square is cocircular and every row
        // collinear, the worst case for inexact predicates.
        let mut cdt = Cdt::new([0.0, 0.0], [16.0, 16.0]);
        let mut at = Vec::new();
        for y in 0..17 {
            for x in 0..17 {
                at.push(insert(&mut cdt, [f64::from(x), f64::from(y)]));
            }
        }
        assert_valid(&cdt);
        let v = |x: usize, y: usize| at[17 * y + x];
        // Slopes with no lattice point in between.
        for (a, b) in [
            (v(0, 0), v(16, 15)),
            (v(0, 1), v(15, 15)),
            (v(16, 0), v(9, 1)),
        ] {
            cdt.constrain(a, b).unwrap();
            assert_valid(&cdt);
        }
        // Through a lattice point, and across a constraint.
        assert_eq!(cdt.constrain(v(0, 16), v(2, 14)), Err(CdtError::Overlap));
        assert_eq!(cdt.constrain(v(0, 16), v(15, 0)), Err(CdtError::Overlap));
        assert_valid(&cdt);
    }

    #[test]
    fn labels_fill_the_ring_between_two_squares() {
        let mut cdt = Cdt::new([0.0, 0.0], [4.0, 4.0]);
        let outer = [[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]].map(|x| insert(&mut cdt, x));
        let hole = [[1.0, 1.0], [1.0, 3.0], [3.0, 3.0], [3.0, 1.0]].map(|x| insert(&mut cdt, x));
        let mut seeds = Vec::new();
        for ring in [outer, hole] {
            for k in 0..4 {
                cdt.constrain(ring[k], ring[(k + 1) % 4]).unwrap();
            }
        }
        for ring in [outer, hole] {
            for k in 0..4 {
                let (a, b) = (ring[k], ring[(k + 1) % 4]);
                seeds.push((cdt.edge(a, b).unwrap().0, Label::In));
                seeds.push((cdt.edge(b, a).unwrap().0, Label::Out));
            }
        }
        cdt.spread(&seeds, |_, _, _| None).unwrap();
        let area: f64 = cdt
            .tris
            .iter()
            .filter(|t| t.label == Label::In)
            .map(|t| {
                let [a, b, c] = t.v.map(|v| cdt.p(v));
                0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))
            })
            .sum();
        assert_eq!(area, 12.0);
        // A contradictory seed is noticed.
        let inside = seeds[0].0;
        assert!(
            cdt.spread(&[(inside, Label::Out)], |_, _, _| None)
                .is_none()
        );
    }
}
