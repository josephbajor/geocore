//! Triangulation of one face in its chart.
//!
//! The loops are lifted along the periodic directions and cut where they
//! meet the chart's seams, which are mesh points by construction (see
//! [`super::edges`]). Loop pieces and both copies of each seam are the
//! constraints of a planar triangulation; triangles are labelled from the
//! loops (the face is on their left) and the labels continue through a seam
//! to its other copy, so no case distinction on the number, nesting or
//! winding of the loops is made. Curved faces receive a lattice of points,
//! and any triangle exceeding a certified limit is split until none does.

use std::collections::{BTreeMap, BTreeSet};

use kgeom::vec::Vec3;

use super::cdt::{Cdt, CdtError, FRAME, Label, Place};
use super::surface::{Chart, Corner, Excess, Kind, Lattice, TAU};

/// Marks an index into the face's own points rather than the shared ones.
pub(super) const LOCAL: u32 = 1 << 31;
/// A segment this many times smaller than admissible that still exceeds a
/// limit will not be helped by splitting.
const STALL: f64 = 1.0 / 256.0;

/// Why a face could not be meshed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum FaceError {
    /// Boundary polylines cross or touch, or do not bound a region.
    Boundary,
    /// A limit could not be certified.
    Unresolved,
    /// Too many triangles.
    Budget,
}

impl From<CdtError> for FaceError {
    fn from(error: CdtError) -> Self {
        match error {
            CdtError::Overlap => FaceError::Boundary,
            CdtError::Broken => FaceError::Unresolved,
        }
    }
}

/// Points and outward triangles of one face.
#[derive(Debug, Default)]
pub(super) struct FaceMesh {
    /// Points that belong to this face alone.
    pub points: Vec<Vec3>,
    /// Triangles over shared indices and `LOCAL | own index`.
    pub triangles: Vec<[u32; 3]>,
}

/// A face to mesh.
pub(super) struct Job<'a> {
    pub chart: &'a Chart,
    /// Boundary points of each loop in loop direction.
    pub loops: &'a [Vec<(u32, Vec3)>],
    /// Most triangles allowed.
    pub budget: usize,
    /// Pairs of shared points that must not be joined inside the face.
    pub apart: &'a BTreeSet<(u32, u32)>,
}

/// Mesh one face.
pub(super) fn mesh(job: &Job<'_>) -> Result<FaceMesh, FaceError> {
    let mut out = FaceMesh::default();
    if !(matches!(job.chart.kind, Kind::Sphere { .. }) && job.loops.is_empty()) {
        Builder::run(job, &mut out)?;
        return Ok(out);
    }
    // A whole sphere has no point to project from: cut it at its equator.
    let probe = |k: f64, n: f64| Corner {
        p: job.chart.equator(TAU * (k / n)),
        uv: [0.0; 2],
    };
    let mut count = 4.0;
    while job.chart.measure(&probe(0.0, count), &probe(1.0, count)) > 1.0 {
        count = (count * 1.05).ceil();
        if count > job.budget as f64 {
            return Err(FaceError::Budget);
        }
    }
    let mut ring: Vec<(u32, Vec3)> = (0..count as usize)
        .map(|k| (LOCAL | k as u32, probe(k as f64, count).p))
        .collect();
    out.points = ring.iter().map(|(_, p)| *p).collect();
    let [upper, lower] = job.chart.halves();
    if job.chart.is_reversed() {
        ring.reverse();
    }
    for chart in [upper, lower] {
        let loops = [ring.clone()];
        let half = Job {
            chart: &chart,
            loops: &loops,
            budget: job.budget.saturating_sub(out.triangles.len()),
            ..*job
        };
        Builder::run(&half, &mut out)?;
        ring.reverse();
    }
    Ok(out)
}

/// One seam segment as seen from one of its copies.
#[derive(Debug, Clone, Copy)]
struct Seam {
    /// The same segment on the other copy.
    twin: (u32, u32),
    axis: usize,
}

/// Position of a chart copy relative to a seam: off it, or on its first or
/// second copy.
type Copies = [u8; 2];

struct Builder<'a, 'b> {
    job: &'a Job<'a>,
    out: &'b mut FaceMesh,
    cdt: Cdt,
    /// Chart vertices, parallel to the triangulation's past its frame.
    corners: Vec<Corner>,
    ids: Vec<u32>,
    /// Vertices awaiting insertion, by shared index and seam copy.
    known: BTreeMap<(u32, Copies), usize>,
    /// Directed boundary segments, face on the left.
    walls: Vec<(usize, usize)>,
    /// Seam segments: first copy, second copy, direction.
    cuts: Vec<([usize; 2], [usize; 2], usize)>,
    seams: BTreeMap<(u32, u32), Seam>,
}

impl<'a, 'b> Builder<'a, 'b> {
    fn run(job: &'a Job<'a>, out: &'b mut FaceMesh) -> Result<(), FaceError> {
        let mut builder = Builder {
            job,
            out,
            cdt: Cdt::new([0.0; 2], [1.0; 2]),
            corners: Vec::new(),
            ids: Vec::new(),
            known: BTreeMap::new(),
            walls: Vec::new(),
            cuts: Vec::new(),
            seams: BTreeMap::new(),
        };
        let lattice = job.chart.lattice();
        let fits = lattice.rows <= job.budget as f64;
        if !fits {
            return Err(FaceError::Budget);
        }
        for points in job.loops {
            builder.add_loop(points)?;
        }
        builder.add_seams(&lattice)?;
        builder.triangulate()?;
        builder.label()?;
        builder.fill(&lattice)?;
        builder.refine()?;
        builder.emit()
    }

    fn own_point(&mut self, p: Vec3) -> u32 {
        self.out.points.push(p);
        LOCAL | (self.out.points.len() - 1) as u32
    }

    /// The chart vertex of point `id` on the given seam copies.
    fn node(&mut self, id: u32, p: Vec3, copies: Copies) -> usize {
        if let Some(&index) = self.known.get(&(id, copies)) {
            return index;
        }
        let chart = self.job.chart;
        let raw = chart.param(p);
        let uv = [0, 1].map(|axis| match (chart.seams[axis], copies[axis]) {
            (None, _) => raw[axis],
            (Some(seam), 0) => seam + (raw[axis] - seam).rem_euclid(TAU),
            (Some(seam), 1) => seam,
            (Some(seam), _) => seam + TAU,
        });
        self.corners.push(Corner { p, uv });
        self.ids.push(id);
        self.known.insert((id, copies), self.corners.len() - 1);
        self.corners.len() - 1
    }

    /// Lift a loop and add its segments, each moved into the base cell.
    fn add_loop(&mut self, points: &[(u32, Vec3)]) -> Result<(), FaceError> {
        let chart = self.job.chart;
        let sheets = |uv: [f64; 2]| [0, 1].map(|axis| chart.sheet(axis, uv[axis]));
        let mut uv = chart.param(points[0].1);
        for (k, &(id, p)) in points.iter().enumerate() {
            let (next_id, q) = points[(k + 1) % points.len()];
            let to = chart.follow(uv, chart.param(q));
            let (from_sheet, to_sheet) = (sheets(uv), sheets(to));
            let mut copies = [[0_u8; 2]; 2];
            for axis in 0..2 {
                let ((k0, on0), (k1, on1)) = (from_sheet[axis], to_sheet[axis]);
                let cell = match (on0, on1) {
                    (false, false) if k0 != k1 => return Err(FaceError::Boundary),
                    // A segment along a seam.
                    (true, true) => return Err(FaceError::Boundary),
                    (false, _) => k0,
                    (true, false) => k1,
                };
                for (copy, (k, on)) in copies.iter_mut().zip([(k0, on0), (k1, on1)]) {
                    if on {
                        copy[axis] = match k - cell {
                            0 => 1,
                            1 => 2,
                            _ => return Err(FaceError::Boundary),
                        };
                    }
                }
            }
            let a = self.node(id, p, copies[0]);
            let b = self.node(next_id, q, copies[1]);
            self.walls.push((a, b));
            uv = to;
        }
        Ok(())
    }

    /// Add both copies of every seam. Seams of a cylinder or cone run
    /// between the loop points on them; a torus' seams are whole circles.
    fn add_seams(&mut self, lattice: &Lattice) -> Result<(), FaceError> {
        let chart = *self.job.chart;
        let torus = matches!(chart.kind, Kind::Torus { .. });
        let origin = [0, 1].map(|axis| chart.seams[axis].unwrap_or(0.0));
        let corner = torus.then(|| {
            let p = chart.eval(origin);
            (self.own_point(p), p)
        });
        // Loop points on each seam, by position along it.
        let mut met: [BTreeMap<u32, (f64, Vec3)>; 2] = Default::default();
        for (&(id, copies), &index) in &self.known {
            if copies == [0; 2] {
                continue;
            }
            if copies[0] != 0 && copies[1] != 0 {
                return Err(FaceError::Boundary);
            }
            let axis = usize::from(copies[1] != 0);
            let c = &self.corners[index];
            met[axis].insert(id, (c.uv[1 - axis], c.p));
        }
        for (axis, met) in met.iter().enumerate() {
            if chart.seams[axis].is_none() {
                continue;
            }
            let along = 1 - axis;
            // Position, point, and seam copy in the other direction.
            let mut line: Vec<(f64, u32, Vec3, u8)> =
                met.iter().map(|(id, (at, p))| (*at, *id, *p, 0)).collect();
            line.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
            let fixed = line.len();
            if let Some((id, p)) = corner {
                let count = if axis == 0 {
                    lattice.rows
                } else {
                    chart.row_count(lattice, 0)
                };
                let count = self.checked(count)?;
                let pitch = TAU / count as f64;
                line.push((origin[along], id, p, 1));
                line.push((origin[along] + TAU, id, p, 2));
                for k in 1..count {
                    let at = origin[along] + pitch * k as f64;
                    let after = line[..fixed].partition_point(|x| x.0 < at);
                    let near = |x: Option<&(f64, u32, Vec3, u8)>| {
                        x.is_some_and(|x| (x.0 - at).abs() < 0.4 * pitch)
                    };
                    if near(line[..fixed].get(after))
                        || (after > 0 && near(line[..fixed].get(after - 1)))
                    {
                        continue;
                    }
                    let mut uv = origin;
                    uv[along] = at;
                    let p = chart.eval(uv);
                    let id = self.own_point(p);
                    line.push((at, id, p, 0));
                }
                line.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
            }
            // Close gaps too wide for a triangle, and those whose ends must
            // not be joined: the constraint cannot be split later.
            for k in 1..line.len() {
                let ends = [line[k - 1], line[k]].map(|x| {
                    let mut uv = origin;
                    uv[along] = x.0;
                    Corner { p: x.2, uv }
                });
                let parted = self.job.apart.contains(&key(line[k - 1].1, line[k].1));
                let count =
                    self.checked((chart.measure(&ends[0], &ends[1]) * (1.0 + 1e-6)).ceil())?;
                let count = if parted { count.max(2) } else { count };
                for j in 1..count {
                    let part = j as f64 / count as f64;
                    let mut uv = origin;
                    uv[along] = ends[0].uv[along] * (1.0 - part) + ends[1].uv[along] * part;
                    let p = chart.eval(uv);
                    let id = self.own_point(p);
                    line.push((uv[along], id, p, 0));
                }
            }
            line.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
            let copy = |this: &mut Self, x: &(f64, u32, Vec3, u8), side: u8| {
                let mut copies = [side; 2];
                copies[along] = x.3;
                this.node(x.1, x.2, copies)
            };
            for pair in line.windows(2) {
                let first = [copy(self, &pair[0], 1), copy(self, &pair[1], 1)];
                let second = [copy(self, &pair[0], 2), copy(self, &pair[1], 2)];
                self.cuts.push((first, second, axis));
            }
        }
        Ok(())
    }

    fn checked(&self, count: f64) -> Result<usize, FaceError> {
        if count <= self.job.budget as f64 {
            Ok(count as usize)
        } else {
            Err(FaceError::Budget)
        }
    }

    /// Triangulate the chart vertices and enforce loops and seams.
    fn triangulate(&mut self) -> Result<(), FaceError> {
        let xy: Vec<[f64; 2]> = self
            .corners
            .iter()
            .map(|c| self.job.chart.xy(c.uv))
            .collect();
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for x in &xy {
            for k in 0..2 {
                if !x[k].is_finite() {
                    return Err(FaceError::Unresolved);
                }
                lo[k] = lo[k].min(x[k]);
                hi[k] = hi[k].max(x[k]);
            }
        }
        if xy.len() < 3 {
            return Err(FaceError::Boundary);
        }
        self.cdt = Cdt::new(lo, hi);
        // Coarse to fine along the loops: each point falls between two
        // earlier ones, so walks and flips stay short.
        let mut order: Vec<usize> = (0..xy.len()).collect();
        order.sort_by_key(|&k| (std::cmp::Reverse(level(k)), k));
        let mut vertex = vec![0_u32; xy.len()];
        for &k in &order {
            let place = self.cdt.locate(xy[k])?;
            vertex[k] = self.cdt.insert_at(xy[k], place)?;
        }
        self.corners = order.iter().map(|&k| self.corners[k]).collect();
        self.ids = order.iter().map(|&k| self.ids[k]).collect();
        let mut walls = std::mem::take(&mut self.walls);
        for (a, b) in &mut walls {
            (*a, *b) = (vertex[*a] as usize, vertex[*b] as usize);
            self.cdt.constrain(*a as u32, *b as u32)?;
        }
        self.walls = walls;
        for (first, second, axis) in &self.cuts {
            let [a, b, c, d] = [first[0], first[1], second[0], second[1]].map(|k| vertex[k]);
            for ((a, b), twin) in [((a, b), (c, d)), ((c, d), (a, b))] {
                self.cdt.constrain(a, b)?;
                self.seams.insert(key(a, b), Seam { twin, axis: *axis });
            }
        }
        self.known.clear();
        Ok(())
    }

    /// Whether triangle `t` lies between the two copies of the seam its
    /// edge `i` is on.
    fn between(cdt: &Cdt, t: u32, i: usize, seam: &Seam) -> bool {
        let tri = &cdt.tris[t as usize];
        let at = |v: u32| cdt.pts[v as usize][seam.axis];
        let line = at(tri.v[(i + 1) % 3]);
        (at(tri.v[i]) > line) == (at(seam.twin.0) > line)
    }

    /// The triangle that continues `t` through the seam on its edge `i`.
    fn through(cdt: &Cdt, seams: &BTreeMap<(u32, u32), Seam>, t: u32, i: usize) -> Option<u32> {
        let tri = &cdt.tris[t as usize];
        let seam = seams.get(&key(tri.v[(i + 1) % 3], tri.v[(i + 2) % 3]))?;
        if !Self::between(cdt, t, i, seam) {
            return None;
        }
        let (a, b) = seam.twin;
        let twin = seams.get(&key(a, b))?;
        [(a, b), (b, a)]
            .into_iter()
            .filter_map(|(a, b)| cdt.edge(a, b))
            .find(|(u, j)| Self::between(cdt, *u, *j, twin))
            .map(|(u, _)| u)
    }

    fn label(&mut self) -> Result<(), FaceError> {
        let mut seeds = Vec::with_capacity(2 * self.walls.len());
        for &(a, b) in &self.walls {
            let (a, b) = (a as u32, b as u32);
            let (left, _) = self.cdt.edge(a, b).ok_or(FaceError::Unresolved)?;
            let (right, _) = self.cdt.edge(b, a).ok_or(FaceError::Unresolved)?;
            seeds.push((left, Label::In));
            seeds.push((right, Label::Out));
        }
        if self.walls.is_empty() {
            // Only a whole torus gets here: everything between the seams.
            let (&(a, b), seam) = self.seams.iter().next().ok_or(FaceError::Boundary)?;
            for (a, b) in [(a, b), (b, a)] {
                let (t, i) = self.cdt.edge(a, b).ok_or(FaceError::Unresolved)?;
                if Self::between(&self.cdt, t, i, seam) {
                    seeds.push((t, Label::In));
                }
            }
        }
        let seams = &self.seams;
        self.cdt
            .spread(&seeds, |cdt, t, i| Self::through(cdt, seams, t, i))
            .ok_or(FaceError::Boundary)?;
        // The face must not leak into the enclosing triangle.
        let leaks = self
            .cdt
            .tris
            .iter()
            .any(|tri| tri.label == Label::In && tri.v.iter().any(|&v| (v as usize) < FRAME));
        if leaks {
            return Err(FaceError::Boundary);
        }
        Ok(())
    }

    fn corner(&self, v: u32) -> Corner {
        self.corners[v as usize - FRAME]
    }

    /// Insert a new point of the face at chart position `xy`; `false` when
    /// the position is not inside the face or falls on a constraint.
    fn insert(&mut self, xy: [f64; 2], exact: Option<[f64; 2]>) -> Result<bool, FaceError> {
        let place = self.cdt.locate(xy)?;
        let inside = match place {
            Place::Inside(t) => self.cdt.tris[t as usize].label == Label::In,
            Place::Edge(t, i) => {
                let tri = &self.cdt.tris[t as usize];
                tri.label == Label::In && !tri.c[i]
            }
            Place::Vertex(_) => false,
        };
        if !inside {
            return Ok(false);
        }
        let uv = exact.unwrap_or_else(|| self.job.chart.uv(xy));
        let p = self.job.chart.eval(uv);
        self.cdt.insert_at(xy, place)?;
        let id = self.own_point(p);
        self.corners.push(Corner { p, uv });
        self.ids.push(id);
        Ok(true)
    }

    /// Add the lattice points that lie on the face, clear of its boundary.
    fn fill(&mut self, lattice: &Lattice) -> Result<(), FaceError> {
        if lattice.rows == 0.0 {
            return Ok(());
        }
        let chart = *self.job.chart;
        let torus = matches!(chart.kind, Kind::Torus { .. });
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        let mut outside = 0;
        for tri in &self.cdt.tris {
            if tri.label != Label::In {
                outside += 1;
                continue;
            }
            for v in tri.v {
                let uv = self.corner(v).uv;
                for k in 0..2 {
                    lo[k] = lo[k].min(uv[k]);
                    hi[k] = hi[k].max(uv[k]);
                }
            }
        }
        let near = Buckets::new(
            self.walls
                .iter()
                .map(|&(a, b)| [self.cdt.pts[a], self.cdt.pts[b]])
                .collect(),
        );
        let mut points: Vec<(u32, usize, usize, [f64; 2])> = Vec::new();
        for row in 0..lattice.rows as usize {
            let count = chart.row_count(lattice, row);
            let (mut first, mut last) = (0, self.checked(count)?);
            if torus {
                let at = chart.row_point(lattice, row, count, 0)[1];
                if row == 0 || at < lo[1] || at > hi[1] {
                    continue;
                }
                let start = chart.row_point(lattice, row, count, 0)[0];
                let index = |u: f64| ((u - start) / TAU * count).max(0.0);
                first = index(lo[0]) as usize;
                last = last.min(index(hi[0]) as usize + 1);
                if row % 2 == 0 {
                    // Already on the seam.
                    first = first.max(1);
                }
            }
            for k in first..last {
                let uv = chart.row_point(lattice, row, count, k);
                let boxed = (0..2).all(|i| lo[i] <= uv[i] && uv[i] <= hi[i]);
                if boxed && !near.within(chart.xy(uv), chart.clearance(uv)) {
                    points.push((level(row).min(level(k)), row, k, uv));
                }
            }
            if points.len() > self.job.budget {
                // Points off the face are still among these.
                return Err(FaceError::Budget);
            }
        }
        points.sort_by_key(|&(level, row, k, _)| (std::cmp::Reverse(level), row, k));
        for (_, _, _, uv) in points {
            self.insert(chart.xy(uv), Some(uv))?;
            if self.cdt.tris.len() - outside > self.job.budget {
                return Err(FaceError::Budget);
            }
        }
        Ok(())
    }

    /// Split triangles until each meets every limit.
    fn refine(&mut self) -> Result<(), FaceError> {
        let mut work: Vec<u32> = (0..self.cdt.tris.len() as u32)
            .rev()
            .filter(|&t| self.cdt.tris[t as usize].label == Label::In)
            .collect();
        let outside = self.cdt.tris.len() - work.len();
        if work.len() > self.job.budget {
            return Err(FaceError::Budget);
        }
        while let Some(t) = work.pop() {
            let tri = self.cdt.tris[t as usize];
            let corners = tri.v.map(|v| self.corner(v));
            let ends = |i: usize| ((i + 1) % 3, (i + 2) % 3);
            let joined = (0..3).find(|&i| {
                let (a, b) = ends(i);
                let (a, b) = (
                    self.ids[tri.v[a] as usize - FRAME],
                    self.ids[tri.v[b] as usize - FRAME],
                );
                !tri.c[i] && !self.job.apart.is_empty() && self.job.apart.contains(&key(a, b))
            });
            let excess = self.job.chart.excess(&corners);
            if excess.is_none() && joined.is_none() {
                continue;
            }
            let mut worst: Option<(f64, usize)> = joined.map(|i| (0.0, i));
            if joined.is_none() {
                for i in (0..3).filter(|&i| !tri.c[i]) {
                    let (a, b) = (&corners[ends(i).0], &corners[ends(i).1]);
                    let size = if excess == Some(Excess::Length) {
                        (a.p - b.p).norm_sq()
                    } else {
                        self.job.chart.bend(a, b)
                    };
                    if worst.is_none_or(|(value, _)| size > value) {
                        worst = Some((size, i));
                    }
                }
            }
            let xy = tri.v.map(|v| self.cdt.pts[v as usize]);
            let centre = [0, 1].map(|k| (xy[0][k] + xy[1][k] + xy[2][k]) / 3.0);
            let target = match worst {
                Some((_, i)) => {
                    let (a, b) = ends(i);
                    if joined.is_none()
                        && excess == Some(Excess::Curvature)
                        && self.job.chart.measure(&corners[a], &corners[b]) < STALL
                    {
                        return Err(FaceError::Unresolved);
                    }
                    [0, 1].map(|k| 0.5 * (xy[a][k] + xy[b][k]))
                }
                None => centre,
            };
            self.cdt.touched.clear();
            if !self.insert(target, None)? && !self.insert(centre, None)? {
                return Err(FaceError::Unresolved);
            }
            work.push(t);
            work.append(&mut self.cdt.touched);
            if self.cdt.tris.len() - outside > self.job.budget {
                return Err(FaceError::Budget);
            }
        }
        Ok(())
    }

    fn emit(self) -> Result<(), FaceError> {
        for tri in self.cdt.tris.iter().filter(|t| t.label == Label::In) {
            let ids = tri.v.map(|v| self.ids[v as usize - FRAME]);
            if ids[0] == ids[1] || ids[1] == ids[2] || ids[2] == ids[0] {
                return Err(FaceError::Unresolved);
            }
            self.out.triangles.push(ids);
        }
        Ok(())
    }
}

/// Level of index `k` in a binary hierarchy; zero is on top.
pub(super) fn level(k: usize) -> u32 {
    if k == 0 {
        usize::BITS
    } else {
        k.trailing_zeros()
    }
}

/// Unordered pair.
pub(super) fn key(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

/// Uniform buckets of segments for proximity queries.
struct Buckets {
    segments: Vec<[[f64; 2]; 2]>,
    lo: [f64; 2],
    cell: [f64; 2],
    side: usize,
    lists: Vec<Vec<u32>>,
}

impl Buckets {
    fn new(segments: Vec<[[f64; 2]; 2]>) -> Buckets {
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for x in segments.iter().flatten() {
            for k in 0..2 {
                lo[k] = lo[k].min(x[k]);
                hi[k] = hi[k].max(x[k]);
            }
        }
        let side = ((segments.len() as f64).sqrt() as usize * 2).clamp(1, 1024);
        let cell = [0, 1].map(|k| ((hi[k] - lo[k]) / side as f64).max(f64::MIN_POSITIVE));
        let mut out = Buckets {
            segments,
            lo,
            cell,
            side,
            lists: vec![Vec::new(); side * side],
        };
        for index in 0..out.segments.len() {
            let [a, b] = out.segments[index];
            let low = [a[0].min(b[0]), a[1].min(b[1])];
            let high = [a[0].max(b[0]), a[1].max(b[1])];
            for slot in out.slots(low, high) {
                out.lists[slot].push(index as u32);
            }
        }
        out
    }

    fn slots(&self, lo: [f64; 2], hi: [f64; 2]) -> Vec<usize> {
        // Saturating casts clamp positions outside the buckets.
        let at = |x: f64, k: usize| (((x - self.lo[k]) / self.cell[k]) as usize).min(self.side - 1);
        let mut out = Vec::new();
        for j in at(lo[1], 1)..=at(hi[1], 1) {
            for i in at(lo[0], 0)..=at(hi[0], 0) {
                out.push(j * self.side + i);
            }
        }
        out
    }

    /// Whether a segment meets the ellipse about `x` with half axes `r`.
    fn within(&self, x: [f64; 2], r: [f64; 2]) -> bool {
        if self.segments.is_empty() {
            return false;
        }
        let slots = self.slots([x[0] - r[0], x[1] - r[1]], [x[0] + r[0], x[1] + r[1]]);
        slots
            .into_iter()
            .flat_map(|s| &self.lists[s])
            .any(|&index| {
                let [a, b] = self.segments[index as usize];
                let (dx, dy) = ((b[0] - a[0]) / r[0], (b[1] - a[1]) / r[1]);
                let (px, py) = ((x[0] - a[0]) / r[0], (x[1] - a[1]) / r[1]);
                let t = ((px * dx + py * dy) / (dx * dx + dy * dy)).clamp(0.0, 1.0);
                let (ex, ey) = (px - t * dx, py - t * dy);
                ex * ex + ey * ey < 1.0
            })
    }
}
