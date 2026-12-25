//! Triangulation of a face on a spline surface in the layout of its chart.
//!
//! As in [`super::face`] the loops, given with their surface parameters, and
//! both copies of the chart's cut are the constraints of a planar
//! triangulation, labelled from the loops and through the cut, filled with
//! lattice points, and refined until every triangle is within the limits.

use std::collections::{BTreeMap, BTreeSet};

use kgeom::vec::Vec3;

use super::cdt::{Cdt, FRAME, Label, Place};
use super::face::{FaceError, FaceMesh, LOCAL, key, level};
use super::spline::{Corner, End, SplineChart};

/// Times chords joining the same two points are split.
const ROUNDS: usize = 8;

/// A boundary point of a face.
#[derive(Debug, Clone, Copy)]
pub(super) struct Stop {
    pub id: u32,
    pub p: Vec3,
    pub uv: [f64; 2],
    /// Parameters half-way to the next point.
    pub middle: [f64; 2],
}

/// A face to mesh.
pub(super) struct Job<'a> {
    pub chart: &'a SplineChart,
    /// Boundary points of each loop in loop direction.
    pub loops: &'a [Vec<Stop>],
    /// Most triangles allowed.
    pub budget: usize,
    /// Pairs of shared points that must not be joined inside the face.
    pub apart: &'a BTreeSet<(u32, u32)>,
    /// Factor on the points of the cut.
    pub fine: f64,
}

struct Builder<'a> {
    job: &'a Job<'a>,
    out: FaceMesh,
    cdt: Cdt,
    /// Chart vertices, parallel to the triangulation's past its frame.
    corners: Vec<Corner>,
    ids: Vec<u32>,
    /// Layout coordinates awaiting insertion.
    xy: Vec<[f64; 2]>,
    /// Vertices awaiting insertion, by point and copy of the cut.
    known: BTreeMap<(u32, u8), usize>,
    /// Directed boundary segments, face on the left.
    walls: Vec<(usize, usize)>,
    /// Directed cut segments with their sheet on the left, and the same
    /// segment of the other copy.
    twins: BTreeMap<(u32, u32), (u32, u32)>,
}

/// Mesh one face.
pub(super) fn mesh(job: &Job<'_>) -> Result<FaceMesh, FaceError> {
    let mut builder = Builder {
        job,
        out: FaceMesh::default(),
        cdt: Cdt::new([0.0; 2], [1.0; 2]),
        corners: Vec::new(),
        ids: Vec::new(),
        xy: Vec::new(),
        known: BTreeMap::new(),
        walls: Vec::new(),
        twins: BTreeMap::new(),
    };
    for stops in job.loops {
        builder.add_loop(stops)?;
    }
    let cuts = builder.add_cut()?;
    builder.triangulate(&cuts)?;
    builder.label()?;
    let outside = builder.outside();
    builder.fill(outside)?;
    let all = (0..builder.cdt.tris.len() as u32).rev().collect();
    builder.refine(all, outside)?;
    builder.part_chords(outside)?;
    builder.emit()
}

/// Both copies of a cut segment, each from its start to its end around.
type Cut = [[usize; 2]; 2];

impl Builder<'_> {
    fn own_point(&mut self, p: Vec3) -> u32 {
        self.out.points.push(p);
        LOCAL | (self.out.points.len() - 1) as u32
    }

    /// The chart vertex of point `id` on a copy of the cut (zero: neither).
    fn node(&mut self, id: u32, p: Vec3, sheet: usize, uv: [f64; 2], copy: u8) -> usize {
        if let Some(&index) = self.known.get(&(id, copy)) {
            return index;
        }
        self.corners.push(self.job.chart.corner(uv, Some(p)));
        self.xy.push(self.job.chart.xy(sheet, uv));
        self.ids.push(id);
        self.known.insert((id, copy), self.corners.len() - 1);
        self.corners.len() - 1
    }

    fn add_loop(&mut self, stops: &[Stop]) -> Result<(), FaceError> {
        for (k, a) in stops.iter().enumerate() {
            let b = &stops[(k + 1) % stops.len()];
            let place = |s: &Stop| {
                self.job
                    .chart
                    .settle(s.uv, a.middle)
                    .ok_or(FaceError::Boundary)
            };
            let ((sheet, from, first), (_, to, last)) = (place(a)?, place(b)?);
            let start = self.node(a.id, a.p, sheet, from, first);
            let end = self.node(b.id, b.p, sheet, to, last);
            self.walls.push((start, end));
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

    /// Lay both copies of the cut through the boundary points on it: all
    /// the way round when the direction around is closed, else from the
    /// first of them to the last.
    fn add_cut(&mut self) -> Result<Vec<Cut>, FaceError> {
        let chart = self.job.chart;
        if chart.cut.is_none() {
            return Ok(Vec::new());
        }
        let mut met: BTreeMap<u32, (f64, Vec3)> = BTreeMap::new();
        for (&(id, copy), &index) in &self.known {
            if copy != 0 {
                let c = &self.corners[index];
                met.insert(id, (chart.position(c.uv), c.p));
            }
        }
        let mut line: Vec<(f64, u32, Vec3)> =
            met.into_iter().map(|(id, (at, p))| (at, id, p)).collect();
        line.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let cells = chart.cut_cells() * self.job.fine;
        if line.is_empty() {
            if !chart.closes() {
                return Ok(Vec::new());
            }
            let p = chart.corner(chart.on_cut(0.0, 1).1, None).p;
            let id = self.own_point(p);
            line.push((0.0, id, p));
        }
        if chart.closes() {
            let first = line[0];
            line.push((first.0 + 1.0, first.1, first.2));
        }
        let mut full = vec![line[0]];
        for w in line.windows(2) {
            let gap = w[1].0 - w[0].0;
            let mut count = self.checked((gap * cells * (1.0 - 1e-9)).ceil())?.max(1);
            if w[0].1 == w[1].1 {
                count = count.max(3);
            } else if line.len() == 3 || self.job.apart.contains(&key(w[0].1, w[1].1)) {
                // Two points must not be joined both ways round.
                count = count.max(2);
            }
            let mut inner: Vec<f64> = Vec::new();
            for k in 0..count {
                let at = |k: usize| w[0].0 + gap * k as f64 / count as f64;
                self.part_cut((at(k), at(k + 1)), &mut inner)?;
                if k + 1 < count {
                    inner.push(at(k + 1));
                }
            }
            for at in inner {
                let p = chart.corner(chart.on_cut(at, 1).1, None).p;
                let id = self.own_point(p);
                full.push((at, id, p));
            }
            full.push(w[1]);
        }
        let mut cuts = Vec::with_capacity(full.len());
        for w in full.windows(2) {
            cuts.push([1, 2].map(|copy: u8| {
                [w[0], w[1]].map(|(at, id, p)| {
                    let (sheet, uv) = chart.on_cut(at, copy);
                    self.node(id, p, sheet, uv, copy)
                })
            }));
        }
        Ok(cuts)
    }

    /// Halve a segment of the cut until triangles on it can meet the limits.
    fn part_cut(&self, (from, to): (f64, f64), out: &mut Vec<f64>) -> Result<(), FaceError> {
        if self.job.chart.cut_size(from, to) <= 1.0 {
            return Ok(());
        }
        let middle = 0.5 * (from + to);
        if !(from < middle && middle < to) || out.len() > self.job.budget {
            return Err(FaceError::Budget);
        }
        self.part_cut((from, middle), out)?;
        out.push(middle);
        self.part_cut((middle, to), out)
    }

    /// Triangulate the chart vertices and enforce loops and cut.
    fn triangulate(&mut self, cuts: &[Cut]) -> Result<(), FaceError> {
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for x in &self.xy {
            for k in 0..2 {
                if !x[k].is_finite() {
                    return Err(FaceError::Unresolved);
                }
                lo[k] = lo[k].min(x[k]);
                hi[k] = hi[k].max(x[k]);
            }
        }
        if self.xy.len() < 3 {
            return Err(FaceError::Boundary);
        }
        self.cdt = Cdt::new(lo, hi);
        // Coarse to fine along the loops, so that walks and flips stay short.
        let mut order: Vec<usize> = (0..self.xy.len()).collect();
        order.sort_by_key(|&k| (std::cmp::Reverse(level(k)), k));
        let mut vertex = vec![0_u32; self.xy.len()];
        for &k in &order {
            let place = self.cdt.locate(self.xy[k])?;
            vertex[k] = self.cdt.insert_at(self.xy[k], place)?;
        }
        self.corners = order.iter().map(|&k| self.corners[k]).collect();
        self.ids = order.iter().map(|&k| self.ids[k]).collect();
        for (a, b) in &mut self.walls {
            (*a, *b) = (vertex[*a] as usize, vertex[*b] as usize);
            self.cdt.constrain(*a as u32, *b as u32)?;
        }
        for cut in cuts {
            let ends = cut.map(|ends| ends.map(|k| vertex[k]));
            for (side, copy) in [(0, 1), (1, 2)] {
                let ([a, b], [c, d]) = (ends[side], ends[1 - side]);
                self.cdt.constrain(a, b)?;
                if self.job.chart.cut_runs_up(copy) {
                    self.twins.insert((a, b), (d, c));
                } else {
                    self.twins.insert((b, a), (c, d));
                }
            }
        }
        self.known.clear();
        self.xy.clear();
        Ok(())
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
            // A whole closed surface: everything beside the cut.
            for &(a, b) in self.twins.keys() {
                let (t, _) = self.cdt.edge(a, b).ok_or(FaceError::Unresolved)?;
                seeds.push((t, Label::In));
            }
            if seeds.is_empty() {
                return Err(FaceError::Boundary);
            }
        }
        let twins = &self.twins;
        self.cdt
            .spread(&seeds, |cdt, t, i| {
                let v = cdt.tris[t as usize].v;
                let &(a, b) = twins.get(&(v[(i + 1) % 3], v[(i + 2) % 3]))?;
                cdt.edge(a, b).map(|(t, _)| t)
            })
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

    fn outside(&self) -> usize {
        self.cdt
            .tris
            .iter()
            .filter(|t| t.label != Label::In)
            .count()
    }

    fn corner(&self, v: u32) -> Corner {
        self.corners[v as usize - FRAME]
    }

    fn within_budget(&self, outside: usize) -> Result<(), FaceError> {
        if self.cdt.tris.len() - outside > self.job.budget {
            return Err(FaceError::Budget);
        }
        Ok(())
    }

    /// Insert a new point of the face at layout position `xy`; `false` when
    /// the position is not inside the face, falls on a constraint, or is not
    /// `clear` of the triangle it falls in.
    fn insert(
        &mut self,
        xy: [f64; 2],
        exact: Option<[f64; 2]>,
        clear: f64,
    ) -> Result<bool, FaceError> {
        let place = self.cdt.locate(xy)?;
        let (Place::Inside(t) | Place::Edge(t, _)) = place else {
            return Ok(false);
        };
        let tri = self.cdt.tris[t as usize];
        let blocked = matches!(place, Place::Edge(_, i) if tri.c[i]);
        if tri.label != Label::In || blocked {
            return Ok(false);
        }
        if clear > 0.0 {
            let at = tri.v.map(|v| self.cdt.pts[v as usize]);
            let near = (0..3).any(|i| {
                let (a, b) = (at[(i + 1) % 3], at[(i + 2) % 3]);
                distance(xy, a, a) < clear || tri.c[i] && distance(xy, a, b) < 0.8 * clear
            });
            if near {
                return Ok(false);
            }
        }
        let uv = exact.unwrap_or_else(|| self.job.chart.uv(xy).1);
        let corner = self.job.chart.corner(uv, None);
        self.cdt.insert_at(xy, place)?;
        let id = self.own_point(corner.p);
        self.corners.push(corner);
        self.ids.push(id);
        Ok(true)
    }

    /// Add the lattice points that lie on the face, clear of its boundary.
    fn fill(&mut self, outside: usize) -> Result<(), FaceError> {
        let chart = self.job.chart;
        // Ranges of the face along each sheet, and around.
        let mut spans = vec![(f64::INFINITY, f64::NEG_INFINITY); chart.sheets.len()];
        let mut around = (f64::INFINITY, f64::NEG_INFINITY);
        for tri in self.cdt.tris.iter().filter(|t| t.label == Label::In) {
            let sheet = {
                let at = tri.v.map(|v| self.cdt.pts[v as usize]);
                chart
                    .uv([0, 1].map(|k| (at[0][k] + at[1][k] + at[2][k]) / 3.0))
                    .0
            };
            let corners = tri.v.map(|v| self.corner(v));
            let share = corners.map(|c| {
                if c.pole {
                    None
                } else {
                    Some(chart.position(c.uv))
                }
            });
            let shares = || share.iter().flatten().copied();
            let low = shares().fold(f64::INFINITY, f64::min);
            let high = shares().fold(f64::NEG_INFINITY, f64::max);
            around = if chart.closes() && high - low >= 0.5 {
                (0.0, 1.0)
            } else {
                (around.0.min(low), around.1.max(high))
            };
            let span = &mut spans[sheet];
            for c in &corners {
                let along = chart.along(c.uv);
                *span = (span.0.min(along), span.1.max(along));
            }
            if chart.closes() && high - low >= 0.5 {
                // It may hold the centre.
                let [lo, hi] = chart.sheets[sheet].range;
                match chart.sheets[sheet].ends {
                    [End::Pole, _] => span.0 = lo,
                    [_, End::Pole] => span.1 = hi,
                    _ => {}
                }
            }
        }
        let mut points: Vec<(u32, usize, usize, usize, f64)> = Vec::new();
        for (index, sheet) in chart.sheets.iter().enumerate() {
            for (row, count) in sheet.lattice() {
                self.checked(count)?;
                let along = chart.along(chart.row_point(index, row, count, 0).0);
                if along < spans[index].0 || along > spans[index].1 {
                    continue;
                }
                let first = ((around.0 * count).floor() - 1.0).max(0.0) as usize;
                let last = ((around.1 * count).ceil() + 1.0).min(count) as usize;
                points.extend(
                    (first..last).map(|k| (level(row).min(level(k)), index, row, k, count)),
                );
                if points.len() > self.job.budget {
                    return Err(FaceError::Budget);
                }
            }
        }
        points.sort_by_key(|&(level, sheet, row, k, _)| (std::cmp::Reverse(level), sheet, row, k));
        for (_, sheet, row, k, count) in points {
            let (uv, unit) = chart.row_point(sheet, row, count, k);
            self.insert(chart.xy(sheet, uv), Some(uv), 0.5 * unit)?;
            self.within_budget(outside)?;
        }
        Ok(())
    }

    /// Split the triangles of `work` until each meets every limit.
    fn refine(&mut self, mut work: Vec<u32>, outside: usize) -> Result<(), FaceError> {
        self.within_budget(outside)?;
        while let Some(t) = work.pop() {
            let tri = self.cdt.tris[t as usize];
            if tri.label != Label::In {
                continue;
            }
            let joined = !self.job.apart.is_empty()
                && (0..3).any(|i| !tri.c[i] && self.job.apart.contains(&self.pair(&tri.v, i)));
            if joined {
                let i = (0..3)
                    .find(|&i| !tri.c[i] && self.job.apart.contains(&self.pair(&tri.v, i)))
                    .ok_or(FaceError::Unresolved)?;
                self.split(t, Some(i), &mut work)?;
                self.within_budget(outside)?;
                continue;
            }
            let Some(excess) = self.job.chart.excess(&tri.v.map(|v| self.corner(v))) else {
                continue;
            };
            if excess.stalled {
                return Err(FaceError::Unresolved);
            }
            let mut worst: Option<usize> = None;
            for i in (0..3).filter(|&i| !tri.c[i]) {
                if worst.is_none_or(|w| excess.sizes[i] > excess.sizes[w]) {
                    worst = Some(i);
                }
            }
            self.split(t, worst, &mut work)?;
            self.within_budget(outside)?;
        }
        Ok(())
    }

    /// Points at the ends of edge `i`.
    fn pair(&self, v: &[u32; 3], i: usize) -> (u32, u32) {
        let id = |k: usize| self.ids[v[k % 3] as usize - FRAME];
        key(id(i + 1), id(i + 2))
    }

    /// The middle of some vertices in the layout; where that is cut off by
    /// the chords of an inner rim, the middle in the parameters.
    fn middle(&self, v: &[u32]) -> [f64; 2] {
        let at = [0, 1]
            .map(|k| v.iter().map(|v| self.cdt.pts[*v as usize][k]).sum::<f64>() / v.len() as f64);
        let chart = self.job.chart;
        if chart.holds(at) {
            return at;
        }
        let corners: Vec<Corner> = v.iter().map(|v| self.corner(*v)).collect();
        chart.mean(&corners).unwrap_or(at)
    }

    /// Put a point on the middle of an edge of `t`, or in its centre.
    fn split(&mut self, t: u32, edge: Option<usize>, work: &mut Vec<u32>) -> Result<(), FaceError> {
        let v = self.cdt.tris[t as usize].v;
        let centre = self.middle(&v);
        let target = edge.map_or(centre, |i| self.middle(&[v[(i + 1) % 3], v[(i + 2) % 3]]));
        self.cdt.touched.clear();
        if !self.insert(target, None, 0.0)? && !self.insert(centre, None, 0.0)? {
            return Err(FaceError::Unresolved);
        }
        work.push(t);
        work.append(&mut self.cdt.touched);
        Ok(())
    }

    /// The two sheets may each join the same two points of the cut, which
    /// would leave one mesh edge with four triangles: split one chord.
    fn part_chords(&mut self, outside: usize) -> Result<(), FaceError> {
        if self.job.chart.cut.is_none() {
            return Ok(());
        }
        for _ in 0..ROUNDS {
            let mut sides: Vec<((u32, u32), u32, usize)> = Vec::new();
            for (t, tri) in self.cdt.tris.iter().enumerate() {
                if tri.label == Label::In {
                    sides.extend((0..3).map(|i| (self.pair(&tri.v, i), t as u32, i)));
                }
            }
            sides.sort_unstable();
            let targets: Vec<[f64; 2]> = sides
                .chunk_by(|a, b| a.0 == b.0)
                .filter(|group| group.len() > 2)
                .filter_map(|group| {
                    let free = |x: &&((u32, u32), u32, usize)| !self.cdt.tris[x.1 as usize].c[x.2];
                    let (_, t, i) = group.iter().rev().find(free)?;
                    let v = self.cdt.tris[*t as usize].v;
                    Some(self.middle(&[v[(i + 1) % 3], v[(i + 2) % 3]]))
                })
                .collect();
            if targets.is_empty() {
                return Ok(());
            }
            for target in targets {
                self.cdt.touched.clear();
                self.insert(target, None, 0.0)?;
                let work = std::mem::take(&mut self.cdt.touched);
                self.refine(work, outside)?;
            }
        }
        Err(FaceError::Unresolved)
    }

    fn emit(mut self) -> Result<FaceMesh, FaceError> {
        for tri in self.cdt.tris.iter().filter(|t| t.label == Label::In) {
            let ids = tri.v.map(|v| self.ids[v as usize - FRAME]);
            if ids[0] == ids[1] || ids[1] == ids[2] || ids[2] == ids[0] {
                return Err(FaceError::Unresolved);
            }
            self.out.triangles.push(ids);
        }
        Ok(self.out)
    }
}

/// Distance of `x` from the segment `a b`.
fn distance(x: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    let (d, p) = ([b[0] - a[0], b[1] - a[1]], [x[0] - a[0], x[1] - a[1]]);
    let square = d[0] * d[0] + d[1] * d[1];
    let t = if square > 0.0 {
        ((p[0] * d[0] + p[1] * d[1]) / square).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let (ex, ey) = (p[0] - t * d[0], p[1] - t * d[1]);
    (ex * ex + ey * ey).sqrt()
}
