//! Stage 4: per-face arrangements, loop tracing, and cells.
//!
//! The arrangement of a face is its boundary segments plus the segments in
//! its interior that lie on the other operand's boundary. Loops are traced
//! with a rotation system (departure directions sorted counter-clockwise
//! about the support normal, exact tangent ties broken by signed curvature)
//! using the "next edge clockwise from the twin" rule, which keeps the cell
//! on the left. Positive-area loops are outer boundaries; each negative loop
//! is a hole of the innermost outer loop containing it. A sample point with
//! certified clearance from the cell's boundary is computed for the cells
//! that classification asks for ([`Cell::sample`]).

use super::chart::{
    CCurve, Chart, P2, area_enclosure, area_term, ccurve, chart_len, crossings, dart, pick_chart,
    ray_hit, tangent,
};
use super::cull::Tree;
use super::locate::{Loc, Locs};
use super::model::{Contact, He, Model, in_box};
use super::parity::Rays;
use super::{BooleanError, ambiguous, internal};
use crate::geom_track::Path;
use crate::numeric::{ANGLE_DISTINCT, ANGLE_TIE, SLIVER_FLOOR};
use kgeom::vec::Vec3;
use std::collections::{BTreeMap, BTreeSet};

/// A cell of a face arrangement.
#[derive(Debug, Clone)]
pub struct Cell {
    /// The operand face containing the cell.
    pub face: usize,
    /// Boundary loops, support orientation, cell on the left.
    pub loops: Vec<Vec<He>>,
    /// The chart the loops were traced in.
    pub chart: Chart,
    /// The cell holds the chart's unbounded region (parity inverted).
    pub flip: bool,
}

impl Cell {
    /// A point inside the cell with certified clearance from its boundary.
    /// Every arrangement curve that bounds or enters the cell belongs to its
    /// loops, so the other curves of the face are farther away.
    pub fn sample(&self, m: &Model) -> Result<Vec3, BooleanError> {
        if self.loops.is_empty() {
            return Ok(loop_free_sample(m, self.face, &self.chart));
        }
        let segs: BTreeSet<usize> = self.loops.iter().flatten().map(|h| h.0).collect();
        let curves: Vec<(usize, CCurve)> = segs
            .into_iter()
            .map(|g| ccurve(m, &self.chart, g).map(|c| (g, c)))
            .collect::<Result<_, _>>()?;
        sample_point(m, &self.chart, &self.loops, self.flip, &curves)
    }

    /// Number of boundary segments.
    pub fn size(&self) -> usize {
        self.loops.iter().map(Vec::len).sum()
    }
}

/// A traced region: an optional outer loop and hole loops (indices into
/// the traced loop list).
#[derive(Debug, Clone)]
pub struct Traced {
    /// Loops.
    pub loops: Vec<Vec<He>>,
    /// Regions `(outer, holes)`; a region without outer is unbounded.
    pub regions: Vec<(Option<usize>, Vec<usize>)>,
}

/// A dart: departure angle, signed curvature, half-edge, angle error radius.
type Dart = (f64, f64, He, f64);

fn sort_ring(m: &Model, mut ds: Vec<Dart>, at: Vec3) -> Result<Vec<He>, BooleanError> {
    let tau = core::f64::consts::TAU;
    ds.sort_by(|a, b| {
        a.0.total_cmp(&b.0)
            .then(a.1.total_cmp(&b.1))
            .then(a.2.cmp(&b.2))
    });
    let n = ds.len();
    if n <= 1 {
        return Ok(ds.into_iter().map(|d| d.2).collect());
    }
    // Rotate so the largest angular gap is the wrap-around.
    let mut start = 0;
    let mut best = f64::NEG_INFINITY;
    for i in 0..n {
        let gap = if i == 0 {
            ds[0].0 + tau - ds[n - 1].0
        } else {
            ds[i].0 - ds[i - 1].0
        };
        if gap > best {
            best = gap;
            start = i;
        }
    }
    let base = ds[start].0;
    let mut rel: Vec<Dart> = (0..n)
        .map(|k| {
            let d = ds[(start + k) % n];
            let mut a = d.0 - base;
            if a < 0.0 {
                a += tau;
            }
            (a, d.1, d.2, d.3)
        })
        .collect();
    // Separations are certified against the angles' error radii (the
    // wrap-around gap is the largest, at least 2π/n).
    let wrap = rel[0].0 + tau - rel[n - 1].0;
    if wrap <= ANGLE_DISTINCT.max(rel[0].3 + rel[n - 1].3) && wrap >= ANGLE_TIE {
        return Err(ambiguous("departure directions at a vertex", at));
    }
    // Cluster tangent ties; order inside a cluster by curvature.
    let mut out = Vec::with_capacity(n);
    let mut i = 0;
    let _ = m;
    while i < n {
        let mut j = i + 1;
        while j < n && rel[j].0 - rel[j - 1].0 < ANGLE_TIE {
            j += 1;
        }
        if j < n && rel[j].0 - rel[j - 1].0 <= ANGLE_DISTINCT.max(rel[j].3 + rel[j - 1].3) {
            return Err(ambiguous("departure directions at a vertex", at));
        }
        let cl = &mut rel[i..j];
        cl.sort_by(|a, b| a.1.total_cmp(&b.1).then(a.2.cmp(&b.2)));
        for w in cl.windows(2) {
            if (w[1].1 - w[0].1).abs() <= 1e-9 * (1.0 + w[0].1.abs()) {
                return Err(ambiguous("tangent curves with equal curvature", at));
            }
        }
        out.extend(cl.iter().map(|d| d.2));
        i = j;
    }
    Ok(out)
}

/// Trace the loops of a set of half-edges in chart `ch`.
pub fn trace(m: &Model, ch: &Chart, hes: &BTreeSet<He>) -> Result<Vec<Vec<He>>, BooleanError> {
    let mut loops = Vec::new();
    let mut darts: BTreeMap<usize, Vec<Dart>> = BTreeMap::new();
    let segs: BTreeSet<usize> = hes.iter().map(|h| h.0).collect();
    for &g in &segs {
        if m.segs[g].ring {
            continue;
        }
        let cc = ccurve(m, ch, g)?;
        let (a0, k0, r0) = dart(&cc, true);
        let (a1, k1, r1) = dart(&cc, false);
        darts
            .entry(m.segs[g].v[0])
            .or_default()
            .push((a0, k0, (g, true), r0));
        darts
            .entry(m.segs[g].v[1])
            .or_default()
            .push((a1, k1, (g, false), r1));
    }
    let mut rings: BTreeMap<usize, Vec<He>> = BTreeMap::new();
    let mut pos: BTreeMap<He, (usize, usize)> = BTreeMap::new();
    for (v, ds) in darts {
        let r = sort_ring(m, ds, m.verts[v].p)?;
        for (i, h) in r.iter().enumerate() {
            pos.insert(*h, (v, i));
        }
        rings.insert(v, r);
    }
    let mut seen: BTreeSet<He> = BTreeSet::new();
    for &h0 in hes {
        if seen.contains(&h0) {
            continue;
        }
        if m.segs[h0.0].ring {
            seen.insert(h0);
            loops.push(vec![h0]);
            continue;
        }
        let mut lp = Vec::new();
        let mut h = h0;
        loop {
            if !seen.insert(h) {
                return Err(internal("loop tracing revisited a half-edge"));
            }
            lp.push(h);
            let twin = (h.0, !h.1);
            let &(v, i) = pos.get(&twin).ok_or(internal("missing twin dart"))?;
            let ring = &rings[&v];
            let n = ring.len();
            let mut next = None;
            for k in 1..=n {
                let cand = ring[(i + n * 2 - k) % n];
                if hes.contains(&cand) {
                    next = Some(cand);
                    break;
                }
            }
            h = next.ok_or(internal("dangling half-edge"))?;
            if h == h0 {
                break;
            }
            if lp.len() > hes.len() {
                return Err(internal("loop tracing did not close"));
            }
        }
        loops.push(lp);
    }
    Ok(loops)
}

/// Signed chart area of a loop.
pub fn loop_area(m: &Model, ch: &Chart, lp: &[He]) -> Result<f64, BooleanError> {
    let mut a = 0.0;
    for &(g, fwd) in lp {
        a += area_term(&ccurve(m, ch, g)?, fwd);
    }
    Ok(a)
}

/// Certified sign of the total signed chart area of loops (`true`:
/// positive): interval enclosures of every curve's Green term, generic
/// curves refined until the sum excludes zero. `None` when it does not
/// within the work cap (a sliver, or an uncertifiable orientation).
pub fn area_sign(m: &Model, ch: &Chart, loops: &[&[He]]) -> Result<Option<bool>, BooleanError> {
    let mut curves = Vec::new();
    for lp in loops {
        for &(g, fwd) in lp.iter() {
            curves.push((ccurve(m, ch, g)?, fwd));
        }
    }
    let generic = curves.iter().any(|(c, _)| matches!(c, CCurve::Gen { .. }));
    for n in [8usize, 32, 128, 512] {
        let mut total = crate::numeric::ipt(0.0);
        let mut enclosed = true;
        for (c, fwd) in &curves {
            match area_enclosure(c, *fwd, n) {
                Some(a) => total = total + a,
                // Pieces too long to enclose: refine.
                None => enclosed = false,
            }
        }
        if !enclosed {
            if !generic {
                return Ok(None);
            }
            continue;
        }
        if total.lo() > 0.0 {
            return Ok(Some(true));
        }
        if total.hi() < 0.0 {
            return Ok(Some(false));
        }
        if !generic {
            return Ok(None);
        }
    }
    let mut rest = crate::numeric::ipt(0.0);
    let mut open = Vec::new();
    for (c, fwd) in &curves {
        if matches!(c, CCurve::Gen { .. }) {
            open.push((c, *fwd));
        } else if let Some(a) = area_enclosure(c, *fwd, 1) {
            rest = rest + a;
        } else {
            return Ok(None);
        }
    }
    Ok(super::chart_gen::area_sign_adaptive(&open, rest))
}

/// Parity of a chart point against a set of loops.
pub fn inside_loops(
    m: &Model,
    ch: &Chart,
    loops: &[&[He]],
    q: P2,
    at: Vec3,
) -> Result<bool, BooleanError> {
    let mut n = 0;
    for lp in loops {
        for &(g, _) in lp.iter() {
            n += crossings(&ccurve(m, ch, g)?, q)
                .map_err(|_| ambiguous("loop containment side", at))?;
        }
    }
    Ok(n % 2 == 1)
}

/// Midpoint of a segment, in space and in the chart.
fn hole_point(m: &Model, ch: &Chart, g: usize) -> (Vec3, P2) {
    let mid = m.seg_mid(g);
    (mid, ch.pt(m, mid, Some(m.segs[g].carrier)))
}

/// Trace and group a half-edge set into regions. On closed supports the
/// unbounded chart region is a genuine region (the cell holding the sphere
/// pole; on a torus also the cell across the cut, glued to the region
/// holding the chart origin) and is always reported, even without loops.
pub fn trace_regions(m: &Model, ch: &Chart, hes: &BTreeSet<He>) -> Result<Traced, BooleanError> {
    let loops = trace(m, ch, hes)?;
    let mut areas = Vec::with_capacity(loops.len());
    for lp in &loops {
        let a = loop_area(m, ch, lp)?;
        let sliver = || BooleanError::DegenerateSliver {
            at: m.seg_mid(lp[0].0).to_array(),
        };
        if a.abs() <= 1e-14 || !a.is_finite() {
            return Err(sliver());
        }
        // The orientation decides outer boundary against hole: certified.
        if area_sign(m, ch, &[lp])?.ok_or_else(sliver)? != (a > 0.0) {
            return Err(ambiguous("loop orientation", m.seg_mid(lp[0].0)));
        }
        areas.push(a);
    }
    let outers: Vec<usize> = (0..loops.len()).filter(|&i| areas[i] > 0.0).collect();
    let mut regions: Vec<(Option<usize>, Vec<usize>)> =
        outers.iter().map(|&o| (Some(o), Vec::new())).collect();
    let mut unbounded = Vec::new();
    // Only outer loops whose chart box holds a hole's point can contain it.
    let around: Vec<Rays> = outers
        .iter()
        .map(|&o| Rays::new(m, ch, loops[o].iter().map(|h| h.0)))
        .collect::<Result<_, _>>()?;
    let boxes = Tree::new(around.iter().map(Rays::bounds).enumerate().collect());
    let mut loop_of: BTreeMap<He, usize> = BTreeMap::new();
    for (i, lp) in loops.iter().enumerate() {
        loop_of.extend(lp.iter().map(|&h| (h, i)));
    }
    for h in 0..loops.len() {
        if areas[h] > 0.0 {
            continue;
        }
        let mut best: Option<(f64, usize)> = None;
        // The point of the hole's first segment, for all but the few outer
        // loops that share that segment.
        let first = hole_point(m, ch, loops[h][0].0);
        let slack = 1e-6 * (1.0 + first.1[0].abs() + first.1[1].abs());
        let at = |q: P2| Vec3::new(q[0], q[1], 0.0);
        let mut cands = boxes.query(|b| in_box(at(first.1), *b, slack));
        let on = |g: usize, o: usize| {
            loop_of.get(&(g, true)) == Some(&o) || loop_of.get(&(g, false)) == Some(&o)
        };
        cands.retain(|&ri| !on(loops[h][0].0, outers[ri]));
        for ri in [(loops[h][0].0, true), (loops[h][0].0, false)]
            .iter()
            .filter_map(|x| outers.binary_search(loop_of.get(x)?).ok())
        {
            if !cands.contains(&ri) {
                cands.push(ri);
            }
        }
        cands.sort_unstable();
        for ri in cands {
            let o = outers[ri];
            let Some(&(g, _)) = loops[h].iter().find(|x| !on(x.0, o)) else {
                continue;
            };
            let (mid, q) = hole_point(m, ch, g);
            let inside = around[ri]
                .odd(q)
                .map_err(|()| ambiguous("loop containment side", mid))?;
            if inside && best.is_none_or(|b| areas[o] < b.0) {
                best = Some((areas[o], ri));
            }
        }
        match best {
            Some((_, ri)) => regions[ri].1.push(h),
            None => unbounded.push(h),
        }
    }
    if ch.closed() {
        if ch.kind.glued() {
            // The innermost outer loop around the chart origin bounds the
            // region glued to the unbounded one.
            let origin = [0.0, 0.0];
            let at = m.supports[ch.s].surf.frame().o;
            let mut best: Option<(f64, usize)> = None;
            for (ri, r) in regions.iter().enumerate() {
                let Some(o) = r.0 else { continue };
                if inside_loops(m, ch, &[&loops[o]], origin, at)?
                    && best.is_none_or(|b| areas[o] < b.0)
                {
                    best = Some((areas[o], ri));
                }
            }
            if let Some((_, ri)) = best {
                let (o, holes) = regions.remove(ri);
                unbounded.extend(o);
                unbounded.extend(holes);
            }
        }
        regions.push((None, unbounded));
    } else if !unbounded.is_empty() {
        regions.push((None, unbounded));
    }
    Ok(Traced { loops, regions })
}

/// Arrangement segments of every face: its boundary, and the segments in
/// its interior where the other operand's boundary meets it.
fn face_segments(m: &Model, loc: &Locs) -> Vec<BTreeSet<usize>> {
    let mut out: Vec<BTreeSet<usize>> = m
        .faces
        .iter()
        .map(|f| f.bnd_set.keys().copied().collect())
        .collect();
    let mut along: BTreeMap<usize, Vec<&Contact>> = BTreeMap::new();
    for ct in &m.contacts {
        if let Some(c) = ct.carrier {
            along.entry(c).or_default().push(ct);
        }
    }
    for (g, l) in loc.iter().enumerate() {
        for &(f, _) in l.iter().filter(|x| x.1 == Loc::Interior) {
            let face = &m.faces[f];
            // A tangential contact curve separates nothing: the material of
            // the face touching there is the same on both sides of it.
            // Another face may still cross along the same curve.
            let touches = |ff: usize| {
                along.get(&m.segs[g].carrier).is_some_and(|cts| {
                    cts.iter()
                        .any(|ct| ct.pairs.iter().any(|&p| p == (f, ff) || p == (ff, f)))
                })
            };
            let other = l.iter().any(|&(ff, k)| {
                let o = &m.faces[ff];
                o.op != face.op
                    && !(k == Loc::Interior && touches(ff))
                    && (o.support != face.support || k == Loc::Boundary)
            });
            if other {
                out[f].insert(g);
            }
        }
    }
    out
}

/// Build the cells of every operand face.
pub fn arrange_faces(m: &Model, loc: &Locs) -> Result<Vec<Cell>, BooleanError> {
    let mut cells = Vec::new();
    for (f, segs) in face_segments(m, loc).into_iter().enumerate() {
        let s = m.faces[f].support;
        let seg_list: Vec<usize> = segs.iter().copied().collect();
        let ch = pick_chart(m, s, &seg_list)?;
        let hes: BTreeSet<He> = segs.iter().flat_map(|&g| [(g, true), (g, false)]).collect();
        let tr = trace_regions(m, &ch, &hes)?;
        for (outer, holes) in &tr.regions {
            if outer.is_none() && !ch.closed() {
                continue;
            }
            let mut lps: Vec<Vec<He>> = outer.iter().map(|&o| tr.loops[o].clone()).collect();
            lps.extend(holes.iter().map(|&h| tr.loops[h].clone()));
            let outside = lps
                .iter()
                .flatten()
                .any(|&(g, d)| m.faces[f].bnd_set.get(&g).is_some_and(|&fd| fd != d));
            if outside {
                continue;
            }
            if lps.is_empty() && !m.faces[f].bnd.is_empty() {
                // A loop-free region of a bounded face lies outside it.
                continue;
            }
            cells.push(Cell {
                face: f,
                loops: lps,
                chart: ch,
                flip: outer.is_none(),
            });
        }
    }
    Ok(cells)
}

/// Distance from `p` to a tangential contact: its point, or the whole of its
/// curve.
fn contact_dist(m: &Model, ct: &Contact, p: Vec3) -> f64 {
    match ct.carrier {
        None => (p - ct.at).norm(),
        Some(c) => m.carriers[c].curv.dist_full(p).lo(),
    }
}

/// Sample of a loop-free cell (a whole closed face): the candidate point of
/// the support farthest from every tangential contact of the face, so the
/// classification sample stays clear of surfaces that only touch it.
fn loop_free_sample(m: &Model, f: usize, ch: &Chart) -> Vec3 {
    let near: Vec<&Contact> = m
        .contacts
        .iter()
        .filter(|c| c.pairs.iter().any(|&(a, b)| a == f || b == f))
        .collect();
    let cands = ch.kind.sample_candidates();
    let mut best = (f64::NEG_INFINITY, ch.kind.any_point());
    for p in cands {
        let d = near
            .iter()
            .map(|c| contact_dist(m, c, p))
            .fold(f64::INFINITY, f64::min);
        if d > best.0 {
            best = (d, p);
        }
    }
    best.1
}

/// Whether chart point `q` lies in the region bounded by `lps` (parity,
/// inverted for regions holding the chart's unbounded part).
pub fn inside_region(
    m: &Model,
    ch: &Chart,
    lps: &[Vec<He>],
    flip: bool,
    q: P2,
    at: Vec3,
) -> Result<bool, BooleanError> {
    let refs: Vec<&[He]> = lps.iter().map(|l| l.as_slice()).collect();
    Ok(inside_loops(m, ch, &refs, q, at)? != flip)
}

/// A point inside the region bounded by `lps` with certified clearance from
/// every arrangement curve.
pub fn sample_point(
    m: &Model,
    ch: &Chart,
    lps: &[Vec<He>],
    flip: bool,
    curves: &[(usize, CCurve)],
) -> Result<Vec3, BooleanError> {
    let mut cand: Vec<(f64, He)> = Vec::new();
    for &h in lps.iter().flatten() {
        let cc = ccurve(m, ch, h.0)?;
        cand.push((chart_len(&cc), h));
    }
    cand.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    // Samples keep away from tangential contacts on the support, where
    // the other operand's surface approaches only quadratically.
    let contacts: Vec<&Contact> = m
        .contacts
        .iter()
        .filter(|c| {
            c.pairs
                .iter()
                .any(|&(a, b)| m.faces[a].support == ch.s || m.faces[b].support == ch.s)
        })
        .collect();
    let clearance = 1e-3 * m.ext.len;
    let mut last = m.seg_mid(lps[0][0].0);
    // From the middle of every curve; where that fails, from other points of
    // the general ones, whose middle may be the tip of a crescent.
    let middles = cand.iter().take(24).map(|c| (c.1, 0.5));
    let others = [0.25, 0.75, 0.125, 0.375, 0.625, 0.875]
        .into_iter()
        .flat_map(|at| cand.iter().take(24).map(move |c| (c.1, at)));
    for ((g, fwd), at) in middles.chain(others) {
        let cc = ccurve(m, ch, g)?;
        if at != 0.5 && !matches!(cc, CCurve::Gen { .. }) {
            continue;
        }
        let sg = &m.segs[g];
        let mid = m.carriers[sg.carrier]
            .curv
            .eval(super::chart_gen::share(sg.t0, sg.t1, at));
        let m0 = ch.pt(m, mid, Some(m.segs[g].carrier));
        let t = tangent(&cc, at, fwd);
        let n = [-t[1], t[0]];
        let tmin = 1e-9 * (1.0 + m0[0].abs().max(m0[1].abs()));
        let mut best = f64::INFINITY;
        for (gg, c) in curves {
            if *gg == g && matches!(c, CCurve::Seg { .. }) {
                continue;
            }
            if let Some(th) = ray_hit(c, m0, n, tmin, (*gg == g).then_some(at)) {
                best = best.min(th);
            }
        }
        if !best.is_finite() {
            if !ch.closed() {
                continue;
            }
            // Towards the unbounded part of a closed chart.
            best = 2.0 * ch.kind.scale();
        }
        for frac in [0.5, 0.25, 0.1] {
            let q = [m0[0] + n[0] * best * frac, m0[1] + n[1] * best * frac];
            let p = ch.unpt(q);
            last = p;
            let clear = curves.iter().all(|(gg, _)| {
                let sg = &m.segs[*gg];
                m.carriers[sg.carrier]
                    .curv
                    .dist_span(p, sg.t0, sg.t1, sg.ring)
                    .lo()
                    >= SLIVER_FLOOR
            });
            if !clear {
                continue;
            }
            if contacts.iter().any(|c| contact_dist(m, c, p) < clearance) {
                continue;
            }
            let qp = ch.pt(m, p, None);
            if inside_region(m, ch, lps, flip, qp, p).unwrap_or(false) {
                return Ok(p);
            }
        }
    }
    Err(BooleanError::DegenerateSliver {
        at: last.to_array(),
    })
}
