//! Stage 4: per-face arrangements, loop tracing, and cells.
//!
//! The arrangement of a face is its boundary segments plus the segments in
//! its interior that lie on the other operand's boundary. Loops are traced
//! with a rotation system (departure directions sorted counter-clockwise
//! about the support normal, exact tangent ties broken by signed curvature)
//! using the "next edge clockwise from the twin" rule, which keeps the cell
//! on the left. Positive-area loops are outer boundaries; each negative loop
//! is a hole of the innermost outer loop containing it. Every cell gets a
//! sample point with certified clearance from all arrangement edges.

use super::chart::{
    CCurve, P2, area_term, ccurve, chart_len, crossings, dart, mid_tangent, pchart, ray_hit,
    unchart,
};
use super::locate::{Loc, Locs};
use super::model::{He, Model};
use super::{BooleanError, ambiguous, internal};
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
    /// Sample point with certified clearance.
    pub sample: Vec3,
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

fn sort_ring(m: &Model, mut ds: Vec<(f64, f64, He)>, at: Vec3) -> Result<Vec<He>, BooleanError> {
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
    let mut rel: Vec<(f64, f64, He)> = (0..n)
        .map(|k| {
            let d = ds[(start + k) % n];
            let mut a = d.0 - base;
            if a < 0.0 {
                a += tau;
            }
            (a, d.1, d.2)
        })
        .collect();
    // Cluster tangent ties; order inside a cluster by curvature.
    let mut out = Vec::with_capacity(n);
    let mut i = 0;
    let _ = m;
    while i < n {
        let mut j = i + 1;
        while j < n && rel[j].0 - rel[j - 1].0 < ANGLE_TIE {
            j += 1;
        }
        if j < n && rel[j].0 - rel[j - 1].0 <= ANGLE_DISTINCT {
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

/// Trace the loops of a set of half-edges on support `s`.
pub fn trace(m: &Model, s: usize, hes: &BTreeSet<He>) -> Result<Vec<Vec<He>>, BooleanError> {
    let mut loops = Vec::new();
    let mut darts: BTreeMap<usize, Vec<(f64, f64, He)>> = BTreeMap::new();
    let segs: BTreeSet<usize> = hes.iter().map(|h| h.0).collect();
    for &g in &segs {
        if m.segs[g].ring {
            continue;
        }
        let cc = ccurve(m, s, g)?;
        let (a0, k0) = dart(&cc, true);
        let (a1, k1) = dart(&cc, false);
        darts
            .entry(m.segs[g].v[0])
            .or_default()
            .push((a0, k0, (g, true)));
        darts
            .entry(m.segs[g].v[1])
            .or_default()
            .push((a1, k1, (g, false)));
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
pub fn loop_area(m: &Model, s: usize, lp: &[He]) -> Result<f64, BooleanError> {
    let mut a = 0.0;
    for &(g, fwd) in lp {
        a += area_term(&ccurve(m, s, g)?, fwd);
    }
    Ok(a)
}

/// Parity of a chart point against a set of loops.
pub fn inside_loops(
    m: &Model,
    s: usize,
    loops: &[&[He]],
    q: P2,
    at: Vec3,
) -> Result<bool, BooleanError> {
    let mut n = 0;
    for lp in loops {
        for &(g, _) in lp.iter() {
            n += crossings(&ccurve(m, s, g)?, q)
                .map_err(|_| ambiguous("loop containment side", at))?;
        }
    }
    Ok(n % 2 == 1)
}

/// Trace and group a half-edge set into regions.
pub fn trace_regions(m: &Model, s: usize, hes: &BTreeSet<He>) -> Result<Traced, BooleanError> {
    let loops = trace(m, s, hes)?;
    let mut areas = Vec::with_capacity(loops.len());
    for lp in &loops {
        let a = loop_area(m, s, lp)?;
        if a.abs() <= 1e-14 || !a.is_finite() {
            return Err(BooleanError::DegenerateSliver {
                at: m.seg_mid(lp[0].0).to_array(),
            });
        }
        areas.push(a);
    }
    let outers: Vec<usize> = (0..loops.len()).filter(|&i| areas[i] > 0.0).collect();
    let mut regions: Vec<(Option<usize>, Vec<usize>)> =
        outers.iter().map(|&o| (Some(o), Vec::new())).collect();
    let mut unbounded = Vec::new();
    for h in 0..loops.len() {
        if areas[h] > 0.0 {
            continue;
        }
        let mut best: Option<(f64, usize)> = None;
        for (ri, &o) in outers.iter().enumerate() {
            let oseg: BTreeSet<usize> = loops[o].iter().map(|x| x.0).collect();
            let Some(&(g, _)) = loops[h].iter().find(|x| !oseg.contains(&x.0)) else {
                continue;
            };
            let mid = m.seg_mid(g);
            let q = pchart(m, s, mid, Some(m.segs[g].carrier));
            if inside_loops(m, s, &[&loops[o]], q, mid)? && best.is_none_or(|b| areas[o] < b.0) {
                best = Some((areas[o], ri));
            }
        }
        match best {
            Some((_, ri)) => regions[ri].1.push(h),
            None => unbounded.push(h),
        }
    }
    if !unbounded.is_empty() {
        regions.push((None, unbounded));
    }
    Ok(Traced { loops, regions })
}

/// Arrangement segments of face `f`.
fn face_segments(m: &Model, loc: &Locs, f: usize) -> BTreeSet<usize> {
    let face = &m.faces[f];
    let mut out: BTreeSet<usize> = face.bnd_set.keys().copied().collect();
    for &c in &m.supports[face.support].carriers {
        for &g in &m.carriers[c].segs {
            if out.contains(&g) {
                continue;
            }
            let l = &loc[g];
            if !l.iter().any(|&(ff, k)| ff == f && k == Loc::Interior) {
                continue;
            }
            let other = l.iter().any(|&(ff, k)| {
                let o = &m.faces[ff];
                o.op != face.op && (o.support != face.support || k == Loc::Boundary)
            });
            if other {
                out.insert(g);
            }
        }
    }
    out
}

/// Build the cells of every operand face.
pub fn arrange_faces(m: &Model, loc: &Locs) -> Result<Vec<Cell>, BooleanError> {
    let mut cells = Vec::new();
    for f in 0..m.faces.len() {
        let s = m.faces[f].support;
        let segs = face_segments(m, loc, f);
        let hes: BTreeSet<He> = segs.iter().flat_map(|&g| [(g, true), (g, false)]).collect();
        let tr = trace_regions(m, s, &hes)?;
        let curves: Vec<(usize, CCurve)> = segs
            .iter()
            .map(|&g| ccurve(m, s, g).map(|c| (g, c)))
            .collect::<Result<_, _>>()?;
        for (outer, holes) in &tr.regions {
            let Some(o) = outer else { continue };
            let mut lps: Vec<Vec<He>> = vec![tr.loops[*o].clone()];
            lps.extend(holes.iter().map(|&h| tr.loops[h].clone()));
            let outside = lps
                .iter()
                .flatten()
                .any(|&(g, d)| m.faces[f].bnd_set.get(&g).is_some_and(|&fd| fd != d));
            if outside {
                continue;
            }
            let sample = sample_point(m, s, &lps, &curves)?;
            cells.push(Cell {
                face: f,
                loops: lps,
                sample,
            });
        }
    }
    Ok(cells)
}

/// A point inside the region bounded by `lps` with certified clearance from
/// every arrangement curve.
pub fn sample_point(
    m: &Model,
    s: usize,
    lps: &[Vec<He>],
    curves: &[(usize, CCurve)],
) -> Result<Vec3, BooleanError> {
    let mut cand: Vec<(f64, He)> = Vec::new();
    for &h in lps.iter().flatten() {
        let cc = ccurve(m, s, h.0)?;
        cand.push((chart_len(&cc), h));
    }
    cand.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    let refs: Vec<&[He]> = lps.iter().map(|l| l.as_slice()).collect();
    let mut last = m.seg_mid(lps[0][0].0);
    for &(_, (g, fwd)) in cand.iter().take(24) {
        let cc = ccurve(m, s, g)?;
        let mid = m.seg_mid(g);
        let m0 = pchart(m, s, mid, Some(m.segs[g].carrier));
        let t = mid_tangent(&cc, fwd);
        let n = [-t[1], t[0]];
        let tmin = 1e-9 * (1.0 + m0[0].abs().max(m0[1].abs()));
        let mut best = f64::INFINITY;
        for (gg, c) in curves {
            if *gg == g && matches!(c, CCurve::Seg { .. }) {
                continue;
            }
            if let Some(th) = ray_hit(c, m0, n, tmin) {
                best = best.min(th);
            }
        }
        if !best.is_finite() {
            continue;
        }
        for frac in [0.5, 0.25] {
            let q = [m0[0] + n[0] * best * frac, m0[1] + n[1] * best * frac];
            let p = unchart(m, s, q);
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
            let qp = pchart(m, s, p, None);
            if inside_loops(m, s, &refs, qp, p).unwrap_or(false) {
                return Ok(p);
            }
        }
    }
    Err(BooleanError::DegenerateSliver {
        at: last.to_array(),
    })
}
