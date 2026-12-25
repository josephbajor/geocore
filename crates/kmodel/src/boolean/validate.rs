//! Structural and geometric validation of the [`crate::brep`] conventions.
//!
//! Used on both operands (violations are `InvalidOperand`) and on every
//! result before it is returned (violations are `InternalInconsistency`).

use crate::brep::{Brep, BrepCurve, BrepSurface, EdgeSpan};
use crate::geom::Surface;
use crate::geom_track::{Path, Track};
use crate::measure;
use crate::ssi::Domain;
use kcore::tolerance::SIZE_BOX_HALF;
use ktopo::entity::Sense;

/// Tolerance for vertices on carriers and carriers on surfaces when
/// checking the conventions (structural sanity, not a modeling decision).
pub const CONVENTION_TOL: f64 = 1e-6;

/// A violated rule and the index of the offending entity.
pub type Violation = (&'static str, usize);

fn finite3(p: kgeom::vec::Vec3) -> bool {
    p.x.is_finite() && p.y.is_finite() && p.z.is_finite()
}

/// Check every convention of [`crate::brep`] on `b`.
pub fn validate(b: &Brep) -> Result<(), Violation> {
    let surfs = b
        .surfaces
        .iter()
        .enumerate()
        .map(|(i, s)| match s {
            BrepSurface::Spline(_) => Err(("face on a spline surface", i)),
            _ => Surface::of(s).ok_or(("non-finite surface", i)),
        })
        .collect::<Result<Vec<_>, _>>()?;
    let ext = super::supports::extent(&[b]);
    let curves = b
        .curves
        .iter()
        .enumerate()
        .map(|(i, c)| match c {
            BrepCurve::Spline(_) => Err(("edge on a spline curve", i)),
            _ => Track::of(c, &ext).ok_or(("unusable curve", i)),
        })
        .collect::<Result<Vec<_>, _>>()?;
    for (i, v) in b.vertices.iter().enumerate() {
        if !finite3(v.point) {
            return Err(("non-finite vertex", i));
        }
        if v.point.to_array().iter().any(|c| c.abs() > SIZE_BOX_HALF) {
            return Err(("vertex outside the size box", i));
        }
    }
    check_edges(b, &curves)?;
    let uses = check_faces(b, &surfs, &curves)?;
    for (e, u) in uses.iter().enumerate() {
        if u.len() != 2 || u[0].1 == u[1].1 {
            return Err(("edge not used exactly twice with opposite senses", e));
        }
    }
    check_solids(b, &uses)?;
    for (si, solid) in b.solids.iter().enumerate() {
        let shells =
            core::iter::once((&solid.outer, true)).chain(solid.cavities.iter().map(|c| (c, false)));
        for (shell, outer) in shells {
            // Shells whose faces the closed-form measure does not cover yet
            // are oriented by the producer; measurable ones are checked.
            let Ok(v) = measure::shell_volume(b, &shell.faces) else {
                continue;
            };
            if !v.is_finite() || (outer && v <= 0.0) || (!outer && v >= 0.0) {
                return Err(("shell orientation inconsistent with its role", si));
            }
        }
    }
    Ok(())
}

fn check_edges(b: &Brep, curves: &[Track]) -> Result<(), Violation> {
    for (i, e) in b.edges.iter().enumerate() {
        let c = curves
            .get(e.curve.0)
            .ok_or(("edge curve index out of range", i))?;
        match e.span {
            EdgeSpan::Ring => {
                if !c.closed() {
                    return Err(("ring edge on a non-closed curve", i));
                }
            }
            EdgeSpan::Bounded { range, vertices } => {
                let (t0, t1) = range;
                if !t0.is_finite() || !t1.is_finite() || t0 >= t1 {
                    return Err(("edge range not increasing", i));
                }
                if c.period().is_some_and(|p| t1 - t0 >= p) {
                    return Err(("arc not shorter than a full turn", i));
                }
                if let BrepCurve::Intersection(s) = &b.curves[e.curve.0]
                    && let Domain::Open { lo, hi } = s.domain()
                    && !(lo < t0 && t1 < hi)
                {
                    return Err(("edge range outside its curve's domain", i));
                }
                if vertices[0] == vertices[1] {
                    return Err(("bounded edge with equal end vertices", i));
                }
                for (k, t) in [t0, t1].into_iter().enumerate() {
                    let v = b
                        .vertices
                        .get(vertices[k].0)
                        .ok_or(("edge vertex index out of range", i))?;
                    if (c.eval(t) - v.point).norm() > CONVENTION_TOL {
                        return Err(("edge vertex off its carrier", i));
                    }
                }
            }
        }
    }
    Ok(())
}

type Uses = Vec<Vec<(usize, bool)>>;

fn edge_ends(b: &Brep, e: usize, fwd: bool) -> Option<(usize, usize)> {
    match b.edges[e].span {
        EdgeSpan::Ring => None,
        EdgeSpan::Bounded { vertices, .. } => {
            let (s, t) = (vertices[0].0, vertices[1].0);
            Some(if fwd { (s, t) } else { (t, s) })
        }
    }
}

fn check_faces(b: &Brep, surfs: &[Surface], curves: &[Track]) -> Result<Uses, Violation> {
    let mut uses: Uses = vec![Vec::new(); b.edges.len()];
    for (fi, f) in b.faces.iter().enumerate() {
        let s = surfs
            .get(f.surface.0)
            .ok_or(("face surface index out of range", fi))?;
        if f.loops.is_empty() && !s.is_closed() {
            return Err(("face without loops", fi));
        }
        let mut seen = std::collections::BTreeSet::new();
        for lp in &f.loops {
            if lp.uses.is_empty() {
                return Err(("empty loop", fi));
            }
            for u in &lp.uses {
                let e = u.edge.0;
                if e >= b.edges.len() {
                    return Err(("edge use index out of range", fi));
                }
                if !seen.insert(e) {
                    return Err(("edge used twice by one face", fi));
                }
                uses[e].push((fi, u.sense == Sense::Forward));
                let c = &curves[b.edges[e].curve.0];
                let (t0, t1) = match b.edges[e].span {
                    EdgeSpan::Ring => (0.0, c.period().unwrap_or(0.0)),
                    EdgeSpan::Bounded { range, .. } => range,
                };
                for t in [t0, 0.5 * (t0 + t1), t1] {
                    let d = s.signed_dist(c.eval(t));
                    if d.lo() > CONVENTION_TOL || d.hi() < -CONVENTION_TOL {
                        return Err(("edge carrier off its face surface", fi));
                    }
                }
            }
            let n = lp.uses.len();
            for k in 0..n {
                let a = lp.uses[k];
                let bb = lp.uses[(k + 1) % n];
                let ea = edge_ends(b, a.edge.0, a.sense == Sense::Forward);
                let eb = edge_ends(b, bb.edge.0, bb.sense == Sense::Forward);
                match (ea, eb) {
                    (None, _) | (_, None) => {
                        if n != 1 {
                            return Err(("ring edge sharing a loop", fi));
                        }
                    }
                    (Some((_, end)), Some((start, _))) => {
                        if end != start {
                            return Err(("open loop", fi));
                        }
                    }
                }
            }
        }
    }
    Ok(uses)
}

#[allow(clippy::needless_range_loop)]
fn check_solids(b: &Brep, uses: &Uses) -> Result<(), Violation> {
    let mut shell_of = vec![usize::MAX; b.faces.len()];
    let mut shell_id = 0usize;
    for solid in &b.solids {
        for shell in core::iter::once(&solid.outer).chain(solid.cavities.iter()) {
            if shell.faces.is_empty() {
                return Err(("empty shell", shell_id));
            }
            for f in &shell.faces {
                let slot = shell_of
                    .get_mut(f.0)
                    .ok_or(("shell face index out of range", shell_id))?;
                if *slot != usize::MAX {
                    return Err(("face in more than one shell", f.0));
                }
                *slot = shell_id;
            }
            shell_id += 1;
        }
    }
    if let Some(f) = shell_of.iter().position(|&s| s == usize::MAX) {
        return Err(("face in no shell", f));
    }
    // Both uses of an edge belong to the same shell, and each shell is
    // edge-connected.
    let mut parent: Vec<usize> = (0..b.faces.len()).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    for (e, u) in uses.iter().enumerate() {
        let (f0, f1) = (u[0].0, u[1].0);
        if shell_of[f0] != shell_of[f1] {
            return Err(("edge shared by two shells", e));
        }
        let (r0, r1) = (find(&mut parent, f0), find(&mut parent, f1));
        if r0 != r1 {
            parent[r0.max(r1)] = r0.min(r1);
        }
    }
    let mut root_of_shell = vec![usize::MAX; shell_id];
    for f in 0..b.faces.len() {
        let r = find(&mut parent, f);
        let s = shell_of[f];
        if root_of_shell[s] == usize::MAX {
            root_of_shell[s] = r;
        } else if root_of_shell[s] != r {
            return Err(("shell not edge-connected", s));
        }
    }
    Ok(())
}
