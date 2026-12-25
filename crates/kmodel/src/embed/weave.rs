//! Common points of two spline faces, and of one with itself.
//!
//! Pairs of cells ([`super::sheet`]) are split until nothing is left. A pair
//! is dropped when one of the cells is outside its face, when some direction
//! keeps the two farther apart than the guard band, or when both lie in a
//! zone about what the faces share ([`super::seal`]). Each cell is taken as
//! a parallelogram and the distance its points keep from it, so cells of
//! size `√d` tell surfaces at the distance `d` apart.
//!
//! From the middles of a pair that is left a common point is sought by
//! Newton steps. One certified inside both faces is a violation when the
//! faces pass each other there by more than the guard band. The faces are
//! taken with their boundaries, so no edge has to be looked at by itself.
//!
//! *One face.* Two cells of one surface have no common point when the
//! surface is one to one over the rectangle that holds both: with `U`, `V`
//! the boxes of its derivatives there, `S(p) − S(q)` is a combination of a
//! vector of `U` and one of `V`, which vanishes only for `p = q` when no two
//! of them are parallel. Around a pole
//! [`fans_out`](crate::freeform::embed_pole::fans_out) takes the place of
//! this.

use kgeom::vec::Vec3;

use super::scene::Scene;
use super::seal::Seals;
use super::sheet::{Cell, Flat, Place, Sheet, moved};
use super::{Unsure, ViolationKind};
use crate::boolean::locate::Loc;
use crate::freeform::embed_pole::fans_out;
use crate::freeform::ring::{cross, dot, point};
use crate::numeric::{EPS_OFF, EPS_ON, Mag, same_point};
use crate::ssi::num::Iv;

/// Most pairs of cells examined for two faces.
const MAX_PAIRS: usize = 2_000_000;
/// Newton steps toward a common point.
const STEPS: usize = 10;

type Meeting = Option<(ViolationKind, Vec3)>;

/// Whether some direction keeps two cells farther than `EPS_OFF` apart.
fn apart(a: &Cell, b: &Cell, noise: f64) -> bool {
    let pad = EPS_OFF + noise;
    if (0..3).any(|k| a.bx[k].lo() - b.bx[k].hi() > pad || b.bx[k].lo() - a.bx[k].hi() > pad) {
        return true;
    }
    let (Some(p), Some(q)) = (&a.flat, &b.flat) else {
        return false;
    };
    let w = q.c - p.c;
    let slack = p.sag + q.sag + pad;
    let clear = |n: Vec3| {
        let size = n.norm();
        let spread = |f: &Flat| f.ax[0].dot(n).abs() + f.ax[1].dot(n).abs();
        size > 0.0 && w.dot(n).abs() - spread(p) - spread(q) > slack * size * (1.0 + 1e-9)
    };
    let (n, m) = (p.ax[0].cross(p.ax[1]), q.ax[0].cross(q.ax[1]));
    clear(w)
        || clear(n)
        || clear(m)
        || p.ax.iter().any(|&x| clear(n.cross(x)))
        || q.ax.iter().any(|&x| clear(m.cross(x)))
        || p.ax
            .iter()
            .any(|&x| q.ax.iter().any(|&y| clear(x.cross(y))))
}

/// A place on both surfaces.
#[derive(Clone, Copy)]
struct Common {
    uv: [[f64; 2]; 2],
    p: Vec3,
}

/// A common point of two surfaces near the middles of two cells.
fn common(sheets: [&Sheet; 2], cells: [&Cell; 2]) -> Option<Common> {
    let mut uv = cells.map(|c| c.rect.map(Iv::mid));
    let reach = cells[0].reach.max(cells[1].reach);
    let noise = sheets[0].noise.max(sheets[1].noise);
    let from = sheets[0].eval(uv[0]);
    for _ in 0..STEPS {
        let d = [0, 1].map(|x| sheets[x].surface.eval_derivs(uv[x], 1));
        let r = d[0].p - d[1].p;
        if r.norm() <= 1e-3 * EPS_ON + noise {
            return Some(Common {
                uv: [0, 1].map(|x| sheets[x].surface.wrapped(uv[x])),
                p: (d[0].p + d[1].p) * 0.5,
            });
        }
        if (d[0].p - from).norm() > 6.0 * reach {
            return None;
        }
        // The least change of both points, in lengths, that joins them.
        let unit = |v: Vec3| v.normalized().unwrap_or_default();
        let axes = [d[0].du, d[0].dv, d[1].du, d[1].dv];
        let e = axes.map(unit);
        let row = |i: usize| {
            e.iter()
                .fold(Vec3::default(), |s, v| s + *v * v.to_array()[i])
        };
        let (x, y, z) = (row(0), row(1), row(2));
        let det = x.dot(y.cross(z));
        if det.abs() < 1e-12 {
            return None;
        }
        let k = Vec3::new(
            y.cross(z).dot(r) / det,
            z.cross(x).dot(r) / det,
            x.cross(y).dot(r) / det,
        );
        let step = |i: usize| {
            let s = axes[i].norm();
            if s > 0.0 { e[i].dot(k) / s } else { 0.0 }
        };
        uv[0] = [uv[0][0] - step(0), uv[0][1] - step(1)];
        uv[1] = [uv[1][0] + step(2), uv[1][1] + step(3)];
        for x in 0..2 {
            let domain = sheets[x].surface.domain();
            for c in 0..2 {
                if !uv[x][c].is_finite() {
                    return None;
                }
                if sheets[x].period(c) == 0.0 {
                    uv[x][c] = uv[x][c].clamp(domain[c].0, domain[c].1);
                }
            }
        }
    }
    None
}

/// The point of a surface nearest to `p`, from parameters near it.
fn foot(sheet: &Sheet, p: Vec3, mut uv: [f64; 2]) -> Option<[f64; 2]> {
    let domain = sheet.surface.domain();
    for _ in 0..STEPS {
        let d = sheet.surface.eval_derivs(uv, 1);
        let r = p - d.p;
        let (a, b, c) = (d.du.dot(d.du), d.du.dot(d.dv), d.dv.dot(d.dv));
        let det = a * c - b * b;
        if det <= 1e-14 * a * c {
            return None;
        }
        let (g, h) = (r.dot(d.du), r.dot(d.dv));
        let step = [(g * c - h * b) / det, (h * a - g * b) / det];
        for k in 0..2 {
            uv[k] += step[k];
            if sheet.period(k) == 0.0 {
                uv[k] = uv[k].clamp(domain[k].0, domain[k].1);
            }
        }
        if (d.du * step[0] + d.dv * step[1]).norm() <= 1e-3 * EPS_ON {
            return Some(uv);
        }
    }
    None
}

/// Whether the faces certainly pass each other at a common point: walking on
/// the first across the second, one gets farther than the guard band to both
/// of its sides, over points of both faces.
fn crosses(scene: &Scene<'_>, sheets: [&Sheet; 2], at: &Common) -> bool {
    let normals = [0, 1].map(|x| sheets[x].normal(at.uv[x]));
    let [Some(n), Some(m)] = normals else {
        return false;
    };
    let up = m - n * m.dot(n);
    let sine = up.norm();
    let Some(up) = up.normalized() else {
        return false;
    };
    let d = sheets[0].surface.eval_derivs(at.uv[0], 1);
    let (a, b, c) = (d.du.dot(d.du), d.du.dot(d.dv), d.dv.dot(d.dv));
    let det = a * c - b * b;
    if det <= 1e-14 * a * c {
        return false;
    }
    let (g, h) = (up.dot(d.du), up.dot(d.dv));
    let nu = [(g * c - h * b) / det, (h * a - g * b) / det];
    let mut step = 2.0 * EPS_OFF / sine.max(1e-6);
    let mut seen = [false; 2];
    for _ in 0..16 {
        for (k, way) in [1.0, -1.0].into_iter().enumerate() {
            if seen[k] {
                continue;
            }
            let uv = [0, 1].map(|c| at.uv[0][c] + way * step * nu[c]);
            let domain = sheets[0].surface.domain();
            let out = |c: usize| {
                sheets[0].period(c) == 0.0 && !(domain[c].0..=domain[c].1).contains(&uv[c])
            };
            if out(0) || out(1) {
                continue;
            }
            let uv = sheets[0].surface.wrapped(uv);
            let p = sheets[0].eval(uv);
            let Some(other) = foot(sheets[1], p, at.uv[1]) else {
                continue;
            };
            let q = sheets[1].eval(other);
            let Some(m) = sheets[1].normal(other) else {
                continue;
            };
            let gap = (p - q).dot(m);
            let level = ((p - q) - m * gap).norm() <= EPS_ON;
            let inside = |x: usize, uv: [f64; 2], p: Vec3| {
                !matches!(sheets[x].locate(scene, uv, p), Ok(Loc::Outside) | Err(_))
            };
            seen[k] = level
                && gap * way > EPS_OFF
                && inside(0, uv, p)
                && inside(1, sheets[1].surface.wrapped(other), q);
        }
        if seen == [true; 2] {
            return true;
        }
        step *= 2.0;
    }
    false
}

/// Whether the faces run on together from a common point.
fn overlap(scene: &Scene<'_>, sheets: [&Sheet; 2], at: &Common) -> bool {
    let d = sheets[0].surface.eval_derivs(at.uv[0], 1);
    let size = 1e-3 * sheets[0].at(0).reach.min(sheets[1].at(0).reach);
    [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)]
        .into_iter()
        .filter(|(a, b)| {
            let uv = [
                at.uv[0][0] + a * size / d.du.norm(),
                at.uv[0][1] + b * size / d.dv.norm(),
            ];
            let uv = sheets[0].surface.wrapped(uv);
            let p = sheets[0].eval(uv);
            let Some(other) = foot(sheets[1], p, at.uv[1]) else {
                return false;
            };
            let other = sheets[1].surface.wrapped(other);
            (sheets[1].eval(other) - p).norm() <= EPS_ON
                && matches!(sheets[0].locate(scene, uv, p), Ok(Loc::Interior))
                && matches!(sheets[1].locate(scene, other, p), Ok(Loc::Interior))
        })
        .count()
        >= 3
}

/// What a common point found means; `None` when it is outside a face or a
/// place the faces share.
fn judge(
    scene: &Scene<'_>,
    sheets: [&Sheet; 2],
    at: &Common,
    last: bool,
) -> Result<Meeting, Unsure> {
    let locs = [0, 1].map(|x| sheets[x].locate(scene, at.uv[x], at.p));
    if locs.iter().any(|l| matches!(l, Ok(Loc::Outside))) {
        return Ok(None);
    }
    let [a, b] = locs;
    let (a, b) = match (a, b) {
        (Ok(a), Ok(b)) => (a, b),
        (Err(u), _) | (_, Err(u)) => return if last { Err(u) } else { Ok(None) },
    };
    let [f, g] = [0, 1].map(|x| sheets[x].face);
    if f != g {
        let near = |e: usize| scene.edges[e].near(at.p) != Mag::Off;
        let met = |v: usize| same_point(scene.points[v], at.p) != Mag::Off;
        if scene.shared_edges(f, g).into_iter().any(near)
            || scene.shared_vertices(f, g).into_iter().any(met)
        {
            return Ok(None);
        }
    }
    if crosses(scene, sheets, at) || crosses(scene, [sheets[1], sheets[0]], &swapped(at)) {
        return Ok(Some((ViolationKind::FacesMeet, at.p)));
    }
    if (a, b) == (Loc::Interior, Loc::Interior) {
        if overlap(scene, sheets, at) {
            return Ok(Some((ViolationKind::FacesOverlap, at.p)));
        }
        return if last {
            Ok(Some((ViolationKind::FacesTouch, at.p)))
        } else {
            Ok(None)
        };
    }
    if last {
        let kind = if a == Loc::Interior || b == Loc::Interior {
            ViolationKind::EdgeMeetsFace
        } else {
            ViolationKind::EdgeMeetsBoundary
        };
        return Ok(Some((kind, at.p)));
    }
    Ok(None)
}

fn swapped(at: &Common) -> Common {
    Common {
        uv: [at.uv[1], at.uv[0]],
        p: at.p,
    }
}

/// A pair of cells too small to split: the surfaces are within the guard
/// band of each other there.
fn settle(scene: &Scene<'_>, sheets: [&Sheet; 2], cells: [&Cell; 2]) -> Result<Meeting, Unsure> {
    let uv = cells.map(|c| c.rect.map(Iv::mid));
    let p = [0, 1].map(|x| sheets[x].eval(uv[x]));
    let near = Unsure::at("faces near each other", p[0]);
    let other = foot(sheets[1], p[0], uv[1]).ok_or(near)?;
    let other = sheets[1].surface.wrapped(other);
    if (sheets[1].eval(other) - p[0]).norm() + sheets[0].noise > EPS_ON {
        return Err(near);
    }
    let at = Common {
        uv: [uv[0], other],
        p: p[0],
    };
    judge(scene, sheets, &at, true)?.map_or(Err(near), |hit| Ok(Some(hit)))
}

/// Whether two cells are small and flat enough to look for a crossing.
fn ripe(a: &Cell, b: &Cell) -> bool {
    let calm = |c: &Cell| c.flat.is_some_and(|f| f.sag <= 0.1 * c.reach);
    calm(a) && calm(b)
}

/// Common points of two different faces, their boundaries included, away
/// from what they share.
pub(super) fn decide(scene: &Scene<'_>, (f, g): (usize, usize)) -> Result<Meeting, Unsure> {
    let sheets = [scene.sheet(f)?, scene.sheet(g)?];
    let noise = sheets[0].noise + sheets[1].noise;
    let root = [0, 1].map(|x| sheets[x].at(0));
    if apart(&root[0], &root[1], noise) {
        return Ok(None);
    }
    let seals = Seals::new(scene, sheets);
    let mut stack = vec![[0_usize; 2]];
    let mut count = 0;
    let mut open = None;
    while let Some(pair) = stack.pop() {
        count += 1;
        let [a, b] = [0, 1].map(|x| sheets[x].at(pair[x]));
        if apart(&a, &b, noise) {
            continue;
        }
        if count > MAX_PAIRS {
            let c = a.flat.map_or(Vec3::default(), |f| f.c);
            return Err(Unsure::at("distance between faces: too many cells", c));
        }
        if seals.hold(&a.rect, &b.rect)
            || sheets[0].place(pair[0])? == Place::Outside
            || sheets[1].place(pair[1])? == Place::Outside
        {
            continue;
        }
        if ripe(&a, &b)
            && let Some(at) = common(sheets, [&a, &b])
            && let Some(hit) = judge(scene, sheets, &at, false)?
        {
            return Ok(Some(hit));
        }
        if a.reach.max(b.reach) <= 0.25 * EPS_ON {
            match settle(scene, sheets, [&a, &b]) {
                Ok(None) => continue,
                Ok(hit) => return Ok(hit),
                // A crossing may still turn up near by.
                Err(u) => {
                    open = open.or(Some(u));
                    if count > 100_000 {
                        break;
                    }
                    continue;
                }
            }
        }
        let k = usize::from(b.reach > a.reach);
        for kid in sheets[k].split(pair[k])? {
            let mut next = pair;
            next[k] = kid;
            stack.push(next);
        }
    }
    open.map_or(Ok(None), Err)
}

/// Whether the surface is one to one over a rectangle, which may run past a
/// seam but not around.
fn single(sheet: &Sheet, rect: [Iv; 2]) -> bool {
    let around = |k: usize| sheet.period(k) > 0.0 && rect[k].width() > 0.6 * sheet.width[k];
    if around(0) || around(1) {
        return false;
    }
    let Some(d) = sheet.over(rect).map(|d| d.d) else {
        return false;
    };
    let n = cross(&d[0], &d[1]);
    let mid = Vec3::new(n[0].mid(), n[1].mid(), n[2].mid());
    mid.normalized()
        .is_some_and(|u| dot(&point(u), &n).lo() > 0.0)
}

/// The least rectangles that hold two others, each way around a seam.
fn hulls(sheet: &Sheet, a: &[Iv; 2], b: &[Iv; 2]) -> Vec<[Iv; 2]> {
    sheet
        .moves()
        .into_iter()
        .map(|m| [0, 1].map(|k| a[k].hull(moved(b[k], m[k]))))
        .collect()
}

/// Common points of a face with itself.
pub(super) fn alone(scene: &Scene<'_>, f: usize) -> Result<Meeting, Unsure> {
    let sheet = scene.sheet(f)?;
    let caps = caps(sheet);
    let mut stack = vec![[0_usize; 2]];
    let mut count = 0;
    while let Some(pair) = stack.pop() {
        count += 1;
        let [a, b] = pair.map(|x| sheet.at(x));
        let one = pair[0] == pair[1];
        if !one && apart(&a, &b, 2.0 * sheet.noise) {
            continue;
        }
        if sheet.place(pair[0])? == Place::Outside || sheet.place(pair[1])? == Place::Outside {
            continue;
        }
        if count > MAX_PAIRS {
            let c = a.flat.map_or(Vec3::default(), |f| f.c);
            return Err(Unsure::at("face against itself: too many cells", c));
        }
        let inside = |cap: &[Iv; 2]| {
            [&a, &b].iter().all(|c| {
                (0..2).all(|k| cap[k].lo() <= c.rect[k].lo() && c.rect[k].hi() <= cap[k].hi())
            })
        };
        if caps.iter().any(inside) {
            continue;
        }
        let whole = a.flat.is_some() && b.flat.is_some();
        if whole
            && hulls(sheet, &a.rect, &b.rect)
                .into_iter()
                .any(|r| single(sheet, r))
        {
            continue;
        }
        if !one
            && ripe(&a, &b)
            && let Some(at) = common([sheet; 2], [&a, &b])
        {
            let same = at.uv.map(|uv| uv.map(Iv::pt));
            let two = !hulls(sheet, &same[0], &same[1])
                .into_iter()
                .any(|r| (0..2).all(|k| r[k].width() <= 1e-9 * sheet.width[k]) || single(sheet, r));
            if two && let Some(hit) = judge(scene, [sheet; 2], &at, false)? {
                return Ok(Some(hit));
            }
        }
        if a.reach.max(b.reach) <= 0.25 * EPS_ON {
            return settle(scene, [sheet; 2], [&a, &b]);
        }
        if one {
            let [x, y] = sheet.split(pair[0])?;
            stack.extend([[x, x], [x, y], [y, y]]);
        } else {
            let k = usize::from(b.reach > a.reach);
            for kid in sheet.split(pair[k])? {
                let mut next = pair;
                next[k] = kid;
                stack.push(next);
            }
        }
    }
    Ok(None)
}

/// Rectangles about the poles over which the surface is certainly simple.
fn caps(sheet: &Sheet) -> Vec<[Iv; 2]> {
    let surface = &sheet.surface;
    let domain = surface.domain();
    let mut out = Vec::new();
    for axis in 0..2 {
        for (end, pole) in surface.poles(axis).iter().enumerate() {
            if pole.is_none() {
                continue;
            }
            let high = end == 1;
            let mut uv = domain.map(|d| d.0);
            uv[axis] = [domain[axis].0, domain[axis].1][end];
            let Some(n) = sheet.normal(uv) else { continue };
            let cuts = &surface.cuts()[axis];
            let strip = if high {
                cuts[cuts.len() - 1] - cuts[cuts.len() - 2]
            } else {
                cuts[1] - cuts[0]
            };
            let depth = (0..20)
                .map(|k| strip * 0.5_f64.powi(k))
                .find(|&d| fans_out(surface, (axis, high), n, d));
            if let Some(depth) = depth {
                let mut rect = domain.map(|(lo, hi)| Iv::new(lo, hi));
                rect[axis] = if high {
                    Iv::new(uv[axis] - depth, uv[axis])
                } else {
                    Iv::new(uv[axis], uv[axis] + depth)
                };
                out.push(rect);
            }
        }
    }
    out
}
