//! Stage 3: certified point location.
//!
//! * Point-in-face: a point is `Boundary` when its certified distance to a
//!   boundary segment is within `EPS_ON`, refused when any distance lands in
//!   the guard band, and otherwise `Interior`/`Outside` by ray-crossing
//!   parity in the region's chart (certified side decisions, half-open rule
//!   on canonical vertex ordinates). On a closed support a region may
//!   contain the chart's unbounded part; its parity is then inverted. A face
//!   without loops covers its whole closed support.
//! * Point-in-solid: ray casting in model space against every face, with
//!   certified hit classification; any grazing or boundary hit retries with
//!   the next direction of a fixed list.

use super::arrange::area_sign;
use super::chart::{Chart, Kind, pick_chart};
use super::cull::{Tree, line_in_box};
use super::model::{He, Model, in_box};
use super::parity::{Boundary, Rays, on_boundary};
use super::{BooleanError, ambiguous};
use crate::geom::{Curve, Surface};
use crate::geom_roots::curve_surface_roots;
use crate::numeric::{EPS_OFF, GRAZE_COSINE, Side, side};
use kgeom::vec::Vec3;

/// Location of a point relative to a face region.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Loc {
    /// Certified inside, away from the boundary.
    Interior,
    /// Certified on the boundary.
    Boundary,
    /// Certified outside, away from the boundary.
    Outside,
}

/// A face region on a support: boundary loops in support orientation.
#[derive(Debug, Clone, Copy)]
pub struct Region<'a> {
    /// Support.
    pub support: usize,
    /// Boundary half-edge loops.
    pub bnd: &'a [Vec<He>],
    /// Bounding box.
    pub bbox: (Vec3, Vec3),
    /// Chart in which the loops are located.
    pub chart: Chart,
    /// The region contains the chart's unbounded part.
    pub flip: bool,
    /// Index of the boundary, when one was built.
    pub index: Option<&'a Boundary>,
}

impl<'a> Region<'a> {
    /// A region with a chart suited to its boundary.
    pub fn new(
        m: &Model,
        support: usize,
        bnd: &'a [Vec<He>],
        bbox: (Vec3, Vec3),
    ) -> Result<Region<'a>, BooleanError> {
        let segs: Vec<usize> = bnd.iter().flatten().map(|h| h.0).collect();
        let chart = pick_chart(m, support, &segs)?;
        let flip = if !chart.closed() {
            false
        } else if bnd.is_empty() {
            true
        } else {
            let loops: Vec<&[He]> = bnd.iter().map(|l| l.as_slice()).collect();
            match area_sign(m, &chart, &loops)? {
                Some(positive) => !positive,
                None => {
                    return Err(ambiguous(
                        "region orientation on a closed support",
                        m.supports[support].surf.frame().o,
                    ));
                }
            }
        };
        Ok(Region {
            support,
            bnd,
            bbox,
            chart,
            flip,
            index: None,
        })
    }
}

/// Locate a model point (on or near the support) against a region.
pub fn point_in_region(
    m: &Model,
    r: &Region<'_>,
    p: Vec3,
    hint: Option<usize>,
) -> Result<Loc, BooleanError> {
    if !in_box(p, r.bbox, EPS_OFF) {
        return Ok(Loc::Outside);
    }
    let sp = &m.supports[r.support];
    if let Kind::Polar { cone, f, .. } = r.chart.kind {
        let h = match cone {
            None => f.local(p).z,
            Some(c) => c.f.local(p).z / c.ca,
        };
        if h > sp.hmax + EPS_OFF {
            return Ok(Loc::Outside);
        }
    }
    let on = match r.index {
        Some(b) => b.touches(m, p)?,
        None => on_boundary(m, r.bnd.iter().flatten().map(|h| h.0), p)?,
    };
    if on {
        return Ok(Loc::Boundary);
    }
    let q = r.chart.pt(m, p, hint);
    let odd = match r.index {
        Some(b) => b.odd(q),
        None => Rays::new(m, &r.chart, r.bnd.iter().flatten().map(|h| h.0))?.odd(q),
    }
    .map_err(|()| ambiguous("point-in-face crossing side", p))?;
    Ok(if odd != r.flip {
        Loc::Interior
    } else {
        Loc::Outside
    })
}

/// The boundary index of an operand face, built on first use.
fn boundary<'a>(m: &'a Model, f: usize, chart: &Chart) -> Result<&'a Boundary, BooleanError> {
    let face = &m.faces[f];
    if face.index.get().is_none() {
        let b = Boundary::new(m, chart, &face.bnd)?;
        return Ok(face.index.get_or_init(|| b));
    }
    face.index.get().ok_or(super::internal("boundary index"))
}

/// The located region of an operand face.
pub fn face_region(m: &Model, f: usize) -> Result<Region<'_>, BooleanError> {
    let face = &m.faces[f];
    match face.chart {
        Some(chart) => Ok(Region {
            index: Some(boundary(m, f, &chart)?),
            support: face.support,
            bnd: &face.bnd,
            bbox: face.bbox,
            chart,
            flip: face.flip,
        }),
        None => Region::new(m, face.support, &face.bnd, face.bbox),
    }
}

/// Locate a point against an operand face.
pub fn point_in_face(
    m: &Model,
    f: usize,
    p: Vec3,
    hint: Option<usize>,
) -> Result<Loc, BooleanError> {
    point_in_region(m, &face_region(m, f)?, p, hint)
}

/// Location table: for each segment, the faces (on supports containing its
/// carrier) whose closure contains it. Only segments that may lie on faces
/// of both operands are located; for the others the list is empty, because
/// location only decides where one operand's boundary runs on the other's
/// faces.
pub type Locs = Vec<Vec<(usize, Loc)>>;

/// Slack of the box culling here, far above the guard band.
const CULL: f64 = 10.0 * EPS_OFF;

/// Locate every elementary segment against every face on every support
/// containing its carrier.
pub fn locate_segments(m: &Model) -> Result<Locs, BooleanError> {
    let trees: Vec<Tree> = m
        .supports
        .iter()
        .map(|s| Tree::new(s.faces.iter().map(|&f| (f, m.faces[f].bbox)).collect()))
        .collect();
    let mut out: Locs = vec![Vec::new(); m.segs.len()];
    let mut near: Vec<usize> = Vec::new();
    for (g, slot) in out.iter_mut().enumerate() {
        let c = m.segs[g].carrier;
        let mid = m.seg_mid(g);
        near.clear();
        for &s in &m.carriers[c].supports {
            near.extend(trees[s].query(|b| in_box(mid, *b, CULL)));
        }
        let op = |f: &usize| m.faces[*f].op;
        if near
            .first()
            .is_none_or(|a| near.iter().all(|f| op(f) == op(a)))
        {
            continue;
        }
        for &f in &near {
            if m.faces[f].bnd_set.contains_key(&g) {
                slot.push((f, Loc::Boundary));
                continue;
            }
            match point_in_face(m, f, mid, Some(c))? {
                Loc::Interior => slot.push((f, Loc::Interior)),
                Loc::Outside => {}
                Loc::Boundary => {
                    return Err(ambiguous(
                        "segment touches a face boundary off its edges",
                        mid,
                    ));
                }
            }
        }
    }
    Ok(out)
}

/// Fixed, deterministic ray directions (irrational-looking components).
pub(crate) const RAYS: [[f64; 3]; 10] = [
    [0.267_261_241_9, 0.534_522_483_8, 0.801_783_725_7],
    [-0.618_033_988_7, 0.271_828_182_8, 0.737_208_6],
    [0.7, -0.316_227_766, 0.632_455_532],
    [-0.412_310_562_6, -0.577_350_269_2, 0.704_591_8],
    [0.141_421_356_2, 0.948_683_298, -0.282_842_712_5],
    [0.912_870_929_2, 0.182_574_185_8, -0.365_148_371_7],
    [-0.235_702_260_4, 0.471_404_520_8, -0.849_836_585_6],
    [0.534_522_483_8, -0.801_783_725_7, -0.267_261_241_9],
    [-0.866_025_403_8, -0.353_553_390_6, 0.353_553_390_6],
    [0.3, 0.4, -0.866_025_403_8],
];

/// Parameters where the ray `p + t·d` meets a support, `t` unrestricted;
/// `Err` when the meet cannot be certified (retry another direction).
/// Planes are handled by the caller.
pub(crate) fn ray_roots(surf: &Surface, p: Vec3, d: Vec3, near: bool) -> Result<Vec<f64>, ()> {
    let quad = |qa: f64, qb: f64, qc: f64| -> Result<Vec<f64>, ()> {
        if qa.abs() < 1e-10 {
            if near {
                return Err(());
            }
            return Ok(if qb.abs() > 1e-12 {
                vec![-qc / qb]
            } else {
                vec![]
            });
        }
        let disc = qb * qb - 4.0 * qa * qc;
        if disc < 0.0 {
            return Ok(vec![]);
        }
        let sq = disc.sqrt();
        Ok(vec![(-qb - sq) / (2.0 * qa), (-qb + sq) / (2.0 * qa)])
    };
    match *surf {
        Surface::Plane(_) => Ok(vec![]),
        Surface::Cyl(f, rad) => {
            let a = f.z;
            let w = p - f.o;
            let wp = w - a * w.dot(a);
            let dp = d - a * d.dot(a);
            let qa = dp.dot(dp);
            if qa < 1e-10 {
                return if near { Err(()) } else { Ok(vec![]) };
            }
            let qb = 2.0 * wp.dot(dp);
            let qc = wp.dot(wp) - rad * rad;
            let disc = qb * qb - 4.0 * qa * qc;
            if disc < 0.0 {
                return Ok(vec![]);
            }
            let sq = disc.sqrt();
            Ok(vec![(-qb - sq) / (2.0 * qa), (-qb + sq) / (2.0 * qa)])
        }
        Surface::Sphere(f, rad) => {
            let w = p - f.o;
            quad(d.dot(d), 2.0 * w.dot(d), w.dot(w) - rad * rad)
        }
        Surface::Cone(c) => {
            let l = c.f.local(p);
            let dl = c.f.local(c.f.o + d);
            let t = c.tan();
            let s0 = c.r + l.z * t;
            let ds = dl.z * t;
            quad(
                dl.x * dl.x + dl.y * dl.y - ds * ds,
                2.0 * (l.x * dl.x + l.y * dl.y - s0 * ds),
                l.x * l.x + l.y * l.y - s0 * s0,
            )
        }
        Surface::Torus(f, big, small) => {
            let reach = (p - f.o).norm() + big + small + 1.0;
            let line = Curve::Line { o: p, d };
            curve_surface_roots(&line, surf, -1e-6 * reach, 2.0 * reach).ok_or(())
        }
    }
}

/// The faces of a closed boundary, indexed for ray casting.
#[derive(Debug, Clone)]
pub struct Shell<'a> {
    regions: Vec<Region<'a>>,
    tree: Tree,
    bbox: Option<(Vec3, Vec3)>,
}

impl<'a> Shell<'a> {
    /// Index the regions of a closed boundary.
    pub fn new(regions: Vec<Region<'a>>) -> Shell<'a> {
        let boxes: Vec<_> = regions.iter().map(|r| r.bbox).enumerate().collect();
        let bbox = boxes.iter().map(|b| b.1).reduce(super::model::box_union);
        Shell {
            regions,
            tree: Tree::new(boxes),
            bbox,
        }
    }

    /// The boundary made of the given operand faces.
    pub fn of_faces(m: &'a Model, faces: &[usize]) -> Result<Shell<'a>, BooleanError> {
        let regions = faces
            .iter()
            .map(|&f| face_region(m, f))
            .collect::<Result<_, _>>()?;
        Ok(Shell::new(regions))
    }

    /// Certified point-in-solid by ray casting.
    pub fn contains(&self, m: &Model, p: Vec3) -> Result<bool, BooleanError> {
        // Every ray direction from a point clear of the box can be led away
        // from the solid: it is outside.
        if !self.bbox.is_some_and(|b| in_box(p, b, CULL)) {
            return Ok(false);
        }
        cast(m, self, p, None)
    }
}

/// Ray-cast parity from `p`. With `own = Some((i, n))`, `p` lies inside
/// region `i` whose outward normal is `n`: rays leave towards `n`, the hit
/// at `p` itself is dropped, and the result is the parity of the remaining
/// crossings (even when `n` points to the unbounded side of the shell).
/// Faces whose box the ray misses are not crossed and are not examined.
fn cast(
    m: &Model,
    shell: &Shell<'_>,
    p: Vec3,
    own: Option<(usize, Vec3)>,
) -> Result<bool, BooleanError> {
    let regions = &shell.regions;
    // Faces whose support passes through p: p must be outside them.
    let near = |r: &Region<'_>| {
        matches!(
            side(m.supports[r.support].surf.signed_dist(p)),
            Side::On | Side::Ambiguous
        )
    };
    for i in shell.tree.query(|b| in_box(p, *b, CULL)) {
        let r = &regions[i];
        let foot = m.supports[r.support].surf.project(p);
        if own.is_none_or(|(o, _)| o != i)
            && near(r)
            && point_in_region(m, r, foot, None)? != Loc::Outside
        {
            return Err(ambiguous("point on solid boundary", p));
        }
    }
    'dirs: for raw in RAYS {
        let Some(mut d) = Vec3::from_array(raw).normalized() else {
            continue;
        };
        if let Some((_, n)) = own {
            let c = d.dot(n);
            if c.abs() < 0.2 {
                continue;
            }
            if c < 0.0 {
                d = -d;
            }
        }
        let mut count = 0usize;
        let ahead = |b: &(Vec3, Vec3)| line_in_box(p, d, *b, CULL).is_some_and(|t| t.1 >= -CULL);
        for i in shell.tree.query(ahead) {
            let r = &regions[i];
            let near = near(r);
            let surf = m.supports[r.support].surf;
            let mut roots: Vec<f64> = Vec::new();
            if let Surface::Plane(f) = surf {
                let den = d.dot(f.z);
                if near {
                    continue;
                }
                if den.abs() < 1e-12 {
                    continue;
                }
                roots.push(-(p - f.o).dot(f.z) / den);
            } else {
                let Ok(mut ts) = ray_roots(&surf, p, d, near) else {
                    continue 'dirs;
                };
                if near && !ts.is_empty() {
                    // Drop the crossing at p itself.
                    let k = (0..ts.len())
                        .min_by(|&a, &b| ts[a].abs().total_cmp(&ts[b].abs()))
                        .unwrap_or(0);
                    ts[k] = f64::NEG_INFINITY;
                }
                roots.extend(ts);
            }
            for t in roots {
                if t <= 0.0 || !t.is_finite() {
                    continue;
                }
                let q = p + d * t;
                match point_in_region(m, r, q, None) {
                    Err(_) | Ok(Loc::Boundary) => continue 'dirs,
                    Ok(Loc::Outside) => {}
                    Ok(Loc::Interior) => {
                        if d.dot(surf.normal_at(q)).abs() < GRAZE_COSINE {
                            continue 'dirs;
                        }
                        count += 1;
                    }
                }
            }
        }
        return Ok(count % 2 == 1);
    }
    Err(ambiguous(
        "point in solid: every ray direction degenerate",
        p,
    ))
}

/// Whether a closed shell of regions is an exterior shell: from a point
/// inside region `own` with outward normal `n`, a ray towards `n` crosses
/// the rest of the shell an even number of times exactly when `n` points to
/// the shell's unbounded side.
pub fn shell_is_exterior(
    m: &Model,
    shell: &Shell<'_>,
    own: usize,
    p: Vec3,
    n: Vec3,
) -> Result<bool, BooleanError> {
    Ok(!cast(m, shell, p, Some((own, n)))?)
}

/// Certified point-in-solid against a set of operand faces.
pub fn point_in_solid(m: &Model, faces: &[usize], p: Vec3) -> Result<bool, BooleanError> {
    Shell::of_faces(m, faces)?.contains(m, p)
}

/// Parameters of the certified crossings of the ray `p + t·d`, `t > 0`,
/// with the regions, sorted; `None` when a hit grazes or touches a region
/// boundary (test-side volume quadrature skips such lines).
#[cfg(test)]
pub fn ray_crossings(m: &Model, regions: &[Region<'_>], p: Vec3, d: Vec3) -> Option<Vec<f64>> {
    let mut out = Vec::new();
    for r in regions {
        let surf = m.supports[r.support].surf;
        let roots = if let Surface::Plane(f) = surf {
            let den = d.dot(f.z);
            if den.abs() < 1e-12 {
                vec![]
            } else {
                vec![-(p - f.o).dot(f.z) / den]
            }
        } else {
            ray_roots(&surf, p, d, false).ok()?
        };
        for t in roots {
            if t <= 0.0 || !t.is_finite() {
                continue;
            }
            let q = p + d * t;
            match point_in_region(m, r, q, None).ok()? {
                Loc::Boundary => return None,
                Loc::Outside => {}
                Loc::Interior => {
                    if d.dot(surf.normal_at(q)).abs() < GRAZE_COSINE {
                        return None;
                    }
                    out.push(t);
                }
            }
        }
    }
    out.sort_by(f64::total_cmp);
    Some(out)
}
