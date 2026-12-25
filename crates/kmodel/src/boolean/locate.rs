//! Stage 3: certified point location.
//!
//! * Point-in-face: a point is `Boundary` when its certified distance to a
//!   boundary segment is within `EPS_ON`, refused when any distance lands in
//!   the guard band, and otherwise `Interior`/`Outside` by ray-crossing
//!   parity in the support chart (certified side decisions, half-open rule
//!   on canonical vertex ordinates).
//! * Point-in-solid: ray casting in model space against every face, with
//!   certified hit classification; any grazing or boundary hit retries with
//!   the next direction of a fixed list.

use super::chart::{ccurve, crossings, pchart};
use super::model::{He, Model, in_box};
use super::{BooleanError, ambiguous};
use crate::geom::Surf;
use crate::numeric::{EPS_OFF, GRAZE_COSINE, Mag, Side, mag, side};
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
    if let Surf::Cyl(f, _) = sp.surf
        && f.local(p).z > sp.hmax + EPS_OFF
    {
        return Ok(Loc::Outside);
    }
    for lp in r.bnd {
        for &(g, _) in lp {
            let sg = &m.segs[g];
            let d = m.carriers[sg.carrier]
                .curv
                .dist_span(p, sg.t0, sg.t1, sg.ring);
            match mag(d) {
                Mag::On => return Ok(Loc::Boundary),
                Mag::Off => {}
                Mag::Ambiguous => return Err(ambiguous("point near face boundary", p)),
            }
        }
    }
    let q = pchart(m, r.support, p, hint);
    let mut n = 0usize;
    for lp in r.bnd {
        for &(g, _) in lp {
            let cc = ccurve(m, r.support, g)?;
            n += crossings(&cc, q).map_err(|_| ambiguous("point-in-face crossing side", p))?;
        }
    }
    Ok(if n % 2 == 1 {
        Loc::Interior
    } else {
        Loc::Outside
    })
}

/// Locate a point against an operand face.
pub fn point_in_face(
    m: &Model,
    f: usize,
    p: Vec3,
    hint: Option<usize>,
) -> Result<Loc, BooleanError> {
    let face = &m.faces[f];
    point_in_region(
        m,
        &Region {
            support: face.support,
            bnd: &face.bnd,
            bbox: face.bbox,
        },
        p,
        hint,
    )
}

/// Location table: for each segment, the faces (on supports containing its
/// carrier) whose closure contains it.
pub type Locs = Vec<Vec<(usize, Loc)>>;

/// Locate every elementary segment against every face on every support
/// containing its carrier.
pub fn locate_segments(m: &Model) -> Result<Locs, BooleanError> {
    let mut out: Locs = vec![Vec::new(); m.segs.len()];
    for (g, slot) in out.iter_mut().enumerate() {
        let c = m.segs[g].carrier;
        let mid = m.seg_mid(g);
        for &s in &m.carriers[c].supports {
            for &f in &m.supports[s].faces {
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
    }
    Ok(out)
}

/// Fixed, deterministic ray directions (irrational-looking components).
const RAYS: [[f64; 3]; 10] = [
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

/// Certified point-in-solid by ray casting against the given regions.
pub fn point_in_regions(m: &Model, regions: &[Region<'_>], p: Vec3) -> Result<bool, BooleanError> {
    // Faces whose support passes through p: p must be outside them.
    let mut near = vec![false; regions.len()];
    for (i, r) in regions.iter().enumerate() {
        let surf = m.supports[r.support].surf;
        if matches!(side(surf.signed_dist(p)), Side::On | Side::Ambiguous) {
            if point_in_region(m, r, surf.project(p), None)? != Loc::Outside {
                return Err(ambiguous("point on solid boundary", p));
            }
            near[i] = true;
        }
    }
    'dirs: for raw in RAYS {
        let Some(d) = Vec3::from_array(raw).normalized() else {
            continue;
        };
        let mut count = 0usize;
        for (i, r) in regions.iter().enumerate() {
            let surf = m.supports[r.support].surf;
            let mut roots: Vec<f64> = Vec::new();
            match surf {
                Surf::Plane(f) => {
                    let den = d.dot(f.z);
                    if near[i] {
                        continue;
                    }
                    if den.abs() < 1e-12 {
                        continue;
                    }
                    roots.push(-(p - f.o).dot(f.z) / den);
                }
                Surf::Cyl(f, rad) => {
                    let a = f.z;
                    let w = p - f.o;
                    let wp = w - a * w.dot(a);
                    let dp = d - a * d.dot(a);
                    let qa = dp.dot(dp);
                    if qa < 1e-10 {
                        if near[i] {
                            continue 'dirs;
                        }
                        continue;
                    }
                    let qb = 2.0 * wp.dot(dp);
                    let qc = wp.dot(wp) - rad * rad;
                    let disc = qb * qb - 4.0 * qa * qc;
                    if disc < 0.0 {
                        continue;
                    }
                    let sq = disc.sqrt();
                    let mut ts = [(-qb - sq) / (2.0 * qa), (-qb + sq) / (2.0 * qa)];
                    if near[i] {
                        if ts[0].abs() < ts[1].abs() {
                            ts[0] = f64::NEG_INFINITY;
                        } else {
                            ts[1] = f64::NEG_INFINITY;
                        }
                    }
                    roots.extend(ts);
                }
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

/// Certified point-in-solid against a set of operand faces.
pub fn point_in_solid(m: &Model, faces: &[usize], p: Vec3) -> Result<bool, BooleanError> {
    let regions: Vec<Region<'_>> = faces
        .iter()
        .map(|&f| Region {
            support: m.faces[f].support,
            bnd: &m.faces[f].bnd,
            bbox: m.faces[f].bbox,
        })
        .collect();
    point_in_regions(m, &regions, p)
}
