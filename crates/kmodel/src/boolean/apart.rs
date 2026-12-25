//! Faces on supports that meet in a non-representable curve, certified to
//! share no curve.
//!
//! Two supports may intersect in a curve outside the carrier classes (a
//! hyperbola, a quartic) while the bounded faces on them only touch at
//! boundary points — blends at tangent-continuous junctions produce this
//! constantly. Such a pair needs no carrier. The proof is a separating
//! plane. Faces whose edges have a gap wider than `4·EPS_OFF` along some
//! support plane's normal or some axis of the pair's own frames are
//! separated strictly by the plane in the middle of the gap, and share no
//! point. Touching faces are separated by a plane support `H` of the model with face `f` in one closed side
//! and face `g` in the other, within `EPS_ON`. Sides come from exact boxes
//! in `H`'s frame: the extremes of a linear function over a plane, cylinder
//! or cone face lie on its edges; over a sphere or torus face they may also
//! be interior critical points, which are checked by certified
//! point-in-face location once faces have charts ([`verify`]). Then
//! `f ∩ g ⊆ H`, so every common point lies on a transversal section `K` of
//! one face's support by `H` and on the other support: the finite
//! crossings of each `K` with that support (certified isolation, contact
//! cores at operand vertices, restricted to the faces' boxes) are the only
//! candidates, and each must be an operand vertex (an existing boundary
//! event) or lie outside the faces' boxes. A section lying in the other
//! support must be an existing edge carrier (a shared smooth junction); a
//! tangential section, or any uncertified step leaves the pair
//! unproven, and the caller refuses.

use super::BooleanError;
use super::locate::{Loc, point_in_face};
use super::model::{Model, SideCheck, in_box};
use super::supports::edge_box_in;
use crate::geom::{Fr, Surface, torus_eval};
use crate::geom_meet::{
    CurveMeet, Rel, SurfMeet, curve_in_surface, curve_meet, curve_meet_at, same_curve, surface_meet,
};
use crate::numeric::{EPS_OFF, EPS_ON, Mag, iabs, mag, same_point};
use kgeom::vec::Vec3;

/// Proofs that faces `f` and `g` (on different supports) meet at most in
/// operand vertices. Each is a list of side checks still owed for sphere
/// and torus faces, and any one of them suffices once [`verify`]
/// discharges it; no proof means unproven.
pub fn faces_apart(m: &Model, f: usize, g: usize) -> Vec<Vec<SideCheck>> {
    let owed = |fr: &Fr, f_above: bool, strict: bool| -> Vec<SideCheck> {
        [(f, f_above), (g, !f_above)]
            .into_iter()
            .filter(|&(x, _)| m.supports[m.faces[x].support].surf.is_closed())
            .map(|(face, above)| SideCheck {
                face,
                plane: *fr,
                above,
                strict,
            })
            .collect()
    };
    // Frames whose local z is a candidate direction.
    let turned = |fr: &Fr| {
        [
            *fr,
            Fr {
                o: fr.o,
                x: fr.y,
                y: fr.z,
                z: fr.x,
            },
            Fr {
                o: fr.o,
                x: fr.z,
                y: fr.x,
                z: fr.y,
            },
        ]
    };
    let planes = m.supports.iter().filter_map(|h| match h.surf {
        Surface::Plane(fr) => Some(fr),
        _ => None,
    });
    let own = [f, g]
        .into_iter()
        .flat_map(|x| turned(m.supports[m.faces[x].support].surf.frame()));
    let mut proofs = Vec::new();
    for (touching, mut fr) in planes.map(|p| (true, p)).chain(own.map(|p| (false, p))) {
        let (Some(bf), Some(bg)) = (edge_box_in(m, f, &fr), edge_box_in(m, g, &fr)) else {
            continue;
        };
        let (fl, fh, gl, gh) = (bf.0.z, bf.1.z, bg.0.z, bg.1.z);
        let gap = (fl - gh).max(gl - fh);
        if gap > 4.0 * EPS_OFF {
            let f_above = fl > gh;
            let level = 0.5 * if f_above { fl + gh } else { gl + fh };
            fr.o += fr.z * level;
            let checks = owed(&fr, f_above, true);
            if checks.is_empty() {
                return vec![checks];
            }
            proofs.push(checks);
            continue;
        }
        if !touching {
            continue;
        }
        let f_above = if fl >= -EPS_ON && gh <= EPS_ON {
            true
        } else if fh <= EPS_ON && gl >= -EPS_ON {
            false
        } else {
            continue;
        };
        let plane = Surface::Plane(fr);
        if section_meets_only_vertices(m, f, g, &plane)
            || section_meets_only_vertices(m, g, f, &plane)
        {
            let checks = owed(&fr, f_above, false);
            if checks.is_empty() {
                return vec![checks];
            }
            proofs.push(checks);
        }
    }
    proofs
}

/// Every point of `f`'s support on plane `h` and on `g`'s support, within
/// both faces' boxes, is an operand vertex.
fn section_meets_only_vertices(m: &Model, f: usize, g: usize, h: &Surface) -> bool {
    let sf = m.supports[m.faces[f].support].surf;
    let sg = m.supports[m.faces[g].support].surf;
    let curves = match surface_meet(&sf, h, &m.ext) {
        SurfMeet::Meet {
            curves, tangents, ..
        } if tangents.is_empty() => curves,
        _ => return false,
    };
    let (fb, gb) = (m.faces[f].bbox, m.faces[g].bbox);
    for k in curves {
        match curve_in_surface(&k, &sg, &m.ext) {
            Rel::No => {}
            // A section lying in the other support is a curve of contact;
            // it is represented when it is an edge carrier already (a
            // smooth junction shared by the two faces).
            Rel::Yes => {
                if m.carriers
                    .iter()
                    .any(|c| same_curve(&c.curv, &k, &m.ext) == Rel::Yes)
                {
                    continue;
                }
                return false;
            }
            Rel::Ambiguous(_) => return false,
        }
        let pts = match curve_meet(&k, &sg, &m.ext) {
            CurveMeet::Points(ps) => ps,
            CurveMeet::Ambiguous(_) => {
                let known: Vec<Vec3> = m
                    .raw
                    .iter()
                    .map(|v| v.p)
                    .filter(|&p| {
                        mag(k.dist_full(p)) == Mag::On && mag(iabs(sg.signed_dist(p))) == Mag::On
                    })
                    .collect();
                match curve_meet_at(&k, &sg, &m.ext, &known, &[vec![(None, fb), (None, gb)]]) {
                    CurveMeet::Points(ps) => ps,
                    CurveMeet::Ambiguous(_) => return false,
                }
            }
        };
        for (q, _) in pts {
            if !in_box(q, fb, EPS_OFF) || !in_box(q, gb, EPS_OFF) {
                continue;
            }
            let mut vertex = false;
            for v in &m.raw {
                match same_point(v.p, q) {
                    Mag::On => vertex = true,
                    Mag::Off => {}
                    Mag::Ambiguous => return false,
                }
            }
            if !vertex {
                return false;
            }
        }
    }
    true
}

/// Points of a sphere or torus where the height above plane `h` is
/// critical (`None` when the critical set is not finite).
pub(crate) fn critical_points(s: &Surface, h: &Fr) -> Option<Vec<Vec3>> {
    let n = h.z;
    match *s {
        Surface::Sphere(f, r) => Some(vec![f.o + n * r, f.o - n * r]),
        Surface::Torus(f, big, small) => {
            let nxy = n - f.z * n.dot(f.z);
            if nxy.norm() <= 1e-6 {
                return None;
            }
            let u0 = f.angle_of(f.o + nxy);
            let mut out = Vec::new();
            for u in [u0, u0 + core::f64::consts::PI] {
                let e = f.radial(u);
                let v = kcore::math::atan2(n.dot(f.z), n.dot(e));
                for vv in [v, v + core::f64::consts::PI] {
                    out.push(torus_eval(&f, big, small, u, vv));
                }
            }
            Some(out)
        }
        _ => Some(Vec::new()),
    }
}

/// Discharge the owed side checks: for some proof of every separated pair,
/// each critical point of a sphere or torus face on the wrong side of the
/// separating plane must be certified outside the face; otherwise the
/// separation is unproven and the pair is refused as non-representable.
pub fn verify(m: &Model) -> Result<(), BooleanError> {
    for (proofs, what, at) in &m.pending {
        if !proofs.iter().any(|p| p.iter().all(|c| holds(m, c))) {
            return Err(BooleanError::NonRepresentableIntersection {
                what,
                at: at.to_array(),
            });
        }
    }
    Ok(())
}

fn holds(m: &Model, c: &SideCheck) -> bool {
    let surf = m.supports[m.faces[c.face].support].surf;
    let Some(pts) = critical_points(&surf, &c.plane) else {
        return false;
    };
    pts.into_iter().all(|p| {
        let z = (p - c.plane.o).dot(c.plane.z);
        let depth = if c.above { z } else { -z };
        let wrong = depth < if c.strict { EPS_OFF } else { -0.5 * EPS_ON };
        !wrong || matches!(point_in_face(m, c.face, p, None), Ok(Loc::Outside))
    })
}
