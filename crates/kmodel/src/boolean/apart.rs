//! Faces on supports that meet in a non-representable curve, certified to
//! share no curve.
//!
//! Two supports may intersect in a curve outside the carrier classes (a
//! hyperbola, a quartic) while the bounded faces on them only touch at
//! boundary points — blends at tangent-continuous junctions produce this
//! constantly. Such a pair needs no carrier. The proof is a separating
//! plane: a plane support `H` of the model with face `f` in one closed side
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

/// Whether faces `f` and `g` (on different supports) are certified to meet
/// at most in operand vertices: `Some` with the side checks still owed for
/// sphere and torus faces, `None` when unproven.
pub fn faces_apart(m: &Model, f: usize, g: usize) -> Option<Vec<SideCheck>> {
    for h in &m.supports {
        let Surface::Plane(fr) = h.surf else { continue };
        let (Some(bf), Some(bg)) = (edge_box_in(m, f, &fr), edge_box_in(m, g, &fr)) else {
            continue;
        };
        let (fl, fh, gl, gh) = (bf.0.z, bf.1.z, bg.0.z, bg.1.z);
        let f_above = if fl >= -EPS_ON && gh <= EPS_ON {
            true
        } else if fh <= EPS_ON && gl >= -EPS_ON {
            false
        } else {
            continue;
        };
        let checks: Vec<SideCheck> = [(f, f_above), (g, !f_above)]
            .into_iter()
            .filter(|&(x, _)| m.supports[m.faces[x].support].surf.is_closed())
            .map(|(face, above)| SideCheck {
                face,
                plane: fr,
                above,
            })
            .collect();
        let plane = Surface::Plane(fr);
        if section_meets_only_vertices(m, f, g, &plane)
            || section_meets_only_vertices(m, g, f, &plane)
        {
            return Some(checks);
        }
    }
    None
}

/// Every point of `f`'s support on plane `h` and on `g`'s support, within
/// both faces' boxes, is an operand vertex.
fn section_meets_only_vertices(m: &Model, f: usize, g: usize, h: &Surface) -> bool {
    let sf = m.supports[m.faces[f].support].surf;
    let sg = m.supports[m.faces[g].support].surf;
    let curves = match surface_meet(&sf, h, &m.ext) {
        SurfMeet::Meet { curves, tangents } if tangents.is_empty() => curves,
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
                match curve_meet_at(&k, &sg, &m.ext, &known, &[fb, gb]) {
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
fn critical_points(s: &Surface, h: &Fr) -> Option<Vec<Vec3>> {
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

/// Discharge the owed side checks: every interior critical point of a
/// sphere or torus face on the wrong side of its separating plane must be
/// certified outside the face; otherwise the separation is unproven and the
/// pair is refused as non-representable.
pub fn verify(m: &Model) -> Result<(), BooleanError> {
    for &(c, what, at) in &m.pending {
        let refuse = || BooleanError::NonRepresentableIntersection {
            what,
            at: at.to_array(),
        };
        let surf = m.supports[m.faces[c.face].support].surf;
        let pts = critical_points(&surf, &c.plane).ok_or_else(refuse)?;
        for p in pts {
            let z = (p - c.plane.o).dot(c.plane.z);
            let wrong = if c.above {
                z < -0.5 * EPS_ON
            } else {
                z > 0.5 * EPS_ON
            };
            if wrong && !matches!(point_in_face(m, c.face, p, None), Ok(Loc::Outside)) {
                return Err(refuse());
            }
        }
    }
    Ok(())
}
