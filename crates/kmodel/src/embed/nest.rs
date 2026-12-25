//! Shells of one solid and solids of one form.
//!
//! The boundaries are known not to meet here (or their contacts are
//! listed), so one point of a shell decides on which side of another shell
//! all of it lies. Points are located in a shell by the parity of a ray's
//! crossings with its faces, each hit certified inside or outside its face;
//! a ray that grazes or hits a boundary is replaced by the next one.
//!
//! Two solids in contact are judged by the Boolean engine: they overlap
//! exactly when their intersection is not empty.

use kgeom::vec::Vec3;

use super::pair::Contact;
use super::scene::{Scene, clip, refused, solid_alone};
use super::{
    EmbedError, Entity, Findings, GapKind, Indeterminate, Unsure, ViolationKind, violation,
};
use crate::boolean::cull::line_in_box;
use crate::boolean::locate::{Loc, RAYS, ray_roots};
use crate::boolean::{BoolOp, boolean};
use crate::freeform::arc::Arc;
use crate::freeform::roots::arc_surface;
use crate::geom::Surface;
use crate::numeric::{EPS_OFF, GRAZE_COSINE};
use crate::ssi::num::Iv;

pub(super) fn check_nesting(scene: &Scene<'_>, contacts: &[Contact]) -> Result<(), EmbedError> {
    let mut findings = Findings::default();
    for shells in &scene.solids {
        let Some((&outer, cavities)) = shells.split_first() else {
            continue;
        };
        for (i, &c) in cavities.iter().enumerate() {
            let (cavity, around) = (scene.shell_entity(c), scene.shell_entity(outer));
            let Some(p) = found(scene, c, &mut findings) else {
                continue;
            };
            match inside(scene, outer, p) {
                Ok(true) => {}
                Ok(false) => {
                    return Err(violation(ViolationKind::CavityOutside, cavity, around, p));
                }
                Err(u) => findings.unsure(u.with(cavity, around)),
            }
            for &d in &cavities[..i] {
                if clip(scene.shells[c].bx, scene.shells[d].bx, EPS_OFF).is_none() {
                    continue;
                }
                let other = scene.shell_entity(d);
                for (x, y) in [(c, d), (d, c)] {
                    let Some(p) = found(scene, x, &mut findings) else {
                        continue;
                    };
                    match inside(scene, y, p) {
                        Ok(false) => {}
                        Ok(true) => {
                            return Err(violation(ViolationKind::CavitiesNested, cavity, other, p));
                        }
                        Err(u) => findings.unsure(u.with(cavity, other)),
                    }
                }
            }
        }
    }
    for a in 0..scene.solids.len() {
        for b in a + 1..scene.solids.len() {
            solids_apart(scene, a, b, contacts, &mut findings)?;
        }
    }
    findings.finish()
}

fn solids_apart(
    scene: &Scene<'_>,
    a: usize,
    b: usize,
    contacts: &[Contact],
    findings: &mut Findings,
) -> Result<(), EmbedError> {
    let outer = |s: usize| scene.solids[s][0];
    if clip(
        scene.shells[outer(a)].bx,
        scene.shells[outer(b)].bx,
        EPS_OFF,
    )
    .is_none()
    {
        return Ok(());
    }
    let (ea, eb) = (Entity::Solid(a), Entity::Solid(b));
    let free = |s: usize| {
        let shells = scene.solids[s].iter();
        let mut faces = shells.flat_map(|&k| &scene.shells[k].faces);
        faces.any(|&f| scene.faces[f].free)
    };
    if let Some(contact) = contacts.iter().find(|c| c.solids == (a, b)) {
        if free(a) || free(b) {
            // The Boolean engine, which judges contacts, reads no splines.
            findings.unsure(Indeterminate {
                kind: GapKind::SplineCarrier,
                what: "contact of two solids, one with a spline carrier",
                entities: [ea, eb],
                near: contact.at(),
            });
            return Ok(());
        }
        let (x, y) = (solid_alone(scene.brep, a), solid_alone(scene.brep, b));
        return match boolean(&x, &y, BoolOp::Intersect) {
            Ok(common) => match common.solids.first() {
                None => Ok(()),
                Some(_) => {
                    let at = common
                        .vertices
                        .first()
                        .map(|v| v.point)
                        .or_else(|| contact.at())
                        .unwrap_or(scene.shells[outer(a)].bx.0);
                    Err(violation(ViolationKind::SolidsOverlap, ea, eb, at))
                }
            },
            Err(e) => {
                findings.unsure(refused(&e).with(ea, eb));
                Ok(())
            }
        };
    }
    for (s, t) in [(a, b), (b, a)] {
        let Some(p) = found(scene, outer(s), findings) else {
            continue;
        };
        match in_material(scene, t, p) {
            Ok(false) => {}
            Ok(true) => return Err(violation(ViolationKind::SolidsOverlap, ea, eb, p)),
            Err(u) => findings.unsure(u.with(ea, eb)),
        }
    }
    Ok(())
}

/// Whether a point off the boundary of a solid lies in its material.
fn in_material(scene: &Scene<'_>, solid: usize, p: Vec3) -> Result<bool, Unsure> {
    for (k, &shell) in scene.solids[solid].iter().enumerate() {
        if inside(scene, shell, p)? != (k == 0) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// [`a_point`], or a note that there is none.
fn found(scene: &Scene<'_>, shell: usize, findings: &mut Findings) -> Option<Vec3> {
    let entity = scene.shell_entity(shell);
    a_point(scene, shell)
        .map_err(|u| findings.unsure(u.with(entity, entity)))
        .ok()
}

/// A point of a shell.
fn a_point(scene: &Scene<'_>, shell: usize) -> Result<Vec3, Unsure> {
    let index = scene.shells[shell].faces[0];
    let face = &scene.faces[index];
    Ok(match (face.edges.first(), face.surf()) {
        (Some(&e), _) => scene.edges[e].mid(),
        (None, Ok(surf)) => {
            let fr = surf.frame();
            surf.project(fr.o + fr.x)
        }
        (None, Err(_)) => {
            let sheet = scene.sheet(index)?;
            sheet.eval(sheet.surface.domain().map(|(lo, hi)| 0.5 * (lo + hi)))
        }
    })
}

/// Crossings of the ray from `p` with a face, as whether their number is
/// odd; `None` when some cannot be told.
fn crossed(scene: &Scene<'_>, f: usize, p: Vec3, d: Vec3) -> Result<Option<bool>, Unsure> {
    let sheet = scene.sheet(f)?;
    let b = scene.faces[f].bx;
    let far = (p - (b.0 + b.1) * 0.5).norm() + (b.1 - b.0).norm();
    let ray = Arc::Line { o: p, d };
    let Ok(roots) = arc_surface(&ray, (0.0, far), &sheet.surface) else {
        return Ok(None);
    };
    let mut odd = false;
    for root in roots {
        let Some(uv) = root.uv.map(|uv| uv.map(Iv::mid)) else {
            return Ok(None);
        };
        match sheet.locate(scene, uv, sheet.eval(uv)) {
            Ok(Loc::Outside) => {}
            Ok(Loc::Interior)
                if sheet
                    .normal(uv)
                    .is_some_and(|n| n.dot(d).abs() >= GRAZE_COSINE) =>
            {
                odd = !odd;
            }
            _ => return Ok(None),
        }
    }
    Ok(Some(odd))
}

/// Whether a point off a shell lies in the region the shell bounds.
fn inside(scene: &Scene<'_>, shell: usize, p: Vec3) -> Result<bool, Unsure> {
    let shell = &scene.shells[shell];
    if clip((p, p), shell.bx, EPS_OFF).is_none() {
        return Ok(false);
    }
    'rays: for raw in RAYS {
        let Some(d) = Vec3::from_array(raw).normalized() else {
            continue;
        };
        let mut odd = false;
        for &f in &shell.faces {
            let face = &scene.faces[f];
            if line_in_box(p, d, face.bx, EPS_OFF).is_none_or(|(_, t)| t < 0.0) {
                continue;
            }
            if face.free {
                match crossed(scene, f, p, d)? {
                    Some(x) => odd ^= x,
                    None => continue 'rays,
                }
                continue;
            }
            let surf = face.surf()?;
            let roots = if let Surface::Plane(fr) = surf {
                let den = d.dot(fr.z);
                if den.abs() < GRAZE_COSINE {
                    continue 'rays;
                }
                vec![(fr.o - p).dot(fr.z) / den]
            } else {
                match ray_roots(surf, p, d, false) {
                    Ok(r) => r,
                    Err(()) => continue 'rays,
                }
            };
            for t in roots.into_iter().filter(|t| t.is_finite() && *t > 0.0) {
                let q = p + d * t;
                match scene.locate(f, q) {
                    Ok(Loc::Outside) => {}
                    Ok(Loc::Interior) if d.dot(surf.normal_at(q)).abs() >= GRAZE_COSINE => {
                        odd = !odd;
                    }
                    _ => continue 'rays,
                }
            }
        }
        return Ok(odd);
    }
    Err(Unsure::at("point in shell: every ray degenerate", p))
}
