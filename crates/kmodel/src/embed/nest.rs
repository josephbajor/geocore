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
use super::{EmbedError, Entity, Findings, Unsure, ViolationKind, violation};
use crate::boolean::locate::{Loc, RAYS, ray_roots};
use crate::boolean::supports::line_in_box;
use crate::boolean::{BoolOp, boolean};
use crate::geom::Surface;
use crate::numeric::{EPS_OFF, GRAZE_COSINE};

pub(super) fn check_nesting(scene: &Scene<'_>, contacts: &[Contact]) -> Result<(), EmbedError> {
    let mut findings = Findings::default();
    for shells in &scene.solids {
        let Some((&outer, cavities)) = shells.split_first() else {
            continue;
        };
        for (i, &c) in cavities.iter().enumerate() {
            let p = a_point(scene, c);
            let (cavity, around) = (scene.shell_entity(c), scene.shell_entity(outer));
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
                    let p = a_point(scene, x);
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
    if let Some(contact) = contacts.iter().find(|c| c.solids == (a, b)) {
        let (x, y) = (solid_alone(scene.brep, a), solid_alone(scene.brep, b));
        return match boolean(&x, &y, BoolOp::Intersect) {
            Ok(common) => match common.solids.first() {
                None => Ok(()),
                Some(_) => {
                    let at = common
                        .vertices
                        .first()
                        .map(|v| v.point)
                        .or_else(|| contact.finding.violation().map(|v| v.at))
                        .unwrap_or_else(|| a_point(scene, outer(a)));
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
        let p = a_point(scene, outer(s));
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

/// A point of a shell.
fn a_point(scene: &Scene<'_>, shell: usize) -> Vec3 {
    let face = &scene.faces[scene.shells[shell].faces[0]];
    match face.edges.first() {
        Some(&e) => scene.edges[e].mid(),
        None => {
            let fr = face.surf.frame();
            face.surf.project(fr.o + fr.x)
        }
    }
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
            let roots = if let Surface::Plane(fr) = &face.surf {
                let den = d.dot(fr.z);
                if den.abs() < GRAZE_COSINE {
                    continue 'rays;
                }
                vec![(fr.o - p).dot(fr.z) / den]
            } else {
                match ray_roots(&face.surf, p, d, false) {
                    Ok(r) => r,
                    Err(()) => continue 'rays,
                }
            };
            for t in roots.into_iter().filter(|t| t.is_finite() && *t > 0.0) {
                let q = p + d * t;
                match scene.locate(f, q) {
                    Ok(Loc::Outside) => {}
                    Ok(Loc::Interior) if d.dot(face.surf.normal_at(q)).abs() >= GRAZE_COSINE => {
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
