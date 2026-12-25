//! Draft (taper) of walls parallel to a pull direction.
//!
//! # Sign convention
//!
//! Let `k` be the unit pull direction, `θ` the draft angle, and `z` the
//! height of a point above the neutral plane along `k`. A drafted face
//! moves along its own outward normal by `−z·tan θ`: a positive angle
//! removes material above the neutral plane and adds it below for every
//! drafted face, whichever way it faces. So a positive angle narrows a
//! boss or a block towards `+k` and widens a hole or a pocket towards
//! `+k` (the usual mould draft for a part pulled along `+k`); a negative
//! angle does the opposite. Faces in the neutral plane stay put.
//!
//! * A plane with outward normal `m ⊥ k` is turned about its line on the
//!   neutral plane to the outward normal `m cos θ + k sin θ`.
//! * A cylinder about an axis along `k` becomes the cone about the same
//!   axis with half-angle `|θ|` and the cylinder's radius on the neutral
//!   plane; the cone's frame `z` is the direction in which its radius
//!   grows, `−σ·sign(θ)·k` with `σ = ±1` the face's sense, and its origin
//!   lies on the neutral plane, so the face lies on that frame's nappe.
//!
//! A fillet cylinder between two drafted walls becomes a cone tangent to
//! both tilted walls along rulings through its apex, so the tangent
//! junctions are kept.

use kcore::math::sincos;
use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Plane};
use kgeom::vec::Vec3;

use super::carrier::{ambiguous, decide};
use super::{ResurfaceError, listed, model_scale, sense_sign, substitute};
use crate::brep::{Brep, BrepSurface, FaceIx};
use crate::check::check_brep;
use crate::numeric::Side;

/// Whether a value that must vanish is certified zero.
fn vanishes(
    value: f64,
    scale: f64,
    refusal: ResurfaceError,
    at: Vec3,
) -> Result<(), ResurfaceError> {
    match decide(value, scale) {
        Side::On => Ok(()),
        Side::Ambiguous => Err(ambiguous("parallelism to the pull direction", at)),
        Side::Pos | Side::Neg => Err(refusal),
    }
}

/// Draft each listed face by `angle` about its line on the `neutral` plane,
/// for a part pulled along `pull`; see the module documentation for the
/// construction and the sign convention.
///
/// The neutral plane must be normal to the pull. Listed planes must be
/// parallel to the pull and listed cylinders must have their axis along
/// it; spheres, tori and cones cannot be drafted. Edges and vertices are
/// solved again as for [`super::resurface`], whose refusals apply.
pub fn draft_faces(
    brep: &Brep,
    faces: &[FaceIx],
    pull: Vec3,
    neutral: &Plane,
    angle: f64,
) -> Result<Brep, ResurfaceError> {
    check_brep(brep, Tolerances::default()).map_err(ResurfaceError::InvalidInput)?;
    let marks: Vec<(FaceIx, ())> = faces.iter().map(|&face| (face, ())).collect();
    let marked = listed(brep, &marks)?;
    let finite = pull.x.is_finite() && pull.y.is_finite() && pull.z.is_finite();
    let Some(k) = pull.normalized().filter(|_| finite) else {
        return Err(ResurfaceError::InvalidPull);
    };
    if !angle.is_finite() || angle.abs() >= core::f64::consts::FRAC_PI_2 {
        return Err(ResurfaceError::InvalidAngle(angle));
    }
    let scale = model_scale(brep);
    let (n0, nz) = (neutral.frame().origin(), neutral.frame().z());
    vanishes(
        nz.cross(k).norm() * scale,
        scale,
        ResurfaceError::NeutralNotNormalToPull,
        n0,
    )?;
    let (sin_t, cos_t) = sincos(angle);
    // A point's foot on the neutral plane along the pull.
    let foot = |p: Vec3| p - k * (p - n0).dot(k);

    let mut new = vec![None; brep.faces.len()];
    for (index, face) in brep.faces.iter().enumerate() {
        if marked[index].is_none() {
            continue;
        }
        let face_ix = FaceIx(index);
        let sign = sense_sign(face.sense);
        let not_parallel = ResurfaceError::NotParallelToPull { face: face_ix };
        let invalid = |_| ResurfaceError::NotDraftable { face: face_ix };
        let surface = match brep.surfaces[face.surface.0] {
            BrepSurface::Plane(plane) => {
                let (o, m) = (plane.frame().origin(), plane.frame().z() * sign);
                vanishes(m.dot(k).abs() * scale, scale, not_parallel, o)?;
                let tilted = m * cos_t + k * sin_t;
                let frame = Frame::new(foot(o), tilted * sign, k.cross(m)).map_err(invalid)?;
                BrepSurface::Plane(Plane::new(frame))
            }
            BrepSurface::Cylinder(cylinder) => {
                let (o, z) = (cylinder.frame().origin(), cylinder.frame().z());
                vanishes(z.cross(k).norm() * scale, scale, not_parallel, o)?;
                if angle == 0.0 {
                    continue;
                }
                let grows = if -sign * sin_t > 0.0 { k } else { -k };
                let frame = Frame::new(foot(o), grows, cylinder.frame().x()).map_err(invalid)?;
                BrepSurface::Cone(
                    Cone::new(frame, cylinder.radius(), angle.abs()).map_err(invalid)?,
                )
            }
            _ => return Err(ResurfaceError::NotDraftable { face: face_ix }),
        };
        if angle != 0.0 {
            new[index] = Some(surface);
        }
    }
    substitute(brep, &new, &[], None)
}
