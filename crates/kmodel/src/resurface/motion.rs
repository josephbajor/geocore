//! Rigid face motions and single-face replacement.

use kcore::tolerance::Tolerances;

use super::{ResurfaceError, listed, resurface, substitute};
use crate::brep::{Brep, BrepSurface, FaceIx};
use crate::check::check_brep;
use crate::transform::{Transform, transform};

/// Move the carriers of the listed faces by one rigid motion.
///
/// Translating a boss, a hole or a pocket floor along a plate, or rotating
/// a slot, keeps the topology: every edge and vertex next to a moved face
/// is solved again from the moved carriers, guided by the motion (the image
/// of the old edge picks among candidate curves). Only rigid motions are
/// accepted ([`ResurfaceError::NotRigid`]); the refusals of
/// [`super::resurface`] apply.
pub fn move_faces(
    brep: &Brep,
    faces: &[FaceIx],
    motion: &Transform,
) -> Result<Brep, ResurfaceError> {
    check_brep(brep, Tolerances::default()).map_err(ResurfaceError::InvalidInput)?;
    let marks: Vec<(FaceIx, ())> = faces.iter().map(|&face| (face, ())).collect();
    let marked = listed(brep, &marks)?;
    if !motion.is_rigid() {
        return Err(ResurfaceError::NotRigid);
    }
    // Table order is preserved by the transform, so surface `s` of the
    // image is the image of surface `s`.
    let image = transform(brep, motion).map_err(ResurfaceError::InvalidMotion)?;
    let new: Vec<Option<BrepSurface>> = brep
        .faces
        .iter()
        .zip(&marked)
        .map(|(face, mark)| mark.map(|()| image.surfaces[face.surface.0]))
        .collect();
    substitute(brep, &new, Some(motion))
}

/// Replace one face's carrier by `surface`, of the same or another class,
/// facing the same way (see [`super::resurface`]).
pub fn replace_face(
    brep: &Brep,
    face: FaceIx,
    surface: BrepSurface,
) -> Result<Brep, ResurfaceError> {
    resurface(brep, &[(face, surface)])
}
