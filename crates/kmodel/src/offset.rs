//! Face offsets and shelling over the neutral [`Brep`] form.
//!
//! [`offset_faces`] moves chosen faces along their outward normals by signed
//! distances and recomputes the geometry around them. Faces and edges the
//! move uses up (a blend thinner than the wall, a closed hole, a step moved
//! flush) are taken out and their neighbours joined.
//!
//! * **Faces.** A plane shifts along its normal; a cylinder's or sphere's
//!   radius and a torus's tube radius change by the natural-normal
//!   distance; a cone keeps its axis and half-angle and its apex moves
//!   along the axis.
//!   A cone face's nappe is read from its boundary.
//! * **Edges and vertices.** The offset is a carrier substitution
//!   ([`crate::resurface`]): every edge next to a moved face becomes the
//!   meeting curve of its two new carriers nearest the old edge (coaxial
//!   surfaces of revolution meet in circles, prismatic surfaces in lines, a
//!   plane oblique to a cylinder or a cone in an ellipse, a plane through a
//!   torus's axis in its tube circles, everything else in an intersection
//!   curve), or, across a tangent junction, their contact curve; both faces
//!   of a tangent junction must move by the same distance, except that a
//!   fillet nobody listed rolls along the faces it blends, with its radius.
//!   Every vertex is solved again on its new carriers.
//!
//! [`shell`] hollows a solid: the inner solid is the same solid with every
//! kept face moved inward by the wall thickness and every open face where it
//! is, so that the cavity ends in the open faces and nowhere past them (a
//! pocket's floor or a step's tread has walls standing beyond it); the
//! result is the general Boolean difference of the solid and the inner
//! solid. [`shell_outward`] adds the walls outside instead. Where the
//! Boolean refuses, the two boundaries are sewn along the rims of the open
//! faces, once every outer face is certified clear of every inner one it
//! shares no edge with (see `sew` and `clear`). Where the walls around two
//! features run into each other, the solid they leave is combined from parts
//! whose own walls do not (see `parts`); [`offset_faces`] refuses there.
//!
//! # Decisions and refusals
//!
//! Every metric decision is a guarded three-way comparison: certified zero
//! within `EPS_ON`, certified signed beyond `EPS_OFF`, and a typed
//! [`OffsetError::AmbiguousGeometry`] in the band between: a wall within
//! the band of using up a face is refused, one exactly as thick is not.
//! Nothing invalid is returned; [`crate::resurface`] describes what is taken
//! out, how roots are certified, and what is refused. Offsets add these
//! refusals: a torus tube grown onto its own axis, and unequal offsets
//! across a tangent junction. A radius reaching zero is refused only where
//! nothing certified can close the gap, as is an edge that vanishes or
//! reverses.
//!
//! # Self-intersection
//!
//! Every offset solid is certified by [`crate::embed`] before it is
//! returned: a wall offset through an unconnected one, a boss grown into a
//! remote feature or a pocket floor pushed through the far side is refused
//! ([`OffsetError::NotEmbedded`]), and so is what cannot be decided
//! ([`OffsetError::EmbeddingUndecided`]). [`shell`] and [`shell_outward`]
//! get their inner and outer solids this way, so both operands of the
//! Boolean are embedded, and so is its result.

use kcore::tolerance::Tolerances;

use crate::boolean::{BoolOp, boolean};
use crate::brep::{Brep, EdgeIx, FaceIx};
use crate::check::check_brep;
use crate::resurface::carrier::surface_origin;
use crate::resurface::{
    cone_nappe, cut_anew, edge_samples, edge_users, face_changes, in_place, listed, model_scale,
    rolling, tangent_junction,
};

pub(crate) mod carrier;
mod clear;
pub(crate) mod parts;
mod sew;
#[cfg(test)]
mod tests;
#[cfg(test)]
mod tests_campaign;
#[cfg(test)]
mod tests_chain;
#[cfg(test)]
mod tests_shell;
#[cfg(test)]
mod tests_vanish;

/// Typed refusal of a face offset or a shell: the refusals of a carrier
/// substitution.
pub use crate::resurface::ResurfaceError as OffsetError;

/// Move each listed face along its outward normal by its signed distance.
///
/// Unlisted faces stay on their carriers; the geometry of every affected
/// edge and vertex is recomputed, and faces and edges certified to have
/// vanished are missing from the result. Lineage is kept for the faces and
/// edges that remain; a moved vertex has no source. See the
/// module documentation for the construction and the refusals.
pub fn offset_faces(brep: &Brep, offsets: &[(FaceIx, f64)]) -> Result<Brep, OffsetError> {
    let (made, _) = moved(brep, offsets, true)?;
    Ok(made)
}

/// The solid with faces moved, and the face of it each input face became.
type Moved = (Brep, Vec<Option<FaceIx>>);

/// [`offset_faces`]; `anew`: whether a feature that leaves its faces may be
/// cut anew, which keeps no track of faces.
fn moved(brep: &Brep, offsets: &[(FaceIx, f64)], anew: bool) -> Result<Moved, OffsetError> {
    check_brep(brep, Tolerances::default()).map_err(OffsetError::InvalidInput)?;
    crate::resurface::refuse_splines(brep)?;
    let distances = listed(brep, offsets)?;
    if let Some(&(_, bad)) = offsets.iter().find(|(_, d)| !d.is_finite()) {
        return Err(OffsetError::InvalidDistance(bad));
    }
    let scale = model_scale(brep);
    let mut new = vec![None; brep.faces.len()];
    let mut collapsed = Vec::new();
    for (index, face) in brep.faces.iter().enumerate() {
        let offset = distances[index].unwrap_or(0.0);
        if offset == 0.0 {
            continue;
        }
        let old = brep.surfaces[face.surface.0];
        let sign = crate::resurface::sense_sign(face.sense);
        let nappe = cone_nappe(brep, FaceIx(index), scale)?.unwrap_or(1.0);
        new[index] = Some(
            match carrier::move_surface(&old, offset * sign, nappe, scale) {
                carrier::Moved::Surface(surface) => surface,
                carrier::Moved::Collapsed => {
                    collapsed.push(FaceIx(index));
                    continue;
                }
                carrier::Moved::SelfMeeting => {
                    return Err(OffsetError::SurfaceCollapses {
                        face: FaceIx(index),
                    });
                }
                carrier::Moved::Ambiguous => {
                    return Err(OffsetError::AmbiguousGeometry {
                        predicate: "radius of a moved face",
                        at: surface_origin(&old).to_array(),
                    });
                }
            },
        );
    }
    // A fillet nobody listed follows the faces it blends. Any other tangent
    // junction stays tangent only when both faces move alike.
    let listed = new.clone();
    let new = rolling::follow(brep, &new, &collapsed, None);
    let rolled = |f: FaceIx| new[f.0].is_some() && listed[f.0].is_none();
    let changes = face_changes(brep, &new, None);
    for (index, (edge, [a, b])) in brep.edges.iter().zip(edge_users(brep)).enumerate() {
        let (da, db) = (distances[a.0].unwrap_or(0.0), distances[b.0].unwrap_or(0.0));
        let faces = [&changes[a.0], &changes[b.0]];
        if da != db
            && !rolled(a)
            && !rolled(b)
            && tangent_junction(EdgeIx(index), &edge_samples(brep, edge), faces)?
        {
            return Err(OffsetError::UnequalTangentOffsets {
                edge: EdgeIx(index),
            });
        }
    }
    in_place(brep, &listed, &collapsed, None).or_else(|refusal| match anew {
        true => cut_anew(brep, &listed, &collapsed, None, refusal),
        false => Err(refusal),
    })
}

/// Validated shell inputs: the per-face open flags.
fn shell_faces(brep: &Brep, open: &[FaceIx], thickness: f64) -> Result<Vec<bool>, OffsetError> {
    if !thickness.is_finite() || thickness <= 0.0 {
        return Err(OffsetError::InvalidDistance(thickness));
    }
    let mut flags = vec![false; brep.faces.len()];
    for &face in open {
        match flags.get_mut(face.0) {
            None => return Err(OffsetError::UnknownFace(face)),
            Some(true) => return Err(OffsetError::DuplicateFace(face)),
            Some(flag) => *flag = true,
        }
    }
    if flags.iter().all(|&flag| flag) {
        return Err(OffsetError::NothingLeft);
    }
    Ok(flags)
}

/// The offsets of every face that is not open, by `distance`.
fn kept(flags: &[bool], distance: f64) -> Vec<(FaceIx, f64)> {
    let faces = flags.iter().enumerate().filter(|&(_, &open)| !open);
    faces.map(|(index, _)| (FaceIx(index), distance)).collect()
}

/// Hollow a solid, leaving walls of `thickness` inside its boundary and
/// removing the `open` faces; with no open face the cavity is closed.
///
/// The inner solid is [`offset_faces`] with every kept face moved inward
/// by `thickness` and every open face in place, and the wall is the general
/// Boolean difference of `brep` and the inner solid. Where the
/// engine refuses, because carriers of the two sides meet in curves it does
/// not represent although the faces keep the wall's distance, the wall is
/// sewn along the open faces instead, if the two sides are certified clear
/// of each other.
pub fn shell(brep: &Brep, open: &[FaceIx], thickness: f64) -> Result<Brep, OffsetError> {
    let flags = shell_faces(brep, open, thickness)?;
    let (inner, to) = walled(brep, &kept(&flags, -thickness))?;
    wall(brep, &inner, || {
        let lids = open.iter().map(|&f| Some((f, to[f.0]?)));
        sew::sew(brep, &inner, &lids.collect::<Option<Vec<_>>>()?)
    })
}

/// The solid with all of `moves` made, and the face of it each face became;
/// where walls run into each other, combined from parts, which leaves no
/// such correspondence.
fn walled(brep: &Brep, moves: &[(FaceIx, f64)]) -> Result<Moved, OffsetError> {
    moved(brep, moves, false).or_else(|refusal| match parts::combined(brep, moves, &refusal)? {
        Some(whole) => Ok((whole, vec![None; brep.faces.len()])),
        None => moved(brep, moves, true),
    })
}

/// The wall between two nested solids: their Boolean difference, or what
/// `sewn` makes of them where the engine refuses. A difference that is not
/// smaller by exactly the volume of `inner` says that `inner` is not inside.
fn wall(
    outer: &Brep,
    inner: &Brep,
    sewn: impl FnOnce() -> Option<Brep>,
) -> Result<Brep, OffsetError> {
    let wall = match boolean(outer, inner, BoolOp::Subtract) {
        Ok(wall) => wall,
        Err(refusal) => return sewn().ok_or(OffsetError::Boolean(refusal)),
    };
    let volume = |b: &Brep| crate::measure::volume(b).map_err(|_| OffsetError::VolumeNotPositive);
    let (whole, hollow) = (volume(outer)?, volume(inner)?);
    let gap = volume(&wall)? - (whole - hollow);
    if gap.is_nan() || gap.abs() > 1e-9 * whole {
        return Err(OffsetError::VolumeNotPositive);
    }
    Ok(wall)
}

/// Hollow-wall a solid outward: walls of `thickness` outside its boundary,
/// with the `open` faces removed and the solid itself the cavity.
///
/// The outer solid is [`offset_faces`] with every kept face moved outward
/// by `thickness` and every open face in place; the subtracted solid is
/// `brep` itself, which reaches the open faces and ends there. Where the
/// engine refuses, the wall is sewn as in [`shell`].
pub fn shell_outward(brep: &Brep, open: &[FaceIx], thickness: f64) -> Result<Brep, OffsetError> {
    let flags = shell_faces(brep, open, thickness)?;
    let (outer, to) = walled(brep, &kept(&flags, thickness))?;
    wall(&outer, brep, || {
        let lids = open.iter().map(|&f| Some((to[f.0]?, f)));
        sew::sew(&outer, brep, &lids.collect::<Option<Vec<_>>>()?)
    })
}
