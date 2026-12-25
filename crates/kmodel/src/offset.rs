//! Face offsets and shelling over the neutral [`Brep`] form.
//!
//! [`offset_faces`] moves chosen faces along their outward normals by signed
//! distances and keeps the topology: every face keeps its loops and every
//! edge and vertex its incidences, while the geometry is recomputed.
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
//!   torus's axis in its tube circles), or, across a tangent junction, their
//!   contact curve; both faces of a tangent junction must move by the same
//!   distance. Every vertex is solved again on its new carriers.
//!
//! [`shell`] hollows a solid: the inner solid is the same solid with every
//! kept face moved inward by the wall thickness and every open face moved
//! outward by it, so that the cavity breaks through the open faces; the
//! result is the general Boolean difference of the solid and the inner
//! solid. [`shell_outward`] adds the walls outside instead.
//!
//! # Decisions and refusals
//!
//! Every metric decision is a guarded three-way comparison: certified zero
//! within `EPS_ON`, certified signed beyond `EPS_OFF`, and a typed
//! [`OffsetError::AmbiguousGeometry`] in the band between. Nothing invalid is returned. Refused, each with its own
//! variant: a radius reaching zero or a torus tube its spine; an edge whose
//! length or arc vanishes, or whose ends overtake each other; faces that no
//! longer meet; a vertex whose faces no longer pass through one point; a
//! meeting curve outside lines, circles and ellipses; unequal offsets
//! across a tangent junction; a cone face reaching its apex; a face whose
//! signed area or a solid whose volume is no longer positive; and a result
//! that fails [`check_brep`] or [`crate::check::check_orientation`].
//!
//! Where several meeting curves exist, the one nearest the old edge must be
//! certified nearer than every other. A moved vertex is the root Newton
//! reaches from the old vertex along the most transverse edge and face, and
//! it is then certified on every face and edge carrier around the vertex;
//! that no other such root lies nearer is not separately certified. A wrong
//! root shows as a reversed span (the old midpoint must stay inside every
//! moved arc), a failed [`check_brep`], or a non-positive face area.
//!
//! # What is not detected
//!
//! Self-intersection is detected only where it shows locally: at a moved
//! edge or vertex (reversal, collapse, splitting), where the loops of a
//! planar face cross or leave each other, and in the sign of each face's
//! area and the solid's volume. **Global** self-intersection is not
//! detected: two faces that share no edge or vertex may pass through each
//! other — a wall offset through an opposite, unconnected wall of a thin
//! U-section, a boss grown into a remote feature, a pocket floor pushed
//! through the far side — and the result then still satisfies
//! [`check_brep`] but is not an embedded solid. [`shell`] inherits this for
//! its inner solid; the Boolean then operates on a self-intersecting
//! operand and its result is not meaningful.

use kcore::tolerance::Tolerances;

use crate::boolean::{BoolOp, boolean};
use crate::brep::{Brep, EdgeIx, FaceIx};
use crate::check::check_brep;
use crate::resurface::carrier::surface_origin;
use crate::resurface::{
    cone_nappe, edge_samples, edge_users, face_changes, listed, model_scale, substitute,
    tangent_junction,
};

mod carrier;
#[cfg(test)]
mod tests;
#[cfg(test)]
mod tests_shell;

/// Typed refusal of a face offset or a shell: the refusals of a carrier
/// substitution.
pub use crate::resurface::ResurfaceError as OffsetError;

/// Move each listed face along its outward normal by its signed distance.
///
/// Unlisted faces stay on their carriers; the topology is unchanged and
/// the geometry of every affected edge and vertex is recomputed. Lineage
/// is kept for faces and edges; a moved vertex has no source. See the
/// module documentation for the construction, the refusals and the
/// self-intersection that is not detected.
pub fn offset_faces(brep: &Brep, offsets: &[(FaceIx, f64)]) -> Result<Brep, OffsetError> {
    check_brep(brep, Tolerances::default()).map_err(OffsetError::InvalidInput)?;
    let distances = listed(brep, offsets)?;
    if let Some(&(_, bad)) = offsets.iter().find(|(_, d)| !d.is_finite()) {
        return Err(OffsetError::InvalidDistance(bad));
    }
    let scale = model_scale(brep);
    let mut new = vec![None; brep.faces.len()];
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
    // A tangent junction stays tangent only when both faces move alike.
    let changes = face_changes(brep, &new);
    for (index, (edge, [a, b])) in brep.edges.iter().zip(edge_users(brep)).enumerate() {
        let (da, db) = (distances[a.0].unwrap_or(0.0), distances[b.0].unwrap_or(0.0));
        let faces = [&changes[a.0], &changes[b.0]];
        if da != db && tangent_junction(EdgeIx(index), &edge_samples(brep, edge), faces)? {
            return Err(OffsetError::UnequalTangentOffsets {
                edge: EdgeIx(index),
            });
        }
    }
    substitute(brep, &new, None)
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

/// Hollow a solid, leaving walls of `thickness` inside its boundary and
/// removing the `open` faces; with no open face the cavity is closed.
///
/// The inner solid is [`offset_faces`] with every kept face moved inward
/// by `thickness` and every open face outward by it; the result is the
/// general Boolean difference of `brep` and the inner solid.
pub fn shell(brep: &Brep, open: &[FaceIx], thickness: f64) -> Result<Brep, OffsetError> {
    let flags = shell_faces(brep, open, thickness)?;
    let offsets: Vec<(FaceIx, f64)> = flags
        .iter()
        .enumerate()
        .map(|(index, &is_open)| {
            let distance = if is_open { thickness } else { -thickness };
            (FaceIx(index), distance)
        })
        .collect();
    let inner = offset_faces(brep, &offsets)?;
    boolean(brep, &inner, BoolOp::Subtract).map_err(OffsetError::Boolean)
}

/// Hollow-wall a solid outward: walls of `thickness` outside its boundary,
/// with the `open` faces removed and the solid itself the cavity.
///
/// The outer solid is [`offset_faces`] with every kept face moved outward
/// by `thickness`; the subtracted solid is `brep` with every open face
/// moved outward by it, so the cavity breaks through the open faces.
pub fn shell_outward(brep: &Brep, open: &[FaceIx], thickness: f64) -> Result<Brep, OffsetError> {
    let flags = shell_faces(brep, open, thickness)?;
    let grow: Vec<(FaceIx, f64)> = flags
        .iter()
        .enumerate()
        .filter(|&(_, &is_open)| !is_open)
        .map(|(index, _)| (FaceIx(index), thickness))
        .collect();
    let breach: Vec<(FaceIx, f64)> = open.iter().map(|&face| (face, thickness)).collect();
    let outer = offset_faces(brep, &grow)?;
    let inner = offset_faces(brep, &breach)?;
    boolean(&outer, &inner, BoolOp::Subtract).map_err(OffsetError::Boolean)
}
