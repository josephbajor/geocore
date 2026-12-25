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
//! * **Edges.** An edge between transversally meeting faces becomes the
//!   meeting curve of the moved faces (coaxial surfaces of revolution meet
//!   in circles, prismatic surfaces in lines, a plane oblique to a cylinder
//!   in an ellipse; see [`meet`]). Where two faces meet tangentially (a
//!   fillet running into a plane or a cylinder) there is no intersection to
//!   take: the edge's own curve moves along the common normal, and both
//!   faces must move by the same distance there.
//! * **Vertices.** A vertex becomes the meeting point of its edges (see
//!   [`vertex`]).
//!
//! [`shell`] hollows a solid: the inner solid is the same solid with every
//! kept face moved inward by the wall thickness and every open face moved
//! outward by it, so that the cavity breaks through the open faces; the
//! result is the general Boolean difference of the solid and the inner
//! solid. [`shell_outward`] adds the walls outside instead.
//!
//! # Decisions and refusals
//!
//! Every metric decision is a guarded three-way comparison (see
//! [`carrier::decide`]): certified zero within `EPS_ON`, certified signed
//! beyond `EPS_OFF`, and a typed [`OffsetError::AmbiguousGeometry`] in the
//! band between. Nothing invalid is returned. Refused, each with its own
//! variant: a radius reaching zero or a torus tube its spine; an edge whose
//! length or arc vanishes, or whose ends overtake each other; faces that no
//! longer meet; a vertex whose faces no longer pass through one point; a
//! meeting curve outside lines, circles and ellipses; unequal offsets
//! across a tangent junction; a face whose signed area or a solid whose
//! volume is no longer positive; and a result that fails [`check_brep`].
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
//! edge or vertex (reversal, collapse, splitting) and in the sign of each
//! face's area and the solid's volume. **Global** self-intersection is not
//! detected: two faces that share no edge or vertex may pass through each
//! other — a wall offset through an opposite, unconnected wall of a thin
//! U-section, a boss grown into a remote feature, or a face swept across an
//! inner loop of another face — and the result then still satisfies
//! [`check_brep`] but is not an embedded solid. [`shell`] inherits this for
//! its inner solid; the Boolean then operates on a self-intersecting
//! operand and its result is not meaningful.

use core::fmt;

use kcore::tolerance::Tolerances;
use ktopo::entity::Sense;

use crate::boolean::{BoolOp, BooleanError, boolean};
use crate::brep::{Brep, BrepEdge, BrepFace, BrepSurface, EdgeIx, FaceIx, SurfaceIx, VertexIx};
use crate::check::{BrepCheckError, check_brep};

mod carrier;
mod meet;
#[cfg(test)]
mod tests;
#[cfg(test)]
mod tests_shell;
mod vertex;

/// Typed refusal of a face offset or a shell.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum OffsetError {
    /// The input violates the neutral-form conventions.
    InvalidInput(BrepCheckError),
    /// A listed face is not a face of the input.
    UnknownFace(FaceIx),
    /// A face is listed twice.
    DuplicateFace(FaceIx),
    /// An offset distance is not finite, or a wall thickness is not
    /// positive and finite.
    InvalidDistance(f64),
    /// Every face of the solid is open: no wall would remain.
    NothingLeft,
    /// A face's carrier vanishes: a radius reaches zero, or a torus tube
    /// reaches its spine.
    SurfaceCollapses {
        /// The face whose carrier vanishes.
        face: FaceIx,
    },
    /// An edge's length, arc or circle radius vanishes.
    EdgeCollapses {
        /// The vanishing edge.
        edge: EdgeIx,
    },
    /// An edge's ends overtake each other: the edge would reverse.
    EdgeReverses {
        /// The reversing edge.
        edge: EdgeIx,
    },
    /// The faces of a tangent junction move by different distances, so the
    /// junction cannot stay an edge of both.
    UnequalTangentOffsets {
        /// The tangent edge.
        edge: EdgeIx,
    },
    /// The moved faces of an edge meet in a curve outside lines, circles
    /// and ellipses (or a tangent junction offset leaves them).
    NonRepresentableMeeting {
        /// The edge.
        edge: EdgeIx,
        /// What makes the meeting curve unrepresentable.
        what: &'static str,
    },
    /// The moved faces of an edge no longer meet.
    FacesNoLongerMeet {
        /// The edge.
        edge: EdgeIx,
    },
    /// The moved faces around a vertex no longer pass through one point.
    VertexUnresolved {
        /// The vertex.
        vertex: VertexIx,
    },
    /// A face's signed area is no longer positive: its loops reversed.
    FaceInverted {
        /// The inverted face.
        face: FaceIx,
    },
    /// The result's enclosed volume is no longer positive.
    VolumeNotPositive,
    /// A guarded comparison landed in the guard band.
    AmbiguousGeometry {
        /// The undecided predicate.
        predicate: &'static str,
        /// A model-space point near the ambiguity.
        at: [f64; 3],
    },
    /// The assembled result violates the neutral-form conventions.
    InvalidResult(BrepCheckError),
    /// The Boolean difference that hollows the solid refused.
    Boolean(BooleanError),
}

impl fmt::Display for OffsetError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "face offset refused: {self:?}")
    }
}

impl std::error::Error for OffsetError {}

/// One face's carrier before and after the move.
#[derive(Debug, Clone, Copy)]
struct FaceMove {
    /// Old carrier.
    old: BrepSurface,
    /// Moved carrier.
    new: BrepSurface,
    /// `+1` when the outward normal is the natural normal, `-1` otherwise.
    sign: f64,
    /// Signed outward distance.
    offset: f64,
}

fn sense_sign(sense: Sense) -> f64 {
    match sense {
        Sense::Forward => 1.0,
        Sense::Reversed => -1.0,
    }
}

/// Per-face outward distances from a list, refusing unknown and repeated
/// faces and non-finite distances.
fn face_distances(brep: &Brep, offsets: &[(FaceIx, f64)]) -> Result<Vec<f64>, OffsetError> {
    let mut distances = vec![0.0; brep.faces.len()];
    let mut seen = vec![false; brep.faces.len()];
    for &(face, distance) in offsets {
        if face.0 >= brep.faces.len() {
            return Err(OffsetError::UnknownFace(face));
        }
        if seen[face.0] {
            return Err(OffsetError::DuplicateFace(face));
        }
        if !distance.is_finite() {
            return Err(OffsetError::InvalidDistance(distance));
        }
        seen[face.0] = true;
        distances[face.0] = distance;
    }
    Ok(distances)
}

/// Model scale for rounding guards: the largest coordinate or radius.
fn model_scale(brep: &Brep) -> f64 {
    let vertices = brep.vertices.iter().map(|v| v.point.norm());
    let surfaces = brep.surfaces.iter().map(carrier::surface_extent);
    vertices.chain(surfaces).fold(1.0, f64::max)
}

/// The two faces using each edge (the input is checked to be manifold).
fn edge_users(brep: &Brep) -> Vec<[FaceIx; 2]> {
    let mut users = vec![Vec::with_capacity(2); brep.edges.len()];
    for (index, face) in brep.faces.iter().enumerate() {
        for boundary in &face.loops {
            for edge_use in &boundary.uses {
                users[edge_use.edge.0].push(FaceIx(index));
            }
        }
    }
    users
        .into_iter()
        .map(|faces| match faces[..] {
            [a, b] => [a, b],
            _ => [FaceIx(0), FaceIx(0)],
        })
        .collect()
}

/// Three points along an old edge: its ends and middle, or a ring's thirds.
fn edge_samples(brep: &Brep, edge: &BrepEdge) -> Vec<kgeom::vec::Vec3> {
    let curve = &brep.curves[edge.curve.0];
    let parameters = match edge.span {
        crate::brep::EdgeSpan::Bounded { range, .. } => {
            [range.0, 0.5 * (range.0 + range.1), range.1]
        }
        crate::brep::EdgeSpan::Ring => {
            let third = core::f64::consts::TAU / 3.0;
            [0.0, third, 2.0 * third]
        }
    };
    parameters
        .iter()
        .map(|&t| carrier::curve_eval(curve, t).0)
        .collect()
}

/// Move each listed face along its outward normal by its signed distance.
///
/// Unlisted faces stay on their carriers; the topology is unchanged and
/// the geometry of every affected edge and vertex is recomputed. Lineage
/// is kept for faces and edges; a moved vertex has no source. See the
/// module documentation for the construction, the refusals and the
/// self-intersection that is not detected.
pub fn offset_faces(brep: &Brep, offsets: &[(FaceIx, f64)]) -> Result<Brep, OffsetError> {
    let tolerances = Tolerances::default();
    check_brep(brep, tolerances).map_err(OffsetError::InvalidInput)?;
    let distances = face_distances(brep, offsets)?;
    let scale = model_scale(brep);

    let mut moves = Vec::with_capacity(brep.faces.len());
    for (index, face) in brep.faces.iter().enumerate() {
        let old = brep.surfaces[face.surface.0];
        let sign = sense_sign(face.sense);
        let offset = distances[index];
        let new = if offset == 0.0 {
            old
        } else {
            match carrier::move_surface(&old, offset * sign, scale) {
                carrier::Moved::Surface(surface) => surface,
                carrier::Moved::Collapsed => {
                    return Err(OffsetError::SurfaceCollapses {
                        face: FaceIx(index),
                    });
                }
                carrier::Moved::Ambiguous => {
                    return Err(OffsetError::AmbiguousGeometry {
                        predicate: "radius of a moved face",
                        at: carrier::surface_origin(&old).to_array(),
                    });
                }
            }
        };
        moves.push(FaceMove {
            old,
            new,
            sign,
            offset,
        });
    }

    let users = edge_users(brep);
    let mut curves = Vec::with_capacity(brep.edges.len());
    for (index, edge) in brep.edges.iter().enumerate() {
        let old = brep.curves[edge.curve.0];
        let [a, b] = users[index];
        if moves[a.0].offset == 0.0 && moves[b.0].offset == 0.0 {
            curves.push(old);
            continue;
        }
        let samples = edge_samples(brep, edge);
        curves.push(meet::edge_curve(
            EdgeIx(index),
            &old,
            &samples,
            [&moves[a.0], &moves[b.0]],
            scale,
        )?);
    }

    let moving = vertex::Moving {
        brep,
        users: &users,
        moves: &moves,
        curves: &curves,
        scale,
    };
    let vertices = vertex::vertices(&moving)?;
    let mut edges = Vec::with_capacity(brep.edges.len());
    for (index, edge) in brep.edges.iter().enumerate() {
        edges.push(BrepEdge {
            curve: crate::brep::CurveIx(index),
            span: vertex::span(&moving, index, edge, &vertices)?,
            sources: edge.sources.clone(),
        });
    }
    let faces = brep
        .faces
        .iter()
        .enumerate()
        .map(|(index, face)| BrepFace {
            surface: SurfaceIx(index),
            sense: face.sense,
            loops: face.loops.clone(),
            sources: face.sources.clone(),
        })
        .collect();
    let out = Brep {
        surfaces: moves.iter().map(|m| m.new).collect(),
        curves,
        vertices,
        edges,
        faces,
        solids: brep.solids.clone(),
    };
    check_brep(&out, tolerances).map_err(OffsetError::InvalidResult)?;
    orientation(&out, scale)?;
    Ok(out)
}

/// Every face keeps a positive signed area and the solid a positive volume.
fn orientation(brep: &Brep, scale: f64) -> Result<(), OffsetError> {
    let floor = 1e-12 * scale * scale;
    let mut volume = 0.0;
    for index in 0..brep.faces.len() {
        let face = FaceIx(index);
        let terms = crate::measure::face_terms(brep, index)
            .map_err(|_| OffsetError::FaceInverted { face })?;
        if terms.area.is_nan() || terms.area <= floor {
            return Err(OffsetError::FaceInverted { face });
        }
        volume += terms.volume;
    }
    if volume.is_nan() || volume <= floor * scale {
        return Err(OffsetError::VolumeNotPositive);
    }
    Ok(())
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
