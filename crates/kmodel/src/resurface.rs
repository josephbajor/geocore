//! Carrier substitution over the neutral [`Brep`] form.
//!
//! [`resurface`] replaces the carrier surfaces of chosen faces and keeps the
//! topology: every face keeps its loops and every edge and vertex its
//! incidences, while the geometry of every edge and vertex next to a changed
//! face is solved again from the new carriers. It is the one mechanism
//! behind every topology-preserving local operation:
//!
//! * [`crate::offset::offset_faces`] and [`crate::offset::shell`]: each
//!   carrier replaced by its offset surface;
//! * [`draft_faces`]: walls parallel to a pull direction tilted about their
//!   line on a neutral plane, cylinders along the pull turned into cones;
//! * [`move_faces`]: carriers moved by one rigid motion;
//! * [`replace_face`]: one carrier replaced by a given surface of any class.
//!
//! # Orientation convention
//!
//! A changed face keeps its [`crate::brep::BrepFace::sense`]: the new
//! carrier's natural normal, taken with that sense, must point out of the
//! material, as the old one did. A plane supplied the other way round
//! reverses the face's area ([`ResurfaceError::FaceInverted`]). On a closed
//! carrier the same loops bound two regions, both of positive area, so a
//! new sphere or torus must also keep its outward normal within a right
//! angle of the old one along every edge
//! ([`ResurfaceError::FacesOtherWay`]). It follows that a flat top can be
//! replaced by a dome but not by a dish, whose sense would have to change.
//!
//! # Edges
//!
//! Each edge next to a changed face becomes the meeting curve of its two
//! new carriers nearest (the image of) the old edge, decided from the new
//! carriers alone (see `meet` for the configurations and what they
//! return): a transversal meeting curve where the carriers cross, the
//! contact curve where they touch. The old junction is classified from the
//! old carriers' normals along the old edge; a junction that was tangent
//! and whose new carriers cross or miss is refused
//! ([`ResurfaceError::TangencyLost`]), and one that was transversal and
//! whose new carriers touch is refused ([`ResurfaceError::TangencyGained`]).
//! A closed edge must stay on a closed curve.
//!
//! # Vertices
//!
//! A vertex becomes the meeting point of its edges (see `vertex`); it is
//! certified on every carrier and edge curve around it.
//!
//! # Decisions and refusals
//!
//! Every metric decision is a guarded three-way comparison
//! (`carrier::decide`): certified zero within `EPS_ON`, certified signed
//! beyond `EPS_OFF`, and a typed [`ResurfaceError::AmbiguousGeometry`] in
//! the band. Nothing invalid is returned: an edge whose length or arc
//! vanishes or reverses, faces that stop meeting, a vertex whose faces stop
//! passing through one point, a cone face reaching its apex, a face whose
//! signed area or a solid whose volume is no longer positive, and a result
//! that fails [`check_brep`] or [`check_orientation`] are refused, each with
//! its own variant.
//!
//! # What is not detected
//!
//! Self-intersection is detected only where it shows locally: at a moved
//! edge or vertex (reversal, collapse, splitting), in the plane of a
//! planar face whose loops cross or leave each other (see `embed`), in
//! the sign of each face's area and each shell's volume, and by
//! [`check_orientation`].
//! **Global** self-intersection is not detected: two faces that share no
//! edge or vertex may pass through each other — a wall moved through an
//! opposite, unconnected wall of a thin U-section, a boss grown or moved
//! into a remote feature, a blind hole deepened through the far side — and
//! the result then still satisfies [`check_brep`] but is not an
//! embedded solid. A moved vertex is certified on its carriers but not as
//! the nearest such point.

use core::fmt;

use kcore::tolerance::Tolerances;
use kgeom::vec::Vec3;
use ktopo::entity::Sense;

use crate::boolean::BooleanError;
use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepSurface, CurveIx, EdgeIx, EdgeSpan, FaceIx, SurfaceIx,
    VertexIx,
};
use crate::check::{BrepCheckError, check_brep, check_orientation};
use crate::numeric::{ANGLE_DISTINCT, ANGLE_TIE, GRAZE_COSINE, Side};
use crate::transform::{Transform, TransformError};

pub(crate) mod carrier;
mod draft;
mod embed;
mod meet;
mod motion;
mod section;
#[cfg(test)]
mod tests;
#[cfg(test)]
mod tests_conic;
#[cfg(test)]
mod tests_draft;
#[cfg(test)]
mod tests_motion;
mod vertex;

pub use draft::draft_faces;
pub use motion::{move_faces, replace_face};

use carrier::{ambiguous, curve_eval, decide, distance, project};

/// Typed refusal of a carrier substitution and the operations built on it.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ResurfaceError {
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
    /// A draft's pull direction is zero or not finite.
    InvalidPull,
    /// A draft angle is not finite or not inside `(−π/2, π/2)`.
    InvalidAngle(f64),
    /// A draft's neutral plane is not normal to the pull direction.
    NeutralNotNormalToPull,
    /// A drafted face is not parallel to the pull direction (a plane whose
    /// normal is not normal to it, a cylinder whose axis is not along it).
    NotParallelToPull {
        /// The face.
        face: FaceIx,
    },
    /// A drafted face lies on a carrier that cannot be drafted (a sphere,
    /// torus or cone).
    NotDraftable {
        /// The face.
        face: FaceIx,
    },
    /// A face motion is not a rigid motion (it scales or reflects).
    NotRigid,
    /// A face motion's image is not representable.
    InvalidMotion(TransformError),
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
    /// The faces of a tangent junction move by different offsets, so the
    /// junction cannot stay an edge of both.
    UnequalTangentOffsets {
        /// The tangent edge.
        edge: EdgeIx,
    },
    /// The edge was a tangent junction and the new carriers cross or miss
    /// along it.
    TangencyLost {
        /// The edge.
        edge: EdgeIx,
    },
    /// The edge was a transversal junction and the new carriers touch
    /// along it.
    TangencyGained {
        /// The edge.
        edge: EdgeIx,
    },
    /// The new carriers of an edge meet in a curve outside lines, circles
    /// and ellipses, or coincide.
    NonRepresentableMeeting {
        /// The edge.
        edge: EdgeIx,
        /// What makes the meeting curve unrepresentable.
        what: &'static str,
    },
    /// The new carriers of an edge no longer meet.
    FacesNoLongerMeet {
        /// The edge.
        edge: EdgeIx,
    },
    /// The new carriers around a vertex no longer pass through one point.
    VertexUnresolved {
        /// The vertex.
        vertex: VertexIx,
    },
    /// A cone face would reach or cross its carrier's apex.
    ApexInFace {
        /// The face.
        face: FaceIx,
    },
    /// A sphere or torus was supplied as the new carrier of a face it does
    /// not face the way of: along an edge its outward normal turns away
    /// from the old one (a dish offered where the convention reads a ball).
    FacesOtherWay {
        /// The face.
        face: FaceIx,
    },
    /// The boundary of a planar face would cross itself, or one of its
    /// holes would leave it (a hole moved over the edge of its plate).
    BoundaryCrosses {
        /// The face.
        face: FaceIx,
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

impl fmt::Display for ResurfaceError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "carrier substitution refused: {self:?}")
    }
}

impl std::error::Error for ResurfaceError {}

/// One face's carrier before and after the substitution.
#[derive(Debug, Clone, Copy)]
pub(crate) struct FaceChange {
    /// Old carrier.
    pub(crate) old: BrepSurface,
    /// New carrier.
    pub(crate) new: BrepSurface,
    /// `+1` when the outward normal is the natural normal, `-1` otherwise.
    pub(crate) sign: f64,
    /// Whether the carrier was substituted.
    pub(crate) changed: bool,
}

/// Where the old geometry next to changed faces is expected to go: the
/// rigid motion of [`move_faces`], or the identity.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Hint(Option<Transform>);

impl Hint {
    pub(crate) fn point(&self, p: Vec3) -> Vec3 {
        self.0.as_ref().map_or(p, |t| t.point(p))
    }

    pub(crate) fn vector(&self, v: Vec3) -> Vec3 {
        self.0.as_ref().map_or(v, |t| t.vector(v))
    }
}

pub(crate) fn sense_sign(sense: Sense) -> f64 {
    match sense {
        Sense::Forward => 1.0,
        Sense::Reversed => -1.0,
    }
}

/// Per-face values from a list, refusing unknown and repeated faces.
pub(crate) fn listed<T: Copy>(
    brep: &Brep,
    items: &[(FaceIx, T)],
) -> Result<Vec<Option<T>>, ResurfaceError> {
    let mut values = vec![None; brep.faces.len()];
    for &(face, value) in items {
        match values.get_mut(face.0) {
            None => return Err(ResurfaceError::UnknownFace(face)),
            Some(Some(_)) => return Err(ResurfaceError::DuplicateFace(face)),
            Some(slot) => *slot = Some(value),
        }
    }
    Ok(values)
}

/// Model scale for rounding guards: the largest coordinate or radius.
pub(crate) fn model_scale(brep: &Brep) -> f64 {
    let vertices = brep.vertices.iter().map(|v| v.point.norm());
    let surfaces = brep.surfaces.iter().map(carrier::surface_extent);
    vertices.chain(surfaces).fold(1.0, f64::max)
}

/// The two faces using each edge (the input is checked to be manifold).
pub(crate) fn edge_users(brep: &Brep) -> Vec<[FaceIx; 2]> {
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

/// Edge parameters to sample: its ends and middle, or a ring's thirds.
fn sample_parameters(edge: &BrepEdge) -> [f64; 3] {
    match edge.span {
        EdgeSpan::Bounded { range, .. } => [range.0, 0.5 * (range.0 + range.1), range.1],
        EdgeSpan::Ring => {
            let third = core::f64::consts::TAU / 3.0;
            [0.0, third, 2.0 * third]
        }
    }
}

/// Three points along an old edge: its ends and middle, or a ring's thirds.
pub(crate) fn edge_samples(brep: &Brep, edge: &BrepEdge) -> [Vec3; 3] {
    let curve = &brep.curves[edge.curve.0];
    sample_parameters(edge).map(|t| curve_eval(curve, t).0)
}

/// Outward normal of a face at `p` on its old carrier.
fn outward(face: &FaceChange, p: Vec3) -> Result<Vec3, ResurfaceError> {
    distance(&face.old, p)
        .map(|(_, n)| n * face.sign)
        .ok_or_else(|| ambiguous("face normal on a carrier axis", p))
}

/// Whether the old junction along an edge is tangent (`true`) or
/// transversal (`false`), from the old outward normals at the samples.
pub(crate) fn tangent_junction(
    edge: EdgeIx,
    samples: &[Vec3],
    faces: [&FaceChange; 2],
) -> Result<bool, ResurfaceError> {
    let (mut tangent, mut transverse) = (false, false);
    for &p in samples {
        let (na, nb) = (outward(faces[0], p)?, outward(faces[1], p)?);
        let deviation = (na - nb).norm();
        if deviation <= ANGLE_TIE {
            tangent = true;
        } else if deviation >= ANGLE_DISTINCT {
            if (na + nb).norm() < ANGLE_DISTINCT {
                return Err(ResurfaceError::NonRepresentableMeeting {
                    edge,
                    what: "the faces fold back onto each other",
                });
            }
            transverse = true;
        } else {
            return Err(ambiguous("tangency of the faces along an edge", p));
        }
    }
    if tangent && transverse {
        return Err(ambiguous("tangency of the faces along an edge", samples[0]));
    }
    Ok(tangent)
}

/// The old faces' carriers and the new ones for every face.
pub(crate) fn face_changes(brep: &Brep, new: &[Option<BrepSurface>]) -> Vec<FaceChange> {
    brep.faces
        .iter()
        .zip(new)
        .map(|(face, new)| {
            let old = brep.surfaces[face.surface.0];
            FaceChange {
                old,
                new: new.unwrap_or(old),
                sign: sense_sign(face.sense),
                changed: new.is_some(),
            }
        })
        .collect()
}

/// Replace the carrier of each listed face by the given surface.
///
/// The new carrier must face the same way as the old one (see the module
/// documentation for the orientation convention). Unlisted faces keep their
/// carriers; the topology is unchanged and every edge and vertex next to a
/// changed face is solved again. Lineage is kept for faces and edges; a
/// moved vertex has no source.
pub fn resurface(brep: &Brep, changes: &[(FaceIx, BrepSurface)]) -> Result<Brep, ResurfaceError> {
    check_brep(brep, Tolerances::default()).map_err(ResurfaceError::InvalidInput)?;
    let new = listed(brep, changes)?;
    substitute(brep, &new, None)
}

/// The substitution core: `new[f]` replaces face `f`'s carrier when given;
/// `motion` guides candidate choice for faces moved rigidly. The input must
/// already have passed [`check_brep`].
pub(crate) fn substitute(
    brep: &Brep,
    new: &[Option<BrepSurface>],
    motion: Option<&Transform>,
) -> Result<Brep, ResurfaceError> {
    let tolerances = Tolerances::default();
    if let Some(index) = brep
        .edges
        .iter()
        .position(|edge| matches!(brep.curves[edge.curve.0], BrepCurve::Intersection(_)))
    {
        return Err(not_resolved(EdgeIx(index)));
    }
    let changes = face_changes(brep, new);
    let extents = changes.iter().map(|c| carrier::surface_extent(&c.new));
    let scale = extents.fold(model_scale(brep), f64::max);
    let hint = Hint(motion.copied());
    let users = edge_users(brep);

    let mut curves = Vec::with_capacity(brep.edges.len());
    for (index, edge) in brep.edges.iter().enumerate() {
        let old = brep.curves[edge.curve.0];
        let [a, b] = users[index];
        if !changes[a.0].changed && !changes[b.0].changed {
            curves.push(old);
            continue;
        }
        curves.push(edge_curve(
            EdgeIx(index),
            brep,
            edge,
            [(a, &changes[a.0]), (b, &changes[b.0])],
            &hint,
            scale,
        )?);
    }

    let solving = vertex::Solving {
        brep,
        users: &users,
        changes: &changes,
        curves: &curves,
        hint: &hint,
        scale,
    };
    let vertices = vertex::vertices(&solving)?;
    let mut edges = Vec::with_capacity(brep.edges.len());
    for (index, edge) in brep.edges.iter().enumerate() {
        edges.push(BrepEdge {
            curve: CurveIx(index),
            span: vertex::span(&solving, index, edge, &vertices)?,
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
        surfaces: changes.iter().map(|c| c.new).collect(),
        curves,
        vertices,
        edges,
        faces,
        solids: brep.solids.clone(),
    };
    apex_clear(&out, scale)?;
    check_brep(&out, tolerances).map_err(ResurfaceError::InvalidResult)?;
    orientation(&out, scale)?;
    let solved: Vec<bool> = users
        .iter()
        .zip(brep.edges.iter().zip(&out.edges))
        .map(|([a, b], (old, new))| {
            changes[a.0].changed || changes[b.0].changed || old.span != new.span
        })
        .collect();
    embed::planar_faces(&out, &solved, scale)?;
    check_orientation(&out, tolerances).map_err(ResurfaceError::InvalidResult)?;
    Ok(out)
}

/// Refusal for a form with an edge on a general intersection curve.
pub(crate) fn not_resolved(edge: EdgeIx) -> ResurfaceError {
    ResurfaceError::NonRepresentableMeeting {
        edge,
        what: "intersection-curve edges are not re-solved",
    }
}

/// The carrier of `edge` after its faces' carriers changed.
fn edge_curve(
    edge_ix: EdgeIx,
    brep: &Brep,
    edge: &BrepEdge,
    users: [(FaceIx, &FaceChange); 2],
    hint: &Hint,
    scale: f64,
) -> Result<BrepCurve, ResurfaceError> {
    let old = &brep.curves[edge.curve.0];
    let faces = users.map(|(_, change)| change);
    let samples = edge_samples(brep, edge);
    let was_tangent = tangent_junction(edge_ix, &samples, faces)?;
    let (old_point, old_tangent) = curve_eval(old, sample_parameters(edge)[1]);
    let at = hint.point(old_point);
    let found = meet::candidates(edge_ix, &faces[0].new, &faces[1].new, scale, at)?;
    let chosen = meet::choose(edge_ix, found, scale, at)?;
    match (was_tangent, chosen.touching) {
        (true, false) => return Err(ResurfaceError::TangencyLost { edge: edge_ix }),
        (false, true) => return Err(ResurfaceError::TangencyGained { edge: edge_ix }),
        _ => {}
    }
    let curve = chosen.curve?;
    if edge.span == EdgeSpan::Ring && matches!(curve, BrepCurve::Line(_)) {
        return Err(ResurfaceError::NonRepresentableMeeting {
            edge: edge_ix,
            what: "a closed edge would lie on a line",
        });
    }
    let near = curve_eval(&curve, project(&curve, at)).0;
    for (face, change) in users {
        let closed = matches!(change.new, BrepSurface::Sphere(_) | BrepSurface::Torus(_));
        if change.changed && closed {
            let before = hint.vector(outward(change, old_point)?);
            let after = distance(&change.new, near)
                .map(|(_, n)| n * change.sign)
                .ok_or_else(|| ambiguous("face normal on a carrier axis", near))?;
            if before.dot(after) < ANGLE_DISTINCT {
                return Err(ResurfaceError::FacesOtherWay { face });
            }
        }
    }
    orient(edge_ix, curve, hint.vector(old_tangent), at)
}

/// `curve`, reversed if needed so that it runs along `tangent` near `at`.
fn orient(
    edge: EdgeIx,
    curve: BrepCurve,
    tangent: Vec3,
    at: Vec3,
) -> Result<BrepCurve, ResurfaceError> {
    let (_, along) = curve_eval(&curve, project(&curve, at));
    let (Some(along), Some(tangent)) = (along.normalized(), tangent.normalized()) else {
        return Err(ResurfaceError::EdgeCollapses { edge });
    };
    let cosine = along.dot(tangent);
    if cosine.abs() < GRAZE_COSINE {
        return Err(ambiguous("direction of a re-solved edge", at));
    }
    if cosine > 0.0 {
        return Ok(curve);
    }
    let collapsed = |_| ResurfaceError::EdgeCollapses { edge };
    let flipped = |frame: &kgeom::frame::Frame| {
        kgeom::frame::Frame::new(frame.origin(), -frame.z(), frame.x()).map_err(collapsed)
    };
    Ok(match curve {
        BrepCurve::Line(line) => {
            BrepCurve::Line(kgeom::curve::Line::new(line.origin(), -line.dir()).map_err(collapsed)?)
        }
        BrepCurve::Circle(circle) => BrepCurve::Circle(
            kgeom::curve::Circle::new(flipped(circle.frame())?, circle.radius())
                .map_err(collapsed)?,
        ),
        BrepCurve::Ellipse(ellipse) => BrepCurve::Ellipse(
            kgeom::curve::Ellipse::new(
                flipped(ellipse.frame())?,
                ellipse.major_radius(),
                ellipse.minor_radius(),
            )
            .map_err(collapsed)?,
        ),
        BrepCurve::Intersection(_) => return Err(not_resolved(edge)),
    })
}

/// Points of a face's boundary: every vertex and every edge's middle (a
/// ring's start).
fn boundary_points(brep: &Brep, face: &BrepFace) -> Vec<Vec3> {
    let mut points = Vec::new();
    for boundary in &face.loops {
        for edge_use in &boundary.uses {
            let edge = &brep.edges[edge_use.edge.0];
            let curve = &brep.curves[edge.curve.0];
            points.push(curve_eval(curve, sample_parameters(edge)[1]).0);
            if let EdgeSpan::Bounded { vertices, .. } = edge.span {
                points.push(brep.vertices[vertices[0].0].point);
            }
        }
    }
    points
}

/// The nappe (`+1` along the frame's `z` from the apex, `-1` against it)
/// on which the boundary of a cone face lies; `None` for other carriers.
pub(crate) fn cone_nappe(
    brep: &Brep,
    face: FaceIx,
    scale: f64,
) -> Result<Option<f64>, ResurfaceError> {
    let face_ref = &brep.faces[face.0];
    let BrepSurface::Cone(cone) = brep.surfaces[face_ref.surface.0] else {
        return Ok(None);
    };
    let (apex, z) = (cone.apex(), cone.frame().z());
    let mut nappe = None;
    for p in boundary_points(brep, face_ref) {
        let side = match decide((p - apex).dot(z), scale) {
            Side::Pos => 1.0,
            Side::Neg => -1.0,
            Side::On => return Err(ResurfaceError::ApexInFace { face }),
            Side::Ambiguous => return Err(ambiguous("side of a cone's apex", p)),
        };
        if nappe.is_some_and(|n| n != side) {
            return Err(ResurfaceError::ApexInFace { face });
        }
        nappe = Some(side);
    }
    Ok(nappe)
}

/// Every cone face's boundary stays on one nappe, clear of the apex.
fn apex_clear(brep: &Brep, scale: f64) -> Result<(), ResurfaceError> {
    for index in 0..brep.faces.len() {
        cone_nappe(brep, FaceIx(index), scale)?;
    }
    Ok(())
}

/// Every face keeps a positive signed area and the solid a positive volume.
fn orientation(brep: &Brep, scale: f64) -> Result<(), ResurfaceError> {
    let floor = 1e-12 * scale * scale;
    let mut volume = 0.0;
    for index in 0..brep.faces.len() {
        let face = FaceIx(index);
        let terms = crate::measure::face_terms(brep, index)
            .map_err(|_| ResurfaceError::FaceInverted { face })?;
        if terms.area.is_nan() || terms.area <= floor {
            return Err(ResurfaceError::FaceInverted { face });
        }
        volume += terms.volume;
    }
    if volume.is_nan() || volume <= floor * scale {
        return Err(ResurfaceError::VolumeNotPositive);
    }
    Ok(())
}
