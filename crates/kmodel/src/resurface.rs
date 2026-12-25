//! Carrier substitution over the neutral [`Brep`] form.
//!
//! [`resurface`] replaces the carrier surfaces of chosen faces: the geometry
//! of every edge and vertex next to a changed face is solved again from the
//! new carriers. The topology stays, except that faces and edges certified
//! to have vanished are taken out and their neighbours joined (see
//! *Vanishing*). It is the one mechanism behind every local operation:
//!
//! * [`crate::offset::offset_faces`] and [`crate::offset::shell`]: each
//!   carrier replaced by its offset surface;
//! * [`draft_faces`]: walls parallel to a pull direction tilted about their
//!   line on a neutral plane, cylinders along the pull turned into cones;
//! * [`move_faces`]: carriers moved by one rigid motion;
//! * [`replace_face`]: one carrier replaced by a given surface of any class;
//! * [`delete_faces`]: no carrier replaced, the listed faces taken out and
//!   the gaps closed by their neighbours (see `heal`).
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
//! contact curve where they touch. Carriers that meet in no line, circle or
//! ellipse meet in the components of [`crate::ssi`], and the edge takes the
//! one certified nearest (see `general`); an edge that was such a curve and
//! whose new carriers meet in a conic takes the conic. The old junction is classified from the
//! old carriers' normals along the old edge; a junction that was tangent
//! and whose new carriers cross or miss is refused
//! ([`ResurfaceError::TangencyLost`]), and one that was transversal and
//! whose new carriers touch is refused ([`ResurfaceError::TangencyGained`]).
//! A closed edge must stay on a closed curve.
//!
//! A fillet beside a changed face is not left behind: a face on a pipe that
//! was tangent to two others and that nobody listed is put where a ball of
//! its radius rolls between their new carriers (see `rolling`).
//!
//! # Vertices
//!
//! A vertex becomes the meeting point of its edges (see `vertex`); it is
//! certified on every carrier and edge curve around it. Of several such
//! points it is the nearest along the edge at which that edge passes the
//! face the way it did at the old vertex, with all of them isolated and the
//! nearest certified nearer than the next (see `roots`).
//!
//! # Vanishing
//!
//! Where the source topology has no certified solution, what is certified
//! to have vanished is taken out and the geometry solved again (see
//! `vanish` for the predicates and `weave` for the topology): a carrier
//! shrunk onto its spine, a face or band turned inside out, two faces that
//! met back to back, an edge whose ends met or passed each other, closed
//! edges that ran together or came apart, a hole its solid was cut back
//! past (see `rings`). The
//! neighbours are joined along the meeting curves of their new carriers,
//! shells that come apart are regrouped by containment and sign, and every
//! gate below applies to the result. When no such step applies the refusal
//! is the first one the source topology met. Sizes within the guard band of
//! vanishing are refused.
//!
//! # Features that leave their faces
//!
//! A hole moved or grown past the outline of its plate meets faces it had no
//! edge with. Where the changed faces are the sides of a hole, a pocket or a
//! boss of their own, it is cut anew (see `recut`): from the solid healed
//! without it, by the Boolean engine. Otherwise such a change is refused.
//!
//! # Decisions and refusals
//!
//! Every metric decision is a guarded three-way comparison
//! (`carrier::decide`): certified zero within `EPS_ON`, certified signed
//! beyond `EPS_OFF`, and a typed [`ResurfaceError::AmbiguousGeometry`] in
//! the band. Nothing invalid is returned: an edge whose length or arc
//! vanishes or reverses with nothing certified to take its place, faces
//! that stop meeting, a vertex whose faces stop
//! passing through one point, a cone face reaching its apex, a face whose
//! signed area or a solid whose volume is no longer positive, and a result
//! that fails [`check_brep`] or [`check_orientation`] are refused, each with
//! its own variant.
//!
//! # Self-intersection
//!
//! Reversal, collapse, splitting, loops that cross and loops that leave
//! each other (`embed` on planes, `sides` on the other carriers) are refused
//! where they show, each with its own variant. The finished boundary is then
//! certified as a whole by [`crate::embed`]: faces that pass through or touch
//! each other (a wall moved through an opposite one, a boss grown into a
//! remote feature, a blind hole deepened through the far side) are refused
//! with [`ResurfaceError::NotEmbedded`], and what cannot be decided with
//! [`ResurfaceError::EmbeddingUndecided`]. A moved vertex continues the old
//! one as far as the old and new positions can tell; the path between them
//! is not followed.

use core::fmt;

use kcore::tolerance::Tolerances;
use kgeom::vec::Vec3;
use ktopo::entity::Sense;

use crate::boolean::BooleanError;
use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepSurface, EdgeIx, EdgeSpan, FaceIx, VertexIx,
};
use crate::check::{BrepCheckError, check_brep, check_orientation};
use crate::embed::{Unfit, ViolationKind};
use crate::numeric::{ANGLE_DISTINCT, ANGLE_TIE, GRAZE_COSINE, Side};
use crate::transform::{Transform, TransformError};

pub(crate) mod carrier;
mod draft;
mod embed;
mod gap;
mod general;
pub(crate) mod heal;
mod image;
mod meet;
mod motion;
mod pipes;
mod recut;
mod rings;
pub(crate) mod rolling;
mod roots;
mod section;
mod sides;
#[cfg(test)]
mod tests;
#[cfg(test)]
mod tests_conic;
#[cfg(test)]
mod tests_draft;
#[cfg(test)]
mod tests_general;
#[cfg(test)]
mod tests_heal;
#[cfg(test)]
mod tests_motion;
#[cfg(test)]
mod tests_small;
mod vanish;
mod vertex;
mod weave;

pub use draft::draft_faces;
pub use heal::delete_faces;
pub use motion::{move_faces, replace_face};
pub(crate) use vanish::layer;
pub(crate) use weave::regroup;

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
    /// The new carriers of an edge coincide, or meet in a way no edge of the
    /// source topology follows: a torus in general position against a
    /// cylinder, cone or torus, a closed edge whose curve opened, meeting
    /// curves that ran together.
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
    /// The faces around a deleted one, extended, do not close the gap it
    /// leaves: they do not meet, or make no solid.
    GapNotClosed {
        /// A deleted face of the gap.
        face: FaceIx,
    },
    /// The faces around a deleted one close the gap in more than one way.
    GapAmbiguous {
        /// A deleted face of the gap.
        face: FaceIx,
    },
    /// The search for a way to close the gap a deleted face leaves reached
    /// its work limit before it found one: whether there is one is open.
    SearchExhausted {
        /// A deleted face of the gap.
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
    /// Certified: the new boundary passes through or touches itself away
    /// from the edges and vertices its faces share, or its cavities or lumps
    /// are misplaced.
    NotEmbedded {
        /// How.
        kind: ViolationKind,
        /// The input faces whose images meet.
        faces: [FaceIx; 2],
        /// A point where they do.
        at: [f64; 3],
    },
    /// Whether the new boundary passes through itself could not be decided.
    EmbeddingUndecided {
        /// The undecided predicate.
        what: &'static str,
        /// The input faces whose images it concerns.
        faces: [FaceIx; 2],
        /// A point nearby, when one is known.
        near: Option<[f64; 3]>,
    },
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
    /// The nappe of a new cone (`±1` along its frame's `z`) the face must
    /// stay on: that of the old cone, where the new one is the same cone
    /// moved.
    pub(crate) nappe: Option<f64>,
    /// Whether the new carrier is where a ball rolled ([`rolling`]).
    pub(crate) rolled: bool,
}

impl FaceChange {
    /// Height of `p` above the apex on the side of the face's nappe;
    /// `None` when the face is bound to none.
    fn nappe_height(&self, p: Vec3) -> Option<f64> {
        match (&self.new, self.nappe) {
            (BrepSurface::Cone(cone), Some(nappe)) => {
                Some((p - cone.apex()).dot(cone.frame().z()) * nappe)
            }
            _ => None,
        }
    }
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

    /// Where a point of the given faces is expected: carried along by the
    /// ball where one of them rolled.
    fn carried<'a>(&self, p: Vec3, faces: impl IntoIterator<Item = &'a FaceChange>) -> Vec3 {
        let shifts = faces.into_iter().filter(|c| c.rolled);
        let shifts = shifts.filter_map(|c| rolling::shift(c, self, p));
        // Along a pipe only the shift across it is known; the ball at a
        // corner has one place, and its shift is the longer one.
        let shift = shifts.max_by(|a, b| a.norm().total_cmp(&b.norm()));
        self.point(p) + shift.unwrap_or_default()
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
pub(crate) fn edge_params(curve: &BrepCurve, edge: &BrepEdge) -> [f64; 3] {
    match edge.span {
        EdgeSpan::Bounded { range, .. } => [range.0, 0.5 * (range.0 + range.1), range.1],
        EdgeSpan::Ring => {
            let third = curve.period().unwrap_or(core::f64::consts::TAU) / 3.0;
            [0.0, third, 2.0 * third]
        }
    }
}

/// Three points along an old edge: its ends and middle, or a ring's thirds.
pub(crate) fn edge_samples(brep: &Brep, edge: &BrepEdge) -> [Vec3; 3] {
    let curve = &brep.curves[edge.curve.0];
    edge_params(curve, edge).map(|t| curve_eval(curve, t).0)
}

/// Outward normal of a face at `p` on its old carrier.
fn outward(face: &FaceChange, p: Vec3) -> Result<Vec3, ResurfaceError> {
    distance(&face.old, p)
        .map(|(_, n)| n * face.sign)
        .ok_or_else(|| ambiguous("face normal on a carrier axis", p))
}

/// Outward normal of a face at `p` on its new carrier.
fn outward_new(face: &FaceChange, p: Vec3) -> Result<Vec3, ResurfaceError> {
    distance(&face.new, p)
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
    // Faces that cross anywhere along an edge form no smooth junction, even
    // where they touch at its end (two fillets mitred onto one plane).
    let mut undecided = None;
    let mut transverse = false;
    for &p in samples {
        let (na, nb) = (outward(faces[0], p)?, outward(faces[1], p)?);
        let deviation = (na - nb).norm();
        if deviation >= ANGLE_DISTINCT {
            if (na + nb).norm() < ANGLE_DISTINCT {
                return Err(ResurfaceError::NonRepresentableMeeting {
                    edge,
                    what: "the faces fold back onto each other",
                });
            }
            transverse = true;
        } else if deviation > ANGLE_TIE {
            undecided = Some(p);
        }
    }
    match undecided {
        Some(p) if !transverse => Err(ambiguous("tangency of the faces along an edge", p)),
        _ => Ok(!transverse),
    }
}

/// The nappe of `new` that carries on the old face's, when `new` is the
/// cone `old` moved along its axis or by the motion.
fn moved_nappe(
    brep: &Brep,
    face: FaceIx,
    (old, new): (&BrepSurface, &BrepSurface),
    hint: &Hint,
) -> Option<f64> {
    let (BrepSurface::Cone(old), BrepSurface::Cone(new)) = (old, new) else {
        return None;
    };
    let cosine = hint.vector(old.frame().z()).dot(new.frame().z());
    if (old.half_angle() - new.half_angle()).abs() > ANGLE_TIE || cosine.abs() < 1.0 - ANGLE_TIE {
        return None;
    }
    let nappe = cone_nappe(brep, face, model_scale(brep)).ok()??;
    Some(nappe * cosine.signum())
}

/// The old faces' carriers and the new ones for every face.
pub(crate) fn face_changes(
    brep: &Brep,
    new: &[Option<BrepSurface>],
    motion: Option<&Transform>,
) -> Vec<FaceChange> {
    let hint = Hint(motion.copied());
    brep.faces
        .iter()
        .zip(new)
        .enumerate()
        .map(|(index, (face, new))| {
            let old = brep.surfaces[face.surface.0];
            let still = Hint(None);
            let way = if new.is_some() { &hint } else { &still };
            FaceChange {
                nappe: moved_nappe(brep, FaceIx(index), (&old, &new.unwrap_or(old)), way),
                old,
                new: new.unwrap_or(old),
                sign: sense_sign(face.sense),
                changed: new.is_some(),
                rolled: false,
            }
        })
        .collect()
}

/// Replace the carrier of each listed face by the given surface.
///
/// The new carrier must face the same way as the old one (see the module
/// documentation for the orientation convention). Unlisted faces keep their
/// carriers; every edge and vertex next to a changed face is solved again,
/// and faces and edges certified to have vanished are missing from the
/// result. Lineage is kept for the faces and edges that remain; a moved
/// vertex has no source.
pub fn resurface(brep: &Brep, changes: &[(FaceIx, BrepSurface)]) -> Result<Brep, ResurfaceError> {
    check_brep(brep, Tolerances::default()).map_err(ResurfaceError::InvalidInput)?;
    let new = listed(brep, changes)?;
    substitute(brep, &new, &[], None)
}

/// The substitution core: `new[f]` replaces face `f`'s carrier when given;
/// `collapsed` lists the faces whose new carrier would have a certified
/// non-positive radius; `motion` guides candidate choice for faces moved
/// rigidly. The input must already have passed [`check_brep`].
pub(crate) fn substitute(
    brep: &Brep,
    new: &[Option<BrepSurface>],
    collapsed: &[FaceIx],
    motion: Option<&Transform>,
) -> Result<Brep, ResurfaceError> {
    let made = in_place(brep, new, collapsed, motion);
    let made = made.or_else(|refusal| cut_anew(brep, new, collapsed, motion, refusal));
    made.map(|(out, _)| out)
}

/// The solid with the changed faces cut anew (see [`recut`]) where the
/// `refusal` of [`in_place`] says that they left their faces; no face of the
/// result has a known origin then. The refusal stands where they bound no
/// feature, unless the search for that reached its limit.
pub(crate) fn cut_anew(
    brep: &Brep,
    asked: &[Option<BrepSurface>],
    collapsed: &[FaceIx],
    motion: Option<&Transform>,
    refusal: ResurfaceError,
) -> Result<(Brep, Vec<Option<FaceIx>>), ResurfaceError> {
    if !collapsed.is_empty() || !recut::left_its_faces(&refusal) {
        return Err(refusal);
    }
    let out = recut::recut(brep, asked, motion)?.ok_or(refusal)?;
    Ok((out, vec![None; brep.faces.len()]))
}

/// The substitution on the topology of the input, and the face of the result
/// each input face became (`None` for one that vanished or was absorbed by a
/// coincident one).
pub(crate) fn in_place(
    brep: &Brep,
    asked: &[Option<BrepSurface>],
    collapsed: &[FaceIx],
    motion: Option<&Transform>,
) -> Result<(Brep, Vec<Option<FaceIx>>), ResurfaceError> {
    refuse_splines(brep)?;
    let new = &rolling::follow(brep, asked, collapsed, motion)[..];
    let mut changes = face_changes(brep, new, motion);
    for (change, listed) in changes.iter_mut().zip(asked) {
        change.rolled = change.changed && listed.is_none();
    }
    let extents = changes.iter().map(|c| carrier::surface_extent(&c.new));
    let scale = extents.fold(model_scale(brep), f64::max);
    let hint = Hint(motion.copied());
    let settled = vanish::settle(brep, &changes, collapsed, &hint, scale)?;
    let first = settled.first.clone();
    let mut live = 0;
    let track = settled.weave.faces.iter().map(|&kept| {
        live += usize::from(kept);
        kept.then(|| FaceIx(live - 1))
    });
    let track: Vec<Option<FaceIx>> = track.collect();
    let out = assemble(brep, &changes, &settled, scale);
    let out = out.map_err(|refusal| match (first, refusal) {
        // A gate that fails after faces vanished says that what is left is
        // no solid: the vanishing itself is what is refused.
        (Some(first), refusal) if !matches!(refusal, ResurfaceError::AmbiguousGeometry { .. }) => {
            first
        }
        (_, refusal) => refusal,
    })?;
    crate::embed::certify(&out).map_err(|unfit| not_embedded(unfit, &track))?;
    Ok((out, track))
}

/// The refusal of a result that is not certified as embedded; `track` gives
/// the face of the result each input face became.
fn not_embedded(unfit: Unfit, track: &[Option<FaceIx>]) -> ResurfaceError {
    let source = |f: FaceIx| FaceIx(track.iter().position(|t| *t == Some(f)).unwrap_or(f.0));
    match unfit {
        Unfit::Meets { kind, faces, at } => ResurfaceError::NotEmbedded {
            kind,
            faces: faces.map(source),
            at: at.to_array(),
        },
        Unfit::Undecided { what, faces, near } => ResurfaceError::EmbeddingUndecided {
            what,
            faces: faces.map(source),
            near: near.map(|p| p.to_array()),
        },
    }
}

/// Whether the loops of every planar face are disjoint and nested as a
/// face's must be; `None` when undecided.
pub(crate) fn nested(brep: &Brep) -> Option<bool> {
    let every = vec![true; brep.edges.len()];
    match embed::planar_faces(brep, &every, model_scale(brep)) {
        Ok(()) => Some(true),
        Err(ResurfaceError::BoundaryCrosses { .. }) => Some(false),
        Err(_) => None,
    }
}

/// See [`embed::winding`].
pub(crate) fn winding(brep: &Brep, face: FaceIx, p: Vec3) -> Option<f64> {
    embed::winding(brep, face, p)
}

/// The solved form, once it has passed every gate.
fn assemble(
    source: &Brep,
    changes: &[FaceChange],
    settled: &vanish::Settled,
    scale: f64,
) -> Result<Brep, ResurfaceError> {
    let tolerances = Tolerances::default();
    let weave = &settled.weave;
    let surfaces: Vec<BrepSurface> = changes.iter().map(|c| c.new).collect();
    let out = weave
        .finish(
            &surfaces,
            &settled.curves,
            &settled.spans,
            &settled.vertices,
        )
        .map_err(|_| ResurfaceError::VolumeNotPositive)?;
    apex_clear(&out, scale)?;
    check_brep(&out, tolerances).map_err(ResurfaceError::InvalidResult)?;
    orientation(&out, scale)?;
    // Slots beyond the source's hold edges the weave made.
    let solved: Vec<bool> = (0..weave.edges.len())
        .filter(|&e| weave.edges[e])
        .map(|e| {
            weave.edge_touched[e]
                || settled.users[e].iter().any(|f| changes[f.0].changed)
                || source.edges.get(e).map(|edge| edge.span) != Some(settled.spans[e])
        })
        .collect();
    embed::planar_faces(&out, &solved, scale)?;
    embed::general_edges(&out, &solved)?;
    sides::curved_faces(&out, &solved)?;
    for (index, edge) in out.edges.iter().enumerate() {
        if let (BrepCurve::Intersection(curve), EdgeSpan::Bounded { range, .. }) =
            (&out.curves[edge.curve.0], edge.span)
            && general::passes_node(curve, range)
        {
            let slot = (0..weave.edges.len())
                .filter(|&e| weave.edges[e])
                .nth(index);
            return Err(ResurfaceError::TangencyGained {
                edge: EdgeIx(slot.unwrap_or(index)),
            });
        }
    }
    check_orientation(&out, tolerances).map_err(ResurfaceError::InvalidResult)?;
    Ok(out)
}

/// Refusal for a form with spline carriers.
pub(crate) fn not_resolved(edge: EdgeIx) -> ResurfaceError {
    ResurfaceError::NonRepresentableMeeting {
        edge,
        what: "spline carriers are not re-solved",
    }
}

/// Refuse a form with spline carriers, naming an edge on one of them.
pub(crate) fn refuse_splines(brep: &Brep) -> Result<(), ResurfaceError> {
    if !brep.has_splines() {
        return Ok(());
    }
    let on_curve = |edge: &crate::brep::BrepEdge| {
        matches!(brep.curves.get(edge.curve.0), Some(BrepCurve::Spline(_)))
    };
    let on_face = brep.faces.iter().find_map(|face| {
        let spline = matches!(
            brep.surfaces.get(face.surface.0),
            Some(BrepSurface::Spline(_))
        );
        let first = face.loops.first().and_then(|l| l.uses.first());
        first.filter(|_| spline).map(|use_| use_.edge)
    });
    let edge = brep.edges.iter().position(on_curve).map(EdgeIx).or(on_face);
    Err(not_resolved(edge.unwrap_or(EdgeIx(0))))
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
    let (old_point, old_tangent) = curve_eval(old, edge_params(old, edge)[1]);
    let at = hint.carried(old_point, faces);
    let found = meet::on_faces(edge_ix, users, scale, at)?;
    let chosen = meet::choose(edge_ix, found, scale, at)?;
    match (was_tangent, chosen.touching) {
        (true, false) => return Err(ResurfaceError::TangencyLost { edge: edge_ix }),
        (false, true) => return Err(ResurfaceError::TangencyGained { edge: edge_ix }),
        _ => {}
    }
    let crossed = chosen.crossed;
    let curve = chosen.curve?;
    if edge.span == EdgeSpan::Ring {
        ring_carrier(edge_ix, &curve, crossed)?;
    }
    let at = image::carried(faces, hint, (old, &curve), old_point).unwrap_or(at);
    let near = curve_eval(&curve, project(&curve, at)).0;
    for (face, change) in users {
        let closed = matches!(change.new, BrepSurface::Sphere(_) | BrepSurface::Torus(_));
        if change.changed && closed {
            let before = hint.vector(outward(change, old_point)?);
            let after = outward_new(change, near)?;
            if before.dot(after) < ANGLE_DISTINCT {
                return Err(ResurfaceError::FacesOtherWay { face });
            }
        }
    }
    if !matches!(curve, BrepCurve::Intersection(_)) {
        let curve = in_phase(curve, old, hint);
        return orient(edge_ix, curve, hint.vector(old_tangent), at);
    }
    // The old edge and its new curve may point far apart where they are
    // nearest, but the solid stays on the same side of both faces: the edge
    // keeps running along or against the product of the outward normals.
    let along = |t: Vec3, a: Vec3, b: Vec3| t.dot(a.cross(b));
    let before = along(
        old_tangent.normalized().unwrap_or_default(),
        outward(faces[0], old_point)?,
        outward(faces[1], old_point)?,
    );
    let tangent = curve_eval(&curve, project(&curve, near)).1;
    let after = along(
        tangent.normalized().unwrap_or_default(),
        outward_new(faces[0], near)?,
        outward_new(faces[1], near)?,
    );
    if before.abs() < ANGLE_DISTINCT || after.abs() < ANGLE_DISTINCT {
        return Err(ambiguous("direction of a re-solved edge", at));
    }
    match curve {
        BrepCurve::Intersection(c) if before * after < 0.0 => {
            Ok(BrepCurve::Intersection(c.reversed()))
        }
        _ => Ok(curve),
    }
}

/// Whether a closed edge can lie on `curve`: a closed one that crosses none
/// of the other meeting curves of its faces.
fn ring_carrier(edge: EdgeIx, curve: &BrepCurve, crossed: bool) -> Result<(), ResurfaceError> {
    if curve.period().is_none() {
        return Err(ResurfaceError::NonRepresentableMeeting {
            edge,
            what: "a closed edge would lie on an open curve",
        });
    }
    if crossed {
        return Err(ResurfaceError::TangencyGained { edge });
    }
    Ok(())
}

/// A circle that takes the place of a parallel one starts at the same angle:
/// the rims of a cylinder keep their starts on one ruling when one of them
/// moves.
fn in_phase(curve: BrepCurve, old: &BrepCurve, hint: &Hint) -> BrepCurve {
    let (BrepCurve::Circle(new), BrepCurve::Circle(old)) = (&curve, old) else {
        return curve;
    };
    let (z, x) = (new.frame().z(), hint.vector(old.frame().x()));
    if hint.vector(old.frame().z()).cross(z).norm() > ANGLE_TIE {
        return curve;
    }
    kgeom::frame::Frame::new(new.frame().origin(), z, x)
        .and_then(|frame| kgeom::curve::Circle::new(frame, new.radius()))
        .map_or(curve, BrepCurve::Circle)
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
        BrepCurve::Intersection(curve) => BrepCurve::Intersection(curve.reversed()),
        BrepCurve::Spline(_) => return Err(not_resolved(edge)),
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
            points.push(curve_eval(curve, edge_params(curve, edge)[1]).0);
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
