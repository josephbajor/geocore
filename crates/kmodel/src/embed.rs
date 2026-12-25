//! Certified embedding check: the boundary of a neutral solid does not pass
//! through or touch itself.
//!
//! [`crate::check`] decides incidence, closure and orientation; a form can
//! satisfy all of it while its faces cross. [`check_embedding`] proves that
//! they do not, or names the entities and a point where they do, or refuses.
//!
//! # What `Ok` certifies
//!
//! * Within every face the edges meet only in shared vertices, and the loops
//!   bound one connected region (holes inside the outer loop, not nested).
//!   Loops of a face may touch in a vertex they share.
//! * Two faces meet only in the edges and vertices they share, and the faces
//!   around a vertex form one fan.
//! * Cavities lie inside their outer shell and outside each other.
//! * Distinct solids do not overlap. They may touch: two faces of different
//!   solids in contact are accepted when the Boolean engine certifies that
//!   the two solids have no common volume.
//!
//! # Method
//!
//! Boundary against face first, then interiors. Let every edge of every face
//! be certified to meet every other face only in shared vertices and edges
//! (the edge stage). Then for two faces `F`, `G` on carriers `S`, `T` and a
//! component `C` of `S ∩ T`, every connected piece of `C ∩ F ∩ G` is a whole
//! closed component or ends at shared vertices (or at tangency nodes of the
//! carriers on a shared edge), because it can leave a face only through that
//! face's boundary. One point per arc of `C` between those ends therefore
//! decides the arc, exactly: it lies in both faces or the arc meets them in
//! no common piece. No sampling argument is involved.
//!
//! 1. [`face`] — loops of each face: pairwise edge meetings, nesting;
//! 2. [`meet`] — edges against edges and against foreign faces;
//! 3. [`pair`] — carrier intersections of face pairs, as above, with
//!    [`apart`] (a separating plane) where the carriers' intersection is not
//!    available;
//! 4. [`nest`] — shells and solids by certified ray casting.
//!
//! Candidate pairs come from bounding-volume hierarchies, so the cost is
//! near-linear in the number of faces. It is quadratic in the number of
//! edges of a single face, through the engine's model of that face.
//!
//! # What it does not see
//!
//! A boundary can be embedded and still not be the one asked for (a blend
//! that removes a whole neighbouring face). Undecided, without a separating
//! plane: a torus against a cylinder, cone or torus in general position.
//!
//! Predicates follow [`crate::numeric`]: coincidence is certified below
//! `EPS_ON`, separation above `EPS_OFF`, anything between is
//! [`EmbedError::Indeterminate`]. Points and faces are located with the
//! Boolean engine's charts, one small model per face.

use kcore::tolerance::Tolerances;
use kgeom::vec::Point3;

use crate::brep::{Brep, EdgeIx, FaceIx, VertexIx};
use crate::check::{BrepCheckError, check_brep};

mod apart;
mod face;
mod meet;
mod nest;
mod pair;
mod scene;

#[cfg(test)]
mod tests;

/// A part of the form named by a finding.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Entity {
    /// A face.
    Face(FaceIx),
    /// An edge.
    Edge(EdgeIx),
    /// A vertex.
    Vertex(VertexIx),
    /// One loop of a face.
    Loop {
        /// The face.
        face: FaceIx,
        /// Index in the face's loop list.
        loop_index: usize,
    },
    /// One shell of a solid.
    Shell {
        /// The solid.
        solid: usize,
        /// `0` for the outer shell, `1 + k` for cavity `k`.
        shell: usize,
    },
    /// A solid.
    Solid(usize),
}

/// How the boundary fails to be embedded.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ViolationKind {
    /// Two edges of one face meet away from a shared vertex.
    LoopsCross,
    /// The faces around a vertex form several fans: the boundary touches
    /// itself there.
    VertexPinch,
    /// The loops of a face do not bound one region: a hole outside the outer
    /// loop, a hole inside a hole, no outer loop or several.
    LoopLayout,
    /// An edge meets the interior of a face that does not use it.
    EdgeMeetsFace,
    /// An edge meets the boundary of a face away from shared vertices.
    EdgeMeetsBoundary,
    /// A vertex lies on a face that does not use it.
    VertexOnFace,
    /// Two faces cross or touch along a curve interior to both.
    FacesMeet,
    /// Two faces touch at an isolated point interior to both.
    FacesTouch,
    /// Two faces cover a common region of one carrier surface.
    FacesOverlap,
    /// A cavity is not inside its outer shell.
    CavityOutside,
    /// A cavity lies inside another cavity of the same solid.
    CavitiesNested,
    /// Two solids share volume.
    SolidsOverlap,
}

/// A certified violation with a witness.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Violation {
    /// What is violated.
    pub kind: ViolationKind,
    /// The two parts involved (equal when one part violates by itself).
    pub entities: [Entity; 2],
    /// A model point where it happens.
    pub at: Point3,
}

/// A question that could not be decided.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Indeterminate {
    /// The undecided predicate.
    pub what: &'static str,
    /// The two parts involved.
    pub entities: [Entity; 2],
    /// A nearby model point, when one is known.
    pub near: Option<Point3>,
}

/// Why a form is not certified as embedded.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum EmbedError {
    /// The form violates a convention the check relies on.
    Form(BrepCheckError),
    /// Certified: the boundary is not embedded.
    Violation(Violation),
    /// Not decided: inside the guard band, or beyond the supported classes.
    Indeterminate(Indeterminate),
}

impl EmbedError {
    /// The violation, when this is one.
    pub fn violation(&self) -> Option<&Violation> {
        match self {
            EmbedError::Violation(v) => Some(v),
            _ => None,
        }
    }
}

impl core::fmt::Display for EmbedError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            EmbedError::Form(e) => write!(f, "{e}"),
            EmbedError::Violation(v) => write!(
                f,
                "boundary not embedded: {:?} between {:?} and {:?} at {:?}",
                v.kind,
                v.entities[0],
                v.entities[1],
                v.at.to_array()
            ),
            EmbedError::Indeterminate(i) => write!(
                f,
                "embedding undecided: {} between {:?} and {:?}",
                i.what, i.entities[0], i.entities[1]
            ),
        }
    }
}

impl std::error::Error for EmbedError {}

/// Internal refusal, before the entities are attached.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Unsure {
    what: &'static str,
    near: Option<Point3>,
}

impl Unsure {
    fn at(what: &'static str, p: Point3) -> Unsure {
        Unsure {
            what,
            near: Some(p),
        }
    }

    fn with(self, a: Entity, b: Entity) -> Indeterminate {
        Indeterminate {
            what: self.what,
            entities: [a, b],
            near: self.near,
        }
    }
}

/// Findings of a pass: a violation ends the pass, the first undecided
/// question is kept while the pass looks on for a violation.
#[derive(Debug, Default)]
struct Findings {
    unsure: Option<Indeterminate>,
}

impl Findings {
    fn unsure(&mut self, i: Indeterminate) {
        self.unsure.get_or_insert(i);
    }

    fn finish(self) -> Result<(), EmbedError> {
        match self.unsure {
            None => Ok(()),
            Some(i) => Err(EmbedError::Indeterminate(i)),
        }
    }
}

fn violation(kind: ViolationKind, a: Entity, b: Entity, at: Point3) -> EmbedError {
    EmbedError::Violation(Violation {
        kind,
        entities: [a, b],
        at,
    })
}

/// Prove that the boundary of every solid of `brep` is embedded (see the
/// module docs for the exact statement).
///
/// The form must satisfy [`check_brep`], which runs first with
/// `tolerances`; face senses are taken as given
/// ([`crate::check::check_orientation`] decides those). Deterministic;
/// never panics.
pub fn check_embedding(brep: &Brep, tolerances: Tolerances) -> Result<(), EmbedError> {
    check_brep(brep, tolerances).map_err(EmbedError::Form)?;
    let scene = scene::Scene::new(brep)?;
    face::check_faces(&scene)?;
    let contacts = pair::check_pairs(&scene)?;
    nest::check_nesting(&scene, &contacts)
}
