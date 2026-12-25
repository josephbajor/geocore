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
//! 1. [`face`] — loops of each face: pairwise edge meetings, nesting. With
//!    an edge on an intersection curve, [`arcs`] (subdivision of two edges)
//!    and [`walk`] (plane sections of the carrier across the loops);
//! 2. [`meet`] — edges against edges and against foreign faces, with
//!    [`thread`] (subdivision of the edge) where their crossings cannot be
//!    isolated;
//! 3. [`pair`] — carrier intersections of face pairs, as above; where the
//!    carriers' intersection is not available, [`apart`] (a separating
//!    plane) and [`sift`] (subdivision of the distance between the faces);
//! 4. [`nest`] — shells and solids by certified ray casting.
//!
//! Faces on spline carriers and faces with spline edges go another way, as
//! does a pair the above leaves open. Such a face is a *sheet* ([`sheet`]):
//! a spline surface, exact for an analytic carrier up to rounding, with its
//! edges as certified paths in the parameter plane. The loops are laid out
//! there; two sheets, and a spline sheet and itself, are compared by
//! subdivision of both ([`weave`]), which ends because the surroundings of
//! shared edges and vertices are certified by an argument of first order
//! ([`seal`]). Rays cross a sheet in certified roots.
//!
//! Candidate pairs come from bounding-volume hierarchies, so the cost is
//! near-linear in the number of faces. It is quadratic in the number of
//! edges of a single face, through the engine's model of that face.
//! An edge on an intersection curve enters through a certified piecewise
//! Taylor model of its arc ([`crate::ssi::model`]).
//!
//! # What it does not see
//!
//! A boundary can be embedded and still not be the one asked for (a blend
//! that removes a whole neighbouring face).
//!
//! Undecided, on every carrier, is what lies in the guard band. Beyond it:
//!
//! * faces, one of them a sheet, that fold back on each other at an angle of
//!   zero along a shared edge, or leave a shared vertex in one direction
//!   without sharing the edge there (a cusp): only first derivatives are
//!   compared;
//! * a spline face that has no normal somewhere but at a pole;
//! * two *different* solids that touch, one of them with a spline carrier
//!   ([`GapKind::SplineCarrier`]): whether they share volume is asked of the
//!   Boolean engine, which reads no splines. Solids apart, one in a cavity
//!   or in the material of the other, and walls that certainly cross are
//!   decided.
//!
//! # Producers
//!
//! Offsets, shells, carrier substitutions, sweeps and blends run the check
//! on what they are about to return ([`certify`]) and refuse what is not
//! certified.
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
mod arcs;
mod chart;
mod face;
mod meet;
mod nest;
mod pair;
mod scene;
mod seal;
mod sheet;
mod sift;
mod site;
mod thread;
mod track;
mod walk;
mod weave;
pub(crate) use scene::solid_alone;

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

/// What kind of question is open.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum GapKind {
    /// Inside the guard band, or carriers whose meeting is not decided.
    Undecided,
    /// Two different solids, one with a spline carrier, touch or nearly do.
    SplineCarrier,
}

/// A question that could not be decided.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Indeterminate {
    /// What kind of question it is.
    pub kind: GapKind,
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
            kind: GapKind::Undecided,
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
    check_within(brep, tolerances.linear())
}

/// [`check_embedding`] for a form known to satisfy [`check_brep`] with the
/// default tolerance.
fn check_boundary(brep: &Brep) -> Result<(), EmbedError> {
    check_within(brep, Tolerances::default().linear())
}

/// The check of a form whose edges are within `tolerance` of their faces.
fn check_within(brep: &Brep, tolerance: f64) -> Result<(), EmbedError> {
    let scene = scene::Scene::new(brep, tolerance)?;
    face::check_faces(&scene)?;
    let contacts = pair::check_pairs(&scene)?;
    nest::check_nesting(&scene, &contacts)
}

/// Why a producer must not return its result, by the faces concerned.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Unfit {
    /// Certified: the boundary meets itself.
    Meets {
        kind: ViolationKind,
        faces: [FaceIx; 2],
        at: Point3,
    },
    /// Not decided.
    Undecided {
        what: &'static str,
        faces: [FaceIx; 2],
        near: Option<Point3>,
    },
}

/// The producers' gate: certify a finished result, which must satisfy
/// [`check_brep`].
pub(crate) fn certify(brep: &Brep) -> Result<(), Unfit> {
    match check_boundary(brep) {
        Ok(()) => Ok(()),
        Err(EmbedError::Violation(v)) => Err(Unfit::Meets {
            kind: v.kind,
            faces: concerned(brep, v.entities),
            at: v.at,
        }),
        Err(EmbedError::Indeterminate(i)) => Err(Unfit::Undecided {
            what: i.what,
            faces: concerned(brep, i.entities),
            near: i.near,
        }),
        Err(EmbedError::Form(_)) => Err(Unfit::Undecided {
            what: "result violates the neutral form",
            faces: [FaceIx(0); 2],
            near: None,
        }),
    }
}

/// A face for each of two entities. An edge or vertex stands for a face
/// around it that the other entity does not touch, if there is one: of two
/// crossing edges of one face, the walls that rise from them.
fn concerned(brep: &Brep, entities: [Entity; 2]) -> [FaceIx; 2] {
    let around = |entity: Entity| -> Vec<FaceIx> {
        let users = |uses: &dyn Fn(EdgeIx) -> bool| {
            let has = |f: &usize| {
                let loops = &brep.faces[*f].loops;
                loops.iter().flat_map(|l| &l.uses).any(|u| uses(u.edge))
            };
            (0..brep.faces.len()).filter(has).map(FaceIx).collect()
        };
        let first = |s: Option<&crate::brep::BrepShell>| s.map_or(vec![], |s| s.faces.clone());
        match entity {
            Entity::Face(f) | Entity::Loop { face: f, .. } => vec![f],
            Entity::Edge(e) => users(&|x| x == e),
            Entity::Vertex(v) => users(&|x| match brep.edges[x.0].span {
                crate::brep::EdgeSpan::Bounded { vertices, .. } => vertices.contains(&v),
                crate::brep::EdgeSpan::Ring => false,
            }),
            Entity::Shell { solid, shell } => {
                let s = &brep.solids[solid];
                first(if shell == 0 {
                    Some(&s.outer)
                } else {
                    s.cavities.get(shell - 1)
                })
            }
            Entity::Solid(solid) => first(Some(&brep.solids[solid].outer)),
        }
    };
    let [a, b] = entities.map(around);
    let pick = |of: &[FaceIx], not: &[FaceIx]| {
        let own = of.iter().find(|f| !not.contains(f));
        own.or(of.first()).copied().unwrap_or(FaceIx(0))
    };
    [pick(&a, &b), pick(&b, &a)]
}
