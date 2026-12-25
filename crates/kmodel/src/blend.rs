//! Edge blends: chamfers and constant-radius fillets.
//!
//! A blend replaces a sharp edge by a face that meets the two neighbouring
//! faces at a set distance from the edge (chamfer) or tangentially (fillet).
//! Here it is built from the pieces the layer already has: for each edge a
//! *tool* solid is generated that fills exactly the region between the edge
//! and the blend face, and the general Boolean engine subtracts it (convex
//! edge, material is removed) or unites it (concave edge, material is
//! added). The tool lies inside the wedge between the two faces, so nothing
//! away from the edge is touched.
//!
//! # Which edges
//!
//! A straight edge is carried along itself by a translation, a circular one
//! by the turn about its axis. The edge can be blended when both its faces
//! are carried into themselves by that motion: planes and cylinders parallel
//! to a straight edge; planes across the axis, coaxial cylinders, cones and
//! tori, and spheres centred on the axis of a circle. In the plane across
//! the edge the two faces then leave the corner `E` along lines or circles
//! that do not change on the way, and the tool is one plane *section*
//! (`section`) swept by the motion:
//!
//! * chamfer: the region cut off by the chord between points of the two
//!   traces at straight-line distances `d₁`, `d₂` from `E`, or at `d₁` and
//!   where the chord inclined by the given angle meets the other trace;
//! * fillet of radius `r`: the region between `E` and the circle of radius
//!   `r` tangent to both traces. Its centre is where the traces' offsets by
//!   `r` meet.
//!
//! The blend face is a plane, cylinder, cone, sphere or torus. A fillet
//! whose torus would cross its own axis (`r` larger than the distance of the
//! ball's centre from the axis) has no carrier and is refused.
//!
//! # How a tool ends
//!
//! Flat where the third face at the vertex is a plane across the edge, or
//! where the edge runs on smoothly; the tools of a chain of smoothly joined
//! edges are glued along their common sections and applied as one. Any other
//! third face, plane or curved: the tool is made longer and cut by that
//! face's surface. The surface may cross the tool again elsewhere (the plane
//! of a slot's wall crosses the ring around a shaft's end twice), so each
//! such end is cut on a piece of its own and glued to the rest; the cut must
//! have made exactly one face there.
//!
//! Where that third face is narrower than the blend, the tool runs on to the
//! faces after it along the boundary of the edge's two faces, and is cut by
//! each (`walls`).
//!
//! # Where edges meet
//!
//! * Two edges at a vertex mitre: where the solid (or the space around it)
//!   turns by more than half a turn there, the piece both extended tools
//!   share is applied as well, so that the blends meet beyond the vertex.
//! * Three fillets, all convex or all concave: the ball that touches the
//!   three faces is seated, each fillet starts at its cross-section, and the
//!   corner cell less the ball is glued to the three tools (see
//!   `corner`).
//! * Three edges of both kinds: the edge that is alone in its kind is
//!   blended first; the other two follow, joined around its blend face by
//!   the edge that face has with the third face.
//! * Blends of unequal sizes are separate calls.
//!
//! # What is certified
//!
//! Applying a tool to the input must change the volume by the tool's own
//! (it lies wholly inside, or outside, the solid). Tools of edges without a
//! common vertex must not overlap, unless the tool of an edge that joins them
//! covers all they share. In the result each blend must still meet
//! both faces it was made between along its contact curves: a blend that
//! reaches exactly to the far side of a face passes the volume test but
//! leaves no such face. And the tool must have lain on the two faces all the
//! way from the edge to the contact curves: its strips on them vanish with
//! what they cover, so any piece of a strip left in the result is a place
//! where the tool ran past the face's end or bridged a hole in it. Nor may
//! the end of a tool leave a new edge with one of the two faces: there the
//! tool stopped before the face did, and left a sliver of it. Anything else is [`Interference`](BlendError::Interference). The finished boundary
//! is certified by [`crate::embed`]: a blend that touches another part of it
//! is [`NotEmbedded`](BlendError::NotEmbedded).
//!
//! This is the size limit, the same for edges that are cut and edges that
//! are filled: **the region between the edge and each contact curve must
//! belong to the face the contact is with.** Close to the limit, where
//! surfaces nearly touch, the refusal may be the engine's
//! ([`Boolean`](BlendError::Boolean)).
//!
//! Tool faces and edges carry private labels through the Boolean engine;
//! they give the contact test and the [origin](FaceOrigin) of every face.

use crate::boolean::BooleanError;
use crate::brep::{Brep, EdgeIx, FaceIx, VertexIx};
use crate::build::BuildError;
use crate::embed::{Unfit, ViolationKind};

mod cell;
mod corner;
mod ends;
mod plan;
mod rail;
mod section;
#[cfg(test)]
mod tests;
#[cfg(test)]
mod tests_campaign;
#[cfg(test)]
mod tests_carriers;
#[cfg(test)]
mod tests_corners;
#[cfg(test)]
mod tests_fixture;
#[cfg(test)]
mod tests_limits;
#[cfg(test)]
pub(crate) mod tests_occt;
#[cfg(test)]
mod tests_recipes;
mod trace;
mod walls;

use plan::{Job, Order, Traced, run};
use section::Size;

/// Smallest angle, in radians, by which the two faces must differ from a
/// knife edge and from a smooth junction for a blend to be defined.
const MIN_BEND: f64 = 1.0e-3;
/// Relative tolerance for "parallel" and "coaxial" decisions on carriers.
const ALIGNED: f64 = 1.0e-9;
/// Largest volume, relative to the solid's, by which a tool may fail to lie
/// inside (or outside) the solid; the boundary integrals are exact to
/// rounding, three orders below this.
const CONTAINED: f64 = 1.0e-9;

/// The shape of a blend.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum EdgeBlend {
    /// A flat face meeting both neighbours at `distance` from the edge.
    Chamfer {
        /// Distance from the edge along each neighbouring face.
        distance: f64,
    },
    /// A flat face at different distances on the two neighbours.
    ChamferDistances {
        /// The neighbour the first distance is measured on; every blended
        /// edge must bound it.
        on: FaceIx,
        /// Distances from the edge along `on` and along the other face.
        distances: [f64; 2],
    },
    /// A flat face at `distance` on one neighbour, inclined to it by
    /// `angle`.
    ChamferAngle {
        /// The neighbour the distance and the angle are measured on; every
        /// blended edge must bound it.
        on: FaceIx,
        /// Distance from the edge along `on`.
        distance: f64,
        /// Angle in radians between the chamfer and the face `on` it cuts
        /// back, measured inside the removed (or added) corner.
        angle: f64,
    },
    /// A circular face of `radius` tangent to both neighbours.
    Fillet {
        /// Radius of the blend.
        radius: f64,
    },
}

/// Why an edge is outside what [`blend_edges`] handles.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BlendDomain {
    /// The edge is neither a straight segment nor a circle or circular arc.
    Carrier,
    /// A neighbouring face does not keep its shape along the edge: it is no
    /// plane or cylinder parallel to a straight edge, or no face of
    /// revolution about a circular edge's axis.
    Faces,
    /// The faces meet smoothly, or nearly so: there is nothing to blend.
    Smooth,
    /// The faces meet at a knife edge.
    Sharp,
    /// An end of the edge is not a vertex of at most three faces, or the
    /// third face does not cut the longer tool off cleanly.
    End,
    /// Three or more fillets meet at a vertex with more than three faces, or
    /// where no ball touches all three; or edges of both kinds depend on
    /// each other in a circle.
    Corner,
}

/// Typed refusal of a blend.
#[derive(Debug, Clone, PartialEq)]
pub enum BlendError {
    /// An edge index is out of range, or the form is not a valid solid.
    InvalidIndex,
    /// The blend size is not finite and positive.
    InvalidSize,
    /// An edge is listed twice.
    DuplicateEdge {
        /// The repeated edge.
        edge: EdgeIx,
    },
    /// The edge is outside the supported configurations.
    OutsideDomain {
        /// The edge.
        edge: EdgeIx,
        /// What rules it out.
        reason: BlendDomain,
    },
    /// The edge does not lie between the chamfer's reference face and another
    /// face.
    ReferenceFace {
        /// The edge.
        edge: EdgeIx,
    },
    /// The tool could not be generated (for example a blend that would
    /// reach the axis of a circular edge).
    Tool {
        /// The edge.
        edge: EdgeIx,
        /// The generator's refusal.
        error: BuildError,
    },
    /// The Boolean engine refused to shape or to apply the tool.
    Boolean {
        /// The edge.
        edge: EdgeIx,
        /// The engine's refusal.
        error: BooleanError,
    },
    /// The tool does not lie wholly inside the solid (convex edge) or wholly
    /// outside it (concave edge), leaves one of the two faces before its
    /// contact curve, or changes the number of solids: the blend is too large
    /// for a neighbouring face or runs into other geometry.
    Interference {
        /// The edge whose tool interferes.
        edge: EdgeIx,
    },
    /// A volume needed for the interference test could not be measured.
    Measure {
        /// The edge.
        edge: EdgeIx,
    },
    /// Certified: the blended boundary touches or passes through itself (a
    /// chamfer that grazes the edge of a pocket).
    NotEmbedded {
        /// How.
        kind: ViolationKind,
        /// What the two faces that meet come from.
        between: [Option<FaceOrigin>; 2],
        /// A point where they do.
        at: [f64; 3],
    },
    /// Whether the blended boundary meets itself could not be decided.
    EmbeddingUndecided {
        /// The undecided predicate.
        what: &'static str,
        /// What the two faces concerned come from.
        between: [Option<FaceOrigin>; 2],
        /// A point nearby, when one is known.
        near: Option<[f64; 3]>,
    },
}

impl core::fmt::Display for BlendError {
    fn fmt(&self, formatter: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(formatter, "edge blend refused: {self:?}")
    }
}

impl std::error::Error for BlendError {}

/// What a face of a blended solid comes from. Indices are the input's.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FaceOrigin {
    /// The face is (a piece of) this face of the input.
    Face(FaceIx),
    /// The face blends this edge.
    Edge(EdgeIx),
    /// The face rounds or cuts the corner that was at this vertex.
    Vertex(VertexIx),
}

/// A blended solid and where its faces come from.
#[derive(Debug, Clone, PartialEq)]
pub struct Blended {
    /// The solid.
    pub brep: Brep,
    /// For each face of `brep` what it comes from; never empty. Several
    /// entries mean that pieces from several places were joined into one
    /// face.
    pub origins: Vec<Vec<FaceOrigin>>,
}

/// Blend `edges` of `brep`.
///
/// [`blend_edges_traced`] without the lineage of the created faces.
pub fn blend_edges(brep: &Brep, edges: &[EdgeIx], blend: EdgeBlend) -> Result<Brep, BlendError> {
    blend_edges_traced(brep, edges, blend).map(|blended| blended.brep)
}

/// Blend `edges` of `brep` and say what every face of the result comes from.
///
/// Every edge is named by its index in the input; the order of the edges
/// does not matter to the shape of the result. The result is produced by the
/// Boolean engine, so its indices are new; faces, edges and vertices keep
/// their `sources`. See the module documentation for the supported edges and
/// the refusals.
pub fn blend_edges_traced(
    brep: &Brep,
    edges: &[EdgeIx],
    blend: EdgeBlend,
) -> Result<Blended, BlendError> {
    let (size, reference) = match blend {
        EdgeBlend::Chamfer { distance } => (Size::Distances([distance; 2]), None),
        EdgeBlend::ChamferDistances { on, distances } => (Size::Distances(distances), Some(on)),
        EdgeBlend::ChamferAngle {
            on,
            distance,
            angle,
        } => (Size::Angle(distance, angle), Some(on)),
        EdgeBlend::Fillet { radius } => (Size::Radius(radius), None),
    };
    let numbers = match size {
        Size::Radius(radius) => [radius; 2],
        Size::Distances(distances) => distances,
        Size::Angle(distance, angle) => [distance, angle],
    };
    if numbers.iter().any(|n| !(n.is_finite() && *n > 0.0)) {
        return Err(BlendError::InvalidSize);
    }
    for (position, &edge) in edges.iter().enumerate() {
        if edges[..position].contains(&edge) {
            return Err(BlendError::DuplicateEdge { edge });
        }
        if edge.0 >= brep.edges.len() {
            return Err(BlendError::InvalidIndex);
        }
    }
    if reference.is_some_and(|face| face.0 >= brep.faces.len()) {
        return Err(BlendError::InvalidIndex);
    }
    crate::boolean::validate::validate(brep).map_err(|_| BlendError::InvalidIndex)?;
    let input = Traced::itself(brep.clone());
    if edges.is_empty() {
        return Ok(Blended {
            brep: input.brep,
            origins: input.faces,
        });
    }
    let jobs: Vec<Job> = edges
        .iter()
        .map(|&edge| Job {
            edge,
            origin: FaceOrigin::Edge(edge),
            report: edge,
            near: Vec::new(),
        })
        .collect();
    let order = Order {
        size,
        reference: reference.map(|face| vec![face.0]),
    };
    let Traced { brep, faces, .. } = run(&input, &jobs, &order)?;
    crate::embed::certify(&brep).map_err(|unfit| {
        let origin = |f: FaceIx| faces.get(f.0).and_then(|o| o.first()).copied();
        match unfit {
            Unfit::Meets { kind, faces, at } => BlendError::NotEmbedded {
                kind,
                between: faces.map(origin),
                at: at.to_array(),
            },
            Unfit::Undecided { what, faces, near } => BlendError::EmbeddingUndecided {
                what,
                between: faces.map(origin),
                near: near.map(|p| p.to_array()),
            },
        }
    })?;
    Ok(Blended {
        brep,
        origins: faces,
    })
}
