//! Neutral boundary-representation form shared by general modeling operations.
//!
//! A [`Brep`] is a plain-value description of one or more closed solids. It is
//! the contract between three independent stages:
//!
//! 1. *extraction* reads committed `ktopo` bodies into this form;
//! 2. *operations* (general Booleans, sweeps, local edits) consume and produce
//!    this form using only geometry and combinatorics;
//! 3. *materialization* lowers this form into a checked `ktopo` transaction.
//!
//! The form deliberately carries no proofs, pcurves, tolerances, or store
//! handles other than optional source-entity lineage. Parameter-space curves
//! are derived at materialization from the carrier classes.
//!
//! # Conventions
//!
//! These are invariants every producer must establish and every consumer may
//! rely on. They are stated once here so that independently written stages
//! agree.
//!
//! * **Surface normal.** A plane's natural normal is its frame `z`. A
//!   cylinder's and a cone's natural normal point away from the axis, a
//!   sphere's away from its center, and a torus's away from its spine circle.
//! * **Face sense.** [`BrepFace::sense`] is `Forward` when the outward normal
//!   of the solid (pointing away from material) equals the natural surface
//!   normal, and `Reversed` when it is the opposite. A cylindrical hole is a
//!   `Reversed` cylinder face.
//! * **Edge direction.** An edge runs in the direction of increasing carrier
//!   parameter. A bounded edge has `range.0 < range.1`, starts at
//!   `vertices[0]` (parameter `range.0`), and ends at `vertices[1]`. For a
//!   circle or ellipse carrier the range is one continuous window that is
//!   strictly shorter than a full turn; it may extend past `2π` to cross the
//!   parameter origin. A bounded edge whose two vertices are the same vertex
//!   is not allowed; a complete circle or ellipse is a [`EdgeSpan::Ring`]
//!   with no vertex.
//! * **Loop orientation.** A loop is a closed chain of edge uses. Walking the
//!   uses in order, with the solid's outward normal pointing at the viewer,
//!   the face interior lies on the left. Outer boundaries are therefore
//!   counter-clockwise and hole boundaries clockwise as seen from outside.
//!   Consecutive uses share a vertex: the end of one use is the start of the
//!   next. A ring edge forms a loop by itself.
//! * **Edge use sense.** [`EdgeUse::sense`] is `Forward` when the loop
//!   traverses the edge in its own direction, `Reversed` otherwise.
//! * **Manifold solids.** Within one solid every edge is used exactly twice,
//!   once in each direction, by faces of the same shell. Faces of one shell
//!   are connected through shared edges.
//! * **No seam edges.** No edge is used twice by one face. A complete
//!   cylindrical or conical band is one face with two ring loops; partial
//!   bands are bounded by arcs and straight rulings. A spherical cap is one
//!   face with one ring loop.
//! * **Closed faces.** A face has at least one loop, except a face that
//!   covers a whole sphere or a whole torus, which has none.
//! * **Regular faces.** A cone face does not contain or touch the cone's
//!   apex. Sphere poles and the parameter origins of periodic surfaces have
//!   no topological meaning: a face may contain or cross them freely.
//! * **Shared geometry.** Faces on the same carrier surface may reference the
//!   same [`SurfaceIx`], and edges on the same carrier curve the same
//!   [`CurveIx`], but equal geometry is not required to be shared.

use kgeom::curve::{Circle, Ellipse, Line};
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::Point3;
use ktopo::entity::{EdgeId, FaceId, Sense, VertexId};

/// Index of a carrier surface in [`Brep::surfaces`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct SurfaceIx(pub usize);

/// Index of a carrier curve in [`Brep::curves`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct CurveIx(pub usize);

/// Index of a vertex in [`Brep::vertices`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct VertexIx(pub usize);

/// Index of an edge in [`Brep::edges`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct EdgeIx(pub usize);

/// Index of a face in [`Brep::faces`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct FaceIx(pub usize);

/// Carrier surface classes representable in the neutral form.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum BrepSurface {
    /// An unbounded plane.
    Plane(Plane),
    /// An infinite right circular cylinder.
    Cylinder(Cylinder),
    /// An infinite right circular cone (both nappes).
    Cone(Cone),
    /// A sphere.
    Sphere(Sphere),
    /// A ring torus.
    Torus(Torus),
}

/// Carrier curve classes representable in the neutral form.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum BrepCurve {
    /// An unbounded straight line parameterized by arc length.
    Line(Line),
    /// A full circle parameterized by angle.
    Circle(Circle),
    /// A full ellipse parameterized by its parametric angle.
    Ellipse(Ellipse),
}

/// A vertex position with optional source lineage.
#[derive(Debug, Clone, PartialEq)]
pub struct BrepVertex {
    /// Model-space position.
    pub point: Point3,
    /// Source vertex this vertex coincides with, when it is not new.
    pub source: Option<VertexId>,
}

/// The extent of an edge along its carrier curve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum EdgeSpan {
    /// A bounded span between two distinct vertices.
    Bounded {
        /// Increasing carrier parameter interval `(start, end)`.
        range: (f64, f64),
        /// Start and end vertices at `range.0` and `range.1`.
        vertices: [VertexIx; 2],
    },
    /// A complete closed carrier (a full circle or ellipse) with no vertex.
    Ring,
}

/// An edge: a span of a carrier curve shared by two face uses.
#[derive(Debug, Clone, PartialEq)]
pub struct BrepEdge {
    /// Carrier curve.
    pub curve: CurveIx,
    /// Extent along the carrier.
    pub span: EdgeSpan,
    /// Source edges this edge lies on; empty for a newly created edge.
    pub sources: Vec<EdgeId>,
}

/// One directed use of an edge by a loop.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct EdgeUse {
    /// The used edge.
    pub edge: EdgeIx,
    /// Whether the loop traverses the edge in its own direction.
    pub sense: Sense,
}

/// A closed chain of edge uses bounding a face.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BrepLoop {
    /// Uses in traversal order, face interior on the left seen from outside.
    pub uses: Vec<EdgeUse>,
}

/// A face: a connected region of one carrier surface.
#[derive(Debug, Clone, PartialEq)]
pub struct BrepFace {
    /// Carrier surface.
    pub surface: SurfaceIx,
    /// Outward normal relative to the natural surface normal.
    pub sense: Sense,
    /// Boundary loops; empty only for a whole sphere or a whole torus.
    pub loops: Vec<BrepLoop>,
    /// Source faces this face derives from; empty for a newly created face.
    pub sources: Vec<FaceId>,
}

/// A connected closed set of faces.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BrepShell {
    /// Member faces.
    pub faces: Vec<FaceIx>,
}

/// One solid: an exterior shell and the shells of its internal cavities.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BrepSolid {
    /// Exterior boundary; outward normals point away from the solid.
    pub outer: BrepShell,
    /// Cavity boundaries; outward normals point into each cavity.
    pub cavities: Vec<BrepShell>,
}

/// One or more closed solids over shared geometry and topology tables.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Brep {
    /// Carrier surfaces.
    pub surfaces: Vec<BrepSurface>,
    /// Carrier curves.
    pub curves: Vec<BrepCurve>,
    /// Vertices.
    pub vertices: Vec<BrepVertex>,
    /// Edges.
    pub edges: Vec<BrepEdge>,
    /// Faces.
    pub faces: Vec<BrepFace>,
    /// Solids; each face belongs to exactly one shell of exactly one solid.
    pub solids: Vec<BrepSolid>,
}

impl Brep {
    /// Append every solid of `other` to this form.
    ///
    /// The tables of `other` are copied after this form's tables and every
    /// index is shifted accordingly, so the two sets of solids share no
    /// carrier, vertex, edge, or face. The result satisfies the conventions
    /// whenever both operands do and their solids do not overlap.
    pub fn append(&mut self, other: &Brep) {
        let surfaces = self.surfaces.len();
        let curves = self.curves.len();
        let vertices = self.vertices.len();
        let edges = self.edges.len();
        let faces = self.faces.len();
        let shell = |shell: &BrepShell| BrepShell {
            faces: shell
                .faces
                .iter()
                .map(|face| FaceIx(face.0 + faces))
                .collect(),
        };

        self.surfaces.extend_from_slice(&other.surfaces);
        self.curves.extend_from_slice(&other.curves);
        self.vertices.extend_from_slice(&other.vertices);
        self.edges.extend(other.edges.iter().map(|edge| BrepEdge {
            curve: CurveIx(edge.curve.0 + curves),
            span: match edge.span {
                EdgeSpan::Bounded {
                    range,
                    vertices: [start, end],
                } => EdgeSpan::Bounded {
                    range,
                    vertices: [VertexIx(start.0 + vertices), VertexIx(end.0 + vertices)],
                },
                EdgeSpan::Ring => EdgeSpan::Ring,
            },
            sources: edge.sources.clone(),
        }));
        self.faces.extend(other.faces.iter().map(|face| {
            BrepFace {
                surface: SurfaceIx(face.surface.0 + surfaces),
                sense: face.sense,
                loops: face
                    .loops
                    .iter()
                    .map(|boundary| BrepLoop {
                        uses: boundary
                            .uses
                            .iter()
                            .map(|edge_use| EdgeUse {
                                edge: EdgeIx(edge_use.edge.0 + edges),
                                sense: edge_use.sense,
                            })
                            .collect(),
                    })
                    .collect(),
                sources: face.sources.clone(),
            }
        }));
        self.solids
            .extend(other.solids.iter().map(|solid| BrepSolid {
                outer: shell(&solid.outer),
                cavities: solid.cavities.iter().map(&shell).collect(),
            }));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{build, check::check_brep, measure};
    use kcore::tolerance::Tolerances;
    use kgeom::frame::Frame;

    #[test]
    fn appended_solids_keep_the_conventions_and_add_their_measures() {
        let far = Frame::new(
            Point3::new(10.0, 0.0, 0.0),
            kgeom::vec::Vec3::new(0.0, 1.0, 0.0),
            kgeom::vec::Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        let block = build::block(&Frame::world(), [2.0, 3.0, 4.0]).unwrap();
        let cylinder = build::cylinder(&far, 1.5, 2.0).unwrap();
        let mut both = Brep::default();
        both.append(&block);
        both.append(&cylinder);

        check_brep(&both, Tolerances::default()).unwrap();
        assert_eq!(both.solids.len(), 2);
        assert_eq!(both.faces.len(), block.faces.len() + cylinder.faces.len());
        let expected = measure::volume(&block).unwrap() + measure::volume(&cylinder).unwrap();
        // One sum over all faces rounds differently from two partial sums.
        assert!((measure::volume(&both).unwrap() - expected).abs() <= 1e-12 * expected);
        // The second solid's tables are the cylinder's, shifted.
        let shift = block.faces.len();
        assert_eq!(
            both.solids[1].outer.faces,
            cylinder.solids[0]
                .outer
                .faces
                .iter()
                .map(|face| FaceIx(face.0 + shift))
                .collect::<Vec<_>>()
        );
        // Appending to an empty form is the identity.
        let mut alone = Brep::default();
        alone.append(&cylinder);
        assert_eq!(alone, cylinder);
    }
}
