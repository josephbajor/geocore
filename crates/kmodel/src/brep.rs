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
//!   cylinder's natural normal points radially away from its axis.
//! * **Face sense.** [`BrepFace::sense`] is `Forward` when the outward normal
//!   of the solid (pointing away from material) equals the natural surface
//!   normal, and `Reversed` when it is the opposite. A cylindrical hole is a
//!   `Reversed` cylinder face.
//! * **Edge direction.** An edge runs in the direction of increasing carrier
//!   parameter. A bounded edge has `range.0 < range.1`, starts at
//!   `vertices[0]` (parameter `range.0`), and ends at `vertices[1]`. For a
//!   circle carrier the range is one continuous window that is strictly
//!   shorter than a full turn; it may extend past `2π` to cross the parameter
//!   origin. A bounded edge whose two vertices are the same vertex is not
//!   allowed; a complete circle is a [`EdgeSpan::Ring`] with no vertex.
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
//! * **Cylinder faces have no seam edge.** A complete cylindrical band is one
//!   face with two ring loops. Partial bands are bounded by circular arcs and
//!   straight rulings.
//! * **Shared geometry.** Faces on the same carrier surface may reference the
//!   same [`SurfaceIx`], and edges on the same carrier curve the same
//!   [`CurveIx`], but equal geometry is not required to be shared.

use kgeom::curve::{Circle, Line};
use kgeom::surface::{Cylinder, Plane};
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
}

/// Carrier curve classes representable in the neutral form.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum BrepCurve {
    /// An unbounded straight line parameterized by arc length.
    Line(Line),
    /// A full circle parameterized by angle.
    Circle(Circle),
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
    /// A complete closed carrier (a full circle) with no vertex.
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
    /// Boundary loops; a face has at least one loop.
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
