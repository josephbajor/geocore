//! Typed errors of the STEP reader and writer.

use core::fmt;

use kmodel::check::BrepCheckError;
use kmodel::freeform::FreeformError;
use kmodel::normalize::NormalizeError;
use kmodel::sew::SewError;
use kmodel::ssi::SsiError;
use kmodel::ssi::recover::RecoverError;

use crate::document::DocumentError;

/// A data-section instance named in an error: its instance name `#id` and the
/// line where it starts.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct At {
    /// Instance name (`#id`).
    pub id: u64,
    /// 1-based line of the instance in the file.
    pub line: usize,
}

impl fmt::Display for At {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "#{} (line {})", self.id, self.line)
    }
}

/// Why a STEP file could not be read into solids.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StepReadError {
    /// The input bytes are not UTF-8 text.
    NotText {
        /// Byte offset of the first invalid sequence.
        offset: usize,
    },
    /// The exchange structure is malformed.
    Syntax {
        /// 1-based line.
        line: usize,
        /// What the parser expected.
        expected: &'static str,
    },
    /// The file ends inside a construct (truncated file).
    UnexpectedEnd {
        /// 1-based line where the input ended.
        line: usize,
    },
    /// Aggregates or references nest deeper than the configured bound.
    NestingTooDeep {
        /// 1-based line.
        line: usize,
        /// The bound.
        limit: usize,
    },
    /// A numeric literal does not fit (integer overflow, infinite real).
    NumberOutOfRange {
        /// 1-based line.
        line: usize,
    },
    /// Two instances share one instance name.
    DuplicateInstance {
        /// Instance name.
        id: u64,
        /// Line of the second definition.
        line: usize,
    },
    /// A reference names an instance that does not exist.
    MissingInstance {
        /// The missing instance name.
        id: u64,
        /// The referencing instance.
        referenced_by: At,
    },
    /// A chain of references returns to an instance already on it.
    CyclicReference {
        /// The instance closing the cycle.
        at: At,
    },
    /// An entity has the wrong number of parameters.
    WrongParameterCount {
        /// The instance.
        at: At,
        /// Entity name.
        entity: String,
        /// Expected count.
        expected: usize,
        /// Found count.
        found: usize,
    },
    /// A parameter has the wrong type.
    WrongParameterType {
        /// The instance.
        at: At,
        /// Entity name.
        entity: String,
        /// 0-based parameter index.
        index: usize,
        /// What was expected.
        expected: &'static str,
    },
    /// A reference leads to an entity of a class that cannot appear there.
    UnexpectedEntity {
        /// The referenced instance.
        at: At,
        /// Its entity name.
        entity: String,
        /// What was expected.
        expected: &'static str,
    },
    /// An entity class outside the supported subset is part of a solid.
    Unsupported {
        /// The instance.
        at: At,
        /// Its entity name (complex instances: partial names joined by `+`).
        entity: String,
    },
    /// Geometry is degenerate or not finite.
    InvalidGeometry {
        /// The instance.
        at: At,
        /// What is wrong.
        reason: &'static str,
    },
    /// A vertex is farther from its edge's curve than the tolerance.
    VertexOffCurve {
        /// The edge.
        edge: At,
        /// The vertex instance name.
        vertex: u64,
        /// Distance in metres.
        distance: f64,
    },
    /// An edge is farther from a face's surface than the tolerance.
    CurveOffSurface {
        /// The edge.
        edge: At,
        /// The face instance name.
        face: u64,
        /// A distance in metres found between them.
        distance: f64,
    },
    /// An edge whose curve is given approximately (a B-spline, a polyline, a
    /// hyperbola or parabola) was not proven to follow the intersection of
    /// its two faces' surfaces.
    EdgeCurve {
        /// The edge.
        edge: At,
        /// Entity name of the curve.
        entity: String,
        /// Why.
        error: RecoverError,
    },
    /// A spline curve or surface is outside the canonical class of the form
    /// (degree, pieces, positive weights, one tangent everywhere, regular),
    /// or a swept surface has no carrier.
    Spline {
        /// The curve or surface.
        at: At,
        /// Its entity name.
        entity: String,
        /// Why.
        error: FreeformError,
    },
    /// An edge with a spline on it (its curve or a face's surface) was not
    /// proven to lie on that face.
    SplineEdge {
        /// The edge.
        edge: At,
        /// The face instance name.
        face: u64,
        /// Why.
        error: FreeformError,
    },
    /// An edge's topology disagrees with its geometry.
    InconsistentEdge {
        /// The edge.
        edge: At,
        /// What is inconsistent.
        reason: &'static str,
    },
    /// A face's boundary encloses non-positive area seen from its outward
    /// side: its orientation flags contradict its geometry.
    InconsistentOrientation {
        /// The face.
        face: At,
        /// Signed area in square metres.
        area: f64,
    },
    /// A solid with spline carriers does not bound a solid the right way
    /// round, or that could not be decided.
    NotOriented {
        /// The solid.
        solid: At,
        /// Why (indices refer to the solid as read).
        error: BrepCheckError,
    },
    /// The faces of one shell are not connected through shared edges: the
    /// shell bounds several pieces, or lists a closed face more than once.
    DisconnectedShell {
        /// The solid.
        solid: At,
        /// Number of connected pieces found.
        pieces: usize,
    },
    /// Units or the geometric context cannot be interpreted.
    Units {
        /// The instance.
        at: At,
        /// What is wrong.
        reason: &'static str,
    },
    /// A solid's placement cannot be determined unambiguously.
    Placement {
        /// The solid or representation.
        at: At,
        /// What is wrong.
        reason: &'static str,
    },
    /// The file contains no supported solid.
    NoSolids,
    /// A configured resource bound was exceeded.
    LimitExceeded {
        /// What was bounded.
        what: &'static str,
        /// The bound.
        limit: usize,
    },
    /// A solid's boundary could not be normalized into the kernel form.
    Normalize {
        /// The solid.
        solid: At,
        /// The normalization refusal (indices refer to the solid's raw form).
        error: NormalizeError,
    },
    /// Faces that share no edges in the file were not sewn into solids; a
    /// gap is reported with its size.
    Sewing {
        /// The surface model (the first of its representation) or solid.
        model: At,
        /// Why; face indices refer to `faces`.
        error: Box<SewError>,
        /// The faces, in the order handed to [`kmodel::sew`].
        faces: Vec<At>,
    },
}

impl fmt::Display for StepReadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotText { offset } => write!(f, "input is not UTF-8 at byte {offset}"),
            Self::Syntax { line, expected } => write!(f, "line {line}: expected {expected}"),
            Self::UnexpectedEnd { line } => write!(f, "line {line}: unexpected end of file"),
            Self::NestingTooDeep { line, limit } => {
                write!(f, "line {line}: nesting deeper than {limit}")
            }
            Self::NumberOutOfRange { line } => write!(f, "line {line}: number out of range"),
            Self::DuplicateInstance { id, line } => {
                write!(f, "line {line}: instance #{id} defined twice")
            }
            Self::MissingInstance { id, referenced_by } => {
                write!(f, "{referenced_by} references missing #{id}")
            }
            Self::CyclicReference { at } => write!(f, "{at}: cyclic reference"),
            Self::WrongParameterCount {
                at,
                entity,
                expected,
                found,
            } => write!(f, "{at} {entity}: {found} parameters, expected {expected}"),
            Self::WrongParameterType {
                at,
                entity,
                index,
                expected,
            } => write!(f, "{at} {entity}: parameter {index} is not {expected}"),
            Self::UnexpectedEntity {
                at,
                entity,
                expected,
            } => write!(f, "{at}: {entity} where {expected} was expected"),
            Self::Unsupported { at, entity } => write!(f, "{at}: unsupported entity {entity}"),
            Self::InvalidGeometry { at, reason } => write!(f, "{at}: {reason}"),
            Self::VertexOffCurve {
                edge,
                vertex,
                distance,
            } => write!(
                f,
                "{edge}: vertex #{vertex} lies {distance:e} m off the curve"
            ),
            Self::CurveOffSurface {
                edge,
                face,
                distance,
            } => write!(f, "{edge}: edge lies {distance:e} m off face #{face}"),
            Self::EdgeCurve {
                edge,
                entity,
                error,
            } => write!(f, "{edge}: {entity}: {error}"),
            Self::Spline { at, entity, error } => write!(f, "{at} {entity}: {error}"),
            Self::SplineEdge { edge, face, error } => {
                write!(f, "{edge}: not certified on face #{face}: {error}")
            }
            Self::InconsistentEdge { edge, reason } => write!(f, "{edge}: {reason}"),
            Self::InconsistentOrientation { face, area } => {
                write!(f, "{face}: face boundary encloses signed area {area:e} m^2")
            }
            Self::NotOriented { solid, error } => write!(f, "{solid}: {error}"),
            Self::DisconnectedShell { solid, pieces } => {
                write!(f, "{solid}: a shell is in {pieces} separate pieces")
            }
            Self::Units { at, reason } => write!(f, "{at}: {reason}"),
            Self::Placement { at, reason } => write!(f, "{at}: {reason}"),
            Self::NoSolids => write!(f, "no supported solid in the file"),
            Self::LimitExceeded { what, limit } => write!(f, "more than {limit} {what}"),
            Self::Normalize { solid, error } => write!(f, "{solid}: {error}"),
            Self::Sewing { model, error, .. } => write!(f, "{model}: {error}"),
        }
    }
}

impl std::error::Error for StepReadError {}

/// Why a [`kmodel::brep::Brep`] could not be written as STEP.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StepWriteError {
    /// The B-rep has no solid.
    NoSolids,
    /// An index refers past the end of its table.
    IndexOutOfRange {
        /// Which table.
        table: &'static str,
        /// The index.
        index: usize,
    },
    /// A coordinate, radius, or parameter is not finite.
    NonFinite {
        /// What carried the value.
        what: &'static str,
    },
    /// A carrier class this writer does not support.
    UnsupportedCarrier {
        /// `"curves"` or `"surfaces"`.
        table: &'static str,
        /// The index.
        index: usize,
    },
    /// A ring edge whose carrier does not close.
    RingOnLine {
        /// The edge index.
        edge: usize,
    },
    /// A face loop with no edge use.
    EmptyLoop {
        /// The face index.
        face: usize,
    },
    /// A face with no loop on a carrier other than a sphere or torus.
    EmptyFace {
        /// The face index.
        face: usize,
    },
    /// The seams a face on a periodic carrier needs could not be placed
    /// (its loops do not form a band, cap, or disc the writer recognizes, or
    /// every seam position crosses another loop).
    PeriodicFace {
        /// The face index.
        face: usize,
        /// What failed.
        reason: &'static str,
    },
    /// An edge on an intersection curve could not be approximated by a
    /// B-spline within the written accuracy.
    CurveApproximation {
        /// Index of the curve in the B-rep.
        curve: usize,
        /// Why.
        error: SsiError,
    },
    /// The stretch of a closed spline that an edge covers is not a carrier.
    SplineStretch {
        /// Index of the edge as written (edges of the B-rep come first).
        edge: usize,
        /// Why.
        error: FreeformError,
    },
    /// The product structure of a document is unusable.
    Document(DocumentError),
    /// A solid of a document is not exactly one solid.
    SolidCount {
        /// The product.
        product: usize,
        /// The solid in the product.
        solid: usize,
        /// Solids in its form.
        found: usize,
    },
    /// A colour component is not in `[0, 1]`, or colours a face that does not
    /// exist.
    Colour {
        /// The product.
        product: usize,
        /// The solid in the product.
        solid: usize,
    },
}

impl fmt::Display for StepWriteError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoSolids => write!(f, "nothing to write: no solid"),
            Self::IndexOutOfRange { table, index } => {
                write!(f, "index {index} out of range for {table}")
            }
            Self::NonFinite { what } => write!(f, "non-finite {what}"),
            Self::UnsupportedCarrier { table, index } => {
                write!(f, "unsupported carrier class at {table}[{index}]")
            }
            Self::RingOnLine { edge } => {
                write!(f, "ring edge {edge} is on a curve that does not close")
            }
            Self::EmptyLoop { face } => write!(f, "face {face} has an empty loop"),
            Self::EmptyFace { face } => write!(f, "face {face} has no loop"),
            Self::PeriodicFace { face, reason } => {
                write!(f, "face {face} on a periodic carrier: {reason}")
            }
            Self::CurveApproximation { curve, error } => {
                write!(f, "curves[{curve}] as a B-spline: {error}")
            }
            Self::SplineStretch { edge, error } => write!(f, "edge {edge}: {error}"),
            Self::Document(error) => write!(f, "{error}"),
            Self::SolidCount {
                product,
                solid,
                found,
            } => write!(
                f,
                "solid {solid} of product {product} holds {found} solids, expected one"
            ),
            Self::Colour { product, solid } => {
                write!(f, "unusable colour on solid {solid} of product {product}")
            }
        }
    }
}

impl std::error::Error for StepWriteError {}
