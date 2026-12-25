//! Canonical, versioned s-expression text format for whole documents.
//!
//! ```text
//! kfeature-document 4
//! (settings (combine-strategy general))
//! (parameters (param "L" "40 mm") ...)
//! (features (feature 1 "plate" false (extrude ...)) ...)
//! (next-id 3)
//! ```
//!
//! Expressions are stored as their verbatim source strings, so numbers keep
//! exactly the text the user (or [`crate::Expr::number`], which uses Rust's
//! shortest round-trip `{}` formatting) wrote. [`write_document`] is
//! canonical: one fixed field order and a deterministic line layout.
//! [`parse_document`] reports malformed input as a typed [`ParseError`]
//! with line and column and never panics.
//!
//! Versions: 2 adds the `settings` list, sketch features, sketch profiles,
//! and sketch face roles (see [`sketch`](self) for their syntax). 3 adds
//!
//! ```text
//! (sphere (placement ...) "R")
//! (cone (placement ...) "R1" "R2" "H")
//! (torus (placement ...) "R" "r")
//! (revolve (placement ...) <profile>
//!   (axis-points ("x0" "y0") ("x1" "y1")) | (axis-line <sketch line id>)
//!   (full-turn) | (angle "270 deg")
//!   <combine mode>)
//! (chamfer (body f o) (edges <edge> ...) "d")
//! (fillet (body f o) (edges <edge> ...) "r")
//! ```
//!
//! where `<edge>` is `(edge <face name> <face name>)` or, with an ordinal,
//! `(edge <face name> <face name> n)`, and the face roles `(cone-side)`,
//! `(sphere-face)`, `(torus-face)`, `(blend i)`.
//! Version 4 adds
//!
//! ```text
//! (shell (body f o) (open <face name> ...) "t" inward|outward)
//! (offset-faces (body f o) (offsets (offset <face name> "d") ...))
//! (mirror (body f o) (placement ...) image|copy|unite)
//! (scale (body f o) ("x" "y" "z") "k")
//! (sweep (placement ...) <profile>
//!   (path (line "L") (arc "R" "angle" ("tx" "ty")) ...) <combine mode>)
//! (body-pattern (body f o) <layout> true|false)
//! ```
//!
//! the name steps `(mirror f)`, `(shell f)`, `(piece j)`, `(instance f k)`,
//! and the sketch table `(extended-constraints ...)`.
//! Version 5 adds the rollback marker (the number of active features), the
//! named configurations, and
//!
//! ```text
//! (settings (combine-strategy general) (rollback 3))
//! (parameters ...)
//! (configurations (configuration "M8" (set "d" "8 mm") ...) ...)
//!
//! (draft (body f o) (faces <face name> ...) (placement ...) "3 deg")
//! (move-faces (body f o) (faces <face name> ...) (motion ...))
//! (replace-face (body f o) <face name> (placement ...)
//!   (plane) | (cylinder "R") | (sphere "R"))
//! ```
//!
//! Version 6 adds the options of an extrusion, any of them in this order
//! after its combine mode, and the unequal chamfers:
//!
//! ```text
//! (extrude (placement ...) <profile> "d" <combine mode>
//!   (symmetric) | (backward "d2")
//!   (draft "3 deg" through|folded) (offset "o") (wall "out" "in"))
//! (chamfer (body f o) (edges <edge> ...) "d"
//!   (other-distance "d2" <face name>) | (angle "30 deg" <face name>))
//! ```
//!
//! and the name steps `(wall outer|inner)` and `(corner)`.
//!
//! Version 7 adds free-form sketch geometry with its constraints, driven
//! dimensions, named measures and layout sketches (in [`sketch`](self)), and
//!
//! ```text
//! (drill (body f o) (placement ...)
//!   (at ("x" "y") ...) | (at-points <sketch> <point id> ...)
//!   "diameter" (blind "depth") | (through-all)
//!   (plain) | (counterbore "D" "depth") | (countersink "D" "angle")
//!   (tip "118 deg"))                     ; the tip only when there is one
//! (split (body f o) (placement ...) both|above|below)
//! ```
//!
//! the profile `(path-profile <sketch> "thickness" (line i) | (arc i) ...)`,
//! the extrusion extents `(through-all one-way|both-ways)` and
//! `(up-to-face (body f o) <face name>)`, the layouts
//! `(grid <direction> <direction> ("du" "dv") ("nu" "nv"))`,
//! `(sketch-points <sketch> (<point id> ...) "count")` with an optional
//! count, and `(skipping <layout> (<instance> ...))`, and the face roles
//! `(entry-wall)`, `(entry-floor)`, `(drill-tip)`, `(path-left line i)`,
//! `(path-right line i)`, `(path-start)`, `(path-end)`,
//! `(path-corner line i)`.
//!
//! Version 8 adds the deletion of faces,
//!
//! ```text
//! (delete-faces (body f o) (faces <face name> ...))
//! ```
//!
//! the setting `(piece-names by-source|by-position)` after the strategy (by
//! position where it is missing; see [`PieceNames`]), and the name step
//! `(beside <face name> ...)`, whose names are in ascending order and have
//! no `split` or `beside` steps.
//!
//! Each construct is accepted only under a header of the version that
//! introduced it or later ([`ParseErrorKind::NewerConstruct`]); older
//! texts parse unchanged. Version 1 texts have no settings and regenerate
//! with [`CombineStrategy::Certified`], the only Boolean behavior version 1
//! had. The writer keeps the version a document was read from, so an older
//! canonical text is written back byte for byte, and moves to a newer one
//! only for a construct that needs it.

mod decode;
mod encode;
pub mod sexpr;
mod shapes;
mod sketch;
mod sketch_free;
#[cfg(test)]
pub(crate) mod tests;
#[cfg(test)]
pub(crate) mod tests_shapes;
#[cfg(test)]
mod tests_v4;
#[cfg(test)]
pub(crate) mod tests_v5;
#[cfg(test)]
pub(crate) mod tests_v6;
#[cfg(test)]
pub(crate) mod tests_v7;
#[cfg(test)]
mod tests_v8;
mod version;

use std::fmt;

#[cfg(doc)]
use crate::document::CombineStrategy;
use crate::document::{DocError, Document};
use crate::expr::ExprError;
#[cfg(doc)]
use crate::naming::PieceNames;
use crate::params::ParamError;

/// Format magic on the first line.
pub const MAGIC: &str = "kfeature-document";
/// Current format version.
pub const VERSION: u32 = 8;
/// Version a document that was not read from a text is written in while it
/// uses nothing newer. A new one does: [`PieceNames::BySource`].
pub const BASE_VERSION: u32 = 4;
/// Oldest version this reader accepts.
pub const OLDEST_VERSION: u32 = 1;

/// What is wrong with a document text.
#[derive(Debug, Clone, PartialEq)]
pub enum ParseErrorKind {
    /// A character that starts no token.
    UnexpectedChar(char),
    /// A string without its closing quote.
    UnterminatedString,
    /// An invalid string escape.
    BadEscape,
    /// A list without its closing parenthesis.
    UnclosedList,
    /// A `)` without a matching `(`.
    UnbalancedClose,
    /// Lists nested deeper than [`sexpr::MAX_NESTING`].
    TooDeep,
    /// The text does not start with `kfeature-document <version>`.
    BadHeader,
    /// The version is not supported by this reader.
    UnsupportedVersion(String),
    /// A different construct was expected.
    Expected {
        /// What the grammar required.
        expected: &'static str,
        /// What was found.
        found: String,
    },
    /// An expression string does not parse.
    Expr(ExprError),
    /// A parameter definition is invalid.
    Param(ParamError),
    /// A sketch description is invalid (rebuilt through
    /// `Sketch::from_snapshot`).
    Sketch(ksketch::SketchError),
    /// The assembled document is inconsistent.
    Document(DocError),
    /// A construct of a later format version than the text's header.
    NewerConstruct {
        /// The construct (feature kind, face role, name step, sketch
        /// table, or document-level list).
        construct: &'static str,
        /// The first version that has it.
        since: u32,
    },
}

/// Typed parse failure with a 1-based position.
#[derive(Debug, Clone, PartialEq)]
pub struct ParseError {
    /// Problem.
    pub kind: ParseErrorKind,
    /// Line.
    pub line: usize,
    /// Character column.
    pub column: usize,
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}:{}: {:?}", self.line, self.column, self.kind)
    }
}

impl std::error::Error for ParseError {}

/// Write a document in the canonical text format.
pub fn write_document(document: &Document) -> String {
    encode::write(document)
}

/// Parse a document from the text format.
pub fn parse_document(text: &str) -> Result<Document, ParseError> {
    decode::parse(text)
}

impl Document {
    /// Canonical text form; see [`write_document`].
    pub fn to_text(&self) -> String {
        write_document(self)
    }

    /// Parse the text form; see [`parse_document`].
    pub fn from_text(text: &str) -> Result<Document, ParseError> {
        parse_document(text)
    }
}
