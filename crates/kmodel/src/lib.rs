//! `kmodel` - Layer 3 general modeling over a neutral boundary representation.
//!
//! General modeling operations are written once against the plain-value
//! [`brep::Brep`] form rather than per input configuration. Bodies are read
//! out of the topology store, combined or edited by algorithms that decide
//! every topological question with certified tolerant predicates and refuse
//! what they cannot decide, and lowered back through checked transactions.

// Test support shared with other crates names this one from outside.
#[cfg(test)]
extern crate self as kmodel;

pub mod blend;
pub mod boolean;
pub mod brep;
pub mod build;
pub mod check;
pub mod embed;
pub mod extract;
pub mod freeform;
mod geom;
mod geom_meet;
mod geom_rev;
mod geom_roots;
mod geom_track;
pub mod materialize;
pub mod measure;
pub mod normalize;
pub mod numeric;
pub mod offset;
pub mod query;
pub mod resurface;
pub mod sew;
pub mod ssi;
pub mod tess;
pub mod transform;
