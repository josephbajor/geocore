//! `kmodel` - Layer 3 general modeling over a neutral boundary representation.
//!
//! General modeling operations are written once against the plain-value
//! [`brep::Brep`] form rather than per input configuration. Bodies are read
//! out of the topology store, combined or edited by algorithms that decide
//! every topological question with certified tolerant predicates and refuse
//! what they cannot decide, and lowered back through checked transactions.

pub mod brep;
pub mod build;
pub mod check;
pub mod extract;
pub mod materialize;
pub mod normalize;
