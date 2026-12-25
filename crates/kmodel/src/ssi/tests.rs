//! Tests of the surface/surface intersection module against independent
//! oracles: implicit equations, hand-derived catalogues, closed forms,
//! integral identities, and OpenCascade reference fixtures.

mod catalogue;
mod closed_forms;
mod occt;
mod queries;
pub(crate) mod support;
mod sweeps;
