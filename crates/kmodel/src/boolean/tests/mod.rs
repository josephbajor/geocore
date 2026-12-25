//! Boolean engine tests against independent oracles.

#![allow(clippy::unwrap_used, clippy::expect_used, missing_docs)]

mod blends;
mod corner;
pub(crate) mod corpus;
pub(crate) mod fixtures;
mod general_position;
mod matrix;
mod monge;
pub(crate) mod occt;
mod oracles;
mod random_chains;
mod revolved;
mod sections;
mod smoke;
mod smooth;
mod touching;
