//! `kstep` - STEP (ISO 10303-21) interchange over the neutral B-rep form.
//!
//! This crate reads and writes boundary-representation solids as STEP
//! exchange files. It works purely on the plain-value [`kmodel::brep::Brep`]
//! form: export consumes a `Brep`, import produces one, and the store boundary
//! stays in `kmodel`.
