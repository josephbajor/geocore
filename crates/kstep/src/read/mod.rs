//! STEP import of solids.
//!
//! [`read_step`] parses the exchange structure, finds every
//! `MANIFOLD_SOLID_BREP` and `BREP_WITH_VOIDS` (whether or not product
//! structure reaches it), interprets the length unit and uncertainty of the
//! representation context that holds it, places it through assembly
//! transforms (`REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION` with
//! `ITEM_DEFINED_TRANSFORMATION`; one output solid per placement), builds the
//! raw neutral form, verifies vertices on curves and curves on surfaces, and
//! normalizes it with [`kmodel::normalize`]. Everything outside the subset
//! that belongs to a returned solid is a typed refusal.
//!
//! Faces without a solid (surface models, bare shells) and the faces of a
//! solid that do not share their edges go through [`kmodel::sew`], all loose
//! faces of one coordinate space together. [`read_step_document`] returns
//! products and their placements as a tree instead of placed solids.
//!
//! # Resource budget
//!
//! Parsing takes time and memory linear in the input; the caller bounds the
//! input's size. After it: nesting at most [`ReadOptions::max_nesting`]
//! (capped at [`MAX_NESTING_CAP`]), at most [`ReadOptions::max_solids`]
//! placed solids, at most [`ReadOptions::max_topology_reads`] face, bound and
//! edge-use reads over the file, at most [`ReadOptions::max_curve_points`]
//! control points of approximate edge curves (each edge's exact curve is
//! found in work linear in them), fixed bounds on wrapper chains (16),
//! assembly depth (32), unit conversions (8) and the control points of a
//! straight B-spline (4096), and no edge used more than twice in a solid.

mod bodies;
mod geom;
mod model;
mod orient;
pub(crate) mod placement;
mod region;
mod repair;
mod section;
mod settle;
mod shells;
mod soup;
mod spline;
mod styles;
mod swept;
mod topo;
mod tree;
mod units;

use kcore::tolerance::LINEAR_RESOLUTION;
use kmodel::brep::Brep;

use crate::error::StepReadError;
use crate::part21::{self, Param};
use model::Model;
use placement::Rigid;

pub use tree::{StepDocumentImport, read_step_document};

/// Largest accepted [`ReadOptions::max_nesting`].
pub const MAX_NESTING_CAP: usize = 256;

/// Reader limits and tolerances.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReadOptions {
    /// Lower bound of the verification tolerance in metres. The tolerance is
    /// the larger of this and the file's stated length uncertainty.
    pub min_tolerance: f64,
    /// Bound on aggregate nesting in the exchange structure (capped at
    /// [`MAX_NESTING_CAP`] so parsing never exhausts the stack).
    pub max_nesting: usize,
    /// Bound on the number of placed solids produced from one file.
    pub max_solids: usize,
    /// Bound on topological instance reads (faces, bounds and edge uses,
    /// counted once per solid that reaches them) over the whole file. Each
    /// costs bounded work and memory, so this caps the reader's work after
    /// parsing even when many solids share one large shell.
    pub max_topology_reads: usize,
    /// Bound on the control points of edge curves given as B-splines or
    /// polylines, counted once per edge that uses them, and of B-spline
    /// surfaces, over the whole file. Finding the carrier of such an edge
    /// costs work linear in them.
    pub max_curve_points: usize,
}

impl Default for ReadOptions {
    fn default() -> Self {
        ReadOptions {
            min_tolerance: LINEAR_RESOLUTION,
            max_nesting: 64,
            max_solids: 4096,
            max_topology_reads: 4_000_000,
            max_curve_points: 4_000_000,
        }
    }
}

/// A non-fatal observation about an imported file.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StepNote {
    /// Schema identifiers declared in `FILE_SCHEMA`.
    Schema(Vec<String>),
    /// Instances of this entity type were not needed for any solid
    /// (product structure, presentation, pcurve-free parameter data, ...).
    IgnoredEntities {
        /// Entity name (complex instances: partial names joined by `+`).
        entity: String,
        /// Number of instances.
        count: usize,
    },
    /// A solid outside any representation context was read in metres with
    /// the minimum tolerance.
    AssumedUnits {
        /// The solid instance name.
        solid: u64,
    },
    /// Face bounds whose `orientation` flags contradicted edge sharing were
    /// reversed (see the reader's bound repair: in a closed shell every edge
    /// is used once in each direction).
    ReversedBounds {
        /// The solid instance name.
        solid: u64,
        /// Number of reversed bounds.
        bounds: usize,
    },
    /// A solid is instanced more than once by assembly placements.
    Instanced {
        /// The solid instance name.
        solid: u64,
        /// Number of placements.
        placements: usize,
    },
    /// Faces without common edges were sewn into solids.
    Sewn {
        /// The surface model (the first of its representation) or solid.
        model: u64,
        /// Faces sewn.
        faces: usize,
        /// Solids they form.
        solids: usize,
        /// Faces turned over to agree with the others.
        flipped: usize,
        /// Sphere and torus faces whose bounds were taken in the other
        /// direction, to show the side the rest of the solid agrees on.
        reversed: usize,
        /// Bound in metres on the distance of the file's edge curves from
        /// the edges of the solids.
        deviation: f64,
    },
    /// Loose faces beside the solids of the file do not form solids and were
    /// left out.
    NotSewn {
        /// The surface model (the first of its representation).
        model: u64,
        /// Why.
        error: Box<StepReadError>,
    },
    /// A colour is attached to something other than a returned solid or face,
    /// or is not stated as red, green and blue.
    IgnoredColour {
        /// The `STYLED_ITEM`.
        item: u64,
    },
}

/// One imported solid.
#[derive(Debug, Clone, PartialEq)]
pub struct ImportedSolid {
    /// The solid in the neutral form (normalized, in metres, placed).
    pub brep: Brep,
    /// Instance name of the `MANIFOLD_SOLID_BREP` / `BREP_WITH_VOIDS`, or of
    /// the surface model whose faces were sewn.
    pub entity: u64,
    /// Verification tolerance used, in metres.
    pub tolerance: f64,
}

/// The result of [`read_step`].
#[derive(Debug, Clone, PartialEq, Default)]
pub struct StepImport {
    /// Solids in instance-name order, each once per placement.
    pub solids: Vec<ImportedSolid>,
    /// Non-fatal notes.
    pub notes: Vec<StepNote>,
}

/// Read raw bytes; they must be UTF-8 (ASCII is the Part 21 alphabet).
pub fn read_step_bytes(bytes: &[u8], options: &ReadOptions) -> Result<StepImport, StepReadError> {
    let text = core::str::from_utf8(bytes).map_err(|e| StepReadError::NotText {
        offset: e.valid_up_to(),
    })?;
    read_step(text, options)
}

/// Read the solids of a STEP file (see the module docs).
pub fn read_step(text: &str, options: &ReadOptions) -> Result<StepImport, StepReadError> {
    let ex = part21::parse(text, options.max_nesting.min(MAX_NESTING_CAP))?;
    let m = Model::new(&ex);
    let mut notes = Vec::new();
    let schemas = schema_names(&ex);
    if !schemas.is_empty() {
        notes.push(StepNote::Schema(schemas));
    }
    let index = placement::Index::build(&m)?;
    let mut out: Vec<ImportedSolid> = Vec::new();
    bodies::bodies(&m, &index, options, &mut notes, &mut |body, notes| {
        let at = m.at(body.entity);
        let placements = match body.rep {
            Some(rep) => index.placements(&m, rep, options.max_solids)?,
            None => vec![Rigid::IDENTITY],
        };
        if placements.len() > 1 {
            notes.push(StepNote::Instanced {
                solid: body.entity,
                placements: placements.len(),
            });
        }
        for p in placements {
            if out.len() >= options.max_solids {
                return Err(too_many_solids(options));
            }
            let brep = p
                .apply(&body.brep)
                .map_err(|reason| StepReadError::Placement { at, reason })?;
            out.push(ImportedSolid {
                brep,
                entity: body.entity,
                tolerance: body.tolerance,
            });
        }
        Ok(())
    })?;
    ignored(&m, &mut notes);
    Ok(StepImport { solids: out, notes })
}

fn too_many_solids(options: &ReadOptions) -> StepReadError {
    StepReadError::LimitExceeded {
        what: "placed solids",
        limit: options.max_solids,
    }
}

fn ignored(m: &Model<'_>, notes: &mut Vec<StepNote>) {
    for (entity, count) in m.unvisited() {
        notes.push(StepNote::IgnoredEntities { entity, count });
    }
}

fn schema_names(ex: &part21::Exchange) -> Vec<String> {
    let mut names = Vec::new();
    for rec in ex.header.iter().filter(|r| r.name == "FILE_SCHEMA") {
        if let Some(Param::List(items)) = rec.params.first() {
            for item in items {
                if let Param::Str(s) = item {
                    names.push(s.clone());
                }
            }
        }
    }
    names
}
