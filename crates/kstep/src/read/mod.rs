//! STEP import of analytic solids.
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

mod geom;
mod model;
mod orient;
mod placement;
mod repair;
mod section;
mod shells;
mod topo;
mod units;

use kcore::tolerance::{LINEAR_RESOLUTION, Tolerances};
use kmodel::brep::Brep;
use kmodel::normalize::{NormalizeError, normalize_traced};

use crate::error::StepReadError;
use crate::part21::{self, Param};
use model::Model;
use placement::Rigid;
use topo::SolidBuilder;

/// Surface-model entities refused (by name) when a file holds no solid.
const SURFACE_MODELS: [&str; 2] = ["SHELL_BASED_SURFACE_MODEL", "FACE_BASED_SURFACE_MODEL"];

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
    /// Bound on the control points of edge curves given approximately
    /// (B-splines, polylines), counted once per edge that uses them, over the
    /// whole file. Finding the exact curve of such an edge costs work linear
    /// in them.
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
}

/// One imported solid.
#[derive(Debug, Clone, PartialEq)]
pub struct ImportedSolid {
    /// The solid in the neutral form (normalized, in metres, placed).
    pub brep: Brep,
    /// Instance name of the `MANIFOLD_SOLID_BREP` / `BREP_WITH_VOIDS`.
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
    let mut out = Vec::new();
    let mut reads_left = options.max_topology_reads;
    let mut points_left = options.max_curve_points;
    for (&solid, reps) in &index.solids {
        let at = m.at(solid);
        let (units, rep) = match reps.as_slice() {
            [] => match units::file_units(&m)? {
                Some(u) => (u, None),
                None => {
                    notes.push(StepNote::AssumedUnits { solid });
                    (units::Units::METRE, None)
                }
            },
            [rep, rest @ ..] => {
                let u = index.rep_units(&m, *rep)?;
                for r in rest {
                    if index.group(*r) != index.group(*rep) || index.rep_units(&m, *r)? != u {
                        return Err(StepReadError::Placement {
                            at,
                            reason: "solid belongs to several unrelated representations",
                        });
                    }
                }
                (u, Some(*rep))
            }
        };
        let tolerance = units
            .uncertainty
            .unwrap_or(0.0)
            .max(options.min_tolerance)
            .max(LINEAR_RESOLUTION);
        let mut builder = SolidBuilder::new(&m, units.length, units.angle, tolerance);
        builder.reads_left = reads_left;
        builder.points_left = points_left;
        builder.solid(solid, at).map_err(|e| match e {
            StepReadError::LimitExceeded { what, .. } if what == topo::TOPOLOGY_READS => {
                StepReadError::LimitExceeded {
                    what,
                    limit: options.max_topology_reads,
                }
            }
            StepReadError::LimitExceeded { what, .. } if what == topo::CURVE_POINTS => {
                StepReadError::LimitExceeded {
                    what,
                    limit: options.max_curve_points,
                }
            }
            // The use count of an edge names the solid.
            StepReadError::Normalize { error, .. } => StepReadError::Normalize { solid: at, error },
            e => e,
        })?;
        reads_left = builder.reads_left;
        points_left = builder.points_left;
        // An edge used more than twice is never manifold. Refusing it here
        // keeps one edge listed very many times from reaching the
        // normalizer, whose cost grows with the square of the uses per edge.
        if let Some((edge, uses)) = shells::overused_edge(&builder.brep) {
            return Err(StepReadError::Normalize {
                solid: at,
                error: NormalizeError::UseCount { edge, uses },
            });
        }
        let reversed = repair::orient_bounds(&mut builder.brep);
        if reversed > 0 {
            notes.push(StepNote::ReversedBounds {
                solid,
                bounds: reversed,
            });
        }
        let tols = Tolerances::with_linear(tolerance).map_err(|_| StepReadError::Units {
            at,
            reason: "tolerance is not finite",
        })?;
        let normalized = normalize_traced(&builder.brep, tols)
            .map_err(|error| StepReadError::Normalize { solid: at, error })?;
        let local = normalized.brep;
        for s in &local.solids {
            for shell in core::iter::once(&s.outer).chain(&s.cavities) {
                let pieces = shells::pieces(&local, shell);
                if pieces > 1 {
                    return Err(StepReadError::DisconnectedShell { solid: at, pieces });
                }
            }
        }
        let face_id = |f: usize| {
            let origin = normalized.face_origin.get(f).map_or(0, |o| o.0);
            m.at(builder.face_ids.get(origin).copied().unwrap_or(solid))
        };
        for (fx, f) in local.faces.iter().enumerate() {
            let Some(area) = orient::face_area(&local, f) else {
                continue;
            };
            if area.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                return Err(StepReadError::InconsistentOrientation {
                    face: face_id(fx),
                    area,
                });
            }
        }
        // A face covering a whole sphere or torus bounds material inside it
        // in an outer shell and outside it in a cavity shell.
        for s in &local.solids {
            let shells =
                core::iter::once((&s.outer, 1.0)).chain(s.cavities.iter().map(|c| (c, -1.0)));
            for (shell, sign) in shells {
                for f in &shell.faces {
                    let Some(face) = local.faces.get(f.0) else {
                        continue;
                    };
                    if let Some(area) = orient::closed_face_sign(&local, face)
                        && area * sign <= 0.0
                    {
                        return Err(StepReadError::InconsistentOrientation {
                            face: face_id(f.0),
                            area: area * sign,
                        });
                    }
                }
            }
        }
        let placements = match rep {
            Some(rep) => index.placements(&m, rep, options.max_solids)?,
            None => vec![Rigid::IDENTITY],
        };
        if placements.len() > 1 {
            notes.push(StepNote::Instanced {
                solid,
                placements: placements.len(),
            });
        }
        for p in placements {
            if out.len() >= options.max_solids {
                return Err(StepReadError::LimitExceeded {
                    what: "placed solids",
                    limit: options.max_solids,
                });
            }
            let brep = p
                .apply(&local)
                .map_err(|reason| StepReadError::Placement { at, reason })?;
            out.push(ImportedSolid {
                brep,
                entity: solid,
                tolerance,
            });
        }
    }
    if out.is_empty() {
        // A surface model is the nearest thing to a solid a file can hold
        // without one; name it rather than report an empty file.
        let surface_model =
            m.ex.data
                .iter()
                .find(|(_, inst)| SURFACE_MODELS.iter().any(|name| inst.part(name).is_some()));
        if let Some((&id, inst)) = surface_model {
            return Err(StepReadError::Unsupported {
                at: m.at(id),
                entity: inst.type_name(),
            });
        }
        return Err(StepReadError::NoSolids);
    }
    for (entity, count) in m.unvisited() {
        notes.push(StepNote::IgnoredEntities { entity, count });
    }
    Ok(StepImport { solids: out, notes })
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
