//! Lowering the neutral [`Brep`] form into the `ktopo` store.
//!
//! [`materialize`] (and [`materialize_with_report`], which also says how
//! each body was built) lowers every solid inside the caller's transaction;
//! the caller chooses the commit level. Lowering has two tiers:
//!
//! 1. **Certified.** Every shell is translated into one
//!    [`ktopo::analytic_shell::AnalyticShellInput`] and the whole form is
//!    preflighted by the certified analytic-shell assembler, which demands
//!    exact incidence and pairing certificates (for example, Plane/Cylinder
//!    rulings need `normal · axis == 0` exactly). When every shell passes,
//!    the form is assembled by it.
//!    It takes the image of every loop where the carriers' own parameters
//!    put it, so a face it can describe has all its loops within one period
//!    of the surface; a face whose loops together span more is not its form.
//! 2. **General.** When any certificate is missing (rotated frames, tangent
//!    joins, loops winding around a cylinder axis, lineage beyond binary) or
//!    a face is wider than a period (rings of one cylinder starting at
//!    different angles, a pocket across the surface's seam), the form is assembled directly through
//!    [`ktopo::transaction::AssemblyStore`] (see [`general`]). Incidence is
//!    admitted by certified *tolerant* interval bounds instead: every edge
//!    span lies within the linear tolerance of both using surfaces over its
//!    whole extent and every vertex within tolerance of its carrier ends;
//!    otherwise a typed refusal names the edge and face. Tangency between
//!    adjacent faces is allowed.
//!
//! Where a surface or a ring starts is a free choice of whoever builds a
//! form, and the general tier moves windows and rings to suit; the neutral
//! form is not normalized for it, as producers and readers would each have
//! to keep such a rule and no exact form needs it.
//!
//! The tier is chosen for the whole form before any allocation, so a
//! refusal never leaves partial topology behind. [`plan_lowering`] does all
//! of that without a transaction, and its [`Lowering`] can be assembled any
//! number of times: a caller that may have to commit twice plans once. [`check_brep`] and
//! [`check_orientation`] gate both tiers: no form that violates a
//! neutral-form convention, or whose face senses or shell orientations
//! contradict their loops and roles, is lowered.
//!
//! Pcurves are derived from the carrier classes in both tiers:
//!
//! * on a plane, lines and circles map to `Line2d`/`Circle2d` in the plane
//!   frame;
//! * on a cylinder, rulings and cross-section circles map to `Line2d` in the
//!   `(angle, height)` chart. Each loop is chained use by use, choosing the
//!   integer period chart that makes consecutive uses meet, so arcs crossing
//!   the angular origin stay continuous. The certified tier refuses a loop
//!   of bounded uses that winds around the axis; the general tier represents
//!   it with per-use chart shifts in one full-period face window (see
//!   [`charts`]).
//!
//! An edge on an intersection curve ([`BrepCurve::Intersection`]) goes to the
//! general tier and is stored as a B-spline with B-spline pcurves, each
//! proven within a tenth of the session resolution of the exact curve (see
//! `curved::section`); [`crate::extract`] reads the exact curve back.
//!
//! In the certified tier, line edges used by a cylinder face are re-expressed
//! on a carrier whose direction is exactly the signed cylinder axis, which
//! the ruling certificates require; the vertices and span are unchanged. The
//! general tier stores every carrier as authored.

use core::fmt;
use std::collections::BTreeMap;

use kcore::tolerance::Tolerances;
use kgeom::curve::{Circle, Curve, Line};
use kgeom::curve2d::{Circle2d, Curve2d, Line2d};
use kgeom::param::ParamRange;
use kgeom::surface::{Cylinder, Plane};
use kgeom::vec::{Point2, Vec2};
use kgraph::AffineParamMap1d;
use ktopo::analytic_shell::{
    AnalyticEdgeKey, AnalyticFaceKey, AnalyticPcurveUse, AnalyticShellAssemblyError,
    AnalyticShellClosedEdge, AnalyticShellCurve, AnalyticShellEdge, AnalyticShellFace,
    AnalyticShellFin, AnalyticShellInput, AnalyticShellLoop, AnalyticShellPcurve,
    AnalyticShellSurface, AnalyticShellVertex, AnalyticVertexKey, PreparedAnalyticShellBatch,
};
use ktopo::check::{CheckLevel, check_body_report};
use ktopo::entity::{BodyId, EntityRef, FaceDomain, PcurveChart, Sense};
use ktopo::store::Store;
use ktopo::transaction::{LineageEvent, Transaction};

use crate::brep::{
    Brep, BrepCurve, BrepShell, BrepSurface, CurveIx, EdgeIx, EdgeSpan, FaceIx, SurfaceIx, VertexIx,
};
use crate::check::{BrepCheckError, FULL_TURN, check_brep, check_orientation};

pub(crate) mod charts;
mod curved;
pub(crate) mod general;
mod incidence;
mod lineage;
mod seam;
#[cfg(test)]
pub(crate) mod tests;
#[cfg(test)]
mod tests_curved;
#[cfg(test)]
mod tests_ellipse;
#[cfg(test)]
mod tests_general;
#[cfg(test)]
mod tests_layouts;
#[cfg(test)]
mod tests_lineage;
#[cfg(test)]
mod tests_negative;
#[cfg(test)]
mod tests_negative_curved;
#[cfg(test)]
mod tests_orientation;
#[cfg(test)]
mod tests_plan;
#[cfg(test)]
mod tests_section;
#[cfg(test)]
mod tests_sphere_arcs;
#[cfg(test)]
mod tests_winding;
#[cfg(test)]
mod tests_windows;

/// Typed refusal to lower a neutral form.
#[derive(Debug)]
#[non_exhaustive]
pub enum MaterializeError {
    /// The form violates a neutral-form convention.
    Check(BrepCheckError),
    /// A bounded edge's vertex could not be certified within the linear
    /// tolerance of its carrier at the corresponding range end.
    VertexOffCurve {
        /// Offending edge.
        edge: EdgeIx,
        /// `0` for the start vertex, `1` for the end vertex.
        end: usize,
    },
    /// An edge span could not be certified within the linear tolerance of a
    /// using face's surface over its whole extent.
    EdgeOffSurface {
        /// Offending edge.
        edge: EdgeIx,
        /// Face whose surface the span leaves.
        face: FaceIx,
    },
    /// The certified tier's analytic shell input has no slot for a carrier
    /// class (cone, sphere, torus, ellipse); such forms go to the general
    /// tier, so this is internal to tier selection.
    CarrierClass {
        /// First such surface, if any.
        surface: Option<SurfaceIx>,
        /// First such curve, if any.
        curve: Option<CurveIx>,
    },
    /// A face's loops do not form a layout the store can chart and
    /// tessellate on its surface (see the `curved` planner): for example two
    /// sphere poles inside one face, a loop winding twice, or band loops in
    /// the order opposite to the face sense.
    ChartLayout {
        /// Offending face.
        face: FaceIx,
        /// What is missing.
        reason: &'static str,
    },
    /// A face's sense contradicts its shell role where that is decidable
    /// from the face alone: a face without loops covers its whole closed
    /// surface, whose natural normal points out of the enclosed region, so
    /// it must be `Forward` as an exterior shell and `Reversed` as a cavity.
    FaceSense {
        /// Offending face.
        face: FaceIx,
        /// The contradiction.
        reason: &'static str,
    },
    /// A pcurve, carrier, or face domain could not be constructed.
    Geometry {
        /// Face being lowered.
        face: FaceIx,
        /// Edge being lowered, when the failure is use-specific.
        edge: Option<EdgeIx>,
        /// Constructor explanation.
        reason: &'static str,
    },
    /// The certified assembler failed while realizing a preflighted shell;
    /// the transaction must be rolled back.
    Assembly {
        /// Solid whose shells were being assembled.
        solid: usize,
        /// Assembler failure.
        error: AnalyticShellAssemblyError,
    },
    /// A lowered body has Fast-check faults (for example a loop whose
    /// orientation contradicts its face sense). The general tier detects
    /// this in a scratch-store rehearsal, before the caller's transaction
    /// is touched; the certified tier detects it after assembly, and then
    /// the transaction must be rolled back.
    FastFaults {
        /// Solid whose body was faulty.
        solid: usize,
        /// Fast-check faults of the rehearsed body.
        faults: Vec<ktopo::check::Fault>,
    },
    /// A store insertion or lineage record of the general tier failed; the
    /// transaction must be rolled back.
    Store(kcore::error::Error),
}

impl fmt::Display for MaterializeError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "neutral B-rep materialization refused: {self:?}")
    }
}

impl std::error::Error for MaterializeError {}

/// How a body was lowered.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LoweringTier {
    /// Assembled by the certified analytic-shell assembler.
    Certified,
    /// Assembled directly under certified tolerant incidence bounds.
    General,
}

/// One lowered body and the tier that built it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MaterializedBody {
    /// New solid body.
    pub body: BodyId,
    /// Tier that assembled it.
    pub tier: LoweringTier,
}

/// Lower every solid of `brep` into `transaction` and return one new body
/// per solid, in solid order, without committing.
///
/// Equivalent to [`materialize_with_report`] without the per-body tiers.
pub fn materialize(
    transaction: &mut Transaction<'_>,
    brep: &Brep,
    tolerances: Tolerances,
) -> Result<Vec<BodyId>, MaterializeError> {
    Ok(materialize_with_report(transaction, brep, tolerances)?
        .into_iter()
        .map(|lowered| lowered.body)
        .collect())
}

/// Spline carriers have no store lowering yet.
fn refuse_splines(brep: &Brep) -> Result<(), MaterializeError> {
    let surface = |s: &BrepSurface| matches!(s, BrepSurface::Spline(_));
    let curve = |c: &BrepCurve| matches!(c, BrepCurve::Spline(_));
    let surface = brep.surfaces.iter().position(surface).map(SurfaceIx);
    let curve = brep.curves.iter().position(curve).map(CurveIx);
    if surface.is_some() || curve.is_some() {
        return Err(MaterializeError::CarrierClass { surface, curve });
    }
    Ok(())
}

/// Lower every solid of `brep` into `transaction` and return one new body
/// per solid, in solid order, with the tier that built it, without
/// committing.
///
/// The form is checked with [`check_brep`] first. Both tiers use
/// `tolerances.linear()` as the incidence tolerance. In the certified tier,
/// when no solid has a cavity, all solids are assembled in one lineage
/// batch (face splits may span solids); otherwise each solid is assembled
/// as one region (exterior plus cavities) and a face split across solids
/// degrades to derived-from lineage on each piece. The general tier records
/// splits and merges of any arity across all solids (see `lineage`).
///
/// Every body is Fast-checked here; a caller whose commit does that anyway
/// can use [`plan_lowering`] and [`Lowering::assemble`] instead.
pub fn materialize_with_report(
    transaction: &mut Transaction<'_>,
    brep: &Brep,
    tolerances: Tolerances,
) -> Result<Vec<MaterializedBody>, MaterializeError> {
    let lowering = plan_lowering(transaction.store(), brep, tolerances)?;
    if let TierPlan::General(plan) = &lowering.plan {
        plan.rehearse()?;
    }
    let bodies = lowering.assemble(transaction)?;
    if lowering.tier() == LoweringTier::Certified {
        // The certified assembler does not certify face-sense/loop
        // orientation agreement; the Fast check is the gate.
        for (solid, lowered) in bodies.iter().enumerate() {
            let report = check_body_report(transaction.store(), lowered.body, CheckLevel::Fast)
                .map_err(MaterializeError::Store)?;
            if !report.faults.is_empty() {
                return Err(MaterializeError::FastFaults {
                    solid,
                    faults: report.faults,
                });
            }
        }
    }
    Ok(bodies)
}

/// A neutral form that passed every check of its tier and is ready to be
/// assembled, any number of times, without repeating them.
#[derive(Debug)]
pub struct Lowering<'a> {
    brep: &'a Brep,
    plan: TierPlan<'a>,
}

#[derive(Debug)]
enum TierPlan<'a> {
    Certified(CertifiedPlan),
    General(Box<general::Plan<'a>>),
}

/// Check `brep` and plan its lowering into `store`, which is only read to
/// verify that lineage sources are live.
///
/// This is everything [`materialize`] does before it allocates, except the
/// Fast-check rehearsal of the general tier.
pub fn plan_lowering<'a>(
    store: &Store,
    brep: &'a Brep,
    tolerances: Tolerances,
) -> Result<Lowering<'a>, MaterializeError> {
    check_brep(brep, tolerances).map_err(MaterializeError::Check)?;
    refuse_splines(brep)?;
    check_orientation(brep, tolerances).map_err(MaterializeError::Check)?;
    let tolerance = tolerances.linear();
    let plan = match certified_plan(store, brep, tolerance) {
        Some(plan) => TierPlan::Certified(plan),
        None => TierPlan::General(Box::new(general::Plan::new(brep, tolerance)?)),
    };
    Ok(Lowering { brep, plan })
}

impl Lowering<'_> {
    /// The tier that assembles the form.
    pub const fn tier(&self) -> LoweringTier {
        match self.plan {
            TierPlan::Certified(_) => LoweringTier::Certified,
            TierPlan::General(_) => LoweringTier::General,
        }
    }

    /// Assemble the form into `transaction`: one new body per solid, in
    /// solid order, equal to what [`materialize`] builds.
    ///
    /// The bodies are *not* Fast-checked here: commit them with a checked
    /// commit, and roll back when this or the commit fails.
    pub fn assemble(
        &self,
        transaction: &mut Transaction<'_>,
    ) -> Result<Vec<MaterializedBody>, MaterializeError> {
        let bodies = match &self.plan {
            TierPlan::Certified(plan) => assemble_certified(transaction, self.brep, plan)?,
            TierPlan::General(plan) => plan.assemble(transaction)?,
        };
        let tier = self.tier();
        Ok(bodies
            .into_iter()
            .map(|body| MaterializedBody { body, tier })
            .collect())
    }
}

/// Certified-tier plans grouped by assembler call.
#[derive(Debug)]
struct CertifiedPlan {
    batch: bool,
    groups: Vec<PreparedAnalyticShellBatch>,
}

/// Translate and preflight every shell for the certified tier; `None` when
/// any certificate (or binary lineage) is unavailable.
fn certified_plan(store: &Store, brep: &Brep, tolerance: f64) -> Option<CertifiedPlan> {
    let batch = brep.solids.iter().all(|solid| solid.cavities.is_empty());
    let groups: Vec<Vec<&BrepShell>> = if batch {
        vec![brep.solids.iter().map(|solid| &solid.outer).collect()]
    } else {
        brep.solids
            .iter()
            .map(|solid| {
                core::iter::once(&solid.outer)
                    .chain(&solid.cavities)
                    .collect()
            })
            .collect()
    };
    let group_of_face = group_of_face(brep, &groups);
    let plan = lineage::plan(brep, &group_of_face)?;
    let mut prepared = Vec::with_capacity(groups.len());
    for shells in &groups {
        let group = shells
            .iter()
            .map(|shell| shell_input(brep, shell, &plan))
            .collect::<Result<Vec<_>, _>>()
            .ok()?;
        prepared.push(PreparedAnalyticShellBatch::new(&group, store, tolerance).ok()?);
    }
    Some(CertifiedPlan {
        batch,
        groups: prepared,
    })
}

fn assemble_certified(
    transaction: &mut Transaction<'_>,
    brep: &Brep,
    plan: &CertifiedPlan,
) -> Result<Vec<BodyId>, MaterializeError> {
    let mut bodies = Vec::new();
    let mut vertex_lineage = Vec::new();
    for (group_index, group) in plan.groups.iter().enumerate() {
        let solid = if plan.batch { 0 } else { group_index };
        let outputs = if plan.batch {
            transaction.assemble_prepared_analytic_shell_batch(group)
        } else {
            transaction.assemble_prepared_analytic_shell_region(group)
        }
        .map_err(|error| MaterializeError::Assembly { solid, error })?;
        for output in &outputs {
            for &(key, vertex) in output.vertices() {
                let source = usize::try_from(key.value())
                    .ok()
                    .and_then(|index| brep.vertices.get(index))
                    .and_then(|record| record.source);
                if let Some(source) = source {
                    vertex_lineage.push((key.value(), vertex, source));
                }
            }
        }
        if plan.batch {
            bodies.extend(outputs.iter().map(|output| output.body()));
        } else if let Some(first) = outputs.first() {
            bodies.push(first.body());
        }
    }
    // The assembler carries face and edge lineage; vertex lineage is
    // recorded through the assembly lineage seam, in vertex-key order.
    vertex_lineage.sort_by_key(|&(key, _, _)| key);
    vertex_lineage.dedup_by_key(|&mut (key, _, _)| key);
    for (_, vertex, source) in vertex_lineage {
        transaction
            .record_assembly_lineage(LineageEvent::DerivedFrom {
                derived: EntityRef::Vertex(vertex),
                source: EntityRef::Vertex(source),
            })
            .map_err(MaterializeError::Store)?;
    }
    Ok(bodies)
}

fn group_of_face(brep: &Brep, groups: &[Vec<&BrepShell>]) -> Vec<(usize, usize)> {
    let mut owner = vec![(usize::MAX, usize::MAX); brep.faces.len()];
    for (group, shells) in groups.iter().enumerate() {
        for (component, shell) in shells.iter().enumerate() {
            for face in &shell.faces {
                if let Some(slot) = owner.get_mut(face.0) {
                    *slot = (group, component);
                }
            }
        }
    }
    owner
}

fn key_u64(index: usize) -> u64 {
    u64::try_from(index).unwrap_or(u64::MAX)
}

fn surface_of(brep: &Brep, face: FaceIx) -> Option<BrepSurface> {
    let face = brep.faces.get(face.0)?;
    brep.surfaces.get(face.surface.0).copied()
}

/// Carrier of one edge as assembled: rulings use the exact signed axis of the
/// first cylinder face that uses them.
fn assembled_carrier(
    brep: &Brep,
    edge: EdgeIx,
    users: &[FaceIx],
) -> Option<(AnalyticShellCurve, Option<(f64, f64)>)> {
    let record = brep.edges.get(edge.0)?;
    let curve = *brep.curves.get(record.curve.0)?;
    let range = match record.span {
        EdgeSpan::Bounded { range, .. } => Some(range),
        EdgeSpan::Ring => None,
    };
    match curve {
        BrepCurve::Ellipse(_) | BrepCurve::Intersection(_) | BrepCurve::Spline(_) => None,
        BrepCurve::Circle(circle) => Some((AnalyticShellCurve::Circle(circle), range)),
        BrepCurve::Line(line) => {
            let range = range?;
            let cylinder = users.iter().find_map(|face| match surface_of(brep, *face) {
                Some(BrepSurface::Cylinder(cylinder)) => Some(cylinder),
                _ => None,
            });
            let Some(cylinder) = cylinder else {
                return Some((AnalyticShellCurve::Line(line), Some(range)));
            };
            let axis = cylinder.frame().z();
            let signed = if line.dir().dot(axis) < 0.0 {
                -axis
            } else {
                axis
            };
            let start = line.eval(range.0);
            let length = (line.eval(range.1) - start).dot(signed);
            let ruling = Line::new(start, signed).ok()?;
            (length > 0.0).then_some((AnalyticShellCurve::Line(ruling), Some((0.0, length))))
        }
    }
}

fn shell_input(
    brep: &Brep,
    shell: &BrepShell,
    plan: &lineage::Plan,
) -> Result<AnalyticShellInput, MaterializeError> {
    // Users of every edge in shell face order, by ascending edge.
    let mut edge_users: BTreeMap<EdgeIx, Vec<FaceIx>> = BTreeMap::new();
    for &face in &shell.faces {
        let Some(record) = brep.faces.get(face.0) else {
            continue;
        };
        for use_ in record.loops.iter().flat_map(|l| &l.uses) {
            edge_users.entry(use_.edge).or_default().push(face);
        }
    }
    let mut carriers = Vec::with_capacity(edge_users.len());
    let mut vertices: Vec<VertexIx> = Vec::new();
    let mut edges = Vec::new();
    let mut closed_edges = Vec::new();
    for (edge, users) in &edge_users {
        let geometry_error = |reason| MaterializeError::Geometry {
            face: users.first().copied().unwrap_or(FaceIx(0)),
            edge: Some(*edge),
            reason,
        };
        let (carrier, range) = assembled_carrier(brep, *edge, users)
            .ok_or_else(|| geometry_error("edge carrier could not be re-expressed"))?;
        carriers.push((*edge, carrier, range));
        let key = AnalyticEdgeKey::new(key_u64(edge.0));
        let record = &brep.edges[edge.0];
        match (record.span, range) {
            (EdgeSpan::Bounded { vertices: ends, .. }, Some((lo, hi))) => {
                vertices.extend(ends);
                let declared = AnalyticShellEdge::new(
                    key,
                    ends.map(|vertex| AnalyticVertexKey::new(key_u64(vertex.0))),
                    carrier,
                    ParamRange::new(lo, hi),
                );
                edges.push(plan.edge(*edge, declared));
            }
            _ => {
                let AnalyticShellCurve::Circle(circle) = carrier else {
                    return Err(geometry_error("ring edge requires a circle carrier"));
                };
                let declared = AnalyticShellClosedEdge::new(key, carrier, circle.param_range());
                closed_edges.push(plan.closed_edge(*edge, declared));
            }
        }
    }
    vertices.sort();
    vertices.dedup();
    let vertices = vertices
        .into_iter()
        .filter_map(|vertex| {
            let point = brep.vertices.get(vertex.0)?.point;
            Some(AnalyticShellVertex::new(
                AnalyticVertexKey::new(key_u64(vertex.0)),
                point,
            ))
        })
        .collect();
    let mut faces = Vec::with_capacity(shell.faces.len());
    for &face in &shell.faces {
        faces.push(plan.face(face, face_input(brep, face, &carriers)?));
    }
    Ok(AnalyticShellInput::new(vertices, edges, faces).with_closed_edges(closed_edges))
}

type Carriers = [(EdgeIx, AnalyticShellCurve, Option<(f64, f64)>)];

/// One use's pcurve with its directed endpoints and bounding box on the
/// authored (unshifted) chart.
struct UsePcurve {
    pcurve: AnalyticPcurveUse,
    start: Point2,
    end: Point2,
    min: Point2,
    max: Point2,
}

fn face_input(
    brep: &Brep,
    face: FaceIx,
    carriers: &Carriers,
) -> Result<AnalyticShellFace, MaterializeError> {
    let record = &brep.faces[face.0];
    let surface =
        surface_of(brep, face).ok_or(MaterializeError::Check(BrepCheckError::SurfaceIndex {
            face,
            surface: record.surface,
        }))?;
    let (analytic, periodic) = match surface {
        BrepSurface::Plane(plane) => (AnalyticShellSurface::Plane(plane), false),
        BrepSurface::Cylinder(cylinder) => (AnalyticShellSurface::Cylinder(cylinder), true),
        BrepSurface::Cone(_)
        | BrepSurface::Sphere(_)
        | BrepSurface::Torus(_)
        | BrepSurface::Spline(_) => {
            return Err(MaterializeError::CarrierClass {
                surface: Some(record.surface),
                curve: None,
            });
        }
    };
    let mut loops = Vec::with_capacity(record.loops.len());
    let mut extent: Option<(Point2, Point2)> = None;
    let mut reference: Option<f64> = None;
    for (loop_index, loop_) in record.loops.iter().enumerate() {
        let mut pcurves = Vec::with_capacity(loop_.uses.len());
        for use_ in &loop_.uses {
            let Ok(position) = carriers.binary_search_by_key(&use_.edge, |(edge, ..)| *edge) else {
                return Err(MaterializeError::Check(BrepCheckError::EdgeIndex {
                    face,
                    loop_index,
                    edge: use_.edge,
                }));
            };
            let (_, carrier, range) = carriers[position];
            let pcurve = use_pcurve(surface, carrier, range, use_.sense).map_err(|reason| {
                MaterializeError::Geometry {
                    face,
                    edge: Some(use_.edge),
                    reason,
                }
            })?;
            pcurves.push((use_.edge, use_.sense, pcurve));
        }
        let shifts = if periodic {
            chain_periods(&pcurves, &mut reference).ok_or(MaterializeError::Geometry {
                face,
                edge: None,
                reason: "a bounded loop winds around the cylinder axis",
            })?
        } else {
            vec![0; pcurves.len()]
        };
        let mut shifts = shifts;
        if let BrepSurface::Cylinder(cylinder) = surface {
            let mut snaps: Vec<charts::Snap<'_>> = pcurves
                .iter_mut()
                .zip(shifts.iter_mut())
                .map(|((edge, sense, pcurve), shift)| {
                    let (carrier, range) = carriers
                        .binary_search_by_key(edge, |(edge, ..)| *edge)
                        .map(|position| (carriers[position].1, carriers[position].2))
                        .unwrap_or((
                            AnalyticShellCurve::Circle(Circle::new(*cylinder.frame(), 1.0).ok()?),
                            None,
                        ));
                    let ruling_rate = match carrier {
                        AnalyticShellCurve::Line(line) => {
                            Some(line.dir().dot(cylinder.frame().z()))
                        }
                        _ => None,
                    };
                    Some(charts::Snap {
                        edge: *edge,
                        sense: *sense,
                        edge_range: range.unwrap_or((0.0, FULL_TURN)),
                        ruling_rate,
                        pcurve,
                        shift,
                    })
                })
                .collect::<Option<Vec<_>>>()
                .ok_or(MaterializeError::Geometry {
                    face,
                    edge: None,
                    reason: "cylinder frame is degenerate",
                })?;
            charts::snap_rulings(face, &mut snaps)?;
        }
        let mut fins = Vec::with_capacity(pcurves.len());
        for ((edge, sense, pcurve), shift) in pcurves.into_iter().zip(shifts) {
            let delta = f64::from(shift) * FULL_TURN;
            let min = Point2::new(pcurve.min.x + delta, pcurve.min.y);
            let max = Point2::new(pcurve.max.x + delta, pcurve.max.y);
            extent = Some(match extent {
                None => (min, max),
                Some((lo, hi)) => (
                    Point2::new(lo.x.min(min.x), lo.y.min(min.y)),
                    Point2::new(hi.x.max(max.x), hi.y.max(max.y)),
                ),
            });
            let chart = if shift == 0 {
                PcurveChart::identity()
            } else {
                PcurveChart::shifted([shift, 0])
            };
            fins.push(AnalyticShellFin::new(
                AnalyticEdgeKey::new(key_u64(edge.0)),
                sense,
                pcurve.pcurve.with_chart(chart),
            ));
        }
        loops.push(AnalyticShellLoop::new(fins));
    }
    let domain = padded_domain(extent, periodic).ok_or(MaterializeError::Geometry {
        face,
        edge: None,
        reason: "face domain is empty or not finite",
    })?;
    if periodic && !within_one_period(domain.u) {
        // The assembler charts every loop where its carrier's own parameters
        // put it. The general tier also moves the window and re-ranges rings.
        return Err(MaterializeError::Geometry {
            face,
            edge: None,
            reason: "the loops do not share one period where their carriers chart them",
        });
    }
    Ok(AnalyticShellFace::new(
        AnalyticFaceKey::new(key_u64(face.0)),
        analytic,
        record.sense,
        domain,
        loops,
    ))
}

/// Union box padded outward; a periodic `u` window is never padded past one
/// period, which the Fast checker requires.
fn padded_domain(extent: Option<(Point2, Point2)>, periodic: bool) -> Option<FaceDomain> {
    let (min, max) = extent?;
    let scale = [min.x, min.y, max.x, max.y]
        .iter()
        .fold(1.0_f64, |acc, value| acc.max(value.abs()));
    let pad = 1.0e-9 * scale;
    let u_pad = if periodic {
        pad.min(0.5 * (FULL_TURN - (max.x - min.x))).max(0.0)
    } else {
        pad
    };
    FaceDomain::from_bounds(min.x - u_pad, max.x + u_pad, min.y - pad, max.y + pad).ok()
}

/// Whether an angular window is no wider than one turn, up to the rounding
/// the Fast checker allows a face domain.
fn within_one_period(window: ParamRange) -> bool {
    let scale = window.lo.abs().max(window.hi.abs()).max(1.0);
    window.width() <= FULL_TURN + 128.0 * f64::EPSILON * scale
}

/// Integer period shifts making consecutive uses of one cylinder loop meet;
/// later loops are placed nearest the first loop's angular reference.
fn chain_periods(
    pcurves: &[(EdgeIx, Sense, UsePcurve)],
    reference: &mut Option<f64>,
) -> Option<Vec<i32>> {
    let nearest = |target: f64, value: f64| -> Option<i32> {
        let turns = ((target - value) / FULL_TURN).round();
        (turns.is_finite() && turns.abs() < f64::from(i32::MAX)).then_some(turns as i32)
    };
    let mut shifts = Vec::with_capacity(pcurves.len());
    let mut previous_end: Option<f64> = None;
    for (_, _, pcurve) in pcurves {
        let shift = match previous_end {
            None => 0,
            Some(end) => nearest(end, pcurve.start.x)?,
        };
        previous_end = Some(pcurve.end.x + f64::from(shift) * FULL_TURN);
        shifts.push(shift);
    }
    if pcurves.len() > 1 {
        let (first, last) = (pcurves.first()?, pcurves.last()?);
        let closing = last.2.end.x + f64::from(*shifts.last()?) * FULL_TURN;
        if (closing - first.2.start.x).abs() > 0.5 * core::f64::consts::PI {
            return None;
        }
    }
    let lo = pcurves
        .iter()
        .zip(&shifts)
        .map(|((_, _, p), s)| p.min.x + f64::from(*s) * FULL_TURN)
        .fold(f64::INFINITY, f64::min);
    let hi = pcurves
        .iter()
        .zip(&shifts)
        .map(|((_, _, p), s)| p.max.x + f64::from(*s) * FULL_TURN)
        .fold(f64::NEG_INFINITY, f64::max);
    let middle = 0.5 * lo + 0.5 * hi;
    match *reference {
        None => *reference = Some(middle),
        Some(target) => {
            let whole = nearest(target, middle)?;
            for shift in &mut shifts {
                *shift = shift.checked_add(whole)?;
            }
        }
    }
    Some(shifts)
}

fn affine(scale: f64, offset: f64) -> Result<AffineParamMap1d, &'static str> {
    AffineParamMap1d::new(scale, offset).map_err(|_| "pcurve parameter map is degenerate")
}

/// Pcurve of one edge use on its face's carrier surface.
fn use_pcurve(
    surface: BrepSurface,
    carrier: AnalyticShellCurve,
    range: Option<(f64, f64)>,
    sense: Sense,
) -> Result<UsePcurve, &'static str> {
    let (curve, map, winding) = match (surface, carrier) {
        (BrepSurface::Plane(plane), AnalyticShellCurve::Line(line)) => plane_line(&plane, &line)?,
        (BrepSurface::Plane(plane), AnalyticShellCurve::Circle(circle)) => {
            plane_circle(&plane, &circle)?
        }
        (BrepSurface::Cylinder(cylinder), AnalyticShellCurve::Line(line)) => {
            cylinder_line(&cylinder, &line)?
        }
        (BrepSurface::Cylinder(cylinder), AnalyticShellCurve::Circle(circle)) => {
            cylinder_circle(&cylinder, &circle)?
        }
        _ => return Err("carrier class has no pcurve on this surface"),
    };
    let (lo, hi) = range.unwrap_or((0.0, FULL_TURN));
    let (q0, q1) = (map.map(lo), map.map(hi));
    let eval = |q: f64| match curve {
        AnalyticShellPcurve::Line(line) => line.eval(q),
        AnalyticShellPcurve::Circle(circle) => circle.eval(q),
        AnalyticShellPcurve::PersistentSkewCylinderOpenSpan(span) => span.eval(q),
    };
    let window = ParamRange::new(q0.min(q1), q0.max(q1));
    let bounds = match curve {
        AnalyticShellPcurve::Line(line) => line.bounding_box(window),
        AnalyticShellPcurve::Circle(circle) => circle.bounding_box(window),
        AnalyticShellPcurve::PersistentSkewCylinderOpenSpan(span) => span.bounding_box(window),
    };
    let (start, end) = match sense {
        Sense::Forward => (eval(q0), eval(q1)),
        Sense::Reversed => (eval(q1), eval(q0)),
    };
    let mut pcurve = AnalyticPcurveUse::new(curve, map);
    if range.is_none() {
        pcurve = pcurve.with_closure_winding(winding);
    }
    Ok(UsePcurve {
        pcurve,
        start,
        end,
        min: bounds.min,
        max: bounds.max,
    })
}

type PcurveParts = (AnalyticShellPcurve, AffineParamMap1d, [i32; 2]);

fn plane_line(plane: &Plane, line: &Line) -> Result<PcurveParts, &'static str> {
    let frame = plane.frame();
    let origin = frame.to_local(line.origin());
    let direction = Vec2::new(line.dir().dot(frame.x()), line.dir().dot(frame.y()));
    let speed = direction.norm();
    let pcurve = Line2d::new(Point2::new(origin.x, origin.y), direction)
        .map_err(|_| "line does not project to a planar pcurve")?;
    Ok((
        AnalyticShellPcurve::Line(pcurve),
        affine(speed, 0.0)?,
        [0, 0],
    ))
}

fn plane_circle(plane: &Plane, circle: &Circle) -> Result<PcurveParts, &'static str> {
    let frame = plane.frame();
    let center = frame.to_local(circle.frame().origin());
    let x = circle.frame().x();
    let y = circle.frame().y();
    let local_x = Vec2::new(x.dot(frame.x()), x.dot(frame.y()));
    let local_y = Vec2::new(y.dot(frame.x()), y.dot(frame.y()));
    let scale = if local_x.perp().dot(local_y) > 0.0 {
        1.0
    } else {
        -1.0
    };
    let pcurve = Circle2d::new(Point2::new(center.x, center.y), circle.radius(), local_x)
        .map_err(|_| "circle does not project to a planar pcurve")?;
    Ok((
        AnalyticShellPcurve::Circle(pcurve),
        affine(scale, 0.0)?,
        [0, 0],
    ))
}

fn cylinder_line(cylinder: &Cylinder, line: &Line) -> Result<PcurveParts, &'static str> {
    let frame = cylinder.frame();
    let origin = frame.to_local(line.origin());
    let angle = kcore::math::atan2(origin.y, origin.x);
    let rate = line.dir().dot(frame.z());
    let pcurve = Line2d::new(Point2::new(angle, origin.z), Vec2::new(0.0, rate))
        .map_err(|_| "line is not a ruling of the cylinder")?;
    Ok((
        AnalyticShellPcurve::Line(pcurve),
        affine(rate.abs(), 0.0)?,
        [0, 0],
    ))
}

fn cylinder_circle(cylinder: &Cylinder, circle: &Circle) -> Result<PcurveParts, &'static str> {
    let frame = cylinder.frame();
    let x = circle.frame().x();
    let phase = kcore::math::atan2(x.dot(frame.y()), x.dot(frame.x()));
    let height = frame.to_local(circle.frame().origin()).z;
    let (rate, winding) = if circle.frame().z().dot(frame.z()) > 0.0 {
        (1.0, 1)
    } else {
        (-1.0, -1)
    };
    let pcurve = Line2d::new(Point2::new(phase, height), Vec2::new(rate, 0.0))
        .map_err(|_| "circle is not a cross-section of the cylinder")?;
    Ok((
        AnalyticShellPcurve::Line(pcurve),
        affine(1.0, 0.0)?,
        [winding, 0],
    ))
}
