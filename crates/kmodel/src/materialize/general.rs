//! The general lowering tier: direct assembly through the raw
//! [`ktopo::transaction::AssemblyStore`] seam.
//!
//! Every decision is made before the first allocation: tolerant incidence is
//! certified with interval bounds ([`super::incidence`]) and every face's
//! pcurves, charts, and work box are planned ([`super::charts`]). Allocation
//! then mirrors the certified assembler's region layout: one solid body per
//! neutral solid with regions `[void, solid]`, the exterior shell first in
//! the solid region, and each cavity shell appended to the solid region with
//! one matching empty void region appended to the body. Within a body one
//! surface node is shared per distinct store descriptor (faces of one
//! neutral surface share it unless the planner re-framed the carrier for a
//! face) and one curve node per [`crate::brep::CurveIx`] (per edge on an
//! intersection curve, see [`super::curved::section`]); each vertex has
//! its own point and each fin with a pcurve its own pcurve node. Lineage is recorded after allocation through
//! [`Transaction::record_assembly_lineage`].

use std::collections::{BTreeMap, HashMap};

use kcore::error::Error;
use ktopo::entity::{
    Body, BodyId, BodyKind, CurveId, Edge, EdgeId, Face, FaceId, Fin, FinPcurve, Loop, ParamMap1d,
    Region, RegionKind, Sense, Shell, ShellId, SurfaceId, Vertex, VertexId,
};
use ktopo::geom::{CurveGeom, SurfaceGeom};
use ktopo::transaction::{AssemblyStore, Transaction};

use super::MaterializeError;
use super::charts::{FacePlan, plan_face};
use super::curved::section;
use super::incidence::{edge_surface_bound, vertex_curve_bound};
use super::spline;
use crate::brep::{
    Brep, BrepCurve, BrepShell, BrepSolid, BrepSurface, CurveIx, EdgeIx, EdgeSpan, FaceIx,
    SurfaceIx, VertexIx,
};

/// Store handles created for every neutral entity, by neutral index.
pub(super) struct Handles {
    pub(super) faces: Vec<Option<FaceId>>,
    pub(super) edges: Vec<Option<EdgeId>>,
    pub(super) vertices: Vec<Option<VertexId>>,
}

/// A form certified and planned for this tier, before any allocation.
#[derive(Debug)]
pub(super) struct Plan<'a> {
    /// The form as given; lineage is recorded for its entities.
    neutral: &'a Brep,
    /// The form with its section rings and spline edges cut, when it has any.
    cut: Option<Brep>,
    faces: Vec<FacePlan>,
    carriers: Vec<Option<CurveGeom>>,
}

impl<'a> Plan<'a> {
    /// Certify and plan every solid of `brep`, which has already passed
    /// [`crate::check::check_brep`].
    pub(super) fn new(neutral: &'a Brep, tolerance: f64) -> Result<Self, MaterializeError> {
        let traces = spline::Traces::default();
        let mut cut = section::cut_rings(neutral);
        if let Some(further) = spline::cut(cut.as_ref().unwrap_or(neutral), &traces)? {
            cut = Some(further);
        }
        let brep = cut.as_ref().unwrap_or(neutral);
        certify(brep, tolerance, &traces)?;
        closed_face_senses(brep)?;
        let arcs = section::SharedArcs::default();
        let faces = (0..brep.faces.len())
            .map(|face| match FaceIx(face) {
                face if spline::applies(brep, face) => spline::plan_face(brep, face, &traces),
                face => plan_face(brep, face, tolerance, &arcs),
            })
            .collect::<Result<Vec<_>, _>>()?;
        let carriers = section_carriers(brep, &arcs)?;
        Ok(Self {
            neutral,
            cut,
            faces,
            carriers,
        })
    }

    /// Allocate every solid and record its lineage.
    pub(super) fn assemble(
        &self,
        transaction: &mut Transaction<'_>,
    ) -> Result<Vec<BodyId>, MaterializeError> {
        let (bodies, handles) = self.allocate(transaction)?;
        for event in super::lineage::general_events(self.neutral, self.cut.as_ref(), &handles) {
            transaction
                .record_assembly_lineage(event)
                .map_err(MaterializeError::Store)?;
        }
        Ok(bodies)
    }

    fn allocate(
        &self,
        transaction: &mut Transaction<'_>,
    ) -> Result<(Vec<BodyId>, Handles), MaterializeError> {
        let brep = self.cut.as_ref().unwrap_or(self.neutral);
        let mut handles = Handles {
            faces: vec![None; brep.faces.len()],
            edges: vec![None; brep.edges.len()],
            vertices: vec![None; brep.vertices.len()],
        };
        let mut store = transaction.assembly();
        let bodies = brep
            .solids
            .iter()
            .map(|solid| {
                let plans = (&self.faces[..], &self.carriers[..]);
                allocate_solid(&mut store, brep, solid, plans, &mut handles)
                    .map_err(MaterializeError::Store)
            })
            .collect::<Result<_, _>>()?;
        Ok((bodies, handles))
    }

    /// Allocate every solid into a scratch store and Fast-check the bodies,
    /// so a form the checker would fault is refused before the caller's
    /// transaction is touched (the general tier fails closed). Lineage is
    /// not rehearsed: its sources live only in the caller's store, and the
    /// seam validates them there.
    pub(super) fn rehearse(&self) -> Result<(), MaterializeError> {
        let mut scratch = ktopo::store::Store::new();
        let mut transaction = scratch.transaction().map_err(MaterializeError::Store)?;
        let (bodies, _) = self.allocate(&mut transaction)?;
        for (solid, body) in bodies.into_iter().enumerate() {
            let report = ktopo::check::check_body_report(
                transaction.store(),
                body,
                ktopo::check::CheckLevel::Fast,
            )
            .map_err(MaterializeError::Store)?;
            if !report.faults.is_empty() {
                return Err(MaterializeError::FastFaults {
                    solid,
                    faults: report.faults,
                });
            }
        }
        Ok(())
    }
}

/// Plan, rehearse and assemble `brep` in this tier, whatever its class.
#[cfg(test)]
pub(super) fn assemble(
    transaction: &mut Transaction<'_>,
    brep: &Brep,
    tolerance: f64,
) -> Result<Vec<BodyId>, MaterializeError> {
    let plan = Plan::new(brep, tolerance)?;
    plan.rehearse()?;
    plan.assemble(transaction)
}

/// A face without loops is its whole closed surface (sphere or torus),
/// whose natural normal points out of the region it encloses: it must be
/// `Forward` in an exterior shell and `Reversed` in a cavity.
fn closed_face_senses(brep: &Brep) -> Result<(), MaterializeError> {
    for solid in &brep.solids {
        let shells = core::iter::once((&solid.outer, Sense::Forward))
            .chain(solid.cavities.iter().map(|shell| (shell, Sense::Reversed)));
        for (shell, required) in shells {
            for &face in &shell.faces {
                let Some(record) = brep.faces.get(face.0) else {
                    continue;
                };
                if record.loops.is_empty() && record.sense != required {
                    return Err(MaterializeError::FaceSense {
                        face,
                        reason: match required {
                            Sense::Forward => "a closed exterior face must face its natural normal",
                            Sense::Reversed => {
                                "a closed cavity face must face against its natural normal"
                            }
                        },
                    });
                }
            }
        }
    }
    Ok(())
}

/// Stored carriers of the edges on intersection curves, by edge: one spline
/// per edge, over the edge's own range.
pub(super) fn section_carriers(
    brep: &Brep,
    arcs: &section::SharedArcs,
) -> Result<Vec<Option<CurveGeom>>, MaterializeError> {
    let user = |edge: usize| {
        brep.faces.iter().position(|face| {
            let mut uses = face.loops.iter().flat_map(|loop_| &loop_.uses);
            uses.any(|use_| use_.edge.0 == edge)
        })
    };
    let mut carriers = Vec::with_capacity(brep.edges.len());
    for (index, edge) in brep.edges.iter().enumerate() {
        carriers.push(match (brep.curves.get(edge.curve.0), edge.span) {
            (Some(BrepCurve::Intersection(curve)), EdgeSpan::Bounded { range, vertices }) => {
                let cells = arcs.of(EdgeIx(index), curve);
                let carrier = section::carrier(&cells, range, Some(vertices));
                arcs.finish(EdgeIx(index));
                Some(carrier.map_err(|reason| MaterializeError::Geometry {
                    face: FaceIx(user(index).unwrap_or(0)),
                    edge: Some(EdgeIx(index)),
                    reason,
                })?)
            }
            _ => None,
        });
    }
    Ok(carriers)
}

/// Certified tolerant incidence of every vertex on its carriers and every
/// edge span on both using surfaces. An intersection curve is stored within
/// [`section::ACCURACY`] of itself, which its bounds have to leave room for.
pub(super) fn certify(
    brep: &Brep,
    tolerance: f64,
    traces: &spline::Traces,
) -> Result<(), MaterializeError> {
    let admitted = |curve: Option<&BrepCurve>, bound: Option<f64>| {
        let stored = match curve {
            Some(BrepCurve::Intersection(_)) => section::ACCURACY,
            _ => 0.0,
        };
        bound.is_some_and(|bound| bound + stored <= tolerance)
    };
    for (index, edge) in brep.edges.iter().enumerate() {
        let EdgeSpan::Bounded { range, vertices } = edge.span else {
            continue;
        };
        let curve = brep.curves.get(edge.curve.0);
        for (end, (parameter, vertex)) in [range.0, range.1].into_iter().zip(vertices).enumerate() {
            let point = brep.vertices.get(vertex.0).map(|vertex| vertex.point);
            let bound = curve.zip(point).and_then(|(curve, point)| match curve {
                BrepCurve::Spline(_) => spline::vertex_bound(brep, edge.curve, parameter, point),
                _ => vertex_curve_bound(curve, parameter, point),
            });
            if !admitted(curve, bound) {
                return Err(MaterializeError::VertexOffCurve {
                    edge: EdgeIx(index),
                    end,
                });
            }
        }
    }
    for (index, face) in brep.faces.iter().enumerate() {
        let surface = brep.surfaces.get(face.surface.0);
        for use_ in face.loops.iter().flat_map(|loop_| &loop_.uses) {
            let edge = brep.edges.get(use_.edge.0);
            let curve = edge.and_then(|edge| brep.curves.get(edge.curve.0));
            let analytic = || {
                let edge = edge?;
                let range = match edge.span {
                    EdgeSpan::Bounded { range, .. } => Some(range),
                    EdgeSpan::Ring => None,
                };
                edge_surface_bound(curve?, range, surface?)
            };
            let bound = spline::edge_bound(brep, use_.edge, face.surface, tolerance, traces)
                .unwrap_or_else(analytic);
            if !admitted(curve, bound) {
                return Err(MaterializeError::EdgeOffSurface {
                    edge: use_.edge,
                    face: FaceIx(index),
                });
            }
        }
    }
    Ok(())
}

/// Geometry nodes shared within one body.
#[derive(Default)]
struct BodyGeometry {
    /// Surface nodes by exact descriptor: equal descriptors share a key (see
    /// [`surface_key`]), and a key's few descriptors are compared in full.
    surfaces: HashMap<[u64; 8], Vec<(SurfaceGeom, SurfaceId)>>,
    curves: BTreeMap<CurveIx, CurveId>,
}

fn missing(reason: &'static str) -> Error {
    Error::InvalidGeometry { reason }
}

fn set<T>(slots: &mut [Option<T>], index: usize, value: T) -> Result<(), Error> {
    *slots.get_mut(index).ok_or(missing("neutral index"))? = Some(value);
    Ok(())
}

fn allocate_solid(
    store: &mut AssemblyStore<'_>,
    brep: &Brep,
    solid: &BrepSolid,
    plans: (&[FacePlan], &[Option<CurveGeom>]),
    handles: &mut Handles,
) -> Result<BodyId, Error> {
    let body = store.add(Body {
        kind: BodyKind::Solid,
        regions: Vec::new(),
    });
    let void = store.add(Region {
        body,
        kind: RegionKind::Void,
        shells: Vec::new(),
    });
    let region = store.add(Region {
        body,
        kind: RegionKind::Solid,
        shells: Vec::new(),
    });
    store.get_mut(body)?.regions = vec![void, region];
    let mut geometry = BodyGeometry::default();
    for (index, shell) in core::iter::once(&solid.outer)
        .chain(&solid.cavities)
        .enumerate()
    {
        let shell_id = store.add(Shell {
            region,
            faces: Vec::new(),
            edges: Vec::new(),
            vertex: None,
        });
        store.get_mut(region)?.shells.push(shell_id);
        if index > 0 {
            let cavity = store.add(Region {
                body,
                kind: RegionKind::Void,
                shells: Vec::new(),
            });
            store.get_mut(body)?.regions.push(cavity);
        }
        allocate_shell(store, brep, shell, shell_id, plans, &mut geometry, handles)?;
    }
    Ok(body)
}

/// Sorted, deduplicated edges and vertices used by one shell.
fn shell_members(brep: &Brep, shell: &BrepShell) -> (Vec<EdgeIx>, Vec<VertexIx>) {
    let mut edges: Vec<EdgeIx> = shell
        .faces
        .iter()
        .filter_map(|face| brep.faces.get(face.0))
        .flat_map(|face| face.loops.iter().flat_map(|loop_| &loop_.uses))
        .map(|use_| use_.edge)
        .collect();
    edges.sort();
    edges.dedup();
    let mut vertices: Vec<VertexIx> = edges
        .iter()
        .filter_map(|edge| match brep.edges.get(edge.0)?.span {
            EdgeSpan::Bounded { vertices, .. } => Some(vertices),
            EdgeSpan::Ring => None,
        })
        .flatten()
        .collect();
    vertices.sort();
    vertices.dedup();
    (edges, vertices)
}

fn allocate_shell(
    store: &mut AssemblyStore<'_>,
    brep: &Brep,
    shell: &BrepShell,
    shell_id: ShellId,
    (plans, carriers): (&[FacePlan], &[Option<CurveGeom>]),
    geometry: &mut BodyGeometry,
    handles: &mut Handles,
) -> Result<(), Error> {
    let (edges, vertices) = shell_members(brep, shell);
    for vertex in vertices {
        let position = brep
            .vertices
            .get(vertex.0)
            .ok_or(missing("vertex index"))?
            .point;
        kcore::tolerance::check_in_size_box(position.to_array())?;
        let point = store.add(position);
        let handle = store.add(Vertex {
            point,
            tolerance: None,
        });
        set(&mut handles.vertices, vertex.0, handle)?;
    }
    for &face in &shell.faces {
        let record = brep.faces.get(face.0).ok_or(missing("face index"))?;
        let plan = plans.get(face.0).ok_or(missing("face plan"))?;
        let surface = surface_node(store, brep, record.surface, plan, geometry)?;
        let handle = store.add(Face {
            shell: shell_id,
            loops: Vec::new(),
            surface,
            sense: record.sense,
            domain: plan.domain,
            tolerance: None,
        });
        store.get_mut(shell_id)?.faces.push(handle);
        set(&mut handles.faces, face.0, handle)?;
    }
    for edge in edges {
        let record = brep.edges.get(edge.0).ok_or(missing("edge index"))?;
        let curve = match carriers.get(edge.0) {
            Some(Some(spline)) => store.insert_curve(spline.clone())?,
            _ => curve_node(store, brep, record.curve, geometry)?,
        };
        let (vertices, bounds) = match record.span {
            EdgeSpan::Bounded { range, vertices } => {
                let end = |vertex: VertexIx| {
                    handles
                        .vertices
                        .get(vertex.0)
                        .copied()
                        .flatten()
                        .ok_or(missing("edge vertex was not allocated"))
                };
                (
                    [Some(end(vertices[0])?), Some(end(vertices[1])?)],
                    Some(range),
                )
            }
            EdgeSpan::Ring => ([None, None], None),
        };
        let handle = store.add(Edge {
            curve: Some(curve),
            vertices,
            bounds,
            fins: Vec::new(),
            tolerance: None,
        });
        set(&mut handles.edges, edge.0, handle)?;
    }
    for &face in &shell.faces {
        allocate_loops(store, face, plans, handles)?;
    }
    Ok(())
}

fn allocate_loops(
    store: &mut AssemblyStore<'_>,
    face: FaceIx,
    plans: &[FacePlan],
    handles: &Handles,
) -> Result<(), Error> {
    let face_id = handles
        .faces
        .get(face.0)
        .copied()
        .flatten()
        .ok_or(missing("face was not allocated"))?;
    let plan = plans.get(face.0).ok_or(missing("face plan"))?;
    for fins in &plan.loops {
        let loop_id = store.add(Loop {
            face: face_id,
            fins: Vec::new(),
        });
        store.get_mut(face_id)?.loops.push(loop_id);
        let mut fin_ids = Vec::with_capacity(fins.len());
        for fin in fins {
            let edge = handles
                .edges
                .get(fin.edge.0)
                .copied()
                .flatten()
                .ok_or(missing("fin edge was not allocated"))?;
            let pcurve = match &fin.curve {
                Some(geometry) => {
                    let curve = store.insert_pcurve(geometry.clone())?;
                    let mut use_ = FinPcurve::new(
                        curve,
                        fin.range,
                        ParamMap1d::affine(fin.map.0, fin.map.1)?,
                    )?
                    .with_chart(fin.chart);
                    if let Some(winding) = fin.closure {
                        use_ = use_.with_closure_winding(winding);
                    }
                    Some(use_)
                }
                None => None,
            };
            let fin_id = store.add(Fin {
                parent: loop_id,
                edge,
                sense: fin.sense,
                pcurve,
            });
            store.get_mut(edge)?.fins.push(fin_id);
            fin_ids.push(fin_id);
        }
        store.get_mut(loop_id)?.fins = fin_ids;
    }
    Ok(())
}

/// The face's surface node: the neutral carrier's node shared per
/// [`SurfaceIx`], or, for a face planned on a re-framed carrier, a node
/// shared with every other face of the body re-framed to the same
/// descriptor.
fn surface_node(
    store: &mut AssemblyStore<'_>,
    brep: &Brep,
    surface: SurfaceIx,
    plan: &FacePlan,
    geometry: &mut BodyGeometry,
) -> Result<SurfaceId, Error> {
    let natural = match brep.surfaces.get(surface.0) {
        Some(BrepSurface::Plane(plane)) => SurfaceGeom::Plane(*plane),
        Some(BrepSurface::Cylinder(cylinder)) => SurfaceGeom::Cylinder(*cylinder),
        Some(BrepSurface::Cone(cone)) => SurfaceGeom::Cone(*cone),
        Some(BrepSurface::Sphere(sphere)) => SurfaceGeom::Sphere(*sphere),
        Some(BrepSurface::Torus(torus)) => SurfaceGeom::Torus(*torus),
        Some(BrepSurface::Spline(handle)) => {
            let surface = (brep.splines.surface(*handle)).ok_or(missing("spline surface"))?;
            spline::stored_surface(surface)
        }
        None => return Err(missing("surface index")),
    };
    let descriptor = plan.surface.clone().unwrap_or(natural);
    let known = geometry
        .surfaces
        .entry(surface_key(&descriptor))
        .or_default();
    if let Some((_, handle)) = known.iter().find(|(known, _)| *known == descriptor) {
        return Ok(*handle);
    }
    let handle = store.insert_surface(descriptor.clone())?;
    known.push((descriptor, handle));
    Ok(handle)
}

/// A lookup key equal for equal descriptors (`-0` and `0` compare equal, so
/// both give `0`). It is only a filter; the map is never iterated.
fn surface_key(surface: &SurfaceGeom) -> [u64; 8] {
    let (class, frame, size) = match surface {
        SurfaceGeom::Plane(s) => (1, s.frame(), 0.0),
        SurfaceGeom::Cylinder(s) => (2, s.frame(), s.radius()),
        SurfaceGeom::Cone(s) => (3, s.frame(), s.radius()),
        SurfaceGeom::Sphere(s) => (4, s.frame(), s.radius()),
        SurfaceGeom::Torus(s) => (5, s.frame(), s.major_radius()),
        _ => return [0; 8],
    };
    let bits = |x: f64| if x == 0.0 { 0 } else { x.to_bits() };
    let (o, z) = (frame.origin(), frame.z());
    [
        class,
        bits(o.x),
        bits(o.y),
        bits(o.z),
        bits(z.x),
        bits(z.y),
        bits(z.z),
        bits(size),
    ]
}

fn curve_node(
    store: &mut AssemblyStore<'_>,
    brep: &Brep,
    curve: CurveIx,
    geometry: &mut BodyGeometry,
) -> Result<CurveId, Error> {
    if let Some(handle) = geometry.curves.get(&curve) {
        return Ok(*handle);
    }
    let descriptor = match brep.curves.get(curve.0) {
        Some(BrepCurve::Line(line)) => CurveGeom::Line(*line),
        Some(BrepCurve::Circle(circle)) => CurveGeom::Circle(*circle),
        Some(BrepCurve::Ellipse(ellipse)) => CurveGeom::Ellipse(*ellipse),
        // Such an edge has its own carrier (`section_carriers`).
        Some(BrepCurve::Intersection(_)) => {
            return Err(missing("stored carrier of an intersection curve"));
        }
        Some(BrepCurve::Spline(handle)) => {
            let curve = (brep.splines.curve(*handle)).ok_or(missing("spline curve"))?;
            CurveGeom::Nurbs(curve.nurbs().clone())
        }
        None => return Err(missing("curve index")),
    };
    let handle = store.insert_curve(descriptor)?;
    geometry.curves.insert(curve, handle);
    Ok(handle)
}
