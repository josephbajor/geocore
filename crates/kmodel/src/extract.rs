//! Reading committed `ktopo` solids into the neutral [`Brep`] form.
//!
//! [`extract_solid`] admits one solid body whose faces lie on planes,
//! cylinders, cones, spheres, and tori and whose edges have an exact line,
//! circle, or ellipse carrier, whatever the stored descriptor class (plain
//! descriptors or a graph-verified intersection whose retained carrier is a
//! line or circle). An edge stored on a B-spline between two such faces is
//! read back onto the exact intersection curve of the two face surfaces
//! ([`crate::ssi::recover`]), which must follow the stored curve within the
//! session resolution over the whole edge; its direction is kept. A face on
//! a B-spline surface and the B-spline edges of such faces become spline
//! carriers with the same poles, weights and knots ([`spline`]). Store
//! order is preserved for faces, loops, and uses; geometry handles shared in
//! the store are shared as indices. Everything else is a typed refusal.
//!
//! The store's own forms are normalized to the neutral conventions:
//!
//! * a face with no loop is admitted on a sphere or torus (the whole
//!   closed surface);
//! * a cone face on the store cone's `v < apex` nappe (whose store normal
//!   points toward the axis) is read onto the same cone re-framed about its
//!   apex (`origin' = 2·apex − origin`, `z' = −z`), on whose main nappe the
//!   store normal is the neutral natural normal, so the face sense carries
//!   over unchanged;
//! * a seam (an edge one face of a periodic surface uses twice, once in
//!   each direction) is removed: both uses are dropped and the remaining
//!   use runs are re-chained into closed loops by shared vertices (a loop
//!   left empty, as around a sphere pole, disappears);
//! * a closed bounded edge (one vertex at both ends of a full turn of a
//!   circle or ellipse, or a full period of an intersection curve) becomes a
//!   ring when no other edge uses its vertex,
//!   and is otherwise split at its mid-parameter by a new vertex;
//! * entities used only by removed seams are dropped.

use core::fmt;
use std::collections::HashMap;

use kcore::tolerance::{LINEAR_RESOLUTION, Tolerances};
use ktopo::entity::{
    BodyId, BodyKind, CurveId, EdgeId, FaceId, RegionKind, ShellId, SurfaceId, VertexId,
};
use ktopo::geom::{CurveGeom, SurfaceGeom};
use ktopo::store::Store;

use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex,
    CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use crate::check::{BrepCheckError, FULL_TURN, check_brep, eval_curve};
use crate::ssi::recover::{Approximant, Ends, RecoverError, recover};
use kgeom::curve::{Circle, Ellipse, Line};
use kgeom::frame::Frame;
use kgeom::nurbs::NurbsCurve;
use kgeom::surface::Cone;
use kgeom::vec::Point3;
use ktopo::entity::Sense;

mod spline;
#[cfg(test)]
mod tests;

/// Typed refusal to extract a body.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ExtractError {
    /// The body handle is stale or a referenced entity is missing.
    Store(String),
    /// The body is not a solid.
    NotSolid(BodyKind),
    /// The body has no solid region.
    NoSolidRegion,
    /// A solid region has no shell.
    EmptyRegion,
    /// A face lies on a surface outside the plane, cylinder, cone, sphere,
    /// torus and B-spline classes, or on a B-spline surface that is not
    /// regular.
    UnsupportedSurface(FaceId),
    /// A face has no loop but its surface is not a sphere or torus.
    FaceWithoutLoop(FaceId),
    /// An edge has no curve or carries a tolerance.
    TolerantEdge(EdgeId),
    /// A vertex carries a tolerance.
    TolerantVertex(VertexId),
    /// An edge's carrier is not a line, circle, ellipse or B-spline.
    UnsupportedCurve(EdgeId),
    /// An edge on a B-spline does not follow an exact intersection curve of
    /// its two face surfaces within the session resolution.
    CurveNotRecovered {
        /// The edge.
        edge: EdgeId,
        /// Why.
        reason: RecoverError,
    },
    /// An edge's bounds and vertices are not one of the bounded or ring forms,
    /// or a closed edge has a vertex.
    UnsupportedEdgeForm(EdgeId),
    /// An edge is used twice by the same face and is not a removable seam
    /// (a non-periodic surface, equal senses, or the remaining uses do not
    /// re-chain into closed loops).
    SeamEdge(EdgeId),
    /// An edge is not used by exactly two fins.
    NonManifoldEdge(EdgeId),
    /// The extracted form violates a neutral-form convention.
    Convention(BrepCheckError),
}

impl fmt::Display for ExtractError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "solid extraction refused: {self:?}")
    }
}

impl std::error::Error for ExtractError {}

impl From<kcore::error::Error> for ExtractError {
    fn from(error: kcore::error::Error) -> Self {
        Self::Store(error.to_string())
    }
}

/// Read one committed solid body into the neutral form.
///
/// Each solid region becomes one [`BrepSolid`] whose first stored shell is
/// the exterior and whose further shells are cavities. Lineage `sources`
/// name the store entities each neutral entity was read from. The result
/// satisfies [`check_brep`] at default tolerances.
pub fn extract_solid(store: &Store, body: BodyId) -> Result<Brep, ExtractError> {
    let body_entity = store.get(body)?;
    if body_entity.kind != BodyKind::Solid {
        return Err(ExtractError::NotSolid(body_entity.kind));
    }
    let mut reader = Reader {
        store,
        brep: Brep::default(),
        surfaces: HashMap::new(),
        curves: HashMap::new(),
        vertices: HashMap::new(),
        edges: HashMap::new(),
        far_nappes: HashMap::new(),
    };
    for &region in &body_entity.regions {
        let region = store.get(region)?;
        if region.kind != RegionKind::Solid {
            continue;
        }
        let mut shells = Vec::with_capacity(region.shells.len());
        for &shell in &region.shells {
            shells.push(reader.shell(shell)?);
        }
        let mut shells = shells.into_iter();
        let outer = shells.next().ok_or(ExtractError::EmptyRegion)?;
        reader.brep.solids.push(BrepSolid {
            outer,
            cavities: shells.collect(),
        });
    }
    if reader.brep.solids.is_empty() {
        return Err(ExtractError::NoSolidRegion);
    }
    reader.remove_seams()?;
    // Drop what only seams used before deciding whether a closed edge's
    // vertex is shared.
    reader.compact();
    reader.join_at_seams();
    reader.close_rings();
    reader.compact();
    reader.refuse_seams_and_open_edges()?;
    check_brep(&reader.brep, Tolerances::default()).map_err(ExtractError::Convention)?;
    Ok(reader.brep)
}

/// Interning tables are lookup-only (never iterated), so output order is the
/// store traversal order alone.
struct Reader<'a> {
    store: &'a Store,
    brep: Brep,
    surfaces: HashMap<SurfaceId, SurfaceIx>,
    curves: HashMap<CurveId, CurveIx>,
    vertices: HashMap<VertexId, VertexIx>,
    edges: HashMap<EdgeId, EdgeIx>,
    /// Apex-re-framed cones, by the store surface they re-frame.
    far_nappes: HashMap<SurfaceId, SurfaceIx>,
}

impl Reader<'_> {
    fn shell(&mut self, shell: ShellId) -> Result<BrepShell, ExtractError> {
        let shell = self.store.get(shell)?;
        let mut faces = Vec::with_capacity(shell.faces.len());
        for &face in &shell.faces {
            faces.push(self.face(face)?);
        }
        Ok(BrepShell { faces })
    }

    fn face(&mut self, face_id: FaceId) -> Result<FaceIx, ExtractError> {
        let face = self.store.get(face_id)?;
        let mut surface = self.surface(face_id, face.surface)?;
        if face.loops.is_empty()
            && !matches!(
                self.brep.surfaces.get(surface.0),
                Some(BrepSurface::Sphere(_) | BrepSurface::Torus(_))
            )
        {
            return Err(ExtractError::FaceWithoutLoop(face_id));
        }
        let mut loops = Vec::with_capacity(face.loops.len());
        for &loop_id in &face.loops {
            let loop_ = self.store.get(loop_id)?;
            let mut uses = Vec::with_capacity(loop_.fins.len());
            for &fin_id in &loop_.fins {
                let fin = self.store.get(fin_id)?;
                uses.push(EdgeUse {
                    edge: self.edge(fin.edge)?,
                    sense: fin.sense,
                });
            }
            loops.push(BrepLoop { uses });
        }
        if let Some(BrepSurface::Cone(cone)) = self.brep.surfaces.get(surface.0).copied()
            && let Some(point) = loops
                .iter()
                .flat_map(|loop_| &loop_.uses)
                .find_map(|use_| self.edge_point(use_.edge))
            && (point - cone.apex()).dot(cone.frame().z()) < 0.0
        {
            surface = self.far_nappe(face.surface, &cone)?;
        }
        self.brep.faces.push(BrepFace {
            surface,
            sense: face.sense,
            loops,
            sources: vec![face_id],
        });
        Ok(FaceIx(self.brep.faces.len() - 1))
    }

    fn surface(&mut self, face: FaceId, handle: SurfaceId) -> Result<SurfaceIx, ExtractError> {
        if let Some(index) = self.surfaces.get(&handle) {
            return Ok(*index);
        }
        let stored = self.store.surface(handle)?;
        let carrier = match stored {
            SurfaceGeom::Nurbs(stored) => {
                spline::carrier(stored).map(|own| self.brep.splines.add_surface(own))
            }
            stored => analytic(stored),
        };
        let surface = carrier.ok_or(ExtractError::UnsupportedSurface(face))?;
        self.brep.surfaces.push(surface);
        let index = SurfaceIx(self.brep.surfaces.len() - 1);
        self.surfaces.insert(handle, index);
        Ok(index)
    }

    fn curve(&mut self, edge: EdgeId, handle: CurveId) -> Result<CurveIx, ExtractError> {
        if let Some(index) = self.curves.get(&handle) {
            return Ok(*index);
        }
        let curve = match self.store.curve(handle)? {
            CurveGeom::Line(line) => BrepCurve::Line(*line),
            CurveGeom::Circle(circle) => BrepCurve::Circle(*circle),
            CurveGeom::Ellipse(ellipse) => BrepCurve::Ellipse(*ellipse),
            CurveGeom::Intersection(intersection) => {
                let carrier = intersection.carrier();
                match (carrier.as_line(), carrier.as_circle()) {
                    (Some(line), _) => BrepCurve::Line(line),
                    (None, Some(circle)) => BrepCurve::Circle(circle),
                    (None, None) => return Err(ExtractError::UnsupportedCurve(edge)),
                }
            }
            _ => return Err(ExtractError::UnsupportedCurve(edge)),
        };
        self.brep.curves.push(curve);
        let index = CurveIx(self.brep.curves.len() - 1);
        self.curves.insert(handle, index);
        Ok(index)
    }

    fn vertex(&mut self, handle: VertexId) -> Result<VertexIx, ExtractError> {
        if let Some(index) = self.vertices.get(&handle) {
            return Ok(*index);
        }
        let vertex = self.store.get(handle)?;
        if vertex.tolerance.is_some() {
            return Err(ExtractError::TolerantVertex(handle));
        }
        let point = self.store.vertex_position(handle)?;
        self.brep.vertices.push(BrepVertex {
            point,
            source: Some(handle),
        });
        let index = VertexIx(self.brep.vertices.len() - 1);
        self.vertices.insert(handle, index);
        Ok(index)
    }

    fn edge(&mut self, handle: EdgeId) -> Result<EdgeIx, ExtractError> {
        if let Some(index) = self.edges.get(&handle) {
            return Ok(*index);
        }
        let edge = self.store.get(handle)?;
        let (Some(curve_handle), None) = (edge.curve, edge.tolerance) else {
            return Err(ExtractError::TolerantEdge(handle));
        };
        if let CurveGeom::Nurbs(spline) = self.store.curve(curve_handle)? {
            return if self.beside_spline(handle)? {
                self.spline_edge(handle, spline)
            } else {
                self.recovered_edge(handle, spline)
            };
        }
        let curve = self.curve(handle, curve_handle)?;
        let is_circle = matches!(
            self.brep.curves.get(curve.0),
            Some(BrepCurve::Circle(_) | BrepCurve::Ellipse(_))
        );
        let span = match (edge.bounds, edge.vertices) {
            (None, [None, None]) if is_circle => EdgeSpan::Ring,
            (Some((lo, hi)), [Some(start), Some(end)])
                if start == end && is_circle && full_turn(lo, hi) =>
            {
                // Normalized to a ring or split by `close_rings`.
                let vertex = self.vertex(start)?;
                EdgeSpan::Bounded {
                    range: (lo, hi),
                    vertices: [vertex, vertex],
                }
            }
            (Some((lo, hi)), [Some(start), Some(end)]) if start != end => {
                let range = if is_circle {
                    normalize_arc(lo, hi).ok_or(ExtractError::UnsupportedEdgeForm(handle))?
                } else {
                    (lo, hi)
                };
                EdgeSpan::Bounded {
                    range,
                    vertices: [self.vertex(start)?, self.vertex(end)?],
                }
            }
            _ => return Err(ExtractError::UnsupportedEdgeForm(handle)),
        };
        self.brep.edges.push(BrepEdge {
            curve,
            span,
            sources: vec![handle],
        });
        let index = EdgeIx(self.brep.edges.len() - 1);
        self.edges.insert(handle, index);
        Ok(index)
    }

    /// Read an edge stored on a spline: the exact intersection curve of its
    /// two face surfaces, in the stored direction.
    fn recovered_edge(
        &mut self,
        handle: EdgeId,
        spline: &NurbsCurve,
    ) -> Result<EdgeIx, ExtractError> {
        let edge = self.store.get(handle)?;
        let [first, second] = edge.fins[..] else {
            return Err(ExtractError::NonManifoldEdge(handle));
        };
        let surface = |fin: ktopo::entity::FinId| -> Result<BrepSurface, ExtractError> {
            let loop_ = self.store.get(self.store.get(fin)?.parent)?;
            let face = self.store.get(loop_.face)?;
            analytic(self.store.surface(face.surface)?)
                .ok_or(ExtractError::UnsupportedSurface(loop_.face))
        };
        let surfaces = Box::new([surface(first)?, surface(second)?]);
        let (Some(_), [Some(start), Some(end)]) = (edge.bounds, edge.vertices) else {
            return Err(ExtractError::UnsupportedEdgeForm(handle));
        };
        let vertices = [self.vertex(start)?, self.vertex(end)?];
        let point = |vertex: VertexIx| self.brep.vertices[vertex.0].point;
        let ends = if start == end {
            Ends::Loop(point(vertices[0]))
        } else {
            Ends::Arc(point(vertices[0]), point(vertices[1]))
        };
        let refused = |reason| ExtractError::CurveNotRecovered {
            edge: handle,
            reason,
        };
        let stored = Approximant::nurbs(spline).map_err(refused)?;
        let exact = recover(
            &surfaces[0],
            &surfaces[1],
            &stored,
            &ends,
            LINEAR_RESOLUTION,
        )
        .map_err(refused)?;
        let (carrier, range) = if exact.reversed {
            reversed(&exact.carrier, exact.range)
                .ok_or(ExtractError::UnsupportedEdgeForm(handle))?
        } else {
            (exact.carrier, exact.range)
        };
        // Arcs of one component come back as equal values: share them.
        let curve = match self.brep.curves.iter().position(|known| *known == carrier) {
            Some(index) => CurveIx(index),
            None => {
                self.brep.curves.push(carrier);
                CurveIx(self.brep.curves.len() - 1)
            }
        };
        self.brep.edges.push(BrepEdge {
            curve,
            span: EdgeSpan::Bounded { range, vertices },
            sources: vec![handle],
        });
        let index = EdgeIx(self.brep.edges.len() - 1);
        self.edges.insert(handle, index);
        Ok(index)
    }

    /// A point on an edge: its start vertex, or a ring's parameter-zero point.
    fn edge_point(&self, edge: EdgeIx) -> Option<Point3> {
        let record = self.brep.edges.get(edge.0)?;
        match record.span {
            EdgeSpan::Bounded { vertices, .. } => {
                self.brep.vertices.get(vertices[0].0).map(|v| v.point)
            }
            EdgeSpan::Ring => Some(eval_curve(self.brep.curves.get(record.curve.0)?, 0.0)),
        }
    }

    /// The cone re-framed about its apex, so the far nappe becomes the main
    /// one (shared per store surface).
    fn far_nappe(&mut self, handle: SurfaceId, cone: &Cone) -> Result<SurfaceIx, ExtractError> {
        if let Some(index) = self.far_nappes.get(&handle) {
            return Ok(*index);
        }
        let apex = cone.apex();
        let frame = cone.frame();
        let geometry = |_| ExtractError::Store("cone re-framing failed".to_owned());
        let flipped =
            Frame::new(apex + (apex - frame.origin()), -frame.z(), frame.x()).map_err(geometry)?;
        let mirrored = Cone::new(flipped, cone.radius(), cone.half_angle()).map_err(geometry)?;
        self.brep.surfaces.push(BrepSurface::Cone(mirrored));
        let index = SurfaceIx(self.brep.surfaces.len() - 1);
        self.far_nappes.insert(handle, index);
        Ok(index)
    }

    fn use_ends(&self, use_: EdgeUse) -> Option<[Option<VertexIx>; 2]> {
        match self.brep.edges.get(use_.edge.0)?.span {
            EdgeSpan::Ring => Some([None, None]),
            EdgeSpan::Bounded { vertices, .. } => Some(match use_.sense {
                Sense::Forward => [Some(vertices[0]), Some(vertices[1])],
                Sense::Reversed => [Some(vertices[1]), Some(vertices[0])],
            }),
        }
    }

    /// Drop every seam (an edge a face of a periodic surface uses exactly
    /// twice, in opposite directions) and re-chain the remaining use runs
    /// into closed loops by shared vertices, in store order.
    fn remove_seams(&mut self) -> Result<(), ExtractError> {
        for face_index in 0..self.brep.faces.len() {
            let face = &self.brep.faces[face_index];
            let periodic = match self.brep.surfaces.get(face.surface.0) {
                Some(BrepSurface::Spline(at)) => (self.brep.splines.surface(*at))
                    .is_some_and(|s| (0..2).any(|k| s.period(k).is_some())),
                Some(surface) => !matches!(surface, BrepSurface::Plane(_)),
                None => false,
            };
            if !periodic {
                continue;
            }
            let mut tally: Vec<(EdgeIx, Vec<Sense>)> = Vec::new();
            for use_ in face.loops.iter().flat_map(|loop_| &loop_.uses) {
                match tally.iter_mut().find(|(edge, _)| *edge == use_.edge) {
                    Some((_, senses)) => senses.push(use_.sense),
                    None => tally.push((use_.edge, vec![use_.sense])),
                }
            }
            let seams: Vec<EdgeIx> = tally
                .iter()
                .filter(|(_, senses)| matches!(senses[..], [a, b] if a != b))
                .map(|(edge, _)| *edge)
                .collect();
            let Some(&first_seam) = seams.first() else {
                continue;
            };
            let refusal = || {
                let source = self.brep.edges[first_seam.0].sources.first().copied();
                source.map_or(
                    ExtractError::Store("seam edge has no source".to_owned()),
                    ExtractError::SeamEdge,
                )
            };
            let mut kept: Vec<BrepLoop> = Vec::new();
            let mut runs: Vec<Vec<EdgeUse>> = Vec::new();
            for loop_ in &face.loops {
                let Some(cut) = loop_.uses.iter().position(|u| seams.contains(&u.edge)) else {
                    kept.push(loop_.clone());
                    continue;
                };
                let count = loop_.uses.len();
                let mut run = Vec::new();
                for step in 1..=count {
                    let use_ = loop_.uses[(cut + step) % count];
                    if seams.contains(&use_.edge) {
                        if !run.is_empty() {
                            runs.push(core::mem::take(&mut run));
                        }
                    } else {
                        run.push(use_);
                    }
                }
            }
            let ends = |run: &[EdgeUse]| -> Option<(VertexIx, VertexIx)> {
                let first = self.use_ends(*run.first()?)?[0]?;
                let last = self.use_ends(*run.last()?)?[1]?;
                Some((first, last))
            };
            let mut used = vec![false; runs.len()];
            for start in 0..runs.len() {
                if used[start] {
                    continue;
                }
                used[start] = true;
                let mut uses = runs[start].clone();
                let (origin, mut end) = ends(&uses).ok_or_else(refusal)?;
                while end != origin {
                    let next = (0..runs.len())
                        .find(|&k| !used[k] && ends(&runs[k]).is_some_and(|(s, _)| s == end))
                        .ok_or_else(refusal)?;
                    used[next] = true;
                    uses.extend_from_slice(&runs[next]);
                    end = ends(&runs[next]).ok_or_else(refusal)?.1;
                }
                kept.push(BrepLoop { uses });
            }
            self.brep.faces[face_index].loops = kept;
        }
        Ok(())
    }

    /// Turn each closed bounded edge into a ring, or split it at its
    /// mid-parameter when another edge uses its vertex.
    fn close_rings(&mut self) {
        for index in 0..self.brep.edges.len() {
            let EdgeSpan::Bounded { range, vertices } = self.brep.edges[index].span else {
                continue;
            };
            if vertices[0] != vertices[1] {
                continue;
            }
            let shared = self.brep.edges.iter().enumerate().any(|(other, edge)| {
                other != index
                    && matches!(edge.span, EdgeSpan::Bounded { vertices: ends, .. }
                        if ends.contains(&vertices[0]))
            });
            if !shared {
                self.brep.edges[index].span = EdgeSpan::Ring;
                continue;
            }
            let middle = 0.5 * range.0 + 0.5 * range.1;
            let curve = self.brep.edges[index].curve;
            let point = self.brep.curve_point(curve, middle);
            let period = match self.brep.curves[curve.0] {
                // Stored inside the spline's domain already.
                BrepCurve::Spline(_) => None,
                other => Some(other.period().unwrap_or(FULL_TURN)),
            };
            let window = |lo, hi| {
                period
                    .and_then(|period| normalize_window(lo, hi, period))
                    .unwrap_or((lo, hi))
            };
            self.brep.vertices.push(BrepVertex {
                point,
                source: None,
            });
            let split = VertexIx(self.brep.vertices.len() - 1);
            let first = window(range.0, middle);
            let second = window(middle, range.1);
            self.brep.edges[index].span = EdgeSpan::Bounded {
                range: first,
                vertices: [vertices[0], split],
            };
            let sources = self.brep.edges[index].sources.clone();
            self.brep.edges.push(BrepEdge {
                curve,
                span: EdgeSpan::Bounded {
                    range: second,
                    vertices: [split, vertices[0]],
                },
                sources,
            });
            let (a, b) = (EdgeIx(index), EdgeIx(self.brep.edges.len() - 1));
            for face in &mut self.brep.faces {
                for loop_ in &mut face.loops {
                    let mut uses = Vec::with_capacity(loop_.uses.len() + 1);
                    for use_ in &loop_.uses {
                        match (use_.edge == a, use_.sense) {
                            (false, _) => uses.push(*use_),
                            (true, Sense::Forward) => uses.extend([
                                EdgeUse {
                                    edge: a,
                                    sense: Sense::Forward,
                                },
                                EdgeUse {
                                    edge: b,
                                    sense: Sense::Forward,
                                },
                            ]),
                            (true, Sense::Reversed) => uses.extend([
                                EdgeUse {
                                    edge: b,
                                    sense: Sense::Reversed,
                                },
                                EdgeUse {
                                    edge: a,
                                    sense: Sense::Reversed,
                                },
                            ]),
                        }
                    }
                    loop_.uses = uses;
                }
            }
        }
    }

    /// Drop surfaces, edges, curves, and vertices no face uses any longer,
    /// keeping the order of the rest.
    fn compact(&mut self) {
        let brep = &mut self.brep;
        let mut surface_used = vec![false; brep.surfaces.len()];
        let mut edge_used = vec![false; brep.edges.len()];
        for face in &brep.faces {
            if let Some(slot) = surface_used.get_mut(face.surface.0) {
                *slot = true;
            }
            for use_ in face.loops.iter().flat_map(|loop_| &loop_.uses) {
                if let Some(slot) = edge_used.get_mut(use_.edge.0) {
                    *slot = true;
                }
            }
        }
        let mut curve_used = vec![false; brep.curves.len()];
        let mut vertex_used = vec![false; brep.vertices.len()];
        for (edge, _) in brep.edges.iter().zip(&edge_used).filter(|(_, used)| **used) {
            if let Some(slot) = curve_used.get_mut(edge.curve.0) {
                *slot = true;
            }
            if let EdgeSpan::Bounded { vertices, .. } = edge.span {
                for vertex in vertices {
                    if let Some(slot) = vertex_used.get_mut(vertex.0) {
                        *slot = true;
                    }
                }
            }
        }
        let remap = |used: &[bool]| -> Vec<usize> {
            let mut next = 0;
            used.iter()
                .map(|&keep| {
                    let index = next;
                    next += usize::from(keep);
                    index
                })
                .collect()
        };
        let (surfaces, edges, curves, vertices) = (
            remap(&surface_used),
            remap(&edge_used),
            remap(&curve_used),
            remap(&vertex_used),
        );
        let keep = |used: &[bool]| used.to_vec();
        let mut flags = keep(&surface_used).into_iter();
        brep.surfaces.retain(|_| flags.next().unwrap_or(false));
        let mut flags = keep(&curve_used).into_iter();
        brep.curves.retain(|_| flags.next().unwrap_or(false));
        let mut flags = keep(&vertex_used).into_iter();
        brep.vertices.retain(|_| flags.next().unwrap_or(false));
        let mut flags = keep(&edge_used).into_iter();
        brep.edges.retain(|_| flags.next().unwrap_or(false));
        for edge in &mut brep.edges {
            edge.curve = CurveIx(curves.get(edge.curve.0).copied().unwrap_or(edge.curve.0));
            if let EdgeSpan::Bounded { vertices: ends, .. } = &mut edge.span {
                for vertex in ends {
                    *vertex = VertexIx(vertices.get(vertex.0).copied().unwrap_or(vertex.0));
                }
            }
        }
        for face in &mut brep.faces {
            face.surface = SurfaceIx(surfaces.get(face.surface.0).copied().unwrap_or(0));
            for use_ in face.loops.iter_mut().flat_map(|loop_| &mut loop_.uses) {
                use_.edge = EdgeIx(edges.get(use_.edge.0).copied().unwrap_or(use_.edge.0));
            }
        }
    }

    /// Refuse seams and non-manifold edges with store identities before the
    /// generic convention check reports them by index.
    fn refuse_seams_and_open_edges(&self) -> Result<(), ExtractError> {
        let uses = crate::check::edge_uses(&self.brep);
        for (index, edge) in self.brep.edges.iter().enumerate() {
            let source = edge.sources.first().copied();
            let Some(source) = source else { continue };
            match uses.get(index).map(Vec::as_slice) {
                Some([(a, _), (b, _)]) if a == b => return Err(ExtractError::SeamEdge(source)),
                Some([_, _]) => {}
                _ => return Err(ExtractError::NonManifoldEdge(source)),
            }
        }
        Ok(())
    }
}

/// Whether an increasing window is one full turn (within rounding).
fn full_turn(lo: f64, hi: f64) -> bool {
    lo.is_finite() && hi.is_finite() && ((hi - lo) - FULL_TURN).abs() <= 1.0e-9 * FULL_TURN
}

/// The neutral carrier of an analytic store surface.
fn analytic(surface: &SurfaceGeom) -> Option<BrepSurface> {
    Some(match surface {
        SurfaceGeom::Plane(plane) => BrepSurface::Plane(*plane),
        SurfaceGeom::Cylinder(cylinder) => BrepSurface::Cylinder(*cylinder),
        SurfaceGeom::Cone(cone) => BrepSurface::Cone(*cone),
        SurfaceGeom::Sphere(sphere) => BrepSurface::Sphere(*sphere),
        SurfaceGeom::Torus(torus) => BrepSurface::Torus(*torus),
        _ => return None,
    })
}

/// The carrier traversed the other way (`t ↦ −t`) and the window of the same
/// arc on it, starting in `[0, P)` on a closed carrier.
fn reversed(curve: &BrepCurve, (lo, hi): (f64, f64)) -> Option<(BrepCurve, (f64, f64))> {
    let flipped = |frame: &Frame| Frame::new(frame.origin(), -frame.z(), frame.x()).ok();
    let out = match curve {
        BrepCurve::Line(line) => BrepCurve::Line(Line::new(line.origin(), -line.dir()).ok()?),
        BrepCurve::Circle(circle) => {
            BrepCurve::Circle(Circle::new(flipped(circle.frame())?, circle.radius()).ok()?)
        }
        BrepCurve::Ellipse(ellipse) => BrepCurve::Ellipse(
            Ellipse::new(
                flipped(ellipse.frame())?,
                ellipse.major_radius(),
                ellipse.minor_radius(),
            )
            .ok()?,
        ),
        BrepCurve::Intersection(curve) => BrepCurve::Intersection(curve.reversed()),
        BrepCurve::Spline(_) => return None,
    };
    let (lo, hi) = (-hi, -lo);
    let shift = out.period().map_or(0.0, |p| p * (lo / p).floor());
    Some((out, (lo - shift, hi - shift)))
}

/// [`normalize_window`] for a full turn.
fn normalize_arc(lo: f64, hi: f64) -> Option<(f64, f64)> {
    normalize_window(lo, hi, FULL_TURN)
}

/// Shift an increasing window so it starts in `[0, period)`; refuse a window
/// that is not strictly shorter than the period.
fn normalize_window(lo: f64, hi: f64, period: f64) -> Option<(f64, f64)> {
    if !lo.is_finite() || !hi.is_finite() || lo >= hi || hi - lo >= period {
        return None;
    }
    if (0.0..period).contains(&lo) {
        return Some((lo, hi));
    }
    let turns = (lo / period).floor();
    let shift = turns * period;
    let (mut a, mut b) = (lo - shift, hi - shift);
    if a >= period {
        a -= period;
        b -= period;
    }
    if a < 0.0 {
        a += period;
        b += period;
    }
    (a < b && b - a < period).then_some((a, b))
}
