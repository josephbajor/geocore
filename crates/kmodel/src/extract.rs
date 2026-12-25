//! Reading committed `ktopo` solids into the neutral [`Brep`] form.
//!
//! [`extract_solid`] admits one solid body whose faces lie on planes and
//! cylinders and whose edges have an exact line or circle carrier, whatever
//! the stored descriptor class (plain `Line`/`Circle` or a graph-verified
//! intersection whose retained carrier is a line or circle). Store order is
//! preserved for faces, loops, and uses; geometry handles shared in the store
//! are shared as indices. Everything else is a typed refusal.

use core::fmt;
use std::collections::HashMap;

use kcore::tolerance::Tolerances;
use ktopo::entity::{
    BodyId, BodyKind, CurveId, EdgeId, FaceId, RegionKind, ShellId, SurfaceId, VertexId,
};
use ktopo::geom::{CurveGeom, SurfaceGeom};
use ktopo::store::Store;

use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex,
    CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use crate::check::{BrepCheckError, FULL_TURN, check_brep};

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
    /// A face lies on a surface outside the Plane/Cylinder classes.
    UnsupportedSurface(FaceId),
    /// A face has no loop (a closed-surface face).
    FaceWithoutLoop(FaceId),
    /// An edge has no curve or carries a tolerance.
    TolerantEdge(EdgeId),
    /// A vertex carries a tolerance.
    TolerantVertex(VertexId),
    /// An edge's exact carrier is neither a line nor a circle.
    UnsupportedCurve(EdgeId),
    /// An edge's bounds and vertices are not one of the bounded or ring forms,
    /// or a closed edge has a vertex.
    UnsupportedEdgeForm(EdgeId),
    /// An edge is used twice by the same face.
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
        let surface = self.surface(face_id, face.surface)?;
        if face.loops.is_empty() {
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
        let surface = match self.store.surface(handle)? {
            SurfaceGeom::Plane(plane) => BrepSurface::Plane(*plane),
            SurfaceGeom::Cylinder(cylinder) => BrepSurface::Cylinder(*cylinder),
            _ => return Err(ExtractError::UnsupportedSurface(face)),
        };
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
        let curve = self.curve(handle, curve_handle)?;
        let is_circle = matches!(self.brep.curves.get(curve.0), Some(BrepCurve::Circle(_)));
        let span = match (edge.bounds, edge.vertices) {
            (None, [None, None]) if is_circle => EdgeSpan::Ring,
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

/// Shift an increasing arc window so it starts in `[0, 2π)`; refuse a window
/// that is not strictly shorter than a full turn.
fn normalize_arc(lo: f64, hi: f64) -> Option<(f64, f64)> {
    if !lo.is_finite() || !hi.is_finite() || lo >= hi || hi - lo >= FULL_TURN {
        return None;
    }
    if (0.0..FULL_TURN).contains(&lo) {
        return Some((lo, hi));
    }
    let turns = (lo / FULL_TURN).floor();
    let shift = turns * FULL_TURN;
    let (mut a, mut b) = (lo - shift, hi - shift);
    if a >= FULL_TURN {
        a -= FULL_TURN;
        b -= FULL_TURN;
    }
    if a < 0.0 {
        a += FULL_TURN;
        b += FULL_TURN;
    }
    (a < b && b - a < FULL_TURN).then_some((a, b))
}
