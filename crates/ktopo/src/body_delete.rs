//! Whole-body deletion with collection of the geometry it alone used.
//!
//! Deletion is one preflighted step. The complete ownership closure of the
//! body is read and validated before the first removal, so a refused request
//! leaves the store untouched. Geometry attached to the removed topology is
//! then collected when nothing else uses it: no live topology of another body
//! references it and no remaining geometry node depends on it. Shared and
//! depended-upon geometry is retained.

use std::collections::HashSet;

use kcore::error::{Error, Result};
use kgraph::GeometryRef;

use crate::entity::{
    BodyId, Curve2dId, CurveId, Edge, EdgeId, Face, FaceId, Fin, FinId, LoopId, PointId, RegionId,
    ShellId, SurfaceId, Vertex, VertexId,
};
use crate::store::Store;

/// Identities removed by one whole-body deletion.
///
/// Every identity is stale once the deleting transaction commits. They are
/// reported so callers can drop references they hold.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct DeletedBody {
    /// Removed faces in body traversal order.
    pub faces: Vec<FaceId>,
    /// Removed edges in first-use order.
    pub edges: Vec<EdgeId>,
    /// Removed vertices in first-use order.
    pub vertices: Vec<VertexId>,
    /// Removed curves that only this body used.
    pub curves: Vec<CurveId>,
    /// Removed surfaces that only this body used.
    pub surfaces: Vec<SurfaceId>,
    /// Removed pcurves that only this body used.
    pub pcurves: Vec<Curve2dId>,
    /// Removed points that only this body used.
    pub points: Vec<PointId>,
}

/// First-seen ordered set: deterministic order with hashed membership.
struct Ordered<T> {
    order: Vec<T>,
    seen: HashSet<T>,
}

impl<T: Copy + Eq + core::hash::Hash> Ordered<T> {
    fn new() -> Self {
        Self {
            order: Vec::new(),
            seen: HashSet::new(),
        }
    }

    /// Insert and report whether the value was new.
    fn insert(&mut self, value: T) -> bool {
        let new = self.seen.insert(value);
        if new {
            self.order.push(value);
        }
        new
    }
}

/// Complete ownership closure of one body, read before any mutation.
struct Closure {
    regions: Vec<RegionId>,
    shells: Vec<ShellId>,
    faces: Vec<FaceId>,
    loops: Vec<LoopId>,
    fins: Ordered<FinId>,
    edges: Ordered<EdgeId>,
    vertices: Ordered<VertexId>,
    curves: Ordered<CurveId>,
    surfaces: Ordered<SurfaceId>,
    pcurves: Ordered<Curve2dId>,
    points: Ordered<PointId>,
}

fn refuse<T>(reason: &'static str) -> Result<T> {
    Err(Error::InvalidGeometry { reason })
}

impl Closure {
    fn collect(store: &Store, body: BodyId) -> Result<Self> {
        let mut closure = Self {
            regions: store.get(body)?.regions.clone(),
            shells: Vec::new(),
            faces: Vec::new(),
            loops: Vec::new(),
            fins: Ordered::new(),
            edges: Ordered::new(),
            vertices: Ordered::new(),
            curves: Ordered::new(),
            surfaces: Ordered::new(),
            pcurves: Ordered::new(),
            points: Ordered::new(),
        };
        for index in 0..closure.regions.len() {
            let region = store.get(closure.regions[index])?;
            if region.body != body {
                return refuse("delete body: a region is owned by another body");
            }
            closure.shells.extend(&region.shells);
        }
        for index in 0..closure.shells.len() {
            let shell = store.get(closure.shells[index])?;
            closure.faces.extend(&shell.faces);
            for &edge in &shell.edges {
                closure.edge(store, edge)?;
            }
            if let Some(vertex) = shell.vertex {
                closure.vertex(store, vertex)?;
            }
        }
        for index in 0..closure.faces.len() {
            let face = store.get(closure.faces[index])?;
            closure.surfaces.insert(face.surface);
            closure.loops.extend(&face.loops);
        }
        for index in 0..closure.loops.len() {
            for &fin_id in &store.get(closure.loops[index])?.fins {
                let fin = store.get(fin_id)?;
                if !closure.fins.insert(fin_id) {
                    return refuse("delete body: a fin is used by two loops");
                }
                if let Some(pcurve) = fin.pcurve {
                    closure.pcurves.insert(pcurve.curve());
                }
                closure.edge(store, fin.edge)?;
            }
        }
        // Every use of a removed edge must go with it.
        for &edge in &closure.edges.order {
            if store
                .get(edge)?
                .fins
                .iter()
                .any(|fin| !closure.fins.seen.contains(fin))
            {
                return refuse("delete body: an edge is used outside the body");
            }
        }
        Ok(closure)
    }

    fn edge(&mut self, store: &Store, edge_id: EdgeId) -> Result<()> {
        let edge = store.get(edge_id)?;
        if !self.edges.insert(edge_id) {
            return Ok(());
        }
        if let Some(curve) = edge.curve {
            self.curves.insert(curve);
        }
        for vertex in edge.vertices.into_iter().flatten() {
            self.vertex(store, vertex)?;
        }
        Ok(())
    }

    fn vertex(&mut self, store: &Store, vertex: VertexId) -> Result<()> {
        let point = store.get(vertex)?.point;
        if self.vertices.insert(vertex) {
            self.points.insert(point);
        }
        Ok(())
    }

    fn remove_topology(&self, store: &mut Store, body: BodyId) -> Result<()> {
        for &fin in &self.fins.order {
            store.remove(fin)?;
        }
        for &loop_id in &self.loops {
            store.remove(loop_id)?;
        }
        for &face in &self.faces {
            store.remove(face)?;
        }
        for &edge in &self.edges.order {
            store.remove(edge)?;
        }
        for &vertex in &self.vertices.order {
            store.remove(vertex)?;
        }
        for &shell in &self.shells {
            store.remove(shell)?;
        }
        for &region in &self.regions {
            store.remove(region)?;
        }
        store.remove(body)?;
        Ok(())
    }
}

/// Geometry still attached to live topology anywhere in the store.
struct LiveUses {
    geometry: HashSet<GeometryRef>,
    points: HashSet<PointId>,
}

impl LiveUses {
    fn scan(store: &Store) -> Self {
        let mut geometry = HashSet::new();
        for (_, face) in store.iter::<Face>() {
            geometry.insert(GeometryRef::Surface(face.surface));
        }
        for (_, edge) in store.iter::<Edge>() {
            if let Some(curve) = edge.curve {
                geometry.insert(GeometryRef::Curve(curve));
            }
        }
        for (_, fin) in store.iter::<Fin>() {
            if let Some(pcurve) = fin.pcurve {
                geometry.insert(GeometryRef::Curve2d(pcurve.curve()));
            }
        }
        let points = store
            .iter::<Vertex>()
            .map(|(_, vertex)| vertex.point)
            .collect();
        Self { geometry, points }
    }
}

/// Remove `body` with its whole topology and the geometry only it used.
///
/// The body may be solid, sheet, wire, or acorn. A stale body, a closure that
/// reaches a stale entity, or topology shared with another body is refused
/// before any mutation.
pub(crate) fn delete_body(store: &mut Store, body: BodyId) -> Result<DeletedBody> {
    let closure = Closure::collect(store, body)?;
    closure.remove_topology(store, body)?;

    let live = LiveUses::scan(store);
    let mut deleted = DeletedBody {
        faces: closure.faces,
        edges: closure.edges.order,
        vertices: closure.vertices.order,
        ..DeletedBody::default()
    };
    // Dependents are removed before what they depend on; repeat until a pass
    // frees nothing so chains of any depth are collected.
    let mut candidates: Vec<GeometryRef> = closure
        .curves
        .order
        .into_iter()
        .map(GeometryRef::Curve)
        .chain(closure.pcurves.order.into_iter().map(GeometryRef::Curve2d))
        .chain(closure.surfaces.order.into_iter().map(GeometryRef::Surface))
        .filter(|geometry| !live.geometry.contains(geometry))
        .collect();
    loop {
        let mut retained = Vec::with_capacity(candidates.len());
        let before = candidates.len();
        for geometry in candidates {
            if !store.geometry().contains(geometry) {
                continue;
            }
            let free = store
                .geometry()
                .dependents(geometry)
                .map(|dependents| dependents.is_empty())
                .unwrap_or(false);
            if !free {
                retained.push(geometry);
                continue;
            }
            match geometry {
                GeometryRef::Curve(curve) => {
                    store.remove_curve(curve)?;
                    deleted.curves.push(curve);
                }
                GeometryRef::Curve2d(pcurve) => {
                    store.remove_pcurve(pcurve)?;
                    deleted.pcurves.push(pcurve);
                }
                GeometryRef::Surface(surface) => {
                    store.remove_surface(surface)?;
                    deleted.surfaces.push(surface);
                }
            }
        }
        candidates = retained;
        if candidates.len() == before {
            break;
        }
    }
    for point in closure.points.order {
        if !live.points.contains(&point) {
            store.remove(point)?;
            deleted.points.push(point);
        }
    }
    Ok(deleted)
}

#[cfg(test)]
mod tests;
