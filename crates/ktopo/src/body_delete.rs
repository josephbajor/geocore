//! Whole-body deletion with collection of the geometry it alone used.
//!
//! Deletion is one preflighted step. The complete ownership closure of the
//! body is read and validated before the first removal, so a refused request
//! leaves the store untouched. Geometry attached to the removed topology is
//! then collected when nothing else uses it: no live topology of another body
//! references it and no remaining geometry node depends on it. Shared and
//! depended-upon geometry is retained.
//!
//! Finding the users of that geometry reads the whole store once, however
//! many bodies go: a caller with several bodies to remove removes them
//! together.

use std::collections::{HashMap, HashSet};

use kcore::error::{Error, Result};
use kgraph::GeometryRef;

use crate::entity::{
    BodyId, Curve2dId, CurveId, EdgeId, FaceId, FinId, LoopId, PointId, RegionId, ShellId,
    SurfaceId, VertexId,
};
use crate::index::Attachments;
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

/// How often live topology anywhere in the store uses each geometry.
#[derive(Default)]
struct LiveUses {
    geometry: HashMap<GeometryRef, isize>,
    points: HashMap<PointId, isize>,
}

impl LiveUses {
    /// Uses left of the geometry `closures` are attached to, once their
    /// topology is gone.
    fn of(store: &Store, closures: &[Closure]) -> Result<Self> {
        let mut wanted = Attachments::default();
        for closure in closures {
            let geometry = (closure.curves.order.iter().copied().map(GeometryRef::Curve))
                .chain((closure.pcurves.order.iter().copied()).map(GeometryRef::Curve2d))
                .chain((closure.surfaces.order.iter().copied()).map(GeometryRef::Surface));
            wanted.geometry.extend(geometry);
            wanted.points.extend(&closure.points.order);
        }
        let used = store.attached_among(&wanted)?;
        Ok(Self {
            geometry: used.geometry.into_iter().map(|used| (used, 1)).collect(),
            points: used.points.into_iter().map(|used| (used, 1)).collect(),
        })
    }

    fn count(&mut self, geometry: GeometryRef, by: isize) {
        *self.geometry.entry(geometry).or_default() += by;
    }

    fn count_point(&mut self, point: PointId, by: isize) {
        *self.points.entry(point).or_default() += by;
    }

    fn uses(&self, geometry: &GeometryRef) -> bool {
        self.geometry.get(geometry).is_some_and(|&n| n > 0)
    }

    fn uses_point(&self, point: &PointId) -> bool {
        self.points.get(point).is_some_and(|&n| n > 0)
    }
}

impl Closure {
    /// Add `by` to the uses of each geometry this body is attached to.
    fn count_uses(&self, live: &mut LiveUses, by: isize) {
        for &curve in &self.curves.order {
            live.count(GeometryRef::Curve(curve), by);
        }
        for &pcurve in &self.pcurves.order {
            live.count(GeometryRef::Curve2d(pcurve), by);
        }
        for &surface in &self.surfaces.order {
            live.count(GeometryRef::Surface(surface), by);
        }
        for &point in &self.points.order {
            live.count_point(point, by);
        }
    }

    /// Collect the geometry of the removed topology that nothing `live`
    /// uses, and report everything removed.
    fn remove_geometry(self, store: &mut Store, live: &LiveUses) -> Result<DeletedBody> {
        let mut deleted = DeletedBody {
            faces: self.faces,
            edges: self.edges.order,
            vertices: self.vertices.order,
            ..DeletedBody::default()
        };
        // Dependents are removed before what they depend on; repeat until a pass
        // frees nothing so chains of any depth are collected.
        let mut candidates: Vec<GeometryRef> = self
            .curves
            .order
            .into_iter()
            .map(GeometryRef::Curve)
            .chain(self.pcurves.order.into_iter().map(GeometryRef::Curve2d))
            .chain(self.surfaces.order.into_iter().map(GeometryRef::Surface))
            .filter(|geometry| !live.uses(geometry))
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
        for point in self.points.order {
            if !live.uses_point(&point) {
                store.remove(point)?;
                deleted.points.push(point);
            }
        }
        Ok(deleted)
    }
}

/// Remove `body` with its whole topology and the geometry only it used.
///
/// The body may be solid, sheet, wire, or acorn. A stale body, a closure that
/// reaches a stale entity, or topology shared with another body is refused
/// before any mutation.
pub(crate) fn delete_body(store: &mut Store, body: BodyId) -> Result<DeletedBody> {
    let mut deleted = delete_bodies(store, &[body])?;
    Ok(deleted.swap_remove(0))
}

/// [`delete_body`] for every one of `bodies`, in order, with the same result
/// as one call each. One refusal, or a body named twice, refuses them all
/// before any mutation.
pub(crate) fn delete_bodies(store: &mut Store, bodies: &[BodyId]) -> Result<Vec<DeletedBody>> {
    let mut named = HashSet::new();
    let mut closures = Vec::with_capacity(bodies.len());
    for &body in bodies {
        if !named.insert(body) {
            return Err(Error::StaleHandle);
        }
        closures.push(Closure::collect(store, body)?);
    }
    for (closure, &body) in closures.iter().zip(bodies) {
        closure.remove_topology(store, body)?;
    }
    // What a later body of the batch uses is live until its turn.
    let mut live = LiveUses::of(store, &closures)?;
    for closure in &closures {
        closure.count_uses(&mut live, 1);
    }
    let mut deleted = Vec::with_capacity(closures.len());
    for closure in closures {
        closure.count_uses(&mut live, -1);
        deleted.push(closure.remove_geometry(store, &live)?);
    }
    Ok(deleted)
}

#[cfg(test)]
mod tests;
