//! Committed topology ownership and geometry-to-body dependency index.
//!
//! The index is deliberately private to the topology layer. It turns a
//! transaction's deterministic raw mutations into the body roots whose Fast
//! invariants may have changed. Building an index also audits the global
//! ownership closure: every live non-body topology entity must be reachable
//! from exactly one live body. Geometry may be shared by any number of bodies.
//!
//! A commit does not copy the index. It walks the bodies its mutations touch
//! into an [`IndexChange`], validates against the committed index seen
//! through that change, and installs the change once nothing can fail any
//! more; until then the committed index is untouched, so a rejected
//! transaction has nothing to restore.

use crate::candidates::OrderedSet;
use crate::entity::{
    Body, BodyId, Curve2dId, CurveId, Edge, EdgeId, EntityRef, Face, FaceId, Fin, FinId, Loop,
    LoopId, PointId, Region, RegionId, Shell, ShellId, SurfaceId, Vertex, VertexId,
};
use crate::store::{Entity, Store};
use crate::transaction::Mutation;
use kcore::arena::Handle;
use kgraph::{GeometryGraph, GeometryRef};
use std::collections::{HashMap, HashSet};

/// Snapshot of body ownership and shared geometry dependencies for one Store
/// state. Values preserve deterministic body slot order even though lookup is
/// hash-based.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct BodyFootprint {
    regions: Vec<RegionId>,
    shells: Vec<ShellId>,
    faces: Vec<FaceId>,
    loops: Vec<LoopId>,
    fins: Vec<FinId>,
    edges: Vec<EdgeId>,
    vertices: Vec<VertexId>,
    curves: Vec<CurveId>,
    surfaces: Vec<SurfaceId>,
    points: Vec<PointId>,
    pcurves: Vec<Curve2dId>,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct StoreIndex {
    regions: HashMap<RegionId, BodyId>,
    shells: HashMap<ShellId, BodyId>,
    faces: HashMap<FaceId, BodyId>,
    loops: HashMap<LoopId, BodyId>,
    fins: HashMap<FinId, BodyId>,
    edges: HashMap<EdgeId, BodyId>,
    vertices: HashMap<VertexId, BodyId>,
    curves: HashMap<CurveId, Vec<BodyId>>,
    surfaces: HashMap<SurfaceId, Vec<BodyId>>,
    points: HashMap<PointId, Vec<BodyId>>,
    pcurves: HashMap<Curve2dId, Vec<BodyId>>,
    footprints: HashMap<BodyId, BodyFootprint>,
    ownership_fault_count: usize,
}

/// What a transaction's mutations do to the committed index: the footprints
/// of the bodies in `replaced` give way to those in `rebuilt`.
#[derive(Debug, Clone)]
pub(crate) struct IndexChange {
    replaced: Replaced,
    rebuilt: StoreIndex,
}

/// Bodies whose committed footprints an [`IndexChange`] drops.
#[derive(Debug, Clone)]
enum Replaced {
    /// The committed index is not to be trusted: rebuilt from the store.
    All,
    /// These, live or deleted.
    Bodies(Vec<BodyId>),
}

/// Owners outside the bodies being walked.
#[derive(Clone, Copy)]
struct Others<'a> {
    committed: Option<(&'a StoreIndex, &'a HashSet<BodyId>)>,
}

impl Others<'_> {
    /// Owner of `handle` among the bodies that keep their footprints.
    fn owner<T>(
        self,
        map: fn(&StoreIndex) -> &HashMap<Handle<T>, BodyId>,
        handle: Handle<T>,
    ) -> Option<BodyId> {
        let (committed, replaced) = self.committed?;
        let owner = map(committed).get(&handle).copied()?;
        (!replaced.contains(&owner)).then_some(owner)
    }
}

#[cfg(feature = "benchmark-internals")]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct CandidateIndexObservation {
    pub(crate) refresh_body_starts: usize,
    pub(crate) affected_selection_starts: usize,
    pub(crate) affected_selection_mutation_items: usize,
}

#[cfg(feature = "benchmark-internals")]
impl CandidateIndexObservation {
    pub(crate) fn observe_affected_selection(&mut self, mutations: &[Mutation]) {
        self.affected_selection_starts += 1;
        self.affected_selection_mutation_items += mutations.len();
    }
}

impl StoreIndex {
    /// Build an index for the Store's current state and audit ownership
    /// closure. Stale geometry references are indexed so the affected body is
    /// still selected and the body checker can report the actual fault.
    pub(crate) fn build(store: &Store) -> Self {
        let mut index = Self::default();
        for (body_id, body) in store.iter::<Body>() {
            index.rebuild_body(store, body_id, body, Others { committed: None });
        }

        index.ownership_fault_count += unclaimed::<Region>(store, &index.regions)
            + unclaimed::<Shell>(store, &index.shells)
            + unclaimed::<Face>(store, &index.faces)
            + unclaimed::<Loop>(store, &index.loops)
            + unclaimed::<Fin>(store, &index.fins)
            + unclaimed::<Edge>(store, &index.edges)
            + unclaimed::<Vertex>(store, &index.vertices);
        index
    }

    /// Put `change` into effect. Costs what the change holds, except that a
    /// complete rebuild replaces the index.
    pub(crate) fn install(&mut self, change: IndexChange) {
        let IndexChange { replaced, rebuilt } = change;
        let Replaced::Bodies(bodies) = replaced else {
            *self = rebuilt;
            return;
        };
        for body in bodies {
            self.remove_body(body);
        }
        self.regions.extend(rebuilt.regions);
        self.shells.extend(rebuilt.shells);
        self.faces.extend(rebuilt.faces);
        self.loops.extend(rebuilt.loops);
        self.fins.extend(rebuilt.fins);
        self.edges.extend(rebuilt.edges);
        self.vertices.extend(rebuilt.vertices);
        merge_dependencies(&mut self.curves, rebuilt.curves);
        merge_dependencies(&mut self.surfaces, rebuilt.surfaces);
        merge_dependencies(&mut self.points, rebuilt.points);
        merge_dependencies(&mut self.pcurves, rebuilt.pcurves);
        self.footprints.extend(rebuilt.footprints);
        self.ownership_fault_count = rebuilt.ownership_fault_count;
    }

    /// Append the owner or the dependents of `entity` to `bodies`.
    fn select(&self, entity: EntityRef, bodies: &mut OrderedSet<BodyId>) {
        fn owner<T>(
            owners: &HashMap<Handle<T>, BodyId>,
            handle: Handle<T>,
            bodies: &mut OrderedSet<BodyId>,
        ) {
            if let Some(&body) = owners.get(&handle) {
                bodies.insert(body);
            }
        }
        fn dependents<T>(
            dependencies: &HashMap<Handle<T>, Vec<BodyId>>,
            handle: Handle<T>,
            bodies: &mut OrderedSet<BodyId>,
        ) {
            for &body in dependencies.get(&handle).into_iter().flatten() {
                bodies.insert(body);
            }
        }
        match entity {
            EntityRef::Body(body) => {
                bodies.insert(body);
            }
            EntityRef::Region(handle) => owner(&self.regions, handle, bodies),
            EntityRef::Shell(handle) => owner(&self.shells, handle, bodies),
            EntityRef::Face(handle) => owner(&self.faces, handle, bodies),
            EntityRef::Loop(handle) => owner(&self.loops, handle, bodies),
            EntityRef::Fin(handle) => owner(&self.fins, handle, bodies),
            EntityRef::Edge(handle) => owner(&self.edges, handle, bodies),
            EntityRef::Vertex(handle) => owner(&self.vertices, handle, bodies),
            EntityRef::Curve(handle) => dependents(&self.curves, handle, bodies),
            EntityRef::Surface(handle) => dependents(&self.surfaces, handle, bodies),
            EntityRef::Point(handle) => dependents(&self.points, handle, bodies),
            EntityRef::Curve2d(handle) => dependents(&self.pcurves, handle, bodies),
        }
    }

    #[cfg(feature = "benchmark-internals")]
    pub(crate) fn benchmark_snapshot(&self, store: &Store) -> crate::benchmark::IndexSnapshot {
        use crate::geom::{Curve2dGeom, CurveGeom, SurfaceGeom};
        use std::collections::HashMap;

        fn ordinals<T: Entity>(store: &Store) -> HashMap<Handle<T>, u64> {
            store
                .iter::<T>()
                .enumerate()
                .map(|(ordinal, (handle, _))| (handle, ordinal as u64))
                .collect()
        }
        fn write_handles<T>(
            digest: &mut crate::benchmark::StableHasher,
            handles: &[Handle<T>],
            ordinals: &HashMap<Handle<T>, u64>,
        ) {
            digest.write_count(handles.len());
            for handle in handles {
                digest.write_ordinal(ordinals.get(handle).copied());
            }
        }

        let body_ordinals = ordinals::<Body>(store);
        let region_ordinals = ordinals::<Region>(store);
        let shell_ordinals = ordinals::<Shell>(store);
        let face_ordinals = ordinals::<Face>(store);
        let loop_ordinals = ordinals::<Loop>(store);
        let fin_ordinals = ordinals::<Fin>(store);
        let edge_ordinals = ordinals::<Edge>(store);
        let vertex_ordinals = ordinals::<Vertex>(store);
        let curve_ordinals = ordinals::<CurveGeom>(store);
        let surface_ordinals = ordinals::<SurfaceGeom>(store);
        let point_ordinals = ordinals::<kgeom::vec::Point3>(store);
        let pcurve_ordinals = ordinals::<Curve2dGeom>(store);
        let mut digest = crate::benchmark::StableHasher::new();
        digest.write_tag(0x51);
        digest.write_count(store.count::<Body>());
        for (body, _) in store.iter::<Body>() {
            digest.write_ordinal(body_ordinals.get(&body).copied());
            if let Some(footprint) = self.footprints.get(&body) {
                digest.write_tag(1);
                write_handles(&mut digest, &footprint.regions, &region_ordinals);
                write_handles(&mut digest, &footprint.shells, &shell_ordinals);
                write_handles(&mut digest, &footprint.faces, &face_ordinals);
                write_handles(&mut digest, &footprint.loops, &loop_ordinals);
                write_handles(&mut digest, &footprint.fins, &fin_ordinals);
                write_handles(&mut digest, &footprint.edges, &edge_ordinals);
                write_handles(&mut digest, &footprint.vertices, &vertex_ordinals);
                write_handles(&mut digest, &footprint.curves, &curve_ordinals);
                write_handles(&mut digest, &footprint.surfaces, &surface_ordinals);
                write_handles(&mut digest, &footprint.points, &point_ordinals);
                write_handles(&mut digest, &footprint.pcurves, &pcurve_ordinals);
            } else {
                digest.write_tag(0);
            }
        }
        digest.write_count(self.ownership_fault_count);
        crate::benchmark::IndexSnapshot {
            bodies: self.footprints.len(),
            ownership_entries: self.regions.len()
                + self.shells.len()
                + self.faces.len()
                + self.loops.len()
                + self.fins.len()
                + self.edges.len()
                + self.vertices.len(),
            dependency_entries: self
                .footprints
                .values()
                .map(|footprint| {
                    footprint.curves.len()
                        + footprint.surfaces.len()
                        + footprint.points.len()
                        + footprint.pcurves.len()
                })
                .sum(),
            ownership_faults: self.ownership_fault_count,
            digest: digest.finish_stable(),
        }
    }

    fn rebuild_body(&mut self, store: &Store, body_id: BodyId, body: &Body, others: Others<'_>) {
        let mut footprint = BodyFootprint::default();
        for &region_id in &body.regions {
            if !claim(
                &mut self.regions,
                others.owner(|index| &index.regions, region_id),
                region_id,
                body_id,
                &mut self.ownership_fault_count,
            ) {
                continue;
            }
            footprint.regions.push(region_id);
            let Ok(region) = store.get(region_id) else {
                continue;
            };
            for &shell_id in &region.shells {
                self.walk_shell(store, body_id, shell_id, others, &mut footprint);
            }
        }
        self.footprints.insert(body_id, footprint);
    }

    fn remove_body(&mut self, body: BodyId) -> Option<BodyFootprint> {
        let footprint = self.footprints.remove(&body)?;
        remove_owned(&mut self.regions, &footprint.regions, body);
        remove_owned(&mut self.shells, &footprint.shells, body);
        remove_owned(&mut self.faces, &footprint.faces, body);
        remove_owned(&mut self.loops, &footprint.loops, body);
        remove_owned(&mut self.fins, &footprint.fins, body);
        remove_owned(&mut self.edges, &footprint.edges, body);
        remove_owned(&mut self.vertices, &footprint.vertices, body);
        remove_dependencies(&mut self.curves, &footprint.curves, body);
        remove_dependencies(&mut self.surfaces, &footprint.surfaces, body);
        remove_dependencies(&mut self.points, &footprint.points, body);
        remove_dependencies(&mut self.pcurves, &footprint.pcurves, body);
        Some(footprint)
    }

    fn walk_shell(
        &mut self,
        store: &Store,
        body: BodyId,
        shell_id: ShellId,
        others: Others<'_>,
        footprint: &mut BodyFootprint,
    ) {
        if !claim(
            &mut self.shells,
            others.owner(|index| &index.shells, shell_id),
            shell_id,
            body,
            &mut self.ownership_fault_count,
        ) {
            return;
        }
        footprint.shells.push(shell_id);
        let Ok(shell) = store.get(shell_id) else {
            return;
        };
        for &face_id in &shell.faces {
            self.walk_face(store, body, face_id, others, footprint);
        }
        for &edge_id in &shell.edges {
            self.walk_edge(store, body, edge_id, others, footprint);
        }
        if let Some(vertex_id) = shell.vertex {
            self.walk_vertex(store, body, vertex_id, others, footprint);
        }
    }

    fn walk_face(
        &mut self,
        store: &Store,
        body: BodyId,
        face_id: FaceId,
        others: Others<'_>,
        footprint: &mut BodyFootprint,
    ) {
        if !claim(
            &mut self.faces,
            others.owner(|index| &index.faces, face_id),
            face_id,
            body,
            &mut self.ownership_fault_count,
        ) {
            return;
        }
        footprint.faces.push(face_id);
        let Ok(face) = store.get(face_id) else {
            return;
        };
        self.add_geometry_dependency(
            store.geometry(),
            GeometryRef::Surface(face.surface),
            body,
            footprint,
        );
        for &loop_id in &face.loops {
            self.walk_loop(store, body, loop_id, others, footprint);
        }
    }

    fn walk_loop(
        &mut self,
        store: &Store,
        body: BodyId,
        loop_id: LoopId,
        others: Others<'_>,
        footprint: &mut BodyFootprint,
    ) {
        if !claim(
            &mut self.loops,
            others.owner(|index| &index.loops, loop_id),
            loop_id,
            body,
            &mut self.ownership_fault_count,
        ) {
            return;
        }
        footprint.loops.push(loop_id);
        let Ok(loop_) = store.get(loop_id) else {
            return;
        };
        for &fin_id in &loop_.fins {
            if !claim(
                &mut self.fins,
                others.owner(|index| &index.fins, fin_id),
                fin_id,
                body,
                &mut self.ownership_fault_count,
            ) {
                continue;
            }
            footprint.fins.push(fin_id);
            if let Ok(fin) = store.get(fin_id) {
                if let Some(pcurve) = fin.pcurve {
                    self.add_geometry_dependency(
                        store.geometry(),
                        GeometryRef::Curve2d(pcurve.curve()),
                        body,
                        footprint,
                    );
                }
                self.walk_edge(store, body, fin.edge, others, footprint);
            }
        }
    }

    fn walk_edge(
        &mut self,
        store: &Store,
        body: BodyId,
        edge_id: EdgeId,
        others: Others<'_>,
        footprint: &mut BodyFootprint,
    ) {
        if !claim(
            &mut self.edges,
            others.owner(|index| &index.edges, edge_id),
            edge_id,
            body,
            &mut self.ownership_fault_count,
        ) {
            return;
        }
        footprint.edges.push(edge_id);
        let Ok(edge) = store.get(edge_id) else {
            return;
        };
        if let Some(curve) = edge.curve {
            self.add_geometry_dependency(
                store.geometry(),
                GeometryRef::Curve(curve),
                body,
                footprint,
            );
        }
        for vertex_id in edge.vertices.into_iter().flatten() {
            self.walk_vertex(store, body, vertex_id, others, footprint);
        }
    }

    fn walk_vertex(
        &mut self,
        store: &Store,
        body: BodyId,
        vertex_id: VertexId,
        others: Others<'_>,
        footprint: &mut BodyFootprint,
    ) {
        if !claim(
            &mut self.vertices,
            others.owner(|index| &index.vertices, vertex_id),
            vertex_id,
            body,
            &mut self.ownership_fault_count,
        ) {
            return;
        }
        footprint.vertices.push(vertex_id);
        if let Ok(vertex) = store.get(vertex_id) {
            add_dependency(&mut self.points, &mut footprint.points, vertex.point, body);
        }
    }

    fn add_geometry_dependency(
        &mut self,
        graph: &GeometryGraph,
        root: GeometryRef,
        body: BodyId,
        footprint: &mut BodyFootprint,
    ) {
        let closure = match graph.dependency_closure(root) {
            Ok(closure) => closure,
            Err(_) => {
                // Retain the directly attached identity so invalid-model
                // indexing can still select the owning body, but make the
                // ownership audit fail rather than hiding graph corruption.
                self.ownership_fault_count += 1;
                vec![root]
            }
        };
        for geometry in closure {
            match geometry {
                GeometryRef::Curve(handle) => {
                    add_dependency(&mut self.curves, &mut footprint.curves, handle, body)
                }
                GeometryRef::Surface(handle) => {
                    add_dependency(&mut self.surfaces, &mut footprint.surfaces, handle, body)
                }
                GeometryRef::Curve2d(handle) => {
                    add_dependency(&mut self.pcurves, &mut footprint.pcurves, handle, body)
                }
            }
        }
    }
}

fn claim<T>(
    claims: &mut HashMap<Handle<T>, BodyId>,
    elsewhere: Option<BodyId>,
    handle: Handle<T>,
    body: BodyId,
    faults: &mut usize,
) -> bool {
    if let Some(owner) = claims.get(&handle).copied().or(elsewhere) {
        if owner != body {
            *faults += 1;
        }
        return false;
    }
    claims.insert(handle, body);
    true
}

/// Bodies are walked one after another in slot order, so a body that already
/// depends on `handle` is the last one listed, and its footprint has it.
fn add_dependency<T>(
    dependencies: &mut HashMap<Handle<T>, Vec<BodyId>>,
    footprint: &mut Vec<Handle<T>>,
    handle: Handle<T>,
    body: BodyId,
) {
    let bodies = dependencies.entry(handle).or_default();
    if bodies.last() != Some(&body) {
        bodies.push(body);
        footprint.push(handle);
    }
}

/// Add dependents to those already listed, keeping body slot order.
fn merge_dependencies<T>(
    dependencies: &mut HashMap<Handle<T>, Vec<BodyId>>,
    added: HashMap<Handle<T>, Vec<BodyId>>,
) {
    for (handle, bodies) in added {
        let listed = dependencies.entry(handle).or_default();
        listed.extend(bodies);
        listed.sort_by_key(|body| body.slot_index());
    }
}

fn remove_owned<T>(owners: &mut HashMap<Handle<T>, BodyId>, handles: &[Handle<T>], body: BodyId) {
    for &handle in handles {
        if owners.get(&handle) == Some(&body) {
            owners.remove(&handle);
        }
    }
}

fn remove_dependencies<T>(
    dependencies: &mut HashMap<Handle<T>, Vec<BodyId>>,
    handles: &[Handle<T>],
    body: BodyId,
) {
    for &handle in handles {
        let remove_entry = if let Some(bodies) = dependencies.get_mut(&handle) {
            bodies.retain(|candidate| *candidate != body);
            bodies.is_empty()
        } else {
            false
        };
        if remove_entry {
            dependencies.remove(&handle);
        }
    }
}

fn unclaimed<T: Entity>(store: &Store, claims: &HashMap<Handle<T>, BodyId>) -> usize {
    store
        .iter::<T>()
        .filter(|(handle, _)| !claims.contains_key(handle))
        .count()
}

impl IndexChange {
    /// Rebuild the whole index, auditing every topology entity.
    pub(crate) fn complete(store: &Store) -> Self {
        Self {
            replaced: Replaced::All,
            rebuilt: StoreIndex::build(store),
        }
    }

    /// Walk again only the bodies implicated by the pending mutations. The
    /// committed index is assumed ownership-clean; callers use
    /// [`Self::complete`] after topology-internal out-of-transaction
    /// mutation.
    pub(crate) fn of_mutations(
        store: &Store,
        committed: &StoreIndex,
        mutations: &[Mutation],
        #[cfg(feature = "benchmark-internals")] observation: &mut CandidateIndexObservation,
    ) -> Self {
        #[cfg(feature = "benchmark-internals")]
        observation.observe_affected_selection(mutations);
        let mut touched = OrderedSet::new();
        for mutation in mutations {
            committed.select(mutation.entity, &mut touched);
        }
        let touched = touched.into_vec();
        let members = touched.iter().copied().collect();
        let others = Others {
            committed: Some((committed, &members)),
        };
        let mut in_slot_order = touched.clone();
        in_slot_order.sort_by_key(|body| body.slot_index());
        let mut rebuilt = StoreIndex::default();
        for body_id in in_slot_order {
            if let Ok(body) = store.get(body_id) {
                #[cfg(feature = "benchmark-internals")]
                {
                    observation.refresh_body_starts += 1;
                }
                rebuilt.rebuild_body(store, body_id, body, others);
            }
        }
        rebuilt.ownership_fault_count +=
            unowned_topology(store, &rebuilt, others, &touched, mutations);
        Self {
            replaced: Replaced::Bodies(touched),
            rebuilt,
        }
    }

    pub(crate) fn ownership_fault_count(&self) -> usize {
        self.rebuilt.ownership_fault_count
    }

    /// Bodies walked again.
    #[cfg(any(feature = "benchmark-internals", test))]
    pub(crate) fn rebuilt_bodies(&self) -> usize {
        self.rebuilt.footprints.len()
    }

    /// Bodies affected by the supplied raw mutations, in mutation order with
    /// old owners/dependents before new ones and duplicates removed. An owner
    /// or dependent that keeps its footprint is an old one, so the rebuilt
    /// footprints hold every new one.
    pub(crate) fn affected_bodies(
        &self,
        committed: &StoreIndex,
        mutations: &[Mutation],
    ) -> Vec<BodyId> {
        let mut bodies = OrderedSet::new();
        for mutation in mutations {
            committed.select(mutation.entity, &mut bodies);
            self.rebuilt.select(mutation.entity, &mut bodies);
        }
        bodies.into_vec()
    }

    /// Debug/test oracle: the committed index with a clean change installed
    /// must equal a full deterministic rebuild; an invalid candidate must at
    /// least agree that the ownership closure is not valid.
    pub(crate) fn debug_assert_full_rebuild_parity(&self, _committed: &StoreIndex, _store: &Store) {
        #[cfg(debug_assertions)]
        {
            let rebuilt = StoreIndex::build(_store);
            debug_assert_eq!(
                self.ownership_fault_count() == 0,
                rebuilt.ownership_fault_count == 0,
                "incremental and full ownership audits disagree"
            );
            if self.ownership_fault_count() == 0 {
                let mut installed = _committed.clone();
                installed.install(self.clone());
                debug_assert_eq!(installed, rebuilt);
            }
        }
    }
}

/// Live topology that lost its owner: among what the touched bodies used to
/// own and what the mutations name.
fn unowned_topology(
    store: &Store,
    rebuilt: &StoreIndex,
    others: Others<'_>,
    touched: &[BodyId],
    mutations: &[Mutation],
) -> usize {
    let footprints: Vec<_> = (others.committed.iter())
        .flat_map(|(committed, _)| touched.iter().filter_map(|b| committed.footprints.get(b)))
        .collect();
    macro_rules! count {
        ($kind:ident, $field:ident) => {{
            let named = mutations
                .iter()
                .filter_map(|mutation| match mutation.entity {
                    EntityRef::$kind(handle) => Some(handle),
                    _ => None,
                });
            (footprints.iter())
                .flat_map(|footprint| footprint.$field.iter().copied())
                .chain(named)
                .filter(|&handle| {
                    store.contains(handle)
                        && !rebuilt.$field.contains_key(&handle)
                        && others.owner(|index| &index.$field, handle).is_none()
                })
                .collect::<HashSet<_>>()
                .len()
        }};
    }
    count!(Region, regions)
        + count!(Shell, shells)
        + count!(Face, faces)
        + count!(Loop, loops)
        + count!(Fin, fins)
        + count!(Edge, edges)
        + count!(Vertex, vertices)
}

/// Geometry and points, as wanted or found attached to live topology.
#[derive(Debug, Default)]
pub(crate) struct Attachments {
    /// Curves, surfaces and pcurves.
    pub(crate) geometry: HashSet<GeometryRef>,
    /// Vertex positions.
    pub(crate) points: HashSet<PointId>,
}

impl StoreIndex {
    /// Which of `wanted` live topology is directly attached to, in the
    /// current state of a transaction with the pending `mutations`. `self`
    /// is the committed index.
    ///
    /// Topology attached at transaction entry belongs to a body listed as
    /// dependent; anything attached since has been created or modified. So
    /// the cost is that of the bodies sharing the geometry and of the
    /// mutations.
    pub(crate) fn attached_among(
        &self,
        store: &Store,
        mutations: &[Mutation],
        wanted: &Attachments,
    ) -> Attachments {
        let mut bodies = OrderedSet::new();
        for &geometry in &wanted.geometry {
            let entity = match geometry {
                GeometryRef::Curve(handle) => EntityRef::Curve(handle),
                GeometryRef::Surface(handle) => EntityRef::Surface(handle),
                GeometryRef::Curve2d(handle) => EntityRef::Curve2d(handle),
            };
            self.select(entity, &mut bodies);
        }
        for &point in &wanted.points {
            self.select(EntityRef::Point(point), &mut bodies);
        }
        let mut found = Attachments::default();
        for footprint in (bodies.as_slice().iter()).filter_map(|body| self.footprints.get(body)) {
            let entities = (footprint.faces.iter().copied().map(EntityRef::Face))
                .chain(footprint.edges.iter().copied().map(EntityRef::Edge))
                .chain(footprint.fins.iter().copied().map(EntityRef::Fin))
                .chain(footprint.vertices.iter().copied().map(EntityRef::Vertex));
            entities.for_each(|entity| found.note(store, entity, wanted));
        }
        for mutation in mutations {
            found.note(store, mutation.entity, wanted);
        }
        found
    }
}

impl Attachments {
    /// [`StoreIndex::attached_among`] without an index to trust: every
    /// topology entity of the store is looked at.
    pub(crate) fn scan(store: &Store, wanted: &Attachments) -> Attachments {
        let mut found = Attachments::default();
        (store.iter::<Face>()).for_each(|(id, _)| found.note(store, EntityRef::Face(id), wanted));
        (store.iter::<Edge>()).for_each(|(id, _)| found.note(store, EntityRef::Edge(id), wanted));
        (store.iter::<Fin>()).for_each(|(id, _)| found.note(store, EntityRef::Fin(id), wanted));
        (store.iter::<Vertex>())
            .for_each(|(id, _)| found.note(store, EntityRef::Vertex(id), wanted));
        found
    }

    /// Add what `entity` is attached to, if it is live and that is wanted.
    fn note(&mut self, store: &Store, entity: EntityRef, wanted: &Attachments) {
        let geometry = match entity {
            EntityRef::Face(id) => (store.get(id).ok()).map(|f| GeometryRef::Surface(f.surface)),
            EntityRef::Edge(id) => {
                (store.get(id).ok()).and_then(|e| e.curve.map(GeometryRef::Curve))
            }
            EntityRef::Fin(id) => (store.get(id).ok())
                .and_then(|f| f.pcurve.map(|pcurve| GeometryRef::Curve2d(pcurve.curve()))),
            EntityRef::Vertex(id) => {
                if let Ok(vertex) = store.get(id)
                    && wanted.points.contains(&vertex.point)
                {
                    self.points.insert(vertex.point);
                }
                None
            }
            _ => None,
        };
        if let Some(geometry) = geometry.filter(|geometry| wanted.geometry.contains(geometry)) {
            self.geometry.insert(geometry);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::make::{acorn, block};
    use crate::tolerance::EntityTolerance;
    use crate::transaction::MutationKind;
    use kgeom::frame::Frame;
    use kgeom::vec::Point3;

    #[test]
    fn ownership_and_shared_geometry_dependencies_select_affected_roots() {
        let mut store = Store::new();
        let first = block(&mut store, &Frame::world(), [1.0; 3]).unwrap();
        let second = block(&mut store, &Frame::world(), [1.0; 3]).unwrap();
        let first_face = store.faces_of_body(first).unwrap()[0];
        let second_face = store.faces_of_body(second).unwrap()[0];
        let shared_surface = store.get(first_face).unwrap().surface;
        let first_edge = store.edges_of_body(first).unwrap()[0];
        let edge = store.get(first_edge).unwrap();
        let curve = edge.curve.unwrap();
        let point = store.get(edge.vertices[0].unwrap()).unwrap().point;
        let pcurve = store.get(edge.fins[0]).unwrap().pcurve.unwrap().curve();

        let mut share = store.transaction().unwrap();
        share.assembly().get_mut(second_face).unwrap().surface = shared_surface;
        share.commit_checked_body(second).unwrap();

        let current = store.committed_index();
        assert_eq!(current.ownership_fault_count, 0);
        let selected = |mutations: &[Mutation]| {
            let mut bodies = OrderedSet::new();
            for mutation in mutations {
                current.select(mutation.entity, &mut bodies);
            }
            bodies.into_vec()
        };
        assert_eq!(
            selected(&[Mutation {
                entity: EntityRef::Face(second_face),
                kind: MutationKind::Modified,
            }],),
            vec![second]
        );
        assert_eq!(
            selected(&[Mutation {
                entity: EntityRef::Surface(shared_surface),
                kind: MutationKind::Modified,
            }],),
            vec![first, second]
        );
        for entity in [
            EntityRef::Curve(curve),
            EntityRef::Point(point),
            EntityRef::Curve2d(pcurve),
        ] {
            assert_eq!(
                selected(&[Mutation {
                    entity,
                    kind: MutationKind::Modified,
                }],),
                vec![first]
            );
        }
    }

    #[test]
    fn multi_body_candidate_rebuilds_only_the_affected_footprint() {
        let mut store = Store::new();
        let bodies: Vec<_> = (0..64)
            .map(|index| acorn(&mut store, Point3::new(f64::from(index) * 0.01, 0.0, 0.0)).unwrap())
            .collect();
        let target = bodies[31];
        let vertex = store.vertices_of_body(target).unwrap()[0];
        let mut transaction = store.transaction().unwrap();
        transaction.assembly().get_mut(vertex).unwrap().tolerance =
            Some(EntityTolerance::operation(1.0e-8, "index-scope-test").unwrap());
        let pending = transaction.store().pending_transaction_mutations().unwrap();
        let committed = transaction.store().committed_index();
        let change = IndexChange::of_mutations(
            transaction.store(),
            committed,
            &pending,
            #[cfg(feature = "benchmark-internals")]
            &mut CandidateIndexObservation::default(),
        );
        assert_eq!(change.rebuilt_bodies(), 1);
        assert_eq!(change.affected_bodies(committed, &pending), vec![target]);
        change.debug_assert_full_rebuild_parity(committed, transaction.store());
        transaction.commit_checked(&[]).unwrap();
    }

    /// A fixed walk of creations, geometry sharing, deletions and moves of
    /// topology between bodies, half of it rolled back. The reference is an
    /// index built from scratch, a scan of the whole store, and a copy of
    /// the store taken before the transaction.
    #[test]
    fn the_index_and_its_queries_follow_every_commit_and_rollback() {
        let mut store = Store::new();
        let mut bodies: Vec<_> = (0..6)
            .map(|_| block(&mut store, &Frame::world(), [1.0; 3]).unwrap())
            .collect();
        let mut state = 5_u32;
        let mut draw = |below: usize| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            (state >> 16) as usize % below
        };
        let mut committed = 0;
        for _ in 0..60 {
            let entry = (store.clone(), bodies.clone());
            let mut transaction = store.transaction().unwrap();
            for _ in 0..=draw(3) {
                let [a, b] = [bodies[draw(bodies.len())], bodies[draw(bodies.len())]];
                let faces = |body| transaction.store().faces_of_body(body).unwrap();
                let (from, to) = (faces(a)[draw(6)], faces(b)[draw(6)]);
                match draw(4) {
                    0 => {
                        let copy = transaction.copy_body_rigid(a, Frame::world());
                        bodies.push(copy.unwrap());
                    }
                    1 if bodies.len() > 2 => {
                        transaction.delete_body(a).unwrap();
                        bodies.retain(|&body| body != a);
                    }
                    2 => {
                        let edges = transaction.store().edges_of_body(b).unwrap();
                        let vertex = transaction.store().vertices_of_body(b).unwrap()[0];
                        let other = transaction.store().vertices_of_body(a).unwrap()[0];
                        let point = transaction.store().get(other).unwrap().point;
                        let mut assembly = transaction.assembly();
                        assembly.get_mut(vertex).unwrap().point = point;
                        let curve = assembly.get(edges[0]).unwrap().curve;
                        assembly.get_mut(edges[1]).unwrap().curve = curve;
                    }
                    _ => {
                        let mut assembly = transaction.assembly();
                        let surface = assembly.get(from).unwrap().surface;
                        assembly.get_mut(to).unwrap().surface = surface;
                    }
                }
            }
            let view = transaction.store();
            let wanted = Attachments {
                geometry: view.geometry().geometry().step_by(3).collect(),
                points: (view.iter::<Point3>().step_by(3))
                    .map(|(point, _)| point)
                    .collect(),
            };
            let (found, scanned) = (
                view.attached_among(&wanted).unwrap(),
                Attachments::scan(view, &wanted),
            );
            assert_eq!(found.geometry, scanned.geometry);
            assert_eq!(found.points, scanned.points);

            // Sharing breaks the Fast check, so some commits are rejected.
            let kept = if draw(2) == 0 {
                transaction.commit_checked(&[]).is_ok()
            } else {
                transaction.rollback().unwrap();
                false
            };
            if kept {
                committed += 1;
            } else {
                bodies = entry.1;
                assert_eq!(store.committed_index(), entry.0.committed_index());
            }
            assert_eq!(store.committed_index(), &StoreIndex::build(&store));
            store.geometry().validate().unwrap();
        }
        assert!((5..55).contains(&committed), "{committed}");
    }
}
