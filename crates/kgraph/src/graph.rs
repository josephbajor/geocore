//! Geometry graph storage and deterministic dependency traversal.

use crate::descriptor::{
    Curve2dDescriptor, CurveDescriptor, GeometryDependencies, SurfaceDescriptor,
};
use crate::error::{GeometryGraphError, GeometryGraphResult};
use crate::eval::ExactSurfaceField;
use crate::intersection::{
    NurbsIntersectionTrace, PairedPlaneLineResidualCertificate,
    PairedPlaneSphereCircleResidualCertificate, PlaneSphereCircleTrace,
    TransmittedIntersectionCurveDescriptor, TransmittedNurbsIntersectionCertificate,
    TransmittedNurbsIntersectionCurveDescriptor, TransmittedNurbsIntersectionTrace,
    TransmittedOffsetNurbsTrace, TransmittedOffsetPlaneTrace,
    TransmittedPlaneIntersectionCertificate, VerifiedIntersectionCarrier,
    VerifiedIntersectionCertificate, VerifiedIntersectionCurveDescriptor,
    VerifiedNurbsIntersectionCertificate, VerifiedNurbsIntersectionCurveDescriptor,
};
use crate::skew_cylinder_branch::{
    PersistentSkewCylinderOpenSpanCertificate, VerifiedSkewCylinderOpenSpanCurveDescriptor,
};
use kcore::arena::{Arena, ArenaChange, ArenaChangeKind, Handle};
use kcore::error::Result as CoreResult;
use kcore::interval::Interval;
use kgeom::curve::Curve;
use kgeom::curve2d::Curve2d;
use kgeom::surface::Surface;
use std::collections::{HashMap, HashSet};

mod reverse;
use reverse::ReverseDependencyIndex;

const MAX_VERIFIED_OFFSET_NURBS_CHAIN_LENGTH: usize = 2;
const MAX_VERIFIED_OFFSET_NURBS_DIRECT_NURBS_CHAIN_LENGTH: usize = 4;
const MAX_VERIFIED_DUAL_OFFSET_NURBS_CHAIN_LENGTH: usize = 4;
const MAX_VERIFIED_VARYING_OFFSET_NURBS_DIRECT_PLANE_CHAIN_LENGTH: usize = 4;
const MAX_VERIFIED_VARYING_OFFSET_NURBS_OFFSET_PLANE_CHAIN_LENGTH: usize = 1;

/// Immutable 3D curve node. The descriptor is the node payload itself so
/// topology's historical geometry-enum names can remain source compatible.
pub type CurveNode = CurveDescriptor;

/// Immutable surface node.
pub type SurfaceNode = SurfaceDescriptor;

/// Immutable parameter-space curve node.
pub type Curve2dNode = Curve2dDescriptor;

/// Typed identity of a 3D curve node.
pub type CurveHandle = Handle<CurveNode>;
/// Typed identity of a surface node.
pub type SurfaceHandle = Handle<SurfaceNode>;
/// Typed identity of a parameter-space curve node.
pub type Curve2dHandle = Handle<Curve2dNode>;

/// A type-erased geometry-graph reference used only for graph relationships.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum GeometryRef {
    /// 3D curve.
    Curve(CurveHandle),
    /// Surface.
    Surface(SurfaceHandle),
    /// Parameter-space curve.
    Curve2d(Curve2dHandle),
}

/// Read-only construction counters for the isolated benchmark package.
///
/// This is not a stable kernel API. It is available only with the
/// `benchmark-internals` feature and deliberately exposes no index storage.
#[cfg(feature = "benchmark-internals")]
#[doc(hidden)]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct GraphBuildObservation {
    registered_nodes: usize,
    registered_dependency_edges: usize,
    full_order_rebuilds: usize,
}

/// Read-only counters for one complete geometry-graph validation attempt.
///
/// This is not a stable kernel API. It is available only with the
/// `benchmark-internals` feature and exposes phase work without graph storage.
#[cfg(feature = "benchmark-internals")]
#[doc(hidden)]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct GraphValidationObservation {
    validation_starts: usize,
    primary_node_starts: usize,
}

#[cfg(feature = "benchmark-internals")]
impl GraphValidationObservation {
    /// Complete graph-validation invocations started.
    pub const fn validation_starts(self) -> usize {
        self.validation_starts
    }

    /// Live nodes entering the primary descriptor/dependency validation loop.
    pub const fn primary_node_starts(self) -> usize {
        self.primary_node_starts
    }
}

#[cfg(feature = "benchmark-internals")]
impl GraphBuildObservation {
    /// Nodes registered in the reverse-dependency index.
    pub const fn registered_nodes(self) -> usize {
        self.registered_nodes
    }

    /// Dependency edges registered in the reverse-dependency index.
    pub const fn registered_dependency_edges(self) -> usize {
        self.registered_dependency_edges
    }

    /// Complete geometry orders rebuilt for deterministic dependent sorting.
    pub const fn full_order_rebuilds(self) -> usize {
        self.full_order_rebuilds
    }

    /// Difference between two cumulative observations from the same graph.
    pub const fn since(self, earlier: Self) -> Self {
        Self {
            registered_nodes: self.registered_nodes - earlier.registered_nodes,
            registered_dependency_edges: self.registered_dependency_edges
                - earlier.registered_dependency_edges,
            full_order_rebuilds: self.full_order_rebuilds - earlier.full_order_rebuilds,
        }
    }
}

/// Three typed immutable-node arenas and their dependency index.
#[derive(Default)]
pub struct GeometryGraph {
    curves: Arena<CurveNode>,
    surfaces: Arena<SurfaceNode>,
    curves_2d: Arena<Curve2dNode>,
    reverse_dependencies: ReverseDependencyIndex,
    #[cfg(feature = "benchmark-internals")]
    benchmark_observation: GraphBuildObservation,
}

impl Clone for GeometryGraph {
    fn clone(&self) -> Self {
        Self {
            curves: self.curves.clone(),
            surfaces: self.surfaces.clone(),
            curves_2d: self.curves_2d.clone(),
            reverse_dependencies: self.reverse_dependencies.snapshot(),
            #[cfg(feature = "benchmark-internals")]
            benchmark_observation: self.benchmark_observation,
        }
    }
}

/// Deterministic pending or committed graph-arena changes.
pub struct GeometryChanges {
    /// Curve changes in arena-slot order.
    pub curves: Vec<ArenaChange<CurveNode>>,
    /// Surface changes in arena-slot order.
    pub surfaces: Vec<ArenaChange<SurfaceNode>>,
    /// Parameter-space curve changes in arena-slot order.
    pub curves_2d: Vec<ArenaChange<Curve2dNode>>,
}

impl GeometryGraph {
    /// Construct an empty graph.
    pub fn new() -> Self {
        Self::default()
    }

    /// Number of live 3D curve nodes.
    pub fn curve_count(&self) -> usize {
        self.curves.len()
    }
    /// Number of live surface nodes.
    pub fn surface_count(&self) -> usize {
        self.surfaces.len()
    }
    /// Number of live parameter-space curve nodes.
    pub fn curve2d_count(&self) -> usize {
        self.curves_2d.len()
    }
    /// Total number of live geometry nodes.
    pub fn len(&self) -> usize {
        self.curve_count() + self.surface_count() + self.curve2d_count()
    }
    /// Whether the graph contains no live nodes.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Snapshot cumulative graph-construction work for benchmark verification.
    #[cfg(feature = "benchmark-internals")]
    #[doc(hidden)]
    pub const fn benchmark_observation(&self) -> GraphBuildObservation {
        self.benchmark_observation
    }

    /// Start an undo frame spanning every geometry arena and dependency index.
    pub fn begin_undo_frame(&mut self) {
        self.curves.begin_undo_frame();
        self.surfaces.begin_undo_frame();
        self.curves_2d.begin_undo_frame();
        self.reverse_dependencies.begin_undo_frame();
    }

    /// Inspect deterministic net changes without consuming the undo frame.
    pub fn pending_undo_frame_changes(&self) -> CoreResult<GeometryChanges> {
        Ok(GeometryChanges {
            curves: self.curves.pending_undo_frame_changes()?,
            surfaces: self.surfaces.pending_undo_frame_changes()?,
            curves_2d: self.curves_2d.pending_undo_frame_changes()?,
        })
    }

    /// Commit every geometry arena and dependency-index change.
    pub fn commit_undo_frame(&mut self) -> CoreResult<GeometryChanges> {
        let changes = GeometryChanges {
            curves: self.curves.commit_undo_frame()?,
            surfaces: self.surfaces.commit_undo_frame()?,
            curves_2d: self.curves_2d.commit_undo_frame()?,
        };
        self.reverse_dependencies.commit_undo_frame();
        Ok(changes)
    }

    /// Restore exact arena generations, free-list order, and dependency index.
    pub fn rollback_undo_frame(&mut self) -> CoreResult<()> {
        self.curves_2d.rollback_undo_frame()?;
        self.surfaces.rollback_undo_frame()?;
        self.curves.rollback_undo_frame()?;
        self.reverse_dependencies.rollback_undo_frame();
        Ok(())
    }

    /// Insert a validated immutable 3D curve descriptor.
    pub fn insert_curve(
        &mut self,
        descriptor: impl Into<CurveDescriptor>,
    ) -> GeometryGraphResult<CurveHandle> {
        let descriptor = descriptor.into();
        validate_curve(&descriptor)?;
        validate_curve_references(self, &descriptor)?;
        let dependencies = dependencies_of(&descriptor);
        self.validate_dependencies(&dependencies)?;
        let handle = self.curves.insert(descriptor);
        self.register(GeometryRef::Curve(handle), &dependencies);
        Ok(handle)
    }

    /// Insert a persistent finite intersection branch after binding its paired
    /// whole-range certificate to live source surfaces and pcurve nodes.
    ///
    /// Source and pcurve dependencies retain operand order. The graph rejects
    /// stale handles, non-plane exact fields, or any certificate/handle
    /// mismatch before allocating the curve node.
    pub fn insert_verified_plane_intersection_curve(
        &mut self,
        source_surfaces: [SurfaceHandle; 2],
        pcurves: [Curve2dHandle; 2],
        certificate: PairedPlaneLineResidualCertificate,
    ) -> GeometryGraphResult<CurveHandle> {
        self.insert_curve(CurveDescriptor::Intersection(Box::new(
            VerifiedIntersectionCurveDescriptor::new(
                source_surfaces,
                pcurves,
                VerifiedIntersectionCertificate::PlaneLine(certificate),
            ),
        )))
    }

    /// Insert a persistent finite common-axis plane/sphere circle after
    /// binding its whole-range paired proof to live sources and pcurves. The
    /// certificate retains aligned or anti-aligned plane-chart orientation.
    pub fn insert_verified_plane_sphere_intersection_curve(
        &mut self,
        source_surfaces: [SurfaceHandle; 2],
        pcurves: [Curve2dHandle; 2],
        certificate: PairedPlaneSphereCircleResidualCertificate,
    ) -> GeometryGraphResult<CurveHandle> {
        self.insert_curve(CurveDescriptor::Intersection(Box::new(
            VerifiedIntersectionCurveDescriptor::new(
                source_surfaces,
                pcurves,
                VerifiedIntersectionCertificate::PlaneSphereCircle(certificate),
            ),
        )))
    }

    /// Insert one persistent normalized skew-cylinder open span after binding
    /// its sealed composite proof to exact ordered live Cylinder sources and
    /// exact ordered persistent pcurve nodes.
    pub fn insert_verified_skew_cylinder_open_span_curve(
        &mut self,
        source_surfaces: [SurfaceHandle; 2],
        pcurves: [Curve2dHandle; 2],
        certificate: PersistentSkewCylinderOpenSpanCertificate,
    ) -> GeometryGraphResult<CurveHandle> {
        self.insert_curve(CurveDescriptor::PersistentSkewCylinderOpenSpan(Box::new(
            VerifiedSkewCylinderOpenSpanCurveDescriptor::new(source_surfaces, pcurves, certificate),
        )))
    }

    /// Insert an operation-generated degree-1 analytic/NURBS branch after
    /// binding its whole-range proof to live sources and pcurves.
    pub fn insert_verified_nurbs_intersection_curve(
        &mut self,
        source_surfaces: [SurfaceHandle; 2],
        pcurves: [Curve2dHandle; 2],
        certificate: VerifiedNurbsIntersectionCertificate,
    ) -> GeometryGraphResult<CurveHandle> {
        self.insert_curve(CurveDescriptor::VerifiedNurbsIntersection(Box::new(
            VerifiedNurbsIntersectionCurveDescriptor::new(source_surfaces, pcurves, certificate),
        )))
    }

    /// Insert a certified transmitted piecewise-linear exact-plane-field
    /// intersection after binding its owned carrier and pcurves to the actual
    /// live graph sources in operand order. A source may be a direct plane or
    /// a finite offset chain whose effective field is the certified plane.
    pub fn insert_verified_transmitted_plane_intersection_curve(
        &mut self,
        source_surfaces: [SurfaceHandle; 2],
        pcurves: [Curve2dHandle; 2],
        certificate: TransmittedPlaneIntersectionCertificate,
    ) -> GeometryGraphResult<CurveHandle> {
        self.insert_curve(CurveDescriptor::TransmittedIntersection(Box::new(
            TransmittedIntersectionCurveDescriptor::new(source_surfaces, pcurves, certificate),
        )))
    }

    /// Insert a certified transmitted chart containing one or two original
    /// NURBS traces after binding its owned carrier and pcurves to the actual
    /// ordered live graph sources. An optional plane trace may be direct or a
    /// finite offset chain.
    pub fn insert_verified_transmitted_nurbs_intersection_curve(
        &mut self,
        source_surfaces: [SurfaceHandle; 2],
        pcurves: [Curve2dHandle; 2],
        certificate: TransmittedNurbsIntersectionCertificate,
    ) -> GeometryGraphResult<CurveHandle> {
        self.insert_curve(CurveDescriptor::TransmittedNurbsIntersection(Box::new(
            TransmittedNurbsIntersectionCurveDescriptor::new(source_surfaces, pcurves, certificate),
        )))
    }

    /// Compatibility insertion name for the original mixed Plane/NURBS arm.
    pub fn insert_verified_transmitted_plane_nurbs_intersection_curve(
        &mut self,
        source_surfaces: [SurfaceHandle; 2],
        pcurves: [Curve2dHandle; 2],
        certificate: TransmittedNurbsIntersectionCertificate,
    ) -> GeometryGraphResult<CurveHandle> {
        self.insert_verified_transmitted_nurbs_intersection_curve(
            source_surfaces,
            pcurves,
            certificate,
        )
    }

    /// Insert a validated immutable surface descriptor.
    pub fn insert_surface(
        &mut self,
        descriptor: impl Into<SurfaceDescriptor>,
    ) -> GeometryGraphResult<SurfaceHandle> {
        let descriptor = descriptor.into();
        validate_surface(&descriptor)?;
        let dependencies = dependencies_of(&descriptor);
        self.validate_dependencies(&dependencies)?;
        let handle = self.surfaces.insert(descriptor);
        self.register(GeometryRef::Surface(handle), &dependencies);
        Ok(handle)
    }

    /// Insert a validated immutable parameter-space curve descriptor.
    pub fn insert_curve2d(
        &mut self,
        descriptor: impl Into<Curve2dDescriptor>,
    ) -> GeometryGraphResult<Curve2dHandle> {
        let descriptor = descriptor.into();
        validate_curve2d(&descriptor)?;
        let dependencies = dependencies_of(&descriptor);
        self.validate_dependencies(&dependencies)?;
        let handle = self.curves_2d.insert(descriptor);
        self.register(GeometryRef::Curve2d(handle), &dependencies);
        Ok(handle)
    }

    /// Borrow a live curve node.
    pub fn curve(&self, handle: CurveHandle) -> Option<&CurveNode> {
        self.curves.get(handle)
    }
    /// Atomically replace a curve descriptor while retaining its identity.
    pub fn replace_curve(
        &mut self,
        handle: CurveHandle,
        descriptor: impl Into<CurveDescriptor>,
    ) -> GeometryGraphResult<CurveNode> {
        let descriptor = descriptor.into();
        validate_curve(&descriptor)?;
        validate_curve_references(self, &descriptor)?;
        self.replace_curve_node(handle, descriptor)
    }
    /// Borrow a live surface node.
    pub fn surface(&self, handle: SurfaceHandle) -> Option<&SurfaceNode> {
        self.surfaces.get(handle)
    }
    /// Atomically replace a surface descriptor while retaining its identity.
    pub fn replace_surface(
        &mut self,
        handle: SurfaceHandle,
        descriptor: impl Into<SurfaceDescriptor>,
    ) -> GeometryGraphResult<SurfaceNode> {
        let descriptor = descriptor.into();
        validate_surface(&descriptor)?;
        self.reject_verified_intersection_source_replacement(GeometryRef::Surface(handle))?;
        self.replace_surface_node(handle, descriptor)
    }
    /// Borrow a live parameter-space curve node.
    pub fn curve2d(&self, handle: Curve2dHandle) -> Option<&Curve2dNode> {
        self.curves_2d.get(handle)
    }
    /// Atomically replace a pcurve descriptor while retaining its identity.
    pub fn replace_curve2d(
        &mut self,
        handle: Curve2dHandle,
        descriptor: impl Into<Curve2dDescriptor>,
    ) -> GeometryGraphResult<Curve2dNode> {
        let descriptor = descriptor.into();
        validate_curve2d(&descriptor)?;
        self.reject_verified_intersection_source_replacement(GeometryRef::Curve2d(handle))?;
        self.replace_curve2d_node(handle, descriptor)
    }

    /// Iterate curves in deterministic arena-slot order.
    pub fn curves(&self) -> impl Iterator<Item = (CurveHandle, &CurveNode)> {
        self.curves.iter()
    }
    /// Iterate surfaces in deterministic arena-slot order.
    pub fn surfaces(&self) -> impl Iterator<Item = (SurfaceHandle, &SurfaceNode)> {
        self.surfaces.iter()
    }
    /// Iterate 2D curves in deterministic arena-slot order.
    pub fn curves_2d(&self) -> impl Iterator<Item = (Curve2dHandle, &Curve2dNode)> {
        self.curves_2d.iter()
    }

    /// Iterate all nodes in stable curve/surface/2D-curve, then arena-slot, order.
    pub fn geometry(&self) -> impl Iterator<Item = GeometryRef> + '_ {
        self.curves()
            .map(|(h, _)| GeometryRef::Curve(h))
            .chain(self.surfaces().map(|(h, _)| GeometryRef::Surface(h)))
            .chain(self.curves_2d().map(|(h, _)| GeometryRef::Curve2d(h)))
    }

    /// Whether a type-erased reference is live.
    pub fn contains(&self, geometry: GeometryRef) -> bool {
        match geometry {
            GeometryRef::Curve(handle) => self.curves.contains(handle),
            GeometryRef::Surface(handle) => self.surfaces.contains(handle),
            GeometryRef::Curve2d(handle) => self.curves_2d.contains(handle),
        }
    }

    /// Direct dependencies in stable descriptor-field order.
    pub fn direct_dependencies(
        &self,
        geometry: GeometryRef,
    ) -> GeometryGraphResult<Vec<GeometryRef>> {
        let mut out = Vec::new();
        match geometry {
            GeometryRef::Curve(handle) => self
                .curve(handle)
                .ok_or(stale(geometry))?
                .visit_dependencies(&mut |r| out.push(r)),
            GeometryRef::Surface(handle) => self
                .surface(handle)
                .ok_or(stale(geometry))?
                .visit_dependencies(&mut |r| out.push(r)),
            GeometryRef::Curve2d(handle) => self
                .curve2d(handle)
                .ok_or(stale(geometry))?
                .visit_dependencies(&mut |r| out.push(r)),
        }
        Ok(out)
    }

    /// Dependency-first transitive closure, including `root`, with duplicates removed.
    pub fn dependency_closure(&self, root: GeometryRef) -> GeometryGraphResult<Vec<GeometryRef>> {
        let mut complete = Vec::new();
        let mut complete_membership = HashSet::new();
        let mut active = Vec::new();
        let mut active_positions = HashMap::new();
        self.visit_dependency_first(
            root,
            &mut active,
            &mut active_positions,
            &mut complete,
            &mut complete_membership,
        )?;
        Ok(complete)
    }

    /// Direct graph dependents in deterministic insertion/slot order.
    pub fn dependents(&self, geometry: GeometryRef) -> GeometryGraphResult<Vec<GeometryRef>> {
        if !self.contains(geometry) {
            return Err(stale(geometry));
        }
        Ok(self.reverse_dependencies.dependents(geometry).to_vec())
    }

    /// Whether `from` transitively reaches `target` through dependencies.
    pub fn reaches(&self, from: GeometryRef, target: GeometryRef) -> GeometryGraphResult<bool> {
        Ok(self.dependency_path(from, target)?.is_some())
    }

    /// First deterministic direct-dependency path from `from` to `target`.
    /// Both endpoints are included when a path exists.
    pub fn dependency_path(
        &self,
        from: GeometryRef,
        target: GeometryRef,
    ) -> GeometryGraphResult<Option<Vec<GeometryRef>>> {
        if !self.contains(from) {
            return Err(stale(from));
        }
        if !self.contains(target) {
            return Err(stale(target));
        }
        let mut active = Vec::new();
        let mut active_positions = HashMap::new();
        let mut complete = HashSet::new();
        if self.find_dependency_path(
            from,
            target,
            &mut active,
            &mut active_positions,
            &mut complete,
        )? {
            Ok(Some(active))
        } else {
            Ok(None)
        }
    }

    /// Remove an unreferenced curve and invalidate its handle.
    pub fn remove_curve(&mut self, handle: CurveHandle) -> GeometryGraphResult<CurveNode> {
        self.remove(GeometryRef::Curve(handle))?;
        self.curves
            .remove(handle)
            .ok_or(stale(GeometryRef::Curve(handle)))
    }

    /// Remove an unreferenced surface and invalidate its handle.
    pub fn remove_surface(&mut self, handle: SurfaceHandle) -> GeometryGraphResult<SurfaceNode> {
        self.remove(GeometryRef::Surface(handle))?;
        self.surfaces
            .remove(handle)
            .ok_or(stale(GeometryRef::Surface(handle)))
    }

    /// Remove an unreferenced 2D curve and invalidate its handle.
    pub fn remove_curve2d(&mut self, handle: Curve2dHandle) -> GeometryGraphResult<Curve2dNode> {
        self.remove(GeometryRef::Curve2d(handle))?;
        self.curves_2d
            .remove(handle)
            .ok_or(stale(GeometryRef::Curve2d(handle)))
    }

    /// Check descriptor invariants, dependency liveness/cycles, and reverse-index agreement.
    pub fn validate(&self) -> GeometryGraphResult<()> {
        self.validate_with_primary_node_observer(&mut || {})
    }

    /// Validate while returning exact phase starts for benchmark ratchets.
    #[cfg(feature = "benchmark-internals")]
    #[doc(hidden)]
    pub fn validate_with_observation(
        &self,
    ) -> (GeometryGraphResult<()>, GraphValidationObservation) {
        let mut observation = GraphValidationObservation {
            validation_starts: 1,
            primary_node_starts: 0,
        };
        let result = self.validate_with_primary_node_observer(&mut || {
            observation.primary_node_starts += 1;
        });
        (result, observation)
    }

    /// Check what the innermost undo frame changed, for a graph that was
    /// valid when the frame opened.
    ///
    /// Every node created or replaced in the frame, and every node that
    /// depends on a replaced one, gets the checks of [`Self::validate`];
    /// every removed node must have left the reverse index. A node outside
    /// that set has the descriptor, the dependencies and the dependents it
    /// had at frame entry, so the verdict is that of a complete validation,
    /// at a cost in proportion to the changes. Without an open frame the
    /// whole graph is checked.
    pub fn validate_changes(&self) -> GeometryGraphResult<()> {
        self.validate_changes_with_primary_node_observer(&mut || {})
    }

    /// [`Self::validate_changes`] with phase starts for benchmark ratchets.
    #[cfg(feature = "benchmark-internals")]
    #[doc(hidden)]
    pub fn validate_changes_with_observation(
        &self,
    ) -> (GeometryGraphResult<()>, GraphValidationObservation) {
        let mut observation = GraphValidationObservation {
            validation_starts: 1,
            primary_node_starts: 0,
        };
        let result = self.validate_changes_with_primary_node_observer(&mut || {
            observation.primary_node_starts += 1;
        });
        (result, observation)
    }

    fn validate_changes_with_primary_node_observer(
        &self,
        observe_primary_node_start: &mut impl FnMut(),
    ) -> GeometryGraphResult<()> {
        let Ok(changes) = self.pending_undo_frame_changes() else {
            return self.validate_with_primary_node_observer(observe_primary_node_start);
        };
        let mut nodes = Vec::new();
        let mut seen = HashSet::new();
        let mut replaced = Vec::new();
        let changes = (changes.curves.iter())
            .map(|change| (GeometryRef::Curve(change.handle()), change.kind()))
            .chain(
                (changes.surfaces.iter())
                    .map(|change| (GeometryRef::Surface(change.handle()), change.kind())),
            )
            .chain(
                (changes.curves_2d.iter())
                    .map(|change| (GeometryRef::Curve2d(change.handle()), change.kind())),
            );
        for (geometry, kind) in changes {
            match kind {
                ArenaChangeKind::Created => {}
                ArenaChangeKind::Modified => replaced.push(geometry),
                ArenaChangeKind::Deleted => {
                    if self.reverse_dependencies.key_count(geometry) != 0 {
                        return Err(GeometryGraphError::ReverseDependencyMismatch { geometry });
                    }
                    continue;
                }
            }
            if seen.insert(geometry) {
                nodes.push(geometry);
            }
        }
        while let Some(geometry) = replaced.pop() {
            for &dependent in self.reverse_dependencies.dependents(geometry) {
                if seen.insert(dependent) {
                    nodes.push(dependent);
                    replaced.push(dependent);
                }
            }
        }
        for &geometry in &nodes {
            observe_primary_node_start();
            self.validate_node(geometry)?;
        }
        for &geometry in &nodes {
            self.validate_dependents(geometry)?;
        }
        // Edges a replaced or removed node gave up are gone from the index.
        for (dependency, dependent) in self.reverse_dependencies.changed_edges() {
            let depends = self.contains(dependent)
                && self.direct_dependencies(dependent)?.contains(&dependency);
            if depends != self.reverse_dependencies.has_edge(dependency, dependent) {
                return Err(GeometryGraphError::ReverseDependencyMismatch {
                    geometry: dependency,
                });
            }
        }
        for geometry in nodes {
            if let GeometryRef::Curve(handle) = geometry
                && let Some(descriptor) = self.curve(handle)
            {
                validate_curve_references(self, descriptor)?;
            }
        }
        Ok(())
    }

    fn validate_with_primary_node_observer(
        &self,
        observe_primary_node_start: &mut impl FnMut(),
    ) -> GeometryGraphResult<()> {
        if let Some(geometry) = self.reverse_dependencies.structure_mismatch() {
            return Err(GeometryGraphError::ReverseDependencyMismatch { geometry });
        }
        for geometry in self.geometry() {
            observe_primary_node_start();
            self.validate_node(geometry)?;
        }
        for (geometry, _) in self.reverse_dependencies.iter() {
            if !self.contains(geometry) {
                return Err(GeometryGraphError::ReverseDependencyMismatch { geometry });
            }
        }
        for geometry in self.geometry() {
            self.validate_dependents(geometry)?;
        }
        for (_, descriptor) in self.curves() {
            validate_curve_references(self, descriptor)?;
        }
        Ok(())
    }

    /// Descriptor, dependencies and reverse edges of one node.
    fn validate_node(&self, geometry: GeometryRef) -> GeometryGraphResult<()> {
        if self.reverse_dependencies.key_count(geometry) != 1 {
            return Err(GeometryGraphError::ReverseDependencyMismatch { geometry });
        }
        match geometry {
            GeometryRef::Curve(h) => validate_curve(self.curve(h).ok_or(stale(geometry))?)?,
            GeometryRef::Surface(h) => validate_surface(self.surface(h).ok_or(stale(geometry))?)?,
            GeometryRef::Curve2d(h) => validate_curve2d(self.curve2d(h).ok_or(stale(geometry))?)?,
        }
        let dependencies = self.direct_dependencies(geometry)?;
        self.validate_dependencies(&dependencies)?;
        let _ = self.dependency_closure(geometry)?;
        for dependency in dependencies {
            if !self
                .reverse_dependencies
                .dependents(dependency)
                .contains(&geometry)
            {
                return Err(GeometryGraphError::ReverseDependencyMismatch {
                    geometry: dependency,
                });
            }
        }
        Ok(())
    }

    /// Every node listed as depending on `geometry` does.
    fn validate_dependents(&self, geometry: GeometryRef) -> GeometryGraphResult<()> {
        for dependent in self.reverse_dependencies.dependents(geometry) {
            if !self.direct_dependencies(*dependent)?.contains(&geometry) {
                return Err(GeometryGraphError::ReverseDependencyMismatch { geometry });
            }
        }
        Ok(())
    }

    fn register(&mut self, geometry: GeometryRef, dependencies: &[GeometryRef]) {
        self.reverse_dependencies.register(geometry);
        #[cfg(feature = "benchmark-internals")]
        {
            self.benchmark_observation.registered_nodes += 1;
        }
        for dependency in dependencies {
            self.reverse_dependencies.add(*dependency, geometry);
            #[cfg(feature = "benchmark-internals")]
            {
                self.benchmark_observation.registered_dependency_edges += 1;
            }
        }
    }

    fn reject_verified_intersection_source_replacement(
        &self,
        geometry: GeometryRef,
    ) -> GeometryGraphResult<()> {
        if !self.contains(geometry) {
            return Err(stale(geometry));
        }
        let dependents = self
            .reverse_dependencies
            .dependents(geometry)
            .iter()
            .copied()
            .filter(|dependent| {
                self.reaches_verified_intersection_dependent(*dependent, &mut HashSet::new())
            })
            .collect::<Vec<_>>();
        if dependents.is_empty() {
            Ok(())
        } else {
            Err(GeometryGraphError::HasDependents {
                geometry,
                dependents,
            })
        }
    }

    fn reaches_verified_intersection_dependent(
        &self,
        geometry: GeometryRef,
        visited: &mut HashSet<GeometryRef>,
    ) -> bool {
        if !visited.insert(geometry) {
            return false;
        }
        if let GeometryRef::Curve(handle) = geometry
            && self
                .curve(handle)
                .is_some_and(CurveDescriptor::is_verified_intersection)
        {
            return true;
        }
        self.reverse_dependencies
            .dependents(geometry)
            .iter()
            .copied()
            .any(|dependent| self.reaches_verified_intersection_dependent(dependent, visited))
    }

    fn prepare_replacement(
        &mut self,
        geometry: GeometryRef,
        new_dependencies: &[GeometryRef],
    ) -> GeometryGraphResult<()> {
        if !self.contains(geometry) {
            return Err(stale(geometry));
        }
        self.validate_dependencies(new_dependencies)?;
        for &dependency in new_dependencies {
            if let Some(path) = self.dependency_path(dependency, geometry)? {
                let mut cycle = vec![geometry];
                cycle.extend(path);
                return Err(GeometryGraphError::DependencyCycle { path: cycle });
            }
        }
        let old_dependencies = self.direct_dependencies(geometry)?;
        for &dependency in &old_dependencies {
            if !new_dependencies.contains(&dependency) {
                self.reverse_dependencies
                    .remove_dependent(dependency, geometry);
            }
        }
        for &dependency in new_dependencies {
            if !old_dependencies.contains(&dependency) {
                self.reverse_dependencies.add(dependency, geometry);
            }
        }
        Ok(())
    }

    fn replace_curve_node(
        &mut self,
        handle: CurveHandle,
        descriptor: CurveDescriptor,
    ) -> GeometryGraphResult<CurveNode> {
        let geometry = GeometryRef::Curve(handle);
        let previous = self.curve(handle).ok_or(stale(geometry))?.clone();
        let dependencies = dependencies_of(&descriptor);
        self.prepare_replacement(geometry, &dependencies)?;
        *self
            .curves
            .get_mut(handle)
            .expect("replacement handle is live") = descriptor;
        Ok(previous)
    }

    fn replace_surface_node(
        &mut self,
        handle: SurfaceHandle,
        descriptor: SurfaceDescriptor,
    ) -> GeometryGraphResult<SurfaceNode> {
        let geometry = GeometryRef::Surface(handle);
        let previous = self.surface(handle).ok_or(stale(geometry))?.clone();
        let dependencies = dependencies_of(&descriptor);
        self.prepare_replacement(geometry, &dependencies)?;
        *self
            .surfaces
            .get_mut(handle)
            .expect("replacement handle is live") = descriptor;
        Ok(previous)
    }

    fn replace_curve2d_node(
        &mut self,
        handle: Curve2dHandle,
        descriptor: Curve2dDescriptor,
    ) -> GeometryGraphResult<Curve2dNode> {
        let geometry = GeometryRef::Curve2d(handle);
        let previous = self.curve2d(handle).ok_or(stale(geometry))?.clone();
        let dependencies = dependencies_of(&descriptor);
        self.prepare_replacement(geometry, &dependencies)?;
        *self
            .curves_2d
            .get_mut(handle)
            .expect("replacement handle is live") = descriptor;
        Ok(previous)
    }

    fn validate_dependencies(&self, dependencies: &[GeometryRef]) -> GeometryGraphResult<()> {
        for &dependency in dependencies {
            if !self.contains(dependency) {
                return Err(stale(dependency));
            }
        }
        Ok(())
    }

    fn find_dependency_path(
        &self,
        geometry: GeometryRef,
        target: GeometryRef,
        active: &mut Vec<GeometryRef>,
        active_positions: &mut HashMap<GeometryRef, usize>,
        complete: &mut HashSet<GeometryRef>,
    ) -> GeometryGraphResult<bool> {
        if complete.contains(&geometry) {
            return Ok(false);
        }
        if let Some(&start) = active_positions.get(&geometry) {
            let mut path = active[start..].to_vec();
            path.push(geometry);
            return Err(GeometryGraphError::DependencyCycle { path });
        }
        active_positions.insert(geometry, active.len());
        active.push(geometry);
        if geometry == target {
            return Ok(true);
        }
        for dependency in self.direct_dependencies(geometry)? {
            if self.find_dependency_path(dependency, target, active, active_positions, complete)? {
                return Ok(true);
            }
        }
        let popped = active.pop();
        debug_assert_eq!(popped, Some(geometry));
        let removed = active_positions.remove(&geometry);
        debug_assert!(removed.is_some());
        complete.insert(geometry);
        Ok(false)
    }

    fn visit_dependency_first(
        &self,
        geometry: GeometryRef,
        active: &mut Vec<GeometryRef>,
        active_positions: &mut HashMap<GeometryRef, usize>,
        complete: &mut Vec<GeometryRef>,
        complete_membership: &mut HashSet<GeometryRef>,
    ) -> GeometryGraphResult<()> {
        if complete_membership.contains(&geometry) {
            return Ok(());
        }
        if let Some(&start) = active_positions.get(&geometry) {
            let mut path = active[start..].to_vec();
            path.push(geometry);
            return Err(GeometryGraphError::DependencyCycle { path });
        }
        active_positions.insert(geometry, active.len());
        active.push(geometry);
        for dependency in self.direct_dependencies(geometry)? {
            self.visit_dependency_first(
                dependency,
                active,
                active_positions,
                complete,
                complete_membership,
            )?;
        }
        let popped = active.pop();
        debug_assert_eq!(popped, Some(geometry));
        let removed = active_positions.remove(&geometry);
        debug_assert!(removed.is_some());
        complete_membership.insert(geometry);
        complete.push(geometry);
        Ok(())
    }

    fn remove(&mut self, geometry: GeometryRef) -> GeometryGraphResult<()> {
        if !self.contains(geometry) {
            return Err(stale(geometry));
        }
        let dependents = self.dependents(geometry)?;
        if !dependents.is_empty() {
            return Err(GeometryGraphError::HasDependents {
                geometry,
                dependents,
            });
        }
        for dependency in self.direct_dependencies(geometry)? {
            self.reverse_dependencies
                .remove_dependent(dependency, geometry);
        }
        self.reverse_dependencies.unregister(geometry);
        Ok(())
    }
}

fn stale(geometry: GeometryRef) -> GeometryGraphError {
    GeometryGraphError::StaleGeometryHandle { geometry }
}

fn dependencies_of(descriptor: &impl GeometryDependencies) -> Vec<GeometryRef> {
    let mut out = Vec::new();
    descriptor.visit_dependencies(&mut |geometry| out.push(geometry));
    out
}

fn finite2(v: kgeom::vec::Vec2) -> bool {
    v.x.is_finite() && v.y.is_finite()
}
fn finite3(v: kgeom::vec::Vec3) -> bool {
    v.x.is_finite() && v.y.is_finite() && v.z.is_finite()
}

fn finite_frame(frame: &kgeom::frame::Frame) -> bool {
    finite3(frame.origin()) && finite3(frame.x()) && finite3(frame.y()) && finite3(frame.z())
}

fn validate_curve_references(
    graph: &GeometryGraph,
    descriptor: &CurveDescriptor,
) -> GeometryGraphResult<()> {
    if let Some(intersection) = descriptor.as_intersection().copied() {
        match intersection.certificate() {
            VerifiedIntersectionCertificate::PlaneLine(certificate) => {
                for (source, certified) in intersection
                    .source_surfaces()
                    .into_iter()
                    .zip(certificate.surfaces())
                {
                    let Some(ExactSurfaceField::Plane(actual)) =
                        exact_surface_field(graph, source)?
                    else {
                        return Err(invalid_intersection_descriptor(
                            "verified line source is not an exact plane field",
                        ));
                    };
                    if actual != certified {
                        return Err(invalid_intersection_descriptor(
                            "verified line source does not match its certificate",
                        ));
                    }
                }
                for (pcurve, certified) in intersection
                    .pcurves()
                    .into_iter()
                    .zip(certificate.pcurves())
                {
                    let geometry = GeometryRef::Curve2d(pcurve);
                    let actual = graph.curve2d(pcurve).ok_or_else(|| stale(geometry))?;
                    if actual.as_line().copied() != Some(certified) {
                        return Err(invalid_intersection_descriptor(
                            "verified line pcurve does not match its certificate",
                        ));
                    }
                }
            }
            VerifiedIntersectionCertificate::PlaneSphereCircle(certificate) => {
                for ((source, pcurve), trace) in intersection
                    .source_surfaces()
                    .into_iter()
                    .zip(intersection.pcurves())
                    .zip(certificate.traces())
                {
                    let field = exact_surface_field(graph, source)?;
                    let geometry = GeometryRef::Curve2d(pcurve);
                    let actual_pcurve = graph.curve2d(pcurve).ok_or_else(|| stale(geometry))?;
                    let matches = match trace {
                        PlaneSphereCircleTrace::Plane(trace) => {
                            field == Some(ExactSurfaceField::Plane(trace.surface()))
                                && actual_pcurve.as_circle().copied() == Some(trace.pcurve())
                        }
                        PlaneSphereCircleTrace::Sphere(trace) => {
                            field == Some(ExactSurfaceField::Sphere(trace.surface()))
                                && actual_pcurve.as_line().copied() == Some(trace.pcurve())
                        }
                        PlaneSphereCircleTrace::SphereOblique(trace) => {
                            field == Some(ExactSurfaceField::Sphere(trace.surface()))
                                && actual_pcurve.as_spherical_circle().copied()
                                    == Some(trace.pcurve())
                        }
                    };
                    if !matches {
                        return Err(invalid_intersection_descriptor(
                            "verified circle source or pcurve does not match its ordered trace",
                        ));
                    }
                }
            }
        }
    }
    if let Some(intersection) = descriptor.as_persistent_skew_cylinder_open_span() {
        validate_persistent_skew_cylinder_open_span_references(graph, intersection)?;
    }
    if let Some(intersection) = descriptor.as_verified_nurbs_intersection() {
        let certificate = intersection.certificate();
        let max_offset_nurbs_chain_length = match certificate.traces() {
            [
                NurbsIntersectionTrace::OffsetNurbs(_),
                NurbsIntersectionTrace::Nurbs(_),
            ]
            | [
                NurbsIntersectionTrace::Nurbs(_),
                NurbsIntersectionTrace::OffsetNurbs(_),
            ] => MAX_VERIFIED_OFFSET_NURBS_DIRECT_NURBS_CHAIN_LENGTH,
            [
                NurbsIntersectionTrace::OffsetNurbs(_),
                NurbsIntersectionTrace::OffsetNurbs(_),
            ] => MAX_VERIFIED_DUAL_OFFSET_NURBS_CHAIN_LENGTH,
            [
                NurbsIntersectionTrace::OffsetNurbs(_),
                NurbsIntersectionTrace::Plane(_),
            ]
            | [
                NurbsIntersectionTrace::Plane(_),
                NurbsIntersectionTrace::OffsetNurbs(_),
            ] => MAX_VERIFIED_VARYING_OFFSET_NURBS_DIRECT_PLANE_CHAIN_LENGTH,
            [
                NurbsIntersectionTrace::OffsetNurbs(_),
                NurbsIntersectionTrace::OffsetPlane(_),
            ]
            | [
                NurbsIntersectionTrace::OffsetPlane(_),
                NurbsIntersectionTrace::OffsetNurbs(_),
            ] => MAX_VERIFIED_VARYING_OFFSET_NURBS_OFFSET_PLANE_CHAIN_LENGTH,
            _ => MAX_VERIFIED_OFFSET_NURBS_CHAIN_LENGTH,
        };
        let binds_exact_offset_nurbs_chain = matches!(
            certificate.traces(),
            [
                NurbsIntersectionTrace::OffsetNurbs(_),
                NurbsIntersectionTrace::Plane(_) | NurbsIntersectionTrace::OffsetPlane(_),
            ] | [
                NurbsIntersectionTrace::Plane(_) | NurbsIntersectionTrace::OffsetPlane(_),
                NurbsIntersectionTrace::OffsetNurbs(_),
            ]
        );
        for (source, certified) in intersection
            .source_surfaces()
            .into_iter()
            .zip(certificate.traces())
        {
            let geometry = GeometryRef::Surface(source);
            let actual = graph.surface(source).ok_or_else(|| stale(geometry))?;
            let matches = match certified {
                NurbsIntersectionTrace::Plane(certified) => {
                    exact_surface_field(graph, source)?
                        == Some(ExactSurfaceField::Plane(*certified))
                }
                NurbsIntersectionTrace::Sphere(certified) => {
                    exact_surface_field(graph, source)?
                        == Some(ExactSurfaceField::Sphere(*certified))
                }
                NurbsIntersectionTrace::Nurbs(certified) => actual.as_nurbs() == Some(certified),
                NurbsIntersectionTrace::OffsetNurbs(certified) => {
                    if actual.as_offset().is_none() {
                        return Err(invalid_intersection_descriptor(
                            "verified offset-NURBS source is not an offset descriptor",
                        ));
                    }
                    verified_offset_nurbs_trace_matches(
                        graph,
                        source,
                        certified,
                        max_offset_nurbs_chain_length,
                        binds_exact_offset_nurbs_chain,
                    )?
                }
                NurbsIntersectionTrace::OffsetPlane(certified) => {
                    verified_offset_plane_trace_matches(graph, source, *certified)?
                }
            };
            if !matches {
                return Err(invalid_intersection_descriptor(
                    "verified NURBS-branch source does not match its ordered exact trace",
                ));
            }
        }
        for (pcurve, certified) in intersection
            .pcurves()
            .into_iter()
            .zip(certificate.pcurves())
        {
            let geometry = GeometryRef::Curve2d(pcurve);
            let actual = graph.curve2d(pcurve).ok_or_else(|| stale(geometry))?;
            if actual.as_nurbs() != Some(certified) {
                return Err(invalid_intersection_descriptor(
                    "verified NURBS-branch pcurve does not match its certificate",
                ));
            }
        }
    }
    if let Some(intersection) = descriptor.as_transmitted_intersection() {
        let certificate = intersection.certificate();
        for (source, certified) in intersection
            .source_surfaces()
            .into_iter()
            .zip(certificate.surfaces())
        {
            let Some(ExactSurfaceField::Plane(actual)) = exact_surface_field(graph, source)? else {
                return Err(invalid_intersection_descriptor(
                    "transmitted intersection source is not its certified exact plane field",
                ));
            };
            if actual != certified {
                return Err(invalid_intersection_descriptor(
                    "transmitted intersection exact plane field does not match its certificate",
                ));
            }
        }
        for (pcurve, certified) in intersection
            .pcurves()
            .into_iter()
            .zip(certificate.pcurves())
        {
            let geometry = GeometryRef::Curve2d(pcurve);
            let actual = graph.curve2d(pcurve).ok_or_else(|| stale(geometry))?;
            if actual.as_nurbs() != Some(certified) {
                return Err(invalid_intersection_descriptor(
                    "transmitted intersection pcurve does not match its certificate",
                ));
            }
        }
    }
    if let Some(intersection) = descriptor.as_transmitted_nurbs_intersection() {
        let certificate = intersection.certificate();
        let binds_exact_dual_offset_chain = matches!(
            certificate.traces(),
            [
                TransmittedNurbsIntersectionTrace::OffsetNurbs(_),
                TransmittedNurbsIntersectionTrace::OffsetNurbs(_)
            ]
        );
        for (source, certified) in intersection
            .source_surfaces()
            .into_iter()
            .zip(certificate.traces())
        {
            let geometry = GeometryRef::Surface(source);
            let matches = match certified {
                TransmittedNurbsIntersectionTrace::Plane(certified) => {
                    exact_surface_field(graph, source)?
                        == Some(ExactSurfaceField::Plane(*certified))
                }
                TransmittedNurbsIntersectionTrace::Sphere(_) => false,
                TransmittedNurbsIntersectionTrace::Nurbs(certified) => {
                    graph
                        .surface(source)
                        .ok_or_else(|| stale(geometry))?
                        .as_nurbs()
                        == Some(certified)
                }
                TransmittedNurbsIntersectionTrace::OffsetNurbs(certified) => {
                    let Some(offset) = graph
                        .surface(source)
                        .ok_or_else(|| stale(geometry))?
                        .as_offset()
                        .copied()
                    else {
                        return Err(invalid_intersection_descriptor(
                            "transmitted offset-NURBS source is not an offset descriptor",
                        ));
                    };
                    if binds_exact_dual_offset_chain {
                        transmitted_offset_nurbs_trace_matches(graph, source, certified)?
                    } else {
                        offset.signed_distance() == certified.signed_distance()
                            && graph
                                .surface(offset.basis())
                                .ok_or_else(|| stale(GeometryRef::Surface(offset.basis())))?
                                .as_nurbs()
                                == Some(certified.basis())
                    }
                }
                TransmittedNurbsIntersectionTrace::OffsetPlane(_) => false,
            };
            if !matches {
                return Err(invalid_intersection_descriptor(
                    "transmitted NURBS-chart source does not match its ordered certificate trace",
                ));
            }
        }
        for (pcurve, certified) in intersection
            .pcurves()
            .into_iter()
            .zip(certificate.pcurves())
        {
            let geometry = GeometryRef::Curve2d(pcurve);
            let actual = graph.curve2d(pcurve).ok_or_else(|| stale(geometry))?;
            if actual.as_nurbs() != Some(certified) {
                return Err(invalid_intersection_descriptor(
                    "transmitted NURBS-chart pcurve does not match its certificate",
                ));
            }
        }
    }
    Ok(())
}

fn validate_persistent_skew_cylinder_open_span_references(
    graph: &GeometryGraph,
    intersection: &VerifiedSkewCylinderOpenSpanCurveDescriptor,
) -> GeometryGraphResult<()> {
    let certificate = intersection.certificate_ref();
    for ((source, pcurve), (trace, certified_pcurve)) in intersection
        .source_surfaces()
        .into_iter()
        .zip(intersection.pcurves())
        .zip(
            certificate
                .residual_certificate_ref()
                .traces_ref()
                .iter()
                .zip(certificate.pcurves_ref()),
        )
    {
        let source_geometry = GeometryRef::Surface(source);
        let actual_source = graph
            .surface(source)
            .ok_or_else(|| stale(source_geometry))?;
        let pcurve_geometry = GeometryRef::Curve2d(pcurve);
        let actual_pcurve = graph
            .curve2d(pcurve)
            .ok_or_else(|| stale(pcurve_geometry))?;
        if actual_source.as_cylinder().copied() != Some(trace.surface())
            || actual_pcurve.as_persistent_skew_cylinder_open_span() != Some(certified_pcurve)
        {
            return Err(invalid_intersection_descriptor(
                "persistent skew-cylinder source or pcurve does not match its ordered composite proof",
            ));
        }
    }
    Ok(())
}

fn transmitted_offset_nurbs_trace_matches(
    graph: &GeometryGraph,
    root: SurfaceHandle,
    certified: &TransmittedOffsetNurbsTrace,
) -> GeometryGraphResult<bool> {
    let mut current = root;
    for &expected in certified.descriptor_signed_distances() {
        let geometry = GeometryRef::Surface(current);
        let Some(offset) = graph
            .surface(current)
            .ok_or_else(|| stale(geometry))?
            .as_offset()
            .copied()
        else {
            return Ok(false);
        };
        if offset.signed_distance().to_bits() != expected.to_bits() {
            return Ok(false);
        }
        current = offset.basis();
    }
    let geometry = GeometryRef::Surface(current);
    Ok(graph
        .surface(current)
        .ok_or_else(|| stale(geometry))?
        .as_nurbs()
        == Some(certified.basis()))
}

fn exact_surface_field(
    graph: &GeometryGraph,
    root: SurfaceHandle,
) -> GeometryGraphResult<Option<ExactSurfaceField>> {
    let mut active = Vec::new();
    let mut active_positions = HashMap::new();
    let mut distances = Vec::new();
    let mut current = root;
    let field = loop {
        let geometry = GeometryRef::Surface(current);
        if let Some(&start) = active_positions.get(&geometry) {
            let mut path = active[start..].to_vec();
            path.push(geometry);
            return Err(GeometryGraphError::DependencyCycle { path });
        }
        active_positions.insert(geometry, active.len());
        active.push(geometry);
        match graph.surface(current).ok_or_else(|| stale(geometry))? {
            SurfaceDescriptor::Plane(plane) => break ExactSurfaceField::Plane(*plane),
            SurfaceDescriptor::Sphere(sphere) => break ExactSurfaceField::Sphere(*sphere),
            SurfaceDescriptor::Offset(offset) => {
                distances.push(offset.signed_distance());
                current = offset.basis();
            }
            SurfaceDescriptor::Cylinder(_)
            | SurfaceDescriptor::Cone(_)
            | SurfaceDescriptor::Torus(_)
            | SurfaceDescriptor::Nurbs(_) => return Ok(None),
        }
    };
    if distances.is_empty() {
        return Ok(Some(field));
    }
    match field {
        ExactSurfaceField::Plane(plane) => {
            let distance = distances.into_iter().rev().try_fold(0.0, |sum, value| {
                let next = sum + value;
                next.is_finite().then_some(next)
            });
            let Some(distance) = distance else {
                return Err(invalid_intersection_descriptor(
                    "exact plane-field offset accumulation is non-finite",
                ));
            };
            let frame = plane.frame();
            let origin = frame.origin() + frame.z() * distance;
            if !finite3(origin) {
                return Err(invalid_intersection_descriptor(
                    "exact plane-field origin is non-finite",
                ));
            }
            Ok(Some(ExactSurfaceField::Plane(kgeom::surface::Plane::new(
                frame.with_origin(origin),
            ))))
        }
        ExactSurfaceField::Sphere(sphere) => {
            let mut radius = sphere.radius();
            for distance in distances.into_iter().rev() {
                radius += distance;
                if !radius.is_finite() || radius <= 0.0 {
                    return Ok(None);
                }
            }
            let sphere = kgeom::surface::Sphere::new(*sphere.frame(), radius).map_err(|_| {
                invalid_intersection_descriptor("exact sphere-field radius is invalid")
            })?;
            Ok(Some(ExactSurfaceField::Sphere(sphere)))
        }
    }
}

fn verified_offset_nurbs_trace_matches(
    graph: &GeometryGraph,
    root: SurfaceHandle,
    certified: &TransmittedOffsetNurbsTrace,
    max_chain_length: usize,
    binds_exact_chain: bool,
) -> GeometryGraphResult<bool> {
    // Operation-generated constant-normal Offset(NURBS)/direct-NURBS
    // certificates admit the verified nested cap. Varying-normal proofs admit
    // a narrowly bounded descriptor chain. Walk every retained descriptor so
    // validation reaches the live terminal basis and recomputes the effective
    // distance from the source.
    let mut current = root;
    let mut distances = Vec::new();
    loop {
        let geometry = GeometryRef::Surface(current);
        match graph.surface(current).ok_or_else(|| stale(geometry))? {
            SurfaceDescriptor::Offset(offset) => {
                distances.push(offset.signed_distance());
                if distances.len() > max_chain_length {
                    return Ok(false);
                }
                current = offset.basis();
            }
            SurfaceDescriptor::Nurbs(basis) => {
                if binds_exact_chain && distances != certified.descriptor_signed_distances() {
                    return Ok(false);
                }
                if distances.len() > 1
                    && !constant_normal_nurbs_basis(basis)
                    && !(binds_exact_chain
                        && regular_rational_quarter_cylinder_chain(basis, &distances))
                {
                    return Ok(false);
                }
                let distance = distances.iter().rev().try_fold(0.0, |sum, &value| {
                    let next = sum + value;
                    if !next.is_finite() {
                        return None;
                    }
                    let displacement = Interval::new(-next.abs(), next.abs());
                    basis
                        .points()
                        .iter()
                        .flat_map(|point| point.to_array())
                        .all(|coordinate| {
                            let lifted = Interval::point(coordinate) + displacement;
                            lifted.lo().is_finite() && lifted.hi().is_finite()
                        })
                        .then_some(next)
                });
                return Ok(
                    distance == Some(certified.signed_distance()) && basis == certified.basis()
                );
            }
            _ => return Ok(false),
        }
    }
}

fn regular_rational_quarter_cylinder_chain(
    basis: &kgeom::nurbs::NurbsSurface,
    distances: &[f64],
) -> bool {
    let Some(mut radius) = rational_quarter_cylinder_radius(basis) else {
        return false;
    };
    for &distance in distances.iter().rev() {
        radius += distance;
        if !radius.is_finite() || radius <= 0.0 {
            return false;
        }
    }
    true
}

fn rational_quarter_cylinder_radius(basis: &kgeom::nurbs::NurbsSurface) -> Option<f64> {
    if basis.periodicity() != [None, None]
        || basis.degree_u() != 2
        || basis.degree_v() != 1
        || basis.knots(kgeom::surface::Dir::U).as_slice() != [0.0, 0.0, 0.0, 1.0, 1.0, 1.0]
        || basis.knots(kgeom::surface::Dir::V).as_slice() != [0.0, 0.0, 1.0, 1.0]
        || basis.weights() != Some(&[1.0, 1.0, 1.0, 1.0, 2.0, 2.0][..])
        || basis.points().len() != 6
    {
        return None;
    }
    let points = basis.points();
    let radius = points[0].x;
    let z_lo = points[0].z;
    let z_hi = points[1].z;
    (radius.is_finite()
        && radius > 0.0
        && z_lo.is_finite()
        && z_hi.is_finite()
        && z_hi > z_lo
        && points[0] == kgeom::vec::Point3::new(radius, 0.0, z_lo)
        && points[1] == kgeom::vec::Point3::new(radius, 0.0, z_hi)
        && points[2] == kgeom::vec::Point3::new(radius, radius, z_lo)
        && points[3] == kgeom::vec::Point3::new(radius, radius, z_hi)
        && points[4] == kgeom::vec::Point3::new(0.0, radius, z_lo)
        && points[5] == kgeom::vec::Point3::new(0.0, radius, z_hi))
    .then_some(radius)
}

/// Rigid-invariant constant-normal test for nested verified Offset(NURBS)
/// traces.
///
/// A rigid copy of a planar source generally loses bit-identical global-Z
/// controls even though its geometric normal is still constant. Use a tight
/// scale-aware floating-point coplanarity envelope instead of a privileged
/// coordinate axis. The whole-range intersection certificate remains the
/// authority for regularity and residual acceptance.
fn constant_normal_nurbs_basis(basis: &kgeom::nurbs::NurbsSurface) -> bool {
    let points = basis.points();
    let Some((&origin, rest)) = points.split_first() else {
        return false;
    };
    let Some(axis) = rest
        .iter()
        .map(|point| *point - origin)
        .filter(|axis| axis.to_array().into_iter().all(f64::is_finite))
        .max_by(|a, b| a.norm_sq().total_cmp(&b.norm_sq()))
    else {
        return false;
    };
    let axis_length = axis.norm();
    if !axis_length.is_finite() || axis_length == 0.0 {
        return false;
    }
    let Some(normal) = rest
        .iter()
        .map(|point| axis.cross(*point - origin))
        .filter(|normal| normal.to_array().into_iter().all(f64::is_finite))
        .max_by(|a, b| a.norm_sq().total_cmp(&b.norm_sq()))
    else {
        return false;
    };
    let normal_length = normal.norm();
    if !normal_length.is_finite() || normal_length == 0.0 {
        return false;
    }
    let unit_normal = normal / normal_length;
    let relative_scale = points
        .iter()
        .map(|point| (*point - origin).norm())
        .fold(1.0_f64, f64::max);
    let coordinate_scale = points
        .iter()
        .flat_map(|point| point.to_array())
        .map(f64::abs)
        .fold(relative_scale, f64::max);
    if !coordinate_scale.is_finite() {
        return false;
    }
    // A rigid point transform and the subsequent relative-vector/dot test use
    // only a bounded handful of multiply-adds. This envelope admits that
    // roundoff without treating a materially warped source as constant-normal.
    let coplanar_slack = 1_024.0 * f64::EPSILON * coordinate_scale;
    points
        .iter()
        .all(|point| (*point - origin).dot(unit_normal).abs() <= coplanar_slack)
}

fn verified_offset_plane_trace_matches(
    graph: &GeometryGraph,
    root: SurfaceHandle,
    certified: TransmittedOffsetPlaneTrace,
) -> GeometryGraphResult<bool> {
    let geometry = GeometryRef::Surface(root);
    let Some(offset) = graph
        .surface(root)
        .ok_or_else(|| stale(geometry))?
        .as_offset()
        .copied()
    else {
        return Ok(false);
    };
    if offset.signed_distance() != certified.signed_distance() {
        return Ok(false);
    }
    let basis_geometry = GeometryRef::Surface(offset.basis());
    let basis_matches = graph
        .surface(offset.basis())
        .ok_or_else(|| stale(basis_geometry))?
        .as_plane()
        .copied()
        == Some(certified.basis());
    if !basis_matches {
        return Ok(false);
    }
    let Some(effective) = certified.effective_plane() else {
        return Ok(false);
    };
    Ok(exact_surface_field(graph, root)? == Some(ExactSurfaceField::Plane(effective)))
}

fn invalid_intersection_descriptor(reason: &'static str) -> GeometryGraphError {
    GeometryGraphError::InvalidDescriptor {
        class: crate::CurveClass::Intersection.key(),
        reason,
    }
}

fn validate_curve(descriptor: &CurveDescriptor) -> GeometryGraphResult<()> {
    let valid = match descriptor {
        CurveDescriptor::Line(v) => finite3(v.origin()) && finite3(v.dir()),
        CurveDescriptor::Circle(v) => finite_frame(v.frame()) && v.radius().is_finite(),
        CurveDescriptor::Ellipse(v) => {
            finite_frame(v.frame()) && v.major_radius().is_finite() && v.minor_radius().is_finite()
        }
        CurveDescriptor::Nurbs(v) => {
            v.points().iter().copied().all(finite3)
                && v.knots().as_slice().iter().all(|x| x.is_finite())
                && v.weights().is_none_or(|w| w.iter().all(|x| x.is_finite()))
        }
        CurveDescriptor::Intersection(v) => {
            let carrier_valid = match v.carrier() {
                VerifiedIntersectionCarrier::Line(carrier) => {
                    finite3(carrier.origin()) && finite3(carrier.dir())
                }
                VerifiedIntersectionCarrier::Circle(carrier) => {
                    finite_frame(carrier.frame()) && carrier.radius().is_finite()
                }
            };
            carrier_valid && v.carrier_range().is_finite() && v.carrier_range().width() >= 0.0
        }
        CurveDescriptor::VerifiedNurbsIntersection(v) => {
            let carrier = v.certificate().carrier();
            carrier.points().iter().copied().all(finite3)
                && carrier.knots().as_slice().iter().all(|x| x.is_finite())
                && carrier
                    .weights()
                    .is_none_or(|weights| weights.iter().all(|value| value.is_finite()))
                && v.certificate().carrier_range().is_finite()
                && v.certificate().carrier_range().width() > 0.0
        }
        CurveDescriptor::TransmittedIntersection(v) => {
            let carrier = v.certificate().carrier();
            carrier.points().iter().copied().all(finite3)
                && carrier.knots().as_slice().iter().all(|x| x.is_finite())
                && carrier
                    .weights()
                    .is_none_or(|w| w.iter().all(|x| x.is_finite()))
                && v.certificate().carrier_range().is_finite()
                && v.certificate().carrier_range().width() > 0.0
        }
        CurveDescriptor::TransmittedNurbsIntersection(v) => {
            let carrier = v.certificate().carrier();
            carrier.points().iter().copied().all(finite3)
                && carrier.knots().as_slice().iter().all(|x| x.is_finite())
                && carrier
                    .weights()
                    .is_none_or(|w| w.iter().all(|x| x.is_finite()))
                && v.certificate().carrier_range().is_finite()
                && v.certificate().carrier_range().width() > 0.0
        }
        CurveDescriptor::PersistentSkewCylinderOpenSpan(v) => {
            let certificate = v.certificate_ref();
            certificate.logical_range() == kgeom::param::ParamRange::new(0.0, 1.0)
                && certificate.carrier_ref().param_range() == certificate.logical_range()
                && certificate.carrier_ref().periodicity().is_none()
                && certificate.endpoint_points().into_iter().all(finite3)
                && certificate
                    .residual_bounds()
                    .into_iter()
                    .all(|bound| bound.is_finite() && bound >= 0.0)
                && certificate.required_edge_tolerance().is_finite()
                && certificate.required_edge_tolerance() >= 0.0
        }
        CurveDescriptor::SkewCylinderBranch(_) => {
            return Err(invalid_intersection_descriptor(
                "operation-local skew Cylinder/Cylinder branches have no persistent graph contract",
            ));
        }
    };
    if valid {
        Ok(())
    } else {
        Err(GeometryGraphError::InvalidDescriptor {
            class: descriptor.class_key(),
            reason: "descriptor contains a non-finite value",
        })
    }
}

fn validate_surface(descriptor: &SurfaceDescriptor) -> GeometryGraphResult<()> {
    let valid = match descriptor {
        SurfaceDescriptor::Plane(v) => finite_frame(v.frame()),
        SurfaceDescriptor::Cylinder(v) => finite_frame(v.frame()) && v.radius().is_finite(),
        SurfaceDescriptor::Cone(v) => {
            finite_frame(v.frame()) && v.radius().is_finite() && v.half_angle().is_finite()
        }
        SurfaceDescriptor::Sphere(v) => finite_frame(v.frame()) && v.radius().is_finite(),
        SurfaceDescriptor::Torus(v) => {
            finite_frame(v.frame()) && v.major_radius().is_finite() && v.minor_radius().is_finite()
        }
        SurfaceDescriptor::Nurbs(v) => {
            v.points().iter().copied().all(finite3)
                && v.weights().is_none_or(|w| w.iter().all(|x| x.is_finite()))
        }
        SurfaceDescriptor::Offset(v) => v.signed_distance().is_finite(),
    };
    if valid {
        Ok(())
    } else {
        Err(GeometryGraphError::InvalidDescriptor {
            class: descriptor.class_key(),
            reason: "descriptor contains a non-finite value",
        })
    }
}

fn validate_curve2d(descriptor: &Curve2dDescriptor) -> GeometryGraphResult<()> {
    let valid = match descriptor {
        Curve2dDescriptor::Line(v) => finite2(v.origin()) && finite2(v.dir()),
        Curve2dDescriptor::Circle(v) => {
            finite2(v.center()) && finite2(v.x_dir()) && v.radius().is_finite()
        }
        Curve2dDescriptor::Nurbs(v) => {
            v.points().iter().copied().all(finite2)
                && v.weights().is_none_or(|w| w.iter().all(|x| x.is_finite()))
        }
        Curve2dDescriptor::SphericalCircle(v) => {
            finite_frame(v.carrier().frame())
                && v.carrier().radius().is_finite()
                && finite_frame(v.sphere().frame())
                && v.sphere().radius().is_finite()
                && v.carrier_range().is_finite()
                && v.carrier_range().width() > 0.0
                && v.chart_window()
                    .into_iter()
                    .all(|range| range.is_finite() && range.width() >= 0.0)
        }
        Curve2dDescriptor::PersistentSkewCylinderOpenSpan(v) => {
            v.param_range() == kgeom::param::ParamRange::new(0.0, 1.0)
                && v.periodicity().is_none()
                && v.bounding_box(v.param_range()).min.x.is_finite()
                && v.bounding_box(v.param_range()).min.y.is_finite()
                && v.bounding_box(v.param_range()).max.x.is_finite()
                && v.bounding_box(v.param_range()).max.y.is_finite()
        }
        Curve2dDescriptor::SkewCylinderBranch(_) => {
            return Err(GeometryGraphError::InvalidDescriptor {
                class: descriptor.class_key(),
                reason: "operation-local skew Cylinder/Cylinder pcurves have no persistent graph contract",
            });
        }
    };
    if valid {
        Ok(())
    } else {
        Err(GeometryGraphError::InvalidDescriptor {
            class: descriptor.class_key(),
            reason: "descriptor contains a non-finite value",
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use kgeom::curve::Line;
    use kgeom::frame::Frame;
    use kgeom::surface::Plane;
    use kgeom::vec::Vec3;

    #[test]
    fn reverse_index_preserves_insertion_order_and_audits_membership() {
        let mut graph = GeometryGraph::new();
        let basis = GeometryRef::Curve(
            graph
                .insert_curve(Line::new(Vec3::default(), Vec3::new(1.0, 0.0, 0.0)).unwrap())
                .unwrap(),
        );
        let first = GeometryRef::Curve(
            graph
                .insert_curve(
                    Line::new(Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
                )
                .unwrap(),
        );
        let second = GeometryRef::Curve(
            graph
                .insert_curve(
                    Line::new(Vec3::new(0.0, 2.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
                )
                .unwrap(),
        );
        let mut index = ReverseDependencyIndex::default();
        for geometry in [basis, first, second] {
            index.register(geometry);
        }
        index.add(basis, first);
        index.add(basis, second);
        index.add(basis, first);
        assert_eq!(index.dependents(basis), &[first, second]);
        assert_eq!(index.structure_mismatch(), None);

        index.remove_dependent(basis, second);
        index.unregister(second);
        let entry_slots = index.entries.len();
        index.register(second);
        assert_eq!(index.entries.len(), entry_slots);
        assert_eq!(index.structure_mismatch(), None);

        index.membership.remove(&(basis, first));
        assert_eq!(index.structure_mismatch(), Some(basis));
    }

    #[test]
    fn undo_frames_restore_the_reverse_index_and_change_validation_agrees() {
        // A fixed walk of inserts, replacements and removals over offset
        // chains, inside nested frames; the reference is a copy of the graph
        // taken at frame entry and the complete validation.
        let contents = |graph: &GeometryGraph| {
            let index = &graph.reverse_dependencies;
            assert_eq!(index.structure_mismatch(), None);
            let nodes: Vec<_> = (graph.surfaces())
                .map(|(handle, node)| (handle, node.clone()))
                .collect();
            (
                nodes,
                format!("{:?}{:?}", index.entries, index.free_entries),
            )
        };
        let mut graph = GeometryGraph::new();
        let mut live = Vec::new();
        for _ in 0..3 {
            live.push(graph.insert_surface(Plane::new(Frame::world())).unwrap());
        }
        let mut state = 11_u32;
        let mut walk = |graph: &mut GeometryGraph, live: &mut Vec<SurfaceHandle>| {
            for _ in 0..30 {
                state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
                let draw = (state >> 16) as usize;
                let (at, basis) = (draw / 7 % live.len(), live[draw / 91 % live.len()]);
                let offset = crate::OffsetSurfaceDescriptor::new(basis, 1.0 + draw as f64);
                match draw % 7 {
                    0..=2 => live.push(graph.insert_surface(offset).unwrap()),
                    // Refused when it would close a cycle.
                    3 | 4 => drop(graph.replace_surface(live[at], offset)),
                    // Refused while something depends on it.
                    _ => {
                        if live.len() > 1 && graph.remove_surface(live[at]).is_ok() {
                            live.remove(at);
                        }
                    }
                }
                graph.validate_changes().unwrap();
                graph.validate().unwrap();
            }
        };
        for _ in 0..12 {
            let outer = (contents(&graph), live.clone());
            graph.begin_undo_frame();
            walk(&mut graph, &mut live);
            let inner = (contents(&graph), live.clone());
            graph.begin_undo_frame();
            walk(&mut graph, &mut live);
            graph.rollback_undo_frame().unwrap();
            assert_eq!(contents(&graph), inner.0);
            live = inner.1;
            graph.begin_undo_frame();
            walk(&mut graph, &mut live);
            graph.commit_undo_frame().unwrap();
            graph.rollback_undo_frame().unwrap();
            assert_eq!(contents(&graph), outer.0);
            live = outer.1;
            walk(&mut graph, &mut live);
        }
    }

    #[test]
    fn change_validation_finds_a_reverse_edge_lost_in_the_frame() {
        let mut graph = GeometryGraph::new();
        let basis = graph.insert_surface(Plane::new(Frame::world())).unwrap();
        graph.begin_undo_frame();
        let offset = graph
            .insert_surface(crate::OffsetSurfaceDescriptor::new(basis, 0.5))
            .unwrap();
        graph.validate_changes().unwrap();
        let basis = GeometryRef::Surface(basis);
        (graph.reverse_dependencies).remove_dependent(basis, GeometryRef::Surface(offset));
        let lost = Err(GeometryGraphError::ReverseDependencyMismatch { geometry: basis });
        assert_eq!(graph.validate_changes(), lost);
        assert_eq!(graph.validate(), lost);
    }

    #[test]
    fn removal_reports_live_graph_dependents_without_mutation() {
        let mut graph = GeometryGraph::new();
        let basis = graph
            .insert_curve(Line::new(Vec3::default(), Vec3::new(1.0, 0.0, 0.0)).unwrap())
            .unwrap();
        let dependent = graph
            .insert_curve(Line::new(Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap())
            .unwrap();
        graph
            .reverse_dependencies
            .add(GeometryRef::Curve(basis), GeometryRef::Curve(dependent));

        assert_eq!(
            graph.remove_curve(basis),
            Err(GeometryGraphError::HasDependents {
                geometry: GeometryRef::Curve(basis),
                dependents: vec![GeometryRef::Curve(dependent)],
            })
        );
        assert!(graph.curve(basis).is_some());
    }

    #[cfg(feature = "benchmark-internals")]
    #[test]
    fn benchmark_observation_counts_attempted_build_work_across_rollback() {
        let mut graph = GeometryGraph::new();
        let basis = graph.insert_surface(Plane::new(Frame::world())).unwrap();
        assert_eq!(
            graph.benchmark_observation(),
            GraphBuildObservation {
                registered_nodes: 1,
                registered_dependency_edges: 0,
                full_order_rebuilds: 0,
            }
        );

        let before = graph.benchmark_observation();
        graph.begin_undo_frame();
        let transient = graph
            .insert_surface(crate::OffsetSurfaceDescriptor::new(basis, 0.5))
            .unwrap();
        graph.rollback_undo_frame().unwrap();

        assert!(graph.surface(transient).is_none());
        assert_eq!(graph.len(), 1);
        assert_eq!(graph.dependents(GeometryRef::Surface(basis)).unwrap(), []);
        assert_eq!(
            graph.benchmark_observation().since(before),
            GraphBuildObservation {
                registered_nodes: 1,
                registered_dependency_edges: 1,
                full_order_rebuilds: 0,
            },
            "read-only counters report attempted work and are not graph state"
        );
        graph.validate().unwrap();
    }
}
