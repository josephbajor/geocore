//! Facade-safe whole-body meshes.
//!
//! [`Part::tessellate_body`] is the operation-accounted tessellation of any
//! body; [`Part::mesh_body`] meshes solids through the neutral form with a
//! certified tolerance and few triangles ([`kmodel::tess`]).

use core::ops::Range;
use std::collections::{HashMap, HashSet};

use kcore::operation::{
    AccountingMode, BudgetPlan, LimitSpec, OperationScope, ResourceKind, StageId, WorkLedger,
};
use kmodel::brep::{Brep, FaceIx};
use kmodel::tess::TessError;

use crate::error::{Error, Result};
use crate::operation::{OperationOutcome, OperationSettings};
use crate::session::Part;
use crate::{BodyId, EdgeId, FaceId, PartId, Point3, TessOptions};

/// Typed request for one conforming whole-body tessellation.
#[derive(Debug, Clone, PartialEq)]
pub struct TessellateBodyRequest {
    body: BodyId,
    options: TessOptions,
    settings: OperationSettings,
}

impl TessellateBodyRequest {
    /// Construct a request with explicit output-quality controls.
    pub fn new(body: BodyId, options: TessOptions) -> Self {
        Self {
            body,
            options,
            settings: OperationSettings::default(),
        }
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Body being tessellated.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    /// Requested output-quality controls.
    pub const fn options(&self) -> TessOptions {
        self.options
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// Triangle interval contributed by one opaque facade face.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FaceTriangleRange {
    face: FaceId,
    range: Range<usize>,
}

impl FaceTriangleRange {
    /// Face that contributed this interval.
    pub fn face(&self) -> FaceId {
        self.face.clone()
    }

    /// Half-open interval into [`BodyMesh::triangles`].
    pub fn range(&self) -> Range<usize> {
        self.range.clone()
    }
}

/// Shared mesh polyline belonging to one opaque topological edge.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EdgePolyline {
    edge: EdgeId,
    vertex_indices: Vec<u32>,
}

impl EdgePolyline {
    /// Edge represented by this shared polyline.
    pub fn edge(&self) -> EdgeId {
        self.edge.clone()
    }

    /// Mesh-vertex indices in deterministic edge order.
    pub fn vertex_indices(&self) -> &[u32] {
        &self.vertex_indices
    }
}

/// Conforming whole-body mesh using only facade-safe identities and values.
#[derive(Debug, Clone, PartialEq)]
pub struct BodyMesh {
    body: BodyId,
    positions: Vec<Point3>,
    triangles: Vec<[u32; 3]>,
    face_triangle_ranges: Vec<FaceTriangleRange>,
    edge_polylines: Vec<EdgePolyline>,
}

impl BodyMesh {
    /// Exact body identity used to produce this mesh.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    /// Vertex positions in model space.
    pub fn positions(&self) -> &[Point3] {
        &self.positions
    }

    /// Triangle vertex indices oriented by face sense: outward for solids and
    /// consistently across each sheet.
    pub fn triangles(&self) -> &[[u32; 3]] {
        &self.triangles
    }

    /// Per-face triangle intervals in deterministic body-face order.
    pub fn face_triangle_ranges(&self) -> &[FaceTriangleRange] {
        &self.face_triangle_ranges
    }

    /// Shared edge polylines in deterministic body-edge order.
    pub fn edge_polylines(&self) -> &[EdgePolyline] {
        &self.edge_polylines
    }

    /// Serialize positions and triangles as Wavefront OBJ.
    pub fn to_obj(&self) -> String {
        let mut output = String::new();
        for point in &self.positions {
            output.push_str(&format!("v {:?} {:?} {:?}\n", point.x, point.y, point.z));
        }
        for triangle in &self.triangles {
            output.push_str(&format!(
                "f {} {} {}\n",
                triangle[0] + 1,
                triangle[1] + 1,
                triangle[2] + 1
            ));
        }
        output
    }

    /// Serialize the triangles as binary STL.
    ///
    /// The layout is the conventional little-endian form: an 80-byte header,
    /// a `u32` triangle count, then per triangle a unit facet normal, three
    /// vertices as `f32` triples, and a zero attribute word. Coordinates are
    /// model-space meters rounded to `f32`. A degenerate triangle carries a
    /// zero normal. Output is deterministic for a given mesh.
    pub fn to_stl(&self) -> Vec<u8> {
        let mut output = Vec::with_capacity(84 + 50 * self.triangles.len());
        let mut header = [0_u8; 80];
        let label = b"geocore binary STL";
        header[..label.len()].copy_from_slice(label);
        output.extend_from_slice(&header);
        let count = u32::try_from(self.triangles.len()).unwrap_or(u32::MAX);
        output.extend_from_slice(&count.to_le_bytes());
        for corners in self.triangle_corners().take(count as usize) {
            let normal = (corners[1] - corners[0])
                .cross(corners[2] - corners[0])
                .normalized()
                .unwrap_or_default();
            for value in [normal, corners[0], corners[1], corners[2]] {
                for coordinate in value.to_array() {
                    output.extend_from_slice(&(coordinate as f32).to_le_bytes());
                }
            }
            output.extend_from_slice(&0_u16.to_le_bytes());
        }
        output
    }

    /// Signed volume enclosed by the triangles, by the divergence theorem.
    ///
    /// For the closed, outward-oriented mesh of a solid this is the volume of
    /// the faceted approximation: it converges to the body volume as the
    /// tessellation tolerance shrinks, and it is not a certified enclosure.
    /// Use [`Part::body_properties`] for certified values.
    pub fn enclosed_volume(&self) -> f64 {
        let six_volumes: f64 = self
            .triangle_corners()
            .map(|corners| corners[0].dot(corners[1].cross(corners[2])))
            .sum();
        six_volumes / 6.0
    }

    /// Corner positions of every triangle whose indices are in range.
    fn triangle_corners(&self) -> impl Iterator<Item = [Point3; 3]> + '_ {
        self.triangles.iter().filter_map(|triangle| {
            let corner = |index: u32| self.positions.get(index as usize).copied();
            Some([
                corner(triangle[0])?,
                corner(triangle[1])?,
                corner(triangle[2])?,
            ])
        })
    }
}

impl Part<'_> {
    /// Tessellate one body through a facade-owned operation scope.
    ///
    /// Wrong-part and stale identities, invalid settings, and incomplete
    /// body-tessellation budget profiles are rejected before the scope starts.
    /// Once started, graph queries, projection fallbacks, refinement, retained
    /// items, the result, and any classified failure share the returned report.
    pub fn tessellate_body(
        &self,
        request: TessellateBodyRequest,
    ) -> Result<OperationOutcome<BodyMesh>> {
        let TessellateBodyRequest {
            body,
            options,
            settings,
        } = request;
        self.body(body.clone())?;
        let context =
            settings.context(self.policy)?.with_family_budget_defaults(
                ktopo::btess::BodyTessellationBudgetProfile::v1_defaults(),
            );
        let effective = context.effective_budget();
        for required in ktopo::btess::BodyTessellationBudgetProfile::v1_defaults().limits() {
            effective.require_limit(required.stage, required.resource, required.mode)?;
        }

        let mut scope = OperationScope::new(&context);
        let lower = ktopo::btess::tessellate_body_in_scope(
            &self.state.store,
            body.raw(),
            &options,
            &mut scope,
        );
        let result = lower
            .map(|mesh| adapt_body_mesh(&self.id, body, mesh))
            .map_err(Error::from_tessellation);
        Ok(scope.finish_typed(result))
    }
}

/// Quality and resource limits of [`Part::mesh_body`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MeshOptions {
    lower: kmodel::tess::TessOptions,
}

impl MeshOptions {
    /// Triangles no farther than `chord_tol` from their faces and polyline
    /// segments no farther than that from their edges; no other limit but
    /// the default triangle budget.
    pub const fn new(chord_tol: f64) -> Self {
        Self {
            lower: kmodel::tess::TessOptions::new(chord_tol),
        }
    }

    /// Also bound the angle, in radians, between the face normals at the
    /// corners of a triangle and between the tangents of an edge segment.
    pub const fn with_angle_tol(mut self, angle_tol: f64) -> Self {
        self.lower.angle_tol = Some(angle_tol);
        self
    }

    /// Also bound the length of every mesh edge.
    pub const fn with_max_edge_len(mut self, max_edge_len: f64) -> Self {
        self.lower.max_edge_len = Some(max_edge_len);
        self
    }

    /// Replace the number of triangles beyond which the request is refused.
    pub const fn with_max_triangles(mut self, max_triangles: usize) -> Self {
        self.lower.max_triangles = max_triangles;
        self
    }

    /// Largest distance from the exact geometry.
    pub const fn chord_tol(&self) -> f64 {
        self.lower.chord_tol
    }

    /// Largest normal or tangent angle, if bounded.
    pub const fn angle_tol(&self) -> Option<f64> {
        self.lower.angle_tol
    }

    /// Largest mesh edge length, if bounded.
    pub const fn max_edge_len(&self) -> Option<f64> {
        self.lower.max_edge_len
    }

    /// Triangle budget.
    pub const fn max_triangles(&self) -> usize {
        self.lower.max_triangles
    }
}

/// Work of [`Part::mesh_body`]: one unit for every face and edge of the
/// body, charged before meshing, and one for every triangle of the mesh.
///
/// Unlimited by default, since [`MeshOptions::max_triangles`] already bounds
/// the mesh; a session policy or the request's settings can limit it.
pub const MESH_BODY_WORK: StageId = match StageId::new("kernel.mesh-body.work") {
    Ok(stage) => stage,
    Err(_) => panic!("invalid built-in mesh stage identifier"),
};

/// Typed request for a display or export mesh of one solid.
#[derive(Debug, Clone, PartialEq)]
pub struct MeshBodyRequest {
    body: BodyId,
    options: MeshOptions,
    settings: OperationSettings,
}

impl MeshBodyRequest {
    /// Mesh `body` within the limits of `options`.
    pub fn new(body: BodyId, options: MeshOptions) -> Self {
        Self {
            body,
            options,
            settings: OperationSettings::default(),
        }
    }

    /// Replace contextual operation settings.
    pub fn with_settings(mut self, settings: OperationSettings) -> Self {
        self.settings = settings;
        self
    }

    /// Body being meshed.
    pub fn body(&self) -> BodyId {
        self.body.clone()
    }

    /// Requested limits.
    pub const fn options(&self) -> MeshOptions {
        self.options
    }

    /// Contextual operation settings.
    pub const fn settings(&self) -> &OperationSettings {
        &self.settings
    }
}

/// Mesh of a solid by [`Part::mesh_body`].
#[derive(Debug, Clone, PartialEq)]
pub struct MeshedBody {
    mesh: BodyMesh,
    seam_edges: Vec<EdgeId>,
}

impl MeshedBody {
    /// The mesh: closed, outward oriented, with a triangle range for every
    /// face and a polyline for every edge that is not a seam.
    pub const fn mesh(&self) -> &BodyMesh {
        &self.mesh
    }

    /// Edges without a polyline, because they are parametric seams inside
    /// one face rather than borders between faces.
    pub fn seam_edges(&self) -> &[EdgeId] {
        &self.seam_edges
    }

    /// Take the mesh.
    pub fn into_mesh(self) -> BodyMesh {
        self.mesh
    }
}

/// Why a body was not meshed.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum MeshRefusal {
    /// The body is not a solid of the neutral form's carrier classes.
    OutsideDomain,
    /// An option is not positive and finite, the angle exceeds a half turn,
    /// or the triangle budget is zero or beyond 32-bit indexing.
    InvalidOptions,
    /// More triangles are needed than the budget allows.
    TriangleBudget {
        /// The budget.
        limit: usize,
    },
    /// The polylines bounding a face cross even when finely divided, or do
    /// not bound a region.
    FaceBoundary {
        /// The face.
        face: FaceId,
    },
    /// A sphere face leaves too little of the sphere to project it from.
    FaceNotProjectable {
        /// The face.
        face: FaceId,
    },
    /// No division of a face meets the limits, as when its boundary lies
    /// farther from its surface than the chord tolerance.
    FaceUnresolved {
        /// The face.
        face: FaceId,
    },
    /// No division of an edge meets the limits, as when its vertex lies
    /// farther from its curve than the chord tolerance.
    EdgeUnresolved {
        /// The edge.
        edge: EdgeId,
    },
}

/// Complete value outcome of [`Part::mesh_body`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BodyMeshOutcome {
    /// The body was meshed.
    Meshed(MeshedBody),
    /// Nothing was produced; the reason is explicit.
    Refused(MeshRefusal),
}

impl BodyMeshOutcome {
    /// The mesh, absent after a refusal.
    pub const fn meshed(&self) -> Option<&MeshedBody> {
        match self {
            Self::Meshed(meshed) => Some(meshed),
            Self::Refused(_) => None,
        }
    }

    /// Refusal, absent after success.
    pub const fn refusal(&self) -> Option<&MeshRefusal> {
        match self {
            Self::Meshed(_) => None,
            Self::Refused(refusal) => Some(refusal),
        }
    }
}

impl Part<'_> {
    /// Mesh one solid for display or export with a certified chord
    /// tolerance and close to the fewest triangles it admits.
    ///
    /// Unlike [`Part::tessellate_body`], which also takes sheets and other
    /// carriers, this reads the body into the neutral form, so it covers
    /// solids bounded by planes, cylinders, cones, spheres and tori along
    /// lines, circles and ellipses; everything else is refused. The
    /// guarantees are those of [`kmodel::tess`].
    ///
    /// The work is charged to [`MESH_BODY_WORK`]. A limit there, or on the
    /// operation's total work, stops the mesher at the triangle that would
    /// exceed it and is reported as `LimitReached`.
    pub fn mesh_body(&self, request: MeshBodyRequest) -> Result<OperationOutcome<BodyMeshOutcome>> {
        let MeshBodyRequest {
            body,
            options,
            settings,
        } = request;
        let view = self.body(body.clone())?;
        let unlimited = LimitSpec::new(
            MESH_BODY_WORK,
            ResourceKind::Work,
            AccountingMode::Cumulative,
            u64::MAX,
        );
        let context = settings
            .context(self.policy)?
            .with_family_budget_defaults(BudgetPlan::new([unlimited])?);
        context.effective_budget().require_limit(
            unlimited.stage,
            unlimited.resource,
            unlimited.mode,
        )?;
        let mut scope = OperationScope::new(&context);
        let result = (|| -> Result<BodyMeshOutcome> {
            let Ok(brep) = kmodel::extract::extract_solid(&self.state.store, body.raw()) else {
                return Ok(BodyMeshOutcome::Refused(MeshRefusal::OutsideDomain));
            };
            let ledger = scope.ledger_mut();
            ledger.charge(MESH_BODY_WORK, (brep.faces.len() + brep.edges.len()) as u64)?;
            // The mesher stops at the smaller of the requested triangle
            // budget and what the remaining work pays for.
            let requested = options.lower.max_triangles;
            let mut lower = options.lower;
            if (1..=kmodel::tess::LARGEST_MAX_TRIANGLES).contains(&requested) {
                let affordable = affordable_work(ledger, requested);
                if affordable == 0 {
                    ledger.charge(MESH_BODY_WORK, 1)?;
                }
                lower.max_triangles = affordable;
            }
            let mesh = match kmodel::tess::Mesh::of(&brep, &lower) {
                Ok(mesh) => {
                    ledger.charge(MESH_BODY_WORK, mesh.triangles.len() as u64)?;
                    mesh
                }
                Err(TessError::TriangleBudget { limit }) if limit < requested => {
                    ledger.charge(MESH_BODY_WORK, limit as u64 + 1)?;
                    return Ok(BodyMeshOutcome::Refused(MeshRefusal::TriangleBudget {
                        limit,
                    }));
                }
                Err(error) => {
                    return Ok(BodyMeshOutcome::Refused(mesh_refusal(
                        &self.id, &brep, error,
                    )));
                }
            };
            let mesh = adapt_neutral_mesh(&self.id, body, &brep, mesh);
            let drawn: HashSet<EdgeId> = mesh.edge_polylines.iter().map(|l| l.edge()).collect();
            let seam_edges = view.edges()?.filter(|edge| !drawn.contains(edge)).collect();
            Ok(BodyMeshOutcome::Meshed(MeshedBody { mesh, seam_edges }))
        })();
        Ok(scope.finish_typed(result))
    }
}

/// Largest number of work units up to `wanted` that every limit in force
/// still allows.
fn affordable_work(ledger: &WorkLedger, wanted: usize) -> usize {
    let (mut fits, mut exceeds) = (0, wanted + 1);
    while exceeds - fits > 1 {
        let middle = fits + (exceeds - fits) / 2;
        if ledger.check_charge(MESH_BODY_WORK, middle as u64).is_ok() {
            fits = middle;
        } else {
            exceeds = middle;
        }
    }
    fits
}

/// The facade refusal of a neutral one, located by lineage.
fn mesh_refusal(part: &PartId, brep: &Brep, error: TessError) -> MeshRefusal {
    let face = |ix: FaceIx| {
        let raw = brep.faces.get(ix.0)?.sources.first()?;
        Some(FaceId::new(part.clone(), *raw))
    };
    let located = match error {
        TessError::InvalidOption(_) => Some(MeshRefusal::InvalidOptions),
        TessError::TriangleBudget { limit } => Some(MeshRefusal::TriangleBudget { limit }),
        TessError::FaceBoundary { face: ix } => {
            face(ix).map(|face| MeshRefusal::FaceBoundary { face })
        }
        TessError::NoProjection { face: ix } => {
            face(ix).map(|face| MeshRefusal::FaceNotProjectable { face })
        }
        TessError::FaceUnresolved { face: ix } => {
            face(ix).map(|face| MeshRefusal::FaceUnresolved { face })
        }
        TessError::EdgeUnresolved { edge } => brep
            .edges
            .get(edge.0)
            .and_then(|edge| edge.sources.first())
            .map(|raw| MeshRefusal::EdgeUnresolved {
                edge: EdgeId::new(part.clone(), *raw),
            }),
        _ => None,
    };
    located.unwrap_or(MeshRefusal::OutsideDomain)
}

/// Attribute a neutral mesh to the store entities its form was read from.
/// Extraction gives every face and edge exactly one source, and splits a
/// closed edge into consecutive pieces when its vertex is shared.
fn adapt_neutral_mesh(
    part: &PartId,
    body: BodyId,
    brep: &Brep,
    mesh: kmodel::tess::Mesh,
) -> BodyMesh {
    let ranges = brep.faces.iter().zip(mesh.face_triangles);
    let mut edge_polylines: Vec<EdgePolyline> = Vec::with_capacity(brep.edges.len());
    // Lookup only: the order of the output is that of the form.
    let mut place: HashMap<EdgeId, usize> = HashMap::new();
    for (edge, line) in brep.edges.iter().zip(mesh.edge_polylines) {
        let Some(raw) = edge.sources.first() else {
            continue;
        };
        let edge = EdgeId::new(part.clone(), *raw);
        if let Some(&index) = place.get(&edge) {
            let whole = &mut edge_polylines[index].vertex_indices;
            debug_assert_eq!(whole.last(), line.first());
            whole.extend(line.into_iter().skip(1));
        } else {
            place.insert(edge.clone(), edge_polylines.len());
            edge_polylines.push(EdgePolyline {
                edge,
                vertex_indices: line,
            });
        }
    }
    BodyMesh {
        body,
        positions: mesh.positions,
        triangles: mesh.triangles,
        face_triangle_ranges: ranges
            .filter_map(|(face, range)| {
                let face = FaceId::new(part.clone(), *face.sources.first()?);
                Some(FaceTriangleRange { face, range })
            })
            .collect(),
        edge_polylines,
    }
}

fn adapt_body_mesh(part: &PartId, body: BodyId, mesh: ktopo::btess::BodyMesh) -> BodyMesh {
    BodyMesh {
        body,
        positions: mesh.positions,
        triangles: mesh.triangles,
        face_triangle_ranges: mesh
            .face_ranges
            .into_iter()
            .map(|(face, range)| FaceTriangleRange {
                face: FaceId::new(part.clone(), face),
                range,
            })
            .collect(),
        edge_polylines: mesh
            .edge_polylines
            .into_iter()
            .map(|(edge, vertex_indices)| EdgePolyline {
                edge: EdgeId::new(part.clone(), edge),
                vertex_indices,
            })
            .collect(),
    }
}

#[cfg(test)]
mod tests {
    use std::error::Error as _;

    use kcore::error::ErrorClass;
    use kcore::operation::{AccountingMode, LimitSpec, OperationContext, ResourceKind};
    use kgeom::surface::Plane;
    use ktopo::entity::Sense;
    use ktopo::geom::SurfaceGeom;
    use ktopo::store::Store;

    use super::*;
    use crate::{
        BlockRequest, BodyTessellationBudgetProfile, BodyTessellationError, BudgetPlan, Frame,
        Kernel, KernelError, Tolerances,
    };

    fn options() -> TessOptions {
        TessOptions {
            chord_tol: 0.25,
            max_edge_len: Some(0.75),
        }
    }

    #[test]
    fn stl_and_enclosed_volume_match_closed_form_solids() {
        let mut session = Kernel::new().create_session();
        let part_id = session.create_part();
        let mut edit = session.edit_part(part_id.clone()).unwrap();
        let block = edit
            .create_block(BlockRequest::new(
                Frame::world().with_origin(Point3::new(3.0, -2.0, 5.0)),
                [10.0, 8.0, 2.0],
            ))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let cylinder = edit
            .create_cylinder(crate::CylinderRequest::new(Frame::world(), 1.5, 4.0))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let part = session.part(part_id).unwrap();

        let mesh = part
            .tessellate_body(TessellateBodyRequest::new(block, options()))
            .unwrap()
            .into_result()
            .unwrap();
        // A faceted block is exact, so its mesh volume is the closed form.
        assert!((mesh.enclosed_volume() - 160.0).abs() < 1e-9);
        let stl = mesh.to_stl();
        let count = mesh.triangles().len();
        assert_eq!(stl.len(), 84 + 50 * count);
        assert_eq!(
            u32::from_le_bytes(stl[80..84].try_into().unwrap()) as usize,
            count
        );
        let centre = [3.0_f32, -2.0, 5.0];
        for facet in stl[84..].chunks_exact(50) {
            let value = |index: usize| {
                f32::from_le_bytes(facet[4 * index..4 * index + 4].try_into().unwrap())
            };
            let normal = [value(0), value(1), value(2)];
            let length_sq: f32 = normal.iter().map(|n| n * n).sum();
            assert!((length_sq - 1.0).abs() < 1e-5);
            // Every facet of a convex solid faces away from its centre.
            let outward: f32 = (0..3)
                .map(|axis| normal[axis] * (value(3 + axis) - centre[axis]))
                .sum();
            assert!(outward > 0.0);
            assert_eq!(&facet[48..50], &[0, 0]);
        }

        // An inscribed faceting of a cylinder lies inside it and converges.
        let exact = core::f64::consts::PI * 1.5 * 1.5 * 4.0;
        let mut previous_error = f64::INFINITY;
        for chord_tol in [0.1, 0.02, 0.004] {
            let mesh = part
                .tessellate_body(TessellateBodyRequest::new(
                    cylinder.clone(),
                    TessOptions {
                        chord_tol,
                        max_edge_len: None,
                    },
                ))
                .unwrap()
                .into_result()
                .unwrap();
            let error = exact - mesh.enclosed_volume();
            assert!(error > 0.0 && error < previous_error);
            // Relative volume defect of an inscribed polygon is below 2 * chord / radius.
            assert!(error / exact < 2.0 * chord_tol / 1.5);
            previous_error = error;
        }
    }

    #[test]
    fn bounded_facade_mesh_matches_direct_contextual_bits_identity_and_report() {
        let policy = crate::SessionPolicy::v1();
        let mut direct_store = Store::new();
        let direct_body =
            ktopo::make::block(&mut direct_store, &Frame::world(), [2.0, 3.0, 4.0]).unwrap();
        let bounded = BodyTessellationBudgetProfile::bounded_v1();
        let direct_context = OperationContext::new(&policy, Tolerances::default())
            .unwrap()
            .with_budget_overrides(bounded.clone());
        let direct = ktopo::btess::tessellate_body_with_context(
            &direct_store,
            direct_body,
            &options(),
            &direct_context,
        )
        .unwrap();

        let mut session = Kernel::new().create_session();
        let part_id = session.create_part();
        let body = session
            .edit_part(part_id.clone())
            .unwrap()
            .create_block(BlockRequest::new(Frame::world(), [2.0, 3.0, 4.0]))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let part = session.part(part_id.clone()).unwrap();
        let facade = part
            .tessellate_body(
                TessellateBodyRequest::new(body.clone(), options())
                    .with_settings(OperationSettings::new().with_budget_overrides(bounded.clone())),
            )
            .unwrap();

        let (direct_result, direct_report) = direct.into_parts();
        let direct_mesh = direct_result.unwrap();
        let expected = adapt_body_mesh(&part_id, body.clone(), direct_mesh.clone());
        assert_eq!(facade.result(), Ok(&expected));
        assert_eq!(facade.report(), &direct_report);
        let mesh = facade.result().unwrap();
        assert_eq!(mesh.body(), body);
        assert_eq!(mesh.positions(), direct_mesh.positions);
        assert_eq!(mesh.triangles(), direct_mesh.triangles);
        assert_eq!(mesh.face_triangle_ranges().len(), 6);
        assert_eq!(mesh.edge_polylines().len(), 12);
        assert!(
            mesh.face_triangle_ranges()
                .iter()
                .all(|range| part.face(range.face()).is_ok())
        );
        assert!(
            mesh.edge_polylines().iter().all(|line| {
                part.edge(line.edge()).is_ok() && !line.vertex_indices().is_empty()
            })
        );
        assert_eq!(mesh.to_obj(), direct_mesh.to_obj());

        let repeated = part
            .tessellate_body(
                TessellateBodyRequest::new(body, options())
                    .with_settings(OperationSettings::new().with_budget_overrides(bounded)),
            )
            .unwrap();
        assert_eq!(repeated, facade);
    }

    #[test]
    fn structural_item_boundary_preserves_report_and_classified_source() {
        let mut session = Kernel::new().create_session();
        let part_id = session.create_part();
        let body = session
            .edit_part(part_id.clone())
            .unwrap()
            .create_block(BlockRequest::new(Frame::world(), [1.0, 1.0, 1.0]))
            .unwrap()
            .into_result()
            .unwrap()
            .body();

        let run = |allowed| {
            let overrides = BodyTessellationBudgetProfile::bounded_v1().overlaid(
                &BudgetPlan::new([LimitSpec::new(
                    ktopo::btess::BODY_TESSELLATION_STRUCTURAL_ITEMS,
                    ResourceKind::Items,
                    AccountingMode::Cumulative,
                    allowed,
                )])
                .unwrap(),
            );
            session
                .part(part_id.clone())
                .unwrap()
                .tessellate_body(
                    TessellateBodyRequest::new(body.clone(), options())
                        .with_settings(OperationSettings::new().with_budget_overrides(overrides)),
                )
                .unwrap()
        };
        assert!(run(84).result().is_ok());
        let limited = run(83);
        let source = match limited.result().unwrap_err() {
            KernelError::BodyTessellation { source } => source,
            other => panic!("unexpected facade error: {other:?}"),
        };
        let snapshot = source.limit().unwrap();
        assert_eq!(source.class(), ErrorClass::ResourceLimit);
        assert_eq!(source.code(), kcore::error::code::RESOURCE_LIMIT);
        assert_eq!(source.capability(), None);
        assert_eq!(
            snapshot.stage,
            ktopo::btess::BODY_TESSELLATION_STRUCTURAL_ITEMS
        );
        assert_eq!(snapshot.resource, ResourceKind::Items);
        assert_eq!(snapshot.allowed, 83);
        assert_eq!(limited.report().limit_events(), &[snapshot]);

        let typed = BodyTessellationError::new(ktopo::btess::TessellationError::Kernel(
            kcore::error::Error::ResourceLimit { snapshot },
        ));
        assert!(typed.source().is_some());
        assert!(typed.source().unwrap().source().is_some());
    }

    #[test]
    fn body_identity_precedes_options_and_invalid_options_remain_in_outcome() {
        let mut session = Kernel::new().create_session();
        let first = session.create_part();
        let second = session.create_part();
        let body = session
            .edit_part(first.clone())
            .unwrap()
            .create_block(BlockRequest::new(Frame::world(), [1.0, 1.0, 1.0]))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let invalid = TessOptions {
            chord_tol: 0.0,
            max_edge_len: None,
        };
        assert!(matches!(
            session
                .part(second)
                .unwrap()
                .tessellate_body(TessellateBodyRequest::new(body.clone(), invalid)),
            Err(KernelError::WrongPart { .. })
        ));

        let stale = {
            let mut edit = session.edit_part(first.clone()).unwrap();
            let store = edit.store_mut_for_test();
            let surface = store
                .insert_surface(SurfaceGeom::Plane(Plane::new(Frame::world())))
                .unwrap();
            let point = store.insert_point(Point3::new(0.0, 0.0, 0.0)).unwrap();
            let mut transaction = store.transaction().unwrap();
            let made = transaction
                .make_minimal_body(surface, Sense::Forward, point)
                .unwrap();
            let stale = BodyId::new(first.clone(), made.body);
            transaction.kill_minimal_body(made.body).unwrap();
            transaction.commit_checked(&[]).unwrap();
            stale
        };
        assert!(matches!(
            session
                .part(first.clone())
                .unwrap()
                .tessellate_body(TessellateBodyRequest::new(stale, invalid)),
            Err(KernelError::StaleEntity {
                kind: crate::EntityKind::Body
            })
        ));

        let outcome = session
            .part(first)
            .unwrap()
            .tessellate_body(TessellateBodyRequest::new(body, invalid))
            .unwrap();
        let error = outcome.result().unwrap_err();
        assert_eq!(error.class(), ErrorClass::InvalidInput);
        assert_eq!(error.code(), kcore::error::code::INVALID_TOLERANCE);
        assert!(matches!(error, KernelError::BodyTessellation { .. }));
    }
}

#[cfg(test)]
mod mesh_tests {
    use std::collections::{HashMap, HashSet};

    use kcore::math::atan2;

    use super::*;
    use crate::{
        BlockRequest, BooleanBodiesRequest, BooleanOperation, BooleanOutcome, BooleanResult,
        BooleanStrategy, ConeRequest, CylinderRequest, ExtrudeRegionRequest, Frame, Kernel,
        KernelError, PartEdit, PlanarRegion, Point2, RevolveExtent, RevolveRegionRequest,
        SphereRequest, TorusRequest, Vec3,
    };

    const PI: f64 = core::f64::consts::PI;

    fn frames() -> [Frame; 2] {
        let tilted = Frame::new(
            Vec3::new(0.3, -0.2, 0.1),
            Vec3::new(0.36, 0.48, 0.8),
            Vec3::new(0.8, -0.6, 0.0),
        );
        [Frame::world(), tilted.unwrap()]
    }

    fn polygon(points: &[(f64, f64)]) -> PlanarRegion {
        let points: Vec<Point2> = points.iter().map(|p| Point2::new(p.0, p.1)).collect();
        PlanarRegion::polygon(&points)
    }

    fn solid(outcome: OperationOutcome<crate::SolidOutcome>) -> BodyId {
        outcome.into_result().unwrap().body().unwrap()
    }

    /// Turn a polygon of `(radius, height)` about the frame's `z` axis.
    fn turn(edit: &mut PartEdit<'_>, f: &Frame, points: &[(f64, f64)]) -> BodyId {
        let upright = Frame::new(f.origin(), -f.y(), f.x()).unwrap();
        let axis = [Point2::new(0.0, 0.0), Point2::new(0.0, 1.0)];
        let request =
            RevolveRegionRequest::new(upright, polygon(points), axis, RevolveExtent::Full);
        solid(edit.revolve_region(request).unwrap())
    }

    fn cut(edit: &mut PartEdit<'_>, target: BodyId, tool: BodyId) -> BodyId {
        let request = BooleanBodiesRequest::new(BooleanOperation::Subtract, target, tool)
            .with_strategy(BooleanStrategy::General);
        let outcome = edit.boolean_bodies(request).unwrap().into_result().unwrap();
        let BooleanOutcome::Success(BooleanResult::Created(created)) = outcome else {
            panic!("cut: {outcome:?}");
        };
        created.bodies()[0].clone()
    }

    /// Drill along local `z` from `base`.
    fn drill(edit: &mut PartEdit<'_>, target: BodyId, base: Frame, r: f64, h: f64) -> BodyId {
        let tool = edit.create_cylinder(CylinderRequest::new(base, r, h));
        let tool = tool.unwrap().into_result().unwrap().body();
        cut(edit, target, tool)
    }

    fn disc(d: f64) -> f64 {
        0.25 * PI * d * d
    }

    fn flange(edit: &mut PartEdit<'_>, f: &Frame) -> (BodyId, f64) {
        let mut body = turn(
            edit,
            f,
            &[
                (0.015, 0.0),
                (0.06, 0.0),
                (0.06, 0.012),
                (0.03, 0.012),
                (0.03, 0.04),
                (0.015, 0.04),
            ],
        );
        for k in 0..6 {
            let (s, c) = kcore::math::sincos(f64::from(k) * PI / 3.0);
            let base = f.with_origin(f.point_at(0.045 * c, 0.045 * s, -0.01));
            body = drill(edit, body, base, 0.0045, 0.04);
        }
        let volume = (disc(0.12) - disc(0.03)) * 0.012 + (disc(0.06) - disc(0.03)) * 0.028
            - 6.0 * disc(0.009) * 0.012;
        (body, volume)
    }

    fn bracket(edit: &mut PartEdit<'_>, f: &Frame) -> (BodyId, f64) {
        let (a, b, t, w) = (0.08, 0.06, 0.006, 0.05);
        let region = polygon(&[(0.0, 0.0), (a, 0.0), (a, t), (t, t), (t, b), (0.0, b)]);
        let mut body = solid(
            edit.extrude_region(ExtrudeRegionRequest::new(*f, region, w))
                .unwrap(),
        );
        for k in 1..=2 {
            let z = f64::from(k) * w / 3.0;
            let base = Frame::new(f.point_at(0.5 * (a + t), -0.01, z), f.y(), f.x()).unwrap();
            body = drill(edit, body, base, 0.0035, 0.03);
            let base = Frame::new(f.point_at(-0.01, 0.5 * (b + t), z), f.x(), f.y()).unwrap();
            body = drill(edit, body, base, 0.0035, 0.03);
        }
        (body, (a * t + (b - t) * t) * w - 4.0 * disc(0.007) * t)
    }

    fn shaft(edit: &mut PartEdit<'_>, f: &Frame) -> (BodyId, f64) {
        let turned = turn(
            edit,
            f,
            &[
                (0.004, 0.0),
                (0.01, 0.0),
                (0.01, 0.03),
                (0.016, 0.03),
                (0.016, 0.0485),
                (0.014, 0.0485),
                (0.014, 0.0515),
                (0.016, 0.0515),
                (0.016, 0.07),
                (0.012, 0.07),
                (0.012, 0.095),
                (0.004, 0.095),
            ],
        );
        let beside = f.with_origin(f.point_at(0.0, 0.0, 0.03));
        let region = polygon(&[
            (0.012, -0.032),
            (0.032, -0.032),
            (0.032, 0.032),
            (0.012, 0.032),
        ]);
        let tool = ExtrudeRegionRequest::new(beside, region, 0.015);
        let tool = solid(edit.extrude_region(tool).unwrap());
        let body = cut(edit, turned, tool);
        let bar = (disc(0.02) - disc(0.008)) * 0.03
            + (disc(0.032) - disc(0.008)) * 0.04
            + (disc(0.024) - disc(0.008)) * 0.025
            - (disc(0.032) - disc(0.028)) * 0.003;
        let (r, h) = (0.016_f64, 0.004);
        let chord = (2.0 * r * h - h * h).sqrt();
        let segment = r * r * atan2(chord, r - h) - (r - h) * chord;
        (body, bar - segment * 0.015)
    }

    fn cylinder(edit: &mut PartEdit<'_>, f: &Frame) -> (BodyId, f64) {
        let made = edit.create_cylinder(CylinderRequest::new(*f, 0.03, 0.08));
        let body = made.unwrap().into_result().unwrap().body();
        (body, disc(0.06) * 0.08)
    }

    fn frustum(edit: &mut PartEdit<'_>, f: &Frame) -> (BodyId, f64) {
        let made = edit.create_cone(ConeRequest::new(*f, 0.03, 0.01, 0.06));
        let body = made.unwrap().into_result().unwrap().body();
        (body, PI * 0.06 / 3.0 * (9e-4 + 3e-4 + 1e-4))
    }

    fn ball(edit: &mut PartEdit<'_>, f: &Frame) -> (BodyId, f64) {
        let made = edit.create_sphere(SphereRequest::new(*f, 0.02));
        let body = made.unwrap().into_result().unwrap().body();
        (body, 4.0 / 3.0 * PI * 8e-6)
    }

    fn ring(edit: &mut PartEdit<'_>, f: &Frame) -> (BodyId, f64) {
        let made = edit.create_torus(TorusRequest::new(*f, 0.04, 0.01));
        let body = made.unwrap().into_result().unwrap().body();
        (body, 2.0 * PI * PI * 0.04 * 1e-4)
    }

    /// Closed, consistently oriented, and attributed in full.
    fn assert_attributed(part: &Part<'_>, body: &BodyId, meshed: &MeshedBody) {
        let mesh = meshed.mesh();
        assert_eq!(&mesh.body(), body);
        let mut uses: HashMap<(u32, u32), u32> = HashMap::new();
        for t in mesh.triangles() {
            for side in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                *uses.entry(side).or_default() += 1;
            }
        }
        for (&(a, b), &count) in &uses {
            assert!(count == 1 && uses.contains_key(&(b, a)));
        }

        let view = part.body(body.clone()).unwrap();
        let faces: Vec<FaceId> = view.faces().unwrap().collect();
        let ranges = mesh.face_triangle_ranges();
        assert_eq!(ranges.iter().map(|r| r.face()).collect::<Vec<_>>(), faces);
        let mut end = 0;
        for range in ranges.iter().map(FaceTriangleRange::range) {
            assert!(range.start == end && range.end > end);
            end = range.end;
        }
        assert_eq!(end, mesh.triangles().len());

        // Every edge has a polyline of mesh edges or is a seam.
        let edges: HashSet<EdgeId> = view.edges().unwrap().collect();
        let mut seen: HashSet<EdgeId> = meshed.seam_edges().iter().cloned().collect();
        for line in mesh.edge_polylines() {
            assert!(seen.insert(line.edge()));
            assert!(line.vertex_indices().len() >= 2);
            for pair in line.vertex_indices().windows(2) {
                assert!(uses.contains_key(&(pair[0], pair[1])));
            }
        }
        assert_eq!(seen, edges);
    }

    #[test]
    fn parts_and_primitives_mesh_from_coarse_to_fine() {
        type Builder = fn(&mut PartEdit<'_>, &Frame) -> (BodyId, f64);
        // Largest extent and builder.
        let cases: [(&str, f64, Builder); 7] = [
            ("flange", 0.12, flange),
            ("bracket", 0.08, bracket),
            ("shaft", 0.095, shaft),
            ("cylinder", 0.08, cylinder),
            ("frustum", 0.06, frustum),
            ("ball", 0.04, ball),
            ("torus", 0.1, ring),
        ];
        for (name, size, build) in cases {
            for frame in frames() {
                let mut session = Kernel::new().create_session();
                let part_id = session.create_part();
                let (body, volume) =
                    build(&mut session.edit_part(part_id.clone()).unwrap(), &frame);
                let part = session.part(part_id).unwrap();
                let mut last = f64::INFINITY;
                for relative in [1e-3, 1e-4, 1e-5, 1e-6] {
                    // Doubly curved solids need millions of triangles at the
                    // finest tolerance: left to optimized builds.
                    let round = matches!(name, "ball" | "torus");
                    if cfg!(debug_assertions) && round && relative < 5e-6 {
                        continue;
                    }
                    let chord = relative * size;
                    let request = MeshBodyRequest::new(body.clone(), MeshOptions::new(chord));
                    let outcome = part.mesh_body(request).unwrap().into_result().unwrap();
                    let meshed = outcome
                        .meshed()
                        .unwrap_or_else(|| panic!("{name} {chord}: {:?}", outcome.refusal()));
                    assert_attributed(&part, &body, meshed);
                    let error = (meshed.mesh().enclosed_volume() - volume).abs() / volume;
                    assert!(error < last && error < 60.0 * relative, "{name}: {error}");
                    last = error;
                }
            }
        }
    }

    #[test]
    fn block_mesh_has_twelve_triangles_and_refusals_are_typed() {
        let mut session = Kernel::new().create_session();
        let part_id = session.create_part();
        let other = session.create_part();
        let mut edit = session.edit_part(part_id.clone()).unwrap();
        let block = edit
            .create_block(BlockRequest::new(frames()[1], [1.0, 2.0, 3.0]))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let (torus, _) = ring(&mut edit, &Frame::world());
        let part = session.part(part_id).unwrap();
        let run = |body: &BodyId, options: MeshOptions| {
            part.mesh_body(MeshBodyRequest::new(body.clone(), options))
                .unwrap()
                .into_result()
                .unwrap()
        };

        let outcome = run(&block, MeshOptions::new(1e-9));
        let meshed = outcome.meshed().unwrap();
        assert_eq!(meshed.mesh().triangles().len(), 12);
        assert!(meshed.seam_edges().is_empty());
        assert_eq!(meshed.mesh().edge_polylines().len(), 12);
        assert_eq!(outcome, run(&block, MeshOptions::new(1e-9)));

        let refusal = |options| run(&torus, options).refusal().cloned().unwrap();
        for bad in [0.0, -1.0, f64::NAN] {
            assert_eq!(refusal(MeshOptions::new(bad)), MeshRefusal::InvalidOptions);
            let good = MeshOptions::new(1e-3);
            for options in [good.with_angle_tol(bad), good.with_max_edge_len(bad)] {
                assert_eq!(refusal(options), MeshRefusal::InvalidOptions);
            }
        }
        assert_eq!(
            refusal(MeshOptions::new(1e-5).with_max_triangles(50)),
            MeshRefusal::TriangleBudget { limit: 50 }
        );
        assert!(matches!(
            session
                .part(other)
                .unwrap()
                .mesh_body(MeshBodyRequest::new(block, MeshOptions::new(0.1))),
            Err(KernelError::WrongPart { .. })
        ));
    }

    #[test]
    fn tessellation_of_a_perforated_plate_stays_within_default_budgets() {
        let mut session = Kernel::new().create_session();
        let (part, body) = crate::solid::tests_large::perforated(&mut session, 12);
        let options = TessOptions {
            chord_tol: 1.0e-2,
            max_edge_len: None,
        };
        let mesh = session
            .part(part)
            .unwrap()
            .tessellate_body(TessellateBodyRequest::new(body, options))
            .unwrap()
            .into_result()
            .unwrap();
        crate::solid::tests_large::assert_faceted(&mesh, 12, 1.0e-2);
    }
}
