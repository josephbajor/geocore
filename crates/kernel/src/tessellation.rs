//! Facade-safe, operation-accounted whole-body tessellation.

use core::ops::Range;

use kcore::operation::OperationScope;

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
