//! Read-only geometry identity and stable metadata views.

use kgeom::frame::Frame;
use kgeom::vec::{Point3, Vec3};
use kgraph::{
    Curve2dDescriptor, CurveDescriptor, GeometryDependencies, SurfaceDescriptor,
    VerifiedIntersectionCarrier,
};
use ktopo::store::Store;

use crate::{CurveId, GeometryClassKey, PcurveId, SurfaceId};

/// Plain-value definition of a curve whose exact carrier is elementary.
///
/// The value is a facade-owned copy; it exposes no graph descriptor or handle.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum AnalyticCurve {
    /// Straight line `P(t) = origin + t * direction`, parameterized by arc
    /// length.
    Line {
        /// Point at parameter zero.
        origin: Point3,
        /// Unit direction of increasing parameter.
        direction: Vec3,
    },
    /// Circle `P(t) = o + r (cos t * X + sin t * Y)` in the frame's xy plane.
    Circle {
        /// Positioning frame; the circle is centered at its origin.
        frame: Frame,
        /// Radius.
        radius: f64,
    },
    /// Ellipse `P(t) = o + a cos t * X + b sin t * Y` in the frame's xy plane.
    Ellipse {
        /// Positioning frame; the ellipse is centered at its origin.
        frame: Frame,
        /// Semi-axis along the frame's x axis.
        major_radius: f64,
        /// Semi-axis along the frame's y axis.
        minor_radius: f64,
    },
}

/// Plain-value definition of an elementary surface.
///
/// The value is a facade-owned copy; it exposes no graph descriptor or handle.
/// Parameterizations match [`crate::Part::evaluate_surface`].
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum AnalyticSurface {
    /// Plane `P(u, v) = o + u * X + v * Y` with natural normal `Z`.
    Plane {
        /// Positioning frame.
        frame: Frame,
    },
    /// Cylinder `P(u, v) = o + r (cos u * X + sin u * Y) + v * Z`.
    Cylinder {
        /// Positioning frame; the axis is its z axis.
        frame: Frame,
        /// Radius.
        radius: f64,
    },
    /// Cone about the frame's z axis.
    Cone {
        /// Positioning frame; the axis is its z axis.
        frame: Frame,
        /// Cross-section radius in the frame's xy plane.
        radius: f64,
        /// Angle between the axis and the rulings, in radians.
        half_angle: f64,
    },
    /// Sphere centered at the frame origin.
    Sphere {
        /// Positioning frame.
        frame: Frame,
        /// Radius.
        radius: f64,
    },
    /// Torus about the frame's z axis.
    Torus {
        /// Positioning frame; the axis is its z axis.
        frame: Frame,
        /// Distance from the axis to the tube center.
        major_radius: f64,
        /// Tube radius.
        minor_radius: f64,
    },
}

fn direct_dependency_count(node: &impl GeometryDependencies) -> usize {
    let mut count = 0;
    node.visit_dependencies(&mut |_| count += 1);
    count
}

/// Read-only metadata view of one authoritative 3D curve graph node.
pub struct CurveView<'part> {
    store: &'part Store,
    id: CurveId,
}

impl<'part> CurveView<'part> {
    pub(crate) fn new(store: &'part Store, id: CurveId) -> Self {
        Self { store, id }
    }

    fn node(&self) -> &CurveDescriptor {
        self.store
            .geometry()
            .curve(self.id.raw())
            .expect("an immutable validated curve view remains live")
    }

    /// Opaque curve identity.
    pub fn id(&self) -> CurveId {
        self.id.clone()
    }

    /// Stable F1 class identity.
    pub fn class_key(&self) -> GeometryClassKey {
        self.node().class_key()
    }

    /// Number of direct procedural dependencies.
    ///
    /// The accessor remains metadata-only and does not expose graph
    /// descriptors or dependency handles.
    pub fn direct_dependency_count(&self) -> usize {
        direct_dependency_count(self.node())
    }

    /// Elementary definition of this curve, when its exact carrier is a
    /// line, circle, or ellipse.
    ///
    /// A verified intersection branch reports its retained exact carrier, so
    /// edges created by Boolean operations answer like authored edges.
    /// Spline and procedural curves return `None`.
    pub fn analytic(&self) -> Option<AnalyticCurve> {
        let line = |line: &kgeom::curve::Line| AnalyticCurve::Line {
            origin: line.origin(),
            direction: line.dir(),
        };
        let circle = |circle: &kgeom::curve::Circle| AnalyticCurve::Circle {
            frame: *circle.frame(),
            radius: circle.radius(),
        };
        match self.node() {
            CurveDescriptor::Line(value) => Some(line(value)),
            CurveDescriptor::Circle(value) => Some(circle(value)),
            CurveDescriptor::Ellipse(value) => Some(AnalyticCurve::Ellipse {
                frame: *value.frame(),
                major_radius: value.major_radius(),
                minor_radius: value.minor_radius(),
            }),
            CurveDescriptor::Intersection(value) => match value.carrier() {
                VerifiedIntersectionCarrier::Line(carrier) => Some(line(&carrier)),
                VerifiedIntersectionCarrier::Circle(carrier) => Some(circle(&carrier)),
            },
            _ => None,
        }
    }
}

/// Read-only metadata view of one authoritative surface graph node.
pub struct SurfaceView<'part> {
    store: &'part Store,
    id: SurfaceId,
}

impl<'part> SurfaceView<'part> {
    pub(crate) fn new(store: &'part Store, id: SurfaceId) -> Self {
        Self { store, id }
    }

    fn node(&self) -> &SurfaceDescriptor {
        self.store
            .geometry()
            .surface(self.id.raw())
            .expect("an immutable validated surface view remains live")
    }

    /// Opaque surface identity.
    pub fn id(&self) -> SurfaceId {
        self.id.clone()
    }

    /// Stable F1 class identity.
    pub fn class_key(&self) -> GeometryClassKey {
        self.node().class_key()
    }

    /// Number of direct procedural dependencies.
    pub fn direct_dependency_count(&self) -> usize {
        direct_dependency_count(self.node())
    }

    /// Basis surface for a constant-normal offset, or `None` for leaf
    /// surfaces.
    ///
    /// The returned ID resolves the existing graph node; no descriptor or
    /// facade mirror is allocated.
    pub fn offset_basis(&self) -> Option<SurfaceId> {
        self.node()
            .as_offset()
            .map(|offset| SurfaceId::new(self.id.part().clone(), offset.basis()))
    }

    /// Signed offset distance for a constant-normal offset surface.
    pub fn signed_offset_distance(&self) -> Option<f64> {
        self.node()
            .as_offset()
            .map(|offset| offset.signed_distance())
    }

    /// Elementary definition of this surface, when it is a plane, cylinder,
    /// cone, sphere, or torus. Spline and offset surfaces return `None`.
    pub fn analytic(&self) -> Option<AnalyticSurface> {
        match self.node() {
            SurfaceDescriptor::Plane(value) => Some(AnalyticSurface::Plane {
                frame: *value.frame(),
            }),
            SurfaceDescriptor::Cylinder(value) => Some(AnalyticSurface::Cylinder {
                frame: *value.frame(),
                radius: value.radius(),
            }),
            SurfaceDescriptor::Cone(value) => Some(AnalyticSurface::Cone {
                frame: *value.frame(),
                radius: value.radius(),
                half_angle: value.half_angle(),
            }),
            SurfaceDescriptor::Sphere(value) => Some(AnalyticSurface::Sphere {
                frame: *value.frame(),
                radius: value.radius(),
            }),
            SurfaceDescriptor::Torus(value) => Some(AnalyticSurface::Torus {
                frame: *value.frame(),
                major_radius: value.major_radius(),
                minor_radius: value.minor_radius(),
            }),
            _ => None,
        }
    }
}

/// Read-only metadata view of one authoritative parameter-space curve node.
pub struct PcurveView<'part> {
    store: &'part Store,
    id: PcurveId,
}

impl<'part> PcurveView<'part> {
    pub(crate) fn new(store: &'part Store, id: PcurveId) -> Self {
        Self { store, id }
    }

    fn node(&self) -> &Curve2dDescriptor {
        self.store
            .geometry()
            .curve2d(self.id.raw())
            .expect("an immutable validated pcurve view remains live")
    }

    /// Opaque pcurve identity.
    pub fn id(&self) -> PcurveId {
        self.id.clone()
    }

    /// Stable F1 class identity.
    pub fn class_key(&self) -> GeometryClassKey {
        self.node().class_key()
    }

    /// Number of direct procedural dependencies.
    ///
    /// The accessor does not expose graph descriptors or dependency handles.
    pub fn direct_dependency_count(&self) -> usize {
        direct_dependency_count(self.node())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BodyId, EntityKind, Error, Kernel, PartId, Session};
    use kgeom::curve::Line;
    use kgeom::curve2d::Line2d;
    use kgeom::frame::Frame;
    use kgeom::surface::Plane;
    use kgeom::vec::{Point2, Point3, Vec2, Vec3};
    use kgraph::OffsetSurfaceDescriptor;
    use ktopo::geom::{Curve2dGeom, CurveGeom, SurfaceGeom};

    const OFFSET_DISTANCE: f64 = 0.25;

    fn add_offset_sheet(session: &mut Session, part: &PartId) -> BodyId {
        let mut edit = session.edit_part(part.clone()).unwrap();
        let store = edit.store_mut_for_test();
        let world = Frame::world();
        let translated = Frame::new(
            world.origin() + Vec3::new(0.0, 0.0, OFFSET_DISTANCE),
            world.z(),
            world.x(),
        )
        .unwrap();
        let raw_body = ktopo::make::planar_sheet(
            store,
            &translated,
            &[
                Point2::new(-1.0, -1.0),
                Point2::new(1.0, -1.0),
                Point2::new(1.0, 1.0),
                Point2::new(-1.0, 1.0),
            ],
        )
        .unwrap();
        let raw_face = store.faces_of_body(raw_body).unwrap()[0];
        let old_surface = store.get(raw_face).unwrap().surface;

        let mut transaction = store.transaction().unwrap();
        {
            let mut assembly = transaction.assembly();
            let basis = assembly
                .insert_surface(SurfaceGeom::Plane(Plane::new(Frame::world())))
                .unwrap();
            let offset = assembly
                .insert_surface(OffsetSurfaceDescriptor::new(basis, OFFSET_DISTANCE).into())
                .unwrap();
            assembly.get_mut(raw_face).unwrap().surface = offset;
            assembly.remove_surface(old_surface).unwrap();
        }
        transaction.commit_checked_body(raw_body).unwrap();
        BodyId::new(part.clone(), raw_body)
    }

    #[test]
    fn topology_attachments_share_facade_geometry_identity_and_iteration_is_stable() {
        let mut session = Kernel::new().create_session();
        let part_id = session.create_part();
        let body_id = add_offset_sheet(&mut session, &part_id);
        let part = session.part(part_id).unwrap();

        let curves = part.curves().collect::<Vec<_>>();
        let surfaces = part.surfaces().collect::<Vec<_>>();
        let pcurves = part.pcurves().collect::<Vec<_>>();
        assert_eq!(part.curves().len(), curves.len());
        assert_eq!(part.surfaces().len(), surfaces.len());
        assert_eq!(part.pcurves().len(), pcurves.len());
        assert_eq!(part.curves().collect::<Vec<_>>(), curves);
        assert_eq!(part.surfaces().collect::<Vec<_>>(), surfaces);
        assert_eq!(part.pcurves().collect::<Vec<_>>(), pcurves);

        let faces = part
            .body(body_id.clone())
            .unwrap()
            .faces()
            .unwrap()
            .collect::<Vec<_>>();
        assert_eq!(faces.len(), 1);
        let offset_id = part.face(faces[0].clone()).unwrap().surface();
        assert!(surfaces.contains(&offset_id));
        let offset = part.surface(offset_id.clone()).unwrap();
        assert_eq!(offset.id(), offset_id);
        assert_eq!(offset.class_key().as_str(), "kernel.surface.offset.v1");
        assert_eq!(offset.direct_dependency_count(), 1);
        assert_eq!(offset.signed_offset_distance(), Some(OFFSET_DISTANCE));

        let basis_id = offset.offset_basis().unwrap();
        assert!(surfaces.contains(&basis_id));
        let basis = part.surface(basis_id.clone()).unwrap();
        assert_eq!(basis.id(), basis_id);
        assert_eq!(basis.class_key().as_str(), "kernel.surface.plane.v1");
        assert_eq!(basis.direct_dependency_count(), 0);
        assert_eq!(basis.offset_basis(), None);

        for edge_id in part.body(body_id).unwrap().edges().unwrap() {
            let curve_id = part.edge(edge_id).unwrap().curve().unwrap();
            assert!(curves.contains(&curve_id));
            let curve = part.curve(curve_id.clone()).unwrap();
            assert_eq!(curve.id(), curve_id);
            assert_eq!(curve.class_key().as_str(), "kernel.curve.line.v1");
            assert_eq!(curve.direct_dependency_count(), 0);
        }
        for face_id in faces {
            for loop_id in part.face(face_id).unwrap().loops() {
                for fin_id in part.loop_(loop_id).unwrap().fins() {
                    let pcurve_id = part.fin(fin_id).unwrap().pcurve().unwrap();
                    assert!(pcurves.contains(&pcurve_id));
                    let pcurve = part.pcurve(pcurve_id.clone()).unwrap();
                    assert_eq!(pcurve.id(), pcurve_id);
                    assert_eq!(pcurve.class_key().as_str(), "kernel.curve2d.line.v1");
                    assert_eq!(pcurve.direct_dependency_count(), 0);
                }
            }
        }
    }

    #[test]
    fn wrong_part_is_rejected_before_an_equal_graph_handle_can_resolve() {
        let mut session = Kernel::new().create_session();
        let first = session.create_part();
        let second = session.create_part();
        let first_surface = {
            let mut edit = session.edit_part(first.clone()).unwrap();
            let raw = edit
                .store_mut_for_test()
                .insert_surface(SurfaceGeom::Plane(Plane::new(Frame::world())))
                .unwrap();
            SurfaceId::new(first.clone(), raw)
        };
        let second_surface = {
            let mut edit = session.edit_part(second.clone()).unwrap();
            let raw = edit
                .store_mut_for_test()
                .insert_surface(SurfaceGeom::Plane(Plane::new(Frame::world())))
                .unwrap();
            SurfaceId::new(second.clone(), raw)
        };
        assert_eq!(first_surface.raw(), second_surface.raw());

        assert!(matches!(
            session.part(second.clone()).unwrap().surface(first_surface),
            Err(Error::WrongPart { expected, actual })
                if expected == second && actual == first
        ));
    }

    #[test]
    fn removed_graph_identities_are_reported_as_stale_by_kind() {
        let mut session = Kernel::new().create_session();
        let part_id = session.create_part();
        let (curve_id, surface_id, pcurve_id) = {
            let mut edit = session.edit_part(part_id.clone()).unwrap();
            let store = edit.store_mut_for_test();
            let curve = store
                .insert_curve(CurveGeom::Line(
                    Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
                ))
                .unwrap();
            let surface = store
                .insert_surface(SurfaceGeom::Plane(Plane::new(Frame::world())))
                .unwrap();
            let pcurve = store
                .insert_pcurve(Curve2dGeom::Line(
                    Line2d::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
                ))
                .unwrap();
            let ids = (
                CurveId::new(part_id.clone(), curve),
                SurfaceId::new(part_id.clone(), surface),
                PcurveId::new(part_id.clone(), pcurve),
            );
            let mut transaction = store.transaction().unwrap();
            {
                let mut assembly = transaction.assembly();
                assembly.remove_curve(curve).unwrap();
                assembly.remove_surface(surface).unwrap();
                assembly.remove_pcurve(pcurve).unwrap();
            }
            transaction.commit_checked(&[]).unwrap();
            ids
        };

        let part = session.part(part_id).unwrap();
        assert!(matches!(
            part.curve(curve_id),
            Err(Error::StaleEntity {
                kind: EntityKind::Curve
            })
        ));
        assert!(matches!(
            part.surface(surface_id),
            Err(Error::StaleEntity {
                kind: EntityKind::Surface
            })
        ));
        assert!(matches!(
            part.pcurve(pcurve_id),
            Err(Error::StaleEntity {
                kind: EntityKind::Pcurve
            })
        ));
    }
}

#[cfg(test)]
mod analytic_tests {
    use super::{AnalyticCurve, AnalyticSurface};
    use crate::{
        BlockRequest, BooleanBodiesRequest, BooleanOperation, BooleanOutcome, BooleanResult,
        CylinderRequest, Frame, Kernel, Point3, Vec3,
    };

    fn distance_to_line(point: Point3, origin: Point3, direction: Vec3) -> f64 {
        (point - origin).cross(direction).norm()
    }

    #[test]
    fn cylinder_faces_and_rings_report_their_authored_definitions() {
        let mut session = Kernel::new().create_session();
        let part = session.create_part();
        let frame = Frame::new(
            Point3::new(1.0, 2.0, 3.0),
            Vec3::new(0.0, 0.6, 0.8),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let body = session
            .edit_part(part.clone())
            .unwrap()
            .create_cylinder(CylinderRequest::new(frame, 0.75, 4.0))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let part = session.part(part).unwrap();
        let view = part.body(body).unwrap();

        let mut cylinders = 0;
        let mut planes = 0;
        for face in view.faces().unwrap() {
            let surface = part.face(face).unwrap().surface();
            match part.surface(surface).unwrap().analytic().unwrap() {
                AnalyticSurface::Cylinder {
                    frame: actual,
                    radius,
                } => {
                    cylinders += 1;
                    assert_eq!(radius, 0.75);
                    // The axis is the authored line regardless of base origin.
                    assert!(actual.z().cross(frame.z()).norm() < 1e-15);
                    assert!(distance_to_line(actual.origin(), frame.origin(), frame.z()) < 1e-12);
                }
                AnalyticSurface::Plane { frame: actual } => {
                    planes += 1;
                    assert!(actual.z().cross(frame.z()).norm() < 1e-15);
                }
                other => panic!("unexpected surface class: {other:?}"),
            }
        }
        assert_eq!((cylinders, planes), (1, 2));

        let mut rings = 0;
        for edge in view.edges().unwrap() {
            let curve = part.edge(edge).unwrap().curve().unwrap();
            let AnalyticCurve::Circle {
                frame: actual,
                radius,
            } = part.curve(curve).unwrap().analytic().unwrap()
            else {
                panic!("a finite cylinder is bounded by circles");
            };
            rings += 1;
            assert_eq!(radius, 0.75);
            assert!(distance_to_line(actual.origin(), frame.origin(), frame.z()) < 1e-12);
        }
        assert_eq!(rings, 2);
    }

    #[test]
    fn boolean_result_edges_report_lines_through_their_own_vertices() {
        let mut session = Kernel::new().create_session();
        let part = session.create_part();
        let mut edit = session.edit_part(part.clone()).unwrap();
        let plate = edit
            .create_block(BlockRequest::new(Frame::world(), [10.0, 8.0, 2.0]))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let boss = edit
            .create_block(BlockRequest::new(
                Frame::world().with_origin(Point3::new(1.0, 1.0, 1.5)),
                [2.0, 2.0, 2.0],
            ))
            .unwrap()
            .into_result()
            .unwrap()
            .body();
        let outcome = edit
            .boolean_bodies(BooleanBodiesRequest::new(
                BooleanOperation::Unite,
                plate,
                boss,
            ))
            .unwrap()
            .into_result()
            .unwrap();
        let BooleanOutcome::Success(BooleanResult::Created(created)) = outcome else {
            panic!("overlapping block union is a supported planar Boolean");
        };
        let result = created.bodies()[0].clone();
        let part = session.part(part).unwrap();
        let view = part.body(result).unwrap();

        let mut edges = 0;
        for edge in view.edges().unwrap() {
            let edge = part.edge(edge).unwrap();
            let AnalyticCurve::Line { origin, direction } = part
                .curve(edge.curve().unwrap())
                .unwrap()
                .analytic()
                .unwrap()
            else {
                panic!("a planar Boolean result is bounded by lines");
            };
            assert!((direction.norm() - 1.0).abs() < 1e-15);
            for vertex in edge.vertices().into_iter().flatten() {
                let position = part.vertex(vertex).unwrap().position().unwrap();
                assert!(distance_to_line(position, origin, direction) < 1e-12);
            }
            edges += 1;
        }
        assert!(
            edges >= 24,
            "a stepped union has at least 24 edges: {edges}"
        );
        for face in view.faces().unwrap() {
            let surface = part.face(face).unwrap().surface();
            assert!(matches!(
                part.surface(surface).unwrap().analytic(),
                Some(AnalyticSurface::Plane { .. })
            ));
        }
    }
}
