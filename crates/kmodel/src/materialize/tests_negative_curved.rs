//! Refusals for the curved classes: corrupted cones, spheres, tori, and
//! ellipses are refused with specific typed errors and leave the store
//! untouched.

use kcore::tolerance::Tolerances;
use kgeom::curve::{Circle, Ellipse};
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Sphere, Torus};
use ktopo::entity::{Body, Edge, Face, Fin, Loop, Sense, Vertex};
use ktopo::store::Store;

use super::tests_curved::{frames, half_frustum, local, plane, sphere_slab, torus_above};
use super::tests_ellipse::sliced_cylinder;
use super::tests_sphere_arcs::octant;
use super::tests_winding::Form;
use super::{MaterializeError, general, materialize_with_report};
use crate::brep::{Brep, BrepCurve, BrepSurface, FaceIx, VertexIx};
use crate::check::BrepCheckError;

const OFFSET: f64 = 1.0e-6;

fn census(store: &Store) -> [usize; 6] {
    [
        store.count::<Body>(),
        store.count::<Face>(),
        store.count::<Loop>(),
        store.count::<Fin>(),
        store.count::<Edge>(),
        store.count::<Vertex>(),
    ]
}

/// Lower through the public entry (and, with `general`, through the
/// general tier's own certification) into a store already holding a body;
/// on refusal the store's census must be unchanged.
fn lower(brep: &Brep, tier: bool) -> Result<(), MaterializeError> {
    let mut store = Store::new();
    ktopo::make::block(&mut store, &Frame::world(), [1.0, 1.0, 1.0]).unwrap();
    let mut transaction = store.transaction().unwrap();
    let before = census(transaction.store());
    let result = if tier {
        general::assemble(&mut transaction, brep, Tolerances::default().linear()).map(|_| ())
    } else {
        materialize_with_report(&mut transaction, brep, Tolerances::default()).map(|_| ())
    };
    if result.is_err() {
        assert_eq!(
            census(transaction.store()),
            before,
            "refusal touched the store"
        );
    }
    result
}

fn face_on(brep: &Brep, pick: impl Fn(&BrepSurface) -> bool) -> FaceIx {
    FaceIx(
        brep.faces
            .iter()
            .position(|face| pick(&brep.surfaces[face.surface.0]))
            .unwrap(),
    )
}

#[test]
fn edges_off_curved_surfaces_are_refused() {
    for frame in frames() {
        // Torus tube widened, sphere grown, cylinder under an ellipse grown.
        let mut torus = torus_above(&frame, 2.5, 0.75, 0.3);
        let index = face_on(&torus, |s| matches!(s, BrepSurface::Torus(_)));
        let surface = torus.faces[index.0].surface.0;
        let BrepSurface::Torus(t) = torus.surfaces[surface] else {
            unreachable!()
        };
        torus.surfaces[surface] = BrepSurface::Torus(
            Torus::new(*t.frame(), t.major_radius(), t.minor_radius() + OFFSET).unwrap(),
        );
        let mut sphere = sphere_slab(&frame, [0.6, 0.0, 0.8], 1.3, &[0.2]);
        let index_s = face_on(&sphere, |s| matches!(s, BrepSurface::Sphere(_)));
        let surface = sphere.faces[index_s.0].surface.0;
        let BrepSurface::Sphere(s) = sphere.surfaces[surface] else {
            unreachable!()
        };
        sphere.surfaces[surface] =
            BrepSurface::Sphere(Sphere::new(*s.frame(), s.radius() + OFFSET).unwrap());
        let mut ellipse = sliced_cylinder(&frame, 0.9, [(0.0, 0.0), (2.4, 0.5)]);
        let curve = ellipse
            .curves
            .iter()
            .position(|c| matches!(c, BrepCurve::Ellipse(_)))
            .unwrap();
        let BrepCurve::Ellipse(e) = ellipse.curves[curve] else {
            unreachable!()
        };
        ellipse.curves[curve] = BrepCurve::Ellipse(
            Ellipse::new(*e.frame(), e.major_radius() + OFFSET, e.minor_radius()).unwrap(),
        );
        for (brep, expected) in [
            (&torus, Some(index)),
            (&sphere, Some(index_s)),
            (&ellipse, None),
        ] {
            match lower(brep, false) {
                Err(MaterializeError::Check(BrepCheckError::EdgeOffSurface { face, .. })) => {
                    if let Some(expected) = expected {
                        assert_eq!(face, expected);
                    }
                }
                other => panic!("expected EdgeOffSurface, got {other:?}"),
            }
            assert!(matches!(
                lower(brep, true),
                Err(MaterializeError::EdgeOffSurface { .. })
            ));
        }
    }
}

#[test]
fn vertices_off_curved_carriers_are_refused() {
    for frame in frames() {
        let mut frustum = half_frustum(&frame, 2.0, 0.75, 2.5);
        frustum.vertices[0].point += frame.z() * OFFSET;
        let mut ball = octant(&frame, 1.2);
        let moved = VertexIx(1);
        ball.vertices[moved.0].point += (frame.x() + frame.y()) * OFFSET;
        for brep in [&frustum, &ball] {
            match lower(brep, false) {
                Err(MaterializeError::Check(BrepCheckError::VertexOffCarrier { .. })) => {}
                other => panic!("expected VertexOffCarrier, got {other:?}"),
            }
            assert!(matches!(
                lower(brep, true),
                Err(MaterializeError::VertexOffCurve { .. })
            ));
        }
    }
}

#[test]
fn wrong_face_senses_are_refused() {
    for frame in frames() {
        // A frustum band whose sense contradicts its rings' order.
        let mut frustum = crate::build::cone(&frame, 2.0, 0.5, 3.0).unwrap();
        let band = face_on(&frustum, |s| matches!(s, BrepSurface::Cone(_)));
        frustum.faces[band.0].sense = Sense::Reversed;
        assert!(
            matches!(lower(&frustum, false), Err(MaterializeError::Check(BrepCheckError::FaceAreaNotPositive(face))) if face == band),
            "{:?}",
            lower(&frustum, false)
        );
        // The general tier's own planner (without the orientation gate)
        // refuses the contradicting ring order as well.
        assert!(
            matches!(lower(&frustum, true), Err(MaterializeError::ChartLayout { face, .. }) if face == band),
            "{:?}",
            lower(&frustum, true)
        );
        // A whole sphere and a whole torus facing inward as exterior shells.
        for mut closed in [
            crate::build::sphere(&frame, 1.5).unwrap(),
            crate::build::torus(&frame, 3.0, 0.75).unwrap(),
        ] {
            closed.faces[0].sense = Sense::Reversed;
            assert!(
                matches!(
                    lower(&closed, false),
                    Err(MaterializeError::Check(BrepCheckError::ShellVolumeSign {
                        solid: 0,
                        shell: 0
                    }))
                ),
                "{:?}",
                lower(&closed, false)
            );
            assert!(
                matches!(
                    lower(&closed, true),
                    Err(MaterializeError::FaceSense {
                        face: FaceIx(0),
                        ..
                    })
                ),
                "{:?}",
                lower(&closed, true)
            );
        }
    }
}

#[test]
fn cone_faces_reaching_the_apex_are_refused() {
    for frame in frames() {
        // A solid cone closed at its tip: the lateral face's only loop is
        // the base ring, so it contains the apex.
        let mut form = Form::default();
        let (radius, height) = (1.0, 2.0);
        let carrier = local(&frame, [0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
        let cone = form.surface(BrepSurface::Cone(
            Cone::new(carrier, radius, kcore::math::atan(radius / height)).unwrap(),
        ));
        let base = form.curve(BrepCurve::Circle(Circle::new(frame, radius).unwrap()));
        let base = form.ring(base);
        let lateral = form.face(cone, Sense::Forward, &[&[(base, Sense::Forward)]]);
        let disc = plane(&mut form, frame);
        form.face(disc, Sense::Reversed, &[&[(base, Sense::Reversed)]]);
        let tip = form.solid();
        match lower(&tip, false) {
            Err(MaterializeError::Check(BrepCheckError::ConeFaceApex(face))) => {
                assert_eq!(face, lateral);
            }
            other => panic!("expected ConeFaceApex, got {other:?}"),
        }
    }
}

#[test]
fn open_curved_shells_are_refused() {
    for frame in frames() {
        for mut brep in [
            torus_above(&frame, 2.5, 0.75, 0.3),
            sphere_slab(&frame, [0.0, 0.0, 1.0], 1.0, &[-0.2, 0.4]),
            octant(&frame, 1.0),
        ] {
            // Drop the last face (last in the table and in the shell).
            let removed = brep.solids[0].outer.faces.pop().unwrap();
            assert_eq!(removed.0, brep.faces.len() - 1);
            brep.faces.pop();
            match lower(&brep, false) {
                Err(MaterializeError::Check(BrepCheckError::EdgeUseCount { .. })) => {}
                other => panic!("expected EdgeUseCount, got {other:?}"),
            }
        }
    }
}

/// A spherical cap whose sphere face alone is flipped has no local
/// contradiction (the face becomes the complementary region with inward
/// normal): its shell then integrates to the cap volume minus the ball's,
/// which is negative, and the orientation gate refuses it before any
/// allocation.
#[test]
fn an_inside_out_cap_is_refused_before_allocation() {
    for frame in frames() {
        let mut brep = sphere_slab(&frame, [0.6, 0.0, 0.8], 1.3, &[0.2]);
        let face = face_on(&brep, |s| matches!(s, BrepSurface::Sphere(_)));
        brep.faces[face.0].sense = Sense::Reversed;
        assert!(
            matches!(
                lower(&brep, false),
                Err(MaterializeError::Check(BrepCheckError::ShellVolumeSign {
                    solid: 0,
                    shell: 0
                }))
            ),
            "{:?}",
            lower(&brep, false)
        );
    }
}
