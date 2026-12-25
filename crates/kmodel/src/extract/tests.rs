//! Extraction acceptance of verified-intersection edges and typed refusals.

use kgeom::frame::Frame;
use kgeom::vec::{Point2, Point3};
use ktopo::entity::{BodyId, BodyKind};
use ktopo::geom::{CurveGeom, SurfaceGeom};
use ktopo::planar::{
    PlanarFacePlaneBinding, PlanarSolidFace, PlanarSolidInput, PlanarSolidVertex, PlanarVertexKey,
};
use ktopo::store::Store;

use super::{ExtractError, extract_solid};
use crate::materialize::tests::{counts, round_trip};

/// A unit-cube planar solid whose faces and edges are bound to the surfaces
/// of an existing block, so its edges are verified Plane/Plane intersections.
fn semantic_cube(store: &mut Store) -> BodyId {
    let source = ktopo::make::block(store, &Frame::world(), [2.0, 2.0, 2.0]).unwrap();
    let surfaces: Vec<_> = store
        .faces_of_body(source)
        .unwrap()
        .into_iter()
        .map(|face| store.get(face).unwrap().surface)
        .collect();
    let corner = |i: usize| {
        Point3::new(
            if i & 1 == 0 { -1.0 } else { 1.0 },
            if i & 2 == 0 { -1.0 } else { 1.0 },
            if i & 4 == 0 { -1.0 } else { 1.0 },
        )
    };
    let rings: [[usize; 4]; 6] = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    // The support of a ring is the block surface whose plane contains it
    // with the ring's outward normal.
    let support = |ring: &[usize; 4], store: &Store| {
        let [a, b, c] = [corner(ring[0]), corner(ring[1]), corner(ring[2])];
        let normal = (b - a).cross(c - b);
        surfaces
            .iter()
            .copied()
            .find(|surface| {
                let SurfaceGeom::Plane(plane) = store.surface(*surface).unwrap() else {
                    return false;
                };
                let frame = plane.frame();
                frame.z().cross(normal).norm() == 0.0 && (a - frame.origin()).dot(frame.z()) == 0.0
            })
            .unwrap()
    };
    let supports: Vec<_> = rings.iter().map(|ring| support(ring, store)).collect();
    let faces = rings
        .iter()
        .enumerate()
        .map(|(face, ring)| {
            let carriers = (0..4)
                .map(|k| {
                    let (a, b) = (ring[k], ring[(k + 1) % 4]);
                    let other = rings
                        .iter()
                        .enumerate()
                        .position(|(index, candidate)| {
                            index != face
                                && (0..4).any(|j| {
                                    let (c, d) = (candidate[j], candidate[(j + 1) % 4]);
                                    (a, b) == (d, c)
                                })
                        })
                        .unwrap();
                    supports[other]
                })
                .collect();
            PlanarSolidFace::new(
                ring.iter()
                    .map(|&i| PlanarVertexKey::new(i as u64))
                    .collect(),
            )
            .with_plane_binding(PlanarFacePlaneBinding::new(supports[face], carriers))
        })
        .collect();
    let vertices = (0..8)
        .map(|i| PlanarSolidVertex::new(PlanarVertexKey::new(i as u64), corner(i)))
        .collect();
    let mut transaction = store.transaction().unwrap();
    let output = transaction
        .assemble_planar_solid(&PlanarSolidInput::new(vertices, faces))
        .unwrap();
    let body = output.body();
    transaction.commit_checked(&[body]).unwrap();
    body
}

#[test]
fn verified_intersection_edges_extract_and_round_trip() {
    let mut store = Store::new();
    let body = semantic_cube(&mut store);
    let intersections = store
        .edges_of_body(body)
        .unwrap()
        .into_iter()
        .filter(|edge| {
            let curve = store.get(*edge).unwrap().curve.unwrap();
            matches!(store.curve(curve).unwrap(), CurveGeom::Intersection(_))
        })
        .count();
    assert_eq!(
        intersections, 12,
        "oracle edges must be Intersection descriptors"
    );
    let brep = extract_solid(&store, body).unwrap();
    assert_eq!(
        (brep.faces.len(), brep.edges.len(), brep.vertices.len()),
        (6, 12, 8)
    );
    // Shared store geometry stays shared: six supports, twelve carriers.
    assert_eq!((brep.surfaces.len(), brep.curves.len()), (6, 12));
    let copy = round_trip(&mut store, body);
    assert_eq!(counts(&store, copy), (6, 12, 8));
}

#[test]
fn unsupported_bodies_are_refused_with_typed_errors() {
    let mut store = Store::new();
    let frame = Frame::world();
    let cone = ktopo::make::cone(&mut store, &frame, 1.0, 0.5, 1.0).unwrap();
    let sphere = ktopo::make::sphere(&mut store, &frame, 1.0).unwrap();
    let torus = ktopo::make::torus(&mut store, &frame, 2.0, 0.5).unwrap();
    for body in [cone, sphere, torus] {
        assert!(
            matches!(
                extract_solid(&store, body),
                Err(ExtractError::UnsupportedSurface(_))
            ),
            "{:?}",
            extract_solid(&store, body)
        );
    }
    let square = [
        Point2::new(0.0, 0.0),
        Point2::new(1.0, 0.0),
        Point2::new(1.0, 1.0),
        Point2::new(0.0, 1.0),
    ];
    let sheet = ktopo::make::planar_sheet(&mut store, &frame, &square).unwrap();
    assert_eq!(
        extract_solid(&store, sheet),
        Err(ExtractError::NotSolid(BodyKind::Sheet))
    );
}
