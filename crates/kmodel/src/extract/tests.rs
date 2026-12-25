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
fn curved_primitives_extract_and_other_bodies_are_refused() {
    let mut store = Store::new();
    let frame = Frame::world();
    let cone = ktopo::make::cone(&mut store, &frame, 1.0, 0.5, 1.0).unwrap();
    let sphere = ktopo::make::sphere(&mut store, &frame, 1.0).unwrap();
    let torus = ktopo::make::torus(&mut store, &frame, 2.0, 0.5).unwrap();
    // Cone: two discs and a band of two rings; sphere and torus: one face
    // without loops.
    for (body, faces) in [(cone, 3), (sphere, 1), (torus, 1)] {
        let brep = extract_solid(&store, body).unwrap();
        assert_eq!(brep.faces.len(), faces);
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

/// `(curve, bounds, [start, end])` of one assembled edge.
type EdgeSpec = (usize, Option<(f64, f64)>, [Option<usize>; 2]);
/// `(surface, sense, loops of (edge, sense))` of one assembled face.
type FaceSpec = (
    usize,
    ktopo::entity::Sense,
    Vec<Vec<(usize, ktopo::entity::Sense)>>,
);

/// One-shell solid body assembled directly: `faces` lists
/// `(surface, sense, loops)` with each loop a list of `(edge, sense)`;
/// fins carry no pcurves (legal leaf topology, the store inverts).
fn assemble_solid(
    store: &mut Store,
    surfaces: Vec<SurfaceGeom>,
    curves: Vec<CurveGeom>,
    points: &[Point3],
    edges: &[EdgeSpec],
    faces: &[FaceSpec],
) -> BodyId {
    use ktopo::entity::{Body, Edge, Face, Fin, Loop, Region, RegionKind, Shell, Vertex};
    let mut transaction = store.transaction().unwrap();
    let body = {
        let mut a = transaction.assembly();
        let body = a.add(Body {
            kind: BodyKind::Solid,
            regions: Vec::new(),
        });
        let void = a.add(Region {
            body,
            kind: RegionKind::Void,
            shells: Vec::new(),
        });
        let region = a.add(Region {
            body,
            kind: RegionKind::Solid,
            shells: Vec::new(),
        });
        a.get_mut(body).unwrap().regions = vec![void, region];
        let shell = a.add(Shell {
            region,
            faces: Vec::new(),
            edges: Vec::new(),
            vertex: None,
        });
        a.get_mut(region).unwrap().shells.push(shell);
        let surfaces: Vec<_> = surfaces
            .into_iter()
            .map(|s| a.insert_surface(s).unwrap())
            .collect();
        let curves: Vec<_> = curves
            .into_iter()
            .map(|c| a.insert_curve(c).unwrap())
            .collect();
        let vertices: Vec<_> = points
            .iter()
            .map(|&p| {
                let point = a.add(p);
                a.add(Vertex {
                    point,
                    tolerance: None,
                })
            })
            .collect();
        let edge_ids: Vec<_> = edges
            .iter()
            .map(|&(curve, bounds, ends)| {
                a.add(Edge {
                    curve: Some(curves[curve]),
                    vertices: ends.map(|v| v.map(|v| vertices[v])),
                    bounds,
                    fins: Vec::new(),
                    tolerance: None,
                })
            })
            .collect();
        for (surface, sense, loops) in faces {
            let face = a.add(Face {
                shell,
                loops: Vec::new(),
                surface: surfaces[*surface],
                sense: *sense,
                domain: None,
                tolerance: None,
            });
            a.get_mut(shell).unwrap().faces.push(face);
            for uses in loops {
                let lp = a.add(Loop {
                    face,
                    fins: Vec::new(),
                });
                a.get_mut(face).unwrap().loops.push(lp);
                let mut fins = Vec::new();
                for &(edge, sense) in uses {
                    let fin = a.add(Fin {
                        parent: lp,
                        edge: edge_ids[edge],
                        sense,
                        pcurve: None,
                    });
                    a.get_mut(edge_ids[edge]).unwrap().fins.push(fin);
                    fins.push(fin);
                }
                a.get_mut(lp).unwrap().fins = fins;
            }
        }
        body
    };
    transaction.commit_checked(&[body]).unwrap();
    body
}

#[test]
fn seams_and_closed_edges_normalize_to_rings_and_closed_faces() {
    use core::f64::consts::{FRAC_PI_2, TAU};
    use kgeom::curve::{Circle, Line};
    use kgeom::surface::{Cylinder, Plane, Sphere};
    use kgeom::vec::Vec3;
    use ktopo::entity::Sense::{Forward, Reversed};
    let mut store = Store::new();
    let world = Frame::world();
    let (r, h) = (0.75, 2.0);
    let top = Frame::new(
        Point3::new(0.0, 0.0, h),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    // A seamed cylinder: two closed circle edges with one vertex each and a
    // ruling seam the band uses in both directions.
    let cylinder = assemble_solid(
        &mut store,
        vec![
            SurfaceGeom::Cylinder(Cylinder::new(world, r).unwrap()),
            SurfaceGeom::Plane(Plane::new(world)),
            SurfaceGeom::Plane(Plane::new(top)),
        ],
        vec![
            CurveGeom::Circle(Circle::new(world, r).unwrap()),
            CurveGeom::Circle(Circle::new(top, r).unwrap()),
            CurveGeom::Line(Line::new(Point3::new(r, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap()),
        ],
        &[Point3::new(r, 0.0, 0.0), Point3::new(r, 0.0, h)],
        &[
            (0, Some((0.0, TAU)), [Some(0), Some(0)]),
            (1, Some((0.0, TAU)), [Some(1), Some(1)]),
            (2, Some((0.0, h)), [Some(0), Some(1)]),
        ],
        &[
            (
                0,
                Forward,
                vec![vec![
                    (0, Forward),
                    (2, Forward),
                    (1, Reversed),
                    (2, Reversed),
                ]],
            ),
            (1, Reversed, vec![vec![(0, Reversed)]]),
            (2, Forward, vec![vec![(1, Forward)]]),
        ],
    );
    let brep = extract_solid(&store, cylinder).unwrap();
    assert_eq!(
        (brep.faces.len(), brep.edges.len(), brep.vertices.len()),
        (3, 2, 0)
    );
    assert!(
        brep.edges
            .iter()
            .all(|e| matches!(e.span, crate::brep::EdgeSpan::Ring))
    );
    assert_eq!(brep.faces[0].loops.len(), 2);
    let mut transaction = store.transaction().unwrap();
    let copy = crate::materialize::materialize(
        &mut transaction,
        &brep,
        kcore::tolerance::Tolerances::default(),
    )
    .unwrap()[0];
    transaction.commit_checked(&[copy]).unwrap();
    assert_eq!(counts(&store, copy), (3, 2, 0));
    // A seamed sphere: a pole-to-pole meridian used twice; removing it
    // leaves the whole closed face and drops the pole vertices.
    let meridian = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let sphere = assemble_solid(
        &mut store,
        vec![SurfaceGeom::Sphere(Sphere::new(world, r).unwrap())],
        vec![CurveGeom::Circle(Circle::new(meridian, r).unwrap())],
        &[Point3::new(0.0, 0.0, -r), Point3::new(0.0, 0.0, r)],
        &[(0, Some((-FRAC_PI_2, FRAC_PI_2)), [Some(0), Some(1)])],
        &[(0, Forward, vec![vec![(0, Forward), (0, Reversed)]])],
    );
    match extract_solid(&store, sphere) {
        Ok(brep) => {
            assert_eq!(
                (brep.faces.len(), brep.edges.len(), brep.vertices.len()),
                (1, 0, 0)
            );
            assert!(brep.faces[0].loops.is_empty());
            let mut transaction = store.transaction().unwrap();
            let copy = crate::materialize::materialize(
                &mut transaction,
                &brep,
                kcore::tolerance::Tolerances::default(),
            )
            .unwrap()[0];
            transaction.commit_checked(&[copy]).unwrap();
            assert_eq!(counts(&store, copy), (1, 0, 0));
        }
        Err(error) => panic!("seamed sphere: {error:?}"),
    }
}
