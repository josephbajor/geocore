//! Blends that meet: corners of both convexities, reflex corners, skew
//! corners, placement, swallowed faces and the lineage of created faces.

use core::f64::consts::PI;

use kcore::math::{atan2, sincos};
use kgeom::frame::Frame;
use kgeom::vec::{Point3, Vec3};

use super::tests::{TOLERANCE, blends, expect, frames, near, pick, polygon};
use super::{BlendError, EdgeBlend, FaceOrigin, blend_edges, blend_edges_traced};
use crate::boolean::{BoolOp, BooleanError, boolean};
use crate::brep::{Brep, EdgeIx, FaceIx, VertexIx};
use crate::build::{block, extrude_profile};
use crate::check::check_brep;
use crate::measure::{area, volume};
use crate::tess::{Mesh, TessOptions};

/// Area of the spandrel between two perpendicular lines and a quarter
/// circle, and its centroid's distance from each line, for radius one.
const SPANDREL: f64 = 1.0 - 0.25 * PI;
const SPANDREL_MID: f64 = (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);

fn expect_volume(name: &str, result: &Brep, expected: f64, faces: usize) {
    check_brep(result, Default::default()).unwrap_or_else(|e| panic!("{name}: {e:?}"));
    assert_eq!(result.solids.len(), 1, "{name}");
    assert_eq!(result.faces.len(), faces, "{name}: faces");
    let v = volume(result).unwrap();
    assert!(
        (v - expected).abs() <= TOLERANCE * expected,
        "{name}: {v} vs {expected}"
    );
    let mesh = Mesh::of(result, &TessOptions::new(2.0e-3)).unwrap();
    assert!(
        (mesh.volume() - v).abs() <= 2.0e-3 * area(result).unwrap(),
        "{name}: mesh {} vs {v}",
        mesh.volume()
    );
}

/// An L-shaped prism 1.5 high with its inner corner at (1, 1).
fn bracket(frame: &Frame) -> Brep {
    let outline = [
        [0.0, 0.0],
        [4.0, 0.0],
        [4.0, 1.0],
        [1.0, 1.0],
        [1.0, 3.0],
        [0.0, 3.0],
    ];
    extrude_profile(frame, &polygon(&outline), 1.5).unwrap()
}

/// A plate with a 3 × 2 × 1 boss standing on it at height 0.5.
fn bossed(frame: &Frame) -> Brep {
    let plate = block(frame, [6.0, 5.0, 1.0]).unwrap();
    let up = frame.with_origin(frame.point_at(0.0, 0.0, 1.0));
    boolean(&plate, &block(&up, [3.0, 2.0, 1.0]).unwrap(), BoolOp::Unite).unwrap()
}

/// The top loop of the L prism: five corners mitre inside the removed
/// strips, at the sixth the strips are bridged beyond them. A strip `w`
/// wide inside the outline has area `14w − (5 − 1)w²`.
#[test]
fn a_loop_through_a_reflex_corner() {
    for frame in frames() {
        let solid = bracket(&frame);
        let top = pick(&solid, &frame, |p, _| near(p[2], 1.5));
        assert_eq!(top.len(), 6);
        let s = 0.2;
        let [chamfer, fillet] = blends(s);
        let result = blend_edges(&solid, &top, chamfer).unwrap();
        let removed = 14.0 * s * s / 2.0 - 4.0 * s.powi(3) / 3.0;
        expect_volume("chamfered loop", &result, 9.0 - removed, 14);
        let result = blend_edges(&solid, &top, fillet).unwrap();
        let removed = 14.0 * SPANDREL * s * s - 4.0 * (5.0 / 3.0 - 0.5 * PI) * s.powi(3);
        expect_volume("rounded loop", &result, 9.0 - removed, 14);
    }
}

/// One concave and two convex edges at the top of the inner corner. The
/// concave edge is filled first; the blend of the two others then turns
/// around the new face, along the edge that face has with the top.
#[test]
fn a_corner_of_one_concave_and_two_convex_edges() {
    for frame in frames() {
        let solid = bracket(&frame);
        let three = pick(&solid, &frame, |p, _| {
            (near(p[0], 1.0) && near(p[1], 1.0))
                || (near(p[2], 1.5) && near(p[1], 1.0) && near(p[0], 2.5))
                || (near(p[2], 1.5) && near(p[0], 1.0) && near(p[1], 2.0))
        });
        assert_eq!(three.len(), 3);
        let s = 0.2;
        let [chamfer, fillet] = blends(s);
        // Three straight strips joined over two corners of 45 degrees,
        // open outward: `w² tan(22.5°)` more at each.
        let result = blend_edges(&solid, &three, chamfer).unwrap();
        let root = 2.0_f64.sqrt();
        let removed =
            0.5 * s * s * (5.0 - 2.0 * s + root * s) + 2.0 * (root - 1.0) * s.powi(3) / 3.0;
        expect_volume("chamfered", &result, 9.0 + 0.5 * s * s * 1.5 - removed, 12);
        // Two straight strips and a quarter turn about the fill's axis,
        // outside its radius.
        let made = blend_edges_traced(&solid, &three, fillet).unwrap();
        let section = SPANDREL * s * s;
        let removed = section * (5.0 - 2.0 * s) + 0.5 * PI * (s + SPANDREL_MID * s) * section;
        expect_volume("rounded", &made.brep, 9.0 + section * 1.5 - removed, 12);
        // Each edge gave one face, and the vertex the turn between them.
        for edge in &three {
            let own = [FaceOrigin::Edge(*edge)];
            assert_eq!(made.origins.iter().filter(|o| o[..] == own).count(), 1);
        }
        let corner = solid
            .vertices
            .iter()
            .position(|v| v.point.dist(frame.point_at(1.0, 1.0, 1.5)) < 1.0e-9)
            .unwrap();
        let turn = [FaceOrigin::Vertex(VertexIx(corner))];
        assert_eq!(made.origins.iter().filter(|o| o[..] == turn).count(), 1);
    }
}

/// The foot of a boss with its upright edges: at every corner two concave
/// edges and a convex one.
#[test]
fn a_boss_with_its_foot_and_uprights() {
    let frame = frames()[1];
    let solid = bossed(&frame);
    let edges = pick(&solid, &frame, |p, _| {
        let inside = p[0].abs() < 1.6 && p[1].abs() < 1.1;
        inside && (near(p[2], 0.5) || near(p[2], 1.0))
    });
    assert_eq!(edges.len(), 8);
    let s = 0.2;
    let [chamfer, fillet] = blends(s);
    // An octagon with a chamfer around its foot: a strip `w` wide outside
    // it has area `Pw + 8 tan(22.5°) w²`.
    let root = 2.0_f64.sqrt();
    let around = 10.0 - 8.0 * s + 4.0 * root * s;
    let result = blend_edges(&solid, &edges, chamfer).unwrap();
    expect_volume(
        "octagon",
        &result,
        30.0 + 6.0 - 2.0 * s * s + around * s * s / 2.0 + 8.0 * (root - 1.0) * s.powi(3) / 3.0,
        23,
    );
    // A rounded rectangle: the foot turns about the axes of the uprights.
    let result = blend_edges(&solid, &edges, fillet).unwrap();
    let section = SPANDREL * s * s;
    expect_volume(
        "rounded",
        &result,
        36.0 - 4.0 * section
            + section * (10.0 - 8.0 * s)
            + 2.0 * PI * (s + SPANDREL_MID * s) * section,
        23,
    );
}

/// All six edges of a skew tetrahedron, as a solid and as a cavity. The
/// blended solid is what a ball can sweep inside it: the tetrahedron
/// shrunk about its incentre to `1 − r/ρ` of its size, grown by the ball
/// (Steiner's formula).
#[test]
fn skew_corners_solid_and_hollow() {
    let r = 0.15;
    let corners = [
        [0.0, 0.0, 0.0],
        [2.2, 0.1, 0.0],
        [0.5, 1.9, 0.0],
        [0.7, 0.4, 1.8],
    ];
    for frame in frames() {
        let p = corners.map(|c| frame.point_at(c[0], c[1], c[2]));
        // A block about the points, cut by the three leaning faces.
        let place = frame.with_origin(frame.point_at(1.0, 1.0, 1.25));
        let mut solid = block(&place, [6.0, 6.0, 2.5]).unwrap();
        for [a, b, c, inside] in [[0, 1, 3, 2], [1, 2, 3, 0], [2, 0, 3, 1]] {
            let n = (p[b] - p[a]).cross(p[c] - p[a]).normalized().unwrap();
            let n = if n.dot(p[inside] - p[a]) > 0.0 { -n } else { n };
            let away = Frame::new(p[a] + n * 6.0, n, p[b] - p[a]).unwrap();
            let half = block(&away, [24.0, 24.0, 12.0]).unwrap();
            solid = boolean(&solid, &half, BoolOp::Subtract).unwrap();
        }
        assert_eq!((solid.faces.len(), solid.edges.len()), (4, 6));

        let whole = (p[1] - p[0]).dot((p[2] - p[0]).cross(p[3] - p[0])).abs() / 6.0;
        let faces = [[0, 1, 2], [0, 1, 3], [1, 2, 3], [2, 0, 3]];
        let mut normals = Vec::new();
        let mut surface = 0.0;
        let mid = (p[0] + p[1] + p[2] + p[3]) / 4.0;
        for [a, b, c] in faces {
            let n = (p[b] - p[a]).cross(p[c] - p[a]);
            surface += 0.5 * n.norm();
            let n = n.normalized().unwrap();
            normals.push(if n.dot(mid - p[a]) > 0.0 { -n } else { n });
        }
        // Edge length times the angle between the outward normals.
        let mut bends = 0.0;
        for i in 0..4 {
            for j in 0..i {
                let ends: Vec<Point3> = faces[i]
                    .iter()
                    .filter(|v| faces[j].contains(v))
                    .map(|v| p[*v])
                    .collect();
                let (m, n): (Vec3, Vec3) = (normals[i], normals[j]);
                bends += ends[0].dist(ends[1]) * atan2(m.cross(n).norm(), m.dot(n));
            }
        }
        let k = 1.0 - r * surface / (3.0 * whole);
        let expected_volume = whole * k.powi(3)
            + surface * k * k * r
            + 0.5 * bends * k * r * r
            + 4.0 / 3.0 * PI * r.powi(3);
        let expected_area = surface * k * k + bends * k * r + 4.0 * PI * r * r;
        let all: Vec<EdgeIx> = (0..6).map(EdgeIx).collect();
        let round = EdgeBlend::Fillet { radius: r };
        let result = blend_edges(&solid, &all, round).unwrap();
        expect("solid", &result, expected_volume, expected_area, 14);

        // The same as a cavity: every edge concave.
        let shell = block(&place, [6.0, 6.0, 4.0]).unwrap();
        let hollow = boolean(&shell, &solid, BoolOp::Subtract).unwrap();
        let inner: Vec<EdgeIx> = pick(&hollow, &frame, |q, _| {
            q[0].abs() < 3.0 && q[1].abs() < 3.0 && q[2] > -0.5 && q[2] < 2.5
        })
        .into_iter()
        .filter(|e| {
            let crate::brep::EdgeSpan::Bounded { vertices, .. } = hollow.edges[e.0].span else {
                return false;
            };
            vertices.iter().all(|v| {
                p.iter()
                    .any(|q| q.dist(hollow.vertices[v.0].point) < 1.0e-9)
            })
        })
        .collect();
        assert_eq!(inner.len(), 6);
        let result = blend_edges(&hollow, &inner, round).unwrap();
        expect(
            "cavity",
            &result,
            144.0 - expected_volume,
            168.0 + expected_area,
            20,
        );
    }
}

/// A deterministic spread of frames.
fn placements(count: usize) -> Vec<Frame> {
    let mut state = 0x2545_F491_4F6C_DD1D_u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1_u64 << 53) as f64
    };
    (0..count)
        .map(|_| {
            let (s, c) = sincos(2.0 * PI * next());
            let z = 2.0 * next() - 1.0;
            let flat = (1.0 - z * z).sqrt();
            let axis = Vec3::new(flat * c, flat * s, z);
            let (s, c) = sincos(2.0 * PI * next());
            let x = Vec3::new(c, s, 0.3);
            let origin = Point3::new(
                20.0 * next() - 10.0,
                20.0 * next() - 10.0,
                20.0 * next() - 10.0,
            );
            Frame::new(origin, axis, x).unwrap()
        })
        .collect()
}

/// Where the solid lies does not change what a ball in its corner does:
/// each of the eight corners alone, in many frames.
#[test]
fn one_spherical_corner_in_every_placement() {
    let (dx, dy, dz) = (4.0, 3.0, 2.0);
    for (index, frame) in placements(32).into_iter().enumerate() {
        let solid = block(&frame, [dx, dy, dz]).unwrap();
        let sign = |bit: usize| if index >> bit & 1 == 0 { 1.0 } else { -1.0 };
        let corner = [sign(0) * 0.5 * dx, sign(1) * 0.5 * dy, sign(2) * 0.5 * dz];
        let three = pick(&solid, &frame, |p, _| {
            (0..3).filter(|&i| near(p[i], corner[i])).count() == 2
        });
        assert_eq!(three.len(), 3);
        let r = [0.1, 0.4, 0.75][index % 3];
        let result = blend_edges(&solid, &three, EdgeBlend::Fillet { radius: r })
            .unwrap_or_else(|e| panic!("placement {index}: {e:?}"));
        let run = dx + dy + dz - 3.0 * r;
        let section = SPANDREL * r * r;
        expect(
            &format!("placement {index}"),
            &result,
            dx * dy * dz - r.powi(3) * (1.0 - PI / 6.0) - section * run,
            2.0 * (dx * dy + dy * dz + dz * dx)
                - (2.0 - 0.5 * PI) * r * run
                - 3.0 * section
                - 3.0 * r * r
                + 0.5 * PI * r * r,
            10,
        );
    }
}

/// A blend that reaches exactly to the far side of a face moves its own
/// volume, but the face it should end on is gone.
#[test]
fn a_blend_that_swallows_a_face_is_refused() {
    for frame in frames() {
        // A bar 1 wide and 2 high.
        let bar = block(&frame, [4.0, 1.0, 2.0]).unwrap();
        let top = pick(&bar, &frame, |p, _| near(p[2], 1.0) && near(p[0], 0.0));
        assert_eq!(top.len(), 2);
        let refused = |edges: &[EdgeIx], blend: EdgeBlend| {
            let result = blend_edges(&bar, edges, blend);
            assert!(
                matches!(result, Err(BlendError::Interference { .. })),
                "{blend:?}: {result:?}"
            );
        };
        for blend in blends(1.0) {
            refused(&top[..1], blend);
        }
        for size in [0.5, 0.55, 0.7] {
            for blend in blends(size) {
                refused(&top, blend);
            }
        }
        // Just past the limit the engine may be the one to refuse.
        for blend in blends(0.5 + 1.0e-4) {
            assert!(blend_edges(&bar, &top, blend).is_err());
        }
        // Next to the limit there is still a face.
        for size in [0.4, 0.49] {
            for blend in blends(size) {
                let made = blend_edges(&bar, &top, blend).unwrap();
                assert_eq!(made.faces.len(), 8);
            }
        }
    }
}

/// Every face of the result names what it comes from: with `n` origins
/// expected, each is that of exactly one face and there are no others.
#[test]
fn every_face_has_an_origin() {
    for frame in frames() {
        let solid = block(&frame, [4.0, 3.0, 2.0]).unwrap();
        let all: Vec<EdgeIx> = (0..12).map(EdgeIx).collect();
        let faces = (0..6).map(|f| vec![FaceOrigin::Face(FaceIx(f))]);
        let edges = (0..12).map(|e| vec![FaceOrigin::Edge(EdgeIx(e))]);
        let vertices = (0..8).map(|v| vec![FaceOrigin::Vertex(VertexIx(v))]);
        let [chamfer, fillet] = blends(0.3);
        let flat: Vec<_> = faces.clone().chain(edges).collect();
        let round: Vec<_> = flat.iter().cloned().chain(vertices).collect();
        for (blend, expected) in [(chamfer, flat), (fillet, round)] {
            let made = blend_edges_traced(&solid, &all, blend).unwrap();
            assert_eq!(made.brep.faces.len(), expected.len());
            assert_eq!(made.origins.len(), expected.len());
            for origin in &expected {
                assert!(made.origins.contains(origin), "{origin:?}");
            }
        }
        // Without edges nothing changes.
        let made = blend_edges_traced(&solid, &[], fillet).unwrap();
        assert_eq!(made.origins, faces.collect::<Vec<_>>());
    }
}

/// Fillets of different kinds meeting at a vertex whose third edge stays
/// sharp would need a surface outside the carrier set between them.
#[test]
fn two_fillets_of_both_kinds_alone_at_a_corner_are_refused() {
    let frame = Frame::world();
    let solid = bracket(&frame);
    let two = pick(&solid, &frame, |p, _| {
        (near(p[0], 1.0) && near(p[1], 1.0))
            || (near(p[2], 1.5) && near(p[1], 1.0) && near(p[0], 2.5))
    });
    assert_eq!(two.len(), 2);
    let result = blend_edges(&solid, &two, EdgeBlend::Fillet { radius: 0.2 });
    assert!(
        matches!(
            result,
            Err(BlendError::Boolean {
                error: BooleanError::NonRepresentableIntersection { .. },
                ..
            })
        ),
        "{result:?}"
    );
}
