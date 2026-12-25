//! What does not close is refused, by the edges concerned and the size of
//! the gap; contacts that leave every body closed are not.

use core::f64::consts::PI;

use super::mangle::turn;
use super::*;
use crate::boolean::{BoolOp, boolean};
use crate::brep::{BrepCurve, BrepSurface};
use crate::build::{block, cylinder, sphere, torus};
use crate::measure::{area, volume};

/// The box `[lo, hi]`.
fn bx(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let mid = |k: usize| 0.5 * (lo[k] + hi[k]);
    let f = Frame::world().with_origin(v3(mid(0), mid(1), mid(2)));
    block(&f, [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]]).unwrap()
}

fn at(o: Vec3) -> Frame {
    Frame::world().with_origin(o)
}

fn soup(parts: &[&Brep]) -> Vec<SewFace> {
    parts.iter().flat_map(|b| explode(b).unwrap()).collect()
}

fn free(result: Result<Sewn, SewError>) -> GapReport {
    match result {
        Err(SewError::Free(report)) => *report,
        other => panic!("{:?}", other.map(|s| s.faces)),
    }
}

/// The face whose plane passes through `p` with normal along `n`.
fn plane_face(faces: &[SewFace], p: Vec3, n: Vec3) -> usize {
    let hit = |f: &SewFace| match &f.surface {
        BrepSurface::Plane(s) => {
            let z = s.frame().z();
            z.cross(n).norm() < 1e-9 && (p - s.frame().origin()).dot(z).abs() < 1e-9
        }
        _ => false,
    };
    faces.iter().position(hit).unwrap()
}

#[test]
fn a_missing_face_is_named_by_the_boundary_of_its_hole() {
    for place in placements() {
        let solid = transform(&bx([0.0; 3], [1.0, 2.0, 3.0]), &place).unwrap();
        let mut faces = soup(&[&solid]);
        let top = plane_face(
            &faces,
            place.point(v3(0.5, 1.0, 3.0)),
            place.vector(v3(0.0, 0.0, 1.0)),
        );
        faces.remove(top);
        let report = free(sew(&faces, TOL));
        assert_eq!((report.edges.len(), report.boundaries), (4, 1));
        let back = place.inverse().unwrap();
        let mut length = 0.0;
        for e in &report.edges {
            assert_ne!(e.at.face, faces.len());
            for p in e.points {
                assert!((back.point(p).z - 3.0).abs() < 1e-12);
            }
            length += e.points[0].dist(e.points[2]);
            // The nearest free edge is across a corner, not across a gap.
            assert!(e.nearest.unwrap().gap > 0.9, "{e:?}");
        }
        assert!((length - 6.0).abs() < 1e-12);
    }
}

#[test]
fn a_missing_disc_leaves_a_ring() {
    let mut faces = soup(&[&cylinder(&Frame::world(), 0.5, 2.0).unwrap()]);
    let base = plane_face(&faces, v3(0.0, 0.0, 0.0), v3(0.0, 0.0, 1.0));
    faces.remove(base);
    let report = free(sew(&faces, TOL));
    let [ring] = report.edges[..] else {
        panic!("{report}")
    };
    assert!(ring.nearest.is_none());
    assert!(ring.points.iter().all(|p| p.z.abs() < 1e-12));
    assert!((ring.points[0].dist(ring.points[1]) - 1.0).abs() < 1e-12);
    // Two separate holes are two boundaries.
    let mut faces = soup(&[&bx([0.0; 3], [1.0; 3])]);
    for x in [0.0, 1.0] {
        let side = plane_face(&faces, v3(x, 0.5, 0.5), v3(1.0, 0.0, 0.0));
        faces.remove(side);
    }
    let report = free(sew(&faces, TOL));
    assert_eq!((report.edges.len(), report.boundaries), (8, 2));
}

/// A face standing off by more than the tolerance is reported with the size
/// of the gap; the same gap is closed when the tolerance allows it.
#[test]
fn a_gap_is_measured() {
    for place in placements() {
        for gap in [3e-8, 1e-6, 1e-3] {
            let solid = transform(&bx([0.0; 3], [1.0, 2.0, 3.0]), &place).unwrap();
            let up = place.vector(v3(0.0, 0.0, 1.0));
            let mut faces = soup(&[&solid]);
            let top = plane_face(&faces, place.point(v3(0.5, 1.0, 3.0)), up);
            let lift = Transform::translation(up * gap).unwrap();
            faces[top] = soup(&[&transform(&solid, &lift).unwrap()]).remove(top);
            let report = free(sew(&faces, TOL));
            assert_eq!(report.edges.len(), 8, "{report}");
            for e in &report.edges {
                let near = e.nearest.unwrap();
                assert!((near.gap - gap).abs() < 1e-12, "{near:?} for {gap}");
                assert!((e.at.face == top) != (near.at.face == top));
            }
            assert!((report.largest_gap().unwrap() - gap).abs() < 1e-12);

            let sewn = sew(&faces, 2.0 * gap).unwrap();
            // The edges lie where the surfaces meet, so the solid is exact.
            assert!((volume(&sewn.brep).unwrap() - 2.0 * (3.0 + gap)).abs() < 1e-12);
            assert!((sewn.deviation - gap).abs() < 1e-12);
        }
    }
}

#[test]
fn a_face_given_twice_is_refused() {
    let solid = bx([0.0; 3], [1.0, 2.0, 3.0]);
    let mut faces = soup(&[&solid]);
    let mut copy = faces[2].clone();
    turn(&mut copy);
    faces.push(copy);
    let Err(SewError::Overused { uses, .. }) = sew(&faces, TOL) else {
        panic!("not refused")
    };
    assert_eq!(uses.len(), 3);
    assert!(uses.iter().any(|u| u.face == 2) && uses.iter().any(|u| u.face == 6));
    // Everything twice: no use can be given to one body rather than another.
    let twice = soup(&[&solid, &solid]);
    assert!(matches!(sew(&twice, TOL), Err(SewError::Overused { uses, .. }) if uses.len() == 4));
    // A closed face twice has no edge to be overused.
    let ball = sphere(&Frame::world(), 1.0).unwrap();
    assert!(matches!(
        sew(&soup(&[&ball, &ball]), TOL),
        Err(SewError::Nesting { .. } | SewError::Embedding { .. })
    ));
}

#[test]
fn a_wall_between_two_rooms_is_refused() {
    let two = soup(&[
        &bx([0.0; 3], [1.0; 3]),
        &bx([1.0, 0.0, 0.0], [2.0, 1.0, 1.0]),
    ]);
    assert!(matches!(sew(&two, TOL), Err(SewError::Overused { uses, .. }) if uses.len() == 4));
    let mut one_wall = two.clone();
    one_wall.remove(plane_face(&two, v3(1.0, 0.5, 0.5), v3(1.0, 0.0, 0.0)));
    assert!(matches!(sew(&one_wall, TOL), Err(SewError::Overused { uses, .. }) if uses.len() == 3));
}

/// Pairing the four uses within each block is the only way that closes both
/// blocks by themselves; solids of the neutral form may touch.
#[test]
fn blocks_touching_along_an_edge_or_at_a_corner_are_two_solids() {
    for place in placements() {
        for lift in [0.0, 0.25, 1.0] {
            let a = bx([0.0; 3], [1.0; 3]);
            let b = bx([1.0, 1.0, lift], [2.0, 3.0, 1.0 + lift]);
            let parts = [a, b].map(|b| transform(&b, &place).unwrap());
            let sewn = sew(&soup(&[&parts[0], &parts[1]]), TOL).unwrap();
            let brep = &sewn.brep;
            assert_eq!((brep.solids.len(), brep.faces.len()), (2, 12), "{lift}");
            assert_eq!((brep.edges.len(), brep.vertices.len()), (24, 16), "{lift}");
            assert!((volume(brep).unwrap() - 3.0).abs() < 1e-12);
            assert_eq!(sewn.embedding, Embedding::Certified);
        }
    }
}

#[test]
fn a_body_touching_itself_along_an_edge_is_refused() {
    // An L of three blocks bent back until the outer two share an edge.
    let base = bx([0.0, 0.0, 0.0], [3.0, 3.0, 1.0]);
    let a = bx([0.0, 0.0, 0.5], [1.0, 1.0, 2.0]);
    let b = bx([1.0, 1.0, 0.5], [2.0, 2.0, 2.0]);
    let whole = soup(&[&base, &a, &b]);
    // Made by hand: the engine refuses such a result. Tops and upper walls
    // of the two posts stand on a base whose top has both feet cut out.
    let united = boolean(&base, &a, BoolOp::Unite).unwrap();
    let mut faces = soup(&[&united]);
    let other = boolean(&base, &b, BoolOp::Unite).unwrap();
    let other = soup(&[&other]);
    let top = plane_face(&faces, v3(2.5, 2.5, 1.0), v3(0.0, 0.0, 1.0));
    let foot = plane_face(&other, v3(2.5, 2.5, 1.0), v3(0.0, 0.0, 1.0));
    let hole = other[foot]
        .loops
        .iter()
        .find(|l| {
            l.iter().all(|u| match &u.edge {
                SewEdge::Arc { ends, .. } => ends.iter().all(|p| p.x > 0.5 && p.x < 2.5),
                _ => false,
            })
        })
        .unwrap();
    faces[top].loops.push(hole.clone());
    let known = |f: &SewFace| faces.iter().any(|g| g.surface == f.surface);
    let walls: Vec<SewFace> = other
        .iter()
        .enumerate()
        .filter(|(k, f)| *k != foot && !known(f))
        .map(|(_, f)| f.clone())
        .collect();
    assert!(whole.len() > walls.len());
    faces.extend(walls);
    assert!(
        matches!(sew(&faces, TOL), Err(SewError::Overused { ref uses, .. }) if uses.len() == 4),
        "{:?}",
        sew(&faces, TOL).map(|s| s.faces)
    );
}

#[test]
fn cavities_and_islands_are_nested() {
    for place in placements() {
        let shells = [
            (bx([0.0; 3], [10.0; 3]), 1000.0),
            (
                sphere(&at(v3(5.0, 5.0, 5.0)), 4.0).unwrap(),
                256.0 / 3.0 * PI,
            ),
            (torus(&at(v3(5.0, 5.0, 5.0)), 2.0, 0.5).unwrap(), PI * PI),
            (bx([20.0; 3], [21.0; 3]), 1.0),
            (
                cylinder(&at(v3(0.5, 0.5, 0.5)), 0.2, 1.0).unwrap(),
                0.04 * PI,
            ),
        ];
        let parts: Vec<Brep> = shells
            .iter()
            .map(|(b, _)| transform(b, &place).unwrap())
            .collect();
        let sewn = sew(&soup(&parts.iter().collect::<Vec<_>>()), TOL).unwrap();
        let shape: Vec<usize> = sewn.brep.solids.iter().map(|s| s.cavities.len()).collect();
        // The block with a round and a cylindrical cavity, the ring floating
        // in the round one, and the block beside.
        assert_eq!(shape, [2, 0, 0]);
        let sign = [1.0, -1.0, 1.0, 1.0, -1.0];
        let expected: f64 = shells.iter().zip(sign).map(|((_, v), s)| v * s).sum();
        assert!((volume(&sewn.brep).unwrap() - expected).abs() < 1e-9);
        // The cavity walls were given facing out of their own shapes.
        let sphere_face = 6;
        assert!(sewn.flipped.contains(&sphere_face));
        assert!(!sewn.flipped.contains(&0) && !sewn.flipped.contains(&7));
    }
}

/// One long edge against two short ones: the vertex between them cuts it.
#[test]
fn a_junction_inside_an_edge_is_split() {
    for place in placements() {
        // A block whose top is given as two rectangles, the seam ending
        // inside the long edges of the side walls.
        let solid = bx([0.0; 3], [4.0, 1.0, 1.0]);
        let mut faces = soup(&[&solid]);
        faces.remove(plane_face(&faces, v3(2.0, 0.5, 1.0), v3(0.0, 0.0, 1.0)));
        for (lo, hi) in [(0.0, 1.3), (1.3, 4.0)] {
            let part = soup(&[&bx([lo, 0.0, 0.0], [hi, 1.0, 1.0])]);
            let top = plane_face(&part, v3(lo + 0.1, 0.5, 1.0), v3(0.0, 0.0, 1.0));
            faces.push(part[top].clone());
        }
        let moved: Vec<SewFace> = faces
            .iter()
            .flat_map(|f| {
                let one = f.clone();
                place_face(&one, &place)
            })
            .collect();
        let sewn = sew(&moved, TOL).unwrap();
        assert_eq!(sewn.brep.faces.len(), 7);
        assert_eq!((sewn.brep.edges.len(), sewn.brep.vertices.len()), (15, 10));
        assert!((volume(&sewn.brep).unwrap() - 4.0).abs() < 1e-12);
        assert!((area(&sewn.brep).unwrap() - 18.0).abs() < 1e-12);
    }
}

/// Move one face by way of a form that holds nothing else.
fn place_face(face: &SewFace, place: &Transform) -> Option<SewFace> {
    use crate::brep::{
        BrepEdge, BrepFace, BrepLoop, BrepVertex, CurveIx, EdgeIx, EdgeSpan, EdgeUse, SurfaceIx,
        VertexIx,
    };
    let mut b = Brep {
        surfaces: vec![face.surface],
        ..Brep::default()
    };
    let mut loops = Vec::new();
    for l in &face.loops {
        let mut uses = Vec::new();
        for u in l {
            let SewEdge::Arc { curve, range, ends } = &u.edge else {
                return None;
            };
            let n = b.vertices.len();
            b.vertices.extend(ends.map(|point| BrepVertex {
                point,
                source: None,
            }));
            b.curves.push(**curve);
            b.edges.push(BrepEdge {
                curve: CurveIx(b.curves.len() - 1),
                span: EdgeSpan::Bounded {
                    range: *range,
                    vertices: [VertexIx(n), VertexIx(n + 1)],
                },
                sources: vec![],
            });
            uses.push(EdgeUse {
                edge: EdgeIx(b.edges.len() - 1),
                sense: u.sense,
            });
        }
        loops.push(BrepLoop { uses });
    }
    b.faces.push(BrepFace {
        surface: SurfaceIx(0),
        sense: face.sense,
        loops,
        sources: vec![],
    });
    explode(&transform(&b, place).unwrap())?.pop()
}

/// The flat face with these corners, counter-clockwise seen from its side.
fn polygon(corners: &[Vec3]) -> SewFace {
    let n = corners.len();
    let normal = (corners[1] - corners[0]).cross(corners[2] - corners[1]);
    let frame = Frame::new(corners[0], normal, corners[1] - corners[0]).unwrap();
    let side = |k: usize| {
        let ends = [corners[k], corners[(k + 1) % n]];
        let line = kgeom::curve::Line::new(ends[0], ends[1] - ends[0]).unwrap();
        SewUse {
            edge: SewEdge::Arc {
                curve: Box::new(crate::brep::BrepCurve::Line(line)),
                range: (0.0, ends[0].dist(ends[1])),
                ends,
            },
            sense: Sense::Forward,
        }
    };
    SewFace {
        surface: BrepSurface::Plane(kgeom::surface::Plane::new(frame)),
        sense: Sense::Forward,
        loops: vec![(0..n).map(side).collect()],
    }
}

/// Every second face of an octahedron and its three middle squares: closed,
/// every edge used twice, and one-sided.
#[test]
fn a_one_sided_surface_is_refused() {
    let [x, y, z] = [v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0), v3(0.0, 0.0, 1.0)];
    let mut faces: Vec<SewFace> = [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)]
        .iter()
        .map(|&(a, b)| polygon(&[x * a, y * b, z * (a * b)]))
        .collect();
    for (a, b) in [(x, y), (y, z), (z, x)] {
        faces.push(polygon(&[a, b, -a, -b]));
    }
    let found = sew(&faces, TOL);
    let Err(SewError::NotOrientable { uses }) = found else {
        panic!("{:?}", found.map(|s| s.faces))
    };
    assert_ne!(uses[0].face, uses[1].face);
    // All eight faces of the octahedron are a solid.
    let mut all = Vec::new();
    for a in [1.0, -1.0] {
        for b in [1.0, -1.0] {
            all.extend([1.0, -1.0].map(|c| polygon(&[x * a, y * b, z * c])));
        }
    }
    let sewn = sew(&all, TOL).unwrap();
    assert!((volume(&sewn.brep).unwrap() - 4.0 / 3.0).abs() < 1e-14);
    assert_eq!(sewn.flipped.len(), 4);
}

#[test]
fn solids_in_each_other_are_refused_with_the_faces() {
    let faces = soup(&[&bx([0.0; 3], [2.0; 3]), &bx([1.0; 3], [3.0; 3])]);
    let Err(SewError::Embedding { faces, .. }) = sew(&faces, TOL) else {
        panic!("not refused")
    };
    assert!(faces.iter().any(|f| *f < 6) && faces.iter().any(|f| *f >= 6));
}

#[test]
fn unusable_input_is_refused_by_type() {
    let good = soup(&[&bx([0.0; 3], [1.0; 3])]);
    assert_eq!(sew(&[], TOL), Err(SewError::NoFaces));
    for t in [0.0, -1.0, 1e-9, 1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(sew(&good, t), Err(SewError::Tolerance));
    }
    let edit = |change: &dyn Fn(&mut SewFace)| {
        let mut faces = good.clone();
        change(&mut faces[3]);
        sew(&faces, TOL)
    };
    fn arc(f: &mut SewFace, change: impl Fn(&mut (f64, f64), &mut [Vec3; 2])) {
        if let SewEdge::Arc { range, ends, .. } = &mut f.loops[0][1].edge {
            change(range, ends);
        }
    }
    assert!(matches!(
        edit(&|f| f.loops.clear()),
        Err(SewError::InvalidFace { face: 3, .. })
    ));
    assert!(matches!(
        edit(&|f| f.loops[0].clear()),
        Err(SewError::InvalidFace { face: 3, .. })
    ));
    let use_1 = UseAt {
        face: 3,
        loop_index: 0,
        use_index: 1,
    };
    type Change<'a> = &'a dyn Fn(&mut (f64, f64), &mut [Vec3; 2]);
    let bad: [Change<'_>; 5] = [
        &|r, _| r.0 = f64::NAN,
        &|r, _| *r = (r.1, r.0),
        &|_, e| e[0].x = f64::INFINITY,
        &|_, e| e[1].y += 1e-3,
        &|_, e| e[1] = v3(1e9, 0.0, 0.0),
    ];
    for change in bad {
        assert!(matches!(
            edit(&|f| arc(f, change)),
            Err(SewError::InvalidUse { at, .. }) if at == use_1
        ));
    }
    // A use left out: its neighbours no longer meet.
    let open = edit(&|f| {
        f.loops[0].remove(1);
    });
    let Err(SewError::LoopOpen { at, gap }) = open else {
        panic!("{open:?}")
    };
    assert_eq!((at.face, at.use_index), (3, 0));
    assert!((gap - 1.0).abs() < 1e-7);
}

#[test]
fn sides_are_relative_to_the_first_face_of_each_body() {
    let a = bx([0.0; 3], [1.0, 2.0, 3.0]);
    let b = cylinder(&at(v3(5.0, 0.0, 0.0)), 0.5, 1.0).unwrap();
    let mut faces = soup(&[&a, &b]);
    let first = a.faces.len();
    // Bit `k` turns face `k`; the first faces are turned in some of them.
    for turned in [
        0u32,
        0b1,
        0b10_0100,
        0b1_0100_0001,
        0b1_1111_1111,
        0b1_0000_0110,
    ] {
        let is = |k: usize| (turned >> k) & 1 == 1;
        for (k, f) in faces.iter_mut().enumerate().filter(|(k, _)| is(*k)) {
            assert!(k < 9);
            turn(f);
        }
        let expected: Vec<Side> = (0..faces.len())
            .map(|k| {
                let body = usize::from(k >= first);
                Side {
                    body,
                    turned: is(k) != is([0, first][body]),
                }
            })
            .collect();
        assert_eq!(sides(&faces, TOL).unwrap(), expected, "{turned:b}");
        for (_, f) in faces.iter_mut().enumerate().filter(|(k, _)| is(*k)) {
            turn(f);
        }
    }
    faces.remove(0);
    assert!(matches!(sides(&faces, TOL), Err(SewError::Free(_))));
}

#[test]
fn spline_carriers_are_refused() {
    use crate::brep::{SplineCurveRef, SplineSurfaceRef};
    let solid = cylinder(&Frame::world(), 0.5, 1.0).unwrap();
    let curve = BrepCurve::Spline(SplineCurveRef {
        index: 0,
        period: None,
    });
    for (face, f) in soup(&[&solid]).iter().enumerate() {
        let mut faces = soup(&[&solid]);
        faces[face].surface = BrepSurface::Spline(SplineSurfaceRef(0));
        assert_eq!(sew(&faces, TOL), Err(SewError::SplineCarrier { face }));
        faces[face] = f.clone();
        match &mut faces[face].loops[0][0].edge {
            SewEdge::Arc { curve: c, .. } | SewEdge::Ring { curve: c } => **c = curve,
            SewEdge::Approximate { .. } => unreachable!(),
        }
        assert_eq!(sew(&faces, TOL), Err(SewError::SplineCarrier { face }));
    }
    let mut form = solid;
    form.curves[0] = curve;
    assert_eq!(explode(&form), None);
}
