//! Unit tests of the normalization passes.

use super::*;
use crate::brep::{
    BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex,
    CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use kgeom::curve::{Circle, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cylinder, Plane};
use kgeom::vec::Point3;
use ktopo::entity::Sense;
use std::f64::consts::TAU;

fn tol() -> Tolerances {
    Tolerances::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn vertex(point: Point3) -> BrepVertex {
    BrepVertex {
        point,
        source: None,
    }
}

fn use_(edge: usize, forward: bool) -> EdgeUse {
    EdgeUse {
        edge: EdgeIx(edge),
        sense: if forward {
            Sense::Forward
        } else {
            Sense::Reversed
        },
    }
}

fn face(surface: usize, forward: bool, loops: Vec<Vec<EdgeUse>>) -> BrepFace {
    BrepFace {
        surface: SurfaceIx(surface),
        sense: if forward {
            Sense::Forward
        } else {
            Sense::Reversed
        },
        loops: loops.into_iter().map(|uses| BrepLoop { uses }).collect(),
        sources: Vec::new(),
    }
}

fn one_solid(n_faces: usize) -> Vec<BrepSolid> {
    vec![BrepSolid {
        outer: BrepShell {
            faces: (0..n_faces).map(FaceIx).collect(),
        },
        cavities: Vec::new(),
    }]
}

/// Planar polyhedron from outward-CCW vertex cycles. With `split`, every
/// edge is cut at its midpoint into two edges on separate carriers, the
/// second of which runs against the first.
fn polyhedron(points: &[Point3], cycles: &[&[usize]], split: bool) -> Brep {
    let mut b = Brep {
        vertices: points.iter().map(|&q| vertex(q)).collect(),
        ..Brep::default()
    };
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    let mut halves: Vec<[usize; 2]> = Vec::new();
    let line_edge = |b: &mut Brep, from: usize, to: usize| {
        let (a, c) = (b.vertices[from].point, b.vertices[to].point);
        b.curves
            .push(BrepCurve::Line(Line::new(a, c - a).expect("line")));
        b.edges.push(BrepEdge {
            curve: CurveIx(b.curves.len() - 1),
            span: EdgeSpan::Bounded {
                range: (0.0, a.dist(c)),
                vertices: [VertexIx(from), VertexIx(to)],
            },
            sources: Vec::new(),
        });
        b.edges.len() - 1
    };
    for cycle in cycles {
        let n = cycle.len();
        let (o, q1, q2) = (points[cycle[0]], points[cycle[1]], points[cycle[2]]);
        let normal = (q1 - o).cross(q2 - q1);
        b.surfaces.push(BrepSurface::Plane(Plane::new(
            Frame::new(o, normal, q1 - o).expect("frame"),
        )));
        let mut uses = Vec::new();
        for i in 0..n {
            let (from, to) = (cycle[i], cycle[(i + 1) % n]);
            let key = (from.min(to), from.max(to));
            let k = match pairs.iter().position(|&pq| pq == key) {
                Some(k) => k,
                None => {
                    pairs.push(key);
                    let h = if split {
                        let mid = (points[key.0] + points[key.1]) * 0.5;
                        b.vertices.push(vertex(mid));
                        let m = b.vertices.len() - 1;
                        [line_edge(&mut b, key.0, m), line_edge(&mut b, key.1, m)]
                    } else {
                        let e = line_edge(&mut b, key.0, key.1);
                        [e, e]
                    };
                    halves.push(h);
                    pairs.len() - 1
                }
            };
            let forward = from < to;
            let h = halves[k];
            if !split {
                uses.push(use_(h[0], forward));
            } else if forward {
                uses.push(use_(h[0], true));
                uses.push(use_(h[1], false));
            } else {
                uses.push(use_(h[1], true));
                uses.push(use_(h[0], false));
            }
        }
        b.faces.push(face(b.surfaces.len() - 1, true, vec![uses]));
    }
    b.solids = one_solid(b.faces.len());
    b
}

fn unit_block_points() -> Vec<Point3> {
    (0..8)
        .map(|i| {
            p(
                f64::from(i & 1),
                f64::from((i >> 1) & 1),
                f64::from((i >> 2) & 1),
            )
        })
        .collect()
}

const BLOCK: [&[usize]; 6] = [
    &[0, 2, 3, 1],
    &[4, 5, 7, 6],
    &[0, 1, 5, 4],
    &[2, 6, 7, 3],
    &[0, 4, 6, 2],
    &[1, 3, 7, 5],
];

/// Cylinder of radius `r` from z = 0 to `h` described the way periodic
/// modelers do: one seam edge and single-vertex closed circle edges.
fn seamed_cylinder(r: f64, h: f64) -> Brep {
    let bottom = Frame::world();
    let top = Frame::world().with_origin(p(0.0, 0.0, h));
    Brep {
        surfaces: vec![
            BrepSurface::Cylinder(Cylinder::new(bottom, r).expect("cyl")),
            BrepSurface::Plane(Plane::new(bottom)),
            BrepSurface::Plane(Plane::new(top)),
        ],
        curves: vec![
            BrepCurve::Circle(Circle::new(bottom, r).expect("c")),
            BrepCurve::Circle(Circle::new(top, r).expect("c")),
            BrepCurve::Line(Line::new(p(r, 0.0, 0.0), p(0.0, 0.0, 1.0)).expect("l")),
        ],
        vertices: vec![vertex(p(r, 0.0, 0.0)), vertex(p(r, 0.0, h))],
        edges: vec![
            BrepEdge {
                curve: CurveIx(0),
                span: EdgeSpan::Bounded {
                    range: (0.0, TAU),
                    vertices: [VertexIx(0), VertexIx(0)],
                },
                sources: Vec::new(),
            },
            BrepEdge {
                curve: CurveIx(1),
                span: EdgeSpan::Bounded {
                    range: (0.0, TAU),
                    vertices: [VertexIx(1), VertexIx(1)],
                },
                sources: Vec::new(),
            },
            BrepEdge {
                curve: CurveIx(2),
                span: EdgeSpan::Bounded {
                    range: (0.0, h),
                    vertices: [VertexIx(0), VertexIx(1)],
                },
                sources: Vec::new(),
            },
        ],
        faces: vec![
            face(
                0,
                true,
                vec![vec![
                    use_(0, true),
                    use_(2, true),
                    use_(1, false),
                    use_(2, false),
                ]],
            ),
            face(1, false, vec![vec![use_(0, false)]]),
            face(2, true, vec![vec![use_(1, true)]]),
        ],
        solids: one_solid(3),
        ..Brep::default()
    }
}

#[test]
fn seamed_cylinder_becomes_band_with_two_rings() {
    let out = normalize(&seamed_cylinder(0.5, 2.0), tol()).expect("normalize");
    assert_eq!(out.faces.len(), 3);
    assert_eq!(out.edges.len(), 2);
    assert!(out.vertices.is_empty());
    assert!(out.edges.iter().all(|e| e.span == EdgeSpan::Ring));
    assert_eq!(out.curves.len(), 2);
    let band = &out.faces[0];
    assert_eq!(band.loops.len(), 2);
    assert!(band.loops.iter().all(|l| l.uses.len() == 1));
    assert_eq!(band.loops[0].uses[0], use_(0, true));
    assert_eq!(band.loops[1].uses[0], use_(1, false));
    assert_eq!(out.faces[1].loops[0].uses[0], use_(0, false));
}

#[test]
fn plain_block_is_unchanged() {
    let block = polyhedron(&unit_block_points(), &BLOCK, false);
    let out = normalize(&block, tol()).expect("normalize");
    assert_eq!(out, block);
}

/// A line's parameter is a length, so an edge may be longer than 2π model
/// units: a 10 by 20 by 30 block is unchanged, and its split form merges to
/// edges of those lengths.
#[test]
fn straight_edges_longer_than_a_full_turn_are_kept() {
    let points: Vec<Point3> = unit_block_points()
        .into_iter()
        .map(|q| p(10.0 * q.x, 20.0 * q.y, 30.0 * q.z))
        .collect();
    let block = polyhedron(&points, &BLOCK, false);
    assert_eq!(normalize(&block, tol()).expect("normalize"), block);
    let out = normalize(&polyhedron(&points, &BLOCK, true), tol()).expect("normalize split");
    assert_eq!((out.edges.len(), out.vertices.len()), (12, 8));
    let mut lengths: Vec<f64> = out
        .edges
        .iter()
        .map(|e| match e.span {
            EdgeSpan::Bounded { range, .. } => range.1 - range.0,
            EdgeSpan::Ring => panic!("bounded"),
        })
        .collect();
    lengths.sort_by(f64::total_cmp);
    for (i, expected) in [10.0, 20.0, 30.0].into_iter().enumerate() {
        for length in &lengths[4 * i..4 * i + 4] {
            assert!((length - expected).abs() < 1e-12, "{length} vs {expected}");
        }
    }
}

#[test]
fn split_block_merges_to_twelve_edges_and_eight_vertices() {
    let block = polyhedron(&unit_block_points(), &BLOCK, true);
    assert_eq!((block.edges.len(), block.vertices.len()), (24, 20));
    let out = normalize(&block, tol()).expect("normalize");
    assert_eq!(out.edges.len(), 12);
    assert_eq!(out.vertices.len(), 8);
    assert_eq!(out.curves.len(), 12);
    for f in &out.faces {
        assert_eq!(f.loops.len(), 1);
        assert_eq!(f.loops[0].uses.len(), 4);
    }
    for e in &out.edges {
        let EdgeSpan::Bounded { range, .. } = e.span else {
            panic!("bounded");
        };
        assert!((range.1 - range.0 - 1.0).abs() < 1e-12);
    }
    // Idempotent.
    assert_eq!(normalize(&out, tol()).expect("again"), out);
}

#[test]
fn reversed_ranges_are_flipped_with_their_uses() {
    let mut block = polyhedron(&unit_block_points(), &BLOCK, false);
    let reference = normalize(&block, tol()).expect("normalize");
    // Describe edge 0 backwards (from its end vertex, decreasing range)
    // and its uses accordingly.
    for f in &mut block.faces {
        for u in &mut f.loops[0].uses {
            if u.edge == EdgeIx(0) {
                u.sense = u.sense.flipped();
            }
        }
    }
    let e = &mut block.edges[0];
    let EdgeSpan::Bounded { range, vertices } = e.span else {
        panic!("bounded");
    };
    e.span = EdgeSpan::Bounded {
        range: (range.1, range.0),
        vertices: [vertices[1], vertices[0]],
    };
    assert_eq!(normalize(&block, tol()).expect("normalize"), reference);
}

#[test]
fn two_arcs_merge_into_a_ring() {
    // Disc slab: two half-circle arcs per cap joined at two vertices, a
    // seam-free band made of two half bands split by two rulings.
    let r = 1.0;
    let h = 0.5;
    let mut b = seamed_cylinder(r, h);
    // Replace the closed circles by two arcs each, with vertices at 0, π.
    b.vertices = vec![
        vertex(p(r, 0.0, 0.0)),
        vertex(p(-r, 0.0, 0.0)),
        vertex(p(r, 0.0, h)),
        vertex(p(-r, 0.0, h)),
    ];
    let arc = |curve: usize, a: usize, c: usize, t0: f64| BrepEdge {
        curve: CurveIx(curve),
        span: EdgeSpan::Bounded {
            range: (t0, t0 + core::f64::consts::PI),
            vertices: [VertexIx(a), VertexIx(c)],
        },
        sources: Vec::new(),
    };
    b.curves.push(BrepCurve::Line(
        Line::new(p(-r, 0.0, 0.0), p(0.0, 0.0, 1.0)).expect("l"),
    ));
    let ruling = |curve: usize, a: usize, c: usize| BrepEdge {
        curve: CurveIx(curve),
        span: EdgeSpan::Bounded {
            range: (0.0, h),
            vertices: [VertexIx(a), VertexIx(c)],
        },
        sources: Vec::new(),
    };
    b.edges = vec![
        arc(0, 0, 1, 0.0),
        arc(0, 1, 0, core::f64::consts::PI),
        arc(1, 2, 3, 0.0),
        arc(1, 3, 2, core::f64::consts::PI),
        ruling(2, 0, 2),
        ruling(3, 1, 3),
    ];
    // Band split in two faces on the same cylinder: [0, π] and [π, 2π].
    b.faces = vec![
        face(
            0,
            true,
            vec![vec![
                use_(0, true),
                use_(5, true),
                use_(2, false),
                use_(4, false),
            ]],
        ),
        face(
            0,
            true,
            vec![vec![
                use_(1, true),
                use_(4, true),
                use_(3, false),
                use_(5, false),
            ]],
        ),
        face(1, false, vec![vec![use_(1, false), use_(0, false)]]),
        face(2, true, vec![vec![use_(2, true), use_(3, true)]]),
    ];
    b.solids = one_solid(4);
    // The two half bands lie on one cylinder with one sense: they are one
    // band split along two rulings, joined into one face whose rulings are
    // seams; the arcs then merge into rings.
    let joined = normalize_traced(&b, tol()).expect("normalize");
    let out = &joined.brep;
    assert_eq!(
        (out.faces.len(), out.edges.len(), out.vertices.len()),
        (3, 2, 0)
    );
    assert_eq!(joined.face_origin, vec![FaceIx(0), FaceIx(2), FaceIx(3)]);
    assert_eq!(out.faces[0].loops.len(), 2);
    assert_eq!(out.solids[0].outer.faces.len(), 3);
    // Join the two band faces by deleting ruling 5: one band with a seam
    // (ruling 4) left; normalize must remove it and close both circles.
    b.faces = vec![
        face(
            0,
            true,
            vec![vec![
                use_(0, true),
                use_(1, true),
                use_(4, true),
                use_(3, false),
                use_(2, false),
                use_(4, false),
            ]],
        ),
        face(1, false, vec![vec![use_(1, false), use_(0, false)]]),
        face(2, true, vec![vec![use_(2, true), use_(3, true)]]),
    ];
    b.edges.truncate(5);
    b.curves.truncate(3);
    b.solids = one_solid(3);
    let out = normalize(&b, tol()).expect("normalize");
    assert_eq!(
        (out.faces.len(), out.edges.len(), out.vertices.len()),
        (3, 2, 0)
    );
    assert!(out.edges.iter().all(|e| e.span == EdgeSpan::Ring));
    assert_eq!(out.faces[0].loops.len(), 2);
}

#[test]
fn bridge_edge_on_a_plane_splits_into_outer_and_hole_loops() {
    // Square face with a square hole joined by a bridge edge; the rest of
    // the solid is irrelevant to seam removal, so test the face pass only.
    let pts = [
        p(0.0, 0.0, 0.0),
        p(3.0, 0.0, 0.0),
        p(3.0, 3.0, 0.0),
        p(0.0, 3.0, 0.0),
        p(1.0, 1.0, 0.0),
        p(1.0, 2.0, 0.0),
        p(2.0, 2.0, 0.0),
        p(2.0, 1.0, 0.0),
    ];
    let segs = [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (0, 4),
    ];
    let mut b = Brep {
        surfaces: vec![BrepSurface::Plane(Plane::new(Frame::world()))],
        vertices: pts.iter().map(|&q| vertex(q)).collect(),
        ..Brep::default()
    };
    for &(a, c) in &segs {
        let (pa, pc) = (pts[a], pts[c]);
        b.curves
            .push(BrepCurve::Line(Line::new(pa, pc - pa).expect("l")));
        b.edges.push(BrepEdge {
            curve: CurveIx(b.curves.len() - 1),
            span: EdgeSpan::Bounded {
                range: (0.0, pa.dist(pc)),
                vertices: [VertexIx(a), VertexIx(c)],
            },
            sources: Vec::new(),
        });
    }
    b.faces = vec![face(
        0,
        true,
        vec![vec![
            use_(0, true),
            use_(1, true),
            use_(2, true),
            use_(3, true),
            use_(8, true),
            use_(4, true),
            use_(5, true),
            use_(6, true),
            use_(7, true),
            use_(8, false),
        ]],
    )];
    let mut work = Work {
        vertices: b.vertices.clone(),
        tol: 1e-8,
        brep: &b,
        edges: b.edges.clone(),
        alive: vec![true; b.edges.len()],
        point: vec![false; b.edges.len()],
        faces: b.faces.clone(),
        face_alive: vec![true; b.faces.len()],
    };
    work.remove_seams(0).expect("seams");
    let loops = &work.faces[0].loops;
    assert_eq!(loops.len(), 2);
    assert_eq!(loops[0].uses.len(), 4);
    assert_eq!(loops[1].uses.len(), 4);
    assert!(!work.alive[8]);
}

#[test]
fn refusals_are_typed() {
    let mut b = seamed_cylinder(0.5, 2.0);
    b.vertices[1].point = p(0.5, 0.0, 2.0 + 1e-3);
    assert!(matches!(
        normalize(&b, tol()),
        Err(NormalizeError::VertexOffCurve {
            vertex: VertexIx(1),
            ..
        })
    ));
    let mut b = seamed_cylinder(0.5, 2.0);
    b.faces[2].loops[0].uses[0].sense = Sense::Reversed;
    assert!(matches!(
        normalize(&b, tol()),
        Err(NormalizeError::SameSenseUses { edge: EdgeIx(1) })
    ));
    let mut b = seamed_cylinder(0.5, 2.0);
    b.faces[2].loops[0].uses.push(use_(9, true));
    assert!(matches!(
        normalize(&b, tol()),
        Err(NormalizeError::IndexOutOfRange { table: "edges", .. })
    ));
    let mut b = seamed_cylinder(0.5, 2.0);
    b.solids[0].outer.faces.pop();
    assert!(matches!(
        normalize(&b, tol()),
        Err(NormalizeError::FaceMembership { .. })
    ));
    let mut b = polyhedron(&unit_block_points(), &BLOCK, false);
    b.faces[0].loops[0].uses.swap(0, 1);
    assert!(matches!(
        normalize(&b, tol()),
        Err(NormalizeError::BrokenLoop { face: FaceIx(0) })
    ));
    let mut b = seamed_cylinder(0.5, 2.0);
    b.edges[0].span = EdgeSpan::Bounded {
        range: (0.0, 1.0),
        vertices: [VertexIx(0), VertexIx(0)],
    };
    assert!(matches!(
        normalize(&b, tol()),
        Err(NormalizeError::InconsistentRange { edge: EdgeIx(0) })
    ));
    let mut b = seamed_cylinder(0.5, 2.0);
    b.vertices[0].point.x = f64::NAN;
    assert!(matches!(
        normalize(&b, tol()),
        Err(NormalizeError::NonFinite { .. })
    ));
}

fn checked(b: &Brep) -> Brep {
    let out = normalize(b, tol()).expect("normalize");
    crate::check::check_brep(&out, tol()).expect("check");
    // Normalization is idempotent.
    assert_eq!(normalize(&out, tol()).expect("again"), out);
    out
}

fn bounded(curve: usize, range: (f64, f64), a: usize, b: usize) -> BrepEdge {
    BrepEdge {
        curve: CurveIx(curve),
        span: EdgeSpan::Bounded {
            range,
            vertices: [VertexIx(a), VertexIx(b)],
        },
        sources: Vec::new(),
    }
}

#[test]
fn vertex_loop_on_a_sphere_becomes_a_face_without_loops() {
    // What OpenCascade writes for a whole sphere: one VERTEX_LOOP at a
    // pole, read as a point edge (a zero-length straight edge on the pole).
    let frame = Frame::world().with_origin(p(0.1, 0.2, 0.3));
    let pole = p(0.1, 0.2, 0.3 - 0.5);
    let b = Brep {
        surfaces: vec![BrepSurface::Sphere(
            kgeom::surface::Sphere::new(frame, 0.5).expect("sphere"),
        )],
        curves: vec![BrepCurve::Line(
            Line::new(pole, p(1.0, 0.0, 0.0)).expect("line"),
        )],
        vertices: vec![vertex(pole)],
        edges: vec![bounded(0, (0.0, 0.0), 0, 0)],
        faces: vec![face(0, true, vec![vec![use_(0, true)]])],
        solids: one_solid(1),
        ..Brep::default()
    };
    let out = checked(&b);
    assert_eq!(
        (
            out.faces.len(),
            out.edges.len(),
            out.vertices.len(),
            out.curves.len()
        ),
        (1, 0, 0, 0)
    );
    assert!(out.faces[0].loops.is_empty());
    // A vertex loop as the only bound of a plane leaves the plane empty.
    let mut flat = b.clone();
    flat.surfaces[0] = BrepSurface::Plane(Plane::new(Frame::world().with_origin(pole)));
    assert!(matches!(
        normalize(&flat, tol()),
        Err(NormalizeError::EmptyFace { face: FaceIx(0) })
    ));
}

#[test]
fn seamed_torus_becomes_a_face_without_loops() {
    // OpenCascade's whole torus: a closed parallel and a closed meridian
    // through one vertex, each used twice: [a-, b-, a+, b+].
    let (big, small) = (2.0, 0.5);
    let parallel = Circle::new(Frame::world(), big + small).expect("c");
    let meridian_frame =
        Frame::new(p(big, 0.0, 0.0), p(0.0, -1.0, 0.0), p(1.0, 0.0, 0.0)).expect("f");
    let b = Brep {
        surfaces: vec![BrepSurface::Torus(
            kgeom::surface::Torus::new(Frame::world(), big, small).expect("torus"),
        )],
        curves: vec![
            BrepCurve::Circle(parallel),
            BrepCurve::Circle(Circle::new(meridian_frame, small).expect("c")),
        ],
        vertices: vec![vertex(p(big + small, 0.0, 0.0))],
        edges: vec![bounded(0, (0.0, TAU), 0, 0), bounded(1, (0.0, TAU), 0, 0)],
        faces: vec![face(
            0,
            true,
            vec![vec![
                use_(0, false),
                use_(1, false),
                use_(0, true),
                use_(1, true),
            ]],
        )],
        solids: one_solid(1),
        ..Brep::default()
    };
    let out = checked(&b);
    assert_eq!(
        (out.faces.len(), out.edges.len(), out.vertices.len()),
        (1, 0, 0)
    );
}

/// Unit sphere cut by the plane `z = h`, keeping the part below, written the
/// OpenCascade way: the ring has a vertex `V`, a meridian seam runs from the
/// south pole `S` to `V`, and the cap loop is `[ring-, seam-, seam+]`.
fn seamed_cap(h: f64) -> Brep {
    let rho = (1.0 - h * h).sqrt();
    let top = Frame::world().with_origin(p(0.0, 0.0, h));
    let meridian = Frame::new(p(0.0, 0.0, 0.0), p(0.0, -1.0, 0.0), p(1.0, 0.0, 0.0)).expect("f");
    let lat = kcore::math::atan2(h, rho);
    Brep {
        surfaces: vec![
            BrepSurface::Sphere(kgeom::surface::Sphere::new(Frame::world(), 1.0).expect("s")),
            BrepSurface::Plane(Plane::new(top)),
        ],
        curves: vec![
            BrepCurve::Circle(Circle::new(top, rho).expect("c")),
            BrepCurve::Circle(Circle::new(meridian, 1.0).expect("c")),
        ],
        vertices: vec![vertex(p(rho, 0.0, h)), vertex(p(0.0, 0.0, -1.0))],
        edges: vec![
            bounded(0, (0.0, TAU), 0, 0),
            bounded(1, (1.5 * core::f64::consts::PI, TAU + lat), 1, 0),
        ],
        faces: vec![
            face(
                0,
                true,
                vec![vec![use_(0, false), use_(1, false), use_(1, true)]],
            ),
            face(1, true, vec![vec![use_(0, true)]]),
        ],
        solids: one_solid(2),
        ..Brep::default()
    }
}

#[test]
fn spherical_cap_with_a_pole_seam_becomes_one_ring_loop() {
    let out = checked(&seamed_cap(0.3));
    assert_eq!(
        (out.faces.len(), out.edges.len(), out.vertices.len()),
        (2, 1, 0)
    );
    assert_eq!(out.edges[0].span, EdgeSpan::Ring);
    assert_eq!(out.faces[0].loops.len(), 1);
    assert_eq!(out.faces[0].loops[0].uses, vec![use_(0, false)]);
}

#[test]
fn hemispheres_split_along_the_equator_join_into_one_sphere_face() {
    // Two faces on equal (differently framed) spheres sharing the equator
    // ring: one sphere cut by another system.
    let turned = Frame::new(p(0.0, 0.0, 0.0), p(0.0, 0.0, 1.0), p(0.0, 1.0, 0.0)).expect("f");
    let sphere =
        |f: Frame| BrepSurface::Sphere(kgeom::surface::Sphere::new(f, 1.0).expect("sphere"));
    let b = Brep {
        surfaces: vec![sphere(Frame::world()), sphere(turned)],
        curves: vec![BrepCurve::Circle(
            Circle::new(Frame::world(), 1.0).expect("c"),
        )],
        vertices: Vec::new(),
        edges: vec![BrepEdge {
            curve: CurveIx(0),
            span: EdgeSpan::Ring,
            sources: Vec::new(),
        }],
        faces: vec![
            face(0, true, vec![vec![use_(0, true)]]),
            face(1, true, vec![vec![use_(0, false)]]),
        ],
        solids: one_solid(2),
        ..Brep::default()
    };
    let joined = normalize_traced(&b, tol()).expect("normalize");
    crate::check::check_brep(&joined.brep, tol()).expect("check");
    assert_eq!(joined.face_origin, vec![FaceIx(0)]);
    let out = joined.brep;
    assert_eq!(
        (out.faces.len(), out.edges.len(), out.surfaces.len()),
        (1, 0, 1)
    );
    assert!(out.faces[0].loops.is_empty());
    // Opposite senses (a sphere shell around a spherical gap) never join.
    let mut apart = b.clone();
    apart.faces[1].sense = Sense::Reversed;
    assert!(normalize(&apart, tol()).is_ok_and(|n| n.faces.len() == 2));
}

/// A full cone (apex at `z = -1`, base circle of radius 1 at `z = 0`) as
/// OpenCascade writes it: a ruling seam from the base vertex to the apex.
fn full_cone(with_seam: bool) -> Brep {
    let cone =
        kgeom::surface::Cone::new(Frame::world(), 1.0, core::f64::consts::FRAC_PI_4).expect("cone");
    let mut b = Brep {
        surfaces: vec![
            BrepSurface::Cone(cone),
            BrepSurface::Plane(Plane::new(Frame::world())),
        ],
        curves: vec![
            BrepCurve::Circle(Circle::new(Frame::world(), 1.0).expect("c")),
            BrepCurve::Line(Line::new(p(0.0, 0.0, -1.0), p(1.0, 0.0, 1.0)).expect("l")),
        ],
        vertices: vec![vertex(p(1.0, 0.0, 0.0)), vertex(p(0.0, 0.0, -1.0))],
        edges: vec![
            bounded(0, (0.0, TAU), 0, 0),
            bounded(1, (0.0, 2f64.sqrt()), 1, 0),
        ],
        faces: vec![
            face(
                0,
                true,
                vec![vec![use_(0, false), use_(1, false), use_(1, true)]],
            ),
            face(1, true, vec![vec![use_(0, true)]]),
        ],
        solids: one_solid(2),
        ..Brep::default()
    };
    if !with_seam {
        b.faces[0].loops[0].uses.truncate(1);
        b.edges[0].span = EdgeSpan::Ring;
        b.edges.truncate(1);
        b.vertices.clear();
        b.curves.truncate(1);
    }
    b
}

#[test]
fn faces_reaching_a_cone_apex_are_refused() {
    let apex = p(0.0, 0.0, -1.0);
    for with_seam in [true, false] {
        match normalize(&full_cone(with_seam), tol()) {
            Err(NormalizeError::ConeApex { face, apex: at }) => {
                assert_eq!(face, FaceIx(0));
                assert!(at.dist(apex) < 1e-12, "{at:?}");
            }
            other => panic!("{with_seam}: {other:?}"),
        }
    }
    let message = normalize(&full_cone(true), tol())
        .expect_err("apex")
        .to_string();
    assert!(message.contains("apex"), "{message}");
}

#[test]
fn ellipse_arcs_merge_into_a_ring() {
    // Unit cylinder from z = 0 to an oblique plane through (0, 0, 2) tilted by
    // θ about y: the top boundary is an ellipse, given as two arcs.
    let theta: f64 = 0.4;
    let (s, c) = kcore::math::sincos(theta);
    let top = Frame::new(p(0.0, 0.0, 2.0), p(-s, 0.0, c), p(c, 0.0, s)).expect("f");
    let ellipse = kgeom::curve::Ellipse::new(top, 1.0 / c, 1.0).expect("e");
    use kgeom::curve::Curve;
    let (a, b0) = (ellipse.eval(0.0), ellipse.eval(core::f64::consts::PI));
    let b = Brep {
        surfaces: vec![
            BrepSurface::Cylinder(Cylinder::new(Frame::world(), 1.0).expect("cyl")),
            BrepSurface::Plane(Plane::new(Frame::world())),
            BrepSurface::Plane(Plane::new(top)),
        ],
        curves: vec![
            BrepCurve::Circle(Circle::new(Frame::world(), 1.0).expect("c")),
            BrepCurve::Ellipse(ellipse),
        ],
        vertices: vec![vertex(a), vertex(b0)],
        edges: vec![
            BrepEdge {
                curve: CurveIx(0),
                span: EdgeSpan::Ring,
                sources: Vec::new(),
            },
            bounded(1, (0.0, core::f64::consts::PI), 0, 1),
            bounded(1, (core::f64::consts::PI, TAU), 1, 0),
        ],
        faces: vec![
            face(
                0,
                true,
                vec![vec![use_(0, true)], vec![use_(2, false), use_(1, false)]],
            ),
            face(1, false, vec![vec![use_(0, false)]]),
            face(2, true, vec![vec![use_(1, true), use_(2, true)]]),
        ],
        solids: one_solid(3),
        ..Brep::default()
    };
    let out = checked(&b);
    assert_eq!(
        (out.faces.len(), out.edges.len(), out.vertices.len()),
        (3, 2, 0)
    );
    assert!(out.edges.iter().all(|e| e.span == EdgeSpan::Ring));
    assert!(matches!(out.curves[1], BrepCurve::Ellipse(_)));
}

/// A boss whose rim touches the outline of the block's top: one closed edge
/// on a vertex of the outline is cut in two, and two arcs stay two.
#[test]
fn a_closed_edge_on_a_shared_vertex_is_cut() {
    use crate::boolean::{BoolOp, boolean};
    use crate::build::{block, cylinder};
    let base = block(&Frame::world(), [4.0, 4.0, 2.0]).expect("block");
    let at = Frame::world().with_origin(p(1.5, 0.0, 1.0));
    let boss = cylinder(&at, 0.5, 1.0).expect("cylinder");
    let own = boolean(&base, &boss, BoolOp::Unite).expect("unite");
    assert_eq!(checked(&own).edges.len(), own.edges.len());
    let arcs: Vec<usize> = (0..own.edges.len())
        .filter(|&e| {
            matches!(own.curves[own.edges[e].curve.0], BrepCurve::Circle(_))
                && own.edges[e].span != EdgeSpan::Ring
        })
        .collect();
    let [a, b] = arcs[..] else { panic!("{arcs:?}") };
    let ends = |e: usize| match own.edges[e].span {
        EdgeSpan::Bounded { vertices, .. } => vertices,
        EdgeSpan::Ring => unreachable!(),
    };
    assert!(ends(a)[0] == ends(b)[1] && ends(a)[1] == ends(b)[0]);
    // The vertex of the outline is the one with more edges than the rim's.
    let degree = |v: VertexIx| {
        let on = |e: &&BrepEdge| matches!(e.span, EdgeSpan::Bounded { vertices, .. } if vertices.contains(&v));
        own.edges.iter().filter(on).count()
    };
    for reversed in [false, true] {
        let (first, second) = if degree(ends(a)[0]) > 2 {
            (a, b)
        } else {
            (b, a)
        };
        let mut one = own.clone();
        let EdgeSpan::Bounded { range, vertices } = own.edges[first].span else {
            unreachable!()
        };
        let v = vertices[0];
        let turn = core::f64::consts::TAU;
        one.edges[first].span = EdgeSpan::Bounded {
            range: if reversed {
                (range.0 + turn, range.0)
            } else {
                (range.0, range.0 + turn)
            },
            vertices: [v, v],
        };
        for l in one.faces.iter_mut().flat_map(|f| &mut f.loops) {
            l.uses.retain(|u| u.edge.0 != second);
            for u in &mut l.uses {
                if reversed && u.edge.0 == first {
                    u.sense = u.sense.flipped();
                }
            }
        }
        one.edges.remove(second);
        for u in one
            .faces
            .iter_mut()
            .flat_map(|f| &mut f.loops)
            .flat_map(|l| &mut l.uses)
        {
            u.edge.0 -= usize::from(u.edge.0 > second);
        }
        let out = checked(&one);
        assert_eq!(
            (out.edges.len(), out.vertices.len(), out.faces.len()),
            (own.edges.len(), own.vertices.len(), own.faces.len())
        );
        let (m, n) = (
            crate::measure::mass_properties(&own).expect("own"),
            crate::measure::mass_properties(&out).expect("out"),
        );
        assert!((m.volume - n.volume).abs() < 1e-12 && (m.area - n.area).abs() < 1e-12);
        assert!(m.centroid.dist(n.centroid) < 1e-12);
    }
}
