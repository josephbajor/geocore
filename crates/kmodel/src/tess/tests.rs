//! Meshes of every kind of solid the kernel builds, checked by code that
//! shares nothing with the mesher: edge-use counts, Euler characteristics,
//! implicit surface distances at sampled points, and the closed forms of
//! [`crate::measure`].

use std::collections::BTreeMap;

use kcore::math::{atan2, sincos};
use kgeom::frame::Frame;
use kgeom::surface::Cone;
use kgeom::vec::{Point2, Vec2, Vec3};

use super::{Mesh, TessOptions, tessellate};
use crate::blend::{EdgeBlend, blend_edges};
use crate::boolean::{BoolOp, boolean};
use crate::brep::{Brep, BrepCurve, BrepSurface, EdgeIx, EdgeSpan, FaceIx};
use crate::build::{self, PathPiece, Profile, ProfileSegment, RevolveAxis, RevolveSweep};
use crate::offset::shell;
use crate::transform::{Transform, transform};

fn v3(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

pub(super) fn frames() -> [Frame; 2] {
    let tilted = Frame::new(v3(0.3, -0.2, 0.1), v3(0.36, 0.48, 0.8), v3(0.8, -0.6, 0.0));
    [Frame::world(), tilted.unwrap()]
}

/// A frame at local origin `o` with local axes.
fn at(f: &Frame, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let d = |a: [f64; 3]| f.x() * a[0] + f.y() * a[1] + f.z() * a[2];
    Frame::new(f.point_at(o[0], o[1], o[2]), d(z), d(x)).unwrap()
}

fn shifted(f: &Frame, o: [f64; 3]) -> Frame {
    f.with_origin(f.point_at(o[0], o[1], o[2]))
}

fn line(x: f64, y: f64) -> ProfileSegment {
    let to = Point2::new(x, y);
    ProfileSegment::Line { to }
}

fn arc(x: f64, y: f64, cx: f64, cy: f64) -> ProfileSegment {
    ProfileSegment::Arc {
        to: Point2::new(x, y),
        center: Point2::new(cx, cy),
        ccw: true,
    }
}

fn circle(x: f64, y: f64, radius: f64) -> ProfileSegment {
    let center = Point2::new(x, y);
    ProfileSegment::Circle { center, radius }
}

fn subtract(a: &Brep, b: &Brep) -> Brep {
    boolean(a, b, BoolOp::Subtract).unwrap()
}

/// Revolve about the profile's `y` axis.
fn revolve(f: &Frame, outer: Vec<ProfileSegment>, sweep: RevolveSweep) -> Brep {
    let axis = RevolveAxis {
        origin: Point2::new(0.0, 0.0),
        direction: Vec2::new(0.0, 1.0),
    };
    let holes = Vec::new();
    build::revolve_profile(f, &Profile { outer, holes }, axis, sweep).unwrap()
}

/// A solid and what its boundary must be: number of shells and total genus.
pub(super) struct Shape {
    pub name: &'static str,
    pub build: fn(&Frame) -> Brep,
    pub shells: i64,
    pub genus: i64,
}

fn plate(f: &Frame) -> Brep {
    let profile = Profile {
        outer: vec![
            line(4.0, 0.0),
            arc(4.0, 2.0, 4.0, 1.0),
            line(1.5, 2.0),
            line(1.5, 3.0),
            line(0.0, 3.0),
            line(0.0, 0.0),
        ],
        holes: vec![
            vec![circle(2.8, 0.9, 0.4)],
            vec![circle(4.0, 1.0, 0.5)],
            vec![line(0.4, 2.6), line(1.1, 2.6), line(1.1, 1.9)],
        ],
    };
    build::extrude_profile(f, &profile, 1.0).unwrap()
}

/// Cylinders, a cone, a disc and quarter tori.
fn turned(f: &Frame, sweep: RevolveSweep) -> Brep {
    let outer = vec![
        line(3.0, 0.0),
        arc(3.0, 1.2, 3.0, 0.6),
        line(1.8, 2.0),
        line(1.0, 2.0),
        line(1.0, 0.0),
    ];
    revolve(f, outer, sweep)
}

fn ball_wedge(f: &Frame) -> Brep {
    let outer = vec![
        arc(1.2, 0.5, 0.0, 0.0),
        line(0.6, 0.9),
        line(0.0, 0.9),
        line(0.0, -1.3),
    ];
    revolve(f, outer, RevolveSweep::Angle(2.2))
}

/// The frustum's lateral face carried by the far nappe of its double cone.
fn far_nappe(f: &Frame) -> Brep {
    let mut brep = build::cone(f, 1.5, 0.7, 2.0).unwrap();
    for surface in &mut brep.surfaces {
        if let BrepSurface::Cone(cone) = surface {
            let (apex, fr) = (cone.apex(), cone.frame());
            let mirrored = Frame::new(apex + (apex - fr.origin()), -fr.z(), fr.x()).unwrap();
            *surface =
                BrepSurface::Cone(Cone::new(mirrored, cone.radius(), cone.half_angle()).unwrap());
        }
    }
    brep
}

/// A curved pipe with a straight run.
fn pipe(f: &Frame) -> Brep {
    let profile = Profile {
        outer: vec![circle(0.0, 0.0, 0.5)],
        holes: vec![vec![circle(0.1, 0.0, 0.3)]],
    };
    let path = [
        PathPiece::Line { length: 1.0 },
        PathPiece::Arc {
            radius: 1.5,
            angle: 1.9,
            toward: Vec2::new(1.0, 0.4),
        },
        PathPiece::Line { length: 0.7 },
    ];
    build::sweep_profile(f, &profile, &path).unwrap()
}

fn bored_ball(f: &Frame) -> Brep {
    let ball = build::sphere(&shifted(f, [0.5, 0.2, 0.0]), 1.3).unwrap();
    let drill = at(f, [-0.4, -0.4, -3.0], [0.3, 0.2, 1.0], [1.0, 0.0, 0.0]);
    subtract(&ball, &build::cylinder(&drill, 0.45, 6.5).unwrap())
}

fn oblique_cut(f: &Frame) -> Brep {
    let shaft = build::cylinder(f, 1.1, 4.0).unwrap();
    let slab = at(f, [0.0, 0.0, 2.0], [0.4, 0.25, 1.0], [1.0, 0.0, -0.4]);
    let slab = build::block(&slab, [12.0, 12.0, 1.2]).unwrap();
    boolean(&shaft, &slab, BoolOp::Intersect).unwrap()
}

fn torus_quarter(f: &Frame) -> Brep {
    let ring = build::torus(f, 3.0, 0.8).unwrap();
    let block = build::block(&shifted(f, [2.5, 2.5, 0.1]), [5.0, 5.0, 0.8]).unwrap();
    boolean(&ring, &block, BoolOp::Intersect).unwrap()
}

fn torus_slab(f: &Frame) -> Brep {
    let ring = build::torus(f, 3.0, 0.8).unwrap();
    let block = build::block(&shifted(f, [0.0, 0.0, 0.1]), [9.0, 9.0, 0.8]).unwrap();
    boolean(&ring, &block, BoolOp::Intersect).unwrap()
}

/// A block turned about the frame's `z` axis through half a radian.
fn sector(f: &Frame, from: f64, to: f64, height: f64) -> Brep {
    let upright = at(f, [0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let outer = vec![
        line(to, -height),
        line(to, height),
        line(from, height),
        line(from, -height),
    ];
    revolve(&upright, outer, RevolveSweep::Angle(0.5))
}

/// Torus and sphere faces whose only loop is a hole.
fn pierced_torus(f: &Frame) -> Brep {
    let ring = build::torus(f, 3.0, 0.8).unwrap();
    subtract(&ring, &sector(f, 3.2, 5.0, 0.3))
}

fn pierced_ball(f: &Frame) -> Brep {
    let ball = build::sphere(f, 1.0).unwrap();
    subtract(&ball, &sector(f, 0.5, 2.0, 0.2))
}

fn hollow_ball(f: &Frame) -> Brep {
    let ball = build::sphere(f, 1.0).unwrap();
    subtract(
        &ball,
        &build::sphere(&shifted(f, [0.1, 0.2, 0.0]), 0.6).unwrap(),
    )
}

fn ring_cavity(f: &Frame) -> Brep {
    let block = build::block(f, [4.0, 4.0, 2.0]).unwrap();
    subtract(&block, &build::torus(f, 1.0, 0.4).unwrap())
}

fn rounded_block(f: &Frame) -> Brep {
    let block = build::block(f, [3.0, 2.0, 1.0]).unwrap();
    let edges: Vec<EdgeIx> = (0..12).map(EdgeIx).collect();
    blend_edges(&block, &edges, EdgeBlend::Fillet { radius: 0.3 }).unwrap()
}

fn hollow_plate(f: &Frame) -> Brep {
    shell(&plate_simple(f), &[], 0.15).unwrap()
}

fn plate_simple(f: &Frame) -> Brep {
    let outer = vec![
        line(3.0, 0.0),
        arc(3.0, 2.0, 3.0, 1.0),
        line(0.0, 2.0),
        line(0.0, 0.0),
    ];
    let holes = Vec::new();
    build::extrude_profile(f, &Profile { outer, holes }, 1.0).unwrap()
}

fn cup(f: &Frame) -> Brep {
    let solid = build::cylinder(f, 1.0, 2.0).unwrap();
    let top = (0..solid.faces.len())
        .find(|&k| match &solid.surfaces[solid.faces[k].surface.0] {
            BrepSurface::Plane(p) => f.to_local(p.frame().origin()).z > 1.0,
            _ => false,
        })
        .unwrap();
    shell(&solid, &[FaceIx(top)], 0.1).unwrap()
}

fn mirrored_pipe(f: &Frame) -> Brep {
    let mirror = Transform::reflection(f.point_at(0.3, 0.1, 0.2), v3(0.6, 0.0, 0.8)).unwrap();
    transform(&pipe(f), &mirror).unwrap()
}

fn two_solids(f: &Frame) -> Brep {
    let mut both = bored_ball(f);
    both.append(&build::cone(&shifted(f, [5.0, 0.0, 0.0]), 0.4, 1.0, 1.0).unwrap());
    both
}

pub(super) fn shapes() -> Vec<Shape> {
    type Entry = (&'static str, fn(&Frame) -> Brep, i64, i64);
    let entries: [Entry; 25] = [
        ("block", |f| build::block(f, [1.0, 2.0, 3.0]).unwrap(), 1, 0),
        ("cylinder", |f| build::cylinder(f, 1.0, 2.5).unwrap(), 1, 0),
        ("frustum", |f| build::cone(f, 1.5, 0.7, 2.0).unwrap(), 1, 0),
        ("far nappe", far_nappe, 1, 0),
        ("ball", |f| build::sphere(f, 1.0).unwrap(), 1, 0),
        ("torus", |f| build::torus(f, 1.0, 0.35).unwrap(), 1, 1),
        ("fat torus", |f| build::torus(f, 1.0, 0.9).unwrap(), 1, 1),
        ("plate", plate, 1, 3),
        ("turned", |f| turned(f, RevolveSweep::Full), 1, 1),
        ("part turn", |f| turned(f, RevolveSweep::Angle(2.2)), 1, 0),
        (
            "most of a turn",
            |f| turned(f, RevolveSweep::Angle(-6.0)),
            1,
            0,
        ),
        ("ball wedge", ball_wedge, 1, 0),
        ("pipe", pipe, 1, 1),
        ("bored ball", bored_ball, 1, 1),
        ("oblique cut", oblique_cut, 1, 0),
        ("torus quarter", torus_quarter, 1, 0),
        ("torus slab", torus_slab, 1, 1),
        ("pierced torus", pierced_torus, 1, 1),
        ("pierced ball", pierced_ball, 1, 0),
        ("hollow ball", hollow_ball, 2, 0),
        ("ring cavity", ring_cavity, 2, 1),
        ("rounded block", rounded_block, 1, 0),
        ("hollow plate", hollow_plate, 2, 0),
        ("cup", cup, 1, 0),
        ("mirrored pipe", mirrored_pipe, 1, 1),
    ];
    let mut all: Vec<Shape> = entries
        .into_iter()
        .map(|(name, build, shells, genus)| Shape {
            name,
            build,
            shells,
            genus,
        })
        .collect();
    all.push(Shape {
        name: "two solids",
        build: two_solids,
        shells: 2,
        genus: 1,
    });
    all
}

/// Distance of a point from a carrier.
pub(super) fn distance(surface: &BrepSurface, p: Vec3) -> f64 {
    signed_distance(surface, p).abs()
}

/// Signed distance of a point from a carrier, from its implicit form.
fn signed_distance(surface: &BrepSurface, p: Vec3) -> f64 {
    let radial = |f: &Frame| {
        let l = f.to_local(p);
        ((l.x * l.x + l.y * l.y).sqrt(), l.z)
    };
    match surface {
        BrepSurface::Plane(s) => s.frame().to_local(p).z,
        BrepSurface::Cylinder(s) => radial(s.frame()).0 - s.radius(),
        BrepSurface::Cone(s) => {
            let (sin, cos) = sincos(s.half_angle());
            let (rho, _) = radial(s.frame());
            let h = (p - s.apex()).dot(s.frame().z()).abs();
            rho * cos - h * sin
        }
        BrepSurface::Sphere(s) => (p - s.frame().origin()).norm() - s.radius(),
        BrepSurface::Torus(s) => {
            let (rho, z) = radial(s.frame());
            let w = rho - s.major_radius();
            (w * w + z * z).sqrt() - s.minor_radius()
        }
        BrepSurface::Spline(_) => panic!("no such fixture"),
    }
}

/// Everything a mesh of `brep` promises, at the given options.
pub(super) fn assert_mesh(name: &str, brep: &Brep, options: &TessOptions, euler: i64) -> Mesh {
    let faces = |face: usize, p| distance(&brep.surfaces[brep.faces[face].surface.0], p);
    let edges = |edge: usize, p| curve_distance(&brep.curves[brep.edges[edge].curve.0], p);
    let carriers = Carriers {
        face: &faces,
        edge: &edges,
        exact: 1e-12,
        grid: 6,
    };
    assert_mesh_on(name, brep, options, euler, &carriers)
}

/// Distances from the carriers of a form, by code apart from the mesher.
pub(super) struct Carriers<'a> {
    /// From the carrier of a face.
    pub face: &'a dyn Fn(usize, Vec3) -> f64,
    /// From the carrier of an edge.
    pub edge: &'a dyn Fn(usize, Vec3) -> f64,
    /// Distance that counts as none.
    pub exact: f64,
    /// Divisions of a triangle's sides for the points tried.
    pub grid: u32,
}

/// [`assert_mesh`] with given carriers.
pub(super) fn assert_mesh_on(
    name: &str,
    brep: &Brep,
    options: &TessOptions,
    euler: i64,
    carriers: &Carriers<'_>,
) -> Mesh {
    let (exact, grid) = (carriers.exact, carriers.grid);
    let mesh = tessellate(brep, options).unwrap_or_else(|e| panic!("{name}: {e}"));
    let position = |v: u32| mesh.positions[v as usize];

    // Closed and consistently oriented: each directed edge once, with its
    // opposite.
    let mut uses: BTreeMap<(u32, u32), i32> = BTreeMap::new();
    let mut used = vec![false; mesh.positions.len()];
    for t in &mesh.triangles {
        for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            assert_ne!(a, b);
            *uses.entry((a, b)).or_default() += 1;
            used[a as usize] = true;
        }
    }
    for ((a, b), count) in &uses {
        assert_eq!(*count, 1, "{name}: edge {a}-{b} used {count} times");
        assert!(uses.contains_key(&(*b, *a)), "{name}: open edge {a}-{b}");
    }
    assert!(used.iter().all(|u| *u), "{name}: stray vertex");
    let found = mesh.positions.len() as i64 - uses.len() as i64 / 2 + mesh.triangles.len() as i64;
    assert_eq!(found, euler, "{name}: Euler characteristic");

    // Faces: contiguous ranges, corners on the carrier, facets near it.
    assert_eq!(mesh.face_triangles.len(), brep.faces.len());
    let mut end = 0;
    for (face, range) in mesh.face_triangles.iter().enumerate() {
        assert_eq!(range.start, end);
        assert!(!range.is_empty());
        end = range.end;
        for t in &mesh.triangles[range.clone()] {
            let [a, b, c] = t.map(position);
            for corner in [a, b, c] {
                assert!((carriers.face)(face, corner) <= exact, "{name}: corner off");
            }
            for i in 0..=grid {
                for j in 0..=(grid - i) {
                    let share = |k: u32| f64::from(k) / f64::from(grid);
                    let (s, t) = (share(i), share(j));
                    let p = a + (b - a) * s + (c - a) * t;
                    let d = (carriers.face)(face, p);
                    assert!(d <= options.chord_tol, "{name}: facet {d} away");
                }
            }
            if let Some(longest) = options.max_edge_len {
                for (p, q) in [(a, b), (b, c), (c, a)] {
                    assert!((p - q).norm() <= longest, "{name}: long edge");
                }
            }
        }
    }
    assert_eq!(end, mesh.triangles.len());

    // Edges: points on the curve, chords near it, every segment a mesh edge.
    assert_eq!(mesh.edge_polylines.len(), brep.edges.len());
    for (index, polyline) in mesh.edge_polylines.iter().enumerate() {
        let edge = &brep.edges[index];
        let ends = [polyline[0], polyline[polyline.len() - 1]];
        match edge.span {
            EdgeSpan::Bounded { vertices, .. } => {
                assert_eq!(ends, vertices.map(|v| mesh.vertex_indices[v.0]));
            }
            EdgeSpan::Ring => assert_eq!(ends[0], ends[1]),
        }
        for pair in polyline.windows(2) {
            assert!(uses.contains_key(&(pair[0], pair[1])));
            let (a, b) = (position(pair[0]), position(pair[1]));
            for k in 0..=8 {
                let d = (carriers.edge)(index, a + (b - a) * (f64::from(k) / 8.0));
                assert!(d <= options.chord_tol + exact, "{name}: chord {d} away");
                assert!(k % 8 != 0 || d <= exact, "{name}: point off its curve");
            }
        }
    }
    for (vertex, &index) in brep.vertices.iter().zip(&mesh.vertex_indices) {
        assert_eq!(vertex.point, position(index));
    }
    mesh
}

/// Distance from a curve; for an ellipse, by Newton steps on the parameter
/// of the nearest point.
pub(super) fn curve_distance(curve: &BrepCurve, p: Vec3) -> f64 {
    match curve {
        BrepCurve::Line(l) => (p - l.origin()).cross(l.dir()).norm(),
        BrepCurve::Circle(c) => {
            let l = c.frame().to_local(p);
            let w = (l.x * l.x + l.y * l.y).sqrt() - c.radius();
            (w * w + l.z * l.z).sqrt()
        }
        BrepCurve::Ellipse(e) => {
            let l = e.frame().to_local(p);
            let (a, b) = (e.major_radius(), e.minor_radius());
            let mut t = atan2(l.y / b, l.x / a);
            for _ in 0..8 {
                let (s, c) = sincos(t);
                let (dx, dy) = (a * c - l.x, b * s - l.y);
                let g = -dx * a * s + dy * b * c;
                let h = a * a * s * s + b * b * c * c - dx * a * c - dy * b * s;
                t -= g / h;
            }
            let (s, c) = sincos(t);
            v3(a * c - l.x, b * s - l.y, l.z).norm()
        }
        BrepCurve::Intersection(c) => {
            let (a, b) = c.surfaces();
            meeting_distance(&a, &b, p)
        }
        BrepCurve::Spline(_) => panic!("no such fixture"),
    }
}

/// Unit normal of a carrier near it, by differences of its implicit form.
pub(super) fn gradient(s: &BrepSurface, x: Vec3) -> Vec3 {
    let h = 1e-6;
    let along = |d: Vec3| signed_distance(s, x + d * h) - signed_distance(s, x - d * h);
    v3(
        along(v3(1.0, 0.0, 0.0)),
        along(v3(0.0, 1.0, 0.0)),
        along(v3(0.0, 0.0, 1.0)),
    ) / (2.0 * h)
}

/// Distance from the common points of two surfaces, from their implicit
/// forms alone: steps to the nearest point of the meeting of the two tangent
/// planes, which is on both surfaces in the limit.
fn meeting_distance(a: &BrepSurface, b: &BrepSurface, p: Vec3) -> f64 {
    let mut x = p;
    let mut best = f64::INFINITY;
    for _ in 0..60 {
        let (f, g) = (signed_distance(a, x), signed_distance(b, x));
        if f.abs().max(g.abs()) < 1e-13 {
            let found = (x - p).norm();
            if found >= best - 1e-14 {
                break;
            }
            best = found;
        }
        let (m, n) = (gradient(a, x), gradient(b, x));
        let along = m.cross(n);
        let square = along.norm_sq();
        let back = (n.cross(along) * -f + along.cross(m) * -g) / square;
        x = x + back + along * ((p - x).dot(along) / square);
    }
    best
}

#[test]
fn every_solid_gets_a_closed_mesh_within_tolerance() {
    for shape in shapes() {
        for frame in frames() {
            let brep = (shape.build)(&frame);
            let euler = 2 * (shape.shells - shape.genus);
            for chord in [0.3, 0.03, 0.004] {
                let options = TessOptions::new(chord);
                assert_mesh(shape.name, &brep, &options, euler);
            }
        }
    }
}
