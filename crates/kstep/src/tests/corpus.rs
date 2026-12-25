//! The export differential corpus: solids built through the public `kmodel`
//! API, one per shape and placement, deterministic.
//!
//! Every shape is written in unit-sized local coordinates of a frame and a
//! length scale; a placement supplies both (the world or a tilted frame,
//! model sizes from 1e-3 to 1e2). Shapes cover every `kmodel::build`
//! generator, Boolean composites on all five surface classes, edge blends,
//! face offsets and shells, mirrors and scales, and forms holding several
//! solids. [`super::export`] writes each case and compares it with the
//! OpenCascade reference.

use core::f64::consts::PI;

use kgeom::frame::Frame;
use kgeom::vec::{Point2, Point3, Vec2, Vec3};
use kmodel::blend::{EdgeBlend, blend_edges};
use kmodel::boolean::{BoolOp, boolean};
use kmodel::brep::{Brep, BrepCurve, BrepSurface, EdgeIx, EdgeSpan, FaceIx};
use kmodel::build::{
    self, PathPiece, Profile, ProfileSegment, RevolveAxis, RevolveSweep, sweep_profile,
};
use kmodel::offset::{offset_faces, shell, shell_outward};
use kmodel::transform::{Transform, transform};

use super::windows;

/// Result of building one shape.
pub type Built = Result<Brep, String>;

fn err<E: core::fmt::Debug>(what: &'static str) -> impl Fn(E) -> String {
    move |e| format!("{what}: {e:?}")
}

/// A frame and a length scale.
#[derive(Debug, Clone, Copy)]
pub struct Place {
    /// Short tag used in case names.
    pub tag: &'static str,
    /// Placement frame (its origin already scaled).
    pub frame: Frame,
    /// Length scale applied to every dimension.
    pub scale: f64,
}

fn tilted(origin: [f64; 3], z: [f64; 3], x: [f64; 3], scale: f64) -> Frame {
    let [ox, oy, oz] = origin;
    Frame::new(
        Point3::new(ox * scale, oy * scale, oz * scale),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap_or_else(|_| Frame::world())
}

/// The placements: `w*` world frames, `t*` a frame tilted off every axis,
/// `s*` a second skew frame far from the origin; suffix `1` unit size, `m`
/// millimetre size (1e-3), `c` centimetre size (1e-2), `k` hectometre
/// size (1e2).
pub fn places() -> [Place; 6] {
    let t = |scale| tilted([0.3, -1.2, 2.5], [0.36, 0.48, 0.8], [0.8, -0.6, 0.0], scale);
    let s = |scale| tilted([0.5, 0.3, -0.4], [1.0, -2.0, 3.0], [2.0, 1.0, 0.0], scale);
    [
        Place {
            tag: "w1",
            frame: Frame::world(),
            scale: 1.0,
        },
        Place {
            tag: "t1",
            frame: t(1.0),
            scale: 1.0,
        },
        Place {
            tag: "tm",
            frame: t(1e-3),
            scale: 1e-3,
        },
        Place {
            tag: "sk",
            frame: s(1e2),
            scale: 1e2,
        },
        Place {
            tag: "wc",
            frame: Frame::world(),
            scale: 1e-2,
        },
        Place {
            tag: "s1",
            frame: s(1.0),
            scale: 1.0,
        },
    ]
}

/// Placement sets by index into [`places`].
const ALL: &[usize] = &[0, 1, 2, 3, 4, 5];
const FOUR: &[usize] = &[0, 1, 2, 3];
const THREE: &[usize] = &[0, 1, 3];
const TWO: &[usize] = &[1, 4];
const WORLD: &[usize] = &[0, 4];

/// One named shape and the placements it is built in.
pub struct Shape {
    /// Class (for the report) and shape name.
    pub class: &'static str,
    /// Shape name, unique in the corpus.
    pub name: &'static str,
    /// Builder from a frame and a length scale.
    pub build: fn(&Frame, f64) -> Built,
    /// Indices into [`places`].
    pub places: &'static [usize],
}

/// One corpus case.
pub struct Case {
    /// `shape.place`.
    pub name: String,
    /// Shape class.
    pub class: &'static str,
    /// Model size (the placement's scale).
    pub scale: f64,
    /// The solid(s).
    pub brep: Brep,
}

/// Every case of the corpus (of one class, when given), in a fixed order;
/// refused builds are listed with their reason.
pub fn corpus(class: Option<&str>) -> (Vec<Case>, Vec<(String, String)>) {
    let places = places();
    let mut cases = Vec::new();
    let mut refused = Vec::new();
    for shape in shapes()
        .into_iter()
        .filter(|s| class.is_none_or(|c| c == s.class))
    {
        for &p in shape.places {
            let place = places[p];
            let name = format!("{}.{}", shape.name, place.tag);
            match (shape.build)(&place.frame, place.scale) {
                Ok(brep) => cases.push(Case {
                    name,
                    class: shape.class,
                    scale: place.scale,
                    brep,
                }),
                Err(e) => refused.push((name, e)),
            }
        }
    }
    (cases, refused)
}

// ---------------------------------------------------------------- helpers

/// A frame at local point `o` with local axis `z` and x hint `x`.
fn sub(f: &Frame, s: f64, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Result<Frame, String> {
    let dir = |v: [f64; 3]| f.x() * v[0] + f.y() * v[1] + f.z() * v[2];
    Frame::new(f.point_at(o[0] * s, o[1] * s, o[2] * s), dir(z), dir(x)).map_err(err("frame"))
}

fn local(f: &Frame, s: f64, o: [f64; 3]) -> Point3 {
    f.point_at(o[0] * s, o[1] * s, o[2] * s)
}

fn dir(f: &Frame, v: [f64; 3]) -> Vec3 {
    f.x() * v[0] + f.y() * v[1] + f.z() * v[2]
}

fn line(x: f64, y: f64) -> ProfileSegment {
    ProfileSegment::Line {
        to: Point2::new(x, y),
    }
}

fn arc(x: f64, y: f64, c: (f64, f64), ccw: bool) -> ProfileSegment {
    ProfileSegment::Arc {
        to: Point2::new(x, y),
        center: Point2::new(c.0, c.1),
        ccw,
    }
}

pub fn circle(c: (f64, f64), r: f64) -> Vec<ProfileSegment> {
    vec![ProfileSegment::Circle {
        center: Point2::new(c.0, c.1),
        radius: r,
    }]
}

/// Closed polygon through `points` (scaled).
pub fn polygon(points: &[(f64, f64)], s: f64) -> Vec<ProfileSegment> {
    points
        .iter()
        .cycle()
        .skip(1)
        .take(points.len())
        .map(|&(x, y)| line(x * s, y * s))
        .collect()
}

pub fn solid(outer: Vec<ProfileSegment>) -> Profile {
    Profile {
        outer,
        holes: Vec::new(),
    }
}

pub fn op(a: &Brep, b: &Brep, o: BoolOp) -> Built {
    boolean(a, b, o).map_err(err("boolean"))
}

/// Edges whose mid point (ring: centre), in `f`'s local coordinates divided
/// by `s`, satisfies `wanted`.
fn pick(b: &Brep, f: &Frame, s: f64, wanted: impl Fn([f64; 3], &BrepCurve) -> bool) -> Vec<EdgeIx> {
    use kgeom::curve::Curve;
    let mut found = Vec::new();
    for (index, edge) in b.edges.iter().enumerate() {
        let curve = &b.curves[edge.curve.0];
        let point = match (curve, edge.span) {
            (BrepCurve::Circle(c), EdgeSpan::Ring) => c.frame().origin(),
            (BrepCurve::Ellipse(e), EdgeSpan::Ring) => e.frame().origin(),
            (BrepCurve::Line(l), EdgeSpan::Bounded { range, .. }) => {
                l.eval(0.5 * (range.0 + range.1))
            }
            (BrepCurve::Circle(c), EdgeSpan::Bounded { range, .. }) => {
                c.eval(0.5 * (range.0 + range.1))
            }
            (BrepCurve::Ellipse(e), EdgeSpan::Bounded { range, .. }) => {
                e.eval(0.5 * (range.0 + range.1))
            }
            _ => continue,
        };
        let l = f.to_local(point);
        if wanted([l.x / s, l.y / s, l.z / s], curve) {
            found.push(EdgeIx(index));
        }
    }
    found
}

/// Faces whose carrier is a plane with outward normal along local `n`.
fn facing(b: &Brep, f: &Frame, n: [f64; 3]) -> Vec<FaceIx> {
    let want = dir(f, n);
    (0..b.faces.len())
        .filter(|&i| {
            let face = &b.faces[i];
            match b.surfaces[face.surface.0] {
                BrepSurface::Plane(p) => {
                    let normal = match face.sense {
                        ktopo::entity::Sense::Forward => p.frame().z(),
                        ktopo::entity::Sense::Reversed => -p.frame().z(),
                    };
                    normal.dot(want) > 1.0 - 1e-9
                }
                _ => false,
            }
        })
        .map(FaceIx)
        .collect()
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9
}

fn blend(b: &Brep, edges: &[EdgeIx], how: EdgeBlend) -> Built {
    if edges.is_empty() {
        return Err("no edge picked".into());
    }
    blend_edges(b, edges, how).map_err(err("blend"))
}

fn mirrored(b: &Brep, f: &Frame, s: f64, n: [f64; 3]) -> Built {
    let t =
        Transform::reflection(local(f, s, [0.1, 0.0, 0.0]), dir(f, n)).map_err(err("mirror"))?;
    transform(b, &t).map_err(err("transform"))
}

// ----------------------------------------------------------------- shapes

/// The shape table.
pub fn shapes() -> Vec<Shape> {
    let mut v = Vec::new();
    let mut add = |class, name, build, places| {
        v.push(Shape {
            class,
            name,
            build,
            places,
        })
    };
    // Generators.
    add("build", "block", block as fn(&Frame, f64) -> Built, ALL);
    add("build", "cylinder", cylinder, ALL);
    add("build", "cone_narrowing", cone_narrowing, ALL);
    add("build", "cone_widening", cone_widening, FOUR);
    add("build", "sphere", sphere, ALL);
    add("build", "torus", torus, ALL);
    add("build", "extrude_l", extrude_l, FOUR);
    add("build", "extrude_slot_holes", extrude_slot_holes, FOUR);
    add("build", "extrude_concave_arcs", extrude_concave_arcs, THREE);
    add("revolve", "revolve_tube", revolve_tube, FOUR);
    add(
        "revolve",
        "revolve_stepped_shaft",
        revolve_stepped_shaft,
        FOUR,
    );
    add("revolve", "revolve_arcs", revolve_arcs, FOUR);
    add("revolve", "revolve_capsule", revolve_capsule, THREE);
    add(
        "revolve",
        "revolve_partial_quarter",
        revolve_partial_quarter,
        FOUR,
    );
    add(
        "revolve",
        "revolve_partial_arcs",
        revolve_partial_arcs,
        FOUR,
    );
    add(
        "revolve",
        "revolve_partial_negative",
        revolve_partial_negative,
        THREE,
    );
    add(
        "revolve",
        "revolve_ring_partial",
        revolve_ring_partial,
        THREE,
    );
    add("sweep", "sweep_elbow", sweep_elbow, FOUR);
    add("sweep", "sweep_tube_elbow", sweep_tube_elbow, FOUR);
    add("sweep", "sweep_bar_s_bend", sweep_bar_s_bend, THREE);
    add("sweep", "sweep_l_twist", sweep_l_twist, THREE);
    add("sweep", "sweep_racetrack", sweep_racetrack, THREE);
    add("sweep", "sweep_frame_rect", sweep_frame_rect, THREE);
    // Booleans.
    add("boolean", "bored_ball", bored_ball, FOUR);
    add(
        "boolean",
        "oblique_cut_cylinder",
        oblique_cut_cylinder,
        FOUR,
    );
    add("boolean", "oblique_hole_plate", oblique_hole_plate, FOUR);
    add("boolean", "torus_half", torus_half, FOUR);
    add("boolean", "torus_bite", torus_bite, THREE);
    add("boolean", "frustum_stem", frustum_stem, FOUR);
    add("boolean", "multi_step_chain", multi_step_chain, THREE);
    add("boolean", "sphere_lens", sphere_lens, THREE);
    add("boolean", "sphere_bite", sphere_bite, THREE);
    add("boolean", "cone_oblique_cut", cone_oblique_cut, THREE);
    add("boolean", "block_sphere_cavity", block_sphere_cavity, THREE);
    add("boolean", "block_torus_cavity", block_torus_cavity, TWO);
    add("boolean", "touching_ball", touching_ball, THREE);
    add("boolean", "split_block", split_block, THREE);
    add("boolean", "disjoint_union", disjoint_union, THREE);
    add("boolean", "ball_on_block", ball_on_block, THREE);
    // Blends.
    add("blend", "chamfer_edge", chamfer_edge, FOUR);
    add("blend", "fillet_edge", fillet_edge, FOUR);
    add("blend", "rounded_prism", rounded_prism, FOUR);
    add("blend", "rounded_block", rounded_block, WORLD);
    add("blend", "fillet_corner", fillet_corner, WORLD);
    add("blend", "rim_fillets", rim_fillets, FOUR);
    add("blend", "rim_chamfers", rim_chamfers, FOUR);
    add("blend", "chain_fillet", chain_fillet, TWO);
    add("blend", "chain_chamfer", chain_chamfer, TWO);
    add("blend", "double_cone_rims", double_cone_rims, TWO);
    add("blend", "concave_fill", concave_fill, THREE);
    // Offsets and shells.
    add("offset", "offset_block_faces", offset_block_faces, FOUR);
    add("offset", "offset_bore", offset_bore, THREE);
    add("offset", "offset_curved", offset_curved, THREE);
    add("offset", "shell_cup", shell_cup, FOUR);
    add("offset", "shell_closed_block", shell_closed_block, THREE);
    add("offset", "shell_ball", shell_ball, THREE);
    add("offset", "shell_torus", shell_torus, TWO);
    add("offset", "shell_outward_tray", shell_outward_tray, THREE);
    add("offset", "shell_bottle", shell_bottle, TWO);
    // Transforms.
    add("transform", "mirror_elbow", mirror_elbow, FOUR);
    add("transform", "mirror_l", mirror_l, THREE);
    add(
        "transform",
        "mirror_oblique_plate",
        mirror_oblique_plate,
        THREE,
    );
    add(
        "transform",
        "mirror_partial_revolve",
        mirror_partial_revolve,
        THREE,
    );
    add(
        "transform",
        "mirror_rounded_prism",
        mirror_rounded_prism,
        TWO,
    );
    add("transform", "mirror_shell_ball", mirror_shell_ball, TWO);
    add("transform", "scaled_bored_ball", scaled_bored_ball, THREE);
    add("transform", "scaled_torus_half", scaled_torus_half, THREE);
    // Windows every straight seam meets.
    add(
        "windows",
        "staggered_slots",
        windows::staggered_slots,
        THREE,
    );
    add("windows", "torus_pocket", windows::torus_pocket, THREE);
    add("windows", "torus_pockets", windows::torus_pockets, THREE);
    add("windows", "bend_pockets", windows::bend_pockets, THREE);
    add(
        "windows",
        "torus_on_equator",
        windows::torus_pocket_on_equator,
        TWO,
    );
    add(
        "windows",
        "bend_on_equator",
        windows::bend_pocket_on_equator,
        TWO,
    );
    // Several solids in one form.
    add("multi", "three_primitives", three_primitives, FOUR);
    add("multi", "hollow_and_solid", hollow_and_solid, THREE);
    for (class, name, build, places) in super::section::SHAPES {
        add(class, name, build, places);
    }
    v
}

fn block(f: &Frame, s: f64) -> Built {
    build::block(f, [2.0 * s, 3.0 * s, 1.5 * s]).map_err(err("block"))
}

fn cylinder(f: &Frame, s: f64) -> Built {
    build::cylinder(f, 0.8 * s, 2.0 * s).map_err(err("cylinder"))
}

fn cone_narrowing(f: &Frame, s: f64) -> Built {
    build::cone(f, 1.0 * s, 0.4 * s, 1.5 * s).map_err(err("cone"))
}

fn cone_widening(f: &Frame, s: f64) -> Built {
    build::cone(f, 0.3 * s, 0.9 * s, 0.7 * s).map_err(err("cone"))
}

fn sphere(f: &Frame, s: f64) -> Built {
    build::sphere(f, 1.0 * s).map_err(err("sphere"))
}

fn torus(f: &Frame, s: f64) -> Built {
    build::torus(f, 1.5 * s, 0.4 * s).map_err(err("torus"))
}

fn l_outline() -> [(f64, f64); 6] {
    [
        (0.0, 0.0),
        (4.0, 0.0),
        (4.0, 1.0),
        (1.0, 1.0),
        (1.0, 3.0),
        (0.0, 3.0),
    ]
}

fn extrude_l(f: &Frame, s: f64) -> Built {
    build::extrude_profile(f, &solid(polygon(&l_outline(), s)), 1.5 * s).map_err(err("extrude"))
}

fn extrude_slot_holes(f: &Frame, s: f64) -> Built {
    // A stadium with a round hole and a square hole.
    let (h, r) = (1.5 * s, 0.8 * s);
    let outer = vec![
        line(h, -r),
        arc(h, r, (h, 0.0), true),
        line(-h, r),
        arc(-h, -r, (-h, 0.0), true),
    ];
    let profile = Profile {
        outer,
        holes: vec![
            circle((-1.2 * s, 0.0), 0.35 * s),
            polygon(&[(0.3, -0.3), (0.9, -0.3), (0.9, 0.3), (0.3, 0.3)], s),
        ],
    };
    build::extrude_profile(f, &profile, 0.6 * s).map_err(err("extrude"))
}

fn extrude_concave_arcs(f: &Frame, s: f64) -> Built {
    // A square whose top side bulges out and right side is scooped in.
    let outer = vec![
        line(2.0 * s, 0.0),
        arc(2.0 * s, 2.0 * s, (2.5 * s, 1.0 * s), false),
        arc(0.0, 2.0 * s, (1.0 * s, 2.0 * s), true),
        line(0.0, 0.0),
    ];
    build::extrude_profile(f, &solid(outer), 0.8 * s).map_err(err("extrude"))
}

pub fn y_axis() -> RevolveAxis {
    RevolveAxis {
        origin: Point2::new(0.0, 0.0),
        direction: Vec2::new(0.0, 1.0),
    }
}

pub fn revolve(f: &Frame, profile: &Profile, sweep: RevolveSweep) -> Built {
    build::revolve_profile(f, profile, y_axis(), sweep).map_err(err("revolve"))
}

fn revolve_tube(f: &Frame, s: f64) -> Built {
    let p = solid(polygon(
        &[(0.6, 0.0), (1.0, 0.0), (1.0, 2.0), (0.6, 2.0)],
        s,
    ));
    revolve(f, &p, RevolveSweep::Full)
}

fn stepped_profile(s: f64) -> Profile {
    // Discs, cylinders and a cone, along the axis.
    solid(polygon(
        &[
            (0.0, 0.0),
            (1.0, 0.0),
            (1.0, 1.0),
            (0.5, 1.6),
            (0.5, 2.4),
            (0.0, 2.4),
        ],
        s,
    ))
}

fn revolve_stepped_shaft(f: &Frame, s: f64) -> Built {
    revolve(f, &stepped_profile(s), RevolveSweep::Full)
}

fn revolve_arcs(f: &Frame, s: f64) -> Built {
    // A cylinder with a convex torus bead and a concave torus groove.
    let outer = vec![
        line(1.0 * s, 0.0),
        line(1.0 * s, 0.5 * s),
        arc(1.0 * s, 1.1 * s, (1.0 * s, 0.8 * s), true),
        line(1.0 * s, 1.5 * s),
        arc(1.0 * s, 2.1 * s, (1.0 * s, 1.8 * s), false),
        line(1.0 * s, 2.5 * s),
        line(0.0, 2.5 * s),
        line(0.0, 0.0),
    ];
    revolve(f, &solid(outer), RevolveSweep::Full)
}

fn revolve_capsule(f: &Frame, s: f64) -> Built {
    // Two hemispheres on a cylinder: arcs centred on the axis.
    let r = 0.7 * s;
    let outer = vec![
        arc(r, 0.0, (0.0, 0.0), true),
        line(r, 1.5 * s),
        arc(0.0, 1.5 * s + r, (0.0, 1.5 * s), true),
        line(0.0, -r),
    ];
    revolve(f, &solid(outer), RevolveSweep::Full)
}

fn revolve_partial_quarter(f: &Frame, s: f64) -> Built {
    revolve(f, &stepped_profile(s), RevolveSweep::Angle(0.5 * PI))
}

fn revolve_partial_arcs(f: &Frame, s: f64) -> Built {
    let outer = vec![
        line(1.6 * s, 0.0),
        arc(1.6 * s, 1.0 * s, (1.6 * s, 0.5 * s), true),
        line(0.6 * s, 1.0 * s),
        arc(0.6 * s, 0.0, (0.6 * s, 0.5 * s), true),
    ];
    let mut p = solid(outer);
    p.outer.rotate_left(1);
    revolve(f, &p, RevolveSweep::Angle(1.5 * PI))
}

fn revolve_partial_negative(f: &Frame, s: f64) -> Built {
    let p = solid(polygon(
        &[(0.4, 0.0), (1.2, 0.0), (0.9, 1.0), (0.4, 1.2)],
        s,
    ));
    revolve(f, &p, RevolveSweep::Angle(-2.0))
}

fn revolve_ring_partial(f: &Frame, s: f64) -> Built {
    // A whole circle revolved part way: torus pieces and two discs.
    let p = solid(circle((1.2 * s, 0.3 * s), 0.35 * s));
    revolve(f, &p, RevolveSweep::Angle(2.4))
}

fn sweep(f: &Frame, p: &Profile, path: &[PathPiece]) -> Built {
    sweep_profile(f, p, path).map_err(err("sweep"))
}

fn arc_piece(radius: f64, angle: f64, toward: (f64, f64)) -> PathPiece {
    PathPiece::Arc {
        radius,
        angle,
        toward: Vec2::new(toward.0, toward.1),
    }
}

fn elbow_path(s: f64) -> [PathPiece; 3] {
    [
        PathPiece::Line { length: 1.0 * s },
        arc_piece(1.0 * s, 0.5 * PI, (0.0, 1.0)),
        PathPiece::Line { length: 0.6 * s },
    ]
}

fn sweep_elbow(f: &Frame, s: f64) -> Built {
    sweep(f, &solid(circle((0.0, 0.0), 0.3 * s)), &elbow_path(s))
}

fn sweep_tube_elbow(f: &Frame, s: f64) -> Built {
    let p = Profile {
        outer: circle((0.05 * s, -0.1 * s), 0.4 * s),
        holes: vec![circle((0.05 * s, -0.1 * s), 0.25 * s)],
    };
    sweep(f, &p, &elbow_path(s))
}

fn sweep_bar_s_bend(f: &Frame, s: f64) -> Built {
    let p = solid(polygon(
        &[(-0.3, -0.1), (0.5, -0.1), (0.5, 0.2), (-0.3, 0.2)],
        s,
    ));
    let path = [
        PathPiece::Line { length: 0.5 * s },
        arc_piece(1.2 * s, 0.5 * PI, (1.0, 0.0)),
        arc_piece(1.0 * s, 1.0, (-1.0, 0.0)),
        PathPiece::Line { length: 0.7 * s },
    ];
    sweep(f, &p, &path)
}

fn sweep_l_twist(f: &Frame, s: f64) -> Built {
    let pts = [
        (-0.25, -0.15),
        (0.35, -0.15),
        (0.35, 0.05),
        (-0.05, 0.05),
        (-0.05, 0.35),
        (-0.25, 0.35),
    ];
    let path = [
        PathPiece::Line { length: 0.5 * s },
        arc_piece(1.2 * s, 0.5 * PI, (1.0, 0.0)),
        arc_piece(1.0 * s, 1.0, (0.0, 1.0)),
        PathPiece::Line { length: 0.7 * s },
    ];
    sweep(f, &solid(polygon(&pts, s)), &path)
}

fn sweep_racetrack(f: &Frame, s: f64) -> Built {
    let path = [
        PathPiece::Line { length: 2.0 * s },
        arc_piece(1.0 * s, PI, (1.0, 0.0)),
        PathPiece::Line { length: 2.0 * s },
        arc_piece(1.0 * s, PI, (1.0, 0.0)),
    ];
    sweep(f, &solid(circle((0.1 * s, 0.05 * s), 0.3 * s)), &path)
}

fn sweep_frame_rect(f: &Frame, s: f64) -> Built {
    let quarter = arc_piece(0.8 * s, 0.5 * PI, (1.0, 0.0));
    let path = [
        PathPiece::Line { length: 2.0 * s },
        quarter,
        PathPiece::Line { length: 1.0 * s },
        quarter,
        PathPiece::Line { length: 2.0 * s },
        quarter,
        PathPiece::Line { length: 1.0 * s },
        quarter,
    ];
    let p = solid(polygon(
        &[(-0.2, -0.15), (0.3, -0.15), (0.3, 0.15), (-0.2, 0.15)],
        s,
    ));
    sweep(f, &p, &path)
}

fn bored_ball(f: &Frame, s: f64) -> Built {
    let ball = build::sphere(f, s).map_err(err("sphere"))?;
    let drill = build::cylinder(
        &sub(f, s, [0.0, 0.0, -2.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])?,
        0.4 * s,
        4.0 * s,
    )
    .map_err(err("cylinder"))?;
    op(&ball, &drill, BoolOp::Subtract)
}

fn oblique_cut_cylinder(f: &Frame, s: f64) -> Built {
    let shaft = build::cylinder(f, 0.8 * s, 2.0 * s).map_err(err("cylinder"))?;
    // A large block whose bottom face is a plane tilted 30 degrees.
    let tool = build::block(
        &sub(
            f,
            s,
            [0.0, -0.5, 2.266_025_403_784_438_6],
            [0.0, -0.5, 0.866_025_403_784_438_6],
            [1.0, 0.0, 0.0],
        )?,
        [3.0 * s, 3.0 * s, 2.0 * s],
    )
    .map_err(err("block"))?;
    op(&shaft, &tool, BoolOp::Subtract)
}

fn oblique_hole_plate(f: &Frame, s: f64) -> Built {
    let plate = build::block(f, [3.0 * s, 2.0 * s, 0.5 * s]).map_err(err("block"))?;
    let drill = build::cylinder(
        &sub(f, s, [0.0, -1.0, -1.5], [0.0, 0.5, 0.75], [1.0, 0.0, 0.0])?,
        0.3 * s,
        4.0 * s,
    )
    .map_err(err("cylinder"))?;
    op(&plate, &drill, BoolOp::Subtract)
}

fn torus_half(f: &Frame, s: f64) -> Built {
    let ring = build::torus(f, 1.5 * s, 0.4 * s).map_err(err("torus"))?;
    let half = build::block(
        &sub(f, s, [1.1, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])?,
        [2.2 * s, 4.2 * s, 1.0 * s],
    )
    .map_err(err("block"))?;
    op(&ring, &half, BoolOp::Intersect)
}

fn torus_bite(f: &Frame, s: f64) -> Built {
    // A quarter removed and the top cut flat above the equator.
    let ring = build::torus(f, 1.5 * s, 0.4 * s).map_err(err("torus"))?;
    let quarter = build::block(
        &sub(f, s, [1.1, 1.1, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])?,
        [2.2 * s, 2.2 * s, 1.0 * s],
    )
    .map_err(err("block"))?;
    let bitten = op(&ring, &quarter, BoolOp::Subtract)?;
    let lid = build::block(
        &sub(f, s, [0.0, 0.0, 0.7], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])?,
        [4.2 * s, 4.2 * s, 1.0 * s],
    )
    .map_err(err("block"))?;
    op(&bitten, &lid, BoolOp::Subtract)
}

fn frustum_stem(f: &Frame, s: f64) -> Built {
    let frustum = build::cone(f, 1.0 * s, 0.5 * s, 1.0 * s).map_err(err("cone"))?;
    let stem = build::cylinder(
        &sub(f, s, [0.0, 0.0, 0.5], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])?,
        0.25 * s,
        1.5 * s,
    )
    .map_err(err("cylinder"))?;
    let foot = build::cylinder(
        &sub(f, s, [0.0, 0.0, -0.4], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])?,
        1.2 * s,
        0.4 * s,
    )
    .map_err(err("cylinder"))?;
    let up = op(&frustum, &stem, BoolOp::Unite)?;
    op(&up, &foot, BoolOp::Unite)
}

fn multi_step_chain(f: &Frame, s: f64) -> Built {
    let plate = build::block(f, [4.0 * s, 3.0 * s, 1.0 * s]).map_err(err("block"))?;
    let z = [0.0, 0.0, 1.0];
    let x = [1.0, 0.0, 0.0];
    let hole = build::cylinder(&sub(f, s, [-1.0, 0.0, -1.0], z, x)?, 0.4 * s, 2.0 * s)
        .map_err(err("cylinder"))?;
    let boss = build::cylinder(&sub(f, s, [1.0, 0.5, 0.5], z, x)?, 0.6 * s, 0.7 * s)
        .map_err(err("cylinder"))?;
    let pocket =
        build::sphere(&sub(f, s, [1.0, -0.8, 0.5], z, x)?, 0.45 * s).map_err(err("sphere"))?;
    let slot = build::block(
        &sub(f, s, [0.0, -1.5, 0.0], z, x)?,
        [1.0 * s, 0.8 * s, 0.6 * s],
    )
    .map_err(err("block"))?;
    let a = op(&plate, &hole, BoolOp::Subtract)?;
    let b = op(&a, &boss, BoolOp::Unite)?;
    let c = op(&b, &pocket, BoolOp::Subtract)?;
    op(&c, &slot, BoolOp::Subtract)
}

fn sphere_lens(f: &Frame, s: f64) -> Built {
    let a = build::sphere(f, s).map_err(err("sphere"))?;
    let b = build::sphere(
        &sub(f, s, [1.2, 0.3, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])?,
        0.9 * s,
    )
    .map_err(err("sphere"))?;
    op(&a, &b, BoolOp::Intersect)
}

fn sphere_bite(f: &Frame, s: f64) -> Built {
    let a = build::sphere(f, s).map_err(err("sphere"))?;
    let b = build::sphere(
        &sub(f, s, [0.7, 0.7, 0.4], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])?,
        0.6 * s,
    )
    .map_err(err("sphere"))?;
    op(&a, &b, BoolOp::Subtract)
}

fn cone_oblique_cut(f: &Frame, s: f64) -> Built {
    // A plane at 20 degrees to the cone's base: an ellipse edge.
    let c = build::cone(f, 1.0 * s, 0.3 * s, 1.6 * s).map_err(err("cone"))?;
    let tool = build::block(
        &sub(
            f,
            s,
            [0.0, -0.342_020_143_325_668_7, 1.611],
            [0.0, -0.342_020_143_325_668_7, 0.939_692_620_785_908_4],
            [1.0, 0.0, 0.0],
        )?,
        [3.0 * s, 3.0 * s, 2.0 * s],
    )
    .map_err(err("block"))?;
    op(&c, &tool, BoolOp::Subtract)
}

fn block_sphere_cavity(f: &Frame, s: f64) -> Built {
    let b = build::block(f, [2.0 * s, 2.0 * s, 2.0 * s]).map_err(err("block"))?;
    let ball = build::sphere(
        &sub(f, s, [0.2, -0.1, 0.1], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])?,
        0.5 * s,
    )
    .map_err(err("sphere"))?;
    op(&b, &ball, BoolOp::Subtract)
}

fn block_torus_cavity(f: &Frame, s: f64) -> Built {
    let b = build::block(f, [4.0 * s, 4.0 * s, 2.0 * s]).map_err(err("block"))?;
    let ring = build::torus(
        &sub(f, s, [0.0, 0.0, 0.0], [0.0, 0.3, 1.0], [1.0, 0.0, 0.0])?,
        1.2 * s,
        0.4 * s,
    )
    .map_err(err("torus"))?;
    op(&b, &ring, BoolOp::Subtract)
}

fn touching_ball(f: &Frame, s: f64) -> Built {
    // A ball resting on a block's top face at one point: two solids.
    let a = build::block(f, [2.0 * s, 2.0 * s, 1.0 * s]).map_err(err("block"))?;
    let b = build::sphere(
        &sub(f, s, [0.2, -0.1, 1.1], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])?,
        0.6 * s,
    )
    .map_err(err("sphere"))?;
    op(&a, &b, BoolOp::Unite)
}

fn split_block(f: &Frame, s: f64) -> Built {
    // A slot cut right through: the two halves stay one form.
    let a = build::block(f, [3.0 * s, 1.0 * s, 1.0 * s]).map_err(err("block"))?;
    let b = build::block(
        &sub(f, s, [0.2, 0.0, 0.0], [0.0, 0.3, 1.0], [1.0, 0.0, 0.0])?,
        [0.4 * s, 3.0 * s, 3.0 * s],
    )
    .map_err(err("block"))?;
    op(&a, &b, BoolOp::Subtract)
}

fn disjoint_union(f: &Frame, s: f64) -> Built {
    let a = build::block(f, [1.0 * s, 1.0 * s, 1.0 * s]).map_err(err("block"))?;
    let b = build::torus(
        &sub(f, s, [3.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0])?,
        0.8 * s,
        0.3 * s,
    )
    .map_err(err("torus"))?;
    op(&a, &b, BoolOp::Unite)
}

fn ball_on_block(f: &Frame, s: f64) -> Built {
    // A ball sunk into a block's top face: a sphere cap on a plane.
    let a = build::block(f, [2.0 * s, 2.0 * s, 1.0 * s]).map_err(err("block"))?;
    let b = build::sphere(
        &sub(f, s, [0.1, 0.0, 0.8], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])?,
        0.6 * s,
    )
    .map_err(err("sphere"))?;
    op(&a, &b, BoolOp::Unite)
}

fn std_block(f: &Frame, s: f64) -> Built {
    build::block(f, [4.0 * s, 3.0 * s, 2.0 * s]).map_err(err("block"))
}

fn chamfer_edge(f: &Frame, s: f64) -> Built {
    let b = std_block(f, s)?;
    let e = pick(&b, f, s, |p, _| near(p[0], 2.0) && near(p[2], 1.0));
    blend(&b, &e, EdgeBlend::Chamfer { distance: 0.4 * s })
}

fn fillet_edge(f: &Frame, s: f64) -> Built {
    let b = std_block(f, s)?;
    let e = pick(&b, f, s, |p, _| near(p[1], -1.5) && near(p[2], 1.0));
    blend(&b, &e, EdgeBlend::Fillet { radius: 0.5 * s })
}

fn rounded(f: &Frame, s: f64) -> Built {
    let b = std_block(f, s)?;
    let e = pick(&b, f, s, |p, _| {
        near(p[0].abs(), 2.0) && near(p[1].abs(), 1.5)
    });
    blend(&b, &e, EdgeBlend::Fillet { radius: 0.6 * s })
}

fn rounded_prism(f: &Frame, s: f64) -> Built {
    rounded(f, s)
}

fn rounded_block(f: &Frame, s: f64) -> Built {
    let b = std_block(f, s)?;
    let all: Vec<EdgeIx> = (0..b.edges.len()).map(EdgeIx).collect();
    blend(&b, &all, EdgeBlend::Fillet { radius: 0.4 * s })
}

fn fillet_corner(f: &Frame, s: f64) -> Built {
    let b = std_block(f, s)?;
    let e = pick(&b, f, s, |p, _| {
        (near(p[0], 2.0) && near(p[1], 1.5))
            || (near(p[0], 2.0) && near(p[2], 1.0))
            || (near(p[1], 1.5) && near(p[2], 1.0))
    });
    blend(&b, &e, EdgeBlend::Fillet { radius: 0.4 * s })
}

fn shaft(f: &Frame, s: f64) -> Built {
    build::cylinder(f, 1.5 * s, 2.0 * s).map_err(err("cylinder"))
}

fn rim_fillets(f: &Frame, s: f64) -> Built {
    let b = shaft(f, s)?;
    let e = pick(&b, f, s, |_, c| matches!(c, BrepCurve::Circle(_)));
    blend(&b, &e, EdgeBlend::Fillet { radius: 0.3 * s })
}

fn rim_chamfers(f: &Frame, s: f64) -> Built {
    let b = shaft(f, s)?;
    let e = pick(&b, f, s, |p, c| {
        matches!(c, BrepCurve::Circle(_)) && near(p[2], 2.0)
    });
    blend(&b, &e, EdgeBlend::Chamfer { distance: 0.3 * s })
}

fn chain(f: &Frame, s: f64, how: EdgeBlend) -> Built {
    let r = rounded(f, s)?;
    let e = pick(&r, f, s, |p, _| near(p[2], 1.0));
    blend(&r, &e, how)
}

fn chain_fillet(f: &Frame, s: f64) -> Built {
    chain(f, s, EdgeBlend::Fillet { radius: 0.2 * s })
}

fn chain_chamfer(f: &Frame, s: f64) -> Built {
    chain(f, s, EdgeBlend::Chamfer { distance: 0.2 * s })
}

fn double_cone_rims(f: &Frame, s: f64) -> Built {
    // `kmodel::blend::tests::rim_chamfers_on_the_two_nappes_of_one_cone`.
    let (l, w, t, round, bore, d) = (8.0, 5.0, 1.0, 1.0, 0.3, 0.2);
    let b = build::block(f, [l * s, w * s, t * s]).map_err(err("block"))?;
    let up = pick(&b, f, s, |p, _| {
        near(p[0].abs(), 0.5 * l) && near(p[1].abs(), 0.5 * w)
    });
    let rounded = blend(&b, &up, EdgeBlend::Fillet { radius: round * s })?;
    let below = sub(f, s, [0.0, 0.0, -t], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])?;
    let drill = build::cylinder(&below, bore * s, 2.0 * t * s).map_err(err("cylinder"))?;
    let drilled = op(&rounded, &drill, BoolOp::Subtract)?;
    let rims = pick(&drilled, f, s, |p, c| {
        matches!(c, BrepCurve::Circle(k) if near(k.radius() / s, bore))
            && near(p[0], 0.0)
            && near(p[1], 0.0)
    });
    blend(&drilled, &rims, EdgeBlend::Chamfer { distance: d * s })
}

fn concave_fill(f: &Frame, s: f64) -> Built {
    // The inner corner edge of an L prism, filled with a fillet.
    let b = build::extrude_profile(f, &solid(polygon(&l_outline(), s)), 1.5 * s)
        .map_err(err("extrude"))?;
    let e = pick(&b, f, s, |p, _| near(p[0], 1.0) && near(p[1], 1.0));
    blend(&b, &e, EdgeBlend::Fillet { radius: 0.3 * s })
}

fn offset_block_faces(f: &Frame, s: f64) -> Built {
    let b = std_block(f, s)?;
    let mut moves: Vec<(FaceIx, f64)> = facing(&b, f, [0.0, 0.0, 1.0])
        .into_iter()
        .map(|x| (x, 0.3 * s))
        .collect();
    moves.extend(
        facing(&b, f, [1.0, 0.0, 0.0])
            .into_iter()
            .map(|x| (x, -0.5 * s)),
    );
    offset_faces(&b, &moves).map_err(err("offset"))
}

fn plate_with_hole(f: &Frame, s: f64) -> Built {
    let plate = build::block(f, [3.0 * s, 2.0 * s, 0.6 * s]).map_err(err("block"))?;
    let drill = build::cylinder(
        &sub(f, s, [0.3, 0.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])?,
        0.4 * s,
        2.0 * s,
    )
    .map_err(err("cylinder"))?;
    op(&plate, &drill, BoolOp::Subtract)
}

fn offset_bore(f: &Frame, s: f64) -> Built {
    let b = plate_with_hole(f, s)?;
    let bore: Vec<(FaceIx, f64)> = (0..b.faces.len())
        .filter(|&i| matches!(b.surfaces[b.faces[i].surface.0], BrepSurface::Cylinder(_)))
        .map(|i| (FaceIx(i), 0.15 * s))
        .collect();
    offset_faces(&b, &bore).map_err(err("offset"))
}

fn offset_curved(f: &Frame, s: f64) -> Built {
    // Every face of the stepped shaft grown: discs, cylinders and the cone.
    let b = revolve_stepped_shaft(f, s)?;
    let all: Vec<(FaceIx, f64)> = (0..b.faces.len()).map(|i| (FaceIx(i), 0.1 * s)).collect();
    offset_faces(&b, &all).map_err(err("offset"))
}

fn shell_cup(f: &Frame, s: f64) -> Built {
    let b = std_block(f, s)?;
    shell(&b, &facing(&b, f, [0.0, 0.0, 1.0]), 0.25 * s).map_err(err("shell"))
}

fn shell_closed_block(f: &Frame, s: f64) -> Built {
    let b = rounded(f, s)?;
    shell(&b, &[], 0.2 * s).map_err(err("shell"))
}

fn shell_ball(f: &Frame, s: f64) -> Built {
    let b = build::sphere(f, 2.0 * s).map_err(err("sphere"))?;
    shell(&b, &[], 0.3 * s).map_err(err("shell"))
}

fn shell_torus(f: &Frame, s: f64) -> Built {
    let b = build::torus(f, 3.0 * s, 1.0 * s).map_err(err("torus"))?;
    shell(&b, &[], 0.3 * s).map_err(err("shell"))
}

fn shell_outward_tray(f: &Frame, s: f64) -> Built {
    let b = std_block(f, s)?;
    shell_outward(&b, &facing(&b, f, [0.0, 0.0, 1.0]), 0.25 * s).map_err(err("shell"))
}

fn shell_bottle(f: &Frame, s: f64) -> Built {
    // `kmodel::offset::tests_shell::revolved_bottle_shells_through_its_neck`.
    let (r, h1, n, h2, h3) = (2.0, 3.0, 0.6, 4.0, 5.0);
    let p = solid(polygon(
        &[(0.0, 0.0), (r, 0.0), (r, h1), (n, h2), (n, h3), (0.0, h3)],
        s,
    ));
    let bottle = revolve(f, &p, RevolveSweep::Full)?;
    // The neck's top disc lies in the profile plane's y = h3, i.e. frame y.
    let top: Vec<FaceIx> = facing(&bottle, f, [0.0, 1.0, 0.0])
        .into_iter()
        .filter(|&i| match bottle.surfaces[bottle.faces[i.0].surface.0] {
            BrepSurface::Plane(p) => near(f.to_local(p.frame().origin()).y / s, h3),
            _ => false,
        })
        .collect();
    shell(&bottle, &top, 0.15 * s).map_err(err("shell"))
}

fn mirror_elbow(f: &Frame, s: f64) -> Built {
    mirrored(&sweep_tube_elbow(f, s)?, f, s, [1.0, 0.2, 0.0])
}

fn mirror_l(f: &Frame, s: f64) -> Built {
    mirrored(&extrude_l(f, s)?, f, s, [0.0, 0.0, 1.0])
}

fn mirror_oblique_plate(f: &Frame, s: f64) -> Built {
    mirrored(&oblique_hole_plate(f, s)?, f, s, [0.0, 1.0, 0.3])
}

fn mirror_partial_revolve(f: &Frame, s: f64) -> Built {
    mirrored(&revolve_partial_arcs(f, s)?, f, s, [1.0, 0.0, 0.0])
}

fn mirror_rounded_prism(f: &Frame, s: f64) -> Built {
    mirrored(&rounded(f, s)?, f, s, [0.3, 0.4, 0.5])
}

fn mirror_shell_ball(f: &Frame, s: f64) -> Built {
    mirrored(&shell_ball(f, s)?, f, s, [0.0, 1.0, 0.0])
}

fn scaled(b: &Brep, f: &Frame, s: f64, k: f64) -> Built {
    let t = Transform::scaling(local(f, s, [0.5, -0.2, 0.1]), k).map_err(err("scale"))?;
    transform(b, &t).map_err(err("transform"))
}

fn scaled_bored_ball(f: &Frame, s: f64) -> Built {
    scaled(&bored_ball(f, s)?, f, s, 0.37)
}

fn scaled_torus_half(f: &Frame, s: f64) -> Built {
    scaled(&torus_half(f, s)?, f, s, 1.7)
}

fn three_primitives(f: &Frame, s: f64) -> Built {
    let z = [0.0, 0.0, 1.0];
    let mut all = build::block(f, [1.0 * s, 1.0 * s, 1.0 * s]).map_err(err("block"))?;
    all.append(
        &build::sphere(&sub(f, s, [3.0, 0.0, 0.0], z, [1.0, 0.0, 0.0])?, 0.8 * s)
            .map_err(err("sphere"))?,
    );
    all.append(
        &build::torus(
            &sub(f, s, [0.0, 4.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0])?,
            1.0 * s,
            0.3 * s,
        )
        .map_err(err("torus"))?,
    );
    Ok(all)
}

fn hollow_and_solid(f: &Frame, s: f64) -> Built {
    let mut all = shell_ball(f, s)?;
    all.append(
        &build::cone(
            &sub(f, s, [5.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0])?,
            1.0 * s,
            0.4 * s,
            1.0 * s,
        )
        .map_err(err("cone"))?,
    );
    Ok(all)
}
