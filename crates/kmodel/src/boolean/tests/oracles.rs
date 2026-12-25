//! Independent oracles: CSG point membership, a long composition chain,
//! rigid-frame invariance, determinism, near-degeneracy, and fuzzing.

#![allow(clippy::disallowed_methods)]

use super::fixtures::*;
use super::matrix::{Expect, check, rows};
use super::occt::category;
use crate::boolean::BoolOp::{self, *};
use crate::boolean::{BooleanError, boolean, point_in_brep, points_in_brep};
use crate::brep::{Brep, BrepCurve, BrepSurface, EdgeSpan};
use core::f64::consts::PI;
use kgeom::curve::{Circle, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cylinder, Plane};
use kgeom::vec::Vec3;

/// Implicit primitives: signed "distance-like" functions, negative inside.
/// Each is exact in sign and a lower bound on distance in magnitude.
#[derive(Clone, Copy)]
enum Prim {
    Box([f64; 3], [f64; 3]),
    /// Base center, unit axis, radius, height.
    Cyl([f64; 3], [f64; 3], f64, f64),
    /// Center, radius.
    Sphere([f64; 3], f64),
    /// Base center, unit axis, base radius, top radius, height.
    Cone([f64; 3], [f64; 3], f64, f64, f64),
    /// Center, unit axis, major radius, minor radius.
    Torus([f64; 3], [f64; 3], f64, f64),
}

fn axis_frame(o: [f64; 3], a: Vec3) -> Frame {
    let hint = if a.z.abs() < 0.9 {
        v3(0.0, 0.0, 1.0)
    } else {
        v3(1.0, 0.0, 0.0)
    };
    frame(Vec3::from_array(o), a, hint)
}

impl Prim {
    fn sd(&self, p: Vec3) -> f64 {
        match *self {
            Prim::Box(lo, hi) => {
                let q = p.to_array();
                (0..3)
                    .map(|k| (lo[k] - q[k]).max(q[k] - hi[k]))
                    .fold(f64::NEG_INFINITY, f64::max)
            }
            Prim::Cyl(o, a, r, h) => {
                let a = Vec3::from_array(a);
                let w = p - Vec3::from_array(o);
                let t = w.dot(a);
                let rho = (w - a * t).norm();
                (rho - r).max(-t).max(t - h)
            }
            Prim::Sphere(c, r) => (p - Vec3::from_array(c)).norm() - r,
            Prim::Cone(o, a, rb, rt, h) => {
                let a = Vec3::from_array(a);
                let w = p - Vec3::from_array(o);
                let t = w.dot(a);
                let rho = (w - a * t).norm();
                // Distance to the lateral cone: (ρ − ρ(t))·cos α.
                let k = (rt - rb) / h;
                let ca = 1.0 / (1.0 + k * k).sqrt();
                ((rho - (rb + k * t)) * ca).max(-t).max(t - h)
            }
            Prim::Torus(c, a, big, small) => {
                let a = Vec3::from_array(a);
                let w = p - Vec3::from_array(c);
                let t = w.dot(a);
                let rho = (w - a * t).norm();
                ((rho - big).powi(2) + t * t).sqrt() - small
            }
        }
    }
    fn brep(&self) -> Brep {
        match *self {
            Prim::Box(lo, hi) => bx(lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]),
            Prim::Cyl(o, a, r, h) => {
                let a = Vec3::from_array(a);
                let hint = if a.z.abs() < 0.9 {
                    v3(0.0, 0.0, 1.0)
                } else {
                    v3(1.0, 0.0, 0.0)
                };
                cyl_in(&frame(Vec3::from_array(o), a, hint), r, h)
            }
            Prim::Sphere(c, r) => crate::build::sphere(&world_at(Vec3::from_array(c)), r).unwrap(),
            Prim::Cone(o, a, rb, rt, h) => {
                crate::build::cone(&axis_frame(o, Vec3::from_array(a)), rb, rt, h).unwrap()
            }
            Prim::Torus(c, a, big, small) => {
                crate::build::torus(&axis_frame(c, Vec3::from_array(a)), big, small).unwrap()
            }
        }
    }
}

enum Csg {
    P(Prim),
    Op(BoolOp, Box<Csg>, Box<Csg>),
}

impl Csg {
    fn eval(&self) -> Result<Brep, BooleanError> {
        match self {
            Csg::P(p) => Ok(p.brep()),
            Csg::Op(op, a, b) => boolean(&a.eval()?, &b.eval()?, *op),
        }
    }
    /// Membership, or `None` within `band` of any primitive boundary.
    fn inside(&self, p: Vec3, band: f64) -> Option<bool> {
        match self {
            Csg::P(q) => {
                let d = q.sd(p);
                (d.abs() > band).then_some(d < 0.0)
            }
            Csg::Op(op, a, b) => Some(op.apply(a.inside(p, band)?, b.inside(p, band)?)),
        }
    }
}

fn op(o: BoolOp, a: Csg, b: Csg) -> Csg {
    Csg::Op(o, Box::new(a), Box::new(b))
}
fn bxp(lo: [f64; 3], hi: [f64; 3]) -> Csg {
    Csg::P(Prim::Box(lo, hi))
}
fn cyp(o: [f64; 3], a: [f64; 3], r: f64, h: f64) -> Csg {
    Csg::P(Prim::Cyl(o, a, r, h))
}

fn unit(a: [f64; 3]) -> [f64; 3] {
    Vec3::from_array(a).normalized().unwrap().to_array()
}
fn sph(c: [f64; 3], r: f64) -> Csg {
    Csg::P(Prim::Sphere(c, r))
}
fn conep(o: [f64; 3], a: [f64; 3], rb: f64, rt: f64, h: f64) -> Csg {
    Csg::P(Prim::Cone(o, unit(a), rb, rt, h))
}
fn torp(c: [f64; 3], a: [f64; 3], big: f64, small: f64) -> Csg {
    Csg::P(Prim::Torus(c, unit(a), big, small))
}

fn csg_programs() -> Vec<(&'static str, Csg)> {
    let plate = || bxp([0.0, 0.0, 0.0], [10.0, 8.0, 2.0]);
    let z = [0.0, 0.0, 1.0];
    let x = [1.0, 0.0, 0.0];
    vec![
        (
            "boss_hole_wall",
            op(
                Subtract,
                op(Unite, plate(), cyp([5.0, 4.0, 2.0], z, 1.5, 3.0)),
                cyp([6.5, 4.0, -1.0], z, 0.5, 7.0),
            ),
        ),
        (
            "groove_and_pocket",
            op(
                Subtract,
                op(Subtract, plate(), cyp([-1.0, 4.0, 2.0], x, 0.5, 12.0)),
                bxp([2.0, 1.0, 1.0], [5.0, 6.0, 3.0]),
            ),
        ),
        (
            "tube_flange",
            op(
                Unite,
                op(
                    Subtract,
                    cyp([0.0, 0.0, 0.0], z, 2.0, 4.0),
                    cyp([0.0, 0.0, -1.0], z, 1.0, 6.0),
                ),
                op(
                    Subtract,
                    cyp([0.0, 0.0, 1.0], z, 3.0, 1.0),
                    cyp([0.0, 0.0, 0.0], z, 1.0, 4.0),
                ),
            ),
        ),
        (
            "transverse_and_notch",
            op(
                Intersect,
                op(Subtract, plate(), cyp([-1.0, 4.0, 1.0], x, 0.5, 12.0)),
                op(
                    Subtract,
                    bxp([1.0, 1.0, -1.0], [9.0, 7.0, 3.0]),
                    cyp([9.0, 7.0, -2.0], z, 1.0, 6.0),
                ),
            ),
        ),
        (
            "dimple_boss_bore",
            op(
                Subtract,
                op(
                    Unite,
                    op(Subtract, plate(), sph([3.0, 4.0, 2.0], 1.2)),
                    conep([7.0, 4.0, 2.0], z, 1.5, 0.7, 2.0),
                ),
                cyp([7.0, 4.0, -1.0], z, 0.4, 6.0),
            ),
        ),
        (
            "oblique_bore_and_lens",
            op(
                Unite,
                op(
                    Subtract,
                    plate(),
                    cyp([4.0, 3.0, -1.0], unit([0.3, 0.1, 1.0]), 1.0, 5.0),
                ),
                op(
                    Intersect,
                    sph([8.0, 4.0, 2.5], 1.4),
                    sph([8.8, 4.3, 2.7], 1.2),
                ),
            ),
        ),
        (
            "torus_groove_cone_hole",
            op(
                Subtract,
                plate(),
                op(
                    Unite,
                    torp([5.0, 4.0, 1.0], [0.0, 0.0, 1.0], 2.5, 0.6),
                    conep([5.0, 4.0, -1.0], [0.0, 0.0, 1.0], 1.0, 0.4, 4.0),
                ),
            ),
        ),
        (
            "nested_cavity_lumps",
            op(
                Unite,
                op(
                    Subtract,
                    bxp([0.0, 0.0, 0.0], [4.0, 4.0, 4.0]),
                    bxp([1.0, 1.0, 1.0], [3.0, 3.0, 3.0]),
                ),
                cyp([2.0, 2.0, 1.5], z, 0.5, 1.0),
            ),
        ),
    ]
}

#[test]
fn csg_membership_oracle() {
    let mut rng = Lcg(0x5eed_1234);
    for (name, prog) in csg_programs() {
        let r = prog.eval().unwrap_or_else(|e| panic!("{name}: {e}"));
        let mut tested = 0;
        for _ in 0..160 {
            let p = v3(
                -1.5 + 13.0 * rng.next(),
                -3.5 + 12.0 * rng.next(),
                -1.5 + 7.0 * rng.next(),
            );
            let Some(want) = prog.inside(p, 1e-3) else {
                continue;
            };
            let got = point_in_brep(&r, p).unwrap_or_else(|e| panic!("{name} at {p:?}: {e}"));
            assert_eq!(got, want, "{name}: membership at {p:?}");
            tested += 1;
        }
        assert!(tested > 100, "{name}: only {tested} samples");
    }
}

#[test]
fn composition_chain_of_twelve_operations() {
    let mut part = plate();
    let mut expect = 160.0;
    let steps: Vec<(Brep, BoolOp, f64)> = vec![
        (cyl(2.5, 4.0, 2.0, 1.0, 2.0), Unite, 2.0 * PI),
        (bx(6.0, 2.0, 2.0, 9.0, 6.0, 3.0), Unite, 12.0),
        (cyl(2.5, 4.0, 3.0, 0.4, 2.0), Subtract, PI * 0.16 * 1.0),
        (bx(7.0, 3.0, 2.5, 8.0, 5.0, 4.0), Subtract, 2.0 * 0.5),
        (cyl(0.5, 0.5, -1.0, 0.25, 5.0), Subtract, PI * 0.0625 * 2.0),
        (cyl(9.5, 0.5, -1.0, 0.25, 5.0), Subtract, PI * 0.0625 * 2.0),
        (cyl(0.5, 7.5, -1.0, 0.25, 5.0), Subtract, PI * 0.0625 * 2.0),
        (cyl(9.5, 7.5, -1.0, 0.25, 5.0), Subtract, PI * 0.0625 * 2.0),
        (bx(4.0, -1.0, 1.5, 5.0, 9.0, 3.0), Subtract, 0.5 * 8.0),
        (cyl(2.5, 4.0, -1.0, 0.2, 2.5), Subtract, PI * 0.04 * 1.5),
        (
            bx(-1.0, 3.75, -1.0, 1.0, 4.25, 3.0),
            Subtract,
            1.0 * 0.5 * 2.0,
        ),
        (cyl(7.5, 6.5, 0.0, 0.5, 2.0), Subtract, PI * 0.25 * 2.0),
    ];
    for (k, (tool, o, dv)) in steps.into_iter().enumerate() {
        part = boolean(&part, &tool, o).unwrap_or_else(|e| panic!("step {k}: {e}"));
        expect += if o == Unite { dv } else { -dv };
        let v = vol(&part);
        assert!(
            (v - expect).abs() < 1e-9 * expect,
            "step {k}: {v} vs {expect}"
        );
    }
    assert_eq!(part.solids.len(), 1);
}

/// A rigid transform `p ↦ R p + t`.
#[derive(Clone, Copy)]
struct Xf {
    r: [[f64; 3]; 3],
    t: Vec3,
}

impl Xf {
    fn rot(axis: Vec3, ang: f64, t: Vec3) -> Xf {
        let a = axis.normalized().unwrap();
        let (s, c) = (ang.sin(), ang.cos());
        let k = 1.0 - c;
        let r = [
            [
                c + a.x * a.x * k,
                a.x * a.y * k - a.z * s,
                a.x * a.z * k + a.y * s,
            ],
            [
                a.y * a.x * k + a.z * s,
                c + a.y * a.y * k,
                a.y * a.z * k - a.x * s,
            ],
            [
                a.z * a.x * k - a.y * s,
                a.z * a.y * k + a.x * s,
                c + a.z * a.z * k,
            ],
        ];
        Xf { r, t }
    }
    fn v(&self, v: Vec3) -> Vec3 {
        let q = v.to_array();
        let row = |i: usize| self.r[i][0] * q[0] + self.r[i][1] * q[1] + self.r[i][2] * q[2];
        v3(row(0), row(1), row(2))
    }
    fn p(&self, p: Vec3) -> Vec3 {
        self.v(p) + self.t
    }
    fn frame(&self, f: &Frame) -> Frame {
        Frame::new(self.p(f.origin()), self.v(f.z()), self.v(f.x())).unwrap()
    }
    fn brep(&self, b: &Brep) -> Brep {
        let mut o = b.clone();
        for v in &mut o.vertices {
            v.point = self.p(v.point);
        }
        for s in &mut o.surfaces {
            *s = match s {
                BrepSurface::Plane(p) => BrepSurface::Plane(Plane::new(self.frame(p.frame()))),
                BrepSurface::Cylinder(c) => {
                    BrepSurface::Cylinder(Cylinder::new(self.frame(c.frame()), c.radius()).unwrap())
                }
                BrepSurface::Cone(c) => BrepSurface::Cone(
                    kgeom::surface::Cone::new(self.frame(c.frame()), c.radius(), c.half_angle())
                        .unwrap(),
                ),
                BrepSurface::Sphere(k) => BrepSurface::Sphere(
                    kgeom::surface::Sphere::new(self.frame(k.frame()), k.radius()).unwrap(),
                ),
                BrepSurface::Torus(t) => BrepSurface::Torus(
                    kgeom::surface::Torus::new(
                        self.frame(t.frame()),
                        t.major_radius(),
                        t.minor_radius(),
                    )
                    .unwrap(),
                ),
                BrepSurface::Spline(_) => panic!("no such fixture"),
            };
        }
        for c in &mut o.curves {
            *c = match c {
                BrepCurve::Line(l) => {
                    BrepCurve::Line(Line::new(self.p(l.origin()), self.v(l.dir())).unwrap())
                }
                BrepCurve::Circle(k) => {
                    BrepCurve::Circle(Circle::new(self.frame(k.frame()), k.radius()).unwrap())
                }
                BrepCurve::Ellipse(e) => BrepCurve::Ellipse(
                    kgeom::curve::Ellipse::new(
                        self.frame(e.frame()),
                        e.major_radius(),
                        e.minor_radius(),
                    )
                    .unwrap(),
                ),
                BrepCurve::Intersection(_) => panic!("no such fixture"),
                BrepCurve::Spline(_) => panic!("no such fixture"),
            };
        }
        o
    }
}

#[test]
fn general_frames_preserve_topology_and_volume() {
    let xfs = [
        Xf::rot(v3(0.0, 0.0, 1.0), 0.0, v3(3.25, -1.5, 0.75)),
        Xf::rot(v3(0.0, 0.0, 1.0), PI / 6.0, v3(0.0, 0.0, 0.0)),
        Xf::rot(v3(1.0, 2.0, 3.0), 0.7, v3(3.3, -1.7, 2.9)),
        Xf::rot(v3(-0.3, 0.9, 0.2), 2.1, v3(-12.0, 7.0, 4.0)),
    ];
    let mut done = 0;
    for row in rows() {
        let Expect::Ok(v, faces, genus, solids) = row.expect else {
            continue;
        };
        let (a, b) = ((row.a)(), (row.b)());
        for x in &xfs {
            let r = boolean(&x.brep(&a), &x.brep(&b), row.op)
                .unwrap_or_else(|e| panic!("{}: {e}", row.name));
            if let Err(e) = check(row.name, &r, v, faces, genus, solids) {
                panic!("{e}");
            }
        }
        done += 1;
    }
    assert!(done >= 30);
}

#[test]
fn results_are_bit_identical_across_runs() {
    for row in rows().into_iter().take(16) {
        let (a, b) = ((row.a)(), (row.b)());
        let r1 = boolean(&a, &b, row.op);
        let r2 = boolean(&a, &b, row.op);
        assert_eq!(r1, r2, "{}", row.name);
    }
}

#[test]
fn near_degenerate_offsets() {
    let base = |dz: f64, op: BoolOp| boolean(&plate(), &bx(2.0, 2.0, 2.0 + dz, 5.0, 5.0, 4.0), op);
    // 1e-12: coincident (flush), exactly like the designed configuration.
    let r = base(1e-12, Unite).unwrap();
    assert_eq!((r.faces.len(), r.solids.len()), (11, 1));
    assert!((vol(&r) - 178.0).abs() < 1e-9);
    // 1e-6: distinct, a floating block over a gap.
    let r = base(1e-6, Unite).unwrap();
    assert_eq!((r.faces.len(), r.solids.len()), (12, 2));
    assert!((vol(&r) - (160.0 + 9.0 * (2.0 - 1e-6))).abs() < 1e-9);
    // 3e-8: inside the guard band, refused as ambiguous.
    for o in [Unite, Subtract, Intersect] {
        let e = base(3e-8, o).unwrap_err();
        assert_eq!(category(&e), "ambiguous", "{e}");
    }
    // Lateral: a hole tangent-offset from the plate side face.
    let side = |dx: f64| {
        boolean(
            &plate(),
            &bx(9.0 + dx, 2.0, -1.0, 10.0 + dx, 4.0, 3.0),
            Subtract,
        )
    };
    assert_eq!(side(1e-12).unwrap().faces.len(), 10);
    assert_eq!(category(&side(3e-8).unwrap_err()), "ambiguous");
    let r = side(1e-6).unwrap();
    assert!((vol(&r) - (160.0 - 4.0 * (1.0 - 1e-6))).abs() < 1e-9);
    // Cylinder radius matching a hole: 1e-12 coaxial coincidence.
    let hole = boolean(&plate(), &cyl(5.0, 4.0, -1.0, 1.0, 4.0), Subtract).unwrap();
    let plug = boolean(&hole, &cyl(5.0, 4.0, 0.0, 1.0 + 1e-12, 2.0), Unite).unwrap();
    assert!((vol(&plug) - 160.0).abs() < 1e-9);
    assert_eq!(plug.faces.len(), 6);
    let e = boolean(&hole, &cyl(5.0, 4.0, 0.0, 1.0 + 3e-8, 2.0), Unite).unwrap_err();
    assert_eq!(category(&e), "ambiguous");
}

fn corruptions(b: &Brep) -> Vec<(&'static str, Brep)> {
    let mut out = Vec::new();
    let mut m = |name: &'static str, f: &dyn Fn(&mut Brep)| {
        let mut c = b.clone();
        f(&mut c);
        out.push((name, c));
    };
    m("edge curve out of range", &|c| c.edges[0].curve.0 = 999);
    m("use edge out of range", &|c| {
        c.faces[0].loops[0].uses[0].edge.0 = 999
    });
    m("face surface out of range", &|c| c.faces[1].surface.0 = 999);
    m("open loop", &|c| {
        c.faces[0].loops[0].uses.pop();
    });
    m("empty loop", &|c| c.faces[2].loops[0].uses.clear());
    m("no loops", &|c| c.faces[2].loops.clear());
    m("nan vertex", &|c| c.vertices[0].point.x = f64::NAN);
    m("vertex off carrier", &|c| c.vertices[3].point.z += 0.5);
    m("shell face out of range", &|c| {
        c.solids[0].outer.faces.push(crate::brep::FaceIx(999))
    });
    m("face in no shell", &|c| {
        c.solids[0].outer.faces.pop();
    });
    m("flipped use", &|c| {
        let u = &mut c.faces[0].loops[0].uses[0];
        u.sense = u.sense.flipped();
    });
    m("reversed range", &|c| {
        if let EdgeSpan::Bounded { range, .. } = &mut c.edges[0].span {
            *range = (range.1, range.0);
        }
    });
    m("vertex index out of range", &|c| {
        if let EdgeSpan::Bounded { vertices, .. } = &mut c.edges[0].span {
            vertices[1].0 = 999;
        }
    });
    m("inverted solid", &|c| {
        for f in &mut c.faces {
            f.sense = f.sense.flipped();
            for l in &mut f.loops {
                l.uses.reverse();
                for u in &mut l.uses {
                    u.sense = u.sense.flipped();
                }
            }
        }
    });
    out
}

#[test]
fn corrupted_operands_are_typed_errors() {
    let good = plate();
    for base in [
        plate(),
        boolean(&plate(), &cyl(5.0, 4.0, -1.0, 1.0, 4.0), Subtract).unwrap(),
    ] {
        for (name, bad) in corruptions(&base) {
            for (a, b) in [(&bad, &good), (&good, &bad)] {
                match boolean(a, b, Unite) {
                    Err(BooleanError::InvalidOperand { .. }) => {}
                    other => panic!("{name}: expected InvalidOperand, got {other:?}"),
                }
            }
        }
    }
    // Random structural mutations never panic.
    let mut rng = Lcg(42);
    let base = boolean(&plate(), &cyl(5.0, 4.0, 1.0, 1.5, 3.0), Unite).unwrap();
    for _ in 0..300 {
        let mut c = base.clone();
        let k = (rng.next() * 6.0) as usize;
        let pick = |n: usize, r: f64| ((r * n as f64) as usize).min(n.saturating_sub(1));
        match k {
            0 => {
                let i = pick(c.vertices.len(), rng.next());
                c.vertices[i].point.y += (rng.next() - 0.5) * 1e-3;
            }
            1 => {
                let i = pick(c.edges.len(), rng.next());
                c.edges[i].curve.0 = pick(c.curves.len() + 2, rng.next());
            }
            2 => {
                let f = pick(c.faces.len(), rng.next());
                c.faces[f].surface.0 = pick(c.surfaces.len() + 1, rng.next());
            }
            3 => {
                let f = pick(c.faces.len(), rng.next());
                let l = pick(c.faces[f].loops.len(), rng.next());
                let n = c.faces[f].loops[l].uses.len();
                let u = pick(n, rng.next());
                c.faces[f].loops[l].uses[u].edge.0 = pick(c.edges.len() + 3, rng.next());
            }
            4 => {
                let i = pick(c.vertices.len(), rng.next());
                c.vertices[i].point.z = if rng.next() < 0.5 {
                    f64::INFINITY
                } else {
                    f64::NAN
                };
            }
            _ => {
                let f = pick(c.faces.len(), rng.next());
                c.faces[f].sense = c.faces[f].sense.flipped();
            }
        }
        let _ = boolean(&c, &plate(), Subtract);
        let _ = boolean(&plate(), &c, Intersect);
    }
}

fn random_prim(rng: &mut Lcg) -> Prim {
    let g = |rng: &mut Lcg, n: f64| (rng.next() * n).floor() * 0.5;
    if rng.next() < 0.5 {
        let lo = [g(rng, 8.0), g(rng, 8.0), g(rng, 8.0)];
        let hi = [
            lo[0] + 0.5 + g(rng, 6.0),
            lo[1] + 0.5 + g(rng, 6.0),
            lo[2] + 0.5 + g(rng, 6.0),
        ];
        Prim::Box(lo, hi)
    } else {
        let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let a = axes[((rng.next() * 3.0) as usize).min(2)];
        let o = [g(rng, 8.0), g(rng, 8.0), g(rng, 8.0)];
        Prim::Cyl(o, a, 0.5 + g(rng, 3.0), 0.5 + g(rng, 6.0))
    }
}

/// Random grid-snapped primitive pairs (many flush, coaxial and identical
/// configurations): every completed result must match the CSG membership
/// oracle and the inclusion–exclusion volume identity.
#[test]
fn random_grid_pairs_match_membership_oracle() {
    let mut rng = Lcg(0xC0FF_EE11);
    let (mut done, mut refused) = (0, 0);
    for case in 0..60 {
        let (pa, pb) = (random_prim(&mut rng), random_prim(&mut rng));
        let (a, b) = (pa.brep(), pb.brep());
        let mut vols = [f64::NAN; 3];
        for (k, o) in [Unite, Subtract, Intersect].into_iter().enumerate() {
            let r = match boolean(&a, &b, o) {
                Ok(r) => r,
                Err(e) => {
                    assert!(
                        matches!(
                            category(&e),
                            "tangent"
                                | "non-manifold"
                                | "ambiguous"
                                | "sliver"
                                | "non-representable"
                        ),
                        "case {case} {o:?}: unexpected refusal {e}"
                    );
                    refused += 1;
                    continue;
                }
            };
            crate::boolean::validate::validate(&r).unwrap_or_else(|e| panic!("case {case}: {e:?}"));
            vols[k] = vol(&r);
            let prog = op(o, Csg::P(pa), Csg::P(pb));
            let mut points = Vec::new();
            for _ in 0..40 {
                let p = v3(
                    -1.0 + 9.0 * rng.next(),
                    -1.0 + 9.0 * rng.next(),
                    -1.0 + 9.0 * rng.next(),
                );
                points.extend(prog.inside(p, 1e-3).map(|want| (p, want)));
            }
            let at: Vec<Vec3> = points.iter().map(|q| q.0).collect();
            let found =
                points_in_brep(&r, &at).unwrap_or_else(|e| panic!("case {case} {o:?}: {e}"));
            for (got, (p, want)) in found.into_iter().zip(points) {
                assert_eq!(got, Ok(want), "case {case} {o:?}: membership at {p:?}");
            }
            done += 1;
        }
        let (va, vb) = (vol(&a), vol(&b));
        if vols.iter().all(|v| v.is_finite()) {
            let tol = 1e-9 * (va + vb);
            assert!(
                (vols[0] - (va + vb - vols[2])).abs() < tol,
                "case {case}: union identity"
            );
            assert!(
                (vols[1] - (va - vols[2])).abs() < tol,
                "case {case}: difference identity"
            );
        }
    }
    eprintln!("random pairs: {done} completed, {refused} refused");
    assert!(done >= 150, "only {done} completed");
}
