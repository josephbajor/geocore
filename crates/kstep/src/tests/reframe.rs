//! The same solids described differently.
//!
//! The neutral form leaves a producer free to choose the frame of every
//! carrier, where a parameter starts, which way an edge runs, and the order
//! of faces and loops. [`reframe`] rewrites a form with other choices,
//! deterministically from a seed, without moving a point; the writer must
//! accept every such description ([`super::export`] sends one of each
//! corpus solid through the whole differential).

use kcore::math::sincos;
use kgeom::curve::{Circle, Ellipse, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::{Point3, Vec3};
use kmodel::brep::{Brep, BrepCurve, BrepSurface, EdgeSpan, FaceIx};

const TAU: f64 = core::f64::consts::TAU;

/// SplitMix64.
struct Choice(u64);

impl Choice {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn below(&mut self, n: usize) -> usize {
        usize::try_from(self.next() % n as u64).expect("small")
    }

    fn flip(&mut self) -> bool {
        self.next() & 1 == 1
    }

    /// In `[0, 1)`.
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1_u64 << 53) as f64
    }

    /// A quarter turn as often as any other angle: quarters put parameter
    /// origins exactly on seams, equators and existing vertices.
    fn angle(&mut self) -> f64 {
        if self.flip() {
            0.25 * TAU * self.below(4) as f64
        } else {
            TAU * self.unit()
        }
    }
}

fn frame(origin: Point3, z: Vec3, x: Vec3) -> Frame {
    Frame::new(origin, z, x).expect("frame")
}

/// `f` turned by `angle` about its own `z`, exactly for quarter turns.
fn turned(f: &Frame, angle: f64) -> Frame {
    let quarter = angle / (0.25 * TAU);
    let x = if quarter == quarter.round() {
        [f.x(), f.y(), -f.x(), -f.y()][quarter as usize % 4]
    } else {
        let (s, c) = sincos(angle);
        f.x() * c + f.y() * s
    };
    frame(f.origin(), f.z(), x)
}

fn flipped(f: &Frame) -> Frame {
    frame(f.origin(), -f.z(), f.x())
}

fn wrap(range: (f64, f64), period: f64) -> (f64, f64) {
    let shift = period * (range.0 / period).floor();
    (range.0 - shift, range.1 - shift)
}

fn surface(s: &BrepSurface, pick: &mut Choice, size: f64) -> (BrepSurface, bool) {
    let flip = pick.flip();
    let turn = pick.angle();
    let place = |f: &Frame| turned(&if flip { flipped(f) } else { *f }, turn);
    let slide = size * (2.0 * pick.unit() - 1.0);
    let along = |f: Frame| f.with_origin(f.point_at(0.0, 0.0, slide));
    match s {
        BrepSurface::Plane(p) => {
            let f = place(p.frame());
            let f = f.with_origin(f.point_at(slide, -0.5 * slide, 0.0));
            // Turning a plane over reverses its natural normal.
            (BrepSurface::Plane(Plane::new(f)), flip)
        }
        BrepSurface::Cylinder(c) => {
            let f = along(place(c.frame()));
            let c = Cylinder::new(f, c.radius()).expect("cylinder");
            (BrepSurface::Cylinder(c), false)
        }
        BrepSurface::Cone(c) => {
            // The other nappe's chart, when flipped: mirrored in the apex.
            let f = if flip {
                let o = c.frame().origin();
                let apex = c.apex();
                frame(apex + (apex - o), -c.frame().z(), c.frame().x())
            } else {
                *c.frame()
            };
            let c = Cone::new(turned(&f, turn), c.radius(), c.half_angle()).expect("cone");
            (BrepSurface::Cone(c), false)
        }
        BrepSurface::Sphere(s) => {
            // Any axis at all, in half the cases another frame axis.
            let f = s.frame();
            let z = if flip {
                [f.x(), -f.y(), -f.z(), f.x() + f.y()][pick.below(4)]
            } else {
                let (sn, cs) = sincos(TAU * pick.unit());
                f.x() * cs + f.y() * sn + f.z() * (2.0 * pick.unit() - 1.0)
            };
            let f = Frame::from_z(f.origin(), z).expect("axis");
            let s = Sphere::new(turned(&f, turn), s.radius()).expect("sphere");
            (BrepSurface::Sphere(s), false)
        }
        BrepSurface::Torus(t) => {
            let t = Torus::new(place(t.frame()), t.major_radius(), t.minor_radius());
            (BrepSurface::Torus(t.expect("torus")), false)
        }
        _ => panic!("carrier"),
    }
}

/// A curve described differently, as `(curve, shift, reverse)`: the point at
/// old parameter `t` is at `±t + shift`.
fn curve(c: &BrepCurve, pick: &mut Choice, size: f64) -> (BrepCurve, f64, bool) {
    let reverse = pick.flip();
    match c {
        BrepCurve::Line(l) => {
            let slide = size * (2.0 * pick.unit() - 1.0);
            let origin = l.origin() + l.dir() * slide;
            let dir = if reverse { -l.dir() } else { l.dir() };
            let line = Line::new(origin, dir).expect("line");
            (
                BrepCurve::Line(line),
                if reverse { slide } else { -slide },
                reverse,
            )
        }
        BrepCurve::Circle(k) => {
            let turn = pick.angle();
            let f = if reverse {
                flipped(k.frame())
            } else {
                *k.frame()
            };
            let k = Circle::new(turned(&f, turn), k.radius()).expect("circle");
            (BrepCurve::Circle(k), -turn, reverse)
        }
        BrepCurve::Ellipse(e) => {
            // The major axis stays along `x`: half turns only.
            let turn = 0.5 * TAU * pick.below(2) as f64;
            let f = if reverse {
                flipped(e.frame())
            } else {
                *e.frame()
            };
            let e = Ellipse::new(turned(&f, turn), e.major_radius(), e.minor_radius());
            (BrepCurve::Ellipse(e.expect("ellipse")), -turn, reverse)
        }
        BrepCurve::Intersection(c) => {
            let turn = pick.angle();
            let c = if reverse { c.reversed() } else { *c };
            (BrepCurve::Intersection(c.shifted(turn)), -turn, reverse)
        }
        _ => panic!("carrier"),
    }
}

/// `brep` with every carrier re-framed, edges re-directed, and faces, loops
/// and loop starts re-ordered.
pub fn reframe(brep: &Brep, size: f64, seed: u64) -> Brep {
    let mut pick = Choice(seed);
    let mut out = brep.clone();
    let mut turned_over = Vec::new();
    for s in &mut out.surfaces {
        let (new, over) = surface(s, &mut pick, size);
        *s = new;
        turned_over.push(over);
    }
    let mut maps = Vec::new();
    for c in &mut out.curves {
        let (new, shift, reverse) = curve(c, &mut pick, size);
        *c = new;
        maps.push((shift, reverse));
    }
    for e in &mut out.edges {
        let (shift, reverse) = maps[e.curve.0];
        if let EdgeSpan::Bounded { range, vertices } = &mut e.span {
            if reverse {
                *range = (shift - range.1, shift - range.0);
                vertices.swap(0, 1);
            } else {
                *range = (range.0 + shift, range.1 + shift);
            }
            if let Some(period) = out.curves[e.curve.0].period() {
                *range = wrap(*range, period);
            }
        }
    }
    for f in &mut out.faces {
        if turned_over[f.surface.0] {
            f.sense = f.sense.flipped();
        }
        for l in &mut f.loops {
            for u in &mut l.uses {
                if maps[brep.edges[u.edge.0].curve.0].1 {
                    u.sense = u.sense.flipped();
                }
            }
            let start = pick.below(l.uses.len());
            l.uses.rotate_left(start);
        }
        if !f.loops.is_empty() {
            let start = pick.below(f.loops.len());
            f.loops.rotate_left(start);
        }
    }
    // Permute the face table (Fisher-Yates) and re-point the shells.
    let mut order: Vec<usize> = (0..out.faces.len()).collect();
    for i in (1..order.len()).rev() {
        order.swap(i, pick.below(i + 1));
    }
    let mut place = vec![0; order.len()];
    for (new, &old) in order.iter().enumerate() {
        place[old] = new;
    }
    out.faces = order.iter().map(|&old| out.faces[old].clone()).collect();
    for s in &mut out.solids {
        for shell in core::iter::once(&mut s.outer).chain(&mut s.cavities) {
            for f in &mut shell.faces {
                *f = FaceIx(place[f.0]);
            }
        }
    }
    out
}

/// Turn over every ring centred near `at`, starting it along `x`; returns
/// how many.
fn turn_over(b: &mut Brep, at: Point3, x: Vec3) -> usize {
    let mut count = 0;
    for i in 0..b.edges.len() {
        let c = b.edges[i].curve.0;
        let (BrepCurve::Circle(k), EdgeSpan::Ring) = (b.curves[c], b.edges[i].span) else {
            continue;
        };
        if (k.frame().origin() - at).norm() > 0.2 {
            continue;
        }
        count += 1;
        let turned = frame(k.frame().origin(), -k.frame().z(), x);
        b.curves[c] = BrepCurve::Circle(Circle::new(turned, k.radius()).expect("circle"));
        for u in b
            .faces
            .iter_mut()
            .flat_map(|f| &mut f.loops)
            .flat_map(|l| &mut l.uses)
        {
            if u.edge.0 == i {
                u.sense = u.sense.flipped();
            }
        }
    }
    count
}

/// The junction rings of a swept tube, turned over so that their parameter
/// origin lies on the bend's outer equator, whichever face is planned first
/// (once refused: a crossing at a loop's own start was lost to rounding).
#[test]
fn junction_rings_may_start_on_the_outer_equator() {
    let (cases, _) = super::corpus::corpus(Some("sweep"));
    let case = cases.iter().find(|c| c.name == "sweep_tube_elbow.w1");
    let elbow = &case.expect("case").brep;
    let volume = kmodel::measure::volume(elbow).expect("volume");
    for junction in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 1.0, 2.0)] {
        let mut b = elbow.clone();
        // Away from the bend's axis `y = 1, z = 1`.
        let out = (junction - Vec3::new(0.0, 1.0, 1.0))
            .normalized()
            .expect("unit");
        let rings = turn_over(&mut b, junction, out);
        assert_eq!(rings, 2);
        for reversed_faces in [false, true] {
            if reversed_faces {
                let n = b.faces.len();
                b.faces.reverse();
                for f in &mut b.solids[0].outer.faces {
                    *f = FaceIx(n - 1 - f.0);
                }
            }
            let text = crate::write_step(&b, &crate::WriteOptions::default()).expect("write");
            let read = crate::read_step(&text, &crate::ReadOptions::default()).expect("read");
            let back = kmodel::measure::volume(&read.solids[0].brep).expect("volume");
            assert!((back - volume).abs() <= 1e-12 * volume);
        }
    }
}
