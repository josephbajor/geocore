//! Soundness against an oracle that shares nothing with the check: two
//! cavities of random class, size and pose in a large block, judged by the
//! closed-form containment functions of the primitives. A sampled boundary
//! point of one deep inside the other proves an overlap, so the check must
//! not say `Ok`; a violation's witness must lie in both closed solids.

use core::f64::consts::TAU;

use super::*;
use crate::brep::{BrepShell, BrepSolid};
use crate::build::{cone, sphere, torus};
use kcore::math::sincos;

pub(super) struct Lcg(u64);

impl Lcg {
    pub fn new(seed: u64) -> Lcg {
        Lcg(seed)
    }

    pub fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    /// A size from `1e-6` to `4e-2`, every decade as likely.
    pub fn size(&mut self) -> f64 {
        let decade = self.within(-6.0, -1.7);
        let whole = decade.floor();
        10.0_f64.powi(whole as i32) * (1.0 + 9.0 * (decade - whole))
    }

    pub fn within(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next()
    }

    pub fn unit(&mut self) -> Vec3 {
        let z = self.within(-1.0, 1.0);
        let (s, c) = sincos(self.within(0.0, TAU));
        let r = (1.0 - z * z).sqrt();
        v3(r * c, r * s, z)
    }
}

/// A primitive in a frame, by its sizes.
#[derive(Debug, Clone, Copy)]
enum Shape {
    Block([f64; 3]),
    Cylinder(f64, f64),
    Cone(f64, f64, f64),
    Ball(f64),
    Ring(f64, f64),
}

const CLASSES: [&str; 5] = ["block", "cylinder", "cone", "ball", "ring"];

impl Shape {
    fn draw(class: usize, r: &mut Lcg) -> Shape {
        let mut size = || r.within(0.4, 1.2);
        match class {
            0 => Shape::Block([size() * 2.0, size() * 2.0, size() * 2.0]),
            1 => Shape::Cylinder(size(), size() * 2.0),
            2 => {
                let a = size();
                Shape::Cone(a, a * 0.5 * size(), size() * 2.0)
            }
            3 => Shape::Ball(size()),
            _ => {
                let a = size();
                Shape::Ring(a, a * 0.5 * size())
            }
        }
    }

    fn build(self, f: &Frame) -> Brep {
        match self {
            Shape::Block(e) => block(f, e),
            Shape::Cylinder(r, h) => cylinder(f, r, h),
            Shape::Cone(a, b, h) => cone(f, a, b, h),
            Shape::Ball(r) => sphere(f, r),
            Shape::Ring(a, b) => torus(f, a, b),
        }
        .unwrap()
    }

    /// Positive inside, a lower bound of the depth; negative outside.
    fn depth(self, f: &Frame, p: Vec3) -> f64 {
        let d = p - f.origin();
        let (x, y, z) = (d.dot(f.x()), d.dot(f.y()), d.dot(f.z()));
        let rho = (x * x + y * y).sqrt();
        match self {
            Shape::Block(e) => [x, y, z]
                .iter()
                .zip(e)
                .map(|(c, e)| 0.5 * e - c.abs())
                .fold(f64::INFINITY, f64::min),
            Shape::Cylinder(r, h) => (r - rho).min(z).min(h - z),
            Shape::Cone(a, b, h) => {
                let slope = (b - a) / h;
                ((a + slope * z - rho) / (1.0 + slope * slope).sqrt())
                    .min(z)
                    .min(h - z)
            }
            Shape::Ball(r) => r - d.norm(),
            Shape::Ring(a, b) => b - ((rho - a) * (rho - a) + z * z).sqrt(),
        }
    }

    /// A random point of the boundary.
    fn boundary(self, f: &Frame, r: &mut Lcg) -> Vec3 {
        let (s, c) = sincos(r.within(0.0, TAU));
        let turned = |a: f64, b: f64, h: f64, r: &mut Lcg| {
            let (t, k) = (r.next(), r.next().sqrt());
            match (r.next() * 4.0) as usize {
                0 => (a * k * c, a * k * s, 0.0),
                1 => (b * k * c, b * k * s, h),
                _ => ((a + (b - a) * t) * c, (a + (b - a) * t) * s, h * t),
            }
        };
        let (x, y, z) = match self {
            Shape::Block(e) => {
                let mut p = e.map(|e| r.within(-0.5 * e, 0.5 * e));
                let k = (r.next() * 3.0) as usize;
                p[k] = 0.5 * e[k] * if r.next() < 0.5 { 1.0 } else { -1.0 };
                (p[0], p[1], p[2])
            }
            Shape::Cylinder(a, h) => turned(a, a, h, r),
            Shape::Cone(a, b, h) => turned(a, b, h, r),
            Shape::Ball(a) => {
                let u = r.unit() * a;
                (u.x, u.y, u.z)
            }
            Shape::Ring(a, b) => {
                let (sv, cv) = sincos(r.within(0.0, TAU));
                ((a + b * cv) * c, (a + b * cv) * s, b * sv)
            }
        };
        f.point_at(x, y, z)
    }
}

/// `outer` with each part turned inside out into a cavity.
pub(super) fn hollow(outer: &Brep, parts: &[Brep]) -> Brep {
    let mut out = outer.clone();
    for part in parts {
        let first = out.faces.len();
        out.append(part);
        for face in &mut out.faces[first..] {
            face.sense = face.sense.flipped();
            for l in &mut face.loops {
                l.uses.reverse();
                for u in &mut l.uses {
                    u.sense = u.sense.flipped();
                }
            }
        }
        let shell: BrepSolid = out.solids.pop().unwrap();
        let BrepShell { faces } = shell.outer;
        out.solids[0].cavities.push(BrepShell { faces });
    }
    out
}

#[test]
fn random_cavity_pairs_agree_with_closed_form_containment() {
    let mut r = Lcg(20_261_225);
    let outer = bx([-20.0; 3], [20.0; 3]);
    let mut refused = Vec::new();
    let (mut clear, mut caught) = (0, 0);
    for round in 0..750 {
        let (i, j) = (round % 5, (round / 5) % 5);
        let shapes = [Shape::draw(i, &mut r), Shape::draw(j, &mut r)];
        let frames = [0.0, 1.0].map(|k| {
            let at = r.unit() * (k * r.within(0.0, 3.5));
            let (z, x) = (r.unit(), r.unit());
            Frame::new(at, z, x).unwrap()
        });
        let parts = [0, 1].map(|k| shapes[k].build(&frames[k]));
        let form = hollow(&outer, &parts);
        let overlap = (0..2000).any(|_| {
            let (a, b) = (
                shapes[0].boundary(&frames[0], &mut r),
                shapes[1].boundary(&frames[1], &mut r),
            );
            shapes[1].depth(&frames[1], a) > 1e-6 || shapes[0].depth(&frames[0], b) > 1e-6
        });
        let what = format!("{round}: {shapes:?} {frames:?}");
        match check(&form) {
            Ok(()) => {
                assert!(!overlap, "certified though overlapping: {what}");
                clear += 1;
            }
            Err(EmbedError::Violation(v)) => {
                for k in 0..2 {
                    let depth = shapes[k].depth(&frames[k], v.at);
                    assert!(depth > -1e-8, "{v:?} outside {k} by {depth}: {what}");
                }
                caught += 1;
            }
            Err(EmbedError::Indeterminate(u)) => {
                refused.push((CLASSES[i.min(j)], CLASSES[i.max(j)], overlap, u.what));
            }
            Err(e) => panic!("{e}: {what}"),
        }
    }
    assert!(refused.is_empty(), "{refused:?}");
    assert_eq!((clear, caught), (400, 350));
}
