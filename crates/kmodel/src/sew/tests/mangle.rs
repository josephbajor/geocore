//! Faces taken from a solid and damaged as other systems and files do.

use kgeom::curve::{Circle, Ellipse, Line};

use super::*;
use crate::brep::BrepCurve;

pub(super) struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Rng {
        Rng(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1)
    }

    pub fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }

    pub fn below(&mut self, n: usize) -> usize {
        (self.next() >> 20) as usize % n
    }

    /// Uniform in `[0, 1)`.
    pub fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }

    fn chance(&mut self, one_in: usize) -> bool {
        self.below(one_in) == 0
    }
}

pub(super) struct Damage {
    /// Largest displacement of an end point.
    pub shake: f64,
    /// One edge in this many is cut (never at 0).
    pub cut: usize,
}

impl Damage {
    /// Every kind of damage, with points of one vertex within `tolerance`.
    pub fn within(tolerance: f64) -> Damage {
        Damage {
            shake: 0.49 * tolerance,
            cut: 4,
        }
    }
}

pub(super) struct Damaged {
    pub faces: Vec<SewFace>,
    /// What their spline handles refer to.
    pub splines: SplineTable,
    /// Faces shown from inside, ascending.
    pub flipped: Vec<usize>,
}

/// Faces in random order and from random sides, loops started anywhere,
/// edges run backwards or cut, rings started anywhere, end points shaken.
pub(super) fn mangle(brep: &Brep, rng: &mut Rng, damage: &Damage) -> Damaged {
    let mut faces = explode(brep).unwrap();
    let mut splines = brep.splines.clone();
    for i in (1..faces.len()).rev() {
        faces.swap(i, rng.below(i + 1));
    }
    let mut flipped = Vec::new();
    for (i, face) in faces.iter_mut().enumerate() {
        for l in &mut face.loops {
            let mut uses = Vec::new();
            for u in l.drain(..) {
                cut(u, &splines, rng, damage, &mut uses);
            }
            for u in &mut uses {
                if rng.chance(2) {
                    backwards(u, &mut splines);
                }
                if let SewEdge::Arc { ends, .. } = &mut u.edge {
                    for p in ends {
                        *p += shake(rng, damage.shake);
                    }
                }
            }
            let start = rng.below(uses.len());
            uses.rotate_left(start);
            *l = uses;
        }
        if rng.chance(3) {
            turn(face);
            flipped.push(i);
        }
    }
    Damaged {
        faces,
        splines,
        flipped,
    }
}

fn shake(rng: &mut Rng, size: f64) -> Vec3 {
    let mut c = || 2.0 * rng.unit() - 1.0;
    let v = v3(c(), c(), c());
    v * (size / v.norm().max(1.0))
}

pub(super) fn turn(face: &mut SewFace) {
    face.sense = face.sense.flipped();
    for l in &mut face.loops {
        l.reverse();
        for u in l {
            u.sense = u.sense.flipped();
        }
    }
}

/// The same edge described in the other direction.
pub(super) fn backwards(u: &mut SewUse, splines: &mut SplineTable) {
    let mut turned = |c: &BrepCurve| match c {
        BrepCurve::Line(l) => BrepCurve::Line(Line::new(l.origin(), -l.dir()).unwrap()),
        BrepCurve::Circle(k) => {
            BrepCurve::Circle(Circle::new(over(k.frame()), k.radius()).unwrap())
        }
        BrepCurve::Ellipse(e) => BrepCurve::Ellipse(
            Ellipse::new(over(e.frame()), e.major_radius(), e.minor_radius()).unwrap(),
        ),
        BrepCurve::Intersection(k) => BrepCurve::Intersection(k.reversed()),
        BrepCurve::Spline(handle) => {
            let spline = splines.curve(*handle).unwrap().reversed().unwrap();
            splines.add_curve(spline)
        }
    };
    match &mut u.edge {
        SewEdge::Arc { curve, range, ends } => {
            **curve = turned(curve);
            *range = (-range.1, -range.0);
            ends.reverse();
        }
        SewEdge::Ring { curve } => **curve = turned(curve),
        SewEdge::Approximate { .. } => return,
    }
    u.sense = u.sense.flipped();
}

fn over(f: &Frame) -> Frame {
    Frame::new(f.origin(), -f.z(), f.x()).unwrap()
}

/// Cut some edges in two; give some rings one or two vertices.
fn cut(u: SewUse, splines: &SplineTable, rng: &mut Rng, damage: &Damage, out: &mut Vec<SewUse>) {
    if damage.cut == 0 || !rng.chance(damage.cut) {
        out.push(u);
        return;
    }
    let (curve, range) = match &u.edge {
        SewEdge::Arc { curve, range, .. } => (curve, *range),
        SewEdge::Ring { curve } => {
            let start = curve.period().unwrap() * rng.unit();
            (curve, (start, start + curve.period().unwrap()))
        }
        SewEdge::Approximate { .. } => {
            out.push(u);
            return;
        }
    };
    let whole = matches!(u.edge, SewEdge::Ring { .. }) && rng.chance(2);
    let mid = range.0 + (range.1 - range.0) * (0.2 + 0.6 * rng.unit());
    let part = |range: (f64, f64)| SewUse {
        edge: SewEdge::Arc {
            curve: curve.clone(),
            range,
            ends: [range.0, range.1].map(|t| curve::Curves(splines).eval(curve, t)),
        },
        sense: u.sense,
    };
    if whole {
        out.push(part(range));
        return;
    }
    let halves = [part((range.0, mid)), part((mid, range.1))];
    match u.sense {
        Sense::Forward => out.extend(halves),
        Sense::Reversed => out.extend(halves.into_iter().rev()),
    }
}
