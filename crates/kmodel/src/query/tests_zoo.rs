//! Solids and random points shared by the ray, nearest-point and distance
//! tests.

use crate::blend::{EdgeBlend, blend_edges};
use crate::boolean::{BoolOp, boolean};
use crate::brep::{Brep, EdgeIx, EdgeSpan};
use crate::build::{block, cone, cylinder, sphere, torus};
use crate::measure::tests::{bevelled_cylinder, half_torus, spherical_cap, sub};
use kgeom::frame::Frame;
use kgeom::vec::Vec3;

/// Deterministic pseudo-random numbers in `[0, 1)`.
pub(super) struct Random(u64);

impl Random {
    pub(super) fn new(seed: u64) -> Random {
        Random(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1)
    }

    pub(super) fn unit(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    /// A point of the box `center ± half`.
    pub(super) fn point(&mut self, center: Vec3, half: f64) -> Vec3 {
        let mut c = || half * (2.0 * self.unit() - 1.0);
        center + Vec3::new(c(), c(), c())
    }

    /// A unit vector.
    pub(super) fn direction(&mut self) -> Vec3 {
        loop {
            let v = self.point(Vec3::new(0.0, 0.0, 0.0), 1.0);
            if v.norm() > 0.1 && v.norm() < 1.0 {
                return v * (1.0 / v.norm());
            }
        }
    }
}

const UP: [f64; 3] = [0.0, 0.0, 1.0];
const EAST: [f64; 3] = [1.0, 0.0, 0.0];

/// Edges of `b` whose midpoint satisfies `pick`.
pub(super) fn edges_where(b: &Brep, pick: impl Fn(Vec3) -> bool) -> Vec<EdgeIx> {
    (0..b.edges.len())
        .filter(|&e| {
            let edge = &b.edges[e];
            let c = crate::geom::Curve::of(&b.curves[edge.curve.0]).unwrap();
            let t = match edge.span {
                EdgeSpan::Ring => 0.0,
                EdgeSpan::Bounded { range, .. } => 0.5 * (range.0 + range.1),
            };
            pick(c.eval(t))
        })
        .map(EdgeIx)
        .collect()
}

/// A 6 × 4 × 1 plate centred on the origin with a boss, a stepped hole, a
/// countersunk hole, a spherical dimple and a slot.
pub(super) fn bracket(base: &Frame) -> Brep {
    let at = |o: [f64; 3]| sub(base, o, UP, EAST);
    let join = |a: &Brep, b: &Brep, op| boolean(a, b, op).unwrap();
    let mut b = block(base, [6.0, 4.0, 1.0]).unwrap();
    b = join(
        &b,
        &cylinder(&at([-1.8, 0.0, 0.0]), 1.0, 2.0).unwrap(),
        BoolOp::Unite,
    );
    for (o, r, h) in [
        ([-1.8, 0.0, -1.0], 0.5, 4.0),
        ([-1.8, 0.0, 1.4], 0.7, 1.0),
        ([1.5, 1.2, -1.0], 0.3, 2.0),
    ] {
        b = join(&b, &cylinder(&at(o), r, h).unwrap(), BoolOp::Subtract);
    }
    // Countersink of the last hole: radius 0.3 at z = 0.2 to 0.7 at 0.6.
    b = join(
        &b,
        &cone(&at([1.5, 1.2, 0.2]), 0.3, 0.7, 0.4).unwrap(),
        BoolOp::Subtract,
    );
    b = join(
        &b,
        &sphere(&at([1.4, -1.0, 0.8]), 0.6).unwrap(),
        BoolOp::Subtract,
    );
    join(
        &b,
        &block(&at([3.0, 0.0, 0.0]), [1.0, 0.6, 3.0]).unwrap(),
        BoolOp::Subtract,
    )
}

/// A block with its upright edges and top rim rounded: cylinders, spheres
/// at the top corners.
pub(super) fn rounded(base: &Frame) -> Brep {
    let b = block(base, [2.0, 3.0, 1.0]).unwrap();
    let edges = edges_where(&b, |p| (p - base.origin()).dot(base.z()) > -0.25);
    blend_edges(&b, &edges, EdgeBlend::Fillet { radius: 0.3 }).unwrap()
}

/// A plate with a filleted hole rim (a torus face).
pub(super) fn lipped(base: &Frame) -> Brep {
    let b = block(base, [3.0, 3.0, 1.0]).unwrap();
    let hole = cylinder(&sub(base, [0.2, 0.1, -1.0], UP, EAST), 0.6, 3.0).unwrap();
    let b = boolean(&b, &hole, BoolOp::Subtract).unwrap();
    let rim = edges_where(&b, |p| {
        let w = p - base.point_at(0.2, 0.1, 0.5);
        w.dot(base.z()).abs() < 1e-9 && (w.norm() - 0.6).abs() < 1e-9
    });
    assert!(!rim.is_empty());
    blend_edges(&b, &rim, EdgeBlend::Fillet { radius: 0.25 }).unwrap()
}

/// A ball inside a block-shaped cavity's wall: a block with a spherical
/// void.
pub(super) fn hollow(base: &Frame) -> Brep {
    boolean(
        &block(base, [3.0, 3.0, 3.0]).unwrap(),
        &sphere(&sub(base, [0.2, -0.1, 0.3], UP, EAST), 0.9).unwrap(),
        BoolOp::Subtract,
    )
    .unwrap()
}

/// Every solid of the tests, by name.
pub(super) fn zoo(base: &Frame) -> Vec<(&'static str, Brep)> {
    let tilt = sub(base, [0.4, 0.1, -0.2], [0.3, -0.5, 0.8], [1.0, 0.2, 0.1]);
    vec![
        ("block", block(base, [2.0, 3.0, 4.0]).unwrap()),
        ("tilted block", block(&tilt, [1.0, 2.0, 1.5]).unwrap()),
        ("cylinder", cylinder(base, 1.0, 3.0).unwrap()),
        ("cone", cone(base, 2.0, 0.5, 3.0).unwrap()),
        ("flared cone", cone(base, 0.4, 1.7, 1.1).unwrap()),
        ("sphere", sphere(&tilt, 1.3).unwrap()),
        ("torus", torus(&tilt, 2.0, 0.6).unwrap()),
        ("half torus", half_torus(base, 1.6, 0.5)),
        (
            "cap",
            spherical_cap(base, 1.5, [0.2, 0.3, 0.9], 0.4, (UP, EAST)),
        ),
        ("bevelled", bevelled_cylinder(base, 1.0, 2.0, 25.0)),
        ("bracket", bracket(base)),
        ("rounded", rounded(base)),
        ("lipped", lipped(base)),
        ("hollow", hollow(base)),
    ]
}
