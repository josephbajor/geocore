//! Bounded randomized differential test: primitives of every class in
//! general position, and results of earlier operations, against set algebra
//! and point membership.
//!
//! Every pair is combined by all three operations. Each result must pass the
//! form check; volumes and areas must satisfy inclusion–exclusion; sampled
//! points must agree with the implicit primitives. Refusals are allowed
//! (general position reaches curves outside the carrier classes), internal
//! inconsistencies and invalid operands are not.

use super::fixtures::*;
use super::occt::category;
use crate::boolean::BoolOp::{self, *};
use crate::boolean::{boolean, point_in_brep};
use crate::brep::Brep;
use crate::check::check_brep;
use core::f64::consts::TAU;
use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::Vec3;

/// Primitive solids in the coordinates of a frame at their centre.
#[derive(Debug, Clone, Copy)]
enum Kind {
    Block([f64; 3]),
    Cylinder(f64, f64),
    /// Radii at the bottom and the top, height.
    Cone(f64, f64, f64),
    Sphere(f64),
    Torus(f64, f64),
}

#[derive(Debug, Clone, Copy)]
struct Prim {
    at: Frame,
    kind: Kind,
}

impl Prim {
    fn brep(&self) -> Brep {
        let down = |h: f64| self.at.with_origin(self.at.point_at(0.0, 0.0, -0.5 * h));
        match self.kind {
            Kind::Block([x, y, z]) => {
                let corner = self.at.point_at(-0.5 * x, -0.5 * y, -0.5 * z);
                block_in(&self.at.with_origin(corner), x, y, z)
            }
            Kind::Cylinder(r, h) => cyl_in(&down(h), r, h),
            Kind::Cone(a, b, h) => crate::build::cone(&down(h), a, b, h).unwrap(),
            Kind::Sphere(r) => crate::build::sphere(&self.at, r).unwrap(),
            Kind::Torus(a, b) => crate::build::torus(&self.at, a, b).unwrap(),
        }
    }

    /// Exact in sign, at most the distance to the boundary in magnitude.
    fn signed(&self, p: Vec3) -> f64 {
        let w = p - self.at.origin();
        let (x, y, z) = (w.dot(self.at.x()), w.dot(self.at.y()), w.dot(self.at.z()));
        let rho = (x * x + y * y).sqrt();
        match self.kind {
            Kind::Block([a, b, c]) => (x.abs() - 0.5 * a)
                .max(y.abs() - 0.5 * b)
                .max(z.abs() - 0.5 * c),
            Kind::Cylinder(r, h) => (rho - r).max(z.abs() - 0.5 * h),
            Kind::Cone(a, b, h) => {
                let k = (b - a) / h;
                let side = rho - (0.5 * (a + b) + k * z);
                (side / (1.0 + k * k).sqrt()).max(z.abs() - 0.5 * h)
            }
            Kind::Sphere(r) => (rho * rho + z * z).sqrt() - r,
            Kind::Torus(a, b) => ((rho - a) * (rho - a) + z * z).sqrt() - b,
        }
    }
}

fn within(r: &mut Lcg, lo: f64, hi: f64) -> f64 {
    lo + (hi - lo) * r.next()
}

fn direction(r: &mut Lcg) -> Vec3 {
    let z = within(r, -1.0, 1.0);
    let (s, c) = kcore::math::sincos(within(r, 0.0, TAU));
    let q = (1.0 - z * z).sqrt();
    v3(q * c, q * s, z)
}

fn kind(r: &mut Lcg, k: usize) -> Kind {
    match k {
        0 => Kind::Block([
            within(r, 0.8, 2.4),
            within(r, 0.8, 2.4),
            within(r, 0.8, 2.4),
        ]),
        1 => Kind::Cylinder(within(r, 0.3, 1.1), within(r, 0.8, 2.6)),
        2 => Kind::Cone(
            within(r, 0.7, 1.2),
            within(r, 0.2, 0.6),
            within(r, 0.8, 2.0),
        ),
        3 => Kind::Sphere(within(r, 0.6, 1.3)),
        _ => Kind::Torus(within(r, 0.8, 1.1), within(r, 0.2, 0.5)),
    }
}

/// A primitive near `base`: anywhere and any way round, or sharing its axis
/// direction (turned about it, shifted along it, and for blocks and
/// cylinders shifted across it), which keeps curved pairs representable.
fn primitive(r: &mut Lcg, base: &Frame, k: usize, free: bool) -> Prim {
    let kind = kind(r, k);
    let shift = [0, 1, 2].map(|_| within(r, -0.9, 0.9));
    if free {
        let (z, x) = (direction(r), direction(r));
        let o = base.point_at(shift[0], shift[1], shift[2]);
        return Prim {
            at: frame(o, z, x),
            kind,
        };
    }
    let (s, c) = kcore::math::sincos(within(r, 0.0, TAU));
    let across = if k < 2 { 1.0 } else { 0.0 };
    let o = base.point_at(across * shift[0], across * shift[1], shift[2]);
    Prim {
        at: frame(o, base.z(), base.x() * c + base.y() * s),
        kind,
    }
}

/// What a run saw.
#[derive(Debug, Default)]
struct Seen {
    combined: usize,
    refused: std::collections::BTreeMap<&'static str, usize>,
    faults: Vec<String>,
}

/// A solid with the CSG program that made it.
struct Made {
    brep: Brep,
    program: Vec<(BoolOp, Prim)>,
}

impl Made {
    fn inside(&self, p: Vec3, band: f64) -> Option<bool> {
        let mut now = false;
        for (op, q) in &self.program {
            let d = q.signed(p);
            if d.abs() <= band {
                return None;
            }
            now = op.apply(now, d < 0.0);
        }
        Some(now)
    }
}

/// Combine `a` with `t` three ways and check the results against each other
/// and against membership; returns the results.
fn combine(r: &mut Lcg, a: &Made, t: Prim, seen: &mut Seen, name: &str) -> Vec<Made> {
    let b = t.brep();
    let mut out = Vec::new();
    for op in [Unite, Subtract, Intersect] {
        match boolean(&a.brep, &b, op) {
            Ok(brep) => {
                let mut program = a.program.clone();
                program.push((op, t));
                out.push(Made { brep, program });
            }
            Err(e) => {
                let c = category(&e);
                *seen.refused.entry(c).or_default() += 1;
                if matches!(c, "internal" | "invalid-operand") {
                    seen.faults.push(format!("{name} {op:?}: {e}"));
                }
            }
        }
    }
    seen.combined += out.len();
    for m in &out {
        let op = m.program[m.program.len() - 1].0;
        if !m.brep.solids.is_empty()
            && let Err(e) = check_brep(&m.brep, Tolerances::default())
        {
            seen.faults.push(format!("{name} {op:?}: {e}"));
        }
        for _ in 0..12 {
            let p = t.at.point_at(
                within(r, -1.5, 1.5),
                within(r, -1.5, 1.5),
                within(r, -1.5, 1.5),
            );
            let Some(want) = m.inside(p, 1e-6) else {
                continue;
            };
            match point_in_brep(&m.brep, p) {
                Ok(got) if got == want => {}
                other => seen
                    .faults
                    .push(format!("{name} {op:?}: {p:?} {other:?}, want {want}")),
            }
        }
    }
    if let [u, s, i] = &out[..] {
        let size = |b: &Brep| {
            if b.solids.is_empty() {
                (0.0, 0.0)
            } else {
                (vol(b), area(b))
            }
        };
        let [u, s, i, x, y] = [&u.brep, &s.brep, &i.brep, &a.brep, &b].map(size);
        let near = |p: f64, q: f64| (p - q).abs() <= 1e-9 * (1.0 + p.abs());
        if !(near(u.0 + i.0, x.0 + y.0) && near(s.0 + i.0, x.0) && near(u.1 + i.1, x.1 + y.1)) {
            seen.faults
                .push(format!("{name}: sizes {u:?} {s:?} {i:?} of {x:?} {y:?}"));
        }
    }
    out
}

/// One class pair (`5·a + b`), combined and followed by two chained tools.
fn chain(seed: u64, round: u64, pair: u64, seen: &mut Seen) {
    let mut r = Lcg(seed + (round * 25 + pair) * 7919);
    r.next();
    let base = frame(
        v3(r.next(), r.next(), r.next()),
        direction(&mut r),
        direction(&mut r),
    );
    let (ka, kb) = ((pair / 5) as usize, (pair % 5) as usize);
    // Blocks, cylinders and spheres meet blocks in any position; the other
    // pairs share an axis direction, because oblique sections of cones and
    // tori leave the carrier classes.
    let plain = |k: usize| matches!(k, 0 | 1 | 3);
    let free = (ka == 0 || kb == 0) && plain(ka) && plain(kb) && round.is_multiple_of(2);
    let a = primitive(&mut r, &base, ka, false);
    let t = primitive(&mut r, &base, kb, free);
    let name = format!("seed {seed} round {round} pair {ka}{kb}");
    let start = Made {
        brep: a.brep(),
        program: vec![(Unite, a)],
    };
    let mut made = combine(&mut r, &start, t, seen, &name);
    for step in 0..2 {
        if made.is_empty() {
            break;
        }
        let pick = (r.next() * made.len() as f64) as usize;
        let from = made.swap_remove(pick);
        if from.brep.solids.is_empty() {
            break;
        }
        let k = (r.next() * 2.0) as usize;
        let t = primitive(&mut r, &base, k, k == 0 && step == 0);
        made = combine(&mut r, &from, t, seen, &format!("{name} step {step}"));
    }
}

fn obeys(chains: impl Iterator<Item = (u64, u64)>) {
    let mut seen = Seen::default();
    for (round, pair) in chains {
        chain(1, round, pair, &mut seen);
    }
    assert!(seen.faults.is_empty(), "{:#?}", seen.faults);
    let refused: usize = seen.refused.values().sum();
    assert!(seen.combined > refused, "{seen:?}");
}

#[test]
fn random_chains_from_blocks_cylinders_and_cones() {
    // Then the pairs met in free position, sharing an axis direction.
    let shared = [0, 1, 3, 5].map(|pair| (1, pair));
    obeys((0..15).map(|pair| (0, pair)).chain(shared));
}

#[test]
fn random_chains_from_spheres_and_tori() {
    obeys((15..25).map(|pair| (0, pair)).chain([(1, 15)]));
}

/// Chains that were once refused as slivers though nothing in them is
/// thin: planes nearly along a cylinder's axis, whose section ellipses are
/// thousands of times longer than the faces, spheres whose chart pole was
/// located outside the face containing it, and a cone cut in an ellipse of
/// semi-axes 138.9 and 5.75.
#[test]
fn long_ellipses_and_chart_poles_are_not_slivers() {
    let mut seen = Seen::default();
    for (seed, round, pair) in [
        (1, 28, 1),
        (100_000_001, 38, 1),
        (300_000_001, 20, 1),
        (300_000_001, 34, 1),
        (500_000_001, 28, 5),
        (300_000_001, 10, 18),
        (400_000_001, 31, 18),
        (500_000_001, 11, 18),
        (100_000_001, 35, 17),
    ] {
        chain(seed, round, pair, &mut seen);
    }
    assert!(seen.faults.is_empty(), "{:#?}", seen.faults);
    assert!(
        seen.refused.keys().all(|&k| k == "non-representable") && seen.combined > 0,
        "{seen:?}"
    );
}
