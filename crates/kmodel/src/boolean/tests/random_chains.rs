//! Bounded randomized differential test: primitives of every class in
//! general position, and results of earlier operations, against set algebra
//! and point membership.
//!
//! Every pair is combined by all three operations. Each result must pass the
//! form check; volumes and areas must satisfy inclusion–exclusion; sampled
//! points must agree with the implicit primitives. Refusals are allowed
//! (tori against surfaces of revolution off their axis have no certified
//! intersection), internal inconsistencies and invalid operands are not.

use super::fixtures::*;
use super::occt::category;
use crate::boolean::BoolOp::{self, *};
use crate::boolean::{boolean, points_in_brep};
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
                if std::env::var_os("CHAINS_VERBOSE").is_some() {
                    eprintln!("{name} {op:?}: {e}");
                }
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
        let mut points = Vec::new();
        for _ in 0..12 {
            let p = t.at.point_at(
                within(r, -1.5, 1.5),
                within(r, -1.5, 1.5),
                within(r, -1.5, 1.5),
            );
            points.extend(m.inside(p, 1e-6).map(|want| (p, want)));
        }
        let at: Vec<Vec3> = points.iter().map(|q| q.0).collect();
        match points_in_brep(&m.brep, &at) {
            Ok(found) => {
                for (got, (p, want)) in found.into_iter().zip(points) {
                    if got != Ok(want) {
                        seen.faults
                            .push(format!("{name} {op:?}: {p:?} {got:?}, want {want}"));
                    }
                }
            }
            Err(e) => seen.faults.push(format!("{name} {op:?}: membership {e}")),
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

/// First round whose primitives lie anyhow to each other.
const ANYHOW: u64 = 1_000;

/// One class pair (`5·a + b`), combined and followed by `steps` chained
/// tools.
fn chain(seed: u64, round: u64, pair: u64, steps: usize, seen: &mut Seen) {
    let mut r = Lcg(seed + (round * 25 + pair) * 7919);
    r.next();
    let base = frame(
        v3(r.next(), r.next(), r.next()),
        direction(&mut r),
        direction(&mut r),
    );
    let (ka, kb) = ((pair / 5) as usize, (pair % 5) as usize);
    // Blocks, cylinders and spheres meet blocks in any position; the other
    // pairs share an axis direction, which keeps the results' edges conic.
    let plain = |k: usize| matches!(k, 0 | 1 | 3);
    // Rounds from `ANYHOW` on put every pair in free position: the results
    // have edges on general intersection curves, which later tools cross.
    let conic = (ka == 0 || kb == 0) && plain(ka) && plain(kb) && round.is_multiple_of(2);
    let free = conic || round >= ANYHOW;
    let a = primitive(&mut r, &base, ka, false);
    let t = primitive(&mut r, &base, kb, free);
    let name = format!("seed {seed} round {round} pair {ka}{kb}");
    let start = Made {
        brep: a.brep(),
        program: vec![(Unite, a)],
    };
    let mut made = combine(&mut r, &start, t, seen, &name);
    for step in 0..steps {
        if made.is_empty() {
            break;
        }
        let pick = (r.next() * made.len() as f64) as usize;
        let from = made.swap_remove(pick);
        if from.brep.solids.is_empty() {
            break;
        }
        let k = (r.next() * 2.0) as usize;
        let t = primitive(&mut r, &base, k, (k == 0 && step == 0) || round >= ANYHOW);
        made = combine(&mut r, &from, t, seen, &format!("{name} step {step}"));
    }
}

fn obeys(chains: impl Iterator<Item = (u64, u64)>) {
    let mut seen = Seen::default();
    let mut tori = false;
    for (round, pair) in chains {
        tori |= pair >= 20;
        chain(1, round, pair, 2, &mut seen);
    }
    assert!(seen.faults.is_empty(), "{:#?}", seen.faults);
    assert!(seen.combined > 0, "{seen:?}");
    // Only tori and near-tangent positions are refused.
    let refused: usize = seen.refused.values().sum();
    assert!(tori || seen.combined > refused, "{seen:?}");
}

/// The class pairs in order; a few chains each.
macro_rules! ordered {
    ($($name:ident: $chains:expr;)*) => {$(
        #[test]
        fn $name() {
            obeys($chains);
        }
    )*};
}

ordered! {
    chains_from_blocks_0: (0..2).map(|pair| (0, pair));
    chains_from_blocks_1: (2..4).map(|pair| (0, pair));
    chains_from_blocks_2: (4..5).map(|pair| (0, pair));
    chains_from_cylinders_0: (5..8).map(|pair| (0, pair));
    chains_from_cylinders_1: (8..10).map(|pair| (0, pair));
    chains_from_cones_0: (10..13).map(|pair| (0, pair));
    chains_from_cones_1: (13..15).map(|pair| (0, pair));
    // Pairs met in free position above, here sharing an axis direction.
    chains_along_one_axis_0: [(1, 0), (1, 1)].into_iter();
    chains_along_one_axis_1: [(1, 3), (1, 5)].into_iter();
    chains_from_spheres_0: (15..16).map(|pair| (0, pair));
    chains_from_spheres_1: (16..17).map(|pair| (0, pair));
    chains_from_spheres_2: (17..18).map(|pair| (0, pair));
    chains_from_spheres_3: [(0, 18), (0, 19), (1, 15)].into_iter();
    chains_from_tori_0: (20..23).map(|pair| (0, pair));
    chains_from_tori_1: (23..25).map(|pair| (0, pair));
}

/// Chains in free position. Those of a torus or two cones stop earlier in
/// a plain test run; `many` has all their steps.
mod anyhow {
    use super::{ANYHOW, Seen, chain};

    fn obeys(pair: u64, steps: usize, refusable: bool) {
        let mut seen = Seen::default();
        chain(1, ANYHOW, pair, steps, &mut seen);
        assert!(seen.faults.is_empty(), "{:#?}", seen.faults);
        assert!(seen.combined > 0, "{seen:?}");
        if !refusable {
            assert!(seen.refused.is_empty(), "{seen:?}");
        }
    }

    #[test]
    fn cylinder_cylinder() {
        obeys(6, 2, false);
    }
    #[test]
    fn cylinder_cone() {
        obeys(7, 1, false);
    }
    #[test]
    fn cylinder_sphere() {
        obeys(8, 2, false);
    }
    #[test]
    fn cone_block() {
        obeys(10, 2, false);
    }
    #[test]
    fn cone_cone() {
        obeys(12, 1, false);
    }
    #[test]
    fn cone_sphere() {
        obeys(13, 2, false);
    }
    #[test]
    fn sphere_cylinder() {
        obeys(16, 2, false);
    }
    #[test]
    fn torus_block() {
        obeys(20, 0, true);
    }
    #[test]
    fn torus_sphere() {
        obeys(23, 2, true);
    }

    /// Many more, for a release build.
    #[test]
    #[ignore = "a long run: --release -- --ignored"]
    fn many() {
        let mut seen = Seen::default();
        for round in 0..40 {
            for pair in 0..25 {
                chain(1, ANYHOW + round, pair, 2, &mut seen);
            }
        }
        eprintln!("combined {} refused {:?}", seen.combined, seen.refused);
        assert!(seen.faults.is_empty(), "{:#?}", seen.faults);
    }
}

// Chains that were once refused as slivers though nothing in them is
// thin: planes nearly along a cylinder's axis, whose section ellipses are
// thousands of times longer than the faces, spheres whose chart pole was
// located outside the face containing it, and a cone cut in an ellipse of
// semi-axes 138.9 and 5.75.
fn no_slivers(chains: &[(u64, u64, u64)]) {
    let mut seen = Seen::default();
    for &(seed, round, pair) in chains {
        chain(seed, round, pair, 2, &mut seen);
    }
    assert!(seen.faults.is_empty(), "{:#?}", seen.faults);
    assert!(
        seen.refused.keys().all(|&k| k == "non-representable") && seen.combined > 0,
        "{seen:?}"
    );
}

#[test]
fn long_ellipses_are_not_slivers() {
    no_slivers(&[
        (1, 28, 1),
        (100_000_001, 38, 1),
        (300_000_001, 20, 1),
        (300_000_001, 34, 1),
    ]);
}

#[test]
fn chart_poles_are_not_slivers() {
    no_slivers(&[
        (500_000_001, 28, 5),
        (300_000_001, 10, 18),
        (400_000_001, 31, 18),
    ]);
}

#[test]
fn more_chart_poles_are_not_slivers() {
    no_slivers(&[(500_000_001, 11, 18), (100_000_001, 35, 17)]);
}
