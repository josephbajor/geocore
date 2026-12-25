//! Quadrics of revolution circumscribed about one sphere, against closed
//! forms.
//!
//! Two cylinders of equal radius whose axes intersect, or a cylinder and a
//! cone whose axes meet at the centre of a sphere inscribed in both, meet
//! in two plane conics that cross where the surfaces touch (Monge). The
//! common volume of two equal cylinders of radius `r` crossing at angle `φ`
//! is `16 r³ / (3 sin φ)`; each lateral surface has `8 r² / sin φ` of its
//! area inside the other. Unions follow by inclusion–exclusion. A
//! difference leaves material on both sides of a touching point, which is
//! non-manifold and refused.

use super::revolved::{In, frames, want};
use super::smooth::{each, solids};
use crate::boolean::{BoolOp, BooleanError, boolean};
use crate::brep::Brep;
use BoolOp::{Intersect, Subtract, Unite};
use kcore::math::sincos;
use std::f64::consts::PI;

const R: f64 = 1.0;
/// Half-length of each cylinder.
const HALF: f64 = 3.0;

/// A cylinder of radius `R` and length `2·HALF` centred at the origin along
/// the in-plane direction at angle `phi` from local x.
fn rod(c: &In, phi: f64) -> Brep {
    let (s, co) = sincos(phi);
    c.cyl([-HALF * co, -HALF * s, 0.0], [co, s, 0.0], R, 2.0 * HALF)
}

fn refused_nonmanifold(name: &str, r: &Result<Brep, BooleanError>) {
    assert!(
        matches!(r, Err(BooleanError::NonManifoldResult { .. })),
        "{name}: {r:?}"
    );
}

#[test]
fn equal_cylinders_crossing_meet_in_two_ellipses() {
    let rod_v = PI * R * R * 2.0 * HALF;
    let rod_a = 2.0 * PI * R * 2.0 * HALF + 2.0 * PI * R * R;
    for phi in [0.5 * PI, PI / 3.0] {
        let sin = sincos(phi).0;
        let common = 16.0 * R * R * R / (3.0 * sin);
        let inside = 8.0 * R * R / sin;
        each(
            &format!("cross_{phi:.3}_intersect"),
            |c| boolean(&rod(c, 0.0), &rod(c, phi), Intersect),
            &want(common, Some(2.0 * inside), 4, 0),
        );
        each(
            &format!("cross_{phi:.3}_unite"),
            |c| boolean(&rod(c, 0.0), &rod(c, phi), Unite),
            &want(2.0 * rod_v - common, Some(2.0 * (rod_a - inside)), 8, 0),
        );
        for (fname, f) in frames() {
            let c = In(f);
            refused_nonmanifold(
                &format!("cross_{phi:.3}_subtract/{fname}"),
                &boolean(&rod(&c, 0.0), &rod(&c, phi), Subtract),
            );
        }
    }
}

#[test]
fn equal_pipe_tee_and_cross() {
    let rod_v = PI * R * R * 2.0 * HALF;
    let steinmetz = 16.0 * R * R * R / 3.0;
    // Tee: a branch from the main pipe's axis outwards along y; its base
    // disc lies inside the main pipe and touches the wall where the two
    // ellipses cross. Half of the common volume is inside the branch.
    let branch_v = PI * R * R * HALF;
    each(
        "tee_unite",
        |c| {
            let branch = c.cyl([0.0, 0.0, 0.0], [0.0, 1.0, 0.0], R, HALF);
            boolean(&rod(c, 0.0), &branch, Unite)
        },
        &want(
            rod_v + branch_v - 0.5 * steinmetz,
            Some(
                2.0 * PI * R * 2.0 * HALF + 2.0 * PI * R * R + 2.0 * PI * R * HALF + PI * R * R
                    - 8.0 * R * R,
            ),
            5,
            0,
        ),
    );
    each(
        "tee_intersect",
        |c| {
            let branch = c.cyl([0.0, 0.0, 0.0], [0.0, 1.0, 0.0], R, HALF);
            boolean(&rod(c, 0.0), &branch, Intersect)
        },
        &want(0.5 * steinmetz, Some(8.0 * R * R + PI * R * R), 4, 0),
    );
    // Cross of three pipes along x, y, z: pairwise common volumes of
    // `16 r³/3` and the triple common volume `8(2 − √2) r³`.
    let triple = 8.0 * (2.0 - 2f64.sqrt()) * R * R * R;
    each(
        "cross3_unite",
        |c| {
            let xy = boolean(&rod(c, 0.0), &rod(c, 0.5 * PI), Unite)?;
            let z = c.cyl([0.0, 0.0, -HALF], [0.0, 0.0, 1.0], R, 2.0 * HALF);
            boolean(&xy, &z, Unite)
        },
        &solids(want(3.0 * rod_v - 3.0 * steinmetz + triple, None, 12, 0), 1),
    );
}

/// Gauss–Legendre rule of `n` nodes on `[a, b]` applied to `f`.
fn gauss(n: usize, a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let mut sum = 0.0;
    for i in 1..=n {
        // Newton on the Legendre polynomial from the Chebyshev guess.
        let mut x = sincos(PI * (i as f64 - 0.25) / (n as f64 + 0.5)).1;
        let mut dp = 0.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=n {
                let k = k as f64;
                let p2 = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
            let step = p1 / dp;
            x -= step;
            if step.abs() < 1e-16 {
                break;
            }
        }
        let w = 2.0 / ((1.0 - x * x) * dp * dp);
        sum += w * f(0.5 * (a + b) + 0.5 * (b - a) * x);
    }
    0.5 * (b - a) * sum
}

/// A cylinder of radius 1 about local z and a cone about local x with its
/// apex at `x = −2` and half-angle 30°: the unit sphere at the origin is
/// inscribed in both. Their sections `x = const` are a strip `|y| ≤ w` and
/// a disc of radius `ρ ≥ w` (equal at `x = −½`, where they touch), so the
/// common volume is `∫ 2(w√(ρ² − w²) + ρ² asin(w/ρ)) dx` over `|x| ≤ 1`,
/// integrated in `x = cos t` with a break at the touching point.
#[test]
fn cylinder_and_cone_about_one_sphere() {
    let k = 1.0 / 3f64.sqrt();
    let section = |x: f64| {
        let w = (1.0 - x * x).max(0.0).sqrt();
        let rho = k * (x + 2.0);
        let gap = k * (2.0 * x + 1.0).abs();
        2.0 * (w * gap + rho * rho * kcore::math::atan2(w, gap))
    };
    let along = |t: f64| {
        let (s, c) = sincos(t);
        section(c) * s
    };
    let common = gauss(40, 0.0, 2.0 * PI / 3.0, along) + gauss(40, 2.0 * PI / 3.0, PI, along);
    let (x0, x1) = (-1.2, 1.2);
    let (rb, rt) = (k * (x0 + 2.0), k * (x1 + 2.0));
    let frustum = PI * (x1 - x0) * (rb * rb + rb * rt + rt * rt) / 3.0;
    let column = PI * 6.0;
    let ops = |c: &In| {
        (
            c.cyl([0.0, 0.0, -3.0], [0.0, 0.0, 1.0], 1.0, 6.0),
            c.cone([x0, 0.0, 0.0], [1.0, 0.0, 0.0], rb, rt, x1 - x0),
        )
    };
    each(
        "cyl_cone_intersect",
        |c| {
            let (a, b) = ops(c);
            boolean(&a, &b, Intersect)
        },
        &want(common, None, 4, 0),
    );
    each(
        "cyl_cone_unite",
        |c| {
            let (a, b) = ops(c);
            boolean(&a, &b, Unite)
        },
        &want(column + frustum - common, None, 8, 0),
    );
    for (fname, f) in frames() {
        let (a, b) = ops(&In(f));
        refused_nonmanifold(
            &format!("cyl_cone_subtract/{fname}"),
            &boolean(&b, &a, Subtract),
        );
    }
}
