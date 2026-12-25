//! Smooth (G1) junctions between faces of one operand, against closed
//! forms.
//!
//! Operands with tangent-continuous neighbouring faces — rounded-rectangle
//! prisms, stadium rings, capsules, filleted blocks — cut, united and
//! subtracted so that the other operand's curves and faces meet the
//! junctions: coincident supports across a junction, edges ending on one,
//! faces crossing one transversally. Every case runs in the world and a
//! tilted frame and is checked by `measure` against a closed form (volume
//! and area), `check_brep`, the validator, face/solid counts, the Euler
//! characteristic, and a coarse line quadrature.

use super::fixtures::*;
use super::revolved::{In, Want, ball, check_grid, frames, want};
use crate::boolean::{BoolOp, BooleanError, boolean};
use crate::brep::Brep;
use crate::build::{
    Profile, ProfileSegment, RevolveAxis, RevolveSweep, extrude_profile, revolve_profile,
};
use BoolOp::{Intersect, Subtract, Unite};
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Vec2};
use std::f64::consts::PI;

pub(super) fn line(x: f64, y: f64) -> ProfileSegment {
    ProfileSegment::Line {
        to: Point2::new(x, y),
    }
}

pub(super) fn arc(x: f64, y: f64, c: (f64, f64), ccw: bool) -> ProfileSegment {
    ProfileSegment::Arc {
        to: Point2::new(x, y),
        center: Point2::new(c.0, c.1),
        ccw,
    }
}

/// `∫₀ᵘ √(r² − s²) ds`.
fn quarter_disc(r: f64, u: f64) -> f64 {
    0.5 * (u * (r * r - u * u).max(0.0).sqrt() + r * r * super::revolved::asin(u / r))
}

fn acos(x: f64) -> f64 {
    kcore::math::atan2((1.0 - x * x).max(0.0).sqrt(), x)
}

/// Run every case in both frames with a coarse quadrature grid.
pub(super) fn each(name: &str, case: impl Fn(&In) -> Result<Brep, BooleanError>, w: &Want) {
    for (fname, f) in frames() {
        check_grid(&format!("{name}/{fname}"), &case(&In(f)), w, 40);
    }
}

pub(super) fn solids(mut w: Want, n: usize) -> Want {
    w.solids = n;
    w.shells = n as i64;
    w
}

/// Rounded-rectangle prism `[−hx, hx] × [−hy, hy]`, corner radius `r`
/// (line/arc tangent joins), over `z ∈ [z0, z0 + h]`.
pub(super) fn rounded(c: &In, (hx, hy, r): (f64, f64, f64), z0: f64, h: f64) -> Brep {
    let p = Profile {
        outer: vec![
            line(hx, hy - r),
            arc(hx - r, hy, (hx - r, hy - r), true),
            line(-hx + r, hy),
            arc(-hx, hy - r, (-hx + r, hy - r), true),
            line(-hx, -hy + r),
            arc(-hx + r, -hy, (-hx + r, -hy + r), true),
            line(hx - r, -hy),
            arc(hx, -hy + r, (hx - r, -hy + r), true),
        ],
        holes: vec![],
    };
    extrude_profile(&c.at([0.0, 0.0, z0], [0.0, 0.0, 1.0]), &p, h).unwrap()
}

/// Sketch frame whose `(x, y)` are the local `(ρ, z)` of the meridian half
/// plane `y = 0` about the vertical axis through local `(x, y)`.
pub(super) fn meridian(c: &In, x: f64, y: f64) -> Frame {
    frame(c.p(x, y, 0.0), c.d(0.0, -1.0, 0.0), c.d(1.0, 0.0, 0.0))
}

pub(super) fn about_z() -> RevolveAxis {
    RevolveAxis {
        origin: Point2::new(0.0, 0.0),
        direction: Vec2::new(0.0, 1.0),
    }
}

/// Stadium ring: straight sides `ρ = mid ± r` over `|z| ≤ hl`, half-circle
/// ends about `(mid, ±hl)`; cylinders meet tori tangentially at `z = ±hl`.
fn stadium(c: &In, (mid, hl, r): (f64, f64, f64), sweep: RevolveSweep) -> Brep {
    let p = Profile {
        outer: vec![
            line(mid + r, hl),
            arc(mid - r, hl, (mid, hl), true),
            line(mid - r, -hl),
            arc(mid + r, -hl, (mid, -hl), true),
        ],
        holes: vec![],
    };
    revolve_profile(&meridian(c, 0.0, 0.0), &p, about_z(), sweep).unwrap()
}

/// Capsule: cylinder of radius `r` over `|z| ≤ hl` with hemispherical
/// ends, revolved from a half stadium on the axis.
fn capsule(c: &In, hl: f64, r: f64) -> Brep {
    let p = Profile {
        outer: vec![
            arc(r, -hl, (0.0, -hl), true),
            line(r, hl),
            arc(0.0, hl + r, (0.0, hl), true),
            line(0.0, -hl - r),
        ],
        holes: vec![],
    };
    revolve_profile(&meridian(c, 0.0, 0.0), &p, about_z(), RevolveSweep::Full).unwrap()
}

/// Block `[0, 4] × [0, 3] × [0, 2]` with the edge `y = 3, z = 2` rounded
/// to radius 1/2 by subtracting a quarter-round cutter.
fn filleted(c: &In) -> Result<Brep, BooleanError> {
    let cutter = Profile {
        outer: vec![
            line(3.5, 1.5),
            line(3.5, 2.5),
            line(2.5, 2.5),
            line(2.5, 2.0),
            arc(3.0, 1.5, (2.5, 1.5), false),
        ],
        holes: vec![],
    };
    // Sketch plane (y, z) at x = −1, extruded along +x.
    let sk = frame(c.p(-1.0, 0.0, 0.0), c.d(1.0, 0.0, 0.0), c.d(0.0, 1.0, 0.0));
    let cutter = extrude_profile(&sk, &cutter, 6.0).unwrap();
    boolean(&c.block([0.0; 3], [4.0, 3.0, 2.0]), &cutter, Subtract)
}

#[test]
fn rounded_rectangle_prism_cut_across_its_fillets() {
    let shape = (2.0, 1.5, 0.5);
    let (hx, hy, r) = shape;
    let corner = (1.0 - PI / 4.0) * r * r;
    let a = 4.0 * hx * hy - 4.0 * corner;
    let per = 4.0 * (hx - r) + 4.0 * (hy - r) + 2.0 * PI * r;
    // A slab normal to the axis crosses all eight junction rulings: two
    // prisms of height 0.4 each.
    each(
        "rounded_slab",
        |c| {
            boolean(
                &rounded(c, shape, 0.0, 1.0),
                &c.block([-3.0, -3.0, 0.4], [3.0, 3.0, 0.6]),
                Subtract,
            )
        },
        &solids(want(0.8 * a, Some(4.0 * a + 0.8 * per), 20, 0), 2),
    );
    // An oblique plane z = 0.5 − 0.1x − 0.05y crosses every junction
    // transversally (its sections of the corner cylinders are ellipse arcs
    // tangent to the sections of the flat sides). The profile's first
    // moments vanish, so V = 0.5·A, the side area is 0.5·P and the top is
    // A·|n|.
    let tilt = (1.0f64 + 0.01 + 0.0025).sqrt();
    each(
        "rounded_oblique",
        |c| {
            let n = [0.1, 0.05, 1.0];
            let centre = [5.0 * n[0] / tilt, 5.0 * n[1] / tilt, 0.5 + 5.0 / tilt];
            let cutter = crate::build::block(&c.at(centre, n), [20.0, 20.0, 10.0]).unwrap();
            boolean(&rounded(c, shape, 0.0, 1.0), &cutter, Subtract)
        },
        &want(0.5 * a, Some(a + a * tilt + 0.5 * per), 10, 0),
    );
    // The plane x = hx − r contains the two right junction rulings: the
    // right corner cylinders go entirely, leaving faces that end on each
    // junction.
    let left = a - (r * 2.0 * hy - 2.0 * corner);
    let left_per = per - 2.0 * (hy - r) - PI * r + 2.0 * hy;
    each(
        "rounded_cut_at_junction",
        |c| {
            boolean(
                &rounded(c, shape, 0.0, 1.0),
                &c.block([hx - r, -3.0, -1.0], [3.0, 3.0, 2.0]),
                Subtract,
            )
        },
        &want(left, Some(2.0 * left + left_per), 8, 0),
    );
    // A block resting on the flat side y = hy whose edges run along that
    // side and end on the junction ruling at x = hx − r; its end face
    // x = hx − r meets the corner cylinder along the junction.
    let bump = 2.5 * 1.5 * 0.4;
    let base_area = 2.0 * a + per;
    each(
        "rounded_bump_to_junction",
        |c| {
            boolean(
                &rounded(c, shape, 0.0, 1.0),
                &c.block([-1.0, hy, 0.3], [hx - r, hy + 1.5, 0.7]),
                Unite,
            )
        },
        &want(
            a + bump,
            Some(base_area + 2.0 * (2.5 * 1.5 + 2.5 * 0.4 + 1.5 * 0.4) - 2.0 * 2.5 * 0.4),
            15,
            0,
        ),
    );
    // The same block sunk 0.3 into the prism: a pocket whose wall
    // x = hx − r meets the corner cylinder along the junction.
    each(
        "rounded_pocket_to_junction",
        |c| {
            boolean(
                &rounded(c, shape, 0.0, 1.0),
                &c.block([-1.0, hy - 0.3, 0.3], [hx - r, hy + 1.5, 0.7]),
                Subtract,
            )
        },
        &want(
            a - 2.5 * 0.3 * 0.4,
            Some(base_area + 2.0 * 2.5 * 0.3 + 2.0 * 0.3 * 0.4),
            15,
            0,
        ),
    );
}

#[test]
fn stadium_ring_across_its_tube_junctions() {
    let (mid, hl, r) = (2.0, 0.8, 0.6);
    let shape = (mid, hl, r);
    let am = 2.0 * r * 2.0 * hl + PI * r * r;
    let per = 4.0 * hl + 2.0 * PI * r;
    let (v, s) = (2.0 * PI * mid * am, 2.0 * PI * mid * per);
    // Two half turns share their caps; each cap edge (a cylinder ruling)
    // ends on the circle where the other half's tube meets its cylinder
    // tangentially. United they are the whole turn.
    each(
        "stadium_halves_unite",
        |c| {
            boolean(
                &stadium(c, shape, RevolveSweep::Angle(PI)),
                &stadium(c, shape, RevolveSweep::Angle(-PI)),
                Unite,
            )
        },
        &want(v, Some(s), 4, 1),
    );
    each(
        "stadium_minus_half",
        |c| {
            boolean(
                &stadium(c, shape, RevolveSweep::Full),
                &stadium(c, shape, RevolveSweep::Angle(-PI)),
                Subtract,
            )
        },
        &want(0.5 * v, Some(0.5 * s + 2.0 * am), 6, 0),
    );
    // A plane through the axis crosses the cylinder→torus junction
    // circles; its sections of the cylinders (rulings) touch the tori.
    each(
        "stadium_axis_plane",
        |c| {
            boolean(
                &stadium(c, shape, RevolveSweep::Full),
                &c.block([-4.0, 0.0, -3.0], [4.0, 4.0, 3.0]),
                Subtract,
            )
        },
        &want(0.5 * v, Some(0.5 * s + 2.0 * am), 6, 0),
    );
    // A slab normal to the axis over z ∈ [0.5, 1] spans the junction at
    // z = hl: the cylinders up to hl, then the tube up to 0.2 above it.
    let w = (r * r - 0.04).sqrt();
    let theta = super::revolved::asin(0.2 / r);
    let slab_m = 2.0 * r * (hl - 0.5) + 2.0 * quarter_disc(r, 0.2);
    each(
        "stadium_slab",
        |c| {
            boolean(
                &stadium(c, shape, RevolveSweep::Full),
                &c.block([-4.0, -4.0, 0.5], [4.0, 4.0, 1.0]),
                Intersect,
            )
        },
        &want(
            2.0 * PI * mid * slab_m,
            Some(
                2.0 * PI * mid * (2.0 * (hl - 0.5) + 2.0 * r * theta)
                    + 4.0 * PI * mid * r
                    + 4.0 * PI * mid * w,
            ),
            6,
            1,
        ),
    );
    // A plane through the junction circles (the tubes' equators).
    each(
        "stadium_cut_at_junction",
        |c| {
            boolean(
                &stadium(c, shape, RevolveSweep::Full),
                &c.block([-4.0, -4.0, hl], [4.0, 4.0, 3.0]),
                Subtract,
            )
        },
        &want(
            2.0 * PI * mid * (2.0 * r * 2.0 * hl + 0.5 * PI * r * r),
            Some(2.0 * PI * mid * (4.0 * hl + PI * r) + 4.0 * PI * mid * r),
            4,
            1,
        ),
    );
}

#[test]
fn capsule_cut_and_united_across_its_junctions() {
    let (hl, r) = (0.8, 0.6);
    let cyl_v = |h: f64| PI * r * r * h;
    let v = cyl_v(2.0 * hl) + ball(r);
    let s = 2.0 * PI * r * 2.0 * hl + 4.0 * PI * r * r;
    let cap = |h: f64| PI * h * h * (3.0 * r - h) / 3.0;
    // A slab over z ∈ [0.5, 1] crosses the upper junction: a long piece
    // below and a spherical cap of height r − 0.2 above.
    let top = r - 0.2;
    each(
        "capsule_slab",
        |c| {
            boolean(
                &capsule(c, hl, r),
                &c.block([-2.0, -2.0, 0.5], [2.0, 2.0, 1.0]),
                Subtract,
            )
        },
        &solids(
            want(
                cyl_v(hl + 0.5) + 0.5 * ball(r) + cap(top),
                Some(
                    2.0 * PI * r * (hl + 0.5)
                        + 3.0 * PI * r * r
                        + 2.0 * PI * r * top
                        + PI * (r * r - 0.04),
                ),
                5,
                0,
            ),
            2,
        ),
    );
    // A plane through the axis: the meridian circles of the end spheres
    // touch the cylinder where the profile's arcs meet its line.
    each(
        "capsule_axis_plane",
        |c| {
            boolean(
                &capsule(c, hl, r),
                &c.block([-2.0, 0.0, -3.0], [2.0, 2.0, 3.0]),
                Subtract,
            )
        },
        &want(
            0.5 * v,
            Some(0.5 * s + 2.0 * r * 2.0 * hl + PI * r * r),
            4,
            0,
        ),
    );
    // A coaxial cylinder of the same radius over z ∈ [0, 2.5]: coincident
    // supports across the upper junction; the swept faces merge.
    each(
        "capsule_unite_same_radius",
        |c| {
            boolean(
                &capsule(c, hl, r),
                &c.cyl([0.0; 3], [0.0, 0.0, 1.0], r, 2.5),
                Unite,
            )
        },
        &want(
            cyl_v(hl + 2.5) + 0.5 * ball(r),
            Some(2.0 * PI * r * (hl + 2.5) + 3.0 * PI * r * r),
            3,
            0,
        ),
    );
    let big = 0.9;
    each(
        "capsule_unite_wider",
        |c| {
            boolean(
                &capsule(c, hl, r),
                &c.cyl([0.0; 3], [0.0, 0.0, 1.0], big, 2.5),
                Unite,
            )
        },
        &want(
            PI * big * big * 2.5 + cyl_v(hl) + 0.5 * ball(r),
            Some(2.0 * PI * big * 2.5 + 2.0 * PI * big * big + 2.0 * PI * r * hl + PI * r * r),
            5,
            0,
        ),
    );
}

#[test]
fn filleted_block_takes_further_cuts_across_the_fillet() {
    let corner = 0.25 - PI / 16.0;
    let profile = 6.0 - corner;
    let per = 3.0 + 2.0 + 2.5 + 1.5 + PI / 4.0;
    // Block minus a quarter-round cutter along an edge.
    each(
        "fillet",
        filleted,
        &want(4.0 * profile, Some(2.0 * profile + 4.0 * per), 7, 0),
    );
    // A slab across the rounded edge: its faces x = 1, 2 cross both
    // junction rulings.
    each(
        "fillet_slab",
        |c| {
            boolean(
                &filleted(c)?,
                &c.block([1.0, -1.0, -1.0], [2.0, 4.0, 3.0]),
                Subtract,
            )
        },
        &solids(
            want(3.0 * profile, Some(4.0 * profile + 3.0 * per), 14, 0),
            2,
        ),
    );
    // A square hole x ∈ [1.8, 2.2], y ∈ [2.4, 2.9] drilled along z,
    // through the bottom and out through the top face and the fillet,
    // crossing the junction y = 2.5 of the top face and the fillet.
    let q = quarter_disc(0.5, 0.4);
    let wall = 0.2 + 0.6 + q;
    let fillet_cut = 0.5 * (PI / 2.0 - acos(0.8));
    each(
        "fillet_square_hole",
        |c| {
            boolean(
                &filleted(c)?,
                &c.block([1.8, 2.4, -1.0], [2.2, 2.9, 3.0]),
                Subtract,
            )
        },
        &want(
            4.0 * profile - 0.4 * wall,
            Some(
                2.0 * profile + 4.0 * per - 0.4 * (0.5 + 0.1 + fillet_cut)
                    + 2.0 * wall
                    + 0.4 * (2.0 + 1.5 + 0.3),
            ),
            11,
            1,
        ),
    );
    // A round hole through the fillet crosses its cylinder at right angles
    // in an intersection curve. Its depth at `y` is 1.5 + √(r² − (y − 2.5)²).
    let depth = |s: f64| 1.5 + (0.25 - (0.25 + 0.1 * s) * (0.25 + 0.1 * s)).sqrt();
    let n = 4000;
    let removed: f64 = (0..n)
        .map(|k| {
            let (s, c) = kcore::math::sincos(PI * f64::from(k) / f64::from(n));
            2.0 * 0.01 * s * s * depth(c) * PI / f64::from(n)
        })
        .sum();
    each(
        "fillet_round_hole",
        |c| {
            boolean(
                &filleted(c)?,
                &c.cyl([2.0, 2.75, -1.0], [0.0, 0.0, 1.0], 0.1, 4.0),
                Subtract,
            )
        },
        &want(4.0 * profile - removed, None, 8, 1),
    );
}
