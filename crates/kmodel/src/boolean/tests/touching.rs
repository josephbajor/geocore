//! Operands that only touch tangentially, against closed forms.
//!
//! External contact (at a point or along a curve, no shared volume):
//! intersection is empty, difference leaves `A`, union is both solids side
//! by side (they share no edge, so the set is valid). Internal contact (one
//! operand inside the other, touching its boundary): union and intersection
//! are the larger and the smaller operand; the difference would be a cavity
//! or pocket touching the skin, which is non-manifold and refused.

use super::revolved::{In, ball, frames, want};
use super::smooth::{each, solids};
use crate::boolean::{BoolOp, BooleanError, boolean};
use crate::brep::Brep;
use BoolOp::{Intersect, Subtract, Unite};
use std::f64::consts::PI;

fn empty(name: &str, r: &Result<Brep, BooleanError>) {
    match r {
        Ok(b) => assert!(
            b.faces.is_empty() && b.solids.is_empty(),
            "{name}: not empty"
        ),
        Err(e) => panic!("{name}: refused {e}"),
    }
}

fn refused_nonmanifold(name: &str, r: &Result<Brep, BooleanError>) {
    assert!(
        matches!(r, Err(BooleanError::NonManifoldResult { .. })),
        "{name}: {r:?}"
    );
}

type Pair = fn(&In) -> (Brep, Brep);

/// A case: name, operands, then volume, area and faces of each operand.
type Case = (&'static str, Pair, f64, f64, usize, f64, f64, usize);

#[test]
fn external_contacts_leave_two_solids() {
    let sv = ball(1.0);
    let sa = 4.0 * PI;
    // (name, operands, |A|, area A, faces A, |B|, area B, faces B)
    let cases: [Case; 4] = [
        (
            "sphere_on_block",
            |c| {
                (
                    c.sphere([0.0; 3], 1.0),
                    c.block([-2.0, -2.0, 1.0], [2.0, 2.0, 2.0]),
                )
            },
            sv,
            sa,
            1,
            16.0,
            2.0 * 16.0 + 4.0 * 4.0,
            6,
        ),
        (
            "spheres",
            |c| (c.sphere([0.0; 3], 1.0), c.sphere([2.0, 0.0, 0.0], 1.0)),
            sv,
            sa,
            1,
            sv,
            sa,
            1,
        ),
        (
            "cylinder_on_block",
            |c| {
                (
                    c.cyl([0.0; 3], [0.0, 0.0, 1.0], 1.0, 2.0),
                    c.block([1.0, -2.0, 0.5], [2.0, 2.0, 1.5]),
                )
            },
            2.0 * PI,
            2.0 * PI + 4.0 * PI,
            3,
            4.0,
            2.0 * (4.0 + 1.0 + 4.0),
            6,
        ),
        (
            "cylinders",
            |c| {
                (
                    c.cyl([0.0; 3], [0.0, 0.0, 1.0], 1.0, 2.0),
                    c.cyl([1.5, 0.0, 0.5], [0.0, 0.0, 1.0], 0.5, 1.0),
                )
            },
            2.0 * PI,
            6.0 * PI,
            3,
            0.25 * PI,
            0.5 * PI + PI,
            3,
        ),
    ];
    for (name, ops, va, aa, fa, vb, ab, fb) in cases {
        each(
            &format!("{name}_unite"),
            |c| {
                let (a, b) = ops(c);
                boolean(&a, &b, Unite)
            },
            &solids(want(va + vb, Some(aa + ab), fa + fb, 0), 2),
        );
        each(
            &format!("{name}_subtract"),
            |c| {
                let (a, b) = ops(c);
                boolean(&a, &b, Subtract)
            },
            &want(va, Some(aa), fa, 0),
        );
        for (fname, f) in frames() {
            let (a, b) = ops(&In(f));
            empty(
                &format!("{name}_intersect/{fname}"),
                &boolean(&a, &b, Intersect),
            );
        }
    }
}

#[test]
fn internal_contacts_refuse_only_the_pocket() {
    let sv = ball(1.0);
    let sa = 4.0 * PI;
    // (name, outer, inner, |outer|, area outer, faces outer, |inner|, area
    // inner, faces inner)
    let cases: [Case; 3] = [
        (
            "sphere_under_block_face",
            |c| {
                (
                    c.block([-2.0, -2.0, -2.0], [2.0, 2.0, 1.0]),
                    c.sphere([0.0; 3], 1.0),
                )
            },
            48.0,
            2.0 * 16.0 + 4.0 * 12.0,
            6,
            sv,
            sa,
            1,
        ),
        (
            "sphere_in_sphere",
            |c| (c.sphere([0.0; 3], 2.0), c.sphere([1.0, 0.0, 0.0], 1.0)),
            ball(2.0),
            16.0 * PI,
            1,
            sv,
            sa,
            1,
        ),
        (
            "cylinder_in_cylinder",
            |c| {
                (
                    c.cyl([0.0; 3], [0.0, 0.0, 1.0], 1.0, 2.0),
                    c.cyl([0.5, 0.0, 0.5], [0.0, 0.0, 1.0], 0.5, 1.0),
                )
            },
            2.0 * PI,
            6.0 * PI,
            3,
            0.25 * PI,
            1.5 * PI,
            3,
        ),
    ];
    for (name, ops, vo, ao, fo, vi, ai, fi) in cases {
        each(
            &format!("{name}_unite"),
            |c| {
                let (a, b) = ops(c);
                boolean(&a, &b, Unite)
            },
            &want(vo, Some(ao), fo, 0),
        );
        each(
            &format!("{name}_intersect"),
            |c| {
                let (a, b) = ops(c);
                boolean(&a, &b, Intersect)
            },
            &want(vi, Some(ai), fi, 0),
        );
        // The inner operand subtracted from the outer: a cavity touching
        // the skin. The outer from the inner: nothing is left.
        for (fname, f) in frames() {
            let (a, b) = ops(&In(f));
            refused_nonmanifold(
                &format!("{name}_subtract/{fname}"),
                &boolean(&a, &b, Subtract),
            );
            empty(
                &format!("{name}_reverse_subtract/{fname}"),
                &boolean(&b, &a, Subtract),
            );
        }
    }
    // A pocket through the outer cylinder touching its wall along a ruling.
    for (fname, f) in frames() {
        let c = In(f);
        refused_nonmanifold(
            &format!("through_pocket/{fname}"),
            &boolean(
                &c.cyl([0.0; 3], [0.0, 0.0, 1.0], 1.0, 2.0),
                &c.cyl([0.5, 0.0, -1.0], [0.0, 0.0, 1.0], 0.5, 4.0),
                Subtract,
            ),
        );
    }
}

fn ring(big: f64, small: f64) -> f64 {
    2.0 * PI * PI * big * small * small
}

fn ring_skin(big: f64, small: f64) -> f64 {
    4.0 * PI * PI * big * small
}

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// A block `4 × 4 × 2` with a bore of radius 1 along z.
fn bored(c: &In) -> Brep {
    boolean(
        &c.block([-2.0, -2.0, -1.0], [2.0, 2.0, 1.0]),
        &c.cyl([0.0, 0.0, -2.0], UP, 1.0, 4.0),
        Subtract,
    )
    .unwrap()
}

/// Faces touching along a whole circle from outside: a torus on a shaft
/// (inner equator), a torus in a bore (outer equator), a ball in a bore of
/// its own radius.
#[test]
fn circle_contacts_leave_two_solids() {
    let bv = 32.0 - 2.0 * PI;
    let ba = 32.0 - 2.0 * PI + 32.0 + 4.0 * PI;
    let cases: [Case; 3] = [
        (
            "torus_on_shaft",
            |c| {
                (
                    c.cyl([0.0, 0.0, -1.0], UP, 1.0, 2.0),
                    c.torus([0.0, 0.0, 0.1], UP, 1.25, 0.25),
                )
            },
            2.0 * PI,
            6.0 * PI,
            3,
            ring(1.25, 0.25),
            ring_skin(1.25, 0.25),
            1,
        ),
        (
            "torus_in_bore",
            |c| (bored(c), c.torus([0.0, 0.0, 0.1], UP, 0.75, 0.25)),
            bv,
            ba,
            7,
            ring(0.75, 0.25),
            ring_skin(0.75, 0.25),
            1,
        ),
        (
            "ball_in_bore",
            |c| (bored(c), c.sphere([0.0, 0.0, 0.1], 1.0)),
            bv,
            ba,
            7,
            ball(1.0),
            4.0 * PI,
            1,
        ),
    ];
    for (name, ops, va, aa, fa, vb, ab, fb) in cases {
        // The bored block has one handle. The Euler count takes a face
        // without edges for a sphere, so a whole torus counts none.
        let genus = i64::from(fa == 7);
        each(
            &format!("{name}_unite"),
            |c| {
                let (a, b) = ops(c);
                boolean(&a, &b, Unite)
            },
            &solids(want(va + vb, Some(aa + ab), fa + fb, genus), 2),
        );
        each(
            &format!("{name}_subtract"),
            |c| {
                let (a, b) = ops(c);
                boolean(&a, &b, Subtract)
            },
            &want(va, Some(aa), fa, genus),
        );
        for (fname, f) in frames() {
            let (a, b) = ops(&In(f));
            empty(
                &format!("{name}_intersect/{fname}"),
                &boolean(&a, &b, Intersect),
            );
        }
    }
}

/// The same contacts from inside: union and intersection are the outer and
/// the inner operand; the difference touches itself along the circle.
#[test]
fn circle_contacts_from_inside_refuse_only_the_pocket() {
    let cases: [Case; 2] = [
        (
            "torus_in_shaft",
            |c| {
                (
                    c.cyl([0.0, 0.0, -1.0], UP, 1.0, 2.0),
                    c.torus([0.0, 0.0, 0.1], UP, 0.75, 0.25),
                )
            },
            2.0 * PI,
            6.0 * PI,
            3,
            ring(0.75, 0.25),
            ring_skin(0.75, 0.25),
            1,
        ),
        (
            "ball_in_shaft",
            |c| {
                (
                    c.cyl([0.0, 0.0, -2.0], UP, 1.0, 4.0),
                    c.sphere([0.0, 0.0, 0.1], 1.0),
                )
            },
            4.0 * PI,
            10.0 * PI,
            3,
            ball(1.0),
            4.0 * PI,
            1,
        ),
    ];
    for (name, ops, vo, ao, fo, vi, ai, fi) in cases {
        each(
            &format!("{name}_unite"),
            |c| {
                let (a, b) = ops(c);
                boolean(&a, &b, Unite)
            },
            &want(vo, Some(ao), fo, 0),
        );
        each(
            &format!("{name}_intersect"),
            |c| {
                let (a, b) = ops(c);
                boolean(&a, &b, Intersect)
            },
            &want(vi, Some(ai), fi, 0),
        );
        for (fname, f) in frames() {
            let (a, b) = ops(&In(f));
            refused_nonmanifold(
                &format!("{name}_subtract/{fname}"),
                &boolean(&a, &b, Subtract),
            );
            empty(
                &format!("{name}_reverse_subtract/{fname}"),
                &boolean(&b, &a, Subtract),
            );
        }
    }
}

/// A cone seated in a countersink of its own angle shares a face with it:
/// united they fill the block, and the plug subtracts nothing.
#[test]
fn a_cone_in_its_countersink_is_a_face_contact() {
    let cone_v = PI * (1.0 + 0.5 + 0.25) / 3.0;
    let slant = PI * 1.5 * 1.25f64.sqrt();
    let plug = |c: &In| c.cone([0.0; 3], UP, 0.5, 1.0, 1.0);
    let sunk = |c: &In| {
        boolean(
            &c.block([-2.0, -2.0, -1.0], [2.0, 2.0, 1.0]),
            &plug(c),
            Subtract,
        )
        .unwrap()
    };
    let (v, a) = (32.0 - cone_v, 64.0 - PI + 0.25 * PI + slant);
    each("sunk", |c| Ok(sunk(c)), &want(v, Some(a), 8, 0));
    each(
        "plugged",
        |c| boolean(&sunk(c), &plug(c), Unite),
        &want(32.0, Some(64.0), 6, 0),
    );
    each(
        "unplugged",
        |c| boolean(&sunk(c), &plug(c), Subtract),
        &want(v, Some(a), 8, 0),
    );
    for (fname, f) in frames() {
        let c = In(f);
        empty(
            &format!("plug_intersect/{fname}"),
            &boolean(&sunk(&c), &plug(&c), Intersect),
        );
    }
}
