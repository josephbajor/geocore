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
