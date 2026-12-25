//! Supports tangent at a point that both bounded faces have as a vertex.
//!
//! The corner tool of a ball fillet: the cube `[0, r]³` minus the ball of
//! radius `r` centred at its far corner `(r, r, r)`. The sphere is tangent
//! to the three coordinate planes at cube vertices, which are also the
//! corners of the spherical triangle that survives, so the contact is
//! represented by a vertex of the result. Closed forms: the tool has three
//! squares `r²`, three spandrels `r²(1 − π/4)` and the eighth sphere
//! `πr²/2`, volume `r³(1 − π/6)`; cutting it from a block corner removes
//! that volume and replaces the three corner squares by the curved faces.

use super::revolved::{In, want};
use super::smooth::each;
use crate::boolean::{BoolOp, boolean};
use crate::brep::Brep;
use std::f64::consts::PI;

const R: f64 = 0.5;

fn tool(c: &In) -> Brep {
    let cube = c.block([0.0; 3], [R, R, R]);
    let ball = c.sphere([R, R, R], R);
    boolean(&cube, &ball, BoolOp::Subtract).unwrap_or_else(|e| panic!("tool: refused {e}"))
}

#[test]
fn ball_corner_tool_touches_its_planes_at_vertices() {
    let v = R * R * R * (1.0 - PI / 6.0);
    let skin = 3.0 * R * R * (1.0 - PI / 4.0) + PI * R * R / 2.0;
    each(
        "ball_corner_tool",
        |c| {
            let cube = c.block([0.0; 3], [R, R, R]);
            boolean(&cube, &c.sphere([R, R, R], R), BoolOp::Subtract)
        },
        &want(v, Some(3.0 * R * R + skin), 7, 0),
    );
    // Block [0, 2] × [0, 1.5] × [0, 1]: volume 3, area 13.
    each(
        "block_corner_rounded",
        |c| {
            boolean(
                &c.block([0.0; 3], [2.0, 1.5, 1.0]),
                &tool(c),
                BoolOp::Subtract,
            )
        },
        &want(3.0 - v, Some(13.0 - 3.0 * R * R + skin), 10, 0),
    );
    // Putting the tool back restores the block, with maximal faces.
    each(
        "block_corner_restored",
        |c| {
            let t = tool(c);
            let cut = boolean(&c.block([0.0; 3], [2.0, 1.5, 1.0]), &t, BoolOp::Subtract)?;
            boolean(&cut, &t, BoolOp::Unite)
        },
        &want(3.0, Some(13.0), 6, 0),
    );
}
