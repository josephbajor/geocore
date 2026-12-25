//! Blend tools at tangent-continuous junctions.

use super::fixtures::*;
use super::revolved::{In, frames};
use super::smooth::{about_z, arc, line, rounded};
use crate::boolean::{BoolOp, BooleanError, boolean};
use crate::brep::Brep;
use crate::build::{Profile, ProfileSegment, RevolveSweep, extrude_profile, revolve_profile};
use std::f64::consts::PI;

/// Sketch frame of the meridian half plane at `angle` about the vertical
/// axis through local `(x, y)`: sketch `(x, y)` are `(ρ, z)`.
fn meridian_at(c: &In, x: f64, y: f64, angle: f64) -> kgeom::frame::Frame {
    let (s, co) = kcore::math::sincos(angle);
    frame(c.p(x, y, 0.0), c.d(s, -co, 0.0), c.d(co, s, 0.0))
}

fn part(c: &In) -> Brep {
    rounded(c, (2.0, 1.5, 0.6), -1.0, 2.0)
}

/// Quarter-turn tool about the corner axis `(x, y)` from `angle`.
fn corner_tool(c: &In, x: f64, y: f64, angle: f64, outer: Vec<ProfileSegment>) -> Brep {
    let p = Profile {
        outer,
        holes: vec![],
    };
    revolve_profile(
        &meridian_at(c, x, y, angle),
        &p,
        about_z(),
        RevolveSweep::Angle(0.5 * PI),
    )
    .unwrap()
}

/// The blend profile at a convex edge in coordinates `(u, z)` with the
/// edge at `(u0, 1)` and material at `u < u0`, `z < 1`: a chamfer
/// triangle, or the fillet spandrel between the corner and the arc of
/// radius `d`.
fn blend(u0: f64, d: f64, fillet: bool) -> Vec<ProfileSegment> {
    if fillet {
        vec![
            line(u0 - d, 1.0),
            arc(u0, 1.0 - d, (u0 - d, 1.0 - d), false),
            line(u0, 1.0),
        ]
    } else {
        vec![line(u0 - d, 1.0), line(u0, 1.0 - d), line(u0, 1.0)]
    }
}

/// Tool along the straight top edge of the wall with outward normal at
/// angle `phi`, offset `w` from the axis, half length `l`.
fn side_tool(c: &In, phi: f64, w: f64, l: f64, profile: Vec<ProfileSegment>) -> Brep {
    let (s, co) = kcore::math::sincos(phi);
    // Sketch x along the outward normal, sketch y along z, extruded along
    // the edge.
    let e = [s, -co];
    let sk = frame(
        c.p(co * w - e[0] * l, s * w - e[1] * l, 0.0),
        c.d(e[0], e[1], 0.0),
        c.d(co, s, 0.0),
    );
    extrude_profile(
        &sk,
        &Profile {
            outer: profile,
            holes: vec![],
        },
        2.0 * l,
    )
    .unwrap()
}

/// Corner centres of the part's top loop with the angle where each corner
/// arc starts (counter-clockwise quarter turns), in loop order after the
/// side with the same index.
const CORNERS: [(f64, f64, f64); 4] = [
    (1.4, -0.9, 1.5 * PI),
    (1.4, 0.9, 0.0),
    (-1.4, 0.9, 0.5 * PI),
    (-1.4, -0.9, PI),
];
/// Sides of the top loop: outward normal angle, offset, half length.
const SIDES: [(f64, f64, f64); 4] = [
    (-0.5 * PI, 1.5, 1.4),
    (0.0, 2.0, 0.9),
    (0.5 * PI, 1.5, 1.4),
    (PI, 2.0, 0.9),
];

fn removed(c: &In, r: &Result<Brep, BooleanError>, name: &str) -> f64 {
    let b = r.as_ref().unwrap_or_else(|e| panic!("{name}: refused {e}"));
    crate::check::check_brep(b, kcore::tolerance::Tolerances::default())
        .unwrap_or_else(|e| panic!("{name}: check_brep {e:?}"));
    crate::boolean::validate::validate(b).unwrap_or_else(|e| panic!("{name}: {e:?}"));
    assert_eq!(b.solids.len(), 1, "{name}");
    crate::measure::volume(&part(c)).unwrap() - crate::measure::volume(b).unwrap()
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-10 * b.abs().max(1.0)
}

/// A blend tool touching the part's walls only at vertices of its own: the
/// supports meet in a hyperbola (plane × cone) or a quartic (crossing
/// cylinders), but the faces share no curve.
#[test]
fn blend_tools_touching_walls_at_vertices() {
    for (fname, f) in frames() {
        let c = In(f);
        // Chamfer triangle turned about the corner axis: its cone touches
        // the walls at the two ends of its base arc.
        let a = corner_tool(&c, -1.4, -0.9, PI, blend(0.6, 0.2, false));
        let r = boolean(&part(&c), &a, BoolOp::Subtract);
        let want = 0.5 * PI * 0.02 * (0.6 - 0.2 / 3.0);
        let got = removed(&c, &r, &format!("{fname}/cone"));
        assert!(close(got, want), "{fname}/cone: {got} vs {want}");
        assert_eq!(r.unwrap().faces.len(), 13, "{fname}/cone");
        // Fillet spandrel along the edge y = −1.5: its cylinder touches the
        // corner cylinders at one vertex at each end.
        let b = side_tool(&c, -0.5 * PI, 1.5, 1.4, blend(0.0, 0.2, true));
        let r = boolean(&part(&c), &b, BoolOp::Subtract);
        let want = 2.8 * 0.04 * (1.0 - PI / 4.0);
        let got = removed(&c, &r, &format!("{fname}/cylinder"));
        assert!(close(got, want), "{fname}/cylinder: {got} vs {want}");
        assert_eq!(r.unwrap().faces.len(), 13, "{fname}/cylinder");
    }
}

/// The whole top loop chamfered and filleted by eight tools subtracted in
/// loop order; consecutive fillet faces (cylinder, torus) join
/// tangentially.
#[test]
fn top_loop_blended_by_a_chain_of_tools() {
    let d = 0.2;
    let straight = 2.0 * (4.0 - 1.2) + 2.0 * (3.0 - 1.2);
    let chamfer = 0.5 * d * d * straight + 4.0 * 0.5 * PI * 0.5 * d * d * (0.6 - d / 3.0);
    let a = (1.0 - PI / 4.0) * d * d;
    let moment = d * d * (0.6 - d / 2.0) - (PI * d * d / 4.0) * (0.6 - d + 4.0 * d / (3.0 * PI));
    let fillet = a * straight + 4.0 * 0.5 * PI * moment;
    for (fname, f) in frames() {
        let c = In(f);
        for (kind, is_fillet, want) in [("chamfer", false, chamfer), ("fillet", true, fillet)] {
            let mut body = Ok(part(&c));
            for k in 0..4 {
                let (phi, w, l) = SIDES[k];
                let (x, y, start) = CORNERS[k];
                let side = side_tool(&c, phi, w, l, blend(0.0, d, is_fillet));
                let corner = corner_tool(&c, x, y, start, blend(0.6, d, is_fillet));
                body = body.and_then(|b| boolean(&b, &side, BoolOp::Subtract));
                body = body.and_then(|b| boolean(&b, &corner, BoolOp::Subtract));
            }
            let name = format!("{fname}/{kind}");
            let got = removed(&c, &body, &name);
            assert!(close(got, want), "{name}: {got} vs {want}");
            assert_eq!(body.unwrap().faces.len(), 18, "{name}");
        }
    }
}
