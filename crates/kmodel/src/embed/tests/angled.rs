//! Faces that meet at an angle in a curved edge which no plane runs beside,
//! on carriers whose intersection is not available: the end of a bent rod
//! with a conical recess that starts at its very rim. Both the torus and the
//! cone lie behind the rim.

use super::random::Lcg;
use super::*;
use crate::brep::{BrepCurve, BrepEdge, BrepFace, BrepLoop, CurveIx, EdgeSpan, EdgeUse, SurfaceIx};
use crate::build::sweep_profile;
use crate::check::check_orientation;
use kcore::math::{atan2, sincos};
use kgeom::curve::Circle;
use kgeom::surface::{Cone, Plane};
use ktopo::entity::Sense;

const ROD: f64 = 0.5;
const BEND: f64 = 1.5;

/// A rod of radius [`ROD`] bent about the `y` axis, from the plane `z = 0`
/// upward, with the recess in its lower end: `depth` deep, with a flat floor
/// of radius `floor`. The rod's axis starts in the origin and bends toward
/// `+x`.
fn recessed(depth: f64, floor: f64) -> Brep {
    let disc = profile(circle(0.0, 0.0, ROD), vec![]);
    let bend = PathPiece::Arc {
        radius: BEND,
        angle: 1.4,
        toward: Vec2::new(1.0, 0.0),
    };
    let mut out = sweep_profile(&Frame::world(), &disc, &[bend]).unwrap();
    let up = v3(0.0, 0.0, 1.0);
    let cap = plane_at(&out, v3(0.0, 0.0, 0.0), -up);
    let rim = out.faces[cap.0].loops[0].uses[0];
    let at = Frame::world().with_origin(up * depth);
    out.curves
        .push(BrepCurve::Circle(Circle::new(at, floor).unwrap()));
    out.edges.push(BrepEdge {
        curve: CurveIx(out.curves.len() - 1),
        span: EdgeSpan::Ring,
        sources: Vec::new(),
    });
    let ring = EdgeIx(out.edges.len() - 1);
    // The cone opens downward.
    let down = Frame::new(up * depth, -up, v3(1.0, 0.0, 0.0)).unwrap();
    let cone = Cone::new(down, floor, atan2(ROD - floor, depth)).unwrap();
    out.surfaces.push(BrepSurface::Cone(cone));
    out.surfaces.push(BrepSurface::Plane(Plane::new(at)));
    let lone = |edge, sense| BrepLoop {
        uses: vec![EdgeUse { edge, sense }],
    };
    let first = out.surfaces.len() - 2;
    let face = &mut out.faces[cap.0];
    face.surface = SurfaceIx(first);
    face.sense = Sense::Reversed;
    face.loops = vec![BrepLoop { uses: vec![rim] }, lone(ring, Sense::Forward)];
    // The floor looks down.
    out.faces.push(BrepFace {
        surface: SurfaceIx(first + 1),
        sense: Sense::Reversed,
        loops: vec![lone(ring, Sense::Reversed)],
        sources: Vec::new(),
    });
    let new = FaceIx(out.faces.len() - 1);
    out.solids[0].outer.faces.push(new);
    out
}

/// Depth of a point under the side of the rod.
fn cover(p: Vec3) -> f64 {
    let across = ((p.x - BEND).powi(2) + p.z * p.z).sqrt() - BEND;
    ROD - (across * across + p.y * p.y).sqrt()
}

/// Least cover over the recess, away from the rim, over a fine grid.
fn least_cover(depth: f64, floor: f64) -> f64 {
    let mut least = f64::INFINITY;
    for i in 20..=400 {
        let share = f64::from(i) / 400.0;
        let r = ROD + (floor - ROD) * share;
        for k in 0..=180 {
            let (s, c) = sincos(core::f64::consts::PI * f64::from(k) / 180.0);
            least = least.min(cover(v3(r * c, r * s, depth * share)));
        }
    }
    least
}

#[test]
fn a_recess_from_the_rim_of_a_bent_rod_is_decided() {
    let mut r = Lcg::new(36);
    let (mut clear, mut broken) = (0, 0);
    for round in 0..24 {
        let (depth, floor) = (r.within(0.2, 1.2), r.within(0.05, 0.47));
        let least = least_cover(depth, floor);
        if least.abs() < 1e-4 {
            continue;
        }
        let place = &placements()[round % 2];
        let form = transform(&recessed(depth, floor), place).unwrap();
        let what = format!("{round}: {depth} {floor} {least}");
        match check(&form) {
            Ok(()) => {
                assert!(least > 0.0, "{what}");
                check_orientation(&form, Tolerances::default()).unwrap();
                clear += 1;
            }
            Err(EmbedError::Violation(v)) => {
                assert!(least < 0.0, "{what}: {v:?}");
                let p = place.inverse().unwrap().point(v.at);
                assert!(near(cover(p), 0.0) && p.z > 0.0, "{what}: {v:?}");
                broken += 1;
            }
            other => panic!("{what}: {other:?}"),
        }
    }
    assert_eq!((clear, broken), (17, 7));
}
