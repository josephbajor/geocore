//! Cases a differential campaign against OpenCascade found, against closed
//! forms: shells over open faces inside a pocket or a step, cones offset
//! past their apex, and faces moved beside fillets.

use kcore::math::{cos, sin};

use super::tests::{PI, faces_where, facing, frames, polygon};
use super::tests_vanish::{assert_solid, block_at, block_edges, edges_where, rounded_box, wall};
use super::*;
use crate::blend::{EdgeBlend, blend_edges};
use crate::boolean::{BoolOp, boolean};
use crate::brep::{BrepCurve, BrepSurface};
use crate::build::{self, Profile};
use crate::resurface::{draft_faces, move_faces};
use crate::ssi::solids::{BORES, Bore, bored_shaft, placements};
use crate::transform::Transform;

fn tan(a: f64) -> f64 {
    sin(a) / cos(a)
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    boolean(a, b, BoolOp::Subtract).unwrap()
}

/// The faces on cones, or on cylinders.
fn side(brep: &Brep, cone: bool) -> Vec<FaceIx> {
    faces_where(brep, |s| match s {
        BrepSurface::Cone(_) => cone,
        BrepSurface::Cylinder(_) => !cone,
        _ => false,
    })
}

#[test]
fn a_cavity_stops_at_an_open_face_inside_the_outline() {
    for frame in frames() {
        // The open face is a pocket's floor: the walls around the pocket
        // keep their thickness above it.
        let block = block_at(&frame, [-20.0, -20.0, -10.0], [20.0, 20.0, 10.0]);
        let tool = block_at(&frame, [-10.0, -10.0, 2.0], [10.0, 10.0, 18.0]);
        let pocket = cut(&block, &tool);
        let floor = wall(&pocket, &frame, frame.z(), 2.0);
        let tray = shell(&pocket, &[floor], 2.0).unwrap();
        assert_solid(&tray, 11520.0, "open pocket floor");
        // The tread of a step.
        let outer = [
            (0.0, 0.0),
            (40.0, 0.0),
            (40.0, 10.0),
            (20.0, 10.0),
            (20.0, 20.0),
            (0.0, 20.0),
        ];
        let outer = polygon(&outer);
        let holes = Vec::new();
        let step = build::extrude_profile(&frame, &Profile { outer, holes }, 30.0).unwrap();
        let tread = wall(&step, &frame, frame.y(), 10.0);
        assert_solid(&shell(&step, &[tread], 2.0).unwrap(), 7184.0, "open tread");
        // An open curved face: the bore of a tube, and the side of a rod.
        let rod = build::cylinder(&frame, 5.0, 12.0).unwrap();
        let bore = build::cylinder(
            &frame.with_origin(frame.point_at(0.0, 0.0, -1.0)),
            2.0,
            14.0,
        );
        let tube = cut(&rod, &bore.unwrap());
        let inner = side(&tube, false)
            .into_iter()
            .find(|&f| matches!(tube.surfaces[tube.faces[f.0].surface.0], BrepSurface::Cylinder(c) if c.radius() < 3.0))
            .unwrap();
        let open = shell(&tube, &[inner], 1.0).unwrap();
        assert_solid(&open, PI * (21.0 * 12.0 - 12.0 * 10.0), "open bore");
    }
}

#[test]
fn a_cone_offset_past_its_apex_is_refused_or_gone() {
    for frame in frames() {
        let cone = build::cone(&frame, 3.0, 2.0, 8.0).unwrap();
        let side_of = side(&cone, true);
        let slant = 65.0_f64.sqrt() / 8.0;
        for d in [-1.0, -1.9, 1.5] {
            let (a, b) = (3.0 + d * slant, 2.0 + d * slant);
            let out = offset_faces(&cone, &[(side_of[0], d)]).unwrap();
            assert_solid(&out, 8.0 * PI / 3.0 * (a * a + a * b + b * b), "frustum");
        }
        for d in [-2.5, -2.95, -3.5, -4.0, -30.0] {
            let got = offset_faces(&cone, &[(side_of[0], d)]);
            assert!(
                matches!(got, Err(OffsetError::ApexInFace { .. })),
                "{d}: {got:?}"
            );
        }

        // A tapered pocket is narrowed until nothing of it is left.
        let block = block_at(&frame, [-20.0, -20.0, -10.0], [20.0, 20.0, 10.0]);
        let at = frame.with_origin(frame.point_at(0.0, 0.0, 2.0));
        let pocket = cut(&block, &build::cone(&at, 2.0, 3.0, 8.0).unwrap());
        let volume = 32000.0 - 8.0 * PI / 3.0 * 19.0;
        assert_solid(&pocket, volume, "tapered pocket");
        let wall = side(&pocket, true);
        assert_solid(
            &offset_faces(&pocket, &[(wall[0], 5.0)]).unwrap(),
            32000.0,
            "filled",
        );
        let solid = shell_outward(&pocket, &[], 4.0).unwrap();
        assert_solid(
            &solid,
            48.0 * 48.0 * 28.0 - volume,
            "around a tapered pocket",
        );
        let tray = shell(&pocket, &[], 1.0).unwrap();
        let (a, b) = (2.0 - 0.125 + slant, 3.0 - 0.125 + slant);
        let inner = 38.0 * 38.0 * 18.0 - 8.0 * PI / 3.0 * (a * a + a * b + b * b);
        assert_solid(&tray, volume - inner, "inside a tapered pocket");
    }
}

/// A rod of radius `r`, height `h`, its top rim rounded by `f`.
fn rimmed(r: f64, h: f64, f: f64) -> f64 {
    let c = r - f;
    PI * r * r * (h - f) + PI * (c * c * f + 0.5 * PI * c * f * f + 2.0 / 3.0 * f * f * f)
}

#[test]
fn a_wall_moves_and_its_fillets_roll_along() {
    let [l, w, h] = [4.0, 3.0, 2.0];
    let r = 0.4;
    for frame in frames() {
        let block = build::block(&frame, [l, w, h]).unwrap();
        for which in ["uprights", "all but top", "all"] {
            let blend = EdgeBlend::Fillet { radius: r };
            let solid = blend_edges(&block, &block_edges(&block, &frame, which), blend).unwrap();
            let (x, y, z) = (
                facing(&solid, frame.x()),
                facing(&solid, -frame.y()),
                facing(&solid, frame.z()),
            );
            for (moves, size) in [
                (vec![(x, 0.7)], [l + 0.7, w, h]),
                (vec![(x, -1.1)], [l - 1.1, w, h]),
                (vec![(x, 0.3), (y, -0.2)], [l + 0.3, w - 0.2, h]),
                (vec![(z, 0.5), (y, 0.2)], [l, w + 0.2, h + 0.5]),
            ] {
                let out = offset_faces(&solid, &moves)
                    .unwrap_or_else(|e| panic!("{which} {moves:?}: {e}"));
                assert_solid(&out, rounded_box(size, which, r), which);
                assert_eq!(out.faces.len(), solid.faces.len());
            }
            let shift = Transform::translation(frame.x() * 0.6).unwrap();
            let out = move_faces(&solid, &[x], &shift).unwrap();
            assert_solid(&out, rounded_box([l + 0.6, w, h], which, r), which);
            // Walls closer than two radii use up the flat between two
            // fillets, which then meet in a ridge.
            if which == "uprights" {
                let got = offset_faces(&solid, &[(x, -3.3)]);
                let half = 0.35;
                let s = r - half;
                let part = |s: f64| {
                    0.5 * (s * (r * r - s * s).sqrt()
                        + r * r * kcore::math::atan2(s, (r * r - s * s).sqrt()))
                };
                let area = 4.0 * (half * (0.5 * w - r) + part(r) - part(s));
                assert_solid(&got.unwrap(), area * h, "ridge");
            }
        }
    }
}

#[test]
fn a_rim_fillet_follows_side_and_cap() {
    let (r, h, f) = (2.0, 3.0, 0.5);
    for frame in frames() {
        let rod = build::cylinder(&frame, r, h).unwrap();
        let rim = edges_where(&rod, &frame, |p, _| p.z > 1.0);
        let rod = blend_edges(&rod, &rim, EdgeBlend::Fillet { radius: f }).unwrap();
        assert_solid(&rod, rimmed(r, h, f), "rimmed rod");
        let (round, top) = (side(&rod, false)[0], facing(&rod, frame.z()));
        for (d, e) in [(0.4, 0.0), (-0.6, 0.0), (0.0, 0.8), (0.3, -1.0)] {
            let moves: Vec<_> = [(round, d), (top, e)]
                .into_iter()
                .filter(|m| m.1 != 0.0)
                .collect();
            let out = offset_faces(&rod, &moves).unwrap();
            assert_solid(&out, rimmed(r + d, h + e, f), "moved rim");
        }
        // Drafted, the ball rolls between a cone and the cap. Its centre
        // keeps the distance f from both; the profile is a line up to the
        // contact and an arc from there.
        let neutral = kgeom::surface::Plane::new(frame);
        for angle in [0.2, -0.15] {
            let out = draft_faces(&rod, &[round], frame.z(), &neutral, angle).unwrap();
            let (s, c) = (sin(angle), cos(angle));
            let zc = h - f;
            let rc = r - zc * tan(angle) - f / c;
            let z1 = zc + f * s;
            let r1 = r - z1 * tan(angle);
            let below = PI / 3.0 * z1 * (r * r + r * r1 + r1 * r1);
            // ∫ (rc + f cos t)² f cos t dt from the contact to the top.
            let term = |t: f64| {
                let (st, ct) = (sin(t), cos(t));
                rc * rc * st
                    + 2.0 * rc * f * 0.5 * (t + st * ct)
                    + f * f * (st - st * st * st / 3.0)
            };
            let above = PI * f * (term(0.5 * PI) - term(angle));
            assert_solid(&out, below + above, "drafted rim");
        }
    }
}

/// Shells of a cross-drilled shaft: the solid less the fixture rebuilt
/// around the wall. The Boolean engine refuses operands with edges on
/// intersection curves; once it does not, the volume is the one here.
#[test]
fn shells_of_a_cross_drilled_shaft_are_refused_or_right() {
    for place in placements() {
        let (name, bore) = BORES[0];
        let solid = bored_shaft(name, &place, bore);
        let t = 0.1;
        let (shaft, half) = (bore.shaft - t, bore.half - t);
        let radius = bore.radius + t;
        let inner = bored_shaft(
            name,
            &place,
            Bore {
                shaft,
                half,
                radius,
                ..bore
            },
        );
        let closed = solid.mass.volume - inner.mass.volume;
        // An open cap stays, and the cavity ends in it.
        let open = closed - PI * shaft * shaft * t;
        for (faces, volume) in [(vec![], closed), (vec![FaceIx(1)], open)] {
            match shell(&solid.brep, &faces, t) {
                Ok(wall) => assert_solid(&wall, volume, "shell of a drilled shaft"),
                Err(refusal) => assert!(matches!(refusal, OffsetError::Boolean(_)), "{refusal:?}"),
            }
        }
    }
}

/// A hole that crosses the outline of its plate needs vertices the plate
/// does not have; one wholly outside is refused all the same.
#[test]
fn a_hole_moved_out_through_a_wall_is_refused() {
    for frame in frames() {
        let block = block_at(&frame, [-20.0, -20.0, -10.0], [20.0, 20.0, 10.0]);
        let below = frame.with_origin(frame.point_at(0.0, 0.0, -20.0));
        let holed = cut(&block, &build::cylinder(&below, 3.0, 40.0).unwrap());
        for x in [18.0, 40.0] {
            let out = Transform::translation(frame.x() * x).unwrap();
            let got = move_faces(&holed, &side(&holed, false), &out);
            assert!(
                matches!(got, Err(OffsetError::BoundaryCrosses { .. })),
                "{got:?}"
            );
        }
    }
}

/// Both rims of a cylinder start on one ruling, moved or not.
#[test]
fn a_moved_rim_keeps_its_start() {
    for frame in frames() {
        let rod = build::cylinder(&frame, 10.0, 20.0).unwrap();
        let top = facing(&rod, frame.z());
        let round = side(&rod, false)[0];
        for moves in [
            vec![(top, 2.0)],
            vec![(round, 1.0)],
            vec![(top, -3.0), (round, -1.0)],
        ] {
            let out = offset_faces(&rod, &moves).unwrap();
            let starts = out.curves.iter().map(|c| match c {
                BrepCurve::Circle(c) => c.frame().x(),
                _ => panic!("a rim"),
            });
            for (x, old) in starts.zip(&rod.curves) {
                let BrepCurve::Circle(old) = old else {
                    panic!("a rim")
                };
                assert!(x.dist(old.frame().x()) < 1e-12, "{moves:?}");
            }
        }
    }
}
