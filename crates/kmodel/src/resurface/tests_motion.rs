//! Moved and replaced faces against closed forms.

use kcore::math::{atan2, cos};
use kgeom::frame::Frame;
use kgeom::surface::{Cylinder, Plane, Sphere};
use kgeom::vec::{Point2, Vec3};

use super::tests::{
    PI, assert_result, close, drilled_plate, faces_where, facing, facing_all, frames, line,
    plane_normal, polygon,
};
use super::*;
use crate::boolean::{BoolOp, boolean};
use crate::build::{self, Profile, ProfileSegment};
use crate::measure;
use crate::offset::offset_faces;

fn block_at(frame: &Frame, center: [f64; 3], size: [f64; 3]) -> Brep {
    let [x, y, z] = center;
    build::block(&frame.with_origin(frame.point_at(x, y, z)), size).unwrap()
}

/// A vector of `frame`.
fn dir(frame: &Frame, x: f64, y: f64, z: f64) -> Vec3 {
    frame.point_at(x, y, z) - frame.origin()
}

fn volume_of(a: &Brep, b: &Brep, op: BoolOp) -> f64 {
    measure::volume(&boolean(a, b, op).unwrap()).unwrap()
}

/// Centroid in `frame`'s coordinates.
fn assert_centroid(brep: &Brep, frame: &Frame, expected: [f64; 3], what: &str) {
    let got = frame.to_local(measure::mass_properties(brep).unwrap().centroid);
    let want = Vec3::from_array(expected);
    assert!((got - want).norm() < 1e-10, "{what}: {got:?} vs {want:?}");
}

/// Move twice: the results must be bit-identical.
fn moved(brep: &Brep, faces: &[FaceIx], motion: &Transform) -> Brep {
    let out = move_faces(brep, faces, motion).unwrap();
    assert_eq!(out, move_faces(brep, faces, motion).unwrap());
    out
}

#[test]
fn a_through_hole_moves_across_its_plate() {
    let (w, d, h, r) = (8.0, 4.0, 1.5, 0.75);
    let (full, hole) = (w * d * h, PI * r * r * h);
    let area = 2.0 * (w * d - PI * r * r) + 2.0 * (w + d) * h + 2.0 * PI * r * h;
    for frame in frames() {
        let plate = drilled_plate(&frame, (w, d, h), (2.0, 2.0, r));
        let side = faces_where(&plate, |s| matches!(s, BrepSurface::Cylinder(_)));
        // Farther than the radius, so nothing of the old hole is reused.
        let shift = Transform::translation(dir(&frame, 3.5, -0.5, 0.0)).unwrap();
        let out = moved(&plate, &side, &shift);
        assert_result(&plate, &out, full - hole, area, "moved hole");
        // The centroid balances the full plate against the missing rod.
        let balance = |c: f64, x: f64| (full * c - hole * x) / (full - hole);
        assert_centroid(
            &out,
            &frame,
            [balance(4.0, 5.5), balance(2.0, 1.5), 0.5 * h],
            "moved hole",
        );
        // The two holes are disjoint.
        close(
            volume_of(&plate, &out, BoolOp::Intersect),
            full - 2.0 * hole,
            "both holes",
        );
        close(volume_of(&plate, &out, BoolOp::Subtract), hole, "new hole");
        // The same hole given as a cylinder about a parallel axis.
        let BrepSurface::Cylinder(c) = plate.surfaces[plate.faces[side[0].0].surface.0] else {
            panic!("a cylinder");
        };
        let axis = c.frame().with_origin(shift.point(c.frame().origin()));
        let by_axis = BrepSurface::Cylinder(Cylinder::new(axis, r).unwrap());
        let replaced = replace_face(&plate, side[0], by_axis).unwrap();
        assert_result(&plate, &replaced, full - hole, area, "parallel axis");
        assert_centroid(
            &replaced,
            &frame,
            [balance(4.0, 5.5), balance(2.0, 1.5), 0.5 * h],
            "parallel axis",
        );
        // A larger coaxial cylinder is the offset hole (outward is inward).
        let wide = BrepSurface::Cylinder(Cylinder::new(*c.frame(), r + 0.25).unwrap());
        assert_eq!(
            replace_face(&plate, side[0], wide).unwrap(),
            offset_faces(&plate, &[(side[0], -0.25)]).unwrap()
        );
    }
}

#[test]
fn bosses_and_slots_move_and_turn_on_their_face() {
    let (w, h) = (10.0, 1.0);
    for frame in frames() {
        let plate = block_at(&frame, [0.0, 0.0, 0.5 * h], [w, w, h]);
        // A rectangular boss of 2 × 1 × 1.5 sunk into the plate's top.
        let boss = block_at(&frame, [-2.0, 1.0, h + 0.5], [2.0, 1.0, 2.0]);
        let part = boolean(&plate, &boss, BoolOp::Unite).unwrap();
        let (vp, vb) = (w * w * h, 2.0 * 1.0 * 1.5);
        let area = 2.0 * w * w + 4.0 * w * h + 2.0 * (2.0 + 1.0) * 1.5;
        let mut faces: Vec<FaceIx> = [frame.x(), -frame.x(), frame.y(), -frame.y()]
            .into_iter()
            .map(|n| facing_all(&part, n)[0])
            .collect();
        faces.push(facing(&part, frame.z()));
        let about = frame.point_at(-2.0, 1.0, 0.0);
        for (angle, dx, dy) in [(0.7, 0.0, 0.0), (0.5 * PI, 4.0, -3.0), (-2.5, 1.0, 1.0)] {
            let motion = Transform::rotation(about, frame.z(), angle)
                .unwrap()
                .then(&Transform::translation(dir(&frame, dx, dy, 0.0)).unwrap())
                .unwrap();
            let out = moved(&part, &faces, &motion);
            assert_result(&part, &out, vp + vb, area, "moved boss");
            let share = vb / (vp + vb);
            assert_centroid(
                &out,
                &frame,
                [
                    share * (dx - 2.0),
                    share * (1.0 + dy),
                    (vp * 0.5 * h + vb * (h + 0.75)) / (vp + vb),
                ],
                "moved boss",
            );
        }

        // A slot of half length 1 and end radius 0.5, its ends tangent to
        // its sides, turned about its own centre and shifted.
        let arc = |y: f64, x: f64| ProfileSegment::Arc {
            to: Point2::new(x, y),
            center: Point2::new(x, 0.0),
            ccw: false,
        };
        let slot = vec![
            line(1.0, 0.5),
            arc(-0.5, 1.0),
            line(-1.0, -0.5),
            arc(0.5, -1.0),
        ];
        let slotted = build::extrude_profile(
            &frame,
            &Profile {
                outer: polygon(&[(-4.0, -4.0), (4.0, -4.0), (4.0, 4.0), (-4.0, 4.0)]),
                holes: vec![slot],
            },
            h,
        )
        .unwrap();
        let mut sides = faces_where(&slotted, |s| matches!(s, BrepSurface::Cylinder(_)));
        sides.extend([frame.y(), -frame.y()].map(|n| facing_all(&slotted, n)[0]));
        let section = 64.0 - 2.0 - 0.25 * PI;
        let area = 2.0 * section + 32.0 * h + (4.0 + PI) * h;
        for angle in [0.5 * PI, 0.3, 3.0] {
            let motion = Transform::rotation(frame.origin(), frame.z(), angle)
                .unwrap()
                .then(&Transform::translation(dir(&frame, 1.0, -1.5, 0.0)).unwrap())
                .unwrap();
            let out = moved(&slotted, &sides, &motion);
            assert_result(&slotted, &out, section * h, area, "turned slot");
            let share = -(2.0 + 0.25 * PI) / section;
            assert_centroid(&out, &frame, [share, -1.5 * share, 0.5 * h], "turned slot");
        }
        // Turning one flat side alone parts it from the slot's ends.
        let motion = Transform::rotation(frame.origin(), frame.z(), 0.1).unwrap();
        assert!(matches!(
            move_faces(&slotted, &sides[2..3], &motion),
            Err(ResurfaceError::TangencyLost { .. })
        ));
    }
}

#[test]
fn lowered_floors_and_step_walls_follow_or_refuse() {
    for frame in frames() {
        let block = block_at(&frame, [0.0, 0.0, 1.0], [6.0, 5.0, 2.0]);
        let tool = block_at(&frame, [0.0, 0.0, 2.0], [3.0, 2.0, 2.0]);
        let part = boolean(&block, &tool, BoolOp::Subtract).unwrap();
        let floor = facing_all(&part, frame.z())[0];
        let down = Transform::translation(dir(&frame, 0.0, 0.0, -0.4)).unwrap();
        let out = moved(&part, &[floor], &down);
        assert_result(
            &part,
            &out,
            60.0 - 6.0 * 1.4,
            60.0 + 44.0 + 10.0 * 1.4,
            "lowered floor",
        );
        let pushed = offset_faces(&part, &[(floor, -0.4)]).unwrap();
        for (a, b) in out.vertices.iter().zip(&pushed.vertices) {
            assert!(a.point.dist(b.point) < 1e-12);
        }

        // A step: tread 0 ≤ x ≤ 2 at height 1, riser at x = 2 to height 2.
        let step = build::extrude_profile(
            &frame,
            &Profile {
                outer: polygon(&[
                    (0.0, 0.0),
                    (5.0, 0.0),
                    (5.0, 2.0),
                    (2.0, 2.0),
                    (2.0, 1.0),
                    (0.0, 1.0),
                ]),
                holes: Vec::new(),
            },
            1.0,
        )
        .unwrap();
        let riser = *facing_all(&step, -frame.x()).first().unwrap();
        let shift = |x: f64| Transform::translation(dir(&frame, x, 0.0, 0.0)).unwrap();
        let out = moved(&step, &[riser], &shift(-1.5));
        assert_result(&step, &out, 9.5, 19.0 + 14.0, "longer step");
        // The riser flush with the wall below it: the tread is gone and the
        // two are one face.
        let flush = moved(&step, &[riser], &shift(-2.0));
        assert_eq!((flush.faces.len(), flush.edges.len()), (6, 12));
        close(measure::volume(&flush).unwrap(), 10.0, "filled step");
        close(measure::area(&flush).unwrap(), 34.0, "filled step area");
        assert!(matches!(
            move_faces(&step, &[riser], &shift(-2.5)),
            Err(ResurfaceError::EdgeReverses { .. })
        ));
        let grown = Transform::scaling(frame.origin(), 2.0).unwrap();
        let mirrored = Transform::reflection(frame.origin(), frame.x()).unwrap();
        for motion in [grown, mirrored] {
            assert_eq!(
                move_faces(&step, &[riser], &motion),
                Err(ResurfaceError::NotRigid)
            );
        }
    }
}

#[test]
fn a_flat_top_is_replaced_by_a_tilted_plane() {
    let (w, d) = (4.0, 3.0);
    for frame in frames() {
        let block = block_at(&frame, [0.0, 0.0, 1.0], [w, d, 2.0]);
        let top = facing(&block, frame.z());
        // z = 1.4 + 0.1 x − 0.15 y, below the old top everywhere.
        let (h, sx, sy) = (1.4, 0.1, -0.15);
        let plane = BrepSurface::Plane(Plane::new(
            Frame::new(
                frame.point_at(0.0, 0.0, h),
                dir(&frame, -sx, -sy, 1.0),
                frame.x(),
            )
            .unwrap(),
        ));
        let out = replace_face(&block, top, plane).unwrap();
        assert_eq!(out, replace_face(&block, top, plane).unwrap());
        // The mean of the four corner heights is the height at the centre;
        // each wall is a trapezoid of the mean height of its two corners.
        let secant = (1.0 + sx * sx + sy * sy).sqrt();
        let area = w * d * (1.0 + secant) + 2.0 * (w + d) * h;
        assert_result(&block, &out, w * d * h, area, "tilted top");
        close(
            volume_of(&out, &block, BoolOp::Intersect),
            w * d * h,
            "kept",
        );
        close(
            volume_of(&block, &out, BoolOp::Subtract),
            w * d * (2.0 - h),
            "removed",
        );

        // On a rod the circle becomes an ellipse of area π r² sec; the wall
        // unrolls to its mean height.
        let rod = build::cylinder(&frame, 1.0, 2.0).unwrap();
        let out = replace_face(&rod, facing(&rod, frame.z()), plane).unwrap();
        let area = PI * (1.0 + secant) + 2.0 * PI * h;
        assert_result(&rod, &out, PI * h, area, "tilted rod top");
        assert!(
            out.curves
                .iter()
                .any(|c| matches!(c, BrepCurve::Ellipse(_)))
        );
    }
}

/// Composite Simpson rule.
fn simpson(f: impl Fn(f64) -> f64, lo: f64, hi: f64) -> f64 {
    let n = 2048;
    let step = (hi - lo) / n as f64;
    let mut sum = f(lo) + f(hi);
    for i in 1..n {
        sum += f(lo + step * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * step / 3.0
}

#[test]
fn a_flat_top_is_replaced_by_a_dome() {
    // Square block |x|, |y| ≤ a from height 0; dome of radius R centred at
    // height c on its axis, clearing the corners (R² > 2a²). Over the
    // square, in eight triangles 0 ≤ θ ≤ π/4, 0 ≤ ρ ≤ a sec θ:
    //   ∬ √(R² − ρ²) dA = 8/3 ∫ R³ − (R² − a² sec² θ)^{3/2} dθ,
    //   dome area ∬ R / √(R² − ρ²) dA = 8R ∫ R − (R² − a² sec² θ)^{1/2} dθ.
    // A wall is 2ac plus the strip under the arc of radius q = √(R² − a²):
    //   a √(q² − a²) + q² asin(a / q).
    let (a, big, c): (f64, f64, f64) = (1.0, 3.0, -0.5);
    let left = |theta: f64| {
        let s = a / cos(theta);
        (big * big - s * s).sqrt()
    };
    let cap = 8.0 / 3.0
        * simpson(
            |t| big * big * big - left(t) * left(t) * left(t),
            0.0,
            0.25 * PI,
        );
    let dome = 8.0 * big * simpson(|t| big - left(t), 0.0, 0.25 * PI);
    let q2 = big * big - a * a;
    let chord = (q2 - a * a).sqrt();
    let wall = 2.0 * a * c + a * chord + q2 * atan2(a, chord);
    for frame in frames() {
        let block = block_at(&frame, [0.0, 0.0, 1.0], [2.0 * a, 2.0 * a, 2.0]);
        let top = facing(&block, frame.z());
        let ball = |z: f64, r: f64| {
            let center = frame.with_origin(frame.point_at(0.0, 0.0, z));
            BrepSurface::Sphere(Sphere::new(center, r).unwrap())
        };
        let out = replace_face(&block, top, ball(c, big)).unwrap();
        let base = 4.0 * a * a;
        assert_result(
            &block,
            &out,
            base * c + cap,
            base + dome + 4.0 * wall,
            "domed block",
        );
        // The four top edges are now arcs in the wall planes.
        let arcs = out
            .curves
            .iter()
            .filter(|c| matches!(c, BrepCurve::Circle(_)));
        assert_eq!(arcs.count(), 4);
        // The corners stand at c + √7 > 2: the block is inside.
        close(volume_of(&block, &out, BoolOp::Intersect), 8.0, "inside");

        // A sphere clearing the walls but not the corners, and one inside
        // the walls.
        let short = replace_face(&block, top, ball(1.0, 1.2));
        assert!(
            matches!(
                short,
                Err(ResurfaceError::VertexUnresolved { .. }
                    | ResurfaceError::EdgeReverses { .. }
                    | ResurfaceError::EdgeCollapses { .. })
            ),
            "{short:?}"
        );
        assert!(matches!(
            replace_face(&block, top, ball(1.0, 0.8)),
            Err(ResurfaceError::FacesNoLongerMeet { .. })
        ));
        // A sphere centred above would make a dish: its natural normal
        // points into the material.
        assert_eq!(
            replace_face(&block, top, ball(5.0, big)),
            Err(ResurfaceError::FacesOtherWay { face: top })
        );
    }
}

#[test]
fn a_flat_reaching_tangency_is_refused() {
    // A rod with a flat at distance 0.5: the flat's two edges are rulings.
    for frame in frames() {
        let half = (1.0_f64 - 0.25).sqrt();
        let profile = Profile {
            outer: vec![
                line(0.5, half),
                ProfileSegment::Arc {
                    to: Point2::new(0.5, -half),
                    center: Point2::new(0.0, 0.0),
                    ccw: true,
                },
            ],
            holes: Vec::new(),
        };
        let rod = build::extrude_profile(&frame, &profile, 2.0).unwrap();
        let flat = facing(&rod, frame.x());
        assert!(plane_normal(&rod, flat).is_some());
        let shift = |x: f64| Transform::translation(dir(&frame, x, 0.0, 0.0)).unwrap();
        // Flat at distance e: section π − (acos e − e √(1 − e²)).
        let e: f64 = 0.8;
        let half = (1.0 - e * e).sqrt();
        let open = atan2(half, e);
        let section = PI - (open - e * half);
        let around = 2.0 * half + 2.0 * (PI - open);
        let out = moved(&rod, &[flat], &shift(0.3));
        assert_result(
            &rod,
            &out,
            2.0 * section,
            2.0 * section + 2.0 * around,
            "flat",
        );
        assert!(matches!(
            move_faces(&rod, &[flat], &shift(0.5)),
            Err(ResurfaceError::TangencyGained { .. })
        ));
        assert!(matches!(
            move_faces(&rod, &[flat], &shift(0.6)),
            Err(ResurfaceError::FacesNoLongerMeet { .. })
        ));
    }
}
#[test]
fn loops_that_leave_their_planar_face_open_it_or_are_refused() {
    for frame in frames() {
        let shift = |x: f64, y: f64| Transform::translation(dir(&frame, x, y, 0.0)).unwrap();
        // The hole of radius 0.75 at (2, 2) of an 8 × 4 plate: wholly
        // outside, touching the edge, crossing it 0.5 past the axis, and
        // just inside.
        let plate = drilled_plate(&frame, (8.0, 4.0, 1.5), (2.0, 2.0, 0.75));
        let hole = faces_where(&plate, |s| matches!(s, BrepSurface::Cylinder(_)));
        for (x, y) in [(8.0, 0.0), (5.25, 0.0)] {
            let got = move_faces(&plate, &hole, &shift(x, y));
            assert!(
                matches!(got, Err(ResurfaceError::BoundaryCrosses { .. })),
                "{x} {y}: {got:?}"
            );
        }
        let half = (0.75_f64 * 0.75 - 0.25).sqrt();
        let beyond = 0.75 * 0.75 * atan2(half, 0.5) - 0.5 * half;
        let notched = 48.0 - (PI * 0.75 * 0.75 - beyond) * 1.5;
        for (x, y) in [(5.5, 0.0), (0.0, -1.5)] {
            let out = move_faces(&plate, &hole, &shift(x, y)).unwrap();
            close(measure::volume(&out).unwrap(), notched, "notch");
        }
        let solid = 48.0 - PI * 0.75 * 0.75 * 1.5;
        for (x, y) in [(5.24, 1.24), (-1.24, 0.0)] {
            let out = move_faces(&plate, &hole, &shift(x, y)).unwrap();
            close(measure::volume(&out).unwrap(), solid, "hole near the edge");
        }

        // A half disc of radius 3 closed by the arc about (0, 1) through
        // its ends (segment 10 φ − 3, tan φ = 3): the hole's points lie on the
        // chord between the arcs' ends, and beyond it outside the plate.
        let arc = |x: f64, y: f64| ProfileSegment::Arc {
            to: Point2::new(x, 0.0),
            center: Point2::new(0.0, y),
            ccw: true,
        };
        let section = 4.5 * PI + 10.0 * atan2(3.0, 1.0) - 3.0 - 0.25 * PI;
        // The hole starts off the chord and is moved onto it.
        let disc = |y: f64| Profile {
            outer: vec![arc(-3.0, 0.0), arc(3.0, 1.0)],
            holes: vec![vec![ProfileSegment::Circle {
                center: Point2::new(0.0, y),
                radius: 0.5,
            }]],
        };
        let disc = build::extrude_profile(&frame, &disc(-0.5), 1.0).unwrap();
        let hole = *faces_where(
            &disc,
            |s| matches!(s, BrepSurface::Cylinder(c) if c.radius() < 1.0),
        )
        .first()
        .unwrap();
        for (x, y) in [(2.0, 0.0), (0.0, -1.6), (0.25, 0.0), (0.0, 1.0)] {
            let out = move_faces(&disc, &[hole], &shift(x, y + 0.5)).unwrap();
            close(measure::volume(&out).unwrap(), section, "holed disc");
        }
        // Through the corner between the arcs, against a cut at the place.
        let out = move_faces(&disc, &[hole], &shift(2.6, 0.5)).unwrap();
        let whole = Profile {
            outer: vec![arc(-3.0, 0.0), arc(3.0, 1.0)],
            holes: Vec::new(),
        };
        let whole = build::extrude_profile(&frame, &whole, 1.0).unwrap();
        let below = frame.with_origin(frame.point_at(2.6, 0.0, -1.0));
        let rod = build::cylinder(&below, 0.5, 3.0).unwrap();
        let cut = crate::boolean::boolean(&whole, &rod, crate::boolean::BoolOp::Subtract);
        let cut = measure::volume(&cut.unwrap()).unwrap();
        close(measure::volume(&out).unwrap(), cut, "opened corner");
        for (x, y) in [(0.0, 3.6), (4.0, 0.0)] {
            assert!(matches!(
                move_faces(&disc, &[hole], &shift(x, y + 0.5)),
                Err(ResurfaceError::BoundaryCrosses { .. })
            ));
        }
        // A tilted plate top: the rim is an ellipse, nested as before.
        let top = facing(&plate, frame.z());
        let plane = BrepSurface::Plane(Plane::new(
            Frame::new(
                frame.point_at(4.0, 2.0, 1.5),
                dir(&frame, -0.1, 0.0, 1.0),
                frame.x(),
            )
            .unwrap(),
        ));
        let out = replace_face(&plate, top, plane).unwrap();
        // Height 1.5 at the plate's centre, 1.3 on the hole's axis.
        let volume = 48.0 - PI * 0.75 * 0.75 * 1.3;
        close(measure::volume(&out).unwrap(), volume, "tilted plate");
        let hole = faces_where(&out, |s| matches!(s, BrepSurface::Cylinder(_)));
        assert!(matches!(
            move_faces(&out, &hole, &shift(8.0, 0.0)),
            Err(ResurfaceError::BoundaryCrosses { .. })
        ));
    }
}
