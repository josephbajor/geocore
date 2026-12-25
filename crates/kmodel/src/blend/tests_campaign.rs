//! Constructions a differential campaign of chained modeling steps found
//! wrong or refused, in its own dimensions.

use core::f64::consts::PI;

use kgeom::frame::Frame;

use super::tests::{blends, expect, frames, near, pick, polygon};
use super::{BlendError, blend_edges};
use crate::boolean::{BoolOp, BooleanError, boolean};
use crate::brep::{Brep, BrepCurve, EdgeIx};
use crate::build::{block, cylinder, extrude_profile};
use crate::measure::volume;

const ROOT5: f64 = 2.236_067_977_499_79;

fn up(frame: &Frame, p: [f64; 3]) -> Frame {
    frame.with_origin(frame.point_at(p[0], p[1], p[2]))
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    boolean(a, b, BoolOp::Subtract).unwrap()
}

/// The edges on the circle of radius `r` about the frame's axis at `z`.
fn rim(solid: &Brep, frame: &Frame, z: f64, r: f64) -> Vec<EdgeIx> {
    pick(solid, frame, |_, curve| {
        matches!(curve, BrepCurve::Circle(c) if near(c.radius(), r)
            && c.frame().origin().dist(frame.point_at(0.0, 0.0, z)) < 1.0e-9)
    })
}

fn assert_interference(result: Result<Brep, BlendError>, name: &str) {
    assert!(
        matches!(result, Err(BlendError::Interference { .. })),
        "{name}: {result:?}"
    );
}

/// Four strips around a pocket, joined beyond its re-entrant corners.
#[test]
fn the_rim_of_a_pocket_mitres_at_its_corners() {
    for frame in frames() {
        let plate = block(&frame, [40.0, 40.0, 20.0]).unwrap();
        let tool = block(&up(&frame, [0.0, 0.0, 10.0]), [20.0, 20.0, 16.0]).unwrap();
        let solid = cut(&plate, &tool);
        let edges = pick(&solid, &frame, |p, _| {
            near(p[2], 10.0) && p[0].abs() < 11.0 && p[1].abs() < 11.0
        });
        assert_eq!(edges.len(), 4);
        // A strip of depth profile `h(w)` around a square hole of side 20:
        // `∫ h (80 + 8w) dw`, with ∫h = d²/2 and ∫hw = d³/6 for the chamfer.
        let [chamfer, fillet] = blends(2.0);
        let removed = [
            80.0 * 2.0 + 8.0 * 8.0 / 6.0,
            80.0 * (4.0 - PI) + 8.0 * 8.0 * (5.0 / 6.0 - 0.25 * PI),
        ];
        for (blend, removed) in [chamfer, fillet].into_iter().zip(removed) {
            let made = blend_edges(&solid, &edges, blend).unwrap();
            let v = volume(&made).unwrap();
            let right = 28_800.0 - removed;
            assert!(
                (v - right).abs() < 1.0e-9 * right,
                "{blend:?}: {v} vs {right}"
            );
            assert_eq!(made.faces.len(), 15);
        }
    }
}

/// The edge between a slot's wall and an oblique face is as far from the
/// wall's other end as `3√5/5` along the wall. A wider chamfer stops there,
/// at the plane of the slot's next wall. Volumes from OpenCascade: the
/// chamfer's prism, cut off by that plane, taken from the solid.
#[test]
fn a_chamfer_stops_at_the_end_of_a_wall() {
    let limit = 0.6 * ROOT5;
    let third = 1.0 / 3.0;
    for frame in frames() {
        let v = |x: f64, y: f64, z: f64| frame.x() * x + frame.y() * y + frame.z() * z;
        let plate = block(&frame, [40.0, 40.0, 20.0]).unwrap();
        let slant = Frame::new(
            frame.point_at(148.0 * third, 136.0 * third, 80.0 * third),
            v(2.0 * third, 2.0 * third, third),
            v(2.0 * third, -third, -2.0 * third),
        )
        .unwrap();
        let solid = cut(&plate, &block(&slant, [300.0, 300.0, 100.0]).unwrap());
        let slot = block(&up(&frame, [16.5, 13.0, 10.0]), [3.0, 3.0, 60.0]).unwrap();
        let solid = cut(&solid, &slot);
        let edges = pick(&solid, &frame, |p, _| {
            near(p[0], 15.0) && near(p[1], 13.75) && near(p[2], 8.5)
        });
        assert_eq!(edges.len(), 1);
        for size in [limit - 1.0e-3, limit + 1.0e-3, 1.4, 2.0] {
            let [chamfer, _] = blends(size);
            let made = blend_edges(&solid, &edges, chamfer).unwrap();
            assert_eq!(made.faces.len(), 12);
            if size == 2.0 {
                let v = volume(&made).unwrap();
                assert!((v - 31_269.016_666_506_43).abs() < 1.0e-6, "{v}");
            }
        }
    }
}

/// A blend that fills has the limits of one that cuts: its contact lines
/// must run inside the two faces.
#[test]
fn a_concave_blend_wider_than_its_shoulder_is_refused() {
    for frame in frames() {
        let foot = cylinder(&frame, 15.0, 10.0).unwrap();
        let neck = cylinder(&frame, 11.0, 40.0).unwrap();
        let solid = boolean(&foot, &neck, BoolOp::Unite).unwrap();
        let root = rim(&solid, &frame, 10.0, 11.0);
        assert_eq!(root.len(), 1);
        for size in [4.0, 5.0, 29.0, 30.0, 31.0] {
            for blend in blends(size) {
                assert_interference(blend_edges(&solid, &root, blend), "shoulder");
            }
        }
    }
}

/// A fill whose contact line is beyond a blind hole would seal it: both
/// contacts are inside the faces and the tool is outside the solid, but its
/// strip has left the face.
#[test]
fn a_concave_blend_may_not_bridge_a_hole() {
    for frame in frames() {
        let outline = [
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, 8.0],
            [8.0, 8.0],
            [8.0, 30.0],
            [0.0, 30.0],
        ];
        let solid = extrude_profile(&frame, &polygon(&outline), 20.0).unwrap();
        let across = Frame::new(frame.point_at(12.0, 4.0, 10.0), frame.y(), frame.x()).unwrap();
        let solid = cut(&solid, &cylinder(&across, 1.0, 10.0).unwrap());
        let inner = pick(&solid, &frame, |p, _| near(p[0], 8.0) && near(p[1], 8.0));
        assert_eq!(inner.len(), 1);
        for blend in blends(8.0) {
            assert_interference(blend_edges(&solid, &inner, blend), "bracket");
        }
        // Short of the hole the closed form.
        let before = 8_320.0 - 4.0 * PI;
        let bare = crate::measure::area(&solid).unwrap();
        let [chamfer, _] = blends(2.0);
        let made = blend_edges(&solid, &inner, chamfer).unwrap();
        let area = bare - 80.0 + 40.0 * 2.0_f64.sqrt() + 4.0;
        expect("bracket", &made, before + 40.0, area, 11);

        let foot = cylinder(&frame, 25.0, 10.0).unwrap();
        let neck = cylinder(&frame, 11.0, 40.0).unwrap();
        let solid = boolean(&foot, &neck, BoolOp::Unite).unwrap();
        let hole = cylinder(&up(&frame, [14.0, 0.0, 5.0]), 1.0, 5.0).unwrap();
        let solid = cut(&solid, &hole);
        let root = rim(&solid, &frame, 10.0, 11.0);
        let [chamfer, _] = blends(8.0);
        assert_interference(blend_edges(&solid, &root, chamfer), "shoulder");
    }
}

/// The value `right`, or the engine's word that a meeting curve is outside
/// the class it handles: these hold on both sides of the engine's change.
pub(super) fn right_or_no_curve(name: &str, result: Result<Brep, BlendError>, right: f64) {
    match result {
        Ok(made) => {
            let v = volume(&made).unwrap();
            assert!((v - right).abs() < 1.0e-7 * right, "{name}: {v} vs {right}");
        }
        Err(BlendError::Boolean {
            error: BooleanError::NonRepresentableIntersection { .. },
            ..
        }) => {}
        Err(other) => panic!("{name}: {other:?}"),
    }
}

/// The end of a shaft interrupted by a slot: the rim's arcs end on walls
/// whose planes cross the ring around the end twice. The ends are cut one by
/// one; what remains is the hyperbola (chamfer) or the plane section of a
/// torus (fillet) on the wall. Volumes from OpenCascade.
#[test]
fn a_shaft_end_interrupted_by_a_slot() {
    for frame in frames() {
        let rod = cylinder(&frame, 10.0, 40.0).unwrap();
        for (at, size, count, right) in [
            (
                10.0,
                [8.0, 5.0, 20.0],
                1,
                [12_343.788_969_856_42, 12_359.531_330_314_747],
            ),
            (
                0.0,
                [30.0, 5.0, 20.0],
                2,
                [11_551.576_054_338_366, 11_565.874_691_774_345],
            ),
        ] {
            let slot = block(&up(&frame, [at, 0.0, 40.0]), size).unwrap();
            let solid = cut(&rod, &slot);
            let arcs = rim(&solid, &frame, 40.0, 10.0);
            assert_eq!(arcs.len(), count);
            for (blend, right) in blends(1.0).into_iter().zip(right) {
                right_or_no_curve("slotted end", blend_edges(&solid, &arcs, blend), right);
            }
        }
    }
}

/// The same where the walls lean so far that they cut the chamfer's cone in
/// ellipses, which the engine has: a groove of half width `w` whose walls
/// are 60 degrees off the axis. Volumes from OpenCascade.
#[test]
fn a_shaft_end_interrupted_by_a_groove() {
    for frame in frames() {
        let rod = cylinder(&frame, 10.0, 40.0).unwrap();
        let slope = 3.0_f64.sqrt();
        for (w, size, right) in [
            (2.5, 0.8, 12_512.220_314_121_74),
            // The arc is all but closed: 0.06 of a turn's 6.28 is missing.
            (0.3, 0.1, 12_565.540_348_932_085),
        ] {
            let side = Frame::new(frame.point_at(0.0, 0.0, 40.0), frame.x(), frame.y()).unwrap();
            let far = w + 3.0 * slope;
            let groove = polygon(&[[0.0, -w / slope], [far, 3.0], [-far, 3.0]]);
            let solid = cut(&rod, &extrude_profile(&side, &groove, 30.0).unwrap());
            let arcs = rim(&solid, &frame, 40.0, 10.0);
            assert_eq!(arcs.len(), 1);
            let [chamfer, _] = blends(size);
            let made = blend_edges(&solid, &arcs, chamfer).unwrap();
            let v = volume(&made).unwrap();
            assert!((v - right).abs() < 1.0e-9 * right, "{v} vs {right}");
            // The pieces of the tool leave no trace.
            assert_eq!(
                (made.faces.len(), made.edges.len()),
                (7, solid.edges.len() + 3)
            );
        }
    }
}

/// A tube with its bore off centre: the tool's cone or torus and the bore
/// meet in a quartic outside both faces. The blend itself is that of a bare
/// rod (Pappus).
#[test]
fn an_eccentric_tube_is_blended_like_a_rod() {
    for frame in frames() {
        let rod = cylinder(&frame, 10.0, 20.0).unwrap();
        let bore = cylinder(&up(&frame, [1.0, 0.0, -5.0]), 5.0, 40.0).unwrap();
        let solid = cut(&rod, &bore);
        let outer = rim(&solid, &frame, 20.0, 10.0);
        assert_eq!(outer.len(), 1);
        let whole = 1_500.0 * PI;
        let spandrel = 1.0 - 0.25 * PI;
        let mid = (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
        let removed = [PI * (10.0 - 1.0 / 3.0), 2.0 * PI * spandrel * (10.0 - mid)];
        for (blend, removed) in blends(1.0).into_iter().zip(removed) {
            let result = blend_edges(&solid, &outer, blend);
            right_or_no_curve("eccentric tube", result, whole - removed);
        }
    }
}
