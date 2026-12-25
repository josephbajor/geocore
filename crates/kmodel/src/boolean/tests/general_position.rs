//! Solids in general position found by randomized meshing runs.

use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::{Point3, Vec3};

use crate::boolean::{BoolOp, boolean};
use crate::build;
use crate::check::check_brep;
use crate::measure::volume;

/// A disc whose rim is clipped by a block face nearly parallel to its
/// axis: the cut is a short arc of an ellipse far longer than the disc.
/// Every result is a valid form (the form check once rejected the arc as
/// off the cylinder), the three volumes satisfy inclusion-exclusion, and
/// they equal OpenCascade's for the same two primitives (`BRepAlgoAPI`
/// Booleans measured by `BRepGProp`, all three results valid there).
#[test]
fn a_disc_clipped_by_a_block_face_nearly_parallel_to_its_axis() {
    let disc = build::cylinder(
        &Frame::new(
            Point3::new(
                0.005286376784772423,
                0.02213180502317809,
                -0.03579872273002041,
            ),
            Vec3::new(0.8134317093441117, -0.5646012466280314, 0.1398366423352251),
            Vec3::new(
                0.26874000769005724,
                0.15158965945512617,
                -0.9512094319407408,
            ),
        )
        .unwrap(),
        0.7003619669728588,
        0.37064843156412935,
    )
    .unwrap();
    let block = build::block(
        &Frame::new(
            Point3::new(-0.27961244010614605, -0.559098581655764, 0.4307547480141402),
            Vec3::new(
                -0.5723638265983867,
                -0.7363811782862403,
                0.36075256099911485,
            ),
            Vec3::new(0.054421988025235804, 0.4048591280740899, 0.9127580915195815),
        )
        .unwrap(),
        [1.6259852132027548, 1.6307749966027505, 1.8396883439761726],
    )
    .unwrap();
    let measured = |op| {
        let result = boolean(&disc, &block, op).unwrap();
        check_brep(&result, Tolerances::default()).unwrap();
        volume(&result).unwrap()
    };
    let (a, b) = (volume(&disc).unwrap(), volume(&block).unwrap());
    let (united, cut, common) = (
        measured(BoolOp::Unite),
        measured(BoolOp::Subtract),
        measured(BoolOp::Intersect),
    );
    for (ours, reference) in [
        (united, 5.090568938808911),
        (cut, 0.21242183472991077),
        (common, 0.35873732622337406),
    ] {
        assert!((ours - reference).abs() < 1e-10 * reference, "{ours}");
    }
    assert!((cut + common - a).abs() < 1e-12, "{cut} {common} {a}");
    assert!((united + common - a - b).abs() < 1e-12, "{united}");
}
