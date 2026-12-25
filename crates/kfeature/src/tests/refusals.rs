//! Engine refusals of whole-body features on parts that have a closed
//! form, each pinned with the value it must flip to.

use super::blends::{block_face, fillet};
use super::sketcher::Sketcher;
use super::{assert_volume, e, e3};
use crate::failure::ShellReason;
use crate::{
    BlockSide, BodyRef, CombineMode, Document, EdgeRef, FeatureFailure, FeatureId, FeatureKind,
    FeatureStatus, PathSegment, Placement, Profile, ProfileSelection, ShellSide, SketchProfile,
};

const PI: f64 = core::f64::consts::PI;

/// `feature` is refused today for an `expected` failure; once it builds,
/// its volume must be `flip` and this pin becomes a passing test.
fn pinned(
    doc: &Document,
    feature: FeatureId,
    expected: impl Fn(&FeatureFailure) -> bool,
    flip: f64,
) {
    let model = doc.regenerate();
    match model.status(feature) {
        Some(FeatureStatus::Failed(failure)) => {
            assert!(expected(failure), "unexpected failure {failure:?}");
        }
        Some(FeatureStatus::Ok) => {
            assert_volume(&model, BodyRef::first(feature), flip);
            panic!("pinned refusal now builds and matches its flip value {flip}: unpin it");
        }
        other => panic!("{other:?}"),
    }
}

/// Block `4 x 3 x 2` with its upright edges, and optionally its bottom
/// edges, filleted with radius `r`, then shelled by `t` through the top.
fn shelled(r: &str, t: &str, bottom: bool) -> (Document, FeatureId) {
    use BlockSide::{NegX, NegY, NegZ, PosX, PosY, PosZ};
    let mut doc = Document::new();
    let block = doc.add_feature(
        "block",
        FeatureKind::Block {
            placement: Placement::world(),
            size: e3("4", "3", "2"),
        },
    );
    let f = |side| block_face(block, side);
    let mut edges = Vec::new();
    for x in [NegX, PosX] {
        for y in [NegY, PosY] {
            edges.push(EdgeRef::between(f(x), f(y)));
        }
    }
    if bottom {
        edges.extend([NegX, PosX, NegY, PosY].map(|side| EdgeRef::between(f(NegZ), f(side))));
    }
    let rounded = doc.add_feature("fillet", fillet(BodyRef::first(block), edges, r));
    let shell = doc.add_feature(
        "shell",
        FeatureKind::Shell {
            target: BodyRef::first(rounded),
            open: vec![f(PosZ)],
            thickness: e(t),
            side: ShellSide::Inward,
        },
    );
    (doc, shell)
}

fn shell_reason(failure: &FeatureFailure) -> Option<ShellReason> {
    match failure {
        FeatureFailure::ShellRefused { reason, .. } => Some(*reason),
        _ => None,
    }
}

/// A wall as thick as the corner fillet, or thicker, has a sharp-cornered
/// cavity; the shell refuses instead of dropping the collapsed fillet.
/// Outer `(LW - (4 - pi) r^2) H`, cavity `(L - 2t)(W - 2t)(H - t)`.
#[test]
fn shell_at_least_as_thick_as_a_fillet_is_pinned() {
    for (r, t) in [(0.5, 0.5), (0.25, 0.5)] {
        let (doc, shell) = shelled(&format!("{r}"), &format!("{t}"), false);
        let outer = (12.0 - (4.0 - PI) * r * r) * 2.0;
        let cavity = (4.0 - 2.0 * t) * (3.0 - 2.0 * t) * (2.0 - t);
        pinned(
            &doc,
            shell,
            |f| shell_reason(f) == Some(ShellReason::SurfaceCollapses),
            outer - cavity,
        );
    }
}

/// Uprights and bottom edges filleted meet in sphere corners; the shell of
/// that body is refused as ambiguous at a corner. A box rounded so has
/// `LWH - (1 - pi/4) r^2 (2(L - 2r) + 2(W - 2r) + 4(H - r))
/// - 4 (1 - pi/6) r^3`; the cavity is the same shape by `t` smaller.
#[test]
fn shell_with_sphere_corners_is_pinned() {
    let (doc, shell) = shelled("0.5", "0.2", true);
    let rounded = |l: f64, w: f64, h: f64, r: f64| {
        let runs = 2.0 * (l - 2.0 * r) + 2.0 * (w - 2.0 * r) + 4.0 * (h - r);
        l * w * h - (1.0 - PI / 4.0) * r * r * runs - 4.0 * (1.0 - PI / 6.0) * r * r * r
    };
    pinned(
        &doc,
        shell,
        |f| shell_reason(f) == Some(ShellReason::AmbiguousGeometry),
        rounded(4.0, 3.0, 2.0, 0.5) - rounded(3.6, 2.6, 1.8, 0.3),
    );
}

/// A flange ring added at the start of a pipe elbow. With the short leg
/// the bend begins at `z = 6`, five above the ring, and its whole torus
/// reaches past the ring's planes although the faces are a strict gap
/// apart: the union builds with either leg.
/// `pi (r^2 - q^2)(L + pi R / 2) + pi (s^2 - r^2)`.
#[test]
fn a_flange_on_an_elbow_leg_shorter_than_the_bend_reach() {
    for leg in [6.0, 11.0] {
        let mut doc = Document::new();
        let mut ring = |outer: &str| {
            let mut s = Sketcher::new(&doc);
            s.circle("0", "0", outer);
            s.circle("0", "0", "3");
            let sketch = doc.add_feature(
                "ring",
                FeatureKind::Sketch(Box::new(s.finish(Placement::world()))),
            );
            Profile::Sketch(SketchProfile {
                sketch,
                selection: ProfileSelection::All,
            })
        };
        let (pipe, flange) = (ring("4"), ring("9"));
        let elbow = doc.add_feature(
            "elbow",
            FeatureKind::Sweep {
                placement: Placement::world(),
                profile: pipe,
                path: vec![
                    PathSegment::Line {
                        length: e(&format!("{leg}")),
                    },
                    PathSegment::Arc {
                        radius: e("7"),
                        angle: e("90 deg"),
                        toward: [e("1"), e("0")],
                    },
                ],
                mode: CombineMode::NewBody,
            },
        );
        let both = doc.add_feature(
            "flange",
            FeatureKind::Extrude {
                placement: Placement::world(),
                profile: flange,
                distance: e("1"),
                mode: CombineMode::Add(BodyRef::first(elbow)),
            },
        );
        let volume = PI * (1.75 * (leg + 7.0 * PI / 2.0) + (20.25 - 4.0));
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        assert_volume(&model, BodyRef::first(both), volume);
    }
}
