//! Holes and tubes that cross round parts: a hole across a shaft, a pipe
//! tee, a hole beside the middle of a ball. The faces meet in curves that
//! are neither lines nor circles.
//!
//! Every case states what the part must be when it builds: its volume, by
//! quadrature over the crossing written here, all faces named, and the same
//! names at every size and in both placements. [`Today`] says whether it
//! builds yet: all of these do. A crossing the engine still refuses is
//! added as `Refused(..)` and fails with "builds now" once it is learned.

use super::blends::{all_named, params};
use super::{e, e3, tilted};
use crate::{
    BodyRef, BooleanOp, Document, Expr, FaceName, FeatureFailure, FeatureId, FeatureKind,
    FeatureStatus, GeneralBooleanReason, HoleDepth, Placement, PlacementBase,
};

const PI: f64 = core::f64::consts::PI;

/// Integral over `[a, b]` of a function with square-root behaviour at both
/// ends: `x = m + h sin t` makes the integrand smooth and periodic, for
/// which the midpoint rule converges faster than any power.
fn integral([a, b]: [f64; 2], f: impl Fn(f64) -> f64) -> f64 {
    const N: u32 = 4000;
    let (m, h) = ((a + b) / 2.0, (b - a) / 2.0);
    let step = PI / f64::from(N);
    (0..N)
        .map(|i| {
            let t = -PI / 2.0 + step * (f64::from(i) + 0.5);
            f(m + h * kcore::math::sin(t)) * h * kcore::math::cos(t) * step
        })
        .sum()
}

fn root(x: f64) -> f64 {
    x.max(0.0).sqrt()
}

/// Common volume of two endless cylinders of radii `big` and `small` whose
/// axes cross at right angles, `off` apart: the product of the chords, over
/// the direction square to both axes.
fn crossing(big: f64, small: f64, off: f64) -> f64 {
    let range = [f64::max(-big, off - small), f64::min(big, off + small)];
    integral(range, |y| {
        4.0 * root(big * big - y * y) * root(small * small - (y - off) * (y - off))
    })
}

/// Common volume of a ball and an endless cylinder whose axis passes `off`
/// from its centre: circle segments of the ball's sections, across.
fn through_ball(ball: f64, small: f64, off: f64) -> f64 {
    integral([off - small, off + small], |x| {
        let square = ball * ball - x * x;
        let half = root(small * small - (x - off) * (x - off));
        2.0 * (half * root(square - half * half)
            + square * kcore::math::atan2(half, root(square - half * half)))
    })
}

/// The quadratures against the crossings with closed forms.
#[test]
fn quadratures_match_closed_forms() {
    let close = |a: f64, b: f64| assert!((a - b).abs() < 1e-11 * b, "{a} {b}");
    // Two equal cylinders (Steinmetz), and a cylinder that clears the other.
    close(crossing(1.5, 1.5, 0.0), 16.0 / 3.0 * 3.375);
    // A hole through the middle leaves a ring of the ball of height h:
    // pi h^3 / 6, with h = 2 sqrt(R^2 - r^2) = 1.6.
    let ring = PI * 1.6 * 1.6 * 1.6 / 6.0;
    close(4.0 / 3.0 * PI - through_ball(1.0, 0.6, 0.0), ring);
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Today {
    Builds,
    #[expect(dead_code, reason = "every crossing here builds; a new one may not")]
    Refused(GeneralBooleanReason),
}

/// Check one part at each set of parameters in both placements. `build`
/// makes it and returns the feature that crosses first and the last one.
fn check(
    today: Today,
    sizes: &[&[(&str, f64)]],
    build: impl Fn(&mut Document, &Placement) -> (FeatureId, FeatureId),
    volume: impl Fn(&dyn Fn(&str) -> f64) -> f64,
) {
    for placement in [Placement::world(), tilted()] {
        let mut names: Option<Vec<FaceName>> = None;
        let mut doc = Document::new();
        params(&mut doc, sizes[0]);
        let (crossing, last) = build(&mut doc, &placement);
        for size in sizes {
            params(&mut doc, size);
            let model = doc.regenerate();
            let status = model.status(crossing).expect("a feature");
            match today {
                Today::Refused(expected) => {
                    let FeatureStatus::Failed(FeatureFailure::GeneralBooleanRefused {
                        reason, ..
                    }) = status
                    else {
                        panic!("builds now, or fails differently: {status:?}");
                    };
                    assert_eq!(*reason, expected, "{size:?}");
                    if last != crossing {
                        let status = model.status(last);
                        assert!(matches!(status, Some(FeatureStatus::Skipped { .. })));
                    }
                }
                Today::Builds => {
                    assert!(model.is_clean(), "{size:?} {:?}", model.records());
                    let body = BodyRef::first(last);
                    let value = |name: &str| {
                        let found = size.iter().find(|(key, _)| *key == name);
                        found.expect("a parameter").1
                    };
                    let (found, expected) = (model.measure(body), volume(&value));
                    let found = found.expect("measured").volume;
                    let error = (found - expected).abs();
                    assert!(error < 1e-9 * expected, "{size:?}: {found} != {expected}");
                    let found = all_named(&model, body);
                    assert_eq!(*names.get_or_insert_with(|| found.clone()), found);
                }
            }
        }
    }
}

/// Length of every shaft and tube, along local `z` of the placement.
const LENGTH: f64 = 8.0;

fn cylinder(placement: Placement, radius: &str, height: &str) -> FeatureKind {
    FeatureKind::Cylinder {
        placement,
        radius: e(radius),
        height: e(height),
    }
}

/// A placement in the middle of the shaft whose `z` axis leaves it at
/// `angle` to the shaft's, and whose `x` axis is square to both.
fn across(doc: &Document, placement: &Placement, angle: f64) -> Placement {
    let frame = doc.regenerate().placement_frame(placement).expect("frame");
    let exprs = |v: kernel::Vec3| [v.x, v.y, v.z].map(Expr::number);
    let (sin, cos) = (kcore::math::sin(angle), kcore::math::cos(angle));
    Placement::on(PlacementBase::Explicit {
        origin: exprs(frame.point_at(0.0, 0.0, LENGTH / 2.0)),
        normal: exprs(frame.x() * sin + frame.z() * cos),
        x_dir: exprs(frame.y()),
    })
}

/// A hole of radius `b` whose axis passes `off` beside the shaft's.
fn hole(target: FeatureId, across: &Placement) -> FeatureKind {
    FeatureKind::Hole {
        target: BodyRef::first(target),
        placement: across.clone().with_offset(e3("0", "0", "6")),
        position: [e("off"), e("0")],
        diameter: e("2 * b"),
        depth: HoleDepth::ThroughAll,
    }
}

/// Through the axis, beside it, breaking out of the side, and leaning.
#[test]
fn a_hole_across_a_shaft() {
    let sizes: &[&[(&str, f64)]] = &[
        &[("R", 1.0), ("b", 0.25), ("off", 0.0)],
        &[("R", 1.0), ("b", 0.5), ("off", 0.25)],
        &[("R", 1.5), ("b", 0.75), ("off", -0.5)],
    ];
    let through = |angle: f64| {
        move |doc: &mut Document, placement: &Placement| {
            let shaft = cylinder(placement.clone(), "R", "8");
            let shaft = doc.add_feature("shaft", shaft);
            let across = across(doc, placement, angle);
            let hole = doc.add_feature("hole", hole(shaft, &across));
            (hole, hole)
        }
    };
    let left = |lean: f64| {
        move |v: &dyn Fn(&str) -> f64| {
            let shaft = PI * v("R") * v("R") * LENGTH;
            shaft - crossing(v("R"), v("b"), v("off")) / kcore::math::sin(lean)
        }
    };
    for angle in [PI / 2.0, PI / 3.0] {
        check(Today::Builds, sizes, through(angle), left(angle));
        let notch: &[&[(&str, f64)]] = &[
            &[("R", 1.0), ("b", 0.5), ("off", 0.875)],
            &[("R", 1.5), ("b", 0.5), ("off", 1.75)],
        ];
        check(Today::Builds, notch, through(angle), left(angle));
    }
}

/// A hole as wide as the shaft meets it in two ellipses that cross, and
/// cuts it in two.
#[test]
fn a_hole_as_wide_as_the_shaft() {
    let build = |doc: &mut Document, placement: &Placement| {
        let shaft = doc.add_feature("shaft", cylinder(placement.clone(), "b", "8"));
        let across = across(doc, placement, PI / 2.0);
        let other = cylinder(across.with_offset(e3("0", "0", "-4")), "b", "8");
        let other = doc.add_feature("other", other);
        let kind = FeatureKind::Boolean {
            op: BooleanOp::Unite,
            target: BodyRef::first(shaft),
            tool: BodyRef::first(other),
        };
        let cross = doc.add_feature("cross", kind);
        (cross, cross)
    };
    check(Today::Builds, &[&[("b", 1.0)], &[("b", 1.5)]], build, |v| {
        2.0 * PI * v("b") * v("b") * LENGTH - crossing(v("b"), v("b"), 0.0)
    });
}

/// Two tubes: the branch starts on the run's axis and is bored down to it.
#[test]
fn a_pipe_tee() {
    let build = |doc: &mut Document, placement: &Placement| {
        let run = doc.add_feature("run", cylinder(placement.clone(), "R", "8"));
        let across = across(doc, placement, PI / 2.0);
        let branch = doc.add_feature("branch", cylinder(across.clone(), "B", "4"));
        let kind = FeatureKind::Boolean {
            op: BooleanOp::Unite,
            target: BodyRef::first(run),
            tool: BodyRef::first(branch),
        };
        let joined = doc.add_feature("joined", kind);
        let mut bore = |target, placement: &Placement, height: &str, radius: &str, depth| {
            let kind = FeatureKind::Hole {
                target: BodyRef::first(target),
                placement: placement.clone().with_offset(e3("0", "0", height)),
                position: [e("0"), e("0")],
                diameter: e(&format!("2 * {radius}")),
                depth,
            };
            doc.add_feature("bore", kind)
        };
        let along = bore(joined, placement, "8", "r", HoleDepth::ThroughAll);
        let last = bore(along, &across, "4", "b", HoleDepth::Blind(e("4")));
        (joined, last)
    };
    let sizes: &[&[(&str, f64)]] = &[
        &[("R", 1.0), ("r", 0.75), ("B", 0.625), ("b", 0.5)],
        &[("R", 1.5), ("r", 1.0), ("B", 1.0), ("b", 0.75)],
    ];
    check(Today::Builds, sizes, build, |v| {
        let solid = |run: f64, branch: f64| {
            PI * (run * run * LENGTH + branch * branch * 4.0) - crossing(run, branch, 0.0) / 2.0
        };
        solid(v("R"), v("B")) - solid(v("r"), v("b"))
    });
}

/// Beside the middle; through the middle the rims are circles.
#[test]
fn a_hole_in_a_ball() {
    let build = |doc: &mut Document, placement: &Placement| {
        let ball = FeatureKind::Sphere {
            placement: placement.clone(),
            radius: e("R"),
        };
        let ball = doc.add_feature("ball", ball);
        let hole = doc.add_feature("hole", hole(ball, placement));
        (hole, hole)
    };
    let volume = |v: &dyn Fn(&str) -> f64| {
        let r = v("R");
        4.0 / 3.0 * PI * r * r * r - through_ball(r, v("b"), v("off"))
    };
    let middle: &[&[(&str, f64)]] = &[
        &[("R", 1.0), ("b", 0.25), ("off", 0.0)],
        &[("R", 2.0), ("b", 1.5), ("off", 0.0)],
    ];
    check(Today::Builds, middle, build, volume);
    let beside: &[&[(&str, f64)]] = &[
        &[("R", 1.0), ("b", 0.25), ("off", 0.5)],
        &[("R", 2.0), ("b", 0.75), ("off", -0.5)],
    ];
    check(Today::Builds, beside, build, volume);
}
