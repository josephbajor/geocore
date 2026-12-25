//! Path sweeps against Pappus: a planar region of area `A` whose centroid
//! runs at distance `rho` from the axis of an arc of angle `theta` sweeps
//! `A rho theta`, and `A l` along a line of length `l`.

use kernel::{RegionFaultKind, SweepPathFaultKind, SweepRefusal};

use super::blends::{all_named, params};
use super::sketcher::Sketcher;
use super::{assert_round_trip, assert_volume, e, e3, poly, rect, tilted};
use crate::failure::SweepReason;
use crate::geom::face_vertex_positions;
use crate::naming::NameStep;
use crate::{
    BodyRef, CombineMode, Document, FaceName, FaceRole, FeatureFailure, FeatureId, FeatureKind,
    FeatureStatus, InputError, PathSegment, PatternLayout, Placement, PlacementBase, Profile,
    ProfileSelection, RegenResult, SketchProfile,
};

const PI: f64 = core::f64::consts::PI;

fn clean(doc: &Document) -> RegenResult {
    let model = doc.regenerate();
    assert!(model.is_clean(), "{:?}", model.records());
    model
}

fn line(length: &str) -> PathSegment {
    PathSegment::Line { length: e(length) }
}

/// Arc toward local `+x` (`sign = "1"`) or `-x` (`"-1"`).
fn arc(radius: &str, angle: &str, sign: &str) -> PathSegment {
    PathSegment::Arc {
        radius: e(radius),
        angle: e(angle),
        toward: [e(sign), e("0")],
    }
}

fn sweep(placement: Placement, profile: Profile, path: Vec<PathSegment>) -> FeatureKind {
    FeatureKind::Sweep {
        placement,
        profile,
        path,
        mode: CombineMode::NewBody,
    }
}

/// Square `b x b` centred on the path.
fn square() -> Profile {
    rect("-b / 2", "-b / 2", "b / 2", "b / 2")
}

fn piece(name: &FaceName, j: u32) -> FaceName {
    name.with_step(NameStep::Piece(j))
}

/// Centre of the vertices of a named face (world frame).
fn centre(model: &RegenResult, body: FeatureId, name: &FaceName) -> [f64; 3] {
    let face = model
        .resolve_face(BodyRef::first(body), name)
        .expect("face resolves");
    let part = model.session().part(model.part_id()).expect("part");
    let points = face_vertex_positions(&part, &face).expect("vertices");
    let n = points.len() as f64;
    let sum = points.iter().fold([0.0; 3], |s, p| {
        [s[0] + p.x / n, s[1] + p.y / n, s[2] + p.z / n]
    });
    assert!(!points.is_empty());
    sum
}

fn close(a: [f64; 3], b: [f64; 3]) -> bool {
    a.iter().zip(b).all(|(a, b)| (a - b).abs() < 1e-9)
}

/// A pipe elbow from a sketched annulus:
/// `V = pi (Ro^2 - Ri^2)(L1 + R theta + L2)`; two caps, and one face per
/// circle and path piece.
#[test]
fn sketched_pipe_elbow_follows_pappus() {
    for placement in [Placement::world(), tilted()] {
        let mut doc = Document::new();
        params(
            &mut doc,
            &[
                ("Do", 1.0),
                ("Di", 0.75),
                ("L1", 2.0),
                ("L2", 1.0),
                ("R", 2.0),
                ("theta", 1.0),
            ],
        );
        let mut s = Sketcher::new(&doc);
        let outer = s.circle("0", "0", "Do");
        let inner = s.circle("0", "0", "Di");
        let sketch = doc.add_feature(
            "section",
            FeatureKind::Sketch(Box::new(s.finish(placement))),
        );
        let elbow = doc.add_feature(
            "elbow",
            sweep(
                Placement::world(),
                Profile::Sketch(SketchProfile {
                    sketch,
                    selection: ProfileSelection::All,
                }),
                vec![line("L1"), arc("R", "theta", "1"), line("L2")],
            ),
        );
        assert_round_trip(&doc);
        for (d_o, d_i, l1, l2, r, theta) in [
            (1.0, 0.75, 2.0, 1.0, 2.0, PI / 2.0),
            (0.05, 0.03, 0.1, 0.2, 0.06, PI / 4.0),
            (2.0, 0.5, 0.5, 3.0, 1.25, 2.0),
        ] {
            params(
                &mut doc,
                &[
                    ("Do", d_o),
                    ("Di", d_i),
                    ("L1", l1),
                    ("L2", l2),
                    ("R", r),
                    ("theta", theta),
                ],
            );
            let model = clean(&doc);
            let v = PI * (d_o * d_o - d_i * d_i) / 4.0 * (l1 + r * theta + l2);
            assert_volume(&model, BodyRef::first(elbow), v);
            let side = |circle| {
                FaceName::new(
                    elbow,
                    FaceRole::SketchSide(ksketch::ProfileSource::Circle(circle)),
                )
            };
            let mut expected = vec![
                FaceName::new(elbow, FaceRole::CapStart),
                FaceName::new(elbow, FaceRole::CapEnd),
            ];
            for circle in [outer, inner] {
                expected.extend((0..3).map(|j| piece(&side(circle), j)));
            }
            expected.sort();
            assert_eq!(all_named(&model, BodyRef::first(elbow)), expected);
        }
    }
}

/// A channel section `B x D` of wall `s`, open toward `+y`, bent in the
/// `xz` plane: its two flange tips lie on one line, so their faces share a
/// plane and only their corners tell them apart. `A = BD - (B - 2s)(D - s)`
/// and, bending toward `-x` about `x = -R`, `rho = R + B / 2`.
#[test]
fn collinear_flange_tips_keep_their_own_names() {
    for placement in [Placement::world(), tilted()] {
        let mut doc = Document::new();
        params(
            &mut doc,
            &[
                ("B", 4.0),
                ("D", 3.0),
                ("s", 0.5),
                ("L1", 5.0),
                ("L2", 6.0),
                ("R", 2.0),
            ],
        );
        let profile = poly(&[
            ("0", "0"),
            ("B", "0"),
            ("B", "D"),
            ("B - s", "D"),
            ("B - s", "s"),
            ("s", "s"),
            ("s", "D"),
            ("0", "D"),
        ]);
        let channel = doc.add_feature(
            "channel",
            sweep(
                placement.clone(),
                profile,
                vec![line("L1"), arc("R", "90 deg", "-1"), line("L2")],
            ),
        );
        assert_round_trip(&doc);
        for (b, d, s, l1, l2, r) in [
            (4.0, 3.0, 0.5, 5.0, 6.0, 2.0),
            (1.0, 2.0, 0.125, 1.0, 0.5, 0.25),
            (0.05, 0.025, 0.004, 0.2, 0.1, 0.03),
        ] {
            params(
                &mut doc,
                &[
                    ("B", b),
                    ("D", d),
                    ("s", s),
                    ("L1", l1),
                    ("L2", l2),
                    ("R", r),
                ],
            );
            let model = clean(&doc);
            let area = b * d - (b - 2.0 * s) * (d - s);
            let v = area * (l1 + l2 + PI / 2.0 * (r + b / 2.0));
            assert_volume(&model, BodyRef::first(channel), v);
            let side = |i| FaceName::new(channel, FaceRole::Side(i));
            // Faces along x stay in one plane through the whole bend.
            let mut expected = vec![
                FaceName::new(channel, FaceRole::CapStart),
                FaceName::new(channel, FaceRole::CapEnd),
            ];
            expected.extend([0, 2, 4, 6].map(|i| piece(&side(i), 0)));
            for i in [1, 3, 5, 7] {
                expected.extend((0..3).map(|j| piece(&side(i), j)));
            }
            expected.sort();
            assert_eq!(all_named(&model, BodyRef::first(channel)), expected);
            if placement == Placement::world() {
                // Tip 2 (outer flange, x = B) runs the longer way round.
                let measure = |i| {
                    let name = piece(&side(i), 0);
                    let face = model
                        .resolve_face(BodyRef::first(channel), &name)
                        .expect("tip");
                    let part = model.session().part(model.part_id()).expect("part");
                    let points = face_vertex_positions(&part, &face).expect("vertices");
                    points.iter().map(|p| p.x).fold(f64::NEG_INFINITY, f64::max)
                };
                assert!((measure(2) - b).abs() < 1e-12);
                assert!((measure(6) - s).abs() < 1e-12);
            }
        }
    }
}

/// Coplanar caps of a U-bend (`V = b^2 (2L + pi R)`), the two collinear
/// legs of a jog that returns to its line (`b^2 (2L + 4 R theta)`), and a
/// closed racetrack without caps (`b^2 (2L + 2 pi R)`).
#[test]
fn coplanar_caps_and_legs_are_told_apart() {
    let mut doc = Document::new();
    params(
        &mut doc,
        &[("b", 0.5), ("L", 2.0), ("R", 1.0), ("theta", 0.5)],
    );
    let bend = doc.add_feature(
        "u-bend",
        sweep(
            Placement::world(),
            square(),
            vec![line("L"), arc("R", "180 deg", "1"), line("L")],
        ),
    );
    let jog = doc.add_feature(
        "jog",
        sweep(
            Placement::world().with_offset(e3("0", "10", "0")),
            square(),
            vec![
                line("L"),
                arc("R", "theta", "1"),
                arc("R", "2 * theta", "-1"),
                arc("R", "theta", "1"),
                line("L"),
            ],
        ),
    );
    let ring = doc.add_feature(
        "racetrack",
        sweep(
            Placement::world().with_offset(e3("0", "20", "0")),
            square(),
            vec![
                line("L"),
                arc("R", "180 deg", "1"),
                line("L"),
                arc("R", "180 deg", "1"),
            ],
        ),
    );
    // A round section has no corners: caps go by the nearest profile.
    let mut s = Sketcher::new(&doc);
    s.circle("0", "0", "b");
    let section = doc.add_feature(
        "round section",
        FeatureKind::Sketch(Box::new(
            s.finish(Placement::world().with_offset(e3("0", "30", "0"))),
        )),
    );
    let round = doc.add_feature(
        "round u-bend",
        sweep(
            Placement::world(),
            Profile::Sketch(SketchProfile {
                sketch: section,
                selection: ProfileSelection::All,
            }),
            vec![line("L"), arc("R", "180 deg", "1"), line("L")],
        ),
    );
    let mut names = None;
    for (b, l, r, theta) in [
        (0.5, 2.0, 1.0, 0.5),
        (0.25, 1.0, 0.5, 1.0),
        (1.0, 0.75, 3.0, 0.25),
    ] {
        params(&mut doc, &[("b", b), ("L", l), ("R", r), ("theta", theta)]);
        let model = clean(&doc);
        let area = b * b;
        let v = |body, volume| assert_volume(&model, BodyRef::first(body), volume);
        v(bend, area * (2.0 * l + PI * r));
        v(jog, area * (2.0 * l + 4.0 * r * theta));
        v(ring, area * (2.0 * l + 2.0 * PI * r));
        v(round, PI * area / 4.0 * (2.0 * l + PI * r));

        let cap = |body, role| FaceName::new(body, role);
        let start = centre(&model, bend, &cap(bend, FaceRole::CapStart));
        let end = centre(&model, bend, &cap(bend, FaceRole::CapEnd));
        assert!(close(start, [0.0; 3]), "{start:?}");
        assert!(close(end, [2.0 * r, 0.0, 0.0]), "{end:?}");

        // Side 1 is x = b/2; legs 0 and 4 lie in one plane.
        let leg = |j| piece(&FaceName::new(jog, FaceRole::Side(1)), j);
        let climb = 4.0 * r * kcore::math::sincos(theta).0;
        let first = centre(&model, jog, &leg(0));
        let last = centre(&model, jog, &leg(4));
        assert!(close(first, [b / 2.0, 10.0, l / 2.0]), "{first:?}");
        assert!(close(last, [b / 2.0, 10.0, 1.5 * l + climb]), "{last:?}");

        let found = [bend, jog, ring, round].map(|id| all_named(&model, BodyRef::first(id)));
        // Two in-plane faces plus two faces per piece, plus caps.
        let counts = found.each_ref().map(Vec::len);
        assert_eq!(counts, [2 + 6 + 2, 2 + 10 + 2, 2 + 8, 3 + 2]);
        assert!(
            !found[2]
                .iter()
                .any(|n| matches!(n.role, FaceRole::CapStart | FaceRole::CapEnd))
        );
        assert_eq!(names.get_or_insert_with(|| found.clone()), &found);
    }
}

/// Handles added to a plate and patterned, and a groove cut into a block:
/// a sweep combines and patterns like any tool feature.
/// Plate + `n` handles: `16 * 4 * T + n b^2 (2L + pi R)`; both caps of a
/// handle land on the plate and vanish. Groove of section `b x b` entering
/// at `x = 3` and leaving at `x = 6`: `36 - b^2 (E + pi R / 2 + 3 - R)`.
#[test]
fn sweeps_add_cut_and_pattern() {
    let mut doc = Document::new();
    params(
        &mut doc,
        &[
            ("b", 0.5),
            ("L", 1.0),
            ("R", 1.0),
            ("T", 0.5),
            ("n", 2.0),
            ("E", 2.0),
        ],
    );
    let plate = doc.add_feature(
        "plate",
        FeatureKind::Block {
            placement: Placement::world().with_offset(e3("0", "0", "-T / 2")),
            size: e3("16", "4", "T"),
        },
    );
    let handle = doc.add_feature(
        "handle",
        FeatureKind::Sweep {
            placement: Placement::world().with_offset(e3("-7", "0", "0")),
            profile: square(),
            path: vec![line("L"), arc("R", "180 deg", "1"), line("L")],
            mode: CombineMode::Add(BodyRef::first(plate)),
        },
    );
    let handles = doc.add_feature(
        "handles",
        FeatureKind::Pattern {
            seed: handle,
            target: BodyRef::first(handle),
            layout: PatternLayout::Linear {
                direction: e3("1", "0", "0"),
                spacing: e("5"),
                count: e("n"),
            },
        },
    );
    let block = doc.add_feature(
        "block",
        FeatureKind::Block {
            placement: Placement::world().with_offset(e3("3", "13", "-0.5")),
            size: e3("6", "6", "1"),
        },
    );
    // Heading +y with local x = +X, local y = -Z; the profile reaches
    // above the block, the path starts 1 before it and ends 1 after it.
    let groove = doc.add_feature(
        "groove",
        FeatureKind::Sweep {
            placement: Placement::on(PlacementBase::Explicit {
                origin: e3("3", "9", "0"),
                normal: e3("0", "1", "0"),
                x_dir: e3("1", "0", "0"),
            }),
            profile: rect("-b / 2", "-b", "b / 2", "b"),
            path: vec![line("1 + E"), arc("R", "90 deg", "1"), line("4 - R")],
            mode: CombineMode::Cut(BodyRef::first(block)),
        },
    );
    assert_round_trip(&doc);
    let mut names = None;
    for (b, l, r, t, entry) in [
        (0.5, 1.0, 1.0, 0.5, 2.0),
        (0.25, 0.5, 0.75, 1.0, 1.0),
        (0.75, 2.0, 1.25, 0.25, 3.0),
    ] {
        params(
            &mut doc,
            &[("b", b), ("L", l), ("R", r), ("T", t), ("E", entry)],
        );
        let model = clean(&doc);
        let each = b * b * (2.0 * l + PI * r);
        assert_volume(&model, BodyRef::first(handles), 64.0 * t + 2.0 * each);
        let cut = b * b * (entry + PI * r / 2.0 + 3.0 - r);
        assert_volume(&model, BodyRef::first(groove), 36.0 - cut);
        let found = [handles, groove].map(|id| all_named(&model, BodyRef::first(id)));
        // Plate 6 + 8 per handle. The groove enters one side of the block
        // and leaves an adjacent one, so it splits the top in two: block
        // 7, the groove floor in one piece, each flank in three.
        assert_eq!(found.each_ref().map(Vec::len), [6 + 16, 7 + 1 + 6]);
        assert!(
            !found[0]
                .iter()
                .any(|n| matches!(n.role, FaceRole::CapStart | FaceRole::CapEnd))
        );
        assert!(
            found[0]
                .iter()
                .any(|n| n.feature == handles && n.instance == 1)
        );
        assert_eq!(names.get_or_insert_with(|| found.clone()), &found);
    }
}

/// Path, profile and clearance refusals with the pieces they name.
#[test]
fn sweep_failures_are_typed() {
    let mut doc = Document::new();
    params(&mut doc, &[("b", 0.5)]);
    let mut s = Sketcher::new(&doc);
    s.circle("0", "0", "1");
    s.circle("3", "0", "1");
    let two = doc.add_feature(
        "two circles",
        FeatureKind::Sketch(Box::new(s.finish(Placement::world()))),
    );
    let failure = |kind: FeatureKind| {
        let mut doc = doc.clone();
        let id = doc.add_feature("probe", kind);
        match doc.regenerate().status(id) {
            Some(FeatureStatus::Failed(failure)) => failure.clone(),
            other => panic!("expected a failure, got {other:?}"),
        }
    };
    let refusal = |profile: Profile, path: Vec<PathSegment>| match failure(sweep(
        Placement::world(),
        profile,
        path,
    )) {
        FeatureFailure::PathSweepRefused { reason, pieces, .. } => (reason, pieces),
        other => panic!("expected a sweep refusal, got {other:?}"),
    };
    use SweepPathFaultKind as P;
    use SweepReason as R;
    assert_eq!(
        refusal(square(), vec![]),
        (R::InvalidPath(P::Empty), [None; 2])
    );
    assert_eq!(
        refusal(square(), vec![line("1"), line("0")]),
        (R::InvalidPath(P::Degenerate), [Some(1), None])
    );
    assert_eq!(
        refusal(square(), vec![arc("2", "360 deg", "1")]),
        (R::InvalidPath(P::FullTurn), [Some(0), None])
    );
    // The section reaches b/2 = 0.25 toward the axis at 0.2.
    assert_eq!(
        refusal(square(), vec![line("1"), arc("0.2", "90 deg", "1")]),
        (R::RegionReachesAxis, [Some(1), None])
    );
    // Three quarters of a turn, then straight across the first leg.
    assert_eq!(
        refusal(
            square(),
            vec![line("5"), arc("1", "270 deg", "1"), line("5")]
        ),
        (R::SelfIntersection, [Some(0), Some(2)])
    );
    let bow_tie = poly(&[("0", "0"), ("2", "2"), ("2", "0"), ("0", "1")]);
    let (reason, _) = refusal(bow_tie, vec![line("1")]);
    assert!(
        matches!(reason, R::InvalidRegion(RegionFaultKind::SelfIntersection)),
        "{reason:?}"
    );
    let profile = Profile::Sketch(SketchProfile {
        sketch: two,
        selection: ProfileSelection::All,
    });
    assert_eq!(
        failure(sweep(Placement::world(), profile, vec![line("1")])),
        FeatureFailure::InvalidInput(InputError::SweepNeedsOneProfile { count: 2 })
    );
    // The remaining kinds, through the mapping itself.
    for (refusal, reason) in [
        (SweepRefusal::ClosureMismatch, R::ClosureMismatch),
        (SweepRefusal::AssemblyRejected, R::AssemblyRejected),
        (
            SweepRefusal::CandidateTopologyInvalid { fault_count: 3 },
            R::CandidateTopologyInvalid { fault_count: 3 },
        ),
    ] {
        assert_eq!(R::of(&refusal), (reason, [None; 2]));
    }
}

/// A round bar with a jog: two straight legs on one line. A circle has no
/// corners to say which leg is which, so older documents know them as two
/// pieces of the first leg's face; the generator says which piece of the
/// path made each.
#[test]
fn legs_on_one_line_keep_their_names() {
    use crate::PieceNames::{ByPosition, BySource};
    for (placement, rule, legs) in [
        (
            Placement::world(),
            ByPosition,
            ["piece0/split0", "piece0/split1"],
        ),
        (tilted(), ByPosition, ["piece0/split0", "piece0/split1"]),
        (Placement::world(), BySource, ["piece0", "piece4"]),
        (tilted(), BySource, ["piece0", "piece4"]),
    ] {
        let mut doc = Document::new();
        doc.set_piece_names(rule);
        params(&mut doc, &[("L", 2.0)]);
        let mut sketch = Sketcher::new(&doc);
        sketch.circle("0", "0", "0.5");
        let sketch = doc.add_feature(
            "section",
            FeatureKind::Sketch(Box::new(sketch.finish(placement))),
        );
        let profile = Profile::Sketch(SketchProfile {
            sketch,
            selection: ProfileSelection::All,
        });
        let path = vec![
            line("L"),
            arc("2", "60 deg", "1"),
            arc("2", "120 deg", "-1"),
            arc("2", "60 deg", "1"),
            line("L"),
        ];
        let bar = doc.add_feature("bar", sweep(Placement::world(), profile, path));
        let model = clean(&doc);
        let length = 4.0 + 2.0 * 4.0 * PI / 3.0;
        assert_volume(&model, BodyRef::first(bar), PI * 0.0625 * length);
        let mut steps: Vec<String> = (model.face_names(BodyRef::first(bar)).expect("live"))
            .entries()
            .iter()
            .map(|(_, name)| name.as_ref().expect("named").to_string())
            .filter_map(|name| Some(name.split_once('/')?.1.to_owned()))
            .collect();
        steps.sort();
        let mut expected = [&legs[..], &["piece1", "piece2", "piece3"]].concat();
        expected.sort_unstable();
        assert_eq!(steps, expected);
    }
}
