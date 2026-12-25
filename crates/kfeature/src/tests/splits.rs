//! Bodies cut by a plane: volumes, which side is which, and names.

use super::blends::{all_named, params};
use super::{
    assert_measured_volume, assert_round_trip, assert_sound, e, e3, input_error, plate_in, tilted,
};
use crate::{
    BodyRef, CombineMode, Document, DrillDef, ExtrudeOptions, FaceName, FaceRef, FaceRole,
    FeatureFailure, FeatureId, FeatureKind, FeatureStatus, GeneralBooleanReason, HoleDepth,
    HoleEntry, HolePositions, InputError, Placement, PlacementBase, SplitKeep,
};

const PI: f64 = core::f64::consts::PI;

/// A plate with a through hole in the middle, to be cut across.
fn drilled(placement: &Placement) -> (Document, FeatureId) {
    let mut doc = Document::new();
    let sizes = [("L", 0.1), ("W", 0.04), ("T", 0.01), ("x", 0.05)];
    params(&mut doc, &sizes);
    let plate = plate_in(&mut doc, placement);
    let hole = doc.add_feature(
        "hole",
        FeatureKind::Hole {
            target: BodyRef::first(plate),
            placement: placement.clone().with_offset(e3("0", "0", "T")),
            position: [e("0.05"), e("W / 2")],
            diameter: e("0.02"),
            depth: HoleDepth::ThroughAll,
        },
    );
    (doc, hole)
}

/// The plane `x = x` of a placement, its normal along local `x`.
fn across(doc: &Document, placement: &Placement) -> Placement {
    let frame = doc.regenerate().placement_frame(placement).expect("frame");
    let number = |v: f64| e(&format!("{v:?}"));
    let triple = |v: kernel::Vec3| [v.x, v.y, v.z].map(number);
    Placement::on(PlacementBase::Explicit {
        origin: triple(frame.origin()),
        normal: triple(frame.x()),
        x_dir: triple(frame.y()),
    })
    .with_offset(e3("0", "0", "x"))
}

/// Area of a disc of radius 0.01 on the lower side of a chord at `h` from
/// its centre.
fn disc_below(h: f64) -> f64 {
    let r: f64 = 0.01;
    if h >= r {
        return PI * r * r;
    }
    if h <= -r {
        return 0.0;
    }
    let half = (r * r - h * h).sqrt();
    let angle = kcore::math::atan2(half, -h);
    r * r * angle + h * half
}

#[test]
fn a_plane_cuts_a_body_in_two() {
    for placement in [Placement::world(), tilted()] {
        let (mut doc, hole) = drilled(&placement);
        let plane = across(&doc, &placement);
        let split = doc.add_feature(
            "split",
            FeatureKind::Split {
                target: BodyRef::first(hole),
                plane: plane.clone(),
                keep: SplitKeep::Both,
            },
        );
        assert_round_trip(&doc);
        let [below, above] = [0, 1].map(|output| BodyRef {
            feature: split,
            output,
        });
        let lower = |x: f64| (x * 0.04 - disc_below(x - 0.05)) * 0.01;
        let whole = lower(0.1);
        for x in [0.02, 0.055, 0.043, 0.08] {
            params(&mut doc, &[("x", x)]);
            for keep in [SplitKeep::Both, SplitKeep::Below, SplitKeep::Above] {
                let kind = &mut doc.feature_mut(split).expect("there").kind;
                if let FeatureKind::Split { keep: k, .. } = kind {
                    *k = keep;
                }
                let model = doc.regenerate();
                assert_sound(&model);
                match keep {
                    SplitKeep::Both => {
                        assert_eq!(model.final_bodies(), [below, above]);
                        assert_measured_volume(&model, below, lower(x));
                        assert_measured_volume(&model, above, whole - lower(x));
                        let start = FaceName::new(split, FaceRole::CapStart);
                        let end = FaceName::new(split, FaceRole::CapEnd);
                        if !(0.04..=0.06).contains(&x) {
                            assert!(all_named(&model, below).contains(&end));
                            assert!(all_named(&model, above).contains(&start));
                        } else {
                            // The hole parts the cut face.
                            assert_eq!(
                                model
                                    .resolve_face_pieces(below, &end)
                                    .map_or(0, |f| f.len()),
                                2
                            );
                        }
                        // The far ends keep theirs.
                        let plate = doc.features()[0].id();
                        let side = |i| FaceName::new(plate, FaceRole::Side(i));
                        assert!(all_named(&model, below).contains(&side(3)));
                        assert!(all_named(&model, above).contains(&side(1)));
                    }
                    SplitKeep::Below => {
                        assert_eq!(model.final_bodies(), [below]);
                        assert_measured_volume(&model, below, lower(x));
                    }
                    SplitKeep::Above => {
                        assert_eq!(model.final_bodies(), [below]);
                        assert_measured_volume(&model, below, whole - lower(x));
                    }
                }
            }
        }
        for x in [-0.01, 0.1, 0.0, 0.2] {
            params(&mut doc, &[("x", x)]);
            for keep in [SplitKeep::Both, SplitKeep::Below, SplitKeep::Above] {
                let kind = &mut doc.feature_mut(split).expect("there").kind;
                if let FeatureKind::Split { keep: k, .. } = kind {
                    *k = keep;
                }
                let model = doc.regenerate();
                assert_eq!(input_error(&model, split), InputError::PlaneMissesBody);
                assert_measured_volume(&model, BodyRef::first(hole), whole);
            }
        }
    }
}

/// Cut in the plane of a face: a boss comes off, and a later feature finds
/// a face by a name from before the cut.
#[test]
fn the_plane_of_a_face_cuts_off_what_stands_on_it() {
    for placement in [Placement::world(), tilted()] {
        let (mut doc, hole) = drilled(&placement);
        params(&mut doc, &[("h", 0.007)]);
        let boss = doc.add_feature(
            "boss",
            FeatureKind::Extrude {
                placement: placement.clone(),
                profile: super::rect("0.005", "0.005", "0.025", "0.03"),
                distance: e("T + h"),
                mode: CombineMode::Add(BodyRef::first(hole)),
                options: Box::new(ExtrudeOptions::default()),
            },
        );
        let top = FaceRef {
            body: BodyRef::first(boss),
            face: FaceName::new(doc.features()[0].id(), FaceRole::CapEnd),
        };
        let split = doc.add_feature(
            "split",
            FeatureKind::Split {
                target: BodyRef::first(boss),
                plane: Placement::on(PlacementBase::OnFace(top)),
                keep: SplitKeep::Both,
            },
        );
        let boss_top = BodyRef {
            feature: split,
            output: 1,
        };
        let taller = doc.add_feature(
            "offset",
            FeatureKind::OffsetFaces {
                target: boss_top,
                faces: vec![(FaceName::new(boss, FaceRole::CapEnd), e("0.002"))],
            },
        );
        assert_round_trip(&doc);
        for h in [0.007, 0.012, 0.003] {
            params(&mut doc, &[("h", h)]);
            let model = doc.regenerate();
            assert_sound(&model);
            let plate = (0.1 * 0.04 - PI * 1e-4) * 0.01;
            assert_measured_volume(&model, BodyRef::first(split), plate);
            let boss = 0.02 * 0.025 * (h + 0.002);
            assert_measured_volume(&model, BodyRef::first(taller), boss);
            // One side alone, although the lower one shows no cut of its own.
            let mut one = doc.clone();
            // The offset would want the second output.
            one.remove_feature(taller).expect("nothing depends on it");
            for (side, volume) in [
                (SplitKeep::Below, plate),
                (SplitKeep::Above, 0.02 * 0.025 * h),
            ] {
                if let FeatureKind::Split { keep, .. } =
                    &mut one.feature_mut(split).expect("there").kind
                {
                    *keep = side;
                }
                let model = one.regenerate();
                assert_sound(&model);
                assert_measured_volume(&model, BodyRef::first(split), volume);
            }
        }
    }
}

/// A plane beside the axis of a countersink cuts its cone in a hyperbola,
/// which the kernel has no curve for. When this fails with "builds now",
/// the two halves must add up to the whole, and that is the test to keep.
#[test]
fn a_cut_along_a_cone_waits_for_hyperbolas() {
    for placement in [Placement::world(), tilted()] {
        let mut doc = Document::new();
        params(
            &mut doc,
            &[("L", 0.1), ("W", 0.04), ("T", 0.01), ("x", 0.05)],
        );
        let plate = plate_in(&mut doc, &placement);
        let plane = across(&doc, &placement);
        let mut def = DrillDef::through(
            BodyRef::first(plate),
            placement.clone().with_offset(e3("0", "0", "T")),
            HolePositions::At(vec![[e("0.05"), e("W / 2")]]),
            e("0.006"),
        );
        def.entry = HoleEntry::Countersink {
            diameter: e("0.012"),
            angle: e("90 deg"),
        };
        let hole = doc.add_feature("hole", FeatureKind::Drill(Box::new(def)));
        let split = doc.add_feature(
            "split",
            FeatureKind::Split {
                target: BodyRef::first(hole),
                plane,
                keep: SplitKeep::Both,
            },
        );
        // Through the axis the cut is two lines, past the cone there is none.
        let cone = PI * 0.003 * (0.036 + 0.018 + 0.009) * 1e-3 / 3.0;
        let whole = 0.1 * 0.04 * 0.01 - PI * 9e-6 * 0.007 - cone;
        for x in [0.05, 0.03, 0.0565] {
            params(&mut doc, &[("x", x)]);
            let model = doc.regenerate();
            assert_sound(&model);
            assert!((model.total_volume().expect("measured") - whole).abs() < 1e-10 * whole);
        }
        for x in [0.052, 0.0545] {
            params(&mut doc, &[("x", x)]);
            let model = doc.regenerate();
            if model.is_clean() {
                assert_sound(&model);
                let total = model.total_volume().expect("measured");
                assert!((total - whole).abs() < 1e-10 * whole);
                panic!("builds now, and nothing is lost");
            }
            let status = model.status(split);
            assert!(
                matches!(
                    status,
                    Some(FeatureStatus::Failed(
                        FeatureFailure::GeneralBooleanRefused {
                            reason: GeneralBooleanReason::NonRepresentableIntersection,
                            ..
                        }
                    ))
                ),
                "{status:?}"
            );
        }
    }
}
