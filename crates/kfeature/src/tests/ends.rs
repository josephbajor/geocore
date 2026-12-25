//! Extrusions that end at a face or go through everything.

use super::blends::{all_named, params};
use super::{
    assert_measured_volume, assert_round_trip, assert_sound, e, e3, input_error, plate_in, poly,
    rect, tilted,
};
use crate::{
    BodyRef, CombineMode, Document, ExtrudeDraft, ExtrudeExtent, ExtrudeOptions, ExtrudeWall,
    FaceName, FaceRef, FaceRole, FeatureId, FeatureKind, InputError, Placement, PlacementBase,
    Profile,
};

fn extrude(
    placement: Placement,
    profile: Profile,
    distance: &str,
    mode: CombineMode,
    extent: ExtrudeExtent,
) -> FeatureKind {
    FeatureKind::Extrude {
        placement,
        profile,
        distance: e(distance),
        mode,
        options: Box::new(ExtrudeOptions {
            extent,
            ..ExtrudeOptions::default()
        }),
    }
}

fn options(doc: &mut Document, id: FeatureId) -> &mut ExtrudeOptions {
    match &mut doc.feature_mut(id).expect("there").kind {
        FeatureKind::Extrude { options, .. } => options,
        _ => panic!("not an extrusion"),
    }
}

#[test]
fn a_cut_goes_through_all_one_way_or_both() {
    for placement in [Placement::world(), tilted()] {
        let mut doc = Document::new();
        params(
            &mut doc,
            &[("L", 0.1), ("W", 0.05), ("T", 0.02), ("z", 0.005)],
        );
        let plate = plate_in(&mut doc, &placement);
        let target = BodyRef::first(plate);
        let cut = doc.add_feature(
            "slot",
            extrude(
                placement.clone().with_offset(e3("0", "0", "z")),
                rect("0.02", "0.01", "0.05", "0.02"),
                "s",
                CombineMode::Cut(target),
                ExtrudeExtent::ThroughAll { both: false },
            ),
        );
        params(&mut doc, &[("s", 0.001)]);
        assert_round_trip(&doc);
        let area = 0.03 * 0.01;
        for (t, z, s, both, depth) in [
            (0.02, 0.005, 0.001, false, 0.015),
            (0.05, 0.005, 0.001, false, 0.045),
            (0.05, 0.02, -0.001, false, 0.02),
            (0.03, 0.01, 0.001, true, 0.03),
            (0.06, 0.05, -0.002, true, 0.06),
        ] {
            params(&mut doc, &[("T", t), ("z", z), ("s", s)]);
            options(&mut doc, cut).extent = ExtrudeExtent::ThroughAll { both };
            let model = doc.regenerate();
            assert_sound(&model);
            let expected = 0.1 * 0.05 * t - area * depth;
            assert_measured_volume(&model, BodyRef::first(cut), expected);
            // The plane of a one-way cut is its floor.
            let floor = FaceName::new(cut, FaceRole::CapStart);
            let found = all_named(&model, BodyRef::first(cut));
            assert_eq!(found.contains(&floor), !both);
        }
        params(&mut doc, &[("s", 0.0)]);
        assert_eq!(
            input_error(&doc.regenerate(), cut),
            InputError::ZeroDistance
        );
        params(&mut doc, &[("s", 0.001)]);
        if let Some(FeatureKind::Extrude { mode, .. }) = doc.feature_mut(cut).map(|f| &mut f.kind) {
            *mode = CombineMode::NewBody;
        }
        assert_eq!(
            input_error(&doc.regenerate(), cut),
            InputError::ThroughAllNeedsTarget
        );
    }
}

/// A wedge over `[0, 0.1] x [0, 0.05]` whose top rises from `p` to `q` along
/// local `x`; its top face, and its placement.
fn wedge(placement: &Placement) -> (Document, FeatureId, FaceRef) {
    let mut doc = Document::new();
    params(&mut doc, &[("p", 0.02), ("q", 0.05), ("o", 0.0)]);
    let frame = doc.regenerate().placement_frame(placement).expect("frame");
    let triple = |v: kernel::Vec3| [v.x, v.y, v.z].map(|v| e(&format!("{v:?}")));
    // Local x and z of `placement`, extruded along its y.
    let side = Placement::on(PlacementBase::Explicit {
        origin: triple(frame.point_at(0.0, 0.05, 0.0)),
        normal: triple(-frame.y()),
        x_dir: triple(frame.x()),
    });
    let wedge = doc.add_feature(
        "wedge",
        extrude(
            side,
            poly(&[("0", "0"), ("0.1", "0"), ("0.1", "q"), ("0", "p")]),
            "0.05",
            CombineMode::NewBody,
            ExtrudeExtent::OneSided,
        ),
    );
    let face = FaceRef {
        body: BodyRef::first(wedge),
        face: FaceName::new(wedge, FaceRole::Side(2)),
    };
    (doc, wedge, face)
}

/// A post beside the wedge that ends in the plane of its sloping top, then
/// past it and short of it, from below and from above.
#[test]
fn an_extrusion_ends_at_a_slanted_face() {
    for placement in [Placement::world(), tilted()] {
        let (mut doc, _, face) = wedge(&placement);
        params(&mut doc, &[("z", 0.0)]);
        let post = doc.add_feature(
            "post",
            extrude(
                placement.clone().with_offset(e3("0", "0", "z")),
                rect("0.02", "0.06", "0.05", "0.08"),
                "o",
                CombineMode::NewBody,
                ExtrudeExtent::UpToFace(face),
            ),
        );
        assert_round_trip(&doc);
        let mut names = None;
        for [p, q, z, o] in [
            [0.02, 0.05, 0.0, 0.0],
            [0.02, 0.05, 0.0, 0.004],
            [0.02, 0.05, 0.0, -0.004],
            [0.04, 0.01, 0.0, 0.002],
            [0.02, 0.05, 0.09, 0.0],
            [0.02, 0.05, 0.09, 0.003],
        ] {
            params(&mut doc, &[("p", p), ("q", q), ("z", z), ("o", o)]);
            let model = doc.regenerate();
            assert_sound(&model);
            let slope = (q - p) / 0.1;
            // The mean height is the height over the profile's centroid.
            let level = p + slope * 0.035 - z;
            let height = level.abs() + o * (1.0 + slope * slope).sqrt();
            let body = BodyRef::first(post);
            assert_measured_volume(&model, body, 0.03 * 0.02 * height);
            let found = all_named(&model, body);
            assert_eq!(found.len(), 6);
            assert_eq!(*names.get_or_insert_with(|| found.clone()), found);
            assert!(found.contains(&FaceName::new(post, FaceRole::CapEnd)));
        }

        // Walls end there as well.
        params(
            &mut doc,
            &[("p", 0.02), ("q", 0.05), ("z", 0.0), ("o", 0.0)],
        );
        options(&mut doc, post).wall = Some(ExtrudeWall {
            outward: e("0"),
            inward: e("0.003"),
        });
        let model = doc.regenerate();
        assert_sound(&model);
        let level = 0.02 + 0.3 * 0.035;
        let area = 0.03 * 0.02 - 0.024 * 0.014;
        assert_measured_volume(&model, BodyRef::first(post), area * level);
        options(&mut doc, post).wall = None;

        options(&mut doc, post).draft = Some(ExtrudeDraft {
            angle: e("0.05"),
            folded: false,
        });
        assert_eq!(
            input_error(&doc.regenerate(), post),
            InputError::DraftToSlantedFace
        );
        options(&mut doc, post).draft = None;
        // The face runs through the profile; the offset takes the end back.
        for (z, o) in [(0.03, 0.0), (0.0, -0.03)] {
            params(&mut doc, &[("z", z), ("o", o)]);
            assert_eq!(
                input_error(&doc.regenerate(), post),
                InputError::EndFaceMeetsProfile
            );
        }
        let along = FaceName::new(doc.features()[0].id(), FaceRole::Side(1));
        if let ExtrudeExtent::UpToFace(face) = &mut options(&mut doc, post).extent {
            face.face = along;
        }
        assert_eq!(
            input_error(&doc.regenerate(), post),
            InputError::EndFaceAlongExtrusion
        );
    }
}

/// Up to a parallel face, with a draft, and cutting down to a depth measured
/// from the bottom.
#[test]
fn an_extrusion_ends_at_a_parallel_face_and_past_it() {
    for placement in [Placement::world(), tilted()] {
        let mut doc = Document::new();
        params(
            &mut doc,
            &[("L", 0.1), ("W", 0.05), ("T", 0.02), ("o", -0.005)],
        );
        let plate = plate_in(&mut doc, &placement);
        let face = |role| FaceRef {
            body: BodyRef::first(plate),
            face: FaceName::new(plate, role),
        };
        // Down from the top, leaving a floor of `-o`.
        let pocket = doc.add_feature(
            "pocket",
            extrude(
                placement.clone().with_offset(e3("0", "0", "T")),
                rect("0.02", "0.01", "0.05", "0.03"),
                "o",
                CombineMode::Cut(BodyRef::first(plate)),
                ExtrudeExtent::UpToFace(face(FaceRole::CapStart)),
            ),
        );
        // From under the plate up to its top, tapering.
        let post = doc.add_feature(
            "post",
            extrude(
                placement.clone().with_offset(e3("0", "0.1", "-0.01")),
                rect("0", "0", "0.03", "0.02"),
                "0",
                CombineMode::NewBody,
                ExtrudeExtent::UpToFace(face(FaceRole::CapEnd)),
            ),
        );
        options(&mut doc, post).draft = Some(ExtrudeDraft {
            angle: e("0.1"),
            folded: false,
        });
        assert_round_trip(&doc);
        for (t, o) in [(0.02, -0.005), (0.03, -0.002), (0.012, 0.0)] {
            params(&mut doc, &[("T", t), ("o", o)]);
            let model = doc.regenerate();
            assert_sound(&model);
            let expected = 0.1 * 0.05 * t - 0.03 * 0.02 * (t + o);
            assert_measured_volume(&model, BodyRef::first(pocket), expected);
            // Prismatoid: every side moves by the same amount.
            let h = t + 0.01;
            let (sin, cos) = kcore::math::sincos(0.1);
            let found = model
                .measure(BodyRef::first(post))
                .expect("measured")
                .volume;
            let volume = |shift: f64| {
                let area = |k: f64| (0.03 + 2.0 * k * shift) * (0.02 + 2.0 * k * shift);
                h * (area(0.0) + 4.0 * area(0.5) + area(1.0)) / 6.0
            };
            let shift = h * sin / cos;
            let near = |v: f64| (found - v).abs() < 1e-12 * v;
            assert!(near(volume(-shift)) || near(volume(shift)), "{found}");
        }
        params(&mut doc, &[("o", -0.05)]);
        assert_eq!(
            input_error(&doc.regenerate(), pocket),
            InputError::EndFaceMeetsProfile
        );
    }
}

/// Over an ellipse and over a spline closed by a line, up to a face
/// parallel to the sketch and past it. A slanted end is cut off by a half
/// space as large as the solid, and how large a solid with such a face is
/// cannot be asked yet; the cut itself would be the next refusal.
#[test]
fn an_extrusion_of_a_free_form_outline_ends_at_a_face() {
    use super::derived_sketch::extrude as over;
    use crate::geom::GeomError;
    use crate::{FeatureFailure, FeatureStatus, SketchDef};
    use ksketch::{ExtendedConstraint as X, Sketch, SplineKind};
    let outlines = [true, false].map(|ellipse| {
        let mut s = Sketch::new();
        let at = [
            (0.03, 0.08),
            (0.05, 0.08),
            (0.03, 0.09),
            (0.01, 0.08),
            (0.03, 0.07),
        ]
        .map(|(x, y)| s.add_point(x, y).expect("point"));
        for point in at {
            s.fix_point(point).expect("fix");
        }
        if ellipse {
            let ellipse = (s.add_ellipse(at[0], at[1], 0.01, false)).expect("ellipse");
            let value = 0.01;
            s.add_extended_constraint(X::MinorSemiAxis { ellipse, value })
                .expect("second axis");
            return (s, PI * 0.02 * 0.01);
        }
        let through = [at[1], at[2], at[3], at[4], at[1]];
        s.add_spline(SplineKind::Interpolated, &through[..4], false)
            .expect("spline");
        s.add_line(at[4], at[1], false).expect("line");
        // Three cubics through four points, zero second derivatives at the
        // ends: checked below against the same outline over a given height.
        (s, f64::NAN)
    });
    // Each in one placement: such a solid takes seconds to build unoptimized.
    for ((outline, area), placement) in outlines.iter().zip([Placement::world(), tilted()]) {
        let (mut doc, _, slanted) = wedge(&placement);
        params(
            &mut doc,
            &[("T", 0.02), ("L", 0.1), ("W", 0.05), ("h", 0.03)],
        );
        let shifted = placement.clone().with_offset(e3("0", "0", "-0.01"));
        let sketch = doc.add_feature(
            "sketch",
            FeatureKind::Sketch(Box::new(SketchDef::new(shifted, outline.clone()))),
        );
        let plain = doc.add_feature("plain", over(sketch, "h"));
        let plate = plate_in(&mut doc, &placement);
        let mut kind = over(sketch, "o");
        if let FeatureKind::Extrude { options, .. } = &mut kind {
            options.extent = ExtrudeExtent::UpToFace(FaceRef {
                body: BodyRef::first(plate),
                face: FaceName::new(plate, FaceRole::CapEnd),
            });
        }
        let post = doc.add_feature("post", kind);
        assert_round_trip(&doc);
        let mut kept = crate::Regenerator::new();
        for [t, o] in [[0.02, 0.0], [0.03, -0.004]] {
            params(&mut doc, &[("T", t), ("o", o)]);
            let model = kept.regenerate(&doc);
            assert!(model.is_clean(), "{:?}", model.records());
            let volume = |id| model.measure(BodyRef::first(id)).expect("solid").volume;
            let area = if area.is_nan() {
                volume(plain) / 0.03
            } else {
                *area
            };
            let expected = area * (t + 0.01 + o);
            assert!((volume(post) - expected).abs() < 1e-9 * expected, "{t} {o}");
            assert!(volume(post) > 1e-6);
        }
        params(&mut doc, &[("o", 0.0)]);
        options(&mut doc, post).extent = ExtrudeExtent::UpToFace(slanted);
        let model = kept.regenerate(&doc);
        assert!(
            matches!(
                model.status(post),
                Some(FeatureStatus::Failed(FeatureFailure::Geometry(
                    GeomError::UnsupportedSurface(_)
                )))
            ),
            "{:?}",
            model.status(post)
        );
    }
}

const PI: f64 = core::f64::consts::PI;
