//! Ribs, webs and slots: bands along open sketch paths.

use ksketch::{Constraint as C, LineId, PointId, ProfileSource, Sketch};

use super::blends::{all_named, params};
use super::{
    assert_measured_volume, assert_round_trip, assert_sound, e, e3, input_error, plate_in, tilted,
};
use crate::{
    BodyRef, CombineMode, Document, ExtrudeExtent, ExtrudeOptions, FaceName, FaceRole, FeatureId,
    FeatureKind, InputError, PathProfile, Placement, Profile, SketchDef,
};

const PI: f64 = core::f64::consts::PI;

/// An open path of two legs at a right angle: points, lines, lengths.
fn corner() -> (
    Sketch,
    [PointId; 3],
    [LineId; 2],
    [ksketch::ConstraintId; 2],
) {
    let mut s = Sketch::new();
    let p =
        [(0.02, 0.01), (0.07, 0.01), (0.07, 0.035)].map(|(x, y)| s.add_point(x, y).expect("point"));
    let l = [
        s.add_line(p[0], p[1], false).expect("line"),
        // Drawn against the direction of the path.
        s.add_line(p[2], p[1], false).expect("line"),
    ];
    s.fix_point(p[0]).expect("fix");
    s.add_constraint(C::Horizontal { line: l[0] })
        .expect("level");
    s.add_constraint(C::Vertical { line: l[1] })
        .expect("upright");
    let sizes = [(l[0], 0.05), (l[1], 0.025)].map(|(line, value)| {
        s.add_constraint(C::Length { line, value })
            .expect("a length")
    });
    (s, p, l, sizes)
}

fn band(sketch: FeatureId, path: Vec<ProfileSource>, mode: CombineMode) -> FeatureKind {
    FeatureKind::Extrude {
        placement: Placement::world(),
        profile: Profile::Path(PathProfile {
            sketch,
            path,
            thickness: e("t"),
        }),
        distance: e("h"),
        mode,
        options: Box::default(),
    }
}

/// Area of a band of width `t` along legs `a` and `b` at a right angle:
/// round ends, a quarter disc outside the corner, and a square inside it
/// that both legs cover.
fn band_area([a, b, t]: [f64; 3]) -> f64 {
    let r = t / 2.0;
    (a + b) * t + PI * r * r + PI * r * r / 4.0 - r * r
}

#[test]
fn a_rib_stands_on_a_plate_along_its_path() {
    for placement in [Placement::world(), tilted()] {
        let (s, _, l, sizes) = corner();
        let mut doc = Document::new();
        params(&mut doc, &[("L", 0.12), ("W", 0.06), ("T", 0.01)]);
        params(
            &mut doc,
            &[("a", 0.05), ("b", 0.025), ("t", 0.004), ("h", 0.02)],
        );
        let plate = plate_in(&mut doc, &placement);
        let on_top = placement.clone().with_offset(e3("0", "0", "T"));
        let def = SketchDef::new(on_top, s)
            .for_layout()
            .bind(sizes[0], e("a"))
            .bind(sizes[1], e("b"));
        let sketch = doc.add_feature("path", FeatureKind::Sketch(Box::new(def)));
        let path = l.map(ProfileSource::Line);
        let add = CombineMode::Add(BodyRef::first(plate));
        let rib = doc.add_feature("rib", band(sketch, path.to_vec(), add));
        assert_round_trip(&doc);
        let role = |role| FaceName::new(rib, role);
        let side = |along, right| role(FaceRole::PathSide { along, right });
        for [a, b, t, h] in [
            [0.05, 0.025, 0.004, 0.02],
            [0.07, 0.03, 0.006, 0.01],
            [0.03, 0.04, 0.002, 0.03],
        ] {
            params(&mut doc, &[("a", a), ("b", b), ("t", t), ("h", h)]);
            let model = doc.regenerate();
            assert_sound(&model);
            let expected = 0.12 * 0.06 * 0.01 + band_area([a, b, t]) * h;
            assert_measured_volume(&model, BodyRef::first(rib), expected);
            let mut expected = vec![
                role(FaceRole::CapEnd),
                role(FaceRole::PathEnd { last: false }),
                role(FaceRole::PathEnd { last: true }),
                role(FaceRole::PathCorner(path[0])),
            ];
            for along in path {
                expected.extend([side(along, false), side(along, true)]);
            }
            let mut found = all_named(&model, BodyRef::first(rib));
            found.retain(|name| name.feature == rib);
            expected.sort();
            assert_eq!(found, expected);
            // The path turns left, so the corner is on the right of the
            // first leg, whose right side faces down.
            let face = model.resolve_face(BodyRef::first(rib), &side(path[0], true));
            let frame = model.placement_frame(&placement).expect("frame");
            let super::Support::Plane { normal, .. } =
                super::support(&model, &face.expect("named"))
            else {
                panic!("a plane");
            };
            assert!((normal + frame.y()).norm() < 1e-12);
        }

        // As a slot through everything.
        let kind = &mut doc.feature_mut(rib).expect("there").kind;
        if let FeatureKind::Extrude { mode, options, .. } = kind {
            *mode = CombineMode::Cut(BodyRef::first(plate));
            **options = ExtrudeOptions {
                extent: ExtrudeExtent::ThroughAll { both: true },
                ..ExtrudeOptions::default()
            };
        }
        let model = doc.regenerate();
        assert_sound(&model);
        let expected = (0.12 * 0.06 - band_area([0.03, 0.04, 0.002])) * 0.01;
        assert_measured_volume(&model, BodyRef::first(rib), expected);

        // Paths that are none.
        let [a, b] = path;
        let missing = ProfileSource::Line(LineId::from_raw(77));
        for (path, expected) in [
            (vec![], InputError::NotAPathSegment(None)),
            (vec![a, missing], InputError::NotAPathSegment(Some(missing))),
            (vec![a, b, a], InputError::PathNotConnected(a)),
        ] {
            doc.feature_mut(rib).expect("there").kind = band(sketch, path, CombineMode::NewBody);
            assert_eq!(input_error(&doc.regenerate(), rib), expected);
        }
        params(&mut doc, &[("t", 0.0)]);
        doc.feature_mut(rib).expect("there").kind = band(sketch, vec![a, b], CombineMode::NewBody);
        assert!(matches!(
            input_error(&doc.regenerate(), rib),
            InputError::NonPositive { .. }
        ));
    }
}

/// A leg that runs on into an arc without a corner: Pappus.
#[test]
fn a_band_follows_an_arc() {
    let mut s = Sketch::new();
    let p = [(0.0, 0.0), (0.03, 0.0), (0.05, 0.02), (0.03, 0.02)]
        .map(|(x, y)| s.add_point(x, y).expect("point"));
    let line = s.add_line(p[0], p[1], false).expect("line");
    let arc = s.add_arc(p[3], p[1], p[2], false).expect("arc");
    for point in p {
        s.fix_point(point).expect("fix");
    }
    for placement in [Placement::world(), tilted()] {
        // Backwards along both.
        let path = [ProfileSource::Arc(arc), ProfileSource::Line(line)];
        let mut doc = Document::new();
        params(&mut doc, &[("t", 0.006), ("h", 0.01)]);
        let def = SketchDef::new(placement, s.clone()).for_layout();
        let sketch = doc.add_feature("path", FeatureKind::Sketch(Box::new(def)));
        let bar = doc.add_feature("bar", band(sketch, path.to_vec(), CombineMode::NewBody));
        assert_round_trip(&doc);
        for t in [0.006, 0.01, 0.03] {
            params(&mut doc, &[("t", t)]);
            let model = doc.regenerate();
            assert_sound(&model);
            let area = (0.03 + PI * 0.01) * t + PI * t * t / 4.0;
            assert_measured_volume(&model, BodyRef::first(bar), area * 0.01);
            let found = all_named(&model, BodyRef::first(bar));
            assert_eq!(found.len(), 8);
            // Reversed, the arc turns right: its inside is on the right.
            let inside = FaceRole::PathSide {
                along: path[0],
                right: true,
            };
            let face = model.resolve_face(BodyRef::first(bar), &FaceName::new(bar, inside));
            let super::Support::Cylinder { radius, .. } =
                super::support(&model, &face.expect("named"))
            else {
                panic!("a cylinder");
            };
            assert!((radius - (0.02 - t / 2.0)).abs() < 1e-12);
        }
        // The sketch has no profile to take.
        if let Some(FeatureKind::Extrude { profile, .. }) =
            doc.feature_mut(bar).map(|f| &mut f.kind)
        {
            *profile = Profile::Sketch(crate::SketchProfile {
                sketch,
                selection: crate::ProfileSelection::All,
            });
        }
        let model = doc.regenerate();
        let status = model.status(bar);
        assert!(
            matches!(
                status,
                Some(crate::FeatureStatus::Failed(crate::FeatureFailure::Sketch(failure)))
                    if **failure == crate::SketchFailure::NoProfile
            ),
            "{status:?}"
        );
    }
}
