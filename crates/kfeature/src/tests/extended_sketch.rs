//! A sketch driven by every extended constraint kind, extruded: closed-form
//! volume at three parameter sets in two frames, names stable across them,
//! and a bit-identical text round trip.
//!
//! The profile is a circular sector of radius `R` and angle `alpha` about a
//! fixed point `A`, with a round hole:
//!
//! - `R` is the signed distance of `B` from a vertical construction line
//!   through `A` (`SignedDistancePointLine`, value `-R`: `B` lies right of
//!   the upward line);
//! - the sector arc has length `R alpha` (`ArcLength`), so it turns by
//!   `alpha`;
//! - the hole centre `P` lies on the bisector (`EqualAngle`: the angle from
//!   the bottom edge to the construction line `A P` equals the one from
//!   `A P` to the other edge) at distance `rho` from `A`: on a
//!   construction arc about `A` (`PointOnArc`) that starts at `S`, a point
//!   of the bottom edge (`PointOnSegment`) at horizontal distance `rho`;
//! - the hole is tangent, from above (`TangentLineCurveSided`, left), to a
//!   construction line at offset `g` above the bottom edge
//!   (`ParallelOffset`), so its radius is `rho sin(alpha / 2) - g`.
//!
//! Area `R^2 alpha / 2 - pi (rho sin(alpha / 2) - g)^2`, extruded by `T`.

use ksketch::{Constraint as C, CurveId, ExtendedConstraint as X, LineSide, ProfileSource, Sketch};

use super::blends::{all_named, params};
use super::{assert_measured_volume, e, e3};
use crate::{
    BodyRef, CombineMode, Document, FeatureKind, Placement, PlacementBase, Profile,
    ProfileSelection, SketchDef, SketchProfile, parse_document, write_document,
};

const PI: f64 = core::f64::consts::PI;

fn sector_volume(r: f64, alpha: f64, rho: f64, g: f64, t: f64) -> f64 {
    let (half, _) = kcore::math::sincos(alpha / 2.0);
    let hole = rho * half - g;
    t * (r * r * alpha / 2.0 - PI * hole * hole)
}

fn sector_document(placement: Placement) -> Document {
    let mut doc = Document::new();
    params(
        &mut doc,
        &[
            ("R", 0.04),
            ("alpha", 100.0 * PI / 180.0),
            ("rho", 0.022),
            ("g", 0.004),
            ("T", 0.006),
        ],
    );
    let (r, alpha, rho, g) = (0.04, 100.0 * PI / 180.0, 0.022, 0.004);
    let polar = |radius: f64, angle: f64| {
        let (s, c) = kcore::math::sincos(angle);
        (radius * c, radius * s)
    };
    let mut s = Sketch::new();
    let mut point = |(x, y): (f64, f64)| s.add_point(x, y).expect("point");
    let a = point((0.0, 0.0));
    let b = point((r, 0.0));
    let c = point(polar(r, alpha));
    let v = point((0.0, 0.01));
    let p = point(polar(rho, alpha / 2.0));
    let start = point((rho, 0.0));
    let end = point(polar(rho, 0.9 * PI));
    let t1 = point((0.0, g));
    let t2 = point((r, g));
    let bottom = s.add_line(a, b, false).expect("line");
    let side = s.add_line(a, c, false).expect("line");
    let upright = s.add_line(a, v, true).expect("line");
    let bisector = s.add_line(a, p, true).expect("line");
    let offset = s.add_line(t1, t2, true).expect("line");
    let rim = s.add_arc(a, b, c, false).expect("arc");
    let guide = s.add_arc(a, start, end, true).expect("arc");
    let hole = s
        .add_circle(p, rho * kcore::math::sincos(alpha / 2.0).0 - g, false)
        .expect("circle");
    s.fix_point(a).expect("fix");
    let mut def = SketchDef::new(placement, s);
    for constraint in [
        C::Horizontal { line: bottom }.into(),
        C::Vertical { line: upright }.into(),
        X::EqualAngle {
            a: bottom,
            b: bisector,
            c: bisector,
            d: side,
        }
        .into(),
        X::PointOnSegment {
            point: start,
            line: bottom,
        }
        .into(),
        X::PointOnArc {
            point: p,
            arc: guide,
        }
        .into(),
        X::TangentLineCurveSided {
            line: offset,
            curve: CurveId::Circle(hole),
            side: LineSide::Left,
        }
        .into(),
    ] {
        let constraint: ksketch::AnyConstraint = constraint;
        def.add_constraint(constraint).expect("constraint");
    }
    for (constraint, value) in [
        (
            X::SignedDistancePointLine {
                point: b,
                line: upright,
                value: -r,
            }
            .into(),
            "-R",
        ),
        (
            X::ArcLength {
                arc: rim,
                value: r * alpha,
            }
            .into(),
            "R * alpha",
        ),
        (
            C::HorizontalDistance {
                a,
                b: start,
                value: rho,
            }
            .into(),
            "rho",
        ),
        (
            X::ParallelOffset {
                a: bottom,
                b: offset,
                value: g,
            }
            .into(),
            "g",
        ),
    ] {
        let constraint: ksketch::AnyConstraint = constraint;
        def.add_dimension(constraint, e(value)).expect("dimension");
    }
    let sketch = doc.add_feature("sector sketch", FeatureKind::Sketch(Box::new(def)));
    doc.add_feature(
        "sector plate",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: Profile::Sketch(SketchProfile {
                sketch,
                selection: ProfileSelection::Containing(ProfileSource::Arc(rim)),
            }),
            distance: e("T"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    doc
}

#[test]
fn every_extended_constraint_drives_an_extrusion_in_closed_form() {
    let tilted = Placement::on(PlacementBase::Explicit {
        origin: e3("0.01", "-0.02", "0.03"),
        normal: e3("1", "2", "2"),
        x_dir: e3("2", "-1", "0"),
    })
    .with_rotation(e("25 deg"));
    for placement in [Placement::world(), tilted] {
        let mut doc = sector_document(placement);
        let mut names = None;
        for (r, alpha_deg, rho, g, t) in [
            (0.04, 100.0, 0.022, 0.004, 0.006),
            (0.05, 70.0, 0.03, 0.005, 0.008),
            (0.035, 140.0, 0.018, 0.003, 0.005),
        ] {
            let alpha = alpha_deg * PI / 180.0;
            params(
                &mut doc,
                &[("R", r), ("alpha", alpha), ("rho", rho), ("g", g), ("T", t)],
            );
            let model = doc.regenerate();
            assert!(model.is_clean(), "{:?}", model.records());
            let [body] = model.final_bodies() else {
                panic!("one body");
            };
            assert_measured_volume(&model, *body, sector_volume(r, alpha, rho, g, t));
            let sketch = model.sketch(doc.features()[0].id()).expect("solved");
            assert!(sketch.diagnostics.redundant.is_empty());
            assert!(sketch.diagnostics.conflicting.is_empty());
            // Sector edges, rim, hole, and two caps.
            let found = all_named(&model, *body);
            assert_eq!(found.len(), 6);
            match &names {
                None => names = Some(found),
                Some(first) => assert_eq!(first, &found),
            }

            // The text form is canonical and regenerates bit for bit.
            let text = write_document(&doc);
            let reread = parse_document(&text).expect("parses");
            assert_eq!(reread, doc);
            assert_eq!(write_document(&reread), text);
            let again = reread.regenerate();
            let first = model.measure(*body).expect("measure");
            let second = again.measure(BodyRef::first(doc.features()[1].id()));
            assert_eq!(second.expect("measure"), first);
        }
    }
}

fn extruded(def: SketchDef) -> Document {
    let mut doc = Document::new();
    params(&mut doc, &[("r", 0.004)]);
    let sketch = doc.add_feature("sketch", FeatureKind::Sketch(Box::new(def)));
    doc.add_feature(
        "plate",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: Profile::Sketch(SketchProfile {
                sketch,
                selection: ProfileSelection::All,
            }),
            distance: e("0.005"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    doc
}

/// A 40 x 20 mm rectangle, fully constrained.
fn plate() -> (Sketch, [ksketch::PointId; 4]) {
    let mut s = Sketch::new();
    let p = [(0.0, 0.0), (0.04, 0.0), (0.04, 0.02), (0.0, 0.02)]
        .map(|(x, y)| s.add_point(x, y).expect("point"));
    let l = [0, 1, 2, 3].map(|i| s.add_line(p[i], p[(i + 1) % 4], false).expect("line"));
    s.fix_point(p[0]).expect("fix");
    for k in [
        C::Horizontal { line: l[0] },
        C::Vertical { line: l[1] },
        C::Horizontal { line: l[2] },
        C::Vertical { line: l[3] },
        C::Length {
            line: l[0],
            value: 0.04,
        },
        C::Length {
            line: l[1],
            value: 0.02,
        },
    ] {
        s.add_constraint(k).expect("constraint");
    }
    (s, p)
}

#[test]
fn a_filleted_sketch_extrudes_and_round_trips() {
    let (mut s, p) = plate();
    let fillet = s.fillet(p[2], 0.004).expect("fillet");
    let chamfer = s.chamfer(p[0], [0.003, 0.002]).expect("chamfer");
    assert!(s.arc(fillet.arc).is_ok() && s.line(chamfer.line).is_ok());
    let mut def = SketchDef::new(Placement::world(), s);
    def.bindings.push(crate::DimensionBinding {
        constraint: fillet.radius,
        value: e("r"),
    });
    let mut doc = extruded(def);
    let mut names = None;
    for r in [0.004, 0.012, 0.0005] {
        params(&mut doc, &[("r", r)]);
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        let [body] = model.final_bodies() else {
            panic!("one body");
        };
        let area = 0.04 * 0.02 - (1.0 - PI / 4.0) * r * r - 0.003 * 0.002 / 2.0;
        assert_measured_volume(&model, *body, 0.005 * area);
        let found = all_named(&model, *body);
        assert_eq!(found.len(), 8);
        assert_eq!(names.get_or_insert_with(|| found.clone()), &found);
        let text = write_document(&doc);
        assert_eq!(parse_document(&text).expect("parses"), doc);
    }
}

#[test]
fn free_form_sketch_geometry_is_refused_typed_until_features_take_it() {
    let (mut s, _) = plate();
    let [center, vertex] = [(0.02, 0.01), (0.03, 0.01)].map(|(x, y)| {
        let p = s.add_point(x, y).expect("point");
        s.fix_point(p).expect("fix");
        p
    });
    let ellipse = s
        .add_ellipse(center, vertex, 0.005, false)
        .expect("ellipse");
    let doc = extruded(SketchDef::new(Placement::world(), s));
    let id = doc.features()[0].id();
    let model = doc.regenerate();
    let failure = super::sketch_failures::sketch_failure(model.status(id));
    let crate::SketchFailure::Profile { error, .. } = failure else {
        panic!("{failure:?}");
    };
    assert_eq!(
        *error,
        ksketch::ProfileError::Unsupported {
            source: ProfileSource::Ellipse(ellipse)
        }
    );
    // Saving does not drop it silently: the text does not load.
    assert!(parse_document(&write_document(&doc)).is_err());
}
