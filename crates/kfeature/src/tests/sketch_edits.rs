//! Sketches in a document that are trimmed, extended, split, offset and
//! dragged: each edited document is saved and loaded as itself, and follows
//! its parameters to closed-form areas in world and tilted placements.

use ksketch::{
    Constraint as C, CurveEnd, DragOutcome, ExtendedConstraint as X, PointId, ProfileSource,
    Sketch, SketchError, SplitAt,
};

use super::blends::{all_named, params};
use super::derived_sketch::extrude;
use super::saved_text::assert_same_when_loaded;
use super::sketch_failures::sketch_failure;
use super::{assert_measured_volume, assert_sound, e, tilted};
use crate::{
    BodyRef, ConstraintRule, Document, FaceName, FaceRole, FeatureId, FeatureKind, Placement,
    Profile, ProfileSelection, SketchDef, SketchEditError, SketchFailure,
};

const PI: f64 = core::f64::consts::PI;
/// Height of every solid.
const H: f64 = 0.01;

/// A sketch whose points are placed from a fixed origin by expressions.
struct Drawing {
    doc: Document,
    def: SketchDef,
    origin: PointId,
}

impl Drawing {
    fn new(placement: Placement, values: &[(&str, f64)]) -> Drawing {
        let mut doc = Document::new();
        params(&mut doc, values);
        let mut s = Sketch::new();
        let origin = s.add_point(0.0, 0.0).expect("point");
        s.fix_point(origin).expect("fix");
        Drawing {
            doc,
            def: SketchDef::new(placement, s),
            origin,
        }
    }

    fn at(&mut self, x: &str, y: &str) -> PointId {
        let scope = self.doc.parameters().evaluate().scope;
        let [vx, vy] = [x, y].map(|v| e(v).eval(&scope).expect("a value"));
        let b = self.def.sketch.add_point(vx, vy).expect("point");
        let a = self.origin;
        self.def
            .add_dimension(C::HorizontalDistance { a, b, value: vx }, e(x))
            .expect("x");
        self.def
            .add_dimension(C::VerticalDistance { a, b, value: vy }, e(y))
            .expect("y");
        b
    }

    fn line(&mut self, a: PointId, b: PointId, construction: bool) -> ProfileSource {
        ProfileSource::Line(self.def.sketch.add_line(a, b, construction).expect("line"))
    }

    /// The sketch and its extrusion over the selected profile.
    fn solid(mut self, selection: ProfileSelection) -> (Document, FeatureId, BodyRef) {
        let kind = FeatureKind::Sketch(Box::new(self.def));
        let sketch = self.doc.add_feature("sketch", kind);
        let mut kind = extrude(sketch, "0.01");
        if let FeatureKind::Extrude {
            profile: Profile::Sketch(profile),
            ..
        } = &mut kind
        {
            profile.selection = selection;
        }
        let block = self.doc.add_feature("block", kind);
        (self.doc, sketch, BodyRef::first(block))
    }
}

/// At every set of values the solid has the area and one set of names.
fn follows(doc: &mut Document, body: BodyRef, cases: &[(&[(&str, f64)], f64)]) {
    let mut names = None;
    for (values, area) in cases {
        params(doc, values);
        let model = assert_same_when_loaded(doc);
        assert_sound(&model);
        assert_measured_volume(&model, body, area * H);
        let found = all_named(&model, body);
        assert_eq!(*names.get_or_insert_with(|| found.clone()), found);
    }
}

/// A plate whose right part is cut away at a line across it, the line's
/// stubs with it. The dimension of what was cut is still there.
#[test]
fn a_trimmed_outline_follows_its_parameters() {
    for placement in [Placement::world(), tilted()] {
        let mut d = Drawing::new(placement, &[("L", 0.1), ("W", 0.05), ("c", 0.04)]);
        let origin = d.origin;
        let (b, r, t) = (d.at("L", "0"), d.at("L", "W"), d.at("0", "W"));
        let (low, high) = (d.at("c", "-0.01"), d.at("c", "W + 0.01"));
        let base = d.line(origin, b, false);
        let top = d.line(r, t, false);
        d.line(t, origin, false);
        let across = d.line(low, high, false);
        let ProfileSource::Line(line) = base else {
            panic!("a line")
        };
        d.def
            .add_measure("run", C::Length { line, value: 1.0 })
            .expect("measure");
        // The part to the right has no other end to be cut at.
        let before = d.def.clone();
        assert_eq!(
            d.def.trim(base, [0.02, 0.0], Some(&[top])),
            Err(SketchEditError::Sketch(SketchError::NoIntersection(base)))
        );
        assert_eq!(d.def, before);
        for (curve, pick) in [
            (base, [0.09, 0.0]),
            (top, [0.09, 0.05]),
            (across, [0.04, -0.005]),
            (across, [0.04, 0.055]),
        ] {
            let edit = d.def.trim(curve, pick, None).expect("trims");
            assert_eq!(edit.pieces, [curve]);
            let by = ProfileSelection::Containing(curve);
            assert_eq!(by.after(curve, &edit), [by]);
        }
        let (mut doc, sketch, body) = d.solid(ProfileSelection::Containing(across));
        follows(
            &mut doc,
            body,
            &[
                (&[], 0.04 * 0.05),
                (&[("c", 0.07)], 0.07 * 0.05),
                (&[("L", 0.2), ("W", 0.03), ("c", 0.15)], 0.15 * 0.03),
            ],
        );
        // The length of the line as it was drawn.
        let model = doc.regenerate();
        let (_, run) = &model.sketch(sketch).expect("solved").measures[0];
        assert!((run - 0.2).abs() < 1e-9, "{run}");
    }
}

/// A disc cut to its upper half: the circle's id is gone, its radius drives
/// the arc.
#[test]
fn a_trimmed_circle_is_selected_by_its_arc() {
    for placement in [Placement::world(), tilted()] {
        let mut d = Drawing::new(placement, &[("r", 0.02)]);
        let (a, b) = (d.at("-0.1", "0"), d.at("0.1", "0"));
        let chord = d.line(a, b, false);
        let id = d.def.sketch.add_circle(d.origin, 0.02, false);
        let id = id.expect("circle");
        let radius = C::Radius {
            curve: id.into(),
            value: 0.02,
        };
        d.def.add_dimension(radius, e("r")).expect("radius");
        let circle = ProfileSource::Circle(id);
        let edit = d.def.trim(circle, [0.0, -0.02], None).expect("trims");
        for x in [-0.09, 0.09] {
            d.def.trim(chord, [x, 0.0], None).expect("trims");
        }
        let offered = ProfileSelection::Containing(circle).after(circle, &edit);
        let [selection @ ProfileSelection::Containing(ProfileSource::Arc(_))] = offered[..] else {
            panic!("{offered:?}")
        };
        let (mut doc, _, body) = d.solid(selection);
        let area = |r: f64| PI * r * r / 2.0;
        follows(
            &mut doc,
            body,
            &[
                (&[], area(0.02)),
                (&[("r", 0.05)], area(0.05)),
                (&[("r", 0.003)], area(0.003)),
            ],
        );
    }
}

/// A base drawn too short is brought to the right side, whose stub goes.
#[test]
fn an_extended_line_follows_what_it_was_extended_to() {
    for placement in [Placement::world(), tilted()] {
        let mut d = Drawing::new(placement, &[("L", 0.1), ("W", 0.05), ("a", 0.03)]);
        let origin = d.origin;
        let (short, low) = (d.at("a", "0"), d.at("L", "-0.01"));
        let (r, t) = (d.at("L", "W"), d.at("0", "W"));
        let base = d.line(origin, short, false);
        let right = d.line(low, r, false);
        d.line(r, t, false);
        d.line(t, origin, false);
        let edit = d.def.extend(base, CurveEnd::End, None).expect("extends");
        assert_eq!(edit.pieces, [base]);
        d.def.trim(right, [0.1, -0.005], None).expect("trims");
        let (mut doc, _, body) = d.solid(ProfileSelection::All);
        follows(
            &mut doc,
            body,
            &[
                (&[], 0.1 * 0.05),
                (&[("L", 0.14), ("a", 0.05)], 0.14 * 0.05),
                (&[("L", 0.08), ("W", 0.02)], 0.08 * 0.02),
            ],
        );
    }
}

/// A side in two: either piece selects the profile.
#[test]
fn a_split_side_follows_its_parameters() {
    for (placement, which) in [(Placement::world(), 0), (tilted(), 1)] {
        let mut d = Drawing::new(placement, &[("L", 0.1), ("W", 0.05)]);
        let corners = [d.origin, d.at("L", "0"), d.at("L", "W"), d.at("0", "W")];
        let sides = [0, 1, 2, 3].map(|i| d.line(corners[i], corners[(i + 1) % 4], false));
        let at = [SplitAt::Near([0.03, 0.0])];
        let edit = d.def.split(sides[0], &at).expect("splits");
        assert_eq!((edit.pieces.len(), edit.pieces[0]), (2, sides[0]));
        let offered = ProfileSelection::Containing(sides[0]).after(sides[0], &edit);
        assert_eq!(offered.len(), 2);
        let other = ProfileSelection::Containing(sides[1]);
        assert_eq!(other.after(sides[0], &edit), [other]);
        let (mut doc, _, body) = d.solid(offered[which]);
        follows(
            &mut doc,
            body,
            &[
                (&[], 0.1 * 0.05),
                (&[("L", 0.15)], 0.15 * 0.05),
                (&[("L", 0.12), ("W", 0.02)], 0.12 * 0.02),
            ],
        );
        // The pieces lie on one line and bound one face, under the name of
        // the side that was split.
        let names = all_named(&doc.regenerate(), body);
        let side = FaceName::new(body.feature, FaceRole::SketchSide(sides[0]));
        assert!(names.len() == 6 && names.contains(&side), "{names:?}");
    }
}

/// A closed curve in pieces is a cylinder with one face still; an ellipse
/// and an arc as well.
#[test]
fn a_split_curve_bounds_one_face() {
    for placement in [Placement::world(), tilted()] {
        let mut d = Drawing::new(placement.clone(), &[("r", 0.02)]);
        let id = d.def.sketch.add_circle(d.origin, 0.02, false);
        let id = id.expect("circle");
        let radius = C::Radius {
            curve: id.into(),
            value: 0.02,
        };
        d.def.add_dimension(radius, e("r")).expect("radius");
        let circle = ProfileSource::Circle(id);
        let at = [[0.03, 0.0], [0.0, 0.03], [-0.03, -0.03]].map(SplitAt::Near);
        let edit = d.def.split(circle, &at).expect("splits");
        assert_eq!(edit.pieces.len(), 3);
        // One of the arcs once more.
        let again = [SplitAt::Near([0.02, 0.02])];
        let pieces = d.def.split(edit.pieces[0], &again).expect("splits").pieces;
        assert_eq!(pieces.len(), 2);
        let (mut doc, _, body) = d.solid(ProfileSelection::Containing(pieces[1]));
        let area = |r: f64| PI * r * r;
        follows(
            &mut doc,
            body,
            &[(&[], area(0.02)), (&[("r", 0.03)], area(0.03))],
        );
        assert_eq!(all_named(&doc.regenerate(), body).len(), 3);

        let mut d = Drawing::new(placement, &[("a", 0.03)]);
        let vertex = d.at("a", "0");
        let s = &mut d.def.sketch;
        let ellipse = s.add_ellipse(d.origin, vertex, 0.02, false);
        let ellipse = ellipse.expect("ellipse");
        let value = 0.02;
        d.def
            .add_constraint(X::MinorSemiAxis { ellipse, value })
            .expect("second axis");
        let at = [[0.0, 0.03], [0.0, -0.03]].map(SplitAt::Near);
        let edit = d.def.split(ProfileSource::Ellipse(ellipse), &at);
        assert_eq!(edit.expect("splits").pieces.len(), 2);
        let (doc, _, body) = d.solid(ProfileSelection::All);
        let model = assert_same_when_loaded(&doc);
        assert!(model.is_clean(), "{:?}", model.records());
        assert_measured_volume(&model, body, PI * 0.03 * 0.02 * H);
        assert_eq!(all_named(&model, body).len(), 3);
    }
}

/// Two 40 mm squares joined by a neck `n` high and 40 mm long, offset
/// inward past the neck: a smaller square is left of each.
#[test]
fn offset_loops_follow_one_distance() {
    for placement in [Placement::world(), tilted()] {
        let mut d = Drawing::new(placement, &[("d", 0.006), ("n", 0.01)]);
        let mut corners = vec![d.origin];
        for (x, y) in [
            ("0.04", "0"),
            ("0.04", "0.02 - n / 2"),
            ("0.08", "0.02 - n / 2"),
            ("0.08", "0"),
            ("0.12", "0"),
            ("0.12", "0.04"),
            ("0.08", "0.04"),
            ("0.08", "0.02 + n / 2"),
            ("0.04", "0.02 + n / 2"),
            ("0.04", "0.04"),
            ("0", "0.04"),
        ] {
            corners.push(d.at(x, y));
        }
        let chain: Vec<_> = (0..12)
            .map(|i| d.line(corners[i], corners[(i + 1) % 12], true))
            .collect();
        let scope = d.doc.parameters().evaluate().scope;
        let before = d.def.clone();
        assert!(matches!(
            d.def.offset_loops(&chain, &e("missing"), &scope),
            Err(SketchEditError::Expression { .. })
        ));
        assert!(matches!(
            d.def.offset_loops(&chain, &e("5 * d"), &scope),
            Err(SketchEditError::Sketch(_))
        ));
        assert_eq!(d.def, before);
        let loops = d
            .def
            .offset_loops(&chain, &e("d"), &scope)
            .expect("offsets");
        assert_eq!(loops.len(), 2);
        let (mut doc, sketch, body) = d.solid(ProfileSelection::All);
        let mut names = None;
        for (dist, n) in [(0.006, 0.01), (0.007, 0.01), (0.012, 0.015)] {
            params(&mut doc, &[("d", dist), ("n", n)]);
            let model = assert_same_when_loaded(&doc);
            assert_sound(&model);
            let bodies = model.final_bodies().to_vec();
            assert_eq!(bodies.len(), 2);
            let side = 0.04 - 2.0 * dist;
            for &body in &bodies {
                assert_measured_volume(&model, body, side * side * H);
            }
            let found: Vec<_> = bodies.iter().map(|&b| all_named(&model, b)).collect();
            assert_eq!(*names.get_or_insert_with(|| found.clone()), found);
        }
        // Past the middle of the squares nothing is left of them.
        params(&mut doc, &[("d", 0.021)]);
        let model = doc.regenerate();
        assert!(matches!(
            sketch_failure(model.status(sketch)),
            SketchFailure::OffsetReversed { .. }
        ));
        // Thinner than half the neck a new offset would be one loop. The two
        // are kept, each at the distance.
        params(&mut doc, &[("d", 0.003)]);
        let model = doc.regenerate();
        assert_measured_volume(&model, body, 0.034 * 0.034 * H);
        assert_eq!(model.final_bodies().len(), 2);
    }
}

/// The free corner of a plate is dragged; its height is bound.
#[test]
fn a_dragged_sketch_is_stored_where_it_ends() {
    for placement in [Placement::world(), tilted()] {
        let mut d = Drawing::new(placement, &[("W", 0.05)]);
        d.def.rule = ConstraintRule::AllowUnderConstrained;
        let origin = d.origin;
        let s = &mut d.def.sketch;
        let [b, r, t] =
            [(0.1, 0.0), (0.1, 0.05), (0.0, 0.05)].map(|(x, y)| s.add_point(x, y).expect("point"));
        let corners = [origin, b, r, t];
        let sides = [0, 1, 2, 3].map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % 4]);
            s.add_line(a, b, false).expect("line")
        });
        for i in [0, 2] {
            s.add_constraint(C::Horizontal { line: sides[i] })
                .expect("level");
            s.add_constraint(C::Vertical { line: sides[i + 1] })
                .expect("upright");
        }
        let height = C::Length {
            line: sides[1],
            value: 0.05,
        };
        d.def.add_dimension(height, e("W")).expect("height");
        // At the value the parameter has now, not the stored one.
        params(&mut d.doc, &[("W", 0.03)]);
        let scope = d.doc.parameters().evaluate().scope;
        let mut settled = d.def.clone();
        settled.settle(&scope).expect("solves");
        let at = settled.sketch.point(r).expect("there");
        assert!((at.y - 0.03).abs() < 1e-9 && (at.x - 0.1).abs() < 1e-9);
        let report = (d.def.drag_points(&[(r, [0.07, 0.09])], &scope)).expect("drags");
        assert_eq!(report.outcome, DragOutcome::Nearest);
        assert!((report.gap - 0.06).abs() < 1e-9, "{report:?}");
        // Two heights at once: nothing moves and the report says so.
        let mut broken = d.def.clone();
        let other = C::VerticalDistance {
            a: origin,
            b: t,
            value: 0.04,
        };
        broken.add_constraint(other).expect("added");
        let before = broken.clone();
        let report = (broken.drag_points(&[(r, [0.05, 0.03])], &scope)).expect("reports");
        assert!(matches!(report.outcome, DragOutcome::Unsolved(_)));
        assert_eq!(broken, before);
        assert!(matches!(
            broken.settle(&scope),
            Err(SketchEditError::Failed(failure))
                if matches!(*failure, SketchFailure::NotSolved { .. })
        ));
        assert_eq!(broken, before);

        let (mut doc, _, body) = d.solid(ProfileSelection::All);
        follows(
            &mut doc,
            body,
            &[(&[], 0.07 * 0.03), (&[("W", 0.06)], 0.07 * 0.06)],
        );
    }
}
