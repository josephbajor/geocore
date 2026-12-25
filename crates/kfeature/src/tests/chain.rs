//! A long mixed feature chain, determinism, and the text round trip of a
//! document with sketches.

use super::sketcher::Sketcher;
use super::{assert_measured_volume, e, e3};
use crate::{
    BodyRef, BooleanOp, CombineMode, CombineStrategy, Document, FaceName, FaceRef, FaceRole,
    FeatureId, FeatureKind, HoleDepth, PatternLayout, Placement, PlacementBase, Profile,
    ProfileSelection, SketchProfile,
};

const PI: f64 = core::f64::consts::PI;

struct Chain {
    doc: Document,
    result: FeatureId,
    plate: FeatureId,
    boss: FeatureId,
    boss_circle: ksketch::CircleId,
}

/// Plate sketch -> plate extrude -> seed hole -> hole row -> boss sketch
/// on the plate top -> boss extrude (add) -> corner block -> corner cut
/// (Boolean subtract).
fn chain() -> Chain {
    let mut doc = Document::new();
    for (name, source) in [
        ("L", "120 mm"),
        ("W", "60 mm"),
        ("T", "10 mm"),
        ("D", "8 mm"),
        ("n", "4"),
        ("P", "20 mm"),
        ("R", "9 mm"),
        ("HB", "15 mm"),
        ("C", "10 mm"),
    ] {
        doc.add_parameter(name, source).expect("parameter");
    }
    let mut s = Sketcher::new(&doc);
    s.rect("0", "0", "L", "W");
    let plate_sketch = doc.add_feature(
        "plate sketch",
        FeatureKind::Sketch(Box::new(s.finish(Placement::world()))),
    );
    let plate = doc.add_feature(
        "plate",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: Profile::Sketch(SketchProfile {
                sketch: plate_sketch,
                selection: ProfileSelection::All,
            }),
            distance: e("T"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    let top = |body| FaceRef {
        body,
        face: FaceName::new(plate, FaceRole::CapEnd),
    };
    let seed = doc.add_feature(
        "seed hole",
        FeatureKind::Hole {
            target: BodyRef::first(plate),
            placement: Placement::on(PlacementBase::OnFace(top(BodyRef::first(plate)))),
            position: [e("15 mm"), e("15 mm")],
            diameter: e("D"),
            depth: HoleDepth::ThroughAll,
        },
    );
    let row = doc.add_feature(
        "hole row",
        FeatureKind::Pattern {
            seed,
            target: BodyRef::first(seed),
            layout: PatternLayout::Linear {
                direction: e3("1", "0", "0"),
                spacing: e("P"),
                count: e("n"),
            },
        },
    );
    let mut s = Sketcher::new(&doc);
    let boss_circle = s.circle("L - 30 mm", "W - 25 mm", "2 * R");
    let boss_sketch = doc.add_feature(
        "boss sketch",
        FeatureKind::Sketch(Box::new(s.finish(Placement::on(PlacementBase::OnFace(
            top(BodyRef::first(row)),
        ))))),
    );
    let boss = doc.add_feature(
        "boss",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: Profile::Sketch(SketchProfile {
                sketch: boss_sketch,
                selection: ProfileSelection::Containing(ksketch::ProfileSource::Circle(
                    boss_circle,
                )),
            }),
            distance: e("HB"),
            mode: CombineMode::Add(BodyRef::first(row)),
            options: Box::default(),
        },
    );
    // A block centered on the plate's (0, W) corner, taller than the plate.
    let corner = doc.add_feature(
        "corner block",
        FeatureKind::Block {
            placement: Placement::world().with_offset(e3("0", "W", "T / 2")),
            size: e3("2 * C", "2 * C", "2 * T"),
        },
    );
    let result = doc.add_feature(
        "corner cut",
        FeatureKind::Boolean {
            op: BooleanOp::Subtract,
            target: BodyRef::first(boss),
            tool: BodyRef::first(corner),
        },
    );
    Chain {
        doc,
        result,
        plate,
        boss,
        boss_circle,
    }
}

fn chain_volume([l, w, t, d, n, r, hb, c]: [f64; 8]) -> f64 {
    l * w * t - n * PI * (d / 2.0) * (d / 2.0) * t + PI * r * r * hb - c * c * t
}

#[test]
fn eight_feature_chain_matches_closed_form_at_two_parameter_sets() {
    let Chain {
        mut doc,
        result,
        plate,
        boss,
        boss_circle,
    } = chain();
    assert!(doc.features().len() >= 6);
    for (values, [l, w, t, d, n, r, hb, c]) in [
        (vec![], [0.12, 0.06, 0.01, 0.008, 4.0, 0.009, 0.015, 0.01]),
        (
            vec![("T", "12 mm"), ("n", "5"), ("R", "7 mm"), ("C", "8 mm")],
            [0.12, 0.06, 0.012, 0.008, 5.0, 0.007, 0.015, 0.008],
        ),
    ] {
        for (name, source) in &values {
            doc.set_parameter(name, source).expect("parameter");
        }
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        let body = BodyRef::first(result);
        assert_eq!(model.final_bodies(), [body]);
        assert_measured_volume(&model, body, chain_volume([l, w, t, d, n, r, hb, c]));
        let total = model.total_volume().expect("total volume");
        assert!((total - chain_volume([l, w, t, d, n, r, hb, c])).abs() < 1e-15);
        // The part holds exactly the result; consumed bodies were deleted.
        let part = model.session().part(model.part_id()).expect("part");
        assert_eq!(part.bodies().collect::<Vec<_>>(), model.live_bodies());
        assert!(model.deleted_after_regeneration() >= 4);
        // Sketch-generated names survive every combine downstream.
        let boss_side = FaceName::new(
            boss,
            FaceRole::SketchSide(ksketch::ProfileSource::Circle(boss_circle)),
        );
        let wall = model.resolve_face(body, &boss_side).expect("boss wall");
        super::assert_cylinder(&model, &wall, (l - 0.03, w - 0.025), r);
        let boss_top = model
            .resolve_face(body, &FaceName::new(boss, FaceRole::CapEnd))
            .expect("boss top");
        super::assert_plane(&model, &boss_top, kernel::Vec3::new(0.0, 0.0, 1.0), t + hb);
        let pieces = model
            .resolve_face_pieces(body, &FaceName::new(plate, FaceRole::CapEnd))
            .expect("plate top");
        // The general engine keeps the drilled, notched top as one face.
        assert_eq!(pieces.len(), 1);
    }
}

#[test]
fn regeneration_is_deterministic_and_text_round_trip_regenerates_identically() {
    let Chain { doc, result, .. } = chain();
    let text = doc.to_text();
    let parsed = Document::from_text(&text).expect("parse");
    assert_eq!(parsed, doc);
    assert_eq!(parsed.to_text(), text);
    assert_eq!(parsed.combine_strategy(), CombineStrategy::General);
    let runs = [doc.regenerate(), doc.regenerate(), parsed.regenerate()];
    let body = BodyRef::first(result);
    let fingerprint = |model: &crate::RegenResult| {
        let m = model.measure(body).expect("measure");
        let c = m.centroid.expect("centroid");
        let names: Vec<String> = model
            .face_names(body)
            .expect("names")
            .entries()
            .iter()
            .map(|(_, name)| name.as_ref().map_or("-".to_owned(), ToString::to_string))
            .collect();
        let edges: Vec<String> = model
            .edge_names(body)
            .expect("edges")
            .into_iter()
            .map(|(_, name)| name.map_or("-".to_owned(), |n| n.to_string()))
            .collect();
        (
            [m.volume, m.surface_area, c.x, c.y, c.z].map(f64::to_bits),
            names,
            edges,
            model.records().to_vec(),
        )
    };
    let first = fingerprint(&runs[0]);
    for run in &runs[1..] {
        assert_eq!(fingerprint(run), first);
    }
    assert_eq!(
        runs[0].sketch(FeatureId::new(1)),
        runs[2].sketch(FeatureId::new(1))
    );
}
