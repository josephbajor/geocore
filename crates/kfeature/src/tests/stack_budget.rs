//! Bounded-stack regression guard for feature regeneration.
//!
//! Each case regenerates one part on a thread of a fixed stack size, writes
//! it as text, parses the text back and regenerates the copy. An overflow
//! aborts this test process with the name of the thread, which is the name
//! of the case; `crates/kernel/src/stack_budget.rs` explains how to find the
//! call chain and what usually causes one. If the kernel guard passes at the
//! same time, the chain runs through this crate or `ksketch`.
//!
//! Wall-time budget: 5 s in debug.

use super::blends::{block_face, chamfer, fillet, fillet_area};
use super::sketcher::Sketcher;
use super::{assert_volume, drilled_plate, e, e3, poly, xz};
use crate::{
    BlockSide, BodyRef, CombineMode, Document, EdgeRef, FeatureId, FeatureKind, PatternLayout,
    Placement, Profile, ProfileSelection, RevolveAxis, RevolveExtent, SketchProfile,
    parse_document, write_document,
};

const PI: f64 = core::f64::consts::PI;

/// The largest measured need on x86-64 Linux is 152 KiB in debug and 48 KiB
/// in release, so the margin is 47 % and 100 %.
const STACK: usize = if cfg!(debug_assertions) { 224 } else { 96 } * 1024;

#[test]
fn feature_regeneration_fits_a_small_stack() {
    let cases: [(&str, fn()); 4] = [
        ("drilled_plate", holes_and_a_row),
        ("turned_flange", revolve_and_circular_pattern),
        ("blended_plate", chamfer_and_fillet),
        ("sketched_plate", solved_sketch),
    ];
    for (name, case) in cases {
        std::thread::Builder::new()
            .name(name.to_owned())
            .stack_size(STACK)
            .spawn(case)
            .expect("bounded-stack thread starts")
            .join()
            .unwrap_or_else(|_| panic!("{name} failed on a bounded stack"));
    }
}

/// Regenerate `doc` and its text round trip; both match the closed form.
fn assert_part(doc: &Document, result: FeatureId, volume: f64) {
    assert!(doc.check().is_empty());
    let text = write_document(doc);
    let parsed = parse_document(&text).expect("parses");
    assert_eq!(write_document(&parsed), text);
    for doc in [doc, &parsed] {
        let model = doc.regenerate();
        assert!(model.is_clean(), "{:?}", model.records());
        assert_volume(&model, BodyRef::first(result), volume);
    }
}

fn document(parameters: &[(&str, &str)]) -> Document {
    let mut doc = Document::new();
    for (name, source) in parameters {
        doc.add_parameter(name, source).expect("parameter");
    }
    doc
}

fn holes_and_a_row() {
    let (doc, ids) = drilled_plate();
    let holes = 3.0 * PI * 0.005 * 0.005 + PI * 0.008 * 0.008;
    assert_part(&doc, ids.big, (0.12 * 0.06 - holes) * 0.008);
}

fn revolve_and_circular_pattern() {
    let mut doc = document(&[
        ("R", "40 mm"),
        ("T", "10 mm"),
        ("X", "25 mm"),
        ("r", "4 mm"),
    ]);
    let axis = |x: &str| RevolveAxis::Points([[e(x), e("0")], [e(x), e("1")]]);
    let turned = |outline: &[(&str, &str)], axis, mode| FeatureKind::Revolve {
        placement: xz(),
        profile: poly(outline),
        axis,
        extent: RevolveExtent::Full,
        mode,
    };
    let disc = doc.add_feature(
        "disc",
        turned(
            &[("0", "0"), ("R", "0"), ("R", "T"), ("0", "T")],
            axis("0"),
            CombineMode::NewBody,
        ),
    );
    let bore = [
        ("X", "-1 mm"),
        ("X + r", "-1 mm"),
        ("X + r", "T + 1 mm"),
        ("X", "T + 1 mm"),
    ];
    let hole = doc.add_feature(
        "bolt hole",
        turned(&bore, axis("X"), CombineMode::Cut(BodyRef::first(disc))),
    );
    let ring = doc.add_feature(
        "bolt circle",
        FeatureKind::Pattern {
            seed: hole,
            target: BodyRef::first(hole),
            layout: PatternLayout::Circular {
                axis_origin: e3("0", "0", "0"),
                axis_direction: e3("0", "0", "1"),
                angle_step: e("90 deg"),
                count: e("4"),
            },
        },
    );
    let area = PI * (0.04 * 0.04 - 4.0 * 0.004 * 0.004);
    assert_part(&doc, ring, area * 0.01);
}

fn chamfer_and_fillet() {
    use BlockSide::{NegX, NegY, PosX, PosY};
    let mut doc = document(&[("c", "3 mm"), ("r", "5 mm")]);
    let block = doc.add_feature(
        "block",
        FeatureKind::Block {
            placement: Placement::world(),
            size: e3("80 mm", "50 mm", "10 mm"),
        },
    );
    let edge = |a, b| EdgeRef::between(block_face(block, a), block_face(block, b));
    let chamfered = doc.add_feature(
        "chamfer",
        chamfer(BodyRef::first(block), vec![edge(PosX, PosY)], "c"),
    );
    let filleted = doc.add_feature(
        "fillet",
        fillet(
            BodyRef::first(chamfered),
            vec![edge(NegX, NegY), edge(PosX, NegY)],
            "r",
        ),
    );
    let area = 0.08 * 0.05 - 0.5 * 0.003 * 0.003 - 2.0 * fillet_area(0.005);
    assert_part(&doc, filleted, area * 0.01);
}

fn solved_sketch() {
    let mut doc = document(&[("W", "100 mm"), ("H", "50 mm"), ("D", "8 mm")]);
    let mut s = Sketcher::new(&doc);
    s.rect("0", "0", "W", "H");
    s.slot("W / 2", "H / 2", "30 mm", "6 mm");
    s.circle("12 mm", "12 mm", "D");
    let sketch = doc.add_feature(
        "sketch",
        FeatureKind::Sketch(Box::new(s.finish(Placement::world()))),
    );
    let plate = doc.add_feature(
        "plate",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: Profile::Sketch(SketchProfile {
                sketch,
                selection: ProfileSelection::All,
            }),
            distance: e("8 mm"),
            mode: CombineMode::NewBody,
        },
    );
    let slot = 0.03 * 0.012 + PI * 0.006 * 0.006;
    let area = 0.1 * 0.05 - slot - PI * 0.004 * 0.004;
    assert_part(&doc, plate, area * 0.008);
}
