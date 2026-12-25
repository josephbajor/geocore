//! Bounded-stack regression guard for feature regeneration.
//!
//! Each case regenerates one part on a thread of a fixed stack size, writes
//! it as text, parses the text back and regenerates the copy. An overflow
//! aborts this test process with the name of the thread, which is the name
//! of the case; `crates/kernel/src/stack_budget.rs` explains how to find the
//! call chain and what usually causes one. If the kernel guard passes at the
//! same time, the chain runs through this crate or `ksketch`.
//!
//! The input cases feed each grammar its longest and deepest legal text:
//! nothing a document contains may set the depth of a recursion.
//!
//! Wall-time budget: 5 s in debug.

use super::blends::{block_face, chamfer, fillet, fillet_area};
use super::sketcher::Sketcher;
use super::{assert_volume, drilled_plate, e, e3, poly, xz};
use crate::expr::{ExprErrorKind, MAX_SOURCE_LEN, Scope};
use crate::params::{MAX_PARAMETERS, ParamError, ParameterTable};
use crate::serialize::sexpr::MAX_NESTING;
use crate::{
    BlockSide, BodyRef, CombineMode, Document, EdgeRef, FeatureId, FeatureKind, PatternLayout,
    Placement, Profile, ProfileSelection, RevolveAxis, RevolveExtent, SketchProfile,
    parse_document, write_document,
};
use crate::{Expr, FaceName, FaceRef, FaceRole, NameStep, ParseErrorKind, PlacementBase};

const PI: f64 = core::f64::consts::PI;

/// The largest measured need on x86-64 Linux is 163 KiB in debug and 49 KiB
/// in release (regenerations; no input case needs more than 106 KiB and
/// 27 KiB), so the margin is 37 % and 95 %.
const STACK: usize = if cfg!(debug_assertions) { 224 } else { 96 } * 1024;

#[test]
fn feature_regeneration_fits_a_small_stack() {
    let cases: [(&str, fn()); 13] = [
        ("drilled_plate", holes_and_a_row),
        ("turned_flange", revolve_and_circular_pattern),
        ("blended_plate", chamfer_and_fillet),
        ("sketched_plate", solved_sketch),
        ("long_expressions", long_expressions),
        ("nested_expressions", nested_expressions),
        ("parameter_chains", parameter_chains),
        ("every_construct", every_construct),
        ("nested_lists", nested_lists),
        ("shaped_row", shaped_row),
        ("drafted_block", drafted_block),
        ("feature_chains", feature_chains),
        ("shaped_holes", shaped_holes),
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
            options: Box::default(),
        },
    );
    let slot = 0.03 * 0.012 + PI * 0.006 * 0.006;
    let area = 0.1 * 0.05 - slot - PI * 0.004 * 0.004;
    assert_part(&doc, plate, area * 0.008);
}

/// Every use of one expression: evaluation, copy, comparison, references,
/// rename, and the text of a document that holds it.
fn assert_expression(source: &str, value: f64) {
    let expr = Expr::parse(source).expect("legal expression");
    let mut scope = Scope::new();
    scope.set("x", 1.0);
    assert_eq!(expr.eval(&scope), Ok(value), "{source}");
    let copy = expr.clone();
    drop(expr);
    let renamed = copy.rename("x", "y").expect("same length");
    assert_eq!(renamed.references_name("y"), copy.references_name("x"));
    let doc = document(&[("x", "1"), ("p", source)]);
    let parsed = parse_document(&write_document(&doc)).expect("parses");
    assert_eq!(parsed, doc);
    let model = parsed.regenerate();
    assert_eq!(model.scope().get("p"), Some(value));
}

/// As many terms as the length limit admits, for operators of every
/// associativity a chain can have.
fn long_expressions() {
    let terms = MAX_SOURCE_LEN / 2;
    let chain = |op: &str| format!("x{}", format!("{op}x").repeat(terms - 1));
    assert_expression(&chain("+"), terms as f64);
    assert_expression(&chain("-"), 2.0 - terms as f64);
    assert_expression(&chain("*"), 1.0);
    let list = format!("max(x{})", ",x".repeat(terms - 4));
    assert_expression(&list, 1.0);
}

/// The deepest nesting each bracketing construct admits, and one level more.
fn nested_expressions() {
    for (open, close) in [
        ("(", ")"),
        ("-", ""),
        ("+", ""),
        ("x^", ""),
        ("abs(", ")"),
        ("max(x,", ")"),
        ("x*(x+", "-x)"),
        ("-(", ")"),
    ] {
        let nested = |n: usize| format!("{}x{}", open.repeat(n), close.repeat(n));
        let deepest = (1..)
            .take_while(|&n| Expr::parse(&nested(n)).is_ok())
            .last()
            .expect("some nesting is legal");
        assert!(deepest >= 25, "{open}: {deepest}");
        let error = Expr::parse(&nested(deepest + 1)).expect_err("too deep");
        assert_eq!(error.kind, ExprErrorKind::TooDeep, "{open}");
        let sign = open.matches('-').count() * deepest;
        assert_expression(&nested(deepest), if sign % 2 == 0 { 1.0 } else { -1.0 });
    }
}

/// The longest dependency chain, declared against its order; the longest
/// cycle; and a table in which every parameter names many others.
fn parameter_chains() {
    let table = |source: &dyn Fn(usize) -> String| {
        let mut table = ParameterTable::new();
        for i in 0..MAX_PARAMETERS {
            table.insert(&format!("p{i}"), &source(i)).expect("legal");
        }
        table
    };
    let last = MAX_PARAMETERS - 1;
    let chain = table(&|i| match i {
        _ if i == last => "1".to_owned(),
        _ => format!("p{} + 1", i + 1),
    });
    let scope = chain.evaluate_strict().expect("a chain evaluates");
    assert_eq!(scope.get("p0"), Some(MAX_PARAMETERS as f64));

    let cycle = table(&|i| format!("p{}", (i + 1) % MAX_PARAMETERS)).evaluate();
    assert_eq!(cycle.errors.len(), MAX_PARAMETERS);
    let Some(ParamError::Cycle(names)) = cycle.errors.get("p7") else {
        panic!("a cycle");
    };
    assert_eq!(names.len(), MAX_PARAMETERS + 1);

    let dense = table(&|i| {
        let names: Vec<String> = (1..=100)
            .map(|k| format!("p{}", (i + k * k) % MAX_PARAMETERS))
            .collect();
        names.join("+")
    });
    let errors = dense.evaluate().errors;
    assert_eq!(errors.len(), MAX_PARAMETERS);
}

/// Every construct of the text format, and a face name with a long path
/// under a placement.
fn every_construct() {
    let mut doc = crate::serialize::tests::every_kind();
    for kind in crate::serialize::tests_v5::kinds_v5(&doc) {
        doc.add_feature("version 5", kind);
    }
    for kind in crate::serialize::tests_v6::kinds_v6(&doc) {
        doc.add_feature("version 6", kind);
    }
    for (kind, _) in crate::serialize::tests_shapes::kinds(&doc) {
        doc.add_feature("version 7", kind);
    }
    doc.roll_back(3).expect("in range");
    doc.add_configuration("named").expect("new");
    let first = doc.features()[0].id();
    let mut face = FaceName::new(first, FaceRole::CapEnd);
    for _ in 0..2000 {
        face = face.with_step(NameStep::Mirror(first));
    }
    doc.add_feature(
        "long name",
        FeatureKind::Block {
            placement: Placement::on(PlacementBase::OnFace(FaceRef {
                body: BodyRef::first(first),
                face,
            })),
            size: e3("1", "1", "1"),
        },
    );
    let text = write_document(&doc);
    assert_eq!(parse_document(&text).expect("parses"), doc);
}

/// Holes with every entry at sketch points, a rib, a split, and an
/// extrusion that a slanted plane cuts off.
fn shaped_holes() {
    super::robustness::every_shape_regenerates();
}

/// Lists nested to the reader's limit in place of a feature, and beyond.
fn nested_lists() {
    let nested = |n: usize| {
        let text = write_document(&Document::new());
        let lists = format!("{}{}", "(".repeat(n), ")".repeat(n));
        text.replacen("(features)", &format!("(features {lists})"), 1)
    };
    let kind = |n: usize| parse_document(&nested(n)).expect_err("not a feature").kind;
    // One level is the feature table itself.
    assert!(matches!(
        kind(MAX_NESTING - 1),
        ParseErrorKind::Expected { .. }
    ));
    for n in [MAX_NESTING, 100_000] {
        assert_eq!(kind(n), ParseErrorKind::TooDeep);
    }
}

/// A block with one drafted wall and a raised top, under a tilted plane.
fn drafted_block() {
    let mut doc = document(&[("a", "40 mm")]);
    let block = doc.add_feature(
        "block",
        FeatureKind::Extrude {
            placement: super::tilted(),
            profile: super::rect("0", "0", "a", "a"),
            distance: e("a"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    let drafted = doc.add_feature(
        "draft",
        FeatureKind::Draft {
            target: BodyRef::first(block),
            faces: vec![FaceName::new(block, FaceRole::Side(0))],
            neutral: super::tilted(),
            angle: e("atan(1 / 8)"),
        },
    );
    // The tilted plane's normal is (1, 2, 2) / 3.
    let raised = doc.add_feature(
        "raise",
        FeatureKind::MoveFaces {
            target: BodyRef::first(drafted),
            faces: vec![FaceName::new(block, FaceRole::CapEnd)],
            motion: crate::RigidMotion::translation(e3("a / 3", "2 * a / 3", "2 * a / 3")),
        },
    );
    // Depth a - z / 8 over heights up to 2 a.
    let a = 0.04;
    assert_part(&doc, raised, a * a * a * (2.0 - 0.25));
}

/// A row of drafted pockets cut in one Boolean, a wall beside it, and an
/// unequal chamfer.
fn shaped_row() {
    use crate::{ChamferShape, ExtrudeDraft, ExtrudeExtent, ExtrudeOptions, ExtrudeWall};
    let mut doc = document(&[("a", "4")]);
    let extrude = |profile, distance: &str, mode, options| FeatureKind::Extrude {
        placement: Placement::world(),
        profile,
        distance: e(distance),
        mode,
        options: Box::new(options),
    };
    let two_sided = ExtrudeOptions {
        extent: ExtrudeExtent::Symmetric,
        ..ExtrudeOptions::default()
    };
    let plate = super::rect("0", "0", "2 * a", "a");
    let plate = doc.add_feature(
        "plate",
        extrude(plate, "2", CombineMode::NewBody, two_sided),
    );
    let pocket = ExtrudeOptions {
        draft: Some(ExtrudeDraft {
            angle: e("atan(1 / 4)"),
            folded: false,
        }),
        ..ExtrudeOptions::default()
    };
    let cut = CombineMode::Cut(BodyRef::first(plate));
    // From the middle of the plate up through its top.
    let seed = extrude(super::rect("0.25", "1", "1.25", "3"), "1.5", cut, pocket);
    let seed = doc.add_feature("pocket", seed);
    let row = doc.add_feature(
        "row",
        FeatureKind::Pattern {
            seed,
            target: BodyRef::first(seed),
            layout: PatternLayout::Linear {
                direction: e3("1", "0", "0"),
                spacing: e("2"),
                count: e("a"),
            },
        },
    );
    let [bottom, side] = [FaceRole::CapStart, FaceRole::Side(0)].map(|r| FaceName::new(plate, r));
    let chamfered = doc.add_feature(
        "chamfer",
        FeatureKind::Chamfer {
            target: BodyRef::first(row),
            edges: vec![EdgeRef::between(bottom.clone(), side)],
            distance: e("0.5"),
            shape: ChamferShape::Distances {
                other: e("0.25"),
                reference: bottom,
            },
        },
    );
    let wall = ExtrudeOptions {
        wall: Some(ExtrudeWall {
            outward: e("0.5"),
            inward: e("0"),
        }),
        ..ExtrudeOptions::default()
    };
    let around = super::rect("20", "0", "24", "4");
    doc.add_feature("wall", extrude(around, "1", CombineMode::NewBody, wall));
    // Sections 1 x 2 at the bottom, 0.5 x 1.5 at the top (Simpson).
    let pocket = (2.0 + 4.0 * 0.75 * 1.75 + 0.5 * 1.5) / 6.0;
    assert_part(&doc, chamfered, 64.0 - 4.0 * pocket - 8.0 * 0.0625);
}

/// Thousands of features, each on the last one's body, none of which can
/// build: edits and regeneration walk the chain without recursion.
fn feature_chains() {
    let mut doc = Document::new();
    let size = e3("1", "1", "1");
    let block = FeatureKind::Block {
        placement: Placement::world(),
        size,
    };
    let first = doc.add_feature("block", block);
    let mut last = first;
    for _ in 0..3000 {
        let motion = crate::RigidMotion::translation(e3("1", "0", "0"));
        last = doc.add_feature(
            "move",
            FeatureKind::Transform {
                source: BodyRef::first(last),
                motion,
                keep_original: false,
            },
        );
    }
    doc.set_suppressed(first, true).expect("there");
    let mut doc = parse_document(&write_document(&doc)).expect("parses");
    let model = doc.regenerate();
    assert_eq!(model.blocked_by(last), Some(first));
    assert_eq!(doc.dependents(first).len(), 3000);
    let gone = doc.remove_with_dependents(first).expect("there");
    assert_eq!(gone.len(), 3001);
}
