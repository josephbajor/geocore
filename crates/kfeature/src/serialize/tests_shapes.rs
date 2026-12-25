//! Format version 7 outside sketches: drilled holes, splits, layouts, bands
//! along paths, ends of extrusions, and their face roles.

use ksketch::{ArcId, LineId, PointId, ProfileSource, Sketch};

use super::*;
use crate::feature::{
    BodyRef, CombineMode, DrillDef, ExtrudeExtent, ExtrudeOptions, FaceRef, FeatureKind, HoleDepth,
    HoleEntry, HolePositions, PathProfile, PatternLayout, Placement, PlacementBase, Profile,
    SplitKeep,
};
use crate::naming::{FaceName, FaceRole};
use crate::sketch::SketchDef;
use crate::tests::{e, e3, rect};

/// One feature for every version-7 construct outside sketch tables, on a
/// document that has features.
pub(crate) fn kinds(base: &Document) -> Vec<(FeatureKind, &'static str)> {
    let mut out = Vec::new();
    let first = base.features()[0].id();
    let target = BodyRef::first(first);
    let points = vec![PointId::from_raw(3), PointId::from_raw(0)];
    let on_sketch = HolePositions::SketchPoints {
        sketch: first,
        points: points.clone(),
    };
    let listed = HolePositions::At(vec![[e("1"), e("L")], [e("2 * 3"), e("0")]]);
    let drill = |positions, depth, entry, tip| {
        let mut def = DrillDef::through(target, Placement::world(), positions, e("L / 9"));
        (def.depth, def.entry, def.tip) = (depth, entry, tip);
        (FeatureKind::Drill(Box::new(def)), "drill")
    };
    let blind = HoleDepth::Blind(e("L"));
    let counterbore = HoleEntry::Counterbore {
        diameter: e("L / 4"),
        depth: e("1 mm"),
    };
    let countersink = HoleEntry::Countersink {
        diameter: e("L / 4"),
        angle: e("90 deg"),
    };
    let tip = Some(e("118 deg"));
    out.push(drill(
        listed.clone(),
        HoleDepth::ThroughAll,
        HoleEntry::Plain,
        None,
    ));
    out.push(drill(listed, blind.clone(), counterbore, tip.clone()));
    out.push(drill(on_sketch, blind, countersink, None));
    let nowhere = HolePositions::At(vec![]);
    out.push(drill(nowhere, HoleDepth::ThroughAll, HoleEntry::Plain, tip));
    for keep in [SplitKeep::Both, SplitKeep::Above, SplitKeep::Below] {
        let plane = Placement::world().with_offset(e3("0", "0", "L"));
        let split = FeatureKind::Split {
            target,
            plane,
            keep,
        };
        out.push((split, "split"));
    }
    let linear = PatternLayout::Linear {
        direction: e3("1", "0", "0"),
        spacing: e("L"),
        count: e("5"),
    };
    let grid = PatternLayout::Grid {
        directions: [e3("1", "0", "0"), e3("0", "1", "0")],
        spacings: [e("L"), e("2 * L")],
        counts: [e("2"), e("3")],
    };
    let at_points = |count| PatternLayout::SketchPoints {
        sketch: first,
        points: points.clone(),
        count,
    };
    for layout in [
        grid.clone(),
        grid.skipping(vec![1001]).skipping(vec![2, 2000]),
        at_points(None),
        at_points(Some(e("L"))),
        linear.skipping(vec![]),
    ] {
        let pattern = FeatureKind::Pattern {
            seed: first,
            target,
            layout: layout.clone(),
        };
        out.push((pattern, "pattern"));
        let copies = FeatureKind::BodyPattern {
            target,
            layout,
            unite: true,
        };
        out.push((copies, "body-pattern"));
    }
    let extrude = |profile, extent| {
        let kind = FeatureKind::Extrude {
            placement: Placement::world(),
            profile,
            distance: e("L"),
            mode: CombineMode::Cut(target),
            options: Box::new(ExtrudeOptions {
                extent,
                offset: Some(e("L")),
                ..ExtrudeOptions::default()
            }),
        };
        (kind, "extrude")
    };
    for extent in [
        ExtrudeExtent::ThroughAll { both: true },
        ExtrudeExtent::ThroughAll { both: false },
        ExtrudeExtent::UpToFace(FaceRef {
            body: target,
            face: FaceName::new(first, FaceRole::CapEnd),
        }),
    ] {
        out.push(extrude(rect("0", "0", "L", "1"), extent));
    }
    let [line, arc] = [
        ProfileSource::Line(LineId::from_raw(4)),
        ProfileSource::Arc(ArcId::from_raw(1)),
    ];
    let path = Profile::Path(PathProfile {
        sketch: first,
        path: vec![line, arc],
        thickness: e("3 mm"),
    });
    out.push(extrude(path, ExtrudeExtent::OneSided));
    for role in [
        FaceRole::EntryWall,
        FaceRole::EntryFloor,
        FaceRole::DrillTip,
        FaceRole::PathSide {
            along: line,
            right: true,
        },
        FaceRole::PathSide {
            along: arc,
            right: false,
        },
        FaceRole::PathEnd { last: false },
        FaceRole::PathEnd { last: true },
        FaceRole::PathCorner(line),
    ] {
        let face = FaceName::new(first, role);
        let block = FeatureKind::Block {
            placement: Placement::on(PlacementBase::OnFace(FaceRef { body: target, face })),
            size: e3("L", "1", "1"),
        };
        out.push((block, "face name"));
    }
    let layout = SketchDef::new(Placement::world(), Sketch::new()).for_layout();
    out.push((FeatureKind::Sketch(Box::new(layout)), "sketch"));
    out
}

/// `base` with each of [`kinds`], and what an older header refuses.
pub(super) fn documents(base: &Document) -> Vec<(Document, &'static str)> {
    (kinds(base).into_iter())
        .map(|(kind, construct)| {
            let mut doc = base.clone();
            doc.add_feature("added", kind);
            (doc, construct)
        })
        .collect()
}

#[test]
fn the_shapes_have_one_spelling_and_typed_errors() {
    let mut doc = super::tests::every_kind();
    for (kind, _) in kinds(&doc.clone()) {
        doc.add_feature("added", kind);
    }
    let text = write_document(&doc);
    let text = text.split_whitespace().collect::<Vec<_>>().join(" ");
    let text = text.replacen(" (settings", "\n(settings", 1);
    assert_eq!(parse_document(&text).expect("parses"), doc);
    for (from, to, expected) in [
        ("(at (\"1\" \"L\")", "(on (\"1\" \"L\")", "hole positions"),
        ("(at-points 1 3 0)", "(at-points 1 3 x)", "sketch point id"),
        ("(counterbore", "(spotface", "hole entry"),
        ("(tip \"118 deg\")", "(point \"118 deg\")", "end of list"),
        (") both)", ") all)", "both, above, or below"),
        (
            "(skipping (grid",
            "(skipping (skipping",
            "a layout that skips nothing",
        ),
        ("(1001 2 2000)", "(1001 2 -1)", "instance"),
        (
            "(sketch-points 1 (3 0) \"L\")",
            "(sketch-points 1 3)",
            "list of point ids",
        ),
        (
            "(through-all both-ways)",
            "(through-all)",
            "one-way or both-ways",
        ),
        (
            "(through-all one-way)",
            "(through-all sideways)",
            "one-way or both-ways",
        ),
        (
            "(through-all one-way)",
            "(symmetric) (symmetric)",
            "extrude options once each, in order",
        ),
        ("(up-to-face", "(up-to-edge", "extrude option"),
        ("(path-profile 1", "(path-profile x", "feature id"),
        ("(line 4) (arc 1)", "(line 4) (bow 1)", "sketch entity kind"),
        ("(path-right line 4)", "(path-over line 4)", "face role"),
        ("(use layout)", "(use profiles)", "layout"),
    ] {
        assert!(text.contains(from), "{from}\n{text}");
        let error = parse_document(&text.replacen(from, to, 1)).expect_err(to);
        assert!(
            matches!(error.kind, ParseErrorKind::Expected { expected: e, .. } if e == expected),
            "{to}: {error}"
        );
    }
}
