//! Parts built with whole-body features: a shelled enclosure, a swept pipe
//! elbow, and a mirrored bracket.

use kfeature::ksketch::{Constraint, CurveId, Sketch};
use kfeature::{
    BlockSide, BodyRef, CombineMode, Document, EdgeRef, FaceName, FaceRef, FaceRole, FeatureId,
    FeatureKind, HoleDepth, MirrorMode, PathSegment, PatternLayout, Placement, PlacementBase,
    Profile, ProfileSelection, ShellSide, SketchDef, SketchProfile,
};

use crate::{Lookup, PI, e, e3, polygon};

pub(crate) fn with_parameters(parameters: &[(&str, &str)]) -> Document {
    let mut doc = Document::new();
    for (name, value) in parameters {
        doc.add_parameter(name, value).expect("catalogue parameter");
    }
    doc
}

/// An open box: a block with filleted upright edges, hollowed through its
/// top, with two mounting holes through the floor.
pub(crate) fn enclosure() -> Document {
    let mut doc = with_parameters(&[
        ("length", "100 mm"),
        ("width", "70 mm"),
        ("height", "35 mm"),
        ("corner_r", "8 mm"),
        ("wall", "2 mm"),
        ("hole_d", "4 mm"),
        ("inset", "corner_r + wall"),
    ]);
    // Standing on the world xy plane, centred on the origin.
    let block = doc.add_feature(
        "block",
        FeatureKind::Block {
            placement: Placement::world().with_offset(e3("0", "0", "height / 2")),
            size: e3("length", "width", "height"),
        },
    );
    let face = |side| FaceName::new(block, FaceRole::BlockFace(side));
    let mut uprights = Vec::new();
    for x in [BlockSide::NegX, BlockSide::PosX] {
        for y in [BlockSide::NegY, BlockSide::PosY] {
            uprights.push(EdgeRef::between(face(x), face(y)));
        }
    }
    let rounded = doc.add_feature(
        "corners",
        FeatureKind::Fillet {
            target: BodyRef::first(block),
            edges: uprights,
            radius: e("corner_r"),
        },
    );
    let hollow = doc.add_feature(
        "hollow",
        FeatureKind::Shell {
            target: BodyRef::first(rounded),
            open: vec![face(BlockSide::PosZ)],
            thickness: e("wall"),
            side: ShellSide::Inward,
        },
    );
    // Drilled down from the cavity floor, in two opposite corners.
    let hole = doc.add_feature(
        "corner hole",
        FeatureKind::Hole {
            target: BodyRef::first(hollow),
            placement: Placement::world().with_offset(e3("0", "0", "wall")),
            position: [e("inset - length / 2"), e("inset - width / 2")],
            diameter: e("hole_d"),
            depth: HoleDepth::ThroughAll,
        },
    );
    doc.add_feature(
        "corner holes",
        FeatureKind::Pattern {
            seed: hole,
            target: BodyRef::first(hole),
            layout: PatternLayout::Linear {
                direction: e3("length - 2 * inset", "width - 2 * inset", "0"),
                spacing: e("sqrt((length - 2 * inset)^2 + (width - 2 * inset)^2)"),
                count: e("2"),
            },
        },
    );
    doc
}

/// Rounded rectangle prisms: outer less cavity less two floor holes. The
/// cavity's corners have radius `corner_r - wall`.
pub(crate) fn enclosure_volume(p: Lookup<'_>) -> f64 {
    let (l, w, h) = (p("length"), p("width"), p("height"));
    let (r, t, d) = (p("corner_r"), p("wall"), p("hole_d"));
    let rounded = |l: f64, w: f64, r: f64| l * w - (4.0 - PI) * r * r;
    rounded(l, w, r) * h
        - rounded(l - 2.0 * t, w - 2.0 * t, r - t) * (h - t)
        - 2.0 * 0.25 * PI * d * d * t
}

/// A sketch of two concentric circles about the origin of `placement`,
/// with their diameters bound to parameters.
fn annulus(
    doc: &mut Document,
    name: &str,
    placement: Placement,
    diameters: [&str; 2],
) -> FeatureId {
    let mut sketch = Sketch::new();
    let center = sketch.add_point(0.0, 0.0).expect("catalogue point");
    sketch.fix_point(center).expect("catalogue constraint");
    let mut def = SketchDef::new(placement, sketch);
    for diameter in diameters {
        let expression = e(diameter);
        let value = expression
            .eval(&doc.parameters().evaluate().scope)
            .expect("catalogue expression evaluates");
        let circle = def
            .sketch
            .add_circle(center, value / 2.0, false)
            .expect("catalogue circle");
        let curve = CurveId::Circle(circle);
        def.add_dimension(Constraint::Diameter { curve, value }, expression)
            .expect("catalogue dimension");
    }
    doc.add_feature(name, FeatureKind::Sketch(Box::new(def)))
}

fn section(sketch: FeatureId) -> Profile {
    Profile::Sketch(SketchProfile {
        sketch,
        selection: ProfileSelection::All,
    })
}

/// A pipe elbow: an annulus swept along a straight inlet, a bend toward
/// `+x`, and a straight outlet, with a drilled flange at either end.
pub(crate) fn elbow() -> Document {
    let mut doc = with_parameters(&[
        ("pipe_d", "40 mm"),
        ("bore_d", "30 mm"),
        ("inlet", "80 mm"),
        ("outlet", "80 mm"),
        ("bend_r", "45 mm"),
        ("angle", "90 deg"),
        ("flange_d", "90 mm"),
        ("flange_t", "10 mm"),
        ("bolt_circle_d", "68 mm"),
        ("bolt_d", "9 mm"),
        ("bolts", "4"),
    ]);
    let pipe_section = annulus(
        &mut doc,
        "pipe section",
        Placement::world(),
        ["pipe_d", "bore_d"],
    );
    let mut body = doc.add_feature(
        "pipe",
        FeatureKind::Sweep {
            placement: Placement::world(),
            profile: section(pipe_section),
            path: vec![
                PathSegment::Line { length: e("inlet") },
                PathSegment::Arc {
                    radius: e("bend_r"),
                    angle: e("angle"),
                    toward: [e("1"), e("0")],
                },
                PathSegment::Line {
                    length: e("outlet"),
                },
            ],
            mode: CombineMode::NewBody,
        },
    );
    // Each flange stands on the pipe's end plane and grows back along the
    // pipe: the inlet end up, the outlet end against the final heading
    // `(sin angle, 0, cos angle)`.
    let outlet = Placement::on(PlacementBase::Explicit {
        origin: e3(
            "bend_r * (1 - cos(angle)) + outlet * sin(angle)",
            "0",
            "inlet + bend_r * sin(angle) + outlet * cos(angle)",
        ),
        normal: e3("-sin(angle)", "0", "-cos(angle)"),
        x_dir: e3("0", "1", "0"),
    });
    for (end, placement, axis_origin, axis_direction) in [
        (
            "inlet",
            Placement::world(),
            e3("0", "0", "0"),
            e3("0", "0", "1"),
        ),
        (
            "outlet",
            outlet,
            e3(
                "bend_r * (1 - cos(angle)) + outlet * sin(angle)",
                "0",
                "inlet + bend_r * sin(angle) + outlet * cos(angle)",
            ),
            e3("sin(angle)", "0", "cos(angle)"),
        ),
    ] {
        let ring = annulus(
            &mut doc,
            &format!("{end} ring"),
            placement.clone(),
            ["flange_d", "bore_d"],
        );
        let flange = doc.add_feature(
            &format!("{end} flange"),
            FeatureKind::Extrude {
                placement: Placement::world(),
                profile: section(ring),
                distance: e("flange_t"),
                mode: CombineMode::Add(BodyRef::first(body)),
                options: Box::default(),
            },
        );
        let hole = doc.add_feature(
            &format!("{end} bolt"),
            FeatureKind::Hole {
                target: BodyRef::first(flange),
                placement: placement.with_offset(e3("0", "0", "flange_t")),
                position: [e("bolt_circle_d / 2"), e("0")],
                diameter: e("bolt_d"),
                depth: HoleDepth::Blind(e("flange_t")),
            },
        );
        body = doc.add_feature(
            &format!("{end} bolts"),
            FeatureKind::Pattern {
                seed: hole,
                target: BodyRef::first(hole),
                layout: PatternLayout::Circular {
                    axis_origin,
                    axis_direction,
                    angle_step: e("2 * pi / bolts"),
                    count: e("bolts"),
                },
            },
        );
    }
    doc
}

/// Pappus along the pipe, plus two flange rings outside it, less the bolt
/// holes.
pub(crate) fn elbow_volume(p: Lookup<'_>) -> f64 {
    let disc = |name: &str| 0.25 * PI * p(name) * p(name);
    (disc("pipe_d") - disc("bore_d")) * (p("inlet") + p("bend_r") * p("angle") + p("outlet"))
        + 2.0 * (disc("flange_d") - disc("pipe_d")) * p("flange_t")
        - 2.0 * p("bolts") * disc("bolt_d") * p("flange_t")
}

/// An angle bracket modelled as one half: an L profile extruded over half
/// the width, drilled, its free corners chamfered; then mirrored in the
/// half's own cut face and united. The outer edge and the inner corner,
/// now running over the full width, are chamfered and filleted last.
pub(crate) fn mirrored() -> Document {
    let mut doc = with_parameters(&[
        ("leg_a", "70 mm"),
        ("leg_b", "50 mm"),
        ("thickness", "6 mm"),
        ("width", "60 mm"),
        ("hole_d", "7 mm"),
        ("hole_z", "width / 4"),
        ("corner", "8 mm"),
        ("edge", "2 mm"),
        ("inner_r", "5 mm"),
    ]);
    let half = doc.add_feature(
        "half",
        FeatureKind::Extrude {
            placement: Placement::world(),
            profile: polygon(&[
                ("0", "0"),
                ("leg_a", "0"),
                ("leg_a", "thickness"),
                ("thickness", "thickness"),
                ("thickness", "leg_b"),
                ("0", "leg_b"),
            ]),
            distance: e("width / 2"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    let side = |i| FaceName::new(half, FaceRole::Side(i));
    let end = FaceName::new(half, FaceRole::CapEnd);
    // Drilled from the inner face of each leg; local x of the first
    // placement is world x and local y world -z.
    let hole_a = doc.add_feature(
        "hole a",
        FeatureKind::Hole {
            target: BodyRef::first(half),
            placement: Placement::on(PlacementBase::Explicit {
                origin: e3("0", "thickness", "0"),
                normal: e3("0", "1", "0"),
                x_dir: e3("1", "0", "0"),
            }),
            position: [e("(leg_a + thickness) / 2"), e("-hole_z")],
            diameter: e("hole_d"),
            depth: HoleDepth::ThroughAll,
        },
    );
    let hole_b = doc.add_feature(
        "hole b",
        FeatureKind::Hole {
            target: BodyRef::first(hole_a),
            placement: Placement::on(PlacementBase::Explicit {
                origin: e3("thickness", "0", "0"),
                normal: e3("1", "0", "0"),
                x_dir: e3("0", "1", "0"),
            }),
            position: [e("(leg_b + thickness) / 2"), e("hole_z")],
            diameter: e("hole_d"),
            depth: HoleDepth::ThroughAll,
        },
    );
    let corners = doc.add_feature(
        "corners",
        FeatureKind::Chamfer {
            target: BodyRef::first(hole_b),
            edges: vec![
                EdgeRef::between(side(1), end.clone()),
                EdgeRef::between(side(4), end),
            ],
            distance: e("corner"),
            shape: kfeature::ChamferShape::Equal,
        },
    );
    let whole = doc.add_feature(
        "mirror",
        FeatureKind::Mirror {
            target: BodyRef::first(corners),
            plane: Placement::on(PlacementBase::OnFace(FaceRef {
                body: BodyRef::first(corners),
                face: FaceName::new(half, FaceRole::CapStart),
            })),
            mode: MirrorMode::Unite,
        },
    );
    let edge = doc.add_feature(
        "outer edge",
        FeatureKind::Chamfer {
            target: BodyRef::first(whole),
            edges: vec![EdgeRef::between(side(0), side(5))],
            distance: e("edge"),
            shape: kfeature::ChamferShape::Equal,
        },
    );
    doc.add_feature(
        "inner corner",
        FeatureKind::Fillet {
            target: BodyRef::first(edge),
            edges: vec![EdgeRef::between(side(2), side(3))],
            radius: e("inner_r"),
        },
    );
    doc
}

/// Section times width, less four holes and four corner prisms
/// (`corner^2 / 2` by the thickness), less the outer edge's prism, plus the
/// inner fillet `(1 - pi/4) r^2`.
pub(crate) fn mirrored_volume(p: Lookup<'_>) -> f64 {
    let (a, b, t, w) = (p("leg_a"), p("leg_b"), p("thickness"), p("width"));
    let (d, c, k, r) = (p("hole_d"), p("corner"), p("edge"), p("inner_r"));
    (a * t + (b - t) * t) * w
        - 4.0 * 0.25 * PI * d * d * t
        - 4.0 * 0.5 * c * c * t
        - 0.5 * k * k * w
        + (1.0 - PI / 4.0) * r * r * w
}
