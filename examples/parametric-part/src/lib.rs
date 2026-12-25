//! Parametric parts from feature histories.
//!
//! Each part here is a `kfeature` document: named parameters with units and
//! an ordered list of features (revolves, extrusions, sweeps, holes,
//! patterns, blends, shells, mirrors).
//! Changing a parameter and regenerating rebuilds the solid; a kept
//! `Regenerator` rebuilds only the features the change reaches.
//! The catalogue doubles as an end-to-end check of the kernel: every part
//! has a closed-form volume as a function of its parameters, survives a
//! round trip through the document text format, and exports to STEP.

mod bodies;
mod cams;
mod export;
mod plates;

pub use export::{Format, export_files};

use std::fmt::Write as _;

use kernel::Point3;
use kfeature::serialize::{parse_document, write_document};
use kfeature::{
    BodyRef, CombineMode, Document, Expr, FeatureKind, FeatureStatus, HoleDepth, PatternLayout,
    Placement, PlacementBase, PolygonProfile, Profile, RegenResult, RevolveAxis, RevolveExtent,
};

const PI: f64 = core::f64::consts::PI;

fn e(source: &str) -> Expr {
    Expr::parse(source).expect("catalogue expression parses")
}

fn e3(a: &str, b: &str, c: &str) -> [Expr; 3] {
    [e(a), e(b), e(c)]
}

fn polygon(points: &[(&str, &str)]) -> Profile {
    Profile::Polygon(PolygonProfile {
        outer: points.iter().map(|(x, y)| [e(x), e(y)]).collect(),
        holes: Vec::new(),
    })
}

/// Looks a parameter's value up by name, in SI units.
pub type Lookup<'a> = &'a dyn Fn(&str) -> f64;

/// A catalogue entry.
pub struct Part {
    /// Short name used on the command line.
    pub name: &'static str,
    /// One-line description.
    pub summary: &'static str,
    /// The document with its default parameters.
    pub document: fn() -> Document,
    /// Closed-form volume of all its bodies in cubic metres from the
    /// parameter values.
    pub volume: fn(Lookup<'_>) -> f64,
}

/// A pipe flange: a flange and hub turned about the bore's axis, with a
/// circle of bolt holes.
fn flange() -> Document {
    let mut doc = Document::new();
    for (name, value) in [
        ("flange_d", "120 mm"),
        ("flange_t", "12 mm"),
        ("hub_d", "60 mm"),
        ("height", "40 mm"),
        ("bore_d", "30 mm"),
        ("bolt_circle_d", "90 mm"),
        ("bolt_d", "9 mm"),
        ("bolts", "6"),
    ] {
        doc.add_parameter(name, value).expect("catalogue parameter");
    }
    // Profile in the world XZ plane: x is the radius, y the height.
    let body = doc.add_feature(
        "body",
        FeatureKind::Revolve {
            placement: Placement::on(PlacementBase::Explicit {
                origin: e3("0", "0", "0"),
                normal: e3("0", "-1", "0"),
                x_dir: e3("1", "0", "0"),
            }),
            profile: polygon(&[
                ("bore_d / 2", "0"),
                ("flange_d / 2", "0"),
                ("flange_d / 2", "flange_t"),
                ("hub_d / 2", "flange_t"),
                ("hub_d / 2", "height"),
                ("bore_d / 2", "height"),
            ]),
            axis: RevolveAxis::Points([[e("0"), e("0")], [e("0"), e("1")]]),
            extent: RevolveExtent::Full,
            mode: CombineMode::NewBody,
        },
    );
    let hole = doc.add_feature(
        "bolt hole",
        FeatureKind::Hole {
            target: BodyRef::first(body),
            placement: Placement::world().with_offset(e3("0", "0", "flange_t")),
            position: [e("bolt_circle_d / 2"), e("0")],
            diameter: e("bolt_d"),
            depth: HoleDepth::ThroughAll,
        },
    );
    doc.add_feature(
        "bolt circle",
        FeatureKind::Pattern {
            seed: hole,
            target: BodyRef::first(hole),
            layout: PatternLayout::Circular {
                axis_origin: e3("0", "0", "0"),
                axis_direction: e3("0", "0", "1"),
                angle_step: e("2 * pi / bolts"),
                count: e("bolts"),
            },
        },
    );
    doc
}

fn flange_volume(p: Lookup<'_>) -> f64 {
    let quarter = |d: f64| 0.25 * PI * d * d;
    (quarter(p("flange_d")) - quarter(p("bore_d"))) * p("flange_t")
        + (quarter(p("hub_d")) - quarter(p("bore_d"))) * (p("height") - p("flange_t"))
        - p("bolts") * quarter(p("bolt_d")) * p("flange_t")
}

/// An angle bracket: an L profile extruded, with a row of holes through
/// each leg.
fn bracket() -> Document {
    let mut doc = Document::new();
    for (name, value) in [
        ("leg_a", "80 mm"),
        ("leg_b", "60 mm"),
        ("thickness", "6 mm"),
        ("width", "50 mm"),
        ("hole_d", "7 mm"),
        ("holes", "2"),
        ("pitch", "width / (holes + 1)"),
    ] {
        doc.add_parameter(name, value).expect("catalogue parameter");
    }
    let angle = doc.add_feature(
        "angle",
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
            distance: e("width"),
            mode: CombineMode::NewBody,
            options: Box::default(),
        },
    );
    // Through the leg along x: drilled from its upper face, downward.
    let first = doc.add_feature(
        "hole a",
        FeatureKind::Hole {
            target: BodyRef::first(angle),
            placement: Placement::on(PlacementBase::Explicit {
                origin: e3("0", "thickness", "0"),
                normal: e3("0", "1", "0"),
                x_dir: e3("1", "0", "0"),
            }),
            position: [e("(leg_a + thickness) / 2"), e("-pitch")],
            diameter: e("hole_d"),
            depth: HoleDepth::ThroughAll,
        },
    );
    let row_a = doc.add_feature(
        "row a",
        FeatureKind::Pattern {
            seed: first,
            target: BodyRef::first(first),
            layout: PatternLayout::Linear {
                direction: e3("0", "0", "1"),
                spacing: e("pitch"),
                count: e("holes"),
            },
        },
    );
    // Through the leg along y: drilled from its inner face, toward -x.
    let second = doc.add_feature(
        "hole b",
        FeatureKind::Hole {
            target: BodyRef::first(row_a),
            placement: Placement::on(PlacementBase::Explicit {
                origin: e3("thickness", "0", "0"),
                normal: e3("1", "0", "0"),
                x_dir: e3("0", "1", "0"),
            }),
            position: [e("(leg_b + thickness) / 2"), e("pitch")],
            diameter: e("hole_d"),
            depth: HoleDepth::ThroughAll,
        },
    );
    doc.add_feature(
        "row b",
        FeatureKind::Pattern {
            seed: second,
            target: BodyRef::first(second),
            layout: PatternLayout::Linear {
                direction: e3("0", "0", "1"),
                spacing: e("pitch"),
                count: e("holes"),
            },
        },
    );
    doc
}

fn bracket_volume(p: Lookup<'_>) -> f64 {
    let (a, b, t) = (p("leg_a"), p("leg_b"), p("thickness"));
    let hole = 0.25 * PI * p("hole_d") * p("hole_d") * t;
    (a * t + (b - t) * t) * p("width") - 2.0 * p("holes") * hole
}

/// A stepped shaft turned from a bar, with a groove and a centre bore, and
/// a flat milled on its largest step.
fn shaft() -> Document {
    let mut doc = Document::new();
    for (name, value) in [
        ("d1", "20 mm"),
        ("l1", "30 mm"),
        ("d2", "32 mm"),
        ("l2", "40 mm"),
        ("d3", "24 mm"),
        ("l3", "25 mm"),
        ("groove_w", "3 mm"),
        ("groove_d", "28 mm"),
        ("bore_d", "8 mm"),
        ("flat", "4 mm"),
        ("flat_l", "15 mm"),
    ] {
        doc.add_parameter(name, value).expect("catalogue parameter");
    }
    let turned = doc.add_feature(
        "turned",
        FeatureKind::Revolve {
            placement: Placement::on(PlacementBase::Explicit {
                origin: e3("0", "0", "0"),
                normal: e3("0", "-1", "0"),
                x_dir: e3("1", "0", "0"),
            }),
            profile: polygon(&[
                ("bore_d / 2", "0"),
                ("d1 / 2", "0"),
                ("d1 / 2", "l1"),
                ("d2 / 2", "l1"),
                ("d2 / 2", "l1 + (l2 - groove_w) / 2"),
                ("groove_d / 2", "l1 + (l2 - groove_w) / 2"),
                ("groove_d / 2", "l1 + (l2 + groove_w) / 2"),
                ("d2 / 2", "l1 + (l2 + groove_w) / 2"),
                ("d2 / 2", "l1 + l2"),
                ("d3 / 2", "l1 + l2"),
                ("d3 / 2", "l1 + l2 + l3"),
                ("bore_d / 2", "l1 + l2 + l3"),
            ]),
            axis: RevolveAxis::Points([[e("0"), e("0")], [e("0"), e("1")]]),
            extent: RevolveExtent::Full,
            mode: CombineMode::NewBody,
        },
    );
    // The flat: a block standing beside the largest step. It starts at the
    // step's shoulder and must end before the groove for the closed form
    // below to hold (`flat_l <= (l2 - groove_w) / 2`).
    doc.add_feature(
        "flat",
        FeatureKind::Extrude {
            placement: Placement::world().with_offset(e3("0", "0", "l1")),
            profile: polygon(&[
                ("d2 / 2 - flat", "-d2"),
                ("d2", "-d2"),
                ("d2", "d2"),
                ("d2 / 2 - flat", "d2"),
            ]),
            distance: e("flat_l"),
            mode: CombineMode::Cut(BodyRef::first(turned)),
            options: Box::default(),
        },
    );
    doc
}

fn shaft_volume(p: Lookup<'_>) -> f64 {
    let disc = |d: f64| 0.25 * PI * d * d;
    let bore = disc(p("bore_d"));
    let turned = (disc(p("d1")) - bore) * p("l1")
        + (disc(p("d2")) - bore) * p("l2")
        + (disc(p("d3")) - bore) * p("l3")
        - (disc(p("d2")) - disc(p("groove_d"))) * p("groove_w");
    // A circular segment of height `flat` on radius `r`:
    // r² acos(1 - h/r) - (r - h) sqrt(2rh - h²).
    let (r, h) = (0.5 * p("d2"), p("flat"));
    let chord = (2.0 * r * h - h * h).sqrt();
    let segment = r * r * kcore::math::atan2(chord, r - h) - (r - h) * chord;
    turned - segment * p("flat_l")
}

/// Every part of the catalogue.
pub fn catalogue() -> Vec<Part> {
    vec![
        Part {
            name: "flange",
            summary: "pipe flange: revolved body, circular pattern of bolt holes",
            document: flange,
            volume: flange_volume,
        },
        Part {
            name: "bracket",
            summary: "angle bracket: extruded L profile, rows of holes through both legs",
            document: bracket,
            volume: bracket_volume,
        },
        Part {
            name: "shaft",
            summary: "stepped shaft: revolved steps, groove and bore, a milled flat",
            document: shaft,
            volume: shaft_volume,
        },
        Part {
            name: "enclosure",
            summary: "open box: filleted uprights, shelled through the top, mounting holes",
            document: bodies::enclosure,
            volume: bodies::enclosure_volume,
        },
        Part {
            name: "elbow",
            summary: "pipe elbow: annulus swept through a bend, drilled flanges at both ends",
            document: bodies::elbow,
            volume: bodies::elbow_volume,
        },
        Part {
            name: "mirrored",
            summary: "angle bracket modelled as one half, mirrored in its own face, chamfered",
            document: bodies::mirrored,
            volume: bodies::mirrored_volume,
        },
        Part {
            name: "manifold",
            summary: "manifold block: countersunk gallery, rows of counterbored holes, two halves",
            document: plates::manifold,
            volume: plates::manifold_volume,
        },
        Part {
            name: "cover",
            summary: "rimmed cover: filleted and offset outline, rib, screws over its straight side",
            document: plates::cover,
            volume: plates::cover_volume,
        },
        Part {
            name: "cam",
            summary: "elliptical cam: an ellipse about an eccentric shaft bore",
            document: cams::cam,
            volume: cams::cam_volume,
        },
    ]
}

/// What regenerating a document produced.
pub struct Report {
    /// Whether every feature built.
    pub clean: bool,
    /// Human-readable summary.
    pub text: String,
    /// Volume, area and centroid of each final body.
    pub bodies: Vec<(f64, f64, Option<Point3>)>,
    /// STEP text of the final bodies, when requested and the model is clean.
    pub step: Option<String>,
}

/// Regenerate `document` and describe the result; with `export`, also
/// write the final bodies as STEP.
pub fn regenerate(document: &Document, export: bool) -> Report {
    describe(document, &document.regenerate(), export)
}

fn describe(document: &Document, model: &RegenResult, export: bool) -> Report {
    let mut text = String::new();
    for record in model.records() {
        let name = document
            .feature(record.id)
            .map_or("?", |feature| feature.name.as_str());
        let status = match &record.status {
            FeatureStatus::Ok => "ok".to_owned(),
            FeatureStatus::Suppressed => "suppressed".to_owned(),
            FeatureStatus::RolledBack => "rolled back".to_owned(),
            FeatureStatus::Failed(failure) => format!("FAILED: {failure}"),
            FeatureStatus::Skipped { .. } => "skipped (an input failed)".to_owned(),
        };
        let _ = writeln!(text, "  {name:<14} {status}");
    }
    let mut bodies = Vec::new();
    for &body in model.final_bodies() {
        match model.measure(body) {
            Ok(measure) => {
                let _ = writeln!(
                    text,
                    "  body: volume {:.6e} m^3, area {:.6e} m^2",
                    measure.volume, measure.surface_area
                );
                bodies.push((measure.volume, measure.surface_area, measure.centroid));
            }
            Err(error) => {
                let _ = writeln!(text, "  body: not measurable ({error})");
            }
        }
    }
    let clean = model.is_clean();
    let mut step = None;
    if export && clean {
        match model.export_final_step() {
            Ok(file) => step = Some(file),
            Err(error) => {
                let _ = writeln!(text, "  STEP export was refused: {error}");
            }
        }
    }
    Report {
        clean,
        text,
        bodies,
        step,
    }
}

/// Everything a model shows, floating-point values and STEP text bit for
/// bit: two regenerations agree when their fingerprints do.
pub fn fingerprint(model: &RegenResult) -> String {
    let mut out = String::new();
    for record in model.records() {
        // A refusal's text names entities by handles of its session.
        let status = match &record.status {
            FeatureStatus::Failed(_) => "failed".to_owned(),
            other => format!("{other:?}"),
        };
        let _ = writeln!(out, "{:?} {status} {:?}", record.id, record.outputs);
    }
    for &body in model.final_bodies() {
        for (_, name) in model
            .face_names(body)
            .map_or(&[][..], |names| names.entries())
        {
            let _ = writeln!(out, "{name:?}");
        }
        let _ = writeln!(out, "{:?}", model.measure(body));
    }
    let _ = writeln!(out, "{:?}", model.export_final_step().ok());
    out
}

/// Parameter values of `document` in SI units, by name.
pub fn parameter_values(document: &Document) -> impl Fn(&str) -> f64 {
    let scope = document.parameters().evaluate().scope;
    move |name: &str| scope.get(name).unwrap_or(f64::NAN)
}

/// The document as canonical text, and back.
pub fn round_trip(document: &Document) -> Option<Document> {
    parse_document(&write_document(document)).ok()
}

/// An expression near `source` that keeps a whole number whole: the next
/// one, or a value one percent larger.
pub fn nudged(source: &str) -> String {
    match source.parse::<u32>() {
        Ok(count) => format!("{count} + 1"),
        Err(_) => format!("({source}) * 1.01"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use kernel::{ImportStepRequest, Kernel, MeasureBodyRequest};
    use kfeature::{EmbeddingCheck, Regenerator};

    /// Parts on spline surfaces: the mesher refuses them.
    const FREE_FORM: [&str; 1] = ["cam"];

    /// Parameter changes per part: the defaults, then two edits each.
    fn edits(name: &str) -> Vec<Vec<(&'static str, &'static str)>> {
        match name {
            "flange" => vec![
                vec![],
                vec![
                    ("bolts", "8"),
                    ("flange_d", "150 mm"),
                    ("bolt_circle_d", "115 mm"),
                ],
                vec![
                    ("height", "25 mm"),
                    ("bore_d", "42 mm"),
                    ("bolt_d", "11 mm"),
                    ("bolts", "4"),
                ],
            ],
            "bracket" => vec![
                vec![],
                vec![("holes", "3"), ("width", "90 mm"), ("thickness", "8 mm")],
                vec![("leg_a", "45 mm"), ("leg_b", "110 mm"), ("holes", "1")],
            ],
            "shaft" => vec![
                vec![],
                vec![("d2", "40 mm"), ("groove_d", "34 mm"), ("flat", "6 mm")],
                vec![
                    ("l2", "60 mm"),
                    ("groove_w", "5 mm"),
                    ("bore_d", "12 mm"),
                    ("flat_l", "25 mm"),
                ],
            ],
            "enclosure" => vec![
                vec![],
                vec![("wall", "3 mm"), ("length", "140 mm"), ("hole_d", "6 mm")],
                vec![
                    ("corner_r", "15 mm"),
                    ("height", "20 mm"),
                    ("width", "90 mm"),
                ],
            ],
            "elbow" => vec![
                vec![],
                vec![
                    ("angle", "45 deg"),
                    ("bend_r", "60 mm"),
                    ("inlet", "100 mm"),
                    ("outlet", "95 mm"),
                ],
                vec![
                    ("bore_d", "32 mm"),
                    ("pipe_d", "46 mm"),
                    ("bolts", "3"),
                    ("inlet", "90 mm"),
                    ("outlet", "85 mm"),
                    ("flange_t", "14 mm"),
                ],
            ],
            "mirrored" => vec![
                vec![],
                vec![
                    ("width", "90 mm"),
                    ("thickness", "8 mm"),
                    ("corner", "12 mm"),
                ],
                vec![
                    ("leg_a", "50 mm"),
                    ("leg_b", "100 mm"),
                    ("inner_r", "4 mm"),
                    ("edge", "3 mm"),
                ],
            ],
            "manifold" => vec![
                vec![],
                vec![
                    ("bolts", "6"),
                    ("length", "180 mm"),
                    ("gallery_d", "20 mm"),
                    ("mouth_d", "24 mm"),
                ],
                vec![
                    ("bolts", "2"),
                    ("height", "50 mm"),
                    ("mouth_angle", "60 deg"),
                    ("head_h", "9 mm"),
                    ("parting", "38 mm"),
                ],
            ],
            "cover" => vec![
                vec![],
                vec![
                    ("width", "130 mm"),
                    ("corner_r", "15 mm"),
                    ("rim_w", "4 mm"),
                    ("screws", "5"),
                ],
                vec![
                    ("depth", "45 mm"),
                    ("plate_t", "6 mm"),
                    ("rim_h", "9 mm"),
                    ("rib_t", "3 mm"),
                    ("screw_head_d", "9 mm"),
                    ("screws", "2"),
                ],
            ],
            "cam" => vec![
                vec![],
                vec![("long", "55 mm"), ("offset", "18 mm")],
                vec![
                    ("long", "25 mm"),
                    ("bore_d", "20 mm"),
                    ("thickness", "8 mm"),
                ],
            ],
            _ => vec![vec![]],
        }
    }

    /// Every edit of the named part regenerates to its closed form, survives
    /// the text format and STEP, and is what a model kept across the edits
    /// becomes.
    fn check(name: &str) {
        for part in catalogue().into_iter().filter(|part| part.name == name) {
            let mut kept = Regenerator::new();
            let mut last_document = (part.document)();
            for edit in edits(part.name) {
                let mut document = (part.document)();
                for (name, value) in &edit {
                    document.set_parameter(name, value).unwrap();
                }
                let fresh = document.regenerate();
                let report = describe(&document, &fresh, true);
                assert!(report.clean, "{} {edit:?}:\n{}", part.name, report.text);
                let count = if part.name == "manifold" { 2 } else { 1 };
                assert_eq!(report.bodies.len(), count, "{}", report.text);
                let volume: f64 = report.bodies.iter().map(|body| body.0).sum();
                let expected = (part.volume)(&parameter_values(&document));
                assert!(
                    (volume - expected).abs() <= 1e-9 * expected,
                    "{} {edit:?}: volume {volume} vs {expected}",
                    part.name
                );

                // The text form regenerates to the same model, bit for bit,
                // on top of the one kept from the last edit.
                let reread = round_trip(&document).expect("document text parses");
                assert_eq!(
                    fingerprint(kept.regenerate(&reread)),
                    fingerprint(&fresh),
                    "{} {edit:?}",
                    part.name
                );

                // The STEP file reads back as as many solids with the same
                // measures.
                last_document = document;
                let step = report.step.expect("exported");
                let mut session = Kernel::new().create_session();
                let copy = session.create_part();
                let imported = session
                    .edit_part(copy.clone())
                    .unwrap()
                    .import_step(ImportStepRequest::new(step.as_bytes()))
                    .unwrap()
                    .into_result()
                    .unwrap();
                let bodies = imported
                    .imported()
                    .unwrap_or_else(|| panic!("{}: {:?}", part.name, imported.refusal()))
                    .bodies()
                    .to_vec();
                assert_eq!(bodies.len(), count, "{}", part.name);
                for (body, (volume, area, _)) in bodies.into_iter().zip(&report.bodies) {
                    let outcome = session
                        .part(copy.clone())
                        .unwrap()
                        .measure_body(MeasureBodyRequest::new(body))
                        .unwrap()
                        .into_result()
                        .unwrap();
                    let measure = outcome.measure().expect("measured");
                    assert!((measure.volume() - volume).abs() <= 1e-10 * volume);
                    assert!((measure.surface_area() - area).abs() <= 1e-10 * area);
                    if part.name == "cam" && edit.is_empty() {
                        // OpenCascade's reading of the file: one valid solid
                        // (`scripts/oracle/occt/step_spline_reference.py`).
                        let (v, a) = (3.9810262106281544e-5, 9.821766584976497e-3);
                        assert!((measure.volume() - v).abs() <= 1e-10 * v);
                        assert!((measure.surface_area() - a).abs() <= 1e-10 * a);
                    }
                }
            }

            // The last parameter drives late features only.
            let last = last_document.parameters().iter().last().unwrap();
            let (name, source) = (last.name().to_owned(), nudged(last.expr().source()));
            last_document.set_parameter(&name, &source).unwrap();
            let fresh = fingerprint(&last_document.regenerate());
            assert_eq!(fingerprint(kept.regenerate(&last_document)), fresh);
            assert!(kept.report().built.len() < last_document.features().len());
        }
    }

    /// Every length and angle of every part up to a twentieth off its default,
    /// all at once, and what is derived from them with them (so the manifold
    /// stays parted through the axis of its conical mouth; beside it the
    /// kernel refuses the cut, `tests/splits.rs` of `kfeature`): the part builds, sound and as its closed form says, with
    /// the names it has at the defaults, on top of the model before.
    /// `PART_SWEEP=200` draws more values than the test suite does.
    fn random_values_near_the_defaults(names: &[&str]) {
        let draws = std::env::var("PART_SWEEP").ok();
        let draws: u32 = draws.and_then(|n| n.parse().ok()).unwrap_or(2);
        let mut state = 0x2545_F491_4F6C_DD1D_u64;
        let mut wrong = Vec::new();
        for part in catalogue().into_iter().filter(|p| names.contains(&p.name)) {
            let names = |model: &RegenResult| -> Vec<Vec<String>> {
                let of = |body: &BodyRef| {
                    let names = model.face_names(*body).expect("live").entries();
                    let mut names: Vec<_> = names.iter().map(|(_, n)| format!("{n:?}")).collect();
                    names.sort();
                    names
                };
                model.final_bodies().iter().map(of).collect()
            };
            let default = (part.document)();
            let expected_names = names(&default.regenerate());
            let mut kept = Regenerator::new();
            for _ in 0..draws {
                let mut document = default.clone();
                let mut values = Vec::new();
                for parameter in default.parameters().iter() {
                    let source = parameter.expr().source();
                    let derived = !source.starts_with(|c: char| c.is_ascii_digit());
                    if derived || source.parse::<u32>().is_ok() {
                        continue;
                    }
                    state ^= state << 13;
                    state ^= state >> 7;
                    state ^= state << 17;
                    let factor = 0.95 + 0.0005 * f64::from(u8::try_from(state % 201).unwrap());
                    let source = format!("({source}) * {factor}");
                    document.set_parameter(parameter.name(), &source).unwrap();
                    values.push((parameter.name().to_owned(), source));
                }
                let model = kept.regenerate(&document);
                let expected = (part.volume)(&parameter_values(&document));
                let sound = |(_, found): &(_, EmbeddingCheck)| *found == EmbeddingCheck::Embedded;
                let what = if !model.is_clean() {
                    format!("fails: {:?}", model.records())
                } else if !model.check_embeddings().unwrap().iter().all(sound) {
                    "not embedded".to_owned()
                } else if (model.total_volume().unwrap() - expected).abs() > 1e-9 * expected {
                    format!("{:?} is not {expected}", model.total_volume())
                } else if names(model) != expected_names {
                    let (a, b) = (names(model).concat(), expected_names.concat());
                    let lost: Vec<_> = b.iter().filter(|n| !a.contains(n)).collect();
                    let new: Vec<_> = a.iter().filter(|n| !b.contains(n)).collect();
                    format!("names changed: lost {lost:?}, new {new:?}")
                } else {
                    continue;
                };
                wrong.push(format!("{}: {what}\n  at {values:?}", part.name));
            }
        }
        assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    }

    #[test]
    fn random_values_keep_the_turned_parts_and_the_bracket() {
        random_values_near_the_defaults(&["flange", "shaft", "bracket"]);
    }

    #[test]
    fn random_values_keep_the_enclosure() {
        random_values_near_the_defaults(&["enclosure"]);
    }

    #[test]
    fn random_values_keep_the_elbow_and_the_mirrored_bracket() {
        random_values_near_the_defaults(&["elbow", "mirrored"]);
    }

    #[test]
    fn random_values_keep_the_manifold() {
        random_values_near_the_defaults(&["manifold"]);
    }

    #[test]
    fn random_values_keep_the_cover() {
        random_values_near_the_defaults(&["cover"]);
    }

    /// Applying the tools of a feature together gives the model that applying
    /// them one after the other gives: statuses, names, measures and STEP
    /// entities.
    fn check_sequence(names: &[&str]) {
        for name in names {
            let part = catalogue().into_iter().find(|part| part.name == *name);
            for edit in edits(name) {
                let mut document = (part.as_ref().unwrap().document)();
                for (name, value) in &edit {
                    document.set_parameter(name, value).unwrap();
                }
                let sequence = document.regenerate_one_by_one();
                let difference = document.regenerate().difference(&sequence);
                assert_eq!(difference, None, "{name} {edit:?}");
            }
        }
    }

    #[test]
    fn the_enclosure_equals_its_sequence() {
        check_sequence(&["enclosure"]);
    }

    #[test]
    fn the_other_parts_equal_their_sequences() {
        check_sequence(&["flange", "bracket", "shaft", "elbow", "mirrored"]);
    }

    #[test]
    fn flange_follows_its_closed_form() {
        check("flange");
    }

    #[test]
    fn bracket_follows_its_closed_form() {
        check("bracket");
    }

    #[test]
    fn shaft_follows_its_closed_form() {
        check("shaft");
    }

    #[test]
    fn enclosure_follows_its_closed_form() {
        check("enclosure");
    }

    #[test]
    fn elbow_follows_its_closed_form() {
        check("elbow");
    }

    #[test]
    fn mirrored_follows_its_closed_form() {
        check("mirrored");
    }

    #[test]
    fn manifold_follows_its_closed_form() {
        check("manifold");
    }

    #[test]
    fn cover_follows_its_closed_form() {
        check("cover");
    }

    #[test]
    fn cam_follows_its_closed_form() {
        check("cam");
    }

    #[test]
    fn the_plates_equal_their_sequences() {
        check_sequence(&["manifold", "cover"]);
    }

    #[test]
    fn every_catalogue_part_has_edits() {
        let names: Vec<&str> = catalogue().iter().map(|part| part.name).collect();
        assert_eq!(
            names,
            [
                "flange",
                "bracket",
                "shaft",
                "enclosure",
                "elbow",
                "mirrored",
                "manifold",
                "cover",
                "cam"
            ]
        );
        assert!(names.iter().all(|name| edits(name).len() == 3));
    }

    /// STL and OBJ of every part, enclosing its volume to about the chord
    /// tolerance. The STEP files are checked with the closed forms.
    #[test]
    fn every_part_exports_as_meshes() {
        let step = export_files(&flange(), Format::Step, 1e-4).unwrap();
        assert!(step.len() == 1 && step[0].starts_with(b"ISO-10303-21;"));
        for part in catalogue() {
            let document = (part.document)();
            if FREE_FORM.contains(&part.name) {
                let step = export_files(&document, Format::Step, 1e-4).unwrap();
                assert!(step.len() == 1 && step[0].starts_with(b"ISO-10303-21;"));
                for format in [Format::Stl, Format::Obj] {
                    let refusal = export_files(&document, format, 1e-4).unwrap_err();
                    assert!(refusal.contains("export was refused"), "{refusal}");
                }
                continue;
            }
            let stl = export_files(&document, Format::Stl, 1e-4).unwrap();
            let obj = export_files(&document, Format::Obj, 1e-4).unwrap();
            let bodies = if part.name == "manifold" { 2 } else { 1 };
            assert_eq!([stl.len(), obj.len()], [bodies, bodies]);
            let real = |bytes: &[u8]| f64::from(f32::from_le_bytes(bytes.try_into().unwrap()));
            let mut six_volumes = 0.0;
            for facet in stl.iter().flat_map(|file| file[84..].chunks_exact(50)) {
                let [a, b, c] =
                    [12, 24, 36].map(|at| [0, 4, 8].map(|k| real(&facet[at + k..at + k + 4])));
                six_volumes += a[0] * (b[1] * c[2] - b[2] * c[1])
                    + a[1] * (b[2] * c[0] - b[0] * c[2])
                    + a[2] * (b[0] * c[1] - b[1] * c[0]);
            }
            let expected = (part.volume)(&parameter_values(&document));
            // Chords of 0.1 mm on radii of millimetres.
            let error = (six_volumes / 6.0 - expected).abs();
            assert!(error <= 0.01 * expected, "{}: {error}", part.name);
            for (stl, obj) in stl.iter().zip(&obj) {
                let text = String::from_utf8(obj.clone()).unwrap();
                let faces = text.lines().filter(|line| line.starts_with("f ")).count();
                assert_eq!(faces, (stl.len() - 84) / 50);
            }
        }
        let mut broken = flange();
        broken.set_parameter("bore_d", "80 mm").unwrap();
        assert!(export_files(&broken, Format::Stl, 1e-4).is_err());
        assert!(export_files(&flange(), Format::Stl, -1.0).is_err());
    }

    #[test]
    fn a_parameter_that_breaks_a_feature_is_reported_not_built() {
        let mut document = flange();
        // A bore wider than the hub turns the profile inside out.
        document.set_parameter("bore_d", "80 mm").unwrap();
        let report = regenerate(&document, true);
        assert!(!report.clean, "{}", report.text);
        assert!(report.step.is_none());
        assert!(report.text.contains("FAILED"), "{}", report.text);
    }
}
