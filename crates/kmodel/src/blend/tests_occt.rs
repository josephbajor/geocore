//! Differential test of edge blends against OpenCascade.
//!
//! `tests/fixtures/blend/cases.txt` holds base solids (CSG stack programs
//! plus polygon prisms) with blend stages whose edges are selected
//! geometrically; `reference.tsv` holds what OpenCascade's
//! `BRepFilletAPI_MakeChamfer` / `MakeFillet` produce for each (or, where
//! three chamfers meet at a corner of a convex polyhedron, the plane-extended
//! mitre computed with OpenCascade Booleans). Both are written by
//! `scripts/oracle/occt/blend_{cases,reference}.py`; OpenCascade is not
//! needed here.
//!
//! Every case OpenCascade completes is classified: agree (volume and area
//! within `1e-7` relative, centroid within `1e-7` of the size, equal solid
//! count, `check_brep` clean), refused (a typed error, ratcheted exactly
//! with its class), or wrong (any other result), which must not occur.

use std::collections::BTreeMap;

use kcore::tolerance::Tolerances;
use kgeom::curve::Curve;
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Point3, Vec3};

use super::{BlendDomain, BlendError, EdgeBlend, blend_edges};
use crate::boolean::{BoolOp, BooleanError, boolean};
use crate::brep::{Brep, BrepCurve, EdgeIx, EdgeSpan};
use crate::build::{Profile, ProfileSegment, block, cone, cylinder, extrude_profile};
use crate::check::check_brep;
use crate::measure::mass_properties;

const CASES: &str = include_str!("../../tests/fixtures/blend/cases.txt");
const REFERENCE: &str = include_str!("../../tests/fixtures/blend/reference.tsv");

/// Selector tolerance, absolute (the README's).
const SELECT: f64 = 1.0e-6;
/// Relative agreement on volume, area and centroid.
const AGREE: f64 = 1.0e-7;

/// One line of a base program.
pub enum Step {
    /// A primitive solid.
    Solid(Brep),
    /// A Boolean of the two topmost solids.
    Op(BoolOp),
}

/// An edge selector, in world coordinates.
pub enum Selector {
    /// Straight edges lying on the segment.
    Line([f64; 3], [f64; 3]),
    /// Edges on the circle (centre, axis, radius).
    Circle([f64; 3], [f64; 3], f64),
    /// The edge on the circle whose mid point is the given one.
    Arc([f64; 3], [f64; 3], f64, [f64; 3]),
}

/// One blend stage.
pub struct Stage {
    /// Chamfer or fillet and its size.
    pub blend: EdgeBlend,
    /// What to blend.
    pub selectors: Vec<Selector>,
}

/// One case of the fixture.
pub struct Case {
    /// Case name.
    pub name: String,
    /// Family the generator put it in.
    pub family: String,
    /// The base solid's program.
    pub program: Vec<Step>,
    /// Blend stages, applied in order.
    pub stages: Vec<Stage>,
}

fn frame(n: &[f64]) -> Frame {
    Frame::new(
        Point3::new(n[0], n[1], n[2]),
        Vec3::new(n[3], n[4], n[5]),
        Vec3::new(n[6], n[7], n[8]),
    )
    .expect("case frame")
}

fn prism(n: &[f64]) -> Brep {
    let points: Vec<Point2> = n[10..].chunks(2).map(|p| Point2::new(p[0], p[1])).collect();
    let mut outer: Vec<ProfileSegment> = points[1..]
        .iter()
        .map(|&to| ProfileSegment::Line { to })
        .collect();
    outer.push(ProfileSegment::Line { to: points[0] });
    let profile = Profile {
        outer,
        holes: Vec::new(),
    };
    extrude_profile(&frame(n), &profile, n[9]).expect("prism")
}

fn stage(case: &mut Case) -> &mut Stage {
    case.stages.last_mut().expect("selector before stage")
}

fn three(n: &[f64]) -> [f64; 3] {
    [n[0], n[1], n[2]]
}

/// Parse the case file.
pub fn parse(text: &str) -> Vec<Case> {
    let mut out = Vec::new();
    let mut current: Option<Case> = None;
    for line in text.lines() {
        let line = line.split('#').next().unwrap_or("").trim();
        if line.is_empty() {
            continue;
        }
        let mut words = line.split_whitespace();
        let head = words.next().expect("head");
        let rest: Vec<&str> = words.collect();
        if head == "case" {
            current = Some(Case {
                name: rest[0].to_string(),
                family: String::new(),
                program: Vec::new(),
                stages: Vec::new(),
            });
            continue;
        }
        let case = current.as_mut().expect("line outside a case");
        let n: Vec<f64> = rest.iter().filter_map(|t| t.parse().ok()).collect();
        match head {
            "class" => case.family = rest[0].to_string(),
            "end" => out.push(current.take().expect("case")),
            "block" => {
                let solid = block(&frame(&n), [n[9], n[10], n[11]]).expect("block");
                case.program.push(Step::Solid(solid));
            }
            "cylinder" => {
                let solid = cylinder(&frame(&n), n[9], n[10]).expect("cylinder");
                case.program.push(Step::Solid(solid));
            }
            "cone" => {
                let solid = cone(&frame(&n), n[9], n[10], n[11]).expect("cone");
                case.program.push(Step::Solid(solid));
            }
            "prism" => case.program.push(Step::Solid(prism(&n))),
            "unite" => case.program.push(Step::Op(BoolOp::Unite)),
            "subtract" => case.program.push(Step::Op(BoolOp::Subtract)),
            "intersect" => case.program.push(Step::Op(BoolOp::Intersect)),
            "chamfer" => case.stages.push(Stage {
                blend: EdgeBlend::Chamfer { distance: n[0] },
                selectors: Vec::new(),
            }),
            "fillet" => case.stages.push(Stage {
                blend: EdgeBlend::Fillet { radius: n[0] },
                selectors: Vec::new(),
            }),
            "line" => stage(case)
                .selectors
                .push(Selector::Line(three(&n), three(&n[3..]))),
            "circle" => {
                stage(case)
                    .selectors
                    .push(Selector::Circle(three(&n), three(&n[3..]), n[6]))
            }
            "arc" => stage(case).selectors.push(Selector::Arc(
                three(&n),
                three(&n[3..]),
                n[6],
                three(&n[7..]),
            )),
            other => panic!("unknown case line {other}"),
        }
    }
    out
}

fn v(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

fn on_segment(p: Point3, a: Point3, b: Point3) -> bool {
    let ab = b - a;
    let t = ((p - a).dot(ab) / ab.dot(ab)).clamp(0.0, 1.0);
    (a + ab * t - p).norm() <= SELECT
}

fn matches(brep: &Brep, edge: usize, selector: &Selector) -> bool {
    let data = &brep.edges[edge];
    match (selector, &brep.curves[data.curve.0], data.span) {
        (Selector::Line(a, b), BrepCurve::Line(_), EdgeSpan::Bounded { vertices, .. }) => vertices
            .iter()
            .all(|vx| on_segment(brep.vertices[vx.0].point, v(*a), v(*b))),
        (
            Selector::Circle(c, n, r) | Selector::Arc(c, n, r, _),
            BrepCurve::Circle(circle),
            span,
        ) => {
            let on = (circle.frame().origin() - v(*c)).norm() <= SELECT
                && (circle.radius() - r).abs() <= SELECT
                && circle
                    .frame()
                    .z()
                    .cross(v(*n).normalized().expect("axis"))
                    .norm()
                    <= SELECT;
            match (selector, span) {
                (Selector::Arc(.., m), EdgeSpan::Bounded { range, .. }) => {
                    on && (circle.eval(0.5 * (range.0 + range.1)) - v(*m)).norm() <= SELECT
                }
                (Selector::Arc(..), EdgeSpan::Ring) => false,
                _ => on,
            }
        }
        _ => false,
    }
}

/// Edges matched by `selectors`, in order of first match; `None` if one
/// matches nothing.
pub fn select(brep: &Brep, selectors: &[Selector]) -> Option<Vec<EdgeIx>> {
    let mut out: Vec<EdgeIx> = Vec::new();
    for selector in selectors {
        let found: Vec<EdgeIx> = (0..brep.edges.len())
            .filter(|&e| matches(brep, e, selector))
            .map(EdgeIx)
            .collect();
        if found.is_empty() {
            return None;
        }
        for edge in found {
            if !out.contains(&edge) {
                out.push(edge);
            }
        }
    }
    Some(out)
}

fn boolean_class(error: &BooleanError) -> &'static str {
    match error {
        BooleanError::InvalidOperand { .. } => "invalid-operand",
        BooleanError::AmbiguousGeometry { .. } => "ambiguous",
        BooleanError::TangentContact { .. } => "tangent",
        BooleanError::NonRepresentableIntersection { .. } => "non-representable",
        BooleanError::NonManifoldResult { .. } => "non-manifold",
        BooleanError::DegenerateSliver { .. } => "sliver",
        BooleanError::InternalInconsistency { .. } => "internal",
    }
}

/// A short, stable name for a refusal.
pub fn blend_class(error: &BlendError) -> String {
    match error {
        BlendError::InvalidIndex => "invalid-index".into(),
        BlendError::InvalidSize => "invalid-size".into(),
        BlendError::DuplicateEdge { .. } => "duplicate".into(),
        BlendError::OutsideDomain { reason, .. } => match reason {
            BlendDomain::Carrier => "domain:carrier",
            BlendDomain::Faces => "domain:faces",
            BlendDomain::Smooth => "domain:smooth",
            BlendDomain::Sharp => "domain:sharp",
            BlendDomain::End => "domain:end",
            BlendDomain::Corner => "domain:corner",
        }
        .into(),
        BlendError::Tool { error, .. } => {
            let text = format!("{error:?}");
            let head: String = text
                .chars()
                .take_while(char::is_ascii_alphanumeric)
                .collect();
            format!("tool:{head}")
        }
        BlendError::Boolean { error, .. } => format!("boolean:{}", boolean_class(error)),
        BlendError::Interference { .. } => "interference".into(),
        BlendError::Measure { .. } => "measure".into(),
    }
}

/// What the kernel made of a case.
pub enum Outcome {
    /// The blended solid and the number of edges each stage selected.
    Solid(Brep, Vec<usize>),
    /// A refusal: its class and the edge counts of the stages reached.
    Refused(String, Vec<usize>),
    /// A selector matched nothing at the given stage.
    Unselected(usize),
}

/// Build the base solid and apply every stage.
pub fn run(case: &Case) -> Outcome {
    let mut stack: Vec<Brep> = Vec::new();
    for step in &case.program {
        match step {
            Step::Solid(solid) => stack.push(solid.clone()),
            Step::Op(op) => {
                let right = stack.pop().expect("operand");
                let left = stack.pop().expect("operand");
                match boolean(&left, &right, *op) {
                    Ok(solid) => stack.push(solid),
                    Err(error) => {
                        return Outcome::Refused(format!("base:{}", boolean_class(&error)), vec![]);
                    }
                }
            }
        }
    }
    let mut solid = stack.pop().expect("one solid");
    let mut counts = Vec::new();
    for (index, stage) in case.stages.iter().enumerate() {
        let Some(edges) = select(&solid, &stage.selectors) else {
            return Outcome::Unselected(index);
        };
        counts.push(edges.len());
        match blend_edges(&solid, &edges, stage.blend) {
            Ok(next) => solid = next,
            Err(error) => return Outcome::Refused(blend_class(&error), counts),
        }
    }
    Outcome::Solid(solid, counts)
}

/// One reference row.
pub struct Row {
    /// `ok`, or why OpenCascade's answer is excluded.
    pub status: String,
    /// `occt` or `mitre`.
    pub kind: String,
    /// Solid count.
    pub solids: usize,
    /// Volume.
    pub volume: f64,
    /// Surface area.
    pub area: f64,
    /// Face count.
    pub faces: usize,
    /// Centroid.
    pub centroid: [f64; 3],
    /// Edges selected per stage, `+`-joined.
    pub edges: String,
}

/// Parse `reference.tsv`.
pub fn reference(text: &str) -> BTreeMap<String, Row> {
    let mut out = BTreeMap::new();
    for line in text.lines().skip(1) {
        let c: Vec<&str> = line.split('\t').collect();
        let number = |i: usize| c[i].parse::<f64>().expect("number");
        out.insert(
            c[0].to_string(),
            Row {
                status: c[1].to_string(),
                kind: c[2].to_string(),
                solids: c[3].parse().expect("solids"),
                volume: number(4),
                area: number(5),
                faces: c[6].parse().expect("faces"),
                centroid: [number(7), number(8), number(9)],
                edges: c[10].to_string(),
            },
        );
    }
    out
}

fn joined(counts: &[usize]) -> String {
    let parts: Vec<String> = counts.iter().map(usize::to_string).collect();
    if parts.is_empty() {
        "-".into()
    } else {
        parts.join("+")
    }
}

/// Compare a kernel result with its reference row; `Err` describes a
/// disagreement.
fn compare(solid: &Brep, counts: &[usize], row: &Row) -> Result<(), String> {
    check_brep(solid, Tolerances::default()).map_err(|e| format!("check_brep: {e:?}"))?;
    if joined(counts) != row.edges {
        return Err(format!("selected {} vs {}", joined(counts), row.edges));
    }
    if solid.solids.len() != row.solids {
        return Err(format!("solids {} vs {}", solid.solids.len(), row.solids));
    }
    let measured = mass_properties(solid).map_err(|e| format!("measure: {e:?}"))?;
    let scale = row.area.sqrt();
    let close = |a: f64, b: f64, size: f64| (a - b).abs() <= AGREE * size;
    let centroid = [
        measured.centroid.x,
        measured.centroid.y,
        measured.centroid.z,
    ];
    if !close(measured.volume, row.volume, row.volume.abs())
        || !close(measured.area, row.area, row.area.abs())
        || (0..3).any(|i| !close(centroid[i], row.centroid[i], scale))
    {
        return Err(format!(
            "volume {} vs {}, area {} vs {}, centroid {centroid:?} vs {:?}",
            measured.volume, row.volume, measured.area, row.area, row.centroid
        ));
    }
    Ok(())
}

/// Outcome of the whole differential.
#[derive(Default)]
struct Tally {
    agree: Vec<String>,
    refused: Vec<(String, String)>,
    wrong: Vec<String>,
    /// Cases OpenCascade did not give a comparable answer for, with the
    /// kernel's outcome.
    excluded: Vec<(String, String)>,
    face_mismatch: Vec<String>,
}

fn differential() -> Tally {
    let cases = parse(CASES);
    let rows = reference(REFERENCE);
    assert_eq!(cases.len(), rows.len(), "cases and reference rows");
    let workers = std::thread::available_parallelism().map_or(4, |n| n.get().min(16));
    let outcomes: Vec<Outcome> = std::thread::scope(|scope| {
        let chunk = cases.len().div_ceil(workers);
        let handles: Vec<_> = cases
            .chunks(chunk)
            .map(|part| scope.spawn(move || part.iter().map(run).collect::<Vec<_>>()))
            .collect();
        handles
            .into_iter()
            .flat_map(|h| h.join().expect("worker"))
            .collect()
    });
    let mut t = Tally::default();
    for (case, outcome) in cases.iter().zip(outcomes) {
        let row = &rows[&case.name];
        let name = case.name.clone();
        if row.status != "ok" {
            let what = match &outcome {
                Outcome::Solid(solid, _) => match check_brep(solid, Tolerances::default()) {
                    Ok(()) => "solid".to_string(),
                    Err(e) => format!("INVALID {e:?}"),
                },
                Outcome::Refused(class, _) => class.clone(),
                Outcome::Unselected(stage) => format!("unselected:{stage}"),
            };
            t.excluded.push((name, format!("{} -> {what}", row.status)));
            continue;
        }
        match outcome {
            Outcome::Solid(solid, counts) => match compare(&solid, &counts, row) {
                Ok(()) => {
                    if solid.faces.len() != row.faces {
                        t.face_mismatch.push(format!(
                            "{name}: {} vs {}",
                            solid.faces.len(),
                            row.faces
                        ));
                    }
                    t.agree.push(name);
                }
                Err(why) => t.wrong.push(format!("{name} [{}]: {why}", case.family)),
            },
            Outcome::Refused(class, counts) => {
                // A refusal after selecting other edges than OpenCascade did
                // is a selection disagreement, not a refusal.
                let reference: Vec<&str> = row.edges.split('+').collect();
                let reached: Vec<String> = counts.iter().map(usize::to_string).collect();
                if !reached.iter().zip(&reference).all(|(a, b)| a == b) {
                    t.wrong.push(format!(
                        "{name}: selected {} vs {}",
                        joined(&counts),
                        row.edges
                    ));
                } else {
                    t.refused.push((name, class));
                }
            }
            Outcome::Unselected(stage) => t
                .wrong
                .push(format!("{name}: stage {stage} selects nothing")),
        }
    }
    let kinds = rows.values().filter(|r| r.kind == "mitre").count();
    eprintln!(
        "blend occt: agree {} refused {} wrong {} excluded {} total {} (mitre references {kinds}, face count differs {})",
        t.agree.len(),
        t.refused.len(),
        t.wrong.len(),
        t.excluded.len(),
        cases.len(),
        t.face_mismatch.len()
    );
    if std::env::var_os("BLEND_OCCT_VERBOSE").is_some() {
        for (n, c) in &t.refused {
            eprintln!("refused {n} {c}");
        }
        for (n, c) in &t.excluded {
            eprintln!("excluded {n} {c}");
        }
        for f in &t.face_mismatch {
            eprintln!("faces {f}");
        }
    }
    t
}

/// Refused cases with their classes. Improvements must shrink this list; a
/// new refusal or any disagreement fails the test.
const REFUSED: &[(&str, &str)] = &[
    ("arc_half_cylinder_2", "boolean:ambiguous"),
    ("arc_half_cylinder_3_tilted", "boolean:ambiguous"),
    ("arc_quarter_cylinder_6", "boolean:ambiguous"),
    ("arc_quarter_cylinder_7_tilted", "boolean:ambiguous"),
    ("block_all_0_fillet", "boolean:tangent"),
    ("block_all_0_fillet_tilted", "boolean:tangent"),
    ("block_all_1_fillet", "boolean:tangent"),
    ("block_all_1_fillet_tilted", "boolean:tangent"),
    ("block_all_2_fillet", "boolean:tangent"),
    ("block_all_2_fillet_tilted", "boolean:tangent"),
    ("block_top_loop_0_fillet", "boolean:non-representable"),
    (
        "block_top_loop_0_fillet_tilted",
        "boolean:non-representable",
    ),
    ("block_top_loop_1_fillet", "boolean:non-representable"),
    (
        "block_top_loop_1_fillet_tilted",
        "boolean:non-representable",
    ),
    ("block_top_loop_2_fillet", "boolean:non-representable"),
    (
        "block_top_loop_2_fillet_tilted",
        "boolean:non-representable",
    ),
    ("block_vertex2_02", "boolean:non-representable"),
    ("block_vertex2_03_tilted", "boolean:non-representable"),
    ("block_vertex2_06", "boolean:non-representable"),
    ("block_vertex2_07_tilted", "boolean:non-representable"),
    ("block_vertex2_10", "boolean:non-representable"),
    ("block_vertex2_11_tilted", "boolean:non-representable"),
    ("block_vertex3_02", "boolean:tangent"),
    ("block_vertex3_03_tilted", "boolean:tangent"),
    ("block_vertex3_06", "boolean:tangent"),
    ("block_vertex3_07_tilted", "boolean:tangent"),
    ("block_vertex3_10", "boolean:tangent"),
    ("block_vertex3_11_tilted", "boolean:tangent"),
    ("chamfered_top_loop_fillet_0p5", "boolean:non-representable"),
    (
        "chamfered_top_loop_fillet_0p5_tilted",
        "boolean:non-representable",
    ),
    ("chamfered_top_loop_fillet_0p8", "boolean:non-representable"),
    (
        "chamfered_top_loop_fillet_0p8_tilted",
        "boolean:non-representable",
    ),
    ("cone_rim_base_03_tilted", "tool:SpindleTorus"),
    ("cone_rim_base_07_tilted", "tool:SpindleTorus"),
    ("cone_rim_base_10", "tool:SpindleTorus"),
    ("cone_rim_top_02", "tool:SpindleTorus"),
    ("cone_rim_top_06", "tool:SpindleTorus"),
    ("cone_rim_top_11_tilted", "tool:SpindleTorus"),
    ("cone_rim_top_15_tilted", "tool:SpindleTorus"),
    ("cylinder_rim_bottom_07_tilted", "tool:SpindleTorus"),
    ("cylinder_rim_bottom_10", "tool:SpindleTorus"),
    ("cylinder_rim_top_03_tilted", "tool:SpindleTorus"),
    ("cylinder_rim_top_06", "boolean:tangent"),
    ("cylinder_rim_top_15_tilted", "tool:SpindleTorus"),
    ("hole_rim_bottom_07_tilted", "boolean:non-representable"),
    ("hole_rim_top_03_tilted", "boolean:non-representable"),
    ("l_concave_and_top_fillet", "domain:corner"),
    ("l_concave_and_top_fillet_tilted", "domain:corner"),
    ("plate_top_and_hole_fillet", "boolean:non-representable"),
    (
        "plate_top_and_hole_fillet_tilted",
        "boolean:non-representable",
    ),
    (
        "rounded_top_loop_chamfer_0p6_0p2",
        "boolean:non-representable",
    ),
    (
        "rounded_top_loop_chamfer_0p6_0p2_tilted",
        "boolean:non-representable",
    ),
    (
        "rounded_top_loop_chamfer_0p8_0p5",
        "boolean:non-representable",
    ),
    (
        "rounded_top_loop_chamfer_0p8_0p5_tilted",
        "boolean:non-representable",
    ),
    ("rounded_top_loop_fillet_0p4_0p4", "tool:AxisContact"),
    ("rounded_top_loop_fillet_0p4_0p4_tilted", "tool:AxisContact"),
    (
        "rounded_top_loop_fillet_0p6_0p2",
        "boolean:non-representable",
    ),
    (
        "rounded_top_loop_fillet_0p6_0p2_tilted",
        "boolean:non-representable",
    ),
    ("rounded_top_loop_fillet_0p8_0p5", "tool:SpindleTorus"),
    (
        "rounded_top_loop_fillet_0p8_0p5_tilted",
        "tool:SpindleTorus",
    ),
    ("shaft_flat_arc_chamfer", "domain:end"),
    ("shaft_flat_arc_fillet", "domain:end"),
    ("shaft_flat_top_line_chamfer", "domain:end"),
    ("shaft_flat_top_line_fillet", "domain:end"),
    ("shaft_flat_upright_chamfer", "domain:faces"),
    ("shaft_flat_upright_fillet", "domain:faces"),
    ("stepped_shaft_all_15_tilted", "boolean:ambiguous"),
    ("stepped_shaft_end_10", "tool:SpindleTorus"),
    ("stepped_shaft_foot_07_tilted", "boolean:ambiguous"),
    ("stepped_shaft_step_03_tilted", "boolean:ambiguous"),
];

/// Cases without a comparable OpenCascade answer, with the kernel's
/// outcome (`status -> outcome`).
const EXCLUDED: &[(&str, &str)] = &[
    ("block_too_large_0_chamfer", "failed:blend0 -> interference"),
    ("block_too_large_0_fillet", "failed:blend0 -> interference"),
    ("block_too_large_1_chamfer", "failed:blend0 -> interference"),
    ("block_too_large_1_fillet", "failed:blend0 -> interference"),
    (
        "rounded_top_loop_chamfer_0p4_0p4",
        "failed:blend1 -> tool:ConeApex",
    ),
    ("rounded_one_edge_chamfer", "chain:1 -> solid"),
    (
        "rounded_one_edge_fillet",
        "chain:1 -> boolean:non-representable",
    ),
    (
        "l_concave_and_top_chamfer",
        "corner:0 -> boolean:non-manifold",
    ),
    (
        "rounded_top_loop_chamfer_0p4_0p4_tilted",
        "failed:blend1 -> tool:ConeApex",
    ),
    ("rounded_one_edge_chamfer_tilted", "chain:1 -> solid"),
    (
        "rounded_one_edge_fillet_tilted",
        "chain:1 -> boolean:non-representable",
    ),
    (
        "l_concave_and_top_chamfer_tilted",
        "corner:0 -> boolean:non-manifold",
    ),
];

/// Known wrong answers (minimal cases, kept failing until fixed).
const KNOWN_WRONG: &[&str] = &[];

#[test]
fn occt_blend_differential_ratchet() {
    let t = differential();
    for w in &t.wrong {
        eprintln!("WRONG {w}");
    }
    assert!(
        t.wrong.is_empty(),
        "disagreements with OpenCascade (known: {KNOWN_WRONG:?}): {:#?}",
        t.wrong
    );
    let mut refused = t.refused.clone();
    refused.sort();
    let expect: Vec<(String, String)> = REFUSED
        .iter()
        .map(|(n, c)| (n.to_string(), c.to_string()))
        .collect();
    assert_eq!(refused, expect, "refusal ratchet changed");
    let excluded: Vec<(String, String)> = EXCLUDED
        .iter()
        .map(|(n, c)| (n.to_string(), c.to_string()))
        .collect();
    assert_eq!(t.excluded, excluded, "excluded outcomes changed");
    assert_eq!(t.agree.len(), 284);
}
