//! The blend fixtures: reading, building and naming.
//!
//! `tests/fixtures/blend/cases.txt` holds base solids (CSG stack programs
//! plus polygon prisms) with blend stages whose edges are selected
//! geometrically (grammar in the README beside it). This file is also
//! compiled into the tests of `kstep`, so it names the crate as `kmodel`.

use std::collections::BTreeMap;

use kgeom::curve::Curve;
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Point3, Vec3};

use kmodel::blend::{BlendDomain, BlendError, EdgeBlend, blend_edges};
use kmodel::boolean::{BoolOp, BooleanError, boolean};
use kmodel::brep::{Brep, BrepCurve, BrepSurface, EdgeIx, EdgeSpan, FaceIx};
use kmodel::build::{
    Profile, ProfileSegment, block, cone, cylinder, extrude_profile, sphere, torus,
};

/// The case file.
pub const CASES: &str = include_str!("../../tests/fixtures/blend/cases.txt");

/// Selector tolerance, absolute (the README's).
const SELECT: f64 = 1.0e-6;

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
    /// Chamfer or fillet and its size; a placeholder reference face is
    /// resolved from `on`.
    pub blend: EdgeBlend,
    /// Point and outward normal of the planar reference face.
    pub on: Option<([f64; 3], [f64; 3])>,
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
            "sphere" => {
                let solid = sphere(&frame(&n), n[9]).expect("sphere");
                case.program.push(Step::Solid(solid));
            }
            "torus" => {
                let solid = torus(&frame(&n), n[9], n[10]).expect("torus");
                case.program.push(Step::Solid(solid));
            }
            "chamfer" | "fillet" | "chamfer2" | "chamfer_angle" => case.stages.push(Stage {
                blend: match head {
                    "chamfer" => EdgeBlend::Chamfer { distance: n[0] },
                    "fillet" => EdgeBlend::Fillet { radius: n[0] },
                    "chamfer2" => EdgeBlend::ChamferDistances {
                        on: FaceIx(0),
                        distances: [n[0], n[1]],
                    },
                    _ => EdgeBlend::ChamferAngle {
                        on: FaceIx(0),
                        distance: n[0],
                        angle: n[1],
                    },
                },
                on: None,
                selectors: Vec::new(),
            }),
            "on" => stage(case).on = Some((three(&n), three(&n[3..]))),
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
        BlendError::ReferenceFace { .. } => "reference-face".into(),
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
        BlendError::NotEmbedded { .. } => "not-embedded".into(),
        BlendError::EmbeddingUndecided { .. } => "embedding-undecided".into(),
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

/// The stage's blend with its reference face looked up.
fn resolved(brep: &Brep, stage: &Stage) -> EdgeBlend {
    let Some((p, n)) = stage.on else {
        return stage.blend;
    };
    let found: Vec<usize> = (0..brep.faces.len())
        .filter(|&face| {
            let BrepSurface::Plane(plane) = &brep.surfaces[brep.faces[face].surface.0] else {
                return false;
            };
            let z = plane.frame().z();
            let outward = if brep.faces[face].sense == ktopo::entity::Sense::Forward {
                z
            } else {
                -z
            };
            outward.dot(v(n)) > 1.0 - 1e-9 && z.dot(v(p) - plane.frame().origin()).abs() <= SELECT
        })
        .collect();
    assert_eq!(found.len(), 1, "reference face");
    match stage.blend {
        EdgeBlend::ChamferDistances { distances, .. } => EdgeBlend::ChamferDistances {
            on: FaceIx(found[0]),
            distances,
        },
        EdgeBlend::ChamferAngle {
            distance, angle, ..
        } => EdgeBlend::ChamferAngle {
            on: FaceIx(found[0]),
            distance,
            angle,
        },
        other => other,
    }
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
        match blend_edges(&solid, &edges, resolved(&solid, stage)) {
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

/// Edge counts as the reference writes them.
pub fn joined(counts: &[usize]) -> String {
    let parts: Vec<String> = counts.iter().map(usize::to_string).collect();
    if parts.is_empty() {
        "-".into()
    } else {
        parts.join("+")
    }
}

/// `work` on every case of `cases`, shared out among threads; the results in
/// case order.
pub fn on_every<T: Send>(cases: &[Case], work: impl Fn(&Case) -> T + Sync) -> Vec<T> {
    let workers = std::thread::available_parallelism().map_or(4, |n| n.get().min(16));
    // The costs differ widely: each worker takes the next case.
    let taken = std::sync::atomic::AtomicUsize::new(0);
    let run = || {
        let mut done = Vec::new();
        loop {
            let index = taken.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            let Some(case) = cases.get(index) else {
                return done;
            };
            done.push((index, work(case)));
        }
    };
    let mut results: Vec<(usize, T)> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..workers).map(|_| scope.spawn(run)).collect();
        handles
            .into_iter()
            .flat_map(|h| h.join().expect("worker"))
            .collect()
    });
    results.sort_by_key(|(index, _)| *index);
    results.into_iter().map(|(_, result)| result).collect()
}

/// Check every solid that part `part` of `parts` of the case file gives;
/// the number of solids and what `check` found wrong.
pub fn check_solids(
    part: usize,
    parts: usize,
    check: impl Fn(&Brep) -> Result<(), String> + Sync,
) -> (usize, Vec<String>) {
    let cases: Vec<Case> = parse(CASES).into_iter().skip(part).step_by(parts).collect();
    let checked = on_every(&cases, |case| match run(case) {
        Outcome::Solid(solid, _) => {
            Some(check(&solid).map_err(|why| format!("{}: {why}", case.name)))
        }
        _ => None,
    });
    let solids: Vec<_> = checked.into_iter().flatten().collect();
    let count = solids.len();
    (count, solids.into_iter().filter_map(Result::err).collect())
}
