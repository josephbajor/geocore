//! Facade-only CSG differential runner.
//!
//! Runs every stack program of a CSG case file through the public Boolean
//! facade and compares the resulting volume, surface area, and solid count
//! with an independently computed reference table. A case either agrees,
//! disagrees (a wrong answer), or is refused with a typed reason.
//!
//! Each result body is measured by the strongest available means: certified
//! property enclosures, then closed-form boundary integrals (bodies without
//! a Full proof), then the faceted volume. The first two are compared at
//! `--tolerance` relative (default `1e-7`), the faceted volume at `2e-3`.
//!
//! ```text
//! csg_differential CASES REFERENCE [--strategy=certified|general|fallback]
//!                  [--tolerance=RELATIVE] [--verbose]
//! ```
//!
//! The reference for the revolved set (`cases_revolved.txt`) is accurate to
//! about `3e-8` relative (see the fixture README); run it with
//! `--tolerance=1e-6`, like the sections set (`cases_sections.txt`), whose
//! surfaces meet in curves that are no conics.
//!
//! `--strategy` selects the facade's Boolean algorithm: the certified
//! pipelines (the default), the general engine, or the certified pipelines
//! with the general engine as fallback.
//!
//! The file formats are documented in `scripts/oracle/occt/csg_cases.py` and
//! `crates/kmodel/tests/fixtures/csg/README.md`.

use std::collections::BTreeMap;

use kernel::{
    BlockRequest, BodyId, BodyPropertiesRequest, BooleanBodiesRequest, BooleanOperation,
    BooleanOutcome, BooleanResult, BooleanStrategy, ConeRequest, CylinderRequest, Frame, Kernel,
    MeasureBodyRequest, PartId, Point3, Session, SphereRequest, TessOptions, TessellateBodyRequest,
    TorusRequest, Vec3,
};

type AnyError = Box<dyn std::error::Error>;

/// One line of a stack program.
enum Step {
    Block(Frame, [f64; 3]),
    Cylinder(Frame, f64, f64),
    /// Frustum: base radius, top radius, height.
    Cone(Frame, f64, f64, f64),
    Sphere(Frame, f64),
    /// Major and minor radius.
    Torus(Frame, f64, f64),
    Operation(BooleanOperation),
}

struct Case {
    name: String,
    steps: Vec<Step>,
}

struct Reference {
    volume: f64,
    area: f64,
    solids: usize,
}

/// Measured result of one case.
struct Measured {
    volume: f64,
    area: Option<f64>,
    solids: usize,
    /// Weakest measurement used for any body of the result.
    tier: Tier,
}

/// How a result body was measured, strongest first.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Tier {
    Certified,
    ClosedForm,
    Faceted,
}

fn parse_frame(values: &[f64]) -> Result<Frame, AnyError> {
    Ok(Frame::new(
        Point3::new(values[0], values[1], values[2]),
        Vec3::new(values[3], values[4], values[5]),
        Vec3::new(values[6], values[7], values[8]),
    )?)
}

fn parse_cases(text: &str) -> Result<Vec<Case>, AnyError> {
    let mut cases = Vec::new();
    let mut current: Option<Case> = None;
    for (index, raw) in text.lines().enumerate() {
        let line = raw.split('#').next().unwrap_or("");
        let mut words = line.split_whitespace();
        let Some(keyword) = words.next() else {
            continue;
        };
        let numbers = |words: std::str::SplitWhitespace<'_>, count: usize| {
            let values: Result<Vec<f64>, _> = words.map(str::parse::<f64>).collect();
            match values {
                Ok(values) if values.len() == count => Ok(values),
                _ => Err(format!("line {}: expected {count} numbers", index + 1)),
            }
        };
        if keyword == "case" {
            let name = words.next().ok_or("case without a name")?.to_owned();
            current = Some(Case {
                name,
                steps: Vec::new(),
            });
            continue;
        }
        if keyword == "end" {
            cases.push(current.take().ok_or("end without a case")?);
            continue;
        }
        let case = current.as_mut().ok_or("statement outside a case")?;
        case.steps.push(match keyword {
            "block" => {
                let values = numbers(words, 12)?;
                Step::Block(parse_frame(&values)?, [values[9], values[10], values[11]])
            }
            "cylinder" => {
                let values = numbers(words, 11)?;
                Step::Cylinder(parse_frame(&values)?, values[9], values[10])
            }
            "cone" => {
                let values = numbers(words, 12)?;
                Step::Cone(parse_frame(&values)?, values[9], values[10], values[11])
            }
            "sphere" => {
                let values = numbers(words, 10)?;
                Step::Sphere(parse_frame(&values)?, values[9])
            }
            "torus" => {
                let values = numbers(words, 11)?;
                Step::Torus(parse_frame(&values)?, values[9], values[10])
            }
            "unite" => Step::Operation(BooleanOperation::Unite),
            "subtract" => Step::Operation(BooleanOperation::Subtract),
            "intersect" => Step::Operation(BooleanOperation::Intersect),
            other => return Err(format!("line {}: unknown keyword {other}", index + 1).into()),
        });
    }
    Ok(cases)
}

fn parse_reference(text: &str) -> Result<BTreeMap<String, Reference>, AnyError> {
    let mut table = BTreeMap::new();
    for line in text.lines().skip(1) {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 7 {
            return Err(format!("malformed reference row: {line}").into());
        }
        if fields[6] != "ok" {
            continue;
        }
        table.insert(
            fields[0].to_owned(),
            Reference {
                volume: fields[1].parse()?,
                area: fields[2].parse()?,
                solids: fields[3].parse()?,
            },
        );
    }
    Ok(table)
}

/// A refusal carries the short reason reported for the case.
type Evaluated<T> = Result<T, String>;

fn refusal_label(outcome: &BooleanOutcome) -> String {
    let text = format!("{outcome:?}");
    let text = text.strip_prefix("Refused(").unwrap_or(&text);
    let end = text
        .find(|c: char| !(c.is_alphanumeric() || c == '_'))
        .unwrap_or(text.len());
    let mut label = text[..end].to_owned();
    if let Some(inner) = text.strip_prefix("General(") {
        let end = inner
            .find(|c: char| !(c.is_alphanumeric() || c == '_'))
            .unwrap_or(inner.len());
        label.push(':');
        label.push_str(&inner[..end]);
    }
    if let Some(position) = text.find("reason: ") {
        let reason = &text[position + 8..];
        let end = reason
            .find(|c: char| !(c.is_alphanumeric() || c == '_'))
            .unwrap_or(reason.len());
        label.push(':');
        label.push_str(&reason[..end]);
    }
    label
}

/// Apply one Boolean to a pair of bodies; an empty list is the empty set.
fn boolean(
    session: &mut Session,
    part: &PartId,
    strategy: BooleanStrategy,
    operation: BooleanOperation,
    left: BodyId,
    right: BodyId,
) -> Result<Evaluated<Vec<BodyId>>, AnyError> {
    let outcome = session
        .edit_part(part.clone())?
        .boolean_bodies(BooleanBodiesRequest::new(operation, left, right).with_strategy(strategy))?
        .into_result();
    let outcome = match outcome {
        Ok(outcome) => outcome,
        Err(error) => return Ok(Err(format!("OperationError:{error}"))),
    };
    Ok(match outcome {
        BooleanOutcome::Success(BooleanResult::Created(created)) => Ok(created.bodies().to_vec()),
        BooleanOutcome::Success(_) => Ok(Vec::new()),
        refused => Err(refusal_label(&refused)),
    })
}

/// Apply one Boolean to two sets of pairwise disjoint bodies.
fn boolean_sets(
    session: &mut Session,
    part: &PartId,
    strategy: BooleanStrategy,
    operation: BooleanOperation,
    left: Vec<BodyId>,
    right: Vec<BodyId>,
) -> Result<Evaluated<Vec<BodyId>>, AnyError> {
    match operation {
        BooleanOperation::Unite => {
            let mut settled = left;
            for tool in right {
                // Absorb every settled body the tool touches; the rest stay.
                let mut grown = tool;
                let mut untouched = Vec::new();
                for body in settled {
                    match boolean(
                        session,
                        part,
                        strategy,
                        operation,
                        body.clone(),
                        grown.clone(),
                    )? {
                        Ok(result) if result.len() == 1 => grown = result[0].clone(),
                        Ok(_) => untouched.push(body),
                        Err(reason) => return Ok(Err(reason)),
                    }
                }
                untouched.push(grown);
                settled = untouched;
            }
            Ok(Ok(settled))
        }
        BooleanOperation::Subtract => {
            let mut remaining = left;
            for tool in right {
                let mut next = Vec::new();
                for body in remaining {
                    match boolean(session, part, strategy, operation, body, tool.clone())? {
                        Ok(result) => next.extend(result),
                        Err(reason) => return Ok(Err(reason)),
                    }
                }
                remaining = next;
            }
            Ok(Ok(remaining))
        }
        _ => {
            let mut pieces = Vec::new();
            for body in &left {
                for tool in &right {
                    match boolean(
                        session,
                        part,
                        strategy,
                        operation,
                        body.clone(),
                        tool.clone(),
                    )? {
                        Ok(result) => pieces.extend(result),
                        Err(reason) => return Ok(Err(reason)),
                    }
                }
            }
            Ok(Ok(pieces))
        }
    }
}

fn evaluate(
    session: &mut Session,
    case: &Case,
    strategy: BooleanStrategy,
) -> Result<Evaluated<Measured>, AnyError> {
    let part = session.create_part();
    let mut stack: Vec<Vec<BodyId>> = Vec::new();
    for step in &case.steps {
        match step {
            Step::Block(frame, extents) => {
                let body = session
                    .edit_part(part.clone())?
                    .create_block(BlockRequest::new(*frame, *extents))?
                    .into_result()?
                    .body();
                stack.push(vec![body]);
            }
            Step::Cylinder(frame, radius, height) => {
                let body = session
                    .edit_part(part.clone())?
                    .create_cylinder(CylinderRequest::new(*frame, *radius, *height))?
                    .into_result()?
                    .body();
                stack.push(vec![body]);
            }
            Step::Cone(frame, base, top, height) => {
                let body = session
                    .edit_part(part.clone())?
                    .create_cone(ConeRequest::new(*frame, *base, *top, *height))?
                    .into_result()?
                    .body();
                stack.push(vec![body]);
            }
            Step::Sphere(frame, radius) => {
                let body = session
                    .edit_part(part.clone())?
                    .create_sphere(SphereRequest::new(*frame, *radius))?
                    .into_result()?
                    .body();
                stack.push(vec![body]);
            }
            Step::Torus(frame, major, minor) => {
                let body = session
                    .edit_part(part.clone())?
                    .create_torus(TorusRequest::new(*frame, *major, *minor))?
                    .into_result()?
                    .body();
                stack.push(vec![body]);
            }
            Step::Operation(operation) => {
                let right = stack.pop().ok_or("stack underflow")?;
                let left = stack.pop().ok_or("stack underflow")?;
                match boolean_sets(session, &part, strategy, *operation, left, right)? {
                    Ok(result) => stack.push(result),
                    Err(reason) => return Ok(Err(reason)),
                }
            }
        }
    }
    let bodies = stack.pop().ok_or("empty program")?;
    let part = session.part(part)?;
    let mut measured = Measured {
        volume: 0.0,
        area: Some(0.0),
        solids: bodies.len(),
        tier: Tier::Certified,
    };
    for body in bodies {
        let properties = part
            .body_properties(BodyPropertiesRequest::new(body.clone()))?
            .into_result()
            .ok()
            .and_then(|outcome| outcome.properties().cloned());
        if let Some(properties) = properties {
            measured.volume += properties.volume().value();
            measured.area = measured
                .area
                .map(|area| area + properties.surface_area().value());
            continue;
        }
        // Without a Full-valid proof, evaluate the boundary integrals.
        let closed_form = part
            .measure_body(MeasureBodyRequest::new(body.clone()))?
            .into_result()
            .ok()
            .and_then(|outcome| outcome.measure().cloned());
        if let Some(closed_form) = closed_form {
            measured.volume += closed_form.volume();
            measured.area = measured.area.map(|area| area + closed_form.surface_area());
            measured.tier = measured.tier.max(Tier::ClosedForm);
            continue;
        }
        // Otherwise fall back to the faceted volume.
        let options = TessOptions {
            chord_tol: 2.0e-4,
            max_edge_len: None,
        };
        let mesh = part
            .tessellate_body(TessellateBodyRequest::new(body, options))?
            .into_result();
        match mesh {
            Ok(mesh) => {
                measured.volume += mesh.enclosed_volume();
                measured.area = None;
                measured.tier = Tier::Faceted;
            }
            Err(error) => return Ok(Err(format!("Unmeasurable:{error}"))),
        }
    }
    Ok(Ok(measured))
}

fn close(actual: f64, expected: f64, relative: f64) -> bool {
    (actual - expected).abs() <= relative * expected.abs() + 1.0e-9
}

fn main() -> Result<(), AnyError> {
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    let verbose = arguments.iter().any(|argument| argument == "--verbose");
    let paths: Vec<&String> = arguments
        .iter()
        .filter(|argument| !argument.starts_with("--"))
        .collect();
    let usage = "usage: csg_differential CASES REFERENCE \
                 [--strategy=certified|general|fallback] [--tolerance=RELATIVE] [--verbose]";
    let [cases_path, reference_path] = paths.as_slice() else {
        return Err(usage.into());
    };
    let mut strategy = BooleanStrategy::Certified;
    let mut tolerance = 1.0e-7_f64;
    for argument in &arguments {
        if let Some(value) = argument.strip_prefix("--tolerance=") {
            tolerance = value.parse().map_err(|_| usage)?;
            if !(tolerance > 0.0 && tolerance < 1.0) {
                return Err(usage.into());
            }
        }
        match argument.strip_prefix("--strategy=") {
            Some("certified") => strategy = BooleanStrategy::Certified,
            Some("general") => strategy = BooleanStrategy::General,
            Some("fallback") => strategy = BooleanStrategy::CertifiedThenGeneral,
            Some(_) => return Err(usage.into()),
            None => {}
        }
    }
    let cases = parse_cases(&std::fs::read_to_string(cases_path)?)?;
    let reference = parse_reference(&std::fs::read_to_string(reference_path)?)?;

    let (mut agree, mut closed_form, mut approximate, mut wrong) =
        (0_usize, 0_usize, 0_usize, 0_usize);
    let mut refusals: BTreeMap<String, usize> = BTreeMap::new();
    let mut refused = 0_usize;
    let mut worst = 0.0_f64;
    for case in &cases {
        let Some(expected) = reference.get(&case.name) else {
            continue;
        };
        let mut session = Kernel::new().create_session();
        match evaluate(&mut session, case, strategy)? {
            Err(reason) => {
                refused += 1;
                *refusals.entry(reason.clone()).or_default() += 1;
                if verbose {
                    println!("refused\t{}\t{reason}", case.name);
                }
            }
            Ok(measured) => {
                // A faceted fallback is only an estimate of the true volume.
                let relative = match measured.tier {
                    Tier::Faceted => 2.0e-3,
                    _ => tolerance,
                };
                let matches = measured.solids == expected.solids
                    && close(measured.volume, expected.volume, relative)
                    && measured
                        .area
                        .is_none_or(|area| close(area, expected.area, relative));
                if matches && measured.tier != Tier::Faceted {
                    match measured.tier {
                        Tier::Certified => agree += 1,
                        _ => closed_form += 1,
                    }
                    if expected.volume > 0.0 {
                        worst =
                            worst.max((measured.volume - expected.volume).abs() / expected.volume);
                    }
                } else if matches {
                    approximate += 1;
                } else {
                    wrong += 1;
                    println!(
                        "WRONG\t{}\tvolume {} vs {}\tarea {:?} vs {}\tsolids {} vs {}",
                        case.name,
                        measured.volume,
                        expected.volume,
                        measured.area,
                        expected.area,
                        measured.solids,
                        expected.solids
                    );
                }
                if verbose && matches {
                    println!("agree\t{}", case.name);
                }
            }
        }
    }
    println!(
        "cases {}  agree {agree}  agree-closed-form {closed_form}  agree-faceted {approximate}  \
         refused {refused}  WRONG {wrong}  max relative volume error {worst:.3e}",
        cases.len()
    );
    for (reason, count) in &refusals {
        println!("  refused {count:4}  {reason}");
    }
    if wrong > 0 {
        return Err(format!("{wrong} case(s) disagree with the reference").into());
    }
    Ok(())
}
