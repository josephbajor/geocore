//! Ratchet over operation chains, against pinned OpenCascade values.
//!
//! `tests/fixtures/chain/recipes.txt` holds generated recipes (language in
//! `examples/chain_runner/recipe.rs`) and `reference.tsv` what OpenCascade
//! measured at each step. Every step is run through the facade, and the
//! exact number of agreements and of refusals by type is asserted: a fix
//! raises `agree` and lowers a refusal count. No body may be wrong here;
//! right ones whose STEP file the kernel does not read back are counted.
//! A step marked `pending` is valid but refused today; when the kernel
//! builds it the test fails and names it.
//! `wrong.txt` pins the shortest recipes that are wrong today, each with the
//! module it implicates; one that no longer fails must move to
//! `recipes.txt`. Regenerate as the fixture README says.
//!
//! Wall time: budget 60 s in debug; measured 15 s on 16 threads (86 s of
//! processor time) with the machine's 16 processors loaded 2.5 times over.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Mutex;

#[path = "../../examples/chain_runner/engine.rs"]
mod engine;
#[path = "../../examples/chain_runner/recipe.rs"]
mod recipe;

use engine::{Engine, Measures, Verdict, close};
use recipe::{Expectation, Line, Operation, kind_of, parse_line};

const RECIPES: &str = include_str!("../fixtures/chain/recipes.txt");
const REFERENCE: &str = include_str!("../fixtures/chain/reference.tsv");
const WRONG: &str = include_str!("../fixtures/chain/wrong.txt");
const WRONG_REFERENCE: &str = include_str!("../fixtures/chain/wrong.tsv");

/// Relative agreement on volume and area, and the distance below which the
/// engine takes two features for one (see `chain_campaign.py`).
const TOLERANCE: f64 = 1.0e-7;
const CONTACT: f64 = 1.0e-8;

/// Mesh, STEP and embedding checks run on bodies up to this many faces: their
/// cost grows with the square, and the campaign checks every body.
const CROSS_CHECKED_FACES: usize = 40;

/// Class of a right body whose STEP file the kernel refuses to read.
const UNREADABLE: &str = "agree, own STEP file unreadable";

/// OpenCascade's result of one step.
struct Reference {
    /// Whether the chain continued from this step when it was pinned.
    keep: bool,
    /// Lumps, volume, area and centroid; absent without a reference.
    values: Option<(usize, f64, f64, [f64; 3])>,
}

struct Recipe {
    name: String,
    /// Text after `recipe NAME`, for `wrong.txt` the implicated module.
    note: &'static str,
    steps: Vec<(&'static str, Operation, Expectation)>,
}

fn parse(text: &'static str) -> Vec<Recipe> {
    let mut recipes: Vec<Recipe> = Vec::new();
    for raw in text.lines() {
        match parse_line(raw).unwrap_or_else(|error| panic!("{error}: {raw}")) {
            Some(Line::Recipe(name)) => {
                let note = raw.split_once('#').map_or("", |(_, note)| note.trim());
                let steps = Vec::new();
                recipes.push(Recipe { name, note, steps });
            }
            Some(Line::Step(operation, expectation)) => {
                let recipe = recipes.last_mut().unwrap();
                recipe.steps.push((kind_of(raw), *operation, expectation));
            }
            _ => {}
        }
    }
    recipes
}

fn references(text: &str) -> BTreeMap<(&str, usize), Reference> {
    let mut table = BTreeMap::new();
    for line in text.lines().skip(1) {
        let fields: Vec<&str> = line.split('\t').collect();
        let number = |i: usize| fields[i].parse::<f64>().unwrap();
        let values = (fields[3] == "ok").then(|| {
            let centroid = [number(7), number(8), number(9)];
            (fields[4].parse().unwrap(), number(5), number(6), centroid)
        });
        let keep = fields[2] == "1";
        let key = (fields[0], fields[1].parse().unwrap());
        table.insert(key, Reference { keep, values });
    }
    table
}

/// How a committed step is wrong, or `None`.
fn fault(engine: &mut Engine, reference: &Reference, cross_check: bool) -> Option<String> {
    let own: Measures = engine.measure();
    if own.fast != "ok" {
        return Some(format!("fast:{}", own.fast));
    }
    let mut unreadable = None;
    if cross_check && own.counts[1] <= CROSS_CHECKED_FACES {
        let checks = engine.cross_check(&own);
        for verdict in [&checks.mesh, &checks.step] {
            if let Some(what) = verdict.strip_prefix("WRONG:") {
                return Some(what.to_owned());
            }
        }
        if checks.step.starts_with("refused:import") {
            unreadable = Some(checks.step);
        }
        if checks.embedding.starts_with("violated") {
            return Some(checks.embedding);
        }
    }
    if engine.at_once.starts_with("WRONG") {
        return Some(format!("all tools at once: {}", engine.at_once));
    }
    let Some((lumps, volume, area, centroid)) = reference.values else {
        return unreadable;
    };
    let size = area.sqrt();
    let near = |actual: f64, expected: f64, contact: f64| {
        close(actual, expected, TOLERANCE) || (actual - expected).abs() <= CONTACT * contact
    };
    let placed = own.centroid.iter().zip(centroid);
    let reach = 10.0 * TOLERANCE * size + 10.0 * CONTACT;
    let same = own.counts[0] == lumps
        && near(own.volume, volume, area)
        && near(own.area, area, 10.0 * size)
        && placed.into_iter().all(|(a, b)| (a - b).abs() <= reach);
    if same {
        // The body is right; only its own STEP file is not taken back.
        return unreadable;
    }
    Some(format!(
        "measure:lumps {} vs {lumps} volume {:?} vs {volume:?} area {:?} vs {area:?}",
        own.counts[0], own.volume, own.area
    ))
}

/// Run a recipe; one `(class, detail)` per step reached.
fn run(
    recipe: &Recipe,
    table: &BTreeMap<(&str, usize), Reference>,
    cross_check: bool,
) -> Vec<(String, String)> {
    let mut engine = Engine::new();
    let mut classes = Vec::new();
    for (index, (kind, operation, expectation)) in recipe.steps.iter().enumerate() {
        let reference = &table[&(recipe.name.as_str(), index)];
        let at = format!("{} step {index} ({kind})", recipe.name);
        let verdict = engine.step(operation);
        let refuse = *expectation == Expectation::Refusal;
        let pending = *expectation == Expectation::Pending;
        let class = match &verdict {
            Verdict::Committed if refuse => "WRONG accepted".to_owned(),
            Verdict::Committed => match fault(&mut engine, reference, cross_check) {
                Some(how) => format!("WRONG {how}"),
                None if pending => "LEARNED".to_owned(),
                None if reference.values.is_some() => "agree".to_owned(),
                None => "no reference".to_owned(),
            },
            Verdict::Refused(..) if refuse => "refused as expected".to_owned(),
            Verdict::Refused(label, _) if pending => format!("pending {kind} {label}"),
            Verdict::Refused(label, _) if reference.values.is_some() => format!("{kind} {label}"),
            Verdict::Refused(..) => "refused by both".to_owned(),
            Verdict::Unselected(_) => "unselected".to_owned(),
            Verdict::Panicked(message) => format!("WRONG panic:{message}"),
        };
        classes.push((class, at));
        let committed = verdict == Verdict::Committed;
        if committed && !reference.keep {
            engine.undo();
        }
        if !committed && reference.keep {
            // The rest of the chain has lost its footing.
            classes.push(("LOST".to_owned(), format!("{}: {verdict:?}", recipe.name)));
            break;
        }
    }
    classes
}

/// Threads of the ratchet: what the machine offers, within bounds.
fn threads() -> usize {
    std::thread::available_parallelism().map_or(4, |n| n.get().clamp(2, 16))
}

/// Run every recipe, in parallel; classes in recipe order.
fn run_all(
    recipes: &[Recipe],
    table: &BTreeMap<(&str, usize), Reference>,
    cross_check: impl Fn(usize) -> bool + Sync,
) -> Vec<Vec<(String, String)>> {
    let next = Mutex::new(0..recipes.len());
    let results = Mutex::new(BTreeMap::new());
    std::thread::scope(|scope| {
        for _ in 0..threads() {
            scope.spawn(|| {
                loop {
                    let Some(index) = next.lock().unwrap().next() else {
                        return;
                    };
                    let classes = run(&recipes[index], table, cross_check(index));
                    results.lock().unwrap().insert(index, classes);
                }
            });
        }
    });
    results.into_inner().unwrap().into_values().collect()
}

#[test]
fn occt_chain_differential_ratchet() {
    let recipes = parse(RECIPES);
    let table = references(REFERENCE);
    // Mesh and STEP round trips are the slow part: one recipe in eight,
    // and every recipe pinned with a file the kernel does not read back.
    let unreadable: BTreeSet<&str> = REFERENCE
        .lines()
        .filter(|line| line.ends_with("\tWRONG unreadable"))
        .filter_map(|line| line.split('\t').next())
        .collect();
    let results = run_all(&recipes, &table, |index| {
        index % 8 == 0 || unreadable.contains(recipes[index].name.as_str())
    });
    let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
    let (mut bad, mut learned) = (Vec::new(), Vec::new());
    for (class, at) in results.iter().flatten() {
        if class.starts_with("WRONG refused:import") {
            // Right body, known defect of the importer: see `wrong.txt`.
            *counts.entry(UNREADABLE).or_default() += 1;
        } else if class.starts_with("WRONG") || class == "LOST" {
            bad.push(format!("{at}: {class}"));
        } else if class == "LEARNED" {
            learned.push(at.as_str());
        } else {
            *counts.entry(class).or_default() += 1;
        }
    }
    assert!(bad.is_empty(), "wrong or lost steps:\n{}", bad.join("\n"));
    assert!(
        learned.is_empty(),
        "the kernel now builds these pending steps, and rightly; \
         drop their `pending` prefix and pin again:\n{}",
        learned.join("\n")
    );
    let counts: Vec<String> = counts.iter().map(|(k, n)| format!("{n} {k}")).collect();
    let expected: Vec<&str> = EXPECTED.trim().lines().map(str::trim).collect();
    assert_eq!(counts, expected, "\n{}\n", counts.join("\n"));
}

#[test]
fn known_wrong_chains_are_still_wrong() {
    let recipes = parse(WRONG);
    let table = references(WRONG_REFERENCE);
    let results = run_all(&recipes, &table, |_| true);
    let mut changed = Vec::new();
    for (recipe, classes) in recipes.iter().zip(&results) {
        let last = classes.last().map_or("", |(class, _)| class.as_str());
        if classes.len() != recipe.steps.len() || !last.starts_with("WRONG") {
            changed.push(format!("{} ({}): {last}", recipe.name, recipe.note));
        }
    }
    assert!(
        changed.is_empty(),
        "no longer wrong; move these recipes to recipes.txt:\n{}",
        changed.join("\n")
    );
}

/// Steps by class, exact.
const EXPECTED: &str = "
1036 agree
1 base InvalidRegion:RegionFault:SectionCollapses
8 chamfer EngineRefused:NonRepresentableIntersection
1 chamfer2 Interference
1 chamfer2 ToolRejected
8 circular General:NonRepresentableIntersection
2 delete GapNotClosed
1 draft ApexInFace
1 fillet BodyOutsideDomain
1 fillet EdgeOutsideDomain:End
12 fillet EngineRefused:NonRepresentableIntersection
5 fillet ToolRejected
9 intersect General:NonRepresentableIntersection
1 linear General:NonManifoldResult
11 linear General:NonRepresentableIntersection
1 mirror General:AmbiguousGeometry
5 mirror General:NonRepresentableIntersection
6 move BoundaryCrosses
10 no reference
1 offset AmbiguousGeometry
1 offset EdgeCollapses
1 offset EdgeReverses
2 offset Inverted
2 pending chamfer EngineRefused:NonRepresentableIntersection
1 pending chamferangle EngineRefused:NonRepresentableIntersection
4 pending circular General:NonRepresentableIntersection
1 pending draft AmbiguousGeometry
1 pending draft TangencyLost
1 pending draft VertexUnresolved
1 pending fillet EngineRefused:AmbiguousGeometry
3 pending fillet EngineRefused:NonRepresentableIntersection
2 pending intersect General:NonRepresentableIntersection
2 pending linear General:NonRepresentableIntersection
1 pending move BoundaryCrosses
1 pending shell BoundaryCrosses
47 pending subtract General:NonRepresentableIntersection
32 pending tools General:NonRepresentableIntersection
4 pending unite General:NonRepresentableIntersection
12 refused as expected
21 refused by both
1 shell BooleanRefused
2 shell BoundaryCrosses
3 shell FacesNoLongerMeet
7 shell Inverted
2 shell SurfaceCollapses
2 shell UnequalTangentOffsets
2 subtract FullValidationRejected:LoopSelfIntersection
7 subtract General:AmbiguousGeometry
1 subtract General:LoweringRejected:InvalidBoundary
5 subtract General:NonManifoldResult
121 subtract General:NonRepresentableIntersection
11 tools General:NonRepresentableIntersection
1 unite FullValidationRejected:LoopSelfIntersection
1 unite General:AmbiguousGeometry
2 unite General:NonManifoldResult
24 unite General:NonRepresentableIntersection
64 unselected
";
