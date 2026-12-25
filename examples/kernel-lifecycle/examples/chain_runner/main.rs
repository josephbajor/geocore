//! Facade-only runner for operation chains.
//!
//! Executes recipes (language in `recipe.rs`) step by step through the
//! public facade and prints one tab-separated row per step:
//!
//! ```text
//! recipe step kind verdict label selected bodies volume area cx cy cz
//!        faces edges vertices fast mesh step embedding at_once detail
//! ```
//!
//! `verdict` is `committed`, `refused`, `unselected` (the recipe's own
//! selection failed) or `panic`; after anything but `committed` the chain
//! continues from the last good state. `fast` is the Fast check of the
//! result, `mesh` compares `Part::mesh_body` with the closed-form measures,
//! `step` compares the kernel's own re-read of its STEP export, `embedding`
//! is the certified self-intersection check, and `at_once` compares a
//! pattern with the same tools in one operation. Output is deterministic.
//!
//! ```text
//! chain_runner RECIPES|- [--no-cross-checks] [--step-dir=DIR] [--mesh-dir=DIR]
//! ```
//!
//! With `-` the recipes are read from standard input and every row is
//! flushed, so that `scripts/oracle/occt/chain_campaign.py` can drive the
//! runner line by line. `--step-dir` and `--mesh-dir` write each committed
//! step as `RECIPE.STEP.step` and `RECIPE.STEP.obj`.

use std::io::{BufRead, Write};

mod engine;
mod recipe;

use engine::{CrossChecks, Engine, Measures, Verdict};
use recipe::{Expectation, Line, kind_of, parse_line};

type AnyError = Box<dyn std::error::Error>;

const USAGE: &str =
    "usage: chain_runner RECIPES|- [--no-cross-checks] [--step-dir=DIR] [--mesh-dir=DIR]";

#[derive(Default)]
struct Options {
    source: String,
    cross_checks: bool,
    step_dir: Option<String>,
    mesh_dir: Option<String>,
}

fn options() -> Result<Options, AnyError> {
    let mut options = Options {
        cross_checks: true,
        ..Options::default()
    };
    for argument in std::env::args().skip(1) {
        if argument == "--no-cross-checks" {
            options.cross_checks = false;
        } else if let Some(directory) = argument.strip_prefix("--step-dir=") {
            options.step_dir = Some(directory.to_owned());
        } else if let Some(directory) = argument.strip_prefix("--mesh-dir=") {
            options.mesh_dir = Some(directory.to_owned());
        } else if argument.starts_with("--") || !options.source.is_empty() {
            return Err(USAGE.into());
        } else {
            options.source = argument;
        }
    }
    if options.source.is_empty() {
        return Err(USAGE.into());
    }
    Ok(options)
}

/// One output row.
fn row(
    head: &str,
    verdict: &Verdict,
    selected: usize,
    measures: &Measures,
    checks: &CrossChecks,
    at_once: &str,
) -> String {
    let (verdict, label, detail) = match verdict {
        Verdict::Committed => ("committed", "-", "-"),
        Verdict::Refused(label, detail) => ("refused", label.as_str(), detail.as_str()),
        Verdict::Unselected(why) => ("unselected", *why, "-"),
        Verdict::Panicked(message) => ("panic", "-", message.as_str()),
    };
    let [bodies, faces, edges, vertices] = measures.counts;
    let [cx, cy, cz] = measures.centroid;
    let text = |value: &str| if value.is_empty() { "-" } else { value }.to_owned();
    format!(
        "{head}\t{verdict}\t{label}\t{selected}\t{bodies}\t{:?}\t{:?}\t{cx:?}\t{cy:?}\t{cz:?}\
         \t{faces}\t{edges}\t{vertices}\t{}\t{}\t{}\t{}\t{}\t{}",
        measures.volume,
        measures.area,
        text(&measures.fast),
        text(&checks.mesh),
        text(&checks.step),
        text(&checks.embedding),
        text(at_once),
        text(detail),
    )
}

fn main() -> Result<(), AnyError> {
    let options = options()?;
    // Panics are findings, reported in the row; keep standard error quiet
    // except for their location.
    std::panic::set_hook(Box::new(|info| {
        let at = info.location().map(ToString::to_string);
        eprintln!("panic at {}", at.unwrap_or_default());
    }));
    let input: Box<dyn BufRead> = if options.source == "-" {
        Box::new(std::io::stdin().lock())
    } else {
        Box::new(std::io::BufReader::new(std::fs::File::open(
            &options.source,
        )?))
    };
    let mut output = std::io::stdout().lock();
    let mut engine = Engine::new();
    let mut name = String::new();
    let mut index = 0_usize;
    for line in input.lines() {
        let line = line?;
        let parsed = parse_line(&line).map_err(|error| format!("{name}: {error}: {line}"))?;
        let (operation, expectation) = match parsed {
            None | Some(Line::End) => continue,
            Some(Line::Recipe(next)) => {
                engine = Engine::new();
                name = next;
                index = 0;
                continue;
            }
            Some(Line::Undo) => {
                engine.undo();
                continue;
            }
            Some(Line::Step(operation, expectation)) => (operation, expectation),
        };
        let verdict = engine.step(&operation);
        let selected = engine.selected;
        let (mut measures, mut checks) = (Measures::default(), CrossChecks::default());
        if verdict == Verdict::Committed {
            measures = engine.measure();
            if options.cross_checks {
                checks = engine.cross_check(&measures);
            }
            if let (Some(directory), Some(text)) = (&options.step_dir, &checks.text) {
                std::fs::write(format!("{directory}/{name}.{index}.step"), text)?;
            }
            if let Some(directory) = &options.mesh_dir {
                std::fs::write(
                    format!("{directory}/{name}.{index}.obj"),
                    engine.mesh_obj()?,
                )?;
            }
        }
        let head = format!("{name}\t{index}\t{}", kind_of(&line));
        writeln!(
            output,
            "{}",
            row(
                &head,
                &verdict,
                selected,
                &measures,
                &checks,
                &engine.at_once
            )
        )?;
        output.flush()?;
        if expectation == Expectation::Refusal && verdict == Verdict::Committed {
            engine.undo();
        }
        index += 1;
    }
    Ok(())
}
