//! Operation chains as feature histories.
//!
//! ```text
//! chain_features RECIPES [by-position]
//! ```
//!
//! reads recipes in the language of `chain_runner` of `kernel-lifecycle`
//! and prints a tab-separated row for every check: recipe, step, check,
//! class, detail. A class that starts with `WRONG` is a defect; `alone`
//! means that the changed recipe cannot be stated at the facade, since what
//! it selects by place has moved.

#[allow(dead_code, reason = "shared with the runner at the facade")]
#[path = "../../../kernel-lifecycle/examples/chain_runner/engine.rs"]
mod engine;
mod features;
#[allow(dead_code, reason = "shared with the runner at the facade")]
#[path = "../../../kernel-lifecycle/examples/chain_runner/recipe.rs"]
mod recipe;

use kfeature::PieceNames;
use recipe::{Expectation, Line, parse_line};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args()
        .nth(1)
        .ok_or("chain_features RECIPES [by-position]")?;
    let names = match std::env::args().nth(2) {
        Some(rule) => PieceNames::from_name(&rule).ok_or("no such rule of names")?,
        None => PieceNames::default(),
    };
    let text = std::fs::read_to_string(path)?;
    let (mut name, mut steps) = (String::new(), Vec::new());
    for raw in text.lines() {
        match parse_line(raw)? {
            Some(Line::Recipe(next)) => {
                name = next;
                steps.clear();
            }
            Some(Line::Step(op, Expectation::Any)) => steps.push(*op),
            Some(Line::End) => {
                for row in features::run(&steps, names) {
                    let features::Row {
                        step,
                        check,
                        class,
                        detail,
                    } = row;
                    println!("{name}\t{step}\t{check}\t{class}\t{detail}");
                }
            }
            _ => {}
        }
    }
    Ok(())
}
