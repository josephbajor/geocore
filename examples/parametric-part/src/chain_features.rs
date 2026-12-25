//! Chains of operations built as features and regenerated after changes of
//! size, compared with the facade (`examples/chain_features`).
//!
//! The oracle is the facade's body for the same, or the same changed, chain,
//! with every face and edge chosen anew by where it is: its volume, area and
//! centroid. A kept model must equal a fresh one, and the document read from
//! its text must save and regenerate alike. Pinned are the numbers of checks
//! that agree; where the facade cannot say (what
//! the chain chose by place has moved away) nothing is claimed.
//!
//! Wall time: budget 10 s in debug.

use std::collections::BTreeMap;
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

#[allow(dead_code, reason = "shared with the runner at the facade")]
#[path = "../../kernel-lifecycle/examples/chain_runner/engine.rs"]
mod engine;
#[path = "../examples/chain_features/features.rs"]
mod features;
#[allow(dead_code, reason = "shared with the runner at the facade")]
#[path = "../../kernel-lifecycle/examples/chain_runner/recipe.rs"]
mod recipe;

use kfeature::PieceNames;
use recipe::{Line, Operation, parse_line};

const CHAINS: &str = include_str!("fixtures/chains.txt");

fn chains() -> Vec<(String, Vec<Operation>)> {
    let mut chains: Vec<(String, Vec<Operation>)> = Vec::new();
    for raw in CHAINS.lines() {
        match parse_line(raw).expect("the fixture parses") {
            Some(Line::Recipe(name)) => chains.push((name, Vec::new())),
            Some(Line::Step(step, _)) => {
                let (_, steps) = chains.last_mut().expect("a recipe comes first");
                steps.push(*step);
            }
            _ => {}
        }
    }
    chains
}

#[test]
fn chains_as_features_agree_with_the_facade() {
    let chains = chains();
    assert_eq!(chains.len(), 21);
    let next = AtomicUsize::new(0);
    let rows = Mutex::new(Vec::new());
    let threads = std::thread::available_parallelism().map_or(4, usize::from);
    std::thread::scope(|scope| {
        for _ in 0..threads {
            scope.spawn(|| {
                while let Some((name, steps)) = chains.get(next.fetch_add(1, Ordering::Relaxed)) {
                    let found = features::run(steps, PieceNames::BySource);
                    let mut rows = rows.lock().expect("no panic");
                    rows.extend(found.into_iter().map(|row| (name, row)));
                }
            });
        }
    });
    let mut classes: BTreeMap<(&str, bool), usize> = BTreeMap::new();
    for (name, row) in rows.into_inner().expect("no panic") {
        let features::Row {
            step,
            check,
            class,
            detail,
        } = row;
        let build = check == "build";
        // Refused here alone, or a name lost on the way, is a defect too.
        let fine = if build {
            class == "agree"
        } else {
            matches!(class, "agree" | "both refused" | "alone" | "alone refused")
        };
        assert!(fine, "{name} {step} {check}: {class} {detail}");
        *classes.entry((class, build)).or_default() += 1;
    }
    let count = |class, build| classes.get(&(class, build)).copied().unwrap_or(0);
    assert_eq!(count("agree", true), 89, "{classes:?}");
    // More when the kernel learns to build what is refused today.
    assert!(count("agree", false) >= 112, "{classes:?}");
}
