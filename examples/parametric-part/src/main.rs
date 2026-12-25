//! Regenerate a parametric part and write it to STEP.
//!
//! ```text
//! parametric-part list
//! parametric-part show PART
//! parametric-part regen PART|FILE [--set NAME=EXPR]... [--step OUT.step]
//! ```
//!
//! `PART` is a name from the built-in catalogue; `FILE` is a document in
//! the `kfeature` text format (as printed by `show`).

use std::process::ExitCode;

use kfeature::Document;
use kfeature::serialize::{parse_document, write_document};
use parametric_part::{catalogue, parameter_values, regenerate};

fn load(source: &str) -> Result<Document, String> {
    if let Some(part) = catalogue().into_iter().find(|part| part.name == source) {
        return Ok((part.document)());
    }
    let text = std::fs::read_to_string(source)
        .map_err(|error| format!("{source}: not a catalogue part and not readable: {error}"))?;
    parse_document(&text).map_err(|error| format!("{source}:{error}"))
}

fn run(arguments: &[String]) -> Result<bool, String> {
    let usage = "usage: parametric-part list | show PART | regen PART|FILE [--set NAME=EXPR]... [--step OUT]";
    match arguments.first().map(String::as_str) {
        Some("list") => {
            for part in catalogue() {
                println!("{:<10} {}", part.name, part.summary);
            }
            Ok(true)
        }
        Some("show") => {
            let source = arguments.get(1).ok_or(usage)?;
            print!("{}", write_document(&load(source)?));
            Ok(true)
        }
        Some("regen") => {
            let source = arguments.get(1).ok_or(usage)?;
            let mut document = load(source)?;
            let mut step = None;
            let mut rest = arguments[2..].iter();
            while let Some(flag) = rest.next() {
                let value = rest.next().ok_or(usage)?;
                match flag.as_str() {
                    "--set" => {
                        let (name, expression) = value
                            .split_once('=')
                            .ok_or_else(|| format!("--set {value}: expected NAME=EXPR"))?;
                        document
                            .set_parameter(name.trim(), expression.trim())
                            .map_err(|error| format!("--set {value}: {error}"))?;
                    }
                    "--step" => step = Some(value.clone()),
                    _ => return Err(usage.to_owned()),
                }
            }
            println!("parameters:");
            let values = parameter_values(&document);
            for parameter in document.parameters().iter() {
                println!(
                    "  {:<14} = {:<22} ({})",
                    parameter.name(),
                    parameter.expr().source(),
                    values(parameter.name())
                );
            }
            let report = regenerate(&document, step.is_some());
            println!("features:\n{}", report.text.trim_end());
            if let (Some(path), Some(text)) = (&step, &report.step) {
                std::fs::write(path, text).map_err(|error| format!("{path}: {error}"))?;
                println!("wrote {path}");
            }
            Ok(report.clean)
        }
        _ => Err(usage.to_owned()),
    }
}

fn main() -> ExitCode {
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    match run(&arguments) {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::from(2),
        Err(message) => {
            eprintln!("{message}");
            ExitCode::from(1)
        }
    }
}
