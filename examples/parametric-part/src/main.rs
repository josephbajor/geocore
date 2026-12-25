//! Regenerate a parametric part and write it to STEP, STL or OBJ.
//!
//! ```text
//! parametric-part list
//! parametric-part show PART|FILE
//! parametric-part regen PART|FILE [OVERRIDE]... [--step OUT.step]
//! parametric-part export PART|FILE --format step|stl|obj [OVERRIDE]...
//!                        [--out PATH] [--chord METRES]
//! parametric-part time PART|FILE [OVERRIDE]...
//! ```
//!
//! `PART` is a name from the built-in catalogue; `FILE` is a document in
//! the `kfeature` text format (as printed by `show`). An `OVERRIDE` is
//! `--set NAME=EXPR` or `--config NAME`, which applies a named configuration
//! of the document; they apply in order. `time` changes one parameter after
//! another, then replaces the last feature by a copy of itself, and compares
//! regenerating what that reaches with regenerating everything: how long it
//! takes, and that the models are the same (exit status 2 if not).

use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Instant;

use kfeature::serialize::{parse_document, write_document};
use kfeature::{Document, Regenerator};
use parametric_part::{
    Format, catalogue, export_files, fingerprint, nudged, parameter_values, regenerate,
};

const USAGE: &str = "usage: parametric-part list | show PART|FILE | \
    regen PART|FILE [--set NAME=EXPR | --config NAME]... [--step OUT] | \
    export PART|FILE --format step|stl|obj [--set NAME=EXPR | --config NAME]... [--out PATH] [--chord METRES] | \
    time PART|FILE [--set NAME=EXPR | --config NAME]...";

/// Chord tolerance of exported meshes, metres.
const CHORD: f64 = 1e-4;

fn load(source: &str) -> Result<Document, String> {
    if let Some(part) = catalogue().into_iter().find(|part| part.name == source) {
        return Ok((part.document)());
    }
    let text = std::fs::read_to_string(source)
        .map_err(|error| format!("{source}: not a catalogue part and not readable: {error}"))?;
    parse_document(&text).map_err(|error| format!("{source}:{error}"))
}

/// The document named by the first argument with its overrides applied, and
/// the values of the flags in `known`, by position.
fn prepare<const N: usize>(
    arguments: &[String],
    known: [&str; N],
) -> Result<(Document, [Option<String>; N]), String> {
    let source = arguments.first().ok_or(USAGE)?;
    let mut document = load(source)?;
    let mut values = [const { None }; N];
    let mut rest = arguments[1..].iter();
    while let Some(flag) = rest.next() {
        let value = rest.next().ok_or(USAGE)?;
        match flag.as_str() {
            "--set" => {
                let (name, expression) = value
                    .split_once('=')
                    .ok_or_else(|| format!("--set {value}: expected NAME=EXPR"))?;
                document
                    .set_parameter(name.trim(), expression.trim())
                    .map_err(|error| format!("--set {value}: {error}"))?;
            }
            "--config" => {
                document = document
                    .configured(value)
                    .map_err(|error| format!("--config {value}: {error}"))?;
            }
            _ => {
                let at = known.iter().position(|name| name == flag).ok_or(USAGE)?;
                values[at] = Some(value.clone());
            }
        }
    }
    Ok((document, values))
}

fn write(path: &Path, content: &[u8]) -> Result<(), String> {
    std::fs::write(path, content).map_err(|error| format!("{}: {error}", path.display()))?;
    println!("wrote {}", path.display());
    Ok(())
}

fn regen(arguments: &[String]) -> Result<bool, String> {
    let (document, [step]) = prepare(arguments, ["--step"])?;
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
        write(Path::new(path), text.as_bytes())?;
    }
    Ok(report.clean && report.step.is_some() == step.is_some())
}

fn export(arguments: &[String]) -> Result<bool, String> {
    let (document, [format, out, chord]) = prepare(arguments, ["--format", "--out", "--chord"])?;
    let format = format.ok_or(USAGE)?;
    let format = Format::from_name(&format)
        .ok_or_else(|| format!("--format {format}: expected step, stl or obj"))?;
    let chord = match chord {
        Some(text) => (text.parse::<f64>())
            .map_err(|_| format!("--chord {text}: expected a length in metres"))?,
        None => CHORD,
    };
    let path = out.map_or_else(
        || {
            // A catalogue name has no extension to replace.
            let stem = Path::new(&arguments[0]).file_stem().unwrap_or_default();
            PathBuf::from(stem).with_extension(format.extension())
        },
        PathBuf::from,
    );
    let files = export_files(&document, format, chord)?;
    for (index, file) in files.iter().enumerate() {
        if files.len() == 1 {
            write(&path, file)?;
        } else {
            // Several bodies: `name-1.stl`, `name-2.stl`, ...
            let mut name = path.file_stem().unwrap_or_default().to_owned();
            name.push(format!("-{}", index + 1));
            let extension = path.extension().unwrap_or(format.extension().as_ref());
            let mut target = path.with_file_name(name).into_os_string();
            target.push(".");
            target.push(extension);
            write(Path::new(&target), file)?;
        }
    }
    Ok(true)
}

/// Regenerate `document` in full and on top of `kept`, print both times,
/// and say whether the models agree.
fn compare(label: &str, kept: &mut Regenerator, document: &Document) -> bool {
    let start = Instant::now();
    let fresh = document.regenerate();
    let full = start.elapsed().as_secs_f64() * 1e3;
    let start = Instant::now();
    kept.regenerate(document);
    let part = start.elapsed().as_secs_f64() * 1e3;
    let same = fingerprint(kept.model()) == fingerprint(&fresh);
    println!(
        "{label:<14} {:>4} / {:<2} {part:>10.2} {full:>10.2}{}{}",
        kept.report().built.len(),
        document.features().len(),
        if fresh.is_clean() {
            ""
        } else {
            "  (a feature fails)"
        },
        if same { "" } else { "  THE MODELS DIFFER" },
    );
    same
}

fn time(arguments: &[String]) -> Result<bool, String> {
    let (document, []) = prepare(arguments, [])?;
    let mut kept = Regenerator::new();
    println!(
        "{:<14} {:>9} {:>10} {:>10}",
        "changed", "rebuilt", "part ms", "full ms"
    );
    let mut same = compare("(everything)", &mut kept, &document);
    for parameter in document.parameters().iter() {
        let mut edited = document.clone();
        edited
            .set_parameter(parameter.name(), &nudged(parameter.expr().source()))
            .map_err(|error| error.to_string())?;
        same &= compare(parameter.name(), &mut kept, &edited);
        kept.regenerate(&document);
    }
    if let Some(last) = document.features().last() {
        let mut edited = document.clone();
        edited
            .remove_feature(last.id())
            .map_err(|error| error.to_string())?;
        edited.add_feature(&last.name, last.kind.clone());
        same &= compare("(last feature)", &mut kept, &edited);
    }
    Ok(same)
}

fn run(arguments: &[String]) -> Result<bool, String> {
    let rest = arguments.get(1..).unwrap_or_default();
    match arguments.first().map(String::as_str) {
        Some("list") => {
            for part in catalogue() {
                println!("{:<10} {}", part.name, part.summary);
            }
            Ok(true)
        }
        Some("show") => {
            print!("{}", write_document(&load(rest.first().ok_or(USAGE)?)?));
            Ok(true)
        }
        Some("regen") => regen(rest),
        Some("export") => export(rest),
        Some("time") => time(rest),
        _ => Err(USAGE.to_owned()),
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
