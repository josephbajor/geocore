//! Writing the final bodies of a document to files.

use kernel::MeshOptions;
use kfeature::Document;

/// A file format of the `export` command.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    /// STEP: one file with every final body as an exact solid.
    Step,
    /// Binary STL: one triangle mesh per file and body, in metres.
    Stl,
    /// Wavefront OBJ: one triangle mesh per file and body, in metres.
    Obj,
}

impl Format {
    /// The format named on the command line, which is also the usual file
    /// extension.
    pub fn from_name(name: &str) -> Option<Format> {
        match name {
            "step" => Some(Format::Step),
            "stl" => Some(Format::Stl),
            "obj" => Some(Format::Obj),
            _ => None,
        }
    }

    /// File extension.
    pub const fn extension(self) -> &'static str {
        match self {
            Format::Step => "step",
            Format::Stl => "stl",
            Format::Obj => "obj",
        }
    }
}

/// Regenerate `document` and write its final bodies: one file for STEP, one
/// per body otherwise. Triangles stay within `chord` metres of their faces.
///
/// # Errors
///
/// A message when a feature fails, nothing is left to write, or the kernel
/// refuses a body.
pub fn export_files(
    document: &Document,
    format: Format,
    chord: f64,
) -> Result<Vec<Vec<u8>>, String> {
    let model = document.regenerate();
    if !model.is_clean() {
        return Err("the document has failed features; see `regen`".to_owned());
    }
    if model.final_bodies().is_empty() {
        return Err("the document has no final bodies".to_owned());
    }
    if format == Format::Step {
        let text = model
            .export_final_step()
            .map_err(|error| format!("STEP export was refused: {error}"))?;
        return Ok(vec![text.into_bytes()]);
    }
    let mut files = Vec::new();
    for &body in model.final_bodies() {
        let mesh = model
            .mesh(body, MeshOptions::new(chord))
            .map_err(|error| format!("mesh export was refused: {error}"))?;
        files.push(match format {
            Format::Obj => mesh.to_obj().into_bytes(),
            _ => mesh.to_stl(),
        });
    }
    Ok(files)
}
