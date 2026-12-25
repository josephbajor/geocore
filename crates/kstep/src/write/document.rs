//! A document tree as one file: products with their solids once, their
//! occurrences as transformed relationships, and colours.
//!
//! Every component is a `NEXT_ASSEMBLY_USAGE_OCCURRENCE` whose shape is a
//! `REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION` from the component's
//! representation (`rep_1`) to the assembly's (`rep_2`); the
//! `ITEM_DEFINED_TRANSFORMATION` takes the component's origin placement to
//! one listed by the assembly.

use std::collections::{BTreeMap, BTreeSet};

use kgeom::frame::Frame;

use super::{Text, WriteOptions, Writer, finite_frame, format_real, format_string, refs, wrap};
use crate::document::{Rgb, StepDocument, StepProduct, StepSolid};
use crate::error::StepWriteError;

/// The instances of a written product others refer to.
struct Written {
    definition: u64,
    rep: u64,
    origin: u64,
    /// Placements of its components, in order.
    places: Vec<u64>,
}

/// Write `document` as a complete Part 21 file.
/// [`WriteOptions::product_name`] is not used.
pub fn write_step_document(
    document: &StepDocument,
    options: &WriteOptions,
) -> Result<String, StepWriteError> {
    document.check().map_err(StepWriteError::Document)?;
    validate(document)?;
    let mut text = Text::new(options.length_unit.per_metre());
    let shared = text.shared();
    let ctx = text.context(options.length_unit);
    let mut ids = BTreeSet::new();
    let mut written = Vec::with_capacity(document.products.len());
    let mut styled = Vec::new();
    let mut styles = BTreeMap::new();
    for (k, p) in document.products.iter().enumerate() {
        let id = unique(&p.name, &mut ids);
        let (definition, shape) = text.product(&id, &p.name, &shared);
        let origin = text.placement(&Frame::world());
        let mut items = vec![origin];
        for (solid, s) in p.solids.iter().enumerate() {
            let (entity, faces);
            (text, entity, faces) = write_solid(text, s).map_err(|e| locate(e, k, solid))?;
            items.push(entity);
            let whole = s.colour.iter().map(|c| (entity, *c));
            let single = s.face_colours.iter().map(|(f, c)| (faces[*f], *c));
            for (item, colour) in whole.chain(single) {
                let style = text.style(colour, &mut styles);
                styled.push(text.add(format!("STYLED_ITEM('color',(#{style}),#{item})")));
            }
        }
        let places: Vec<u64> = p
            .components
            .iter()
            .map(|c| text.placement(&c.placement))
            .collect();
        items.extend(&places);
        let kind = if p.solids.is_empty() {
            "SHAPE_REPRESENTATION"
        } else {
            "ADVANCED_BREP_SHAPE_REPRESENTATION"
        };
        let name = format_string(&p.name);
        let rep = text.add(format!("{kind}({name},({}),#{ctx})", refs(&items)));
        text.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{shape},#{rep})"));
        written.push(Written {
            definition,
            rep,
            origin,
            places,
        });
    }
    occurrences(&mut text, &document.products, &written);
    if !styled.is_empty() {
        text.add(format!(
            "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',({}),#{ctx})",
            refs(&styled)
        ));
    }
    Ok(wrap(&text, options))
}

fn validate(document: &StepDocument) -> Result<(), StepWriteError> {
    if document.products.iter().all(|p| p.solids.is_empty()) {
        return Err(StepWriteError::NoSolids);
    }
    for (product, p) in document.products.iter().enumerate() {
        if !p.components.iter().all(|c| finite_frame(&c.placement)) {
            return Err(StepWriteError::NonFinite {
                what: "component placement",
            });
        }
        for (solid, s) in p.solids.iter().enumerate() {
            if s.brep.solids.len() != 1 {
                return Err(StepWriteError::SolidCount {
                    product,
                    solid,
                    found: s.brep.solids.len(),
                });
            }
            let fits = |c: &Rgb| c.0.iter().all(|x| (0.0..=1.0).contains(x));
            if !s.colour.iter().chain(s.face_colours.values()).all(fits) {
                return Err(StepWriteError::Colour { product, solid });
            }
        }
    }
    Ok(())
}

/// The solid's entity and those of its faces.
fn write_solid(text: Text, s: &StepSolid) -> Result<(Text, u64, Vec<u64>), StepWriteError> {
    let mut w = Writer::new(&s.brep, text)?;
    let entity = w.solid(&s.brep.solids[0], &format_string(&s.name));
    let faces: Vec<u64> = w.faces.iter().map(|f| f.unwrap_or(0)).collect();
    let known = |f: &usize| faces.get(*f).is_some_and(|id| *id != 0);
    if !s.face_colours.keys().all(known) {
        return Err(StepWriteError::Colour {
            product: 0,
            solid: 0,
        });
    }
    Ok((w.text, entity, faces))
}

fn locate(e: StepWriteError, product: usize, solid: usize) -> StepWriteError {
    match e {
        StepWriteError::Colour { .. } => StepWriteError::Colour { product, solid },
        e => e,
    }
}

/// `PRODUCT.id` is unique in a file; names need not be.
fn unique(name: &str, taken: &mut BTreeSet<String>) -> String {
    let mut id = name.to_owned();
    let mut n = 1usize;
    while !taken.insert(id.clone()) {
        n += 1;
        id = format!("{name} ({n})");
    }
    id
}

fn occurrences(text: &mut Text, products: &[StepProduct], written: &[Written]) {
    let mut count = 0usize;
    for (p, own) in products.iter().zip(written) {
        for (c, place) in p.components.iter().zip(&own.places) {
            let child = &written[c.product];
            count += 1;
            let motion = text.add(format!(
                "ITEM_DEFINED_TRANSFORMATION('','',#{},#{place})",
                child.origin
            ));
            let relation = text.add(format!(
                "( REPRESENTATION_RELATIONSHIP('','',#{},#{}) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{motion}) SHAPE_REPRESENTATION_RELATIONSHIP() )",
                child.rep, own.rep
            ));
            let occurrence = text.add(format!(
                "NEXT_ASSEMBLY_USAGE_OCCURRENCE('{count}',{},'',#{},#{},$)",
                format_string(&c.name),
                own.definition,
                child.definition
            ));
            let shape = text.add(format!(
                "PRODUCT_DEFINITION_SHAPE('Placement','Placement of an item',#{occurrence})"
            ));
            text.add(format!(
                "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{relation},#{shape})"
            ));
        }
    }
}

impl Text {
    /// The style assignment for a surface colour, written once per colour.
    fn style(&mut self, colour: Rgb, known: &mut BTreeMap<[u64; 3], u64>) -> u64 {
        let key = colour.0.map(f64::to_bits);
        if let Some(id) = known.get(&key) {
            return *id;
        }
        let [r, g, b] = colour.0.map(format_real);
        let c = self.add(format!("COLOUR_RGB('',{r},{g},{b})"));
        let c = self.add(format!("FILL_AREA_STYLE_COLOUR('',#{c})"));
        let c = self.add(format!("FILL_AREA_STYLE('',(#{c}))"));
        let c = self.add(format!("SURFACE_STYLE_FILL_AREA(#{c})"));
        let c = self.add(format!("SURFACE_SIDE_STYLE('',(#{c}))"));
        let c = self.add(format!("SURFACE_STYLE_USAGE(.BOTH.,#{c})"));
        let c = self.add(format!("PRESENTATION_STYLE_ASSIGNMENT((#{c}))"));
        known.insert(key, c);
        c
    }
}
