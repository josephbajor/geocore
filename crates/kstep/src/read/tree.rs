//! Product structure: the document tree behind the placed solids.
//!
//! A product is a coordinate space: a set of representations joined by plain
//! relationships. Its name comes from the `PRODUCT` whose definition the
//! representations are the shape of, its components from the
//! transformations placing other representations in it.

use std::collections::{BTreeMap, BTreeSet};

use super::bodies::{self, Body};
use super::model::Model;
use super::placement::{Index, MAX_ASSEMBLY_DEPTH};
use super::styles::Colours;
use super::{MAX_NESTING_CAP, ReadOptions, StepNote, ignored, schema_names, too_many_solids};
use crate::document::{DocumentError, StepComponent, StepDocument, StepProduct, StepSolid};
use crate::error::{At, StepReadError};
use crate::part21;

/// The result of [`read_step_document`].
#[derive(Debug, Clone, PartialEq, Default)]
pub struct StepDocumentImport {
    /// The products, in instance-name order of their representations.
    pub document: StepDocument,
    /// Non-fatal notes.
    pub notes: Vec<StepNote>,
}

/// Read the products of a STEP file with their solids, names, colours and
/// placements in each other. Every solid is held once, in its product's own
/// coordinates; [`ReadOptions::max_solids`] bounds the solids held, not their
/// instances.
pub fn read_step_document(
    text: &str,
    options: &ReadOptions,
) -> Result<StepDocumentImport, StepReadError> {
    let ex = part21::parse(text, options.max_nesting.min(MAX_NESTING_CAP))?;
    let m = Model::new(&ex);
    let mut notes = Vec::new();
    let schemas = schema_names(&ex);
    if !schemas.is_empty() {
        notes.push(StepNote::Schema(schemas));
    }
    let index = Index::build(&m)?;
    let mut read: Vec<Body> = Vec::new();
    bodies::bodies(&m, &index, options, &mut notes, &mut |body, _| {
        if read.len() >= options.max_solids {
            return Err(too_many_solids(options));
        }
        read.push(body);
        Ok(())
    })?;
    let colours = Colours::read(&m, &index, &mut notes)?;
    let mut spaces = spaces(&m, &index, &read)?;
    let mut used = BTreeSet::new();
    for body in read {
        let space = body.rep.map(|r| index.group(r));
        let solid = solid(&m, body, &colours, &mut used);
        spaces.products[spaces.at[&space]].solids.push(solid);
    }
    colours.note_unused(&used, &mut notes);
    let document = StepDocument {
        products: spaces.products,
    };
    document.check().map_err(|e| match e {
        DocumentError::Cycle { product } => StepReadError::CyclicReference {
            at: spaces.origin[product],
        },
        _ => StepReadError::NestingTooDeep {
            line: 0,
            limit: MAX_ASSEMBLY_DEPTH,
        },
    })?;
    ignored(&m, &mut notes);
    Ok(StepDocumentImport { document, notes })
}

/// Products under construction, by coordinate space.
struct Spaces {
    products: Vec<StepProduct>,
    at: BTreeMap<Option<u64>, usize>,
    origin: Vec<At>,
}

fn spaces(m: &Model<'_>, index: &Index, bodies: &[Body]) -> Result<Spaces, StepReadError> {
    let mut names: BTreeMap<Option<u64>, (u64, String)> = BTreeMap::new();
    let mut all: BTreeSet<Option<u64>> = BTreeSet::new();
    for (&definition, reps) in &index.shapes {
        let is_product = m.ex.data.get(&definition).is_some_and(|i| {
            i.part("PRODUCT_DEFINITION").is_some()
                || i.part("PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS")
                    .is_some()
        });
        if !is_product {
            continue;
        }
        let (product, name) = product(m, definition)?;
        for rep in reps {
            let space = Some(index.group(*rep));
            all.insert(space);
            let known = names
                .entry(space)
                .or_insert_with(|| (product, name.clone()));
            if known.0 != product {
                return Err(StepReadError::Placement {
                    at: m.at(*rep),
                    reason: "one coordinate space is the shape of several products",
                });
            }
        }
    }
    all.extend(bodies.iter().map(|b| b.rep.map(|r| index.group(r))));
    for t in &index.transforms {
        all.extend([t.child, t.parent].map(|r| Some(index.group(r))));
    }
    // The space of solids outside any representation comes last.
    let order: Vec<Option<u64>> = (all.iter().filter(|s| s.is_some()))
        .chain(all.iter().filter(|s| s.is_none()))
        .copied()
        .collect();
    let at: BTreeMap<_, _> = order.iter().enumerate().map(|(i, s)| (*s, i)).collect();
    let mut products: Vec<StepProduct> = order
        .iter()
        .map(|s| StepProduct {
            name: names.remove(s).map_or(String::new(), |n| n.1),
            ..StepProduct::default()
        })
        .collect();
    let mut placed = BTreeSet::new();
    // Mapped items by assembly and component: they name no occurrence.
    let mut mapped: BTreeMap<[u64; 2], usize> = BTreeMap::new();
    for t in &index.transforms {
        let refused = |reason| StepReadError::Placement {
            at: m.at(t.rel),
            reason,
        };
        let name = match t.occurrence {
            None if t.is_mapped() => {
                let pair = [t.parent, t.child].map(|r| index.group(r));
                *mapped.entry(pair).or_default() += 1;
                m.simple(t.rel, m.at(t.rel))?.string(0)?.to_owned()
            }
            None => String::new(),
            Some(o) => {
                placed.insert(o);
                let shape_of = |product: u64, rep: u64| {
                    let reps = index.shapes.get(&product).map_or(&[][..], Vec::as_slice);
                    reps.iter().any(|r| index.group(*r) == index.group(rep))
                };
                let [assembly, component] = index.occurrences[&o];
                if !shape_of(assembly, t.parent) || !shape_of(component, t.child) {
                    return Err(refused(
                        "the occurrence placed relates other products than the relationship",
                    ));
                }
                let rec = m.simple(o, m.at(t.rel))?;
                let (id, name) = (rec.string(0)?, rec.string(1)?);
                if name.is_empty() { id } else { name }.to_owned()
            }
        };
        let placement = index.transform(m, t)?.to_frame().map_err(refused)?;
        let [child, parent] = [t.child, t.parent].map(|r| at[&Some(index.group(r))]);
        products[parent].components.push(StepComponent {
            name,
            product: child,
            placement,
        });
    }
    for (o, products) in &index.occurrences {
        if placed.contains(o) {
            continue;
        }
        // Each mapped item of the component in the assembly stands for one
        // occurrence; which one makes no difference to the placements.
        let [assembly, component] = products.map(|p| {
            let reps = index.shapes.get(&p).map_or(&[][..], Vec::as_slice);
            reps.iter()
                .map(|r| index.group(*r))
                .collect::<BTreeSet<_>>()
        });
        let left = mapped.iter_mut().find(|([parent, child], left)| {
            **left > 0 && assembly.contains(parent) && component.contains(child)
        });
        let Some((_, left)) = left else {
            return Err(StepReadError::Placement {
                at: m.at(*o),
                reason: "occurrence without a placement",
            });
        };
        *left -= 1;
    }
    let origin = order.iter().map(|s| m.at(s.unwrap_or(0))).collect();
    Ok(Spaces {
        products,
        at,
        origin,
    })
}

/// `PRODUCT` of a product definition: its instance and name, or its
/// identifier when it has no name.
fn product(m: &Model<'_>, definition: u64) -> Result<(u64, String), StepReadError> {
    let definition = m.simple(definition, m.at(definition))?;
    let formation = m.simple(definition.reference(2)?, definition.at)?;
    let product = m.simple(formation.reference(2)?, formation.at)?;
    if product.name() != "PRODUCT" {
        return Err(StepReadError::UnexpectedEntity {
            at: product.at,
            entity: product.name().to_owned(),
            expected: "PRODUCT",
        });
    }
    let (id, name) = (product.string(0)?, product.string(1)?);
    let name = if name.is_empty() { id } else { name };
    Ok((product.at.id, name.to_owned()))
}

fn solid(m: &Model<'_>, body: Body, colours: &Colours, used: &mut BTreeSet<u64>) -> StepSolid {
    let entity = m.peek(body.entity).ok();
    // A colour may also sit on the shell.
    let mut items = vec![body.entity];
    items.extend(entity.and_then(|r| r.reference(1).ok()));
    let name = entity.and_then(|r| r.string(0).ok()).unwrap_or_default();
    let face_colours = body.faces.iter().enumerate();
    StepSolid {
        name: name.to_owned(),
        colour: colours.of(&items, used),
        face_colours: face_colours
            .filter_map(|(k, f)| Some((k, colours.of(&[*f], used)?)))
            .collect(),
        brep: body.brep,
    }
}
