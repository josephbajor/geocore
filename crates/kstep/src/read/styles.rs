//! Colours: `STYLED_ITEM`s and the `COLOUR_RGB` or predefined colour their
//! surface styles lead to.
//!
//! A `PRESENTATION_STYLE_BY_CONTEXT` whose context is the shape of one
//! occurrence colours a solid there only. The document has no place for it,
//! and the solid itself must not take it, so it is noted and passed over.

use std::collections::{BTreeMap, BTreeSet};

use super::StepNote;
use super::model::Model;
use super::placement::Index;
use crate::document::Rgb;
use crate::error::StepReadError;
use crate::part21::Param;

/// Entities followed from a style assignment to a surface colour.
const CHAIN: [&str; 8] = [
    "PRESENTATION_STYLE_ASSIGNMENT",
    "PRESENTATION_STYLE_BY_CONTEXT",
    "SURFACE_STYLE_USAGE",
    "SURFACE_SIDE_STYLE",
    "SURFACE_STYLE_FILL_AREA",
    "FILL_AREA_STYLE",
    "FILL_AREA_STYLE_COLOUR",
    "SURFACE_STYLE_RENDERING",
];

/// The colours of ISO 10303-46 `DRAUGHTING_PRE_DEFINED_COLOUR` by name.
const NAMED: [(&str, [f64; 3]); 8] = [
    ("red", [1.0, 0.0, 0.0]),
    ("green", [0.0, 1.0, 0.0]),
    ("blue", [0.0, 0.0, 1.0]),
    ("yellow", [1.0, 1.0, 0.0]),
    ("magenta", [1.0, 0.0, 1.0]),
    ("cyan", [0.0, 1.0, 1.0]),
    ("black", [0.0, 0.0, 0.0]),
    ("white", [1.0, 1.0, 1.0]),
];

/// Is `style` stated for one occurrence of a product?
fn of_an_occurrence(m: &Model<'_>, style: u64, places: &BTreeSet<u64>) -> bool {
    let by_context = m.ex.data.get(&style);
    let by_context = by_context.and_then(|i| i.part("PRESENTATION_STYLE_BY_CONTEXT"));
    let Some(Param::Ref(context)) = by_context.and_then(|r| r.params.last()) else {
        return false;
    };
    let inst = m.ex.data.get(context);
    places.contains(context)
        || inst.is_some_and(|i| i.part("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION").is_some())
}

/// The colours of a file by the instance they are attached to.
pub(super) struct Colours {
    by_item: BTreeMap<u64, (u64, Rgb)>,
}

impl Colours {
    /// Read every styled item. Later items go before earlier ones, and an
    /// `OVER_RIDING_STYLED_ITEM` before a plain one.
    pub fn read(
        m: &Model<'_>,
        index: &Index,
        notes: &mut Vec<StepNote>,
    ) -> Result<Colours, StepReadError> {
        let mut by_item = BTreeMap::new();
        // The representations that are the shape of an occurrence.
        let places = index.occurrences.keys().filter_map(|o| index.shapes.get(o));
        let places: BTreeSet<u64> = places.flatten().copied().collect();
        for over in [false, true] {
            let name = ["STYLED_ITEM", "OVER_RIDING_STYLED_ITEM"][usize::from(over)];
            for (&id, inst) in &m.ex.data {
                if inst.part(name).is_none() {
                    continue;
                }
                let rec = m.simple(id, m.at(id))?;
                let item = rec.reference(2)?;
                let mut seen = BTreeSet::new();
                let styles = rec.refs(1)?;
                if styles.iter().any(|s| of_an_occurrence(m, *s, &places)) {
                    notes.push(StepNote::IgnoredColour { item: id });
                    continue;
                }
                let colour = styles
                    .into_iter()
                    .try_fold(None, |found: Option<Rgb>, style| match found {
                        Some(c) => Ok(Some(c)),
                        None => colour(m, style, &mut seen),
                    })?;
                match colour {
                    Some(c) => {
                        by_item.insert(item, (id, c));
                    }
                    // Curve and point styles have no surface colour.
                    None if seen.is_empty() => {}
                    None => notes.push(StepNote::IgnoredColour { item: id }),
                }
            }
        }
        Ok(Colours { by_item })
    }

    /// Take the colour of the first of `items` that has one.
    pub fn of(&self, items: &[u64], used: &mut BTreeSet<u64>) -> Option<Rgb> {
        items.iter().find_map(|i| {
            let (style, colour) = self.by_item.get(i)?;
            used.insert(*style);
            Some(*colour)
        })
    }

    /// Note the colours nothing asked for.
    pub fn note_unused(&self, used: &BTreeSet<u64>, notes: &mut Vec<StepNote>) {
        let mut rest: Vec<u64> = self.by_item.values().map(|(style, _)| *style).collect();
        rest.sort_unstable();
        rest.retain(|style| !used.contains(style));
        notes.extend(
            rest.into_iter()
                .map(|item| StepNote::IgnoredColour { item }),
        );
    }
}

/// The first `COLOUR_RGB` or predefined colour reached from `start` through [`CHAIN`]; surface
/// styles met on the way are left in `seen`.
fn colour(
    m: &Model<'_>,
    start: u64,
    seen: &mut BTreeSet<u64>,
) -> Result<Option<Rgb>, StepReadError> {
    let mut visited = BTreeSet::new();
    let mut stack = vec![start];
    while let Some(id) = stack.pop() {
        if !visited.insert(id) {
            continue;
        }
        let Some(inst) = m.ex.data.get(&id) else {
            return Err(StepReadError::MissingInstance {
                id,
                referenced_by: m.at(start),
            });
        };
        if inst.part("COLOUR_RGB").is_some() {
            let rec = m.simple(id, m.at(id))?;
            rec.arity(4)?;
            let c = [rec.real(1)?, rec.real(2)?, rec.real(3)?];
            if !c.iter().all(|x| (0.0..=1.0).contains(x)) {
                return Err(StepReadError::InvalidGeometry {
                    at: rec.at,
                    reason: "colour component outside 0 to 1",
                });
            }
            return Ok(Some(Rgb(c)));
        }
        if inst.part("DRAUGHTING_PRE_DEFINED_COLOUR").is_some() {
            let name = m.simple(id, m.at(id))?.string(0)?;
            if let Some((_, c)) = NAMED.iter().find(|(n, _)| *n == name) {
                return Ok(Some(Rgb(*c)));
            }
            continue;
        }
        if !CHAIN.iter().any(|n| inst.part(n).is_some()) {
            continue;
        }
        m.touch(id);
        if inst.part("SURFACE_STYLE_USAGE").is_some() {
            seen.insert(id);
        }
        let first = stack.len();
        for p in inst.records().iter().flat_map(|r| &r.params) {
            match p {
                Param::Ref(r) => stack.push(*r),
                Param::List(items) => stack.extend(items.iter().filter_map(|p| match p {
                    Param::Ref(r) => Some(*r),
                    _ => None,
                })),
                _ => {}
            }
        }
        // Depth first in the order written.
        stack[first..].reverse();
    }
    Ok(None)
}
