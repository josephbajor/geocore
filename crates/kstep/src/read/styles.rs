//! Colours: `STYLED_ITEM`s and the `COLOUR_RGB` their surface styles lead to.

use std::collections::{BTreeMap, BTreeSet};

use super::StepNote;
use super::model::Model;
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

/// The colours of a file by the instance they are attached to.
pub(super) struct Colours {
    by_item: BTreeMap<u64, (u64, Rgb)>,
}

impl Colours {
    /// Read every styled item. Later items go before earlier ones, and an
    /// `OVER_RIDING_STYLED_ITEM` before a plain one.
    pub fn read(m: &Model<'_>, notes: &mut Vec<StepNote>) -> Result<Colours, StepReadError> {
        let mut by_item = BTreeMap::new();
        for over in [false, true] {
            let name = ["STYLED_ITEM", "OVER_RIDING_STYLED_ITEM"][usize::from(over)];
            for (&id, inst) in &m.ex.data {
                if inst.part(name).is_none() {
                    continue;
                }
                let rec = m.simple(id, m.at(id))?;
                let item = rec.reference(2)?;
                let mut seen = BTreeSet::new();
                let colour = rec.refs(1)?.into_iter().try_fold(
                    None,
                    |found: Option<Rgb>, style| match found {
                        Some(c) => Ok(Some(c)),
                        None => colour(m, style, &mut seen),
                    },
                )?;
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

/// The first `COLOUR_RGB` reached from `start` through [`CHAIN`]; surface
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
