//! Who depends on a geometry node: the reverse of the descriptor edges, with
//! an undo log so that a frame costs what changed inside it.

use super::GeometryRef;
use std::collections::{HashMap, HashSet};

#[derive(Debug, Clone)]
pub(super) struct ReverseDependencyEntry {
    geometry: GeometryRef,
    dependents: Vec<GeometryRef>,
}

// Observable dependent order lives only in `dependents`. Hash storage is used
// strictly for identity lookup/membership and is never iterated to produce a
// result, so randomized hash seeds cannot affect kernel determinism.
#[derive(Debug, Default)]
pub(super) struct ReverseDependencyIndex {
    pub(super) entries: Vec<Option<ReverseDependencyEntry>>,
    pub(super) free_entries: Vec<usize>,
    lookup: HashMap<GeometryRef, usize>,
    pub(super) membership: HashSet<(GeometryRef, GeometryRef)>,
    /// Every step taken since the outermost open undo frame, in order.
    steps: Vec<ReverseStep>,
    /// Length of `steps` at the entry of each open undo frame.
    frames: Vec<usize>,
}

/// One reversible step of the reverse-dependency index.
#[derive(Debug, Clone, Copy)]
enum ReverseStep {
    Registered {
        geometry: GeometryRef,
        reused_entry: bool,
    },
    Unregistered {
        geometry: GeometryRef,
        index: usize,
    },
    Added {
        dependency: GeometryRef,
        dependent: GeometryRef,
    },
    Removed {
        dependency: GeometryRef,
        dependent: GeometryRef,
        position: usize,
    },
}

impl ReverseDependencyIndex {
    /// Current state without the open undo frames.
    pub(super) fn snapshot(&self) -> Self {
        Self {
            entries: self.entries.clone(),
            free_entries: self.free_entries.clone(),
            lookup: self.lookup.clone(),
            membership: self.membership.clone(),
            steps: Vec::new(),
            frames: Vec::new(),
        }
    }

    pub(super) fn begin_undo_frame(&mut self) {
        self.frames.push(self.steps.len());
    }

    pub(super) fn commit_undo_frame(&mut self) {
        self.frames
            .pop()
            .expect("geometry commit requires an active undo frame");
        if self.frames.is_empty() {
            self.steps.clear();
        }
    }

    pub(super) fn rollback_undo_frame(&mut self) {
        let entry = self
            .frames
            .pop()
            .expect("geometry rollback requires an active undo frame");
        for step in self.steps.split_off(entry).into_iter().rev() {
            self.undo(step);
        }
    }

    /// Reverse edges added or removed since the innermost open frame, as
    /// `(dependency, dependent)`.
    pub(super) fn changed_edges(&self) -> impl Iterator<Item = (GeometryRef, GeometryRef)> + '_ {
        let entry = self.frames.last().copied().unwrap_or(0);
        self.steps[entry..].iter().filter_map(|step| match *step {
            ReverseStep::Added {
                dependency,
                dependent,
            }
            | ReverseStep::Removed {
                dependency,
                dependent,
                ..
            } => Some((dependency, dependent)),
            ReverseStep::Registered { .. } | ReverseStep::Unregistered { .. } => None,
        })
    }

    /// Whether `dependent` is listed under `dependency`.
    pub(super) fn has_edge(&self, dependency: GeometryRef, dependent: GeometryRef) -> bool {
        self.membership.contains(&(dependency, dependent))
    }

    /// Take back the latest step; the index is in the state it left.
    fn undo(&mut self, step: ReverseStep) {
        match step {
            ReverseStep::Registered {
                geometry,
                reused_entry,
            } => {
                let index = self.lookup.remove(&geometry);
                if reused_entry {
                    let index = index.expect("a registered geometry has an entry");
                    self.entries[index] = None;
                    self.free_entries.push(index);
                } else {
                    self.entries.pop();
                }
            }
            ReverseStep::Unregistered { geometry, index } => {
                self.free_entries.pop();
                self.entries[index] = Some(ReverseDependencyEntry {
                    geometry,
                    dependents: Vec::new(),
                });
                self.lookup.insert(geometry, index);
            }
            ReverseStep::Added {
                dependency,
                dependent,
            } => {
                self.membership.remove(&(dependency, dependent));
                if let Some(entry) = self.entry_mut(dependency) {
                    entry.dependents.pop();
                }
            }
            ReverseStep::Removed {
                dependency,
                dependent,
                position,
            } => {
                self.membership.insert((dependency, dependent));
                if let Some(entry) = self.entry_mut(dependency) {
                    entry.dependents.insert(position, dependent);
                }
            }
        }
    }

    fn record(&mut self, step: ReverseStep) {
        if !self.frames.is_empty() {
            self.steps.push(step);
        }
    }

    pub(super) fn register(&mut self, geometry: GeometryRef) {
        assert!(
            !self.lookup.contains_key(&geometry),
            "geometry registered exactly once"
        );
        let entry = ReverseDependencyEntry {
            geometry,
            dependents: Vec::new(),
        };
        let reused = self.free_entries.pop();
        let index = if let Some(index) = reused {
            assert!(
                self.entries[index].is_none(),
                "free reverse-index slot is empty"
            );
            self.entries[index] = Some(entry);
            index
        } else {
            let index = self.entries.len();
            self.entries.push(Some(entry));
            index
        };
        self.lookup.insert(geometry, index);
        self.record(ReverseStep::Registered {
            geometry,
            reused_entry: reused.is_some(),
        });
    }

    pub(super) fn unregister(&mut self, geometry: GeometryRef) {
        if let Some(index) = self.lookup.remove(&geometry) {
            let removed = self.entries[index].take();
            debug_assert_eq!(removed.as_ref().map(|entry| entry.geometry), Some(geometry));
            debug_assert!(
                removed
                    .as_ref()
                    .is_none_or(|entry| entry.dependents.is_empty()),
                "a geometry key is unregistered only after its dependents are gone"
            );
            debug_assert!(
                !self.membership.iter().any(|(dependency, dependent)| {
                    *dependency == geometry || *dependent == geometry
                }),
                "all reverse edges are detached before key removal"
            );
            self.free_entries.push(index);
            self.record(ReverseStep::Unregistered { geometry, index });
        }
    }

    pub(super) fn add(&mut self, dependency: GeometryRef, dependent: GeometryRef) {
        if self.entry(dependency).is_some()
            && self.membership.insert((dependency, dependent))
            && let Some(entry) = self.entry_mut(dependency)
        {
            entry.dependents.push(dependent);
            self.record(ReverseStep::Added {
                dependency,
                dependent,
            });
        }
    }

    pub(super) fn remove_dependent(&mut self, dependency: GeometryRef, dependent: GeometryRef) {
        if self.membership.remove(&(dependency, dependent))
            && let Some(entry) = self.entry_mut(dependency)
            && let Some(position) = entry.dependents.iter().position(|d| *d == dependent)
        {
            entry.dependents.remove(position);
            self.record(ReverseStep::Removed {
                dependency,
                dependent,
                position,
            });
        }
    }

    pub(super) fn dependents(&self, geometry: GeometryRef) -> &[GeometryRef] {
        self.entry(geometry)
            .map_or(&[], |entry| entry.dependents.as_slice())
    }

    pub(super) fn key_count(&self, geometry: GeometryRef) -> usize {
        usize::from(self.entry(geometry).is_some())
    }

    fn entry(&self, geometry: GeometryRef) -> Option<&ReverseDependencyEntry> {
        let index = *self.lookup.get(&geometry)?;
        self.entries
            .get(index)?
            .as_ref()
            .filter(|entry| entry.geometry == geometry)
    }

    fn entry_mut(&mut self, geometry: GeometryRef) -> Option<&mut ReverseDependencyEntry> {
        let index = *self.lookup.get(&geometry)?;
        self.entries
            .get_mut(index)?
            .as_mut()
            .filter(|entry| entry.geometry == geometry)
    }

    pub(super) fn iter(&self) -> impl Iterator<Item = (GeometryRef, &[GeometryRef])> {
        self.entries.iter().filter_map(|entry| {
            entry
                .as_ref()
                .map(|entry| (entry.geometry, entry.dependents.as_slice()))
        })
    }

    pub(super) fn structure_mismatch(&self) -> Option<GeometryRef> {
        let mut seen = HashSet::with_capacity(self.lookup.len());
        let mut seen_free = HashSet::with_capacity(self.free_entries.len());
        for &index in &self.free_entries {
            if index >= self.entries.len()
                || self.entries[index].is_some()
                || !seen_free.insert(index)
            {
                return self.iter().next().map(|(geometry, _)| geometry);
            }
        }
        let mut dependency_edges = 0usize;
        for (index, entry) in self.entries.iter().enumerate() {
            let Some(entry) = entry else {
                continue;
            };
            if self.lookup.get(&entry.geometry) != Some(&index)
                || !seen.insert(entry.geometry)
                || entry
                    .dependents
                    .iter()
                    .any(|dependent| !self.membership.contains(&(entry.geometry, *dependent)))
            {
                return Some(entry.geometry);
            }
            dependency_edges += entry.dependents.len();
        }
        (seen.len() != self.lookup.len()
            || dependency_edges != self.membership.len()
            || seen.len() + seen_free.len() != self.entries.len())
        .then(|| self.iter().next().map(|(geometry, _)| geometry))
        .flatten()
    }
}
