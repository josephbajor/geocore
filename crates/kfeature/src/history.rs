//! Editing the feature history: insert, splice, remove, bypass, reorder,
//! rename, suppress, and the rollback marker.
//!
//! Every edit here is all or nothing: one that would leave a reference
//! without a feature before it is refused with the references it would
//! break ([`DocError::WouldBreak`]) and changes nothing. Edits through
//! [`Document::feature_mut`] are not checked; [`Document::check`] and
//! regeneration report what they broke.

use std::collections::{BTreeMap, BTreeSet};

use crate::document::{DocError, Document, IssueKind, ReferenceIssue, measure_owners};
use crate::expr::{Expr, is_valid_identifier};
use crate::feature::{BodyRef, BodyUse, Feature, FeatureId, FeatureKind};
use crate::params::ParameterTable;

impl Document {
    /// Append a feature and return its new identity. While the history is
    /// rolled back the end lies behind the marker; insert at
    /// [`Document::active_len`] to add an active feature.
    pub fn add_feature(&mut self, name: &str, kind: FeatureKind) -> FeatureId {
        let id = self.allocate();
        self.features.push(Feature {
            id,
            name: name.to_owned(),
            suppressed: false,
            kind,
        });
        self.set_marker(self.rollback);
        id
    }

    /// Insert a feature at `index`. Refused (no identity is allocated) if
    /// its references would not point backward or it would consume a body a
    /// later feature consumes; see [`Document::splice_feature`] for that.
    pub fn insert_feature(
        &mut self,
        index: usize,
        name: &str,
        kind: FeatureKind,
    ) -> Result<FeatureId, DocError> {
        self.insert(index, name, kind, false)
    }

    /// Insert a feature at `index` into the chain of its target: later
    /// features that consumed the target consume the new feature's first
    /// output instead. Features that only read the target keep reading it.
    pub fn splice_feature(
        &mut self,
        index: usize,
        name: &str,
        kind: FeatureKind,
    ) -> Result<FeatureId, DocError> {
        self.insert(index, name, kind, true)
    }

    fn insert(
        &mut self,
        index: usize,
        name: &str,
        kind: FeatureKind,
        splice: bool,
    ) -> Result<FeatureId, DocError> {
        if index > self.features.len() {
            return Err(DocError::InvalidPosition(index));
        }
        let id = FeatureId::new(self.next_id);
        let target = kind.primary_target().filter(|_| splice);
        let mut candidate = self.features.clone();
        candidate.insert(
            index,
            Feature {
                id,
                name: name.to_owned(),
                suppressed: false,
                kind,
            },
        );
        if let Some(target) = target {
            for feature in candidate.iter_mut().skip(index + 1) {
                feature.kind.body_refs_mut(&mut |body, usage| {
                    if *body == target && usage == BodyUse::Consume {
                        *body = BodyRef::first(id);
                    }
                });
            }
        }
        let active = self.active_len();
        self.commit(candidate, |_| true)?;
        self.allocate();
        self.set_marker(self.rollback.map(|_| active + usize::from(index <= active)));
        Ok(id)
    }

    /// Remove a feature nothing depends on and return it. Refused while
    /// other features reference it, its bodies, or the faces it made; the
    /// refusal lists those references. The identity is never reused.
    pub fn remove_feature(&mut self, id: FeatureId) -> Result<Feature, DocError> {
        self.remove(id, None)
    }

    /// Remove a feature from the chain of its target: features that used its
    /// first output use its target instead, as if it were suppressed for
    /// good. Refused if anything else of it is still referenced (another
    /// output, its tool as a pattern seed, a face it made).
    pub fn bypass_feature(&mut self, id: FeatureId) -> Result<Feature, DocError> {
        let feature = self.feature(id).ok_or(DocError::UnknownFeature(id))?;
        self.remove(id, feature.kind.primary_target())
    }

    /// Remove a feature with everything that depends on it, directly or
    /// not; returns the removed features in history order.
    pub fn remove_with_dependents(&mut self, id: FeatureId) -> Result<Vec<Feature>, DocError> {
        if self.position(id).is_none() {
            return Err(DocError::UnknownFeature(id));
        }
        let mut doomed: BTreeSet<FeatureId> = self.dependents(id).into_iter().collect();
        doomed.insert(id);
        let kept = |feature: &Feature| !doomed.contains(&feature.id);
        let active = self
            .features
            .iter()
            .take(self.active_len())
            .filter(|f| kept(f))
            .count();
        let (features, removed) = std::mem::take(&mut self.features)
            .into_iter()
            .partition(kept);
        self.features = features;
        self.set_marker(self.rollback.map(|_| active));
        Ok(removed)
    }

    fn remove(&mut self, id: FeatureId, heir: Option<BodyRef>) -> Result<Feature, DocError> {
        let index = self.position(id).ok_or(DocError::UnknownFeature(id))?;
        let mut candidate = self.features.clone();
        let removed = candidate.remove(index);
        if let Some(heir) = heir {
            for feature in &mut candidate {
                feature.kind.body_refs_mut(&mut |body, _| {
                    if *body == BodyRef::first(id) {
                        *body = heir;
                    }
                });
            }
        }
        let active = self.active_len();
        self.commit(candidate, |issue| {
            match issue.kind {
                IssueKind::UnknownFeature(gone) | IssueKind::UnknownNameSource(gone) => gone == id,
                // A measure of the removed sketch: `commit` lets no other pass.
                IssueKind::UnknownParameter(_) => true,
                _ => false,
            }
        })?;
        self.set_marker(self.rollback.map(|_| active - usize::from(index < active)));
        Ok(removed)
    }

    /// Features that depend on `id`, directly or through others, in history
    /// order: they use one of its bodies, its sketch, its tool, a face it
    /// made, or a value it measures.
    pub fn dependents(&self, id: FeatureId) -> Vec<FeatureId> {
        let mut affected = BTreeSet::from([id]);
        let mut found = Vec::new();
        for feature in &self.features {
            let measured = self.measure_refs(feature).into_iter();
            let bodies = feature.kind.body_refs().into_iter().map(|(b, _)| b.feature);
            let names = feature.kind.face_names().into_iter();
            if feature.id != id
                && (bodies.chain(feature.kind.feature_refs()))
                    .chain(names.flat_map(|name| name.features()))
                    .chain(measured)
                    .any(|source| affected.contains(&source))
            {
                affected.insert(feature.id);
                found.push(feature.id);
            }
        }
        found
    }

    /// Move a feature to history position `index`. Refused, leaving the
    /// document unchanged, if any reference would stop pointing backward.
    /// Moved to a position before the rollback marker it is active,
    /// otherwise it is rolled back.
    pub fn move_feature(&mut self, id: FeatureId, index: usize) -> Result<(), DocError> {
        let from = self.position(id).ok_or(DocError::UnknownFeature(id))?;
        if index >= self.features.len() {
            return Err(DocError::InvalidPosition(index));
        }
        let mut candidate = self.features.clone();
        let feature = candidate.remove(from);
        candidate.insert(index, feature);
        let active = self.active_len();
        self.commit(candidate, |_| true)?;
        let moved = active - usize::from(from < active) + usize::from(index < active);
        self.set_marker(self.rollback.map(|_| moved));
        Ok(())
    }

    /// Replace a feature's kind and inputs and return the previous ones.
    /// Refused if the new references would not point backward.
    pub fn replace_feature_kind(
        &mut self,
        id: FeatureId,
        kind: FeatureKind,
    ) -> Result<FeatureKind, DocError> {
        let index = self.position(id).ok_or(DocError::UnknownFeature(id))?;
        let mut candidate = self.features.clone();
        let Some(slot) = candidate.get_mut(index) else {
            return Err(DocError::UnknownFeature(id));
        };
        let previous = std::mem::replace(&mut slot.kind, kind);
        self.commit(candidate, |_| true)?;
        Ok(previous)
    }

    /// Change a feature's user-visible name (names need not be unique).
    pub fn rename_feature(&mut self, id: FeatureId, name: &str) -> Result<(), DocError> {
        let feature = self.feature_mut(id).ok_or(DocError::UnknownFeature(id))?;
        name.clone_into(&mut feature.name);
        Ok(())
    }

    /// Suppress or unsuppress a feature. A suppressed feature that modifies
    /// a target passes it through; dependents of any other suppressed
    /// feature are [`crate::FeatureStatus::Skipped`].
    pub fn set_suppressed(&mut self, id: FeatureId, suppressed: bool) -> Result<(), DocError> {
        let feature = self.feature_mut(id).ok_or(DocError::UnknownFeature(id))?;
        feature.suppressed = suppressed;
        Ok(())
    }

    /// Roll the history back so that only its first `count` features
    /// regenerate; the others are [`crate::FeatureStatus::RolledBack`]. The
    /// whole length rolls forward again.
    pub fn roll_back(&mut self, count: usize) -> Result<(), DocError> {
        if count > self.features.len() {
            return Err(DocError::InvalidPosition(count));
        }
        self.set_marker(Some(count));
        Ok(())
    }

    /// Remove the rollback marker.
    pub fn roll_forward(&mut self) {
        self.rollback = None;
    }

    /// Number of features before the rollback marker (all of them without
    /// one).
    pub fn active_len(&self) -> usize {
        self.rollback.unwrap_or(self.features.len())
    }

    /// The rollback marker: the number of active features, `None` when the
    /// whole history is active.
    pub const fn rollback(&self) -> Option<usize> {
        self.rollback
    }

    fn allocate(&mut self) -> FeatureId {
        let id = FeatureId::new(self.next_id);
        self.next_id += 1;
        id
    }

    /// A marker behind the last feature is no marker.
    fn set_marker(&mut self, count: Option<usize>) {
        self.rollback = count.filter(|count| *count < self.features.len());
    }

    /// Adopt `candidate` unless it has problems of the kind `counts` that
    /// the present history does not have.
    fn commit(
        &mut self,
        candidate: Vec<Feature>,
        counts: impl Fn(&ReferenceIssue) -> bool,
    ) -> Result<(), DocError> {
        let check = |features: &[Feature]| check_features(features, &self.parameters);
        let old: BTreeSet<ReferenceIssue> = check(&self.features).into_iter().collect();
        // Of unknown names only those count that this edit took away.
        let measured = measure_owners(&self.features);
        let broken: Vec<ReferenceIssue> = check(&candidate)
            .into_iter()
            .filter(|issue| counts(issue) && !old.contains(issue))
            .filter(|issue| match &issue.kind {
                IssueKind::UnknownParameter(name) => measured.contains_key(name.as_str()),
                _ => true,
            })
            .collect();
        if !broken.is_empty() {
            return Err(DocError::WouldBreak(broken));
        }
        self.features = candidate;
        Ok(())
    }
}

/// The reference problems of a feature list over `parameters`.
pub(crate) fn check_features(
    features: &[Feature],
    parameters: &ParameterTable,
) -> Vec<ReferenceIssue> {
    let owners = measure_owners(features);
    let mut issues = Vec::new();
    let mut consumers: BTreeMap<BodyRef, FeatureId> = BTreeMap::new();
    let places: BTreeMap<FeatureId, usize> = features
        .iter()
        .enumerate()
        .map(|(i, f)| (f.id, i))
        .collect();
    let find = |id: FeatureId| places.get(&id).and_then(|&i| features.get(i));
    for (index, feature) in features.iter().enumerate() {
        let mut push = |kind| {
            issues.push(ReferenceIssue {
                feature: feature.id,
                kind,
            })
        };
        let bodies = feature.kind.body_refs();
        if let Some(seed) = feature.kind.seed()
            && find(seed).is_some_and(|f| !f.kind.is_tool_feature())
        {
            push(IssueKind::NotAToolFeature(seed));
        }
        if let Some(sketch) = feature.kind.sketch_ref()
            && find(sketch).is_some_and(|f| !matches!(f.kind, FeatureKind::Sketch(_)))
        {
            push(IssueKind::NotASketch(sketch));
        }
        let referenced = bodies.iter().map(|(body, _)| body.feature);
        for target in referenced.chain(feature.kind.feature_refs()) {
            match places.get(&target) {
                None => push(IssueKind::UnknownFeature(target)),
                Some(&at) if at >= index => push(IssueKind::ForwardReference(target)),
                Some(_) => {}
            }
        }
        for name in feature.kind.exprs().into_iter().flat_map(Expr::references) {
            if parameters.get(&name).is_some() {
                continue;
            }
            match owners.get(name.as_str()) {
                None => push(IssueKind::UnknownParameter(name)),
                Some(owner) if places.get(owner).is_none_or(|&at| at >= index) => {
                    push(IssueKind::ForwardReference(*owner));
                }
                Some(_) => {}
            }
        }
        if let FeatureKind::Sketch(def) = &feature.kind {
            for (at, measure) in def.measures.iter().enumerate() {
                let name = &measure.name;
                if !is_valid_identifier(name) {
                    push(IssueKind::InvalidMeasure(name.clone()));
                } else if parameters.get(name).is_some()
                    || owners.get(name.as_str()) != Some(&feature.id)
                    || def.measures.iter().take(at).any(|m| m.name == *name)
                {
                    push(IssueKind::DuplicateMeasure(name.clone()));
                }
            }
        }
        for name in feature.kind.face_names() {
            for source in name.features().filter(|id| !places.contains_key(id)) {
                push(IssueKind::UnknownNameSource(source));
            }
        }
        for (body, _) in bodies.into_iter().filter(|(_, u)| *u == BodyUse::Consume) {
            if let Some(&first) = consumers.get(&body) {
                push(IssueKind::ConsumedTwice { body, first });
            } else {
                consumers.insert(body, feature.id);
            }
        }
    }
    issues
}
