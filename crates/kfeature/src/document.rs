//! The parametric document: parameters plus ordered feature history.

use std::fmt;

use crate::expr::{Expr, ExprError};
use crate::feature::{BodyRef, BodyUse, Feature, FeatureId, FeatureKind};
use crate::params::{ParamError, ParameterTable};

/// What is wrong with one reference in the history.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub enum IssueKind {
    /// The referenced feature is not in the document.
    UnknownFeature(FeatureId),
    /// The referenced feature does not come earlier in history.
    ForwardReference(FeatureId),
    /// The body is consumed by more than one feature; `first` consumed it
    /// earlier.
    ConsumedTwice {
        /// Body consumed twice.
        body: BodyRef,
        /// Earlier consumer.
        first: FeatureId,
    },
    /// A pattern seed is not a tool-producing feature.
    NotAToolFeature(FeatureId),
    /// A sketch profile references a feature that is not a sketch.
    NotASketch(FeatureId),
    /// An expression references a name that is not a parameter.
    UnknownParameter(String),
}

/// One broken reference, attributed to the feature holding it.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct ReferenceIssue {
    /// Feature holding the reference.
    pub feature: FeatureId,
    /// Problem.
    pub kind: IssueKind,
}

/// Typed document-editing failure.
#[derive(Debug, Clone, PartialEq)]
pub enum DocError {
    /// No feature with this identity.
    UnknownFeature(FeatureId),
    /// A position past the end of history.
    InvalidPosition(usize),
    /// The edit would break these references; nothing was changed.
    WouldBreak(Vec<ReferenceIssue>),
    /// Two features share one identity.
    DuplicateId(FeatureId),
    /// `next_id` does not exceed every feature identity.
    IdCounter,
    /// Parameter-table failure.
    Parameter(ParamError),
    /// Expression rewrite failure.
    Expr(ExprError),
}

impl fmt::Display for DocError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for DocError {}

impl From<ParamError> for DocError {
    fn from(error: ParamError) -> Self {
        DocError::Parameter(error)
    }
}

/// Algorithm used by every combining feature (`Add`, `Cut`, `Intersect`,
/// holes, `Boolean`, patterns); mirrors [`kernel::BooleanStrategy`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Default)]
pub enum CombineStrategy {
    /// The facade's proof-carrying pipelines only: Full-valid results, a
    /// narrow set of configurations, coplanar faces left as facets.
    Certified,
    /// The general cell-complex engine: planes and cylinders with line and
    /// circle edges, maximal merged faces, Fast-valid results whose Full
    /// proof may be indeterminate. The default.
    #[default]
    General,
    /// Certified first, the general engine when the certified pipelines
    /// refuse.
    CertifiedThenGeneral,
}

impl CombineStrategy {
    /// Every strategy in a fixed order.
    pub const ALL: [CombineStrategy; 3] = [
        CombineStrategy::Certified,
        CombineStrategy::General,
        CombineStrategy::CertifiedThenGeneral,
    ];

    /// Stable spelling used by the text format.
    pub const fn name(self) -> &'static str {
        match self {
            CombineStrategy::Certified => "certified",
            CombineStrategy::General => "general",
            CombineStrategy::CertifiedThenGeneral => "certified-then-general",
        }
    }

    /// Parse the stable spelling.
    pub fn from_name(name: &str) -> Option<CombineStrategy> {
        CombineStrategy::ALL.into_iter().find(|s| s.name() == name)
    }

    /// Facade strategy.
    pub const fn kernel(self) -> kernel::BooleanStrategy {
        match self {
            CombineStrategy::Certified => kernel::BooleanStrategy::Certified,
            CombineStrategy::General => kernel::BooleanStrategy::General,
            CombineStrategy::CertifiedThenGeneral => kernel::BooleanStrategy::CertifiedThenGeneral,
        }
    }
}

/// Parameters plus ordered feature history with stable identities.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Document {
    parameters: ParameterTable,
    features: Vec<Feature>,
    next_id: u64,
    strategy: CombineStrategy,
}

impl Default for Document {
    fn default() -> Self {
        Document::new()
    }
}

impl Document {
    /// Empty document.
    pub fn new() -> Document {
        Document {
            parameters: ParameterTable::new(),
            features: Vec::new(),
            next_id: 1,
            strategy: CombineStrategy::default(),
        }
    }

    /// Assemble a document from parts, validating identity uniqueness and
    /// that `next_id` exceeds every identity.
    pub fn from_parts(
        parameters: ParameterTable,
        features: Vec<Feature>,
        next_id: u64,
    ) -> Result<Document, DocError> {
        for (i, feature) in features.iter().enumerate() {
            if features.iter().skip(i + 1).any(|f| f.id == feature.id) {
                return Err(DocError::DuplicateId(feature.id));
            }
            if feature.id.get() >= next_id {
                return Err(DocError::IdCounter);
            }
        }
        Ok(Document {
            parameters,
            features,
            next_id,
            strategy: CombineStrategy::default(),
        })
    }

    /// Boolean strategy of every combining feature.
    pub const fn combine_strategy(&self) -> CombineStrategy {
        self.strategy
    }

    /// Choose the Boolean strategy of every combining feature.
    pub fn set_combine_strategy(&mut self, strategy: CombineStrategy) {
        self.strategy = strategy;
    }

    /// Parameters.
    pub const fn parameters(&self) -> &ParameterTable {
        &self.parameters
    }

    /// Next identity to be allocated.
    pub const fn next_id(&self) -> u64 {
        self.next_id
    }

    /// Add a parameter.
    pub fn add_parameter(&mut self, name: &str, source: &str) -> Result<(), DocError> {
        Ok(self.parameters.insert(name, source)?)
    }

    /// Change a parameter's expression.
    pub fn set_parameter(&mut self, name: &str, source: &str) -> Result<(), DocError> {
        Ok(self.parameters.set(name, source)?)
    }

    /// Rename a parameter, rewriting references in parameters and features.
    pub fn rename_parameter(&mut self, old: &str, new: &str) -> Result<(), DocError> {
        let mut features = self.features.clone();
        let mut failure = None;
        for feature in &mut features {
            feature.kind.exprs_mut(&mut |expr: &mut Expr| {
                if failure.is_none() {
                    match expr.rename(old, new) {
                        Ok(renamed) => *expr = renamed,
                        Err(error) => failure = Some(error),
                    }
                }
            });
        }
        if let Some(error) = failure {
            return Err(DocError::Expr(error));
        }
        self.parameters.rename(old, new)?;
        self.features = features;
        Ok(())
    }

    /// Remove a parameter; refused while parameters or features use it.
    pub fn remove_parameter(&mut self, name: &str) -> Result<(), DocError> {
        let mut by = self.parameters.referrers(name);
        for feature in &self.features {
            if feature.kind.exprs().iter().any(|e| e.references_name(name)) {
                by.push(format!("feature {}", feature.id.get()));
            }
        }
        if !by.is_empty() && self.parameters.get(name).is_some() {
            by.sort();
            return Err(DocError::Parameter(ParamError::Referenced {
                name: name.to_owned(),
                by,
            }));
        }
        Ok(self.parameters.remove(name)?)
    }

    /// Features in history order.
    pub fn features(&self) -> &[Feature] {
        &self.features
    }

    /// One feature.
    pub fn feature(&self, id: FeatureId) -> Option<&Feature> {
        self.features.iter().find(|f| f.id == id)
    }

    /// One feature for editing its name, suppression, or inputs. Edited
    /// references are validated by [`Document::check`] and regeneration.
    pub fn feature_mut(&mut self, id: FeatureId) -> Option<&mut Feature> {
        self.features.iter_mut().find(|f| f.id == id)
    }

    /// History position of a feature.
    pub fn position(&self, id: FeatureId) -> Option<usize> {
        self.features.iter().position(|f| f.id == id)
    }

    /// Append a feature and return its new identity.
    pub fn add_feature(&mut self, name: &str, kind: FeatureKind) -> FeatureId {
        let id = FeatureId::new(self.next_id);
        self.next_id += 1;
        self.features.push(Feature {
            id,
            name: name.to_owned(),
            suppressed: false,
            kind,
        });
        id
    }

    /// Insert a feature at `index`. Refused (no identity is allocated) if
    /// its references would not point backward.
    pub fn insert_feature(
        &mut self,
        index: usize,
        name: &str,
        kind: FeatureKind,
    ) -> Result<FeatureId, DocError> {
        if index > self.features.len() {
            return Err(DocError::InvalidPosition(index));
        }
        let id = FeatureId::new(self.next_id);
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
        let new_issues = new_issues(&self.features, &candidate);
        if !new_issues.is_empty() {
            return Err(DocError::WouldBreak(new_issues));
        }
        self.features = candidate;
        self.next_id += 1;
        Ok(id)
    }

    /// Remove a feature and report the references it breaks. The identity
    /// is never reused.
    pub fn remove_feature(&mut self, id: FeatureId) -> Result<Vec<ReferenceIssue>, DocError> {
        let index = self.position(id).ok_or(DocError::UnknownFeature(id))?;
        let before = self.features.clone();
        self.features.remove(index);
        Ok(new_issues(&before, &self.features))
    }

    /// Move a feature to history position `index`. Refused, leaving the
    /// document unchanged, if any reference would stop pointing backward.
    pub fn move_feature(&mut self, id: FeatureId, index: usize) -> Result<(), DocError> {
        let from = self.position(id).ok_or(DocError::UnknownFeature(id))?;
        if index >= self.features.len() {
            return Err(DocError::InvalidPosition(index));
        }
        let mut candidate = self.features.clone();
        let feature = candidate.remove(from);
        candidate.insert(index, feature);
        let new_issues = new_issues(&self.features, &candidate);
        if !new_issues.is_empty() {
            return Err(DocError::WouldBreak(new_issues));
        }
        self.features = candidate;
        Ok(())
    }

    /// Suppress or unsuppress a feature.
    pub fn set_suppressed(&mut self, id: FeatureId, suppressed: bool) -> Result<(), DocError> {
        let feature = self.feature_mut(id).ok_or(DocError::UnknownFeature(id))?;
        feature.suppressed = suppressed;
        Ok(())
    }

    /// Every reference problem in history order.
    pub fn check(&self) -> Vec<ReferenceIssue> {
        let mut issues = check_features(&self.features);
        for feature in &self.features {
            for expr in feature.kind.exprs() {
                for name in expr.references() {
                    if self.parameters.get(&name).is_none() {
                        issues.push(ReferenceIssue {
                            feature: feature.id,
                            kind: IssueKind::UnknownParameter(name),
                        });
                    }
                }
            }
        }
        issues.sort();
        issues.dedup();
        issues
    }

    /// All bodies a feature references, including the placement-face bodies
    /// of a pattern seed (read, not consumed).
    pub fn body_refs(&self, feature: &Feature) -> Vec<(BodyRef, BodyUse)> {
        let mut refs = feature.kind.body_refs();
        if let Some(seed) = feature.kind.seed().and_then(|id| self.feature(id)) {
            for (body, usage) in seed.kind.body_refs() {
                if usage == BodyUse::Read {
                    refs.push((body, BodyUse::Read));
                }
            }
        }
        refs
    }

    /// Sketch features a feature needs: its own profile sketch and, for a
    /// pattern, the seed's profile sketch.
    pub fn sketch_refs(&self, feature: &Feature) -> Vec<FeatureId> {
        let seed = feature
            .kind
            .seed()
            .and_then(|id| self.feature(id))
            .and_then(|seed| seed.kind.sketch_ref());
        feature.kind.sketch_ref().into_iter().chain(seed).collect()
    }
}

fn new_issues(before: &[Feature], after: &[Feature]) -> Vec<ReferenceIssue> {
    let old = check_features(before);
    check_features(after)
        .into_iter()
        .filter(|issue| !old.contains(issue))
        .collect()
}

/// Structural reference checks over a feature list.
fn check_features(features: &[Feature]) -> Vec<ReferenceIssue> {
    let mut issues = Vec::new();
    let mut consumers: Vec<(BodyRef, FeatureId)> = Vec::new();
    let position = |id: FeatureId| features.iter().position(|f| f.id == id);
    for (index, feature) in features.iter().enumerate() {
        let mut push = |kind| {
            issues.push(ReferenceIssue {
                feature: feature.id,
                kind,
            })
        };
        let mut referenced: Vec<(FeatureId, Option<(BodyRef, BodyUse)>)> = feature
            .kind
            .body_refs()
            .into_iter()
            .map(|r| (r.0.feature, Some(r)))
            .collect();
        if let Some(seed) = feature.kind.seed() {
            referenced.push((seed, None));
            if let Some(seed_feature) = position(seed).and_then(|i| features.get(i))
                && !seed_feature.kind.is_tool_feature()
            {
                push(IssueKind::NotAToolFeature(seed));
            }
        }
        if let Some(sketch) = feature.kind.sketch_ref() {
            referenced.push((sketch, None));
            if let Some(target) = position(sketch).and_then(|i| features.get(i))
                && !matches!(target.kind, FeatureKind::Sketch(_))
            {
                push(IssueKind::NotASketch(sketch));
            }
        }
        for (target, body) in referenced {
            match position(target) {
                None => push(IssueKind::UnknownFeature(target)),
                Some(at) if at >= index => push(IssueKind::ForwardReference(target)),
                Some(_) => {}
            }
            if let Some((body, BodyUse::Consume)) = body {
                if let Some((_, first)) = consumers.iter().find(|(b, _)| *b == body) {
                    push(IssueKind::ConsumedTwice {
                        body,
                        first: *first,
                    });
                } else {
                    consumers.push((body, feature.id));
                }
            }
        }
    }
    issues
}
