//! The parametric document: parameters plus ordered feature history.

use std::collections::BTreeSet;
use std::fmt;

use crate::configuration::Configuration;
use crate::expr::{Expr, ExprError};
use crate::feature::{BodyRef, BodyUse, Feature, FeatureId};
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
    /// A persistent face name mentions a feature that is not in the
    /// document (the feature that made or copied the face).
    UnknownNameSource(FeatureId),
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
    /// `next_id` does not exceed every feature identity, or is absurdly
    /// large.
    IdCounter,
    /// Parameter-table failure.
    Parameter(ParamError),
    /// Expression rewrite failure.
    Expr(ExprError),
    /// No configuration with this name.
    UnknownConfiguration(String),
    /// A configuration with this name already exists.
    DuplicateConfiguration(String),
    /// The document already holds [`crate::MAX_CONFIGURATIONS`]
    /// configurations.
    TooManyConfigurations,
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

/// Largest identity counter a document is assembled with, far beyond any
/// history and far enough from overflow.
const MAX_NEXT_ID: u64 = u64::MAX / 2;

/// Parameters plus ordered feature history with stable identities.
#[derive(Debug, Clone)]
pub struct Document {
    pub(crate) parameters: ParameterTable,
    pub(crate) features: Vec<Feature>,
    pub(crate) next_id: u64,
    pub(crate) strategy: CombineStrategy,
    /// Number of active features when fewer than all.
    pub(crate) rollback: Option<usize>,
    /// Named sets of parameter overrides, in declaration order.
    pub(crate) configurations: Vec<Configuration>,
    /// Text format version the document was read from; it is written back
    /// in the same one unless it needs a newer one.
    pub(crate) format: u32,
}

/// Equality of content; the text format version a document came from is not
/// part of it.
impl PartialEq for Document {
    fn eq(&self, other: &Document) -> bool {
        self.parameters == other.parameters
            && self.features == other.features
            && self.next_id == other.next_id
            && self.strategy == other.strategy
            && self.rollback == other.rollback
            && self.configurations == other.configurations
    }
}

impl Eq for Document {}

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
            rollback: None,
            configurations: Vec::new(),
            format: crate::serialize::BASE_VERSION,
        }
    }

    /// Assemble a document from parts, validating identity uniqueness and
    /// that `next_id` exceeds every identity.
    pub fn from_parts(
        parameters: ParameterTable,
        features: Vec<Feature>,
        next_id: u64,
    ) -> Result<Document, DocError> {
        let mut seen = BTreeSet::new();
        for feature in &features {
            if !seen.insert(feature.id) {
                return Err(DocError::DuplicateId(feature.id));
            }
            if feature.id.get() >= next_id || next_id > MAX_NEXT_ID {
                return Err(DocError::IdCounter);
            }
        }
        Ok(Document {
            parameters,
            features,
            next_id,
            strategy: CombineStrategy::default(),
            rollback: None,
            configurations: Vec::new(),
            format: crate::serialize::BASE_VERSION,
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
        let mut configurations = self.configurations.clone();
        for configuration in &mut configurations {
            configuration.rename(old, new).map_err(DocError::Expr)?;
        }
        self.parameters.rename(old, new)?;
        self.features = features;
        self.configurations = configurations;
        Ok(())
    }

    /// Remove a parameter; refused while parameters, features or
    /// configurations use it.
    pub fn remove_parameter(&mut self, name: &str) -> Result<(), DocError> {
        let mut by = self.parameters.referrers(name);
        for feature in &self.features {
            if feature.kind.exprs().iter().any(|e| e.references_name(name)) {
                by.push(format!("feature {}", feature.id.get()));
            }
        }
        for configuration in self.configurations.iter().filter(|c| c.mentions(name)) {
            by.push(format!("configuration {}", configuration.name()));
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

    /// Every reference problem in history order.
    pub fn check(&self) -> Vec<ReferenceIssue> {
        let mut issues = crate::history::check_features(&self.features);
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
