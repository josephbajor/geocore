//! The parametric document: parameters plus ordered feature history.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

use crate::configuration::Configuration;
use crate::expr::{Expr, ExprError, is_valid_identifier};
use crate::feature::{BodyRef, BodyUse, Feature, FeatureId, FeatureKind};
use crate::naming::PieceNames;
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
    /// An expression references a name that is neither a parameter nor a
    /// sketch's measure.
    UnknownParameter(String),
    /// A sketch names a measure like a parameter or an earlier measure.
    DuplicateMeasure(String),
    /// A sketch's measure has a name expressions cannot use.
    InvalidMeasure(String),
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
    pub(crate) piece_names: PieceNames,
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
            && self.piece_names == other.piece_names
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
            piece_names: PieceNames::default(),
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
            piece_names: PieceNames::default(),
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

    /// How the pieces of split faces are named and the bodies of one result
    /// ordered.
    pub const fn piece_names(&self) -> PieceNames {
        self.piece_names
    }

    /// Choose how the pieces of split faces are named and the bodies of one
    /// result ordered. References the features hold to such pieces and
    /// bodies are not rewritten.
    pub fn set_piece_names(&mut self, rule: PieceNames) {
        self.piece_names = rule;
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
        if self.measure_owner(name).is_some() {
            return Err(ParamError::Duplicate(name.to_owned()).into());
        }
        Ok(self.parameters.insert(name, source)?)
    }

    /// Change a parameter's expression.
    pub fn set_parameter(&mut self, name: &str, source: &str) -> Result<(), DocError> {
        Ok(self.parameters.set(name, source)?)
    }

    /// Rename a parameter, rewriting references in parameters and features.
    pub fn rename_parameter(&mut self, old: &str, new: &str) -> Result<(), DocError> {
        if self.measure_owner(new).is_some() {
            return Err(ParamError::Duplicate(new.to_owned()).into());
        }
        let features = self.renamed_in_features(old, new)?;
        let mut configurations = self.configurations.clone();
        for configuration in &mut configurations {
            configuration.rename(old, new).map_err(DocError::Expr)?;
        }
        self.parameters.rename(old, new)?;
        self.features = features;
        self.configurations = configurations;
        Ok(())
    }

    /// The features with every expression following a renaming.
    fn renamed_in_features(&self, old: &str, new: &str) -> Result<Vec<Feature>, DocError> {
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
        match failure {
            Some(error) => Err(DocError::Expr(error)),
            None => Ok(features),
        }
    }

    /// Rename a sketch's measure, rewriting the expressions that use it.
    pub fn rename_measure(&mut self, old: &str, new: &str) -> Result<(), DocError> {
        let owner =
            (self.measure_owner(old)).ok_or_else(|| ParamError::NotFound(old.to_owned()))?;
        if !is_valid_identifier(new) {
            return Err(ParamError::InvalidName(new.to_owned()).into());
        }
        if old != new && (self.parameters.get(new).is_some() || self.measure_owner(new).is_some()) {
            return Err(ParamError::Duplicate(new.to_owned()).into());
        }
        let mut features = self.renamed_in_features(old, new)?;
        for feature in features.iter_mut().filter(|f| f.id == owner) {
            if let FeatureKind::Sketch(def) = &mut feature.kind {
                for measure in def.measures.iter_mut().filter(|m| m.name == old) {
                    new.clone_into(&mut measure.name);
                }
            }
        }
        self.features = features;
        Ok(())
    }

    /// The sketch whose measure `name` is, `None` for a parameter or an
    /// unknown name.
    pub fn measure_owner(&self, name: &str) -> Option<FeatureId> {
        if self.parameters.get(name).is_some() {
            return None;
        }
        measure_owners(&self.features).get(name).copied()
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
        let mut issues = crate::history::check_features(&self.features, &self.parameters);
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

    /// Sketch features whose measures the expressions of a feature use, a
    /// pattern seed's expressions included.
    pub fn measure_refs(&self, feature: &Feature) -> BTreeSet<FeatureId> {
        let owners = measure_owners(&self.features);
        if owners.is_empty() {
            return BTreeSet::new();
        }
        let seed = feature.kind.seed().and_then(|id| self.feature(id));
        std::iter::once(feature)
            .chain(seed)
            .flat_map(|f| f.kind.exprs())
            .flat_map(Expr::references)
            .filter(|name| self.parameters.get(name).is_none())
            .filter_map(|name| owners.get(name.as_str()).copied())
            .collect()
    }
}

/// The first sketch that measures under each name.
pub(crate) fn measure_owners(features: &[Feature]) -> BTreeMap<&str, FeatureId> {
    let mut owners = BTreeMap::new();
    for feature in features {
        if let FeatureKind::Sketch(def) = &feature.kind {
            for measure in &def.measures {
                owners.entry(measure.name.as_str()).or_insert(feature.id);
            }
        }
    }
    owners
}
