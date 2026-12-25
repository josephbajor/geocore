//! Regeneration that keeps what did not change.
//!
//! What a feature builds is a function of its definition, the values of its
//! expressions, and the bodies and sketches it references. A
//! [`Regenerator`] keeps one session with every body the history built,
//! consumed ones included, and for each feature the inputs it was built from
//! ([`Recipe`]). A feature runs again only when its inputs differ. Bodies
//! are never modified in place, so the identity of an input body stands for
//! its content: when a feature is rebuilt its output bodies are new, and
//! whatever used the old ones no longer matches.
//!
//! A value measured on a solved sketch ([`crate::SketchMeasure`]) enters the
//! scope when the sketch is built or kept. The features that use it depend on
//! the value, not on the sketch: they run again when it differs.
//!
//! This is finer than replaying from the first changed feature: independent
//! branches behind it are kept as well, and a feature that is suppressed or
//! rolled back keeps its result for when it returns.
//!
//! The general engine and the body operations read nothing but their
//! operands. The certified Boolean pipelines also depend on where the store
//! put them: after deletions they order the faces of a result differently,
//! which moves the last bits of its measures. Under a strategy that tries
//! them ([`CombineStrategy::Certified`] and
//! [`CombineStrategy::CertifiedThenGeneral`]) a run therefore reuses results
//! only while it repeats the session's first run, and rebuilds the whole
//! history in a new session when it cannot.
//!
//! [`Document::regenerate`] is the same procedure on an empty cache, so a
//! kept model and a fresh one cannot follow different rules.

use std::collections::{BTreeMap, HashSet};

use kernel::{BodyId, Kernel};

use crate::document::{CombineStrategy, Document, IssueKind, measure_owners};
use crate::exec::{Built, BuiltBody, Context, execute, sweep_part};
use crate::expr::{EvalError, Scope};
use crate::failure::FeatureFailure;
use crate::feature::{BodyRef, BodyUse, Feature, FeatureId, FeatureKind};
use crate::naming::PieceNames;
use crate::regen::{FeatureRecord, FeatureStatus, RegenResult};
use crate::sketch::SolvedSketch;

/// The inputs one feature was built from.
struct Recipe {
    kind: FeatureKind,
    /// Definition of the pattern seed, whose tool the feature repeats.
    seed: Option<FeatureKind>,
    /// Values of the expressions of `kind`, then of `seed`.
    values: Vec<Result<f64, EvalError>>,
    strategy: CombineStrategy,
    piece_names: PieceNames,
    /// Referenced bodies, in reference order.
    bodies: Vec<BodyId>,
    /// Build numbers of the referenced sketches.
    sketches: Vec<u64>,
}

/// Bitwise equality of values, so that `0.0` and `-0.0` differ.
fn same_value(a: &Result<f64, EvalError>, b: &Result<f64, EvalError>) -> bool {
    match (a, b) {
        (Ok(a), Ok(b)) => a.to_bits() == b.to_bits(),
        _ => a == b,
    }
}

/// The present inputs of a feature, borrowed from the document.
struct Inputs<'a> {
    kind: &'a FeatureKind,
    seed: Option<&'a FeatureKind>,
    values: Vec<Result<f64, EvalError>>,
    strategy: CombineStrategy,
    piece_names: PieceNames,
    bodies: Vec<BodyId>,
    sketches: Vec<u64>,
}

impl Inputs<'_> {
    fn matches(&self, recipe: &Recipe) -> bool {
        self.strategy == recipe.strategy
            && self.piece_names == recipe.piece_names
            && self.bodies == recipe.bodies
            && self.sketches == recipe.sketches
            && self.values.len() == recipe.values.len()
            && (self.values.iter().zip(&recipe.values)).all(|(a, b)| same_value(a, b))
            && *self.kind == recipe.kind
            && self.seed == recipe.seed.as_ref()
    }

    fn into_recipe(self) -> Recipe {
        Recipe {
            kind: self.kind.clone(),
            seed: self.seed.cloned(),
            values: self.values,
            strategy: self.strategy,
            piece_names: self.piece_names,
            bodies: self.bodies,
            sketches: self.sketches,
        }
    }
}

/// One feature's last build.
struct Entry {
    recipe: Recipe,
    /// Number of the build, unique in the regenerator.
    build: u64,
    outcome: Result<Built, FeatureFailure>,
}

impl Entry {
    fn bodies(&self) -> &[BuiltBody] {
        match &self.outcome {
            Ok(Built::Bodies(bodies)) => bodies,
            _ => &[],
        }
    }
}

/// What the last run did, in history order.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RegenReport {
    /// Features that were built (or tried).
    pub built: Vec<FeatureId>,
    /// Features whose earlier result was kept.
    pub reused: Vec<FeatureId>,
}

/// Regenerates successive versions of a document, rebuilding only the
/// features whose inputs changed.
///
/// The model it returns equals that of [`Document::regenerate`]: the same
/// statuses, names, geometry and measures. The one difference is that its
/// part also holds the consumed bodies until [`Regenerator::into_model`];
/// queries on them report [`crate::QueryError::NotLive`] either way.
///
/// ```
/// use kfeature::{BlockSide, BodyRef, Document, Expr, FeatureKind, Placement, Regenerator};
/// let e = |s: &str| Expr::parse(s).unwrap();
/// let mut doc = Document::new();
/// doc.add_parameter("L", "40 mm").unwrap();
/// let size = [e("L"), e("20 mm"), e("10 mm")];
/// let block = doc.add_feature("block", FeatureKind::Block { placement: Placement::world(), size });
/// let other = [e("5 mm"), e("5 mm"), e("5 mm")];
/// let fixed = doc.add_feature("other", FeatureKind::Block { placement: Placement::world(), size: other });
/// let mut regenerator = Regenerator::new();
/// regenerator.regenerate(&doc);
/// doc.set_parameter("L", "50 mm").unwrap();
/// let volume = regenerator.regenerate(&doc).measure(BodyRef::first(block)).unwrap().volume;
/// assert!((volume - 0.05 * 0.02 * 0.01).abs() < 1e-18);
/// assert_eq!(regenerator.report().built, [block]);
/// assert_eq!(regenerator.report().reused, [fixed]);
/// ```
pub struct Regenerator {
    kernel: Kernel,
    model: RegenResult,
    cache: BTreeMap<FeatureId, Entry>,
    builds: u64,
    /// What the session's first run built; `None` before it.
    first: Option<Vec<FeatureId>>,
    report: RegenReport,
    one_by_one: bool,
}

impl Default for Regenerator {
    fn default() -> Self {
        Regenerator::new()
    }
}

impl Regenerator {
    /// Regenerator with an empty model in a session of a default kernel.
    pub fn new() -> Regenerator {
        Regenerator::with_kernel(&Kernel::new())
    }

    /// Regenerator with an empty model in a session of `kernel`.
    pub fn with_kernel(kernel: &Kernel) -> Regenerator {
        Regenerator {
            kernel: kernel.clone(),
            model: RegenResult::empty(kernel),
            cache: BTreeMap::new(),
            builds: 0,
            first: None,
            report: RegenReport::default(),
            one_by_one: false,
        }
    }

    /// The model of the last run.
    pub const fn model(&self) -> &RegenResult {
        &self.model
    }

    /// Which features the last run built and which it kept.
    pub const fn report(&self) -> &RegenReport {
        &self.report
    }

    /// Forget every kept result; the next run builds the whole history in a
    /// new session.
    pub fn reset(&mut self) {
        *self = Regenerator {
            one_by_one: self.one_by_one,
            ..Regenerator::with_kernel(&self.kernel)
        };
    }

    /// Give up the kept results: the model with exactly the final bodies in
    /// its part.
    pub fn into_model(mut self) -> RegenResult {
        let keep: HashSet<BodyId> = self.model.live.iter().cloned().collect();
        self.sweep(|body| keep.contains(body));
        self.model
    }

    /// Bring the model up to date with `document`, which may be any later
    /// state of the last one or an unrelated document.
    pub fn regenerate(&mut self, document: &Document) -> &RegenResult {
        if self.model.lifecycle_error.is_some() || !self.run(document) {
            self.reset();
            self.run(document);
        }
        let keep = self.prune(document);
        self.sweep(|body| keep.contains(body));
        &self.model
    }

    /// One pass over the history; `false` when it has to start over in a
    /// new session.
    fn run(&mut self, document: &Document) -> bool {
        let evaluation = document.parameters().evaluate();
        self.model.scope = evaluation.scope;
        self.model.parameter_errors = evaluation.errors;
        self.model.records.clear();
        self.model.bodies.clear();
        self.model.sketches.clear();
        self.model.deleted = 0;
        self.report = RegenReport::default();
        for name in measure_owners(document.features()).keys() {
            if document.parameters().get(name).is_none() {
                self.model.scope.mark_broken(name);
            }
        }
        let structural = structural_issues(document);
        let mut consumed: HashSet<BodyRef> = HashSet::new();
        for (index, feature) in document.features().iter().enumerate() {
            let status = if index >= document.active_len() {
                FeatureStatus::RolledBack
            } else if feature.suppressed {
                self.pass_through(feature)
            } else if let Some(kind) = structural.get(&feature.id()) {
                FeatureStatus::Failed(FeatureFailure::Reference(kind.clone()))
            } else if let Some(status) = self.unavailable(document, index, feature) {
                status
            } else if let Some(status) = self.build(document, feature) {
                status
            } else {
                return false;
            };
            let outputs = self.model.outputs_of(feature.id());
            match status {
                FeatureStatus::Ok => consumed.extend(
                    (document.body_refs(feature).into_iter())
                        .filter(|(_, usage)| *usage == BodyUse::Consume)
                        .map(|(body, _)| body),
                ),
                FeatureStatus::Suppressed if !outputs.is_empty() => {
                    consumed.extend(feature.kind.primary_target());
                }
                _ => {}
            }
            self.model.records.push(FeatureRecord {
                id: feature.id(),
                status,
                outputs,
            });
        }
        self.model.settle(&consumed);
        if self.first.is_none() {
            self.first = Some(self.report.built.clone());
        }
        true
    }

    /// A suppressed feature's target under the feature's own reference.
    fn pass_through(&mut self, feature: &Feature) -> FeatureStatus {
        if let Some(target) = feature.kind.primary_target()
            && let Some(built) = self.model.bodies.get(&target).cloned()
        {
            self.model
                .bodies
                .insert(BodyRef::first(feature.id()), built);
        }
        FeatureStatus::Suppressed
    }

    /// The status of a feature that lacks an input, if it does. References
    /// are known to point backward.
    fn unavailable(
        &self,
        document: &Document,
        index: usize,
        feature: &Feature,
    ) -> Option<FeatureStatus> {
        for (body, _) in document.body_refs(feature) {
            if self.model.bodies.contains_key(&body) {
                continue;
            }
            // A pattern can stand between its seed and a body the seed's
            // placement reads, so this one reference is checked here.
            let broken = match document.position(body.feature) {
                None => Some(IssueKind::UnknownFeature(body.feature)),
                Some(at) if at >= index => Some(IssueKind::ForwardReference(body.feature)),
                Some(_) => None,
            };
            if let Some(kind) = broken {
                return Some(FeatureStatus::Failed(FeatureFailure::Reference(kind)));
            }
            return Some(match self.model.status(body.feature) {
                Some(FeatureStatus::Ok) => {
                    FeatureStatus::Failed(FeatureFailure::DanglingBody(body))
                }
                _ => FeatureStatus::Skipped {
                    input: body.feature,
                },
            });
        }
        let measured = document.measure_refs(feature);
        let missing = (document.sketch_refs(feature).into_iter().chain(measured))
            .find(|id| !self.model.sketches.contains_key(id))?;
        Some(match self.model.status(missing) {
            Some(_) => FeatureStatus::Skipped { input: missing },
            None => FeatureStatus::Failed(FeatureFailure::Reference(IssueKind::UnknownFeature(
                missing,
            ))),
        })
    }

    /// Build a feature whose inputs are all there, or keep its result.
    /// `None` when the strategy allows neither in this session: a result of
    /// the certified pipelines is that of a fresh regeneration only while
    /// the features run so far are those the session began with.
    fn build(&mut self, document: &Document, feature: &Feature) -> Option<FeatureStatus> {
        let id = feature.id();
        let inputs = self.inputs(document, feature);
        let known = (self.cache.get(&id)).is_some_and(|entry| inputs.matches(&entry.recipe));
        if document.combine_strategy() != CombineStrategy::General
            && let Some(first) = &self.first
            && (!known || first.get(self.report.reused.len()) != Some(&id))
        {
            return None;
        }
        if known {
            self.report.reused.push(id);
        } else {
            self.outdate(document, id);
            let mut ctx = Context {
                session: &mut self.model.session,
                part: self.model.part.clone(),
                scope: &self.model.scope,
                document,
                bodies: &self.model.bodies,
                sketches: &self.model.sketches,
                strategy: document.combine_strategy(),
                one_by_one: self.one_by_one,
                extent: std::cell::RefCell::default(),
            };
            let outcome = execute(&mut ctx, feature);
            self.builds += 1;
            self.report.built.push(id);
            let entry = Entry {
                recipe: inputs.into_recipe(),
                build: self.builds,
                outcome,
            };
            self.cache.insert(id, entry);
        }
        Some(match self.cache.get(&id).map(|entry| &entry.outcome) {
            Some(Ok(Built::Sketch(solved))) => {
                for (name, value) in &solved.measures {
                    self.model.scope.set(name, *value);
                }
                self.model.sketches.insert(id, SolvedSketch::clone(solved));
                FeatureStatus::Ok
            }
            Some(Ok(Built::Bodies(outputs))) => {
                for (output, built) in (0..).zip(outputs) {
                    let body = BodyRef {
                        feature: id,
                        output,
                    };
                    self.model.bodies.insert(body, built.clone());
                }
                FeatureStatus::Ok
            }
            Some(Err(failure)) => FeatureStatus::Failed(failure.clone()),
            // Inserted above when absent.
            None => FeatureStatus::Failed(FeatureFailure::UnrecognizedOutcome("regenerate")),
        })
    }

    /// Drop the last build of `id` and what was made from it, before `id` is
    /// built again: its bodies will be new ones, so none of those results
    /// can match any more, and every facade call takes longer the more
    /// bodies the part holds.
    fn outdate(&mut self, document: &Document, id: FeatureId) {
        let Some(entry) = self.cache.remove(&id) else {
            return;
        };
        // A feature can hand on a body it was given; that one is not its own.
        let own = |entry: &Entry| -> Vec<BodyId> {
            (entry.bodies().iter())
                .map(|built| built.body.clone())
                .filter(|body| !entry.recipe.bodies.contains(body))
                .collect()
        };
        let mut gone: HashSet<BodyId> = own(&entry).into_iter().collect();
        let mut builds = HashSet::from([entry.build]);
        // References point backward. What an earlier order of the history
        // hides from this pass is left to `prune`.
        for feature in document.features() {
            let stale = self.cache.get(&feature.id()).is_some_and(|entry| {
                let recipe = &entry.recipe;
                recipe.bodies.iter().any(|body| gone.contains(body))
                    || recipe.sketches.iter().any(|build| builds.contains(build))
            });
            if stale && let Some(entry) = self.cache.remove(&feature.id()) {
                gone.extend(own(&entry));
                builds.insert(entry.build);
            }
        }
        let keep = |body: &BodyId| !gone.contains(body);
        self.sweep(keep);
    }

    fn inputs<'a>(&self, document: &'a Document, feature: &'a Feature) -> Inputs<'a> {
        let seed = (feature.kind.seed())
            .and_then(|seed| document.feature(seed))
            .map(|seed| &seed.kind);
        let scope: &Scope = &self.model.scope;
        let exprs = std::iter::once(&feature.kind)
            .chain(seed)
            .flat_map(FeatureKind::exprs);
        let bodies = document.body_refs(feature).into_iter();
        let sketches = document.sketch_refs(feature).into_iter();
        Inputs {
            kind: &feature.kind,
            seed,
            values: exprs.map(|expr| expr.eval(scope)).collect(),
            strategy: document.combine_strategy(),
            piece_names: document.piece_names(),
            bodies: bodies
                .filter_map(|(body, _)| self.model.bodies.get(&body))
                .map(|built| built.body.clone())
                .collect(),
            sketches: sketches
                .filter_map(|id| self.cache.get(&id))
                .map(|entry| entry.build)
                .collect(),
        }
    }

    /// Drop the results that cannot be used again, and return the bodies the
    /// others need. Results in use stay; so do those of features that did
    /// not run (suppressed, rolled back, or missing an input) as long as
    /// their own inputs stay.
    fn prune(&mut self, document: &Document) -> HashSet<BodyId> {
        let used: HashSet<FeatureId> = (self.report.built.iter())
            .chain(&self.report.reused)
            .copied()
            .collect();
        let mut keep: HashSet<BodyId> = HashSet::new();
        let mut builds: HashSet<u64> = HashSet::new();
        let mut kept = BTreeMap::new();
        for feature in document.features() {
            let Some(entry) = self.cache.remove(&feature.id()) else {
                continue;
            };
            let recipe = &entry.recipe;
            if used.contains(&feature.id())
                || (recipe.bodies.iter().all(|body| keep.contains(body))
                    && recipe.sketches.iter().all(|build| builds.contains(build)))
            {
                keep.extend(entry.bodies().iter().map(|built| built.body.clone()));
                builds.insert(entry.build);
                kept.insert(feature.id(), entry);
            }
        }
        self.cache = kept;
        keep
    }

    /// Delete every body of the part that is not to be kept.
    fn sweep(&mut self, keep: impl Fn(&BodyId) -> bool) {
        let (deleted, error) = sweep_part(&mut self.model.session, &self.model.part, keep);
        self.model.deleted += deleted;
        if self.model.lifecycle_error.is_none() {
            self.model.lifecycle_error = error;
        }
    }
}

/// The first structural reference problem of each feature that has one.
/// Unknown parameters and name sources are left to the feature itself, whose
/// failure says which input they broke.
fn structural_issues(document: &Document) -> BTreeMap<FeatureId, IssueKind> {
    let mut out = BTreeMap::new();
    for issue in document.check() {
        if !matches!(
            issue.kind,
            IssueKind::UnknownParameter(_) | IssueKind::UnknownNameSource(_)
        ) {
            out.entry(issue.feature).or_insert(issue.kind);
        }
    }
    out
}

impl Document {
    /// Regenerate from scratch in a fresh session of a default kernel.
    pub fn regenerate(&self) -> RegenResult {
        self.regenerate_with(&Kernel::new())
    }

    /// Regenerate from scratch in a fresh session of `kernel`.
    pub fn regenerate_with(&self, kernel: &Kernel) -> RegenResult {
        let mut regenerator = Regenerator::with_kernel(kernel);
        regenerator.regenerate(self);
        regenerator.into_model()
    }

    /// [`Document::regenerate`] with every tool of a pattern or of a sketch
    /// with several profiles applied in a Boolean of its own.
    ///
    /// Slow, and equal in statuses, names and geometry: it is the reference
    /// that applying the tools together is checked against.
    pub fn regenerate_one_by_one(&self) -> RegenResult {
        let mut regenerator = Regenerator::new();
        regenerator.one_by_one = true;
        regenerator.regenerate(self);
        regenerator.into_model()
    }
}
