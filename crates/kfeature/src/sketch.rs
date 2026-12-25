//! Sketches as document items, and sketch-derived profiles.
//!
//! A [`SketchDef`] is the input of a [`crate::FeatureKind::Sketch`]
//! feature: a `ksketch` [`Sketch`] (entities, constraints, and current
//! coordinates in meters, which are the solver's starting point), the plane
//! it lies on, and bindings from dimensional constraints to parameter
//! expressions. Regeneration copies the stored sketch, writes every bound
//! dimension, solves from the stored coordinates (never from an earlier
//! regeneration, so results depend only on the document), checks the
//! [`ConstraintRule`], and extracts closed profiles. Nothing here calls the
//! modeling facade; the solved sketch is swept by `exec`.

use ksketch::{
    AnyConstraint, ConstraintId, Dependency, Diagnostics, EntityFreedom, PointFreedom, PointId,
    Profile as SketchRegion, ProfileError, ProfileSource, Sketch, SketchEntity, SketchError,
    SolveOptions, SolveReport, SolveStatus,
};

use crate::expr::{Expr, Scope};
use crate::feature::{FeatureId, Placement};

/// A dimensional constraint whose value is driven by an expression.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DimensionBinding {
    /// Dimensional constraint of the sketch: a [`ksketch::Constraint`]
    /// (length, distance, radius, diameter, offset, angle) or a dimensional
    /// [`ksketch::ExtendedConstraint`] (arc length, signed point-line
    /// distance, parallel offset).
    pub constraint: ConstraintId,
    /// Value in meters (lengths) or radians (angles).
    pub value: Expr,
}

/// Which remaining freedom a sketch may have and still regenerate.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ConstraintRule {
    /// Every point and circle radius used by profile (non-construction)
    /// geometry must be fixed to first order, so the profile depends only on
    /// the constraints and bound dimensions, not on the stored starting
    /// coordinates. Construction-only geometry may stay free; redundant
    /// (consistent) constraints are accepted.
    #[default]
    ProfileDetermined,
    /// Accept any solved sketch; free geometry keeps the minimum-norm
    /// solution nearest to the stored coordinates.
    AllowUnderConstrained,
}

/// Input of a sketch feature.
#[derive(Debug, Clone, PartialEq)]
pub struct SketchDef {
    /// Sketch plane: the sketch's `(x, y)` are this frame's local axes.
    pub placement: Placement,
    /// Entities, constraints, and starting coordinates.
    pub sketch: Sketch,
    /// Expression-driven dimensions, applied in order before solving.
    pub bindings: Vec<DimensionBinding>,
    /// Freedom rule checked after solving.
    pub rule: ConstraintRule,
}

// `Sketch` holds only finite values (its editing API and snapshot rebuild
// reject non-finite coordinates, radii, and dimensions), so its
// `PartialEq` is reflexive.
impl Eq for SketchDef {}

impl SketchDef {
    /// Sketch on `placement` with no bindings and the default rule.
    pub fn new(placement: Placement, sketch: Sketch) -> SketchDef {
        SketchDef {
            placement,
            sketch,
            bindings: Vec::new(),
            rule: ConstraintRule::default(),
        }
    }

    /// Add any constraint, base or extended, to the stored sketch.
    pub fn add_constraint(
        &mut self,
        constraint: impl Into<AnyConstraint>,
    ) -> Result<ConstraintId, SketchError> {
        self.sketch.add_any_constraint(constraint.into())
    }

    /// Add a dimensional constraint, base or extended, whose value is
    /// driven by `value`. A constraint without a dimension is refused with
    /// [`SketchError::NotDimensional`] (naming the id it would have had)
    /// and leaves the sketch unchanged.
    pub fn add_dimension(
        &mut self,
        constraint: impl Into<AnyConstraint>,
        value: Expr,
    ) -> Result<ConstraintId, SketchError> {
        let constraint = constraint.into();
        if constraint.dimension().is_none() {
            let next = ConstraintId::from_raw(self.sketch.snapshot().next_constraint);
            return Err(SketchError::NotDimensional(next));
        }
        let id = self.sketch.add_any_constraint(constraint)?;
        self.bindings.push(DimensionBinding {
            constraint: id,
            value,
        });
        Ok(id)
    }

    /// Add a dimension binding.
    pub fn bind(mut self, constraint: ConstraintId, value: Expr) -> SketchDef {
        self.bindings.push(DimensionBinding { constraint, value });
        self
    }

    /// Replace the constraint rule.
    pub fn with_rule(mut self, rule: ConstraintRule) -> SketchDef {
        self.rule = rule;
        self
    }
}

/// Which closed profiles of a sketch a feature sweeps.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ProfileSelection {
    /// Every profile, in the sketch's discovery order.
    All,
    /// The one profile whose outer loop contains this entity; this survives
    /// edits that add or reorder other profiles.
    Containing(ProfileSource),
}

/// A profile taken from a sketch feature.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct SketchProfile {
    /// Sketch feature (earlier in history).
    pub sketch: FeatureId,
    /// Selected profiles.
    pub selection: ProfileSelection,
}

/// The actionable part of a sketch diagnosis: what to remove, correct, or
/// dimension.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct SketchDiagnosis {
    /// Remaining first-order degrees of freedom of the whole sketch.
    pub dof: usize,
    /// Each constraint certified inconsistent with others, with the minimal
    /// dependent set (circuit) it closes; removing any one member removes
    /// that dependency. See [`SketchDiagnosis::members`].
    pub conflicts: Vec<Dependency>,
    /// Each consistent constraint implied by others, with its circuit.
    pub redundant: Vec<Dependency>,
    /// Constraints left unsatisfied without a rank certificate of conflict
    /// (the solver stalled; not a proven contradiction).
    pub unsatisfied: Vec<ConstraintId>,
    /// Entities that can still move, with their remaining freedom. In
    /// [`SketchFailure::UnderDetermined`] only profile geometry is listed,
    /// since construction geometry may stay free there.
    pub free: Vec<EntityFreedom>,
}

impl SketchDiagnosis {
    /// The actionable part of `diagnostics`, every free entity included.
    pub fn of(diagnostics: &Diagnostics) -> SketchDiagnosis {
        SketchDiagnosis {
            dof: diagnostics.dof,
            conflicts: diagnostics.conflict_sets.clone(),
            redundant: diagnostics.redundancy_sets.clone(),
            unsatisfied: diagnostics.unsatisfied.clone(),
            free: diagnostics.entities.clone(),
        }
    }

    /// Every constraint of a dependency's minimal set, in id order.
    pub fn members(dependency: &Dependency) -> Vec<ConstraintId> {
        let mut members = dependency.with.clone();
        members.push(dependency.constraint);
        members.sort();
        members
    }
}

/// Why a sketch did not regenerate, with the solver's evidence.
#[derive(Debug, Clone, PartialEq)]
pub enum SketchFailure {
    /// A bound expression's value could not be written into its constraint
    /// (unknown or non-dimensional constraint, or a value out of range).
    Binding {
        /// The bound constraint.
        constraint: ConstraintId,
        /// The sketch's refusal.
        error: SketchError,
    },
    /// The solver did not converge; the report carries the diagnosis
    /// (conflicting and redundant constraints, freedom).
    NotSolved {
        /// Solver report with diagnostics.
        report: SolveReport,
        /// Conflicting sets, redundant and unsatisfied constraints, and
        /// free entities.
        diagnosis: SketchDiagnosis,
    },
    /// The sketch solved, but profile geometry is not fully determined
    /// under [`ConstraintRule::ProfileDetermined`].
    UnderDetermined {
        /// Points of profile geometry that can still move.
        free_points: Vec<PointId>,
        /// Profile circles whose radius can still change.
        free_radii: Vec<ksketch::CircleId>,
        /// Diagnosis at the solution.
        diagnostics: Diagnostics,
        /// Free profile entities with their remaining freedom, and
        /// redundant constraints.
        diagnosis: SketchDiagnosis,
    },
    /// Closed profiles could not be extracted (open chain, branching,
    /// crossing, degenerate entity).
    Profile {
        /// Extraction refusal.
        error: ProfileError,
        /// Diagnosis at the solution.
        diagnostics: Diagnostics,
    },
    /// The sketch has no profile geometry at all.
    NoProfile,
}

impl SketchFailure {
    /// The actionable diagnosis, for the failures that carry one.
    pub fn diagnosis(&self) -> Option<&SketchDiagnosis> {
        match self {
            SketchFailure::NotSolved { diagnosis, .. }
            | SketchFailure::UnderDetermined { diagnosis, .. } => Some(diagnosis),
            SketchFailure::Binding { .. }
            | SketchFailure::Profile { .. }
            | SketchFailure::NoProfile => None,
        }
    }
}

/// A regenerated sketch: solved geometry, its frame, and its profiles.
#[derive(Debug, Clone, PartialEq)]
pub struct SolvedSketch {
    /// Sketch plane in model space.
    pub frame: kernel::Frame,
    /// The sketch at its solution.
    pub sketch: Sketch,
    /// Closed profiles in the sketch's `(x, y)` coordinates.
    pub profiles: Vec<SketchRegion>,
    /// Diagnosis at the solution.
    pub diagnostics: Diagnostics,
}

/// Why a bound expression could not be evaluated, or the sketch failed.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum SolveError {
    /// A binding expression failed to evaluate.
    Expression(Expr, crate::expr::EvalError),
    /// The sketch failed.
    Sketch(Box<SketchFailure>),
}

fn failed(failure: SketchFailure) -> SolveError {
    SolveError::Sketch(Box::new(failure))
}

/// Solve `def` with parameters `scope` in `frame`.
pub(crate) fn solve(
    def: &SketchDef,
    scope: &Scope,
    frame: kernel::Frame,
) -> Result<SolvedSketch, SolveError> {
    let mut sketch = def.sketch.clone();
    for binding in &def.bindings {
        let value = binding
            .value
            .eval(scope)
            .map_err(|error| SolveError::Expression(binding.value.clone(), error))?;
        sketch
            .set_dimension(binding.constraint, value)
            .map_err(|error| {
                failed(SketchFailure::Binding {
                    constraint: binding.constraint,
                    error,
                })
            })?;
    }
    let options = SolveOptions::default();
    let report = sketch.solve(&options);
    let diagnostics = match (&report.status, &report.diagnostics) {
        (SolveStatus::Solved, Some(diagnostics)) => diagnostics.clone(),
        _ => {
            let diagnosis = match &report.diagnostics {
                Some(diagnostics) => SketchDiagnosis::of(diagnostics),
                None => sketch
                    .diagnose(&options)
                    .map(|diagnostics| SketchDiagnosis::of(&diagnostics))
                    .unwrap_or_default(),
            };
            return Err(failed(SketchFailure::NotSolved { report, diagnosis }));
        }
    };
    if def.rule == ConstraintRule::ProfileDetermined {
        let (free_points, free_radii) = profile_freedom(&sketch, &diagnostics);
        if !free_points.is_empty() || !free_radii.is_empty() {
            let mut diagnosis = SketchDiagnosis::of(&diagnostics);
            diagnosis
                .free
                .retain(|freedom| is_profile_entity(&sketch, freedom.entity, &free_points));
            return Err(failed(SketchFailure::UnderDetermined {
                free_points,
                free_radii,
                diagnostics,
                diagnosis,
            }));
        }
    }
    let profiles = match sketch.profiles() {
        Ok(profiles) if profiles.is_empty() => {
            return Err(failed(SketchFailure::NoProfile));
        }
        Ok(profiles) => profiles,
        Err(error) => {
            return Err(failed(SketchFailure::Profile { error, diagnostics }));
        }
    };
    // Features sweep lines, arcs, and circles.
    let segments = profiles
        .iter()
        .flat_map(|p| std::iter::once(&p.outer).chain(&p.holes))
        .flat_map(|l| &l.segments);
    for source in segments.map(segment_source) {
        if !matches!(
            source,
            ProfileSource::Line(_) | ProfileSource::Arc(_) | ProfileSource::Circle(_)
        ) {
            let error = ProfileError::Unsupported { source };
            return Err(failed(SketchFailure::Profile { error, diagnostics }));
        }
    }
    Ok(SolvedSketch {
        frame,
        sketch,
        profiles,
        diagnostics,
    })
}

/// Whether a free `entity` is profile geometry (for a point: one of the
/// profile's `free_points`).
fn is_profile_entity(sketch: &Sketch, entity: SketchEntity, free_points: &[PointId]) -> bool {
    match entity {
        SketchEntity::Point(point) => free_points.contains(&point),
        SketchEntity::Line(id) => sketch.line(id).is_ok_and(|line| !line.construction),
        SketchEntity::Circle(id) => sketch.circle(id).is_ok_and(|circle| !circle.construction),
        SketchEntity::Arc(id) => sketch.arc(id).is_ok_and(|arc| !arc.construction),
        SketchEntity::Ellipse(id) => sketch.ellipse(id).is_ok_and(|e| !e.construction),
        SketchEntity::EllipticArc(id) => sketch.elliptic_arc(id).is_ok_and(|a| !a.construction),
        SketchEntity::Spline(id) => sketch.spline(id).is_ok_and(|s| !s.construction),
    }
}

/// Free points and radii of non-construction geometry, in id order.
fn profile_freedom(
    sketch: &Sketch,
    diagnostics: &Diagnostics,
) -> (Vec<PointId>, Vec<ksketch::CircleId>) {
    let mut used: Vec<PointId> = Vec::new();
    for (_, line) in sketch.lines().filter(|(_, l)| !l.construction) {
        used.extend([line.start, line.end]);
    }
    for (_, arc) in sketch.arcs().filter(|(_, a)| !a.construction) {
        used.extend([arc.center, arc.start, arc.end]);
    }
    let circles: Vec<ksketch::CircleId> = sketch
        .circles()
        .filter(|(_, c)| !c.construction)
        .map(|(id, circle)| {
            used.push(circle.center);
            id
        })
        .collect();
    let free_points = diagnostics
        .points
        .iter()
        .filter(|(id, freedom)| *freedom == PointFreedom::Free && used.contains(id))
        .map(|(id, _)| *id)
        .collect();
    let free_radii = diagnostics
        .circles
        .iter()
        .filter(|(id, freedom)| *freedom == PointFreedom::Free && circles.contains(id))
        .map(|(id, _)| *id)
        .collect();
    (free_points, free_radii)
}

/// The profiles `selection` picks, in sketch order; `None` when a
/// [`ProfileSelection::Containing`] entity is in no outer loop.
pub(crate) fn select(
    profiles: &[SketchRegion],
    selection: ProfileSelection,
) -> Option<Vec<&SketchRegion>> {
    match selection {
        ProfileSelection::All => Some(profiles.iter().collect()),
        ProfileSelection::Containing(entity) => profiles
            .iter()
            .find(|profile| {
                profile
                    .outer
                    .segments
                    .iter()
                    .any(|segment| segment_source(segment) == entity)
            })
            .map(|profile| vec![profile]),
    }
}

/// Sketch entity of one profile segment.
pub(crate) fn segment_source(segment: &ksketch::ProfileSegment) -> ProfileSource {
    segment.source()
}
