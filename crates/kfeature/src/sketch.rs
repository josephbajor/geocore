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

mod edits;

use std::collections::BTreeSet;

pub use edits::SketchEditError;

use ksketch::{
    AnyConstraint, BranchFlip, Chamfer, ConstraintId, Dependency, Diagnostics, DrivenId, EllipseId,
    EntityFreedom, ExtendedConstraint, LineId, OffsetChain, PointFreedom, PointId,
    Profile as SketchRegion, ProfileError, ProfileSource, Sketch, SketchEntity, SketchError,
    SolveOptions, SolveReport, SolveStatus,
};

use crate::expr::{Expr, ExprError, Scope};
use crate::failure::InputError;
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

/// A driven dimension of a sketch under a name later features can use.
///
/// The name stands in expressions like a parameter's. Its value is read off
/// the solved sketch, so it exists only behind the sketch in history: a
/// later feature's expression may use it, the sketch's own bindings, earlier
/// features and parameters may not. A feature is rebuilt when a measured
/// value it uses changes, and only then.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SketchMeasure {
    /// Identifier, distinct from every parameter and every other measure.
    pub name: String,
    /// The driven dimension that is read.
    pub dimension: DrivenId,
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

/// What a sketch is drawn for.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SketchPurpose {
    /// Closed profiles; a sketch without one, or with an open or branching
    /// chain, fails.
    #[default]
    Profiles,
    /// Points and open paths for patterns, holes and ribs. Its geometry need
    /// not close, and no profile can be taken from it.
    Layout,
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
    /// Driven dimensions that later features can use by name.
    pub measures: Vec<SketchMeasure>,
    /// What the sketch is drawn for.
    pub purpose: SketchPurpose,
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
            measures: Vec::new(),
            purpose: SketchPurpose::default(),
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

    /// Bind every dimension an offset chain created, each with the sign it
    /// carries the distance with, so that `distance` drives the whole chain.
    pub fn bind_chain(&mut self, chain: &OffsetChain, distance: &Expr) -> Result<(), ExprError> {
        let negated = distance.negated()?;
        self.bindings
            .extend(chain.dimensions.iter().map(|(constraint, sign)| {
                let value = if *sign < 0.0 { &negated } else { distance };
                DimensionBinding {
                    constraint: *constraint,
                    value: value.clone(),
                }
            }));
        Ok(())
    }

    /// Bind the setbacks of a chamfer, in the order of its segments.
    pub fn bind_chamfer(&mut self, chamfer: &Chamfer, setbacks: [Expr; 2]) {
        let pairs = chamfer.setbacks.into_iter().zip(setbacks);
        self.bindings
            .extend(pairs.map(|(constraint, value)| DimensionBinding { constraint, value }));
    }

    /// Measure `dimension` (its stored value is unused) as a driven
    /// dimension that later features use as `name`. The name is checked by
    /// [`crate::Document::check`].
    pub fn add_measure(
        &mut self,
        name: &str,
        dimension: impl Into<AnyConstraint>,
    ) -> Result<DrivenId, SketchError> {
        let dimension = self.sketch.add_driven_dimension(dimension)?;
        self.measures.push(SketchMeasure {
            name: name.to_owned(),
            dimension,
        });
        Ok(dimension)
    }

    /// Add a dimension binding.
    pub fn bind(mut self, constraint: ConstraintId, value: Expr) -> SketchDef {
        self.bindings.push(DimensionBinding { constraint, value });
        self
    }

    /// The sketch as one for points and open paths
    /// ([`SketchPurpose::Layout`]).
    pub fn for_layout(mut self) -> SketchDef {
        self.purpose = SketchPurpose::Layout;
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
    /// What would have changed branch for the constraints to hold: the side
    /// a tangency lies on, the way an arc runs, a triangle's turn. Not empty
    /// when an edit was refused because the sketch would have flipped, even
    /// though a solution exists on the other branch.
    pub flips: Vec<BranchFlip>,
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
            flips: Vec::new(),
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
    /// The solver did not converge, or stopped where the sketch would have
    /// flipped ([`SketchDiagnosis::flips`]); the report carries the
    /// diagnosis (conflicting and redundant constraints, freedom).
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
        /// Ellipses of profile geometry whose second semi-axis can still
        /// change.
        free_axes: Vec<EllipseId>,
        /// Diagnosis at the solution.
        diagnostics: Diagnostics,
        /// Free profile entities with their remaining freedom, and
        /// redundant constraints.
        diagnosis: SketchDiagnosis,
    },
    /// A named measure could not be read off the solved sketch.
    Measure {
        /// Name of the measure.
        name: String,
        /// The sketch's refusal.
        error: SketchError,
    },
    /// Closed profiles could not be extracted (open chain, branching,
    /// crossing, degenerate entity).
    Profile {
        /// Extraction refusal.
        error: ProfileError,
        /// Diagnosis at the solution.
        diagnostics: Diagnostics,
    },
    /// The parallel of a line has shrunk to nothing and beyond: at this
    /// distance the outline it is part of is not there any more.
    OffsetReversed {
        /// The parallel offset.
        constraint: ConstraintId,
        /// The line at the distance.
        line: LineId,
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
            | SketchFailure::Measure { .. }
            | SketchFailure::OffsetReversed { .. }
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
    /// Values of the named measures, in the order of
    /// [`SketchDef::measures`].
    pub measures: Vec<(String, f64)>,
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

/// The stored sketch with the values of its bindings.
fn bound(def: &SketchDef, scope: &Scope) -> Result<Sketch, SolveError> {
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
    Ok(sketch)
}

/// Solve from the coordinates `sketch` has.
fn solved(sketch: &mut Sketch) -> Result<Diagnostics, SolveError> {
    let options = SolveOptions::default();
    let report = sketch.solve(&options);
    match (&report.status, &report.diagnostics) {
        (SolveStatus::Solved, Some(diagnostics)) => Ok(diagnostics.clone()),
        _ => {
            let mut diagnosis = match &report.diagnostics {
                Some(diagnostics) => SketchDiagnosis::of(diagnostics),
                None => sketch
                    .diagnose(&options)
                    .map(|diagnostics| SketchDiagnosis::of(&diagnostics))
                    .unwrap_or_default(),
            };
            diagnosis.flips.clone_from(&report.flips);
            Err(failed(SketchFailure::NotSolved { report, diagnosis }))
        }
    }
}

/// Refuse a solution in which the parallel of a line runs against it where it
/// ran along it as stored, or the other way round: its length went through
/// nothing, and an outline of such lines is inside out.
fn offsets_keep_direction(stored: &Sketch, solved: &Sketch) -> Result<(), SolveError> {
    for (constraint, c) in stored.extended_constraints() {
        let ExtendedConstraint::ParallelOffset { a, b, .. } = c else {
            continue;
        };
        let along = |s: &Sketch| {
            let run = |line| {
                let line = s.line(line).ok()?;
                let (p, q) = (s.point(line.start).ok()?, s.point(line.end).ok()?);
                Some([q.x - p.x, q.y - p.y])
            };
            let ([ax, ay], [bx, by]) = (run(a)?, run(b)?);
            Some(ax * bx + ay * by > 0.0)
        };
        if along(stored) != along(solved) {
            return Err(failed(SketchFailure::OffsetReversed {
                constraint,
                line: b,
            }));
        }
    }
    Ok(())
}

/// Solve `def` with parameters `scope` in `frame`.
pub(crate) fn solve(
    def: &SketchDef,
    scope: &Scope,
    frame: kernel::Frame,
) -> Result<SolvedSketch, SolveError> {
    let mut sketch = bound(def, scope)?;
    let diagnostics = solved(&mut sketch)?;
    offsets_keep_direction(&def.sketch, &sketch)?;
    if def.rule == ConstraintRule::ProfileDetermined {
        let free = profile_freedom(&sketch, &diagnostics);
        if free != FreeProfile::default() {
            let mut diagnosis = SketchDiagnosis::of(&diagnostics);
            diagnosis
                .free
                .retain(|freedom| is_profile_entity(&sketch, freedom.entity, &free));
            return Err(failed(SketchFailure::UnderDetermined {
                free_points: free.points,
                free_radii: free.radii,
                free_axes: free.axes,
                diagnostics,
                diagnosis,
            }));
        }
    }
    let measures = (def.measures.iter())
        .map(|measure| match sketch.driven_value(measure.dimension) {
            Ok(value) => Ok((measure.name.clone(), value)),
            Err(error) => Err(failed(SketchFailure::Measure {
                name: measure.name.clone(),
                error,
            })),
        })
        .collect::<Result<_, _>>()?;
    let extracted = match def.purpose {
        SketchPurpose::Layout => None,
        SketchPurpose::Profiles => Some(sketch.profiles()),
    };
    let profiles = match extracted.unwrap_or(Ok(Vec::new())) {
        Ok(profiles) if def.purpose == SketchPurpose::Layout => profiles,
        Ok(profiles) if profiles.is_empty() => {
            return Err(failed(SketchFailure::NoProfile));
        }
        Ok(profiles) => profiles,
        Err(error) => {
            return Err(failed(SketchFailure::Profile { error, diagnostics }));
        }
    };
    Ok(SolvedSketch {
        frame,
        sketch,
        profiles,
        diagnostics,
        measures,
    })
}

/// What of the profile geometry can still move, in id order.
#[derive(Debug, Default, PartialEq)]
struct FreeProfile {
    points: Vec<PointId>,
    radii: Vec<ksketch::CircleId>,
    axes: Vec<EllipseId>,
}

/// Whether a free `entity` is profile geometry: for a point or an ellipse,
/// one that profile geometry stands on and that is `free`.
fn is_profile_entity(sketch: &Sketch, entity: SketchEntity, free: &FreeProfile) -> bool {
    match entity {
        SketchEntity::Point(point) => free.points.contains(&point),
        SketchEntity::Line(id) => sketch.line(id).is_ok_and(|line| !line.construction),
        SketchEntity::Circle(id) => sketch.circle(id).is_ok_and(|circle| !circle.construction),
        SketchEntity::Arc(id) => sketch.arc(id).is_ok_and(|arc| !arc.construction),
        SketchEntity::Ellipse(id) => {
            free.axes.contains(&id) || sketch.ellipse(id).is_ok_and(|e| !e.construction)
        }
        SketchEntity::EllipticArc(id) => sketch.elliptic_arc(id).is_ok_and(|a| !a.construction),
        SketchEntity::Spline(id) => sketch.spline(id).is_ok_and(|s| !s.construction),
    }
}

/// Free points, radii and semi-axes that non-construction geometry stands
/// on. The ellipse carrying a profile arc counts even when it is
/// construction geometry itself.
fn profile_freedom(sketch: &Sketch, diagnostics: &Diagnostics) -> FreeProfile {
    let mut used: BTreeSet<PointId> = BTreeSet::new();
    let mut circles = BTreeSet::new();
    let mut ellipses = BTreeSet::new();
    for (_, line) in sketch.lines().filter(|(_, l)| !l.construction) {
        used.extend([line.start, line.end]);
    }
    for (_, arc) in sketch.arcs().filter(|(_, a)| !a.construction) {
        used.extend([arc.center, arc.start, arc.end]);
    }
    for (id, circle) in sketch.circles().filter(|(_, c)| !c.construction) {
        used.insert(circle.center);
        circles.insert(id);
    }
    for (_, arc) in sketch.elliptic_arcs().filter(|(_, a)| !a.construction) {
        used.extend([arc.start, arc.end]);
        ellipses.insert(arc.ellipse);
    }
    for (id, ellipse) in sketch.ellipses() {
        if !ellipse.construction {
            ellipses.insert(id);
        }
        if ellipses.contains(&id) {
            used.extend([ellipse.center, ellipse.vertex]);
        }
    }
    for (_, spline) in sketch.splines().filter(|(_, s)| !s.construction) {
        used.extend(spline.points.iter().chain(&spline.start_handle));
        used.extend(&spline.end_handle);
    }
    fn free<T: Ord + Copy>(all: &[(T, PointFreedom)], used: &BTreeSet<T>) -> Vec<T> {
        all.iter()
            .filter(|(id, freedom)| *freedom == PointFreedom::Free && used.contains(id))
            .map(|(id, _)| *id)
            .collect()
    }
    FreeProfile {
        points: free(&diagnostics.points, &used),
        radii: free(&diagnostics.circles, &circles),
        axes: free(&diagnostics.ellipses, &ellipses),
    }
}

/// Where `point` is in a solved sketch. Unless the sketch may be
/// under-constrained it has to be determined: a point that no profile
/// stands on is not checked when the sketch is solved.
pub(crate) fn position(
    solved: &SolvedSketch,
    rule: ConstraintRule,
    point: PointId,
) -> Result<[f64; 2], InputError> {
    let at = (solved.sketch.point(point)).map_err(|_| InputError::PointNotInSketch(point))?;
    let freedom = solved.diagnostics.points.iter();
    let free = freedom
        .filter(|(id, _)| *id == point)
        .any(|(_, freedom)| *freedom == PointFreedom::Free);
    if free && rule == ConstraintRule::ProfileDetermined {
        return Err(InputError::SketchPointFree(point));
    }
    Ok([at.x, at.y])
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
