//! Edits of a sketch in a document: `ksketch`'s split, trim, extend, offset
//! and drag, with the bindings, measures and profile selections around it.
//!
//! What an edit makes is ordinary geometry with ordinary constraints, so a
//! document holds it like anything drawn by hand. Each edit works on a copy
//! and is all or nothing. It is refused if it would take a constraint a
//! binding drives, or a dimension a measure reads.
//!
//! Places and distances refer to the *stored* coordinates. After changes of
//! parameters these are not where the regenerated sketch shows its geometry;
//! [`SketchDef::settle`] stores that solution first.

use core::fmt;

use ksketch::{
    ConstraintId, CurveEdit, CurveEnd, DragOutcome, DragReport, OffsetLoop, PointId, ProfileSource,
    SketchError, SolveOptions, SplitAt,
};

use super::{
    ProfileSelection, SketchDef, SketchFailure, SolveError, bound, offsets_keep_direction, solved,
};
use crate::expr::{EvalError, Expr, ExprError, Scope};

/// Why a sketch in a document was not edited. It is as it was before.
#[derive(Debug, Clone, PartialEq)]
pub enum SketchEditError {
    /// The sketcher refused.
    Sketch(SketchError),
    /// The edit takes the constraint this expression drives.
    BindingLost {
        /// The driven constraint.
        constraint: ConstraintId,
        /// The expression bound to it.
        value: Expr,
    },
    /// The edit takes the dimension the named measure reads.
    MeasureLost {
        /// Name of the measure.
        name: String,
    },
    /// A bound expression, or the distance, has no value.
    Expression {
        /// The expression.
        value: Expr,
        /// Evaluation error.
        error: EvalError,
    },
    /// The distance cannot be written with the other sign.
    Distance(ExprError),
    /// The sketch does not take its bound values or does not solve.
    Failed(Box<SketchFailure>),
}

impl fmt::Display for SketchEditError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for SketchEditError {}

impl From<SketchError> for SketchEditError {
    fn from(error: SketchError) -> Self {
        SketchEditError::Sketch(error)
    }
}

impl From<SolveError> for SketchEditError {
    fn from(error: SolveError) -> Self {
        match error {
            SolveError::Expression(value, error) => SketchEditError::Expression { value, error },
            SolveError::Sketch(failure) => SketchEditError::Failed(failure),
        }
    }
}

impl SketchDef {
    /// Store the solution at the parameter values in `scope`: the bound
    /// dimensions and the coordinates a regeneration shows.
    pub fn settle(&mut self, scope: &Scope) -> Result<(), SketchEditError> {
        let mut sketch = bound(self, scope)?;
        solved(&mut sketch)?;
        offsets_keep_direction(&self.sketch, &sketch)?;
        self.sketch = sketch;
        Ok(())
    }

    /// Split a curve ([`ksketch::Sketch::split`]).
    pub fn split(
        &mut self,
        curve: ProfileSource,
        at: &[SplitAt],
    ) -> Result<CurveEdit, SketchEditError> {
        self.edited(|def| Ok(def.sketch.split(curve, at)?))
    }

    /// Remove the piece of a curve around `pick` ([`ksketch::Sketch::trim`]).
    pub fn trim(
        &mut self,
        curve: ProfileSource,
        pick: [f64; 2],
        cutters: Option<&[ProfileSource]>,
    ) -> Result<CurveEdit, SketchEditError> {
        self.edited(|def| Ok(def.sketch.trim(curve, pick, cutters)?))
    }

    /// Lengthen a curve to the next one ([`ksketch::Sketch::extend`]).
    pub fn extend(
        &mut self,
        curve: ProfileSource,
        end: CurveEnd,
        targets: Option<&[ProfileSource]>,
    ) -> Result<CurveEdit, SketchEditError> {
        self.edited(|def| Ok(def.sketch.extend(curve, end, targets)?))
    }

    /// Offset a chain by the value of `distance` in `scope`
    /// ([`ksketch::Sketch::offset_loops`]) and bind every loop to it.
    ///
    /// The loops are those of that value. Another one moves them and does not
    /// make, part or join any. One that turns a loop inside out fails the
    /// sketch ([`SketchFailure::OffsetReversed`]). One at which a new offset
    /// would join loops, or have more of them, is not noticed: each loop is
    /// at the distance still.
    pub fn offset_loops(
        &mut self,
        chain: &[ProfileSource],
        distance: &Expr,
        scope: &Scope,
    ) -> Result<Vec<OffsetLoop>, SketchEditError> {
        let value = (distance.eval(scope)).map_err(|error| SketchEditError::Expression {
            value: distance.clone(),
            error,
        })?;
        self.edited(|def| {
            let loops = def.sketch.offset_loops(chain, value)?;
            for part in &loops {
                def.bind_chain(&part.chain, distance)
                    .map_err(SketchEditError::Distance)?;
            }
            Ok(loops)
        })
    }

    /// Move points toward places at the parameter values in `scope`
    /// ([`ksketch::Sketch::drag_points`]) and store where everything ends.
    /// A drag that stops on the way is no error; after
    /// [`DragOutcome::Unsolved`] nothing has changed, and the report has the
    /// cause.
    pub fn drag_points(
        &mut self,
        targets: &[(PointId, [f64; 2])],
        scope: &Scope,
    ) -> Result<DragReport, SketchEditError> {
        let mut sketch = bound(self, scope)?;
        let report = sketch.drag_points(targets, &SolveOptions::default())?;
        if !matches!(report.outcome, DragOutcome::Unsolved(_)) {
            self.sketch = sketch;
        }
        Ok(report)
    }

    /// Apply `edit` to a copy and keep that if nothing the document refers
    /// to is gone.
    fn edited<T>(
        &mut self,
        edit: impl FnOnce(&mut SketchDef) -> Result<T, SketchEditError>,
    ) -> Result<T, SketchEditError> {
        let mut next = self.clone();
        let out = edit(&mut next)?;
        for binding in &next.bindings {
            // One that was dangling before is no loss.
            if self.sketch.any_constraint(binding.constraint).is_ok()
                && next.sketch.any_constraint(binding.constraint).is_err()
            {
                return Err(SketchEditError::BindingLost {
                    constraint: binding.constraint,
                    value: binding.value.clone(),
                });
            }
        }
        for measure in &next.measures {
            if self.sketch.driven_dimension(measure.dimension).is_ok()
                && next.sketch.driven_dimension(measure.dimension).is_err()
            {
                return Err(SketchEditError::MeasureLost {
                    name: measure.name.clone(),
                });
            }
        }
        *self = next;
        Ok(out)
    }
}

impl ProfileSelection {
    /// What this selection can become after `edit` of `curve`, first what
    /// keeps the curve's id if anything does. A selection by another curve,
    /// or of everything, stays. A circle or an ellipse has no piece with its
    /// id, so a selection by it must be replaced by one of these.
    pub fn after(self, curve: ProfileSource, edit: &CurveEdit) -> Vec<ProfileSelection> {
        match self {
            ProfileSelection::Containing(source) if source == curve => (edit.pieces.iter())
                .map(|&piece| ProfileSelection::Containing(piece))
                .collect(),
            other => vec![other],
        }
    }
}

#[cfg(test)]
mod tests {
    use ksketch::{Constraint, Sketch};

    use super::*;
    use crate::feature::Placement;

    /// No edit of the sketcher takes a dimension today, so the guard is
    /// shown one that does.
    #[test]
    fn an_edit_that_takes_what_the_document_uses_changes_nothing() {
        let mut s = Sketch::new();
        let [a, b] = [0.0, 1.0].map(|x| s.add_point(x, 0.0).expect("point"));
        let line = s.add_line(a, b, false).expect("line");
        let mut def = SketchDef::new(Placement::world(), s);
        let length = Constraint::Length { line, value: 1.0 };
        let value = Expr::parse("L").expect("expression");
        let bound = def.add_dimension(length, value.clone()).expect("length");
        let read = def.add_measure("run", length).expect("measure");
        let before = def.clone();
        let lost = def.edited(|def| Ok(def.sketch.remove_any_constraint(bound).map(drop)?));
        let constraint = bound;
        let expected = SketchEditError::BindingLost { constraint, value };
        assert_eq!(lost, Err(expected));
        assert_eq!(def, before);
        let lost = def.edited(|def| Ok(def.sketch.remove_driven_dimension(read).map(drop)?));
        let name = "run".to_owned();
        assert_eq!(lost, Err(SketchEditError::MeasureLost { name }));
        assert_eq!(def, before);
    }
}
