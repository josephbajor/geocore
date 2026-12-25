//! Point patterns, expressed as chains of ordinary constraints so that they
//! are solved, diagnosed, and removed like any other.

use core::f64::consts::PI;

use crate::constraint::{AnyConstraint, ExtendedConstraint};
use crate::error::SketchError;
use crate::id::{ConstraintId, PointId};
use crate::sketch::Sketch;

impl Sketch {
    /// Adds every constraint or none.
    pub(crate) fn add_all(
        &mut self,
        constraints: &[AnyConstraint],
    ) -> Result<Vec<ConstraintId>, SketchError> {
        for c in constraints {
            self.validate_constraint(c)?;
        }
        let mut ids = Vec::with_capacity(constraints.len());
        for c in constraints {
            match self.add_any_constraint(*c) {
                Ok(id) => ids.push(id),
                Err(e) => {
                    for id in ids {
                        self.constraints.remove(id);
                    }
                    return Err(e);
                }
            }
        }
        Ok(ids)
    }

    /// Spaces `points` equally around `center`, counter-clockwise in the
    /// given order: each is the previous one turned by a full turn over
    /// their number ([`ExtendedConstraint::Rotated`]). The radius and the
    /// first point's direction stay free. Fewer than two points need no
    /// constraint.
    pub fn space_on_circle(
        &mut self,
        center: PointId,
        points: &[PointId],
    ) -> Result<Vec<ConstraintId>, SketchError> {
        let value = 2.0 * PI / points.len().max(1) as f64;
        let steps: Vec<AnyConstraint> = points
            .windows(2)
            .filter_map(|w| match *w {
                [point, image] => Some(
                    ExtendedConstraint::Rotated {
                        center,
                        point,
                        image,
                        value,
                    }
                    .into(),
                ),
                _ => None,
            })
            .collect();
        self.add_all(&steps)
    }

    /// Spaces `points` equally along a straight line, in the given order
    /// ([`ExtendedConstraint::EqualOffset`] between consecutive steps). The
    /// first two points stay free. Fewer than three points need no
    /// constraint.
    pub fn space_evenly(&mut self, points: &[PointId]) -> Result<Vec<ConstraintId>, SketchError> {
        let steps: Vec<AnyConstraint> = points
            .windows(3)
            .filter_map(|w| match *w {
                [a, b, c] => Some(ExtendedConstraint::EqualOffset { a, b, c: b, d: c }.into()),
                _ => None,
            })
            .collect();
        self.add_all(&steps)
    }
}
