//! Driven (reference) dimensions: values read off the geometry.
//!
//! A driven dimension names the same geometry as a dimensional constraint
//! but adds no equation, so it never over-constrains a sketch; its value is
//! computed from the current coordinates on request.

use core::f64::consts::PI;

use kcore::math::atan2;

use crate::constraint::{AnyConstraint, Constraint, ExtendedConstraint, ValueRange};
use crate::entity::CurveId;
use crate::error::SketchError;
use crate::id::{ConstraintId, DrivenId, EllipseId, LineId, PointId};
use crate::sketch::Sketch;

type V = [f64; 2];

fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1]]
}

fn cross(a: V, b: V) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn norm(a: V) -> f64 {
    dot(a, a).sqrt()
}

/// Counter-clockwise angle from `a` to `b` in `[0, 2π)`.
fn turn(a: V, b: V) -> f64 {
    let t = atan2(cross(a, b), dot(a, b));
    if t < 0.0 { t + 2.0 * PI } else { t }
}

impl Sketch {
    /// The value a dimensional constraint would have at the current
    /// coordinates (the value it stores is ignored). Angles are in
    /// `[0, 2π)`. Refused for a constraint without a dimension
    /// ([`SketchError::NotDimensional`] names the next constraint id) and
    /// for degenerate geometry (a direction of a zero-length line).
    pub fn measure(&self, dimension: impl Into<AnyConstraint>) -> Result<f64, SketchError> {
        let dimension = dimension.into();
        self.validate_driven(&dimension)?;
        let value = match dimension {
            AnyConstraint::Base(c) => self.measure_base(&c)?,
            AnyConstraint::Extended(c) => self.measure_extended(&c)?,
        };
        let value = value.ok_or_else(|| self.not_dimensional())?;
        if value.is_finite() {
            Ok(value)
        } else {
            Err(SketchError::InvalidValue { value })
        }
    }

    fn not_dimensional(&self) -> SketchError {
        SketchError::NotDimensional(ConstraintId::from_raw(self.constraints.next_raw()))
    }

    fn at(&self, p: PointId) -> Result<V, SketchError> {
        self.point(p).map(|p| [p.x, p.y])
    }

    fn ends(&self, l: LineId) -> Result<(V, V), SketchError> {
        let line = self.line(l)?;
        let a = self.at(line.start)?;
        Ok((a, sub(self.at(line.end)?, a)))
    }

    fn offset(&self, p: PointId, l: LineId) -> Result<f64, SketchError> {
        let (a, d) = self.ends(l)?;
        Ok(cross(d, sub(self.at(p)?, a)) / norm(d))
    }

    fn arc_sweep(&self, arc: crate::ArcId) -> Result<f64, SketchError> {
        let arc = self.arc(arc)?;
        let c = self.at(arc.center)?;
        let t = turn(sub(self.at(arc.start)?, c), sub(self.at(arc.end)?, c));
        Ok(if t > 0.0 { t } else { 2.0 * PI })
    }

    fn semi_axis(&self, e: EllipseId) -> Result<f64, SketchError> {
        let e = self.ellipse(e)?;
        Ok(norm(sub(self.at(e.vertex)?, self.at(e.center)?)))
    }

    fn measure_base(&self, c: &Constraint) -> Result<Option<f64>, SketchError> {
        use Constraint as K;
        Ok(Some(match *c {
            K::Distance { a, b, .. } => norm(sub(self.at(a)?, self.at(b)?)),
            K::DistancePointLine { point, line, .. } => self.offset(point, line)?.abs(),
            K::HorizontalDistance { a, b, .. } => self.at(b)?[0] - self.at(a)?[0],
            K::VerticalDistance { a, b, .. } => self.at(b)?[1] - self.at(a)?[1],
            K::Length { line, .. } => norm(self.ends(line)?.1),
            K::Angle { a, b, .. } => self.angle(self.ends(a)?.1, self.ends(b)?.1),
            K::Radius { curve, .. } => self.curve_radius(curve)?,
            K::Diameter { curve, .. } => 2.0 * self.curve_radius(curve)?,
            _ => return Ok(None),
        }))
    }

    /// [`turn`], or NaN where a direction is undefined.
    fn angle(&self, a: V, b: V) -> f64 {
        if norm(a) > 0.0 && norm(b) > 0.0 {
            turn(a, b)
        } else {
            f64::NAN
        }
    }

    fn measure_extended(&self, c: &ExtendedConstraint) -> Result<Option<f64>, SketchError> {
        use ExtendedConstraint as X;
        Ok(Some(match *c {
            X::ArcLength { arc, .. } => {
                self.arc_sweep(arc)? * self.curve_radius(CurveId::Arc(arc))?
            }
            X::ArcSweep { arc, .. } => self.arc_sweep(arc)?,
            X::Direction { line, .. } => self.angle([1.0, 0.0], self.ends(line)?.1),
            X::SignedDistancePointLine { point, line, .. } => self.offset(point, line)?,
            X::ParallelOffset { a, b, .. } => self.offset(self.line(b)?.start, a)?,
            X::RadiusOffset { a, b, .. } => self.curve_radius(b)? - self.curve_radius(a)?,
            X::Rotated {
                center,
                point,
                image,
                ..
            } => {
                let c = self.at(center)?;
                self.angle(sub(self.at(point)?, c), sub(self.at(image)?, c))
            }
            X::SemiAxis { ellipse, .. } => self.semi_axis(ellipse)?,
            X::MinorSemiAxis { ellipse, .. } => self.ellipse(ellipse)?.minor,
            _ => return Ok(None),
        }))
    }

    /// A driven dimension needs live references and a dimensional kind; its
    /// stored value is unused but must be admissible, so that it can be
    /// turned into a driving one unchanged.
    pub(crate) fn validate_driven(&self, c: &AnyConstraint) -> Result<(), SketchError> {
        match c.value_range() {
            None => Err(self.not_dimensional()),
            Some(ValueRange::Finite) => self.validate_constraint(c),
            Some(_) => self.validate_constraint(&c.with_dimension(1.0).unwrap_or(*c)),
        }
    }

    /// Adds a driven dimension: it reports the value the given dimensional
    /// constraint would have and constrains nothing.
    pub fn add_driven_dimension(
        &mut self,
        dimension: impl Into<AnyConstraint>,
    ) -> Result<DrivenId, SketchError> {
        let dimension = dimension.into();
        self.validate_driven(&dimension)?;
        self.driven
            .insert(dimension)
            .ok_or(SketchError::IdSpaceExhausted)
    }

    /// The current value of a driven dimension.
    pub fn driven_value(&self, id: DrivenId) -> Result<f64, SketchError> {
        self.measure(self.driven_dimension(id)?)
    }

    /// What a driven dimension measures.
    pub fn driven_dimension(&self, id: DrivenId) -> Result<AnyConstraint, SketchError> {
        self.driven
            .get(id)
            .copied()
            .ok_or(SketchError::UnknownDriven(id))
    }

    /// Live driven dimensions in id order.
    pub fn driven_dimensions(&self) -> impl Iterator<Item = (DrivenId, AnyConstraint)> + '_ {
        self.driven.iter().map(|(id, c)| (id, *c))
    }

    /// Removes a driven dimension.
    pub fn remove_driven_dimension(&mut self, id: DrivenId) -> Result<AnyConstraint, SketchError> {
        self.driven.remove(id).ok_or(SketchError::UnknownDriven(id))
    }

    /// Turns a driven dimension into a driving one at its current value.
    pub fn drive(&mut self, id: DrivenId) -> Result<ConstraintId, SketchError> {
        let value = self.driven_value(id)?;
        let dimension = self
            .driven_dimension(id)?
            .with_dimension(value)
            .ok_or_else(|| self.not_dimensional())?;
        let constraint = self.add_any_constraint(dimension)?;
        self.driven.remove(id);
        Ok(constraint)
    }
}
