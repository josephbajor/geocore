//! The sketch model: entity and constraint tables, editing, read access, and
//! exact reconstruction through [`SketchSnapshot`].

use crate::constraint::{AnyConstraint, Constraint, ExtendedConstraint};
use crate::entity::{
    Arc, Circle, CurveId, Ellipse, EllipticArc, Line, MAX_SPLINE_POINTS, Point, Spline, SplineKind,
};
use crate::error::SketchError;
use crate::id::{
    ArcId, Arena, CircleId, ConstraintId, DrivenId, EllipseId, EllipticArcId, LineId, PointId,
    SplineId,
};
use crate::incidence::Incidence;
use crate::profile::ProfileSource;

/// A 2D parametric sketch.
///
/// Ids are issued per kind in increasing order and never reused, so they
/// stay valid across removal of other entities. All edits are atomic: a
/// refused edit leaves the sketch unchanged.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Sketch {
    pub(crate) points: Arena<Point>,
    pub(crate) lines: Arena<Line>,
    pub(crate) circles: Arena<Circle>,
    pub(crate) arcs: Arena<Arc>,
    pub(crate) constraints: Arena<AnyConstraint>,
    pub(crate) ellipses: Arena<Ellipse>,
    pub(crate) elliptic_arcs: Arena<EllipticArc>,
    pub(crate) splines: Arena<Spline>,
    pub(crate) driven: Arena<AnyConstraint>,
}

/// Plain-data description of a sketch, sufficient to rebuild it exactly
/// (same ids, same values, same future id issuance).
///
/// Each table is in strictly increasing id order. `next_*` is the next id
/// the kind will issue; every listed id must be below it.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SketchSnapshot {
    /// Live points.
    pub points: Vec<(PointId, Point)>,
    /// Live lines.
    pub lines: Vec<(LineId, Line)>,
    /// Live circles.
    pub circles: Vec<(CircleId, Circle)>,
    /// Live arcs.
    pub arcs: Vec<(ArcId, Arc)>,
    /// Live [`Constraint`]s.
    pub constraints: Vec<(ConstraintId, Constraint)>,
    /// Live [`ExtendedConstraint`]s (ids share the constraint id space with
    /// `constraints` and must not repeat any of them).
    pub extended_constraints: Vec<(ConstraintId, ExtendedConstraint)>,
    /// Next point id to issue.
    pub next_point: u32,
    /// Next line id to issue.
    pub next_line: u32,
    /// Next circle id to issue.
    pub next_circle: u32,
    /// Next arc id to issue.
    pub next_arc: u32,
    /// Next constraint id to issue.
    pub next_constraint: u32,
    /// Live ellipses.
    pub ellipses: Vec<(EllipseId, Ellipse)>,
    /// Live elliptical arcs.
    pub elliptic_arcs: Vec<(EllipticArcId, EllipticArc)>,
    /// Live splines.
    pub splines: Vec<(SplineId, Spline)>,
    /// Live driven dimensions (their stored value is not used).
    pub driven: Vec<(DrivenId, AnyConstraint)>,
    /// Next ellipse id to issue.
    pub next_ellipse: u32,
    /// Next elliptical arc id to issue.
    pub next_elliptic_arc: u32,
    /// Next spline id to issue.
    pub next_spline: u32,
    /// Next driven dimension id to issue.
    pub next_driven: u32,
}

fn finite(value: f64) -> Result<f64, SketchError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(SketchError::InvalidValue { value })
    }
}

impl Sketch {
    /// Creates an empty sketch.
    pub fn new() -> Self {
        Self::default()
    }

    // ----- read access -------------------------------------------------

    /// A point by id.
    pub fn point(&self, id: PointId) -> Result<Point, SketchError> {
        self.points
            .get(id)
            .copied()
            .ok_or(SketchError::UnknownPoint(id))
    }

    /// A line by id.
    pub fn line(&self, id: LineId) -> Result<Line, SketchError> {
        self.lines
            .get(id)
            .copied()
            .ok_or(SketchError::UnknownLine(id))
    }

    /// A circle by id.
    pub fn circle(&self, id: CircleId) -> Result<Circle, SketchError> {
        self.circles
            .get(id)
            .copied()
            .ok_or(SketchError::UnknownCircle(id))
    }

    /// An arc by id.
    pub fn arc(&self, id: ArcId) -> Result<Arc, SketchError> {
        self.arcs
            .get(id)
            .copied()
            .ok_or(SketchError::UnknownArc(id))
    }

    /// An ellipse by id.
    pub fn ellipse(&self, id: EllipseId) -> Result<Ellipse, SketchError> {
        self.ellipses
            .get(id)
            .copied()
            .ok_or(SketchError::UnknownEllipse(id))
    }

    /// An elliptical arc by id.
    pub fn elliptic_arc(&self, id: EllipticArcId) -> Result<EllipticArc, SketchError> {
        self.elliptic_arcs
            .get(id)
            .copied()
            .ok_or(SketchError::UnknownEllipticArc(id))
    }

    /// A spline by id.
    pub fn spline(&self, id: SplineId) -> Result<&Spline, SketchError> {
        self.splines.get(id).ok_or(SketchError::UnknownSpline(id))
    }

    /// Live ellipses in id order.
    pub fn ellipses(&self) -> impl Iterator<Item = (EllipseId, Ellipse)> + '_ {
        self.ellipses.iter().map(|(id, e)| (id, *e))
    }

    /// Live elliptical arcs in id order.
    pub fn elliptic_arcs(&self) -> impl Iterator<Item = (EllipticArcId, EllipticArc)> + '_ {
        self.elliptic_arcs.iter().map(|(id, a)| (id, *a))
    }

    /// Live splines in id order.
    pub fn splines(&self) -> impl Iterator<Item = (SplineId, &Spline)> + '_ {
        self.splines.iter()
    }

    /// A [`Constraint`] by id. An [`ExtendedConstraint`] id is refused with
    /// [`SketchError::ExtendedConstraint`]; use [`Self::any_constraint`].
    pub fn constraint(&self, id: ConstraintId) -> Result<Constraint, SketchError> {
        match self.any_constraint(id)? {
            AnyConstraint::Base(c) => Ok(c),
            AnyConstraint::Extended(_) => Err(SketchError::ExtendedConstraint(id)),
        }
    }

    /// Any constraint by id.
    pub fn any_constraint(&self, id: ConstraintId) -> Result<AnyConstraint, SketchError> {
        self.constraints
            .get(id)
            .copied()
            .ok_or(SketchError::UnknownConstraint(id))
    }

    /// An [`ExtendedConstraint`] by id (a base id is refused as unknown).
    pub fn extended_constraint(&self, id: ConstraintId) -> Result<ExtendedConstraint, SketchError> {
        match self.any_constraint(id)? {
            AnyConstraint::Extended(c) => Ok(c),
            AnyConstraint::Base(_) => Err(SketchError::UnknownConstraint(id)),
        }
    }

    /// Live points in id order.
    pub fn points(&self) -> impl Iterator<Item = (PointId, Point)> + '_ {
        self.points.iter().map(|(id, p)| (id, *p))
    }

    /// Live lines in id order.
    pub fn lines(&self) -> impl Iterator<Item = (LineId, Line)> + '_ {
        self.lines.iter().map(|(id, l)| (id, *l))
    }

    /// Live circles in id order.
    pub fn circles(&self) -> impl Iterator<Item = (CircleId, Circle)> + '_ {
        self.circles.iter().map(|(id, c)| (id, *c))
    }

    /// Live arcs in id order.
    pub fn arcs(&self) -> impl Iterator<Item = (ArcId, Arc)> + '_ {
        self.arcs.iter().map(|(id, a)| (id, *a))
    }

    /// Live [`Constraint`]s in id order ([`ExtendedConstraint`]s are listed
    /// by [`Self::extended_constraints`] and [`Self::all_constraints`]).
    pub fn constraints(&self) -> impl Iterator<Item = (ConstraintId, Constraint)> + '_ {
        self.constraints.iter().filter_map(|(id, c)| match c {
            AnyConstraint::Base(c) => Some((id, *c)),
            AnyConstraint::Extended(_) => None,
        })
    }

    /// Live [`ExtendedConstraint`]s in id order.
    pub fn extended_constraints(
        &self,
    ) -> impl Iterator<Item = (ConstraintId, ExtendedConstraint)> + '_ {
        self.constraints.iter().filter_map(|(id, c)| match c {
            AnyConstraint::Extended(c) => Some((id, *c)),
            AnyConstraint::Base(_) => None,
        })
    }

    /// Every live constraint in id order.
    pub fn all_constraints(&self) -> impl Iterator<Item = (ConstraintId, AnyConstraint)> + '_ {
        self.constraints.iter().map(|(id, c)| (id, *c))
    }

    /// Current radius of a circle, or `|start - center|` of an arc.
    pub fn curve_radius(&self, curve: CurveId) -> Result<f64, SketchError> {
        match curve {
            CurveId::Circle(id) => Ok(self.circle(id)?.radius),
            CurveId::Arc(id) => {
                let arc = self.arc(id)?;
                let c = self.point(arc.center)?;
                let s = self.point(arc.start)?;
                let (dx, dy) = (s.x - c.x, s.y - c.y);
                Ok((dx * dx + dy * dy).sqrt())
            }
        }
    }

    /// Number of solver unknowns: two per point plus one per circle and per
    /// ellipse.
    pub fn unknown_count(&self) -> usize {
        2 * self.points.len_live() + self.circles.len_live() + self.ellipses.len_live()
    }

    // ----- validation --------------------------------------------------

    fn check_point(&self, id: PointId) -> Result<(), SketchError> {
        self.point(id).map(|_| ())
    }

    fn check_curve(&self, curve: CurveId) -> Result<(), SketchError> {
        match curve {
            CurveId::Circle(id) => self.circle(id).map(|_| ()),
            CurveId::Arc(id) => self.arc(id).map(|_| ()),
        }
    }

    fn validate_line(&self, line: &Line) -> Result<(), SketchError> {
        self.check_point(line.start)?;
        self.check_point(line.end)?;
        if line.start == line.end {
            return Err(SketchError::DegenerateReference);
        }
        Ok(())
    }

    fn validate_circle(&self, circle: &Circle) -> Result<(), SketchError> {
        self.check_point(circle.center)?;
        if !(circle.radius.is_finite() && circle.radius > 0.0) {
            return Err(SketchError::InvalidValue {
                value: circle.radius,
            });
        }
        Ok(())
    }

    fn validate_arc(&self, arc: &Arc) -> Result<(), SketchError> {
        self.check_point(arc.center)?;
        self.check_point(arc.start)?;
        self.check_point(arc.end)?;
        if arc.center == arc.start || arc.center == arc.end || arc.start == arc.end {
            return Err(SketchError::DegenerateReference);
        }
        Ok(())
    }

    fn validate_ellipse(&self, e: &Ellipse) -> Result<(), SketchError> {
        self.check_point(e.center)?;
        self.check_point(e.vertex)?;
        if e.center == e.vertex {
            return Err(SketchError::DegenerateReference);
        }
        if !(e.minor.is_finite() && e.minor > 0.0) {
            return Err(SketchError::InvalidValue { value: e.minor });
        }
        Ok(())
    }

    fn validate_elliptic_arc(&self, a: &EllipticArc) -> Result<(), SketchError> {
        let e = self.ellipse(a.ellipse)?;
        self.check_point(a.start)?;
        self.check_point(a.end)?;
        if a.start == a.end || a.start == e.center || a.end == e.center {
            return Err(SketchError::DegenerateReference);
        }
        Ok(())
    }

    fn validate_spline(&self, s: &Spline) -> Result<(), SketchError> {
        let handles = [s.start_handle, s.end_handle];
        if !(s.kind.min_points()..=MAX_SPLINE_POINTS).contains(&s.points.len())
            || (s.kind == SplineKind::Control && handles.iter().any(Option::is_some))
        {
            return Err(SketchError::InvalidSpline);
        }
        for &p in s.points.iter().chain(handles.iter().flatten()) {
            self.check_point(p)?;
        }
        if s.points.windows(2).any(|w| w.first() == w.last())
            || (s.start_handle.is_some() && s.start_handle == s.points.first().copied())
            || (s.end_handle.is_some() && s.end_handle == s.points.last().copied())
        {
            return Err(SketchError::DegenerateReference);
        }
        Ok(())
    }

    /// Splines are joined at their ends only.
    fn validate_join(&self, constraint: &AnyConstraint) -> Result<(), SketchError> {
        let AnyConstraint::Extended(
            ExtendedConstraint::TangentAt { point, a, b }
            | ExtendedConstraint::CurvatureAt { point, a, b },
        ) = *constraint
        else {
            return Ok(());
        };
        let splines: Vec<SplineId> = [a, b]
            .into_iter()
            .filter_map(|s| match s {
                ProfileSource::Spline(id) => Some(id),
                _ => None,
            })
            .collect();
        if splines.is_empty() {
            return Ok(());
        }
        let incidence = Incidence::build(self);
        for spline in splines {
            let s = self.spline(spline)?;
            let at_end = [s.points.first(), s.points.last()]
                .into_iter()
                .flatten()
                .any(|&p| incidence.same(p, point));
            if !at_end {
                return Err(SketchError::NotAtSplineEnd { point, spline });
            }
        }
        Ok(())
    }

    pub(crate) fn validate_constraint(
        &self,
        constraint: &AnyConstraint,
    ) -> Result<(), SketchError> {
        let refs = constraint.references();
        for &p in &refs.points {
            self.check_point(p)?;
        }
        for &l in &refs.lines {
            self.line(l)?;
        }
        for &c in &refs.curves {
            self.check_curve(c)?;
        }
        for &e in &refs.ellipses {
            self.ellipse(e)?;
        }
        for &a in &refs.elliptic_arcs {
            self.elliptic_arc(a)?;
        }
        for &s in &refs.splines {
            self.spline(s)?;
        }
        if let (Some(range), Some(value)) = (constraint.value_range(), constraint.dimension())
            && !range.admits(value)
        {
            return Err(SketchError::InvalidValue { value });
        }
        if !constraint.fixed_coordinates_finite() {
            return Err(SketchError::InvalidValue { value: f64::NAN });
        }
        Ok(())
    }

    // ----- editing -----------------------------------------------------

    /// Adds a point at `(x, y)`.
    pub fn add_point(&mut self, x: f64, y: f64) -> Result<PointId, SketchError> {
        let point = Point {
            x: finite(x)?,
            y: finite(y)?,
        };
        self.points
            .insert(point)
            .ok_or(SketchError::IdSpaceExhausted)
    }

    /// Adds a line between two distinct existing points.
    pub fn add_line(
        &mut self,
        start: PointId,
        end: PointId,
        construction: bool,
    ) -> Result<LineId, SketchError> {
        let line = Line {
            start,
            end,
            construction,
        };
        self.validate_line(&line)?;
        self.lines.insert(line).ok_or(SketchError::IdSpaceExhausted)
    }

    /// Adds a circle about an existing center with a positive radius.
    pub fn add_circle(
        &mut self,
        center: PointId,
        radius: f64,
        construction: bool,
    ) -> Result<CircleId, SketchError> {
        let circle = Circle {
            center,
            radius,
            construction,
        };
        self.validate_circle(&circle)?;
        self.circles
            .insert(circle)
            .ok_or(SketchError::IdSpaceExhausted)
    }

    /// Adds a counter-clockwise arc; the three points must be distinct.
    pub fn add_arc(
        &mut self,
        center: PointId,
        start: PointId,
        end: PointId,
        construction: bool,
    ) -> Result<ArcId, SketchError> {
        let arc = Arc {
            center,
            start,
            end,
            construction,
        };
        self.validate_arc(&arc)?;
        self.arcs.insert(arc).ok_or(SketchError::IdSpaceExhausted)
    }

    /// Adds an ellipse about `center` with one vertex at `vertex` and the
    /// perpendicular semi-axis `minor`.
    pub fn add_ellipse(
        &mut self,
        center: PointId,
        vertex: PointId,
        minor: f64,
        construction: bool,
    ) -> Result<EllipseId, SketchError> {
        let ellipse = Ellipse {
            center,
            vertex,
            minor,
            construction,
        };
        self.validate_ellipse(&ellipse)?;
        self.ellipses
            .insert(ellipse)
            .ok_or(SketchError::IdSpaceExhausted)
    }

    /// Adds a counter-clockwise arc of an existing ellipse.
    pub fn add_elliptic_arc(
        &mut self,
        ellipse: EllipseId,
        start: PointId,
        end: PointId,
        construction: bool,
    ) -> Result<EllipticArcId, SketchError> {
        let arc = EllipticArc {
            ellipse,
            start,
            end,
            construction,
        };
        self.validate_elliptic_arc(&arc)?;
        self.elliptic_arcs
            .insert(arc)
            .ok_or(SketchError::IdSpaceExhausted)
    }

    /// Adds a spline over existing points, without tangent handles (see
    /// [`Self::set_spline_handles`]).
    pub fn add_spline(
        &mut self,
        kind: SplineKind,
        points: &[PointId],
        construction: bool,
    ) -> Result<SplineId, SketchError> {
        let spline = Spline {
            kind,
            points: points.to_vec(),
            start_handle: None,
            end_handle: None,
            construction,
        };
        self.validate_spline(&spline)?;
        self.splines
            .insert(spline)
            .ok_or(SketchError::IdSpaceExhausted)
    }

    /// Sets or clears the tangent handles of an interpolated spline.
    pub fn set_spline_handles(
        &mut self,
        id: SplineId,
        start: Option<PointId>,
        end: Option<PointId>,
    ) -> Result<(), SketchError> {
        let mut spline = self.spline(id)?.clone();
        spline.start_handle = start;
        spline.end_handle = end;
        self.validate_spline(&spline)?;
        if let Some(slot) = self.splines.get_mut(id) {
            *slot = spline;
        }
        Ok(())
    }

    /// Adds a constraint after validating its references and value.
    pub fn add_constraint(&mut self, constraint: Constraint) -> Result<ConstraintId, SketchError> {
        self.add_any_constraint(AnyConstraint::Base(constraint))
    }

    /// Adds an [`ExtendedConstraint`] after validating its references and
    /// value.
    pub fn add_extended_constraint(
        &mut self,
        constraint: ExtendedConstraint,
    ) -> Result<ConstraintId, SketchError> {
        self.add_any_constraint(AnyConstraint::Extended(constraint))
    }

    /// Adds any constraint after validating its references and value.
    pub fn add_any_constraint(
        &mut self,
        constraint: AnyConstraint,
    ) -> Result<ConstraintId, SketchError> {
        self.validate_constraint(&constraint)?;
        self.validate_join(&constraint)?;
        self.constraints
            .insert(constraint)
            .ok_or(SketchError::IdSpaceExhausted)
    }

    /// Adds a [`Constraint::Fix`] at the point's current coordinates.
    pub fn fix_point(&mut self, point: PointId) -> Result<ConstraintId, SketchError> {
        let p = self.point(point)?;
        self.add_constraint(Constraint::Fix {
            point,
            x: p.x,
            y: p.y,
        })
    }

    /// Removes a [`Constraint`], returning it. An [`ExtendedConstraint`] id
    /// is refused with [`SketchError::ExtendedConstraint`] (nothing is
    /// removed); use [`Self::remove_any_constraint`].
    pub fn remove_constraint(&mut self, id: ConstraintId) -> Result<Constraint, SketchError> {
        let c = self.constraint(id)?;
        self.constraints.remove(id);
        Ok(c)
    }

    /// Removes any constraint, returning it.
    pub fn remove_any_constraint(
        &mut self,
        id: ConstraintId,
    ) -> Result<AnyConstraint, SketchError> {
        self.constraints
            .remove(id)
            .ok_or(SketchError::UnknownConstraint(id))
    }

    /// Removes every constraint and driven dimension matching `uses`,
    /// returning the constraints' ids.
    fn remove_constraints_where(
        &mut self,
        uses: impl Fn(&crate::constraint::References) -> bool,
    ) -> Vec<ConstraintId> {
        let doomed: Vec<ConstraintId> = self
            .constraints
            .iter()
            .filter(|(_, c): &(ConstraintId, &AnyConstraint)| uses(&c.references()))
            .map(|(id, _)| id)
            .collect();
        for &id in &doomed {
            self.constraints.remove(id);
        }
        let driven: Vec<DrivenId> = self
            .driven
            .iter()
            .filter(|(_, c): &(DrivenId, &AnyConstraint)| uses(&c.references()))
            .map(|(id, _)| id)
            .collect();
        for id in driven {
            self.driven.remove(id);
        }
        doomed
    }

    /// Removes a point and the constraints that reference it. Refused while a
    /// line, circle, or arc uses the point.
    pub fn remove_point(&mut self, id: PointId) -> Result<Vec<ConstraintId>, SketchError> {
        self.check_point(id)?;
        let in_lines = self.lines().any(|(_, l)| l.start == id || l.end == id);
        let in_circles = self.circles().any(|(_, c)| c.center == id);
        let in_arcs = self
            .arcs()
            .any(|(_, a)| a.center == id || a.start == id || a.end == id);
        let in_ellipses = self
            .ellipses()
            .any(|(_, e)| e.center == id || e.vertex == id);
        let in_elliptic_arcs = self
            .elliptic_arcs()
            .any(|(_, a)| a.start == id || a.end == id);
        let in_splines = self.splines().any(|(_, s)| {
            s.points.contains(&id) || s.start_handle == Some(id) || s.end_handle == Some(id)
        });
        if in_lines || in_circles || in_arcs || in_ellipses || in_elliptic_arcs || in_splines {
            return Err(SketchError::PointInUse(id));
        }
        let removed = self.remove_constraints_where(|r| r.points.contains(&id));
        self.points.remove(id);
        Ok(removed)
    }

    /// Removes a line and the constraints that reference it (its points stay).
    pub fn remove_line(&mut self, id: LineId) -> Result<Vec<ConstraintId>, SketchError> {
        self.line(id)?;
        let removed = self.remove_constraints_where(|r| r.lines.contains(&id));
        self.lines.remove(id);
        Ok(removed)
    }

    /// Removes a circle and the constraints that reference it.
    pub fn remove_circle(&mut self, id: CircleId) -> Result<Vec<ConstraintId>, SketchError> {
        self.circle(id)?;
        let key = CurveId::Circle(id);
        let removed = self.remove_constraints_where(|r| r.curves.contains(&key));
        self.circles.remove(id);
        Ok(removed)
    }

    /// Removes an arc and the constraints that reference it.
    pub fn remove_arc(&mut self, id: ArcId) -> Result<Vec<ConstraintId>, SketchError> {
        self.arc(id)?;
        let key = CurveId::Arc(id);
        let removed = self.remove_constraints_where(|r| r.curves.contains(&key));
        self.arcs.remove(id);
        Ok(removed)
    }

    /// Removes an ellipse and the constraints that reference it. Refused
    /// while an elliptical arc uses it.
    pub fn remove_ellipse(&mut self, id: EllipseId) -> Result<Vec<ConstraintId>, SketchError> {
        self.ellipse(id)?;
        if self.elliptic_arcs().any(|(_, a)| a.ellipse == id) {
            return Err(SketchError::EllipseInUse(id));
        }
        let removed = self.remove_constraints_where(|r| r.ellipses.contains(&id));
        self.ellipses.remove(id);
        Ok(removed)
    }

    /// Removes an elliptical arc and the constraints that reference it (its
    /// carrier stays).
    pub fn remove_elliptic_arc(
        &mut self,
        id: EllipticArcId,
    ) -> Result<Vec<ConstraintId>, SketchError> {
        self.elliptic_arc(id)?;
        let removed = self.remove_constraints_where(|r| r.elliptic_arcs.contains(&id));
        self.elliptic_arcs.remove(id);
        Ok(removed)
    }

    /// Removes a spline and the constraints that reference it.
    pub fn remove_spline(&mut self, id: SplineId) -> Result<Vec<ConstraintId>, SketchError> {
        self.spline(id)?;
        let removed = self.remove_constraints_where(|r| r.splines.contains(&id));
        self.splines.remove(id);
        Ok(removed)
    }

    /// Changes a dimensional constraint's value.
    pub fn set_dimension(&mut self, id: ConstraintId, value: f64) -> Result<(), SketchError> {
        let current = self.any_constraint(id)?;
        let updated = current
            .with_dimension(value)
            .ok_or(SketchError::NotDimensional(id))?;
        self.validate_constraint(&updated)?;
        if let Some(slot) = self.constraints.get_mut(id) {
            *slot = updated;
        }
        Ok(())
    }

    /// Moves a point's current coordinates (the next solve's initial guess).
    pub fn move_point(&mut self, id: PointId, x: f64, y: f64) -> Result<(), SketchError> {
        let (x, y) = (finite(x)?, finite(y)?);
        let point = self
            .points
            .get_mut(id)
            .ok_or(SketchError::UnknownPoint(id))?;
        *point = Point { x, y };
        Ok(())
    }

    /// Sets a circle's current radius (initial guess); must be positive.
    pub fn set_circle_radius(&mut self, id: CircleId, radius: f64) -> Result<(), SketchError> {
        if !(radius.is_finite() && radius > 0.0) {
            return Err(SketchError::InvalidValue { value: radius });
        }
        let circle = self
            .circles
            .get_mut(id)
            .ok_or(SketchError::UnknownCircle(id))?;
        circle.radius = radius;
        Ok(())
    }

    /// Sets the construction flag of an entity.
    pub fn set_construction(
        &mut self,
        entity: ProfileSource,
        construction: bool,
    ) -> Result<(), SketchError> {
        use ProfileSource as S;
        match entity {
            S::Line(id) => {
                let line = self.lines.get_mut(id).ok_or(SketchError::UnknownLine(id))?;
                line.construction = construction;
            }
            S::Circle(id) => {
                let circle = self
                    .circles
                    .get_mut(id)
                    .ok_or(SketchError::UnknownCircle(id))?;
                circle.construction = construction;
            }
            S::Arc(id) => {
                let arc = self.arcs.get_mut(id).ok_or(SketchError::UnknownArc(id))?;
                arc.construction = construction;
            }
            S::Ellipse(id) => {
                let ellipse = self
                    .ellipses
                    .get_mut(id)
                    .ok_or(SketchError::UnknownEllipse(id))?;
                ellipse.construction = construction;
            }
            S::EllipticArc(id) => {
                let arc = self
                    .elliptic_arcs
                    .get_mut(id)
                    .ok_or(SketchError::UnknownEllipticArc(id))?;
                arc.construction = construction;
            }
            S::Spline(id) => {
                let spline = self
                    .splines
                    .get_mut(id)
                    .ok_or(SketchError::UnknownSpline(id))?;
                spline.construction = construction;
            }
        }
        Ok(())
    }

    // ----- snapshot ----------------------------------------------------

    /// Captures the complete sketch as plain data.
    pub fn snapshot(&self) -> SketchSnapshot {
        SketchSnapshot {
            points: self.points().collect(),
            lines: self.lines().collect(),
            circles: self.circles().collect(),
            arcs: self.arcs().collect(),
            constraints: self.constraints().collect(),
            extended_constraints: self.extended_constraints().collect(),
            next_point: self.points.next_raw(),
            next_line: self.lines.next_raw(),
            next_circle: self.circles.next_raw(),
            next_arc: self.arcs.next_raw(),
            next_constraint: self.constraints.next_raw(),
            ellipses: self.ellipses().collect(),
            elliptic_arcs: self.elliptic_arcs().collect(),
            splines: self.splines().map(|(id, s)| (id, s.clone())).collect(),
            driven: self.driven.iter().map(|(id, c)| (id, *c)).collect(),
            next_ellipse: self.ellipses.next_raw(),
            next_elliptic_arc: self.elliptic_arcs.next_raw(),
            next_spline: self.splines.next_raw(),
            next_driven: self.driven.next_raw(),
        }
    }

    /// Rebuilds a sketch from a snapshot with identical ids. Every entity and
    /// constraint goes through the same validation as the editing API.
    pub fn from_snapshot(snapshot: &SketchSnapshot) -> Result<Self, SketchError> {
        let bad = SketchError::InvalidSnapshot;
        let mut sketch = Sketch {
            points: Arena::with_tombstones(snapshot.next_point).ok_or(bad)?,
            lines: Arena::with_tombstones(snapshot.next_line).ok_or(bad)?,
            circles: Arena::with_tombstones(snapshot.next_circle).ok_or(bad)?,
            arcs: Arena::with_tombstones(snapshot.next_arc).ok_or(bad)?,
            constraints: Arena::with_tombstones(snapshot.next_constraint).ok_or(bad)?,
            ellipses: Arena::with_tombstones(snapshot.next_ellipse).ok_or(bad)?,
            elliptic_arcs: Arena::with_tombstones(snapshot.next_elliptic_arc).ok_or(bad)?,
            splines: Arena::with_tombstones(snapshot.next_spline).ok_or(bad)?,
            driven: Arena::with_tombstones(snapshot.next_driven).ok_or(bad)?,
        };
        fill_ordered(&mut sketch.points, &snapshot.points, |p| {
            p.x.is_finite() && p.y.is_finite()
        })?;
        let lines_ok: Result<(), SketchError> = snapshot
            .lines
            .iter()
            .try_for_each(|(_, l)| sketch.validate_line(l));
        lines_ok?;
        let circles_ok: Result<(), SketchError> = snapshot
            .circles
            .iter()
            .try_for_each(|(_, c)| sketch.validate_circle(c));
        circles_ok?;
        let arcs_ok: Result<(), SketchError> = snapshot
            .arcs
            .iter()
            .try_for_each(|(_, a)| sketch.validate_arc(a));
        arcs_ok?;
        fill_ordered(&mut sketch.lines, &snapshot.lines, |_| true)?;
        fill_ordered(&mut sketch.circles, &snapshot.circles, |_| true)?;
        fill_ordered(&mut sketch.arcs, &snapshot.arcs, |_| true)?;
        for (_, e) in &snapshot.ellipses {
            sketch.validate_ellipse(e)?;
        }
        fill_ordered(&mut sketch.ellipses, &snapshot.ellipses, |_| true)?;
        for (_, a) in &snapshot.elliptic_arcs {
            sketch.validate_elliptic_arc(a)?;
        }
        fill_ordered(&mut sketch.elliptic_arcs, &snapshot.elliptic_arcs, |_| true)?;
        for (_, s) in &snapshot.splines {
            sketch.validate_spline(s)?;
        }
        fill_ordered(&mut sketch.splines, &snapshot.splines, |_| true)?;
        let base: Vec<(ConstraintId, AnyConstraint)> = snapshot
            .constraints
            .iter()
            .map(|&(id, c)| (id, AnyConstraint::Base(c)))
            .collect();
        let extended: Vec<(ConstraintId, AnyConstraint)> = snapshot
            .extended_constraints
            .iter()
            .map(|&(id, c)| (id, AnyConstraint::Extended(c)))
            .collect();
        for (_, c) in base.iter().chain(&extended) {
            sketch.validate_constraint(c)?;
        }
        // `fill` refuses an occupied slot, so ids repeated across the two
        // tables are rejected.
        fill_ordered(&mut sketch.constraints, &base, |_| true)?;
        fill_ordered(&mut sketch.constraints, &extended, |_| true)?;
        for (_, c) in &snapshot.driven {
            sketch.validate_driven(c)?;
        }
        fill_ordered(&mut sketch.driven, &snapshot.driven, |_| true)?;
        Ok(sketch)
    }
}

fn fill_ordered<I, T>(
    arena: &mut Arena<T>,
    items: &[(I, T)],
    ok: impl Fn(&T) -> bool,
) -> Result<(), SketchError>
where
    I: crate::id::ArenaId + Ord,
    T: Clone,
{
    let mut previous: Option<I> = None;
    for (id, value) in items {
        let id = *id;
        if previous.is_some_and(|p| p >= id) || !ok(value) || !arena.fill(id, value.clone()) {
            return Err(SketchError::InvalidSnapshot);
        }
        previous = Some(id);
    }
    Ok(())
}
