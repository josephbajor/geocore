//! The numeric equation system: unknown layout, resolved equations, and
//! Jacobian assembly.
//!
//! Unknown layout (deterministic): every live point in id order contributes
//! `x, y`; then every live circle in id order contributes its radius, then
//! every live ellipse its second semi-axis. Arcs have no radius unknown and
//! splines no unknowns at all. Equation groups are ordered: one implicit
//! `|end - center| = |start - center|` group per arc (arc id order), one
//! implicit group per elliptical arc (both ends on the ellipse), then one
//! group per constraint (constraint id order).

use std::collections::{BTreeMap, BTreeSet};

use crate::constraint::{AnyConstraint, Constraint, ExtendedConstraint, TangencyKind};
use crate::diagnose::SketchEntity;
use crate::entity::{CurveId, SplineKind};
use crate::id::{ArcId, CircleId, ConstraintId, EllipseId, EllipticArcId, PointId, SplineId};
use crate::incidence::Incidence;
use crate::profile::ProfileSource;
use crate::residual::{Ctx, PSEUDO, evaluate};
use crate::sketch::Sketch;
use crate::spline::{Shape, Source};

/// Var index of a point's x coordinate (y is the next index).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct P(pub(crate) usize);

/// A resolved line: two point var indices.
#[derive(Debug, Clone, Copy)]
pub(crate) struct L {
    pub(crate) a: P,
    pub(crate) b: P,
}

/// A resolved radius source.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Rad {
    /// A circle's radius unknown.
    Var(usize),
    /// An arc's implied radius `|start - center|`.
    Arc { center: P, start: P },
}

/// A resolved circle/arc carrier.
#[derive(Debug, Clone, Copy)]
pub(crate) struct C {
    pub(crate) center: P,
    pub(crate) radius: Rad,
}

/// A resolved ellipse.
#[derive(Debug, Clone, Copy)]
pub(crate) struct E {
    pub(crate) center: P,
    pub(crate) vertex: P,
    /// Var index of the second semi-axis.
    pub(crate) minor: usize,
}

/// A curve at a contact point. The sign is `+1` where the curve starts at
/// the point (its own direction leaves it), `-1` where it ends there, and
/// `0` where it passes through.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Side {
    Line(L, i8),
    /// A circle or arc carrier, by its center.
    Circle(P, i8),
    Ellipse(E, i8),
    /// A spline (index into [`System::splines`]) at its last point when
    /// `true`, else at its first.
    Spline(usize, bool),
}

impl Side {
    pub(crate) fn sign(&self) -> i8 {
        match *self {
            Side::Line(_, s) | Side::Circle(_, s) | Side::Ellipse(_, s) => s,
            Side::Spline(..) => 1,
        }
    }
}

/// A spline's points as unknowns.
#[derive(Debug, Clone)]
pub(crate) struct SplineVars {
    kind: SplineKind,
    points: Vec<P>,
    handles: [Option<P>; 2],
}

impl SplineVars {
    /// The spline at coordinates `x`.
    pub(crate) fn shape(&self, x: &[f64]) -> Option<Shape> {
        let at = |p: P| [x.get(p.0), x.get(p.0 + 1)].map(|v| v.copied().unwrap_or(f64::NAN));
        Shape::new(
            self.kind,
            self.points.iter().map(|&p| at(p)).collect(),
            self.handles.map(|h| h.map(at)),
        )
    }

    /// Every point and handle.
    pub(crate) fn unknowns_mut(&mut self) -> impl Iterator<Item = &mut P> {
        self.points
            .iter_mut()
            .chain(self.handles.iter_mut().flatten())
    }

    fn var(&self, source: Source) -> Option<usize> {
        match source {
            Source::Point(i) => self.points.get(i).copied(),
            Source::StartHandle => self.handles[0],
            Source::EndHandle => self.handles[1],
        }
        .map(|p| p.0)
    }
}

/// A constraint resolved to var indices.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Eq {
    Coincident(P, P),
    PointOnLine(P, L),
    PointOnCurve(P, C),
    Midpoint(P, L),
    Horizontal(L),
    Vertical(L),
    HorizontalPoints(P, P),
    VerticalPoints(P, P),
    Parallel(L, L),
    Perpendicular(L, L),
    Collinear(L, L),
    TangentLineCurve(L, C),
    TangentLineCurveAt(L, P, C),
    TangentCurves(C, C, TangencyKind),
    TangentCurvesAt(C, C, P, TangencyKind),
    TangentLineCurveSided(L, C, f64),
    TangentLineCurveSidedAt(L, P, C, f64),
    PointOnArc {
        point: P,
        center: P,
        start: P,
        end: P,
    },
    PointOnSegment(P, L),
    ArcLength {
        center: P,
        start: P,
        end: P,
        value: f64,
    },
    EqualAngle(L, L, L, L),
    SignedDistance(P, L, f64),
    ParallelOffset(L, L, f64),
    Concentric(C, C),
    EqualLength(L, L),
    EqualRadius(C, C),
    Symmetric(P, P, L),
    Fix(P, f64, f64),
    Distance(P, P, f64),
    DistancePointLine(P, L, f64),
    HorizontalDistance(P, P, f64),
    VerticalDistance(P, P, f64),
    Length(L, f64),
    Angle(L, L, f64),
    Radius(C, f64),
    Diameter(C, f64),
    ArcSweep {
        center: P,
        start: P,
        end: P,
        value: f64,
    },
    Direction(L, f64),
    RadiusOffset(C, C, f64),
    /// Center, point, image, angle.
    Rotated(P, P, P, f64),
    EqualOffset(P, P, P, P),
    MidpointOf(P, P, P),
    PointOnEllipse(P, E),
    PointOnEllipticArc {
        point: P,
        ellipse: E,
        start: P,
        end: P,
    },
    EllipticConsistency {
        ellipse: E,
        start: P,
        end: P,
    },
    SemiAxis(E, f64),
    MinorSemiAxis(E, f64),
    TangentLineEllipse(L, E),
    PointOnSpline(P, usize),
    Join {
        at: P,
        a: Side,
        b: Side,
        curvature: bool,
    },
    ArcConsistency {
        center: P,
        start: P,
        end: P,
    },
}

impl Eq {
    /// Number of scalar residual rows.
    #[cfg(test)]
    pub(crate) fn rows(&self) -> usize {
        match self {
            Eq::Coincident(..)
            | Eq::Midpoint(..)
            | Eq::Collinear(..)
            | Eq::Concentric(..)
            | Eq::Symmetric(..)
            | Eq::Fix(..)
            | Eq::PointOnArc { .. }
            | Eq::PointOnSegment(..)
            | Eq::Rotated(..)
            | Eq::EqualOffset(..)
            | Eq::MidpointOf(..)
            | Eq::PointOnEllipticArc { .. }
            | Eq::EllipticConsistency { .. }
            | Eq::PointOnSpline(..)
            | Eq::ParallelOffset(..) => 2,
            _ => 1,
        }
    }

    /// Whether every row is linear in the unknowns.
    pub(crate) fn is_linear(&self) -> bool {
        matches!(
            self,
            Eq::Coincident(..)
                | Eq::Midpoint(..)
                | Eq::Horizontal(..)
                | Eq::Vertical(..)
                | Eq::HorizontalPoints(..)
                | Eq::VerticalPoints(..)
                | Eq::Concentric(..)
                | Eq::Fix(..)
                | Eq::HorizontalDistance(..)
                | Eq::VerticalDistance(..)
                | Eq::Rotated(..)
                | Eq::EqualOffset(..)
                | Eq::MidpointOf(..)
                | Eq::MinorSemiAxis(..)
        )
    }

    /// Whether the one-sided row can be held as an equation. (A spline's
    /// exists only past an end.)
    pub(crate) fn can_close(&self) -> bool {
        self.inequality_row().is_some() && !matches!(self, Eq::PointOnSpline(..))
    }

    /// Index of the row that is a one-sided (inequality) hinge, if any: it
    /// is zero with a zero gradient while the inequality holds strictly.
    pub(crate) fn inequality_row(&self) -> Option<usize> {
        match self {
            Eq::PointOnArc { .. }
            | Eq::PointOnSegment(..)
            | Eq::PointOnEllipticArc { .. }
            | Eq::PointOnSpline(..) => Some(1),
            _ => None,
        }
    }
}

/// Who owns an equation group.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Owner {
    /// The implicit radius consistency of an arc.
    Arc(ArcId),
    /// Both ends of an elliptical arc on its ellipse.
    EllipticArc(EllipticArcId),
    /// A user constraint.
    Constraint(ConstraintId),
}

/// One equation group (all rows of one constraint).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Group {
    pub(crate) owner: Owner,
    pub(crate) eq: Eq,
    /// Whether the equation carries a value the user edits.
    pub(crate) valued: bool,
    /// Rows (of an implicit arc equation) that equations before it imply:
    /// consecutive arcs of one circle or ellipse share their ends.
    pub(crate) implied: [bool; 2],
    /// Whether its one-sided row is held at zero as an equation.
    pub(crate) closed: bool,
}

/// One scalar Jacobian row in sparse form.
#[derive(Debug, Clone)]
pub(crate) struct Row {
    pub(crate) value: f64,
    /// A one-sided hinge row (see [`Eq::inequality_row`]).
    pub(crate) inequality: bool,
    /// Unknowns and derivatives, paired; an unknown may repeat (its
    /// derivatives add up).
    pub(crate) vars: Vec<usize>,
    pub(crate) grad: Vec<f64>,
}

/// The resolved equation system of a sketch.
#[derive(Debug, Clone)]
pub(crate) struct System {
    /// Current values of all unknowns.
    pub(crate) x0: Vec<f64>,
    /// Point ids in var order (`2 * k` is the x var of `points[k]`).
    pub(crate) points: Vec<PointId>,
    /// Circle ids in var order (`2 * points.len() + k` is the radius var of
    /// `circles[k]`).
    pub(crate) circles: Vec<CircleId>,
    /// Ellipse ids in var order (after the circles).
    pub(crate) ellipses: Vec<EllipseId>,
    /// Unknowns that must stay positive (radii, second semi-axes).
    pub(crate) positive: Vec<usize>,
    /// Splines in id order.
    pub(crate) splines: Vec<SplineVars>,
    /// Equation groups in canonical order.
    pub(crate) groups: Vec<Group>,
    /// Characteristic length scale (see [`crate::solve`]).
    pub(crate) scale: f64,
    /// Every live entity with its unknowns: points, lines, circles, arcs,
    /// ellipses, elliptical arcs, splines, each in id order.
    pub(crate) entities: Vec<(SketchEntity, Vec<usize>)>,
}

struct Layout {
    point_var: Vec<Option<usize>>,
    circle_var: Vec<Option<usize>>,
    ellipse_var: Vec<Option<usize>>,
    /// Index into [`System::splines`] per raw spline id.
    spline_index: Vec<Option<usize>>,
}

impl Layout {
    fn p(&self, id: PointId) -> Option<P> {
        self.point_var
            .get(id.raw() as usize)
            .copied()
            .flatten()
            .map(P)
    }
}

impl System {
    /// A system without unknowns.
    pub(crate) fn empty(scale: f64) -> Self {
        Self {
            x0: Vec::new(),
            points: Vec::new(),
            circles: Vec::new(),
            ellipses: Vec::new(),
            positive: Vec::new(),
            splines: Vec::new(),
            groups: Vec::new(),
            scale,
            entities: Vec::new(),
        }
    }

    /// Builds the system. Returns `None` only if the sketch violates its own
    /// reference invariants (which the editing API prevents).
    pub(crate) fn build(sketch: &Sketch) -> Option<Self> {
        let mut x0 = Vec::new();
        let mut points = Vec::new();
        let mut circles = Vec::new();
        let mut layout = Layout {
            point_var: vec![None; sketch.points.next_raw() as usize],
            circle_var: vec![None; sketch.circles.next_raw() as usize],
            ellipse_var: vec![None; sketch.ellipses.next_raw() as usize],
            spline_index: vec![None; sketch.splines.next_raw() as usize],
        };
        for (id, p) in sketch.points() {
            *layout.point_var.get_mut(id.raw() as usize)? = Some(x0.len());
            points.push(id);
            x0.push(p.x);
            x0.push(p.y);
        }
        for (id, c) in sketch.circles() {
            *layout.circle_var.get_mut(id.raw() as usize)? = Some(x0.len());
            circles.push(id);
            x0.push(c.radius);
        }
        let mut ellipses = Vec::new();
        for (id, e) in sketch.ellipses() {
            *layout.ellipse_var.get_mut(id.raw() as usize)? = Some(x0.len());
            ellipses.push(id);
            x0.push(e.minor);
        }
        let mut splines = Vec::new();
        for (id, s) in sketch.splines() {
            *layout.spline_index.get_mut(id.raw() as usize)? = Some(splines.len());
            let handle = |h: Option<PointId>| match h {
                None => Some(None),
                Some(p) => layout.p(p).map(Some),
            };
            splines.push(SplineVars {
                kind: s.kind,
                points: s
                    .points
                    .iter()
                    .map(|&p| layout.p(p))
                    .collect::<Option<_>>()?,
                handles: [handle(s.start_handle)?, handle(s.end_handle)?],
            });
        }
        let mut groups = Vec::new();
        let incidence = Incidence::build(sketch);
        implicit_groups(sketch, &layout, &mut groups)?;
        for (id, constraint) in sketch.all_constraints() {
            groups.push(Group {
                owner: Owner::Constraint(id),
                eq: resolve(sketch, &layout, &incidence, &constraint)?,
                valued: constraint.dimension().is_some()
                    || matches!(constraint, AnyConstraint::Base(Constraint::Fix { .. })),
                closed: false,
                implied: [false; 2],
            });
        }
        let scale = sketch_scale(sketch);
        let mut entities = Vec::new();
        let pv = |id| layout.p(id).map(|P(v)| [v, v + 1]);
        for &id in &points {
            entities.push((SketchEntity::Point(id), pv(id)?.to_vec()));
        }
        for (id, line) in sketch.lines() {
            let vars = [pv(line.start)?, pv(line.end)?].concat();
            entities.push((SketchEntity::Line(id), vars));
        }
        for (id, circle) in sketch.circles() {
            let mut vars = pv(circle.center)?.to_vec();
            vars.push(
                layout
                    .circle_var
                    .get(id.raw() as usize)
                    .copied()
                    .flatten()?,
            );
            entities.push((SketchEntity::Circle(id), vars));
        }
        for (id, arc) in sketch.arcs() {
            let vars = [pv(arc.center)?, pv(arc.start)?, pv(arc.end)?].concat();
            entities.push((SketchEntity::Arc(id), vars));
        }
        let ellipse_vars = |id| -> Option<Vec<usize>> {
            let e = resolve_ellipse(sketch, &layout, id)?;
            let (c, v) = (e.center.0, e.vertex.0);
            Some(vec![c, c + 1, v, v + 1, e.minor])
        };
        for (id, _) in sketch.ellipses() {
            entities.push((SketchEntity::Ellipse(id), ellipse_vars(id)?));
        }
        for (id, arc) in sketch.elliptic_arcs() {
            let mut vars = ellipse_vars(arc.ellipse)?;
            for v in [pv(arc.start)?, pv(arc.end)?].concat() {
                if !vars.contains(&v) {
                    vars.push(v);
                }
            }
            entities.push((SketchEntity::EllipticArc(id), vars));
        }
        for ((id, _), s) in sketch.splines().zip(&splines) {
            let mut vars: Vec<usize> = s
                .points
                .iter()
                .chain(s.handles.iter().flatten())
                .flat_map(|p| [p.0, p.0 + 1])
                .collect();
            vars.sort_unstable();
            vars.dedup();
            entities.push((SketchEntity::Spline(id), vars));
        }
        let positive = (2 * points.len()..x0.len()).collect();
        Some(Self {
            x0,
            points,
            positive,
            circles,
            ellipses,
            splines,
            groups,
            scale,
            entities,
        })
    }

    /// Largest residual at `x`; infinite on non-finite data.
    pub(crate) fn max_residual(&self, x: &[f64]) -> f64 {
        let mut rows = Vec::new();
        let ok = self.groups.iter().all(|g| self.eval_group(g, x, &mut rows));
        let worst = rows.iter().fold(0.0, |m, r| f64::max(m, r.value.abs()));
        if ok { worst } else { f64::INFINITY }
    }

    /// Evaluates one group's rows at `x`, appending to `out`. Returns `false`
    /// when a value or derivative is non-finite or a row exceeds its slots.
    pub(crate) fn eval_group(&self, group: &Group, x: &[f64], out: &mut Vec<Row>) -> bool {
        let mut ctx = Ctx::new(x, &self.splines, group.closed);
        let (values, count) = evaluate(&group.eq, &mut ctx, self.scale);
        if ctx.overflow {
            return false;
        }
        let hinge = group.eq.inequality_row();
        for (k, value) in values.iter().take(count).enumerate() {
            if !value.v.is_finite() || value.g.iter().any(|g| !g.is_finite()) {
                return false;
            }
            let mut row = Row {
                value: value.v,
                inequality: hinge == Some(k) && !group.closed,
                vars: Vec::with_capacity(ctx.n),
                grad: Vec::with_capacity(ctx.n),
            };
            for (&var, &g) in ctx.vars.iter().zip(&value.g).take(ctx.n) {
                if var != PSEUDO {
                    row.vars.push(var);
                    row.grad.push(g);
                }
            }
            for pull in &ctx.pulls {
                let mut g = [[0.0; 2]; 4];
                for (i, &point) in pull.points.iter().enumerate() {
                    for axis in 0..2 {
                        if let (Some(slot), Some(v)) = (
                            g.get_mut(point).and_then(|b| b.get_mut(axis)),
                            value.g.get(pull.slot + 2 * i + axis),
                        ) {
                            *slot = *v;
                        }
                    }
                }
                for (source, g) in pull.shape.pullback(pull.piece, g) {
                    if let Some(var) = self.splines.get(pull.spline).and_then(|s| s.var(source)) {
                        row.vars.extend([var, var + 1]);
                        row.grad.extend(g);
                    }
                }
            }
            if row.grad.iter().any(|g| !g.is_finite()) {
                return false;
            }
            out.push(row);
        }
        true
    }
}

/// The equations arcs and elliptical arcs carry by themselves.
fn implicit_groups(sketch: &Sketch, layout: &Layout, groups: &mut Vec<Group>) -> Option<()> {
    let mut round = Joined::default();
    for (id, arc) in sketch.arcs() {
        let implied = !round.join(arc.center, arc.start, arc.end);
        let eq = Eq::ArcConsistency {
            center: layout.p(arc.center)?,
            start: layout.p(arc.start)?,
            end: layout.p(arc.end)?,
        };
        groups.push(Group {
            owner: Owner::Arc(id),
            eq,
            valued: false,
            closed: false,
            implied: [implied, false],
        });
    }
    let mut on_ellipse = BTreeSet::new();
    for (id, arc) in sketch.elliptic_arcs() {
        let implied = [arc.start, arc.end].map(|p| !on_ellipse.insert((arc.ellipse, p)));
        groups.push(Group {
            owner: Owner::EllipticArc(id),
            eq: Eq::EllipticConsistency {
                ellipse: resolve_ellipse(sketch, layout, arc.ellipse)?,
                start: layout.p(arc.start)?,
                end: layout.p(arc.end)?,
            },
            valued: false,
            closed: false,
            implied,
        });
    }
    Some(())
}

/// Points joined by "at the same distance from this center".
#[derive(Default)]
struct Joined {
    class: BTreeMap<(PointId, PointId), PointId>,
}

impl Joined {
    fn root(&self, center: PointId, mut p: PointId) -> PointId {
        while let Some(&q) = self.class.get(&(center, p)) {
            p = q;
        }
        p
    }

    /// Joins two points; whether they were not joined before.
    fn join(&mut self, center: PointId, a: PointId, b: PointId) -> bool {
        let (a, b) = (self.root(center, a), self.root(center, b));
        if a != b {
            self.class.insert((center, a.max(b)), a.min(b));
        }
        a != b
    }
}

/// Characteristic length: the larger of the bounding-box extent of all
/// points (inflated by circle radii) and the largest length dimension,
/// floored at `1e-6`.
pub(crate) fn sketch_scale(sketch: &Sketch) -> f64 {
    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    for (_, p) in sketch.points() {
        lo = [lo[0].min(p.x), lo[1].min(p.y)];
        hi = [hi[0].max(p.x), hi[1].max(p.y)];
    }
    let mut scale: f64 = 0.0;
    if lo[0] <= hi[0] {
        scale = (hi[0] - lo[0]).max(hi[1] - lo[1]);
    }
    for (_, c) in sketch.circles() {
        scale = scale.max(2.0 * c.radius);
    }
    for (_, e) in sketch.ellipses() {
        scale = scale.max(2.0 * e.minor);
    }
    for (_, c) in sketch.all_constraints() {
        if let Some(d) = c.length_dimension() {
            scale = scale.max(d);
        }
    }
    scale.max(1e-6)
}

fn resolve(
    sketch: &Sketch,
    layout: &Layout,
    incidence: &Incidence,
    constraint: &AnyConstraint,
) -> Option<Eq> {
    let constraint = match constraint {
        AnyConstraint::Base(c) => c,
        AnyConstraint::Extended(c) => return resolve_extended(sketch, layout, incidence, c),
    };
    let p = |id: PointId| layout.p(id);
    let l = |id| resolve_line(sketch, layout, id);
    let c = |curve| resolve_curve(sketch, layout, curve);
    use Constraint as K;
    Some(match *constraint {
        K::Coincident { a, b } => Eq::Coincident(p(a)?, p(b)?),
        K::PointOnLine { point, line } => Eq::PointOnLine(p(point)?, l(line)?),
        K::PointOnCurve { point, curve } => Eq::PointOnCurve(p(point)?, c(curve)?),
        K::Midpoint { point, line } => Eq::Midpoint(p(point)?, l(line)?),
        K::Horizontal { line } => Eq::Horizontal(l(line)?),
        K::Vertical { line } => Eq::Vertical(l(line)?),
        K::HorizontalPoints { a, b } => Eq::HorizontalPoints(p(a)?, p(b)?),
        K::VerticalPoints { a, b } => Eq::VerticalPoints(p(a)?, p(b)?),
        K::Parallel { a, b } => Eq::Parallel(l(a)?, l(b)?),
        K::Perpendicular { a, b } => Eq::Perpendicular(l(a)?, l(b)?),
        K::Collinear { a, b } => Eq::Collinear(l(a)?, l(b)?),
        K::TangentLineCurve { line, curve } => {
            let ends = sketch.line(line).ok()?;
            match [ends.start, ends.end]
                .into_iter()
                .find(|&e| incidence.on(e, curve))
            {
                Some(e) => Eq::TangentLineCurveAt(l(line)?, p(e)?, c(curve)?),
                None => Eq::TangentLineCurve(l(line)?, c(curve)?),
            }
        }
        K::TangentCurves { a, b, kind } => match incidence.shared(a, b) {
            Some(at) if a != b => Eq::TangentCurvesAt(c(a)?, c(b)?, p(at)?, kind),
            _ => Eq::TangentCurves(c(a)?, c(b)?, kind),
        },
        K::Concentric { a, b } => Eq::Concentric(c(a)?, c(b)?),
        K::EqualLength { a, b } => Eq::EqualLength(l(a)?, l(b)?),
        K::EqualRadius { a, b } => Eq::EqualRadius(c(a)?, c(b)?),
        K::Symmetric { a, b, axis } => Eq::Symmetric(p(a)?, p(b)?, l(axis)?),
        K::Fix { point, x, y } => Eq::Fix(p(point)?, x, y),
        K::Distance { a, b, value } => Eq::Distance(p(a)?, p(b)?, value),
        K::DistancePointLine { point, line, value } => {
            Eq::DistancePointLine(p(point)?, l(line)?, value)
        }
        K::HorizontalDistance { a, b, value } => Eq::HorizontalDistance(p(a)?, p(b)?, value),
        K::VerticalDistance { a, b, value } => Eq::VerticalDistance(p(a)?, p(b)?, value),
        K::Length { line, value } => Eq::Length(l(line)?, value),
        K::Angle { a, b, value } => Eq::Angle(l(a)?, l(b)?, value),
        K::Radius { curve, value } => Eq::Radius(c(curve)?, value),
        K::Diameter { curve, value } => Eq::Diameter(c(curve)?, value),
    })
}

fn resolve_line(sketch: &Sketch, layout: &Layout, id: crate::id::LineId) -> Option<L> {
    let line = sketch.line(id).ok()?;
    Some(L {
        a: layout.p(line.start)?,
        b: layout.p(line.end)?,
    })
}

fn resolve_curve(sketch: &Sketch, layout: &Layout, curve: CurveId) -> Option<C> {
    match curve {
        CurveId::Circle(id) => {
            let circle = sketch.circle(id).ok()?;
            Some(C {
                center: layout.p(circle.center)?,
                radius: Rad::Var(
                    layout
                        .circle_var
                        .get(id.raw() as usize)
                        .copied()
                        .flatten()?,
                ),
            })
        }
        CurveId::Arc(id) => {
            let arc = sketch.arc(id).ok()?;
            let center = layout.p(arc.center)?;
            Some(C {
                center,
                radius: Rad::Arc {
                    center,
                    start: layout.p(arc.start)?,
                },
            })
        }
    }
}

fn resolve_ellipse(sketch: &Sketch, layout: &Layout, id: EllipseId) -> Option<E> {
    let e = sketch.ellipse(id).ok()?;
    Some(E {
        center: layout.p(e.center)?,
        vertex: layout.p(e.vertex)?,
        minor: layout
            .ellipse_var
            .get(id.raw() as usize)
            .copied()
            .flatten()?,
    })
}

/// Resolves a curve at a contact point.
fn resolve_side(
    sketch: &Sketch,
    layout: &Layout,
    incidence: &Incidence,
    at: PointId,
    source: ProfileSource,
) -> Option<Side> {
    let sign = |start: PointId, end: PointId| {
        if incidence.same(start, at) {
            1
        } else if incidence.same(end, at) {
            -1
        } else {
            0
        }
    };
    Some(match source {
        ProfileSource::Line(id) => {
            let line = sketch.line(id).ok()?;
            Side::Line(
                resolve_line(sketch, layout, id)?,
                sign(line.start, line.end),
            )
        }
        ProfileSource::Circle(id) => Side::Circle(layout.p(sketch.circle(id).ok()?.center)?, 0),
        ProfileSource::Arc(id) => {
            let arc = sketch.arc(id).ok()?;
            Side::Circle(layout.p(arc.center)?, sign(arc.start, arc.end))
        }
        ProfileSource::Ellipse(id) => Side::Ellipse(resolve_ellipse(sketch, layout, id)?, 0),
        ProfileSource::EllipticArc(id) => {
            let arc = sketch.elliptic_arc(id).ok()?;
            Side::Ellipse(
                resolve_ellipse(sketch, layout, arc.ellipse)?,
                sign(arc.start, arc.end),
            )
        }
        ProfileSource::Spline(id) => {
            let last = *sketch.spline(id).ok()?.points.last()?;
            let first = *sketch.spline(id).ok()?.points.first()?;
            // Adding the constraint required one end to be the contact.
            let at_end = incidence.same(last, at) && !incidence.same(first, at);
            Side::Spline(resolve_spline(layout, id)?, at_end)
        }
    })
}

fn resolve_spline(layout: &Layout, id: SplineId) -> Option<usize> {
    layout
        .spline_index
        .get(id.raw() as usize)
        .copied()
        .flatten()
}

fn resolve_extended(
    sketch: &Sketch,
    layout: &Layout,
    incidence: &Incidence,
    constraint: &ExtendedConstraint,
) -> Option<Eq> {
    let p = |id: PointId| layout.p(id);
    let l = |id| resolve_line(sketch, layout, id);
    let c = |curve| resolve_curve(sketch, layout, curve);
    let arc_points = |id: ArcId| -> Option<(P, P, P)> {
        let arc = sketch.arc(id).ok()?;
        Some((p(arc.center)?, p(arc.start)?, p(arc.end)?))
    };
    let e = |id| resolve_ellipse(sketch, layout, id);
    let side = |at, source| resolve_side(sketch, layout, incidence, at, source);
    use ExtendedConstraint as X;
    Some(match *constraint {
        X::PointOnArc { point, arc } => {
            let (center, start, end) = arc_points(arc)?;
            Eq::PointOnArc {
                point: p(point)?,
                center,
                start,
                end,
            }
        }
        X::PointOnSegment { point, line } => Eq::PointOnSegment(p(point)?, l(line)?),
        X::ArcLength { arc, value } => {
            let (center, start, end) = arc_points(arc)?;
            Eq::ArcLength {
                center,
                start,
                end,
                value,
            }
        }
        X::ArcSweep { arc, value } => {
            let (center, start, end) = arc_points(arc)?;
            Eq::ArcSweep {
                center,
                start,
                end,
                value,
            }
        }
        X::Direction { line, value } => Eq::Direction(l(line)?, value),
        X::RadiusOffset { a, b, value } => Eq::RadiusOffset(c(a)?, c(b)?, value),
        X::Rotated {
            center,
            point,
            image,
            value,
        } => Eq::Rotated(p(center)?, p(point)?, p(image)?, value),
        X::EqualOffset { a, b, c: c3, d } => Eq::EqualOffset(p(a)?, p(b)?, p(c3)?, p(d)?),
        X::MidpointOf { point, a, b } => Eq::MidpointOf(p(point)?, p(a)?, p(b)?),
        X::PointOnEllipse { point, ellipse } => Eq::PointOnEllipse(p(point)?, e(ellipse)?),
        X::PointOnEllipticArc { point, arc } => {
            let arc = sketch.elliptic_arc(arc).ok()?;
            Eq::PointOnEllipticArc {
                point: p(point)?,
                ellipse: e(arc.ellipse)?,
                start: p(arc.start)?,
                end: p(arc.end)?,
            }
        }
        X::PointOnSpline { point, spline } => {
            Eq::PointOnSpline(p(point)?, resolve_spline(layout, spline)?)
        }
        X::SemiAxis { ellipse, value } => Eq::SemiAxis(e(ellipse)?, value),
        X::MinorSemiAxis { ellipse, value } => Eq::MinorSemiAxis(e(ellipse)?, value),
        X::TangentLineEllipse { line, ellipse } => Eq::TangentLineEllipse(l(line)?, e(ellipse)?),
        X::TangentAt { point, a, b } => Eq::Join {
            at: p(point)?,
            a: side(point, a)?,
            b: side(point, b)?,
            curvature: false,
        },
        X::CurvatureAt { point, a, b } => Eq::Join {
            at: p(point)?,
            a: side(point, a)?,
            b: side(point, b)?,
            curvature: true,
        },
        X::EqualAngle { a, b, c: c3, d } => Eq::EqualAngle(l(a)?, l(b)?, l(c3)?, l(d)?),
        X::SignedDistancePointLine { point, line, value } => {
            Eq::SignedDistance(p(point)?, l(line)?, value)
        }
        X::ParallelOffset { a, b, value } => Eq::ParallelOffset(l(a)?, l(b)?, value),
        X::TangentLineCurveSided { line, curve, side } => {
            let ends = sketch.line(line).ok()?;
            match [ends.start, ends.end]
                .into_iter()
                .find(|&e| incidence.on(e, curve))
            {
                Some(e) => Eq::TangentLineCurveSidedAt(l(line)?, p(e)?, c(curve)?, side.sign()),
                None => Eq::TangentLineCurveSided(l(line)?, c(curve)?, side.sign()),
            }
        }
    })
}
