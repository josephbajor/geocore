//! The numeric equation system: unknown layout, resolved equations, and
//! Jacobian assembly.
//!
//! Unknown layout (deterministic): every live point in id order contributes
//! `x, y`; then every live circle in id order contributes its radius. Arcs
//! have no radius unknown. Equation groups are ordered: one implicit
//! `|end - center| = |start - center|` group per arc (arc id order), then one
//! group per constraint (constraint id order).

use crate::constraint::{Constraint, TangencyKind};
use crate::dual::SLOTS;
use crate::entity::CurveId;
use crate::id::{ArcId, CircleId, ConstraintId, PointId};
use crate::incidence::Incidence;
use crate::residual::{Ctx, evaluate};
use crate::sketch::Sketch;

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
    TangentCurvesAt(C, C, P),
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
    ArcConsistency { center: P, start: P, end: P },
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
            | Eq::Fix(..) => 2,
            _ => 1,
        }
    }
}

/// Who owns an equation group.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Owner {
    /// The implicit radius consistency of an arc.
    Arc(ArcId),
    /// A user constraint.
    Constraint(ConstraintId),
}

/// One equation group (all rows of one constraint).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Group {
    pub(crate) owner: Owner,
    pub(crate) eq: Eq,
}

/// One scalar Jacobian row in sparse form.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Row {
    pub(crate) value: f64,
    pub(crate) n: usize,
    pub(crate) vars: [usize; SLOTS],
    pub(crate) grad: [f64; SLOTS],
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
    /// Equation groups in canonical order.
    pub(crate) groups: Vec<Group>,
    /// Characteristic length scale (see [`crate::solve`]).
    pub(crate) scale: f64,
}

struct Layout {
    point_var: Vec<Option<usize>>,
    circle_var: Vec<Option<usize>>,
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
    /// Builds the system. Returns `None` only if the sketch violates its own
    /// reference invariants (which the editing API prevents).
    pub(crate) fn build(sketch: &Sketch) -> Option<Self> {
        let mut x0 = Vec::new();
        let mut points = Vec::new();
        let mut circles = Vec::new();
        let mut layout = Layout {
            point_var: vec![None; sketch.points.next_raw() as usize],
            circle_var: vec![None; sketch.circles.next_raw() as usize],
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
        let mut groups = Vec::new();
        let incidence = Incidence::build(sketch);
        for (id, arc) in sketch.arcs() {
            let eq = Eq::ArcConsistency {
                center: layout.p(arc.center)?,
                start: layout.p(arc.start)?,
                end: layout.p(arc.end)?,
            };
            groups.push(Group {
                owner: Owner::Arc(id),
                eq,
            });
        }
        for (id, constraint) in sketch.constraints() {
            groups.push(Group {
                owner: Owner::Constraint(id),
                eq: resolve(sketch, &layout, &incidence, &constraint)?,
            });
        }
        let scale = sketch_scale(sketch);
        Some(Self {
            x0,
            points,
            circles,
            groups,
            scale,
        })
    }

    /// Evaluates one group's rows at `x`, appending to `out`. Returns `false`
    /// when a value or derivative is non-finite or a row exceeds its slots.
    pub(crate) fn eval_group(&self, group: &Group, x: &[f64], out: &mut Vec<Row>) -> bool {
        let mut ctx = Ctx::new(x);
        let (values, count) = evaluate(&group.eq, &mut ctx, self.scale);
        if ctx.overflow {
            return false;
        }
        for value in values.iter().take(count) {
            if !value.v.is_finite() || value.g.iter().any(|g| !g.is_finite()) {
                return false;
            }
            out.push(Row {
                value: value.v,
                n: ctx.n,
                vars: ctx.vars,
                grad: value.g,
            });
        }
        true
    }
}

/// Characteristic length: the larger of the bounding-box extent of all
/// points (inflated by circle radii) and the largest length dimension,
/// floored at `1e-6`.
fn sketch_scale(sketch: &Sketch) -> f64 {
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
    for (_, c) in sketch.constraints() {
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
    constraint: &Constraint,
) -> Option<Eq> {
    let p = |id: PointId| layout.p(id);
    let l = |id| -> Option<L> {
        let line = sketch.line(id).ok()?;
        Some(L {
            a: layout.p(line.start)?,
            b: layout.p(line.end)?,
        })
    };
    let c = |curve: CurveId| -> Option<C> {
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
    };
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
            Some(at) if a != b => Eq::TangentCurvesAt(c(a)?, c(b)?, p(at)?),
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
