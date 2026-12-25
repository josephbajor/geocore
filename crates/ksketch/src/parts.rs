//! Independent parts of an equation system.
//!
//! Two unknowns belong to one *part* when some chain of equations connects
//! them. Parts share nothing, so each is solved, continued, and diagnosed as
//! a small system of its own ([`split`]) and a failure, a halved step, or a
//! contradiction in one costs nothing in the others. The order of unknowns
//! and equations is kept, so a part behaves bit for bit like the same
//! sketch without the rest (at the same scale).

use crate::system::{C, E, Eq, Group, L, P, Rad, Side, SplineVars, System};

/// One part: a system over local unknowns and what they are globally.
pub(crate) struct Part {
    pub(crate) sys: System,
    /// Global unknown per local one, ascending.
    pub(crate) vars: Vec<usize>,
    /// Global equation group per local one, ascending.
    pub(crate) groups: Vec<usize>,
}

impl Part {
    /// The part's values out of a global vector.
    pub(crate) fn gather(&self, x: &[f64]) -> Vec<f64> {
        self.vars
            .iter()
            .map(|&v| x.get(v).copied().unwrap_or(f64::NAN))
            .collect()
    }

    /// Writes the part's values into a global vector.
    pub(crate) fn scatter(&self, local: &[f64], x: &mut [f64]) {
        for (&v, &value) in self.vars.iter().zip(local) {
            if let Some(slot) = x.get_mut(v) {
                *slot = value;
            }
        }
    }
}

/// Smallest member of each set as its root.
struct Sets(Vec<usize>);

impl Sets {
    fn root(&mut self, mut i: usize) -> usize {
        while let Some(&p) = self.0.get(i) {
            if p == i {
                break;
            }
            let grand = self.0.get(p).copied().unwrap_or(p);
            if let Some(slot) = self.0.get_mut(i) {
                *slot = grand;
            }
            i = grand;
        }
        i
    }

    fn join(&mut self, a: usize, b: usize) {
        let (a, b) = (self.root(a), self.root(b));
        if let Some(slot) = self.0.get_mut(a.max(b)) {
            *slot = a.min(b);
        }
    }
}

/// Splits a system into its parts, ordered by smallest unknown. Unknowns
/// that no equation names are in none.
pub(crate) fn split(sys: &System) -> Vec<Part> {
    let n = sys.x0.len();
    let mut sets = Sets((0..n).collect());
    let mut used = vec![false; n];
    // First unknown of each group, and the splines it names.
    let mut heads = Vec::with_capacity(sys.groups.len());
    for group in &sys.groups {
        let mut first: Option<usize> = None;
        let mut splines = Vec::new();
        let mut visit = |v: usize| {
            if let Some(slot) = used.get_mut(v) {
                *slot = true;
            }
            match first {
                Some(f) => sets.join(f, v),
                None => first = Some(v),
            }
            v
        };
        group.eq.relabel(&mut visit, &mut |s| {
            splines.push(s);
            s
        });
        for s in &splines {
            if let Some(s) = sys.splines.get(*s) {
                s.relabel(&mut visit);
            }
        }
        heads.push((first, splines));
    }
    let mut part_of_root: Vec<Option<usize>> = vec![None; n];
    let mut local = vec![0; n];
    let mut owner: Vec<Option<usize>> = vec![None; n];
    let mut parts: Vec<Part> = Vec::new();
    for v in (0..n).filter(|&v| used.get(v) == Some(&true)) {
        let root = sets.root(v);
        let k = match part_of_root.get(root).copied().flatten() {
            Some(k) => k,
            None => {
                parts.push(Part {
                    sys: System::empty(sys.scale),
                    vars: Vec::new(),
                    groups: Vec::new(),
                });
                if let Some(slot) = part_of_root.get_mut(root) {
                    *slot = Some(parts.len() - 1);
                }
                parts.len() - 1
            }
        };
        if let (Some(part), Some(l), Some(o)) =
            (parts.get_mut(k), local.get_mut(v), owner.get_mut(v))
        {
            *l = part.vars.len();
            *o = Some(k);
            part.vars.push(v);
            part.sys.x0.push(sys.x0.get(v).copied().unwrap_or(f64::NAN));
        }
    }
    let at = |v: usize| local.get(v).copied().unwrap_or(0);
    let home = |v: usize| owner.get(v).copied().flatten();
    for (gi, (group, (first, splines))) in sys.groups.iter().zip(&heads).enumerate() {
        let Some(part) = first.and_then(home).and_then(|k| parts.get_mut(k)) else {
            continue;
        };
        // A spline is copied for every group naming it only once per group;
        // sharing is not needed since splines own no unknowns.
        let base = part.sys.splines.len();
        for s in splines {
            if let Some(s) = sys.splines.get(*s) {
                part.sys.splines.push(s.relabel(&mut |v| at(v)));
            }
        }
        let mut next = base;
        let eq = group.eq.relabel(&mut |v| at(v), &mut |_| {
            next += 1;
            next - 1
        });
        part.sys.groups.push(Group { eq, ..*group });
        part.groups.push(gi);
    }
    for &v in &sys.positive {
        if let Some(part) = home(v).and_then(|k| parts.get_mut(k)) {
            part.sys.positive.push(at(v));
        }
    }
    for (entity, vars) in &sys.entities {
        let mut here: Vec<(usize, usize)> = vars
            .iter()
            .filter_map(|&v| home(v).map(|k| (k, at(v))))
            .collect();
        here.sort_unstable();
        for piece in here.chunk_by(|a, b| a.0 == b.0) {
            if let Some(part) = piece.first().and_then(|p| parts.get_mut(p.0)) {
                let vars = piece.iter().map(|p| p.1).collect();
                part.sys.entities.push((*entity, vars));
            }
        }
    }
    parts
}

type Var<'a> = &'a mut dyn FnMut(usize) -> usize;

fn p(q: P, f: Var<'_>) -> P {
    P(f(q.0))
}

/// Both coordinates of a point must be seen by a visitor.
fn point(q: P, f: Var<'_>) -> P {
    let x = p(q, f);
    f(q.0 + 1);
    x
}

fn line(l: L, f: Var<'_>) -> L {
    L {
        a: point(l.a, f),
        b: point(l.b, f),
    }
}

fn curve(c: C, f: Var<'_>) -> C {
    C {
        center: point(c.center, f),
        radius: match c.radius {
            Rad::Var(i) => Rad::Var(f(i)),
            Rad::Arc { center, start } => Rad::Arc {
                center: point(center, f),
                start: point(start, f),
            },
        },
    }
}

fn ellipse(e: E, f: Var<'_>) -> E {
    E {
        center: point(e.center, f),
        vertex: point(e.vertex, f),
        minor: f(e.minor),
    }
}

fn side(s: Side, f: Var<'_>, spline: Var<'_>) -> Side {
    match s {
        Side::Line(l, k) => Side::Line(line(l, f), k),
        Side::Circle(c, k) => Side::Circle(point(c, f), k),
        Side::Ellipse(e, k) => Side::Ellipse(ellipse(e, f), k),
        Side::Spline(i, end) => Side::Spline(spline(i), end),
    }
}

impl SplineVars {
    fn relabel(&self, f: Var<'_>) -> Self {
        let mut out = self.clone();
        for q in out.unknowns_mut() {
            *q = point(*q, f);
        }
        out
    }
}

impl Eq {
    /// The equation with every unknown `v` renamed to `f(v)` and every
    /// spline index `s` to `spline(s)`. Each unknown the equation may depend
    /// on is passed to `f` at least once. `f` must keep the coordinates of a
    /// point next to each other.
    fn relabel(&self, f: Var<'_>, spline: Var<'_>) -> Self {
        macro_rules! pts {
            ($($q:expr),*) => { ($(point($q, f)),*) };
        }
        match *self {
            Eq::Coincident(a, b) => Eq::Coincident(point(a, f), point(b, f)),
            Eq::PointOnLine(a, l) => Eq::PointOnLine(point(a, f), line(l, f)),
            Eq::PointOnCurve(a, c) => Eq::PointOnCurve(point(a, f), curve(c, f)),
            Eq::Midpoint(a, l) => Eq::Midpoint(point(a, f), line(l, f)),
            Eq::Horizontal(l) => Eq::Horizontal(line(l, f)),
            Eq::Vertical(l) => Eq::Vertical(line(l, f)),
            Eq::HorizontalPoints(a, b) => Eq::HorizontalPoints(point(a, f), point(b, f)),
            Eq::VerticalPoints(a, b) => Eq::VerticalPoints(point(a, f), point(b, f)),
            Eq::Parallel(l, m) => Eq::Parallel(line(l, f), line(m, f)),
            Eq::Perpendicular(l, m) => Eq::Perpendicular(line(l, f), line(m, f)),
            Eq::Collinear(l, m) => Eq::Collinear(line(l, f), line(m, f)),
            Eq::TangentLineCurve(l, c) => Eq::TangentLineCurve(line(l, f), curve(c, f)),
            Eq::TangentLineCurveAt(l, q, c) => {
                Eq::TangentLineCurveAt(line(l, f), point(q, f), curve(c, f))
            }
            Eq::TangentCurves(c, d, k) => Eq::TangentCurves(curve(c, f), curve(d, f), k),
            Eq::TangentCurvesAt(c, d, q, k) => {
                Eq::TangentCurvesAt(curve(c, f), curve(d, f), point(q, f), k)
            }
            Eq::TangentLineCurveSided(l, c, s) => {
                Eq::TangentLineCurveSided(line(l, f), curve(c, f), s)
            }
            Eq::TangentLineCurveSidedAt(l, q, c, s) => {
                Eq::TangentLineCurveSidedAt(line(l, f), point(q, f), curve(c, f), s)
            }
            Eq::PointOnArc {
                point: q,
                center,
                start,
                end,
            } => {
                let (point, center, start, end) = pts!(q, center, start, end);
                Eq::PointOnArc {
                    point,
                    center,
                    start,
                    end,
                }
            }
            Eq::PointOnSegment(q, l) => Eq::PointOnSegment(point(q, f), line(l, f)),
            Eq::ArcLength {
                center,
                start,
                end,
                value,
            } => {
                let (center, start, end) = pts!(center, start, end);
                Eq::ArcLength {
                    center,
                    start,
                    end,
                    value,
                }
            }
            Eq::EqualAngle(a, b, c, d) => {
                Eq::EqualAngle(line(a, f), line(b, f), line(c, f), line(d, f))
            }
            Eq::SignedDistance(q, l, v) => Eq::SignedDistance(point(q, f), line(l, f), v),
            Eq::ParallelOffset(l, m, v) => Eq::ParallelOffset(line(l, f), line(m, f), v),
            Eq::Concentric(c, d) => Eq::Concentric(curve(c, f), curve(d, f)),
            Eq::EqualLength(l, m) => Eq::EqualLength(line(l, f), line(m, f)),
            Eq::EqualRadius(c, d) => Eq::EqualRadius(curve(c, f), curve(d, f)),
            Eq::Symmetric(a, b, l) => Eq::Symmetric(point(a, f), point(b, f), line(l, f)),
            Eq::Fix(q, x, y) => Eq::Fix(point(q, f), x, y),
            Eq::Distance(a, b, v) => Eq::Distance(point(a, f), point(b, f), v),
            Eq::DistancePointLine(q, l, v) => Eq::DistancePointLine(point(q, f), line(l, f), v),
            Eq::HorizontalDistance(a, b, v) => Eq::HorizontalDistance(point(a, f), point(b, f), v),
            Eq::VerticalDistance(a, b, v) => Eq::VerticalDistance(point(a, f), point(b, f), v),
            Eq::Length(l, v) => Eq::Length(line(l, f), v),
            Eq::Angle(l, m, v) => Eq::Angle(line(l, f), line(m, f), v),
            Eq::Radius(c, v) => Eq::Radius(curve(c, f), v),
            Eq::Diameter(c, v) => Eq::Diameter(curve(c, f), v),
            Eq::ArcSweep {
                center,
                start,
                end,
                value,
            } => {
                let (center, start, end) = pts!(center, start, end);
                Eq::ArcSweep {
                    center,
                    start,
                    end,
                    value,
                }
            }
            Eq::Direction(l, v) => Eq::Direction(line(l, f), v),
            Eq::RadiusOffset(c, d, v) => Eq::RadiusOffset(curve(c, f), curve(d, f), v),
            Eq::Rotated(c, a, b, v) => Eq::Rotated(point(c, f), point(a, f), point(b, f), v),
            Eq::EqualOffset(a, b, c, d) => {
                Eq::EqualOffset(point(a, f), point(b, f), point(c, f), point(d, f))
            }
            Eq::MidpointOf(m, a, b) => Eq::MidpointOf(point(m, f), point(a, f), point(b, f)),
            Eq::PointOnEllipse(q, e) => Eq::PointOnEllipse(point(q, f), ellipse(e, f)),
            Eq::PointOnEllipticArc {
                point: q,
                ellipse: e,
                start,
                end,
            } => {
                let (point, start, end) = pts!(q, start, end);
                Eq::PointOnEllipticArc {
                    point,
                    ellipse: ellipse(e, f),
                    start,
                    end,
                }
            }
            Eq::EllipticConsistency {
                ellipse: e,
                start,
                end,
            } => {
                let (start, end) = pts!(start, end);
                Eq::EllipticConsistency {
                    ellipse: ellipse(e, f),
                    start,
                    end,
                }
            }
            Eq::SemiAxis(e, v) => Eq::SemiAxis(ellipse(e, f), v),
            Eq::MinorSemiAxis(e, v) => Eq::MinorSemiAxis(ellipse(e, f), v),
            Eq::TangentLineEllipse(l, e) => Eq::TangentLineEllipse(line(l, f), ellipse(e, f)),
            Eq::PointOnSpline(q, s) => Eq::PointOnSpline(point(q, f), spline(s)),
            Eq::Join {
                at,
                a,
                b,
                curvature,
            } => Eq::Join {
                at: point(at, f),
                a: side(a, f, spline),
                b: side(b, f, spline),
                curvature,
            },
            Eq::ArcConsistency { center, start, end } => {
                let (center, start, end) = pts!(center, start, end);
                Eq::ArcConsistency { center, start, end }
            }
        }
    }
}
