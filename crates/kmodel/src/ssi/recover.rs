//! The exact carrier behind an approximate edge curve.
//!
//! Files and stores of other systems describe the edge between two analytic
//! faces by an approximation (a B-spline, a polyline). [`recover`] finds the
//! connected component of `a ∩ b` ([`super::components`]) the approximation
//! follows and returns that exact curve — a line, circle, ellipse or
//! [`super::SsiCurve`] — with the parameter range between the edge's ends.
//!
//! # What is certified
//!
//! The approximation is held as rational Bézier pieces with interval control
//! points ([`Approximant`]). Its span is cut into cells; on each, a monotone
//! polynomial `t(s)` pairs the approximation `A(s)` with the exact curve
//! `C(t)`, and the interval Taylor form of `A(s) − C(t(s))` (low orders at the cell's
//! middle, remainder over the whole cell) bounds their distance everywhere on
//! the cell. The cells' ends chain, so when every bound is within the
//! tolerance `A` stays that close to the arc and, `t` being continuous and
//! monotone, the arc stays that close to `A`. How the pairing was found
//! (nearest points, marching) carries no weight in the proof.
//!
//! A component is accepted only on that proof and only when no other
//! component has one too. Anything else is a typed [`RecoverError`].

use kgeom::curve::Line;
use kgeom::nurbs::NurbsCurve;
use kgeom::vec::{Point3, Vec3};

use super::curve::{Domain, Prepared, wrap};
use super::fiber::Quad;
use super::num::{Iv, JV, Jet, Num, jdot};
use super::query;
use super::{Component, SsiError, components};
use crate::brep::{BrepCurve, BrepSurface};

/// Largest accepted degree of an approximation.
pub const MAX_DEGREE: usize = 25;
/// Largest accepted number of polynomial pieces of an approximation.
pub const MAX_PIECES: usize = 65_536;
/// Cells one recovery may visit beyond a fixed number per piece.
const CELL_BUDGET: usize = 2_000;
/// Boxes one search for a point on the approximation may visit beyond a
/// fixed number per piece.
const BOX_BUDGET: usize = 4_000;
/// Fewest starting cells of a span.
const MIN_CELLS: usize = 8;
/// Narrowest cell, as a fraction of its piece.
const FLOOR: f64 = 1e-9;
/// Steps per unit of the parameter from which ends are refined.
const GRID: f64 = 1_048_576.0;

/// Why no exact carrier was recovered.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum RecoverError {
    /// The approximation's data is not a continuous finite curve (knots,
    /// degree, weights, counts).
    InvalidCurve(&'static str),
    /// The tolerance or an end point is not usable.
    InvalidInput(&'static str),
    /// The intersection of the two surfaces is not available: they coincide,
    /// the pair is not supported, or its topology is undecided.
    Section(SsiError),
    /// The approximation leaves every component of the intersection.
    OffIntersection {
        /// Over the components, the smallest distance at which the
        /// approximation was found to leave it (infinite when the surfaces
        /// do not meet).
        distance: f64,
    },
    /// An end of the edge is not on the recovered curve.
    EndOffCurve {
        /// Its distance.
        distance: f64,
    },
    /// The ends do not select one span of the approximation, or the span is
    /// not an edge of the exact curve.
    Extent(&'static str),
    /// The bound could not be brought to a decision.
    Undecided(&'static str),
}

impl core::fmt::Display for RecoverError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::InvalidCurve(why) => write!(f, "invalid approximate curve: {why}"),
            Self::InvalidInput(why) => write!(f, "invalid input: {why}"),
            Self::Section(e) => write!(f, "intersection of the two surfaces: {e}"),
            Self::OffIntersection { distance } => write!(
                f,
                "the curve lies {distance:e} off every component of the intersection"
            ),
            Self::EndOffCurve { distance } => {
                write!(f, "an end lies {distance:e} off the intersection curve")
            }
            Self::Extent(why) => write!(f, "edge extent: {why}"),
            Self::Undecided(what) => write!(f, "undecided: {what}"),
        }
    }
}

impl std::error::Error for RecoverError {}

/// The ends of an edge, in the direction the approximation runs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Ends {
    /// From one point to another.
    Arc(Point3, Point3),
    /// Once around a closed curve from one point back to it.
    Loop(Point3),
    /// Once around a closed curve, no point marked.
    Ring,
}

/// A recovered edge carrier.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Recovered {
    /// The exact curve, as [`super::components`]`(a, b)` returns it.
    pub carrier: BrepCurve,
    /// Increasing parameter range of the edge. On a closed carrier it starts
    /// in `[0, P)` and may extend past `P`; [`Ends::Loop`] gives a range one
    /// period long, [`Ends::Ring`] gives `(0, P)`.
    pub range: (f64, f64),
    /// Whether the approximation runs against the carrier (from `range.1`
    /// to `range.0`).
    pub reversed: bool,
    /// Certified bound on the distance between the approximation's span and
    /// the exact arc, in both directions (at most the tolerance).
    pub deviation: f64,
}

/// Homogeneous control point `(w x, w y, w z, w)`.
type Pole = [Iv; 4];

/// One Bézier piece over `s ∈ [0, 1]`.
#[derive(Debug, Clone, PartialEq)]
struct Piece {
    poles: Vec<Pole>,
}

/// A continuous piecewise polynomial or rational approximation of a curve.
#[derive(Debug, Clone, PartialEq)]
pub struct Approximant {
    pieces: Vec<Piece>,
    rational: bool,
}

/// A position on an [`Approximant`]: piece and local parameter.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
struct Position(usize, f64);

/// A directed cell `from → to` of one piece.
#[derive(Debug, Clone, Copy)]
struct Cell {
    piece: usize,
    from: f64,
    to: f64,
}

fn finite(p: Point3) -> bool {
    p.x.is_finite() && p.y.is_finite() && p.z.is_finite()
}

fn lerp(a: &Pole, b: &Pole, t: Iv) -> Pole {
    let u = Iv::pt(1.0) - t;
    core::array::from_fn(|i| a[i] * u + b[i] * t)
}

fn binomial(n: usize, k: usize) -> f64 {
    (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64)
}

impl Piece {
    fn degree(&self) -> usize {
        self.poles.len() - 1
    }

    /// Taylor coefficients about `s` of the homogeneous curve: the `j`-th is
    /// `C(d, j) [Δʲ b](s)`, by de Casteljau.
    fn series(&self, s: f64) -> Vec<Pole> {
        let d = self.degree();
        let at = Iv::pt(s);
        let mut differences = self.poles.clone();
        let mut out = Vec::with_capacity(d + 1);
        for j in 0..=d {
            let mut b = differences.clone();
            while b.len() > 1 {
                b = b.windows(2).map(|w| lerp(&w[0], &w[1], at)).collect();
            }
            // Below 2^53 for every accepted degree, so exact.
            let c = Iv::pt(binomial(d, j).round());
            out.push(b[0].map(|x| x * c));
            differences = differences
                .windows(2)
                .map(|w| core::array::from_fn(|i| w[1][i] - w[0][i]))
                .collect();
        }
        out
    }

    /// Control polygon in space.
    fn polygon(&self) -> Vec<[f64; 4]> {
        self.poles.iter().map(|p| p.map(Iv::mid)).collect()
    }

    fn eval(&self, s: f64) -> Point3 {
        let mut b = self.polygon();
        while b.len() > 1 {
            b = b
                .windows(2)
                .map(|w| core::array::from_fn(|i| w[0][i] * (1.0 - s) + w[1][i] * s))
                .collect();
        }
        project(&b[0])
    }

    /// `dA/ds` at `s`.
    fn derivative(&self, s: f64) -> Vec3 {
        let series = self.series(s);
        let mid = |k: usize| series.get(k).map_or([0.0; 4], |c| c.map(Iv::mid));
        let (a, d) = (mid(0), mid(1));
        let p = project(&a);
        Vec3::new(d[0] - p.x * d[3], d[1] - p.y * d[3], d[2] - p.z * d[3]) / a[3]
    }
}

fn project(h: &[f64; 4]) -> Point3 {
    Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
}

impl Approximant {
    /// A B-spline curve (rational with `weights`) over its whole domain
    /// `[knots[degree], knots[poles.len()]]`, clamped or not.
    pub fn spline(
        degree: usize,
        knots: &[f64],
        poles: &[Point3],
        weights: Option<&[f64]>,
    ) -> Result<Approximant, RecoverError> {
        let invalid = |why| Err(RecoverError::InvalidCurve(why));
        let n = poles.len();
        if degree == 0 || degree > MAX_DEGREE {
            return invalid("degree out of range");
        }
        if n <= degree || knots.len() != n + degree + 1 {
            return invalid("knot, control point and degree counts disagree");
        }
        if n - degree > MAX_PIECES {
            return invalid("too many pieces");
        }
        if !poles.iter().copied().all(finite) || !knots.iter().all(|k| k.is_finite()) {
            return invalid("not finite");
        }
        if knots.windows(2).any(|w| w[1] < w[0]) {
            return invalid("knots decrease");
        }
        if let Some(w) = weights {
            if w.len() != n {
                return invalid("weight and control point counts disagree");
            }
            if !w.iter().all(|x| x.is_finite() && *x > 0.0) {
                return invalid("weights are not positive");
            }
        }
        // An interior knot repeated more than `degree` times would break the
        // curve into unconnected parts.
        let interior = &knots[degree + 1..n];
        if interior.windows(degree + 1).any(|w| w[0] == w[degree]) {
            return invalid("the curve is not continuous");
        }
        let homogeneous: Vec<Pole> = (0..n)
            .map(|i| {
                let w = Iv::pt(weights.map_or(1.0, |w| w[i]));
                let p = poles[i];
                [Iv::pt(p.x) * w, Iv::pt(p.y) * w, Iv::pt(p.z) * w, w]
            })
            .collect();
        let mut pieces = Vec::new();
        for span in degree..n {
            let (a, b) = (knots[span], knots[span + 1]);
            if a < b {
                let local = &homogeneous[span - degree..=span];
                let poles = (0..=degree)
                    .map(|k| blossom(local, knots, span, |r| if r < k { b } else { a }))
                    .collect();
                pieces.push(Piece { poles });
            }
        }
        if pieces.is_empty() {
            return invalid("the parameter domain is empty");
        }
        let finite = |p: &Piece| p.poles.iter().flatten().all(|x| x.is_finite());
        if !pieces.iter().all(finite)
            || pieces
                .iter()
                .any(|p| p.poles.iter().any(|h| h[3].lo() <= 0.0))
        {
            return invalid("control points overflow");
        }
        Ok(Approximant {
            pieces,
            rational: weights.is_some(),
        })
    }

    /// A kernel NURBS curve over its whole domain.
    pub fn nurbs(curve: &NurbsCurve) -> Result<Approximant, RecoverError> {
        Self::spline(
            curve.degree(),
            curve.knots().as_slice(),
            curve.points(),
            curve.weights(),
        )
    }

    /// The polyline through `points` (repeated points are dropped).
    pub fn polyline(points: &[Point3]) -> Result<Approximant, RecoverError> {
        if points.len() > MAX_PIECES || !points.iter().copied().all(finite) {
            return Err(RecoverError::InvalidCurve("too many points or not finite"));
        }
        let pole = |p: Point3| [Iv::pt(p.x), Iv::pt(p.y), Iv::pt(p.z), Iv::pt(1.0)];
        let pieces: Vec<Piece> = points
            .windows(2)
            .filter(|w| w[0] != w[1])
            .map(|w| Piece {
                poles: vec![pole(w[0]), pole(w[1])],
            })
            .collect();
        if pieces.is_empty() {
            return Err(RecoverError::InvalidCurve("fewer than two points"));
        }
        Ok(Approximant {
            pieces,
            rational: false,
        })
    }

    /// First and last point.
    pub fn ends(&self) -> [Point3; 2] {
        let last = &self.pieces[self.pieces.len() - 1];
        [self.pieces[0].eval(0.0), last.eval(1.0)]
    }

    /// Number of polynomial pieces.
    pub fn pieces(&self) -> usize {
        self.pieces.len()
    }

    /// Point at local parameter `s ∈ [0, 1]` of piece `piece`; `None` past
    /// the last piece.
    pub fn eval(&self, piece: usize, s: f64) -> Option<Point3> {
        self.pieces.get(piece).map(|p| p.eval(s))
    }

    fn first(&self) -> Position {
        Position(0, 0.0)
    }

    fn last(&self) -> Position {
        Position(self.pieces.len() - 1, 1.0)
    }

    /// The stretches of the curve within about `radius` of `p`, in order.
    fn near(&self, p: Point3, radius: f64) -> Result<Vec<Stretch>, RecoverError> {
        let mut out: Vec<Stretch> = Vec::new();
        let mut budget = BOX_BUDGET + 4 * self.pieces.len();
        for (ix, piece) in self.pieces.iter().enumerate() {
            let mut stack = vec![(0.0, 1.0, piece.polygon())];
            while let Some((a, b, polygon)) = stack.pop() {
                budget = budget
                    .checked_sub(1)
                    .ok_or(RecoverError::Undecided("position of an end on the curve"))?;
                let (distance, size) = box_distance(&polygon, p);
                if distance.is_nan() || distance > radius {
                    continue;
                }
                if size > 0.25 * radius && b - a > 1e-14 {
                    let (left, right) = halves(&polygon);
                    let m = 0.5 * (a + b);
                    stack.push((m, b, right));
                    stack.push((a, m, left));
                    continue;
                }
                let middle = 0.5 * (a + b);
                let found = Stretch {
                    from: Position(ix, a),
                    to: Position(ix, b),
                    best: Position(ix, middle),
                    distance: piece.eval(middle).dist(p),
                };
                match out.last_mut() {
                    Some(prev) if adjacent(prev.to, found.from) => {
                        prev.to = found.to;
                        if found.distance < prev.distance {
                            prev.best = found.best;
                            prev.distance = found.distance;
                        }
                    }
                    _ => out.push(found),
                }
            }
        }
        Ok(out)
    }

    /// The span of the curve between the edge's ends, as directed cells.
    fn span(&self, ends: &Ends, tol: f64) -> Result<Vec<Cell>, RecoverError> {
        let radius = 2.0 * tol;
        let [head, tail] = self.ends();
        let closed = head.dist(tail) <= radius;
        let (first, last) = (self.first(), self.last());
        let open = RecoverError::Extent("a closed edge on an open curve");
        let parts: Vec<(Position, Position)> = match *ends {
            Ends::Ring if closed => vec![(first, last)],
            Ends::Loop(p) if closed => {
                let found = self.near(p, radius)?;
                if found.iter().any(|x| x.from == first || x.to == last) {
                    vec![(first, last)]
                } else {
                    let at = one(&found)?;
                    vec![(at, last), (first, at)]
                }
            }
            Ends::Ring | Ends::Loop(_) => return Err(open),
            Ends::Arc(p, q) => {
                if p.dist(q) <= tol {
                    return Err(RecoverError::Extent("the ends coincide"));
                }
                // The whole curve, the common case.
                if head.dist(p) <= radius && tail.dist(q) <= radius && !closed {
                    vec![(first, last)]
                } else {
                    let (from, to) = (self.near(p, radius)?, self.near(q, radius)?);
                    let at_origin = |found: &[Stretch]| {
                        closed && found.iter().any(|x| x.from == first || x.to == last)
                    };
                    let a = if at_origin(&from) { first } else { one(&from)? };
                    let b = if at_origin(&to) { last } else { one(&to)? };
                    if a < b {
                        vec![(a, b)]
                    } else if closed {
                        vec![(a, last), (first, b)]
                    } else {
                        return Err(RecoverError::Extent("the ends are in reverse order"));
                    }
                }
            }
        };
        let mut cells = Vec::new();
        for (a, b) in parts {
            for piece in a.0..=b.0 {
                let from = if piece == a.0 { a.1 } else { 0.0 };
                let to = if piece == b.0 { b.1 } else { 1.0 };
                if from < to {
                    cells.push(Cell { piece, from, to });
                }
            }
        }
        let cuts = MIN_CELLS.div_ceil(cells.len().max(1));
        Ok(cells
            .into_iter()
            .flat_map(|c| {
                let at = move |k: usize| {
                    if k == cuts {
                        c.to
                    } else {
                        c.from + (c.to - c.from) * (k as f64 / cuts as f64)
                    }
                };
                (0..cuts).map(move |k| Cell {
                    piece: c.piece,
                    from: at(k),
                    to: at(k + 1),
                })
            })
            .filter(|c| c.from < c.to)
            .collect())
    }
}

/// A connected stretch of an approximation near a point.
#[derive(Debug, Clone, Copy)]
struct Stretch {
    from: Position,
    to: Position,
    best: Position,
    distance: f64,
}

fn adjacent(a: Position, b: Position) -> bool {
    a == b || (a.1 == 1.0 && b == Position(a.0 + 1, 0.0))
}

fn one(found: &[Stretch]) -> Result<Position, RecoverError> {
    match found {
        [] => Err(RecoverError::Extent("an end is not on the curve")),
        [x] => Ok(x.best),
        _ => Err(RecoverError::Extent("the curve passes an end twice")),
    }
}

/// Control point of a piece on knot span `span`: the blossom of the local
/// control points at the `degree` arguments `argument(0..degree)`.
fn blossom(local: &[Pole], knots: &[f64], span: usize, argument: impl Fn(usize) -> f64) -> Pole {
    let degree = local.len() - 1;
    let mut d = local.to_vec();
    for r in 1..=degree {
        let x = argument(r - 1);
        for j in (r..=degree).rev() {
            let (lo, hi) = (knots[span + j - degree], knots[span + j + 1 - r]);
            let alpha = if x == lo {
                Iv::pt(0.0)
            } else if x == hi {
                Iv::pt(1.0)
            } else {
                (Iv::pt(x) - Iv::pt(lo)).div(Iv::pt(hi) - Iv::pt(lo))
            };
            d[j] = lerp(&d[j - 1], &d[j], alpha);
        }
    }
    d[degree]
}

/// Distance from `p` to the box of a control polygon, and the box's size.
fn box_distance(polygon: &[[f64; 4]], p: Point3) -> (f64, f64) {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for h in polygon {
        for (i, x) in project(h).to_array().into_iter().enumerate() {
            lo[i] = lo[i].min(x);
            hi[i] = hi[i].max(x);
        }
    }
    let (mut d, mut size) = (0.0, 0.0);
    for (i, x) in p.to_array().into_iter().enumerate() {
        let gap = (lo[i] - x).max(x - hi[i]).max(0.0);
        d += gap * gap;
        size += (hi[i] - lo[i]) * (hi[i] - lo[i]);
    }
    (d.sqrt(), size.sqrt())
}

type Polygon = Vec<[f64; 4]>;

/// The control polygons of the two halves of a Bézier curve.
fn halves(polygon: &[[f64; 4]]) -> (Polygon, Polygon) {
    let mut b = polygon.to_vec();
    let (mut left, mut right) = (vec![b[0]], vec![b[b.len() - 1]]);
    while b.len() > 1 {
        b = b
            .windows(2)
            .map(|w| core::array::from_fn(|i| 0.5 * (w[0][i] + w[1][i])))
            .collect();
        left.push(b[0]);
        right.push(b[b.len() - 1]);
    }
    right.reverse();
    (left, right)
}

/// An exact component, ready for evaluation.
enum Exact {
    Line(Line),
    /// `o + x cos t + y sin t`.
    Conic {
        carrier: Box<BrepCurve>,
        o: Vec3,
        x: Vec3,
        y: Vec3,
    },
    Section(Box<Prepared>),
}

impl Exact {
    fn of(c: &Component) -> Exact {
        let conic = |carrier, f: &kgeom::frame::Frame, a: f64, b: f64| Exact::Conic {
            carrier: Box::new(carrier),
            o: f.origin(),
            x: f.x() * a,
            y: f.y() * b,
        };
        match c {
            Component::Line(l) => Exact::Line(*l),
            Component::Circle(k) => conic(BrepCurve::Circle(*k), k.frame(), k.radius(), k.radius()),
            Component::Ellipse(e) => conic(
                BrepCurve::Ellipse(*e),
                e.frame(),
                e.major_radius(),
                e.minor_radius(),
            ),
            Component::Curve(c) => Exact::Section(Box::new(c.prepare())),
        }
    }

    fn carrier(&self) -> BrepCurve {
        match self {
            Exact::Line(l) => BrepCurve::Line(*l),
            Exact::Conic { carrier, .. } => **carrier,
            Exact::Section(p) => BrepCurve::Intersection(*p.curve()),
        }
    }

    fn inside(&self, t: f64) -> bool {
        match self {
            Exact::Section(p) => match p.curve().domain() {
                Domain::Open { lo, hi } => lo < t && t < hi,
                Domain::Periodic { .. } => t.is_finite(),
            },
            _ => t.is_finite(),
        }
    }

    fn point<T: Num, const N: usize>(&self, t: Jet<T, N>) -> JV<T, N> {
        match self {
            Exact::Line(l) => {
                let (o, d) = (l.origin().to_array(), l.dir().to_array());
                core::array::from_fn(|i| t.scale(d[i]).add_s(T::cst(o[i])))
            }
            Exact::Conic { o, x, y, .. } => {
                let (s, c) = t.sincos();
                let (o, x, y) = (o.to_array(), x.to_array(), y.to_array());
                core::array::from_fn(|i| (c.scale(x[i]) + s.scale(y[i])).add_s(T::cst(o[i])))
            }
            Exact::Section(p) => p.point_t(t),
        }
    }

    fn at(&self, t: f64) -> [Vec3; 3] {
        let p = self.point::<f64, 3>(Jet::var(t));
        core::array::from_fn(|k| Vec3::new(p[0].d(k), p[1].d(k), p[2].d(k)))
    }

    /// The nearest point reached from parameter `t`.
    fn refine(&self, p: Point3, t: f64) -> f64 {
        match self {
            Exact::Line(l) => (p - l.origin()).dot(l.dir()),
            Exact::Section(prep) => query::refine(prep, p, t),
            Exact::Conic { .. } => {
                let mut t = t;
                for _ in 0..40 {
                    let [c, d1, d2] = self.at(t);
                    let r = c - p;
                    let h = d1.norm_sq() + r.dot(d2);
                    if h.is_nan() || h <= 0.0 {
                        break;
                    }
                    let step = (r.dot(d1) / h).clamp(-0.5, 0.5);
                    t -= step;
                    if step.abs() <= 1e-15 * (1.0 + t.abs()) {
                        break;
                    }
                }
                t
            }
        }
    }

    /// Parameter and distance of the nearest point.
    fn nearest(&self, p: Point3) -> Option<(f64, f64)> {
        match self {
            Exact::Section(prep) => query::nearest(prep, p),
            Exact::Line(_) => {
                let t = self.refine(p, 0.0);
                Some((t, self.at(t)[0].dist(p)))
            }
            Exact::Conic { o, x, y, .. } => {
                let q = p - *o;
                let near = kcore::math::atan2(q.dot(*y) / y.norm_sq(), q.dot(*x) / x.norm_sq());
                (0..8)
                    .map(|k| {
                        let t = self.refine(p, near + f64::from(k) * core::f64::consts::FRAC_PI_4);
                        (t, self.at(t)[0].dist(p))
                    })
                    .min_by(|a, b| a.1.total_cmp(&b.1))
            }
        }
    }

    /// Certified upper bound on the distance from `p` to the point at `t`.
    fn distance(&self, t: f64, p: Point3) -> f64 {
        if !self.inside(t) {
            return f64::INFINITY;
        }
        let x = self.point::<Iv, 1>(Jet::cst(Iv::pt(t)));
        let q = p.to_array();
        let d: JV<Iv, 1> = core::array::from_fn(|i| x[i].add_s(Iv::pt(-q[i])));
        jdot(&d, &d).sqrt().v().hi()
    }
}

/// Why one component was not proven to carry the approximation.
enum Miss {
    /// The approximation is this far from it somewhere.
    Off(f64),
    Undecided,
}

struct Follower<'a> {
    approx: &'a Approximant,
    exact: &'a Exact,
    tol: f64,
    /// Whether `t` increases along the approximation (`±1`).
    sign: f64,
    budget: usize,
    deviation: f64,
}

impl Follower<'_> {
    /// `dt/ds` of the pairing at a matched pair of points.
    fn slope(&self, piece: usize, s: f64, t: f64) -> f64 {
        let d = self.exact.at(t)[1];
        let m = self.approx.pieces[piece].derivative(s).dot(d) / d.norm_sq();
        if m.is_finite() { m } else { 0.0 }
    }

    /// Prove the cells (chained, in order) starting from parameter `t`;
    /// returns the parameter at the last cell's end.
    fn follow(
        &mut self,
        cells: impl DoubleEndedIterator<Item = Cell>,
        t: f64,
    ) -> Result<f64, Miss> {
        let mut stack: Vec<Cell> = cells.rev().collect();
        let mut t = t;
        while let Some(cell) = stack.pop() {
            self.budget = self.budget.checked_sub(1).ok_or(Miss::Undecided)?;
            let Cell { piece, from, to } = cell;
            let step = to - from;
            let (start, target) = (
                self.slope(piece, from, t),
                self.approx.pieces[piece].eval(to),
            );
            let next = self.exact.refine(target, t + start * step);
            let way = (next - t) * step * self.sign;
            if way > 0.0 && self.exact.inside(next) {
                let pairing = self.pairing(&cell, [t, next], start);
                // A short Taylor form settles most cells; a long one the rest.
                let mut bound = self.bound::<5>(&cell, &pairing);
                if bound > self.tol {
                    bound = self.bound::<9>(&cell, &pairing);
                }
                if bound <= self.tol {
                    self.deviation = self.deviation.max(bound);
                    t = next;
                    continue;
                }
            }
            // Clearly off at the cell's end: no subdivision will help.
            let off = self.exact.nearest(target).map_or(f64::INFINITY, |n| n.1);
            if off > self.tol {
                return Err(Miss::Off(off));
            }
            let middle = 0.5 * (from + to);
            if step.abs() <= FLOOR {
                return Err(Miss::Undecided);
            }
            stack.push(Cell {
                piece,
                from: middle,
                to,
            });
            stack.push(Cell {
                piece,
                from,
                to: middle,
            });
        }
        Ok(t)
    }

    /// A monotone `t` over a cell for `C(t)` to keep up with the
    /// approximation, by its coefficients in `z ∈ [−½, ½]`: the quintic with
    /// the feet and slopes at the ends and the middle, or, should that not be
    /// monotone, the cubic with the end slopes limited so that it is.
    fn pairing(&self, cell: &Cell, [t0, t1]: [f64; 2], start: f64) -> [f64; 6] {
        let Cell { piece, from, to } = *cell;
        let (step, rise, middle) = (to - from, t1 - t0, 0.5 * (from + to));
        let m0 = start * step;
        let m1 = self.slope(piece, to, t1) * step;
        let mean = 0.5 * (t0 + t1);
        let t = self
            .exact
            .refine(self.approx.pieces[piece].eval(middle), mean);
        let m = self.slope(piece, middle, t) * step;
        let (e, f) = (mean - t, 0.5 * (m1 - m0));
        let (o, g) = (0.5 * rise, 0.5 * (m0 + m1));
        let quintic = [
            t,
            m,
            8.0 * e - f,
            20.0 * o - 8.0 * m - 2.0 * g,
            4.0 * (f - 4.0 * e),
            16.0 * m + 8.0 * g - 48.0 * o,
        ];
        let rate = |lo: f64, hi: f64| {
            let z = Iv::new(lo, hi);
            let rates = [1.0, 2.0, 3.0, 4.0, 5.0].iter().zip(&quintic[1..]);
            rates
                .rev()
                .fold(Iv::pt(0.0), |sum, (k, c)| sum * z + Iv::pt(*k) * Iv::pt(*c))
        };
        if [rate(-0.5, 0.0), rate(0.0, 0.5)]
            .iter()
            .all(|r| (*r * Iv::pt(rise)).lo() > 0.0)
        {
            return quintic;
        }
        // End slopes within [0, 3] times the rise make the cubic monotone.
        let [m0, m1] = [m0, m1].map(|m| (m / rise).clamp(0.0, 3.0) * rise);
        let (sum, turn) = (m0 + m1, m1 - m0);
        [
            mean - 0.125 * turn,
            1.5 * rise - 0.25 * sum,
            0.5 * turn,
            sum - 2.0 * rise,
            0.0,
            0.0,
        ]
    }

    /// Certified bound on `|A(s) − C(t(s))|` over a cell, where `t` is the
    /// pairing. `N` orders of the Taylor form are used.
    fn bound<const N: usize>(&self, cell: &Cell, pairing: &[f64; 6]) -> f64 {
        let middle = 0.5 * (cell.from + cell.to);
        let series = self.approx.pieces[cell.piece].series(middle);
        // Everything in `z = y − ½ ∈ [−½, ½]`.
        let difference = |z: Iv| -> JV<Iv, N> {
            let y = Jet::<Iv, N>::var(z);
            let mut t = y.scale(pairing[5]);
            for &c in pairing[1..5].iter().rev() {
                t = t.add_s(Iv::pt(c)) * y;
            }
            let exact = self.exact.point(t.add_s(Iv::pt(pairing[0])));
            // `middle` is rounded: the shift from the true middle is within
            // one ulp of 1 and enters as a widening of `z · step`.
            let slack = Iv::new(-f64::EPSILON, f64::EPSILON);
            let mut x = Jet::<Iv, N>::var(z).mul_s(Iv::pt(cell.to) - Iv::pt(cell.from));
            x.c[0] = x.c[0] + slack;
            let a = self.approx.horner(&series, x);
            core::array::from_fn(|i| a[i] - exact[i])
        };
        let (over, at) = (difference(Iv::new(-0.5, 0.5)), difference(Iv::pt(0.0)));
        let mut square = 0.0;
        for (over, at) in over.iter().zip(&at) {
            let mut sum = over.c[N - 1].mag();
            for coefficient in at.c[..N - 1].iter().rev() {
                sum = 0.5 * sum + coefficient.mag();
            }
            square += sum * sum;
        }
        let bound = square.sqrt() * (1.0 + 64.0 * f64::EPSILON);
        if bound.is_nan() { f64::INFINITY } else { bound }
    }
}

impl Approximant {
    /// The point `Σ series[j] xʲ`.
    fn horner<const N: usize>(&self, series: &[Pole], x: Jet<Iv, N>) -> JV<Iv, N> {
        let mut h = [Jet::<Iv, N>::f(0.0); 4];
        for c in series.iter().rev() {
            for (h, c) in h.iter_mut().zip(c) {
                *h = (*h * x).add_s(*c);
            }
        }
        let [a, b, c, w] = h;
        if self.rational {
            [a.div(w), b.div(w), c.div(w)]
        } else {
            [a, b, c]
        }
    }
}

/// Sine of the angle between the two surfaces at a point.
fn transversality(a: &Quad, b: &Quad, p: Point3) -> f64 {
    match (a.normal(p.to_array()), b.normal(p.to_array())) {
        (Some(x), Some(y)) => x.cross(y).norm(),
        _ => 0.0,
    }
}

/// The exact carrier of an edge between a face on `a` and a face on `b` whose
/// curve is given as `approx`, and the edge's range on it.
///
/// `ends` are the edge's vertices in the direction of `approx`; the edge may
/// be a part of `approx`, or, on a closed one, run through its origin. Every
/// distance (the approximation from the exact arc, the vertices from the
/// exact curve) must be certified within `tolerance`.
pub fn recover(
    a: &BrepSurface,
    b: &BrepSurface,
    approx: &Approximant,
    ends: &Ends,
    tolerance: f64,
) -> Result<Recovered, RecoverError> {
    if !(tolerance.is_finite() && tolerance > 0.0) {
        return Err(RecoverError::InvalidInput("tolerance is not positive"));
    }
    let marked = match *ends {
        Ends::Arc(p, q) => finite(p) && finite(q),
        Ends::Loop(p) => finite(p),
        Ends::Ring => true,
    };
    if !marked {
        return Err(RecoverError::InvalidInput("an end is not finite"));
    }
    let cells = approx.span(ends, tolerance)?;
    if cells.len() < 2 {
        return Err(RecoverError::Extent("the span is empty"));
    }
    let section = components(a, b).map_err(RecoverError::Section)?;
    // Start where the surfaces cross most steeply: there the components are
    // farthest apart and none crosses itself.
    let (qa, qb) = (Quad::of(a), Quad::of(b));
    let mut anchor = (0, -1.0);
    for (k, c) in cells.iter().enumerate().skip(1) {
        let angle = transversality(&qa, &qb, approx.pieces[c.piece].eval(c.from));
        if angle > anchor.1 + 1e-12 {
            anchor = (k, angle);
        }
    }
    let k = anchor.0;
    let mut found: Option<Recovered> = None;
    let (mut nearest_miss, mut undecided) = (f64::INFINITY, false);
    let mut failure = None;
    for component in &section.components {
        let exact = Exact::of(component);
        match along(approx, &cells, k, &exact, tolerance) {
            Ok((from, to, deviation)) => {
                match extent(&exact, ends, from, to, deviation, tolerance) {
                    Ok(_) if found.is_some() => {
                        return Err(RecoverError::Undecided(
                            "two components lie within the tolerance",
                        ));
                    }
                    Ok(r) => found = Some(r),
                    Err(e) => failure = Some(e),
                }
            }
            Err(Miss::Off(d)) => nearest_miss = nearest_miss.min(d),
            Err(Miss::Undecided) => undecided = true,
        }
    }
    match (found, failure) {
        // A component that could not be excluded leaves the choice open.
        (Some(_), _) | (None, None) if undecided => Err(RecoverError::Undecided(
            "distance of the curve from the intersection",
        )),
        (Some(r), _) => Ok(r),
        (None, Some(e)) => Err(e),
        (None, None) => Err(RecoverError::OffIntersection {
            distance: nearest_miss,
        }),
    }
}

/// Follow the cells along one component, both ways from the start of cell
/// `k`: the parameters at the span's two ends and the certified deviation.
fn along(
    approx: &Approximant,
    cells: &[Cell],
    k: usize,
    exact: &Exact,
    tol: f64,
) -> Result<(f64, f64, f64), Miss> {
    let Cell { piece, from, .. } = cells[k];
    let p = approx.pieces[piece].eval(from);
    let (t, d) = exact.nearest(p).ok_or(Miss::Off(f64::INFINITY))?;
    if d.is_nan() || d > tol {
        return Err(Miss::Off(d));
    }
    let mut follower = Follower {
        approx,
        exact,
        tol,
        sign: 1.0,
        budget: CELL_BUDGET + 8 * cells.len(),
        deviation: 0.0,
    };
    // The direction at the anchor; the chord of the next cell where the
    // approximation stands still.
    let mut lead = follower.slope(piece, from, t);
    if lead == 0.0 {
        let chord = approx.pieces[piece].eval(cells[k].to) - p;
        lead = chord.dot(exact.at(t)[1]);
    }
    follower.sign = if lead < 0.0 { -1.0 } else { 1.0 };
    let end = follower.follow(cells[k..].iter().copied(), t)?;
    let back = cells[..k].iter().rev().map(|c| Cell {
        piece: c.piece,
        from: c.to,
        to: c.from,
    });
    let start = follower.follow(back, t)?;
    Ok((start, end, follower.deviation))
}

/// `t` reduced into `[0, period)`.
fn reduce(t: f64, period: f64) -> f64 {
    let t = wrap(t, 0.0, period);
    if t < period { t } else { 0.0 }
}

/// The edge's range from its ends, given the parameters `from → to` of the
/// approximation's span.
fn extent(
    exact: &Exact,
    ends: &Ends,
    from: f64,
    to: f64,
    deviation: f64,
    tol: f64,
) -> Result<Recovered, RecoverError> {
    let carrier = exact.carrier();
    let period = carrier.period();
    let reversed = to < from;
    let settle = |p: Point3, near: f64| {
        // Restarted from a coarse value, so the digits depend on the point
        // and the curve only, not on how the approximation led there.
        let coarse = (exact.refine(p, near) * GRID).round() / GRID;
        let t = exact.refine(p, coarse);
        let distance = exact.distance(t, p);
        if distance <= tol && exact.at(t)[0].dist(exact.at(near)[0]) <= 8.0 * tol {
            Ok(t)
        } else {
            Err(RecoverError::EndOffCurve { distance })
        }
    };
    let once_around = |period: Option<f64>| match period {
        Some(p) if ((to - from).abs() - p).abs() <= 1e-3 * p => Ok(p),
        Some(_) => Err(RecoverError::Extent(
            "a closed edge does not run once around its curve",
        )),
        None => Err(RecoverError::Extent("a closed edge on an open component")),
    };
    let range = match *ends {
        Ends::Ring => (0.0, once_around(period)?),
        Ends::Loop(p) => {
            let period = once_around(period)?;
            let t = reduce(settle(p, from)?, period);
            (t, t + period)
        }
        Ends::Arc(p, q) => {
            let (t0, t1) = (settle(p, from)?, settle(q, to)?);
            let (lo, hi) = if reversed { (t1, t0) } else { (t0, t1) };
            if lo.partial_cmp(&hi) != Some(core::cmp::Ordering::Less) {
                return Err(RecoverError::Extent("the ends coincide on the curve"));
            }
            match period {
                Some(period) if hi - lo >= period => {
                    return Err(RecoverError::Extent("an arc longer than its closed curve"));
                }
                Some(period) => {
                    let start = reduce(lo, period);
                    (start, start + (hi - lo))
                }
                None => (lo, hi),
            }
        }
    };
    Ok(Recovered {
        carrier,
        range,
        reversed,
        deviation,
    })
}

#[cfg(test)]
#[path = "recover_tests.rs"]
mod tests;
