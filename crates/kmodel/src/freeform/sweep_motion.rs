//! Rigid motions of a plane as splines with a certified deviation.
//!
//! A profile point `(x, y)` carried by a moving frame runs along
//! `o(t) + x u(t) + y v(t)`. This is linear in the three vector functions,
//! so splines for them give every swept surface and every swept edge at
//! once, as tensor products with the profile's own spline: neighbours agree
//! on their common edge exactly, and one bound for `o`, `u` and `v` bounds
//! the distance of the whole boundary from the ideal sweep.
//!
//! Translations and turns are members of the class. Any other motion is
//! interpolated on cells by polynomials of degree seven that share value
//! and three derivatives with it at both ends. The error of that
//! interpolation is the eighth Taylor coefficient over the cell, which
//! interval jets enclose; the distance between the interpolant and the
//! *stored* spline is added from their Bernstein coefficients.

use kgeom::nurbs::{NurbsCurve, NurbsSurface, Piecewise};
use kgeom::vec::{Point2, Point3, Vec3};

use super::arc::{Arc, Span};
use super::bern::span_coefficients;
use super::{FreeformError, SplineCurve, SplineSurface, make};
use crate::ssi::num::{Iv, JV, Jet, Num, jcross, jdot, jvec};

/// Degree of a fitted motion.
const DEGREE: usize = 7;
/// Taylor coefficients taken: up to the one that bounds the error.
const TERMS: usize = 9;
/// Coefficients shared with the ideal motion at the end of a cell.
const SHARED: usize = 4;
/// Cells one path piece may take.
const CELLS: usize = 4096;
/// Smallest cell, as a share of the path piece.
const SMALLEST: f64 = 1e-7;
/// Relative mismatch of derivatives that counts as continuity.
const SAME: f64 = 1e-10;

/// A moving frame at one instant: the path point and the images of the
/// profile's axes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Station {
    /// Image of the profile's origin.
    pub o: Point3,
    /// Image of its `x` axis.
    pub u: Vec3,
    /// Image of its `y` axis.
    pub v: Vec3,
}

impl Station {
    /// Image of a profile point.
    pub fn at(&self, p: Point2) -> Point3 {
        self.o + (self.u * p.x + self.v * p.y)
    }
}

/// How the frame turns about the path.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Turning {
    /// No rotation about the tangent at any instant.
    Minimal,
    /// A constant angle to a reference frame `(e, f)`: `f` is the part of
    /// `direction` normal to the path and `e = f × t`; then
    /// `u = cos · e + sin · f`.
    Fixed {
        /// Unit direction.
        direction: Vec3,
        /// Cosine and sine of the constant angle.
        angle: [f64; 2],
    },
}

/// Why a motion was not produced.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum MotionError {
    /// Certified: a profile point moves backwards, the profile reaches past
    /// the centre of curvature of the path.
    Folds {
        /// Path parameter.
        at: f64,
    },
    /// Neither forward motion nor a fold could be certified.
    FoldUndecided {
        /// Path parameter.
        at: f64,
    },
    /// The path runs along the fixed direction, or too close to tell.
    Parallel {
        /// Path parameter.
        at: f64,
    },
    /// A carrier refused.
    Carrier(FreeformError),
}

impl From<FreeformError> for MotionError {
    fn from(reason: FreeformError) -> Self {
        MotionError::Carrier(reason)
    }
}

/// A motion in spline form with bounds of `|o|`, `|u|` and `|v|` against
/// the ideal one.
#[derive(Debug, Clone, PartialEq)]
pub struct Motion {
    degree: usize,
    knots: Vec<f64>,
    rows: Vec<Station>,
    weights: Option<Vec<f64>>,
    /// Bounds of the distance of each part from the ideal motion.
    pub error: [f64; 3],
}

/// The profile's part in a surface: a spline in the plane.
#[derive(Debug, Clone, PartialEq)]
pub struct Section {
    /// Degree.
    pub degree: usize,
    /// Knots.
    pub knots: Vec<f64>,
    /// Controls.
    pub points: Vec<Point2>,
    /// Weights.
    pub weights: Option<Vec<f64>>,
}

impl Motion {
    /// The translation by `shift`.
    pub fn along(start: Station, shift: Vec3) -> Motion {
        let end = Station {
            o: start.o + shift,
            ..start
        };
        Motion {
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            rows: vec![start, end],
            weights: None,
            error: [0.0; 3],
        }
    }

    /// The turn about an axis by a positive angle of at most one turn.
    pub fn about(
        start: Station,
        origin: Point3,
        axis: Vec3,
        angle: f64,
    ) -> Result<Motion, FreeformError> {
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let circle = make::conic(zero, x, y, (0.0, angle))?;
        let c = circle.nurbs();
        let turned = |d: Vec3, r: Vec3| {
            let along = axis * d.dot(axis);
            let x = d - along;
            along + (x * r.x + axis.cross(x) * r.y)
        };
        let rows = c
            .points()
            .iter()
            .map(|&r| Station {
                o: origin + turned(start.o - origin, r),
                u: turned(start.u, r),
                v: turned(start.v, r),
            })
            .collect();
        Ok(Motion {
            degree: 2,
            knots: c.knots().as_slice().to_vec(),
            rows,
            weights: c.weights().map(<[f64]>::to_vec),
            error: [0.0; 3],
        })
    }

    /// The frame at the start and at the end.
    pub fn ends(&self) -> [Station; 2] {
        [self.rows[0], self.rows[self.rows.len() - 1]]
    }

    /// Make the last station another one that is the same up to rounding.
    pub fn end_at(&mut self, end: Station) {
        let last = self.rows.len() - 1;
        let old = core::mem::replace(&mut self.rows[last], end);
        let moved = [end.o - old.o, end.u - old.u, end.v - old.v];
        for (error, d) in self.error.iter_mut().zip(moved) {
            *error += d.norm();
        }
    }

    /// The motion in coordinates moved by `shift`, starting exactly at
    /// `start`, the moved first station up to rounding.
    pub fn moved(mut self, shift: Vec3, start: Station) -> Motion {
        for row in &mut self.rows {
            row.o += shift;
        }
        self.error[0] += (self.rows[0].o - start.o).norm();
        self.rows[0].o = start.o;
        self
    }

    /// Number of polynomial pieces.
    pub fn pieces(&self) -> usize {
        self.knots.windows(2).filter(|w| w[0] < w[1]).count()
    }

    /// Bound of the distance between a swept point and its ideal place for
    /// profile points within `extent` of the profile's origin in each
    /// coordinate, the rounding of the stored controls included.
    pub fn deviation(&self, extent: [f64; 2]) -> f64 {
        let [o, u, v] = self.error;
        let size = |f: fn(&Station) -> Vec3| {
            self.rows.iter().fold(0.0_f64, |m, r| {
                let d = f(r);
                m.max(d.x.abs()).max(d.y.abs()).max(d.z.abs())
            })
        };
        let reach = size(|s| s.o) + extent[0] * size(|s| s.u) + extent[1] * size(|s| s.v);
        o + u * extent[0] + v * extent[1] + 16.0 * f64::EPSILON * reach
    }

    /// The surface a section sweeps, `u` along the section and `v` along
    /// the motion.
    pub fn surface(&self, section: &Section) -> Result<SplineSurface, FreeformError> {
        let points = (section.points.iter())
            .flat_map(|&p| self.rows.iter().map(move |row| row.at(p)))
            .collect();
        let weights = (section.weights.is_some() || self.weights.is_some()).then(|| {
            let of = |w: &Option<Vec<f64>>, i: usize| w.as_ref().map_or(1.0, |w| w[i]);
            (0..section.points.len())
                .flat_map(|i| (0..self.rows.len()).map(move |j| (i, j)))
                .map(|(i, j)| of(&section.weights, i) * of(&self.weights, j))
                .collect()
        });
        NurbsSurface::new(
            section.degree,
            self.degree,
            section.knots.clone(),
            self.knots.clone(),
            points,
            weights,
        )
        .map_err(|_| FreeformError::Invalid("swept surface"))
        .and_then(SplineSurface::new)
    }

    /// The curve a profile point sweeps.
    pub fn rail(&self, p: Point2) -> Result<SplineCurve, FreeformError> {
        let points = self.rows.iter().map(|row| row.at(p)).collect();
        NurbsCurve::new(
            self.degree,
            self.knots.clone(),
            points,
            self.weights.clone(),
        )
        .map_err(|_| FreeformError::Invalid("swept curve"))
        .and_then(SplineCurve::new)
    }
}

type Jets = JV<Iv, TERMS>;

/// The ideal motion on a cell, as Taylor coefficients in `x ∈ [−1, 1]`.
struct Cell {
    a: f64,
    b: f64,
    /// `o, u, v` at the two ends.
    ends: [[Jets; 3]; 2],
    /// Bounds of the last coefficient over the cell.
    rest: [f64; 3],
    /// Bound of the angle between the frame described and the ideal one.
    drift: f64,
}

/// Bound of the Euclidean norm of the coefficients of order `k`.
fn size(j: &Jets, k: usize) -> f64 {
    super::ring::norm(&[j[0].c[k], j[1].c[k], j[2].c[k]]).hi()
}

fn middle(j: &Jets, k: usize) -> Vec3 {
    Vec3::new(j[0].c[k].mid(), j[1].c[k].mid(), j[2].c[k].mid())
}

/// `cos · a + sin · b`.
fn turned(a: &Jets, b: &Jets, (sin, cos): (Jet<Iv, TERMS>, Jet<Iv, TERMS>)) -> Jets {
    core::array::from_fn(|k| a[k] * cos + b[k] * sin)
}

fn scaled(a: &Jets, by: Jet<Iv, TERMS>) -> Jets {
    core::array::from_fn(|k| a[k] * by)
}

/// Part of a vector normal to a unit vector, normalized.
fn across(d: &Jets, t: &Jets) -> Jets {
    let along = jdot(d, t);
    let r: Jets = core::array::from_fn(|k| d[k] - t[k] * along);
    let one = Jet::f(1.0);
    scaled(&r, one.div(jdot(&r, &r).sqrt()))
}

/// Position, unit tangent and speed along a cell at `x`.
fn path(arc: &Arc, span: &Span, m: f64, e: f64, x: Iv) -> (Jets, Jets, Jet<Iv, TERMS>) {
    let c: JV<Iv, { TERMS + 1 }> = arc.about(span, m, e, Jet::var(x));
    let o = c.map(|c| Jet {
        c: core::array::from_fn(|k| c.c[k]),
    });
    let d: Jets = c.map(|c| Jet {
        c: core::array::from_fn(|k| c.c[k + 1].scale((k + 1) as f64)),
    });
    let speed = jdot(&d, &d).sqrt();
    (o, scaled(&d, Jet::f(1.0).div(speed)), speed)
}

/// The derivative; its last coefficient is unknown.
fn rate(j: &Jet<Iv, TERMS>) -> Jet<Iv, TERMS> {
    Jet {
        c: core::array::from_fn(|k| {
            if k + 1 < TERMS {
                j.c[k + 1].scale((k + 1) as f64)
            } else {
                Iv::WHOLE
            }
        }),
    }
}

/// Frames `(u, v)` along a cell at chosen places, for one kind of turning.
trait Frames {
    fn at(&self, t: &Jets, angle: Iv) -> [Jets; 2];
    /// Rate of the angle the frame turns against its reference.
    fn turn(&self, t: &Jets) -> Jet<Iv, TERMS>;
}

/// The reference `u` is the part of a constant vector normal to the path;
/// the frame turns against it so as not to turn about the tangent.
struct Minimal(Vec3);

impl Minimal {
    fn reference(&self, t: &Jets) -> [Jets; 2] {
        let e = across(&jvec(self.0.to_array()), t);
        [e, jcross(t, &e)]
    }
}

impl Frames for Minimal {
    fn at(&self, t: &Jets, angle: Iv) -> [Jets; 2] {
        let [e, f] = self.reference(t);
        let rate = self.turn(t);
        let angle = Jet {
            c: core::array::from_fn(|k| match k {
                0 => angle,
                k => rate.c[k - 1].div(Iv::pt(k as f64)),
            }),
        };
        let (sin, cos) = angle.sincos();
        [turned(&e, &f, (sin, cos)), turned(&f, &e, (-sin, cos))]
    }

    fn turn(&self, t: &Jets) -> Jet<Iv, TERMS> {
        let [e, f] = self.reference(t);
        let rates: Jets = core::array::from_fn(|k| rate(&e[k]));
        -jdot(&rates, &f)
    }
}

/// `v` at a constant angle to the part of a direction normal to the path.
struct Fixed(Vec3, [f64; 2]);

impl Frames for Fixed {
    fn at(&self, t: &Jets, _: Iv) -> [Jets; 2] {
        let f = across(&jvec(self.0.to_array()), t);
        let e = jcross(&f, t);
        let [cos, sin] = self.1.map(Jet::f);
        [turned(&e, &f, (sin, cos)), turned(&f, &e, (-sin, cos))]
    }

    fn turn(&self, _: &Jets) -> Jet<Iv, TERMS> {
        Jet::f(0.0)
    }
}

/// The constant angle of a frame against the reference frame of a direction.
pub fn fixed_angle(direction: Vec3, tangent: Vec3, u: Vec3) -> Option<[f64; 2]> {
    let f = (direction - tangent * direction.dot(tangent)).normalized()?;
    let e = f.cross(tangent);
    let d = Vec3::new(u.dot(e), u.dot(f), 0.0).normalized()?;
    Some([d.x, d.y])
}

/// The verdict on one cell.
enum Verdict {
    Fine(Box<Cell>, Station),
    Refine,
}

/// One path piece to follow.
pub struct Follow<'a> {
    /// The path.
    pub arc: &'a Arc,
    /// Its parameter range, in the direction of travel.
    pub range: (f64, f64),
    /// The frame rule.
    pub turning: Turning,
    /// Boxes that together hold the profile's outline.
    pub outline: &'a [[Iv; 2]],
    /// Largest distances of the profile from its axes.
    pub extent: [f64; 2],
    /// Aimed deviation.
    pub tolerance: f64,
}

impl Follow<'_> {
    /// Fit the motion that starts at `start`, whose origin is on the path
    /// and whose plane is normal to it. The result is cut where the path
    /// has no continuous curvature, since surfaces have a crease in their
    /// parametrization there.
    pub fn fit(&self, start: Station) -> Result<Vec<Motion>, MotionError> {
        let whole = self.range.1 - self.range.0;
        let mut cells: Vec<Cell> = Vec::new();
        let (mut now, mut drift) = (start, 0.0);
        let spans = self.arc.spans(self.range);
        let mut stack: Vec<(Span, f64, f64)> =
            spans.iter().rev().map(|s| (*s, s.lo, s.hi)).collect();
        while let Some((span, a, b)) = stack.pop() {
            match self.cell(&span, (a, b), now, &mut drift)? {
                Verdict::Fine(cell, next) => {
                    cells.push(*cell);
                    now = next;
                }
                Verdict::Refine => {
                    let m = 0.5 * (a + b);
                    if b - a < SMALLEST * whole || !(a < m && m < b) {
                        return Err(self.obstacle(&span, m, now));
                    }
                    stack.push((span, m, b));
                    stack.push((span, a, m));
                }
            }
            if cells.len() + stack.len() > CELLS {
                return Err(FreeformError::Limit("cells of a swept path").into());
            }
        }
        assemble(&cells, start, self.extent, usize::MAX).map_err(Into::into)
    }

    fn cell(
        &self,
        span: &Span,
        (a, b): (f64, f64),
        now: Station,
        drift: &mut f64,
    ) -> Result<Verdict, MotionError> {
        match self.turning {
            Turning::Minimal => self.measured(span, (a, b), now, drift, &Minimal(now.u)),
            Turning::Fixed { direction, angle } => {
                self.measured(span, (a, b), now, drift, &Fixed(direction, angle))
            }
        }
    }

    fn measured(
        &self,
        span: &Span,
        (a, b): (f64, f64),
        now: Station,
        drift: &mut f64,
        frames: &impl Frames,
    ) -> Result<Verdict, MotionError> {
        let m = 0.5 * (a + b);
        let at = |x: Iv| path(self.arc, span, m, b, x);
        let low = (Iv::pt(a) - Iv::pt(m)).div(Iv::pt(b) - Iv::pt(m));
        let all = low.hull(Iv::pt(1.0));
        let (o, t, speed) = at(all);
        // The angle at the end: Taylor's formula about the middle.
        let steady = frames.turn(&t);
        let middle_rate = frames.turn(&at(Iv::ZERO).1);
        let mut angle = Iv::ZERO;
        for k in (0..TERMS - 2).step_by(2) {
            angle = angle + middle_rate.c[k].scale(2.0).div(Iv::pt((k + 1) as f64));
        }
        let last = steady.c[TERMS - 2].mag() * 2.0 / (TERMS - 1) as f64;
        angle = angle + Iv::new(-last, last);
        let over = Iv::ZERO.hull(steady.c[0].scale(2.0)).hull(angle);
        let [u, v] = frames.at(&t, over);
        // Profile points move forward: |C′| > (x u + y v) · t′.
        let forward = |t: &Jets, u: &Jets, v: &Jets, speed: Iv, p: &[Iv; 2]| {
            let bend: [Iv; 3] = core::array::from_fn(|k| t[k].c[1]);
            let along = |d: &Jets| (0..3).fold(Iv::ZERO, |s, k| s + d[k].c[0] * bend[k]);
            speed - along(u) * p[0] - along(v) * p[1]
        };
        let clear = (self.outline.iter()).all(|p| forward(&t, &u, &v, speed.c[0], p).lo() > 0.0);
        if !clear {
            let (_, t, speed) = at(Iv::ZERO);
            let near = Iv::ZERO.hull(angle);
            let [u, v] = frames.at(&t, near);
            if (self.outline.iter()).any(|p| forward(&t, &u, &v, speed.c[0], p).hi() < 0.0) {
                return Err(MotionError::Folds { at: m });
            }
        }
        let rest = [&o, &u, &v].map(|j| size(j, TERMS - 1));
        let [reach_x, reach_y] = self.extent;
        let error = rest[0] + rest[1] * reach_x + rest[2] * reach_y;
        let close = error <= 0.5 * self.tolerance;
        if !clear || !close {
            return Ok(Verdict::Refine);
        }
        let ends = [(low, Iv::ZERO), (Iv::pt(1.0), angle)].map(|(x, angle)| {
            let (o, t, _) = at(x);
            let [u, v] = frames.at(&t, angle);
            [o, u, v]
        });
        // The reference starts at the frame only up to rounding.
        let off = |j: &Jets, d: Vec3| {
            super::ring::norm(&core::array::from_fn(|k| {
                j[k].c[0] - Iv::pt(d.to_array()[k])
            }))
            .hi()
        };
        let mut turned = 1.01 * off(&ends[0][1], now.u);
        let [_, u, v] = &ends[1];
        let next = Station {
            o: middle(&ends[1][0], 0),
            u: middle(u, 0),
            v: middle(v, 0),
        };
        turned += 1.01 * off(u, next.u);
        if self.turning == Turning::Minimal {
            // The angle is known up to the remainder of its quadrature, and
            // what is lost adds up along the path: each cell may lose its
            // share of the tolerance. Rounding is counted, but smaller cells
            // would not lessen it.
            let share = 0.4 * self.tolerance * (b - a) / (self.range.1 - self.range.0);
            let within = last * (reach_x + reach_y) <= share;
            if !within {
                return Ok(Verdict::Refine);
            }
            *drift += turned;
        }
        let cell = Cell {
            a,
            b,
            ends,
            rest,
            drift: *drift,
        };
        Ok(Verdict::Fine(Box::new(cell), next))
    }

    /// What kept a small cell from being accepted.
    fn obstacle(&self, span: &Span, at: f64, _: Station) -> MotionError {
        let (_, t, speed) = path(self.arc, span, at, at + 1.0, Iv::ZERO);
        if speed.c[0].lo() <= 0.0 || !speed.c[0].is_finite() {
            return FreeformError::Irregular { at: [at, 0.0] }.into();
        }
        if let Turning::Fixed { direction, .. } = self.turning {
            let d = middle(&t, 0).cross(direction).norm();
            if d < 1e-3 {
                return MotionError::Parallel { at };
            }
        }
        MotionError::FoldUndecided { at }
    }
}

/// Bernstein coefficients of the interpolant of a cell.
fn interpolant(ends: [&Jets; 2]) -> [[Iv; 3]; DEGREE + 1] {
    let binomial =
        |n: usize, k: usize| (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64);
    core::array::from_fn(|i| {
        let (end, i, step) = if i < SHARED {
            (ends[0], i, 2.0)
        } else {
            (ends[1], DEGREE - i, -2.0)
        };
        core::array::from_fn(|k| {
            let mut power = 1.0;
            (0..=i).fold(Iv::ZERO, |sum, j| {
                let share = Iv::pt(binomial(i, j) * power).div(Iv::pt(binomial(DEGREE, j)));
                power *= step;
                sum + end[k].c[j] * share
            })
        })
    })
}

/// How many derivatives two cells share where they meet.
fn continuity(before: &Cell, after: &Cell, extent: [f64; 2]) -> usize {
    let (h, k) = (before.b - before.a, after.b - after.a);
    let wide = h.max(k);
    let weigh = |f: &dyn Fn(usize) -> f64| f(0) + f(1) * extent[0] + f(2) * extent[1];
    // Coefficients rescaled to the wider cell, so that all are lengths.
    let scale = |width: f64, j: usize| (0..j).fold(1.0, |acc, _| acc * wide / width);
    let speed = weigh(&|i| middle(&before.ends[1][i], 1).norm() * scale(h, 1));
    let noise = SAME * speed + 1e-13 * weigh(&|i| middle(&before.ends[1][i], 0).norm().min(1.0));
    (1..SHARED)
        .take_while(|&j| {
            let gap = weigh(&|i| {
                let (p, q) = (&before.ends[1][i], &after.ends[0][i]);
                (middle(p, j) * scale(h, j) - middle(q, j) * scale(k, j)).norm()
            });
            gap <= noise
        })
        .count()
}

/// Join cells into motions, cut where not even the first derivative is
/// continuous and after `most` cells.
fn assemble(
    cells: &[Cell],
    start: Station,
    extent: [f64; 2],
    most: usize,
) -> Result<Vec<Motion>, FreeformError> {
    let mut out: Vec<Motion> = Vec::new();
    let mut from = 0;
    while from < cells.len() {
        let mut orders = Vec::new();
        let mut to = from + 1;
        while to < cells.len() && to - from < most {
            match continuity(&cells[to - 1], &cells[to], extent) {
                0 => break,
                order => orders.push(order),
            }
            to += 1;
        }
        let first = out.last().map_or(start, |m| m.ends()[1]);
        out.push(joined(&cells[from..to], orders, first)?);
        from = to;
    }
    Ok(out)
}

fn joined(cells: &[Cell], orders: Vec<usize>, start: Station) -> Result<Motion, FreeformError> {
    const BAD: FreeformError = FreeformError::Invalid("fitted motion");
    let breaks: Vec<f64> = core::iter::once(cells[0].a)
        .chain(cells.iter().map(|c| c.b))
        .collect();
    let ideal: Vec<[[[Iv; 3]; DEGREE + 1]; 3]> = cells
        .iter()
        .map(|c| core::array::from_fn(|i| interpolant([&c.ends[0][i], &c.ends[1][i]])))
        .collect();
    let mut knots = Vec::new();
    let mut parts: [Vec<Vec3>; 3] = Default::default();
    for (i, part) in parts.iter_mut().enumerate() {
        let pieces = ideal
            .iter()
            .map(|c| {
                c[i].map(|p| [p[0].mid(), p[1].mid(), p[2].mid(), 1.0])
                    .to_vec()
            })
            .collect();
        let form = Piecewise::new(breaks.clone(), pieces, orders.clone()).map_err(|_| BAD)?;
        let (k, rows) = form.spline(&orders).map_err(|_| BAD)?;
        knots = k;
        *part = rows.iter().map(|r| Vec3::new(r[0], r[1], r[2])).collect();
    }
    // Consecutive motions share their stations bit for bit.
    [parts[0][0], parts[1][0], parts[2][0]] = [start.o, start.u, start.v];
    let mut error = [0.0_f64; 3];
    let mut r = DEGREE;
    for (cell, ideal) in cells.iter().zip(&ideal) {
        while knots[r + 1] <= cell.a {
            r += 1;
        }
        for i in 0..3 {
            let stored = span_coefficients(&knots, DEGREE, r, (cell.a, cell.b), |j| {
                let p = parts[i][j];
                [Iv::pt(p.x), Iv::pt(p.y), Iv::pt(p.z), Iv::ZERO]
            });
            let off = (stored.iter().zip(&ideal[i])).fold(0.0_f64, |worst, (s, p)| {
                let d = core::array::from_fn(|k| s[k] - p[k]);
                worst.max(super::ring::norm(&d).hi())
            });
            let drift = if i == 0 { 0.0 } else { cell.drift };
            error[i] = error[i].max(off + cell.rest[i] + drift);
        }
    }
    if !error.iter().all(|e| e.is_finite()) {
        return Err(BAD);
    }
    let [o, u, v] = parts;
    let rows = (o.into_iter().zip(u).zip(v))
        .map(|((o, u), v)| Station { o, u, v })
        .collect();
    Ok(Motion {
        degree: DEGREE,
        knots,
        rows,
        weights: None,
        error,
    })
}

/// A screw motion about an axis, the profile's `x` axis pointing away from
/// the axis and its `y` axis along it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Screw {
    /// Image of the profile's origin at the start: on the axis.
    pub origin: Point3,
    /// Unit direction of the axis.
    pub axis: Vec3,
    /// Unit direction of the profile's `x` axis at the start.
    pub toward: Vec3,
    /// Total turned angle, positive.
    pub angle: f64,
    /// Rise along the axis per radian.
    pub rise: f64,
    /// Motion away from the axis per radian.
    pub growth: f64,
    /// Turn left-handed about the axis.
    pub left: bool,
}

impl Screw {
    /// Fit the motion, at most `most` polynomial pieces in one part.
    pub fn fit(
        &self,
        extent: [f64; 2],
        tolerance: f64,
        most: usize,
    ) -> Result<Vec<Motion>, FreeformError> {
        let side = self.axis.cross(self.toward) * if self.left { -1.0 } else { 1.0 };
        let jets = |m: f64, e: f64, x: Iv| -> [Jets; 3] {
            let angle = (Jet::<Iv, TERMS>::var(x))
                .mul_s(Iv::pt(e) - Iv::pt(m))
                .add_s(Iv::pt(m));
            let (sin, cos) = angle.sincos();
            let [a, b, n, p] = [self.toward, side, self.axis, self.origin].map(|v| v.to_array());
            let u: Jets = core::array::from_fn(|k| cos.scale(a[k]) + sin.scale(b[k]));
            let o = core::array::from_fn(|k| {
                Jet::f(p[k]) + angle.scale(self.rise).scale(n[k]) + u[k] * angle.scale(self.growth)
            });
            [o, u, jvec(n)]
        };
        // All cells have one width: the motion is alike everywhere but for
        // the distance from the axis.
        let mut count = (self.angle / 0.8).ceil().max(1.0) as usize;
        loop {
            if count > 64 * CELLS {
                return Err(FreeformError::Limit("cells of a helix"));
            }
            let at = |k: usize| {
                if k == count {
                    self.angle
                } else {
                    self.angle * k as f64 / count as f64
                }
            };
            let mut cells = Vec::with_capacity(count);
            for k in 0..count {
                let (a, b) = (at(k), at(k + 1));
                let m = 0.5 * (a + b);
                let low = (Iv::pt(a) - Iv::pt(m)).div(Iv::pt(b) - Iv::pt(m));
                let rest = jets(m, b, low.hull(Iv::pt(1.0))).map(|j| size(&j, TERMS - 1));
                let error = rest[0] + rest[1] * extent[0] + rest[2] * extent[1];
                let close = error <= 0.5 * tolerance;
                if !close {
                    break;
                }
                cells.push(Cell {
                    a,
                    b,
                    ends: [jets(m, b, low), jets(m, b, Iv::pt(1.0))],
                    rest,
                    drift: 0.0,
                });
            }
            if cells.len() == count {
                let start = Station {
                    o: self.origin,
                    u: self.toward,
                    v: self.axis,
                };
                return assemble(&cells, start, extent, most);
            }
            count += count.div_ceil(4);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use kcore::math::sincos;
    use std::sync::Arc as Shared;

    fn eval(m: &Motion, p: Point2, t: f64) -> Point3 {
        m.rail(p).unwrap().eval(t)
    }

    /// The error bound holds against the closed form and is not idle.
    #[test]
    fn a_screw_stays_within_its_bound() {
        let screw = Screw {
            origin: Point3::new(1.0, 2.0, -3.0),
            axis: Vec3::new(0.0, 0.6, 0.8),
            toward: Vec3::new(1.0, 0.0, 0.0),
            angle: 9.0,
            rise: 0.3,
            growth: 0.05,
            left: false,
        };
        let p = Point2::new(2.0, 0.4);
        for tolerance in [1e-5, 1e-9] {
            let parts = screw.fit([2.0, 0.4], tolerance, 7).unwrap();
            assert!(parts.len() > 1);
            for pair in parts.windows(2) {
                assert_eq!(pair[0].ends()[1], pair[1].ends()[0]);
            }
            let mut worst = 0.0_f64;
            let bound = parts
                .iter()
                .fold(0.0_f64, |m, part| m.max(part.deviation([2.0, 0.4])));
            for part in &parts {
                let (lo, hi) = part.rail(p).unwrap().domain();
                for k in 0..=100 {
                    let t = lo + (hi - lo) * f64::from(k) / 100.0;
                    let (s, c) = sincos(t);
                    let side = screw.axis.cross(screw.toward);
                    let u = screw.toward * c + side * s;
                    let ideal = screw.origin + screw.axis * (0.3 * t + p.y) + u * (p.x + 0.05 * t);
                    worst = worst.max(eval(part, p, t).dist(ideal));
                }
            }
            assert!(worst <= bound && bound <= tolerance, "{worst:e} {bound:e}");
            assert!(worst > 1e-3 * bound, "{worst:e} {bound:e}");
        }
    }

    /// Along a circular helix the minimal frame turns against the Frenet
    /// frame at the constant rate of the torsion.
    #[test]
    fn a_minimal_frame_follows_the_torsion() {
        // A polynomial stand-in for the helix, itself exact: a twisted
        // cubic, whose torsion integral is compared by fine quadrature.
        let c = NurbsCurve::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(2.0, 1.0, 0.0),
                Point3::new(3.0, 3.0, 1.0),
            ],
            None,
        )
        .unwrap();
        let curve = Shared::new(SplineCurve::new(c).unwrap());
        // r = (3t, 3t², t³): with q = 1 + 4t² + t⁴ ... torsion · speed
        // = det(r′, r″, r‴) |r′| / |r′ × r″|².
        let turn = |t: f64| {
            let d = Vec3::new(3.0, 6.0 * t, 3.0 * t * t);
            let dd = Vec3::new(0.0, 6.0, 6.0 * t);
            let ddd = Vec3::new(0.0, 0.0, 6.0);
            let b = d.cross(dd);
            b.dot(ddd) * d.norm() / b.norm_sq()
        };
        let n = 2000;
        let total: f64 = (0..n)
            .map(|k| {
                let (a, h) = (f64::from(k) / f64::from(n), 1.0 / f64::from(n));
                h / 6.0 * (turn(a) + 4.0 * turn(a + 0.5 * h) + turn(a + h))
            })
            .sum();
        // Start on the Frenet frame: normal y, binormal z.
        let start = Station {
            o: Point3::new(0.0, 0.0, 0.0),
            u: Vec3::new(0.0, 1.0, 0.0),
            v: Vec3::new(0.0, 0.0, 1.0),
        };
        let arc = Arc::Spline(curve);
        let follow = Follow {
            arc: &arc,
            range: (0.0, 1.0),
            turning: Turning::Minimal,
            outline: &[[Iv::new(-0.1, 0.1), Iv::new(-0.1, 0.1)]],
            extent: [0.1, 0.1],
            tolerance: 1e-10,
        };
        let parts = follow.fit(start).unwrap();
        assert_eq!(parts.len(), 1);
        let bound = parts[0].deviation([0.1, 0.1]);
        assert!(bound < 1e-10, "{bound:e} {:?}", parts[0].error);
        let end = parts[0].ends()[1];
        let d = Vec3::new(3.0, 6.0, 3.0);
        let b = d.cross(Vec3::new(0.0, 6.0, 6.0)).normalized().unwrap();
        let t = d.normalized().unwrap();
        let normal = b.cross(t);
        // The frame lags behind the Frenet frame by the torsion integral.
        let (s, c) = sincos(-total);
        let expected = normal * c + b * s;
        assert!((end.u - expected).norm() < 1e-9, "{:?} {expected:?}", end.u);
        assert!((end.v - t.cross(expected)).norm() < 1e-9);
    }

    #[test]
    fn a_profile_past_the_centre_of_curvature_folds() {
        let arc = Arc::Conic {
            o: Point3::new(0.0, 0.0, 0.0),
            x: Vec3::new(2.0, 0.0, 0.0),
            y: Vec3::new(0.0, 1.0, 0.0),
        };
        // Least radius of curvature of the ellipse: b²/a = 1/2 at t = 0.
        let start = Station {
            o: Point3::new(0.0, -1.0, 0.0),
            u: Vec3::new(0.0, -1.0, 0.0),
            v: Vec3::new(0.0, 0.0, 1.0),
        };
        let fit = |reach: f64| {
            let point = [[Iv::pt(-reach), Iv::ZERO], [Iv::pt(reach), Iv::ZERO]];
            Follow {
                arc: &arc,
                range: (-core::f64::consts::FRAC_PI_2, 1.0),
                turning: Turning::Minimal,
                outline: &point,
                extent: [reach, 0.0],
                tolerance: 1e-7,
            }
            .fit(start)
            .map(|_| ())
        };
        assert_eq!(fit(0.49), Ok(()));
        assert!(matches!(fit(0.51), Err(MotionError::Folds { .. })));
        // On the limit neither is certain, whatever the subdivision.
        assert!(matches!(fit(0.5), Err(MotionError::FoldUndecided { .. })));
    }
}
