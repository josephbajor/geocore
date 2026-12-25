//! Certified whole-span residual bounds of carriers on analytic surfaces.
//!
//! A carrier is a line `o + d t` over a bounded span or a conic
//! `c + p cos t + q sin t` (circle or ellipse) over all `t`. Every surface
//! has a polynomial implicit residual `f(P)` (degree 1 for a plane, 2 for
//! cylinders, cones, and spheres, 4 for the torus). Substituting the carrier
//! gives a polynomial in `t` (lines) or a trigonometric polynomial (conics)
//! whose coefficients are formed symbolically in conservative [`Interval`]
//! arithmetic, so the near-cancellation of an incident carrier happens in
//! the coefficients and the bound stays at rounding level. `|f|` is bounded
//! by the coefficient magnitudes (conics: the sum over all harmonics, valid
//! for every `t`; lines: interval Horner over the span) and converted into a
//! distance bound with a closed-form lower bound of `|∇f|`-like factors:
//!
//! * plane `n·w`: distance `|f| / |n|`;
//! * cylinder `|w|² - (w·z)² - R²`: distance `≤ |f| / R`;
//! * sphere `|w|² - r²`: distance `≤ |f| / r`;
//! * cone (apex `A`, `w = P - A`) `|w|² cos²α - (w·z)²`: distance to the
//!   double cone `≤ |f| / (min(sin α, cos α) |w|)`, with a certified lower
//!   bound of `|w|` over the span (the span must avoid the apex);
//! * torus `(|w|² + R² - r²)² - 4R²(|w|² - (w·z)²)`: distance
//!   `≤ |f| / ((R² - r²) r)`.
//!
//! An arc of a general intersection curve has no such expansion; its bounds
//! come from interval Taylor forms over parameter cells
//! ([`crate::ssi::metric`]), certified at every parameter as well. An arc
//! bounded against a surface that defines its curve needs none: every point
//! of it is a root of both defining equations.
//!
//! `None` means no finite bound could be formed; callers refuse.

use kcore::interval::Interval;
use kcore::math::{cos, sin, sincos};
use kgeom::frame::Frame;
use kgeom::vec::{Point3, Vec3};

use crate::brep::{BrepCurve, BrepSurface};
use crate::ssi::fiber::Quad;
use crate::ssi::{Prepared, metric};

/// Absolute error of `kcore::math::{sin, cos, sincos}` (< 1 ulp of a value
/// in `[-1, 1]`), with a safety factor.
const TRIG_ERROR: f64 = 4.0 * f64::EPSILON;

/// Highest harmonic or power an expression can hold: the torus residual is
/// quartic, and products of rounding-widened zero coefficients may reach
/// twice that.
const DEGREE: usize = 8;

/// Subintervals used for certified lower bounds over a span.
const LOWER_BOUND_PIECES: usize = 64;

fn exact(value: f64) -> Option<Interval> {
    value.is_finite().then(|| Interval::point(value))
}

fn finite(value: Interval) -> Option<Interval> {
    (value.lo().is_finite() && value.hi().is_finite()).then_some(value)
}

fn magnitude(value: Interval) -> Option<f64> {
    let bound = value.lo().abs().max(value.hi().abs());
    bound.is_finite().then_some(bound)
}

/// A rounded trigonometric value as an interval.
fn rounded(value: f64) -> Option<Interval> {
    value
        .is_finite()
        .then(|| Interval::new(value - TRIG_ERROR, value + TRIG_ERROR))
}

/// Interval enclosure of `cos` over `[lo, hi]`.
fn cos_range(lo: f64, hi: f64) -> Option<Interval> {
    if !(lo.is_finite() && hi.is_finite()) || lo > hi {
        return None;
    }
    let tau = core::f64::consts::TAU;
    if hi - lo >= tau {
        return Some(Interval::new(-1.0, 1.0));
    }
    let (a, b) = (cos(lo), cos(hi));
    let mut min = a.min(b) - TRIG_ERROR;
    let mut max = a.max(b) + TRIG_ERROR;
    // Extrema at multiples of π, located with a slack covering rounding.
    let slack = 1.0e-9;
    let first = ((lo - slack) / core::f64::consts::PI).ceil();
    let mut k = first;
    while k * core::f64::consts::PI <= hi + slack {
        if (k as i64).rem_euclid(2) == 0 {
            max = 1.0;
        } else {
            min = -1.0;
        }
        k += 1.0;
    }
    Some(Interval::new(min.max(-1.0), max.min(1.0)))
}

/// Interval enclosure of `sin` over `[lo, hi]`.
fn sin_range(lo: f64, hi: f64) -> Option<Interval> {
    let half = core::f64::consts::FRAC_PI_2;
    // sin x = cos(x - π/2); the shift's rounding is covered by widening.
    let shifted = cos_range(lo - half, hi - half)?;
    let widen = 4.0 * f64::EPSILON * (1.0 + lo.abs().max(hi.abs()));
    let (s0, s1) = (sin(lo), sin(hi));
    let lo_bound = (shifted.lo() - widen).max(-1.0).min(s0.min(s1));
    let hi_bound = (shifted.hi() + widen).min(1.0).max(s0.max(s1));
    Some(Interval::new(lo_bound, hi_bound))
}

/// A scalar function of the carrier parameter with interval coefficients:
/// `Σ a[k] t^k` (polynomial) or `a[0] + Σ_{k≥1} a[k] cos kt + b[k] sin kt`
/// (trigonometric). `degree` is the structural degree: coefficients above
/// it are exactly zero and never touched, so rounding-widened zeros cannot
/// grow the degree of products.
#[derive(Debug, Clone, Copy)]
struct Expr {
    trig: bool,
    degree: usize,
    a: [Interval; DEGREE + 1],
    b: [Interval; DEGREE + 1],
}

fn zeros() -> [Interval; DEGREE + 1] {
    [Interval::point(0.0); DEGREE + 1]
}

impl Expr {
    fn poly(a: [Interval; DEGREE + 1], degree: usize) -> Self {
        Self {
            trig: false,
            degree,
            a,
            b: zeros(),
        }
    }

    fn trig(a: [Interval; DEGREE + 1], b: [Interval; DEGREE + 1], degree: usize) -> Self {
        Self {
            trig: true,
            degree,
            a,
            b,
        }
    }

    fn constant(self, value: Interval) -> Self {
        let mut a = zeros();
        a[0] = value;
        Self {
            trig: self.trig,
            degree: 0,
            a,
            b: zeros(),
        }
    }

    fn add(self, other: Self) -> Option<Self> {
        if self.trig != other.trig {
            return None;
        }
        let degree = self.degree.max(other.degree);
        let mut out = self;
        out.degree = degree;
        for k in 0..=degree {
            out.a[k] = self.a[k] + other.a[k];
            out.b[k] = self.b[k] + other.b[k];
        }
        Some(out)
    }

    fn sub(self, other: Self) -> Option<Self> {
        self.add(other.scale(Interval::point(-1.0)))
    }

    fn scale(self, factor: Interval) -> Self {
        let mut out = self;
        for k in 0..=self.degree {
            out.a[k] = self.a[k] * factor;
            out.b[k] = self.b[k] * factor;
        }
        out
    }

    fn mul(self, other: Self) -> Option<Self> {
        if self.trig != other.trig {
            return None;
        }
        let degree = self.degree + other.degree;
        if degree > DEGREE {
            return None;
        }
        let mut a = zeros();
        let mut b = zeros();
        if !self.trig {
            for i in 0..=self.degree {
                for j in 0..=other.degree {
                    a[i + j] = a[i + j] + self.a[i] * other.a[j];
                }
            }
            return Some(Self::poly(a, degree));
        }
        let half = Interval::point(0.5);
        for j in 0..=self.degree {
            for k in 0..=other.degree {
                let (aj, bj, ck, dk) = (self.a[j], self.b[j], other.a[k], other.b[k]);
                let (sum, diff) = (j + k, j.abs_diff(k));
                // cos j cos k = ½[cos(j+k) + cos(j-k)].
                let term = aj * ck * half;
                a[sum] = a[sum] + term;
                a[diff] = a[diff] + term;
                // sin j sin k = ½[cos(j-k) - cos(j+k)].
                let term = bj * dk * half;
                a[sum] = a[sum] - term;
                a[diff] = a[diff] + term;
                // cos m sin n = ½[sin(m+n) + sin(n-m)].
                for (cos_part, sin_part, m, n) in [(aj, dk, j, k), (ck, bj, k, j)] {
                    let term = cos_part * sin_part * half;
                    b[sum] = b[sum] + term;
                    if n > m {
                        b[diff] = b[diff] + term;
                    } else if n < m {
                        b[diff] = b[diff] - term;
                    }
                }
            }
        }
        // sin(0 t) vanishes identically.
        b[0] = Interval::point(0.0);
        Some(Self::trig(a, b, degree))
    }

    /// `max |f(t)|` over every `t` (conics) or over `span` (lines).
    fn sup_abs(self, span: Option<(f64, f64)>) -> Option<f64> {
        if self.trig {
            let mut total = 0.0_f64;
            for k in 0..=self.degree {
                total += magnitude(self.a[k])? + magnitude(self.b[k])?;
            }
            let total = total * (1.0 + 4.0 * f64::EPSILON);
            total.is_finite().then_some(total)
        } else {
            let (lo, hi) = span?;
            magnitude(self.over(lo, hi)?)
        }
    }

    /// Enclosure over the parameter interval `[lo, hi]`.
    fn over(self, lo: f64, hi: f64) -> Option<Interval> {
        if !(lo.is_finite() && hi.is_finite()) || lo > hi {
            return None;
        }
        if !self.trig {
            let t = Interval::new(lo, hi);
            let mut value = self.a[self.degree];
            for coefficient in self.a[..self.degree].iter().rev() {
                value = value * t + *coefficient;
            }
            return finite(value);
        }
        let mut value = self.a[0];
        for k in 1..=self.degree {
            let scale = k as f64;
            value = value + self.a[k] * cos_range(scale * lo, scale * hi)?;
            value = value + self.b[k] * sin_range(scale * lo, scale * hi)?;
        }
        finite(value)
    }

    /// Certified lower bound of `f` over `span` (one full turn for a conic
    /// without span), by subdivision.
    fn inf(self, span: (f64, f64)) -> Option<f64> {
        let (lo, hi) = span;
        let mut least = f64::INFINITY;
        for piece in 0..LOWER_BOUND_PIECES {
            let a = lo + (hi - lo) * piece as f64 / LOWER_BOUND_PIECES as f64;
            let b = lo + (hi - lo) * (piece + 1) as f64 / LOWER_BOUND_PIECES as f64;
            // Neighbouring pieces overlap by rounding; the union still
            // covers the span.
            least = least.min(self.over(a.min(b), a.max(b))?.lo());
        }
        least.is_finite().then_some(least)
    }
}

/// A carrier in the form the bounds consume.
#[derive(Debug, Clone)]
pub(crate) enum Carrier {
    /// `origin + dir t` for `t` in `range`.
    Line {
        /// Point at `t = 0`.
        origin: Point3,
        /// Direction (any length).
        dir: Vec3,
        /// Parameter span.
        range: (f64, f64),
    },
    /// `center + p cos t + q sin t`, optionally restricted to `range`.
    Conic {
        /// Center.
        center: Point3,
        /// Cosine axis scaled by its semi-axis.
        p: Vec3,
        /// Sine axis scaled by its semi-axis.
        q: Vec3,
        /// Parameter span; `None` for the whole closed curve.
        range: Option<(f64, f64)>,
    },
    /// An arc of a general intersection curve.
    Arc {
        /// The curve, prepared for evaluation.
        curve: Box<Prepared>,
        /// Parameter span (one period for the whole closed curve).
        range: (f64, f64),
    },
}

impl Carrier {
    /// The carrier of a neutral curve over `range` (`None`: the whole closed
    /// curve). A line needs a range.
    pub(crate) fn of(curve: &BrepCurve, range: Option<(f64, f64)>) -> Option<Self> {
        Some(match curve {
            BrepCurve::Line(line) => Carrier::Line {
                origin: line.origin(),
                dir: line.dir(),
                range: range?,
            },
            BrepCurve::Circle(circle) => Carrier::Conic {
                center: circle.frame().origin(),
                p: circle.frame().x() * circle.radius(),
                q: circle.frame().y() * circle.radius(),
                range,
            },
            BrepCurve::Ellipse(ellipse) => Carrier::Conic {
                center: ellipse.frame().origin(),
                p: ellipse.frame().x() * ellipse.major_radius(),
                q: ellipse.frame().y() * ellipse.minor_radius(),
                range,
            },
            BrepCurve::Intersection(curve) => Carrier::Arc {
                range: match range {
                    Some(range) => range,
                    None => (0.0, curve.period()?),
                },
                curve: Box::new(curve.prepare()),
            },
        })
    }

    /// World coordinates of `P(t) - origin` as expressions.
    fn offset(&self, origin: Point3) -> Option<[Expr; 3]> {
        let mut out = [Expr::poly(zeros(), 0); 3];
        for (axis, slot) in out.iter_mut().enumerate() {
            let pick = |v: Vec3| v.to_array()[axis];
            let base = |point: Point3| Some(exact(pick(point))? - exact(pick(origin))?);
            *slot = match *self {
                Carrier::Arc { .. } => return None,
                Carrier::Line {
                    origin: start, dir, ..
                } => {
                    let mut c = zeros();
                    c[0] = finite(base(start)?)?;
                    c[1] = exact(pick(dir))?;
                    Expr::poly(c, 1)
                }
                Carrier::Conic { center, p, q, .. } => {
                    let mut a = zeros();
                    let mut b = zeros();
                    a[0] = finite(base(center)?)?;
                    a[1] = exact(pick(p))?;
                    b[1] = exact(pick(q))?;
                    Expr::trig(a, b, 1)
                }
            };
        }
        Some(out)
    }

    /// The parameter span a lower bound must cover.
    fn span(&self) -> (f64, f64) {
        match *self {
            Carrier::Line { range, .. } | Carrier::Arc { range, .. } => range,
            Carrier::Conic { range, .. } => range.unwrap_or((0.0, core::f64::consts::TAU)),
        }
    }

    fn sup_span(&self) -> Option<(f64, f64)> {
        match *self {
            Carrier::Line { range, .. } | Carrier::Arc { range, .. } => Some(range),
            Carrier::Conic { .. } => None,
        }
    }

    /// Largest coordinate magnitude involved, for rounding guards.
    fn scale(&self) -> f64 {
        let norm = |p: Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
        match *self {
            Carrier::Line { origin, dir, range } => {
                norm(origin) + dir.norm() * range.0.abs().max(range.1.abs())
            }
            Carrier::Conic { center, p, q, .. } => norm(center) + p.norm() + q.norm(),
            Carrier::Arc { ref curve, range } => {
                metric::extent(curve, range).unwrap_or(f64::INFINITY)
            }
        }
    }
}

fn dot(a: &[Expr; 3], b: &[Expr; 3]) -> Option<Expr> {
    a[0].mul(b[0])?.add(a[1].mul(b[1])?)?.add(a[2].mul(b[2])?)
}

fn along(w: &[Expr; 3], axis: Vec3) -> Option<Expr> {
    let [x, y, z] = [exact(axis.x)?, exact(axis.y)?, exact(axis.z)?];
    w[0].scale(x).add(w[1].scale(y))?.add(w[2].scale(z))
}

/// `|axis|` enclosure of a frame axis (unit up to rounding).
fn axis_norm(axis: Vec3) -> Option<Interval> {
    (exact(axis.x)?.square() + exact(axis.y)?.square() + exact(axis.z)?.square()).sqrt()
}

/// Squared axial and squared radial expressions of `w` about a unit-ish
/// `axis`: `(h², ρ²)` with `h = w·z / |z|` and `ρ² = |w × z|² / |z|²`.
///
/// The radial part comes from the cross product, not from `|w|² - h²`. For
/// a carrier that runs far along the axis (the long ellipse cut by a plane
/// nearly parallel to it) that difference cancels two large squares, and
/// its enclosure grows with the square of the reach; the cross product's
/// grows with the reach.
fn axial(w: &[Expr; 3], axis: Vec3) -> Option<(Expr, Expr)> {
    let h = along(w, axis)?;
    let inverse = Interval::point(1.0).checked_div(axis_norm(axis)?.square())?;
    let h2 = h.mul(h)?.scale(inverse);
    let [x, y, z] = [exact(axis.x)?, exact(axis.y)?, exact(axis.z)?];
    let cross = [
        w[1].scale(z).sub(w[2].scale(y))?,
        w[2].scale(x).sub(w[0].scale(z))?,
        w[0].scale(y).sub(w[1].scale(x))?,
    ];
    let rho2 = dot(&cross, &cross)?.scale(inverse);
    Some((h2, rho2))
}

/// Certified bound on the largest distance from the carrier span to the
/// surface.
pub(crate) fn distance_bound(carrier: &Carrier, surface: &BrepSurface) -> Option<f64> {
    if let Carrier::Arc { curve, range } = carrier {
        return arc_distance_bound(curve, *range, surface);
    }
    let sup = |expr: Expr| expr.sup_abs(carrier.sup_span());
    let bound = match surface {
        BrepSurface::Plane(plane) => {
            let frame = plane.frame();
            let w = carrier.offset(frame.origin())?;
            let f = along(&w, frame.z())?;
            let norm = axis_norm(frame.z())?;
            magnitude(Interval::point(sup(f)?).checked_div(norm)?)?
        }
        BrepSurface::Cylinder(cylinder) => {
            let frame = cylinder.frame();
            let w = carrier.offset(frame.origin())?;
            let (_, rho2) = axial(&w, frame.z())?;
            let radius = exact(cylinder.radius())?;
            let f = rho2.sub(rho2.constant(radius.square()))?;
            magnitude(Interval::point(sup(f)?).checked_div(radius)?)?
        }
        BrepSurface::Sphere(sphere) => {
            let frame = sphere.frame();
            let w = carrier.offset(frame.origin())?;
            let radius = exact(sphere.radius())?;
            let ww = dot(&w, &w)?;
            let f = ww.sub(ww.constant(radius.square()))?;
            magnitude(Interval::point(sup(f)?).checked_div(radius)?)?
        }
        BrepSurface::Cone(cone) => {
            let (apex, guard) = cone_apex(cone.frame(), cone.radius(), cone.half_angle())?;
            let w = carrier.offset(apex)?;
            let (sin_a, cos_a) = sincos(cone.half_angle());
            let (sin_a, cos_a) = (rounded(sin_a)?, rounded(cos_a)?);
            let (h2, rho2) = axial(&w, cone.frame().z())?;
            let f = rho2.scale(cos_a.square()).sub(h2.scale(sin_a.square()))?;
            let reach = dot(&w, &w)?.inf(carrier.span())?;
            if reach <= 0.0 {
                return None;
            }
            let least = Interval::point(reach).sqrt()?.lo().clamp(0.0, f64::MAX);
            let factor = sin_a.lo().min(cos_a.lo()) * least;
            if factor.is_nan() || factor <= 0.0 {
                return None;
            }
            sup(f)? / factor * (1.0 + 8.0 * f64::EPSILON) + guard
        }
        BrepSurface::Torus(torus) => {
            let frame = torus.frame();
            let w = carrier.offset(frame.origin())?;
            let (major, minor) = (exact(torus.major_radius())?, exact(torus.minor_radius())?);
            let (_, rho2) = axial(&w, frame.z())?;
            let ww = dot(&w, &w)?;
            let s = ww.add(ww.constant(major.square() - minor.square()))?;
            let f = s
                .mul(s)?
                .sub(rho2.scale(Interval::point(4.0) * major.square()))?;
            let denominator = (major.square() - minor.square()) * minor;
            magnitude(Interval::point(sup(f)?).checked_div(denominator)?)?
        }
    };
    let guard = 64.0 * f64::EPSILON * carrier.scale().max(1.0);
    let total = bound + guard;
    total.is_finite().then_some(total)
}

/// Rounding of a point of an intersection curve against the surfaces that
/// define it, in units of `ε` times the arc's extent. Measured values reach
/// `7e-13` for curves through tangency nodes.
const ROUNDING: f64 = 16_384.0;

/// [`distance_bound`] of an intersection arc.
fn arc_distance_bound(curve: &Prepared, range: (f64, f64), surface: &BrepSurface) -> Option<f64> {
    let own = curve.curve();
    let quad = Quad::of(surface);
    if quad == Quad::of(&own.host()) || quad == Quad::of(&own.cutter()) {
        // The same implicit equation: on it by construction, up to rounding.
        let bound = ROUNDING * f64::EPSILON * metric::extent(curve, range)?.max(1.0);
        return bound.is_finite().then_some(bound);
    }
    metric::surface_distance(curve, range, surface)
}

/// Apex of a cone and a bound on its rounding error.
pub(crate) fn cone_apex(frame: &Frame, radius: f64, half_angle: f64) -> Option<(Point3, f64)> {
    let (sin_a, cos_a) = sincos(half_angle);
    if !(sin_a > 0.0 && cos_a > 0.0) {
        return None;
    }
    let along = -radius / sin_a * cos_a;
    let apex = frame.origin() + frame.z() * along;
    let scale = apex.x.abs().max(apex.y.abs()).max(apex.z.abs()) + along.abs();
    let guard = 16.0 * f64::EPSILON * scale.max(1.0) * (1.0 + 1.0 / sin_a);
    (apex.x.is_finite() && apex.y.is_finite() && apex.z.is_finite()).then_some((apex, guard))
}

/// Certified lower bound of the distance from `point` to the carrier span.
pub(crate) fn least_distance(carrier: &Carrier, point: Point3) -> Option<f64> {
    if let Carrier::Arc { curve, range } = carrier {
        return Some(metric::least_distance(curve, *range, point).unwrap_or(0.0));
    }
    let w = carrier.offset(point)?;
    let reach = dot(&w, &w)?.inf(carrier.span())?;
    if reach <= 0.0 {
        return Some(0.0);
    }
    Some(Interval::point(reach).sqrt()?.lo())
}

/// Certified bound on the distance between `point` and the carrier at
/// `parameter`.
pub(crate) fn vertex_bound(carrier: &Carrier, parameter: f64, point: Point3) -> Option<f64> {
    if let Carrier::Arc { curve, .. } = carrier {
        return metric::point_distance(curve, parameter, point);
    }
    let t = exact(parameter)?;
    let mut total = Interval::point(0.0);
    for axis in 0..3 {
        let pick = |v: Vec3| v.to_array()[axis];
        let value = match *carrier {
            Carrier::Arc { .. } => return None,
            Carrier::Line { origin, dir, .. } => exact(pick(origin))? + exact(pick(dir))? * t,
            Carrier::Conic { center, p, q, .. } => {
                let (s, c) = sincos(parameter);
                exact(pick(center))? + exact(pick(p))? * rounded(c)? + exact(pick(q))? * rounded(s)?
            }
        };
        total = total + finite(value - exact(pick(point))?)?.square();
    }
    magnitude(total.sqrt()?)
}

#[cfg(test)]
mod tests {
    use super::*;
    use kgeom::curve::{Circle, Ellipse, Line};
    use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};

    fn tilted() -> Frame {
        Frame::new(
            Point3::new(0.3, -1.2, 2.5),
            Vec3::new(0.2, -0.7, 0.4),
            Vec3::new(1.0, 0.3, -0.1),
        )
        .unwrap()
    }

    fn ring(curve: BrepCurve) -> Carrier {
        Carrier::of(&curve, None).unwrap()
    }

    #[test]
    fn incident_carriers_bound_at_rounding_level_and_offsets_are_measured() {
        let frame = tilted();
        let (r, big) = (0.75, 3.0);
        // Torus parallel at v = 0.6 and meridian circle at u = 0.4.
        let torus = BrepSurface::Torus(Torus::new(frame, big, r).unwrap());
        let (sv, cv) = sincos(0.6);
        let parallel_frame = frame.with_origin(frame.point_at(0.0, 0.0, r * sv));
        let parallel = Circle::new(parallel_frame, big + r * cv).unwrap();
        let (su, cu) = sincos(0.4);
        let radial = frame.x() * cu + frame.y() * su;
        let tangent = frame.y() * cu - frame.x() * su;
        let meridian_frame = Frame::new(frame.origin() + radial * big, tangent, radial).unwrap();
        let meridian = Circle::new(meridian_frame, r).unwrap();
        for circle in [parallel, meridian] {
            let bound = distance_bound(&ring(BrepCurve::Circle(circle)), &torus).unwrap();
            assert!(bound < 1.0e-12, "{bound}");
        }
        let lifted = Circle::new(
            parallel_frame.with_origin(parallel_frame.point_at(0.0, 0.0, 1.0e-6)),
            big + r * cv,
        )
        .unwrap();
        let off = distance_bound(&ring(BrepCurve::Circle(lifted)), &torus).unwrap();
        assert!(off > 1.0e-7 && off < 1.0e-4, "{off}");

        // A plane section of a sphere, a cone ruling and parallel, and an
        // oblique ellipse on a cylinder and its plane.
        let sphere = BrepSurface::Sphere(Sphere::new(frame, 2.0).unwrap());
        let section = Circle::new(frame.with_origin(frame.point_at(0.0, 0.0, 1.2)), 1.6).unwrap();
        assert!(distance_bound(&ring(BrepCurve::Circle(section)), &sphere).unwrap() < 1.0e-12);
        let cone = Cone::new(frame, 1.0, 0.5).unwrap();
        let (sa, ca) = sincos(0.5);
        let ruling_dir = frame.x() * sa + frame.z() * ca;
        let ruling = Line::new(frame.point_at(1.0, 0.0, 0.0), ruling_dir).unwrap();
        let carrier = Carrier::of(&BrepCurve::Line(ruling), Some((0.0, 2.0))).unwrap();
        assert!(distance_bound(&carrier, &BrepSurface::Cone(cone)).unwrap() < 1.0e-12);
        let rim = Circle::new(frame.with_origin(frame.point_at(0.0, 0.0, ca)), 1.0 + sa).unwrap();
        assert!(
            distance_bound(&ring(BrepCurve::Circle(rim)), &BrepSurface::Cone(cone)).unwrap()
                < 1.0e-12
        );
        let (sin, cos_t) = (0.6, 0.8);
        let top = Frame::new(
            frame.point_at(0.0, 0.0, 4.0),
            frame.z() * cos_t - frame.x() * sin,
            frame.x() * cos_t + frame.z() * sin,
        )
        .unwrap();
        let ellipse = BrepCurve::Ellipse(Ellipse::new(top, 2.5, 2.0).unwrap());
        let cylinder = BrepSurface::Cylinder(Cylinder::new(frame, 2.0).unwrap());
        assert!(distance_bound(&ring(ellipse), &cylinder).unwrap() < 1.0e-12);
        assert!(
            distance_bound(&ring(ellipse), &BrepSurface::Plane(Plane::new(top))).unwrap() < 1.0e-12
        );
        let stretched = BrepCurve::Ellipse(Ellipse::new(top, 2.5 + 1.0e-6, 2.0).unwrap());
        let off = distance_bound(&ring(stretched), &cylinder).unwrap();
        assert!(off > 1.0e-7, "{off}");
    }

    /// A plane nearly parallel to a cylinder's axis cuts it in an ellipse
    /// hundreds of radii long. The bound on a short arc far out along it
    /// stays at rounding level (it grew with the square of the reach when
    /// the radial distance was a difference of squares), and an ellipse
    /// that is really off the cylinder is still measured.
    #[test]
    fn a_long_ellipse_on_a_cylinder_is_bounded_along_its_whole_reach() {
        let frame = tilted();
        let radius = 0.7;
        let cylinder = BrepSurface::Cylinder(Cylinder::new(frame, radius).unwrap());
        for slope in [1.0e-1, 1.0e-2, 1.0e-3] {
            // Major axis `radius (x + z / slope)`, minor axis `radius y`.
            let major = frame.x() + frame.z() * (1.0 / slope);
            let section = Frame::new(frame.origin(), major.cross(frame.y()), major).unwrap();
            let reach = radius * major.norm();
            let ellipse = Ellipse::new(section, reach, radius).unwrap();
            for range in [(0.0, 3.0e-4), (1.3392, 1.3396), (2.65, 2.72), (0.0, 6.0)] {
                let carrier = Carrier::of(&BrepCurve::Ellipse(ellipse), Some(range)).unwrap();
                let bound = distance_bound(&carrier, &cylinder).unwrap();
                assert!(bound < 1.0e-10 * reach, "{slope} {range:?}: {bound}");
            }
            let wide = Ellipse::new(section, reach, radius + 1.0e-6).unwrap();
            let carrier = Carrier::of(&BrepCurve::Ellipse(wide), Some((1.3, 1.4))).unwrap();
            let off = distance_bound(&carrier, &cylinder).unwrap();
            assert!(off > 5.0e-7 && off < 1.0e-5, "{slope}: {off}");
        }
    }

    #[test]
    fn apex_distance_and_vertex_bounds_are_certified() {
        let frame = tilted();
        let (apex, _) = cone_apex(&frame, 1.0, 0.5).unwrap();
        let cone = Cone::new(frame, 1.0, 0.5).unwrap();
        assert!((apex - cone.apex()).norm() < 1.0e-12);
        let circle = Circle::new(frame, 1.0).unwrap();
        let reach = least_distance(&ring(BrepCurve::Circle(circle)), apex).unwrap();
        let exact_reach = (apex - frame.point_at(1.0, 0.0, 0.0)).norm();
        assert!(
            reach <= exact_reach && reach > 0.99 * exact_reach,
            "{reach}"
        );
        let point = circle.frame().point_at(0.0, 1.0, 0.0);
        let bound = vertex_bound(
            &ring(BrepCurve::Circle(circle)),
            core::f64::consts::FRAC_PI_2,
            point,
        )
        .unwrap();
        assert!(bound < 1.0e-14, "{bound}");
        assert!(cos_range(0.1, 0.2).unwrap().contains(cos(0.15)));
        assert!(sin_range(3.0, 3.5).unwrap().contains(sin(3.25)));
        assert_eq!(sin_range(1.0, 2.0).unwrap().hi(), 1.0);
    }
}
