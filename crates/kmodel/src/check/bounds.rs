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
//! The residuals are products of lengths, so their rounding grows with the
//! square of a carrier's size (the fourth power for the torus) and, divided
//! by the smallest gradient, can pass a modelling tolerance on a long
//! carrier or a thin surface although every point is on the surface. When
//! the expansion does not settle an incidence, the signed distance itself is
//! enclosed instead, in Taylor models over parameter cells of the span
//! ([`series`]). Its rounding grows with the coordinates only. The smaller
//! of the two bounds holds.
//!
//! An arc of a general intersection curve has no polynomial expansion; its
//! bounds come from interval Taylor forms ([`crate::ssi::metric`]), certified
//! at every parameter as well. An arc bounded against a surface that defines
//! its curve needs none: every point of it is a root of both defining
//! equations.
//!
//! `None` means no finite bound could be formed; callers refuse.

use kcore::interval::Interval;
use kcore::math::{cos, sin, sincos};
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::{Point3, Vec3};

use crate::brep::{BrepCurve, BrepSurface};
use crate::ssi::fiber::Quad;
use crate::ssi::metric::{self, Trace};
use crate::ssi::model::Model;
use crate::ssi::num::{Iv, JV, Jet};
use crate::ssi::{Prepared, num::Num};

mod moved;
mod series;

/// Absolute error of `kcore::math::{sin, cos, sincos}` (< 1 ulp of a value
/// in `[-1, 1]`), with a safety factor.
const TRIG_ERROR: f64 = 4.0 * f64::EPSILON;

/// Highest harmonic or power an expression can hold: the torus residual is
/// quartic.
const DEGREE: usize = 4;

/// Coefficients of one kind.
type Coefficients = [Interval; DEGREE + 1];

/// An expansion's bound at or below this settles an incidence at every
/// tolerance the kernel admits (`1e-8` and up); a larger one is worth
/// refining.
const SETTLED: f64 = 1.0e-10;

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
///
/// The coefficients live on the heap: an unoptimized build keeps a stack
/// slot for every intermediate value of an expression.
#[derive(Debug, Clone)]
struct Expr {
    trig: bool,
    degree: usize,
    /// `[a, b]`.
    c: Box<[Coefficients; 2]>,
}

impl Expr {
    fn zero(trig: bool, degree: usize) -> Self {
        Self {
            trig,
            degree,
            c: Box::new([[Interval::point(0.0); DEGREE + 1]; 2]),
        }
    }

    fn constant(&self, value: Interval) -> Self {
        let mut out = Self::zero(self.trig, 0);
        out.c[0][0] = value;
        out
    }

    fn add(mut self, other: &Self) -> Option<Self> {
        if self.trig != other.trig {
            return None;
        }
        self.degree = self.degree.max(other.degree);
        for (row, more) in self.c.iter_mut().zip(other.c.iter()) {
            for k in 0..=self.degree {
                row[k] = row[k] + more[k];
            }
        }
        Some(self)
    }

    fn sub(self, other: &Self) -> Option<Self> {
        self.add(&other.scale(Interval::point(-1.0)))
    }

    fn scale(&self, factor: Interval) -> Self {
        let mut out = self.clone();
        for row in out.c.iter_mut() {
            for value in &mut row[..=self.degree] {
                *value = *value * factor;
            }
        }
        out
    }

    fn mul(&self, other: &Self) -> Option<Self> {
        let degree = self.degree + other.degree;
        if self.trig != other.trig || degree > DEGREE {
            return None;
        }
        let mut out = Self::zero(self.trig, degree);
        let [a, b] = &mut *out.c;
        let half = Interval::point(0.5);
        for j in 0..=self.degree {
            for k in 0..=other.degree {
                let (aj, bj) = (self.c[0][j], self.c[1][j]);
                let (ck, dk) = (other.c[0][k], other.c[1][k]);
                if !self.trig {
                    a[j + k] = a[j + k] + aj * ck;
                    continue;
                }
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
        Some(out)
    }

    /// `max |f(t)|` over every `t` (conics) or over `span` (lines).
    fn sup_abs(&self, span: Option<(f64, f64)>) -> Option<f64> {
        if self.trig {
            let mut total = 0.0_f64;
            for k in 0..=self.degree {
                total += magnitude(self.c[0][k])? + magnitude(self.c[1][k])?;
            }
            let total = total * (1.0 + 4.0 * f64::EPSILON);
            total.is_finite().then_some(total)
        } else {
            let (lo, hi) = span?;
            magnitude(self.over(lo, hi)?)
        }
    }

    /// Enclosure over the parameter interval `[lo, hi]`.
    fn over(&self, lo: f64, hi: f64) -> Option<Interval> {
        if !(lo.is_finite() && hi.is_finite()) || lo > hi {
            return None;
        }
        let [a, b] = &*self.c;
        if !self.trig {
            let t = Interval::new(lo, hi);
            let mut value = a[self.degree];
            for coefficient in a[..self.degree].iter().rev() {
                value = value * t + *coefficient;
            }
            return finite(value);
        }
        let mut value = a[0];
        for k in 1..=self.degree {
            let scale = k as f64;
            value = value + a[k] * cos_range(scale * lo, scale * hi)?;
            value = value + b[k] * sin_range(scale * lo, scale * hi)?;
        }
        finite(value)
    }

    /// Certified lower bound of `f` over `span` (one full turn for a conic
    /// without span), by subdivision.
    fn inf(&self, span: (f64, f64)) -> Option<f64> {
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
            BrepCurve::Spline(_) => return None,
        })
    }

    /// World coordinates of `P(t) - origin` as expressions.
    fn offset(&self, origin: Point3) -> Option<[Expr; 3]> {
        let (start, origin) = match *self {
            Carrier::Arc { .. } => return None,
            Carrier::Line { origin: start, .. } => (start.to_array(), origin.to_array()),
            Carrier::Conic { center, .. } => (center.to_array(), origin.to_array()),
        };
        let mut out = [0, 1, 2].map(|_| Expr::zero(matches!(self, Carrier::Conic { .. }), 1));
        for (axis, slot) in out.iter_mut().enumerate() {
            let [a, b] = &mut *slot.c;
            a[0] = finite(exact(start[axis])? - exact(origin[axis])?)?;
            match *self {
                Carrier::Arc { .. } => return None,
                Carrier::Line { dir, .. } => a[1] = exact(dir.to_array()[axis])?,
                Carrier::Conic { p, q, .. } => {
                    a[1] = exact(p.to_array()[axis])?;
                    b[1] = exact(q.to_array()[axis])?;
                }
            }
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

impl Trace for Carrier {
    fn admits(&self, t: f64) -> bool {
        match self {
            Carrier::Arc { curve, .. } => curve.admits(t),
            Carrier::Line { .. } | Carrier::Conic { .. } => t.is_finite(),
        }
    }

    fn point(&self, t: f64) -> Point3 {
        match *self {
            Carrier::Line { origin, dir, .. } => origin + dir * t,
            Carrier::Conic { center, p, q, .. } => {
                let (s, c) = sincos(t);
                center + p * c + q * s
            }
            Carrier::Arc { ref curve, .. } => curve.eval(t),
        }
    }

    fn jets<const N: usize>(&self, t: Iv) -> JV<Iv, N> {
        match *self {
            Carrier::Line { origin, dir, .. } => {
                let (o, d) = (origin.to_array(), dir.to_array());
                [0, 1, 2].map(|i| Jet::var(t).scale(d[i]).add_s(Iv::cst(o[i])))
            }
            Carrier::Conic { center, p, q, .. } => {
                let (o, p, q) = (center.to_array(), p.to_array(), q.to_array());
                let (sin, cos) = Jet::<Iv, N>::var(t).sincos();
                [0, 1, 2].map(|i| (cos.scale(p[i]) + sin.scale(q[i])).add_s(Iv::cst(o[i])))
            }
            Carrier::Arc { ref curve, .. } => curve.enclose(t),
        }
    }
}

fn dot(a: &[Expr; 3], b: &[Expr; 3]) -> Option<Expr> {
    a[0].mul(&b[0])?
        .add(&a[1].mul(&b[1])?)?
        .add(&a[2].mul(&b[2])?)
}

fn along(w: &[Expr; 3], axis: Vec3) -> Option<Expr> {
    let [x, y, z] = [exact(axis.x)?, exact(axis.y)?, exact(axis.z)?];
    w[0].scale(x).add(&w[1].scale(y))?.add(&w[2].scale(z))
}

/// `|axis|` enclosure of a frame axis (unit up to rounding).
fn axis_norm(axis: Vec3) -> Option<Interval> {
    (exact(axis.x)?.square() + exact(axis.y)?.square() + exact(axis.z)?.square()).sqrt()
}

/// `1 / |axis|²`.
fn axis_inverse(axis: Vec3) -> Option<Interval> {
    Interval::point(1.0).checked_div(axis_norm(axis)?.square())
}

/// Squared axial part `h² = (w·z)² / |z|²` of `w` along a unit-ish `axis`.
fn axial_squared(w: &[Expr; 3], axis: Vec3) -> Option<Expr> {
    let h = along(w, axis)?;
    Some(h.mul(&h)?.scale(axis_inverse(axis)?))
}

/// Squared radial part `ρ² = |w × z|² / |z|²` of `w` about a unit-ish
/// `axis`.
///
/// It comes from the cross product, not from `|w|² - h²`. For a carrier that
/// runs far along the axis (the long ellipse cut by a plane nearly parallel
/// to it) that difference cancels two large squares, and its enclosure
/// grows with the square of the reach; the cross product's grows with the
/// reach.
fn radial_squared(w: &[Expr; 3], axis: Vec3) -> Option<Expr> {
    let axis_parts = [exact(axis.x)?, exact(axis.y)?, exact(axis.z)?];
    let mut total: Option<Expr> = None;
    for (i, j) in [(1, 2), (2, 0), (0, 1)] {
        let part = w[i].scale(axis_parts[j]).sub(&w[j].scale(axis_parts[i]))?;
        let square = part.mul(&part)?;
        total = Some(match total {
            None => square,
            Some(sum) => sum.add(&square)?,
        });
    }
    Some(total?.scale(axis_inverse(axis)?))
}

/// Certified bound on the largest distance from the carrier span to the
/// surface.
pub(crate) fn distance_bound(carrier: &Carrier, surface: &BrepSurface) -> Option<f64> {
    if let Carrier::Arc { curve, range } = carrier {
        return arc_distance_bound(curve, *range, surface);
    }
    let expanded = expanded_bound(carrier, surface);
    if expanded.is_some_and(|bound| bound <= SETTLED) {
        return expanded;
    }
    match (expanded, enclosed_bound(carrier, surface)) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (a, b) => a.or(b),
    }
}

/// The bound from the implicit residual's expansion over the span.
fn expanded_bound(carrier: &Carrier, surface: &BrepSurface) -> Option<f64> {
    let bound = match surface {
        BrepSurface::Plane(plane) => plane_residual(carrier, plane),
        BrepSurface::Cylinder(cylinder) => cylinder_residual(carrier, cylinder),
        BrepSurface::Sphere(sphere) => sphere_residual(carrier, sphere),
        BrepSurface::Cone(cone) => cone_residual(carrier, cone),
        BrepSurface::Torus(torus) => torus_residual(carrier, torus),
        BrepSurface::Spline(_) => None,
    }?;
    let total = bound + coordinate_guard(carrier);
    total.is_finite().then_some(total)
}

/// Rounding of the points of a carrier.
fn coordinate_guard(carrier: &Carrier) -> f64 {
    64.0 * f64::EPSILON * carrier.scale().max(1.0)
}

/// The bound from Taylor models of the signed distance.
#[inline(never)]
fn enclosed_bound(carrier: &Carrier, surface: &BrepSurface) -> Option<f64> {
    let bound = series::largest_distance(carrier, surface)?;
    // The distance to a cone is taken from its apex, whose rounding along
    // the axis moves the surface by no more than the rounding of its radius.
    let apex = match surface {
        BrepSurface::Cone(cone) => {
            let (apex, origin) = (cone.apex(), cone.frame().origin());
            16.0 * f64::EPSILON * (origin.norm() + (apex - origin).norm())
        }
        _ => 0.0,
    };
    let total = bound + coordinate_guard(carrier) + apex;
    total.is_finite().then_some(total)
}

/// `sup |f| / divisor` over the carrier's span.
fn quotient(carrier: &Carrier, f: &Expr, divisor: Interval) -> Option<f64> {
    let sup = f.sup_abs(carrier.sup_span())?;
    magnitude(Interval::point(sup).checked_div(divisor)?)
}

fn plane_residual(carrier: &Carrier, plane: &Plane) -> Option<f64> {
    let frame = plane.frame();
    let w = carrier.offset(frame.origin())?;
    quotient(carrier, &along(&w, frame.z())?, axis_norm(frame.z())?)
}

fn cylinder_residual(carrier: &Carrier, cylinder: &Cylinder) -> Option<f64> {
    let frame = cylinder.frame();
    let rho2 = radial_squared(&carrier.offset(frame.origin())?, frame.z())?;
    let radius = exact(cylinder.radius())?;
    let square = rho2.constant(radius.square());
    quotient(carrier, &rho2.sub(&square)?, radius)
}

fn sphere_residual(carrier: &Carrier, sphere: &Sphere) -> Option<f64> {
    let w = carrier.offset(sphere.frame().origin())?;
    let radius = exact(sphere.radius())?;
    let ww = dot(&w, &w)?;
    let square = ww.constant(radius.square());
    quotient(carrier, &ww.sub(&square)?, radius)
}

fn cone_residual(carrier: &Carrier, cone: &Cone) -> Option<f64> {
    let (apex, guard) = cone_apex(cone.frame(), cone.radius(), cone.half_angle())?;
    let w = carrier.offset(apex)?;
    let (sin_a, cos_a) = sincos(cone.half_angle());
    let (sin_a, cos_a) = (rounded(sin_a)?, rounded(cos_a)?);
    let axis = cone.frame().z();
    let h2 = axial_squared(&w, axis)?.scale(sin_a.square());
    let f = radial_squared(&w, axis)?.scale(cos_a.square()).sub(&h2)?;
    let reach = dot(&w, &w)?.inf(carrier.span())?;
    if reach <= 0.0 {
        return None;
    }
    let least = Interval::point(reach).sqrt()?.lo().clamp(0.0, f64::MAX);
    let factor = sin_a.lo().min(cos_a.lo()) * least;
    if factor.is_nan() || factor <= 0.0 {
        return None;
    }
    let sup = f.sup_abs(carrier.sup_span())?;
    Some(sup / factor * (1.0 + 8.0 * f64::EPSILON) + guard)
}

fn torus_residual(carrier: &Carrier, torus: &Torus) -> Option<f64> {
    let frame = torus.frame();
    let w = carrier.offset(frame.origin())?;
    let (major, minor) = (exact(torus.major_radius())?, exact(torus.minor_radius())?);
    let ww = dot(&w, &w)?;
    let shift = ww.constant(major.square() - minor.square());
    let s = ww.add(&shift)?;
    let ring = radial_squared(&w, frame.z())?.scale(Interval::point(4.0) * major.square());
    let f = s.mul(&s)?.sub(&ring)?;
    quotient(carrier, &f, (major.square() - minor.square()) * minor)
}

/// Rounding of a point of an intersection curve against the surfaces that
/// define it, in units of `ε` times the arc's extent. Measured values reach
/// `7e-13` for curves through tangency nodes.
const ROUNDING: f64 = 16_384.0;

/// Rounding of world coordinates in the same place, in units of `ε`.
const PLACEMENT: f64 = 64.0;

/// Distance from a surface's reference point to `p`.
fn quad_reach(quad: &Quad, p: Point3) -> f64 {
    (p - Vec3::from_array(quad.point())).norm()
}

/// [`distance_bound`] of an intersection arc.
///
/// The defining surfaces hold the arc by construction, under any frame that
/// places them alike ([`moved`]). Another surface is tried by the arc's
/// Taylor model first, whose cells cost a fraction of a sweep that has to
/// find its own.
fn arc_distance_bound(curve: &Prepared, range: (f64, f64), surface: &BrepSurface) -> Option<f64> {
    let own = curve.curve();
    let quad = Quad::of(surface);
    let defining = [own.host(), own.cutter()].map(|s| Quad::of(&s));
    let same = defining.contains(&quad);
    let mut least: Option<f64> = None;
    if same || defining.iter().any(|d| d.class() == quad.class()) {
        // The same implicit equation: on it by construction, up to the
        // rounding of the root (relative to the arc's size) and of its
        // coordinates.
        let middle = curve.eval(0.5 * (range.0 + range.1));
        let size = metric::extent_about(curve, range, middle)?;
        for d in &defining {
            let shift = if *d == quad {
                0.0
            } else if let Some(shift) = moved::apart(d, &quad, middle, size) {
                shift
            } else {
                continue;
            };
            let placed = PLACEMENT * (middle.norm() + quad_reach(d, middle));
            let bound = f64::EPSILON * (ROUNDING * size.max(1.0) + placed) + shift;
            // A long arc's allowance outgrows the tolerance; certify it
            // instead.
            if bound <= SETTLED {
                return Some(bound);
            }
            least = Some(least.map_or(bound, |b: f64| b.min(bound)));
        }
    }
    let modelled = || {
        let ring = own.period().is_some_and(|p| range.1 - range.0 >= p);
        let series = Model::new(own, range, ring)?.series(&|x| quad.dist(x), false)?;
        Some(series.mag())
    };
    if !same && let Some(bound) = modelled().filter(|b| *b <= SETTLED) {
        return Some(bound);
    }
    let certified = metric::surface_distance(curve, range, surface);
    let least = match (least, certified) {
        (Some(a), Some(b)) => a.min(b),
        (a, b) => a.or(b)?,
    };
    least.is_finite().then_some(least)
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
    let coarse = Interval::point(reach.max(0.0)).sqrt()?.lo();
    // The fixed pieces are too long for a carrier that passes close by for
    // its size.
    let (lo, hi) = carrier.span();
    let sampled = (0..=LOWER_BOUND_PIECES)
        .map(|k| {
            let t = lo + (hi - lo) * k as f64 / LOWER_BOUND_PIECES as f64;
            (carrier.point(t) - point).norm()
        })
        .fold(f64::INFINITY, f64::min);
    if coarse >= 0.5 * sampled {
        return Some(coarse);
    }
    let graded = metric::least_distance(carrier, (lo, hi), point);
    Some(graded.map_or(coarse, |bound| bound.max(coarse)))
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
mod tests;
