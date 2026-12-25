//! Approximations with proven error bounds: arc length, chordal polylines
//! (tessellation), cubic and quintic B-splines (STEP export), and the images of a curve
//! in the `(u, v)` charts of its two surfaces (pcurves).
//!
//! Bounds are computed from interval Taylor jets of the curve over each
//! parameter cell ([`Prepared::enclose`]), so they hold for the represented
//! curve everywhere on the arc, not only at samples:
//!
//! * length: two-point Gauss–Legendre per cell, error `h⁵/4320 · max|f⁗|`
//!   with `f = |P'|`;
//! * polyline: chord deviation `h²/8 · max|P''|`;
//! * cubic Hermite pieces: deviation `h⁴/384 · max|P⁗|` per coordinate;
//! * quintic Hermite pieces: deviation `h⁶/46080 · max|P⁽⁶⁾|` per coordinate.

use std::cell::RefCell;
use std::collections::HashMap;

use kgeom::vec::{Point3, Vec3};

use super::SsiError;
use super::curve::{Domain, Prepared, SsiCurve};
use super::num::{Iv, JV, Jet, Num, jdot, jvec};
use crate::brep::BrepSurface;

fn check_arc(c: &SsiCurve, t0: f64, t1: f64) -> Result<(), SsiError> {
    if !(t0.is_finite() && t1.is_finite() && t0 < t1) {
        return Err(SsiError::OutOfDomain);
    }
    if let Domain::Open { lo, hi } = c.domain
        && (t0 <= lo || t1 >= hi)
    {
        return Err(SsiError::OutOfDomain);
    }
    Ok(())
}

/// Norm bound of an interval vector.
fn norm_hi(v: [Iv; 3]) -> f64 {
    (v[0].mag().powi(2) + v[1].mag().powi(2) + v[2].mag().powi(2)).sqrt()
}

/// Four-point Gauss–Legendre nodes (on `[−1, 1]`) and weights.
const GAUSS4: [(f64, f64); 4] = [
    (-0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
    (-0.339_981_043_584_856_26, 0.652_145_154_862_546_1),
    (0.339_981_043_584_856_26, 0.652_145_154_862_546_1),
    (0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
];

/// Arc length of `[t0, t1]` and a proven bound on its quadrature error
/// (for the represented curve), refined until the bound is at most `tol`.
///
/// Four-point Gauss–Legendre per cell; its error is
/// `h⁹ (4!)⁴ / (9 · (8!)³) · f⁽⁸⁾(ξ)` with `f = |P'|`, and `f⁽⁸⁾` is
/// enclosed over the cell by interval Taylor jets. (Rounding in the node
/// evaluations, ~1e-16 relative, is not part of the bound.)
pub fn arc_length(c: &SsiCurve, t0: f64, t1: f64, tol: f64) -> Result<(f64, f64), SsiError> {
    check_arc(c, t0, t1)?;
    if tol.is_nan() || tol <= 0.0 {
        return Err(SsiError::InvalidInput("length tolerance must be positive"));
    }
    let prep = c.prepare();
    // (4!)^4 / (9 (8!)^3) times 8! (jet coefficient to derivative).
    let coef = 331_776.0 / (9.0 * 40_320.0f64.powi(2));
    let speed = |t: f64| prep.derivs(t, 1).d[1].norm();
    let n0 = 8;
    let mut stack: Vec<(f64, f64)> = (0..n0)
        .rev()
        .map(|i| {
            (
                t0 + (t1 - t0) * f64::from(i) / f64::from(n0),
                t0 + (t1 - t0) * f64::from(i + 1) / f64::from(n0),
            )
        })
        .collect();
    let (mut len, mut err) = (0.0, 0.0);
    let mut budget = 1_000_000usize;
    while let Some((a, b)) = stack.pop() {
        budget = budget
            .checked_sub(1)
            .ok_or(SsiError::Limit("arc length budget"))?;
        let h = b - a;
        let share = tol * h / (t1 - t0);
        let j: JV<Iv, 10> = prep.enclose::<10>(Iv::new(a, b));
        let d = [j[0].deriv(), j[1].deriv(), j[2].deriv()];
        let f = jdot(&d, &d).sqrt();
        let bound = h.powi(9) * coef * f.c[8].mag();
        if (bound.is_finite() && bound <= share) || h <= 1e-9 * (t1 - t0) {
            let m = 0.5 * (a + b);
            len += GAUSS4
                .iter()
                .map(|&(x, w)| w * speed(m + 0.5 * h * x))
                .sum::<f64>()
                * (0.5 * h);
            err += if bound.is_finite() {
                bound
            } else {
                f64::INFINITY
            };
        } else {
            let m = 0.5 * (a + b);
            stack.push((m, b));
            stack.push((a, m));
        }
    }
    Ok((len, err))
}

/// A polyline `(t, P(t))` whose chords deviate from the arc by at most
/// `tol` (proven), with the ends of the arc as first and last vertices.
pub fn polyline(c: &SsiCurve, t0: f64, t1: f64, tol: f64) -> Result<Vec<(f64, Point3)>, SsiError> {
    check_arc(c, t0, t1)?;
    if tol.is_nan() || tol <= 0.0 {
        return Err(SsiError::InvalidInput("chord tolerance must be positive"));
    }
    let prep = c.prepare();
    let mut out = vec![(t0, prep.eval(t0))];
    let mut stack: Vec<(f64, f64)> = (0..4)
        .rev()
        .map(|i| {
            (
                t0 + (t1 - t0) * f64::from(i) / 4.0,
                t0 + (t1 - t0) * f64::from(i + 1) / 4.0,
            )
        })
        .collect();
    let mut budget = 2_000_000usize;
    while let Some((a, b)) = stack.pop() {
        budget = budget
            .checked_sub(1)
            .ok_or(SsiError::Limit("polyline budget"))?;
        let h = b - a;
        let j: JV<Iv, 3> = prep.enclose::<3>(Iv::new(a, b));
        let acc = norm_hi([j[0].c[2], j[1].c[2], j[2].c[2]]) * 2.0;
        let dev = h * h / 8.0 * acc;
        if dev <= tol || h <= 1e-12 * (t1 - t0).max(1.0) {
            out.push((b, prep.eval(b)));
        } else {
            let m = 0.5 * (a + b);
            stack.push((m, b));
            stack.push((a, m));
        }
    }
    Ok(out)
}

/// A cubic B-spline in plain form.
#[derive(Debug, Clone, PartialEq)]
pub struct CubicSpline {
    /// Knot vector (clamped; interior knots of multiplicity 3, so every
    /// span is a Bézier piece; the pieces join with matching tangents).
    pub knots: Vec<f64>,
    /// Control points (`3n + 1` for `n` pieces).
    pub poles: Vec<Point3>,
    /// Proven bound on the distance between the spline and the arc at the
    /// same parameter.
    pub error_bound: f64,
}

impl CubicSpline {
    /// Evaluate by de Casteljau on the containing piece.
    pub fn eval(&self, t: f64) -> Point3 {
        let n = (self.poles.len() - 1) / 3;
        let breaks: Vec<f64> = (0..=n).map(|i| self.knots[3 + 3 * i]).collect();
        let mut i = 0;
        while i + 1 < n && t > breaks[i + 1] {
            i += 1;
        }
        let (a, b) = (breaks[i], breaks[i + 1]);
        let s = ((t - a) / (b - a)).clamp(0.0, 1.0);
        let p = &self.poles[3 * i..3 * i + 4];
        let l = |x: Vec3, y: Vec3| x + (y - x) * s;
        let (q0, q1, q2) = (l(p[0], p[1]), l(p[1], p[2]), l(p[2], p[3]));
        let (r0, r1) = (l(q0, q1), l(q1, q2));
        l(r0, r1)
    }
}

/// A curve prepared for several splines over one arc. The spline of the
/// curve and those of its chart images bisect the same cells, and the
/// enclosure of the curve over a cell is most of the cost of each: it is
/// computed once.
#[derive(Debug)]
pub struct SharedCells {
    prep: Prepared,
    cells: RefCell<HashMap<[u64; 2], JV<Iv, 5>>>,
}

impl SharedCells {
    /// Nothing enclosed yet.
    pub fn new(c: &SsiCurve) -> Self {
        Self {
            prep: c.prepare(),
            cells: RefCell::default(),
        }
    }

    /// Number of cells enclosed so far.
    #[allow(clippy::len_without_is_empty)]
    pub fn len(&self) -> usize {
        self.cells.borrow().len()
    }

    fn enclose(&self, a: f64, b: f64) -> JV<Iv, 5> {
        *self
            .cells
            .borrow_mut()
            .entry([a.to_bits(), b.to_bits()])
            .or_insert_with(|| self.prep.enclose::<5>(Iv::new(a, b)))
    }
}

/// Cubic B-spline approximation of the arc `[t0, t1]` within `tol`
/// (proven), parametrized by the curve parameter.
pub fn cubic_spline(c: &SsiCurve, t0: f64, t1: f64, tol: f64) -> Result<CubicSpline, SsiError> {
    cubic_spline_shared(&SharedCells::new(c), t0, t1, tol)
}

/// [`cubic_spline`] of the curve of `shared`.
pub fn cubic_spline_shared(
    shared: &SharedCells,
    t0: f64,
    t1: f64,
    tol: f64,
) -> Result<CubicSpline, SsiError> {
    let prep = &shared.prep;
    check_arc(prep.curve(), t0, t1)?;
    if tol.is_nan() || tol <= 0.0 {
        return Err(SsiError::InvalidInput("spline tolerance must be positive"));
    }
    let mut cells: Vec<(f64, f64, f64)> = Vec::new();
    let mut stack: Vec<(f64, f64)> = (0..4)
        .rev()
        .map(|i| {
            (
                t0 + (t1 - t0) * f64::from(i) / 4.0,
                t0 + (t1 - t0) * f64::from(i + 1) / 4.0,
            )
        })
        .collect();
    let mut budget = 1_000_000usize;
    while let Some((a, b)) = stack.pop() {
        budget = budget
            .checked_sub(1)
            .ok_or(SsiError::Limit("spline budget"))?;
        let h = b - a;
        let j = shared.enclose(a, b);
        let d4 = norm_hi([j[0].c[4], j[1].c[4], j[2].c[4]]) * 24.0;
        let dev = h.powi(4) / 384.0 * d4;
        if dev <= tol || h <= 1e-10 * (t1 - t0).max(1.0) {
            cells.push((a, b, dev));
        } else {
            let m = 0.5 * (a + b);
            stack.push((m, b));
            stack.push((a, m));
        }
    }
    let mut knots = vec![t0; 4];
    let mut poles = Vec::with_capacity(3 * cells.len() + 1);
    let mut bound: f64 = 0.0;
    for (i, &(a, b, dev)) in cells.iter().enumerate() {
        let (da, db) = (prep.derivs(a, 1), prep.derivs(b, 1));
        let h = b - a;
        if i == 0 {
            poles.push(da.d[0]);
        }
        poles.push(da.d[0] + da.d[1] * (h / 3.0));
        poles.push(db.d[0] - db.d[1] * (h / 3.0));
        poles.push(db.d[0]);
        let mult = if i + 1 == cells.len() { 4 } else { 3 };
        knots.extend(core::iter::repeat_n(b, mult));
        bound = bound.max(dev);
    }
    Ok(CubicSpline {
        knots,
        poles,
        error_bound: bound,
    })
}

/// A quintic B-spline in plain form.
#[derive(Debug, Clone, PartialEq)]
pub struct QuinticSpline {
    /// Break points: `n + 1` for `n` pieces. As knots the first and the last
    /// have multiplicity 6 and the others 3: the spline is twice continuously
    /// differentiable.
    pub breaks: Vec<f64>,
    /// Control points (`3n + 3` for `n` pieces).
    pub poles: Vec<Point3>,
    /// Proven bound on the distance between the spline and the arc at the
    /// same parameter.
    pub error_bound: f64,
}

impl QuinticSpline {
    /// Multiplicity of the knot at break point `i`.
    pub fn multiplicity(&self, i: usize) -> usize {
        if i == 0 || i + 1 == self.breaks.len() {
            6
        } else {
            3
        }
    }

    /// The full knot vector (`poles + 6` knots).
    pub fn knots(&self) -> Vec<f64> {
        let each = self.breaks.iter().enumerate();
        each.flat_map(|(i, &t)| core::iter::repeat_n(t, self.multiplicity(i)))
            .collect()
    }
}

/// Bound on the pieces of a [`QuinticSpline`].
pub const MAX_QUINTIC_PIECES: usize = 4096;

/// Quintic B-spline approximation of the arc `[t0, t1]` within `tol`
/// (proven), parametrized by the curve parameter. A far shorter form than
/// [`cubic_spline`] at small tolerances. On the whole of a closed curve the
/// last control point is the first.
pub fn quintic_spline(c: &SsiCurve, t0: f64, t1: f64, tol: f64) -> Result<QuinticSpline, SsiError> {
    check_arc(c, t0, t1)?;
    if tol.is_nan() || tol <= 0.0 {
        return Err(SsiError::InvalidInput("spline tolerance must be positive"));
    }
    let prep = c.prepare();
    let at = |i: u32| t0 + (t1 - t0) * f64::from(i) / 4.0;
    let mut stack: Vec<(f64, f64)> = (0..4)
        .rev()
        .map(|i| (at(i), if i == 3 { t1 } else { at(i + 1) }))
        .collect();
    let (mut breaks, mut error_bound) = (vec![t0], 0.0f64);
    while let Some((a, b)) = stack.pop() {
        if breaks.len() + stack.len() > MAX_QUINTIC_PIECES {
            return Err(SsiError::Limit("spline pieces"));
        }
        let h = b - a;
        let j: JV<Iv, 7> = prep.enclose::<7>(Iv::new(a, b));
        let d6 = norm_hi([j[0].c[6], j[1].c[6], j[2].c[6]]) * 720.0;
        let dev = h.powi(6) / 46_080.0 * d6;
        if dev <= tol {
            breaks.push(b);
            error_bound = error_bound.max(dev);
        } else {
            let m = 0.5 * (a + b);
            stack.push((m, b));
            stack.push((a, m));
        }
    }
    // Where a knot `t` meets neighbours `x`, `y` the control point is the
    // blossom of the quintic at `(t, t, t, x, y)`, which its value and first
    // two derivatives at `t` give.
    let mut poles: Vec<Point3> = Vec::with_capacity(3 * breaks.len());
    for (i, &t) in breaks.iter().enumerate() {
        let back = if i == 0 { 0.0 } else { breaks[i - 1] - t };
        let ahead = breaks.get(i + 1).map_or(0.0, |next| next - t);
        let d = prep.derivs(t, 2).d;
        let blossom = |x: f64, y: f64| d[0] + d[1] * ((x + y) / 5.0) + d[2] * (x * y / 20.0);
        poles.extend(if i == 0 {
            [d[0], blossom(0.0, ahead), blossom(ahead, ahead)]
        } else if i + 1 == breaks.len() {
            [blossom(back, back), blossom(back, 0.0), d[0]]
        } else {
            [
                blossom(back, back),
                blossom(back, ahead),
                blossom(ahead, ahead),
            ]
        });
    }
    // Rounding aside the ends of a whole closed curve coincide.
    let whole = c.period().is_some_and(|p| (t1 - t0 - p).abs() <= 1e-12 * p);
    if whole && let Some(last) = poles.len().checked_sub(1) {
        poles[last] = poles[0];
    }
    Ok(QuinticSpline {
        breaks,
        poles,
        error_bound,
    })
}

/// Which carrier surface a chart refers to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    /// The host surface.
    Host,
    /// The cutter surface.
    Cutter,
}

/// Parameters `(u, v)` of a point in a surface's own chart
/// (`kgeom::surface` conventions), with angles in `(−π, π]`.
pub fn chart_uv(s: &BrepSurface, p: Point3) -> [f64; 2] {
    let at2 = kcore::math::atan2;
    match s {
        BrepSurface::Plane(pl) => {
            let l = pl.frame().to_local(p);
            [l.x, l.y]
        }
        BrepSurface::Cylinder(c) => {
            let l = c.frame().to_local(p);
            [at2(l.y, l.x), l.z]
        }
        BrepSurface::Cone(c) => {
            let l = c.frame().to_local(p);
            let (sa, ca) = kcore::math::sincos(c.half_angle());
            let v = l.z / ca;
            if c.radius() + v * sa < 0.0 {
                [at2(-l.y, -l.x), v]
            } else {
                [at2(l.y, l.x), v]
            }
        }
        BrepSurface::Sphere(sp) => {
            let l = sp.frame().to_local(p);
            [at2(l.y, l.x), at2(l.z, (l.x * l.x + l.y * l.y).sqrt())]
        }
        BrepSurface::Torus(t) => {
            let l = t.frame().to_local(p);
            let rho = (l.x * l.x + l.y * l.y).sqrt();
            [at2(l.y, l.x), at2(l.z, rho - t.major_radius())]
        }
        BrepSurface::Spline(_) => [f64::NAN; 2],
    }
}

/// Image of the arc in a surface chart as a polyline `(t, [u, v])`
/// following the 3D chordal polyline of tolerance `tol`. Periodic
/// coordinates are unwrapped by continuity: each value is the
/// representative within `π` of its predecessor, so a closed curve that
/// winds around the surface ends `2πk` away from its start (`k` the
/// winding number); the start lies in `(−π, π]`.
pub fn pcurve(
    c: &SsiCurve,
    t0: f64,
    t1: f64,
    side: Side,
    tol: f64,
) -> Result<Vec<(f64, [f64; 2])>, SsiError> {
    let s = match side {
        Side::Host => c.host,
        Side::Cutter => c.cutter,
    };
    let periodic = match s {
        BrepSurface::Plane(_) => [false, false],
        BrepSurface::Cylinder(_) | BrepSurface::Cone(_) | BrepSurface::Sphere(_) => [true, false],
        BrepSurface::Torus(_) => [true, true],
        BrepSurface::Spline(_) => return Err(SsiError::InvalidInput("spline surface")),
    };
    let pts = polyline(c, t0, t1, tol)?;
    let tau = core::f64::consts::TAU;
    let mut out: Vec<(f64, [f64; 2])> = Vec::with_capacity(pts.len());
    for (t, p) in pts {
        let mut uv = chart_uv(&s, p);
        if let Some((_, prev)) = out.last() {
            for k in 0..2 {
                if periodic[k] {
                    let d = uv[k] - prev[k];
                    uv[k] -= tau * (d / tau).round();
                }
            }
        }
        out.push((t, uv));
    }
    Ok(out)
}

/// Prepared evaluation of `[u, v]` at `t` in a chart (no unwrapping).
pub fn uv_at(prep: &Prepared, t: f64, side: Side) -> [f64; 2] {
    let c = prep.curve();
    let s = match side {
        Side::Host => c.host,
        Side::Cutter => c.cutter,
    };
    chart_uv(&s, prep.eval(t))
}

/// A cubic B-spline in a surface chart, tangent-continuous.
#[derive(Debug, Clone, PartialEq)]
pub struct ChartSpline {
    /// Knot vector (clamped; interior knots of multiplicity 2).
    pub knots: Vec<f64>,
    /// Control points `[u, v]` (`2n + 2` for `n` pieces).
    pub poles: Vec<[f64; 2]>,
    /// Proven bound on the distance between the surface point at the
    /// spline's `(u, v)` and the point of the arc at the same parameter.
    pub error_bound: f64,
}

/// Jets of an angle `atan2(y, x)`: value from the principal branch at the
/// cell's middle (its enclosure is not used), derivatives of every order.
fn angle_jet<T: Num, const N: usize>(x: Jet<T, N>, y: Jet<T, N>) -> Jet<T, N> {
    let rate = (x * y.deriv() - y * x.deriv()).div(x.sq() + y.sq());
    let mut out = Jet::cst(T::cst(0.0));
    for k in 1..N {
        out.c[k] = rate.c[k - 1].scale(1.0 / k as f64);
    }
    out
}

/// Jets of the chart coordinates of a point on `s` (angles without their
/// constant term) and factors turning `|δu|`, `|δv|` into distances.
fn chart_jet<T: Num, const N: usize>(
    s: &BrepSurface,
    p: &JV<T, N>,
) -> ([Jet<T, N>; 2], [Jet<T, N>; 2]) {
    // A spline has no analytic chart; callers refuse it.
    let none = [Jet::cst(T::cst(f64::NAN)); 2];
    let frame = match s {
        BrepSurface::Plane(s) => s.frame(),
        BrepSurface::Cylinder(s) => s.frame(),
        BrepSurface::Cone(s) => s.frame(),
        BrepSurface::Sphere(s) => s.frame(),
        BrepSurface::Torus(s) => s.frame(),
        BrepSurface::Spline(_) => return (none, none),
    };
    let o = frame.origin().to_array();
    let q: JV<T, N> = [0, 1, 2].map(|i| p[i].add_s(T::cst(-o[i])));
    let [x, y, z] =
        [frame.x(), frame.y(), frame.z()].map(|axis| jdot(&q, &jvec::<T, N>(axis.to_array())));
    let one = Jet::cst(T::cst(1.0));
    match s {
        BrepSurface::Plane(_) => ([x, y], [one, one]),
        BrepSurface::Cylinder(c) => ([angle_jet(x, y), z], [one.scale(c.radius()), one]),
        BrepSurface::Cone(c) => {
            let v = z.scale(1.0 / kcore::math::cos(c.half_angle()));
            let rho = (x.sq() + y.sq()).sqrt();
            ([angle_jet(x, y), v], [rho, one])
        }
        BrepSurface::Sphere(c) => {
            let rho = (x.sq() + y.sq()).sqrt();
            let r = one.scale(c.radius());
            ([angle_jet(x, y), angle_jet(rho, z)], [r, r])
        }
        BrepSurface::Torus(c) => {
            let rho = (x.sq() + y.sq()).sqrt();
            let w = rho.add_s(T::cst(-c.major_radius()));
            (
                [angle_jet(x, y), angle_jet(w, z)],
                [
                    one.scale(c.major_radius() + c.minor_radius()),
                    one.scale(c.minor_radius()),
                ],
            )
        }
        BrepSurface::Spline(_) => (none, none),
    }
}

/// Cubic B-spline image of the arc `[t0, t1]` in the chart of `surface`,
/// parametrized by the curve parameter, whose lift deviates from the arc by
/// at most `tol` (proven). `surface` must carry the arc (one of the curve's
/// two surfaces, in any frame; a cone's face on the nappe where its radius
/// grows with `v`).
///
/// Periodic coordinates are unwrapped by continuity from a start in
/// `(−π, π]`: every piece turns by less than half a radian (proven), so no
/// revolution is missed. An arc running into a chart singularity (cone
/// apex, sphere pole) has no bounded image and exhausts the budget.
pub fn chart_spline(
    c: &SsiCurve,
    t0: f64,
    t1: f64,
    surface: &BrepSurface,
    tol: f64,
) -> Result<ChartSpline, SsiError> {
    chart_spline_shared(&SharedCells::new(c), t0, t1, surface, tol)
}

/// [`chart_spline`] of the curve of `shared`.
pub fn chart_spline_shared(
    shared: &SharedCells,
    t0: f64,
    t1: f64,
    surface: &BrepSurface,
    tol: f64,
) -> Result<ChartSpline, SsiError> {
    let prep = &shared.prep;
    check_arc(prep.curve(), t0, t1)?;
    if tol.is_nan() || tol <= 0.0 {
        return Err(SsiError::InvalidInput("spline tolerance must be positive"));
    }
    let periodic = match surface {
        BrepSurface::Plane(_) => [false, false],
        BrepSurface::Torus(_) => [true, true],
        BrepSurface::Spline(_) => return Err(SsiError::InvalidInput("spline surface")),
        _ => [true, false],
    };
    let at = |t: f64| (t0 + (t1 - t0) * t).clamp(t0, t1);
    let mut stack: Vec<(f64, f64)> = (0..4)
        .rev()
        .map(|i| (at(f64::from(i) / 4.0), at(f64::from(i + 1) / 4.0)))
        .collect();
    // The far end exactly: the clamped fraction 1 may round below it.
    stack[0].1 = t1;
    let mut stops = vec![t0];
    let mut worst = 0.0_f64;
    let mut budget = 100_000usize;
    while let Some((a, b)) = stack.pop() {
        budget = budget
            .checked_sub(1)
            .ok_or(SsiError::Limit("chart spline budget"))?;
        let h = b - a;
        let (uv, metric) = chart_jet(surface, &shared.enclose(a, b));
        // Hermite remainder h⁴/384 · max|f⁗|, with f⁗ = 24 c₄.
        let off = |k: usize| h.powi(4) / 16.0 * uv[k].c[4].mag() * metric[k].c[0].mag();
        let deviation = off(0) + off(1);
        let turn = |k: usize| !periodic[k] || uv[k].c[1].mag() * h < 0.5;
        if deviation <= tol && turn(0) && turn(1) {
            stops.push(b);
            worst = worst.max(deviation);
        } else {
            let m = 0.5 * (a + b);
            if !(a < m && m < b) || h <= 1e-10 * (t1 - t0) {
                return Err(SsiError::Limit("chart spline resolution"));
            }
            stack.push((m, b));
            stack.push((a, m));
        }
    }
    let mut nodes: Vec<([f64; 2], [f64; 2])> = Vec::with_capacity(stops.len());
    for &t in &stops {
        let point = prep.point_t::<f64, 2>(Jet::var(t));
        let (rate, _) = chart_jet(surface, &point);
        let mut uv = chart_uv(surface, Vec3::new(point[0].v(), point[1].v(), point[2].v()));
        if let Some((last, _)) = nodes.last() {
            let tau = core::f64::consts::TAU;
            for k in 0..2 {
                if periodic[k] {
                    uv[k] -= tau * ((uv[k] - last[k]) / tau).round();
                }
            }
        }
        nodes.push((uv, [rate[0].c[1], rate[1].c[1]]));
    }
    let mut knots = vec![t0; 4];
    let mut poles = vec![nodes[0].0];
    for i in 1..stops.len() {
        let third = (stops[i] - stops[i - 1]) / 3.0;
        let (p, dp) = nodes[i - 1];
        let (q, dq) = nodes[i];
        poles.push([p[0] + dp[0] * third, p[1] + dp[1] * third]);
        poles.push([q[0] - dq[0] * third, q[1] - dq[1] * third]);
        let last = i + 1 == stops.len();
        knots.extend(core::iter::repeat_n(stops[i], if last { 4 } else { 2 }));
        if last {
            poles.push(q);
        }
    }
    Ok(ChartSpline {
        knots,
        poles,
        error_bound: worst,
    })
}
