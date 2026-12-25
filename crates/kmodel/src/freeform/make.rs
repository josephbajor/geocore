//! Exact spline forms of conics and of swept, revolved and ruled surfaces.
//!
//! "Exact" is up to the rounding of the control points: the spline that is
//! built *is* the carrier afterwards, and incidence of analytic neighbours
//! is certified against it like any other.

use core::f64::consts::{FRAC_PI_2, TAU};

use kcore::math::sincos;
use kgeom::curve::Curve;
use kgeom::nurbs::{NurbsCurve, NurbsSurface};
use kgeom::surface::Dir;
use kgeom::vec::{Point3, Vec3};

use super::{FreeformError, SplineCurve, SplineSurface};

/// Quarter-turn pieces of an angular range: knots of a rational quadratic
/// and `(cos, sin, weight)` rows, shoulder points included.
struct Turn {
    knots: Vec<f64>,
    /// `(x, y, w)` of the unit circle's control points.
    rows: Vec<[f64; 3]>,
}

fn turn(from: f64, to: f64) -> Result<Turn, FreeformError> {
    let sweep = to - from;
    if !(sweep > 0.0 && sweep <= TAU * (1.0 + 1e-15)) {
        return Err(FreeformError::Invalid("angular range"));
    }
    let whole = sweep >= TAU;
    let count = ((sweep / FRAC_PI_2) - 1e-9).ceil().max(1.0) as usize;
    let at = |k: usize| from + sweep * k as f64 / count as f64;
    let (_, w) = sincos(0.5 * sweep / count as f64);
    let mut rows = Vec::with_capacity(2 * count + 1);
    let mut knots = vec![from; 3];
    for k in 0..count {
        let (s, c) = sincos(at(k));
        rows.push([c, s, 1.0]);
        let (sm, cm) = sincos(0.5 * (at(k) + at(k + 1)));
        rows.push([cm / w, sm / w, w]);
        if k + 1 < count {
            knots.extend([at(k + 1); 2]);
        }
    }
    let (s, c) = sincos(to);
    // A whole turn closes on its first point exactly.
    rows.push(if whole { rows[0] } else { [c, s, 1.0] });
    knots.extend([to; 3]);
    Ok(Turn { knots, rows })
}

/// The conic `centre + x cos θ + y sin θ` over an angular range (at most one
/// turn), with break parameters at equal angles.
pub fn conic(
    centre: Point3,
    x: Vec3,
    y: Vec3,
    range: (f64, f64),
) -> Result<SplineCurve, FreeformError> {
    let turn = turn(range.0, range.1)?;
    let points = turn
        .rows
        .iter()
        .map(|r| centre + x * r[0] + y * r[1])
        .collect();
    let weights = turn.rows.iter().map(|r| r[2]).collect();
    NurbsCurve::new(2, turn.knots, points, Some(weights))
        .map_err(|_| FreeformError::Invalid("conic"))
        .and_then(SplineCurve::new)
}

/// A straight segment, parametrized on `[0, 1]`.
pub fn segment(from: Point3, to: Point3) -> Result<SplineCurve, FreeformError> {
    NurbsCurve::new(1, vec![0.0, 0.0, 1.0, 1.0], vec![from, to], None)
        .map_err(|_| FreeformError::Invalid("segment"))
        .and_then(SplineCurve::new)
}

/// `S(u, v) = C(u) + v·d` for `v ∈ [0, 1]`; the natural normal is `C' × d`.
pub fn extrusion(curve: &SplineCurve, d: Vec3) -> Result<SplineSurface, FreeformError> {
    let c = curve.nurbs();
    ruled_nets(c, c.points().iter().map(|&p| p + d).collect(), c.weights())
}

/// The surface of straight lines joining equal parameters of two curves with
/// one knot vector and one weight vector (`v = 0` on the first).
pub fn ruled(first: &SplineCurve, second: &SplineCurve) -> Result<SplineSurface, FreeformError> {
    let (a, b) = (first.nurbs(), second.nurbs());
    if a.knots() != b.knots() || a.weights() != b.weights() {
        return Err(FreeformError::NotSupported(
            "ruled surface between splines of different knots or weights",
        ));
    }
    ruled_nets(a, b.points().to_vec(), a.weights())
}

fn ruled_nets(
    a: &NurbsCurve,
    b: Vec<Point3>,
    weights: Option<&[f64]>,
) -> Result<SplineSurface, FreeformError> {
    let points = a
        .points()
        .iter()
        .zip(b)
        .flat_map(|(&p, q)| [p, q])
        .collect();
    NurbsSurface::new(
        a.degree(),
        1,
        a.knots().as_slice().to_vec(),
        vec![0.0, 0.0, 1.0, 1.0],
        points,
        weights.map(|w| w.iter().flat_map(|&w| [w, w]).collect()),
    )
    .map_err(|_| FreeformError::Invalid("ruled surface"))
    .and_then(SplineSurface::new)
}

/// The curve turned about the axis through `origin` along the unit vector
/// `axis`: `S(u, v)` is `C(v)` turned right-handed by the angle `u` (exactly
/// at the breaks, monotonically between them). End points of the curve on
/// the axis within `on_axis` become poles exactly.
pub fn revolution(
    curve: &SplineCurve,
    origin: Point3,
    axis: Vec3,
    range: (f64, f64),
    on_axis: f64,
) -> Result<SplineSurface, FreeformError> {
    let axis = axis
        .normalized()
        .ok_or(FreeformError::Invalid("revolution axis"))?;
    let turn = turn(range.0, range.1)?;
    let c = curve.nurbs();
    let last = c.points().len() - 1;
    let mut points = Vec::with_capacity(turn.rows.len() * (last + 1));
    let mut weights = Vec::with_capacity(points.capacity());
    for row in &turn.rows {
        for (i, &p) in c.points().iter().enumerate() {
            let along = axis * (p - origin).dot(axis);
            let centre = origin + along;
            let x = p - centre;
            let pole = (i == 0 || i == last) && x.norm() <= on_axis;
            points.push(if pole {
                centre
            } else {
                centre + x * row[0] + axis.cross(x) * row[1]
            });
            weights.push(row[2] * c.weights().map_or(1.0, |w| w[i]));
        }
    }
    NurbsSurface::new(
        2,
        c.degree(),
        turn.knots,
        c.knots().as_slice().to_vec(),
        points,
        Some(weights),
    )
    .map_err(|_| FreeformError::Invalid("surface of revolution"))
    .and_then(SplineSurface::new)
}

/// The curve a surface has where the parameter `axis` is at its low end, in
/// the other parameter: the first row of its control net.
pub fn side(surface: &SplineSurface, axis: usize) -> Result<SplineCurve, FreeformError> {
    let net = surface.nurbs();
    let (nu, nv) = net.net_size();
    let (dir, degree, count, step) = if axis == 0 {
        (Dir::V, net.degree_v(), nv, 1)
    } else {
        (Dir::U, net.degree_u(), nu, nv)
    };
    let row = |i: usize| i * step;
    NurbsCurve::new(
        degree,
        net.knots(dir).as_slice().to_vec(),
        (0..count).map(|i| net.points()[row(i)]).collect(),
        net.weights()
            .map(|w| (0..count).map(|i| w[row(i)]).collect()),
    )
    .map_err(|_| FreeformError::Invalid("side of a surface"))
    .and_then(SplineCurve::new)
}

/// First and last point of a spline.
pub fn end_points(curve: &SplineCurve) -> (Point3, Point3) {
    let r = curve.nurbs().param_range();
    (curve.eval(r.lo), curve.eval(r.hi))
}
