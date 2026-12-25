//! Certified tolerant incidence bounds for the general lowering tier.
//!
//! Every function returns a rigorous upper bound, computed in conservative
//! [`Interval`] arithmetic, on the distance between a carrier span and a
//! surface (or a vertex and its carrier end). `None` means no finite bound
//! could be formed, which callers treat as a refusal. Bounds are whole-span:
//! they hold at every parameter of the bounded extent, so a span admitted
//! here lies within the tolerance of the surface everywhere, including at
//! tangent joins where no transversality certificate exists.

use kcore::interval::Interval;
use kgeom::curve::{Circle, Line};
use kgeom::surface::{Cylinder, Plane};
use kgeom::vec::{Point3, Vec3};

use crate::brep::{BrepCurve, BrepSurface};

/// Absolute error bound of `kcore::math::sincos` on any argument (< 1 ulp
/// of a value in `[-1, 1]`), with a safety factor.
const SINCOS_ERROR: f64 = 4.0 * f64::EPSILON;

/// Degenerate interval of a finite value.
fn exact(value: f64) -> Option<Interval> {
    value.is_finite().then(|| Interval::point(value))
}

/// Interval enclosing `[lo, hi]` when both are finite and ordered.
fn span(lo: f64, hi: f64) -> Option<Interval> {
    (lo.is_finite() && hi.is_finite() && lo <= hi).then(|| Interval::new(lo, hi))
}

/// Largest absolute value in an interval; `None` when it is not finite.
fn magnitude(value: Interval) -> Option<f64> {
    let bound = value.lo().abs().max(value.hi().abs());
    bound.is_finite().then_some(bound)
}

/// A vector of intervals.
#[derive(Clone, Copy)]
struct Box3([Interval; 3]);

impl Box3 {
    fn of(vector: Vec3) -> Option<Self> {
        Some(Self([exact(vector.x)?, exact(vector.y)?, exact(vector.z)?]))
    }

    fn add(self, other: Self) -> Self {
        Self([0, 1, 2].map(|i| self.0[i] + other.0[i]))
    }

    fn sub(self, other: Self) -> Self {
        Self([0, 1, 2].map(|i| self.0[i] - other.0[i]))
    }

    fn scale(self, factor: Interval) -> Self {
        Self(self.0.map(|value| value * factor))
    }

    fn dot(self, other: Self) -> Interval {
        self.0[0] * other.0[0] + self.0[1] * other.0[1] + self.0[2] * other.0[2]
    }

    fn norm_squared(self) -> Interval {
        self.0[0].square() + self.0[1].square() + self.0[2].square()
    }

    fn norm(self) -> Option<Interval> {
        self.norm_squared().sqrt()
    }

    /// Component orthogonal to `axis` (not assumed unit: `v - a (a·v)`; the
    /// cylinder axis is unit up to rounding, absorbed by the radius terms).
    fn radial(self, axis: Self) -> Self {
        self.sub(axis.scale(axis.dot(self)))
    }
}

/// Certified bound on the distance from a carrier span (whole circle for
/// `None` on a circle) to a surface.
pub(super) fn edge_surface_bound(
    curve: &BrepCurve,
    range: Option<(f64, f64)>,
    surface: &BrepSurface,
) -> Option<f64> {
    match (curve, surface) {
        (BrepCurve::Line(line), BrepSurface::Plane(plane)) => {
            let (lo, hi) = range?;
            line_plane(line, span(lo, hi)?, plane)
        }
        (BrepCurve::Line(line), BrepSurface::Cylinder(cylinder)) => {
            let (lo, hi) = range?;
            line_cylinder(line, span(lo, hi)?, cylinder)
        }
        (BrepCurve::Circle(circle), BrepSurface::Plane(plane)) => circle_plane(circle, plane),
        (BrepCurve::Circle(circle), BrepSurface::Cylinder(cylinder)) => {
            circle_cylinder(circle, cylinder)
        }
        // No straight line lies on a sphere or a ring torus.
        (BrepCurve::Line(_), BrepSurface::Sphere(_) | BrepSurface::Torus(_)) => None,
        // Not lowered: `materialize_with_report` refuses these forms first.
        (BrepCurve::Intersection(_), _) => None,
        // Every other pair: the symbolic implicit-residual bound.
        _ => crate::check::bounds::distance_bound(
            &crate::check::bounds::Carrier::of(curve, range)?,
            surface,
        ),
    }
}

/// `|n·(o - c) + (n·d) t|` over the span: affine, enclosed exactly.
fn line_plane(line: &Line, parameters: Interval, plane: &Plane) -> Option<f64> {
    let frame = plane.frame();
    let normal = Box3::of(frame.z())?;
    let offset = Box3::of(line.origin())?.sub(Box3::of(frame.origin())?);
    let distance = normal.dot(offset) + normal.dot(Box3::of(line.dir())?) * parameters;
    magnitude(distance)
}

/// `||r(t)| - R|` with `r(t) = radial(o - c) + radial(d) t`: the radial
/// offset is formed symbolically before the span is applied, so a ruling's
/// near-zero radial direction keeps the enclosure tight.
fn line_cylinder(line: &Line, parameters: Interval, cylinder: &Cylinder) -> Option<f64> {
    let frame = cylinder.frame();
    let axis = Box3::of(frame.z())?;
    let base = Box3::of(line.origin())?
        .sub(Box3::of(frame.origin())?)
        .radial(axis);
    let drift = Box3::of(line.dir())?.radial(axis);
    let radial = base.add(drift.scale(parameters));
    magnitude(radial.norm()? - exact(cylinder.radius())?)
}

/// `|n·(C - c)| + R |(n·x, n·y)|`: the largest distance of any circle point.
fn circle_plane(circle: &Circle, plane: &Plane) -> Option<f64> {
    let frame = plane.frame();
    let normal = Box3::of(frame.z())?;
    let center = Box3::of(circle.frame().origin())?.sub(Box3::of(frame.origin())?);
    let along_x = normal.dot(Box3::of(circle.frame().x())?);
    let along_y = normal.dot(Box3::of(circle.frame().y())?);
    let tilt = (along_x.square() + along_y.square()).sqrt()?;
    let bound = exact(magnitude(normal.dot(center))?)? + exact(circle.radius())? * tilt;
    magnitude(bound)
}

/// For `P(θ) = C + R (cos θ x + sin θ y)` with radial parts `e`, `u`, `w`:
/// `||r| - R_c| ≤ |e| + R (max(||u|²-1|, ||w|²-1|) + |u·w|) + |R - R_c|`.
fn circle_cylinder(circle: &Circle, cylinder: &Cylinder) -> Option<f64> {
    let frame = cylinder.frame();
    let axis = Box3::of(frame.z())?;
    let one = exact(1.0)?;
    let offset = Box3::of(circle.frame().origin())?
        .sub(Box3::of(frame.origin())?)
        .radial(axis);
    let u = Box3::of(circle.frame().x())?.radial(axis);
    let w = Box3::of(circle.frame().y())?.radial(axis);
    let stretch = magnitude(u.norm_squared() - one)?.max(magnitude(w.norm_squared() - one)?);
    let shear = magnitude(u.dot(w))?;
    let radius = exact(circle.radius())?;
    let bound = exact(magnitude(offset.norm()?)?)?
        + radius * (exact(stretch)? + exact(shear)?)
        + exact(magnitude(radius - exact(cylinder.radius())?)?)?;
    magnitude(bound)
}

/// Certified bound on the distance from `point` to the carrier at
/// `parameter`.
pub(super) fn vertex_curve_bound(curve: &BrepCurve, parameter: f64, point: Point3) -> Option<f64> {
    let t = exact(parameter)?;
    let on_curve = match curve {
        BrepCurve::Intersection(_) => return None,
        BrepCurve::Ellipse(_) => {
            let carrier = crate::check::bounds::Carrier::of(curve, Some((parameter, parameter)))?;
            return crate::check::bounds::vertex_bound(&carrier, parameter, point);
        }
        BrepCurve::Line(line) => Box3::of(line.origin())?.add(Box3::of(line.dir())?.scale(t)),
        BrepCurve::Circle(circle) => {
            let (sin, cos) = kcore::math::sincos(parameter);
            let sin = span(sin - SINCOS_ERROR, sin + SINCOS_ERROR)?;
            let cos = span(cos - SINCOS_ERROR, cos + SINCOS_ERROR)?;
            let frame = circle.frame();
            let radius = exact(circle.radius())?;
            Box3::of(frame.origin())?.add(
                Box3::of(frame.x())?
                    .scale(cos)
                    .add(Box3::of(frame.y())?.scale(sin))
                    .scale(radius),
            )
        }
    };
    magnitude(on_curve.sub(Box3::of(point)?).norm()?)
}

#[cfg(test)]
mod tests {
    use super::*;
    use kgeom::frame::Frame;

    fn tilted() -> Frame {
        Frame::new(
            Point3::new(0.3, -1.2, 2.5),
            Vec3::new(0.2, -0.7, 0.4),
            Vec3::new(1.0, 0.3, -0.1),
        )
        .unwrap()
    }

    #[test]
    fn bounds_admit_exact_incidence_and_measure_offsets() {
        let frame = tilted();
        let cylinder = Cylinder::new(frame, 1.5).unwrap();
        let plane = Plane::new(frame);
        let ruling = Line::new(frame.point_at(1.5, 0.0, -3.0), frame.z()).unwrap();
        let on = edge_surface_bound(
            &BrepCurve::Line(ruling),
            Some((0.0, 6.0)),
            &BrepSurface::Cylinder(cylinder),
        )
        .unwrap();
        assert!(on < 1.0e-13, "{on}");
        let circle = Circle::new(frame, 1.5).unwrap();
        for surface in [BrepSurface::Cylinder(cylinder), BrepSurface::Plane(plane)] {
            let bound = edge_surface_bound(&BrepCurve::Circle(circle), None, &surface).unwrap();
            assert!(bound < 1.0e-13, "{bound}");
        }
        // A circle lifted by 1e-6 along the axis is 1e-6 off the cap plane
        // and still on the cylinder.
        let lifted = Circle::new(frame.with_origin(frame.point_at(0.0, 0.0, 1.0e-6)), 1.5).unwrap();
        let off = edge_surface_bound(&BrepCurve::Circle(lifted), None, &BrepSurface::Plane(plane))
            .unwrap();
        assert!((off - 1.0e-6).abs() < 1.0e-12, "{off}");
        // A ruling tilted radially by 1e-6 drifts 6e-6 off over length 6.
        let tilt = frame.z() + frame.x() * 1.0e-6;
        let tilted_ruling = Line::new(frame.point_at(1.5, 0.0, -3.0), tilt).unwrap();
        let drift = edge_surface_bound(
            &BrepCurve::Line(tilted_ruling),
            Some((0.0, 6.0)),
            &BrepSurface::Cylinder(cylinder),
        )
        .unwrap();
        assert!(drift > 5.9e-6 && drift < 6.1e-6, "{drift}");
        let vertex = circle.frame().point_at(0.0, 1.5, 0.0);
        let at = vertex_curve_bound(
            &BrepCurve::Circle(circle),
            0.5 * core::f64::consts::PI,
            vertex,
        )
        .unwrap();
        assert!(at < 1.0e-13, "{at}");
    }

    #[test]
    fn non_finite_inputs_give_no_bound() {
        let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let plane = BrepSurface::Plane(Plane::new(Frame::world()));
        assert!(
            edge_surface_bound(&BrepCurve::Line(line), Some((0.0, f64::NAN)), &plane).is_none()
        );
        assert!(edge_surface_bound(&BrepCurve::Line(line), None, &plane).is_none());
        assert!(
            vertex_curve_bound(
                &BrepCurve::Line(line),
                f64::INFINITY,
                Point3::new(0.0, 0.0, 0.0)
            )
            .is_none()
        );
    }
}
