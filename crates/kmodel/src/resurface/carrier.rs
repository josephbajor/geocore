//! Carrier geometry for carrier substitution: signed distances, curve
//! evaluation and projection, and the guarded three-way decisions.
//!
//! Every metric decision goes through [`decide`]: the floating-point value
//! is widened by a rounding guard proportional to the model scale and
//! classified by [`crate::numeric::side`], so a value is *zero* only when
//! certified within `EPS_ON`, *signed* only when certified beyond `EPS_OFF`,
//! and ambiguous (a typed refusal) in between.

use kcore::math::{atan2, sincos};
use kgeom::curve::Curve;
use kgeom::vec::Vec3;

use super::ResurfaceError;
use crate::brep::{BrepCurve, BrepSurface};
use crate::numeric::{Side, ispan, side};

/// Relative rounding guard added around every floating-point quantity
/// before it is classified, in units of the model scale.
const ROUNDING: f64 = 1.0e-13;

/// Three-way decision on a signed length `value` computed at model scale
/// `scale`.
pub(crate) fn decide(value: f64, scale: f64) -> Side {
    if !value.is_finite() {
        return Side::Ambiguous;
    }
    let guard = ROUNDING * scale.max(1.0);
    side(ispan(value - guard, value + guard))
}

/// Whether a non-negative deviation is certified zero (`Ok(true)`),
/// certified non-zero (`Ok(false)`), or ambiguous (a refusal at `at`).
pub(crate) fn is_zero(
    deviation: f64,
    scale: f64,
    predicate: &'static str,
    at: Vec3,
) -> Result<bool, ResurfaceError> {
    match decide(deviation, scale) {
        Side::On => Ok(true),
        Side::Pos | Side::Neg => Ok(false),
        Side::Ambiguous => Err(ambiguous(predicate, at)),
    }
}

/// A guard-band refusal.
pub(crate) fn ambiguous(predicate: &'static str, at: Vec3) -> ResurfaceError {
    ResurfaceError::AmbiguousGeometry {
        predicate,
        at: at.to_array(),
    }
}

/// Component of `v` perpendicular to the unit vector `z`.
pub(crate) fn perp(v: Vec3, z: Vec3) -> Vec3 {
    v - z * v.dot(z)
}

/// Signed distance of `p` from `surface` along the natural normal, and the
/// natural normal at the foot point; `None` on an axis or at a center. A
/// cone is measured from the nappe on whose side of the apex `p` lies.
pub(crate) fn distance(surface: &BrepSurface, p: Vec3) -> Option<(f64, Vec3)> {
    match surface {
        BrepSurface::Plane(plane) => {
            let frame = plane.frame();
            Some(((p - frame.origin()).dot(frame.z()), frame.z()))
        }
        BrepSurface::Cylinder(cylinder) => {
            let frame = cylinder.frame();
            let radial = perp(p - frame.origin(), frame.z());
            Some((radial.norm() - cylinder.radius(), radial.normalized()?))
        }
        BrepSurface::Sphere(sphere) => {
            let radial = p - sphere.frame().origin();
            Some((radial.norm() - sphere.radius(), radial.normalized()?))
        }
        BrepSurface::Cone(cone) => {
            // The carrier is the double cone; the natural normal points away
            // from the axis on both nappes, so its axial part points away
            // from the nappe's opening.
            let z = cone.frame().z();
            let q = p - cone.apex();
            let radial = perp(q, z);
            let e = radial.normalized()?;
            let (sin_a, cos_a) = sincos(cone.half_angle());
            let nappe = if q.dot(z) < 0.0 { -1.0 } else { 1.0 };
            Some((
                radial.norm() * cos_a - q.dot(z).abs() * sin_a,
                e * cos_a - z * (nappe * sin_a),
            ))
        }
        BrepSurface::Torus(torus) => {
            let frame = torus.frame();
            let q = p - frame.origin();
            let radial = perp(q, frame.z());
            let e = radial.normalized()?;
            let tube = e * (radial.norm() - torus.major_radius()) + frame.z() * q.dot(frame.z());
            Some((tube.norm() - torus.minor_radius(), tube.normalized()?))
        }
        BrepSurface::Spline(_) => None,
    }
}

/// Point and first derivative of a carrier curve.
pub(crate) fn curve_eval(curve: &BrepCurve, t: f64) -> (Vec3, Vec3) {
    let derivs = match curve {
        BrepCurve::Line(line) => line.eval_derivs(t, 1),
        BrepCurve::Circle(circle) => circle.eval_derivs(t, 1),
        BrepCurve::Ellipse(ellipse) => ellipse.eval_derivs(t, 1),
        BrepCurve::Intersection(curve) => curve.eval_derivs(t, 1),
        // Refused by `refuse_splines` before any carrier is evaluated.
        BrepCurve::Spline(_) => return (curve.eval(t), curve.eval(t)),
    };
    (derivs.d[0], derivs.d[1])
}

/// Parameter of the point of `curve` nearest `p` (for an ellipse, a local
/// minimum reached from the point's parametric angle; for an intersection
/// curve, the nearest that sampling and refinement find).
pub(crate) fn project(curve: &BrepCurve, p: Vec3) -> f64 {
    match curve {
        BrepCurve::Line(line) => (p - line.origin()).dot(line.dir()),
        BrepCurve::Circle(circle) => {
            let frame = circle.frame();
            let q = p - frame.origin();
            atan2(q.dot(frame.y()), q.dot(frame.x()))
        }
        BrepCurve::Ellipse(ellipse) => {
            let frame = ellipse.frame();
            let (a, b) = (ellipse.major_radius(), ellipse.minor_radius());
            let q = p - frame.origin();
            let mut t = atan2(q.dot(frame.y()) / b, q.dot(frame.x()) / a);
            // Newton on the stationarity condition C'(t)·(C(t) − p) = 0.
            for _ in 0..8 {
                let (s, c) = sincos(t);
                let point = frame.origin() + frame.x() * (a * c) + frame.y() * (b * s);
                let d1 = frame.x() * (-a * s) + frame.y() * (b * c);
                let d2 = frame.x() * (-a * c) + frame.y() * (-b * s);
                let g = d1.dot(point - p);
                let dg = d2.dot(point - p) + d1.dot(d1);
                if dg <= 0.0 || !dg.is_finite() {
                    break;
                }
                let step = g / dg;
                t -= step;
                if step.abs() <= 1e-15 {
                    break;
                }
            }
            t
        }
        BrepCurve::Intersection(curve) => super::general::foot(curve, p).0,
        BrepCurve::Spline(_) => f64::NAN,
    }
}

/// Radius-like scale of a curve, converting parameter windows to lengths.
pub(crate) fn curve_radius(curve: &BrepCurve) -> f64 {
    match curve {
        BrepCurve::Line(_) => 1.0,
        BrepCurve::Circle(circle) => circle.radius(),
        BrepCurve::Ellipse(ellipse) => ellipse.minor_radius(),
        // No radius: `advance` measures along such a curve.
        BrepCurve::Intersection(_) | BrepCurve::Spline(_) => f64::NAN,
    }
}

/// Signed length standing for the way along `curve` from parameter `from` to
/// `to`: exact on a line, `radius · angle` on a circle, a value of the same
/// size on an ellipse, and the chord on an intersection curve. It vanishes
/// exactly where the way does, which is what it is compared with.
pub(crate) fn advance(curve: &BrepCurve, from: f64, to: f64) -> f64 {
    match curve {
        BrepCurve::Intersection(_) => {
            let chord = curve_eval(curve, from).0.dist(curve_eval(curve, to).0);
            chord.copysign(to - from)
        }
        _ => (to - from) * curve_radius(curve),
    }
}

/// Largest coordinate magnitude or radius of a surface.
pub(crate) fn surface_extent(surface: &BrepSurface) -> f64 {
    match surface {
        BrepSurface::Plane(plane) => plane.frame().origin().norm(),
        BrepSurface::Cylinder(cylinder) => cylinder.frame().origin().norm() + cylinder.radius(),
        BrepSurface::Sphere(sphere) => sphere.frame().origin().norm() + sphere.radius(),
        BrepSurface::Cone(cone) => cone.frame().origin().norm() + cone.radius(),
        BrepSurface::Torus(torus) => {
            torus.frame().origin().norm() + torus.major_radius() + torus.minor_radius()
        }
        BrepSurface::Spline(_) => f64::NAN,
    }
}

/// The origin of a carrier's frame, a point to report it by.
pub(crate) fn surface_origin(surface: &BrepSurface) -> Vec3 {
    match surface {
        BrepSurface::Plane(plane) => plane.frame().origin(),
        BrepSurface::Cylinder(cylinder) => cylinder.frame().origin(),
        BrepSurface::Sphere(sphere) => sphere.frame().origin(),
        BrepSurface::Cone(cone) => cone.frame().origin(),
        BrepSurface::Torus(torus) => torus.frame().origin(),
        BrepSurface::Spline(_) => Vec3::new(f64::NAN, f64::NAN, f64::NAN),
    }
}

/// Distance from `p` to a carrier curve (to the local nearest point of an
/// ellipse).
pub(crate) fn curve_distance(curve: &BrepCurve, p: Vec3) -> f64 {
    curve_eval(curve, project(curve, p)).0.dist(p)
}
