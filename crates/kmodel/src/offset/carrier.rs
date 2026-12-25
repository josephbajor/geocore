//! Carrier geometry for offsets: moved surfaces, signed distances, curve
//! evaluation and projection, and the guarded three-way decisions.
//!
//! Every metric decision goes through [`decide`]: the floating-point value
//! is widened by a rounding guard proportional to the model scale and
//! classified by [`crate::numeric::side`], so a value is *zero* only when
//! certified within `EPS_ON`, *signed* only when certified beyond `EPS_OFF`,
//! and ambiguous (a typed refusal) in between.

use kcore::math::{atan2, sin, sincos};
use kgeom::curve::Curve;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::Vec3;

use super::OffsetError;
use crate::brep::{BrepCurve, BrepSurface};
use crate::numeric::{Side, ispan, side};

/// Relative rounding guard added around every floating-point quantity
/// before it is classified, in units of the model scale.
const ROUNDING: f64 = 1.0e-13;

/// Three-way decision on a signed length `value` computed at model scale
/// `scale`.
pub(super) fn decide(value: f64, scale: f64) -> Side {
    if !value.is_finite() {
        return Side::Ambiguous;
    }
    let guard = ROUNDING * scale.max(1.0);
    side(ispan(value - guard, value + guard))
}

/// Whether a non-negative deviation is certified zero (`Ok(true)`),
/// certified non-zero (`Ok(false)`), or ambiguous (a refusal at `at`).
pub(super) fn is_zero(
    deviation: f64,
    scale: f64,
    predicate: &'static str,
    at: Vec3,
) -> Result<bool, OffsetError> {
    match decide(deviation, scale) {
        Side::On => Ok(true),
        Side::Pos | Side::Neg => Ok(false),
        Side::Ambiguous => Err(ambiguous(predicate, at)),
    }
}

/// A guard-band refusal.
pub(super) fn ambiguous(predicate: &'static str, at: Vec3) -> OffsetError {
    OffsetError::AmbiguousGeometry {
        predicate,
        at: at.to_array(),
    }
}

/// Component of `v` perpendicular to the unit vector `z`.
pub(super) fn perp(v: Vec3, z: Vec3) -> Vec3 {
    v - z * v.dot(z)
}

/// Result of moving one carrier surface.
pub(super) enum Moved {
    /// The moved surface.
    Surface(BrepSurface),
    /// A radius reached zero, or a torus tube its spine.
    Collapsed,
    /// The decision fell in the guard band.
    Ambiguous,
}

fn positive(value: f64, scale: f64) -> Option<bool> {
    match decide(value, scale) {
        Side::Pos => Some(true),
        Side::Neg | Side::On => Some(false),
        Side::Ambiguous => None,
    }
}

/// Move `surface` by `delta` along its natural normal.
///
/// A plane shifts along its normal; cylinder and sphere radii and the torus
/// tube radius grow by `delta`; a cone keeps its half-angle and axis, its
/// apex moving by `-delta / sin α` along the axis.
pub(super) fn move_surface(surface: &BrepSurface, delta: f64, scale: f64) -> Moved {
    let radius = |r: f64| match positive(r + delta, scale) {
        Some(true) => Ok(r + delta),
        Some(false) => Err(Moved::Collapsed),
        None => Err(Moved::Ambiguous),
    };
    let made = match *surface {
        BrepSurface::Plane(plane) => {
            let frame = plane.frame();
            return Moved::Surface(BrepSurface::Plane(Plane::new(
                frame.with_origin(frame.origin() + frame.z() * delta),
            )));
        }
        BrepSurface::Cylinder(cylinder) => match radius(cylinder.radius()) {
            Ok(r) => Cylinder::new(*cylinder.frame(), r).map(BrepSurface::Cylinder),
            Err(moved) => return moved,
        },
        BrepSurface::Sphere(sphere) => match radius(sphere.radius()) {
            Ok(r) => Sphere::new(*sphere.frame(), r).map(BrepSurface::Sphere),
            Err(moved) => return moved,
        },
        BrepSurface::Torus(torus) => {
            let r = match radius(torus.minor_radius()) {
                Ok(r) => r,
                Err(moved) => return moved,
            };
            match positive(torus.major_radius() - r, scale) {
                Some(true) => {}
                Some(false) => return Moved::Collapsed,
                None => return Moved::Ambiguous,
            }
            Torus::new(*torus.frame(), torus.major_radius(), r).map(BrepSurface::Torus)
        }
        BrepSurface::Cone(cone) => {
            let frame = cone.frame();
            let shift = -delta / sin(cone.half_angle());
            Cone::new(
                frame.with_origin(frame.origin() + frame.z() * shift),
                cone.radius(),
                cone.half_angle(),
            )
            .map(BrepSurface::Cone)
        }
    };
    match made {
        Ok(surface) => Moved::Surface(surface),
        Err(_) => Moved::Collapsed,
    }
}

/// Signed distance of `p` from `surface` along the natural normal, and the
/// natural normal at the foot point; `None` on an axis or at a center.
pub(super) fn distance(surface: &BrepSurface, p: Vec3) -> Option<(f64, Vec3)> {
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
            let z = cone.frame().z();
            let q = p - cone.apex();
            let radial = perp(q, z);
            let e = radial.normalized()?;
            let (sin_a, cos_a) = sincos(cone.half_angle());
            Some((
                radial.norm() * cos_a - q.dot(z) * sin_a,
                e * cos_a - z * sin_a,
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
    }
}

/// Point and first derivative of a carrier curve.
pub(super) fn curve_eval(curve: &BrepCurve, t: f64) -> (Vec3, Vec3) {
    let derivs = match curve {
        BrepCurve::Line(line) => line.eval_derivs(t, 1),
        BrepCurve::Circle(circle) => circle.eval_derivs(t, 1),
        BrepCurve::Ellipse(ellipse) => ellipse.eval_derivs(t, 1),
    };
    (derivs.d[0], derivs.d[1])
}

/// Parameter of the point of `curve` nearest `p` (for an ellipse, a local
/// minimum reached from the point's parametric angle).
pub(super) fn project(curve: &BrepCurve, p: Vec3) -> f64 {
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
    }
}

/// Radius-like scale of a curve, converting parameter windows to lengths.
pub(super) fn curve_radius(curve: &BrepCurve) -> f64 {
    match curve {
        BrepCurve::Line(_) => 1.0,
        BrepCurve::Circle(circle) => circle.radius(),
        BrepCurve::Ellipse(ellipse) => ellipse.minor_radius(),
    }
}

/// Largest coordinate magnitude or radius of a surface.
pub(super) fn surface_extent(surface: &BrepSurface) -> f64 {
    match surface {
        BrepSurface::Plane(plane) => plane.frame().origin().norm(),
        BrepSurface::Cylinder(cylinder) => cylinder.frame().origin().norm() + cylinder.radius(),
        BrepSurface::Sphere(sphere) => sphere.frame().origin().norm() + sphere.radius(),
        BrepSurface::Cone(cone) => cone.frame().origin().norm() + cone.radius(),
        BrepSurface::Torus(torus) => {
            torus.frame().origin().norm() + torus.major_radius() + torus.minor_radius()
        }
    }
}

/// The origin of a carrier's frame, a point to report it by.
pub(super) fn surface_origin(surface: &BrepSurface) -> Vec3 {
    match surface {
        BrepSurface::Plane(plane) => plane.frame().origin(),
        BrepSurface::Cylinder(cylinder) => cylinder.frame().origin(),
        BrepSurface::Sphere(sphere) => sphere.frame().origin(),
        BrepSurface::Cone(cone) => cone.frame().origin(),
        BrepSurface::Torus(torus) => torus.frame().origin(),
    }
}
