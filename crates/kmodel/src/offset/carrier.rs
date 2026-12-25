//! Offset carriers: each surface moved along its natural normal.

use kcore::math::sin;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};

use crate::brep::BrepSurface;
use crate::numeric::Side;
use crate::resurface::carrier::decide;

/// Result of moving one carrier surface.
pub(crate) enum Moved {
    /// The moved surface.
    Surface(BrepSurface),
    /// The surface shrank onto its spine: a radius (of a torus, the
    /// tube's) is certified not positive.
    Collapsed,
    /// The surface would meet itself: a torus tube reached its axis.
    SelfMeeting,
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
/// tube radius grow by `delta`; a cone keeps its half-angle and axis, and
/// the apex of the face's nappe (`+1` along the frame's `z` from the apex,
/// `-1` against it) moves by `∓delta / sin α` along the axis.
pub(crate) fn move_surface(surface: &BrepSurface, delta: f64, nappe: f64, scale: f64) -> Moved {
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
                Some(false) => return Moved::SelfMeeting,
                None => return Moved::Ambiguous,
            }
            Torus::new(*torus.frame(), torus.major_radius(), r).map(BrepSurface::Torus)
        }
        BrepSurface::Cone(cone) => {
            let frame = cone.frame();
            let shift = -nappe * delta / sin(cone.half_angle());
            Cone::new(
                frame.with_origin(frame.origin() + frame.z() * shift),
                cone.radius(),
                cone.half_angle(),
            )
            .map(BrepSurface::Cone)
        }
        // Refused by `refuse_splines` before any carrier moves.
        BrepSurface::Spline(_) => return Moved::Ambiguous,
    };
    match made {
        Ok(surface) => Moved::Surface(surface),
        Err(_) => Moved::SelfMeeting,
    }
}
