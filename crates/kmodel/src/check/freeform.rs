//! Conventions of forms with spline carriers.

use kgeom::vec::Vec3;

use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepSurface, EdgeSpan, FaceIx, SplineTable, SurfaceIx,
};
use crate::freeform::arc::Arc;
use crate::freeform::form::Form;
use crate::freeform::trace::trace;
use crate::measure::LoopShape;

/// Whether a spline surface handle is valid in the form's table.
pub(super) fn surface_is_held(brep: &Brep, surface: &BrepSurface) -> bool {
    match surface {
        BrepSurface::Spline(handle) => brep.splines.surface(*handle).is_some(),
        _ => true,
    }
}

/// Whether a spline curve handle is valid and names the curve's period.
pub(super) fn curve_is_held(brep: &Brep, curve: &BrepCurve) -> bool {
    match curve {
        BrepCurve::Spline(handle) => brep
            .splines
            .curve(*handle)
            .is_some_and(|c| c.period() == handle.period),
        _ => true,
    }
}

/// Whether the surface has no boundary.
pub(crate) fn is_closed(surface: &BrepSurface, splines: &SplineTable) -> bool {
    match surface {
        BrepSurface::Spline(handle) => splines.surface(*handle).is_some_and(|s| s.is_closed()),
        BrepSurface::Sphere(_) | BrepSurface::Torus(_) => true,
        _ => false,
    }
}

/// The parameter range an edge covers.
pub(crate) fn range_of(edge: &BrepEdge, curve: &BrepCurve) -> Option<(f64, f64)> {
    match edge.span {
        EdgeSpan::Bounded { range, .. } => Some(range),
        EdgeSpan::Ring => curve.period().map(|p| (0.0, p)),
    }
}

/// Whether an edge certifiably lies within `tolerance` of a face's surface,
/// when either of them is a spline; `None` when neither is.
pub(super) fn edge_on_surface(
    brep: &Brep,
    edge: &BrepEdge,
    surface: SurfaceIx,
    tolerance: f64,
) -> Option<bool> {
    let curve = brep.curves.get(edge.curve.0)?;
    let surface = brep.surfaces.get(surface.0)?;
    if !matches!(curve, BrepCurve::Spline(_)) && !matches!(surface, BrepSurface::Spline(_)) {
        return None;
    }
    let found = || {
        let arc = Arc::of(curve, &brep.splines)?;
        let range = range_of(edge, curve)?;
        let aim = 1e-2 * tolerance;
        let distance = match surface {
            BrepSurface::Spline(handle) => {
                let surface = brep.splines.surface(*handle)?;
                trace(surface, &arc, range, tolerance, aim).ok()?.deviation
            }
            analytic => Form::of(analytic)?.deviation(&arc, range, aim)?,
        };
        Some(distance <= tolerance)
    };
    Some(found().unwrap_or(false))
}

/// The advance of a spline edge around an axis and its least distance from
/// a point on that axis, for faces on cones.
pub(super) fn around(
    brep: &Brep,
    curve: &BrepCurve,
    range: (f64, f64),
    apex: Vec3,
    [x, y]: [Vec3; 2],
) -> Option<(f64, f64)> {
    let arc = Arc::of(curve, &brep.splines)?;
    // The distance from the axis bounds that from the apex.
    arc.turning(range, apex, x, y)
}

/// The loops of a face on a spline surface bound one region on their left:
/// one loop around a disc and holes in it, or holes and loops around the
/// surface whose turns cancel, up to one turn about a pole in the region.
/// The first loop that contradicts this is named.
pub(super) fn wrong_loop(
    brep: &Brep,
    face: FaceIx,
    shapes: &[LoopShape],
    floor: impl Fn(usize) -> f64,
) -> Option<usize> {
    let surface = match brep.surfaces.get(brep.faces.get(face.0)?.surface.0)? {
        BrepSurface::Spline(handle) => brep.splines.surface(*handle)?,
        _ => return None,
    };
    let has_pole = (0..2).any(|k| surface.poles(k).iter().any(Option::is_some));
    let sphere_like = surface.is_closed() && has_pole;
    if sphere_like {
        // Every loop bounds a disc on either side.
        return None;
    }
    let (mut turns, mut winding, mut outer) = ([0_i64; 2], None, None);
    for (index, shape) in shapes.iter().enumerate() {
        match *shape {
            LoopShape::Winding { axis, tube } => {
                turns = [turns[0] + axis, turns[1] + tube];
                winding = Some(index);
            }
            LoopShape::Closed { area } if area < -floor(index) => {}
            LoopShape::Closed { area } if area > floor(index) && outer.is_none() => {
                outer = Some(index)
            }
            LoopShape::Closed { .. } => return Some(index),
        }
    }
    let spare = i64::from(has_pole);
    let closed = surface.is_closed();
    match (winding, outer) {
        (Some(last), _) if turns[0].abs() + turns[1].abs() > spare => Some(last),
        (Some(_), Some(outer)) => Some(outer),
        (None, None) if !closed && !shapes.is_empty() => Some(0),
        _ => None,
    }
}
