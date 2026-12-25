//! Geometry entities of the supported subset: points, directions,
//! placements, `LINE`/`CIRCLE` (through `SURFACE_CURVE`, `SEAM_CURVE`,
//! `INTERSECTION_CURVE`, and `TRIMMED_CURVE` wrappers), `PLANE`, and
//! `CYLINDRICAL_SURFACE`. Lengths are scaled to metres on the way in.

use kgeom::curve::{Circle, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cylinder, Plane};
use kgeom::vec::{Point3, Vec3};
use kmodel::brep::{BrepCurve, BrepSurface};

use super::model::{Model, Rec};
use crate::error::{At, StepReadError};

/// Bound on wrapper chains (`SURFACE_CURVE` → `TRIMMED_CURVE` → ...).
const MAX_WRAPPERS: usize = 16;

fn invalid(at: At, reason: &'static str) -> StepReadError {
    StepReadError::InvalidGeometry { at, reason }
}

fn unexpected(rec: &Rec<'_>, expected: &'static str) -> StepReadError {
    StepReadError::UnexpectedEntity {
        at: rec.at,
        entity: rec.name().to_owned(),
        expected,
    }
}

fn unsupported(rec: &Rec<'_>) -> StepReadError {
    StepReadError::Unsupported {
        at: rec.at,
        entity: rec.name().to_owned(),
    }
}

fn finite(v: Vec3) -> bool {
    v.x.is_finite() && v.y.is_finite() && v.z.is_finite()
}

/// `CARTESIAN_POINT` scaled to metres.
pub(crate) fn point(m: &Model<'_>, id: u64, scale: f64, from: At) -> Result<Point3, StepReadError> {
    let rec = m.simple(id, from)?;
    if rec.name() != "CARTESIAN_POINT" {
        return Err(unexpected(&rec, "CARTESIAN_POINT"));
    }
    rec.arity(2)?;
    let c = rec.reals(1)?;
    let [x, y, z] = c[..] else {
        return Err(invalid(rec.at, "point is not three-dimensional"));
    };
    let p = Point3::new(x * scale, y * scale, z * scale);
    if !finite(p) {
        return Err(invalid(rec.at, "point coordinate overflows"));
    }
    Ok(p)
}

/// `DIRECTION` (unscaled, not normalized, non-zero).
pub(crate) fn direction(m: &Model<'_>, id: u64, from: At) -> Result<Vec3, StepReadError> {
    let rec = m.simple(id, from)?;
    if rec.name() != "DIRECTION" {
        return Err(unexpected(&rec, "DIRECTION"));
    }
    rec.arity(2)?;
    let c = rec.reals(1)?;
    let [x, y, z] = c[..] else {
        return Err(invalid(rec.at, "direction is not three-dimensional"));
    };
    let d = Vec3::new(x, y, z);
    if d.normalized().is_none() || !finite(d) {
        return Err(invalid(rec.at, "direction has zero length"));
    }
    Ok(d)
}

/// `AXIS2_PLACEMENT_3D` with the ISO 10303-42 defaults for omitted axes.
pub(crate) fn placement(
    m: &Model<'_>,
    id: u64,
    scale: f64,
    from: At,
) -> Result<Frame, StepReadError> {
    let rec = m.simple(id, from)?;
    if rec.name() == "AXIS2_PLACEMENT_2D" {
        return Err(unsupported(&rec));
    }
    if rec.name() != "AXIS2_PLACEMENT_3D" {
        return Err(unexpected(&rec, "AXIS2_PLACEMENT_3D"));
    }
    rec.arity(4)?;
    let origin = point(m, rec.reference(1)?, scale, rec.at)?;
    let z = match rec.opt_reference(2)? {
        Some(d) => direction(m, d, rec.at)?,
        None => Vec3::new(0.0, 0.0, 1.0),
    };
    let x = match rec.opt_reference(3)? {
        Some(d) => direction(m, d, rec.at)?,
        None => {
            // first_proj_axis: world x unless the axis is parallel to it.
            let zx = Vec3::new(1.0, 0.0, 0.0);
            if z.cross(zx).norm() <= 1e-12 * z.norm() {
                Vec3::new(0.0, 1.0, 0.0)
            } else {
                zx
            }
        }
    };
    Frame::new(origin, z, x).map_err(|_| invalid(rec.at, "placement axes are parallel"))
}

/// A resolved edge curve: the base geometry entity, its carrier, and whether
/// the wrappers reverse its direction.
pub(crate) struct ResolvedCurve {
    pub base: u64,
    pub curve: BrepCurve,
    pub reversed: bool,
}

/// Resolve an edge geometry reference to a `LINE` or `CIRCLE` carrier.
pub(crate) fn curve(
    m: &Model<'_>,
    id: u64,
    scale: f64,
    from: At,
) -> Result<ResolvedCurve, StepReadError> {
    let mut chain: Vec<u64> = Vec::new();
    let mut current = id;
    let mut reversed = false;
    let mut from = from;
    loop {
        if chain.contains(&current) {
            return Err(StepReadError::CyclicReference { at: m.at(current) });
        }
        if chain.len() >= MAX_WRAPPERS {
            return Err(StepReadError::NestingTooDeep {
                line: m.at(current).line,
                limit: MAX_WRAPPERS,
            });
        }
        chain.push(current);
        let rec = m.simple(current, from)?;
        match rec.name() {
            "SURFACE_CURVE" | "SEAM_CURVE" | "INTERSECTION_CURVE" => {
                rec.arity(4)?;
                // Associated pcurves are derived data; mark them consulted.
                for p in rec.refs(2)? {
                    m.touch(p);
                }
                from = rec.at;
                current = rec.reference(1)?;
            }
            "TRIMMED_CURVE" => {
                rec.arity(6)?;
                if !rec.boolean(4)? {
                    reversed = !reversed;
                }
                from = rec.at;
                current = rec.reference(1)?;
            }
            "LINE" => {
                rec.arity(3)?;
                let origin = point(m, rec.reference(1)?, scale, rec.at)?;
                let vector = m.simple(rec.reference(2)?, rec.at)?;
                if vector.name() != "VECTOR" {
                    return Err(unexpected(&vector, "VECTOR"));
                }
                vector.arity(3)?;
                let dir = direction(m, vector.reference(1)?, vector.at)?;
                let magnitude = vector.real(2)?;
                if magnitude.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                    return Err(invalid(vector.at, "vector magnitude is not positive"));
                }
                let line =
                    Line::new(origin, dir).map_err(|_| invalid(rec.at, "degenerate line"))?;
                return Ok(ResolvedCurve {
                    base: current,
                    curve: BrepCurve::Line(line),
                    reversed,
                });
            }
            "CIRCLE" => {
                rec.arity(3)?;
                let frame = placement(m, rec.reference(1)?, scale, rec.at)?;
                let radius = rec.real(2)? * scale;
                let circle = Circle::new(frame, radius)
                    .map_err(|_| invalid(rec.at, "circle radius is not positive"))?;
                return Ok(ResolvedCurve {
                    base: current,
                    curve: BrepCurve::Circle(circle),
                    reversed,
                });
            }
            _ => return Err(unsupported(&rec)),
        }
    }
}

/// Resolve a face geometry reference to a `PLANE` or `CYLINDRICAL_SURFACE`.
pub(crate) fn surface(
    m: &Model<'_>,
    id: u64,
    scale: f64,
    from: At,
) -> Result<BrepSurface, StepReadError> {
    let rec = m.simple(id, from)?;
    match rec.name() {
        "PLANE" => {
            rec.arity(2)?;
            Ok(BrepSurface::Plane(Plane::new(placement(
                m,
                rec.reference(1)?,
                scale,
                rec.at,
            )?)))
        }
        "CYLINDRICAL_SURFACE" => {
            rec.arity(3)?;
            let frame = placement(m, rec.reference(1)?, scale, rec.at)?;
            let radius = rec.real(2)? * scale;
            Cylinder::new(frame, radius)
                .map(BrepSurface::Cylinder)
                .map_err(|_| invalid(rec.at, "cylinder radius is not positive"))
        }
        _ => Err(unsupported(&rec)),
    }
}

/// Distance from `p` to a carrier curve.
pub(crate) fn curve_distance(c: &BrepCurve, p: Point3) -> f64 {
    match c {
        BrepCurve::Line(l) => {
            let d = p - l.origin();
            (d - l.dir() * d.dot(l.dir())).norm()
        }
        BrepCurve::Circle(c) => {
            let l = c.frame().to_local(p);
            let dr = (l.x * l.x + l.y * l.y).sqrt() - c.radius();
            (dr * dr + l.z * l.z).sqrt()
        }
        _ => f64::INFINITY,
    }
}

/// Distance from `p` to a carrier surface.
pub(crate) fn surface_distance(s: &BrepSurface, p: Point3) -> f64 {
    match s {
        BrepSurface::Plane(pl) => pl.frame().to_local(p).z.abs(),
        BrepSurface::Cylinder(c) => {
            let l = c.frame().to_local(p);
            ((l.x * l.x + l.y * l.y).sqrt() - c.radius()).abs()
        }
        _ => f64::INFINITY,
    }
}
