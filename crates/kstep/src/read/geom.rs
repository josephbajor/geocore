//! Geometry entities of the supported subset: points, directions,
//! placements, `LINE`/`CIRCLE`/`ELLIPSE` and the curves of [`super::section`]
//! (through `SURFACE_CURVE`, `SEAM_CURVE`, `INTERSECTION_CURVE`, and
//! `TRIMMED_CURVE` wrappers), `PLANE`,
//! `CYLINDRICAL_SURFACE`, `CONICAL_SURFACE`, `SPHERICAL_SURFACE`,
//! `TOROIDAL_SURFACE`, and through [`super::spline`] and [`super::swept`]
//! B-spline and swept surfaces. Lengths are scaled to metres and plane angles to
//! radians on the way in.
//!
//! Parameter conventions (ISO 10303-42 → `kgeom`): `CONICAL_SURFACE(position,
//! radius, semi_angle)` has `radius` in the placement's xy plane and widens
//! along `+z` by `semi_angle`, exactly `kgeom::surface::Cone`'s `radius` and
//! `half_angle` (a zero radius, the apex at the placement origin, moves the
//! frame origin one file length unit along the axis); `ELLIPSE(position,
//! semi_axis_1, semi_axis_2)` with `semi_axis_1 < semi_axis_2` turns the
//! placement a quarter turn so the major axis is the frame's `x`.

use std::collections::BTreeMap;
use std::rc::Rc;

use kcore::math;
use kgeom::curve::{Circle, Ellipse, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::{Point3, Vec3};
use kmodel::brep::{BrepCurve, BrepSurface};
use kmodel::freeform::SplineSurface;

use super::model::{Model, Rec};
use super::section::{self, SectionCurve};
use super::spline;
use super::swept::{self, Swept};
use crate::error::{At, StepReadError};

/// Bound on wrapper chains (`SURFACE_CURVE` → `TRIMMED_CURVE` → ...).
const MAX_WRAPPERS: usize = 16;

pub(super) fn invalid(at: At, reason: &'static str) -> StepReadError {
    StepReadError::InvalidGeometry { at, reason }
}

pub(super) fn unexpected(rec: &Rec<'_>, expected: &'static str) -> StepReadError {
    StepReadError::UnexpectedEntity {
        at: rec.at,
        entity: rec.name().to_owned(),
        expected,
    }
}

pub(super) fn unsupported(rec: &Rec<'_>) -> StepReadError {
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
    settled(
        Frame::new(origin, z, x).ok(),
        |f| Frame::new(origin, f.z(), f.x()).ok(),
        |f| [f.z().to_array(), f.x().to_array()],
    )
    .ok_or(invalid(rec.at, "placement axes are parallel"))
}

/// The value repeated normalization settles on. Normalizing a unit vector can
/// move its last digits, back and forth between two values at worst; taking
/// one of them makes the carriers of a rewritten file those of the file.
fn settled<T: PartialEq + Copy>(
    first: Option<T>,
    again: impl Fn(&T) -> Option<T>,
    digits: impl Fn(&T) -> [[f64; 3]; 2],
) -> Option<T> {
    const ROUNDS: usize = 8;
    let mut seen = vec![first?];
    for _ in 0..ROUNDS {
        let last = seen[seen.len() - 1];
        let next = again(&last)?;
        if let Some(k) = seen.iter().position(|s| *s == next) {
            // A cycle, entered at its `k`-th value or, from another file,
            // anywhere: the choice must not depend on where.
            let order = |a: &T, b: &T| {
                let (a, b) = (digits(a), digits(b));
                let mut each = a.as_flattened().iter().zip(b.as_flattened());
                each.find_map(|(x, y)| Some(x.total_cmp(y)).filter(|o| o.is_ne()))
                    .unwrap_or(core::cmp::Ordering::Equal)
            };
            return seen[k..].iter().copied().min_by(order);
        }
        seen.push(next);
    }
    seen.pop()
}

/// The geometry of an edge curve as the file gives it.
pub(crate) enum FileCurve {
    /// A carrier of the neutral form.
    Exact(Box<BrepCurve>),
    /// A curve to be matched with the intersection of the edge's two
    /// surfaces ([`super::section`]).
    Section(Rc<SectionCurve>),
}

impl FileCurve {
    pub fn exact(curve: BrepCurve) -> FileCurve {
        FileCurve::Exact(Box::new(curve))
    }
}

/// A resolved edge curve: the base geometry entity, its geometry, and
/// whether the wrappers reverse its direction.
pub(crate) struct ResolvedCurve {
    pub base: u64,
    pub curve: FileCurve,
    pub reversed: bool,
}

/// Resolve an edge geometry reference through its wrappers. `known` holds the
/// section curves already read, by instance.
pub(crate) fn curve(
    m: &Model<'_>,
    id: u64,
    scale: f64,
    from: At,
    known: &BTreeMap<u64, Rc<SectionCurve>>,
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
        let read = match known.get(&current) {
            Some(curve) => Some(curve.clone()),
            None => section::complex_spline(m, current, scale, from)?.map(Rc::new),
        };
        if let Some(curve) = read {
            return Ok(ResolvedCurve {
                base: current,
                curve: FileCurve::Section(curve),
                reversed,
            });
        }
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
                let line = settled(
                    Line::new(origin, dir).ok(),
                    |l| Line::new(origin, l.dir()).ok(),
                    |l| [l.dir().to_array(), [0.0; 3]],
                )
                .ok_or(invalid(rec.at, "degenerate line"))?;
                return Ok(ResolvedCurve {
                    base: current,
                    curve: FileCurve::exact(BrepCurve::Line(line)),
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
                    curve: FileCurve::exact(BrepCurve::Circle(circle)),
                    reversed,
                });
            }
            "ELLIPSE" => {
                rec.arity(4)?;
                let frame = placement(m, rec.reference(1)?, scale, rec.at)?;
                let (a, b) = (rec.real(2)? * scale, rec.real(3)? * scale);
                let positive = |r: f64| r.is_finite() && r > 0.0;
                if !positive(a) || !positive(b) {
                    return Err(invalid(rec.at, "ellipse semi-axis is not positive"));
                }
                // The major axis is the kgeom frame's x.
                let (frame, a, b) = if a >= b {
                    (frame, a, b)
                } else {
                    let turned = Frame::new(frame.origin(), frame.z(), frame.y())
                        .map_err(|_| invalid(rec.at, "ellipse placement is degenerate"))?;
                    (turned, b, a)
                };
                let ellipse = Ellipse::new(frame, a, b)
                    .map_err(|_| invalid(rec.at, "ellipse semi-axis is not positive"))?;
                return Ok(ResolvedCurve {
                    base: current,
                    curve: FileCurve::exact(BrepCurve::Ellipse(ellipse)),
                    reversed,
                });
            }
            name if section::NAMES.contains(&name) => {
                return Ok(ResolvedCurve {
                    base: current,
                    curve: section::curve(m, &rec, scale)?,
                    reversed,
                });
            }
            _ => return Err(unsupported(&rec)),
        }
    }
}

/// The geometry of a face as the file gives it.
pub(crate) enum FileSurface {
    /// An analytic carrier.
    Exact(BrepSurface),
    /// A B-spline surface in canonical form.
    Spline(Box<SplineSurface>),
    /// A swept surface, whose class and extent depend on its faces.
    Swept(Box<Swept>),
}

/// Resolve a face geometry reference.
/// `angle` is the file's plane-angle unit in radians (`None`: not
/// interpretable).
pub(crate) fn surface(
    m: &Model<'_>,
    id: u64,
    scale: f64,
    angle: Option<f64>,
    from: At,
) -> Result<FileSurface, StepReadError> {
    if let Some(surface) = spline::complex_surface(m, id, scale, from)? {
        return Ok(surface);
    }
    let rec = m.simple(id, from)?;
    if spline::SURFACES.contains(&rec.name()) {
        return spline::surface(m, &rec, scale);
    }
    if swept::NAMES.contains(&rec.name()) {
        return swept::read(m, &rec, scale).map(|s| FileSurface::Swept(Box::new(s)));
    }
    elementary(m, &rec, scale, angle).map(FileSurface::Exact)
}

/// `AXIS1_PLACEMENT`: a point and a unit direction (`+z` when omitted).
pub(super) fn axis(
    m: &Model<'_>,
    id: u64,
    scale: f64,
    from: At,
) -> Result<(Point3, Vec3), StepReadError> {
    let rec = m.simple(id, from)?;
    if rec.name() != "AXIS1_PLACEMENT" {
        return Err(unexpected(&rec, "AXIS1_PLACEMENT"));
    }
    rec.arity(3)?;
    let origin = point(m, rec.reference(1)?, scale, rec.at)?;
    let z = match rec.opt_reference(2)? {
        Some(d) => direction(m, d, rec.at)?,
        None => Vec3::new(0.0, 0.0, 1.0),
    };
    let z = z.normalized();
    Ok((origin, z.ok_or(invalid(rec.at, "axis has no direction"))?))
}

fn elementary(
    m: &Model<'_>,
    rec: &Rec<'_>,
    scale: f64,
    angle: Option<f64>,
) -> Result<BrepSurface, StepReadError> {
    let length = |i: usize| -> Result<f64, StepReadError> {
        let r = rec.real(i)? * scale;
        if r.is_finite() && r > 0.0 {
            Ok(r)
        } else {
            Err(invalid(rec.at, "surface radius is not positive"))
        }
    };
    match rec.name() {
        "CONICAL_SURFACE" => {
            rec.arity(4)?;
            let frame = placement(m, rec.reference(1)?, scale, rec.at)?;
            let radius = rec.real(2)? * scale;
            let angle = angle.ok_or(StepReadError::Units {
                at: rec.at,
                reason: "plane-angle unit of the context cannot be interpreted",
            })?;
            let half_angle = rec.real(3)? * angle;
            cone(rec.at, frame, radius, half_angle, scale).map(BrepSurface::Cone)
        }
        "SPHERICAL_SURFACE" => {
            rec.arity(3)?;
            let frame = placement(m, rec.reference(1)?, scale, rec.at)?;
            Sphere::new(frame, length(2)?)
                .map(BrepSurface::Sphere)
                .map_err(|_| invalid(rec.at, "sphere radius is not positive"))
        }
        "TOROIDAL_SURFACE" => {
            rec.arity(4)?;
            let frame = placement(m, rec.reference(1)?, scale, rec.at)?;
            let (major, minor) = (length(2)?, length(3)?);
            if major <= minor {
                // A spindle or horn torus: outside the neutral carrier class.
                return Err(unsupported(rec));
            }
            Torus::new(frame, major, minor)
                .map(BrepSurface::Torus)
                .map_err(|_| invalid(rec.at, "torus radii"))
        }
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
        _ => Err(unsupported(rec)),
    }
}

/// A `kgeom` cone from STEP's `(position, radius, semi_angle)`.
fn cone(
    at: At,
    frame: Frame,
    radius: f64,
    half_angle: f64,
    unit: f64,
) -> Result<Cone, StepReadError> {
    if !(half_angle.is_finite() && half_angle > 0.0 && half_angle < core::f64::consts::FRAC_PI_2) {
        return Err(invalid(
            at,
            "cone semi-angle is not between 0 and a right angle",
        ));
    }
    if !(radius.is_finite() && radius >= 0.0) {
        return Err(invalid(at, "cone radius is negative"));
    }
    let (frame, radius) = if radius > 0.0 {
        (frame, radius)
    } else {
        let (s, c) = math::sincos(half_angle);
        (
            frame.with_origin(frame.point_at(0.0, 0.0, unit)),
            unit * s / c,
        )
    };
    Cone::new(frame, radius, half_angle).map_err(|_| invalid(at, "cone parameters"))
}

/// Parametric angle of the point of `e` nearest to `p` (eccentric-angle
/// estimate refined by Newton steps), unwrapped.
pub(crate) fn ellipse_param(e: &Ellipse, p: Point3) -> f64 {
    let l = e.frame().to_local(p);
    let (a, b) = (e.major_radius(), e.minor_radius());
    let mut t = math::atan2(l.y * a, l.x * b);
    for _ in 0..8 {
        let (s, c) = math::sincos(t);
        let (dx, dy) = (a * c - l.x, b * s - l.y);
        let (tx, ty) = (-a * s, b * c);
        let g = dx * tx + dy * ty;
        let dg = tx * tx + ty * ty - dx * a * c - dy * b * s;
        if dg.is_nan() || dg <= 0.0 {
            break;
        }
        let step = (g / dg).clamp(-0.5, 0.5);
        t -= step;
        if step.abs() < 1e-15 {
            break;
        }
    }
    t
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
        BrepCurve::Ellipse(e) => {
            use kgeom::curve::Curve;
            e.eval(ellipse_param(e, p)).dist(p)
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
        BrepSurface::Cone(c) => {
            // Distance to the nearer of the two rulings in the meridian
            // plane through `p` (the carrier is the whole double cone: a
            // point on the far nappe has signed radius `−ρ`).
            let l = c.frame().to_local(p);
            let rho = (l.x * l.x + l.y * l.y).sqrt();
            let (s, co) = math::sincos(c.half_angle());
            let ruling = |rho: f64| ((rho - c.radius()) * co - l.z * s).abs();
            ruling(rho).min(ruling(-rho))
        }
        BrepSurface::Sphere(s) => (p.dist(s.frame().origin()) - s.radius()).abs(),
        BrepSurface::Torus(t) => {
            let l = t.frame().to_local(p);
            let rho = (l.x * l.x + l.y * l.y).sqrt() - t.major_radius();
            ((rho * rho + l.z * l.z).sqrt() - t.minor_radius()).abs()
        }
        _ => f64::INFINITY,
    }
}
