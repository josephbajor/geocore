//! `SURFACE_OF_LINEAR_EXTRUSION` and `SURFACE_OF_REVOLUTION`.
//!
//! ISO 10303-42 gives them as `S(u, v) = C(u) + v V` and as `C(v)` turned by
//! the angle `u` about the axis; both have the natural normal `S_u × S_v`.
//! Where the profile makes an analytic surface, that is the carrier: a line
//! gives planes, cylinders and cones, a circle cylinders, spheres and tori.
//! Every other profile gives a spline ([`kmodel::freeform::make`]), and the
//! two ways a file's surface goes beyond that class are settled by the faces
//! on it:
//!
//! * an extrusion is unbounded in `v`, the carrier covers the faces' edges;
//! * a profile that crosses the axis makes a surface that meets itself; the
//!   carrier is made from the stretch between crossings the faces are on.
//!
//! A revolution is always taken as a whole turn.

use kcore::math;
use kcore::tolerance::LINEAR_RESOLUTION;
use kgeom::curve::{Circle, Line};
use kgeom::frame::Frame;
use kgeom::param::ParamRange;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::{Point3, Vec3};
use kmodel::brep::{BrepCurve, BrepSurface};
use kmodel::freeform::arc::Arc;
use kmodel::freeform::form::Form;
use kmodel::freeform::{FreeformError, SplineCurve, SplineSurface, invert, make, roots};

use super::geom::{self, FileCurve, axis, direction, invalid, unexpected, unsupported};
use super::model::{Model, Rec};
use super::section::SectionCurve;
use super::spline;
use crate::error::{At, StepReadError};

/// Entities read here.
pub(super) const NAMES: [&str; 2] = ["SURFACE_OF_LINEAR_EXTRUSION", "SURFACE_OF_REVOLUTION"];

const TAU: f64 = core::f64::consts::TAU;

/// Sine of an angle below which two directions are parallel. Together with
/// [`TOUCH`] it bounds how far the analytic carrier is from the file's
/// surface, within the kernel's linear resolution.
const PARALLEL: f64 = 1e-12;

/// Distance below which a point is on an axis.
const TOUCH: f64 = 1e-2 * LINEAR_RESOLUTION;

/// A profile with a class of its own.
enum Profile {
    Line(Line),
    Circle(Circle),
    /// A closed ellipse as centre and semi-axes.
    Ellipse([Vec3; 3]),
    Spline(Box<SplineCurve>),
}

enum Sweep {
    Along(Vec3),
    About { origin: Point3, axis: Vec3 },
}

/// A swept surface as the file gives it.
pub(crate) struct Swept {
    at: At,
    entity: String,
    profile: Profile,
    /// The profile runs against its curve.
    reversed: bool,
    sweep: Sweep,
}

/// The faces on a surface: vertices of their edges, and points whose convex
/// hull holds the edges.
pub(super) struct Cover {
    pub vertices: Vec<Point3>,
    pub hull: Vec<Point3>,
    /// How far the vertices may be off the surface.
    pub reach: f64,
}

/// The carrier of a swept surface.
pub(super) enum Carrier {
    /// An analytic surface, and whether its natural normal is opposite to
    /// the file's.
    Exact(BrepSurface, bool),
    Spline(Box<SplineSurface>),
}

/// Read an instance named in [`NAMES`].
pub(super) fn read(m: &Model<'_>, rec: &Rec<'_>, scale: f64) -> Result<Swept, StepReadError> {
    rec.arity(3)?;
    let known = std::collections::BTreeMap::new();
    let curve = geom::curve(m, rec.reference(1)?, scale, rec.at, &known)?;
    let base = m.at(curve.base);
    let entity = m.type_name(curve.base);
    let other = || StepReadError::Unsupported {
        at: base,
        entity: entity.clone(),
    };
    let profile = match &curve.curve {
        FileCurve::Exact(c) => match **c {
            BrepCurve::Line(l) => Profile::Line(l),
            BrepCurve::Circle(c) => Profile::Circle(c),
            BrepCurve::Ellipse(e) => {
                let f = e.frame();
                let [a, b] = [f.x() * e.major_radius(), f.y() * e.minor_radius()];
                Profile::Ellipse([f.origin(), a, b])
            }
            _ => return Err(other()),
        },
        FileCurve::Section(c) => match &**c {
            SectionCurve::Whole(_, poles) => {
                let made = spline::curve(poles).map_err(|error| StepReadError::Spline {
                    at: base,
                    entity: entity.clone(),
                    error,
                })?;
                Profile::Spline(Box::new(made))
            }
            // Unbounded, so no spline.
            _ => return Err(other()),
        },
    };
    let sweep = match rec.name() {
        "SURFACE_OF_LINEAR_EXTRUSION" => {
            let vector = m.simple(rec.reference(2)?, rec.at)?;
            if vector.name() != "VECTOR" {
                return Err(unexpected(&vector, "VECTOR"));
            }
            vector.arity(3)?;
            let d = direction(m, vector.reference(1)?, vector.at)?;
            if vector.real(2)?.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                return Err(invalid(vector.at, "vector magnitude is not positive"));
            }
            let d = d.normalized();
            Sweep::Along(d.ok_or(invalid(vector.at, "direction has zero length"))?)
        }
        "SURFACE_OF_REVOLUTION" => {
            let (origin, axis) = axis(m, rec.reference(2)?, scale, rec.at)?;
            Sweep::About { origin, axis }
        }
        _ => return Err(unsupported(rec)),
    };
    Ok(Swept {
        at: rec.at,
        entity: rec.name().to_owned(),
        profile,
        reversed: curve.reversed,
        sweep,
    })
}

const DEGENERATE: FreeformError = FreeformError::Invalid("swept surface is degenerate");

fn degenerate<E>(_: E) -> FreeformError {
    DEGENERATE
}

impl Swept {
    /// The carrier covering the faces on the surface.
    pub fn carrier(&self, cover: &Cover) -> Result<Carrier, StepReadError> {
        let made = match self.sweep {
            Sweep::Along(d) => self.extruded(d, cover),
            Sweep::About { origin, axis } => self.revolved(origin, axis, cover),
        };
        made.map_err(|error| StepReadError::Spline {
            at: self.at,
            entity: self.entity.clone(),
            error,
        })
    }

    fn exact(&self, surface: BrepSurface, inward: bool) -> Carrier {
        Carrier::Exact(surface, inward != self.reversed)
    }

    /// The profile as a spline, in its own direction.
    fn spline(&self) -> Result<SplineCurve, FreeformError> {
        let curve = match &self.profile {
            Profile::Line(_) => return Err(DEGENERATE),
            Profile::Circle(c) => {
                let (f, r) = (c.frame(), c.radius());
                make::conic(f.origin(), f.x() * r, f.y() * r, (0.0, TAU))?
            }
            Profile::Ellipse([o, x, y]) => make::conic(*o, *x, *y, (0.0, TAU))?,
            Profile::Spline(c) => (**c).clone(),
        };
        self.directed(curve)
    }

    fn directed(&self, curve: SplineCurve) -> Result<SplineCurve, FreeformError> {
        if self.reversed {
            curve.reversed()
        } else {
            Ok(curve)
        }
    }

    fn extruded(&self, d: Vec3, cover: &Cover) -> Result<Carrier, FreeformError> {
        match &self.profile {
            Profile::Line(l) => {
                let frame = Frame::new(l.origin(), l.dir().cross(d), l.dir());
                let plane = Plane::new(frame.map_err(degenerate)?);
                return Ok(self.exact(BrepSurface::Plane(plane), false));
            }
            Profile::Circle(c) if c.frame().z().cross(d).norm() <= PARALLEL => {
                let cylinder = Cylinder::new(*c.frame(), c.radius()).map_err(degenerate)?;
                let inward = c.frame().z().dot(d) < 0.0;
                return Ok(self.exact(BrepSurface::Cylinder(cylinder), inward));
            }
            _ => {}
        }
        let curve = self.spline()?;
        let extent = |points: &[Point3]| {
            let along = points.iter().map(|p| p.dot(d));
            along.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                (lo.min(x), hi.max(x))
            })
        };
        let (faces, profile) = (extent(&cover.hull), extent(curve.nurbs().points()));
        let (lo, hi) = (faces.0 - profile.1, faces.1 - profile.0);
        if !(hi - lo > LINEAR_RESOLUTION && hi - lo < f64::INFINITY) {
            return Err(DEGENERATE);
        }
        let start = curve.image(|p| p + d * lo, false)?;
        make::extrusion(&start, d * (hi - lo)).map(|s| Carrier::Spline(Box::new(s)))
    }

    fn revolved(
        &self,
        origin: Point3,
        axis: Vec3,
        cover: &Cover,
    ) -> Result<Carrier, FreeformError> {
        let foot = |p: Point3| origin + axis * (p - origin).dot(axis);
        match &self.profile {
            Profile::Line(l) => return self.turned_line(l, origin, axis, cover),
            Profile::Circle(c) => {
                let (centre, z) = (c.frame().origin(), c.frame().z());
                let out = centre - foot(centre);
                let meridian =
                    z.dot(axis).abs() <= PARALLEL && (centre - origin).dot(z).abs() <= TOUCH;
                // The outward normal is against `axis × out × tangent` where
                // the circle runs right-handed about `axis × out`.
                let inward = |out: Vec3| axis.cross(out).dot(z) > 0.0;
                if meridian && out.norm() <= TOUCH {
                    let x = c.frame().x();
                    let side = if axis.cross(x).norm() > 1e-6 {
                        x
                    } else {
                        c.frame().y()
                    };
                    let frame = Frame::from_z(foot(centre), axis).map_err(degenerate)?;
                    let sphere = Sphere::new(frame, c.radius()).map_err(degenerate)?;
                    let side = side - axis * side.dot(axis);
                    return Ok(self.exact(BrepSurface::Sphere(sphere), inward(side)));
                }
                if meridian && out.norm() > c.radius() {
                    let frame = Frame::new(foot(centre), axis, out).map_err(degenerate)?;
                    let torus = Torus::new(frame, out.norm(), c.radius()).map_err(degenerate)?;
                    return Ok(self.exact(BrepSurface::Torus(torus), inward(out)));
                }
            }
            _ => {}
        }
        let curve = self.stretch(origin, axis, cover)?;
        make::revolution(&curve, origin, axis, (0.0, TAU), LINEAR_RESOLUTION)
            .map(|s| Carrier::Spline(Box::new(s)))
    }

    fn turned_line(
        &self,
        l: &Line,
        origin: Point3,
        axis: Vec3,
        cover: &Cover,
    ) -> Result<Carrier, FreeformError> {
        let radial = |p: Point3| (p - origin) - axis * (p - origin).dot(axis);
        let (q, d) = (l.origin(), l.dir());
        let foot = q - radial(q);
        let (across, along) = (axis.cross(d), d.dot(axis));
        let out = radial(q);
        if across.norm() <= PARALLEL {
            let frame = Frame::new(foot, axis, out).map_err(degenerate)?;
            let cylinder = Cylinder::new(frame, out.norm()).map_err(degenerate)?;
            return Ok(self.exact(BrepSurface::Cylinder(cylinder), along < 0.0));
        }
        if along.abs() <= PARALLEL {
            // `S_u × S_v = (axis × r) × d = −axis (r · d)`, `r` the radius
            // where the line runs outward unless its origin says otherwise.
            let falling = out.dot(d) < -TOUCH;
            let z = if falling { axis } else { -axis };
            let plane = Plane::new(Frame::from_z(foot, z).map_err(degenerate)?);
            return Ok(self.exact(BrepSurface::Plane(plane), false));
        }
        let coplanar = (q - origin).dot(across).abs() <= TOUCH * across.norm();
        let farthest = cover
            .hull
            .iter()
            .map(|p| (radial(*p).norm(), *p))
            .max_by(|a, b| a.0.total_cmp(&b.0));
        let Some((_, far)) = farthest else {
            return Err(DEGENERATE);
        };
        // The line's parameter at the height of a point.
        let at = |p: Point3| (p - q).dot(axis) / along;
        if coplanar {
            // The point of the line level with the farthest point of the
            // faces: on the nappe they use, away from the apex.
            let p = l.origin() + d * at(far);
            let r = radial(p);
            let widening = (r.dot(d) > 0.0) == (along > 0.0);
            let z = if widening { axis } else { -axis };
            let angle = math::atan2(across.norm(), along.abs());
            let frame = Frame::new(p - r, z, r).map_err(degenerate)?;
            let cone = Cone::new(frame, r.norm(), angle).map_err(degenerate)?;
            return Ok(self.exact(BrepSurface::Cone(cone), along < 0.0));
        }
        // A hyperboloid of one sheet.
        let ends = cover.hull.iter().map(|p| at(*p));
        let (lo, hi) = ends.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), t| {
            (lo.min(t), hi.max(t))
        });
        if hi - lo <= LINEAR_RESOLUTION {
            return Err(DEGENERATE);
        }
        let ruling = self.directed(make::segment(q + d * lo, q + d * hi)?)?;
        make::revolution(&ruling, origin, axis, (0.0, TAU), 0.0)
            .map(|s| Carrier::Spline(Box::new(s)))
    }

    /// The part of a profile between two crossings of the axis that the
    /// faces are on; the whole profile when it stays on one side.
    fn stretch(
        &self,
        origin: Point3,
        axis: Vec3,
        cover: &Cover,
    ) -> Result<SplineCurve, FreeformError> {
        let whole = self.spline()?;
        let radial = |p: Point3| (p - origin) - axis * (p - origin).dot(axis);
        let points = whole.nurbs().points();
        let far = points
            .iter()
            .map(|p| radial(*p))
            .max_by(|a, b| a.norm().total_cmp(&b.norm()));
        let Some(out) = far.and_then(|r| r.normalized()) else {
            return Err(DEGENERATE);
        };
        let side = axis.cross(out);
        let planar = points
            .iter()
            .all(|p| (*p - origin).dot(side).abs() <= TOUCH);
        if !planar || points.iter().all(|p| radial(*p).dot(out) >= -TOUCH) {
            return Ok(whole);
        }
        let middle = Plane::new(Frame::new(origin, out, axis).map_err(degenerate)?);
        let Some(form) = Form::of(&BrepSurface::Plane(middle)) else {
            return Err(DEGENERATE);
        };
        let (lo, hi) = whole.domain();
        let path = Arc::Spline(whole.clone().into());
        let near_end = |t: f64| [lo, hi].iter().any(|e| (t - e).abs() <= 1e-9 * (hi - lo));
        let mut stops: Vec<f64> = roots::arc_form(&path, (lo, hi), &form)?
            .iter()
            .map(|r| r.t.mid())
            .filter(|t| !near_end(*t))
            .collect();
        let joined = whole.period().is_some();
        if !joined {
            stops.insert(0, lo);
            stops.push(hi);
        } else if let Some(first) = stops.first() {
            stops.push(first + (hi - lo));
        }
        for pair in stops.windows(2) {
            let Some(part) = self.part(&whole, (pair[0], pair[1]))? else {
                continue;
            };
            // Images of the vertices in the meridian plane, either side.
            let on = |p: &Point3| {
                let (r, foot) = (radial(*p).norm(), *p - radial(*p));
                [r, -r].iter().any(|r| {
                    invert::on_curve(&part, foot + out * *r, cover.reach)
                        .is_ok_and(|feet| !feet.is_empty())
                })
            };
            if cover.vertices.iter().all(on) {
                return Ok(part);
            }
        }
        Err(FreeformError::NotSupported(
            "faces on both sides of a crossing of profile and axis",
        ))
    }

    /// The stretch of a profile over a range, which may pass the origin of a
    /// closed one.
    fn part(
        &self,
        whole: &SplineCurve,
        range: (f64, f64),
    ) -> Result<Option<SplineCurve>, FreeformError> {
        // A spline's parameter is the angle at its breaks only.
        let conic = |o: Point3, x: Vec3, y: Vec3| {
            let angle = |t: f64| {
                let p = whole.eval(t) - o;
                math::atan2(p.dot(y) / y.dot(y), p.dot(x) / x.dot(x))
            };
            let (a, b) = if self.reversed {
                (angle(range.1), angle(range.0))
            } else {
                (angle(range.0), angle(range.1))
            };
            let b = if b > a { b } else { b + TAU };
            self.directed(make::conic(o, x, y, (a, b))?)
        };
        match &self.profile {
            Profile::Circle(c) => {
                let (f, r) = (c.frame(), c.radius());
                conic(f.origin(), f.x() * r, f.y() * r).map(Some)
            }
            Profile::Ellipse([o, x, y]) => conic(*o, *x, *y).map(Some),
            _ => {
                let (lo, hi) = whole.domain();
                if range.1 > hi || range.0 < lo {
                    // Through the joint of a closed spline.
                    return Ok(None);
                }
                whole
                    .nurbs()
                    .restricted_to(ParamRange::new(range.0, range.1))
                    .map_err(|_| FreeformError::Invalid("profile stretch"))
                    .and_then(SplineCurve::new)
                    .map(Some)
            }
        }
    }
}
