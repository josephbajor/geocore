//! Chart surfaces, analytic inverse charts, and exact pcurves of carriers.
//!
//! Exact pcurves exist for the iso-parametric carriers of every class
//! (lines and circles on planes, rulings and coaxial circles on cylinders
//! and cones, parallels on spheres, parallels and meridian circles on tori)
//! and, on spheres, for every other circle through the certifier-minted
//! inverse sphere chart [`SphericalCirclePcurve`]. An iso-parametric pcurve
//! is admitted only when a closed-form bound on its deviation from the
//! carrier is within a quarter of the tolerance. Other pairs (ellipses
//! anywhere, non-iso circles on tori) have no exact pcurve; their fins are
//! lowered without one and the store inverts the surface instead.

use kcore::math::{atan2, sincos};
use kgeom::curve::{Circle, Line};
use kgeom::curve2d::{Circle2d, Line2d};
use kgeom::frame::Frame;
use kgeom::param::ParamRange;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::{Point2, Point3, Vec2, Vec3};
use kgraph::PairedTrace;
use ktopo::geom::{Curve2dGeom, SurfaceGeom};

use crate::brep::BrepCurve;
use crate::check::FULL_TURN;

/// The store surface a face is charted on.
#[derive(Debug, Clone, Copy)]
pub(super) enum Chart {
    /// A plane in its own frame.
    Plane(Plane),
    /// A cylinder.
    Cylinder(Cylinder),
    /// A cone whose face lies on the `v > apex` nappe.
    Cone(Cone),
    /// A sphere in the frame chosen for the face.
    Sphere(Sphere),
    /// A torus.
    Torus(Torus),
}

/// An exact pcurve with its edge-to-pcurve affine map and the whole turns
/// it advances over one full period of a closed carrier.
#[derive(Debug, Clone)]
pub(super) struct Exact {
    /// Parameter-space curve.
    pub(super) curve: Curve2dGeom,
    /// `q = map.0 * t + map.1`.
    pub(super) map: (f64, f64),
    /// Turns advanced per increasing full period of the carrier.
    pub(super) turn: [i32; 2],
}

fn frame_of(chart: &Chart) -> &Frame {
    match chart {
        Chart::Plane(s) => s.frame(),
        Chart::Cylinder(s) => s.frame(),
        Chart::Cone(s) => s.frame(),
        Chart::Sphere(s) => s.frame(),
        Chart::Torus(s) => s.frame(),
    }
}

impl Chart {
    /// Store descriptor.
    pub(super) fn geometry(&self) -> SurfaceGeom {
        match *self {
            Chart::Plane(s) => SurfaceGeom::Plane(s),
            Chart::Cylinder(s) => SurfaceGeom::Cylinder(s),
            Chart::Cone(s) => SurfaceGeom::Cone(s),
            Chart::Sphere(s) => SurfaceGeom::Sphere(s),
            Chart::Torus(s) => SurfaceGeom::Torus(s),
        }
    }

    /// Parameter periods `[u, v]`.
    pub(super) fn periods(&self) -> [Option<f64>; 2] {
        match self {
            Chart::Plane(_) => [None, None],
            Chart::Cylinder(_) | Chart::Cone(_) | Chart::Sphere(_) => [Some(FULL_TURN), None],
            Chart::Torus(_) => [Some(FULL_TURN), Some(FULL_TURN)],
        }
    }

    /// Natural `v` limits of a non-periodic bounded direction (sphere poles).
    pub(super) fn v_limits(&self) -> Option<(f64, f64)> {
        match self {
            Chart::Sphere(_) => Some((-core::f64::consts::FRAC_PI_2, core::f64::consts::FRAC_PI_2)),
            _ => None,
        }
    }

    /// Analytic inverse chart of a point on (or within tolerance of) the
    /// surface; `u` is the principal angle.
    pub(super) fn invert(&self, point: Point3) -> Point2 {
        let local = frame_of(self).to_local(point);
        let angle = atan2(local.y, local.x);
        let rho = (local.x * local.x + local.y * local.y).sqrt();
        match self {
            Chart::Plane(_) => Point2::new(local.x, local.y),
            Chart::Cylinder(_) => Point2::new(angle, local.z),
            Chart::Cone(cone) => {
                let (sin, cos) = sincos(cone.half_angle());
                Point2::new(angle, (rho - cone.radius()) * sin + local.z * cos)
            }
            Chart::Sphere(_) => Point2::new(angle, atan2(local.z, rho)),
            Chart::Torus(torus) => Point2::new(angle, atan2(local.z, rho - torus.major_radius())),
        }
    }
}

fn line2d(origin: Point2, dir: Vec2) -> Option<Curve2dGeom> {
    Line2d::new(origin, dir).ok().map(Curve2dGeom::Line)
}

/// Phase of a circle's `x` axis about `frame.z`, and the sign of its normal
/// along `frame.z`.
fn phase(frame: &Frame, circle: &Circle) -> (f64, f64) {
    let x = circle.frame().x();
    let sign = if circle.frame().z().dot(frame.z()) >= 0.0 {
        1.0
    } else {
        -1.0
    };
    (atan2(x.dot(frame.y()), x.dot(frame.x())), sign)
}

/// Bound on how far a circle is from being coaxial with `frame.z`: the
/// distance of its center from the axis plus `√2 ·` its radius times the
/// sine of its tilt (a tilt `θ` moves circle points by at most
/// `2 r sin(θ/2) ≤ √2 r sin θ` for `θ ≤ π/2`, and symmetrically near `π`).
fn coaxial_defect(frame: &Frame, circle: &Circle) -> (f64, f64) {
    let offset = circle.frame().origin() - frame.origin();
    let height = offset.dot(frame.z());
    let off_axis = (offset - frame.z() * height).norm();
    let tilt = circle.frame().z().cross(frame.z()).norm();
    (
        off_axis + core::f64::consts::SQRT_2 * circle.radius() * tilt,
        height,
    )
}

/// A horizontal (constant-`v`) pcurve `u = sign t + phase` at `v`.
fn parallel(frame: &Frame, circle: &Circle, v: f64) -> Option<Exact> {
    let (phase, sign) = phase(frame, circle);
    Some(Exact {
        curve: line2d(Point2::new(phase, v), Vec2::new(sign, 0.0))?,
        map: (1.0, 0.0),
        turn: [sign as i32, 0],
    })
}

/// The pcurve of a circle about a cylinder's axis: a parallel of the chart.
pub(super) fn cylinder_circle(
    cylinder: &Cylinder,
    circle: &Circle,
    tolerance: f64,
) -> Option<Exact> {
    let (defect, height) = coaxial_defect(cylinder.frame(), circle);
    (defect + (circle.radius() - cylinder.radius()).abs() <= 0.25 * tolerance).then_some(())?;
    parallel(cylinder.frame(), circle, height)
}

/// The exact pcurve of `curve` on `chart`, when one exists within
/// `tolerance / 4`. `range` is the edge span (`None` for a ring).
pub(super) fn exact(
    chart: &Chart,
    curve: &BrepCurve,
    range: Option<(f64, f64)>,
    tolerance: f64,
) -> Option<Exact> {
    let budget = 0.25 * tolerance;
    match (chart, curve) {
        (Chart::Plane(plane), BrepCurve::Line(line)) => plane_line(plane, line),
        (Chart::Plane(plane), BrepCurve::Circle(circle)) => plane_circle(plane, circle),
        (Chart::Cylinder(cylinder), BrepCurve::Line(line)) => {
            let frame = cylinder.frame();
            let local = frame.to_local(line.origin());
            let rho = (local.x * local.x + local.y * local.y).sqrt();
            let drift = line.dir().cross(frame.z()).norm() * line_extent(line, range);
            ((rho - cylinder.radius()).abs() + drift <= budget).then_some(())?;
            vertical(atan2(local.y, local.x), local.z, line.dir().dot(frame.z()))
        }
        (Chart::Cone(cone), BrepCurve::Line(line)) => {
            let (sin, cos) = sincos(cone.half_angle());
            let frame = cone.frame();
            let local = frame.to_local(line.origin());
            let rho = (local.x * local.x + local.y * local.y).sqrt();
            let u = atan2(local.y, local.x);
            let generator = radial(frame, u) * sin + frame.z() * cos;
            let off = (rho - (cone.radius() + local.z * sin / cos)).abs() * cos;
            let drift = line.dir().cross(generator).norm() * line_extent(line, range);
            (off + drift <= budget).then_some(())?;
            let v = (rho - cone.radius()) * sin + local.z * cos;
            vertical(u, v, line.dir().dot(generator))
        }
        (Chart::Cone(cone), BrepCurve::Circle(circle)) => {
            let (sin, cos) = sincos(cone.half_angle());
            let (defect, height) = coaxial_defect(cone.frame(), circle);
            let expected = cone.radius() + height * sin / cos;
            ((defect + (circle.radius() - expected).abs()) * 1.0 <= budget).then_some(())?;
            parallel(cone.frame(), circle, height / cos)
        }
        (Chart::Sphere(sphere), BrepCurve::Circle(circle)) => {
            let (defect, height) = coaxial_defect(sphere.frame(), circle);
            let lift = (circle.radius() * circle.radius() + height * height).sqrt();
            if defect + (lift - sphere.radius()).abs() <= budget {
                parallel(sphere.frame(), circle, atan2(height, circle.radius()))
            } else {
                None
            }
        }
        (Chart::Torus(torus), BrepCurve::Circle(circle)) => torus_circle(torus, circle, budget),
        _ => None,
    }
}

fn radial(frame: &Frame, u: f64) -> Vec3 {
    let (sin, cos) = sincos(u);
    frame.x() * cos + frame.y() * sin
}

fn line_extent(line: &Line, range: Option<(f64, f64)>) -> f64 {
    range.map_or(f64::INFINITY, |(lo, hi)| {
        line.dir().norm() * lo.abs().max(hi.abs())
    })
}

/// A vertical (constant-`u`) pcurve `v = v0 + rate t` of a ruling.
fn vertical(u: f64, v0: f64, rate: f64) -> Option<Exact> {
    (rate.abs() > 0.5).then_some(())?;
    Some(Exact {
        curve: line2d(Point2::new(u, v0), Vec2::new(0.0, 1.0))?,
        map: (rate, 0.0),
        turn: [0, 0],
    })
}

fn plane_line(plane: &Plane, line: &Line) -> Option<Exact> {
    let frame = plane.frame();
    let origin = frame.to_local(line.origin());
    let direction = Vec2::new(line.dir().dot(frame.x()), line.dir().dot(frame.y()));
    let speed = direction.norm();
    let unit = Vec2::new(direction.x / speed, direction.y / speed);
    Some(Exact {
        curve: line2d(Point2::new(origin.x, origin.y), unit)?,
        map: (speed, 0.0),
        turn: [0, 0],
    })
}

fn plane_circle(plane: &Plane, circle: &Circle) -> Option<Exact> {
    let frame = plane.frame();
    let center = frame.to_local(circle.frame().origin());
    let x = circle.frame().x();
    let y = circle.frame().y();
    let local_x = Vec2::new(x.dot(frame.x()), x.dot(frame.y()));
    let local_y = Vec2::new(y.dot(frame.x()), y.dot(frame.y()));
    let scale = if local_x.perp().dot(local_y) > 0.0 {
        1.0
    } else {
        -1.0
    };
    let pcurve = Circle2d::new(Point2::new(center.x, center.y), circle.radius(), local_x).ok()?;
    Some(Exact {
        curve: Curve2dGeom::Circle(pcurve),
        map: (scale, 0.0),
        turn: [0, 0],
    })
}

/// Parallels (coaxial circles in planes normal to the axis) and meridian
/// circles (tube cross-sections in planes through the axis) of a torus.
fn torus_circle(torus: &Torus, circle: &Circle, budget: f64) -> Option<Exact> {
    let frame = torus.frame();
    let (major, minor) = (torus.major_radius(), torus.minor_radius());
    let (defect, height) = coaxial_defect(frame, circle);
    let tube = Vec2::new(circle.radius() - major, height);
    if defect + (tube.norm() - minor).abs() <= budget {
        return parallel(frame, circle, atan2(height, circle.radius() - major));
    }
    // Meridian: the circle's normal is tangential at its center's angle.
    let center = frame.to_local(circle.frame().origin());
    let u = atan2(center.y, center.x);
    let radial_dir = radial(frame, u);
    let tangential = frame.z().cross(radial_dir);
    let center_offset = Vec3::new(center.x, center.y, center.z)
        - Vec3::new(radial_dir.dot(frame.x()), radial_dir.dot(frame.y()), 0.0) * major;
    let normal = circle.frame().z();
    let tilt = normal.cross(tangential).norm();
    let defect = center_offset.norm()
        + core::f64::consts::SQRT_2 * circle.radius() * tilt
        + (circle.radius() - minor).abs();
    if defect > budget {
        return None;
    }
    let x = circle.frame().x();
    let phase = atan2(x.dot(frame.z()), x.dot(radial_dir));
    let rate = if normal.dot(tangential) > 0.0 {
        -1.0
    } else {
        1.0
    };
    Some(Exact {
        curve: line2d(Point2::new(u, phase), Vec2::new(0.0, 1.0))?,
        map: (rate, 0.0),
        turn: [0, rate as i32],
    })
}

/// Mint the exact inverse sphere chart of a circle over `range` on the
/// branch whose endpoint longitudes are `longitudes`, with `window` a
/// conservative `[longitude, latitude]` enclosure (verified by the
/// certifier, which also certifies the radial residual and pole clearance).
pub(super) fn spherical(
    sphere: &Sphere,
    circle: &Circle,
    range: (f64, f64),
    window: [ParamRange; 2],
    longitudes: [f64; 2],
    tolerance: f64,
) -> Option<Exact> {
    let plane = Plane::new(*circle.frame());
    let plane_pcurve =
        Circle2d::new(Point2::new(0.0, 0.0), circle.radius(), Vec2::new(1.0, 0.0)).ok()?;
    let (pcurve, _) = kgraph::certify_paired_plane_sphere_oblique_circle_residuals(
        *circle,
        ParamRange::new(range.0, range.1),
        plane,
        plane_pcurve,
        *sphere,
        window,
        longitudes,
        PairedTrace::First,
        tolerance,
    )
    .ok()?;
    let start = kgeom::curve2d::Curve2d::eval(&pcurve, range.0);
    let end = kgeom::curve2d::Curve2d::eval(&pcurve, range.1);
    let turn = ((end.x - start.x) / FULL_TURN).round() as i32;
    Some(Exact {
        curve: Curve2dGeom::SphericalCircle(pcurve),
        map: (1.0, 0.0),
        turn: [turn, 0],
    })
}

/// Unwrapped longitude/latitude samples of a curve on a sphere chart.
pub(super) fn sphere_samples(
    sphere: &Sphere,
    curve: impl Fn(f64) -> Point3,
    range: (f64, f64),
    count: usize,
) -> Vec<Point2> {
    let chart = Chart::Sphere(*sphere);
    let mut out: Vec<Point2> = Vec::with_capacity(count + 1);
    for step in 0..=count {
        let t = range.0 + (range.1 - range.0) * step as f64 / count as f64;
        let mut uv = chart.invert(curve(t));
        if let Some(previous) = out.last() {
            uv.x += FULL_TURN * ((previous.x - uv.x) / FULL_TURN).round();
        }
        out.push(uv);
    }
    out
}
