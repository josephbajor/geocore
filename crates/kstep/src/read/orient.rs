//! Geometric orientation check of imported faces.
//!
//! Topological consistency (each edge used once in each direction) cannot
//! detect a solid whose orientation flags are consistently wrong. With the
//! loops oriented interior-left as seen from the outward side, every face on
//! an open carrier has positive area computed from its boundary by Green's
//! theorem:
//!
//! * plane: `A = n · ½∮ p × dp`, `n` the outward normal;
//! * cylinder and cone: `A = σ · (−∮ G(v) du)` in the carrier's `(u, v)`
//!   parameters, where `G' = |∂u × ∂v|` depends on `v` only (`G = r v` on a
//!   cylinder, `r v + v² sin α / 2` on a cone), `σ = ±1` the face sense. The
//!   integral is evaluated by composite Simpson quadrature along each use.
//!
//! On a sphere or torus both sides of a boundary are bounded, so a face's
//! area does not decide its orientation; a face covering a whole sphere or
//! torus is checked against its shell instead ([`closed_face_sign`]).
//!
//! A face with non-positive area is refused. Solids with spline carriers are
//! left to [`kmodel::check::check_orientation`], which measures every class.

use crate::curves::{section_area_vector, spline_area_vector};
use kcore::math;
use kgeom::curve::Curve;
use kgeom::vec::{Point3, Vec3};
use kmodel::brep::{Brep, BrepCurve, BrepFace, BrepSurface, EdgeSpan};
use ktopo::entity::Sense;

const TAU: f64 = core::f64::consts::TAU;
const PI: f64 = core::f64::consts::PI;

fn window(c: &BrepCurve, span: EdgeSpan, sense: Sense) -> (f64, f64) {
    let (t0, t1) = match span {
        EdgeSpan::Bounded { range, .. } => range,
        EdgeSpan::Ring => (0.0, c.period().unwrap_or(TAU)),
    };
    match sense {
        Sense::Forward => (t0, t1),
        Sense::Reversed => (t1, t0),
    }
}

fn eval(b: &Brep, c: &BrepCurve, t: f64) -> Option<Point3> {
    Some(match c {
        BrepCurve::Spline(handle) => b.splines.curve(*handle)?.eval(t),
        c => c.eval(t),
    })
}

/// `½ ∫ p × dp` along a planar arc of a circle or ellipse with semi-axes
/// `a` (frame x) and `b` (frame y) from `ta` to `tb`.
fn conic_area_vector(f: &kgeom::frame::Frame, a: f64, b: f64, ta: f64, tb: f64) -> Vec3 {
    let (sa, ca) = math::sincos(ta);
    let (sb, cb) = math::sincos(tb);
    let chord = f.x() * (a * (cb - ca)) + f.y() * (b * (sb - sa));
    (f.origin().cross(chord) + f.z() * (a * b * (tb - ta))) * 0.5
}

/// Area of a face from its boundary; `None` where the boundary does not
/// decide orientation (sphere, torus) or for unsupported classes.
pub(crate) fn face_area(b: &Brep, f: &BrepFace) -> Option<f64> {
    let sigma = match f.sense {
        Sense::Forward => 1.0,
        Sense::Reversed => -1.0,
    };
    match b.surfaces.get(f.surface.0)? {
        BrepSurface::Plane(plane) => {
            let mut v = Vec3::new(0.0, 0.0, 0.0);
            for u in f.loops.iter().flat_map(|l| &l.uses) {
                let e = b.edges.get(u.edge.0)?;
                let c = b.curves.get(e.curve.0)?;
                let (ta, tb) = window(c, e.span, u.sense);
                v += match c {
                    BrepCurve::Line(l) => l.eval(ta).cross(l.eval(tb)) * 0.5,
                    BrepCurve::Circle(c) => {
                        conic_area_vector(c.frame(), c.radius(), c.radius(), ta, tb)
                    }
                    BrepCurve::Ellipse(c) => {
                        conic_area_vector(c.frame(), c.major_radius(), c.minor_radius(), ta, tb)
                    }
                    BrepCurve::Intersection(c) => section_area_vector(c, ta, tb),
                    BrepCurve::Spline(handle) => {
                        spline_area_vector(b.splines.curve(*handle)?, ta, tb)
                    }
                    _ => return None,
                };
            }
            Some(v.dot(plane.frame().z()) * sigma)
        }
        BrepSurface::Cylinder(cyl) => {
            let r = cyl.radius();
            revolution_area(b, f, cyl.frame(), &|v| r * v, &|p| {
                cyl.frame().to_local(p).z
            })
            .map(|a| a * sigma)
        }
        BrepSurface::Cone(cone) => {
            let cone = near_nappe(b, f, cone)?;
            let (s, c) = math::sincos(cone.half_angle());
            let r = cone.radius();
            // kgeom's cone `v` is arc length along the rulings.
            revolution_area(b, f, cone.frame(), &|v| r * v + 0.5 * s * v * v, &|p| {
                cone.frame().to_local(p).z / c
            })
            .map(|a| a * sigma)
        }
        _ => None,
    }
}

/// The cone framed so that face `f` lies on the nappe its chart covers.
///
/// A cone carrier is the whole double cone and a face may lie on either
/// nappe. On the far one the frame is mirrored through the apex (origin
/// reflected, axis reversed): the natural normal points away from the axis
/// on both nappes, so the face sense is unchanged.
fn near_nappe(b: &Brep, f: &BrepFace, cone: &kgeom::surface::Cone) -> Option<kgeom::surface::Cone> {
    let u = f.loops.iter().flat_map(|l| &l.uses).next()?;
    let e = b.edges.get(u.edge.0)?;
    let c = b.curves.get(e.curve.0)?;
    let p = eval(b, c, window(c, e.span, u.sense).0)?;
    let (apex, frame) = (cone.apex(), cone.frame());
    if (p - apex).dot(frame.z()) >= 0.0 {
        return Some(*cone);
    }
    let mirrored = apex + (apex - frame.origin());
    kgeom::frame::Frame::new(mirrored, -frame.z(), frame.x())
        .ok()
        .and_then(|flipped| {
            kgeom::surface::Cone::new(flipped, cone.radius(), cone.half_angle()).ok()
        })
}

/// `−∮ G(v) du` over every loop, `u` the angle about `frame.z` and `v` the
/// carrier's axial parameter of a point.
fn revolution_area(
    b: &Brep,
    f: &BrepFace,
    frame: &kgeom::frame::Frame,
    big_g: &dyn Fn(f64) -> f64,
    axial: &dyn Fn(Point3) -> f64,
) -> Option<f64> {
    const STEPS: u32 = 64;
    let mut sum = 0.0;
    for u in f.loops.iter().flat_map(|l| &l.uses) {
        let e = b.edges.get(u.edge.0)?;
        let c = b.curves.get(e.curve.0)?;
        if matches!(c, BrepCurve::Line(_)) {
            continue; // Rulings keep `u` constant.
        }
        let (ta, tb) = window(c, e.span, u.sense);
        let angle = |p: Point3| {
            let l = frame.to_local(p);
            math::atan2(l.y, l.x)
        };
        // Simpson on `G(v(t)) u'(t)`, `u'` from unwrapped angle differences
        // of neighbouring samples (central differences of the exact angle).
        let h = (tb - ta) / f64::from(2 * STEPS);
        let mut prev = angle(eval(b, c, ta)?);
        let mut acc = 0.0;
        let mut samples = Vec::with_capacity(2 * STEPS as usize + 1);
        samples.push((axial(eval(b, c, ta)?), 0.0));
        let mut unwrapped = 0.0;
        for k in 1..=2 * STEPS {
            let p = eval(b, c, ta + h * f64::from(k))?;
            let a = angle(p);
            let mut d = a - prev;
            if d > PI {
                d -= TAU;
            } else if d < -PI {
                d += TAU;
            }
            unwrapped += d;
            prev = a;
            samples.push((axial(p), unwrapped));
        }
        // ∫ G(v) du as Σ over Simpson panels of G at nodes times du weights:
        // approximate du/dt by finite differences on the panel.
        for k in 0..STEPS as usize {
            let (v0, u0) = samples[2 * k];
            let (v1, _) = samples[2 * k + 1];
            let (v2, u2) = samples[2 * k + 2];
            let (_, u1) = samples[2 * k + 1];
            // Quadratic interpolation of u on the panel: weights for ∫ G du.
            let du0 = (-3.0 * u0 + 4.0 * u1 - u2) / 2.0;
            let du1 = (u2 - u0) / 2.0;
            let du2 = (u0 - 4.0 * u1 + 3.0 * u2) / 2.0;
            acc += (big_g(v0) * du0 + 4.0 * big_g(v1) * du1 + big_g(v2) * du2) / 3.0;
        }
        sum -= acc;
    }
    Some(sum)
}

/// For a face with no loop (a whole sphere or torus), its signed area: the
/// carrier's area with the sign of the face sense; `None` otherwise.
pub(crate) fn closed_face_sign(b: &Brep, f: &BrepFace) -> Option<f64> {
    if !f.loops.is_empty() {
        return None;
    }
    let area = match b.surfaces.get(f.surface.0)? {
        BrepSurface::Sphere(s) => 2.0 * TAU * s.radius() * s.radius(),
        BrepSurface::Torus(t) => TAU * TAU * t.major_radius() * t.minor_radius(),
        _ => return None,
    };
    Some(match f.sense {
        Sense::Forward => area,
        Sense::Reversed => -area,
    })
}
