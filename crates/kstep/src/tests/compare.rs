//! Table-by-table comparison of two neutral forms up to tolerance.
//!
//! Carriers are compared as point sets with their natural normal (a frame
//! turned about a periodic carrier's axis, or a cone origin moved along its
//! axis, is the same carrier); loops are compared up to cyclic rotation.

use kgeom::curve::Curve;
use kgeom::vec::Vec3;
use kmodel::brep::{Brep, BrepCurve, BrepLoop, BrepSurface, EdgeSpan};
use kmodel::ssi::canon::{Relation, compare};

fn parallel(a: Vec3, b: Vec3, tol: f64) -> bool {
    a.cross(b).norm() <= tol
}

fn on_axis(o: Vec3, z: Vec3, p: Vec3, tol: f64) -> bool {
    let d = p - o;
    (d - z * d.dot(z)).norm() <= tol
}

fn same_curve(a: &BrepCurve, b: &BrepCurve, tol: f64) -> bool {
    match (a, b) {
        (BrepCurve::Line(x), BrepCurve::Line(y)) => {
            parallel(x.dir(), y.dir(), tol) && on_axis(x.origin(), x.dir(), y.origin(), tol)
        }
        (BrepCurve::Circle(x), BrepCurve::Circle(y)) => {
            x.frame().origin().dist(y.frame().origin()) <= tol
                && (x.radius() - y.radius()).abs() <= tol
                && parallel(x.frame().z(), y.frame().z(), tol)
        }
        (BrepCurve::Ellipse(x), BrepCurve::Ellipse(y)) => {
            x.frame().origin().dist(y.frame().origin()) <= tol
                && (x.major_radius() - y.major_radius()).abs() <= tol
                && (x.minor_radius() - y.minor_radius()).abs() <= tol
                && parallel(x.frame().z(), y.frame().z(), tol)
                && parallel(x.frame().x(), y.frame().x(), tol)
        }
        (BrepCurve::Intersection(x), BrepCurve::Intersection(y)) => {
            matches!(compare(x, y), Relation::Same { .. })
        }
        _ => false,
    }
}

fn same_surface(a: &BrepSurface, b: &BrepSurface, tol: f64) -> bool {
    match (a, b) {
        (BrepSurface::Plane(x), BrepSurface::Plane(y)) => {
            x.frame().z().dist(y.frame().z()) <= tol
                && x.frame().to_local(y.frame().origin()).z.abs() <= tol
        }
        (BrepSurface::Cylinder(x), BrepSurface::Cylinder(y)) => {
            (x.radius() - y.radius()).abs() <= tol
                && parallel(x.frame().z(), y.frame().z(), tol)
                && on_axis(x.frame().origin(), x.frame().z(), y.frame().origin(), tol)
        }
        (BrepSurface::Cone(x), BrepSurface::Cone(y)) => {
            x.apex().dist(y.apex()) <= tol
                && parallel(x.frame().z(), y.frame().z(), tol)
                && (x.half_angle() - y.half_angle()).abs() <= tol
        }
        (BrepSurface::Sphere(x), BrepSurface::Sphere(y)) => {
            x.frame().origin().dist(y.frame().origin()) <= tol
                && (x.radius() - y.radius()).abs() <= tol
        }
        (BrepSurface::Torus(x), BrepSurface::Torus(y)) => {
            x.frame().origin().dist(y.frame().origin()) <= tol
                && parallel(x.frame().z(), y.frame().z(), tol)
                && (x.major_radius() - y.major_radius()).abs() <= tol
                && (x.minor_radius() - y.minor_radius()).abs() <= tol
        }
        _ => false,
    }
}

fn eval(c: &BrepCurve, t: f64) -> Vec3 {
    match c {
        BrepCurve::Line(l) => l.eval(t),
        BrepCurve::Circle(k) => k.eval(t),
        BrepCurve::Ellipse(e) => e.eval(t),
        BrepCurve::Intersection(c) => c.eval(t),
        _ => Vec3::new(f64::NAN, f64::NAN, f64::NAN),
    }
}

fn same_loop(a: &BrepLoop, b: &BrepLoop) -> bool {
    let n = a.uses.len();
    n == b.uses.len() && (0..n.max(1)).any(|k| (0..n).all(|i| a.uses[i] == b.uses[(i + k) % n]))
}

/// `Ok` when `a` and `b` have equal table sizes and entries agree within
/// `tol` (metres; radians for angles).
pub fn tables_match(a: &Brep, b: &Brep, tol: f64) -> Result<(), String> {
    let sizes = |x: &Brep| {
        [
            x.surfaces.len(),
            x.curves.len(),
            x.vertices.len(),
            x.edges.len(),
            x.faces.len(),
            x.solids.len(),
        ]
    };
    if sizes(a) != sizes(b) {
        return Err(format!("table sizes {:?} vs {:?}", sizes(a), sizes(b)));
    }
    for (i, (x, y)) in a.vertices.iter().zip(&b.vertices).enumerate() {
        if x.point.dist(y.point) > tol {
            return Err(format!("vertex {i}: {:?} vs {:?}", x.point, y.point));
        }
    }
    for (i, (x, y)) in a.curves.iter().zip(&b.curves).enumerate() {
        if !same_curve(x, y, tol) {
            return Err(format!("curve {i}: {x:?} vs {y:?}"));
        }
    }
    for (i, (x, y)) in a.surfaces.iter().zip(&b.surfaces).enumerate() {
        if !same_surface(x, y, tol) {
            return Err(format!("surface {i}: {x:?} vs {y:?}"));
        }
    }
    for (i, (x, y)) in a.edges.iter().zip(&b.edges).enumerate() {
        let ok = x.curve == y.curve
            && match (x.span, y.span) {
                (EdgeSpan::Ring, EdgeSpan::Ring) => true,
                (
                    EdgeSpan::Bounded {
                        range: r,
                        vertices: v,
                    },
                    EdgeSpan::Bounded {
                        range: s,
                        vertices: w,
                    },
                ) => {
                    let (c, d) = (&a.curves[x.curve.0], &b.curves[y.curve.0]);
                    let mid = |c: &BrepCurve, r: (f64, f64)| eval(c, 0.5 * (r.0 + r.1));
                    v == w && mid(c, r).dist(mid(d, s)) <= tol
                }
                _ => false,
            };
        if !ok {
            return Err(format!("edge {i}: {x:?} vs {y:?}"));
        }
    }
    for (i, (x, y)) in a.faces.iter().zip(&b.faces).enumerate() {
        let loops = x.loops.len() == y.loops.len()
            && x.loops
                .iter()
                .all(|l| y.loops.iter().any(|m| same_loop(l, m)));
        if x.surface != y.surface || x.sense != y.sense || !loops {
            return Err(format!("face {i}: {x:?} vs {y:?}"));
        }
    }
    if a.solids != b.solids {
        return Err("solids differ".into());
    }
    Ok(())
}
