//! Meetings against closed-form answers.

use core::f64::consts::{PI, TAU};

use kgeom::curve::{Circle, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::{Point3, Vec3};

use super::arc::Arc;
use super::form::Form;
use super::roots::{arc_form, arc_surface};
use super::section::{fit, section};
use super::tests::{Seeded, random_curve, random_patch};
use super::*;
use crate::brep::{BrepCurve, BrepSurface, SplineTable};

const O: Point3 = Point3::new(0.5, 1.0, -2.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);
const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);

fn hypot(x: f64, y: f64) -> f64 {
    (x * x + y * y).sqrt()
}

fn ball(r: f64) -> SplineSurface {
    let half = make::conic(O, Z * -r, X * r, (0.0, PI)).unwrap();
    make::revolution(&half, O, Z, (0.0, TAU), 1e-12).unwrap()
}

fn arc(c: BrepCurve) -> Arc {
    Arc::of(&c, &SplineTable::default()).unwrap()
}

fn frame(o: Point3, z: Vec3) -> Frame {
    Frame::from_z(o, z).unwrap()
}

#[test]
fn lines_and_circles_meet_a_spline_sphere_where_they_should() {
    let s = ball(2.0);
    let mut r = Seeded::new(5);
    let mut met = 0;
    for _ in 0..12 {
        let o = O + Vec3::new(
            r.within(-2.0, 2.0),
            r.within(-2.0, 2.0),
            r.within(-2.0, 2.0),
        );
        let d = Vec3::new(r.within(-1.0, 1.0), r.within(-1.0, 1.0), 0.7)
            .normalized()
            .unwrap();
        let line = arc(BrepCurve::Line(Line::new(o, d).unwrap()));
        let w = o - O;
        let half = w.dot(d) * w.dot(d) - w.dot(w) + 4.0;
        let found = arc_surface(&line, (-10.0, 10.0), &s).unwrap();
        let form = Form::of(&BrepSurface::Sphere(Sphere::new(frame(O, X), 2.0).unwrap())).unwrap();
        let plain = arc_form(&line, (-10.0, 10.0), &form).unwrap();
        if half < 0.0 {
            assert!(found.is_empty() && plain.is_empty());
            continue;
        }
        met += 1;
        assert_eq!((found.len(), plain.len()), (2, 2));
        for (k, sign) in [-1.0, 1.0].into_iter().enumerate() {
            let t = -w.dot(d) + sign * half.sqrt();
            for root in [found[k], plain[k]] {
                assert!(root.t.lo() - 1e-13 <= t && t <= root.t.hi() + 1e-13);
                assert!(root.t.width() < 1e-10, "{root:?} {half}");
                // Leaving the ball is along the outward natural normal.
                assert_eq!(root.rising, k == 1);
            }
        }
    }
    assert!(met >= 6);
    // A tangent line is refused by both.
    let touch = arc(BrepCurve::Line(Line::new(O + X * 2.0 - Z, Z).unwrap()));
    assert!(arc_surface(&touch, (0.0, 2.1), &s).is_err());
}

#[test]
fn spline_curves_meet_every_analytic_class_as_often_as_sampling_says() {
    let f = frame(
        Point3::new(0.1, -0.2, 0.3),
        Vec3::new(0.2, 0.3, 0.9).normalized().unwrap(),
    );
    let surfaces = [
        BrepSurface::Plane(Plane::new(f)),
        BrepSurface::Cylinder(Cylinder::new(f, 0.9).unwrap()),
        BrepSurface::Cone(Cone::new(f, 0.7, 0.4).unwrap()),
        BrepSurface::Sphere(Sphere::new(f, 1.1).unwrap()),
        BrepSurface::Torus(Torus::new(f, 1.0, 0.3).unwrap()),
    ];
    let mut total = 0;
    for seed in 0..10 {
        let c = random_curve(seed, seed % 2 == 0);
        let a = Arc::Spline(std::sync::Arc::new(c.clone()));
        for surface in &surfaces {
            let form = Form::of(surface).unwrap();
            let roots = arc_form(&a, c.domain(), &form).unwrap();
            // Signed distance from the kernel's own closed forms.
            let value = |t: f64| {
                let p = f.to_local(c.eval(t));
                let rho = hypot(p.x, p.y);
                let (sin, cos) = kcore::math::sincos(0.4);
                match surface {
                    BrepSurface::Plane(_) => p.z,
                    BrepSurface::Cylinder(_) => rho - 0.9,
                    BrepSurface::Cone(_) => (rho - 0.7) * cos - p.z * sin,
                    BrepSurface::Sphere(_) => p.norm() - 1.1,
                    BrepSurface::Torus(_) => hypot(rho - 1.0, p.z) - 0.3,
                    BrepSurface::Spline(_) => unreachable!(),
                }
            };
            let count = (0..6_000)
                .filter(|&i| {
                    let t = |i: i32| 3.0 * f64::from(i) / 6_000.0;
                    (value(t(i)) > 0.0) != (value(t(i + 1)) > 0.0)
                })
                .count();
            assert_eq!(roots.len(), count, "{seed} {surface:?}");
            for root in &roots {
                assert!(value(root.t.mid()).abs() < 1e-12 && root.t.width() < 1e-11);
            }
            total += count;
        }
    }
    assert!(total > 20, "{total}");
}

#[test]
fn a_plane_cuts_a_spline_sphere_in_the_exact_circle() {
    let s = ball(2.0);
    let n = Vec3::new(0.3, -0.5, 0.8).normalized().unwrap();
    let plane = Form::of(&BrepSurface::Plane(Plane::new(frame(O + n * 0.7, n)))).unwrap();
    let found = section(&s, &plane).unwrap();
    assert_eq!(found.len(), 1);
    assert!(found[0].closed);
    let fitted = fit(&s, &plane, &found[0], 1e-9).unwrap();
    assert!(fitted.curve.period().is_some());
    assert!(fitted.trace.deviation <= 1e-9 && fitted.form_deviation <= 1e-9);
    let r = (4.0_f64 - 0.49).sqrt();
    let length = fitted.curve.domain().1;
    assert!((length - TAU * r).abs() < 1e-7, "{length}");
    for i in 0..=100 {
        let p = fitted.curve.eval(length * f64::from(i) / 100.0) - (O + n * 0.7);
        assert!(p.dot(n).abs() < 1e-9 && (p.norm() - r).abs() < 2e-9);
    }
    println!("INFO pieces {}", fitted.curve.pieces().len());
    // Clear of the ball, and tangent to it.
    let off = |h: f64| Form::of(&BrepSurface::Plane(Plane::new(frame(O + n * h, n)))).unwrap();
    assert!(section(&s, &off(2.01)).unwrap().is_empty());
    assert!(section(&s, &off(2.0)).is_err());
}

#[test]
fn a_cylinder_through_a_spline_cylinder_gives_two_loops() {
    // Radii 1 and 0.6 with perpendicular axes: y² + z² = 0.36 on x² + y² = 1.
    let zero = Point3::new(0.0, 0.0, 0.0);
    let ring = make::conic(zero - Z * 2.0, X, Vec3::new(0.0, 1.0, 0.0), (0.0, TAU)).unwrap();
    let s = make::extrusion(&ring, Z * 4.0).unwrap();
    let form = Form::of(&BrepSurface::Cylinder(
        Cylinder::new(frame(zero, X), 0.6).unwrap(),
    ))
    .unwrap();
    let found = section(&s, &form).unwrap();
    assert_eq!(found.len(), 2);
    let mut sides = Vec::new();
    for component in &found {
        assert!(component.closed);
        let fitted = fit(&s, &form, component, 1e-9).unwrap();
        sides.push(fitted.curve.eval(0.0).x > 0.0);
        for i in 0..200 {
            let p = fitted
                .curve
                .eval(fitted.curve.domain().1 * f64::from(i) / 200.0);
            assert!((hypot(p.x, p.y) - 1.0).abs() < 1.1e-9);
            assert!((hypot(p.y, p.z) - 0.6).abs() < 1.1e-9);
        }
    }
    assert_ne!(sides[0], sides[1]);
}

#[test]
fn random_patches_are_cut_completely() {
    let mut open = 0;
    for seed in 0..3 {
        let s = random_patch(seed, seed % 2 == 0);
        let f = frame(
            s.eval([0.43, 0.31]),
            Vec3::new(0.7, 0.2, 0.4).normalized().unwrap(),
        );
        let form = Form::of(&BrepSurface::Plane(Plane::new(f))).unwrap();
        let found = section(&s, &form).unwrap();
        // Border crossings by sampling the four sides.
        let [u, v] = s.domain();
        let height = |uv: [f64; 2]| (s.eval(uv) - f.origin()).dot(f.z());
        let mut crossings = 0;
        for side in 0..4 {
            let at = |i: i32| {
                let x = f64::from(i) / 5000.0;
                match side {
                    0 => [u.0 + (u.1 - u.0) * x, v.0],
                    1 => [u.0 + (u.1 - u.0) * x, v.1],
                    2 => [u.0, v.0 + (v.1 - v.0) * x],
                    _ => [u.1, v.0 + (v.1 - v.0) * x],
                }
            };
            crossings += (0..5000)
                .filter(|&i| (height(at(i)) > 0.0) != (height(at(i + 1)) > 0.0))
                .count();
        }
        let ends = 2 * found.iter().filter(|c| !c.closed).count();
        assert_eq!(ends, crossings);
        open += ends / 2;
        for component in &found {
            let fitted = fit(&s, &form, component, 1e-9).unwrap();
            assert!(fitted.trace.deviation <= 1e-9 && fitted.form_deviation <= 1e-9);
        }
    }
    assert!(open > 0);
}

#[test]
fn circles_off_an_analytic_surface_have_the_bound_of_their_offset() {
    let f = frame(O, Z);
    let form = Form::of(&BrepSurface::Cylinder(Cylinder::new(f, 1.0).unwrap())).unwrap();
    let c = arc(BrepCurve::Circle(Circle::new(f, 1.0 + 1e-7).unwrap()));
    let d = form.deviation(&c, (0.0, TAU), 1e-12).unwrap();
    assert!((1e-7 - 1e-15..1.2e-7).contains(&d), "{d}");
}
