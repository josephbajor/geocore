//! Face integrals against closed forms.

use core::f64::consts::{PI, TAU};

use kgeom::curve::{Circle, Line};
use kgeom::frame::Frame;
use kgeom::vec::{Point3, Vec3};

use super::arc::Arc;
use super::quad2::{Step, Terms, region, trace_loops};
use super::*;
use crate::brep::{BrepCurve, SplineTable};

const O: Point3 = Point3::new(0.5, 1.0, -2.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);
const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);

fn ball(r: f64) -> SplineSurface {
    let half = make::conic(O, Z * -r, X * r, (0.0, PI)).unwrap();
    make::revolution(&half, O, Z, (0.0, TAU), 1e-12).unwrap()
}

fn step(c: BrepCurve, range: (f64, f64), forward: bool) -> Step {
    Step {
        arc: Arc::of(&c, &SplineTable::default()).unwrap(),
        range,
        forward,
    }
}

fn ring(o: Point3, z: Vec3, r: f64, forward: bool) -> Vec<Step> {
    let c = Circle::new(Frame::from_z(o, z).unwrap(), r).unwrap();
    vec![step(BrepCurve::Circle(c), (0.0, TAU), forward)]
}

fn integrate(s: &SplineSurface, loops: &[Vec<Step>]) -> Terms {
    let traced = trace_loops(s, loops, 1e-8, 1e-11, false).unwrap();
    region(s, &traced, false).unwrap()
}

/// `exact` must lie in the enclosure widened by the `1e-12` relative error
/// that the estimated quadrature is allowed.
#[track_caller]
fn close(value: crate::ssi::num::Iv, exact: f64, width: f64) {
    let value = value.inflate(1e-12 * exact.abs().max(10.0));
    assert!(
        value.lo() <= exact && exact <= value.hi(),
        "{value:?} {exact} off {:e}",
        value.mid() - exact
    );
    assert!(value.width() < width, "{:e}", value.width());
}

/// Volume and first moments of a ball by the divergence theorem.
#[test]
fn a_whole_sphere_has_its_area_and_moments() {
    let s = ball(2.0);
    let t = integrate(&s, &[]);
    let v = 32.0 * PI / 3.0;
    close(t[0], 16.0 * PI, 1e-9);
    close(t[1], v, 1e-9);
    close(t[2], 0.5 * v, 1e-9);
    close(t[3], v, 1e-9);
    close(t[4], -2.0 * v, 1e-9);
    // ∫x² = v (c² + r²/5), ∫xy = v c_x c_y.
    close(t[5], v * (0.25 + 0.8), 1e-9);
    close(t[7], v * (4.0 + 0.8), 1e-8);
    close(t[8], v * 0.5, 1e-9);
    close(t[10], -v, 1e-9);
}

/// Certified bounds need no allowance.
#[test]
fn the_certified_measures_of_a_sphere_hold_the_exact_ones() {
    let s = ball(2.0);
    let v = 32.0 * PI / 3.0;
    let sure = region(&s, &[], true).unwrap();
    for (bound, exact) in [
        (sure[0], 16.0 * PI),
        (sure[1], v),
        (sure[4], -2.0 * v),
        (sure[5], v * 1.05),
        (sure[10], -v),
    ] {
        // The control points of the copy are rounded.
        let bound = bound.inflate(1e-15 * exact.abs());
        assert!(bound.lo() <= exact && exact <= bound.hi(), "{bound:?}");
        assert!(bound.width() < 1e-9, "{bound:?}");
    }
}

#[test]
fn caps_and_zones_of_a_sphere_are_told_from_their_complements() {
    let s = ball(2.0);
    let cap = |h: f64| TAU * 2.0 * (2.0 - h);
    let tilt = Vec3::new(0.3, -0.5, 0.8).normalized().unwrap();
    // Around the high pole, around no pole, through a pole, over both.
    for (axis, h) in [
        (Z, 1.0),
        (tilt, 0.5),
        (Vec3::new(0.0, 0.6, 0.8), 1.6),
        (Y, 0.0),
    ] {
        let r = (4.0_f64 - h * h).sqrt();
        for forward in [true, false] {
            if !forward && (axis == Z || axis == Y) {
                continue;
            }
            let t = integrate(&s, &[ring(O + axis * h, axis, r, forward)]);
            let exact = if forward { cap(h) } else { 16.0 * PI - cap(h) };
            close(t[0], exact, 1e-7);
        }
    }
    let zone = integrate(
        &s,
        &[
            ring(O + Z * 1.0, Z, 3.0_f64.sqrt(), false),
            ring(O - Z * 0.5, Z, 3.75_f64.sqrt(), true),
        ],
    );
    close(zone[0], TAU * 2.0 * 1.5, 1e-7);
}

#[test]
fn torus_bands_in_both_directions_and_discs() {
    let tube = make::conic(O + X * 3.0, X, -Z, (0.0, TAU)).unwrap();
    let s = make::revolution(&tube, O, Z, (0.0, TAU), 1e-12).unwrap();
    let n = s.normal([0.0, 0.0]).unwrap();
    assert!((n - X).norm() < 1e-12 || (n + X).norm() < 1e-12);
    let out = n.dot(X) > 0.0;
    let whole = 4.0 * PI * PI * 3.0;
    close(integrate(&s, &[])[0], whole, 1e-8);
    // The outer half between the top and bottom circles.
    let halves = integrate(&s, &[ring(O + Z, Z, 3.0, !out), ring(O - Z, Z, 3.0, out)]);
    close(halves[0], TAU * (3.0 * PI + 2.0), 1e-7);
    // A quarter around the axis between two tube circles.
    let quarter = integrate(
        &s,
        &[
            ring(O + X * 3.0, Y, 1.0, !out),
            ring(O + Y * 3.0, X, 1.0, !out),
        ],
    );
    let quarter = quarter[0];
    let ok = (quarter.mid() - whole / 4.0).abs() < 1e-7
        || (quarter.mid() - 3.0 * whole / 4.0).abs() < 1e-7;
    assert!(ok, "{quarter:?}");
}

#[test]
fn a_ruled_patch_of_a_cylinder_has_its_area_and_volume_term() {
    let c = make::conic(O, X * 2.0, Y * 2.0, (0.0, 1.0)).unwrap();
    let s = make::extrusion(&c, Z * 3.0).unwrap();
    let f = Frame::from_z(O, Z).unwrap();
    let arc = |h: f64| {
        let f = Frame::new(O + Z * h, Z, X).unwrap();
        BrepCurve::Circle(Circle::new(f, 2.0).unwrap())
    };
    let _ = f;
    let end = |a: f64| {
        let (s, c) = kcore::math::sincos(a);
        BrepCurve::Line(Line::new(O + X * (2.0 * c) + Y * (2.0 * s), Z).unwrap())
    };
    // Between heights 0.5 and 2.5: natural normal is outward.
    let t = integrate(
        &s,
        &[vec![
            step(arc(0.5), (0.0, 1.0), true),
            step(end(1.0), (0.5, 2.5), true),
            step(arc(2.5), (0.0, 1.0), false),
            step(end(0.0), (0.5, 2.5), false),
        ]],
    );
    close(t[0], 4.0, 1e-9);
    // x·n = 2 + O·n on the wall.
    let (s1, c1) = kcore::math::sincos(1.0);
    let flux = 4.0 * (2.0 + O.x * s1 + O.y * (1.0 - c1));
    close(t[1], flux / 3.0, 1e-9);
}

/// A slice of a ball's upper half: three edges, two of which end at the
/// pole, in certified arithmetic.
#[test]
fn a_slice_that_ends_at_a_pole_is_enclosed() {
    let up = make::conic(O, X * 2.0, Z * 2.0, (0.0, 0.5 * PI)).unwrap();
    let s = make::revolution(&up, O, Z, (0.0, 1.0), 1e-12).unwrap();
    let great = |a: f64| {
        let (s, c) = kcore::math::sincos(a);
        let out = X * c + Y * s;
        let f = Frame::new(O, out.cross(Z), out).unwrap();
        BrepCurve::Circle(Circle::new(f, 2.0).unwrap())
    };
    let base = Circle::new(Frame::new(O, Z, X).unwrap(), 2.0).unwrap();
    let steps = vec![
        step(BrepCurve::Circle(base), (0.0, 1.0), true),
        step(great(1.0), (0.0, 0.5 * PI), true),
        step(great(0.0), (0.0, 0.5 * PI), false),
    ];
    let traced = trace_loops(&s, &[steps], 1e-8, 1e-11, true).unwrap();
    assert_eq!(traced[0].turns, [0, 0]);
    let t = region(&s, &traced, true).unwrap();
    close(t[0], 4.0, 1e-9);
    let plain = region(&s, &traced, false).unwrap();
    for (a, b) in t.iter().zip(plain) {
        assert!(a.meet(b.inflate(1e-12)).is_some(), "{a:?} {b:?}");
    }
}
