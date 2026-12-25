//! Curve queries against explicit solutions and dense sampling, typed
//! refusals, and the guard band.

use core::f64::consts::{PI, TAU};

use kgeom::surface::Surface;
use kgeom::vec::{Point3, Vec3};

use super::support::*;
use crate::brep::BrepSurface;
use crate::numeric::Mag;
use crate::ssi::approx::{Side, cubic_spline, pcurve, polyline};
use crate::ssi::query::{arc_box, contains, extremes, meet_curves, meet_surface};
use crate::ssi::{Component, Domain, SsiCurve, SsiError, components};

const Z: [f64; 3] = [0.0, 0.0, 1.0];
const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const O: [f64; 3] = [0.0, 0.0, 0.0];
/// Hole and shaft radii of the cross-hole fixture.
const R0: f64 = 0.6;
const R1: f64 = 1.0;

fn curves(a: &BrepSurface, b: &BrepSurface) -> Vec<SsiCurve> {
    components(a, b)
        .unwrap()
        .components
        .into_iter()
        .filter_map(|c| match c {
            Component::Curve(c) => Some(c),
            _ => None,
        })
        .collect()
}

/// The loop z = +√(R1² − x²) of the cross hole, in frame `m`.
fn top_loop(m: &Rigid) -> SsiCurve {
    let cs = curves(&cyl(m, fr(O, Z, X), R0), &cyl(m, fr(O, Y, X), R1));
    let up = m.dir(Vec3::new(0.0, 0.0, 1.0));
    *cs.iter()
        .find(|c| (c.eval(0.0) - m.t).dot(up) > 0.0)
        .unwrap()
}

/// Curves for the sampling tests: winding, loop, figure-eight, torus oval.
fn zoo(m: &Rigid) -> Vec<SsiCurve> {
    let mut v = vec![top_loop(m)];
    v.extend(curves(
        &cyl(m, fr([0.8, 0.0, 0.0], Z, X), 0.5),
        &cyl(m, fr(O, Y, X), 1.0),
    ));
    v.extend(curves(&cyl(m, fr(X, Z, X), 1.0), &sphere(m, O, 2.0)));
    v.extend(curves(
        &plane(m, fr([0.0, 1.8, 0.0], Y, X)),
        &torus(m, fr(O, Z, X), 2.0, 0.5),
    ));
    assert_eq!(v.len(), 4);
    v
}

fn eval_surface(s: &BrepSurface, uv: [f64; 2]) -> Point3 {
    match s {
        BrepSurface::Plane(s) => s.eval(uv),
        BrepSurface::Cylinder(s) => s.eval(uv),
        BrepSurface::Cone(s) => s.eval(uv),
        BrepSurface::Sphere(s) => s.eval(uv),
        BrepSurface::Torus(s) => s.eval(uv),
        BrepSurface::Spline(_) => panic!("no such fixture"),
    }
}

fn assert_same_points(mut got: Vec<Point3>, expect: &[Point3]) {
    assert_eq!(got.len(), expect.len(), "{got:?} vs {expect:?}");
    for e in expect {
        let i = got.iter().position(|g| (*g - *e).norm() < 1e-12);
        got.swap_remove(i.unwrap_or_else(|| panic!("{e:?} missing in {got:?}")));
    }
}

#[test]
fn meetings_with_surfaces_and_curves() {
    for m in [Rigid::id(), Lcg(0x91).rigid()] {
        let c = top_loop(&m);
        let p = c.period().unwrap();
        // Off the symmetric parameters so no meeting sits on an arc end.
        let arc = (0.1, 0.1 + p);
        let check = |s: &BrepSurface, expect: &[Point3]| {
            let ms = meet_surface(&c, arc.0, arc.1, s).unwrap();
            for x in &ms {
                assert!(x.enclosure.0 <= x.t && x.t <= x.enclosure.1);
            }
            assert_same_points(ms.iter().map(|x| x.point).collect(), expect);
        };
        // Points (x, ±√(R0² − x²), √(R1² − x²)).
        let at = |x: f64, s: f64| {
            m.pt(Vec3::new(
                x,
                s * (R0 * R0 - x * x).sqrt(),
                (R1 * R1 - x * x).sqrt(),
            ))
        };
        let four = |x: f64| [at(x, 1.0), at(x, -1.0), at(-x, 1.0), at(-x, -1.0)];
        check(&plane(&m, fr(O, X, Y)), &[at(0.0, 1.0), at(0.0, -1.0)]);
        check(&plane(&m, fr([2.0, 0.0, 0.0], X, Y)), &[]);
        // |P|² = R0² + R1² − x²: the sphere of radius ρ gives x² at once.
        let rho2: f64 = 1.2;
        let xs = (R0 * R0 + R1 * R1 - rho2).sqrt();
        let ball = sphere(&m, O, rho2.sqrt());
        check(&ball, &four(xs));
        // Coaxial cone with ρ = R0 at |z| = 0.9: x² = 1 − 0.81.
        let k = cone(
            &m,
            fr([0.0, 0.0, 0.9], Z, X),
            R0,
            kcore::math::atan(R0 / 0.9),
        );
        check(&k, &four(0.19f64.sqrt()));
        // Coaxial torus R = 0.8, r = 0.5 at height 0.5, at ρ = R0:
        let t = torus(&m, fr([0.0, 0.0, 0.5], Z, X), 0.8, 0.5);
        // (R0 − 0.8)² + (z − 0.5)² = 0.25 → z = 0.5 + √0.21.
        let zt = 0.5 + 0.21f64.sqrt();
        check(&t, &four((1.0 - zt * zt).sqrt()));
        // Two curves on the hole wall: the loop and hole ∩ sphere centred
        // off-axis (a non-circular curve). |P − (d,0,0)|² = ρ² with
        // |P|² = R0² + R1² − x² gives x² + 2 d x = R0² + R1² + d² − ρ².
        let d = 0.3;
        let r2: f64 = 1.35;
        let cs = curves(
            &cyl(&m, fr(O, Z, X), R0),
            &sphere(&m, [d, 0.0, 0.0], r2.sqrt()),
        );
        assert_eq!(cs.len(), 2);
        let rhs = R0 * R0 + R1 * R1 + d * d - r2;
        let x = -d + (d * d + rhs).sqrt();
        assert!(x < R0 && -d - (d * d + rhs).sqrt() < -R0);
        let mut pts = Vec::new();
        for o in &cs {
            let q = o.period().unwrap();
            for (t1, t2) in meet_curves(&c, arc, o, (0.1, 0.1 + q)).unwrap() {
                let (a, b) = (c.eval(t1), o.eval(t2));
                assert!((a - b).norm() < 1e-12);
                pts.push(a);
            }
        }
        assert_same_points(pts, &[at(x, 1.0), at(x, -1.0)]);
    }
}

#[test]
fn extremes_and_boxes() {
    // z = √(R1² − x²) over |x| ≤ R0: maximum 1 at x = 0, minimum 0.8 at
    // x = ±R0; the box is [−R0, R0]² × [0.8, 1].
    let c = top_loop(&Rigid::id());
    let p = c.period().unwrap();
    let (lo, hi) = extremes(&c, 0.0, p, Vec3::new(0.0, 0.0, 1.0)).unwrap();
    assert!((c.eval(lo).z - 0.8).abs() < 1e-15 && (c.eval(hi).z - 1.0).abs() < 1e-15);
    let b = arc_box(&c, 0.0, p).unwrap();
    for (got, want) in [
        (b.min, Vec3::new(-R0, -R0, 0.8)),
        (b.max, Vec3::new(R0, R0, 1.0)),
    ] {
        assert!((got - want).norm() < 1e-12, "{got:?} vs {want:?}");
    }
    // Every curve, tilted, partial arcs: contains dense samples, touched.
    for c in zoo(&Lcg(0x77).rigid()) {
        let p = c.period().unwrap();
        for (t0, t1) in [(0.0, p), (0.21 * p, 0.58 * p)] {
            let b = arc_box(&c, t0, t1).unwrap();
            let prep = c.prepare();
            let mut lo = [f64::INFINITY; 3];
            let mut hi = [f64::NEG_INFINITY; 3];
            for k in 0..=4000 {
                let x = prep.eval(t0 + (t1 - t0) * f64::from(k) / 4000.0).to_array();
                for i in 0..3 {
                    lo[i] = lo[i].min(x[i]);
                    hi[i] = hi[i].max(x[i]);
                }
            }
            let (bl, bh) = (b.min.to_array(), b.max.to_array());
            for i in 0..3 {
                assert!(bl[i] <= lo[i] && lo[i] - bl[i] < 1e-5, "low {i}");
                assert!(bh[i] >= hi[i] && bh[i] - hi[i] < 1e-5, "high {i}");
            }
        }
    }
}

#[test]
fn polylines_and_splines_keep_their_bounds() {
    for m in [Rigid::id(), Lcg(0x1234).rigid()] {
        for c in zoo(&m) {
            let p = c.period().unwrap();
            let prep = c.prepare();
            let tol = 1e-3;
            let pts = polyline(&c, 0.0, p, tol).unwrap();
            assert_eq!((pts[0].0, pts[pts.len() - 1].0), (0.0, p));
            for w in pts.windows(2) {
                let ((t0, a), (t1, b)) = (w[0], w[1]);
                assert!(t0 < t1);
                for k in 1..8 {
                    let x = prep.eval(t0 + (t1 - t0) * f64::from(k) / 8.0);
                    let ab = b - a;
                    let s = ((x - a).dot(ab) / ab.norm_sq()).clamp(0.0, 1.0);
                    assert!((a + ab * s - x).norm() <= tol);
                }
            }
            let tol = 1e-6;
            let sp = cubic_spline(&c, 0.0, p, tol).unwrap();
            assert!(sp.error_bound <= tol);
            assert_eq!(sp.knots.len(), sp.poles.len() + 4);
            let mut worst: f64 = 0.0;
            for k in 0..=2000 {
                let t = p * f64::from(k) / 2000.0;
                worst = worst.max((sp.eval(t) - prep.eval(t)).norm());
            }
            // Holds, and is not vacuous.
            assert!(
                worst <= sp.error_bound + 1e-14,
                "{worst} {}",
                sp.error_bound
            );
            assert!(worst > 1e-3 * sp.error_bound, "{worst} {}", sp.error_bound);
        }
    }
}

#[test]
fn charts_reproduce_the_curve_and_unwrap() {
    for m in [Rigid::id(), Lcg(0x4321).rigid()] {
        for (i, c) in zoo(&m).into_iter().enumerate() {
            let p = c.period().unwrap();
            let mut turns = Vec::new();
            for (side, s) in [(Side::Host, c.host()), (Side::Cutter, c.cutter())] {
                let uv = pcurve(&c, 0.0, p, side, 1e-3).unwrap();
                for (t, x) in &uv {
                    assert!((eval_surface(&s, *x) - c.eval(*t)).norm() < 1e-12);
                }
                turns.push((uv[uv.len() - 1].1[0] - uv[0].1[0]) / TAU);
            }
            // The cross-hole loop winds once around the hole and not around
            // the shaft; the one-loop bite winds around neither.
            let near = |x: f64, k: f64| (x.abs() - k).abs() < 1e-9;
            match i {
                0 => assert!(near(turns[0], 1.0) && near(turns[1], 0.0), "{turns:?}"),
                1 => assert!(near(turns[0], 0.0) && near(turns[1], 0.0), "{turns:?}"),
                _ => {}
            }
        }
    }
}

#[test]
fn membership_is_three_way() {
    let m = Lcg(0xabc).rigid();
    let c = top_loop(&m);
    let up = m.dir(Vec3::new(0.0, 0.0, 1.0));
    let p = c.eval(1.0);
    assert_eq!(contains(&c, p), Mag::On);
    assert_eq!(contains(&c, p + up * 1e-3), Mag::Off);
    assert_eq!(
        contains(&c, p + c.tangent(1.0).cross(up) * 4e-8),
        Mag::Ambiguous
    );
    // The mirror point lies on both surfaces but on the other loop.
    let z = (p - m.t).dot(up);
    assert_eq!(contains(&c, p - up * (2.0 * z)), Mag::Off);
}

#[test]
fn guard_band_refuses_near_tangency() {
    let m = Rigid::id();
    let ambiguous = |a: &BrepSurface, b: &BrepSurface| {
        matches!(components(a, b), Err(SsiError::Ambiguous { .. }))
    };
    let shaft = cyl(&m, fr(O, Y, X), 1.0);
    // Hole r = 1/2 at distance d: external tangency at d = 1.5, internal at
    // d = 0.5; `gap` moves the hole outward.
    let hole = |d: f64| cyl(&m, fr([d, 0.0, 0.0], Z, X), 0.5);
    let ball = sphere(&m, O, 1.0);
    let lid = |h: f64| plane(&m, fr([0.0, 0.0, h], Z, X));
    for gap in [3e-8, -3e-8] {
        assert!(ambiguous(&hole(1.5 + gap), &shaft), "external {gap}");
        assert!(ambiguous(&hole(0.5 + gap), &shaft), "internal {gap}");
        assert!(ambiguous(&lid(1.0 + gap), &ball), "plane/sphere {gap}");
        let wall = plane(&m, fr([1.0 + gap, 0.0, 0.0], X, Y));
        assert!(ambiguous(&wall, &cyl(&m, fr(O, Z, X), 1.0)), "ruling {gap}");
        let fat = cyl(&m, fr(O, Z, X), 1.0 + gap);
        assert!(ambiguous(&fat, &shaft), "steinmetz {gap}");
    }
    // Clearly separated: decided, with the right topology on each side.
    let count = |a: &BrepSurface, b: &BrepSurface| {
        let s = components(a, b).unwrap();
        assert!(s.is_transversal());
        s.components.len()
    };
    let g = 1e-5;
    assert_eq!(count(&hole(1.5 + g), &shaft), 0);
    assert_eq!(count(&hole(1.5 - g), &shaft), 1);
    assert_eq!(count(&hole(0.5 + g), &shaft), 1);
    assert_eq!(count(&hole(0.5 - g), &shaft), 2);
    assert_eq!(count(&lid(1.0 + g), &ball), 0);
    assert_eq!(count(&lid(1.0 - g), &ball), 1);
}

#[test]
fn unsupported_and_invalid_inputs_are_typed() {
    let m = Rigid::id();
    let t = torus(&m, fr(O, Z, X), 2.0, 0.5);
    let others = [
        cyl(&m, fr(O, X, Y), 0.3),
        cone(&m, fr(O, X, Y), 0.3, 0.4),
        torus(&m, fr([1.0, 0.0, 0.0], X, Y), 2.0, 0.5),
    ];
    for o in &others {
        for (a, b) in [(&t, o), (o, &t)] {
            let r = components(a, b);
            assert!(matches!(r, Err(SsiError::NotSupported { .. })), "{r:?}");
        }
    }
    for s in others.iter().chain([&t]) {
        assert_eq!(components(s, s), Err(SsiError::Coincident));
    }
    let c = top_loop(&m);
    assert!(polyline(&c, 0.0, 1.0, f64::NAN).is_err());
    assert!(polyline(&c, 1.0, 0.0, 1e-3).is_err());
    assert!(cubic_spline(&c, 0.0, f64::INFINITY, 1e-3).is_err());
    assert!(matches!(c.domain(), Domain::Periodic { period } if period > PI));
}
