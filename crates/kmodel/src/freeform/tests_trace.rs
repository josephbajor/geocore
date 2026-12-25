//! Traces against surfaces whose incidence is known exactly.

use core::f64::consts::{PI, TAU};
use std::sync::Arc as Shared;

use kgeom::curve::{Circle, Curve};
use kgeom::frame::Frame;
use kgeom::nurbs::NurbsCurve;
use kgeom::surface::Dir;
use kgeom::vec::{Point3, Vec3};

use super::arc::Arc;
use super::tests::{random_curve, random_patch};
use super::trace::{Trace, trace, trace_curve};
use super::*;
use crate::brep::{BrepCurve, SplineTable};
use crate::ssi::num::{Iv, Jet};

const O: Point3 = Point3::new(0.5, 1.0, -2.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);
const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);

fn ball(r: f64) -> SplineSurface {
    let half = make::conic(O, Z * -r, X * r, (0.0, PI)).unwrap();
    make::revolution(&half, O, Z, (0.0, TAU), 1e-12).unwrap()
}

fn circle(centre: Point3, axis: Vec3, r: f64) -> Arc {
    let frame = Frame::from_z(centre, axis).unwrap();
    let c = BrepCurve::Circle(Circle::new(frame, r).unwrap());
    Arc::of(&c, &SplineTable::default()).unwrap()
}

/// Sampled truth: the bound holds, and the lifted path is continuous.
fn verify(s: &SplineSurface, arc: &Arc, range: (f64, f64), t: &Trace) {
    assert_eq!(t.panels[0].a, range.0);
    assert_eq!(t.panels.last().unwrap().b, range.1);
    let lifted = |p: &trace::Panel, last: bool| -> [f64; 2] {
        core::array::from_fn(|k| p.end(last)[k] + p.turns[k] * s.period(k).unwrap_or(0.0))
    };
    for pair in t.panels.windows(2) {
        assert_eq!(pair[0].b, pair[1].a);
        if pair[1].poles[0].is_none() {
            let (a, b) = (lifted(&pair[0], true), lifted(&pair[1], false));
            assert!((a[0] - b[0]).abs() + (a[1] - b[1]).abs() < 1e-13);
        }
    }
    for p in &t.panels {
        for i in 0..=8 {
            let x = f64::from(i) / 8.0;
            let q = p.at(Jet::<Iv, 2>::cst(Iv::pt(x))).map(|q| q.c[0].mid());
            let gap = (s.eval(q) - arc.eval(p.a + (p.b - p.a) * x)).norm();
            assert!(gap <= p.deviation + 1e-15, "{gap} {}", p.deviation);
        }
    }
}

#[test]
fn circles_of_a_sphere_run_across_patches_seam_and_poles() {
    let s = ball(2.0);
    // Parallel, tilted circle, great circle through both poles, small circle
    // through one pole.
    let tilt = Vec3::new(0.3, -0.5, 0.8).normalized().unwrap();
    let small = Vec3::new(0.0, 0.6, 0.8);
    let cases = [
        (O + Z, Z, 3.0_f64.sqrt(), 1.0, 0),
        (O + tilt * 0.5, tilt, 3.75_f64.sqrt(), 1.0, 0),
        (O, Y, 2.0, 0.0, 2),
        (O + small * 1.6, small, 1.2, 0.0, 1),
    ];
    for (centre, axis, r, winding, poles) in cases {
        let arc = circle(centre, axis, r);
        let range = (0.4, 0.4 + TAU);
        let t = trace(&s, &arc, range, 1e-8, 1e-11).unwrap();
        verify(&s, &arc, range, &t);
        assert!(t.deviation < 5e-11, "{}", t.deviation);
        println!("INFO panels {} dev {:e}", t.panels.len(), t.deviation);
        let met = t.panels.iter().filter(|p| p.poles[0].is_some()).count();
        assert_eq!(met, poles);
        if poles == 0 {
            let first = t.panels[0].end(false)[0];
            let last = t.panels.last().unwrap();
            let turn = last.end(true)[0] + last.turns[0] * TAU - first;
            assert!((turn.abs() - winding * TAU).abs() < 1e-12);
        }
    }
}

#[test]
fn borders_and_isolines_are_followed_exactly() {
    for seed in 0..6 {
        let s = random_patch(seed, seed % 2 == 0);
        let n = s.nurbs();
        let (_, nv) = n.net_size();
        // The side u = low.
        let side = NurbsCurve::new(
            n.degree_v(),
            n.knots(Dir::V).as_slice().to_vec(),
            n.points()[..nv].to_vec(),
            n.weights().map(|w| w[..nv].to_vec()),
        )
        .unwrap();
        let side = SplineCurve::new(side).unwrap();
        let t = trace_curve(&s, &side, 1e-8, 1e-11).unwrap();
        verify(
            &s,
            &Arc::Spline(Shared::new(side.clone())),
            side.domain(),
            &t,
        );
        assert!(t.deviation < 1e-11, "{}", t.deviation);
        for p in &t.panels {
            assert_eq!(p.q[0], [s.domain()[0].0; 6]);
            assert!((p.end(false)[1] - p.a).abs() < 1e-12);
        }
    }
}

#[test]
fn the_profile_lies_on_its_extrusion_and_its_revolution() {
    let c = random_curve(4, true);
    let s = make::extrusion(&c, Vec3::new(0.2, 0.1, 5.0)).unwrap();
    let t = trace_curve(&s, &c, 1e-8, 1e-11).unwrap();
    verify(&s, &Arc::Spline(Shared::new(c.clone())), c.domain(), &t);
    assert!(t.deviation < 1e-11);
    assert!(t.panels.iter().all(|p| p.q[1] == [0.0; 6]));
}

#[test]
fn edges_off_the_surface_are_told_from_edges_near_it() {
    let s = ball(2.0);
    let near = circle(O, Y, 2.0 + 1e-6);
    let t = trace(&s, &near, (0.4, 2.0), 1e-5, 1e-11).unwrap();
    assert!(t.deviation > 0.999e-6 && t.deviation < 1.6e-6);
    match trace(&s, &near, (0.4, 2.0), 1e-8, 1e-11) {
        Err(FreeformError::Apart { distance }) => assert!((distance - 1e-6).abs() < 2e-10),
        other => panic!("{other:?}"),
    }
    // On the surface at both ends only.
    let line = kgeom::curve::Line::new(O + X * 2.0, Z - X).unwrap();
    let arc = Arc::of(&BrepCurve::Line(line), &SplineTable::default()).unwrap();
    assert!(matches!(
        trace(&s, &arc, (0.0, 8.0_f64.sqrt()), 1e-8, 1e-11),
        Err(FreeformError::Apart { .. })
    ));
    let _ = line.eval(0.0);
}
