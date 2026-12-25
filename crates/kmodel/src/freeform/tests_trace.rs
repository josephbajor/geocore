//! Traces against surfaces whose incidence is known exactly.

use core::f64::consts::{PI, TAU};
use std::sync::Arc as Shared;

use kgeom::curve::{Circle, Curve};
use kgeom::frame::Frame;
use kgeom::nurbs::{NurbsCurve, NurbsSurface};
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

/// De Boor's recurrence for a polynomial spline on the stored controls taken
/// about `centre`: those differences are exact, so that the value has no
/// rounding of the size of the model coordinates.
fn about(knots: &[f64], points: &[Vec3], t: f64) -> Vec3 {
    let p = knots.len() - points.len() - 1;
    let t = t.clamp(knots[p], knots[points.len()]);
    let k = (p..points.len())
        .rev()
        .find(|&k| knots[k] <= t && knots[k] < knots[k + 1])
        .unwrap();
    let mut d: Vec<Vec3> = points[k - p..=k].to_vec();
    for r in 1..=p {
        for j in (r..=p).rev() {
            let i = j + k - p;
            let a = (t - knots[i]) / (knots[i + p + 1 - r] - knots[i]);
            d[j] = d[j - 1] * (1.0 - a) + d[j] * a;
        }
    }
    d[p]
}

/// Far from the origin the nodes of a path along a patch border are off it
/// by the rounding there. Whatever is made of that must be in the bound:
/// edges along a border, across one at angles down to where they never
/// leave the rounding, and edges that really are off the surface. At `1e6`
/// an edge may be refused, but no bound that is returned may be wrong.
#[test]
fn snapped_paths_are_bounded_at_any_distance() {
    let skew = Vec3::new(6.0, -8.0, 2.0) * (1.0 / 104.0_f64.sqrt());
    let heights = [0.0, 0.4, -0.3, 0.2];
    let (ku, kv) = (
        vec![0.0, 0.0, 0.5, 1.0, 1.0],
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
    );
    let mut snapped = 0;
    for distance in [0.0, 1e4, 1e6] {
        let centre = Point3::new(0.0, 0.0, 0.0) + skew * distance;
        // `(u, v, f(v))`, with patches that meet at u = 1/2.
        let point = |u: f64, j: usize| centre + Vec3::new(u, j as f64 / 3.0, heights[j]);
        let net: Vec<Point3> = [0.0, 0.5, 1.0]
            .iter()
            .flat_map(|&u| (0..4).map(move |j| (u, j)))
            .map(|(u, j)| point(u, j))
            .collect();
        let s = NurbsSurface::new(1, 3, ku.clone(), kv.clone(), net.clone(), None).unwrap();
        let s = SplineSurface::new(s).unwrap();
        // The curve `u = at + slope (v − 1/2)`, lifted off by `up`.
        let mut run = |at: f64, slope: f64, up: f64| {
            let points: Vec<Point3> = (0..4)
                .map(|j| point(at + slope * (j as f64 / 3.0 - 0.5), j) + Z * up)
                .collect();
            let curve = NurbsCurve::new(3, kv.clone(), points.clone(), None).unwrap();
            let curve = SplineCurve::new(curve).unwrap();
            let name = format!("{distance:e} {at} {slope:e} {up:e}");
            let t = match trace_curve(&s, &curve, 1e-8, 1e-10) {
                Ok(t) => t,
                Err(_) if distance > 1e5 => return None,
                Err(e) => panic!("{name} {e}"),
            };
            let near = |p: &[Point3]| p.iter().map(|&p| p - centre).collect::<Vec<Vec3>>();
            let (rows, edge) = (near(&net), near(&points));
            let mut most = 0.0_f64;
            for panel in &t.panels {
                for i in 0..=200 {
                    let x = f64::from(i) / 200.0;
                    let q = panel.at(Jet::<Iv, 2>::cst(Iv::pt(x))).map(|q| q.c[0].mid());
                    let along: Vec<Vec3> = rows.chunks(4).map(|r| about(&kv, r, q[1])).collect();
                    let on = about(&ku, &along, q[0]);
                    let off = about(&kv, &edge, panel.a + (panel.b - panel.a) * x);
                    let gap = (on - off).norm();
                    assert!(
                        gap <= panel.deviation,
                        "{name}: {gap:e} {:e}",
                        panel.deviation
                    );
                    most = most.max(gap);
                }
                snapped += usize::from(panel.q[0] == [0.5; 6] || panel.q[0] == [1.0; 6]);
            }
            Some((most, t.deviation))
        };
        for at in [0.5, 1.0] {
            if let Some((_, bound)) = run(at, 0.0, 0.0) {
                assert!(bound < 5e-9, "{distance:e} {bound:e}");
            }
        }
        for slope in [1e-1, 1e-4, 1e-7, 1e-8, 1e-9, 1e-10, 1e-11, 1e-12, -1e-9] {
            run(0.5, slope, 0.0);
        }
        // Off the surface: above it, and past its end in its own direction.
        // The rounding of the stored coordinates is up to half of 1.2e-10.
        for (at, up) in [(0.5, 3e-9), (1.0 + 3e-9, 0.0)] {
            let Some((most, bound)) = run(at, 0.0, up) else {
                continue;
            };
            assert!(
                most > 2e-9 && bound > 2e-9,
                "{distance:e} {most:e} {bound:e}"
            );
        }
    }
    assert!(snapped > 6, "{snapped}");
}
