//! Profiles with ellipses and splines. Oracles: closed-form ellipse areas,
//! Green's theorem on dense samples of the public curve, and brute-force
//! distances between dense polylines for the contact decisions.

#![allow(clippy::disallowed_methods)] // test oracles use platform libm

use core::f64::consts::PI;

use super::{pt, seg};
use crate::{
    PointId, Profile, ProfileError, ProfileLoop, ProfileOptions, ProfileSegment,
    ProfileSource as S, Sketch, SplineCurve, SplineKind,
};

fn points(s: &mut Sketch, at: &[(f64, f64)]) -> Vec<PointId> {
    at.iter().map(|&(x, y)| pt(s, x, y)).collect()
}

/// Polyline through dense samples of each segment, in traversal order.
fn polyline(segment: &ProfileSegment, n: u32) -> Vec<[f64; 2]> {
    let round = |c: [f64; 2], a: [f64; 2], b: f64, t0: f64, t1: f64| {
        let k = b / a[0].hypot(a[1]);
        (0..=n)
            .map(|i| {
                let (s, co) = (t0 + (t1 - t0) * f64::from(i) / f64::from(n)).sin_cos();
                [
                    c[0] + co * a[0] - s * k * a[1],
                    c[1] + co * a[1] + s * k * a[0],
                ]
            })
            .collect()
    };
    match segment {
        ProfileSegment::Line { start, end, .. } => vec![*start, *end],
        ProfileSegment::EllipticArc {
            start,
            end,
            center,
            axis,
            minor,
            ccw,
            ..
        } => {
            let a = axis[0].hypot(axis[1]);
            let angle = |p: &[f64; 2]| {
                let v = [p[0] - center[0], p[1] - center[1]];
                ((axis[0] * v[1] - axis[1] * v[0]) / (a * minor))
                    .atan2((axis[0] * v[0] + axis[1] * v[1]) / (a * a))
            };
            let (t0, mut t1) = (angle(start), angle(end));
            if *ccw && t1 <= t0 {
                t1 += 2.0 * PI;
            } else if !*ccw && t1 >= t0 {
                t1 -= 2.0 * PI;
            }
            round(*center, *axis, *minor, t0, t1)
        }
        ProfileSegment::Ellipse {
            center,
            axis,
            minor,
            ccw,
            ..
        } => round(
            *center,
            *axis,
            *minor,
            0.0,
            if *ccw { 2.0 * PI } else { -2.0 * PI },
        ),
        ProfileSegment::Circle {
            center,
            radius,
            ccw,
            ..
        } => round(
            *center,
            [*radius, 0.0],
            *radius,
            0.0,
            if *ccw { 2.0 * PI } else { -2.0 * PI },
        ),
        ProfileSegment::Spline { curve, .. } => trace(curve, n),
        ProfileSegment::Arc { .. } => unreachable!("not used here"),
    }
}

fn trace(curve: &SplineCurve, n: u32) -> Vec<[f64; 2]> {
    let end = *curve.breaks.last().unwrap();
    (0..=n)
        .map(|i| curve.point(end * f64::from(i) / f64::from(n)))
        .collect()
}

fn shoelace(l: &ProfileLoop) -> f64 {
    let p: Vec<[f64; 2]> = l.segments.iter().flat_map(|s| polyline(s, 4000)).collect();
    (0..p.len())
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            0.5 * (a[0] * b[1] - a[1] * b[0])
        })
        .sum()
}

fn only(s: &Sketch) -> Profile {
    let mut p = s.profiles().unwrap();
    assert_eq!(p.len(), 1);
    p.remove(0)
}

#[test]
fn half_ellipse_closed_by_a_line_has_half_the_area() {
    // Both traversal senses of the line, and either axis longer.
    for (flip, minor) in [(false, 2.0), (true, 2.0), (false, 9.0)] {
        let mut s = Sketch::new();
        let p = points(&mut s, &[(1.0, 1.0), (6.0, 1.0), (-4.0, 1.0)]);
        let e = s.add_ellipse(p[0], p[1], minor, true).unwrap();
        let arc = s.add_elliptic_arc(e, p[1], p[2], false).unwrap();
        let line = if flip {
            seg(&mut s, p[1], p[2])
        } else {
            seg(&mut s, p[2], p[1])
        };
        let hole = pt(&mut s, 1.0, 1.0 + minor / 2.0);
        let c = s.add_circle(hole, 0.4, false).unwrap();
        let profile = only(&s);
        assert!((shoelace(&profile.outer) - PI * 5.0 * minor / 2.0).abs() < 1e-4);
        let sources: Vec<S> = profile.outer.segments.iter().map(|g| g.source()).collect();
        assert_eq!(sources, [S::Line(line), S::EllipticArc(arc)]);
        assert_eq!(profile.holes.len(), 1);
        assert_eq!(profile.holes[0].segments[0].source(), S::Circle(c));
        // The arc's ends are the junctions, bit for bit.
        let ProfileSegment::EllipticArc { start, end, .. } = profile.outer.segments[1] else {
            panic!("{profile:?}");
        };
        let ProfileSegment::Line {
            start: a, end: b, ..
        } = profile.outer.segments[0]
        else {
            panic!("{profile:?}");
        };
        assert_eq!((start, end), (b, a));
    }
}

/// A 20 x 10 rectangle with an ellipse of semi-axes 6 and `minor` in it.
fn window(minor: f64) -> Sketch {
    let mut s = Sketch::new();
    let p = points(
        &mut s,
        &[(0.0, 0.0), (20.0, 0.0), (20.0, 10.0), (0.0, 10.0)],
    );
    for i in 0..4 {
        seg(&mut s, p[i], p[(i + 1) % 4]);
    }
    let q = points(&mut s, &[(10.0, 5.0), (16.0, 5.0)]);
    s.add_ellipse(q[0], q[1], minor, false).unwrap();
    s
}

#[test]
fn ellipse_holes_are_decided_at_the_tolerance() {
    // tol = 1e-9 * 20 at the default options.
    for gap in [4.0, 1e-3, 1e-6, 5e-8] {
        let profile = only(&window(5.0 - gap));
        let area = -shoelace(&profile.holes[0]);
        assert!((area - PI * 6.0 * (5.0 - gap)).abs() < 1e-3);
    }
    for gap in [1e-8, 0.0, -1e-8] {
        let e = window(5.0 - gap).profiles().unwrap_err();
        assert!(
            matches!(e, ProfileError::NearContact { .. }),
            "{gap}: {e:?}"
        );
        assert_eq!(e.entities().len(), 2);
    }
    for gap in [-1e-3, -2.0] {
        let e = window(5.0 - gap).profiles().unwrap_err();
        assert!(matches!(e, ProfileError::Crossing { .. }), "{gap}: {e:?}");
    }
    // An off-carrier end is not solved geometry.
    let mut s = Sketch::new();
    let p = points(&mut s, &[(0.0, 0.0), (5.0, 0.0), (-4.9, 0.0)]);
    let e = s.add_ellipse(p[0], p[1], 2.0, true).unwrap();
    let arc = s.add_elliptic_arc(e, p[1], p[2], false).unwrap();
    seg(&mut s, p[2], p[1]);
    assert_eq!(
        s.profiles(),
        Err(ProfileError::InconsistentEllipticArc { arc })
    );
}

#[test]
fn spline_loops_extract_with_their_area_and_orientation() {
    // An airfoil-like loop: a spline over a line; a hole inside; and one
    // spline closed on itself around an elliptical island.
    let mut s = Sketch::new();
    let w = points(
        &mut s,
        &[(10.0, 0.0), (7.0, 1.5), (3.0, 2.2), (0.6, 1.4), (0.0, 0.0)],
    );
    let top = s.add_spline(SplineKind::Interpolated, &w, false).unwrap();
    let base = seg(&mut s, w[0], w[4]);
    let c = pt(&mut s, 3.0, 1.0);
    s.add_circle(c, 0.5, false).unwrap();
    let ring = points(
        &mut s,
        &[
            (20.0, 0.0),
            (30.0, 1.0),
            (29.0, 9.0),
            (22.0, 11.0),
            (17.0, 6.0),
        ],
    );
    let closed: Vec<_> = ring.iter().chain(&ring[..1]).copied().collect();
    let blob = s
        .add_spline(SplineKind::Interpolated, &closed, false)
        .unwrap();
    let q = points(&mut s, &[(24.0, 5.0), (26.0, 6.0)]);
    s.add_ellipse(q[0], q[1], 1.0, false).unwrap();
    let profiles = s.profiles().unwrap();
    assert_eq!(profiles.len(), 2);
    let sources: Vec<S> = profiles[0]
        .outer
        .segments
        .iter()
        .map(ProfileSegment::source)
        .collect();
    assert_eq!(sources, [S::Line(base), S::Spline(top)]);
    assert_eq!(profiles[1].outer.segments[0].source(), S::Spline(blob));
    for p in &profiles {
        assert_eq!(p.holes.len(), 1);
        assert!(shoelace(&p.outer) > 0.0 && shoelace(&p.holes[0]) < 0.0);
    }
    assert!((shoelace(&profiles[1].holes[0]) + PI * 5.0_f64.sqrt()).abs() < 1e-4);
    // Drawn left to right, the base is reversed and so is the spline.
    let ProfileSegment::Spline {
        reversed,
        start,
        end,
        ref curve,
        ..
    } = profiles[0].outer.segments[1]
    else {
        panic!("{profiles:?}");
    };
    assert!(!reversed);
    assert_eq!((start, end), ([10.0, 0.0], [0.0, 0.0]));
    assert_eq!(curve.pieces.len(), 4);
}

#[test]
fn self_contact_of_a_spline_is_refused() {
    // Two loops, a figure of eight, and a wave that is accepted.
    let cases: [(&[(f64, f64)], bool); 4] = [
        (&[(0.0, 0.0), (8.0, 6.0), (-4.0, 6.0), (4.0, 0.0)], false),
        (
            &[
                (0.0, 0.0),
                (4.0, 3.0),
                (8.0, 0.0),
                (8.0, 3.0),
                (4.0, 0.0),
                (0.0, 3.0),
            ],
            false,
        ),
        (
            &[(0.0, 0.0), (3.0, 4.0), (4.0, 0.0), (5.0, 4.0), (8.0, 0.0)],
            true,
        ),
        // As a control polygon with 4 for 5 and 0 for 1 this has a cusp.
        (&[(0.0, 0.0), (4.0, 6.0), (1.0, 6.0), (5.0, 0.0)], false),
    ];
    for (i, (at, simple)) in cases.into_iter().enumerate() {
        for kind in [SplineKind::Control, SplineKind::Interpolated] {
            let mut s = Sketch::new();
            let w = points(&mut s, at);
            let id = s.add_spline(kind, &w, false).unwrap();
            // Independent verdict: transversal crossings of a dense
            // polyline with itself.
            let p = trace(&s.spline_curve(id).unwrap(), 600);
            let crossed = (0..p.len() - 1).any(|i| {
                (i + 2..p.len() - 1).any(|j| crosses(&[p[i], p[i + 1]], &[p[j], p[j + 1]]))
            });
            if kind == SplineKind::Interpolated {
                assert_eq!(!crossed, simple, "case {i}");
            }
            // Closed far below, clear of the curve.
            let low = points(&mut s, &[(20.0, -20.0), (-20.0, -20.0)]);
            seg(&mut s, *w.last().unwrap(), low[0]);
            seg(&mut s, low[0], low[1]);
            seg(&mut s, low[1], w[0]);
            let got = s.profiles();
            if crossed {
                assert_eq!(got, Err(ProfileError::SelfContact { spline: id }), "{i}");
            } else {
                assert!(got.is_ok(), "case {i} {kind:?}: {got:?}");
            }
        }
    }
}

fn crosses(a: &[[f64; 2]; 2], b: &[[f64; 2]; 2]) -> bool {
    let side = |p: [f64; 2], q: [f64; 2], r: [f64; 2]| {
        (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
    };
    side(a[0], a[1], b[0]) * side(a[0], a[1], b[1]) < 0.0
        && side(b[0], b[1], a[0]) * side(b[0], b[1], a[1]) < 0.0
}

/// Shortest distance of two polylines.
fn gap(p: &[[f64; 2]], q: &[[f64; 2]]) -> f64 {
    let to_segment = |x: [f64; 2], w: &[[f64; 2]]| {
        let d = [w[1][0] - w[0][0], w[1][1] - w[0][1]];
        let v = [x[0] - w[0][0], x[1] - w[0][1]];
        let t = ((v[0] * d[0] + v[1] * d[1]) / (d[0] * d[0] + d[1] * d[1])).clamp(0.0, 1.0);
        (v[0] - t * d[0]).hypot(v[1] - t * d[1])
    };
    let one = |p: &[[f64; 2]], q: &[[f64; 2]]| {
        p.iter()
            .flat_map(|x| q.windows(2).map(|w| to_segment(*x, w)))
            .fold(f64::INFINITY, f64::min)
    };
    one(p, q).min(one(q, p))
}

#[test]
fn random_curve_pairs_agree_with_dense_sampling() {
    // Two closed curves each; a coarse tolerance makes every outcome occur.
    let mut seed = 99_u64;
    let mut rnd = move || {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((seed >> 33) as f64) / ((1_u64 << 31) as f64)
    };
    let options = ProfileOptions::with_relative_tolerance(1e-2);
    let mut counts = [0; 3];
    for _ in 0..120 {
        let mut s = Sketch::new();
        let mut blob = |s: &mut Sketch, x: f64| {
            let ring: Vec<_> = (0..5)
                .map(|i| {
                    let t = 2.0 * PI * f64::from(i) / 5.0;
                    let r = 1.5 + rnd();
                    pt(s, x + r * t.cos(), r * t.sin())
                })
                .collect();
            let closed: Vec<_> = ring.iter().chain(&ring[..1]).copied().collect();
            s.add_spline(SplineKind::Interpolated, &closed, false)
                .unwrap()
        };
        let a = blob(&mut s, 0.0);
        let b = blob(&mut s, 3.9);
        let traces = [a, b].map(|id| trace(&s.spline_curve(id).unwrap(), 400));
        let crossed = traces[0].windows(2).any(|p| {
            traces[1]
                .windows(2)
                .any(|q| crosses(&[p[0], p[1]], &[q[0], q[1]]))
        });
        let near = gap(&traces[0], &traces[1]);
        let extent = {
            let xs: Vec<f64> = s.points().map(|(_, p)| p.x).collect();
            let ys: Vec<f64> = s.points().map(|(_, p)| p.y).collect();
            let span = |v: &[f64]| {
                v.iter().copied().fold(f64::MIN, f64::max)
                    - v.iter().copied().fold(f64::MAX, f64::min)
            };
            span(&xs).max(span(&ys))
        };
        let tol = 1e-2 * extent;
        match s.profiles_with(&options) {
            Ok(p) => {
                counts[0] += 1;
                assert_eq!(p.len(), 2);
                assert!(!crossed && near > 0.999 * tol, "{near} {tol}");
            }
            Err(ProfileError::Crossing { .. }) => {
                counts[1] += 1;
                assert!(crossed);
            }
            Err(ProfileError::NearContact { .. }) => {
                counts[2] += 1;
                assert!(crossed || near < 1.6 * tol, "{near} {tol}");
            }
            Err(e) => panic!("{e:?}"),
        }
    }
    assert!(counts.iter().all(|&n| n >= 5), "{counts:?}");
}

#[test]
fn smooth_and_acute_junctions_are_clear_and_cusps_are_not() {
    // A spline leaves (0, 0) along `handle`, over a line along +x.
    let build = |handle: (f64, f64), back: bool| {
        let mut s = Sketch::new();
        let w = points(&mut s, &[(0.0, 0.0), (3.0, 3.0), (9.0, 6.0)]);
        let id = s.add_spline(SplineKind::Interpolated, &w, false).unwrap();
        let h = points(&mut s, &[handle]);
        s.set_spline_handles(id, Some(h[0]), None).unwrap();
        let x = if back { -9.0 } else { 12.0 };
        let q = points(&mut s, &[(x, 0.0), (x, 20.0), (9.0, 20.0)]);
        seg(&mut s, w[0], q[0]);
        seg(&mut s, q[0], q[1]);
        if back {
            seg(&mut s, q[1], q[2]);
            seg(&mut s, q[2], w[2]);
        } else {
            seg(&mut s, q[1], w[2]);
        }
        s.profiles()
    };
    // A smooth continuation, a corner, corners of a degree and of 1e-6.
    for (handle, back) in [
        ((1.0, 0.0), true),
        ((0.0, 1.0), false),
        ((1.0, 0.0175), false),
        ((1.0, 1e-6), false),
    ] {
        let got = build(handle, back);
        assert!(got.is_ok(), "{handle:?} {back}: {got:?}");
        assert!(shoelace(&got.unwrap()[0].outer) > 0.0);
    }
    // Tangent to the line it returns over: a cusp.
    let e = build((1.0, 0.0), false).unwrap_err();
    assert!(matches!(e, ProfileError::NearContact { .. }), "{e:?}");
}

#[test]
fn a_blended_top_keeps_its_names_and_tangency_over_edits() {
    use crate::{Constraint as K, ExtendedConstraint as X, SolveOptions, SolveStatus};
    // Two walls on a base, joined by a spline that leaves both smoothly.
    let mut s = Sketch::new();
    let p = points(
        &mut s,
        &[(0.0, 0.0), (20.0, 0.0), (20.0, 10.0), (0.0, 10.0)],
    );
    let base = seg(&mut s, p[0], p[1]);
    let right = seg(&mut s, p[1], p[2]);
    let left = seg(&mut s, p[3], p[0]);
    let top = pt(&mut s, 10.0, 15.0);
    let h = points(&mut s, &[(20.0, 14.0), (0.0, 14.0)]);
    let dome = s
        .add_spline(SplineKind::Interpolated, &[p[2], top, p[3]], false)
        .unwrap();
    s.set_spline_handles(dome, Some(h[0]), Some(h[1])).unwrap();
    s.fix_point(p[0]).unwrap();
    let mut k = |c: K| s.add_constraint(c).unwrap();
    k(K::Horizontal { line: base });
    k(K::Vertical { line: right });
    k(K::Vertical { line: left });
    k(K::EqualLength { a: left, b: right });
    let (a, b, value) = (p[1], p[0], -20.0);
    let wide = k(K::HorizontalDistance { a, b, value });
    let high = k(K::Length {
        line: right,
        value: 10.0,
    });
    // The crown over the middle, the handles as long as the walls' rise.
    k(K::HorizontalDistance {
        a: p[0],
        b: top,
        value: 10.0,
    });
    k(K::VerticalDistance {
        a: p[0],
        b: top,
        value: 15.0,
    });
    for (a, b) in [(p[2], h[0]), (p[3], h[1])] {
        k(K::Distance { a, b, value: 4.0 });
    }
    for (point, wall) in [(p[2], right), (p[3], left)] {
        let (a, b) = (S::Line(wall), S::Spline(dome));
        s.add_extended_constraint(X::TangentAt { point, a, b })
            .unwrap();
    }
    for (w, t) in [(20.0, 10.0), (12.0, 10.0), (60.0, 3.0), (25.0, 14.0)] {
        s.set_dimension(wide, -w).unwrap();
        s.set_dimension(high, t).unwrap();
        let r = s.solve(&SolveOptions::default());
        assert_eq!(r.status, SolveStatus::Solved, "{r:?}");
        assert_eq!(r.diagnostics.unwrap().dof, 0);
        let profile = only(&s);
        let sources: Vec<S> = profile.outer.segments.iter().map(|g| g.source()).collect();
        assert_eq!(
            sources,
            [
                S::Line(base),
                S::Line(right),
                S::Spline(dome),
                S::Line(left)
            ]
        );
        let ProfileSegment::Spline { curve, .. } = &profile.outer.segments[2] else {
            panic!("{profile:?}");
        };
        let end = *curve.breaks.last().unwrap();
        let (up, down) = (curve.derivative(0.0), curve.derivative(end));
        assert!(up[1] > 0.0 && up[0].abs() < 1e-7 * up[1], "{up:?}");
        assert!(down[1] < 0.0 && down[0].abs() < -1e-7 * down[1], "{down:?}");
        assert!(shoelace(&profile.outer) > w * t);
    }
}
