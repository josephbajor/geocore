//! Driving dimensions and drags through wide ranges: the solution branch
//! of a large jump must be the one a sequence of small steps tracks.
//! Oracles are closed-form mechanism positions with the branch fixed by an
//! orientation sign that is invariant along the motion.

#![allow(clippy::disallowed_methods)] // test oracles use platform libm

use super::{bits, close, pt, seg, xy};
use crate::{
    Constraint, ConstraintId, ConstraintStatus, CurveId, ExtendedConstraint as X, LineSide,
    PointId, ProfileSegment, Sketch, SolveOptions, SolveStatus,
};

const TOL: f64 = 1e-8;

fn solve(s: &mut Sketch) -> crate::SolveReport {
    let r = s.solve(&SolveOptions::default());
    assert_eq!(r.status, SolveStatus::Solved, "{r:?}");
    r
}

fn cross(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

/// Four-bar: ground A(0,0)-D(4,0), crank AB = 1.5 at angle `theta`,
/// coupler BC = 4, rocker DC = 3 (Grashof crank-rocker: |BD| stays in
/// [2.5, 5.5], never 1 or 7, so C never crosses the line BD).
struct FourBar {
    s: Sketch,
    b: PointId,
    c: PointId,
    angle: ConstraintId,
    coupler: ConstraintId,
}

fn four_bar(theta: f64) -> FourBar {
    let mut s = Sketch::new();
    let a = pt(&mut s, 0.0, 0.0);
    let d = pt(&mut s, 4.0, 0.0);
    s.fix_point(a).unwrap();
    s.fix_point(d).unwrap();
    let b = pt(&mut s, 1.5 * theta.cos() + 0.1, 1.5 * theta.sin() - 0.1);
    let c = upper(theta);
    let c = pt(&mut s, c[0] + 0.2, c[1] - 0.1);
    let ground = seg(&mut s, a, d);
    let crank = seg(&mut s, a, b);
    let coupler_line = seg(&mut s, b, c);
    let rocker = seg(&mut s, d, c);
    for (line, value) in [(crank, 1.5), (rocker, 3.0)] {
        s.add_constraint(Constraint::Length { line, value })
            .unwrap();
    }
    let coupler = s
        .add_constraint(Constraint::Length {
            line: coupler_line,
            value: 4.0,
        })
        .unwrap();
    let angle = s
        .add_constraint(Constraint::Angle {
            a: ground,
            b: crank,
            value: theta,
        })
        .unwrap();
    FourBar {
        s,
        b,
        c,
        angle,
        coupler,
    }
}

/// The coupler joint on the side `cross(D - B, C - B) > 0`.
fn upper(theta: f64) -> [f64; 2] {
    let b = [1.5 * theta.cos(), 1.5 * theta.sin()];
    let bd = [4.0 - b[0], -b[1]];
    let dist = bd[0].hypot(bd[1]);
    let u = [bd[0] / dist, bd[1] / dist];
    let along = (dist * dist + 16.0 - 9.0) / (2.0 * dist);
    let h = (16.0 - along * along).sqrt();
    [
        b[0] + along * u[0] - h * u[1],
        b[1] + along * u[1] + h * u[0],
    ]
}

#[test]
fn four_bar_crank_jumps_track_the_assembly_branch() {
    let mut m = four_bar(30.0_f64.to_radians());
    solve(&mut m.s);
    assert!(close(xy(&m.s, m.c), upper(30.0_f64.to_radians()), TOL));
    // Large jumps, each checked against the closed-form branch.
    let mut substeps = 0;
    for deg in [150.0_f64, 300.0, 10.0, 200.0] {
        let theta = deg.to_radians();
        m.s.set_dimension(m.angle, theta).unwrap();
        let r = solve(&mut m.s);
        substeps = substeps.max(r.substeps);
        assert!(
            close(xy(&m.s, m.c), upper(theta), TOL),
            "{deg}: {:?} vs {:?}",
            xy(&m.s, m.c),
            upper(theta)
        );
        let (b, c) = (xy(&m.s, m.b), xy(&m.s, m.c));
        assert!(cross([4.0 - b[0], -b[1]], [c[0] - b[0], c[1] - b[1]]) > 0.0);
    }
    assert!(substeps > 1, "the jumps needed continuation");
    // One jump equals a sequence of one-degree steps.
    let mut stepped = four_bar(30.0_f64.to_radians());
    solve(&mut stepped.s);
    for deg in 31..=150 {
        stepped
            .s
            .set_dimension(stepped.angle, f64::from(deg).to_radians())
            .unwrap();
        solve(&mut stepped.s);
    }
    let mut jumped = four_bar(30.0_f64.to_radians());
    solve(&mut jumped.s);
    jumped
        .s
        .set_dimension(jumped.angle, 150.0_f64.to_radians())
        .unwrap();
    solve(&mut jumped.s);
    for p in [jumped.b, jumped.c] {
        assert!(close(xy(&jumped.s, p), xy(&stepped.s, p), 1e-9));
    }
}

#[test]
fn impossible_dimension_fails_typed_and_leaves_the_sketch_unchanged() {
    let mut m = four_bar(60.0_f64.to_radians());
    solve(&mut m.s);
    // A coupler of 0.2 cannot reach: |BD| = 3.5 at 60 deg > 0.2 + 3.
    m.s.set_dimension(m.coupler, 0.2).unwrap();
    let before = bits(&m.s);
    let r = m.s.solve(&SolveOptions::default());
    assert!(matches!(r.status, SolveStatus::NotConverged { .. }));
    assert_eq!(bits(&m.s), before);
    let d = r.diagnostics.clone().unwrap();
    assert!(
        !d.conflicting.is_empty() || !d.unsatisfied.is_empty(),
        "{r:?}"
    );
}

#[test]
fn drag_far_across_keeps_the_coupler_branch() {
    // Without the crank angle, drag B toward a far target behind A: B ends
    // on the crank circle in the target's direction, C on the same branch.
    let mut m = four_bar(60.0_f64.to_radians());
    m.s.remove_constraint(m.angle).unwrap();
    solve(&mut m.s);
    let r = m.s.drag(m.b, -3.0, -3.0, &SolveOptions::default()).unwrap();
    assert_eq!(r.status, SolveStatus::Solved, "{r:?}");
    let theta = 225.0_f64.to_radians();
    assert!(
        close(xy(&m.s, m.b), [1.5 * theta.cos(), 1.5 * theta.sin()], 1e-6),
        "{:?}",
        xy(&m.s, m.b)
    );
    let b = xy(&m.s, m.b);
    let c = xy(&m.s, m.c);
    assert!(cross([4.0 - b[0], -b[1]], [c[0] - b[0], c[1] - b[1]]) > 0.0);
    // The rocker and coupler lengths hold by direct evaluation.
    assert!(((c[0] - 4.0).hypot(c[1]) - 3.0).abs() <= TOL);
    assert!(((c[0] - b[0]).hypot(c[1] - b[1]) - 4.0).abs() <= TOL);
}

#[test]
fn slider_crank_sweeps_keep_the_slider_side() {
    // Crank 1 about A, rod 3, slider on the x axis right of the crank:
    // x_C = cos t + sqrt(9 - sin^2 t).
    let mut s = Sketch::new();
    let a = pt(&mut s, 0.0, 0.0);
    let g = pt(&mut s, 5.0, 0.0);
    s.fix_point(a).unwrap();
    s.fix_point(g).unwrap();
    let t0 = 20.0_f64.to_radians();
    let b = pt(&mut s, t0.cos(), t0.sin());
    let c = pt(&mut s, 3.8, 0.1);
    let ground = seg(&mut s, a, g);
    let crank = seg(&mut s, a, b);
    let rod = seg(&mut s, b, c);
    s.add_constraint(Constraint::Length {
        line: crank,
        value: 1.0,
    })
    .unwrap();
    s.add_constraint(Constraint::Length {
        line: rod,
        value: 3.0,
    })
    .unwrap();
    s.add_constraint(Constraint::PointOnLine {
        point: c,
        line: ground,
    })
    .unwrap();
    let angle = s
        .add_constraint(Constraint::Angle {
            a: ground,
            b: crank,
            value: t0,
        })
        .unwrap();
    for deg in [20.0_f64, 179.0, 340.0, 90.0, 260.0] {
        let t = deg.to_radians();
        s.set_dimension(angle, t).unwrap();
        let r = solve(&mut s);
        assert_eq!(
            r.diagnostics.unwrap().status,
            ConstraintStatus::FullyConstrained
        );
        let expected = t.cos() + (9.0 - t.sin() * t.sin()).sqrt();
        assert!(
            close(xy(&s, c), [expected, 0.0], TOL),
            "{deg}: {:?}",
            xy(&s, c)
        );
    }
}

/// Signed area of a profile loop from its segments, independently: chord
/// shoelace plus `±(r²/2)(θ - sin θ)` per arc, `θ` from the endpoints.
fn loop_area(segments: &[ProfileSegment]) -> f64 {
    let mut area = 0.0;
    for seg in segments {
        match *seg {
            ProfileSegment::Line { start, end, .. } => area += 0.5 * cross(start, end),
            ProfileSegment::Arc {
                start,
                end,
                center,
                radius,
                ccw,
                ..
            } => {
                area += 0.5 * cross(start, end);
                let (s0, e0) = if ccw { (start, end) } else { (end, start) };
                let u = [s0[0] - center[0], s0[1] - center[1]];
                let v = [e0[0] - center[0], e0[1] - center[1]];
                let mut theta = cross(u, v).atan2(u[0] * v[0] + u[1] * v[1]);
                if theta <= 0.0 {
                    theta += 2.0 * core::f64::consts::PI;
                }
                let lens = 0.5 * radius * radius * (theta - theta.sin());
                area += if ccw { lens } else { -lens };
            }
            ProfileSegment::Circle { radius, ccw, .. } => {
                let full = core::f64::consts::PI * radius * radius;
                area += if ccw { full } else { -full };
            }
            _ => unreachable!("line and arc profiles only"),
        }
    }
    area
}

#[test]
fn sided_tangent_slot_survives_length_jumps() {
    // Slot of radius 1 with side-aware tangencies at the shared endpoints;
    // the length jumps 4 -> 40 -> 0.5 -> 12.
    let r = 1.0;
    let mut s = Sketch::new();
    let c1 = pt(&mut s, 0.0, 0.0);
    s.fix_point(c1).unwrap();
    let c2 = pt(&mut s, 4.3, 0.2);
    let b1 = pt(&mut s, 0.1, -1.1);
    let b2 = pt(&mut s, 3.8, -0.9);
    let t2 = pt(&mut s, 4.2, 1.2);
    let t1 = pt(&mut s, -0.2, 0.9);
    let bottom = seg(&mut s, b1, b2);
    let right = CurveId::Arc(s.add_arc(c2, b2, t2, false).unwrap());
    let top = seg(&mut s, t2, t1);
    let left = CurveId::Arc(s.add_arc(c1, t1, b1, false).unwrap());
    s.add_constraint(Constraint::HorizontalPoints { a: c1, b: c2 })
        .unwrap();
    let len = s
        .add_constraint(Constraint::Distance {
            a: c1,
            b: c2,
            value: 4.0,
        })
        .unwrap();
    s.add_constraint(Constraint::Radius {
        curve: left,
        value: r,
    })
    .unwrap();
    s.add_constraint(Constraint::EqualRadius { a: left, b: right })
        .unwrap();
    for line in [bottom, top] {
        for curve in [left, right] {
            // Both centers lie left of the bottom (+x) and the top (-x).
            s.add_extended_constraint(X::TangentLineCurveSided {
                line,
                curve,
                side: LineSide::Left,
            })
            .unwrap();
        }
    }
    for l in [4.0, 40.0, 0.5, 12.0] {
        s.set_dimension(len, l).unwrap();
        let rep = solve(&mut s);
        assert_eq!(
            rep.diagnostics.unwrap().status,
            ConstraintStatus::FullyConstrained
        );
        for (p, e) in [
            (c2, [l, 0.0]),
            (b1, [0.0, -r]),
            (b2, [l, -r]),
            (t2, [l, r]),
            (t1, [0.0, r]),
        ] {
            assert!(close(xy(&s, p), e, TOL), "{l}: {:?} vs {e:?}", xy(&s, p));
        }
        let profiles = s.profiles().unwrap();
        assert_eq!(profiles.len(), 1);
        let area = loop_area(&profiles[0].outer.segments);
        let expected = core::f64::consts::PI * r * r + 2.0 * r * l;
        assert!(
            (area - expected).abs() <= 1e-8 * expected,
            "{area} vs {expected}"
        );
    }
}

/// Fully dimensioned L bracket with a tangent inner fillet and a hole, at
/// length scale `k`. Returns the sketch, its points in loop order (P1..P6,
/// fillet center, hole center), and the width dimension.
fn bracket(k: f64) -> (Sketch, Vec<PointId>, ConstraintId) {
    let (w, h, t, rf) = (10.0 * k, 8.0 * k, 2.0 * k, 1.0 * k);
    let mut s = Sketch::new();
    let p0 = pt(&mut s, 0.0, 0.0);
    s.fix_point(p0).unwrap();
    let guess = |x: f64, y: f64| (x * k, y * k);
    let raw = [
        guess(10.4, 0.3),
        guess(9.7, 2.3),
        guess(3.2, 1.8),
        guess(1.8, 3.3),
        guess(2.3, 7.6),
        guess(-0.2, 8.3),
        guess(3.1, 2.8),
        guess(5.5, 1.2),
    ];
    let p: Vec<PointId> = raw.iter().map(|&(x, y)| pt(&mut s, x, y)).collect();
    let (p1, p2, p3, p4, p5, p6, fc, hc) = (p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7]);
    let l01 = seg(&mut s, p0, p1);
    let l12 = seg(&mut s, p1, p2);
    let l23 = seg(&mut s, p2, p3);
    let fillet = CurveId::Arc(s.add_arc(fc, p4, p3, false).unwrap());
    let l45 = seg(&mut s, p4, p5);
    let l56 = seg(&mut s, p5, p6);
    let l60 = seg(&mut s, p6, p0);
    let hole = CurveId::Circle(s.add_circle(hc, 0.6 * k, false).unwrap());
    use Constraint as K;
    for c in [
        K::Horizontal { line: l01 },
        K::Vertical { line: l12 },
        K::Horizontal { line: l23 },
        K::Vertical { line: l45 },
        K::Horizontal { line: l56 },
        K::Vertical { line: l60 },
        K::Length {
            line: l12,
            value: t,
        },
        K::Length {
            line: l56,
            value: t,
        },
        K::Length {
            line: l60,
            value: h,
        },
        K::Radius {
            curve: fillet,
            value: rf,
        },
        K::HorizontalDistance {
            a: p0,
            b: hc,
            value: 6.0 * k,
        },
        K::VerticalDistance {
            a: p0,
            b: hc,
            value: t / 2.0,
        },
        K::Diameter {
            curve: hole,
            value: 1.0 * k,
        },
    ] {
        s.add_constraint(c).unwrap();
    }
    let width = s
        .add_constraint(K::Length {
            line: l01,
            value: w,
        })
        .unwrap();
    for line in [l23, l45] {
        s.add_extended_constraint(X::TangentLineCurveSided {
            line,
            curve: fillet,
            side: LineSide::Right,
        })
        .unwrap();
    }
    (s, p, width)
}

fn bracket_expected(w: f64, k: f64) -> Vec<[f64; 2]> {
    let (h, t, rf) = (8.0, 2.0, 1.0);
    [
        [w, 0.0],
        [w, t],
        [t + rf, t],
        [t, t + rf],
        [t, h],
        [0.0, h],
        [t + rf, t + rf],
        [6.0, t / 2.0],
    ]
    .iter()
    .map(|q| [q[0] * k, q[1] * k])
    .collect()
}

#[test]
fn bracket_solves_identically_at_every_scale_and_through_width_jumps() {
    let mut reference: Option<(usize, usize)> = None;
    for k in [1e-3, 1.0, 1e3] {
        let (mut s, p, width) = bracket(k);
        let r = solve(&mut s);
        let d = r.diagnostics.clone().unwrap();
        assert_eq!(
            d.status,
            ConstraintStatus::FullyConstrained,
            "k = {k}: {d:?}"
        );
        for (&q, e) in p.iter().zip(bracket_expected(10.0, k)) {
            assert!(
                close(xy(&s, q), e, TOL * k),
                "k = {k}: {:?} vs {e:?}",
                xy(&s, q)
            );
        }
        // Scale-relative convergence: the same work at every scale.
        let work = (r.iterations, r.substeps);
        match reference {
            None => reference = Some(work),
            Some(w) => assert_eq!(work, w, "k = {k}"),
        }
        for w in [60.0, 3.5, 25.0] {
            s.set_dimension(width, w * k).unwrap();
            solve(&mut s);
            for (&q, e) in p.iter().zip(bracket_expected(w, k)) {
                assert!(close(xy(&s, q), e, TOL * k), "k = {k}, w = {w}");
            }
        }
        assert_eq!(s.profiles().unwrap()[0].holes.len(), 1);
    }
}
