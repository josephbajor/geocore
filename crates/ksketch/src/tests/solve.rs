//! Closed-form solves, minimal movement, dragging, failure atomicity, and
//! determinism.

#![allow(clippy::disallowed_methods)] // test oracles use platform libm

use super::{assert_solved, bits, close, pt, seg, solve, xy};
use crate::{
    Constraint, ConstraintStatus, CurveId, Sketch, SolveOptions, SolveStatus, TangencyKind,
};

const TOL: f64 = 1e-9;

#[test]
fn triangle_from_three_sides_matches_law_of_cosines() {
    // (a = |p1 p2|, b = |p2 p0|, c = |p0 p1|)
    for (a, b, c) in [
        (5.0, 6.0, 7.0),
        (3.0, 4.0, 5.0),
        (2.0, 2.0, 3.5),
        (10.0, 7.0, 4.0),
    ] {
        let mut s = Sketch::new();
        let p0 = pt(&mut s, 0.0, 0.0);
        let p1 = pt(&mut s, c * 0.9, 0.3);
        let p2 = pt(&mut s, c * 0.4, b * 0.7);
        let base = seg(&mut s, p0, p1);
        s.fix_point(p0).unwrap();
        s.add_constraint(Constraint::Horizontal { line: base })
            .unwrap();
        s.add_constraint(Constraint::Distance {
            a: p1,
            b: p2,
            value: a,
        })
        .unwrap();
        s.add_constraint(Constraint::Distance {
            a: p2,
            b: p0,
            value: b,
        })
        .unwrap();
        s.add_constraint(Constraint::Distance {
            a: p0,
            b: p1,
            value: c,
        })
        .unwrap();
        let r = assert_solved(&mut s);
        assert_eq!(
            r.diagnostics.unwrap().status,
            ConstraintStatus::FullyConstrained
        );
        let cos_a0 = (b * b + c * c - a * a) / (2.0 * b * c);
        let expected = [b * cos_a0, b * (1.0 - cos_a0 * cos_a0).sqrt()];
        assert!(close(xy(&s, p1), [c, 0.0], TOL));
        assert!(
            close(xy(&s, p2), expected, TOL),
            "{:?} vs {expected:?}",
            xy(&s, p2)
        );
        // Angle at p1 by the law of cosines vs the solved geometry.
        let (q1, q2) = (xy(&s, p1), xy(&s, p2));
        let u = [-q1[0], -q1[1]];
        let v = [q2[0] - q1[0], q2[1] - q1[1]];
        let cos_solved = (u[0] * v[0] + u[1] * v[1]) / (c * a);
        assert!((cos_solved - (a * a + c * c - b * b) / (2.0 * a * c)).abs() <= TOL);
    }
}

fn rectangle(
    w: f64,
    h: f64,
) -> (
    Sketch,
    Vec<crate::PointId>,
    Vec<crate::LineId>,
    Vec<crate::ConstraintId>,
) {
    let mut s = Sketch::new();
    let p: Vec<_> = [
        (0.0, 0.0),
        (w * 1.1, 0.2),
        (w * 0.9, h * 1.3),
        (-0.1, h * 0.8),
    ]
    .iter()
    .map(|&(x, y)| pt(&mut s, x, y))
    .collect();
    let l: Vec<_> = (0..4).map(|i| seg(&mut s, p[i], p[(i + 1) % 4])).collect();
    s.fix_point(p[0]).unwrap();
    for (i, &line) in l.iter().enumerate() {
        let c = if i % 2 == 0 {
            Constraint::Horizontal { line }
        } else {
            Constraint::Vertical { line }
        };
        s.add_constraint(c).unwrap();
    }
    let dims = vec![
        s.add_constraint(Constraint::Length {
            line: l[0],
            value: w,
        })
        .unwrap(),
        s.add_constraint(Constraint::Length {
            line: l[1],
            value: h,
        })
        .unwrap(),
    ];
    (s, p, l, dims)
}

#[test]
fn rectangle_corners_are_exact_and_fully_constrained() {
    let (mut s, p, _, dims) = rectangle(4.0, 2.5);
    let r = assert_solved(&mut s);
    let d = r.diagnostics.unwrap();
    assert_eq!((d.unknowns, d.dof), (8, 0));
    assert_eq!(d.status, ConstraintStatus::FullyConstrained);
    let expected = [[0.0, 0.0], [4.0, 0.0], [4.0, 2.5], [0.0, 2.5]];
    for (&q, e) in p.iter().zip(expected) {
        assert!(close(xy(&s, q), e, TOL));
    }
    // Incremental dimension edits keep the corners exact.
    s.set_dimension(dims[0], 7.0).unwrap();
    s.set_dimension(dims[1], 1.0).unwrap();
    assert_solved(&mut s);
    assert!(close(xy(&s, p[2]), [7.0, 1.0], TOL));
}

#[test]
fn line_tangent_to_circle_from_external_point() {
    // Circle r = 2 at the origin; tangent from P = (5, 0) touches at
    // (r^2 / d, r sqrt(d^2 - r^2) / d).
    let mut s = Sketch::new();
    let c = pt(&mut s, 0.0, 0.0);
    let p = pt(&mut s, 5.0, 0.0);
    let t = pt(&mut s, 1.0, 1.5);
    let circle = CurveId::Circle(s.add_circle(c, 1.7, false).unwrap());
    let line = seg(&mut s, p, t);
    s.fix_point(c).unwrap();
    s.fix_point(p).unwrap();
    s.add_constraint(Constraint::Radius {
        curve: circle,
        value: 2.0,
    })
    .unwrap();
    s.add_constraint(Constraint::PointOnCurve {
        point: t,
        curve: circle,
    })
    .unwrap();
    s.add_constraint(Constraint::TangentLineCurve {
        line,
        curve: circle,
    })
    .unwrap();
    let r = assert_solved(&mut s);
    assert_eq!(r.diagnostics.unwrap().dof, 0);
    let expected = [0.8, 2.0 * 21.0_f64.sqrt() / 5.0];
    assert!(close(xy(&s, t), expected, TOL), "{:?}", xy(&s, t));
}

#[test]
fn tangent_circles_external_and_internal() {
    // (r2, kind, start x, expected center x)
    let cases = [
        (2.0, TangencyKind::External, 3.4, 3.0),
        (0.4, TangencyKind::Internal, 0.5, 0.6),
        (2.5, TangencyKind::Internal, -1.2, -1.5),
    ];
    for (r2, kind, x0, expected) in cases {
        let mut s = Sketch::new();
        let c1 = pt(&mut s, 0.0, 0.0);
        let c2 = pt(&mut s, x0, 0.1);
        let k1 = CurveId::Circle(s.add_circle(c1, 1.0, false).unwrap());
        let k2 = CurveId::Circle(s.add_circle(c2, r2, false).unwrap());
        s.fix_point(c1).unwrap();
        s.add_constraint(Constraint::Radius {
            curve: k1,
            value: 1.0,
        })
        .unwrap();
        s.add_constraint(Constraint::Radius {
            curve: k2,
            value: r2,
        })
        .unwrap();
        s.add_constraint(Constraint::HorizontalPoints { a: c1, b: c2 })
            .unwrap();
        s.add_constraint(Constraint::TangentCurves { a: k1, b: k2, kind })
            .unwrap();
        let r = assert_solved(&mut s);
        assert_eq!(r.diagnostics.unwrap().dof, 0, "{kind:?}");
        assert!(
            close(xy(&s, c2), [expected, 0.0], TOL),
            "{kind:?}: {:?}",
            xy(&s, c2)
        );
    }
}

/// Slot: centers (0,0) and (len,0); bottom line, right arc, top line, left
/// arc, all tangent, sharing endpoint ids.
pub(crate) fn slot(len: f64, r: f64) -> (Sketch, Vec<crate::PointId>) {
    let mut s = Sketch::new();
    let c1 = pt(&mut s, 0.1, -0.1);
    let c2 = pt(&mut s, len * 1.2, 0.2);
    let b1 = pt(&mut s, 0.2, -r * 1.2);
    let b2 = pt(&mut s, len * 0.9, -r * 0.8);
    let t2 = pt(&mut s, len * 1.1, r * 1.1);
    let t1 = pt(&mut s, -0.2, r * 0.9);
    let bottom = seg(&mut s, b1, b2);
    let right = CurveId::Arc(s.add_arc(c2, b2, t2, false).unwrap());
    let top = seg(&mut s, t2, t1);
    let left = CurveId::Arc(s.add_arc(c1, t1, b1, false).unwrap());
    s.add_constraint(Constraint::Fix {
        point: c1,
        x: 0.0,
        y: 0.0,
    })
    .unwrap();
    s.add_constraint(Constraint::HorizontalPoints { a: c1, b: c2 })
        .unwrap();
    s.add_constraint(Constraint::Distance {
        a: c1,
        b: c2,
        value: len,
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
            s.add_constraint(Constraint::TangentLineCurve { line, curve })
                .unwrap();
        }
    }
    (s, vec![c1, c2, b1, b2, t2, t1])
}

#[test]
fn slot_with_radius_and_length_dimensions() {
    let (mut s, p) = slot(6.0, 1.5);
    let r = assert_solved(&mut s);
    let d = r.diagnostics.unwrap();
    assert_eq!((d.unknowns, d.dof), (12, 0));
    assert_eq!(d.status, ConstraintStatus::FullyConstrained);
    let expected = [
        [0.0, 0.0],
        [6.0, 0.0],
        [0.0, -1.5],
        [6.0, -1.5],
        [6.0, 1.5],
        [0.0, 1.5],
    ];
    for (&q, e) in p.iter().zip(expected) {
        assert!(close(xy(&s, q), e, TOL), "{:?} vs {e:?}", xy(&s, q));
    }
}

#[test]
fn symmetric_point_is_the_reflection() {
    let mut s = Sketch::new();
    let a0 = pt(&mut s, 0.0, 0.0);
    let a1 = pt(&mut s, 1.0, 1.0);
    let axis = seg(&mut s, a0, a1);
    let p = pt(&mut s, 2.0, 0.5);
    let q = pt(&mut s, 0.1, 1.8);
    for id in [a0, a1, p] {
        s.fix_point(id).unwrap();
    }
    s.add_constraint(Constraint::Symmetric { a: p, b: q, axis })
        .unwrap();
    let r = assert_solved(&mut s);
    assert_eq!(r.diagnostics.unwrap().dof, 0);
    assert!(close(xy(&s, q), [0.5, 2.0], TOL));
}

#[test]
fn angle_dimension_across_the_range() {
    use core::f64::consts::PI;
    for theta in [
        0.0,
        1e-7,
        0.5,
        PI / 2.0,
        2.5,
        PI - 1e-6,
        PI,
        -1.0,
        -PI + 1e-3,
    ] {
        let mut s = Sketch::new();
        let o = pt(&mut s, 0.0, 0.0);
        let x = pt(&mut s, 1.0, 0.0);
        let start = theta - 0.3;
        let e = pt(&mut s, 1.2 * start.cos(), 1.2 * start.sin());
        let l1 = seg(&mut s, o, x);
        let l2 = seg(&mut s, o, e);
        s.fix_point(o).unwrap();
        s.fix_point(x).unwrap();
        s.add_constraint(Constraint::Length {
            line: l2,
            value: 1.0,
        })
        .unwrap();
        s.add_constraint(Constraint::Angle {
            a: l1,
            b: l2,
            value: theta,
        })
        .unwrap();
        let r = assert_solved(&mut s);
        assert_eq!(r.diagnostics.unwrap().dof, 0, "theta {theta}");
        let expected = [theta.cos(), theta.sin()];
        assert!(
            close(xy(&s, e), expected, 1e-8),
            "theta {theta}: {:?}",
            xy(&s, e)
        );
    }
}

#[test]
fn length_edit_moves_only_along_the_null_space_minimum() {
    // Fixed start, free end, length 5 -> 10: the minimum-norm move keeps
    // the direction, and an unrelated segment does not move at all.
    let mut s = Sketch::new();
    let o = pt(&mut s, 0.0, 0.0);
    let e = pt(&mut s, 3.0, 4.0);
    let line = seg(&mut s, o, e);
    let u0 = pt(&mut s, 10.0, 10.0);
    let u1 = pt(&mut s, 12.0, 13.0);
    let other = seg(&mut s, u0, u1);
    s.fix_point(o).unwrap();
    let len = s
        .add_constraint(Constraint::Length { line, value: 5.0 })
        .unwrap();
    s.add_constraint(Constraint::Length {
        line: other,
        value: 13.0_f64.sqrt(),
    })
    .unwrap();
    assert_solved(&mut s);
    let before = [xy(&s, u0), xy(&s, u1)];
    s.set_dimension(len, 10.0).unwrap();
    assert_solved(&mut s);
    assert!(close(xy(&s, e), [6.0, 8.0], TOL), "{:?}", xy(&s, e));
    assert_eq!([xy(&s, u0), xy(&s, u1)], before);
}

#[test]
fn drag_projects_onto_the_constraint_set() {
    let mut s = Sketch::new();
    let c = pt(&mut s, 0.0, 0.0);
    let on = pt(&mut s, 0.0, 2.0);
    let circle = CurveId::Circle(s.add_circle(c, 2.0, false).unwrap());
    s.fix_point(c).unwrap();
    s.add_constraint(Constraint::Radius {
        curve: circle,
        value: 2.0,
    })
    .unwrap();
    s.add_constraint(Constraint::PointOnCurve {
        point: on,
        curve: circle,
    })
    .unwrap();
    let free0 = pt(&mut s, 5.0, 5.0);
    let free1 = pt(&mut s, 6.0, 5.0);
    seg(&mut s, free0, free1);
    let opts = SolveOptions::default();
    // Dragging a constrained point lands on the circle toward the target.
    let r = s.drag(on, 3.0, 4.0, &opts).unwrap();
    assert_eq!(r.status, SolveStatus::Solved);
    assert!(close(xy(&s, on), [1.2, 1.6], TOL), "{:?}", xy(&s, on));
    // Dragging an unconstrained point reaches the target exactly and moves
    // nothing else.
    let before = xy(&s, free1);
    s.drag(free0, -1.0, 7.0, &opts).unwrap();
    assert_eq!(xy(&s, free0), [-1.0, 7.0]);
    assert_eq!(xy(&s, free1), before);
    assert!(s.drag(on, f64::NAN, 0.0, &opts).is_err());
}

#[test]
fn drag_prefers_moving_other_geometry() {
    // A segment of fixed length with both ends free: dragging one end keeps
    // it at the target and drags the other end along.
    let mut s = Sketch::new();
    let a = pt(&mut s, 0.0, 0.0);
    let b = pt(&mut s, 2.0, 0.0);
    let line = seg(&mut s, a, b);
    s.add_constraint(Constraint::Length { line, value: 2.0 })
        .unwrap();
    s.add_constraint(Constraint::Horizontal { line }).unwrap();
    let r = s.drag(b, 5.0, 0.0, &SolveOptions::default()).unwrap();
    assert_eq!(r.status, SolveStatus::Solved);
    let (qa, qb) = (xy(&s, a), xy(&s, b));
    assert!(
        (qb[0] - 5.0).abs() < 0.01 && (qa[0] - 3.0).abs() < 0.01,
        "{qa:?} {qb:?}"
    );
    assert!(((qb[0] - qa[0]) - 2.0).abs() <= TOL);
}

#[test]
fn unsolvable_sketch_leaves_coordinates_bit_identical() {
    let mut s = Sketch::new();
    let a = pt(&mut s, 0.0, 0.0);
    let b = pt(&mut s, 1.0, 0.3);
    let line = seg(&mut s, a, b);
    s.add_constraint(Constraint::Length { line, value: 2.0 })
        .unwrap();
    s.add_constraint(Constraint::Length { line, value: 3.0 })
        .unwrap();
    let c = CurveId::Circle(s.add_circle(a, 1.0, false).unwrap());
    s.add_constraint(Constraint::Diameter {
        curve: c,
        value: 5.0,
    })
    .unwrap();
    let before = bits(&s);
    let r = solve(&mut s);
    assert!(
        matches!(r.status, SolveStatus::NotConverged { .. }),
        "{r:?}"
    );
    assert_eq!(bits(&s), before);
    assert!(r.max_residual > r.tolerance);
}

#[test]
fn solving_is_bit_deterministic_and_survives_snapshot_rebuild() {
    let (s0, _) = slot(4.0, 0.75);
    let mut a = s0.clone();
    let mut b = s0.clone();
    let mut c = Sketch::from_snapshot(&s0.snapshot()).unwrap();
    assert_eq!(c, s0);
    let (ra, rb, rc) = (solve(&mut a), solve(&mut b), solve(&mut c));
    assert_eq!(ra.status, SolveStatus::Solved);
    assert_eq!(ra, rb);
    assert_eq!(ra, rc);
    assert_eq!(bits(&a), bits(&b));
    assert_eq!(bits(&a), bits(&c));
    assert_eq!(a.snapshot(), c.snapshot());
}

#[test]
fn already_satisfied_sketch_takes_no_steps_and_does_not_move() {
    let (mut s, _, _, _) = rectangle(3.0, 2.0);
    assert_solved(&mut s);
    let before = bits(&s);
    let r = assert_solved(&mut s);
    assert_eq!(r.iterations, 0);
    assert_eq!(bits(&s), before);
}

/// Fixed reference line from `a` to `b`.
fn fixed_line(s: &mut Sketch, a: (f64, f64), b: (f64, f64)) -> crate::LineId {
    let (p, q) = (pt(s, a.0, a.1), pt(s, b.0, b.1));
    s.fix_point(p).unwrap();
    s.fix_point(q).unwrap();
    seg(s, p, q)
}

#[test]
fn single_constraint_closed_forms() {
    // Each builder returns (probe point, expected position). Where the
    // constraint is linear in the free point, the minimum-norm solution is
    // the orthogonal projection of the start onto the constraint set.
    type Build = fn(&mut Sketch) -> (crate::PointId, [f64; 2]);
    let cases: [(&str, Build); 12] = [
        ("coincident meets at midpoint", |s| {
            let (a, b) = (pt(s, 0.0, 0.0), pt(s, 2.0, 4.0));
            s.add_constraint(Constraint::Coincident { a, b }).unwrap();
            (a, [1.0, 2.0])
        }),
        ("midpoint", |s| {
            let line = fixed_line(s, (0.0, 0.0), (4.0, 2.0));
            let p = pt(s, 5.0, -1.0);
            s.add_constraint(Constraint::Midpoint { point: p, line })
                .unwrap();
            (p, [2.0, 1.0])
        }),
        ("point on line projects", |s| {
            let line = fixed_line(s, (0.0, 0.0), (2.0, 2.0));
            let p = pt(s, 1.0, 2.0);
            s.add_constraint(Constraint::PointOnLine { point: p, line })
                .unwrap();
            (p, [1.5, 1.5])
        }),
        ("collinear projects", |s| {
            let a = fixed_line(s, (0.0, 0.0), (1.0, 0.0));
            let (p, q) = (pt(s, 2.0, 0.5), pt(s, 3.0, -0.4));
            let b = seg(s, p, q);
            s.add_constraint(Constraint::Collinear { a, b }).unwrap();
            (q, [3.0, 0.0])
        }),
        ("distance to line", |s| {
            let line = fixed_line(s, (0.0, 0.0), (5.0, 0.0));
            let p = pt(s, 1.0, 3.0);
            s.add_constraint(Constraint::DistancePointLine {
                point: p,
                line,
                value: 1.0,
            })
            .unwrap();
            (p, [1.0, 1.0])
        }),
        ("signed horizontal distance never flips", |s| {
            let (a, b) = (pt(s, 0.0, 0.0), pt(s, 1.0, 1.0));
            s.fix_point(a).unwrap();
            s.add_constraint(Constraint::HorizontalDistance { a, b, value: -3.0 })
                .unwrap();
            (b, [-3.0, 1.0])
        }),
        ("signed vertical distance", |s| {
            let (a, b) = (pt(s, 0.0, 0.0), pt(s, 1.0, 1.0));
            s.fix_point(a).unwrap();
            s.add_constraint(Constraint::VerticalDistance { a, b, value: -2.0 })
                .unwrap();
            (b, [1.0, -2.0])
        }),
        ("equal length", |s| {
            let a = fixed_line(s, (0.0, 0.0), (2.0, 0.0));
            let (p, q) = (pt(s, 0.0, 5.0), pt(s, 3.0, 5.0));
            s.fix_point(p).unwrap();
            let b = seg(s, p, q);
            s.add_constraint(Constraint::EqualLength { a, b }).unwrap();
            (q, [2.0, 5.0])
        }),
        ("perpendicular with length", |s| {
            let a = fixed_line(s, (0.0, 0.0), (1.0, 0.0));
            let (p, q) = (pt(s, 0.0, 0.0), pt(s, 0.3, 1.2));
            s.fix_point(p).unwrap();
            let b = seg(s, p, q);
            s.add_constraint(Constraint::Perpendicular { a, b })
                .unwrap();
            s.add_constraint(Constraint::Length {
                line: b,
                value: 2.0_f64.sqrt(),
            })
            .unwrap();
            (q, [0.0, 2.0_f64.sqrt()])
        }),
        ("parallel with length", |s| {
            let a = fixed_line(s, (0.0, 0.0), (1.0, 1.0));
            let (p, q) = (pt(s, 3.0, 0.0), pt(s, 4.2, 0.8));
            s.fix_point(p).unwrap();
            let b = seg(s, p, q);
            s.add_constraint(Constraint::Parallel { a, b }).unwrap();
            s.add_constraint(Constraint::Length {
                line: b,
                value: 2.0_f64.sqrt(),
            })
            .unwrap();
            (q, [4.0, 1.0])
        }),
        ("concentric", |s| {
            let c1 = pt(s, 1.0, 2.0);
            s.fix_point(c1).unwrap();
            let c2 = pt(s, 1.5, 1.0);
            let k1 = CurveId::Circle(s.add_circle(c1, 1.0, false).unwrap());
            let k2 = CurveId::Circle(s.add_circle(c2, 2.0, false).unwrap());
            s.add_constraint(Constraint::Concentric { a: k1, b: k2 })
                .unwrap();
            (c2, [1.0, 2.0])
        }),
        ("point on arc carrier", |s| {
            let (c, a, b) = (pt(s, 0.0, 0.0), pt(s, 2.0, 0.0), pt(s, 0.0, 2.0));
            for id in [c, a, b] {
                s.fix_point(id).unwrap();
            }
            let arc = CurveId::Arc(s.add_arc(c, a, b, false).unwrap());
            let p = pt(s, 3.0, 3.0);
            s.add_constraint(Constraint::PointOnCurve {
                point: p,
                curve: arc,
            })
            .unwrap();
            (p, [2.0_f64.sqrt(), 2.0_f64.sqrt()])
        }),
    ];
    for (name, build) in cases {
        let mut s = Sketch::new();
        let (probe, expected) = build(&mut s);
        let r = solve(&mut s);
        assert_eq!(r.status, SolveStatus::Solved, "{name}: {r:?}");
        assert!(
            close(xy(&s, probe), expected, TOL),
            "{name}: {:?} vs {expected:?}",
            xy(&s, probe)
        );
    }
}

#[test]
fn equal_radius_and_diameter_set_radii() {
    let mut s = Sketch::new();
    let (c1, c2) = (pt(&mut s, 0.0, 0.0), pt(&mut s, 5.0, 0.0));
    let k1 = s.add_circle(c1, 1.0, false).unwrap();
    let k2 = s.add_circle(c2, 3.0, false).unwrap();
    let (a, b) = (CurveId::Circle(k1), CurveId::Circle(k2));
    s.add_constraint(Constraint::Diameter {
        curve: a,
        value: 3.0,
    })
    .unwrap();
    s.add_constraint(Constraint::EqualRadius { a, b }).unwrap();
    assert_solved(&mut s);
    assert!((s.circle(k1).unwrap().radius - 1.5).abs() <= TOL);
    assert!((s.circle(k2).unwrap().radius - 1.5).abs() <= TOL);
}

#[test]
fn degenerate_direction_fails_closed_without_moving() {
    // A zero-length line in a direction-based constraint has no defined
    // direction: the solve must refuse, not guess.
    let mut s = Sketch::new();
    let a = fixed_line(&mut s, (0.0, 0.0), (1.0, 0.0));
    let (p, q) = (pt(&mut s, 2.0, 2.0), pt(&mut s, 2.0, 2.0));
    let b = seg(&mut s, p, q);
    s.add_constraint(Constraint::Parallel { a, b }).unwrap();
    let before = bits(&s);
    let r = solve(&mut s);
    assert_eq!(
        r.status,
        SolveStatus::NotConverged {
            cause: crate::StallCause::NonFinite
        }
    );
    assert_eq!(bits(&s), before);
}
