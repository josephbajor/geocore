//! Analytic Jacobian rows against central finite differences, for every
//! constraint kind and the implicit arc equation.

use super::{pt, seg};
use crate::system::{Eq, System};
use crate::{Constraint, CurveId, Sketch, TangencyKind};

/// Generic (non-degenerate, kink-free) configuration with every entity kind.
fn fixture() -> (Sketch, Vec<Constraint>) {
    let mut s = Sketch::new();
    let p: Vec<_> = [
        (0.1, 0.2),
        (3.0, 0.7),
        (0.4, 2.9),
        (2.2, 3.1),
        (-1.3, 0.9),
        (1.7, -1.2),
        (5.5, 4.4),
        (6.1, 2.0),
        (0.3, 0.25),
        (2.1, 0.6),
        (-0.4, 1.9),
    ]
    .iter()
    .map(|&(x, y)| pt(&mut s, x, y))
    .collect();
    let l0 = seg(&mut s, p[0], p[1]);
    let l1 = seg(&mut s, p[2], p[3]);
    let l2 = seg(&mut s, p[9], p[3]);
    let circle = CurveId::Circle(s.add_circle(p[6], 1.3, false).unwrap());
    let circle2 = CurveId::Circle(s.add_circle(p[7], 0.45, false).unwrap());
    let arc = CurveId::Arc(s.add_arc(p[8], p[9], p[10], false).unwrap());
    use Constraint as K;
    let table = vec![
        K::Coincident { a: p[4], b: p[5] },
        K::PointOnLine {
            point: p[4],
            line: l0,
        },
        K::PointOnCurve {
            point: p[4],
            curve: circle,
        },
        K::PointOnCurve {
            point: p[5],
            curve: arc,
        },
        K::Midpoint {
            point: p[5],
            line: l1,
        },
        K::Horizontal { line: l0 },
        K::Vertical { line: l1 },
        K::HorizontalPoints { a: p[4], b: p[2] },
        K::VerticalPoints { a: p[4], b: p[2] },
        K::Parallel { a: l0, b: l1 },
        K::Perpendicular { a: l0, b: l1 },
        K::Collinear { a: l0, b: l1 },
        K::TangentLineCurve {
            line: l1,
            curve: circle,
        },
        K::TangentLineCurve {
            line: l0,
            curve: arc,
        },
        // Contact point known (l2 starts at the arc's start): endpoint form.
        K::TangentLineCurve {
            line: l2,
            curve: arc,
        },
        // p4 ~ p5 (coincident) lies on both: contact form.
        K::TangentCurves {
            a: circle,
            b: arc,
            kind: TangencyKind::External,
        },
        K::TangentCurves {
            a: circle,
            b: circle2,
            kind: TangencyKind::Internal,
        },
        K::TangentCurves {
            a: arc,
            b: arc,
            kind: TangencyKind::External,
        },
        K::Concentric { a: circle, b: arc },
        K::EqualLength { a: l0, b: l1 },
        K::EqualRadius { a: arc, b: circle },
        K::Symmetric {
            a: p[4],
            b: p[5],
            axis: l1,
        },
        K::Fix {
            point: p[3],
            x: 1.0,
            y: -2.0,
        },
        K::Distance {
            a: p[4],
            b: p[1],
            value: 2.0,
        },
        K::DistancePointLine {
            point: p[4],
            line: l1,
            value: 0.5,
        },
        K::DistancePointLine {
            point: p[4],
            line: l1,
            value: 0.0,
        },
        K::HorizontalDistance {
            a: p[4],
            b: p[5],
            value: 1.5,
        },
        K::VerticalDistance {
            a: p[4],
            b: p[5],
            value: -1.5,
        },
        K::Length {
            line: l1,
            value: 2.5,
        },
        K::Angle {
            a: l0,
            b: l1,
            value: 0.0,
        },
        K::Angle {
            a: l0,
            b: l1,
            value: 1.2,
        },
        K::Angle {
            a: l0,
            b: l1,
            value: -2.9,
        },
        K::Radius {
            curve: arc,
            value: 1.0,
        },
        K::Diameter {
            curve: circle,
            value: 1.0,
        },
    ];
    (s, table)
}

#[test]
fn jacobian_matches_central_differences_for_every_constraint_kind() {
    let (mut s, table) = fixture();
    for c in &table {
        s.add_constraint(*c).unwrap();
    }
    let sys = System::build(&s).unwrap();
    // One implicit arc group plus every table entry.
    assert_eq!(sys.groups.len(), table.len() + 1);
    let forms: Vec<&str> = sys
        .groups
        .iter()
        .map(|g| match g.eq {
            Eq::TangentLineCurve(..) => "line-distance",
            Eq::TangentLineCurveAt(..) => "line-contact",
            Eq::TangentCurves(..) => "curve-distance",
            Eq::TangentCurvesAt(..) => "curve-contact",
            _ => "",
        })
        .filter(|f| !f.is_empty())
        .collect();
    assert_eq!(
        forms,
        [
            "line-distance",
            "line-distance",
            "line-contact",
            "curve-contact",
            "curve-distance",
            "curve-distance"
        ]
    );
    let h = 1e-6;
    for group in &sys.groups {
        let mut rows = Vec::new();
        assert!(sys.eval_group(group, &sys.x0, &mut rows), "{group:?}");
        assert_eq!(rows.len(), group.eq.rows());
        for (r, row) in rows.iter().enumerate() {
            let mut analytic = vec![0.0; sys.x0.len()];
            for k in 0..row.n {
                analytic[row.vars[k]] += row.grad[k];
            }
            for (var, &expected) in analytic.iter().enumerate() {
                let eval = |delta: f64| {
                    let mut x = sys.x0.clone();
                    x[var] += delta;
                    let mut out = Vec::new();
                    assert!(sys.eval_group(group, &x, &mut out));
                    out[r].value
                };
                let fd = (eval(h) - eval(-h)) / (2.0 * h);
                let scale = 1.0 + expected.abs();
                assert!(
                    (fd - expected).abs() <= 1e-6 * scale,
                    "{group:?} row {r} var {var}: analytic {expected} fd {fd}"
                );
            }
        }
    }
}

#[test]
fn residuals_vanish_on_hand_built_satisfying_configurations() {
    // Exact configurations where each constraint holds by construction.
    let mut s = Sketch::new();
    let o = pt(&mut s, 0.0, 0.0);
    let a = pt(&mut s, 4.0, 0.0);
    let b = pt(&mut s, 0.0, 3.0);
    let c = pt(&mut s, 4.0, 3.0);
    let m = pt(&mut s, 2.0, 0.0);
    let base = seg(&mut s, o, a);
    let side = seg(&mut s, o, b);
    let top = seg(&mut s, b, c);
    let circle = CurveId::Circle(s.add_circle(m, 3.0, false).unwrap());
    let axis_top = pt(&mut s, 2.0, 7.0);
    let axis = seg(&mut s, m, axis_top);
    use Constraint as K;
    let table = [
        K::Midpoint {
            point: m,
            line: base,
        },
        K::Perpendicular { a: base, b: side },
        K::Parallel { a: base, b: top },
        K::EqualLength { a: base, b: top },
        K::Length {
            line: side,
            value: 3.0,
        },
        K::Distance {
            a: o,
            b: c,
            value: 5.0,
        },
        K::DistancePointLine {
            point: c,
            line: base,
            value: 3.0,
        },
        K::TangentLineCurve {
            line: top,
            curve: circle,
        },
        K::Angle {
            a: base,
            b: side,
            value: core::f64::consts::FRAC_PI_2,
        },
        K::Symmetric { a: o, b: a, axis },
        K::Radius {
            curve: circle,
            value: 3.0,
        },
        K::Diameter {
            curve: circle,
            value: 6.0,
        },
    ];
    for k in table {
        s.add_constraint(k).unwrap();
    }
    let sys = System::build(&s).unwrap();
    for group in &sys.groups {
        let mut rows = Vec::new();
        assert!(sys.eval_group(group, &sys.x0, &mut rows));
        for row in rows {
            assert!(
                row.value.abs() <= 1e-12 * sys.scale,
                "{group:?}: {}",
                row.value
            );
        }
    }
}
