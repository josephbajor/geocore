//! DOF bookkeeping against hand counts; redundant vs conflicting.

use super::{pt, seg, solve};
use crate::{
    Constraint, ConstraintStatus, CurveId, PointFreedom, Sketch, SolveOptions, SolveStatus,
};

fn dof(s: &Sketch) -> usize {
    s.diagnose(&SolveOptions::default()).unwrap().dof
}

#[test]
fn dof_counts_match_hand_derivation() {
    type Build = fn(&mut Sketch);
    // (description, builder, hand-derived DOF)
    let cases: [(&str, Build, usize); 10] = [
        ("empty", |_| {}, 0),
        (
            "point",
            |s| {
                pt(s, 1.0, 2.0);
            },
            2,
        ),
        (
            "segment",
            |s| {
                let (a, b) = (pt(s, 0.0, 0.0), pt(s, 1.0, 0.5));
                seg(s, a, b);
            },
            4,
        ),
        (
            "horizontal segment",
            |s| {
                let (a, b) = (pt(s, 0.0, 0.0), pt(s, 1.0, 0.0));
                let line = seg(s, a, b);
                s.add_constraint(Constraint::Horizontal { line }).unwrap();
            },
            3,
        ),
        (
            "circle",
            |s| {
                let c = pt(s, 0.0, 0.0);
                s.add_circle(c, 1.0, false).unwrap();
            },
            3,
        ),
        // 3 points, minus the implicit equal-radius equation.
        (
            "arc",
            |s| {
                let (c, a, b) = (pt(s, 0.0, 0.0), pt(s, 1.0, 0.0), pt(s, 0.0, 1.0));
                s.add_arc(c, a, b, false).unwrap();
            },
            5,
        ),
        // 6 coordinates minus 3 side lengths = rigid motions.
        (
            "triangle with sides",
            |s| {
                let p = [pt(s, 0.0, 0.0), pt(s, 3.0, 0.0), pt(s, 0.0, 4.0)];
                for (a, b, v) in [(0, 1, 3.0), (1, 2, 5.0), (2, 0, 4.0)] {
                    s.add_constraint(Constraint::Distance {
                        a: p[a],
                        b: p[b],
                        value: v,
                    })
                    .unwrap();
                }
            },
            3,
        ),
        // Two coincident-joined segments: 8 - 2.
        (
            "joined segments",
            |s| {
                let p = [
                    pt(s, 0.0, 0.0),
                    pt(s, 1.0, 0.0),
                    pt(s, 1.0, 0.0),
                    pt(s, 2.0, 1.0),
                ];
                seg(s, p[0], p[1]);
                seg(s, p[2], p[3]);
                s.add_constraint(Constraint::Coincident { a: p[1], b: p[2] })
                    .unwrap();
            },
            6,
        ),
        // Circle with center fixed and a point on it: 3 + 2 - 2 - 1.
        (
            "fixed circle with point",
            |s| {
                let (c, q) = (pt(s, 0.0, 0.0), pt(s, 1.0, 0.0));
                let k = CurveId::Circle(s.add_circle(c, 1.0, false).unwrap());
                s.fix_point(c).unwrap();
                s.add_constraint(Constraint::PointOnCurve { point: q, curve: k })
                    .unwrap();
            },
            2,
        ),
        // Rectangle: 8 - 4 (H/V) = 4; fix (2) and two lengths (2) -> 0.
        (
            "rectangle",
            |s| {
                let p = [
                    pt(s, 0.0, 0.0),
                    pt(s, 2.0, 0.0),
                    pt(s, 2.0, 1.0),
                    pt(s, 0.0, 1.0),
                ];
                let l: Vec<_> = (0..4).map(|i| seg(s, p[i], p[(i + 1) % 4])).collect();
                for (i, &line) in l.iter().enumerate() {
                    let c = if i % 2 == 0 {
                        Constraint::Horizontal { line }
                    } else {
                        Constraint::Vertical { line }
                    };
                    s.add_constraint(c).unwrap();
                }
                s.fix_point(p[0]).unwrap();
                s.add_constraint(Constraint::Length {
                    line: l[0],
                    value: 2.0,
                })
                .unwrap();
                s.add_constraint(Constraint::Length {
                    line: l[1],
                    value: 1.0,
                })
                .unwrap();
            },
            0,
        ),
    ];
    for (name, build, expected) in cases {
        let mut s = Sketch::new();
        build(&mut s);
        let d = s.diagnose(&SolveOptions::default()).unwrap();
        assert_eq!(d.dof, expected, "{name}");
        assert_eq!(d.unknowns, s.unknown_count(), "{name}");
        let status = if expected == 0 {
            ConstraintStatus::FullyConstrained
        } else {
            ConstraintStatus::UnderConstrained { dof: expected }
        };
        assert_eq!(d.status, status, "{name}");
        assert!(d.redundant.is_empty() && d.conflicting.is_empty(), "{name}");
    }
}

#[test]
fn duplicate_horizontal_is_redundant_not_conflicting() {
    let mut s = Sketch::new();
    let (a, b) = (pt(&mut s, 0.0, 0.0), pt(&mut s, 2.0, 0.3));
    let line = seg(&mut s, a, b);
    s.add_constraint(Constraint::Horizontal { line }).unwrap();
    let dup = s.add_constraint(Constraint::Horizontal { line }).unwrap();
    let r = solve(&mut s);
    assert_eq!(r.status, SolveStatus::Solved);
    let d = r.diagnostics.unwrap();
    assert_eq!(d.redundant, vec![dup]);
    assert!(d.conflicting.is_empty());
    assert_eq!(d.status, ConstraintStatus::OverConstrained);
    assert_eq!(d.dof, 3);
}

#[test]
fn geometric_redundancy_is_detected() {
    // H on all four sides plus Parallel(bottom, top): implied by H + H.
    let mut s = Sketch::new();
    let p = [
        pt(&mut s, 0.0, 0.0),
        pt(&mut s, 2.0, 0.0),
        pt(&mut s, 2.0, 1.0),
        pt(&mut s, 0.0, 1.0),
    ];
    let l: Vec<_> = (0..4).map(|i| seg(&mut s, p[i], p[(i + 1) % 4])).collect();
    s.add_constraint(Constraint::Horizontal { line: l[0] })
        .unwrap();
    s.add_constraint(Constraint::Horizontal { line: l[2] })
        .unwrap();
    let par = s
        .add_constraint(Constraint::Parallel { a: l[0], b: l[2] })
        .unwrap();
    let d = s.diagnose(&SolveOptions::default()).unwrap();
    assert_eq!(d.redundant, vec![par]);
    assert_eq!(d.dof, 6);
}

#[test]
fn two_different_lengths_on_one_line_conflict() {
    let mut s = Sketch::new();
    let (a, b) = (pt(&mut s, 0.0, 0.0), pt(&mut s, 1.0, 0.0));
    let line = seg(&mut s, a, b);
    s.fix_point(a).unwrap();
    s.add_constraint(Constraint::Length { line, value: 2.0 })
        .unwrap();
    let second = s
        .add_constraint(Constraint::Length { line, value: 3.0 })
        .unwrap();
    let r = solve(&mut s);
    assert!(matches!(r.status, SolveStatus::NotConverged { .. }));
    let d = r.diagnostics.unwrap();
    assert_eq!(d.conflicting, vec![second]);
    assert!(d.redundant.is_empty());
    assert_eq!(d.status, ConstraintStatus::OverConstrained);
    // Without the conflicting constraint: 4 - 2 (fix) - 1 (length) = 1.
    assert_eq!(d.dof, 1);
}

#[test]
fn per_point_freedom() {
    let mut s = Sketch::new();
    let (a, b) = (pt(&mut s, 0.0, 0.0), pt(&mut s, 1.0, 0.0));
    let c = pt(&mut s, 5.0, 5.0);
    let line = seg(&mut s, a, b);
    s.fix_point(a).unwrap();
    s.add_constraint(Constraint::Horizontal { line }).unwrap();
    let len = s
        .add_constraint(Constraint::Length { line, value: 1.0 })
        .unwrap();
    let d = s.diagnose(&SolveOptions::default()).unwrap();
    assert_eq!(
        d.points,
        vec![
            (a, PointFreedom::Fixed),
            (b, PointFreedom::Fixed),
            (c, PointFreedom::Free)
        ]
    );
    s.remove_constraint(len).unwrap();
    let d = s.diagnose(&SolveOptions::default()).unwrap();
    assert_eq!(d.points[1], (b, PointFreedom::Free));
    assert_eq!(dof(&s), 3);
}

#[test]
fn per_circle_radius_freedom() {
    let mut s = Sketch::new();
    let (a, b) = (pt(&mut s, 0.0, 0.0), pt(&mut s, 4.0, 0.0));
    s.fix_point(a).unwrap();
    s.fix_point(b).unwrap();
    let free = s.add_circle(a, 1.0, false).unwrap();
    let sized = s.add_circle(b, 2.0, false).unwrap();
    s.add_constraint(Constraint::Radius {
        curve: CurveId::Circle(sized),
        value: 2.0,
    })
    .unwrap();
    let d = s.diagnose(&SolveOptions::default()).unwrap();
    // Centers are fixed either way; only one radius is dimensioned.
    assert_eq!(
        d.points,
        vec![(a, PointFreedom::Fixed), (b, PointFreedom::Fixed)]
    );
    assert_eq!(
        d.circles,
        vec![(free, PointFreedom::Free), (sized, PointFreedom::Fixed)]
    );
    assert_eq!(d.dof, 1);
    // An equal-radius tie determines the other radius too.
    s.add_constraint(Constraint::EqualRadius {
        a: CurveId::Circle(free),
        b: CurveId::Circle(sized),
    })
    .unwrap();
    let d = s.diagnose(&SolveOptions::default()).unwrap();
    assert_eq!(d.circles[0], (free, PointFreedom::Fixed));
    assert_eq!(d.status, ConstraintStatus::FullyConstrained);
}

#[test]
fn several_conflicts_are_all_reported_in_id_order() {
    let mut s = Sketch::new();
    let (a, b) = (pt(&mut s, 0.0, 0.0), pt(&mut s, 1.0, 0.0));
    let line = seg(&mut s, a, b);
    s.add_constraint(Constraint::Length { line, value: 2.0 })
        .unwrap();
    let c = pt(&mut s, 5.0, 5.0);
    let k = CurveId::Circle(s.add_circle(c, 1.0, false).unwrap());
    s.add_constraint(Constraint::Radius {
        curve: k,
        value: 1.0,
    })
    .unwrap();
    let len3 = s
        .add_constraint(Constraint::Length { line, value: 3.0 })
        .unwrap();
    let dia = s
        .add_constraint(Constraint::Diameter {
            curve: k,
            value: 5.0,
        })
        .unwrap();
    let ok = s.add_constraint(Constraint::Horizontal { line }).unwrap();
    let d = s.diagnose(&SolveOptions::default()).unwrap();
    assert_eq!(d.conflicting, vec![len3, dia]);
    assert!(d.redundant.is_empty());
    // 4 + 3 unknowns; accepted: length, radius, horizontal.
    assert_eq!(d.dof, 4);
    let _ = ok;
}

/// A ladder of `n` cells: bottom rail b0..bn, top rail t0..tn, rungs bi-ti.
/// Fix b0, H + Length 1 on bottom segments, V on rungs, Length 1 on rung 0,
/// H on top segments: 2 + n + n + (n + 1) + 1 + n = 4 (n + 1) equations for
/// 4 (n + 1) unknowns, all independent -> 0 DOF.
pub(crate) fn ladder(n: usize) -> (Sketch, Vec<crate::LineId>) {
    let mut s = Sketch::new();
    let wobble = |i: usize| 0.05 * ((i * 7 % 5) as f64 - 2.0);
    let b: Vec<_> = (0..=n)
        .map(|i| pt(&mut s, i as f64 + wobble(i), wobble(i + 1)))
        .collect();
    let t: Vec<_> = (0..=n)
        .map(|i| pt(&mut s, i as f64 - wobble(i), 1.0 + wobble(i + 2)))
        .collect();
    s.fix_point(b[0]).unwrap();
    s.move_point(b[0], 0.0, 0.0).unwrap();
    let mut rungs = Vec::new();
    for i in 0..=n {
        let rung = seg(&mut s, b[i], t[i]);
        s.add_constraint(Constraint::Vertical { line: rung })
            .unwrap();
        rungs.push(rung);
        if i < n {
            let bottom = seg(&mut s, b[i], b[i + 1]);
            s.add_constraint(Constraint::Horizontal { line: bottom })
                .unwrap();
            s.add_constraint(Constraint::Length {
                line: bottom,
                value: 1.0,
            })
            .unwrap();
            let top = seg(&mut s, t[i], t[i + 1]);
            s.add_constraint(Constraint::Horizontal { line: top })
                .unwrap();
        }
    }
    s.add_constraint(Constraint::Length {
        line: rungs[0],
        value: 1.0,
    })
    .unwrap();
    (s, rungs)
}

#[test]
fn large_coupled_sketch_solves_and_diagnoses() {
    // 41 cells: 168 unknowns in one connected component.
    let (mut s, rungs) = ladder(41);
    assert_eq!(s.unknown_count(), 168);
    let r = solve(&mut s);
    assert_eq!(r.status, SolveStatus::Solved, "{r:?}");
    let d = r.diagnostics.unwrap();
    assert_eq!((d.dof, d.status), (0, ConstraintStatus::FullyConstrained));
    let conflict = s
        .add_constraint(Constraint::Length {
            line: rungs[20],
            value: 2.0,
        })
        .unwrap();
    let d = s.diagnose(&SolveOptions::default()).unwrap();
    assert_eq!(d.conflicting, vec![conflict]);
    assert_eq!(d.dof, 0);
}
