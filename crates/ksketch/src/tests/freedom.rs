//! Actionable diagnosis: rank certificates for conflicts, circuits, and
//! per-entity freedom, against hand-derived configurations.

#![allow(clippy::disallowed_methods)] // test oracles use platform libm

use super::diagnose::ladder;
use super::{pt, seg};
use crate::{
    Constraint, ConstraintStatus, CurveId, EntityFreedom, PointFreedom, Sketch, SketchEntity,
    SolveOptions, SolveStatus,
};

fn diagnose(s: &Sketch) -> crate::Diagnostics {
    s.diagnose(&SolveOptions::default()).unwrap()
}

#[test]
fn a_stalled_solve_is_not_a_conflict_without_a_rank_certificate() {
    // A satisfiable 3-4-5 triangle that one iteration cannot solve.
    let mut s = Sketch::new();
    let p = [
        pt(&mut s, 0.0, 0.0),
        pt(&mut s, 2.0, 0.5),
        pt(&mut s, 0.5, 2.0),
    ];
    s.fix_point(p[0]).unwrap();
    let base = seg(&mut s, p[0], p[1]);
    s.add_constraint(Constraint::Horizontal { line: base })
        .unwrap();
    let mut ids = Vec::new();
    for (a, b, v) in [(0, 1, 3.0), (1, 2, 5.0), (2, 0, 4.0)] {
        ids.push(
            s.add_constraint(Constraint::Distance {
                a: p[a],
                b: p[b],
                value: v,
            })
            .unwrap(),
        );
    }
    let short = SolveOptions {
        max_iterations: 1,
        continuation: false,
        ..SolveOptions::default()
    };
    let r = s.solve(&short);
    assert!(matches!(r.status, SolveStatus::NotConverged { .. }));
    let d = r.diagnostics.unwrap();
    assert!(d.conflicting.is_empty() && d.conflict_sets.is_empty());
    assert!(!d.unsatisfied.is_empty());
    assert!(d.unsatisfied.iter().all(|id| ids.contains(id)));
    // With enough iterations it solves and everything is consistent.
    let d = diagnose(&s);
    assert_eq!(d.status, ConstraintStatus::FullyConstrained);
    assert!(d.unsatisfied.is_empty());
}

#[test]
fn redundant_and_conflicting_are_told_apart_with_their_circuits() {
    // Bottom and top horizontal (Parallel between them is implied), and two
    // different lengths on the bottom (a conflict), in one component.
    let mut s = Sketch::new();
    let p = [
        pt(&mut s, 0.0, 0.0),
        pt(&mut s, 2.0, 0.1),
        pt(&mut s, 2.1, 1.0),
        pt(&mut s, -0.1, 1.1),
    ];
    let l: Vec<_> = (0..4).map(|i| seg(&mut s, p[i], p[(i + 1) % 4])).collect();
    s.fix_point(p[0]).unwrap();
    let h0 = s
        .add_constraint(Constraint::Horizontal { line: l[0] })
        .unwrap();
    let h2 = s
        .add_constraint(Constraint::Horizontal { line: l[2] })
        .unwrap();
    let par = s
        .add_constraint(Constraint::Parallel { a: l[0], b: l[2] })
        .unwrap();
    let len2 = s
        .add_constraint(Constraint::Length {
            line: l[0],
            value: 2.0,
        })
        .unwrap();
    let len3 = s
        .add_constraint(Constraint::Length {
            line: l[0],
            value: 3.0,
        })
        .unwrap();
    let r = s.solve(&SolveOptions::default());
    assert!(matches!(r.status, SolveStatus::NotConverged { .. }));
    let d = r.diagnostics.unwrap();
    assert_eq!(d.conflicting, vec![len3]);
    assert_eq!(d.conflict_sets[0].with, vec![len2]);
    // Least squares splits the two lengths: |delta| = |3 - 2|.
    assert!((d.conflict_sets[0].inconsistency - 1.0).abs() <= 1e-6);
    assert_eq!(d.redundant, vec![par]);
    assert_eq!(d.redundancy_sets[0].with, vec![h0, h2]);
    assert!(d.redundancy_sets[0].inconsistency <= 1e-9);
    assert!(d.unsatisfied.is_empty());
    assert_eq!(d.status, ConstraintStatus::OverConstrained);
}

#[test]
fn triangle_inequality_conflict_names_its_minimal_set() {
    // |p0 p1| = 1, |p1 p2| = 1, |p0 p2| = 3 cannot close; the least-squares
    // configuration is collinear, where the three distance rows are
    // dependent and nothing else is.
    let mut s = Sketch::new();
    let p = [
        pt(&mut s, 0.0, 0.0),
        pt(&mut s, 1.0, 0.0),
        pt(&mut s, 1.5, 1.0),
    ];
    s.fix_point(p[0]).unwrap();
    let base = seg(&mut s, p[0], p[1]);
    s.add_constraint(Constraint::Horizontal { line: base })
        .unwrap();
    let mut ids = Vec::new();
    for (a, b, v) in [(0, 1, 1.0), (1, 2, 1.0), (0, 2, 3.0)] {
        ids.push(
            s.add_constraint(Constraint::Distance {
                a: p[a],
                b: p[b],
                value: v,
            })
            .unwrap(),
        );
    }
    let d = diagnose(&s);
    assert_eq!(d.conflicting, vec![ids[2]]);
    assert_eq!(d.conflict_sets[0].with, vec![ids[0], ids[1]]);
    assert!(d.redundant.is_empty());
}

fn freedom(d: &crate::Diagnostics, e: SketchEntity) -> Option<&EntityFreedom> {
    d.entities.iter().find(|f| f.entity == e)
}

#[test]
fn entity_freedom_and_motion_directions() {
    let mut s = Sketch::new();
    // (a) A point on a fixed unit circle at angle 30 deg: one motion,
    // tangent to the circle.
    let o = pt(&mut s, 0.0, 0.0);
    s.fix_point(o).unwrap();
    let circle = s.add_circle(o, 1.0, false).unwrap();
    s.add_constraint(Constraint::Radius {
        curve: CurveId::Circle(circle),
        value: 1.0,
    })
    .unwrap();
    let theta = 30.0_f64.to_radians();
    let on = pt(&mut s, theta.cos(), theta.sin());
    s.add_constraint(Constraint::PointOnCurve {
        point: on,
        curve: CurveId::Circle(circle),
    })
    .unwrap();
    // (b) A segment with a fixed start and a fixed length: it can only
    // turn about the start; its end moves perpendicular to it.
    let a = pt(&mut s, 5.0, 0.0);
    s.fix_point(a).unwrap();
    let b = pt(&mut s, 8.0, 4.0);
    let rod = seg(&mut s, a, b);
    s.add_constraint(Constraint::Length {
        line: rod,
        value: 5.0,
    })
    .unwrap();
    // (c) A free point; (d) a circle with a fixed center and free radius.
    let loose = pt(&mut s, -3.0, 2.0);
    let c2 = pt(&mut s, 0.0, 9.0);
    s.fix_point(c2).unwrap();
    let sized = s.add_circle(c2, 0.5, false).unwrap();
    let d = diagnose(&s);
    // DOF: on 1 + rod 1 + loose 2 + radius 1.
    assert_eq!(d.dof, 5);
    let f = freedom(&d, SketchEntity::Point(on)).unwrap();
    assert_eq!(f.dof, 1);
    let t = [theta.sin(), -theta.cos()]; // canonical sign: x >= 0
    assert!(
        (f.directions[0][0] - t[0]).abs() <= 1e-9,
        "{:?}",
        f.directions
    );
    assert!((f.directions[0][1] - t[1]).abs() <= 1e-9);
    let f = freedom(&d, SketchEntity::Point(b)).unwrap();
    assert_eq!(f.dof, 1);
    // Perpendicular to (3, 4) / 5 with x >= 0: (0.8, -0.6).
    assert!((f.directions[0][0] - 0.8).abs() <= 1e-9 && (f.directions[0][1] + 0.6).abs() <= 1e-9);
    assert_eq!(freedom(&d, SketchEntity::Line(rod)).unwrap().dof, 1);
    let f = freedom(&d, SketchEntity::Point(loose)).unwrap();
    assert_eq!(f.dof, 2);
    let [u, v] = [f.directions[0], f.directions[1]];
    assert!((u[0] * v[0] + u[1] * v[1]).abs() <= 1e-12);
    assert_eq!(freedom(&d, SketchEntity::Circle(sized)).unwrap().dof, 1);
    assert!(freedom(&d, SketchEntity::Circle(circle)).is_none());
    assert!(freedom(&d, SketchEntity::Point(o)).is_none());
    assert!(d.points.contains(&(on, PointFreedom::Free)));
    assert!(d.circles.contains(&(sized, PointFreedom::Free)));
    assert!(d.circles.contains(&(circle, PointFreedom::Fixed)));
}

#[test]
fn large_components_use_the_sparse_analysis_with_the_same_verdicts() {
    // Ladder without the rung-0 length: the top rail can translate
    // vertically (dof 1). 61 cells = 248 unknowns (sparse) and 5 cells =
    // 24 unknowns (dense) must give the same hand-derived verdicts.
    for n in [5, 61] {
        let (mut s, rungs) = ladder(n);
        let rung_len = s
            .constraints()
            .find(|(_, c)| matches!(c, Constraint::Length { line, .. } if *line == rungs[0]))
            .map(|(id, _)| id)
            .unwrap();
        s.remove_constraint(rung_len).unwrap();
        assert_eq!(
            s.solve(&SolveOptions::default()).status,
            SolveStatus::Solved
        );
        let d = diagnose(&s);
        assert_eq!(d.unknowns, 4 * (n + 1));
        assert_eq!(
            (d.dof, d.status),
            (1, ConstraintStatus::UnderConstrained { dof: 1 })
        );
        // Every top point moves vertically, nothing else moves.
        let free_points: Vec<_> = d
            .entities
            .iter()
            .filter(|f| matches!(f.entity, SketchEntity::Point(_)))
            .collect();
        assert_eq!(free_points.len(), n + 1, "n = {n}");
        for f in free_points {
            assert_eq!(f.dof, 1);
            assert!(f.directions[0][0].abs() <= 1e-6 && (f.directions[0][1] - 1.0).abs() <= 1e-6);
        }
        // A duplicate horizontal on the last top segment is redundant with
        // the original; a second length on a rung conflicts.
        let top = s
            .lines()
            .filter(|(_, l)| s.point(l.start).unwrap().y > 0.5 && s.point(l.end).unwrap().y > 0.5)
            .map(|(id, _)| id)
            .last()
            .unwrap();
        let original = s
            .constraints()
            .find(|(_, c)| *c == Constraint::Horizontal { line: top })
            .map(|(id, _)| id)
            .unwrap();
        let dup = s
            .add_constraint(Constraint::Horizontal { line: top })
            .unwrap();
        s.add_constraint(Constraint::Length {
            line: rungs[n / 2],
            value: 1.0,
        })
        .unwrap();
        let bad = s
            .add_constraint(Constraint::Length {
                line: rungs[n / 3],
                value: 2.0,
            })
            .unwrap();
        let d = diagnose(&s);
        assert_eq!(d.redundant, vec![dup], "n = {n}");
        assert_eq!(d.redundancy_sets[0].with, vec![original]);
        assert_eq!(d.conflicting, vec![bad], "n = {n}");
        assert_eq!(d.dof, 0);
    }
}
