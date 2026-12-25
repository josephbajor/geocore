//! Which solution an edit ends on. Oracles: signs of triangle areas and
//! the closed-form reach of a linkage.

#![allow(clippy::disallowed_methods)] // test oracles use platform libm

use super::{assert_solved, pt, seg, xy};
use crate::{
    ArcId, BranchFlip, Constraint as K, ConstraintId, ExtendedConstraint as X, PointId, Sketch,
    SolveOptions, SolveReport, SolveStatus, StallCause,
};

/// Twice the signed area of a triangle.
fn turn(s: &Sketch, [a, b, c]: [PointId; 3]) -> f64 {
    let (a, b, c) = (xy(s, a), xy(s, b), xy(s, c));
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

fn flipped(r: &SolveReport) -> &[BranchFlip] {
    assert_eq!(
        r.status,
        SolveStatus::NotConverged {
            cause: StallCause::BranchFlip
        },
        "{r:?}"
    );
    &r.flips
}

/// Any solution will do.
fn careless() -> SolveOptions {
    SolveOptions {
        continuation: false,
        preserve_branch: false,
        ..SolveOptions::default()
    }
}

#[test]
fn triangles_keep_their_orientation_over_length_sweeps() {
    for placed in [true, false] {
        for up in [1.0, -1.0] {
            let mut s = Sketch::new();
            let p = [(0.0, 0.0), (5.0, 0.0), (2.0, 2.4 * up)].map(|(x, y)| pt(&mut s, x, y));
            if placed {
                s.fix_point(p[0]).unwrap();
                s.add_constraint(K::HorizontalPoints { a: p[0], b: p[1] })
                    .unwrap();
            }
            let sides: Vec<ConstraintId> = (0..3)
                .map(|i| {
                    let line = seg(&mut s, p[i], p[(i + 1) % 3]);
                    s.add_constraint(K::Length { line, value: 4.0 }).unwrap()
                })
                .collect();
            // From nearly flat to nearly flat: the triangle inequality
            // holds by as little as 5e-4.
            for (i, v) in [
                (0, 7.999),
                (0, 0.5),
                (1, 4.45),
                (0, 4.0),
                (2, 8.0),
                (1, 11.999),
                (1, 4.05),
                (2, 0.1),
            ] {
                s.set_dimension(sides[i], v).unwrap();
                assert_solved(&mut s);
                assert!(turn(&s, p) * up > 0.0, "{placed} {up} {i} {v}");
            }
        }
    }
}

/// Four-bar linkage: ground 4, crank 3, coupler 3, rocker 1.5, the crank at
/// `angle`; returns the crank angle's dimension.
fn linkage(degrees: f64) -> (Sketch, [PointId; 4], ConstraintId) {
    let mut s = Sketch::new();
    let t = degrees.to_radians();
    let p = [
        (0.0, 0.0),
        (3.0 * t.cos(), 3.0 * t.sin()),
        (4.5, 1.6),
        (4.0, 0.0),
    ]
    .map(|(x, y)| pt(&mut s, x, y));
    s.fix_point(p[0]).unwrap();
    s.fix_point(p[3]).unwrap();
    let bars: Vec<_> = (0..3).map(|i| seg(&mut s, p[i], p[i + 1])).collect();
    for (line, value) in [(bars[0], 3.0), (bars[1], 3.0), (bars[2], 1.5)] {
        s.add_constraint(K::Length { line, value }).unwrap();
    }
    let crank = s
        .add_extended_constraint(X::Direction {
            line: bars[0],
            value: t,
        })
        .unwrap();
    assert_solved(&mut s);
    (s, p, crank)
}

#[test]
fn a_linkage_does_not_pass_its_dead_center() {
    // The rocker's joint exists while |BD| is within 1.5 and 4.5, that is
    // for crank angles between about 21 and 79 degrees either way.
    let (mut s, p, crank) = linkage(50.0);
    let elbow = [p[1], p[3], p[2]];
    let before = turn(&s, elbow).signum();
    for degrees in [21.0, 78.0, 21.5, 40.0, 77.9, 30.0] {
        s.set_dimension(crank, f64::to_radians(degrees)).unwrap();
        assert_solved(&mut s);
        assert!(turn(&s, elbow) * before > 0.0, "{degrees}");
    }
    // The mirrored crank angle has solutions, but none on this branch: the
    // way there leads through angles without any.
    s.set_dimension(crank, f64::to_radians(-30.0)).unwrap();
    let start = s.clone();
    let r = s.solve(&SolveOptions::default());
    assert!(
        matches!(r.status, SolveStatus::NotConverged { .. }),
        "{r:?}"
    );
    assert_eq!(s, start);
    assert_eq!(s.solve(&careless()).status, SolveStatus::Solved);
}

#[test]
fn sides_and_sweeps_report_what_would_flip() {
    let mut s = Sketch::new();
    let p = [(0.0, 0.0), (10.0, 0.0), (5.0, 2.0)].map(|(x, y)| pt(&mut s, x, y));
    s.fix_point(p[0]).unwrap();
    s.fix_point(p[1]).unwrap();
    let base = seg(&mut s, p[0], p[1]);
    let c = s.add_circle(p[2], 2.0, false).unwrap();
    let touch = s
        .add_constraint(K::TangentLineCurve {
            line: base,
            curve: c.into(),
        })
        .unwrap();
    let height = s
        .add_extended_constraint(X::SignedDistancePointLine {
            point: p[2],
            line: base,
            value: 2.0,
        })
        .unwrap();
    s.set_dimension(height, -2.0).unwrap();
    let r = s.solve(&SolveOptions {
        continuation: false,
        ..SolveOptions::default()
    });
    assert_eq!(flipped(&r), [BranchFlip::Side(touch)]);
    assert_eq!(s.solve(&careless()).status, SolveStatus::Solved);

    // An arc from the x axis to a spoke at +10 degrees, turned to -10.
    let (mut s, arc, spoke) = pie(10.0);
    s.set_dimension(spoke, f64::to_radians(-10.0)).unwrap();
    let start = s.clone();
    let r = s.solve(&SolveOptions::default());
    assert_eq!(flipped(&r), [BranchFlip::Arc(arc)]);
    assert_eq!(s, start);
    // Through a half turn and nearly a full one it follows.
    for degrees in [100.0, 170.0, -170.0, -90.0, -1.0, -120.0, 120.0, 1.0] {
        s.set_dimension(spoke, f64::to_radians(degrees)).unwrap();
        assert_solved(&mut s);
    }
}

fn pie(degrees: f64) -> (Sketch, ArcId, ConstraintId) {
    let mut s = Sketch::new();
    let t = f64::to_radians(degrees);
    let p = [(0.0, 0.0), (5.0, 0.0), (5.0 * t.cos(), 5.0 * t.sin())].map(|(x, y)| pt(&mut s, x, y));
    s.fix_point(p[0]).unwrap();
    s.fix_point(p[1]).unwrap();
    let arc = s.add_arc(p[0], p[1], p[2], false).unwrap();
    let line = seg(&mut s, p[0], p[2]);
    let spoke = s
        .add_extended_constraint(X::Direction { line, value: t })
        .unwrap();
    (s, arc, spoke)
}
