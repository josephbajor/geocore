//! Starts and edits a plain Newton iteration fails on. Oracles: closed-form
//! positions, and which side the only solution is on.
#![allow(clippy::disallowed_methods)]

use super::{assert_solved, bits, close, pt, seg, solve, xy};
use crate::{
    BranchFlip, Constraint as K, ConstraintId, ConstraintStatus, ExtendedConstraint as E, Sketch,
    SolveStatus, StallCause,
};

/// A disc tangent to the x axis from above, its center dimensioned to the
/// height `y`; with a fixed radius or a free one.
fn disc(radius: Option<f64>) -> (Sketch, ConstraintId, ConstraintId) {
    let mut s = Sketch::new();
    let [a, b, c] = [[-9.0, 0.0], [9.0, 0.0], [0.0, 2.0]].map(|p| pt(&mut s, p[0], p[1]));
    s.fix_point(a).unwrap();
    s.fix_point(b).unwrap();
    let line = seg(&mut s, a, b);
    let curve = s.add_circle(c, 2.0, false).unwrap().into();
    let touch = s
        .add_constraint(K::TangentLineCurve { line, curve })
        .unwrap();
    let height = s
        .add_constraint(K::VerticalDistance {
            a,
            b: c,
            value: 2.0,
        })
        .unwrap();
    if let Some(value) = radius {
        s.add_constraint(K::Radius { curve, value }).unwrap();
    }
    (s, touch, height)
}

#[test]
fn a_disc_pushed_through_its_tangent_flips_its_side() {
    for y in [-0.5, -2.0, -7.0] {
        let (mut s, touch, height) = disc(None);
        solve(&mut s);
        s.set_dimension(height, y).unwrap();
        let before = bits(&s);
        let r = solve(&mut s);
        assert_eq!(
            r.status,
            SolveStatus::NotConverged {
                cause: StallCause::BranchFlip
            },
            "{y} {r:?}"
        );
        assert_eq!(r.flips, [BranchFlip::Side(touch)]);
        assert_eq!(bits(&s), before);
    }
    // With its radius the only other solution is the mirror image.
    let (mut s, touch, height) = disc(Some(2.0));
    s.set_dimension(height, -2.0).unwrap();
    let r = solve(&mut s);
    assert_eq!(r.flips, [BranchFlip::Side(touch)], "{r:?}");
    // And at -1 there is none: not a flip.
    s.set_dimension(height, -1.0).unwrap();
    let r = solve(&mut s);
    assert!(
        r.flips.is_empty() && r.status != SolveStatus::Solved,
        "{r:?}"
    );
}

#[test]
fn a_start_in_line_opens_into_a_triangle() {
    // Three points in line, sides 3, 4, 5 asked for.
    let mut s = Sketch::new();
    let p = [[0.0, 0.0], [3.0, 0.0], [7.0, 0.0]].map(|p| pt(&mut s, p[0], p[1]));
    s.fix_point(p[0]).unwrap();
    let base = seg(&mut s, p[0], p[1]);
    s.add_constraint(K::Horizontal { line: base }).unwrap();
    for (i, j, value) in [(0, 1, 3.0), (1, 2, 4.0), (0, 2, 5.0)] {
        s.add_constraint(K::Distance {
            a: p[i],
            b: p[j],
            value,
        })
        .unwrap();
    }
    let r = assert_solved(&mut s);
    assert_eq!(
        r.diagnostics.unwrap().status,
        ConstraintStatus::FullyConstrained
    );
    let q = xy(&s, p[2]);
    assert!(close([q[0], q[1].abs()], [3.0, 4.0], 1e-8), "{q:?}");
}

#[test]
fn a_contradiction_of_several_percent_names_only_its_own() {
    // A triangle of sides 3, 4, 5 with a right angle asked to be 95
    // degrees, beside dimensions that have nothing to do with it.
    let mut s = Sketch::new();
    let p = [[0.0, 0.0], [3.0, 0.0], [3.0, 4.0], [9.0, 1.0]].map(|p| pt(&mut s, p[0], p[1]));
    s.fix_point(p[0]).unwrap();
    let l = [(0, 1), (1, 2), (0, 2), (2, 3)].map(|(i, j)| seg(&mut s, p[i], p[j]));
    s.add_constraint(K::Horizontal { line: l[0] }).unwrap();
    let mut own = Vec::new();
    for (k, value) in [3.0, 4.0, 5.0].into_iter().enumerate() {
        own.push(s.add_constraint(K::Length { line: l[k], value }).unwrap());
    }
    s.add_constraint(K::Length {
        line: l[3],
        value: 7.0,
    })
    .unwrap();
    own.push(
        s.add_constraint(K::Angle {
            a: l[0],
            b: l[1],
            value: 95.0_f64.to_radians(),
        })
        .unwrap(),
    );
    let d = solve(&mut s).diagnostics.unwrap();
    assert_eq!(d.conflicting.len(), 1, "{d:?}");
    let mut named: Vec<_> = d.conflict_sets[0].with.clone();
    named.push(d.conflicting[0]);
    named.sort_unstable();
    assert_eq!(named, own);
}

#[test]
fn a_point_past_the_end_lands_on_the_end() {
    let mut s = Sketch::new();
    let a = pt(&mut s, 0.0, 0.0);
    let b = pt(&mut s, 4.0, 0.0);
    s.fix_point(a).unwrap();
    s.fix_point(b).unwrap();
    let line = seg(&mut s, a, b);
    let p = pt(&mut s, 5.5, 1.0);
    s.add_extended_constraint(E::PointOnSegment { point: p, line })
        .unwrap();
    assert_solved(&mut s);
    assert!(close(xy(&s, p), [4.0, 0.0], 1e-9), "{:?}", xy(&s, p));
    // An arc of radius 2 over the first quarter, the point beyond its end.
    let mut s = Sketch::new();
    let [c, a, b] = [[0.0, 0.0], [2.0, 0.0], [0.0, 2.0]].map(|p| pt(&mut s, p[0], p[1]));
    for q in [c, a, b] {
        s.fix_point(q).unwrap();
    }
    let arc = s.add_arc(c, a, b, false).unwrap();
    let p = pt(&mut s, -0.8, 2.1);
    s.add_extended_constraint(E::PointOnArc { point: p, arc })
        .unwrap();
    assert_solved(&mut s);
    assert!(close(xy(&s, p), [0.0, 2.0], 1e-9), "{:?}", xy(&s, p));
    // Where a dimension puts it inside, that decides.
    let mut s = Sketch::new();
    let a = pt(&mut s, 0.0, 0.0);
    let b = pt(&mut s, 4.0, 0.0);
    s.fix_point(a).unwrap();
    s.fix_point(b).unwrap();
    let line = seg(&mut s, a, b);
    let p = pt(&mut s, 5.5, 1.0);
    s.add_extended_constraint(E::PointOnSegment { point: p, line })
        .unwrap();
    s.add_constraint(K::Distance {
        a,
        b: p,
        value: 2.5,
    })
    .unwrap();
    assert_solved(&mut s);
    assert!(close(xy(&s, p), [2.5, 0.0], 1e-8), "{:?}", xy(&s, p));
}
