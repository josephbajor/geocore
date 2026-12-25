//! Extended constraint kinds against closed-form geometry, checked by
//! evaluating each constraint's definition directly on the solved
//! coordinates (never the solver's residuals).

#![allow(clippy::disallowed_methods)] // test oracles use platform libm

use super::{assert_solved, close, pt, seg, xy};
use crate::{
    AnyConstraint, Constraint, CurveId, ExtendedConstraint as X, LineSide, Sketch, SketchError,
    SolveOptions, SolveStatus, TangencyKind,
};

const TOL: f64 = 1e-9;

fn fixed(s: &mut Sketch, x: f64, y: f64) -> crate::PointId {
    let p = pt(s, x, y);
    s.fix_point(p).unwrap();
    p
}

fn cross(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn sub(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

fn norm(a: [f64; 2]) -> f64 {
    a[0].hypot(a[1])
}

#[test]
fn point_on_arc_span_clamps_to_the_nearest_end_and_projects_inside() {
    // Quarter arc of radius 2 from (2, 0) to (0, 2).
    let mut s = Sketch::new();
    let c = fixed(&mut s, 0.0, 0.0);
    let a = fixed(&mut s, 2.0, 0.0);
    let b = fixed(&mut s, 0.0, 2.0);
    let arc = s.add_arc(c, a, b, false).unwrap();
    // Outside the span at ~236 deg: angular distance 124 deg to the start,
    // 146 deg to the end, so the span constraint clamps it to the start.
    let outside = pt(&mut s, -1.0, -1.5);
    let inside = pt(&mut s, 1.0, 1.2);
    for point in [outside, inside] {
        s.add_extended_constraint(X::PointOnArc { point, arc })
            .unwrap();
    }
    assert_solved(&mut s);
    // A one-sided row may stop just inside the span (the last step's
    // overshoot), so check membership by definition and nearness.
    let q = xy(&s, outside);
    let angle = q[1].atan2(q[0]);
    assert!(
        (0.0..=core::f64::consts::FRAC_PI_2).contains(&angle),
        "{q:?}"
    );
    assert!(close(q, [2.0, 0.0], 1e-5), "{q:?}");
    // Inside the span the hinge is inactive: a radial projection.
    let phi = 1.2_f64.atan2(1.0);
    assert!(close(
        xy(&s, inside),
        [2.0 * phi.cos(), 2.0 * phi.sin()],
        TOL
    ));
    assert!((norm(q) - 2.0).abs() <= TOL);
}

#[test]
fn point_on_segment_clamps_beyond_the_ends() {
    let mut s = Sketch::new();
    let (a, b) = (fixed(&mut s, 0.0, 0.0), fixed(&mut s, 4.0, 0.0));
    let line = seg(&mut s, a, b);
    let beyond = pt(&mut s, 5.0, 1.0);
    let within = pt(&mut s, 2.0, 1.0);
    for point in [beyond, within] {
        s.add_extended_constraint(X::PointOnSegment { point, line })
            .unwrap();
    }
    assert_solved(&mut s);
    let q = xy(&s, beyond);
    assert!(q[1].abs() <= TOL && (0.0..=4.0).contains(&q[0]), "{q:?}");
    assert!(close(q, [4.0, 0.0], 1e-5), "{q:?}");
    assert!(close(xy(&s, within), [2.0, 0.0], TOL));
}

#[test]
fn arc_length_sets_the_sweep_and_follows_dimension_edits() {
    // Unit arc from (1, 0); its end slides on the carrier to angle L / r.
    let mut s = Sketch::new();
    let c = fixed(&mut s, 0.0, 0.0);
    let a = fixed(&mut s, 1.0, 0.0);
    let e = pt(&mut s, 0.0, 1.0);
    let arc = s.add_arc(c, a, e, false).unwrap();
    let len = s
        .add_extended_constraint(X::ArcLength { arc, value: 2.0 })
        .unwrap();
    assert_solved(&mut s);
    assert!(close(xy(&s, e), [2.0_f64.cos(), 2.0_f64.sin()], TOL));
    // Past half a turn: sweep 4 rad, still counter-clockwise from start.
    s.set_dimension(len, 4.0).unwrap();
    assert_solved(&mut s);
    assert!(
        close(xy(&s, e), [4.0_f64.cos(), 4.0_f64.sin()], TOL),
        "{:?}",
        xy(&s, e)
    );
    assert_eq!(s.any_constraint(len).unwrap().dimension(), Some(4.0));
    assert!(s.set_dimension(len, -1.0).is_err());
}

#[test]
fn equal_angle_copies_a_directed_angle() {
    let mut s = Sketch::new();
    let o = fixed(&mut s, 0.0, 0.0);
    let x1 = fixed(&mut s, 1.0, 0.0);
    let theta = 50.0_f64.to_radians();
    let r1 = fixed(&mut s, theta.cos(), theta.sin());
    let o2 = fixed(&mut s, 0.0, 5.0);
    let x2 = fixed(&mut s, 1.0, 5.0);
    let free = pt(&mut s, 0.8, 5.5);
    let (l1, l2) = (seg(&mut s, o, x1), seg(&mut s, o, r1));
    let (l3, l4) = (seg(&mut s, o2, x2), seg(&mut s, o2, free));
    s.add_constraint(Constraint::Length {
        line: l4,
        value: 1.0,
    })
    .unwrap();
    s.add_extended_constraint(X::EqualAngle {
        a: l1,
        b: l2,
        c: l3,
        d: l4,
    })
    .unwrap();
    assert_solved(&mut s);
    assert!(close(xy(&s, free), [theta.cos(), 5.0 + theta.sin()], TOL));
}

#[test]
fn signed_distance_and_parallel_offset_pick_the_side() {
    let mut s = Sketch::new();
    let (a, b) = (fixed(&mut s, 0.0, 0.0), fixed(&mut s, 4.0, 0.0));
    let base = seg(&mut s, a, b);
    let below = pt(&mut s, 1.0, 0.5);
    s.add_extended_constraint(X::SignedDistancePointLine {
        point: below,
        line: base,
        value: -2.0,
    })
    .unwrap();
    // A free line above the base, offset to the right (negative) side.
    let (c, d) = (pt(&mut s, 0.0, 1.0), pt(&mut s, 4.0, 1.5));
    let other = seg(&mut s, c, d);
    s.add_extended_constraint(X::ParallelOffset {
        a: base,
        b: other,
        value: -3.0,
    })
    .unwrap();
    assert_solved(&mut s);
    // Minimum-norm motion of a point toward a line is perpendicular.
    assert!(close(xy(&s, below), [1.0, -2.0], TOL));
    for q in [c, d] {
        assert!((xy(&s, q)[1] + 3.0).abs() <= TOL, "{:?}", xy(&s, q));
    }
}

#[test]
fn sided_tangent_selects_the_requested_tangent_not_the_nearest() {
    // Unit circle, external point P = (3, 0): tangent points
    // (1/3, +-sqrt(8)/3). The free end starts next to the upper one; the
    // requested side (center to the right of P -> Q) is the lower one.
    let mut s = Sketch::new();
    let c = fixed(&mut s, 0.0, 0.0);
    let circle = CurveId::Circle(s.add_circle(c, 1.0, false).unwrap());
    s.add_constraint(Constraint::Radius {
        curve: circle,
        value: 1.0,
    })
    .unwrap();
    let p = fixed(&mut s, 3.0, 0.0);
    let q = pt(&mut s, 0.5, 1.5);
    let line = seg(&mut s, p, q);
    s.add_constraint(Constraint::Length {
        line,
        value: 8.0_f64.sqrt(),
    })
    .unwrap();
    s.add_extended_constraint(X::TangentLineCurveSided {
        line,
        curve: circle,
        side: LineSide::Right,
    })
    .unwrap();
    assert_solved(&mut s);
    let t = [1.0 / 3.0, -(8.0_f64.sqrt()) / 3.0];
    assert!(close(xy(&s, q), t, TOL), "{:?}", xy(&s, q));
    // Definition check: the center is at distance r on the right.
    let d = sub(xy(&s, q), [3.0, 0.0]);
    let signed = cross(d, sub([0.0, 0.0], [3.0, 0.0])) / norm(d);
    assert!((signed + 1.0).abs() <= TOL);
}

#[test]
fn contact_tangency_honours_external_versus_internal() {
    // Circle r = 2 at the origin; contact (2, 0) fixed on it. An arc of
    // radius 0.5 starting at the contact has its center at (2.5, 0)
    // (external) or (1.5, 0) (internal). Start near the internal one and
    // request external: the contact form must not keep the nearest.
    for (kind, start, expected) in [
        (TangencyKind::External, [1.6, 0.1], [2.5, 0.0]),
        (TangencyKind::Internal, [2.4, -0.1], [1.5, 0.0]),
    ] {
        let mut s = Sketch::new();
        let o = fixed(&mut s, 0.0, 0.0);
        let big = CurveId::Circle(s.add_circle(o, 2.0, false).unwrap());
        s.add_constraint(Constraint::Radius {
            curve: big,
            value: 2.0,
        })
        .unwrap();
        let t = fixed(&mut s, 2.0, 0.0);
        s.add_constraint(Constraint::PointOnCurve {
            point: t,
            curve: big,
        })
        .unwrap();
        let c2 = pt(&mut s, start[0], start[1]);
        let end = pt(&mut s, start[0], start[1] + 0.5);
        let small = CurveId::Arc(s.add_arc(c2, t, end, false).unwrap());
        s.add_constraint(Constraint::Radius {
            curve: small,
            value: 0.5,
        })
        .unwrap();
        s.add_constraint(Constraint::TangentCurves {
            a: big,
            b: small,
            kind,
        })
        .unwrap();
        assert_solved(&mut s);
        assert!(
            close(xy(&s, c2), expected, TOL),
            "{kind:?}: {:?}",
            xy(&s, c2)
        );
    }
}

#[test]
fn extended_constraints_share_the_id_space_and_round_trip() {
    let mut s = Sketch::new();
    let (a, b) = (pt(&mut s, 0.0, 0.0), pt(&mut s, 2.0, 0.0));
    let line = seg(&mut s, a, b);
    let h = s.add_constraint(Constraint::Horizontal { line }).unwrap();
    let x = s
        .add_extended_constraint(X::SignedDistancePointLine {
            point: a,
            line,
            value: 0.0,
        })
        .unwrap();
    assert_eq!((h.raw(), x.raw()), (0, 1));
    assert_eq!(s.constraint(x), Err(SketchError::ExtendedConstraint(x)));
    assert_eq!(
        s.remove_constraint(x),
        Err(SketchError::ExtendedConstraint(x))
    );
    assert!(s.extended_constraint(h).is_err());
    assert_eq!(s.constraints().count(), 1);
    assert_eq!(s.extended_constraints().count(), 1);
    assert_eq!(s.all_constraints().count(), 2);
    // Snapshot round trip keeps both tables and the shared id issuance.
    let snap = s.snapshot();
    assert_eq!(snap.extended_constraints.len(), 1);
    let rebuilt = Sketch::from_snapshot(&snap).unwrap();
    assert_eq!(rebuilt, s);
    // An id listed in both tables is refused.
    let mut bad = snap.clone();
    bad.extended_constraints[0].0 = h;
    assert_eq!(
        Sketch::from_snapshot(&bad),
        Err(SketchError::InvalidSnapshot)
    );
    // Removing the line cascades to the extended constraint too.
    assert_eq!(s.remove_line(line).unwrap(), vec![h, x]);
    assert!(matches!(
        s.add_any_constraint(AnyConstraint::Extended(X::ArcLength {
            arc: crate::ArcId::from_raw(0),
            value: 1.0
        })),
        Err(SketchError::UnknownArc(_))
    ));
    assert_eq!(
        s.solve(&SolveOptions::default()).status,
        SolveStatus::Solved
    );
}
