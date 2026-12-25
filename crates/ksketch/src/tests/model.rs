//! Sketch model: stable ids, editing errors, snapshot round trip.

use kcore::error::ClassifiedError;

use super::{pt, seg};
use crate::{
    ArcId, Constraint, ConstraintId, CurveId, LineId, PointId, ProfileSource, Sketch, SketchError,
    SketchSnapshot, error_code,
};

#[test]
fn ids_are_stable_and_never_reused() {
    let mut s = Sketch::new();
    let a = pt(&mut s, 0.0, 0.0);
    let b = pt(&mut s, 1.0, 0.0);
    let c = pt(&mut s, 2.0, 0.0);
    assert_eq!([a.raw(), b.raw(), c.raw()], [0, 1, 2]);
    s.remove_point(b).unwrap();
    let d = pt(&mut s, 3.0, 0.0);
    assert_eq!(d.raw(), 3);
    assert_eq!(s.point(c).unwrap().x, 2.0);
    assert_eq!(s.point(b), Err(SketchError::UnknownPoint(b)));
    let ids: Vec<PointId> = s.points().map(|(id, _)| id).collect();
    assert_eq!(ids, vec![a, c, d]);
}

#[test]
fn removal_rules() {
    let mut s = Sketch::new();
    let (a, b, c) = (
        pt(&mut s, 0.0, 0.0),
        pt(&mut s, 1.0, 0.0),
        pt(&mut s, 0.0, 1.0),
    );
    let line = seg(&mut s, a, b);
    let arc = s.add_arc(a, b, c, false).unwrap();
    let h = s.add_constraint(Constraint::Horizontal { line }).unwrap();
    let r = s
        .add_constraint(Constraint::Radius {
            curve: CurveId::Arc(arc),
            value: 1.0,
        })
        .unwrap();
    let fix = s.fix_point(c).unwrap();
    assert_eq!(s.remove_point(a), Err(SketchError::PointInUse(a)));
    assert_eq!(s.remove_line(line).unwrap(), vec![h]);
    assert_eq!(s.remove_arc(arc).unwrap(), vec![r]);
    assert_eq!(s.remove_point(c).unwrap(), vec![fix]);
    assert_eq!(s.constraints().count(), 0);
    assert_eq!(s.remove_line(line), Err(SketchError::UnknownLine(line)));
}

#[test]
fn invalid_edits_are_refused_with_typed_errors() {
    let mut s = Sketch::new();
    let a = pt(&mut s, 0.0, 0.0);
    let b = pt(&mut s, 1.0, 0.0);
    let line = seg(&mut s, a, b);
    let ghost = PointId::from_raw(99);
    let h = s.add_constraint(Constraint::Horizontal { line }).unwrap();
    let len = s
        .add_constraint(Constraint::Length { line, value: 1.0 })
        .unwrap();
    let cases: Vec<(Result<(), SketchError>, SketchError)> = vec![
        (
            s.add_point(f64::NAN, 0.0).map(|_| ()),
            SketchError::InvalidValue { value: f64::NAN },
        ),
        (
            s.add_line(a, a, false).map(|_| ()),
            SketchError::DegenerateReference,
        ),
        (
            s.add_line(a, ghost, false).map(|_| ()),
            SketchError::UnknownPoint(ghost),
        ),
        (
            s.add_circle(a, -1.0, false).map(|_| ()),
            SketchError::InvalidValue { value: -1.0 },
        ),
        (
            s.add_arc(a, b, b, false).map(|_| ()),
            SketchError::DegenerateReference,
        ),
        (
            s.add_constraint(Constraint::Length { line, value: 0.0 })
                .map(|_| ()),
            SketchError::InvalidValue { value: 0.0 },
        ),
        (
            s.add_constraint(Constraint::Horizontal {
                line: LineId::from_raw(7),
            })
            .map(|_| ()),
            SketchError::UnknownLine(LineId::from_raw(7)),
        ),
        (
            s.add_constraint(Constraint::Radius {
                curve: CurveId::Arc(ArcId::from_raw(0)),
                value: 1.0,
            })
            .map(|_| ()),
            SketchError::UnknownArc(ArcId::from_raw(0)),
        ),
        (s.set_dimension(h, 2.0), SketchError::NotDimensional(h)),
        (
            s.set_dimension(len, -2.0),
            SketchError::InvalidValue { value: -2.0 },
        ),
        (
            s.set_dimension(ConstraintId::from_raw(50), 1.0),
            SketchError::UnknownConstraint(ConstraintId::from_raw(50)),
        ),
        (
            s.move_point(a, f64::INFINITY, 0.0),
            SketchError::InvalidValue {
                value: f64::INFINITY,
            },
        ),
    ];
    for (got, expected) in cases {
        let err = got.unwrap_err();
        // NaN payloads compare unequal; compare codes and shape instead.
        assert_eq!(err.code(), expected.code(), "{err:?}");
        assert_eq!(format!("{err:?}"), format!("{expected:?}"));
    }
    // Refused edits left the sketch untouched.
    assert_eq!(s.points().count(), 2);
    assert_eq!(s.constraint(len).unwrap().dimension(), Some(1.0));
    assert!(error_code::ALL.contains(&SketchError::IdSpaceExhausted.code()));
}

#[test]
fn snapshot_round_trip_preserves_ids_and_future_issuance() {
    let mut s = Sketch::new();
    let p: Vec<_> = (0..5)
        .map(|i| pt(&mut s, f64::from(i), 0.5 * f64::from(i)))
        .collect();
    let l0 = seg(&mut s, p[0], p[1]);
    let l1 = seg(&mut s, p[2], p[3]);
    let k = s.add_circle(p[4], 2.0, true).unwrap();
    let arc = s.add_arc(p[0], p[2], p[3], false).unwrap();
    s.add_constraint(Constraint::Parallel { a: l0, b: l1 })
        .unwrap();
    let gone = s
        .add_constraint(Constraint::Horizontal { line: l0 })
        .unwrap();
    s.add_constraint(Constraint::Radius {
        curve: CurveId::Circle(k),
        value: 2.0,
    })
    .unwrap();
    s.remove_constraint(gone).unwrap();
    s.remove_line(l1).unwrap(); // also removes the Parallel constraint
    s.set_construction(ProfileSource::Arc(arc), true).unwrap();
    let snap = s.snapshot();
    let mut rebuilt = Sketch::from_snapshot(&snap).unwrap();
    assert_eq!(rebuilt, s);
    assert_eq!(rebuilt.snapshot(), snap);
    // Both issue the same next ids.
    assert_eq!(
        s.add_point(9.0, 9.0).unwrap(),
        rebuilt.add_point(9.0, 9.0).unwrap()
    );
    assert_eq!(seg(&mut s, p[0], p[4]), seg(&mut rebuilt, p[0], p[4]));
    assert_eq!(seg(&mut s, p[0], p[4]).raw(), 3);
}

#[test]
fn malformed_snapshots_are_refused() {
    let mut s = Sketch::new();
    let a = pt(&mut s, 0.0, 0.0);
    let b = pt(&mut s, 1.0, 0.0);
    seg(&mut s, a, b);
    let good = s.snapshot();
    let mut unordered = good.clone();
    unordered.points.reverse();
    let mut out_of_range = good.clone();
    out_of_range.next_point = 1;
    let mut dangling = good.clone();
    dangling.points.pop();
    let huge = SketchSnapshot {
        next_point: u32::MAX,
        ..SketchSnapshot::default()
    };
    let mut bad_value = good.clone();
    bad_value.points[0].1.x = f64::NAN;
    let cases = [
        (unordered, SketchError::InvalidSnapshot),
        (out_of_range, SketchError::InvalidSnapshot),
        (dangling, SketchError::UnknownPoint(b)),
        (huge, SketchError::InvalidSnapshot),
        (bad_value, SketchError::InvalidSnapshot),
    ];
    for (snap, expected) in cases {
        assert_eq!(Sketch::from_snapshot(&snap), Err(expected));
    }
}
