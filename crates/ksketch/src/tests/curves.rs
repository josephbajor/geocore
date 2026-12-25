//! Ellipses, splines, and the constraint kinds added with them. Oracles:
//! central differences, closed-form ellipse geometry, the textbook uniform
//! B-spline basis, and defining properties of an interpolating C2 cubic.

#![allow(clippy::disallowed_methods)] // test oracles use platform libm

use core::f64::consts::PI;

use super::{assert_solved, close, pt, seg, solve, xy};
use crate::system::System;
use crate::{
    BSplineForm, Constraint as K, ConstraintStatus, ExtendedConstraint as X, PointId,
    ProfileSource as S, Sketch, SketchError, SplineCurve, SplineId, SplineKind,
};

fn points(s: &mut Sketch, at: &[(f64, f64)]) -> Vec<PointId> {
    at.iter().map(|&(x, y)| pt(s, x, y)).collect()
}

const WAVE: [(f64, f64); 6] = [
    (0.0, 0.0),
    (1.0, 1.4),
    (2.7, 0.9),
    (3.1, -0.8),
    (5.0, -1.1),
    (6.2, 0.4),
];

#[test]
fn jacobians_of_the_new_kinds_match_central_differences() {
    let mut s = Sketch::new();
    let p = points(&mut s, &[(0.3, 0.2), (3.4, 1.1), (2.0, 2.1), (-1.0, 1.9)]);
    let l = seg(&mut s, p[2], p[3]);
    let e = s.add_ellipse(p[0], p[1], 1.7, true).unwrap();
    let ends = points(&mut s, &[(3.2, 1.6), (-2.5, 0.6)]);
    let ea = s.add_elliptic_arc(e, ends[0], ends[1], false).unwrap();
    let a = points(&mut s, &[(8.0, 1.0), (9.1, 1.3), (7.7, 2.2)]);
    let arc = s.add_arc(a[0], a[1], a[2], false).unwrap();
    let circle = s.add_circle(a[2], 0.8, false).unwrap();
    let w = points(&mut s, &WAVE);
    let handles = points(&mut s, &[(0.1, 0.6), (6.1, 0.9)]);
    let natural = s.add_spline(SplineKind::Interpolated, &w, false).unwrap();
    let handled = s.add_spline(SplineKind::Interpolated, &w, false).unwrap();
    s.set_spline_handles(handled, Some(handles[0]), Some(handles[1]))
        .unwrap();
    let control = s.add_spline(SplineKind::Control, &w, false).unwrap();
    let near = points(&mut s, &[(2.1, 1.6), (-0.8, -0.3), (4.1, -1.5), (0.4, 1.2)]);
    let mut kinds = vec![
        X::ArcSweep { arc, value: 1.1 },
        X::Direction {
            line: l,
            value: 2.0,
        },
        X::RadiusOffset {
            a: arc.into(),
            b: circle.into(),
            value: -0.2,
        },
        X::Rotated {
            center: p[0],
            point: p[1],
            image: p[2],
            value: 0.7,
        },
        X::EqualOffset {
            a: p[0],
            b: p[1],
            c: p[2],
            d: p[3],
        },
        X::MidpointOf {
            point: p[0],
            a: p[1],
            b: p[2],
        },
        X::PointOnEllipse {
            point: p[3],
            ellipse: e,
        },
        X::PointOnEllipticArc {
            point: near[1],
            arc: ea,
        },
        X::PointOnEllipticArc {
            point: near[3],
            arc: ea,
        },
        X::SemiAxis {
            ellipse: e,
            value: 2.0,
        },
        X::MinorSemiAxis {
            ellipse: e,
            value: 2.0,
        },
        X::TangentLineEllipse {
            line: l,
            ellipse: e,
        },
    ];
    for spline in [natural, handled, control] {
        for &point in &near[..3] {
            kinds.push(X::PointOnSpline { point, spline });
        }
    }
    let joins = [
        (w[0], S::Spline(natural), S::Line(l)),
        (w[5], S::Spline(handled), S::Arc(arc)),
        (w[0], S::Spline(handled), S::Ellipse(e)),
        (w[5], S::Spline(control), S::Spline(natural)),
        (ends[0], S::EllipticArc(ea), S::Circle(circle)),
        (a[1], S::Arc(arc), S::EllipticArc(ea)),
    ];
    for (point, a, b) in joins {
        kinds.push(X::TangentAt { point, a, b });
        kinds.push(X::CurvatureAt { point, a, b });
    }
    for k in &kinds {
        s.add_extended_constraint(*k).unwrap();
    }
    let sys = System::build(&s).unwrap();
    assert_eq!(sys.groups.len(), kinds.len() + 2);
    super::jacobian::check_rows(&sys);
}

/// Basis recursion of Cox and de Boor, straight from the definition.
fn de_boor(form: &BSplineForm, t: f64) -> [f64; 2] {
    fn basis(u: &[f64], i: usize, p: usize, t: f64) -> f64 {
        if p == 0 {
            return f64::from(u8::from(u[i] <= t && t < u[i + 1]));
        }
        let part = |num: f64, den: f64| if den > 0.0 { num / den } else { 0.0 };
        part(t - u[i], u[i + p] - u[i]) * basis(u, i, p - 1, t)
            + part(u[i + p + 1] - t, u[i + p + 1] - u[i + 1]) * basis(u, i + 1, p - 1, t)
    }
    let mut out = [0.0; 2];
    for (i, c) in form.control_points.iter().enumerate() {
        let w = basis(&form.knots, i, form.degree, t);
        out = [out[0] + w * c[0], out[1] + w * c[1]];
    }
    out
}

fn sample(c: &SplineCurve) -> Vec<f64> {
    let end = *c.breaks.last().unwrap();
    (0..50).map(|i| end * f64::from(i) / 50.0).collect()
}

#[test]
fn interpolating_splines_are_the_c2_cubics_through_their_points() {
    let mut s = Sketch::new();
    let w = points(&mut s, &WAVE);
    let id = s.add_spline(SplineKind::Interpolated, &w, false).unwrap();
    let c = s.spline_curve(id).unwrap();
    // Natural ends and continuous second derivatives: finite differences of
    // the first derivative on each side of every break.
    let h = 1e-6;
    let end = *c.breaks.last().unwrap();
    assert!(c.curvature(0.0).abs() < 1e-12 && c.curvature(end).abs() < 1e-12);
    for (i, &(x, y)) in WAVE.iter().enumerate() {
        let t = c.breaks[i];
        assert!(close(c.point(t), [x, y], 1e-14), "{i}");
        if i == 0 || i == 5 {
            continue;
        }
        let chord = (WAVE[i].0 - WAVE[i - 1].0).hypot(WAVE[i].1 - WAVE[i - 1].1);
        assert!((t - c.breaks[i - 1] - chord).abs() < 1e-14);
        for axis in 0..2 {
            let d = |t: f64| c.derivative(t)[axis];
            let left = (d(t) - d(t - h)) / h;
            let right = (d(t + h) - d(t)) / h;
            assert!((left - right).abs() < 1e-4, "{i}: {left} {right}");
        }
    }
    let form = c.bspline();
    assert_eq!(form.knots.len(), form.control_points.len() + 4);
    for t in sample(&c) {
        assert!(close(de_boor(&form, t), c.point(t), 1e-13));
    }
    // A handle is the direction and a third of the end derivative.
    let q = points(&mut s, &[(0.5, 0.2)]);
    s.set_spline_handles(id, Some(q[0]), None).unwrap();
    let c = s.spline_curve(id).unwrap();
    assert!(close(c.pieces[0][1], [0.5, 0.2], 1e-15));
    let back = c.reversed();
    for t in sample(&c) {
        assert!(close(back.point(end - t), c.point(t), 1e-13));
    }
}

#[test]
fn control_splines_are_uniform_clamped_b_splines() {
    let mut s = Sketch::new();
    let w = points(&mut s, &WAVE);
    let id = s.add_spline(SplineKind::Control, &w, false).unwrap();
    let c = s.spline_curve(id).unwrap();
    let form = BSplineForm {
        degree: 3,
        knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0],
        control_points: WAVE.iter().map(|&(x, y)| [x, y]).collect(),
    };
    for t in sample(&c) {
        assert!(close(de_boor(&form, t), c.point(t), 1e-13), "{t}");
    }
    let mine = c.bspline();
    assert_eq!(mine.knots, form.knots);
    for (a, b) in mine.control_points.iter().zip(&form.control_points) {
        assert!(close(*a, *b, 1e-13));
    }
}

#[test]
fn ellipse_constraints_match_closed_forms() {
    let mut s = Sketch::new();
    let p = points(&mut s, &[(0.0, 0.0), (4.5, 0.2), (3.0, 1.0)]);
    s.fix_point(p[0]).unwrap();
    s.add_constraint(K::HorizontalPoints { a: p[0], b: p[1] })
        .unwrap();
    let e = s.add_ellipse(p[0], p[1], 1.0, true).unwrap();
    s.add_extended_constraint(X::SemiAxis {
        ellipse: e,
        value: 5.0,
    })
    .unwrap();
    let minor = s
        .add_extended_constraint(X::MinorSemiAxis {
            ellipse: e,
            value: 2.0,
        })
        .unwrap();
    s.add_extended_constraint(X::PointOnEllipse {
        point: p[2],
        ellipse: e,
    })
    .unwrap();
    s.add_constraint(K::HorizontalDistance {
        a: p[0],
        b: p[2],
        value: 3.0,
    })
    .unwrap();
    // A tangent at 45 degrees lies sqrt((a^2 + b^2) / 2) from the center.
    let q = points(&mut s, &[(1.0, 5.0), (4.0, 1.0)]);
    let line = seg(&mut s, q[0], q[1]);
    s.add_extended_constraint(X::Direction {
        line,
        value: -PI / 4.0,
    })
    .unwrap();
    s.add_extended_constraint(X::TangentLineEllipse { line, ellipse: e })
        .unwrap();
    for b in [2.0, 0.3, 4.9, 7.0] {
        s.set_dimension(minor, b).unwrap();
        let d = assert_solved(&mut s).diagnostics.unwrap();
        // The line slides along itself and stretches.
        assert_eq!(d.dof, 2);
        assert!(close(xy(&s, p[2]), [3.0, b * 0.8], 1e-8));
        let gap = s
            .measure(K::DistancePointLine {
                point: p[0],
                line,
                value: 0.0,
            })
            .unwrap();
        assert!((gap - ((25.0 + b * b) / 2.0).sqrt()).abs() < 1e-8, "{b}");
    }
}

/// A line along the x axis ending at the origin, continued by a spline to
/// `(6, 3)`, with an arc of radius 4 leaving upwards beyond.
fn joined(kind: SplineKind) -> (Sketch, SplineId, PointId) {
    let mut s = Sketch::new();
    let p = points(&mut s, &[(-3.0, 0.0), (0.0, 0.0)]);
    let line = seg(&mut s, p[0], p[1]);
    for &q in &p {
        s.fix_point(q).unwrap();
    }
    let mid = points(&mut s, &[(2.0, 0.6), (4.5, 1.3), (6.0, 3.0)]);
    s.fix_point(mid[2]).unwrap();
    let spline = s
        .add_spline(kind, &[p[1], mid[0], mid[1], mid[2]], false)
        .unwrap();
    if kind == SplineKind::Interpolated {
        // A natural end is straight; only an end with a handle can bend.
        let h = points(&mut s, &[(0.7, 0.1), (5.9, 2.2)]);
        s.set_spline_handles(spline, Some(h[0]), Some(h[1]))
            .unwrap();
    }
    let arc_points = points(&mut s, &[(2.0, 3.0), (2.0, 7.0)]);
    let arc = s
        .add_arc(arc_points[0], mid[2], arc_points[1], false)
        .unwrap();
    for q in arc_points {
        s.fix_point(q).unwrap();
    }
    for (point, other) in [(p[1], S::Line(line)), (mid[2], S::Arc(arc))] {
        let (a, b) = (S::Spline(spline), other);
        s.add_extended_constraint(X::TangentAt { point, a, b })
            .unwrap();
        s.add_extended_constraint(X::CurvatureAt { point, a, b })
            .unwrap();
    }
    (s, spline, mid[2])
}

#[test]
fn splines_join_lines_and_arcs_with_continuous_curvature() {
    for kind in [SplineKind::Control, SplineKind::Interpolated] {
        let (mut s, spline, _) = joined(kind);
        assert_solved(&mut s);
        let c = s.spline_curve(spline).unwrap();
        let end = *c.breaks.last().unwrap();
        let (d0, d1) = (c.derivative(0.0), c.derivative(end));
        assert!(
            d0[0] > 0.0 && (d0[1] / d0[0]).abs() < 1e-8,
            "{kind:?} {d0:?}"
        );
        // The arc of radius 4 leaves (6, 3) straight up, turning left.
        assert!(
            d1[1] > 0.0 && (d1[0] / d1[1]).abs() < 1e-8,
            "{kind:?} {d1:?}"
        );
        assert!(c.curvature(0.0).abs() < 1e-8);
        assert!((c.curvature(end) - 0.25).abs() < 1e-8);
    }
}

#[test]
fn points_ride_on_splines_and_stop_at_their_ends() {
    let mut s = Sketch::new();
    let w = points(&mut s, &WAVE);
    for &p in &w {
        s.fix_point(p).unwrap();
    }
    let spline = s.add_spline(SplineKind::Interpolated, &w, false).unwrap();
    let p = pt(&mut s, 2.0, 1.5);
    s.add_extended_constraint(X::PointOnSpline { point: p, spline })
        .unwrap();
    let d = assert_solved(&mut s).diagnostics.unwrap();
    assert_eq!(d.dof, 1);
    let c = s.spline_curve(spline).unwrap();
    let gap = |q: [f64; 2]| {
        let end = *c.breaks.last().unwrap();
        let dist = |t: f64| (c.point(t)[0] - q[0]).hypot(c.point(t)[1] - q[1]);
        // Dense samples, zoomed in around the best one.
        let (mut at, mut step) = (0.5 * end, end / 1000.0);
        for _ in 0..8 {
            let samples = (-500..=500).map(|i| (at + step * f64::from(i)).clamp(0.0, end));
            at = samples
                .min_by(|a, b| dist(*a).total_cmp(&dist(*b)))
                .unwrap();
            step *= 0.01;
        }
        dist(at)
    };
    assert!(gap(xy(&s, p)) < 1e-9);
    // The crossing of x = 4 is found, wherever the point starts.
    let x = s
        .add_constraint(K::HorizontalDistance {
            a: w[0],
            b: p,
            value: 4.0,
        })
        .unwrap();
    assert_solved(&mut s);
    assert!((xy(&s, p)[0] - 4.0).abs() < 1e-9 && gap(xy(&s, p)) < 1e-9);
    s.remove_constraint(x).unwrap();
    // Pulled far beyond the end, the point stops there.
    let r = s
        .drag(p, 9.0, 1.5, &crate::SolveOptions::default())
        .unwrap();
    assert_eq!(r.status, crate::SolveStatus::Solved);
    assert!(close(xy(&s, p), [6.2, 0.4], 1e-8), "{:?}", xy(&s, p));
}

#[test]
fn patterns_space_points_evenly() {
    let mut s = Sketch::new();
    let c = pt(&mut s, 1.0, 2.0);
    s.fix_point(c).unwrap();
    let ring = points(
        &mut s,
        &[
            (4.0, 2.2),
            (2.0, 4.0),
            (-1.0, 3.0),
            (-1.0, 0.0),
            (2.0, -1.0),
        ],
    );
    let ids = s.space_on_circle(c, &ring).unwrap();
    assert_eq!(ids.len(), 4);
    let radius = s
        .add_constraint(K::Distance {
            a: c,
            b: ring[0],
            value: 3.0,
        })
        .unwrap();
    s.add_constraint(K::HorizontalPoints { a: c, b: ring[0] })
        .unwrap();
    for r in [3.0, 0.01, 700.0] {
        s.set_dimension(radius, r).unwrap();
        let d = assert_solved(&mut s).diagnostics.unwrap();
        assert_eq!(d.status, ConstraintStatus::FullyConstrained);
        for (i, &p) in ring.iter().enumerate() {
            let t = 2.0 * PI * i as f64 / 5.0;
            let want = [1.0 + r * t.cos(), 2.0 + r * t.sin()];
            assert!(close(xy(&s, p), want, 1e-9 * r.max(1.0)));
        }
    }
    let row = points(&mut s, &[(0.0, 9.0), (1.2, 9.1), (1.9, 9.0), (6.0, 12.0)]);
    s.space_evenly(&row).unwrap();
    s.fix_point(row[0]).unwrap();
    s.fix_point(row[3]).unwrap();
    assert_solved(&mut s);
    assert!(close(xy(&s, row[1]), [2.0, 10.0], 1e-9));
    assert!(close(xy(&s, row[2]), [4.0, 11.0], 1e-9));
    assert_eq!(s.space_evenly(&row[..2]), Ok(Vec::new()));
}

#[test]
fn driven_dimensions_report_without_constraining() {
    // A 3-4-5 triangle dimensioned by its legs.
    let mut s = Sketch::new();
    let p = points(&mut s, &[(0.0, 0.0), (3.0, 0.1), (0.1, 4.0)]);
    s.fix_point(p[0]).unwrap();
    let legs = [seg(&mut s, p[0], p[1]), seg(&mut s, p[0], p[2])];
    let hyp = seg(&mut s, p[1], p[2]);
    s.add_constraint(K::Horizontal { line: legs[0] }).unwrap();
    s.add_constraint(K::Vertical { line: legs[1] }).unwrap();
    let mut leg = Vec::new();
    for (line, value) in [(legs[0], 3.0), (legs[1], 4.0)] {
        leg.push(s.add_constraint(K::Length { line, value }).unwrap());
    }
    let length = s
        .add_driven_dimension(K::Length {
            line: hyp,
            value: 0.0,
        })
        .unwrap();
    let angle = s
        .add_driven_dimension(X::Direction {
            line: hyp,
            value: 0.0,
        })
        .unwrap();
    let d = assert_solved(&mut s).diagnostics.unwrap();
    assert_eq!(d.status, ConstraintStatus::FullyConstrained);
    assert!((s.driven_value(length).unwrap() - 5.0).abs() < 1e-9);
    assert!((s.driven_value(angle).unwrap() - (PI - (4.0_f64 / 3.0).atan())).abs() < 1e-9);
    s.set_dimension(leg[0], 9.6).unwrap();
    assert_solved(&mut s);
    assert!((s.driven_value(length).unwrap() - 10.4).abs() < 1e-9);
    let rebuilt = Sketch::from_snapshot(&s.snapshot()).unwrap();
    assert_eq!(rebuilt, s);
    // Driving it instead of a leg keeps the sketch fully constrained.
    s.remove_constraint(leg[0]).unwrap();
    let id = s.drive(length).unwrap();
    s.set_dimension(id, 5.0).unwrap();
    assert_solved(&mut s);
    assert!((xy(&s, p[1])[0] - 3.0).abs() < 1e-9);
    assert_eq!(
        s.driven_value(length),
        Err(SketchError::UnknownDriven(length))
    );
    assert!(matches!(
        s.add_driven_dimension(K::Horizontal { line: hyp }),
        Err(SketchError::NotDimensional(_))
    ));
    s.remove_line(hyp).unwrap();
    assert_eq!(s.driven_dimensions().count(), 0);
}

#[test]
fn arc_sweeps_and_curve_edits_are_validated() {
    let mut s = Sketch::new();
    let p = points(&mut s, &[(0.0, 0.0), (2.0, 0.0), (0.0, 2.1), (5.0, 5.0)]);
    s.fix_point(p[0]).unwrap();
    s.fix_point(p[1]).unwrap();
    let arc = s.add_arc(p[0], p[1], p[2], false).unwrap();
    let sweep = s
        .add_extended_constraint(X::ArcSweep {
            arc,
            value: PI / 2.0,
        })
        .unwrap();
    for deg in [90.0_f64, 5.0, 179.0, 300.0, 355.0, 45.0] {
        let t = deg.to_radians();
        s.set_dimension(sweep, t).unwrap();
        let d = assert_solved(&mut s).diagnostics.unwrap();
        // Only the unused point is free.
        assert_eq!(d.dof, 2);
        assert!(close(xy(&s, p[2]), [2.0 * t.cos(), 2.0 * t.sin()], 1e-8));
    }
    for bad in [0.0, 2.0 * PI, -1.0, f64::NAN] {
        assert!(matches!(
            s.set_dimension(sweep, bad),
            Err(SketchError::InvalidValue { .. })
        ));
    }
    let e = s.add_ellipse(p[0], p[1], 1.0, true).unwrap();
    let ea = s.add_elliptic_arc(e, p[1], p[2], false).unwrap();
    assert_eq!(s.remove_ellipse(e), Err(SketchError::EllipseInUse(e)));
    s.remove_elliptic_arc(ea).unwrap();
    s.remove_ellipse(e).unwrap();
    assert_eq!(
        s.add_spline(SplineKind::Control, &p[..3], false),
        Err(SketchError::InvalidSpline)
    );
    assert_eq!(
        s.add_spline(SplineKind::Interpolated, &[p[0], p[0], p[1]], false),
        Err(SketchError::DegenerateReference)
    );
    let spline = s.add_spline(SplineKind::Interpolated, &p, false).unwrap();
    let line = seg(&mut s, p[1], p[2]);
    let inner = X::TangentAt {
        point: p[1],
        a: S::Spline(spline),
        b: S::Line(line),
    };
    assert_eq!(
        s.add_extended_constraint(inner),
        Err(SketchError::NotAtSplineEnd {
            point: p[1],
            spline
        })
    );
    assert_eq!(s.remove_point(p[3]), Err(SketchError::PointInUse(p[3])));
    // Coincident neighbors cannot be interpolated: typed, nothing moves.
    s.move_point(p[3], 0.0, 0.0).unwrap();
    s.move_point(p[2], 0.0, 0.0).unwrap();
    assert_eq!(
        s.spline_curve(spline),
        Err(SketchError::DegenerateSpline(spline))
    );
    let before = super::bits(&s);
    s.add_extended_constraint(X::PointOnSpline {
        point: p[0],
        spline,
    })
    .unwrap();
    assert_ne!(solve(&mut s).status, crate::SolveStatus::Solved);
    assert_eq!(super::bits(&s), before);
}
