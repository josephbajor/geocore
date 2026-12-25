//! Fillets, chamfers, and offsets. Oracles: closed-form areas of the
//! rounded, cut, and offset shapes as functions of the dimensions alone.

#![allow(clippy::disallowed_methods)] // test oracles use platform libm

use core::f64::consts::PI;

use super::audit::{all, area};
use super::{assert_solved, pt, seg, xy};
use crate::{
    Constraint as K, ConstraintId, ExtendedConstraint as X, LineId, PointId, ProfileSource as S,
    Sketch, SketchError, SplineKind,
};

/// Solves; everything determined, nothing redundant.
fn settled(s: &mut Sketch) {
    let d = assert_solved(s).diagnostics.unwrap();
    assert_eq!(
        (d.dof, &d.redundant[..], &d.conflicting[..]),
        (0, &[][..], &[][..])
    );
}

fn total(s: &Sketch) -> f64 {
    area(&s.profiles().unwrap())
}

fn dist(s: &Sketch, a: PointId, b: PointId) -> f64 {
    let (a, b) = (xy(s, a), xy(s, b));
    (a[0] - b[0]).hypot(a[1] - b[1])
}

/// Rectangle with a fixed corner and two length dimensions.
fn rectangle(w: f64, h: f64) -> (Sketch, [PointId; 4], [LineId; 4], [ConstraintId; 2]) {
    let mut s = Sketch::new();
    let p = [(0.0, 0.0), (w, 0.0), (w, h), (0.0, h)].map(|(x, y)| pt(&mut s, x, y));
    let l = [0, 1, 2, 3].map(|i| seg(&mut s, p[i], p[(i + 1) % 4]));
    s.fix_point(p[0]).unwrap();
    for i in [0, 2] {
        s.add_constraint(K::Horizontal { line: l[i] }).unwrap();
        s.add_constraint(K::Vertical { line: l[i + 1] }).unwrap();
    }
    let dims = [(l[0], w), (l[1], h)]
        .map(|(line, value)| s.add_constraint(K::Length { line, value }).unwrap());
    (s, p, l, dims)
}

#[test]
fn filleted_and_chamfered_rectangle_keeps_its_dimensions() {
    let (mut s, p, l, [wide, high]) = rectangle(40.0, 20.0);
    let edge = s.add_constraint(K::Distance {
        a: p[0],
        b: p[2],
        value: 1.0,
    });
    s.remove_constraint(edge.unwrap()).unwrap();
    let mut radii = Vec::new();
    for (corner, r) in [(p[0], 3.0), (p[1], 5.0), (p[2], 2.0)] {
        let f = s.fillet(corner, r).unwrap();
        radii.push(f.radius);
        settled(&mut s);
    }
    let cut = s.chamfer(p[3], [4.0, 6.0]).unwrap();
    // Lines by id: the bottom and top (0, 2) before the sides (1, 3).
    assert_eq!(cut.segments, [S::Line(l[2]), S::Line(l[3])]);
    settled(&mut s);
    let want = |w: f64, h: f64, r: [f64; 3], c: [f64; 2]| {
        let round: f64 = r.iter().map(|r| (1.0 - PI / 4.0) * r * r).sum();
        w * h - round - c[0] * c[1] / 2.0
    };
    assert!((total(&s) - want(40.0, 20.0, [3.0, 5.0, 2.0], [4.0, 6.0])).abs() < 1e-7);
    // The lengths still measure from sharp corner to sharp corner, and
    // every segment keeps its name.
    s.set_dimension(wide, 100.0).unwrap();
    s.set_dimension(high, 12.0).unwrap();
    s.set_dimension(radii[1], 6.0).unwrap();
    s.set_dimension(cut.setbacks[0], 50.0).unwrap();
    settled(&mut s);
    assert!((total(&s) - want(100.0, 12.0, [3.0, 6.0, 2.0], [50.0, 6.0])).abs() < 1e-7);
    let mut sources: Vec<S> = s.profiles().unwrap()[0]
        .outer
        .segments
        .iter()
        .map(|g| g.source())
        .collect();
    sources.sort_unstable();
    assert_eq!(sources[..4], l.map(S::Line));
    assert_eq!(sources.len(), 8);
}

#[test]
fn curved_corners_are_rounded_inside_and_outside() {
    // Half disc: arc over its diameter; and a plate whose top is bitten by
    // the same arc from outside (the corner lies between a line and the
    // outside of the arc).
    for bite in [false, true] {
        let mut s = Sketch::new();
        let p = [(0.0, 0.0), (10.0, 0.0), (-10.0, 0.0)].map(|(x, y)| pt(&mut s, x, y));
        s.fix_point(p[0]).unwrap();
        let arc = s.add_arc(p[0], p[1], p[2], false).unwrap();
        let mut lines = Vec::new();
        if bite {
            // Around the outside: right, up, left, down, right.
            let q = [(30.0, 0.0), (30.0, 30.0), (-30.0, 30.0), (-30.0, 0.0)]
                .map(|(x, y)| pt(&mut s, x, y));
            for (a, b) in [(p[1], q[0]), (q[0], q[1]), (q[1], q[2])] {
                lines.push(seg(&mut s, a, b));
            }
            lines.push(seg(&mut s, q[2], q[3]));
            lines.push(seg(&mut s, q[3], p[2]));
            for v in &q {
                s.fix_point(*v).unwrap();
            }
            s.add_constraint(K::PointOnLine {
                point: p[0],
                line: lines[0],
            })
            .unwrap();
            s.add_constraint(K::PointOnLine {
                point: p[0],
                line: lines[4],
            })
            .unwrap();
        } else {
            let base = seg(&mut s, p[2], p[1]);
            lines = vec![base];
            s.add_constraint(K::Horizontal { line: base }).unwrap();
            s.add_constraint(K::Midpoint {
                point: p[0],
                line: base,
            })
            .unwrap();
        }
        let size = s
            .add_constraint(K::Radius {
                curve: arc.into(),
                value: 10.0,
            })
            .unwrap();
        // The half disc's midpoint repeats what the arc says about radii.
        if !bite {
            let mid = s
                .constraints()
                .find(|(_, c)| matches!(c, K::Midpoint { .. }));
            s.remove_constraint(mid.unwrap().0).unwrap();
            s.add_constraint(K::PointOnLine {
                point: p[0],
                line: lines[0],
            })
            .unwrap();
        }
        settled(&mut s);
        let rounds = [p[1], p[2]].map(|c| s.fillet(c, 1.0).unwrap());
        settled(&mut s);
        for (big, small) in [(10.0, 1.0), (14.0, 1.0), (14.0, 3.0), (6.0, 2.5)] {
            s.set_dimension(size, big).unwrap();
            for f in &rounds {
                s.set_dimension(f.radius, small).unwrap();
            }
            settled(&mut s);
            for f in &rounds {
                let reach = if bite { big + small } else { big - small };
                assert!((dist(&s, f.center, p[0]) - reach).abs() < 1e-8);
                assert!((xy(&s, f.center)[1] - small).abs() < 1e-8);
            }
            // The corner's triangle of centers minus its sectors, twice.
            let reach: f64 = if bite { big + small } else { big - small };
            let foot = (reach * reach - small * small).sqrt();
            let tilt = (small / reach).asin();
            let half = PI * big * big / 2.0;
            let want = if bite {
                // Sector of the fillet: from straight down to the big center.
                let sliver = foot * small / 2.0
                    - big * big * tilt / 2.0
                    - small * small * (PI / 2.0 - tilt) / 2.0;
                60.0 * 30.0 - half - 2.0 * sliver
            } else {
                let kept = foot * small / 2.0 + small * small * (PI / 2.0 + tilt) / 2.0;
                half - 2.0 * (big * big * tilt / 2.0 - kept)
            };
            assert!((total(&s) - want).abs() < 1e-7, "{bite} {big} {small}");
        }
    }
}

#[test]
fn constraints_that_measure_a_segment_follow_the_corner() {
    // A pie: spokes of equal length, arc with a dimensioned sweep.
    let mut s = Sketch::new();
    let p = [(0.0, 0.0), (10.0, 0.0), (0.0, 10.0)].map(|(x, y)| pt(&mut s, x, y));
    s.fix_point(p[0]).unwrap();
    let (a, b) = (seg(&mut s, p[0], p[1]), seg(&mut s, p[2], p[0]));
    let arc = s.add_arc(p[0], p[1], p[2], false).unwrap();
    s.add_constraint(K::Horizontal { line: a }).unwrap();
    let length = s
        .add_constraint(K::Length {
            line: a,
            value: 10.0,
        })
        .unwrap();
    let sweep = s
        .add_extended_constraint(X::ArcSweep {
            arc,
            value: PI / 2.0,
        })
        .unwrap();
    let m = pt(&mut s, 5.0, 0.0);
    s.add_constraint(K::Midpoint { point: m, line: a }).unwrap();
    let shown = s
        .add_driven_dimension(X::ArcLength { arc, value: 1.0 })
        .unwrap();
    settled(&mut s);
    for corner in [p[0], p[1], p[2]] {
        s.fillet(corner, 1.0).unwrap();
        settled(&mut s);
    }
    assert!(!matches!(
        s.any_constraint(length).unwrap(),
        crate::AnyConstraint::Base(K::Length { line, .. }) if line == a
    ));
    for (r, angle) in [(10.0, 90.0), (20.0, 90.0), (20.0, 140.0), (15.0, 40.0)] {
        let angle = f64::to_radians(angle);
        s.set_dimension(length, r).unwrap();
        s.set_dimension(sweep, angle).unwrap();
        settled(&mut s);
        assert!((dist(&s, p[0], p[1]) - r).abs() < 1e-8);
        assert!((dist(&s, p[0], m) - r / 2.0).abs() < 1e-8);
        assert!((s.driven_value(shown).unwrap() - r * angle).abs() < 1e-7);
        // The tip loses the kite minus the sector of its fillet; each rim
        // corner what a half disc's does (radius 1).
        let tip = 1.0 / (angle / 2.0).tan() - (PI - angle) / 2.0;
        let foot = ((r - 1.0) * (r - 1.0) - 1.0).sqrt();
        let tilt = (1.0 / (r - 1.0)).asin();
        let rim = r * r * tilt / 2.0 - foot / 2.0 - (PI / 2.0 + tilt) / 2.0;
        let want = r * r * angle / 2.0 - tip - 2.0 * rim;
        assert!((total(&s) - want).abs() < 1e-7, "{r} {angle}");
    }
    let _ = b;
}

#[test]
fn chamfer_ends_lie_at_their_setbacks_on_an_arc() {
    let mut s = Sketch::new();
    let p = [(0.0, 0.0), (10.0, 0.0), (0.0, 10.0)].map(|(x, y)| pt(&mut s, x, y));
    for q in p {
        s.fix_point(q).unwrap();
    }
    seg(&mut s, p[1], p[0]);
    seg(&mut s, p[0], p[2]);
    // Three fixed points repeat the arc's equal radii.
    let fix = s.constraints().last().unwrap().0;
    s.remove_constraint(fix).unwrap();
    s.add_constraint(K::VerticalPoints { a: p[0], b: p[2] })
        .unwrap();
    s.add_arc(p[0], p[1], p[2], false).unwrap();
    let c = s.chamfer(p[1], [2.0, 3.0]).unwrap();
    settled(&mut s);
    for [on_line, on_arc] in [[2.0, 3.0], [1.0, 9.0], [9.0, 0.5]] {
        s.set_dimension(c.setbacks[0], on_line).unwrap();
        s.set_dimension(c.setbacks[1], on_arc).unwrap();
        settled(&mut s);
        let [a, b] = c.contacts.map(|q| xy(&s, q));
        assert!((a[0] - (10.0 - on_line)).abs() < 1e-8 && a[1].abs() < 1e-8);
        let t = 2.0 * (on_arc / 20.0).asin();
        assert!((b[0] - 10.0 * t.cos()).abs() < 1e-8 && (b[1] - 10.0 * t.sin()).abs() < 1e-8);
    }
}

#[test]
fn corner_operations_refuse_what_does_not_fit() {
    let (mut s, p, l, _) = rectangle(10.0, 6.0);
    let before = s.clone();
    let none = Err(SketchError::NoDerivedGeometry);
    assert_eq!(s.fillet(p[0], 6.0).map(|_| ()), none);
    assert_eq!(s.fillet(p[0], 100.0).map(|_| ()), none);
    assert_eq!(s.chamfer(p[0], [1.0, 6.5]).map(|_| ()), none);
    assert!(matches!(
        s.fillet(p[0], -1.0),
        Err(SketchError::InvalidValue { .. })
    ));
    assert!(matches!(
        s.chamfer(p[0], [1.0, f64::NAN]),
        Err(SketchError::InvalidValue { .. })
    ));
    assert_eq!(s, before);
    // The remaining 1 of the left side is less than the next fillet.
    let f = s.fillet(p[0], 5.0).unwrap();
    let trimmed = s.clone();
    assert_eq!(s.fillet(p[3], 1.5).map(|_| ()), none);
    // A fillet's own end is smooth.
    assert_eq!(s.fillet(f.contacts[0], 0.1).map(|_| ()), none);
    // An open end and a point with three segments are no corners.
    let q = pt(&mut s, 30.0, 0.0);
    let spur = seg(&mut s, p[1], q);
    assert_eq!(s.fillet(q, 0.1).map(|_| ()), none);
    assert_eq!(s.fillet(p[1], 0.1).map(|_| ()), none);
    s.remove_line(spur).unwrap();
    s.remove_point(q).unwrap();
    assert_eq!(s.lines().count(), trimmed.lines().count());
    // Splines are named in the refusal.
    let w = [(3.0, 20.0), (5.0, 30.0)].map(|(x, y)| pt(&mut s, x, y));
    let curve = s.add_spline(SplineKind::Interpolated, &w, false).unwrap();
    let r = pt(&mut s, 9.0, 20.0);
    seg(&mut s, w[0], r);
    let source = S::Spline(curve);
    assert_eq!(
        s.fillet(w[0], 0.1).map(|_| ()),
        Err(SketchError::UnsupportedEntity(source))
    );
    assert!(matches!(
        s.offset_chain(&[source], 1.0),
        Err(SketchError::UnsupportedEntity(_))
    ));
    assert!(matches!(
        s.offset_chain(&[S::Line(l[0]), S::Line(l[2])], 1.0),
        Err(SketchError::NoDerivedGeometry)
    ));
    assert!(matches!(
        s.offset_chain(&[S::Line(l[0]), S::Line(l[0])], 1.0),
        Err(SketchError::DegenerateReference)
    ));
}

/// Offsets the outer loop outward and checks both loops over edits.
fn check_offset(name: &str, d0: f64, edits: &[(&[f64], f64)], outward: fn(&[f64], f64) -> f64) {
    let mut a = all().into_iter().find(|a| a.name == name).unwrap();
    assert_solved(&mut a.s);
    let outer: Vec<S> = a.s.profiles().unwrap()[0]
        .outer
        .segments
        .iter()
        .map(|g| g.source())
        .collect();
    let own = a.s.all_constraints().count();
    // A loop runs counter-clockwise, so outward is to the right.
    let chain = a.s.offset_chain(&outer, -d0).unwrap();
    assert_eq!(chain.segments.len(), outer.len());
    settled(&mut a.s);
    for (values, d) in edits {
        for (dim, v) in a.dims.iter().zip(*values) {
            a.s.set_dimension(dim.id, *v).unwrap();
        }
        a.s.set_chain_offset(&chain, -d).unwrap();
        settled(&mut a.s);
        let profiles = a.s.profiles().unwrap();
        // The original is a hole in its outward offset and the other way
        // round for an inward one.
        let (big, small) = if *d > 0.0 { (*d, 0.0) } else { (0.0, *d) };
        let want = outward(values, big) - outward(values, small);
        let got = area(&profiles[..1]);
        assert!(
            (got - want).abs() < 1e-7 * want,
            "{name} {values:?} {d}: {got} {want}"
        );
    }
    assert!(a.s.all_constraints().count() > own);
}

#[test]
fn offsets_follow_their_loops() {
    // No corner anywhere: lines and arcs, then arcs only (every arc of the
    // cam grows by the distance about its own center).
    check_offset(
        "stadium",
        2.0,
        &[
            (&[30.0, 20.0], 2.0),
            (&[50.0, 20.0], 2.0),
            (&[50.0, 30.0], 9.0),
            (&[50.0, 30.0], 0.5),
        ],
        |v, d| {
            let r = v[1] / 2.0 + d;
            2.0 * r * v[0] + PI * r * r
        },
    );
    check_offset(
        "cam",
        2.0,
        &[
            (&[20.0, 6.0, 60.0, 35.0], 2.0),
            (&[20.0, 6.0, 60.0, 35.0], 8.0),
            (&[15.0, 9.0, 80.0, 40.0], 1.0),
        ],
        |v, d| {
            let cam = all().into_iter().find(|a| a.name == "cam").unwrap();
            (cam.area)(&[v[0] + d, v[1] + d, v[2] + d, v[3]])
        },
    );
    // Corners only: a hexagon grows by its apothem.
    check_offset(
        "hexagon",
        1.0,
        &[
            (&[10.0], 1.0),
            (&[40.0], 1.0),
            (&[40.0], 12.0),
            (&[25.0], 3.0),
        ],
        |v, d| {
            let side = v[0] + 2.0 * d / 3.0_f64.sqrt();
            1.5 * 3.0_f64.sqrt() * side * side
        },
    );
    // The same inward.
    check_offset(
        "hexagon",
        -1.0,
        &[(&[10.0], -1.0), (&[40.0], -9.0)],
        |v, d| {
            let side = v[0] + 2.0 * d / 3.0_f64.sqrt();
            1.5 * 3.0_f64.sqrt() * side * side
        },
    );
}

#[test]
fn open_chains_end_square_and_mix_corners_with_tangent_joints() {
    // Up, a tangent quarter turn to the right, right, then a sharp corner
    // down: a hook.
    let mut s = Sketch::new();
    let p = [
        (0.0, 0.0),
        (0.0, 10.0),
        (5.0, 15.0),
        (20.0, 15.0),
        (20.0, 5.0),
        (5.0, 10.0),
    ]
    .map(|(x, y)| pt(&mut s, x, y));
    let up = seg(&mut s, p[0], p[1]);
    let bend = s.add_arc(p[5], p[2], p[1], false).unwrap();
    let across = seg(&mut s, p[3], p[2]);
    let down = seg(&mut s, p[3], p[4]);
    s.fix_point(p[0]).unwrap();
    s.add_constraint(K::Vertical { line: up }).unwrap();
    s.add_constraint(K::Vertical { line: down }).unwrap();
    s.add_constraint(K::Horizontal { line: across }).unwrap();
    for line in [up, across] {
        s.add_constraint(K::TangentLineCurve {
            line,
            curve: bend.into(),
        })
        .unwrap();
    }
    let dims = [(p[0], p[3], 20.0, 15.0), (p[0], p[4], 20.0, 5.0)].map(|(a, b, x, y)| {
        s.add_constraint(K::VerticalDistance { a, b, value: y })
            .unwrap();
        (a, b, x)
    });
    s.add_constraint(K::HorizontalDistance {
        a: dims[0].0,
        b: dims[0].1,
        value: dims[0].2,
    })
    .unwrap();
    let radius = s
        .add_constraint(K::Radius {
            curve: bend.into(),
            value: 5.0,
        })
        .unwrap();
    settled(&mut s);
    let hook = [S::Line(up), S::Arc(bend), S::Line(across), S::Line(down)];
    // Left of the way up is outside the bend.
    let before = s.clone();
    let chain = s.offset_chain(&hook, 2.0).unwrap();
    settled(&mut s);
    // One run of three tangent segments, one single line.
    assert_eq!(chain.dimensions.len(), 2);
    for (r, d) in [(5.0, 2.0), (5.0, -3.0), (8.0, -3.0), (8.0, 4.0)] {
        if d < 0.0 && s.arcs().count() == 2 && xy(&s, chain.points[0])[0] < 0.0 {
            // The other side is another chain.
            s = before.clone();
            let other = s.offset_chain(&hook, d).unwrap();
            assert_eq!(other.points, chain.points);
        } else if d > 0.0 && xy(&s, chain.points[0])[0] > 0.0 {
            s = before.clone();
            s.offset_chain(&hook, d).unwrap();
        }
        s.set_dimension(radius, r).unwrap();
        settled(&mut s);
        let want = [
            [-d, 0.0],
            [-d, 15.0 - r],
            [r, 15.0 + d],
            [20.0 + d, 15.0 + d],
            [20.0 + d, 5.0],
        ];
        for (q, w) in chain.points.iter().zip(want) {
            let q = xy(&s, *q);
            assert!(
                (q[0] - w[0]).hypot(q[1] - w[1]) < 1e-8,
                "{r} {d} {q:?} {w:?}"
            );
        }
    }
    // Inward by more than the bend's radius would turn it inside out.
    let mut s = before.clone();
    assert!(matches!(
        s.offset_chain(&hook, -5.5),
        Err(SketchError::NoDerivedGeometry)
    ));
    assert_eq!(s, before);
}
