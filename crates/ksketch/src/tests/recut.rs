//! Splitting, trimming, extending. Oracles: hand-computed meeting points,
//! areas of the trimmed profiles, substitution into the uncut curve's
//! equation, and hand-counted freedoms.
#![allow(clippy::disallowed_methods)]

use std::f64::consts::PI;

use super::large::Noise;
use super::{assert_solved, bits, close, pt, seg, solve, xy};
use crate::{
    AnyConstraint, ArcId, Constraint as K, CurveEdit, CurveEnd, ExtendedConstraint as E, LineId,
    PointId, ProfileSource as C, Sketch, SketchError, SolveOptions, SplineKind, SplitAt,
};

/// Every edit leaves a sketch whose constraints hold as it stands, without
/// a redundant or contradictory one; returns its freedoms.
fn sound(s: &Sketch) -> usize {
    let mut twin = s.clone();
    let r = twin.solve(&SolveOptions::default());
    assert_eq!(r.iterations, 0, "{r:?}");
    assert_eq!(bits(&twin), bits(s));
    let d = r.diagnostics.unwrap();
    assert!(d.redundant.is_empty() && d.conflicting.is_empty(), "{d:?}");
    d.dof
}

fn freedoms(s: &Sketch) -> usize {
    let mut twin = s.clone();
    twin.solve(&SolveOptions::default())
        .diagnostics
        .unwrap()
        .dof
}

fn line_of(c: C) -> LineId {
    match c {
        C::Line(id) => id,
        _ => panic!("{c:?}"),
    }
}

fn arc_of(c: C) -> ArcId {
    match c {
        C::Arc(id) => id,
        _ => panic!("{c:?}"),
    }
}

fn ends(s: &Sketch, c: C) -> [[f64; 2]; 2] {
    let (a, b) = match c {
        C::Line(id) => {
            let l = s.line(id).unwrap();
            (l.start, l.end)
        }
        C::Arc(id) => {
            let l = s.arc(id).unwrap();
            (l.start, l.end)
        }
        C::EllipticArc(id) => {
            let l = s.elliptic_arc(id).unwrap();
            (l.start, l.end)
        }
        _ => panic!("{c:?}"),
    };
    [xy(s, a), xy(s, b)]
}

fn draw(s: &mut Sketch, p: [f64; 2], q: [f64; 2]) -> C {
    let (a, b) = (pt(s, p[0], p[1]), pt(s, q[0], q[1]));
    C::Line(seg(s, a, b))
}

fn is(e: [[f64; 2]; 2], want: [[f64; 2]; 2]) {
    assert!(
        close(e[0], want[0], 1e-9) && close(e[1], want[1], 1e-9),
        "{e:?} {want:?}"
    );
}

#[test]
fn a_line_is_trimmed_back_to_its_neighbors() {
    // y = 0 from -5 to 5 between a circle of radius 1 about (-3, 0) and the
    // line x = 2: picking at 0 takes out (-2, 2).
    let mut s = Sketch::new();
    let l = draw(&mut s, [-5.0, 0.0], [5.0, 0.0]);
    let c = pt(&mut s, -3.0, 0.0);
    s.add_circle(c, 1.0, false).unwrap();
    let wall = draw(&mut s, [2.0, -1.0], [2.0, 1.0]);
    let before = freedoms(&s);
    let mut middle = s.clone();
    let e = middle.trim(l, [0.0, 0.3], None).unwrap();
    assert_eq!((e.pieces.len(), e.pieces[0]), (2, l));
    is(ends(&middle, l), [[-5.0, 0.0], [-2.0, 0.0]]);
    is(ends(&middle, e.pieces[1]), [[2.0, 0.0], [5.0, 0.0]]);
    assert_eq!(sound(&middle), before);
    // The new end follows what cut it.
    let id = line_of(wall);
    let ids = middle.line(id).unwrap();
    for (p, y) in [(ids.start, -1.0), (ids.end, 1.0)] {
        middle
            .add_constraint(K::Fix {
                point: p,
                x: 2.5,
                y,
            })
            .unwrap();
    }
    assert_solved(&mut middle);
    assert!((ends(&middle, e.pieces[1])[0][0] - 2.5).abs() < 1e-8);
    // At the end: only the free end's slide along the line is lost.
    let e = s.trim(l, [4.0, 0.0], None).unwrap();
    assert_eq!(e.pieces, [l]);
    is(ends(&s, l), [[-5.0, 0.0], [2.0, 0.0]]);
    assert_eq!(sound(&s), before - 1);
    // Nothing is left to bound a piece on that side but the wall itself.
    let e = s.trim(l, [1.0, 0.0], Some(&[wall]));
    assert_eq!(e, Err(SketchError::NoIntersection(l)));
}

#[test]
fn corners_dimensions_and_shared_ends_survive_a_trim() {
    // A dimensioned base with corners at both ends, cut by a wall that
    // stands on it.
    let mut s = Sketch::new();
    let [a, b, c, d] =
        [[0.0, 0.0], [6.0, 0.0], [0.0, 3.0], [6.0, 3.0]].map(|p| pt(&mut s, p[0], p[1]));
    let base = seg(&mut s, a, b);
    seg(&mut s, a, c);
    seg(&mut s, b, d);
    let length = s
        .add_constraint(K::Length {
            line: base,
            value: 6.0,
        })
        .unwrap();
    let level = s.add_constraint(K::Horizontal { line: base }).unwrap();
    let foot = pt(&mut s, 4.0, 0.0);
    let top = pt(&mut s, 4.0, 2.0);
    seg(&mut s, foot, top);
    let tie = s
        .add_constraint(K::PointOnLine {
            point: foot,
            line: base,
        })
        .unwrap();
    let before = sound(&s);
    let e = s.trim(C::Line(base), [5.0, 0.0], None).unwrap();
    // The wall's foot is the new end; the corner stays, on the line; the
    // length still measures the old span.
    assert_eq!((&e.points[..], &e.removed[..]), (&[foot][..], &[tie][..]));
    let l = s.line(base).unwrap();
    assert_eq!((l.start, l.end), (a, foot));
    assert_eq!(sound(&s), before);
    let span = line_of(e.span.unwrap());
    let old = s.line(span).unwrap();
    assert_eq!((old.start, old.end, old.construction), (a, b, true));
    assert_eq!(
        s.constraint(length).unwrap(),
        K::Length {
            line: span,
            value: 6.0
        }
    );
    assert_eq!(s.constraint(level).unwrap(), K::Horizontal { line: base });
    s.set_dimension(length, 7.0).unwrap();
    assert_solved(&mut s);
    let [p, q] = [xy(&s, a), xy(&s, b)];
    assert!((q[0] - p[0] - 7.0).abs() < 1e-8 && (q[1] - p[1]).abs() < 1e-8);
}

/// Signed area of the single profile, by Green's theorem over 20,000
/// chords per segment with the chord error extrapolated away.
fn area(s: &Sketch) -> f64 {
    let profiles = s.profiles().unwrap();
    assert_eq!(profiles.len(), 1);
    let of = |n: usize| -> f64 {
        let mut total = 0.0;
        for segment in &profiles[0].outer.segments {
            let walk: Vec<[f64; 2]> = (0..=n)
                .map(|i| {
                    let t = i as f64 / n as f64;
                    s.curve_point(segment.source(), t).unwrap()
                })
                .collect();
            let sum: f64 = walk
                .windows(2)
                .map(|w| 0.5 * (w[0][0] * w[1][1] - w[0][1] * w[1][0]))
                .sum();
            let start = match segment {
                crate::ProfileSegment::Line { start, .. }
                | crate::ProfileSegment::Arc { start, .. }
                | crate::ProfileSegment::EllipticArc { start, .. } => *start,
                _ => unreachable!(),
            };
            total += if close(start, walk[0], 1e-9) {
                sum
            } else {
                -sum
            };
        }
        total
    };
    let (a, b) = (of(500), of(1000));
    b + (b - a) / 3.0
}

#[test]
fn circles_and_ellipses_are_trimmed_to_known_areas() {
    // A disc of radius 2 cut by the line y = 1: the part below the chord is
    // a circular segment complement: pi r^2 - r^2 acos(1/2) + sqrt(3).
    let mut s = Sketch::new();
    let o = pt(&mut s, 0.0, 0.0);
    let disc = s.add_circle(o, 2.0, false).unwrap();
    let radius = s
        .add_constraint(K::Radius {
            curve: disc.into(),
            value: 2.0,
        })
        .unwrap();
    let l = draw(&mut s, [-4.0, 1.0], [4.0, 1.0]);
    let before = sound(&s);
    let e = s.trim(C::Circle(disc), [0.0, 9.0], None).unwrap();
    let r3 = 3.0_f64.sqrt();
    is(ends(&s, e.pieces[0]), [[-r3, 1.0], [r3, 1.0]]);
    assert_eq!(
        s.constraint(radius).unwrap(),
        K::Radius {
            curve: arc_of(e.pieces[0]).into(),
            value: 2.0
        }
    );
    assert!(s.circle(disc).is_err());
    assert_eq!(sound(&s), before);
    // Then the line's overhangs: its new ends are the arc's.
    for x in [-3.0, 3.0] {
        s.trim(l, [x, 1.0], None).unwrap();
    }
    assert_eq!(sound(&s), before - 2);
    let want = 4.0 * PI - (4.0 * (0.5_f64).acos() - r3);
    assert!((area(&s) - want).abs() < 1e-8, "{} {want}", area(&s));

    // The ellipse x^2/9 + y^2/4 = 1 above y = 0 has half its area, 3 pi.
    let mut s = Sketch::new();
    let o = pt(&mut s, 0.0, 0.0);
    let v = pt(&mut s, 0.0, 2.0);
    let oval = s.add_ellipse(o, v, 3.0, false).unwrap();
    let l = draw(&mut s, [-5.0, 0.0], [5.0, 0.0]);
    let before = sound(&s);
    let e = s.trim(C::Ellipse(oval), [0.1, -2.0], None).unwrap();
    assert!(s.ellipse(oval).unwrap().construction);
    is(ends(&s, e.pieces[0]), [[3.0, 0.0], [-3.0, 0.0]]);
    assert_eq!(sound(&s), before);
    for x in [-4.0, 4.0] {
        s.trim(l, [x, 0.0], None).unwrap();
    }
    assert_eq!(sound(&s), before - 2);
    assert!((area(&s) - 3.0 * PI).abs() < 1e-8);
}

#[test]
fn a_cross_of_bars_becomes_a_plus() {
    // Two overlapping 6 x 2 rectangles; trimming the four inner pieces
    // leaves a plus of area 12 + 12 - 4, still driven by its dimensions.
    let mut s = Sketch::new();
    let mut bar = |w: f64, h: f64| {
        let p = [[-w, -h], [w, -h], [w, h], [-w, h]].map(|q| pt(&mut s, q[0], q[1]));
        let l = [0, 1, 2, 3].map(|i| seg(&mut s, p[i], p[(i + 1) % 4]));
        for i in [0, 2] {
            s.add_constraint(K::Horizontal { line: l[i] }).unwrap();
            s.add_constraint(K::Vertical { line: l[i + 1] }).unwrap();
        }
        let wide = s
            .add_constraint(K::Length {
                line: l[0],
                value: 2.0 * w,
            })
            .unwrap();
        s.add_constraint(K::Length {
            line: l[1],
            value: 2.0 * h,
        })
        .unwrap();
        (p, l, wide)
    };
    let (p, flat, wide) = bar(3.0, 1.0);
    let (q, tall, _) = bar(1.0, 3.0);
    s.fix_point(p[0]).unwrap();
    s.fix_point(q[0]).unwrap();
    assert_eq!(sound(&s), 0);
    for (l, at) in [
        (flat[0], [0.0, -1.0]),
        (flat[2], [0.0, 1.0]),
        (tall[1], [1.0, 0.0]),
        (tall[3], [-1.0, 0.0]),
    ] {
        let e = s.trim(C::Line(l), at, None).unwrap();
        assert_eq!(e.pieces.len(), 2);
        assert_eq!(sound(&s), 0);
    }
    assert!((area(&s) - 20.0).abs() < 1e-9);
    s.set_dimension(wide, 8.0).unwrap();
    assert_solved(&mut s);
    assert!((area(&s) - 24.0).abs() < 1e-7);
}

#[test]
fn extending_stops_at_the_first_curve_in_the_way() {
    // y = 0 from 0 to 1 toward a circle of radius 1 about (4, 0), with a
    // wall behind it and a short one that the ray misses in front.
    let mut s = Sketch::new();
    let l = draw(&mut s, [0.0, 0.0], [1.0, 0.0]);
    let c = pt(&mut s, 4.0, 0.0);
    let disc = C::Circle(s.add_circle(c, 1.0, false).unwrap());
    let wall = draw(&mut s, [7.0, -1.0], [7.0, 1.0]);
    draw(&mut s, [2.0, 1.0], [2.0, 3.0]);
    let before = sound(&s);
    let end = CurveEnd::End;
    let mut far = s.clone();
    far.extend(l, end, Some(&[wall])).unwrap();
    is(ends(&far, l), [[0.0, 0.0], [7.0, 0.0]]);
    let e = s.extend(l, end, None).unwrap();
    assert_eq!(e.pieces, [l]);
    is(ends(&s, l), [[0.0, 0.0], [3.0, 0.0]]);
    assert_eq!(sound(&s), before - 1);
    assert_eq!(
        s.extend(l, CurveEnd::Start, None),
        Err(SketchError::NoIntersection(l))
    );
    // On to the next one: through the disc to its far side.
    s.extend(l, end, Some(&[disc])).unwrap();
    is(ends(&s, l), [[0.0, 0.0], [5.0, 0.0]]);
    // An arc of radius 5, a quarter from (5, 0), to the line x = -3; back
    // from its start to the same line.
    let mut s = Sketch::new();
    let [o, p, q] = [[0.0, 0.0], [5.0, 0.0], [0.0, 5.0]].map(|p| pt(&mut s, p[0], p[1]));
    let arc = C::Arc(s.add_arc(o, p, q, false).unwrap());
    draw(&mut s, [-3.0, -9.0], [-3.0, 9.0]);
    let before = sound(&s);
    s.extend(arc, CurveEnd::End, None).unwrap();
    is(ends(&s, arc), [[5.0, 0.0], [-3.0, 4.0]]);
    s.extend(arc, CurveEnd::Start, None).unwrap();
    is(ends(&s, arc), [[-3.0, -4.0], [-3.0, 4.0]]);
    assert_eq!(sound(&s), before - 2);
}

#[test]
fn splits_keep_the_shape_the_freedoms_and_the_neighbors() {
    let mut s = Sketch::new();
    let [a, b] = [[0.0, 0.0], [4.0, 0.0]].map(|p| pt(&mut s, p[0], p[1]));
    let [c, d] = [[4.0, 1.0], [5.0, 1.0]].map(|p| pt(&mut s, p[0], p[1]));
    let line = seg(&mut s, a, b);
    let arc = s.add_arc(c, b, d, false).unwrap();
    let up = pt(&mut s, 5.0, 3.0);
    let next = seg(&mut s, d, up);
    for l in [line, next] {
        s.add_constraint(K::TangentLineCurve {
            line: l,
            curve: arc.into(),
        })
        .unwrap();
    }
    s.add_extended_constraint(E::ArcLength {
        arc,
        value: 0.5 * PI,
    })
    .unwrap();
    let before = sound(&s);
    let e = s
        .split(
            C::Line(line),
            &[SplitAt::Near([3.0, 0.2]), SplitAt::Near([1.0, -1.0])],
        )
        .unwrap();
    assert_eq!(e.pieces.len(), 3);
    is(ends(&s, e.pieces[0]), [[0.0, 0.0], [1.0, 0.0]]);
    is(ends(&s, e.pieces[1]), [[1.0, 0.0], [3.0, 0.0]]);
    is(ends(&s, e.pieces[2]), [[3.0, 0.0], [4.0, 0.0]]);
    assert_eq!(sound(&s), before);
    let h = 0.5_f64.sqrt();
    let e = s
        .split(
            C::Arc(arc),
            &[SplitAt::Near([4.0 + 3.0 * h, 1.0 - 3.0 * h])],
        )
        .unwrap();
    is(ends(&s, e.pieces[0]), [[4.0, 0.0], [4.0 + h, 1.0 - h]]);
    is(ends(&s, e.pieces[1]), [[4.0 + h, 1.0 - h], [5.0, 1.0]]);
    assert_eq!(sound(&s), before);
    // The second line now touches the second part.
    let second = arc_of(e.pieces[1]).into();
    assert!(s.constraints().any(|(_, k)| k
        == K::TangentLineCurve {
            line: next,
            curve: second
        }));
    // A closed curve needs two joints; the ends and misses are refused.
    let o = pt(&mut s, 20.0, 0.0);
    let ring = C::Circle(s.add_circle(o, 2.0, false).unwrap());
    let before = sound(&s);
    let one = [SplitAt::Near([22.0, 0.0])];
    assert_eq!(s.split(ring, &one), Err(SketchError::NoDerivedGeometry));
    let at = [[22.0, 0.0], [20.0, 2.0], [18.0, 0.0]].map(SplitAt::Near);
    let e = s.split(ring, &at).unwrap();
    assert_eq!(e.pieces.len(), 3);
    is(ends(&s, e.pieces[2]), [[18.0, 0.0], [22.0, 0.0]]);
    assert_eq!(sound(&s), before);
    for miss in [SplitAt::Near([-1.0, 0.0]), SplitAt::Point(up)] {
        assert_eq!(
            s.split(C::Line(line), &[miss]),
            Err(SketchError::NoDerivedGeometry)
        );
    }
}

#[test]
fn a_tangency_outlives_the_end_it_was_at() {
    // A line running into a quarter arc, trimmed before the joint; then the
    // arc is trimmed away from it too.
    let mut s = Sketch::new();
    let [a, b, c, d] =
        [[0.0, 0.0], [4.0, 0.0], [4.0, 1.0], [5.0, 1.0]].map(|p| pt(&mut s, p[0], p[1]));
    let line = seg(&mut s, a, b);
    let arc = s.add_arc(c, b, d, false).unwrap();
    s.add_constraint(K::TangentLineCurve {
        line,
        curve: arc.into(),
    })
    .unwrap();
    draw(&mut s, [2.0, -1.0], [2.0, 1.0]);
    let h = 0.5_f64.sqrt();
    draw(&mut s, [4.0, 1.0], [6.0, -1.0]);
    let before = sound(&s);
    s.trim(C::Line(line), [3.0, 0.0], None).unwrap();
    is(ends(&s, C::Line(line)), [[0.0, 0.0], [2.0, 0.0]]);
    assert_eq!(sound(&s), before);
    s.trim(C::Arc(arc), [4.1, 0.0], None).unwrap();
    is(ends(&s, C::Arc(arc)), [[4.0 + h, 1.0 - h], [5.0, 1.0]]);
    assert_eq!(sound(&s), before);
    // Moving the arc's center still moves the line with it.
    let p = xy(&s, c);
    s.drag(c, p[0], p[1] + 0.5, &SolveOptions::default())
        .unwrap();
    let [p, q] = ends(&s, C::Line(line));
    let (o, on) = (xy(&s, c), ends(&s, C::Arc(arc))[0]);
    let r = (on[0] - o[0]).hypot(on[1] - o[1]);
    let d = [q[0] - p[0], q[1] - p[1]];
    let gap = (d[0] * (o[1] - p[1]) - d[1] * (o[0] - p[0])) / d[0].hypot(d[1]);
    assert!((gap - r).abs() < 1e-7, "{gap} {r}");
}

#[test]
fn a_spline_splits_at_a_point_it_passes_through() {
    let mut s = Sketch::new();
    let at = [[0.0, 0.0], [2.0, 1.5], [4.0, 0.5], [5.0, -2.0], [8.0, 0.0]];
    let ids = at.map(|p| pt(&mut s, p[0], p[1]));
    let id = s.add_spline(SplineKind::Interpolated, &ids, false).unwrap();
    let rider = pt(&mut s, 6.0, -1.8);
    s.add_extended_constraint(E::PointOnSpline {
        point: rider,
        spline: id,
    })
    .unwrap();
    assert_solved(&mut s);
    let old = s.spline_curve(id).unwrap();
    let before = sound(&s);
    let e = s.split(C::Spline(id), &[SplitAt::Point(ids[2])]).unwrap();
    assert_eq!(sound(&s), before);
    let C::Spline(second) = e.pieces[1] else {
        panic!()
    };
    let parts = [id, second].map(|i| s.spline_curve(i).unwrap());
    let cut = old.breaks[2];
    for k in 0..=100 {
        let t = old.breaks[4] * f64::from(k) / 100.0;
        let q = if t <= cut {
            parts[0].point(t)
        } else {
            parts[1].point(t - cut)
        };
        assert!(close(q, old.point(t), 1e-12), "{t}");
    }
    assert!(s.extended_constraints().any(|(_, c)| c
        == E::PointOnSpline {
            point: rider,
            spline: second
        }));
    // Anywhere else, and trimming, are refused by name.
    let source = C::Spline(second);
    let refused = Err(SketchError::UnsupportedEntity(source));
    assert_eq!(s.split(source, &[SplitAt::Near([4.5, -1.0])]), refused);
    assert_eq!(s.trim(source, [5.0, -1.0], None), refused);
}

/// How far `p` is from the carrier of a curve, by its own equation.
fn off(s: &Sketch, c: C, p: [f64; 2]) -> f64 {
    let at = |id: PointId| xy(s, id);
    let round = |c: [f64; 2], a: [f64; 2]| {
        (p[0] - c[0]).hypot(p[1] - c[1]) - (a[0] - c[0]).hypot(a[1] - c[1])
    };
    match c {
        C::Line(id) => {
            let l = s.line(id).unwrap();
            let (a, b) = (at(l.start), at(l.end));
            let d = [b[0] - a[0], b[1] - a[1]];
            (d[0] * (p[1] - a[1]) - d[1] * (p[0] - a[0])) / d[0].hypot(d[1])
        }
        C::Circle(id) => {
            let q = s.circle(id).unwrap();
            let c = at(q.center);
            (p[0] - c[0]).hypot(p[1] - c[1]) - q.radius
        }
        C::Arc(id) => {
            let q = s.arc(id).unwrap();
            round(at(q.center), at(q.start))
        }
        C::Ellipse(id) => {
            let q = s.ellipse(id).unwrap();
            let (c, v) = (at(q.center), at(q.vertex));
            let (a, d) = ([v[0] - c[0], v[1] - c[1]], [p[0] - c[0], p[1] - c[1]]);
            let r = a[0].hypot(a[1]);
            let x = (d[0] * a[0] + d[1] * a[1]) / (r * r);
            let y = (a[0] * d[1] - a[1] * d[0]) / (r * q.minor);
            x.hypot(y) - 1.0
        }
        _ => panic!("{c:?}"),
    }
}

#[test]
fn random_edits_balance_and_repeat_bit_for_bit() {
    let mut noise = Noise(21);
    let (mut done, mut refused) = ([0_usize; 3], 0);
    for round in 0..500 {
        let mut s = Sketch::new();
        let mut curves = Vec::new();
        for k in 0..5 {
            let mut spot = |r: f64| [r * noise.next(), r * noise.next()];
            let (p, q) = (spot(8.0), spot(12.0));
            curves.push(match (round + k) % 4 {
                0 | 1 => draw(&mut s, p, q),
                2 => {
                    let r = 1.0 + 2.0 * spot(1.0)[0].abs();
                    let [t0, t1] = spot(6.0);
                    let on = |t: f64| [p[0] + r * t.cos(), p[1] + r * t.sin()];
                    let ids = [p, on(t0), on(t1)].map(|p| pt(&mut s, p[0], p[1]));
                    if k % 2 == 0 {
                        C::Arc(s.add_arc(ids[0], ids[1], ids[2], false).unwrap())
                    } else {
                        C::Circle(s.add_circle(ids[0], r, false).unwrap())
                    }
                }
                _ => {
                    let ids = [p, q].map(|p| pt(&mut s, p[0], p[1]));
                    C::Ellipse(s.add_ellipse(ids[0], ids[1], 1.5, false).unwrap())
                }
            });
        }
        // Something that measures spans, on some.
        for &c in &curves {
            match c {
                C::Line(line) if noise.next() > 0.0 => {
                    let l = s.line(line).unwrap();
                    let (a, b) = (xy(&s, l.start), xy(&s, l.end));
                    let value = (a[0] - b[0]).hypot(a[1] - b[1]);
                    s.add_constraint(K::Length { line, value }).unwrap();
                }
                C::Arc(arc) if noise.next() > 0.0 => {
                    let p = pt(&mut s, 0.0, 0.0);
                    let q = s.curve_point(c, 0.4).unwrap();
                    s.move_point(p, q[0], q[1]).unwrap();
                    s.add_extended_constraint(E::PointOnArc { point: p, arc })
                        .unwrap();
                }
                _ => {}
            }
        }
        let c = curves[0];
        let t = noise.next() + 0.5;
        let pick = s.curve_point(c, t).unwrap();
        let old = s.clone();
        let before = sound(&s);
        let action = round % 3;
        let act = |s: &mut Sketch| -> Result<CurveEdit, SketchError> {
            match action {
                0 => s.trim(c, pick, None),
                1 => {
                    let also = old.curve_point(c, (t + 0.4) % 1.0).unwrap();
                    s.split(c, &[SplitAt::Near(pick), SplitAt::Near(also)])
                }
                _ => s.extend(c, CurveEnd::End, None),
            }
        };
        let r = act(&mut s);
        let mut twin = old.clone();
        assert_eq!(act(&mut twin), r);
        assert_eq!(twin.snapshot(), s.snapshot());
        let e = match r {
            Ok(e) => e,
            Err(e) => {
                assert!(
                    matches!(
                        e,
                        SketchError::NoIntersection(_)
                            | SketchError::UnsupportedEntity(_)
                            | SketchError::NoDerivedGeometry
                    ),
                    "{round} {e}"
                );
                assert_eq!(s.snapshot(), old.snapshot());
                refused += 1;
                continue;
            }
        };
        done[action] += 1;
        let after = sound(&s);
        // Freedoms go only with ends that were free and were replaced.
        let freed = |p: PointId| {
            let used = old
                .all_constraints()
                .any(|(_, k)| k.references().points.contains(&p));
            !used && e.span.is_none()
        };
        let lost = match (c, action) {
            (C::Line(id), 0 | 2) if e.pieces.len() == 1 => {
                let l = old.line(id).unwrap();
                usize::from(freed(l.start))
            }
            (C::Arc(id), 0 | 2) if e.pieces.len() == 1 => {
                let l = old.arc(id).unwrap();
                usize::from(freed(l.start))
            }
            _ => 0,
        };
        assert_eq!(after + lost, before, "{round} {c:?} {e:?}");
        // The pieces lie on the old carrier; a trim leaves the picked place
        // uncovered, a split and an extension cover all there was.
        for &p in &e.pieces {
            for k in 0..=20 {
                let q = s.curve_point(p, f64::from(k) / 20.0).unwrap();
                assert!(off(&old, c, q).abs() < 1e-8, "{round} {p:?}");
            }
        }
        for k in 0..=40 {
            let q = old.curve_point(c, f64::from(k) / 40.0).unwrap();
            let near = |q: [f64; 2]| {
                e.pieces.iter().any(|&p| {
                    let t = s.nearest_parameter(p, q).unwrap();
                    close(s.curve_point(p, t).unwrap(), q, 1e-7)
                })
            };
            assert!(action == 0 || near(q), "{round} {k}");
            assert!(action != 0 || !near(pick), "{round}");
        }
        // And each cut end lies on the curve that made it.
        for id in &e.added {
            if let AnyConstraint::Base(K::PointOnLine { point, line }) =
                s.any_constraint(*id).unwrap()
            {
                assert!(off(&s, C::Line(line), xy(&s, point)).abs() < 1e-8);
            }
        }
        assert!(solve(&mut s).max_residual < 1e-8);
    }
    eprintln!("trims, splits, extensions: {done:?}, refused {refused}");
    assert!(done.iter().all(|&n| n > 40), "{done:?}");
}
