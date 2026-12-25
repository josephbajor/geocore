//! Curve intersections. Oracles: closed-form meeting points, substitution
//! of every reported point into both curves' own equations, and a sampled
//! search for sign changes that must find nothing unreported.
#![allow(clippy::disallowed_methods)]

use std::f64::consts::TAU;

use super::large::Noise;
use super::{close, pt, seg};
use crate::{CurveEnd, Meeting, MeetingKind, ProfileSource as C, Sketch, SketchError, SplineKind};

fn meet(s: &Sketch, a: C, b: C) -> Vec<Meeting> {
    let m = s.intersections(a, b).unwrap();
    // Named the other way round: the same places.
    let back = s.intersections(b, a).unwrap();
    assert_eq!(m.len(), back.len(), "{m:?} {back:?}");
    for p in &m {
        assert!(back.iter().any(|q| close(q.point, p.point, 1e-7)
            && q.kind == p.kind
            && q.ends == [p.ends[1], p.ends[0]]));
        for (curve, t) in [a, b].into_iter().zip(p.at) {
            let q = s.curve_point(curve, t).unwrap();
            assert!(close(q, p.point, p.bound.max(1e-8)), "{q:?} {p:?}");
        }
    }
    m
}

fn expect(s: &Sketch, a: C, b: C, want: &[([f64; 2], MeetingKind)]) -> Vec<Meeting> {
    let m = meet(s, a, b);
    assert_eq!(m.len(), want.len(), "{m:?} {want:?}");
    for (p, kind) in want {
        assert!(
            m.iter()
                .any(|q| close(q.point, *p, 1e-9) && q.kind == *kind),
            "{m:?} {want:?}"
        );
    }
    m
}

const X: MeetingKind = MeetingKind::Crossing;
const T: MeetingKind = MeetingKind::Tangent;

struct Kit {
    s: Sketch,
}

impl Kit {
    fn new() -> Self {
        Self { s: Sketch::new() }
    }

    fn line(&mut self, p: [f64; 2], q: [f64; 2]) -> C {
        let (a, b) = (pt(&mut self.s, p[0], p[1]), pt(&mut self.s, q[0], q[1]));
        C::Line(seg(&mut self.s, a, b))
    }

    fn circle(&mut self, c: [f64; 2], r: f64) -> C {
        let c = pt(&mut self.s, c[0], c[1]);
        C::Circle(self.s.add_circle(c, r, false).unwrap())
    }

    fn arc(&mut self, c: [f64; 2], r: f64, from: f64, to: f64) -> C {
        let on = |t: f64| [c[0] + r * t.cos(), c[1] + r * t.sin()];
        let (p, q) = (on(from), on(to));
        let ids = [c, p, q].map(|p| pt(&mut self.s, p[0], p[1]));
        C::Arc(self.s.add_arc(ids[0], ids[1], ids[2], false).unwrap())
    }

    fn ellipse(&mut self, c: [f64; 2], axis: [f64; 2], minor: f64) -> C {
        let ids = [c, [c[0] + axis[0], c[1] + axis[1]]].map(|p| pt(&mut self.s, p[0], p[1]));
        C::Ellipse(self.s.add_ellipse(ids[0], ids[1], minor, false).unwrap())
    }

    fn spline(&mut self, points: &[[f64; 2]], kind: SplineKind) -> C {
        let ids: Vec<_> = points.iter().map(|p| pt(&mut self.s, p[0], p[1])).collect();
        C::Spline(self.s.add_spline(kind, &ids, false).unwrap())
    }
}

#[test]
fn lines_and_circles_meet_where_the_formulas_say() {
    let mut k = Kit::new();
    let a = k.line([0.0, 0.0], [4.0, 4.0]);
    let b = k.line([0.0, 4.0], [4.0, 0.0]);
    let m = expect(&k.s, a, b, &[([2.0, 2.0], X)]);
    assert!((m[0].at[0] - 0.5).abs() < 1e-12 && m[0].bound < 1e-13);
    // 3-4-5: the line y = 3 in a circle of radius 5; a tangent at y = 5.
    let c = k.circle([0.0, 0.0], 5.0);
    let chord = k.line([-9.0, 3.0], [9.0, 3.0]);
    let touch = k.line([-9.0, 5.0], [9.0, 5.0]);
    let half = k.line([0.0, 3.0], [9.0, 3.0]);
    let clear = k.line([-9.0, 5.001], [9.0, 5.001]);
    expect(&k.s, c, chord, &[([4.0, 3.0], X), ([-4.0, 3.0], X)]);
    expect(&k.s, c, touch, &[([0.0, 5.0], T)]);
    expect(&k.s, c, half, &[([4.0, 3.0], X)]);
    expect(&k.s, c, clear, &[]);
    // Circles of radius 5 with centers 6 apart; one touching from inside,
    // one from outside.
    let d = k.circle([6.0, 0.0], 5.0);
    let inside = k.circle([3.0, 0.0], 2.0);
    let outside = k.circle([0.0, -7.0], 2.0);
    expect(&k.s, c, d, &[([3.0, 4.0], X), ([3.0, -4.0], X)]);
    expect(&k.s, c, inside, &[([5.0, 0.0], T)]);
    expect(&k.s, c, outside, &[([0.0, -5.0], T)]);
    // Only the part of the circle an arc covers.
    let arc = k.arc([0.0, 0.0], 5.0, 0.0, 1.5);
    expect(&k.s, arc, chord, &[([4.0, 3.0], X)]);
}

#[test]
fn a_nearly_tangent_line_is_one_of_three_things() {
    // Height h below the top of a unit circle: two crossings sqrt(2h) out,
    // one contact within tolerance, or none.
    for h in [1e-2, 1e-4, 1e-6, 1e-7] {
        let mut k = Kit::new();
        let c = k.circle([0.0, 0.0], 1.0);
        let l = k.line([-1.0, 1.0 - h], [1.0, 1.0 - h]);
        let m = meet(&k.s, c, l);
        assert_eq!(m.len(), 2, "{h} {m:?}");
        let x = (h * (2.0 - h)).sqrt();
        for p in &m {
            assert!((p.point[0].abs() - x).abs() <= p.bound + 1e-15, "{h} {p:?}");
        }
        let l = k.line([-1.0, 1.0 + h], [1.0, 1.0 + h]);
        assert!(meet(&k.s, c, l).is_empty(), "{h}");
    }
    for h in [1e-11, 0.0, -1e-11] {
        let mut k = Kit::new();
        let c = k.circle([0.0, 0.0], 1.0);
        let l = k.line([-1.0, 1.0 - h], [1.0, 1.0 - h]);
        let m = meet(&k.s, c, l);
        assert_eq!((m.len(), m[0].kind), (1, T), "{h}");
    }
}

#[test]
fn ends_make_corners_and_t_junctions_not_two_meetings() {
    let mut k = Kit::new();
    let [o, p, q, r] = [[0.0, 0.0], [4.0, 0.0], [0.0, 3.0], [2.0, 0.0]]
        .map(|p: [f64; 2]| pt(&mut k.s, p[0], p[1]));
    let base = C::Line(seg(&mut k.s, o, p));
    let up = C::Line(seg(&mut k.s, o, q));
    let tee = C::Line(seg(&mut k.s, r, q));
    let m = expect(&k.s, base, up, &[([0.0, 0.0], X)]);
    assert_eq!(m[0].ends, [Some(CurveEnd::Start); 2]);
    let m = expect(&k.s, base, tee, &[([2.0, 0.0], X)]);
    assert_eq!(m[0].ends, [None, Some(CurveEnd::Start)]);
    // A line running smoothly into an arc; the arc then crosses back over
    // a second line through the same end.
    let c = pt(&mut k.s, 4.0, 1.0);
    let far = pt(&mut k.s, 3.0, 1.0);
    let bend = C::Arc(k.s.add_arc(c, p, far, false).unwrap());
    let m = expect(&k.s, base, bend, &[([4.0, 0.0], T)]);
    assert_eq!(m[0].ends, [Some(CurveEnd::End), Some(CurveEnd::Start)]);
    let up = pt(&mut k.s, 6.0, 2.0);
    let secant = C::Line(seg(&mut k.s, p, up));
    expect(&k.s, secant, bend, &[([4.0, 0.0], X), ([5.0, 1.0], X)]);
    // A line folded back along another one is no meeting point.
    let t = pt(&mut k.s, 1.0, 0.0);
    let fold = C::Line(seg(&mut k.s, r, t));
    assert!(matches!(
        k.s.intersections(base, fold),
        Err(SketchError::AmbiguousIntersection { .. })
    ));
    assert_eq!(
        k.s.intersections(base, base),
        Err(SketchError::DegenerateReference)
    );
}

#[test]
fn overlaps_and_osculation_are_refused_by_name() {
    let mut k = Kit::new();
    let a = k.arc([0.0, 0.0], 2.0, 0.0, 2.0);
    let b = k.arc([0.0, 0.0], 2.0, 1.0, 3.0);
    let c = k.circle([0.0, 0.0], 2.0);
    let d = k.circle([0.0, 0.0], 2.1);
    for (p, q) in [(a, b), (a, c)] {
        match k.s.intersections(p, q) {
            Err(SketchError::AmbiguousIntersection { near, .. }) => {
                assert!((near[0].hypot(near[1]) - 2.0).abs() < 1e-3);
            }
            other => panic!("{other:?}"),
        }
    }
    expect(&k.s, a, d, &[]);
    // The circle of curvature at an ellipse's vertex (a = 2, b = 1): radius
    // b^2 / a = 1/2, center (1.5, 0).
    let e = k.ellipse([0.0, 0.0], [2.0, 0.0], 1.0);
    let osculating = k.circle([1.5, 0.0], 0.5);
    assert!(matches!(
        k.s.intersections(e, osculating),
        Err(SketchError::AmbiguousIntersection { .. })
    ));
}

#[test]
fn ellipses_and_splines_meet_where_the_formulas_say() {
    let mut k = Kit::new();
    // x^2/16 + y^2/4 = 1 with y = x/2: x = ±sqrt(8). With its quarter-turned
    // copy: x^2 = y^2 = 16/5.
    let e = k.ellipse([0.0, 0.0], [4.0, 0.0], 2.0);
    let l = k.line([-5.0, -2.5], [5.0, 2.5]);
    let f = k.ellipse([0.0, 0.0], [0.0, 4.0], 2.0);
    let x = 8.0_f64.sqrt();
    expect(&k.s, e, l, &[([x, 0.5 * x], X), ([-x, -0.5 * x], X)]);
    let q = 3.2_f64.sqrt();
    let four = [[q, q], [-q, q], [-q, -q], [q, -q]].map(|p| (p, X));
    expect(&k.s, e, f, &four);
    // Inscribed circle: touches at both ends of the short axis.
    let c = k.circle([0.0, 0.0], 2.0);
    expect(&k.s, e, c, &[([0.0, 2.0], T), ([0.0, -2.0], T)]);
    // Evenly spaced control points on y = x^2 blossoms give the parabola:
    // the clamped control spline with one piece is the cubic Bézier curve
    // of (0,0),(1,0),(2,1),(3,3) = (3t, 3t^2): y = x^2 / 3.
    let p = k.spline(
        &[[0.0, 0.0], [1.0, 0.0], [2.0, 1.0], [3.0, 3.0]],
        SplineKind::Control,
    );
    let across = k.line([0.5, 0.75], [9.0, 0.75]);
    let tangent = k.line([0.0, -0.75], [3.0, 2.25]);
    expect(&k.s, p, across, &[([1.5, 0.75], X)]);
    expect(&k.s, p, tangent, &[([1.5, 0.75], T)]);
}

/// Distance-like residual of a point in the curve's own equation, from the
/// sketch data alone.
fn residual(s: &Sketch, c: C, p: [f64; 2]) -> f64 {
    let at = |id| {
        let q = s.point(id).unwrap();
        [q.x, q.y]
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
            let (c, a) = (at(q.center), at(q.start));
            (p[0] - c[0]).hypot(p[1] - c[1]) - (a[0] - c[0]).hypot(a[1] - c[1])
        }
        C::Ellipse(id) => {
            let q = s.ellipse(id).unwrap();
            let (c, v) = (at(q.center), at(q.vertex));
            let (a, d) = ([v[0] - c[0], v[1] - c[1]], [p[0] - c[0], p[1] - c[1]]);
            let r = a[0].hypot(a[1]);
            let x = (d[0] * a[0] + d[1] * a[1]) / (r * r);
            let y = (a[0] * d[1] - a[1] * d[0]) / (r * q.minor);
            (x.hypot(y) - 1.0) * r.min(q.minor)
        }
        C::Spline(id) => {
            // Closest of many samples, refined by golden section.
            let curve = s.spline_curve(id).unwrap();
            let end = *curve.breaks.last().unwrap();
            let gap = |t: f64| {
                let q = curve.point(t);
                (q[0] - p[0]).hypot(q[1] - p[1])
            };
            let n = 4000;
            let at = |i: usize| end * i as f64 / n as f64;
            let i = (0..=n)
                .min_by(|&i, &j| gap(at(i)).total_cmp(&gap(at(j))))
                .unwrap();
            let (mut lo, mut hi) = (at(i.saturating_sub(1)), at((i + 1).min(n)));
            for _ in 0..80 {
                let (a, b) = (hi - 0.618 * (hi - lo), lo + 0.618 * (hi - lo));
                if gap(a) < gap(b) { hi = b } else { lo = a }
            }
            gap(0.5 * (lo + hi))
        }
        C::EllipticArc(_) => unreachable!(),
    }
}

#[test]
fn random_pairs_hide_nothing_and_invent_nothing() {
    let mut noise = Noise(3);
    let mut kinds = [0_usize; 2];
    let mut refused = 0;
    let mut most = 0.0_f64;
    for round in 0..260 {
        let mut k = Kit::new();
        let mut spot = |r: f64| [r * noise.next(), r * noise.next()];
        let pool = [
            k.line(spot(10.0), spot(10.0)),
            k.circle(spot(4.0), 1.0 + spot(3.0)[0].abs()),
            k.arc(
                spot(4.0),
                2.0 + spot(2.0)[0],
                6.0 * spot(1.0)[0],
                6.5 + spot(4.0)[0],
            ),
            k.ellipse(spot(4.0), spot(9.0), 1.0 + spot(2.0)[0]),
            k.spline(
                &[spot(9.0), spot(9.0), spot(9.0), spot(9.0), spot(9.0)],
                SplineKind::Interpolated,
            ),
            k.spline(
                &[
                    spot(9.0),
                    spot(9.0),
                    spot(9.0),
                    spot(9.0),
                    spot(9.0),
                    spot(9.0),
                ],
                SplineKind::Control,
            ),
        ];
        let (a, b) = (pool[round % 6], pool[(round / 6 + 1 + round % 6) % 6]);
        if a == b {
            continue;
        }
        let m = match k.s.intersections(a, b) {
            Ok(m) => m,
            Err(e) => {
                eprintln!("{round} {a:?} {b:?} {e}");
                refused += 1;
                continue;
            }
        };
        for p in &m {
            kinds[usize::from(p.kind == T)] += 1;
            most = most.max(p.bound);
            for c in [a, b] {
                let r = residual(&k.s, c, p.point).abs();
                assert!(r <= p.bound + 1e-12, "{round} {c:?} {p:?} {r}");
            }
        }
        for (i, p) in m.iter().enumerate() {
            for q in &m[..i] {
                assert!(!close(p.point, q.point, 1e-6), "{round} {m:?}");
            }
        }
        // Walk both curves in chords and look for chords that cross.
        let n = 700;
        let walk = |c: C| -> Vec<[f64; 2]> {
            let at = |i| f64::from(i) / f64::from(n);
            (0..=n)
                .map(|i| k.s.curve_point(c, at(i)).unwrap())
                .collect()
        };
        let (pa, pb) = (walk(a), walk(b));
        let side = |p: [f64; 2], q: [f64; 2], r: [f64; 2]| {
            (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
        };
        for s in pa.windows(2) {
            for t in pb.windows(2) {
                if side(s[0], s[1], t[0]) * side(s[0], s[1], t[1]) < 0.0
                    && side(t[0], t[1], s[0]) * side(t[0], t[1], s[1]) < 0.0
                {
                    let near =
                        |p: &Meeting| (p.point[0] - s[0][0]).hypot(p.point[1] - s[0][1]) < 0.15;
                    assert!(m.iter().any(near), "{round} {a:?} {b:?} {s:?} {m:?}");
                }
            }
        }
    }
    eprintln!("crossings, contacts: {kinds:?}, refused {refused}, widest bound {most:e}");
    assert!(kinds[0] > 250, "{kinds:?}");
    assert_eq!(refused, 0);
}

#[test]
fn parameters_run_as_documented() {
    let mut k = Kit::new();
    let arc = k.arc([1.0, 0.0], 2.0, 0.5, 2.5);
    let p = k.s.curve_point(arc, 0.25).unwrap();
    assert!(close(
        p,
        [1.0 + 2.0 * 1.0_f64.cos(), 2.0 * 1.0_f64.sin()],
        1e-14
    ));
    assert!(
        (k.s.nearest_parameter(arc, [1.0 + 9.0 * 1.0_f64.cos(), 9.0 * 1.0_f64.sin()])
            .unwrap()
            - 0.25)
            .abs()
            < 1e-12
    );
    let e = k.ellipse([0.0, 0.0], [0.0, 3.0], 1.0);
    let t = 0.1 * TAU;
    let p = k.s.curve_point(e, 0.1).unwrap();
    assert!(close(p, [-t.sin(), 3.0 * t.cos()], 1e-14), "{p:?}");
    assert!(k.s.curve_point(e, 1.5).is_err());
}
