//! Exact carriers recovered from resampled edges: the fixtures of
//! [`super::super::solids`] and conic sections, described as splines and
//! polylines in every way an exporter may, and curves that must be refused.

use core::f64::consts::{PI, TAU};

use kgeom::frame::Frame;
use kgeom::vec::{Point3, Vec3};

use super::super::approx::{CubicSpline, cubic_spline, polyline, quintic_spline};
use super::super::canon::{Relation, compare};
use super::super::solids::{all, placements};
use super::super::tests::support::{Rigid, cone, cyl, fr, plane, sphere, torus};
use super::super::{Component, SsiCurve, components};
use super::{Approximant, Ends, RecoverError, Recovered, recover};
use crate::brep::{Brep, BrepCurve, BrepSurface, EdgeSpan};

/// Tolerance of most cases; the resampled splines are five times closer.
const TOL: f64 = 1e-6;
const FINE: f64 = 2e-7;

fn spline(s: &CubicSpline) -> Approximant {
    Approximant::spline(3, &s.knots, &s.poles, None).unwrap()
}

/// The same spline traversed backwards.
fn backwards(s: &CubicSpline) -> CubicSpline {
    CubicSpline {
        knots: s.knots.iter().rev().map(|k| -k).collect(),
        poles: s.poles.iter().rev().copied().collect(),
        error_bound: s.error_bound,
    }
}

/// Piecewise cubic Hermite spline of `f` (value and derivative) on `n` equal
/// intervals.
fn hermite(f: &dyn Fn(f64) -> [Vec3; 2], t0: f64, t1: f64, n: u32) -> CubicSpline {
    let h = (t1 - t0) / f64::from(n);
    let (mut knots, mut poles) = (vec![t0; 4], vec![f(t0)[0]]);
    for k in 0..n {
        let (a, b) = (
            t0 + h * f64::from(k),
            if k + 1 == n {
                t1
            } else {
                t0 + h * f64::from(k + 1)
            },
        );
        let ([p, u], [q, v]) = (f(a), f(b));
        poles.extend([p + u * (h / 3.0), q - v * (h / 3.0), q]);
        knots.extend([b; 3]);
    }
    knots.push(t1);
    CubicSpline {
        knots,
        poles,
        error_bound: 0.0,
    }
}

/// The intersection edges of a form: curve, span and the surfaces of the
/// two faces using it.
fn edges(b: &Brep) -> Vec<(SsiCurve, EdgeSpan, [BrepSurface; 2])> {
    let mut out = Vec::new();
    for (ix, e) in b.edges.iter().enumerate() {
        let BrepCurve::Intersection(c) = b.curves[e.curve.0] else {
            continue;
        };
        let using: Vec<BrepSurface> = b
            .faces
            .iter()
            .filter(|f| f.loops.iter().flat_map(|l| &l.uses).any(|u| u.edge.0 == ix))
            .map(|f| b.surfaces[f.surface.0])
            .collect();
        out.push((c, e.span, [using[0], using[1]]));
    }
    out
}

fn section(r: &Recovered) -> SsiCurve {
    match r.carrier {
        BrepCurve::Intersection(c) => c,
        other => panic!("{other:?}"),
    }
}

/// `r` is the arc of `c` from `t0` to `t1`, traversed forwards or not.
fn is_arc(r: &Recovered, c: &SsiCurve, (t0, t1): (f64, f64), forward: bool, slack: f64) {
    let got = section(r);
    let Relation::Same { reversed } = compare(c, &got) else {
        panic!("another curve");
    };
    // The approximation runs with `c` when `forward`.
    assert_eq!(r.reversed, reversed == forward);
    let (first, last) = if reversed { (t1, t0) } else { (t0, t1) };
    assert!(r.range.0 < r.range.1);
    assert!((got.eval(r.range.0) - c.eval(first)).norm() < slack);
    assert!((got.eval(r.range.1) - c.eval(last)).norm() < slack);
    // The same stretch, not the complement: the arcs' midpoints agree in
    // which side they are on.
    let inside = got.eval(0.5 * (r.range.0 + r.range.1));
    let t = super::query::param_of(c, inside).unwrap();
    let t = c.period().map_or(t, |p| super::wrap(t, t0, p));
    assert!(t0 < t && t < t1, "{t} outside {t0}..{t1}");
}

#[test]
fn fixture_edges_come_back_from_splines_and_polylines() {
    let mut count = 0;
    for (frame, place) in placements().iter().enumerate() {
        for solid in all(place) {
            // Every fixture in the world frame, one edge of each elsewhere.
            let some = if frame == 0 { usize::MAX } else { 1 };
            for (c, span, [a, b]) in edges(&solid.brep).into_iter().take(some) {
                let (t0, t1) = match span {
                    EdgeSpan::Bounded { range, .. } => range,
                    EdgeSpan::Ring => (0.0, c.period().unwrap()),
                };
                let ends = |s: f64, e: f64| match span {
                    EdgeSpan::Bounded { .. } => Ends::Arc(c.eval(s), c.eval(e)),
                    EdgeSpan::Ring => Ends::Loop(c.eval(s)),
                };
                let fine = cubic_spline(&c, t0, t1, FINE).unwrap();
                let exact = |r: Result<Recovered, RecoverError>| {
                    r.unwrap_or_else(|e| panic!("{}: {e}", solid.name))
                };
                // Either order of the faces, either direction of the file.
                let r = exact(recover(&a, &b, &spline(&fine), &ends(t0, t1), TOL));
                assert!(r.deviation <= TOL);
                is_arc(&r, &c, (t0, t1), true, 1e-12);
                count += 1;
                if frame > 0 {
                    let back = spline(&backwards(&fine));
                    let r = exact(recover(&b, &a, &back, &ends(t1, t0), TOL));
                    is_arc(&r, &c, (t0, t1), false, 1e-12);
                    continue;
                }
                // A polyline is only as close as its chords.
                let chords = polyline(&c, t0, t1, 1e-3).unwrap();
                let points: Vec<Point3> = chords.iter().map(|p| p.1).collect();
                let chords = Approximant::polyline(&points).unwrap();
                let r = exact(recover(&a, &b, &chords, &ends(t0, t1), 1.5e-3));
                is_arc(&r, &c, (t0, t1), true, 1e-12);
                assert!(matches!(
                    recover(&a, &b, &chords, &ends(t0, t1), TOL),
                    Err(RecoverError::OffIntersection { distance }) if distance > TOL && distance < 1.1e-3
                ));
            }
        }
    }
    assert_eq!(count, 23 + 2 * 13);
}

/// A closed spline whose origin is anywhere, cut by vertices anywhere: arcs
/// through the spline's origin, through the carrier's origin, and loops.
#[test]
fn ends_select_the_span_of_a_closed_spline() {
    let id = Rigid::id();
    let shaft = cyl(&id, fr([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), 1.0);
    let bore = cyl(
        &id,
        fr([0.0, 0.1, 0.0], [1.0, 0.2, 0.3], [0.0, 1.0, 0.0]),
        0.4,
    );
    let Component::Curve(c) = components(&shaft, &bore).unwrap().components[0] else {
        panic!("a general curve");
    };
    let p = c.period().unwrap();
    for origin in [0.0, 0.37 * p, 0.9 * p] {
        let s = spline(&cubic_spline(&c, origin, origin + p, FINE).unwrap());
        for (from, sweep) in [
            (0.0, 0.25),
            (0.8, 0.4),
            (0.37, 0.5),
            (0.2, 0.17),
            (0.6, 0.95),
        ] {
            let (t0, t1) = (from * p, (from + sweep) * p);
            let ends = Ends::Arc(c.eval(t0), c.eval(t1));
            let r = recover(&shaft, &bore, &s, &ends, TOL).unwrap();
            is_arc(&r, &c, (t0, t1), true, 1e-12);
        }
        for at in [0.0, 0.37, 0.61] {
            let r = recover(&shaft, &bore, &s, &Ends::Loop(c.eval(at * p)), TOL).unwrap();
            assert!((r.range.1 - r.range.0 - p).abs() < 1e-14 && !r.reversed);
            assert!((section(&r).eval(r.range.0) - c.eval(at * p)).norm() < 1e-12);
        }
        let r = recover(&shaft, &bore, &s, &Ends::Ring, TOL).unwrap();
        assert_eq!(r.range, (0.0, p));
        assert_eq!(
            compare(&c, &section(&r)),
            Relation::Same { reversed: false }
        );
    }
    // Vertices inside an open spline trim it.
    let s = spline(&cubic_spline(&c, 0.1 * p, 0.9 * p, FINE).unwrap());
    let ends = Ends::Arc(c.eval(0.3 * p), c.eval(0.5 * p));
    let r = recover(&shaft, &bore, &s, &ends, TOL).unwrap();
    is_arc(&r, &c, (0.3 * p, 0.5 * p), true, 1e-12);
    for (ends, why) in [
        (Ends::Arc(c.eval(0.5 * p), c.eval(0.3 * p)), "reverse order"),
        (
            Ends::Arc(c.eval(0.3 * p), c.eval(0.95 * p)),
            "not on the curve",
        ),
        (Ends::Loop(c.eval(0.3 * p)), "open curve"),
        (Ends::Ring, "open curve"),
        (Ends::Arc(c.eval(0.3 * p), c.eval(0.3 * p)), "coincide"),
    ] {
        match recover(&shaft, &bore, &s, &ends, TOL) {
            Err(RecoverError::Extent(e)) => assert!(e.contains(why), "{e}"),
            other => panic!("{why}: {other:?}"),
        }
    }
}

/// Viviani's curve closes after `4π` and passes its node twice; whole and
/// cut, it is followed through the node on the right branch.
#[test]
fn a_curve_of_period_four_pi_is_followed_through_its_node() {
    let id = Rigid::id();
    let ball = sphere(&id, [0.0; 3], 1.0);
    let pipe = cyl(
        &id,
        fr([0.5, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        0.5,
    );
    let s = components(&ball, &pipe).unwrap();
    let [Component::Curve(c)] = s.components[..] else {
        panic!("{:?}", s.components);
    };
    let p = c.period().unwrap();
    assert!((p - 2.0 * TAU).abs() < 1e-15);
    // Viviani's window, written independently of the module.
    let viviani = |t: f64| {
        let (s, k) = kcore::math::sincos(t);
        let (sh, ch) = kcore::math::sincos(0.5 * t);
        [
            Vec3::new(0.5 + 0.5 * k, 0.5 * s, sh),
            Vec3::new(-0.5 * s, 0.5 * k, 0.5 * ch),
        ]
    };
    let whole = spline(&hermite(&viviani, 0.3, 0.3 + 2.0 * TAU, 200));
    for ends in [
        Ends::Ring,
        Ends::Loop(viviani(0.3)[0]),
        Ends::Loop(viviani(1.0)[0]),
    ] {
        let r = recover(&ball, &pipe, &whole, &ends, TOL).unwrap();
        assert!((r.range.1 - r.range.0 - p).abs() < 1e-14);
        assert!(matches!(compare(&c, &section(&r)), Relation::Same { .. }));
    }
    // An arc through the node (1, 0, 0) at t = 0 and t = 2π.
    for at in [0.0, TAU] {
        let (t0, t1) = (at - 0.8, at + 1.1);
        let s = spline(&hermite(&viviani, t0, t1, 40));
        let ends = Ends::Arc(viviani(t0)[0], viviani(t1)[0]);
        let r = recover(&ball, &pipe, &s, &ends, TOL).unwrap();
        assert!((r.range.1 - r.range.0 - 1.9).abs() < 1e-8, "{:?}", r.range);
    }
}

/// The export spline keeps its proven distance at the same parameter, over
/// spans that cross the parameter origin and over whole closed curves
/// (periods 2π and 4π), and leads back to its curve.
#[test]
fn quintic_splines_keep_their_bound_and_come_back() {
    let id = Rigid::id();
    let ball = sphere(&id, [0.0; 3], 1.0);
    let upright = |x: f64, r: f64| {
        let f = fr([x, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        cyl(&id, f, r)
    };
    for (pipe, period) in [(upright(0.5, 0.5), 2.0 * TAU), (upright(0.4, 0.3), TAU)] {
        let s = components(&ball, &pipe).unwrap();
        let Component::Curve(c) = s.components[0] else {
            panic!("{:?}", s.components);
        };
        for (t0, t1, tol) in [
            (0.0, period, 1e-9),
            (0.7, 0.7 + period, 1e-6),
            (period - 1.0, period + 0.5, 1e-10),
        ] {
            let q = quintic_spline(&c, t0, t1, tol).unwrap();
            assert!(q.error_bound <= tol && q.breaks.len() < 200);
            let (n, knots) = (q.breaks.len() - 1, q.knots());
            assert_eq!((q.poles.len(), knots.len()), (3 * n + 3, 3 * n + 9));
            let approx = Approximant::spline(5, &knots, &q.poles, None).unwrap();
            assert_eq!(approx.pieces(), n);
            for (k, w) in q.breaks.windows(2).enumerate() {
                for x in [0.0, 0.2, 0.5, 0.9, 1.0] {
                    let p = approx.eval(k, x).unwrap();
                    let off = p.dist(c.eval(w[0] + (w[1] - w[0]) * x));
                    assert!(off <= q.error_bound + 1e-14, "{off:e} at {k}, {x}");
                }
            }
            let whole = (t1 - t0 - period).abs() < 1e-12;
            assert_eq!(whole, q.poles.first() == q.poles.last());
            let ends = if whole {
                Ends::Loop(c.eval(t0))
            } else {
                Ends::Arc(c.eval(t0), c.eval(t1))
            };
            let r = recover(&ball, &pipe, &approx, &ends, 2.0 * tol).unwrap();
            assert!(matches!(compare(&c, &section(&r)), Relation::Same { .. }));
            assert!((r.range.1 - r.range.0 - (t1 - t0)).abs() < 1e-12);
        }
        for bad in [0.0, -1.0, f64::NAN] {
            assert!(quintic_spline(&c, 0.0, 1.0, bad).is_err());
        }
        assert!(quintic_spline(&c, 1.0, 0.0, 1e-6).is_err());
    }
}

/// Position and derivative of a curve.
type Path<'a> = &'a dyn Fn(f64) -> [Vec3; 2];

/// Splines through circles, ellipses and lines between analytic surfaces
/// come back as those classes.
#[test]
fn conics_come_back_as_conics() {
    let m = Rigid {
        m: [[0.36, 0.48, -0.8], [-0.8, 0.6, 0.0], [0.48, 0.64, 0.6]],
        t: Vec3::new(0.3, -1.1, 0.7),
    };
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let shaft = cyl(&m, fr([0.0; 3], z, x), 0.7);
    let level = plane(&m, fr([0.2, 0.1, 0.4], z, x));
    let slant = plane(&m, fr([0.0, 0.0, 0.4], [0.0, -0.6, 0.8], x));
    let side = plane(&m, fr([0.42, 0.0, 0.0], x, z));
    let bead = torus(&m, fr([0.0; 3], z, x), 0.7, 0.4);
    let funnel = cone(&m, fr([0.0, 0.0, 0.4], z, x), 0.7, 0.3);
    let at = |p: [f64; 3], v: [f64; 3]| [m.pt(Point3::from_array(p)), m.dir(Vec3::from_array(v))];
    let ring = |r: f64, z: f64, k: f64| {
        move |t: f64| {
            let (s, c) = kcore::math::sincos(t);
            at([r * c, r * s, z + k * r * s], [-r * s, r * c, k * r * c])
        }
    };
    let circle = ring(0.7, 0.4, 0.0);
    let ellipse = ring(0.7, 0.4, 0.75);
    let line = |t: f64| at([0.42, 0.56, t], [0.0, 0.0, 1.0]);
    let cases: [(&str, BrepSurface, BrepSurface, Path<'_>); 6] = [
        ("circle", shaft, level, &circle),
        ("circle", bead, level, &circle),
        ("circle", funnel, shaft, &circle),
        ("circle", funnel, level, &circle),
        ("ellipse", slant, shaft, &ellipse),
        ("line", side, shaft, &line),
    ];
    for (class, a, b, f) in cases {
        // The torus's own circle at height 0.4 is its top parallel (tangent
        // to the plane): still that circle.
        for (t0, t1) in [(0.2, 1.7), (-1.0, 2.0), (2.0, 2.0 + 1.9 * PI)] {
            let s = spline(&hermite(f, t0, t1, 80));
            let r = recover(&a, &b, &s, &Ends::Arc(f(t0)[0], f(t1)[0]), TOL)
                .unwrap_or_else(|e| panic!("{class}: {e}"));
            let got = match r.carrier {
                BrepCurve::Circle(_) => "circle",
                BrepCurve::Ellipse(_) => "ellipse",
                BrepCurve::Line(_) => "line",
                BrepCurve::Intersection(_) => "general",
                BrepCurve::Spline(_) => panic!("no such fixture"),
            };
            assert_eq!(got, class);
            assert!((r.range.1 - r.range.0 - (t1 - t0)).abs() < 1e-12);
            let (s, e) = if r.reversed {
                (r.range.1, r.range.0)
            } else {
                r.range
            };
            assert!((r.carrier.eval(s) - f(t0)[0]).norm() < 1e-12);
            assert!((r.carrier.eval(e) - f(t1)[0]).norm() < 1e-12);
            let middle = r.carrier.eval(0.5 * (s + e));
            assert!((middle - f(0.5 * (t0 + t1))[0]).norm() < 1e-12);
        }
        if class != "line" {
            let s = spline(&hermite(f, 0.5, 0.5 + TAU, 80));
            let r = recover(&a, &b, &s, &Ends::Loop(f(0.5)[0]), TOL).unwrap();
            assert!((r.range.1 - r.range.0 - TAU).abs() < 1e-15);
        }
    }
    // The exact circle as a rational quadratic (nine poles), unclamped
    // cubic lines, and high degree.
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let square = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let poles: Vec<Point3> = square
        .map(|(x, y)| at([0.7 * x, 0.7 * y, 0.4], x_dir())[0])
        .to_vec();
    let weights: Vec<f64> = (0..9).map(|k| if k % 2 == 0 { 1.0 } else { h }).collect();
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let nurbs = Approximant::spline(2, &knots, &poles, Some(&weights)).unwrap();
    let r = recover(&level, &shaft, &nurbs, &Ends::Loop(circle(1.0)[0]), 1e-12).unwrap();
    assert!(matches!(r.carrier, BrepCurve::Circle(_)));
    let along: Vec<Point3> = (0..8).map(|k| line(f64::from(k))[0]).collect();
    let uniform: Vec<f64> = (0..12).map(f64::from).collect();
    let unclamped = Approximant::spline(3, &uniform, &along, None).unwrap();
    let r = recover(
        &side,
        &shaft,
        &unclamped,
        &Ends::Arc(line(1.0)[0], line(6.0)[0]),
        1e-12,
    );
    assert!((r.unwrap().range.1).is_finite());
    let bezier = [vec![0.0; 8], vec![1.0; 8]].concat();
    let high = Approximant::spline(7, &bezier, &along, None).unwrap();
    let r = recover(
        &side,
        &shaft,
        &high,
        &Ends::Arc(line(0.5)[0], line(6.0)[0]),
        1e-12,
    );
    assert!((r.unwrap().range.1).is_finite());
}

fn x_dir() -> [f64; 3] {
    [1.0, 0.0, 0.0]
}

/// Normal of a cylinder about the world `z`.
fn shaft_normal(p: Point3) -> Vec3 {
    Vec3::new(p.x, p.y, 0.0).normalized().unwrap()
}

/// Curves that follow no component, ends off the curve, surfaces with no
/// usable intersection: each refused by its type.
#[test]
fn what_does_not_follow_one_component_is_refused() {
    let id = Rigid::id();
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let shaft = cyl(&id, fr([0.0; 3], z, x), 1.0);
    let bore = cyl(&id, fr([0.0; 3], x, z), 0.5);
    let two = components(&shaft, &bore).unwrap().components;
    let [Component::Curve(c), Component::Curve(d)] = two[..] else {
        panic!("two loops");
    };
    let p = c.period().unwrap();
    let fine = cubic_spline(&c, 0.0, p, FINE).unwrap();
    let whole = Ends::Loop(c.eval(0.0));
    let refuse = |a: &BrepSurface, b: &BrepSurface, s: &Approximant, e: &Ends| {
        recover(a, b, s, e, TOL).expect_err("refused")
    };
    // One control point moved off the surfaces, by more and more.
    for (k, by) in [(7, 1e-5), (31, 1e-3), (2, 0.4)] {
        let mut bad = fine.clone();
        bad.poles[k] += Vec3::new(0.3 * by, by, -0.5 * by);
        let e = refuse(&shaft, &bore, &spline(&bad), &whole);
        assert!(
            matches!(e, RecoverError::OffIntersection { distance } if distance > TOL && distance < by),
            "{e:?}"
        );
    }
    // From one loop across to the other.
    let mut across = cubic_spline(&c, 0.0, 0.4 * p, FINE).unwrap();
    let other = cubic_spline(&d, 0.3 * p, 0.6 * p, FINE).unwrap();
    let shift = across.knots[across.knots.len() - 1] - other.knots[0];
    let join = (across.poles[across.poles.len() - 1], other.poles[0]);
    let n = across.knots.len();
    across.knots.truncate(n - 1);
    let bridge = across.knots[n - 2] + 1.0;
    across.knots.extend([bridge; 3]);
    across
        .poles
        .extend([1.0, 2.0].map(|s| join.0 + (join.1 - join.0) * (s / 3.0)));
    across.poles.extend(&other.poles);
    across
        .knots
        .extend(other.knots[4..].iter().map(|k| k + shift + 1.0));
    let ends = Ends::Arc(c.eval(0.0), d.eval(0.6 * p));
    let e = refuse(&shaft, &bore, &spline(&across), &ends);
    assert!(
        matches!(e, RecoverError::OffIntersection { distance } if distance > 1e-3),
        "{e:?}"
    );
    // Surfaces that do not meet, coincide, or are not a supported pair.
    let s = spline(&fine);
    let far = cyl(&id, fr([0.0, 9.0, 0.0], x, z), 0.5);
    let e = refuse(&shaft, &far, &s, &whole);
    assert_eq!(
        e,
        RecoverError::OffIntersection {
            distance: f64::INFINITY
        }
    );
    let e = refuse(&shaft, &shaft, &s, &whole);
    assert_eq!(e, RecoverError::Section(super::SsiError::Coincident));
    let ring = torus(&id, fr([0.2, 0.3, 0.1], [0.3, 0.4, 0.5], x), 1.0, 0.2);
    let e = refuse(&shaft, &ring, &s, &whole);
    assert!(matches!(
        e,
        RecoverError::Section(super::SsiError::NotSupported { .. })
    ));
    // The wrong pair of surfaces.
    let wide = cyl(&id, fr([0.0; 3], x, z), 0.5 + 1e-5);
    let e = refuse(&shaft, &wide, &s, &whole);
    assert!(matches!(e, RecoverError::OffIntersection { distance } if distance < 1.3e-5));
    // A vertex just off the curve but near enough to select a span.
    let off = c.eval(0.2 * p) + shaft_normal(c.eval(0.2 * p)) * (1.5 * TOL);
    let q = c.eval(0.7 * p);
    let e = refuse(&shaft, &bore, &s, &Ends::Arc(off, q));
    assert!(
        matches!(e, RecoverError::EndOffCurve { distance } if distance > TOL),
        "{e:?}"
    );
    // Twice around a closed curve.
    let twice = hermite(
        &|t| {
            let d = c.eval_derivs(t, 1).d;
            [d[0], d[1]]
        },
        0.0,
        2.0 * p,
        200,
    );
    let e = refuse(&shaft, &bore, &spline(&twice), &Ends::Ring);
    assert!(matches!(e, RecoverError::Extent(w) if w.contains("once around")));
    for tol in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let e = recover(&shaft, &bore, &s, &whole, tol).expect_err("refused");
        assert!(matches!(e, RecoverError::InvalidInput(_)));
    }
    let nan = Ends::Loop(Point3::new(f64::NAN, 0.0, 0.0));
    let e = refuse(&shaft, &bore, &s, &nan);
    assert!(matches!(e, RecoverError::InvalidInput(_)));
}

#[test]
fn malformed_splines_are_refused() {
    let p: Vec<Point3> = (0..5)
        .map(|k| Point3::new(f64::from(k), 0.0, 1.0))
        .collect();
    let good = [0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0];
    assert_eq!(Approximant::spline(2, &good, &p, None).unwrap().pieces(), 3);
    let nan = [0.0, 0.0, 0.0, f64::NAN, 2.0, 3.0, 3.0, 3.0];
    let cases: [(usize, Vec<f64>, Option<Vec<f64>>); 10] = [
        (0, good.to_vec(), None),
        (3, good.to_vec(), None),
        (99, good.to_vec(), None),
        (2, good[..7].to_vec(), None),
        (2, vec![0.0, 0.0, 0.0, 2.0, 1.0, 3.0, 3.0, 3.0], None),
        (2, vec![1.0; 8], None),
        (2, nan.to_vec(), None),
        (2, good.to_vec(), Some(vec![1.0; 4])),
        (2, good.to_vec(), Some(vec![1.0, 1.0, 0.0, 1.0, 1.0])),
        (2, good.to_vec(), Some(vec![1.0, -2.0, 1.0, 1.0, 1.0])),
    ];
    for (degree, knots, weights) in cases {
        let r = Approximant::spline(degree, &knots, &p, weights.as_deref());
        assert!(
            matches!(r, Err(RecoverError::InvalidCurve(_))),
            "{degree} {knots:?} {weights:?}"
        );
    }
    // An interior knot of multiplicity degree + 1 breaks the curve.
    let broken = [0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0];
    assert!(Approximant::spline(1, &broken, &p, None).is_err());
    let huge = [
        Point3::new(1e308, 0.0, 0.0),
        Point3::new(-1e308, 1e308, 0.0),
    ];
    let _ = Approximant::spline(1, &[0.0, 0.0, 1.0, 1.0], &huge, Some(&[1e308, 1.0]))
        .expect_err("overflow");
    assert!(Approximant::polyline(&p[..1]).is_err());
    assert!(Approximant::polyline(&[p[0], p[0]]).is_err());
    // The world frame is a valid placement of the pieces' own values.
    let line = Approximant::spline(2, &good, &p, None).unwrap();
    assert_eq!(line.ends(), [p[0], p[4]]);
    assert!(line.eval(3, 0.0).is_none() && Frame::world().origin() == Point3::default());
}

/// Splines that share their enclosures are the ones made alone, bit for bit.
#[test]
fn shared_enclosures_change_no_spline() {
    use super::super::approx::{
        SharedCells, chart_spline, chart_spline_shared, cubic_spline_shared,
    };
    let solids = crate::ssi::solids::all(&crate::ssi::solids::placements()[1]);
    let mut seen = 0;
    for curve in solids.iter().flat_map(|solid| &solid.brep.curves) {
        let crate::brep::BrepCurve::Intersection(c) = curve else {
            continue;
        };
        let Some(p) = c.period() else { continue };
        let shared = SharedCells::new(c);
        for surface in [c.host(), c.cutter()] {
            let together = chart_spline_shared(&shared, 0.0, p, &surface, 1e-7).unwrap();
            assert_eq!(together, chart_spline(c, 0.0, p, &surface, 1e-7).unwrap());
        }
        let together = cubic_spline_shared(&shared, 0.0, p, 1e-7).unwrap();
        assert_eq!(together, cubic_spline(c, 0.0, p, 1e-7).unwrap());
        seen += 1;
    }
    assert!(seen >= 8, "{seen}");
}
