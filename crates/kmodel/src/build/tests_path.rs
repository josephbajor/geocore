//! Sweeps along paths and helices against closed forms.
//!
//! A plane region of area `A` carried normal to a path through its centroid
//! sweeps `A · L`, whatever turns it about the path; a disc's side sweeps
//! `2πr · L`. A region in a half-plane through an axis sweeps the integral
//! of the distance from the axis over the region per radian, whatever its
//! motion along the axis.
//!
//! The default suite takes the costly solids at one placement; all of them:
//! `cargo test --release -p kmodel --lib tests_path -- --ignored`.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use kcore::math::sincos;
use kgeom::curve::Curve;
use kgeom::frame::Frame;
use kgeom::nurbs::{NurbsCurve, interpolate_closed};
use kgeom::vec::{Point2, Point3, Vec3};

use super::curved_solids::{Mass, p};
use super::tests_loft::{circle, measures, places, polygon, rounded, square, valid};
use super::{
    BuildError, CurveProfile, EdgeSource, FaceSource, FrameRule, Helix, PathCurve, SkinError,
    sweep_curves, sweep_helix,
};
use crate::measure::mass_properties;

const TOLERANCE: f64 = 1e-9;

fn at(frame: &Frame, x: f64, y: f64, z: f64) -> Point3 {
    frame.point_at(x, y, z)
}

/// A space curve that starts along `z` of the frame.
pub(crate) fn wire(frame: &Frame) -> NurbsCurve {
    let points = [
        (0.0, 0.0, 0.0),
        (0.0, 0.0, 1.5),
        (1.0, 0.5, 3.0),
        (3.0, 0.0, 4.0),
        (4.5, 2.0, 4.0),
        (5.0, 4.0, 5.5),
    ];
    NurbsCurve::new(
        4,
        vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 1.0, 1.0, 1.0, 1.0, 1.0],
        points.iter().map(|q| at(frame, q.0, q.1, q.2)).collect(),
        None,
    )
    .unwrap()
}

/// Length by Simpson's rule on both sides of the inner knot.
fn length(curve: &NurbsCurve, cuts: &[f64]) -> f64 {
    let speed = |t: f64| curve.eval_derivs(t, 1).d[1].norm();
    cuts.windows(2)
        .map(|w| {
            let n = 400;
            let h = (w[1] - w[0]) / f64::from(n);
            (0..n)
                .map(|k| w[0] + h * f64::from(k))
                .map(|a| h / 6.0 * (speed(a) + 4.0 * speed(a + 0.5 * h) + speed(a + h)))
                .sum::<f64>()
        })
        .sum()
}

#[test]
fn a_disc_along_an_arc_is_a_torus_sector() {
    let (big, r, angle) = (3.0, 0.8, 2.0);
    for frame in &places() {
        // Turned about an axis along the frame's y through (3, 0).
        let path = [PathCurve::Arc {
            center: at(frame, big, 0.0, 0.0),
            axis: frame.y(),
            angle,
        }];
        let made = sweep_curves(
            frame,
            &circle(p(0.0, 0.0), r),
            &path,
            FrameRule::Minimal,
            TOLERANCE,
        )
        .unwrap();
        let brep = &made.solid.brep;
        valid("torus sector", brep);
        assert!(!brep.has_splines());
        assert_eq!(brep.faces.len(), 3);
        assert!(made.deviation < 1e-10, "{:e}", made.deviation);
        // Distance of the centroid: (R² + r²/4)/R times the chord factor.
        let (s, c) = sincos(0.5 * angle);
        let out = (big + r * r / (4.0 * big)) * s / (0.5 * angle);
        let mass = Mass {
            volume: PI * r * r * big * angle,
            area: TAU * r * big * angle + TAU * r * r,
            centroid: at(frame, big - out * c, 0.0, out * s),
        };
        measures("torus sector", brep, mass, 1e-11);
    }
}

/// What the default suite takes of the costly tables, and everything.
#[derive(Clone, Copy, PartialEq)]
enum Extent {
    Some,
    All,
}

#[test]
fn smooth_pipes_have_their_length_times_their_section() {
    pipes(&places()[2..], &[FrameRule::Minimal]);
}

#[test]
#[ignore = "minutes; see the head of the file"]
fn every_path_at_every_placement() {
    for frame in &places() {
        let up = frame.y();
        pipes(&[*frame], &[FrameRule::Minimal, FrameRule::Fixed { up }]);
    }
    let area = 0.8 * 0.5 - (4.0 - PI) * 0.01;
    bent_bars(&rounded(0.4, 0.25, 0.1), area, Extent::All);
    rings(Extent::All);
    springs(&places(), Extent::All);
}

fn pipes(frames: &[Frame], rules: &[FrameRule]) {
    for frame in frames {
        let curve = wire(frame);
        let l = length(&curve, &[0.0, 0.6, 1.0]);
        let r = 0.35;
        for &rule in rules {
            let path = [PathCurve::Spline(curve.clone())];
            let made =
                sweep_curves(frame, &circle(p(0.0, 0.0), r), &path, rule, TOLERANCE).unwrap();
            let brep = &made.solid.brep;
            valid("pipe", brep);
            assert_eq!(brep.faces.len(), 3);
            assert!(made.deviation < 2.0 * TOLERANCE, "{:e}", made.deviation);
            let m = mass_properties(brep).unwrap();
            let volume = PI * r * r * l;
            let area = TAU * r * (l + r);
            assert!(
                (m.volume / volume - 1.0).abs() < 1e-8,
                "{} {volume}",
                m.volume
            );
            assert!((m.area / area - 1.0).abs() < 1e-8, "{} {area}", m.area);
        }
    }
}

/// Lines, arcs and a spline in one path; corners in the profile. The volume
/// does not see the frame rule, the end of the profile does.
#[test]
fn mixed_paths_keep_the_section_and_its_bank() {
    bent_bars(&square(0.3), 0.36, Extent::Some);
}

fn bent_bars(profile: &CurveProfile, area: f64, extent: Extent) {
    let frame = places()[1];
    let segments = profile.outer.len();
    // Along z, a quarter turn towards x, then a spline that leaves along x
    // and a line on.
    let (z1, r) = (1.5, 2.0);
    let tail = [
        (2.0, 0.0, 3.5),
        (3.0, 0.0, 3.5),
        (4.0, 0.5, 3.5),
        (5.0, 1.5, 4.0),
    ];
    let spline = NurbsCurve::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        tail.iter().map(|q| at(&frame, q.0, q.1, q.2)).collect(),
        None,
    )
    .unwrap();
    let l = z1 + FRAC_PI_2 * r + length(&spline, &[0.0, 1.0]) + 1.5;
    let path = [
        PathCurve::Line {
            to: at(&frame, 0.0, 0.0, z1),
        },
        PathCurve::Arc {
            center: at(&frame, r, 0.0, z1),
            axis: frame.y(),
            angle: FRAC_PI_2,
        },
        PathCurve::Spline(spline),
        PathCurve::Line {
            to: at(&frame, 6.0, 2.5, 4.5),
        },
    ];
    let up = Vec3::new(0.2, 1.0, 0.1);
    let up = frame.x() * up.x + frame.y() * up.y + frame.z() * up.z;
    let rules = [FrameRule::Fixed { up }, FrameRule::Minimal];
    let count = if extent == Extent::All { 2 } else { 1 };
    for rule in rules.into_iter().take(count) {
        let made = sweep_curves(&frame, profile, &path, rule, TOLERANCE).unwrap();
        let brep = &made.solid.brep;
        valid("bent bar", brep);
        assert_eq!(brep.faces.len(), 4 * segments + 2);
        let m = mass_properties(brep).unwrap();
        let volume = area * l;
        assert!(
            (m.volume / volume - 1.0).abs() < 1e-8,
            "{} {volume}",
            m.volume
        );
        let faces = &made.solid.lineage.faces;
        for segment in 0..segments {
            for piece in 0..4 {
                let source = FaceSource::Side {
                    loop_index: 0,
                    segment,
                    piece,
                };
                assert_eq!(faces.iter().filter(|s| s[..] == [source]).count(), 1);
            }
        }
        let count = |f: &dyn Fn(&EdgeSource) -> bool| {
            let edges = &made.solid.lineage.edges;
            edges.iter().filter(|s| f(&s[0])).count()
        };
        assert_eq!(
            count(&|s| matches!(s, EdgeSource::Junction { .. })),
            3 * segments
        );
        assert_eq!(
            count(&|s| matches!(s, EdgeSource::Lateral { .. })),
            4 * segments
        );
        if rule == FrameRule::Minimal {
            continue;
        }
        // The end cap's edges: `up` keeps its direction in the profile.
        let bank = |s: Vec3, t: Vec3| {
            let across = (up - t * up.dot(t)).normalized().unwrap();
            (s.dot(across), s.cross(across).dot(t))
        };
        let end = (made.solid.lineage.edges.iter())
            .position(|s| matches!(s[0], EdgeSource::End { segment: 0, .. }))
            .unwrap();
        let begin = (made.solid.lineage.edges.iter())
            .position(|s| matches!(s[0], EdgeSource::Start { segment: 0, .. }))
            .unwrap();
        let along = |edge: usize| {
            let e = &brep.edges[edge];
            let crate::brep::EdgeSpan::Bounded { range, .. } = e.span else {
                panic!("a side")
            };
            (brep.curve_point(e.curve, range.1) - brep.curve_point(e.curve, range.0))
                .normalized()
                .unwrap()
        };
        let last = frame.x() * 1.0 + frame.y() * 1.0 + frame.z() * 0.5;
        let (a, b) = (
            bank(along(begin), frame.z()),
            bank(along(end), last.normalized().unwrap()),
        );
        assert!(
            (a.0 - b.0).abs() < 1e-8 && (a.1 - b.1).abs() < 1e-8,
            "{a:?} {b:?}"
        );
    }
}

#[test]
fn closed_paths_give_rings() {
    rings(Extent::Some);
}

fn rings(extent: Extent) {
    let frame = places()[1];
    let area = 0.8 * 0.5 - (4.0 - PI) * 0.01;
    let profile = rounded(0.4, 0.25, 0.1);
    let valid_ring = |name: &str, path: &[PathCurve], faces: usize, l: f64, tolerance: f64| {
        let rules = [FrameRule::Minimal, FrameRule::Fixed { up: frame.y() }];
        let count = if extent == Extent::All { 2 } else { 1 };
        for rule in rules.into_iter().take(count) {
            let made = sweep_curves(&frame, &profile, path, rule, TOLERANCE).unwrap();
            let brep = &made.solid.brep;
            valid(name, brep);
            assert_eq!(brep.faces.len(), faces, "{name}");
            let m = mass_properties(brep).unwrap();
            let volume = area * l;
            assert!(
                (m.volume / volume - 1.0).abs() < tolerance,
                "{name} {} {volume}",
                m.volume
            );
        }
    };
    let whole = [PathCurve::Arc {
        center: at(&frame, 3.0, 0.0, 0.0),
        axis: frame.y(),
        angle: TAU,
    }];
    valid_ring("ring", &whole, 8, TAU * 3.0, 1e-11);
    let track = [
        PathCurve::Line {
            to: at(&frame, 0.0, 0.0, 2.0),
        },
        PathCurve::Arc {
            center: at(&frame, 1.5, 0.0, 2.0),
            axis: frame.y(),
            angle: PI,
        },
        PathCurve::Line {
            to: at(&frame, 3.0, 0.0, 0.0),
        },
        PathCurve::Arc {
            center: at(&frame, 1.5, 0.0, 0.0),
            axis: frame.y(),
            angle: PI,
        },
    ];
    if extent == Extent::Some {
        return;
    }
    valid_ring("track", &track, 32, 4.0 + TAU * 1.5, 1e-11);
    // A smooth closed plane curve, symmetric about the start's normal so
    // that it leaves along z.
    let points: Vec<Point3> = [
        (0.0, 0.0),
        (1.0, 2.0),
        (3.5, 2.5),
        (5.0, 0.0),
        (3.5, -2.5),
        (1.0, -2.0),
    ]
    .iter()
    .map(|q| at(&frame, q.0, 0.0, q.1))
    .collect();
    let curve = interpolate_closed(&points).unwrap();
    let cuts: Vec<f64> = {
        let mut k = curve.knots().as_slice().to_vec();
        k.dedup();
        k
    };
    let l = length(&curve, &cuts);
    valid_ring("loop", &[PathCurve::Spline(curve)], 8, l, 1e-8);
}

#[test]
fn unsuitable_paths_are_refused() {
    let frame = Frame::world();
    let bar = square(0.5);
    let run = |path: &[PathCurve], rule: FrameRule| {
        sweep_curves(&frame, &bar, path, rule, TOLERANCE).map(|_| ())
    };
    let line = |x: f64, y: f64, z: f64| PathCurve::Line {
        to: Point3::new(x, y, z),
    };
    let arc = |x: f64, z: f64, angle: f64| PathCurve::Arc {
        center: Point3::new(x, 0.0, z),
        axis: Vec3::new(0.0, 1.0, 0.0),
        angle,
    };
    let free = FrameRule::Minimal;
    let up = |x, y, z| FrameRule::Fixed {
        up: Vec3::new(x, y, z),
    };
    let cases: [(&[PathCurve], FrameRule, SkinError); 13] = [
        (&[], free, SkinError::EmptyPath),
        (
            &[line(0.0, 0.0, 0.0)],
            free,
            SkinError::PathPiece { piece: 0 },
        ),
        (
            &[arc(3.0, 0.0, 7.0)],
            free,
            SkinError::PathPiece { piece: 0 },
        ),
        (
            &[line(0.0, 1e-6, 1.0)],
            free,
            SkinError::PathCorner { piece: 0 },
        ),
        (
            &[line(0.0, 0.0, 1.0), line(0.0, 1.0, 1.0)],
            free,
            SkinError::PathCorner { piece: 1 },
        ),
        (
            &[arc(3.0, 0.1, 1.0)],
            free,
            SkinError::PathCorner { piece: 0 },
        ),
        // The corner of the square reaches half a unit towards the centre.
        (&[arc(0.4, 0.0, 1.0)], free, SkinError::Folds { piece: 0 }),
        (
            &[arc(0.5, 0.0, 1.0)],
            free,
            SkinError::FoldUndecided { piece: 0 },
        ),
        (
            &[line(0.0, 0.0, 1.0)],
            up(0.0, 0.0, 1.0),
            SkinError::PathAlongDirection { piece: 0 },
        ),
        // The arc turns from z to x and past it.
        (
            &[arc(3.0, 0.0, 2.0)],
            up(1.0, 0.0, 0.0),
            SkinError::PathAlongDirection { piece: 0 },
        ),
        (
            &[line(0.0, 0.0, 1.0)],
            up(0.0, 0.0, 0.0),
            SkinError::InvalidDimension("up direction"),
        ),
        // Three quarters of a turn, and back across the start.
        (
            &[
                line(0.0, 0.0, 5.0),
                arc(2.0, 5.0, 1.5 * PI),
                line(-3.0, 0.0, 3.0),
            ],
            free,
            SkinError::NotEmbedded {
                pieces: [0, 2],
                at: [0.0; 3],
            },
        ),
        (
            &[arc(3.0, 0.0, TAU), arc(3.0, 0.0, 1.0)],
            free,
            SkinError::NotEmbedded {
                pieces: [0, 0],
                at: [0.0; 3],
            },
        ),
    ];
    for (k, (path, rule, expected)) in cases.into_iter().enumerate() {
        let found = run(path, rule).unwrap_err();
        match (found, expected) {
            // Overlap may be found undecided where faces coincide.
            (
                SkinError::NotEmbedded { pieces: a, .. }
                | SkinError::EmbeddingUndecided { pieces: a, .. },
                SkinError::NotEmbedded { pieces: b, .. },
            ) => assert_eq!(a, b, "{k}"),
            _ => assert_eq!(found, expected, "{k}"),
        }
    }
    // A closed space path turns the minimal frame: three quarter circles
    // around the corner of a cube.
    let quarter = |x: f64, y: f64, z: f64, axis: Vec3| PathCurve::Arc {
        center: Point3::new(x, y, z),
        axis,
        angle: FRAC_PI_2,
    };
    let o = Point3::new(-3.0, 0.0, 0.0);
    let octant = [
        quarter(o.x, o.y, o.z, Vec3::new(0.0, -1.0, 0.0)),
        quarter(o.x, o.y, o.z, Vec3::new(-1.0, 0.0, 0.0)),
        quarter(o.x, o.y, o.z, Vec3::new(0.0, 0.0, -1.0)),
    ];
    // These arcs meet at right angles, so the second is a corner.
    assert_eq!(run(&octant, free), Err(SkinError::PathCorner { piece: 1 }));
}

/// The integral of `f(distance, height)` over a region with weight one, by
/// the midpoint rule in polar coordinates of a disc.
fn over_disc(c: Point2, r: f64, f: impl Fn(f64, f64) -> f64) -> f64 {
    let (n, m) = (200, 64);
    let mut sum = 0.0;
    for i in 0..n {
        let s = r * (f64::from(i) + 0.5) / f64::from(n);
        for j in 0..m {
            let (sin, cos) = sincos(TAU * (f64::from(j) + 0.5) / f64::from(m));
            sum += f(c.x + s * cos, c.y + s * sin) * s;
        }
    }
    sum * r / f64::from(n) * TAU / f64::from(m)
}

/// Area swept by a circle: `|S_θ × S_s|² = ρ² + h² ρ′²` for a unit-speed
/// profile, rise `h` and growth `g` per radian (`g` turns ρ′ to
/// `ρ′ h − z′ g`, with `(ρ′, z′) = (−sin, cos)`).
fn spring_side(c: Point2, r: f64, h: f64, g: f64, angle: f64) -> f64 {
    let (n, m) = (2000, 256);
    let mut sum = 0.0;
    for i in 0..n {
        let turned = angle * (f64::from(i) + 0.5) / f64::from(n);
        for j in 0..m {
            let (sin, cos) = sincos(TAU * (f64::from(j) + 0.5) / f64::from(m));
            let rho = c.x + g * turned + r * cos;
            let across = -sin * h - cos * g;
            sum += (rho * rho + across * across).sqrt();
        }
    }
    sum * angle / f64::from(n) * TAU * r / f64::from(m)
}

#[test]
fn springs_have_the_volume_of_the_ring() {
    springs(&places()[2..], Extent::Some);
}

fn springs(frames: &[Frame], extent: Extent) {
    let (c, r) = (p(3.0, 0.5), 0.4);
    let spring = |pitch, turns, growth, left| Helix {
        pitch,
        turns,
        growth,
        left,
    };
    let helices = [
        spring(1.5, 0.3, 0.0, true),
        spring(1.0, 1.25, 0.5, false),
        spring(1.0, 3.0, 0.0, false),
        spring(-1.2, 2.0, 0.0, true),
        // A flat spiral.
        spring(0.0, 2.0, 1.0, false),
    ];
    let count = if extent == Extent::All { 5 } else { 2 };
    for frame in frames {
        for &helix in &helices[..count] {
            let made = sweep_helix(frame, &circle(c, r), helix, TOLERANCE).unwrap();
            let brep = &made.solid.brep;
            let name = format!("{helix:?}");
            valid(&name, brep);
            assert!(made.deviation < 2.0 * TOLERANCE, "{:e}", made.deviation);
            let angle = helix.turns * TAU;
            let (h, g) = (helix.pitch / TAU, helix.growth / TAU);
            let volume = PI * r * r * angle * (c.x + 0.5 * g * angle);
            let area = spring_side(c, r, h, g, angle) + TAU * r * r;
            let m = mass_properties(brep).unwrap();
            assert!(
                (m.volume / volume - 1.0).abs() < 1e-8,
                "{name} {}",
                m.volume
            );
            assert!(
                (m.area / area - 1.0).abs() < 1e-6,
                "{name} {} {area}",
                m.area
            );
            if helix.growth == 0.0 {
                // The first moment: ∫ρ² dA over the turn.
                let second = over_disc(c, r, |rho, _| rho * rho) / over_disc(c, r, |rho, _| rho);
                let (s, cos) = sincos(angle);
                let side = if helix.left { -1.0 } else { 1.0 };
                let centroid = at(
                    frame,
                    second * s / angle,
                    side * second * (1.0 - cos) / angle,
                    c.y + 0.5 * h * angle,
                );
                assert!((m.centroid - centroid).norm() < 1e-4 * r, "{name}");
            }
        }
    }
}

/// A trapezoidal thread: its flanks and crest are faces of their own.
#[test]
fn threads_have_their_lineage() {
    let frame = places()[1];
    let tooth = polygon(&[p(2.0, -0.4), p(2.5, -0.2), p(2.5, 0.2), p(2.0, 0.4)]);
    let helix = Helix {
        pitch: 1.0,
        turns: 2.0,
        growth: 0.0,
        left: false,
    };
    let made = sweep_helix(&frame, &tooth, helix, TOLERANCE).unwrap();
    valid("thread", &made.solid.brep);
    assert_eq!(made.solid.brep.faces.len(), 6);
    // ∫ρ dA: strips of height 0.8 − 0.8 (ρ − 2).
    let moment = 0.8 * (2.5_f64.powi(2) - 4.0) / 2.0
        - 0.8 * ((2.5_f64.powi(3) - 8.0) / 3.0 - (2.5_f64.powi(2) - 4.0));
    let m = mass_properties(&made.solid.brep).unwrap();
    assert!((m.volume / (moment * TAU * 2.0) - 1.0).abs() < 1e-8);
    for segment in 0..4 {
        let source = FaceSource::Side {
            loop_index: 0,
            segment,
            piece: 0,
        };
        assert!(made.solid.lineage.faces.contains(&vec![source]));
    }
}

#[test]
fn unsuitable_helices_are_refused() {
    let frame = Frame::world();
    let run = |profile: &CurveProfile, pitch, turns, growth| {
        let helix = Helix {
            pitch,
            turns,
            growth,
            left: false,
        };
        sweep_helix(&frame, profile, helix, TOLERANCE).map(|_| ())
    };
    let wire = circle(p(3.0, 0.0), 0.5);
    let overlap = |turns| Err(SkinError::TurnsOverlap { turns });
    assert_eq!(run(&wire, 1.01, 3.0, 0.0), Ok(()));
    assert_eq!(run(&wire, 1.0, 3.0, 0.0), overlap(1));
    assert_eq!(run(&wire, 0.9, 1.0, 0.0), overlap(1));
    // Less than a turn never meets itself.
    assert_eq!(run(&wire, 0.0, 0.9, 0.0), Ok(()));
    // A hook that the second turn runs into, though not the first.
    let hook = polygon(&[
        p(3.0, 0.0),
        p(3.2, 0.0),
        p(3.2, 1.8),
        p(3.6, 1.8),
        p(3.6, 0.1),
        p(3.8, 0.1),
        p(3.8, 2.0),
        p(3.0, 2.0),
    ]);
    assert_eq!(run(&hook, 1.0, 1.5, 0.0), overlap(1));
    let axis = Err(SkinError::Profile {
        section: 0,
        reason: BuildError::CrossesAxis,
    });
    assert_eq!(run(&circle(p(0.4, 0.0), 0.5), 2.0, 1.0, 0.0), axis);
    assert_eq!(run(&wire, 2.0, 3.0, -1.0), axis);
    assert_eq!(
        run(&wire, 2.0, 0.0, 0.0),
        Err(SkinError::InvalidDimension("turns of a helix"))
    );
}
