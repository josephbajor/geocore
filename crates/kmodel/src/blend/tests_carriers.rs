//! Blends beside every carrier the section solver takes: planes, cylinders,
//! cones, spheres and tori, convex and concave, all three kinds of chamfer
//! and the fillet.
//!
//! The oracle works in the plane across the edge and shares nothing with
//! the kernel's solver. The two neighbours are traced from the corner by
//! arc length; the contact of a fillet is found by marching its centre
//! along one trace until it is one radius from the other, that of a chamfer
//! by the length of the chord. The region between the corner and the blend,
//! its first moment and the lengths of its sides are line integrals, done
//! numerically. Swept along the edge they give the change of volume and
//! area (Pappus, for a circular edge).

use core::f64::consts::PI;

use kcore::math::{atan2, sincos};
use kgeom::frame::Frame;
use kgeom::vec::Point3;

use super::tests::{TOLERANCE, blends, frames, near, pick};
use super::{EdgeBlend, FaceOrigin, blend_edges_traced};
use crate::boolean::{BoolOp, boolean};
use crate::brep::{Brep, BrepCurve, EdgeIx, FaceIx};
use crate::build::{block, cone, cylinder, sphere, torus};
use crate::check::check_brep;
use crate::geom::Surface;
use crate::measure::{area, volume};
use crate::tess::{Mesh, TessOptions};

type P = [f64; 2];

fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1]]
}
fn along(a: P, d: P, t: f64) -> P {
    [a[0] + d[0] * t, a[1] + d[1] * t]
}
fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}
fn norm(a: P) -> f64 {
    dot(a, a).sqrt()
}
fn unit(a: P) -> P {
    [a[0] / norm(a), a[1] / norm(a)]
}

/// A neighbour's trace from the corner: straight, or round about a centre.
#[derive(Clone, Copy)]
enum Trace {
    /// Leaves along this direction.
    Line(P),
    /// Centre, and a direction it leaves toward (rather than away from).
    Round(P, P),
}

impl Trace {
    /// The point at arc length `t` from `corner`, and the direction there.
    fn at(self, corner: P, t: f64) -> (P, P) {
        match self {
            Trace::Line(d) => (along(corner, unit(d), t), unit(d)),
            Trace::Round(center, hint) => {
                let arm = sub(corner, center);
                let turn = if dot([-arm[1], arm[0]], hint) > 0.0 {
                    1.0
                } else {
                    -1.0
                };
                let (s, c) = sincos(turn * t / norm(arm));
                let arm = [c * arm[0] - s * arm[1], s * arm[0] + c * arm[1]];
                (
                    along(center, arm, 1.0),
                    unit([-turn * arm[1], turn * arm[0]]),
                )
            }
        }
    }

    fn distance(self, corner: P, p: P) -> f64 {
        match self {
            Trace::Line(d) => dot(sub(p, corner), [-unit(d)[1], unit(d)[0]]).abs(),
            Trace::Round(center, _) => (norm(sub(p, center)) - norm(sub(corner, center))).abs(),
        }
    }

    fn foot(self, corner: P, p: P) -> P {
        match self {
            Trace::Line(d) => along(corner, unit(d), dot(sub(p, corner), unit(d))),
            Trace::Round(center, _) => {
                along(center, unit(sub(p, center)), norm(sub(corner, center)))
            }
        }
    }

    /// Arc length from the corner to `p` (less than half a turn).
    fn length_to(self, corner: P, p: P) -> f64 {
        match self {
            Trace::Line(_) => norm(sub(p, corner)),
            Trace::Round(center, _) => {
                let (a, b) = (sub(corner, center), sub(p, center));
                norm(a) * atan2((a[0] * b[1] - a[1] * b[0]).abs(), dot(a, b))
            }
        }
    }
}

/// First root of an increasing-through-zero function beyond `0`.
fn first_root(f: impl Fn(f64) -> f64) -> f64 {
    let step = 1.0e-3;
    let mut low = 0.0;
    while f(low + step) < 0.0 {
        low += step;
        assert!(low < 10.0, "no root");
    }
    let mut high = low + step;
    for _ in 0..80 {
        let mid = 0.5 * (low + high);
        if f(mid) < 0.0 { low = mid } else { high = mid }
    }
    0.5 * (low + high)
}

/// Area of the region, its moment `∫∫ x`, and per side (two strips, then
/// the blend) the length and `∫ x ds`.
struct Region {
    area: f64,
    moment: f64,
    sides: [[f64; 2]; 3],
}

/// `first` is the size on trace 0 for the unequal chamfers.
fn region(corner: P, traces: [Trace; 2], blend: EdgeBlend) -> Region {
    let chord = |trace: Trace, d: f64| {
        let t = first_root(|t| norm(sub(trace.at(corner, t).0, corner)) - d);
        trace.at(corner, t).0
    };
    let mut center = None;
    let ends = match blend {
        EdgeBlend::Chamfer { distance } => traces.map(|trace| chord(trace, distance)),
        EdgeBlend::ChamferDistances { distances, .. } => [
            chord(traces[0], distances[0]),
            chord(traces[1], distances[1]),
        ],
        EdgeBlend::ChamferAngle {
            distance, angle, ..
        } => {
            // From the first contact, toward the corner turned by the angle
            // to the second trace's side.
            let start = chord(traces[0], distance);
            let back = unit(sub(corner, start));
            let other = traces[1].at(corner, 1.0e-3).0;
            let side = if back[0] * (other[1] - start[1]) - back[1] * (other[0] - start[0]) > 0.0 {
                1.0
            } else {
                -1.0
            };
            let (s, c) = sincos(side * angle);
            let ray = [c * back[0] - s * back[1], s * back[0] + c * back[1]];
            let t = first_root(|t| {
                let p = sub(traces[1].at(corner, t).0, start);
                side * (ray[0] * p[1] - ray[1] * p[0])
            });
            [start, traces[1].at(corner, t).0]
        }
        EdgeBlend::Fillet { radius } => {
            let leave = traces[1].at(corner, 0.0).1;
            let (_, d) = traces[0].at(corner, 0.0);
            let left = if dot([-d[1], d[0]], leave) > 0.0 {
                1.0
            } else {
                -1.0
            };
            let ball = |t: f64| {
                let (p, d) = traces[0].at(corner, t);
                along(p, [-d[1], d[0]], left * radius)
            };
            let t = first_root(|t| traces[1].distance(corner, ball(t)) - radius);
            center = Some(ball(t));
            [traces[0].at(corner, t).0, traces[1].foot(corner, ball(t))]
        }
    };
    let strip = |side: usize| {
        let length = traces[side].length_to(corner, ends[side]);
        (length, move |t: f64| traces[side].at(corner, t * length).0)
    };
    let (first, second) = (strip(0), strip(1));
    let (blend_length, blend_trace) = match center {
        None => (norm(sub(ends[1], ends[0])), None),
        Some(center) => {
            let trace = Trace::Round(center, sub(ends[1], ends[0]));
            (trace.length_to(ends[0], ends[1]), Some(trace))
        }
    };
    let across = |t: f64| match blend_trace {
        None => along(ends[0], sub(ends[1], ends[0]), t),
        Some(trace) => trace.at(ends[0], t * blend_length).0,
    };
    // Piecewise parabolas for `∮ x dy`, `∮ x² dy / 2` and `∫ x ds`.
    let integrate = |curve: &dyn Fn(f64) -> P, length: f64| {
        let n = 400;
        let h = 1.0 / f64::from(n);
        let (mut dy, mut ds) = ([0.0; 2], 0.0);
        for k in 0..n {
            let (a, b) = (curve(f64::from(k) * h), curve(f64::from(k + 1) * h));
            let m = curve((f64::from(k) + 0.5) * h);
            // The parabola through three points.
            let q = |t: f64| {
                let [u, v, w] = [
                    (1.0 - t) * (1.0 - 2.0 * t),
                    4.0 * t * (1.0 - t),
                    t * (2.0 * t - 1.0),
                ];
                let [du, dv, dw] = [4.0 * t - 3.0, 4.0 - 8.0 * t, 4.0 * t - 1.0];
                (
                    u * a[0] + v * m[0] + w * b[0],
                    du * a[1] + dv * m[1] + dw * b[1],
                )
            };
            let g = 0.5 * (0.6_f64).sqrt();
            for (t, w) in [
                (0.5 - g, 5.0 / 18.0),
                (0.5, 8.0 / 18.0),
                (0.5 + g, 5.0 / 18.0),
            ] {
                let (x, d) = q(t);
                dy[0] += w * x * d;
                dy[1] += w * 0.5 * x * x * d;
            }
            ds += h * length * (a[0] + 4.0 * m[0] + b[0]) / 6.0;
        }
        (dy, ds)
    };
    let parts = [
        integrate(&first.1, first.0),
        integrate(&second.1, second.0),
        integrate(&across, blend_length),
    ];
    let total = |i: usize| (parts[0].0[i] + parts[2].0[i] - parts[1].0[i]).abs();
    Region {
        area: total(0),
        moment: total(1),
        sides: [
            [first.0, parts[0].1],
            [second.0, parts[1].1],
            [blend_length, parts[2].1],
        ],
    }
}

/// How the section runs along the edge.
#[derive(Clone, Copy)]
enum Run {
    /// Straight over this length, between flat ends across it.
    Along(f64),
    /// Once around the axis of the first coordinate.
    Around,
}

struct Case {
    name: &'static str,
    solid: Brep,
    /// A point of the edge (its middle) in the frame, or a ring's centre.
    at: [f64; 3],
    corner: P,
    traces: [Trace; 2],
    run: Run,
    /// `-1` when the blend removes material.
    sign: f64,
    size: f64,
}

fn unite(a: &Brep, b: &Brep) -> Brep {
    boolean(a, b, BoolOp::Unite).unwrap()
}
fn cut(a: &Brep, b: &Brep) -> Brep {
    boolean(a, b, BoolOp::Subtract).unwrap()
}

fn round_cases(frame: &Frame) -> Vec<Case> {
    use Trace::{Line, Round};
    let up = |z: f64| frame.with_origin(frame.point_at(0.0, 0.0, z));
    let ball = sphere(frame, 1.5).unwrap();
    let plate = block(frame, [5.0, 5.0, 2.0]).unwrap();
    let marble = sphere(&up(1.4), 1.2).unwrap();
    let ring = torus(frame, 2.0, 0.6).unwrap();
    let slab = |z: f64| block(&up(z), [8.0, 8.0, 2.0]).unwrap();
    let groove = torus(frame, 2.1, 0.4).unwrap();
    let case = |name, solid, corner: P, traces, sign, size| Case {
        name,
        solid,
        at: [0.0, 0.0, corner[1]],
        corner,
        traces,
        run: Run::Around,
        sign,
        size,
    };
    let (root, half) = (f64::sqrt, 0.7);
    let meet = (2.25 - 1.44 + 2.25) / 3.0;
    let (out, inward, rise, fall) = ([1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], [0.0, -1.0]);
    vec![
        case(
            "plane and sphere",
            cut(&ball, &slab(-1.5)),
            [root(2.0), -0.5],
            [Line(inward), Round([0.0; 2], rise)],
            -1.0,
            0.2,
        ),
        case(
            "plane and hollow sphere",
            cut(&plate, &marble),
            [root(1.28), 1.0],
            [Line(out), Round([0.0, 1.4], fall)],
            -1.0,
            0.2,
        ),
        case(
            "ball on a plate",
            unite(&plate, &marble),
            [root(1.28), 1.0],
            [Line(out), Round([0.0, 1.4], rise)],
            1.0,
            0.2,
        ),
        case(
            "cylinder on a sphere",
            unite(&ball, &cylinder(frame, half, 3.0).unwrap()),
            [half, root(2.25 - half * half)],
            [Line(rise), Round([0.0; 2], out)],
            1.0,
            0.2,
        ),
        case(
            "two spheres",
            unite(&ball, &sphere(&up(1.5), 1.2).unwrap()),
            [root(2.25 - meet * meet), meet],
            [Round([0.0; 2], fall), Round([0.0, 1.5], rise)],
            1.0,
            0.15,
        ),
        case(
            "cylinder and torus",
            cut(&cylinder(&up(-1.0), 2.0, 2.0).unwrap(), &groove),
            [2.0, root(0.15)],
            [Line(rise), Round([2.1, 0.0], inward)],
            -1.0,
            0.1,
        ),
        case(
            "plane and torus",
            cut(&ring, &slab(-1.0)),
            [2.6, 0.0],
            [Line(inward), Round([2.0, 0.0], rise)],
            -1.0,
            0.1,
        ),
        case(
            "cylinder and cone",
            unite(
                &cone(frame, 2.0, 1.0, 2.0).unwrap(),
                &cylinder(&up(-1.5), 2.0, 1.5).unwrap(),
            ),
            [2.0, 0.0],
            [Line(fall), Line([-1.0, 2.0])],
            -1.0,
            0.3,
        ),
    ]
}

fn straight_cases(frame: &Frame) -> Vec<Case> {
    use Trace::{Line, Round};
    let at = |x: f64, y: f64, z: f64| frame.with_origin(frame.point_at(x, y, z));
    let height = 3.0;
    let shaft = cylinder(frame, 2.0, height).unwrap();
    let twins = [-1.0, 1.0].map(|x| cylinder(&at(x, 0.0, 0.0), 1.5, height).unwrap());
    let case = |name, solid, corner: P, traces, sign| Case {
        name,
        solid,
        at: [corner[0], corner[1], 0.5 * height],
        corner,
        traces,
        run: Run::Along(height),
        sign,
        size: 0.2,
    };
    let root = f64::sqrt;
    let (out, inward) = ([1.0, 0.0], [-1.0, 0.0]);
    vec![
        case(
            "flat on a shaft",
            cut(&shaft, &block(&at(2.5, 0.0, 1.5), [2.0, 6.0, 6.0]).unwrap()),
            [1.5, root(1.75)],
            [Line([0.0, -1.0]), Round([0.0; 2], inward)],
            -1.0,
        ),
        case(
            "root of a rib",
            unite(
                &shaft,
                &block(&at(2.0, 0.0, 1.5), [1.6, 1.0, height]).unwrap(),
            ),
            [root(3.75), 0.5],
            [Line(out), Round([0.0; 2], [0.0, 1.0])],
            1.0,
        ),
        case(
            "waist of two shafts",
            unite(&twins[0], &twins[1]),
            [0.0, root(1.25)],
            [Round([-1.0, 0.0], inward), Round([1.0, 0.0], out)],
            1.0,
        ),
        case(
            "edge of a lens",
            boolean(&twins[0], &twins[1], BoolOp::Intersect).unwrap(),
            [0.0, root(1.25)],
            [Round([-1.0, 0.0], out), Round([1.0, 0.0], inward)],
            -1.0,
        ),
    ]
}

/// The face beside `edge` that holds the first trace.
fn first_face(case: &Case, frame: &Frame, edge: EdgeIx) -> FaceIx {
    let p = case.traces[0].at(case.corner, 0.05).0;
    let p: Point3 = match case.run {
        Run::Along(length) => frame.point_at(p[0], p[1], 0.5 * length),
        Run::Around => frame.point_at(p[0], 0.0, p[1]),
    };
    let found: Vec<usize> = (0..case.solid.faces.len())
        .filter(|&face| {
            let data = &case.solid.faces[face];
            let surface = Surface::of(&case.solid.surfaces[data.surface.0]).unwrap();
            let d = surface.signed_dist(p);
            d.lo().abs().max(d.hi().abs()) < 1.0e-9
                && data
                    .loops
                    .iter()
                    .any(|lp| lp.uses.iter().any(|use_| use_.edge == edge))
        })
        .collect();
    assert_eq!(found.len(), 1, "{}", case.name);
    FaceIx(found[0])
}

fn verify(case: &Case, frame: &Frame) {
    let name = case.name;
    let edges = pick(&case.solid, frame, |p, curve| {
        (0..3).all(|i| near(p[i], case.at[i]))
            && match (case.run, curve) {
                (Run::Around, BrepCurve::Circle(circle)) => near(circle.radius(), case.corner[0]),
                (Run::Along(_), BrepCurve::Line(_)) => true,
                _ => false,
            }
    });
    assert_eq!(edges.len(), 1, "{name}");
    let on = first_face(case, frame, edges[0]);
    let mut all = blends(case.size).to_vec();
    for distances in [[1.0, 1.6], [1.5, 0.8]] {
        all.push(EdgeBlend::ChamferDistances {
            on,
            distances: distances.map(|k| k * case.size),
        });
    }
    if matches!(case.traces[0], Trace::Line(_)) {
        all.push(EdgeBlend::ChamferAngle {
            on,
            distance: case.size,
            angle: 0.3,
        });
    }
    let before = (volume(&case.solid).unwrap(), area(&case.solid).unwrap());
    for blend in all {
        let r = region(case.corner, case.traces, blend);
        let [a, b, c] = r.sides;
        let (moved, traded) = match case.run {
            Run::Along(length) => (
                r.area * length,
                (c[0] - a[0] - b[0]) * length + 2.0 * case.sign * r.area,
            ),
            Run::Around => (2.0 * PI * r.moment, 2.0 * PI * (c[1] - a[1] - b[1])),
        };
        let made = blend_edges_traced(&case.solid, &edges, blend)
            .unwrap_or_else(|e| panic!("{name} {blend:?}: {e:?}"));
        let result = &made.brep;
        check_brep(result, Default::default()).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(result.faces.len(), case.solid.faces.len() + 1, "{name}");
        let after = (volume(result).unwrap(), area(result).unwrap());
        let expected = (before.0 + case.sign * moved, before.1 + traded);
        assert!(
            (after.0 - expected.0).abs() <= TOLERANCE * before.0
                && (after.1 - expected.1).abs() <= TOLERANCE * before.1,
            "{name} {blend:?}: {after:?} vs {expected:?}"
        );
        // One face for the edge, every other from one face of the input.
        assert_eq!(made.origins.len(), result.faces.len());
        let blended = made
            .origins
            .iter()
            .filter(|origins| origins[..] == [FaceOrigin::Edge(edges[0])])
            .count();
        assert_eq!(blended, 1, "{name}");
        for face in 0..case.solid.faces.len() {
            let kept = [FaceOrigin::Face(FaceIx(face))];
            let count = made.origins.iter().filter(|o| o[..] == kept).count();
            assert_eq!(count, 1, "{name}: face {face}");
        }
        let mesh =
            Mesh::of(result, &TessOptions::new(2.0e-3)).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert!(
            (mesh.volume() - after.0).abs() <= 5.0e-3 * after.1,
            "{name}: mesh {} vs {}",
            mesh.volume(),
            after.0
        );
    }
}

#[test]
fn circular_edges_beside_every_carrier() {
    for frame in frames() {
        for case in round_cases(&frame) {
            verify(&case, &frame);
        }
    }
}

#[test]
fn straight_edges_beside_cylinders() {
    for frame in frames() {
        for case in straight_cases(&frame) {
            verify(&case, &frame);
        }
    }
}

/// A fillet as large as the rim it rounds: the end becomes half a ball that
/// touches the old end plane at its pole.
#[test]
fn a_shaft_end_becomes_a_hemisphere() {
    let (r, height) = (1.5, 2.0);
    for frame in frames() {
        let shaft = cylinder(&frame, r, height).unwrap();
        let rim = pick(&shaft, &frame, |p, _| near(p[2], height));
        let made = blend_edges_traced(&shaft, &rim, EdgeBlend::Fillet { radius: r }).unwrap();
        super::tests::expect(
            "hemisphere",
            &made.brep,
            2.0 / 3.0 * PI * r.powi(3) + PI * r * r * (height - r),
            2.0 * PI * r * r + 2.0 * PI * r * (height - r) + PI * r * r,
            3,
        );
        assert!(made.origins.contains(&vec![FaceOrigin::Edge(rim[0])]));
    }
}
