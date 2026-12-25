//! Solids with spline and ellipse profiles and independent measures: test
//! fixtures.
//!
//! Volume, area and centroid come from Gauss quadrature of the profile's
//! defining curves (Green's theorem and the Pappus–Guldin theorems) with an
//! evaluator written here, de Boor's recurrence on control points carrying a
//! derivative; neither the generator nor the kernel's integrator or
//! evaluators take part.

use core::f64::consts::{PI, TAU};

use kcore::math::sincos;
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Point3, Vec2, Vec3};

use super::{
    CurveProfile, CurveSegment, RevolveAxis, RevolveSweep, extrude_curves, revolve_curves,
};
use crate::brep::Brep;

/// A defining curve on `[lo, hi]`, analytic between its breaks.
pub(crate) struct Path {
    pub breaks: Vec<f64>,
    pub at: Box<dyn Fn(f64) -> (Vec2, Vec2)>,
}

/// Measures of a solid.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Mass {
    pub volume: f64,
    pub area: f64,
    pub centroid: Vec3,
}

/// A fixture.
pub(crate) struct Solid {
    pub name: &'static str,
    pub brep: Brep,
    pub mass: Mass,
}

pub(crate) fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// De Boor's recurrence with derivatives on homogeneous rows.
pub(crate) fn de_boor(
    degree: usize,
    knots: Vec<f64>,
    points: Vec<Point2>,
    weights: Option<Vec<f64>>,
) -> Path {
    let mut breaks = knots.clone();
    breaks.dedup();
    let at = move |t: f64| {
        let last = points.len() - 1;
        let k = (degree..=last)
            .rev()
            .find(|&k| knots[k] <= t && knots[k] < knots[k + 1])
            .unwrap_or(degree);
        let mut d: Vec<[[f64; 2]; 3]> = (0..=degree)
            .map(|j| {
                let i = j + k - degree;
                let w = weights.as_ref().map_or(1.0, |w| w[i]);
                [[points[i].x * w, 0.0], [points[i].y * w, 0.0], [w, 0.0]]
            })
            .collect();
        for r in 1..=degree {
            for j in (r..=degree).rev() {
                let i = j + k - degree;
                let width = knots[i + degree + 1 - r] - knots[i];
                let a = (t - knots[i]) / width;
                let lower = d[j - 1];
                for (row, low) in d[j].iter_mut().zip(lower) {
                    *row = [
                        (1.0 - a) * low[0] + a * row[0],
                        (1.0 - a) * low[1] + a * row[1] + (row[0] - low[0]) / width,
                    ];
                }
            }
        }
        let [x, y, w] = d[degree];
        let q = Vec2::new(x[0] / w[0], y[0] / w[0]);
        let dq = Vec2::new((x[1] - q.x * w[1]) / w[0], (y[1] - q.y * w[1]) / w[0]);
        (q, dq)
    };
    Path {
        breaks,
        at: Box::new(at),
    }
}

pub(crate) fn line(a: Point2, b: Point2) -> Path {
    Path {
        breaks: vec![0.0, 1.0],
        at: Box::new(move |t| (a + (b - a) * t, b - a)),
    }
}

/// `c + x cos t + y sin t`.
pub(crate) fn conic(c: Point2, x: Vec2, y: Vec2, lo: f64, hi: f64) -> Path {
    Path {
        breaks: (0..=8)
            .map(|k| lo + (hi - lo) * f64::from(k) / 8.0)
            .collect(),
        at: Box::new(move |t| {
            let (s, k) = sincos(t);
            (c + x * k + y * s, y * k - x * s)
        }),
    }
}

/// Integrals of a region over `(x, y)`: area, `x`, `y`, `x²`, `xy`; and of
/// its boundary: length and `x`.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct Region {
    pub area: f64,
    pub x: f64,
    pub y: f64,
    pub xx: f64,
    pub xy: f64,
    pub length: f64,
    pub length_x: f64,
}

/// Five-point Gauss on 48 cells between breaks. The orientation of each loop
/// is taken from its own area: the first is the outside, the others holes.
pub(crate) fn region(loops: &[Vec<Path>]) -> Region {
    let root = |x: f64| x.sqrt();
    let (a, b) = (
        root(5.0 - 2.0 * root(10.0 / 7.0)) / 3.0,
        root(5.0 + 2.0 * root(10.0 / 7.0)) / 3.0,
    );
    let (u, v) = (
        (322.0 + 13.0 * root(70.0)) / 900.0,
        (322.0 - 13.0 * root(70.0)) / 900.0,
    );
    let rule = [(0.0, 128.0 / 225.0), (a, u), (-a, u), (b, v), (-b, v)];
    let mut total = Region::default();
    for (index, paths) in loops.iter().enumerate() {
        let mut r = Region::default();
        for path in paths {
            for w in path.breaks.windows(2) {
                let h = (w[1] - w[0]) / 48.0;
                for cell in 0..48 {
                    let m = w[0] + h * (f64::from(cell) + 0.5);
                    for (x, weight) in rule {
                        let (q, d) = (path.at)(m + 0.5 * h * x);
                        let weight = 0.5 * h * weight;
                        r.area += weight * q.x * d.y;
                        r.x += weight * q.x * q.x * d.y / 2.0;
                        r.y -= weight * q.y * q.y * d.x / 2.0;
                        r.xx += weight * q.x * q.x * q.x * d.y / 3.0;
                        r.xy += weight * q.x * q.x * q.y * d.y / 2.0;
                        // The axis itself sweeps nothing (its x is zero).
                        let ds = weight * d.norm();
                        r.length += ds;
                        r.length_x += ds * q.x;
                    }
                }
            }
        }
        let sign = r.area.signum() * if index == 0 { 1.0 } else { -1.0 };
        total.area += sign * r.area;
        total.x += sign * r.x;
        total.y += sign * r.y;
        total.xx += sign * r.xx;
        total.xy += sign * r.xy;
        total.length += r.length;
        total.length_x += r.length_x;
    }
    total
}

/// World frame and a tilted one away from the origin.
pub(crate) fn frames() -> [Frame; 2] {
    let tilted = Frame::new(
        Point3::new(1.5, -2.0, 0.75),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(1.0, 0.4, 0.2),
    )
    .unwrap();
    [Frame::world(), tilted]
}

pub(crate) fn extruded(
    name: &'static str,
    frame: &Frame,
    profile: &CurveProfile,
    loops: &[Vec<Path>],
    h: f64,
) -> Solid {
    let r = region(loops);
    Solid {
        name,
        brep: extrude_curves(frame, profile, h).unwrap().brep,
        mass: Mass {
            volume: r.area * h,
            area: 2.0 * r.area + r.length * h,
            centroid: frame.point_at(r.x / r.area, r.y / r.area, 0.5 * h),
        },
    }
}

/// Revolved about the frame's `y` axis, the profile on `x ≥ 0`.
pub(crate) fn revolved(
    name: &'static str,
    frame: &Frame,
    profile: &CurveProfile,
    loops: &[Vec<Path>],
    sweep: RevolveSweep,
) -> Solid {
    let r = region(loops);
    let axis = RevolveAxis {
        origin: p(0.0, 0.0),
        direction: p(0.0, 1.0),
    };
    let (angle, caps) = match sweep {
        RevolveSweep::Full => (TAU, 0.0),
        RevolveSweep::Angle(a) => (a, 2.0 * r.area),
    };
    let size = angle.abs();
    // Turning about y takes x to −z.
    let (sin, cos) = match sweep {
        RevolveSweep::Full => (0.0, 1.0),
        RevolveSweep::Angle(a) => sincos(a),
    };
    let (out, side) = (sin / angle, (1.0 - cos) / angle);
    Solid {
        name,
        brep: revolve_curves(frame, profile, axis, sweep).unwrap().brep,
        mass: Mass {
            volume: size * r.x,
            area: size * r.length_x + caps,
            centroid: frame.point_at(r.xx / r.x * out, r.xy / r.x, -r.xx / r.x * side),
        },
    }
}

fn hole_free(outer: Vec<CurveSegment>) -> CurveProfile {
    CurveProfile {
        outer,
        holes: Vec::new(),
    }
}

/// A closed cubic of eight pieces whose ends join with one tangent.
pub(crate) fn blob() -> (CurveSegment, Path) {
    let points = vec![
        p(3.0, 0.0),
        p(3.0, 1.0),
        p(1.5, 2.6),
        p(-0.5, 1.6),
        p(-2.8, 2.0),
        p(-3.0, -0.5),
        p(-1.2, -2.2),
        p(0.8, -1.7),
        p(3.0, -1.25),
        p(3.0, 0.0),
    ];
    let mut knots = vec![0.0; 3];
    knots.extend([0.0, 1.0, 2.0, 3.0, 4.5, 5.0, 6.0].map(|k| k / 7.0));
    knots.extend([1.0; 4]);
    let weights = vec![1.0, 1.2, 0.8, 1.0, 1.1, 0.7, 1.0, 1.3, 0.96, 1.0];
    let path = de_boor(3, knots.clone(), points.clone(), Some(weights.clone()));
    let segment = CurveSegment::ClosedControl {
        degree: 3,
        knots,
        points,
        weights: Some(weights),
    };
    (segment, path)
}

/// The outside of a vase, from the foot up.
pub(crate) fn vase() -> (CurveProfile, Vec<Path>) {
    let wall = vec![
        p(1.5, 0.0),
        p(3.2, 1.0),
        p(2.8, 3.5),
        p(0.6, 4.0),
        p(1.4, 6.0),
    ];
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.45, 1.0, 1.0, 1.0, 1.0];
    let profile = hole_free(vec![
        CurveSegment::Line { to: p(1.5, 0.0) },
        CurveSegment::Control {
            degree: 3,
            knots: knots.clone(),
            points: wall[1..].to_vec(),
            weights: None,
        },
        CurveSegment::Line { to: p(0.0, 6.0) },
        CurveSegment::Line { to: p(0.0, 0.0) },
    ]);
    let paths = vec![
        line(p(0.0, 0.0), p(1.5, 0.0)),
        de_boor(3, knots, wall, None),
        line(p(1.4, 6.0), p(0.0, 6.0)),
        line(p(0.0, 6.0), p(0.0, 0.0)),
    ];
    (profile, paths)
}

/// A dome whose spline meets the axis at a right angle.
pub(crate) fn dome() -> (CurveProfile, Vec<Path>) {
    let wall = vec![p(2.0, 0.0), p(2.6, 1.2), p(1.1, 2.5), p(0.0, 2.5)];
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let profile = hole_free(vec![
        CurveSegment::Line { to: p(2.0, 0.0) },
        CurveSegment::Control {
            degree: 3,
            knots: knots.clone(),
            points: wall[1..].to_vec(),
            weights: None,
        },
        CurveSegment::Line { to: p(0.0, 0.0) },
    ]);
    let paths = vec![
        line(p(0.0, 0.0), p(2.0, 0.0)),
        de_boor(3, knots, wall, None),
        line(p(0.0, 2.5), p(0.0, 0.0)),
    ];
    (profile, paths)
}

/// Number of fixtures.
pub(crate) const COUNT: usize = 8;

/// One fixture in a placement.
pub(crate) fn fixture(index: usize, frame: &Frame) -> Solid {
    let whole = RevolveSweep::Full;
    match index {
        0 => drilled_blob(frame),
        1 => {
            let disc = hole_free(vec![CurveSegment::Ellipse {
                center: p(1.0, 2.0),
                major: p(3.0, 0.0),
                ratio: 0.4,
            }]);
            let rim = conic(p(1.0, 2.0), p(3.0, 0.0), p(0.0, 1.2), 0.0, TAU);
            extruded("elliptic cylinder", frame, &disc, &[vec![rim]], 2.0)
        }
        2 => {
            // Half an ellipse closed by its major axis.
            let half = hole_free(vec![
                CurveSegment::EllipticArc {
                    to: p(-2.0, 0.0),
                    center: p(0.0, 0.0),
                    major: p(2.0, 0.0),
                    ratio: 0.5,
                    ccw: true,
                },
                CurveSegment::Line { to: p(2.0, 0.0) },
            ]);
            let paths = vec![
                conic(p(0.0, 0.0), p(2.0, 0.0), p(0.0, 1.0), 0.0, PI),
                line(p(-2.0, 0.0), p(2.0, 0.0)),
            ];
            extruded("half elliptic cylinder", frame, &half, &[paths], 0.7)
        }
        3 => {
            let (profile, paths) = vase();
            revolved("vase", frame, &profile, &[paths], whole)
        }
        4 => {
            let (profile, paths) = vase();
            let turn = RevolveSweep::Angle(-2.0);
            revolved("vase slice", frame, &profile, &[paths], turn)
        }
        5 => {
            let (profile, paths) = dome();
            revolved("dome", frame, &profile, &[paths], whole)
        }
        6 => {
            let (profile, paths) = dome();
            let turn = RevolveSweep::Angle(1.2);
            revolved("dome slice", frame, &profile, &[paths], turn)
        }
        _ => hollow_ring(frame),
    }
}

fn drilled_blob(frame: &Frame) -> Solid {
    let (segment, path) = blob();
    let drilled = CurveProfile {
        outer: vec![segment.clone()],
        holes: vec![
            vec![CurveSegment::Circle {
                center: p(1.2, 0.3),
                radius: 0.6,
            }],
            vec![CurveSegment::Ellipse {
                center: p(-1.4, 0.2),
                major: p(0.6, 0.45),
                ratio: 0.5,
            }],
        ],
    };
    let loops = [
        vec![path],
        vec![conic(p(1.2, 0.3), p(0.6, 0.0), p(0.0, 0.6), 0.0, TAU)],
        vec![conic(p(-1.4, 0.2), p(0.6, 0.45), p(-0.225, 0.3), 0.0, TAU)],
    ];
    extruded("drilled blob", frame, &drilled, &loops, 1.5)
}

/// A closed spline off the axis with an elliptic hollow.
fn hollow_ring(frame: &Frame) -> Solid {
    let (segment, moved) = blob();
    let CurveSegment::ClosedControl {
        degree,
        knots,
        points,
        weights,
    } = segment
    else {
        unreachable!()
    };
    let ring = CurveProfile {
        outer: vec![CurveSegment::ClosedControl {
            degree,
            knots,
            points: points.into_iter().map(|q| q + p(5.0, 0.0)).collect(),
            weights,
        }],
        holes: vec![vec![CurveSegment::Ellipse {
            center: p(5.6, 0.2),
            major: p(0.0, 0.7),
            ratio: 0.6,
        }]],
    };
    let moved = Path {
        breaks: moved.breaks.clone(),
        at: Box::new(move |t| {
            let (q, d) = (moved.at)(t);
            (q + p(5.0, 0.0), d)
        }),
    };
    let hollow = conic(p(5.6, 0.2), p(0.0, 0.7), p(-0.42, 0.0), 0.0, TAU);
    let loops = [vec![moved], vec![hollow]];
    revolved("hollow ring", frame, &ring, &loops, RevolveSweep::Full)
}
