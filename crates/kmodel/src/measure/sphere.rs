//! Charts of spherical faces, and which side of a spherical loop a point is
//! on.
//!
//! A sphere is the same surface about any axis through its centre; its
//! stored frame carries no topology. A chart needs an axis whose poles stay
//! clear of the boundary, and one always exists: a boundary of length `ℓ`
//! brings only a band of area about `2δℓ` within `δ` of itself.

use super::quad::adaptive;
use super::revolved::{Boundary, Meridian, boundary, panels_of};
use super::{Path, Use};
use crate::check::bounds::{Carrier, least_distance};
use crate::geom::Fr;
use crate::ssi::metric;
use kcore::math::{atan2, sincos};
use kgeom::vec::Vec3;

const PI: f64 = core::f64::consts::PI;
const TAU: f64 = core::f64::consts::TAU;

/// Samples per edge for ranking the axes.
const SAMPLES: usize = 64;
/// Distance a chart's poles keep from the boundary, over the radius.
const CLEARANCE: f64 = 1e-3;
/// Axes tried after the frame's own, in rounds of increasing size.
const ROUNDS: [usize; 2] = [64, 4096];
/// Best-ranked axes of a round that are examined closely.
const EXAMINED: usize = 16;

/// A chart frame for a sphere of radius `radius` whose poles stay clear of
/// the face boundary: along the stored axes and their diagonals if one of
/// those serves, else along the best of a spiral of directions.
pub(super) fn sphere_chart(fr: &Fr, radius: f64, loops: &[Vec<Use>]) -> Option<Fr> {
    let mut directions = Vec::new();
    for (path, ts, te) in loops.iter().flatten() {
        for index in 0..=SAMPLES {
            let t = ts + (te - ts) * (index as f64 / SAMPLES as f64);
            let radial = path.eval(t) - fr.o;
            let length = radial.norm();
            if !(length > 0.0 && length.is_finite()) {
                return None;
            }
            directions.push(radial / length);
        }
    }
    let s = 1.0 / 3.0_f64.sqrt();
    let own = vec![
        fr.z,
        fr.x,
        fr.y,
        (fr.x + fr.y + fr.z) * s,
        (fr.x + fr.y - fr.z) * s,
        (fr.x - fr.y + fr.z) * s,
        (fr.y + fr.z - fr.x) * s,
    ];
    let axis = core::iter::once(own)
        .chain(ROUNDS.iter().map(|&count| spiral(fr, count)))
        .find_map(|candidates| clear_axis(fr, radius, loops, &directions, candidates))?;
    // Complete the axis with the stored axis least aligned with it.
    let hint = if axis.dot(fr.x).abs() < 0.6 {
        fr.x
    } else {
        fr.y
    };
    let x = (hint - axis * hint.dot(axis)).normalized()?;
    Some(Fr {
        o: fr.o,
        x,
        y: axis.cross(x),
        z: axis,
    })
}

/// `count` directions spread evenly over the upper half of the sphere.
fn spiral(fr: &Fr, count: usize) -> Vec<Vec3> {
    // The golden angle.
    let step = PI * (3.0 - 5.0_f64.sqrt());
    (0..count)
        .map(|k| {
            let z = (k as f64 + 0.5) / count as f64;
            let (s, c) = sincos(step * k as f64);
            let r = (1.0 - z * z).sqrt();
            fr.x * (r * c) + fr.y * (r * s) + fr.z * z
        })
        .collect()
}

/// The candidate farthest from the sampled boundary whose poles certifiably
/// keep [`CLEARANCE`] from the edges themselves.
fn clear_axis(
    fr: &Fr,
    radius: f64,
    loops: &[Vec<Use>],
    directions: &[Vec3],
    candidates: Vec<Vec3>,
) -> Option<Vec3> {
    let mut ranked: Vec<(f64, Vec3)> = candidates
        .into_iter()
        .map(|axis| {
            // Smallest sine of the polar angle to either pole.
            let clearance = directions
                .iter()
                .map(|d| axis.cross(*d).norm())
                .fold(f64::INFINITY, f64::min);
            (clearance, axis)
        })
        .filter(|&(clearance, _)| clearance >= CLEARANCE)
        .collect();
    ranked.sort_by(|a, b| b.0.total_cmp(&a.0));
    ranked.into_iter().take(EXAMINED).find_map(|(_, axis)| {
        let clear = [axis, -axis].into_iter().all(|pole| {
            let pole = fr.o + pole * radius;
            loops
                .iter()
                .flatten()
                .all(|(path, ts, te)| distance(path, *ts, *te, pole) >= CLEARANCE * radius)
        });
        clear.then_some(axis)
    })
}

/// Certified lower bound of the distance from `point` to an edge.
fn distance(path: &Path, ts: f64, te: f64, point: Vec3) -> f64 {
    let range = (ts.min(te), ts.max(te));
    let carrier = match *path {
        Path::Line { o, d } => Carrier::Line {
            origin: o,
            dir: d,
            range,
        },
        Path::Circle { fr, r } => Carrier::Conic {
            center: fr.o,
            p: fr.x * r,
            q: fr.y * r,
            range: Some(range),
        },
        Path::Ellipse { fr, a, b } => Carrier::Conic {
            center: fr.o,
            p: fr.x * a,
            q: fr.y * b,
            range: Some(range),
        },
        Path::Section { ref curve, about } => {
            return metric::least_distance(curve, range, point + about).unwrap_or(0.0);
        }
        Path::Spline { ref curve, about } => {
            return super::freeform::clearance(curve, range, point + about);
        }
    };
    least_distance(&carrier, point).unwrap_or(0.0)
}

/// The first loop of a spherical face that has another loop on its right,
/// seen against the face's outward normal. A face is one connected region
/// left of all its loops, so on a valid face there is none: `Some(None)`.
/// `None` when a side could not be decided.
///
/// With `S` the chart's south pole, a loop's area integral taken from the
/// north pole tells whether `S` is on its left: it then lacks the whole
/// sphere and is negative. Any other point is on the same side of the loop
/// as `S` unless the loop runs around it in the stereographic projection
/// from `S`.
pub(super) fn misplaced_loop(
    fr: &Fr,
    radius: f64,
    sign: f64,
    loops: &[Vec<Use>],
) -> Option<Option<usize>> {
    let chart = sphere_chart(fr, radius, loops)?;
    let south = chart.o - chart.z * radius;
    let m = Meridian::Sphere { radius };
    let middles: Vec<Vec3> = loops
        .iter()
        .map(|uses| {
            let (path, ts, te) = uses.first()?;
            Some(path.eval(0.5 * (ts + te)))
        })
        .collect::<Option<_>>()?;
    for (index, uses) in loops.iter().enumerate() {
        let edge = boundary(&m, &chart, core::slice::from_ref(uses))?;
        let south_inside = sign * area(&m, &chart, radius, &edge)? < 0.0;
        for (other, &point) in middles.iter().enumerate() {
            if other == index {
                continue;
            }
            let turns = turns_about(uses, &chart, radius, point, south)?;
            if south_inside != (turns == 0) {
                return Some(Some(index));
            }
        }
    }
    Some(None)
}

/// `∮ (1 − sin v) du`: the chart region's area over `radius²`, less the
/// whole sphere's when it holds the south pole.
fn area(m: &Meridian, chart: &Fr, radius: f64, edge: &Boundary) -> Option<f64> {
    let mut total = 0.0;
    for lifted in &edge.uses {
        let [part] = adaptive(
            &mut |t| {
                let point = super::revolved::chart_point(m, chart, &lifted.path, t)?;
                let sin = sincos(point.v).0;
                Some([(1.0 - sin) * point.du])
            },
            lifted.ts,
            lifted.te,
            panels_of(&lifted.path, lifted.ts, lifted.te),
            [1e-11],
        )?;
        total += part;
    }
    (total.is_finite() && radius > 0.0 && total != 0.0).then_some(total)
}

/// Halvings of an edge's parameter interval allowed when following it.
const MAX_DEPTH: u32 = 48;

/// Turns of a loop around `point` in the stereographic projection from
/// `pole`.
///
/// On a step that strays from its middle `P` by at most a quarter of the
/// distance to either point, the projected step stays within two thirds of
/// the projected distance from `P` to `point`, so the angle seen from
/// `point` turns by less than a quarter turn and none can be missed.
fn turns_about(uses: &[Use], chart: &Fr, radius: f64, point: Vec3, pole: Vec3) -> Option<i64> {
    let project = |p: Vec3| {
        let w = chart.local(p) / radius;
        [w.x / (1.0 + w.z), w.y / (1.0 + w.z)]
    };
    let centre = project(point);
    let angle = |p: Vec3| {
        let w = project(p);
        atan2(w[1] - centre[1], w[0] - centre[0])
    };
    let mut total = 0.0;
    for (path, ts, te) in uses {
        let speed = match path {
            Path::Line { d, .. } => d.norm(),
            Path::Circle { r, .. } => *r,
            Path::Ellipse { a, .. } => *a,
            Path::Section { curve, .. } => metric::speed(curve, (ts.min(*te), ts.max(*te)))?,
            Path::Spline { curve, .. } => {
                crate::freeform::arc::Arc::Spline(curve.clone()).speed((ts.min(*te), ts.max(*te)))
            }
        };
        let mut stack = vec![(*ts, *te, 0)];
        while let Some((a, b, depth)) = stack.pop() {
            let m = 0.5 * (a + b);
            let p = path.eval(m);
            let clear = (p - point).norm().min((p - pole).norm());
            if 0.5 * speed * (b - a).abs() <= 0.25 * clear {
                let step = angle(path.eval(b)) - angle(path.eval(a));
                total += step - TAU * (step / TAU).round();
            } else if depth == MAX_DEPTH {
                return None;
            } else {
                stack.push((m, b, depth + 1));
                stack.push((a, m, depth + 1));
            }
        }
    }
    Some((total / TAU).round() as i64)
}
