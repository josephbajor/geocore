//! Per-face pole choice for spherical faces.
//!
//! The neutral sphere's frame carries no topology, so each spherical face
//! is charted on a store sphere whose frame is chosen for that face. The
//! store's chart is singular at its poles: no edge may pass near one, and
//! the store tessellates a face containing at most one pole (a cap) and
//! none on its boundary. A direction `d` is admissible when, with `±d` as
//! poles, every loop stays clear of both poles and not both poles lie in
//! the face; among admissible candidates the one with the largest pole
//! clearance wins (ties go to the earlier candidate).
//!
//! Pole membership follows from each loop's winding about `d` and, for a
//! loop that does not wind, the sign of its chart area: with the face on
//! the left of every loop, a pole is inside the face exactly when it is on
//! the left of every loop. A loop winding `+1` has the north pole on its
//! left and the south pole on its right (`-1`: the reverse); a non-winding
//! loop has both poles on its left when it runs clockwise in the chart and
//! both on its right otherwise.
//!
//! Candidates, in order: the authored frame axis, every circle's axis, the
//! mean direction of every loop with an intersection curve, the
//! face's mean direction, cross products of those axes, and the world axes.

use kgeom::frame::Frame;
use kgeom::surface::Sphere;
use kgeom::vec::{Point2, Vec3};
use ktopo::entity::Sense;

use super::pcurves::sphere_samples;
use crate::brep::{Brep, BrepCurve, BrepFace, EdgeSpan};
use crate::check::FULL_TURN;

/// Smallest admissible pole clearance, as the sine of the angular distance
/// from the pole axis to the nearest boundary sample.
const MIN_CLEARANCE: f64 = 0.02;

/// Most candidate directions tried.
const MAX_CANDIDATES: usize = 96;

/// One directed use of a loop, on a circle or an intersection curve.
struct Arc {
    curve: BrepCurve,
    range: (f64, f64),
    sense: Sense,
}

/// Chart statistics of one candidate pole direction.
struct Layout {
    clearance: f64,
    north_in: bool,
    south_in: bool,
}

fn loops_of(brep: &Brep, face: &BrepFace) -> Option<Vec<Vec<Arc>>> {
    let mut loops = Vec::with_capacity(face.loops.len());
    for loop_ in &face.loops {
        let mut arcs = Vec::with_capacity(loop_.uses.len());
        for use_ in &loop_.uses {
            let edge = brep.edges.get(use_.edge.0)?;
            let curve = *brep.curves.get(edge.curve.0)?;
            if !matches!(curve, BrepCurve::Circle(_) | BrepCurve::Intersection(_)) {
                return None;
            }
            let range = match edge.span {
                EdgeSpan::Bounded { range, .. } => range,
                EdgeSpan::Ring => (0.0, curve.period()?),
            };
            arcs.push(Arc {
                curve,
                range,
                sense: use_.sense,
            });
        }
        loops.push(arcs);
    }
    Some(loops)
}

/// A frame about `axis` at the sphere center with a deterministic `x`.
pub(super) fn frame_about(center: kgeom::vec::Point3, axis: Vec3) -> Option<Frame> {
    let axis = axis.normalized()?;
    let reference = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ]
    .into_iter()
    .min_by(|a, b| a.dot(axis).abs().total_cmp(&b.dot(axis).abs()))?;
    let x = (reference - axis * reference.dot(axis)).normalized()?;
    Frame::new(center, axis, x).ok()
}

fn evaluate(sphere: &Sphere, loops: &[Vec<Arc>], sense: Sense) -> Option<Layout> {
    let orientation = match sense {
        Sense::Forward => 1.0,
        Sense::Reversed => -1.0,
    };
    let mut clearance = f64::INFINITY;
    let (mut north_in, mut south_in) = (true, true);
    for arcs in loops {
        let mut chain: Vec<Point2> = Vec::new();
        for arc in arcs {
            let span = arc.range.1 - arc.range.0;
            let count = ((64.0 * span / FULL_TURN).ceil() as usize).max(16);
            let mut samples = match &arc.curve {
                BrepCurve::Intersection(curve) => {
                    let curve = curve.prepare();
                    sphere_samples(sphere, |t| curve.eval(t), arc.range, count)
                }
                curve => sphere_samples(sphere, |t| curve.eval(t), arc.range, count),
            };
            if arc.sense == Sense::Reversed {
                samples.reverse();
            }
            if let Some(last) = chain.last() {
                let first = samples.first()?;
                let shift = FULL_TURN * ((last.x - first.x) / FULL_TURN).round();
                for sample in &mut samples {
                    sample.x += shift;
                }
                chain.pop();
            }
            chain.extend(samples);
        }
        let (first, last) = (chain.first()?, chain.last()?);
        for pair in chain.windows(2) {
            if (pair[1].x - pair[0].x).abs() > core::f64::consts::FRAC_PI_3 {
                return None;
            }
        }
        for sample in &chain {
            clearance = clearance.min(kcore::math::cos(sample.y));
        }
        let advance = last.x - first.x;
        let winding = (advance / FULL_TURN).round();
        if (advance - winding * FULL_TURN).abs() > 0.25 * core::f64::consts::PI {
            return None;
        }
        let winding = (orientation * winding) as i32;
        let area: f64 = orientation
            * chain
                .windows(2)
                .map(|pair| pair[0].x * pair[1].y - pair[1].x * pair[0].y)
                .sum::<f64>();
        let (north_left, south_left) = match winding {
            1 => (true, false),
            -1 => (false, true),
            0 => (area < 0.0, area < 0.0),
            _ => return None,
        };
        north_in &= north_left;
        south_in &= south_left;
    }
    Some(Layout {
        clearance,
        north_in,
        south_in,
    })
}

fn push_unique(candidates: &mut Vec<Vec3>, direction: Vec3) {
    let Some(unit) = direction.normalized() else {
        return;
    };
    if direction.norm() < 1.0e-9 || candidates.len() >= MAX_CANDIDATES {
        return;
    }
    if candidates
        .iter()
        .all(|known| known.dot(unit).abs() < 1.0 - 1.0e-9)
    {
        candidates.push(unit);
    }
}

/// The sphere frame for one face with loops, and whether a pole lies in
/// the face; `None` when no admissible direction exists.
pub(super) fn choose(brep: &Brep, face: &BrepFace, sphere: &Sphere) -> Option<(Frame, bool)> {
    let loops = loops_of(brep, face)?;
    let center = sphere.frame().origin();
    let mut axes: Vec<Vec3> = Vec::new();
    let mut mean = Vec3::new(0.0, 0.0, 0.0);
    for arc in loops.iter().flatten() {
        if let BrepCurve::Circle(circle) = arc.curve {
            axes.push(circle.frame().z());
        }
        mean += arc.at(0.5) - center;
    }
    // An intersection curve has no axis: a loop with one offers the
    // direction of its middle instead.
    for arcs in &loops {
        if arcs
            .iter()
            .any(|arc| matches!(arc.curve, BrepCurve::Intersection(_)))
        {
            let mut middle = Vec3::new(0.0, 0.0, 0.0);
            for arc in arcs {
                for step in 0..16 {
                    middle += arc.at(f64::from(step) / 16.0) - center;
                }
            }
            axes.extend(middle.normalized());
        }
    }
    let mut candidates = Vec::new();
    push_unique(&mut candidates, sphere.frame().z());
    for axis in &axes {
        push_unique(&mut candidates, *axis);
    }
    push_unique(&mut candidates, mean);
    for (index, a) in axes.iter().enumerate() {
        for b in &axes[index + 1..] {
            push_unique(&mut candidates, a.cross(*b));
        }
        push_unique(&mut candidates, a.cross(mean));
    }
    for axis in [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ] {
        push_unique(&mut candidates, axis);
    }
    let mut best: Option<(f64, Frame, bool)> = None;
    for direction in candidates {
        let Some(frame) = frame_about(center, direction) else {
            continue;
        };
        let Ok(candidate) = Sphere::new(frame, sphere.radius()) else {
            continue;
        };
        let Some(layout) = evaluate(&candidate, &loops, face.sense) else {
            continue;
        };
        if layout.north_in && layout.south_in || layout.clearance < MIN_CLEARANCE {
            continue;
        }
        if best
            .as_ref()
            .is_none_or(|(clearance, ..)| layout.clearance > *clearance + 1.0e-9)
        {
            best = Some((layout.clearance, frame, layout.north_in || layout.south_in));
        }
    }
    best.map(|(_, frame, pole)| (frame, pole))
}

impl Arc {
    /// The point at a fraction of the range.
    fn at(&self, fraction: f64) -> kgeom::vec::Point3 {
        self.curve
            .eval((1.0 - fraction) * self.range.0 + fraction * self.range.1)
    }
}
