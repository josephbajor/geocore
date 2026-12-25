//! Meeting curves beyond lines, circles and ellipses.
//!
//! Two carriers that match none of the reductions of [`super::meet`] meet in
//! the components [`crate::ssi::components`] returns: every one of them,
//! certified complete. Each becomes a candidate like the conics do, so one
//! choice rule serves both, with one difference: the distance found from the
//! reference point to a component is only an upper bound of its true
//! distance. The nearest component is therefore accepted when every other
//! one is certified, by interval enclosures of the whole component, to stay
//! farther away ([`super::meet::choose`]).
//!
//! A vertex on such a curve is placed by [`continuation`] exactly as on a
//! conic (see [`super::roots`]), with the crossings isolated by
//! [`crate::ssi::query::meet_surface`].

use kgeom::vec::Vec3;

use super::ResurfaceError;
use super::carrier::{ambiguous, decide, distance};
use super::meet::Candidate;
use crate::brep::{BrepCurve, BrepSurface, EdgeIx};
use crate::numeric::{EPS_OFF, Side};
use crate::ssi::{self, Component, Singular, SsiCurve, SsiError, query, reach};

/// Parameters tried before the nearest is refined.
const SAMPLES: u32 = 48;

/// The point of an intersection curve nearest `p` as far as sampling and
/// refinement find: its parameter, and its distance, an upper bound of the
/// true one.
pub(super) fn foot(curve: &SsiCurve, p: Vec3) -> (f64, f64) {
    let prep = curve.prepare();
    let (lo, hi) = match curve.period() {
        Some(period) => (0.0, period),
        None => match curve.domain() {
            ssi::Domain::Open { lo, hi } => (lo, hi),
            ssi::Domain::Periodic { period } => (0.0, period),
        },
    };
    let off = |t: f64| (prep.eval(t) - p).norm();
    let mut best = (f64::NAN, f64::INFINITY);
    for k in 0..SAMPLES {
        let t = lo + (hi - lo) * ((f64::from(k) + 0.5) / f64::from(SAMPLES));
        let d = off(t);
        if d < best.1 {
            best = (t, d);
        }
    }
    let refined = query::refine(&prep, p, best.0);
    let found = [Some((refined, off(refined))), query::nearest(&prep, p)];
    for (t, d) in found.into_iter().flatten() {
        if t.is_finite() && d < best.1 {
            best = (t, d);
        }
    }
    if let Some(period) = curve.period() {
        best.0 -= period * (best.0 / period).floor();
    }
    best
}

/// A refusal of the intersection kernel, as one of the substitution.
fn refusal(edge: EdgeIx, error: SsiError, at: Vec3) -> ResurfaceError {
    let unsupported = |what| ResurfaceError::NonRepresentableMeeting { edge, what };
    match error {
        SsiError::Ambiguous { what, near } => ambiguous(what, near.unwrap_or(at)),
        SsiError::Coincident => unsupported("the carriers of the two faces coincide"),
        SsiError::NotSupported { reason, .. } => unsupported(reason),
        _ => unsupported("the meeting curve of the two faces was not resolved"),
    }
}

/// Every component of the meeting of `a` and `b`, ranked against `at`.
pub(super) fn candidates(
    edge: EdgeIx,
    a: &BrepSurface,
    b: &BrepSurface,
    at: Vec3,
) -> Result<Vec<Candidate>, ResurfaceError> {
    let section = ssi::components(a, b).map_err(|e| refusal(edge, e, at))?;
    let touches = |index: usize| {
        let along = |s: &Singular| *s == Singular::Touch { component: index };
        section.singular.iter().any(along)
    };
    let nodes = section.singular.iter().filter_map(|s| match s {
        Singular::Node { point, .. } => Some(*point),
        _ => None,
    });
    let nodes: Vec<Vec3> = nodes.collect();
    Ok(section
        .components
        .iter()
        .enumerate()
        .map(|(index, component)| {
            let curve = carrier(component);
            let off = |p: Vec3| super::carrier::curve_distance(&curve, p);
            Candidate {
                distance: off(at),
                touching: touches(index),
                crossed: nodes.iter().any(|&n| off(n) <= EPS_OFF),
                curve: Ok(curve),
            }
        })
        .collect())
}

/// A component as an edge carrier.
pub(super) fn carrier(component: &Component) -> BrepCurve {
    match *component {
        Component::Line(line) => BrepCurve::Line(line),
        Component::Circle(circle) => BrepCurve::Circle(circle),
        Component::Ellipse(ellipse) => BrepCurve::Ellipse(ellipse),
        Component::Curve(curve) => BrepCurve::Intersection(curve),
    }
}

/// Whether a candidate curve is certified farther from `at` than `bound`,
/// by more than the guard band.
pub(super) fn beyond(curve: &SsiCurve, at: Vec3, bound: f64) -> bool {
    reach::farther_than(&curve.prepare(), at, bound + 2.0 * EPS_OFF)
}

/// [`super::roots::continuation`] along an intersection curve.
pub(super) fn continuation(
    curve: &SsiCurve,
    surface: &BrepSurface,
    start: Vec3,
    way: Option<f64>,
    scale: f64,
) -> Result<Option<Vec3>, ResurfaceError> {
    let what = "crossings near a moved vertex";
    let prep = curve.prepare();
    let from = foot(curve, start).0;
    if !from.is_finite() {
        return Err(ambiguous(what, start));
    }
    let (lo, hi) = reach::window(&prep, from, start, 8.0 * scale);
    // Windows grow about the old place. One whose end falls on a crossing
    // cannot be certified there, so each is tried at two sizes.
    for (part, spare) in [(0.13, 0.11), (0.37, 0.33), (1.0, 0.97)] {
        let whole = part == 1.0;
        let search = |part: f64| {
            let (a, b) = (from - (from - lo) * part, from + (hi - from) * part);
            query::meet_surface(curve, a, b, surface).map(|found| (part, found))
        };
        let Ok((part, found)) = search(part).or_else(|_| search(spare)) else {
            return Err(ambiguous(what, start));
        };
        let mut near = Vec::new();
        for meeting in found {
            let d = prep.derivs(meeting.t, 1);
            let Some((_, n)) = distance(surface, meeting.point) else {
                return Err(ambiguous(what, meeting.point));
            };
            if way.is_none_or(|w| w * n.dot(d.d[1]) > 0.0) {
                near.push(((meeting.t - from).abs(), meeting.point));
            }
        }
        near.sort_by(|a, b| a.0.total_cmp(&b.0));
        if let Some(&(gap, point)) = near.first() {
            let edge = part * (from - lo).min(hi - from);
            let alone = near.len() == 1 && (whole || gap < edge);
            let clear = near.get(1).is_some_and(|&(next, other)| {
                (next - gap) > 1e-6 * (hi - lo)
                    && decide(other.dist(point), scale) == Side::Pos
                    && (whole || gap < edge)
            });
            if alone || clear {
                return Ok(Some(point));
            }
            if near.len() > 1 {
                return Err(ambiguous("nearest continuation of a moved vertex", start));
            }
        }
    }
    Ok(None)
}

/// Whether an arc of an intersection curve passes a point where its two
/// carriers touch, between its ends.
pub(super) fn passes_node(curve: &SsiCurve, (t0, t1): (f64, f64)) -> bool {
    let slack = 1.0e-7 * (t1 - t0);
    reach::node_parameters(curve).into_iter().any(|t| {
        let t = match curve.period() {
            Some(period) => t + period * ((t0 - t) / period).ceil(),
            None => t,
        };
        t0 + slack < t && t < t1 - slack
    })
}
