//! Where the points of a closed edge's old curve are on its new one.
//!
//! An arc between two vertices of a closed curve says too little by itself:
//! the ends of a short arc that passed each other bound almost the whole
//! turn. Which of the two happened is read from how far each end moved
//! along the curve, and that needs to know where on the new curve the end
//! was *before* it moved. The point nearest the old one is no answer: a
//! wall drafted by more than the radius of a fillet that ends on it leaves
//! the old arc far outside the new one, on no particular side of it.
//!
//! A curved face answers it. Its outward normals tell the points across it
//! apart, whatever became of its size and place, and the edge winds around
//! it once: the image of a point is the one point of the new curve where
//! the face has the normal it had there ([`image`]).
//!
//! With both ends' images the new arc is the end of a motion: the old arc,
//! each end of it moved the short way round to its new vertex. The sweep
//! that motion ends with is the arc's, a negative one when the ends passed
//! each other ([`sweep`]). Where the two faces of an edge tell different
//! stories, or an end moved by about half a turn, nothing is decided.

use kcore::math::atan2;
use kgeom::frame::Frame;
use kgeom::vec::Vec3;

use super::carrier::{curve_eval, distance, perp, project};
use super::vertex::reduced;
use super::{FaceChange, Hint};
use crate::brep::{BrepCurve, BrepSurface};

const TAU: f64 = core::f64::consts::TAU;

/// Smallest cosine between an old axis and the new one for which their
/// carriers' normals are compared.
const ALIGNED: f64 = 0.5;

/// Distance, in radians, kept from half a turn.
const HALF_TURN_GUARD: f64 = 1.0e-3;

/// The axis of a cylinder or cone.
fn axis(surface: &BrepSurface) -> Option<&Frame> {
    match surface {
        BrepSurface::Cylinder(c) => Some(c.frame()),
        BrepSurface::Cone(c) => Some(c.frame()),
        _ => None,
    }
}

/// The parameters at which a circle or ellipse meets the half plane that
/// starts at the axis of `frame` and holds the direction `d` across it.
fn around(curve: &BrepCurve, frame: &Frame, d: Vec3) -> Vec<f64> {
    let (own, a, b) = match curve {
        BrepCurve::Circle(c) => (c.frame(), c.radius(), c.radius()),
        BrepCurve::Ellipse(e) => (e.frame(), e.major_radius(), e.minor_radius()),
        _ => return Vec::new(),
    };
    // C(t)·m = o·m, with m normal to the half plane.
    let m = frame.z().cross(d);
    let k = (own.origin() - frame.origin()).dot(m);
    let (p, q) = (own.x().dot(m) * a, own.y().dot(m) * b);
    let r2 = p * p + q * q;
    let rest = 1.0 - k * k / r2;
    if rest.is_nan() || rest <= 1.0e-12 {
        return Vec::new();
    }
    let h = (rest / r2).sqrt();
    let ts = [h, -h].map(|h| atan2(-k * q / r2 + h * p, -k * p / r2 - h * q));
    let ahead = |t: &f64| (curve_eval(curve, *t).0 - frame.origin()).dot(d) > 0.0;
    ts.into_iter().filter(ahead).collect()
}

/// The parameter of the point of `curve`, on the new carrier of a curved
/// face, where the face has the normal its old carrier has at `p`. `None`
/// on a plane, between carriers of different kinds, and where there is no single
/// such point.
fn image(change: &FaceChange, hint: &Hint, curve: &BrepCurve, p: Vec3) -> Option<f64> {
    if let (Some(old), Some(new)) = (axis(&change.old), axis(&change.new)) {
        let (z, up) = (hint.vector(old.z()), new.z());
        if z.dot(up).abs() < ALIGNED {
            return None;
        }
        let d = hint.vector(perp(p - old.origin(), old.z()).normalized()?);
        let d = perp(d, up).normalized()?;
        return match around(curve, new, d)[..] {
            [t] => Some(t),
            _ => None,
        };
    }
    let (_, n) = distance(&change.old, p)?;
    let n = hint.vector(n);
    let place = match (&change.old, &change.new) {
        (BrepSurface::Sphere(_), BrepSurface::Sphere(new)) => {
            new.frame().origin() + n * new.radius()
        }
        (BrepSurface::Torus(old), BrepSurface::Torus(new)) => {
            let (from, to) = (old.frame(), new.frame());
            if hint.vector(from.z()).dot(to.z()).abs() < ALIGNED {
                return None;
            }
            let out = hint.vector(perp(p - from.origin(), from.z()).normalized()?);
            let out = perp(out, to.z()).normalized()?;
            to.origin() + out * new.major_radius() + n * new.minor_radius()
        }
        _ => return None,
    };
    Some(project(curve, place))
}

/// Whether a curve is closed and winds once around the curved faces it is on.
fn winds(curve: &BrepCurve) -> bool {
    matches!(curve, BrepCurve::Circle(_) | BrepCurve::Ellipse(_))
}

/// The point of `curve` that the first of an edge's faces to know carries
/// the point `p` of `old` to (see [`image`]).
pub(super) fn carried(
    faces: [&FaceChange; 2],
    hint: &Hint,
    (old, curve): (&BrepCurve, &BrepCurve),
    p: Vec3,
) -> Option<Vec3> {
    if !winds(old) || !winds(curve) {
        return None;
    }
    let t = faces.iter().find_map(|f| image(f, hint, curve, p))?;
    Some(curve_eval(curve, t).0)
}

/// What became of an arc of a closed curve.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Sweep {
    /// It runs from its start to its end.
    Forward,
    /// Its ends passed each other.
    Passed,
    /// Its ends closed up the long way round and passed there.
    Overlaps,
    /// The faces do not agree, or an end moved by about half a turn.
    Undecided,
}

/// What became of the arc over `range` of `old` whose ends are now at the
/// parameters `ends` of the closed curve `new`, two certified different
/// points; `None` when neither face says, as on other curves than circles and
/// ellipses.
pub(super) fn sweep(
    faces: [&FaceChange; 2],
    hint: &Hint,
    (old, range): (&BrepCurve, (f64, f64)),
    (new, ends): (&BrepCurve, [f64; 2]),
) -> Option<Sweep> {
    if !winds(old) || !winds(new) {
        return None;
    }
    let mut said = None;
    for change in faces {
        let at = |t: f64| image(change, hint, new, curve_eval(old, t).0);
        let middle = 0.5 * (range.0 + range.1);
        let (Some(from), Some(through), Some(to)) = (at(range.0), at(middle), at(range.1)) else {
            continue;
        };
        let length = reduced(through - from, TAU) + reduced(to - through, TAU);
        if length >= TAU {
            // The images run against the curve: it does not wind around the
            // face where the arc is.
            continue;
        }
        let short = |m: f64| m - TAU * (m / TAU).round();
        let vague = |m: f64| m.abs() > 0.5 * TAU - HALF_TURN_GUARD;
        let [start, end] = [short(ends[0] - from), short(ends[1] - to)];
        let grown = if vague(start) || vague(end) {
            // Both ends may have gone half round together.
            short(end - start)
        } else {
            end - start
        };
        let says = if vague(grown) && (vague(start) || vague(end)) {
            Sweep::Undecided
        } else {
            let turns = (length + grown - reduced(ends[1] - ends[0], TAU)) / TAU;
            match turns.round() {
                0.0 => Sweep::Forward,
                k if k < 0.0 => Sweep::Passed,
                _ => Sweep::Overlaps,
            }
        };
        match said {
            Some(known) if known != says => return Some(Sweep::Undecided),
            _ => said = Some(says),
        }
    }
    said
}
