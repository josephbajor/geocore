//! Certified location of a point of a sphere or torus carrier relative to
//! one face on it.
//!
//! A *path* of circular legs on the carrier is walked from the point; each
//! leg is the section of the carrier by a plane (a great circle of a sphere,
//! a meridian or parallel circle of a torus), so its crossings with a conic
//! boundary edge are the roots of `A₀ + A₁ cos t + A₂ sin t = 0`, in closed
//! form. At the first crossing the face lies to the left of the boundary
//! seen from outside (the loop convention of [`crate::brep`]): if the path
//! leaves the face there the point is on the face, otherwise not.
//!
//! The decision is certified by explicit margins: the first crossing must be
//! transversal (sine of the crossing angle at least [`TRANSVERSAL`]), at
//! least the guard length away from the next crossing, from every edge end
//! and from leg junctions, and no edge may lie in a leg's plane or touch it
//! tangentially. A path that fails a margin is discarded and the next one is
//! tried; a point within the guard length of the boundary is
//! [`Membership::Unknown`], as is a point no path decides.

use super::pieces::{Piece3, Use};
use crate::geom::{Fr, Surface, norm_angle};
use kcore::math::{atan2, sincos};
use kgeom::vec::Vec3;

const TAU: f64 = core::f64::consts::TAU;
/// Smallest sine of the angle between path and boundary at a decisive
/// crossing.
const TRANSVERSAL: f64 = 1e-6;
/// Relative band around `|cos(t − φ)| = 1` where a leg plane is taken to
/// touch an edge tangentially.
const TOUCH: f64 = 1e-6;
/// Parameter fractions of each edge use tried as path targets.
const TARGETS: [f64; 3] = [0.5, 0.25, 0.75];
/// Most paths tried before giving up.
const MAX_PATHS: usize = 32;

/// Location of a carrier point relative to a face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Membership {
    /// Certified in the face's interior.
    In,
    /// Certified outside the face.
    Out,
    /// Within the guard band of the boundary, or undecided.
    Unknown,
}

/// One circular leg `c + ρ (cos s·e1 + sin s·e2)`, `s ∈ [s0, s0 + sweep]`.
#[derive(Debug, Clone, Copy)]
struct Leg {
    c: Vec3,
    e1: Vec3,
    e2: Vec3,
    rho: f64,
    s0: f64,
    sweep: f64,
}

impl Leg {
    fn direction(&self, s: f64) -> Vec3 {
        let (sn, cs) = sincos(s);
        self.e2 * cs - self.e1 * sn
    }
}

enum Walk {
    Decided(Membership),
    Invalid,
}

/// Location of `p` (on the carrier `surface`) relative to the face bounded
/// by `loops` with outward normal `sign` times the natural normal; `guard`
/// is the guard length.
pub(crate) fn locate(
    surface: &Surface,
    sign: f64,
    loops: &[Vec<Use>],
    p: Vec3,
    guard: f64,
) -> Membership {
    if loops.is_empty() {
        // Only a whole sphere or torus has no boundary.
        return Membership::In;
    }
    let mut tried = 0;
    // Whole circles through the point first, then paths through boundary
    // points (which always meet the boundary unless they touch it there).
    for legs in circles(surface, p).into_iter().flatten() {
        tried += 1;
        if let Walk::Decided(m) = walk(&legs, surface, sign, loops, p, guard) {
            return m;
        }
    }
    for uses in loops {
        for u in uses {
            for fraction in TARGETS {
                let t = u.range.0 + (u.range.1 - u.range.0) * fraction;
                let target = u.piece.eval(t);
                for legs in paths(surface, p, target).into_iter().flatten() {
                    tried += 1;
                    match walk(&legs, surface, sign, loops, p, guard) {
                        Walk::Decided(m) => return m,
                        Walk::Invalid if tried >= MAX_PATHS => return Membership::Unknown,
                        Walk::Invalid => {}
                    }
                }
            }
        }
    }
    Membership::Unknown
}

/// The meridian and (when transversal) the parallel of a torus through `p`.
fn circles(surface: &Surface, p: Vec3) -> [Option<Vec<Leg>>; 2] {
    let Surface::Torus(fr, major, minor) = *surface else {
        return [None, None];
    };
    let (u, v) = torus_angles(&fr, major, p);
    let (sv, cv) = sincos(v);
    [
        Some(vec![Leg {
            c: fr.o + fr.radial(u) * major,
            e1: fr.radial(u),
            e2: fr.z,
            rho: minor,
            s0: v,
            sweep: TAU,
        }]),
        (cv.abs() >= 1e-3).then(|| {
            vec![Leg {
                c: fr.o + fr.z * (minor * sv),
                e1: fr.x,
                e2: fr.y,
                rho: major + minor * cv,
                s0: u,
                sweep: TAU,
            }]
        }),
    ]
}

/// Candidate paths from `p` that pass through `target`.
fn paths(surface: &Surface, p: Vec3, target: Vec3) -> [Option<Vec<Leg>>; 2] {
    match *surface {
        Surface::Sphere(fr, radius) => {
            let (a, b) = (p - fr.o, target - fr.o);
            let great = (|| {
                let e1 = a.normalized()?;
                let n = a.cross(b);
                if n.norm() <= 1e-6 * radius * radius {
                    return None;
                }
                let n = n.normalized()?;
                Some(vec![Leg {
                    c: fr.o,
                    e1,
                    e2: n.cross(e1),
                    rho: radius,
                    s0: 0.0,
                    sweep: TAU,
                }])
            })();
            [great, None]
        }
        Surface::Torus(fr, major, minor) => {
            let (up, vp) = torus_angles(&fr, major, p);
            let (ub, vb) = torus_angles(&fr, major, target);
            let meridian = |u: f64, s0: f64, sweep: f64| Leg {
                c: fr.o + fr.radial(u) * major,
                e1: fr.radial(u),
                e2: fr.z,
                rho: minor,
                s0,
                sweep,
            };
            let parallel = |v: f64, s0: f64, sweep: f64| {
                let (sv, cv) = sincos(v);
                Leg {
                    c: fr.o + fr.z * (minor * sv),
                    e1: fr.x,
                    e2: fr.y,
                    rho: major + minor * cv,
                    s0,
                    sweep,
                }
            };
            // A parallel's plane is tangent to the torus where `cos v = 0`.
            let transversal = |v: f64| sincos(v).1.abs() >= 1e-3;
            [
                transversal(vb)
                    .then(|| vec![meridian(up, vp, norm_angle(vb - vp)), parallel(vb, up, TAU)]),
                transversal(vp)
                    .then(|| vec![parallel(vp, up, norm_angle(ub - up)), meridian(ub, vp, TAU)]),
            ]
        }
        _ => [None, None],
    }
}

/// Longitude and tube angle of a point on a torus.
fn torus_angles(fr: &Fr, major: f64, p: Vec3) -> (f64, f64) {
    let l = fr.local(p);
    let rho = (l.x * l.x + l.y * l.y).sqrt();
    (atan2(l.y, l.x), atan2(l.z, rho - major))
}

/// Edge parameters where `piece` meets the plane through `c` with unit
/// normal `n`, or `None` when the edge lies in the plane or touches it.
fn plane_roots(piece: &Piece3, c: Vec3, n: Vec3, guard: f64) -> Option<Vec<f64>> {
    match *piece {
        Piece3::Line { o, d } => {
            let (g0, g1) = (n.dot(o - c), n.dot(d));
            if g1.abs() <= 1e-12 * d.norm() {
                return (g0.abs() > guard).then(Vec::new);
            }
            Some(vec![-g0 / g1])
        }
        Piece3::Conic { o, a, b } => {
            let (a0, a1, a2) = (n.dot(o - c), n.dot(a), n.dot(b));
            let amplitude = (a1 * a1 + a2 * a2).sqrt();
            let size = a.norm().max(b.norm());
            if amplitude <= 1e-9 * size {
                return (a0.abs() > guard).then(Vec::new);
            }
            let x = -a0 / amplitude;
            if x.abs() > 1.0 + TOUCH {
                return Some(Vec::new());
            }
            if x.abs() >= 1.0 - TOUCH {
                return None;
            }
            let phase = atan2(a2, a1);
            let half = atan2((1.0 - x * x).sqrt(), x);
            Some(vec![phase - half, phase + half])
        }
    }
}

struct Crossing {
    /// Arc length along the path.
    at: f64,
    /// Sine-like measure of the side: negative when the path leaves the
    /// face.
    side: f64,
}

fn walk(
    legs: &[Leg],
    surface: &Surface,
    sign: f64,
    loops: &[Vec<Use>],
    p: Vec3,
    guard: f64,
) -> Walk {
    let mut crossings = Vec::new();
    let mut start = 0.0;
    for (index, leg) in legs.iter().enumerate() {
        let normal = leg.e1.cross(leg.e2);
        let last = index + 1 == legs.len();
        for u in loops.iter().flatten() {
            let Some(roots) = plane_roots(&u.piece, leg.c, normal, guard) else {
                return Walk::Invalid;
            };
            for root in roots {
                let t = if matches!(u.piece, Piece3::Line { .. }) {
                    root
                } else {
                    u.range.0 + norm_angle(root - u.range.0)
                };
                let x = u.piece.eval(t);
                if x.dist(p) <= guard {
                    return Walk::Decided(Membership::Unknown);
                }
                // The other component of a torus section, or off the leg.
                let r = x - leg.c;
                if (r.norm() - leg.rho).abs() > 1e-6 * (leg.rho + guard) {
                    continue;
                }
                let inside = t >= u.range.0 && t <= u.range.1;
                let near_end = !u.ring
                    && (x.dist(u.piece.eval(u.range.0)) <= guard
                        || x.dist(u.piece.eval(u.range.1)) <= guard);
                if !inside && !near_end {
                    continue;
                }
                let s = atan2(r.dot(leg.e2), r.dot(leg.e1));
                let offset = norm_angle(s - leg.s0);
                let length = leg.rho;
                let from_start = (offset * length).min((TAU - offset) * length);
                if from_start <= guard {
                    // At a junction (the start is `p` itself only on the
                    // first leg, which the distance test above covers).
                    return Walk::Invalid;
                }
                if offset > leg.sweep {
                    if (offset - leg.sweep) * length <= guard && !last {
                        return Walk::Invalid;
                    }
                    continue;
                }
                if (leg.sweep - offset) * length <= guard && !last {
                    return Walk::Invalid;
                }
                if near_end {
                    return Walk::Invalid;
                }
                let tangent = u.tangent(t);
                let outward = surface.normal_at(x) * sign;
                let left = outward.cross(tangent);
                let scale = left.norm();
                if scale == 0.0 || !scale.is_finite() {
                    return Walk::Invalid;
                }
                let side = leg.direction(leg.s0 + offset).dot(left) / scale;
                if side.abs() < TRANSVERSAL {
                    return Walk::Invalid;
                }
                crossings.push(Crossing {
                    at: start + offset * length,
                    side,
                });
            }
        }
        start += leg.sweep * leg.rho;
    }
    crossings.sort_by(|a, b| a.at.total_cmp(&b.at));
    match crossings.as_slice() {
        [] => Walk::Invalid,
        [first, second, ..] if second.at - first.at <= guard => Walk::Invalid,
        [first, ..] => Walk::Decided(if first.side < 0.0 {
            Membership::In
        } else {
            Membership::Out
        }),
    }
}
