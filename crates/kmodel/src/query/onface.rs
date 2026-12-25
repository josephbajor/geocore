//! Certified location of a carrier point relative to one face on it.
//!
//! A *path* of legs on the carrier is walked from the point; each leg is a
//! straight or circular section of the carrier by a plane (a line of a
//! plane, a ruling or coaxial circle of a cylinder or cone, a great circle
//! of a sphere, a meridian or parallel circle of a torus), so its crossings
//! with a boundary edge are the roots of `A₀ + A₁ t = 0` or
//! `A₀ + A₁ cos t + A₂ sin t = 0`, in closed form, or on an intersection
//! curve the isolated roots of its polynomial model. At the first crossing the face lies to the left of the boundary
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
use crate::geom::{ConeG, Fr, Surface, finite3, norm_angle};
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

/// One leg of a path.
#[derive(Debug, Clone, Copy)]
enum Leg {
    /// `c + ρ (cos s·e1 + sin s·e2)`, `s ∈ [s0, s0 + sweep]`.
    Arc {
        c: Vec3,
        e1: Vec3,
        e2: Vec3,
        rho: f64,
        s0: f64,
        sweep: f64,
    },
    /// `o + s·d`, `s ∈ [0, len]`, in the plane through it with normal `n`;
    /// `size` is the carrier's scale.
    Straight {
        o: Vec3,
        d: Vec3,
        n: Vec3,
        len: f64,
        size: f64,
    },
}

impl Leg {
    /// Plane of the leg: a point and the unit normal.
    fn plane(&self) -> (Vec3, Vec3) {
        match *self {
            Leg::Arc { c, e1, e2, .. } => (c, e1.cross(e2)),
            Leg::Straight { o, n, .. } => (o, n),
        }
    }

    /// Length along the path.
    fn length(&self) -> f64 {
        match *self {
            Leg::Arc { rho, sweep, .. } => rho * sweep,
            Leg::Straight { len, .. } => len,
        }
    }

    /// Path length from the leg's start to the point `x` of its plane, and
    /// that length measured the other way round for a circle (infinite for
    /// a line); `None` off the leg's line or circle.
    fn offset(&self, x: Vec3, guard: f64) -> Option<(f64, f64)> {
        match *self {
            Leg::Arc {
                c, e1, e2, rho, s0, ..
            } => {
                let r = x - c;
                if (r.norm() - rho).abs() > 1e-6 * (rho + guard) {
                    return None;
                }
                let turn = norm_angle(atan2(r.dot(e2), r.dot(e1)) - s0);
                Some((turn * rho, (TAU - turn) * rho))
            }
            Leg::Straight { o, d, size, .. } => {
                let r = x - o;
                let s = r.dot(d);
                ((r - d * s).norm() <= 1e-6 * size + guard).then_some((s, f64::INFINITY))
            }
        }
    }

    /// Unit direction at path length `at` from the leg's start.
    fn direction(&self, at: f64) -> Vec3 {
        match *self {
            Leg::Arc {
                e1, e2, rho, s0, ..
            } => {
                let (sn, cs) = sincos(s0 + at / rho);
                e2 * cs - e1 * sn
            }
            Leg::Straight { d, .. } => d,
        }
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
    if !finite3(p) {
        return Membership::Unknown;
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

/// The coaxial circle of radius `rho` at height `h` of a surface of
/// revolution, from angle `u` through `sweep`.
fn parallel(fr: &Fr, rho: f64, h: f64, u: f64, sweep: f64) -> Leg {
    Leg::Arc {
        c: fr.o + fr.z * h,
        e1: fr.x,
        e2: fr.y,
        rho,
        s0: u,
        sweep,
    }
}

/// The meridian circle at longitude `u` of a torus.
fn meridian(fr: &Fr, major: f64, minor: f64, u: f64, s0: f64, sweep: f64) -> Leg {
    Leg::Arc {
        c: fr.o + fr.radial(u) * major,
        e1: fr.radial(u),
        e2: fr.z,
        rho: minor,
        s0,
        sweep,
    }
}

/// A cylinder or cone as rulings: the point at angle `u` and height `h` is
/// `o + z·h + radial(u)·(r + k·h)`.
#[derive(Clone, Copy)]
struct Ruled {
    fr: Fr,
    r: f64,
    k: f64,
}

impl Ruled {
    fn of(surface: &Surface) -> Option<Ruled> {
        match *surface {
            Surface::Cyl(fr, r) => Some(Ruled { fr, r, k: 0.0 }),
            Surface::Cone(c) => Some(Ruled {
                fr: c.f,
                r: c.r,
                k: ConeG::tan(&c),
            }),
            _ => None,
        }
    }

    /// Angle and height of a carrier point.
    fn uh(&self, p: Vec3) -> (f64, f64) {
        let l = self.fr.local(p);
        let flip = self.r + self.k * l.z < 0.0;
        let (y, x) = if flip { (-l.y, -l.x) } else { (l.y, l.x) };
        (atan2(y, x), l.z)
    }

    fn circle(&self, h: f64, u: f64, sweep: f64) -> Leg {
        let rho = self.r + self.k * h;
        let u = if rho < 0.0 { u + 0.5 * TAU } else { u };
        parallel(&self.fr, rho.abs(), h, u, sweep)
    }

    /// The ruling at `u` from height `h` towards `up`, for the height `dh`.
    fn ruling(&self, u: f64, h: f64, up: bool, dh: f64) -> Leg {
        let radial = self.fr.radial(u);
        let slope = (1.0 + self.k * self.k).sqrt();
        let along = (self.fr.z + radial * self.k) * (1.0 / slope);
        Leg::Straight {
            o: self.fr.o + self.fr.z * h + radial * (self.r + self.k * h),
            d: if up { along } else { -along },
            n: self.fr.z.cross(radial),
            len: dh * slope,
            size: self.r.min((self.r + self.k * h).abs()),
        }
    }
}

/// Paths through `p` that need no target: whole coaxial circles and
/// meridians, and complete rulings.
fn circles(surface: &Surface, p: Vec3) -> [Option<Vec<Leg>>; 3] {
    if let Some(ruled) = Ruled::of(surface) {
        let (u, h) = ruled.uh(p);
        return [
            Some(vec![ruled.ruling(u, h, true, f64::INFINITY)]),
            Some(vec![ruled.ruling(u, h, false, f64::INFINITY)]),
            Some(vec![ruled.circle(h, u, TAU)]),
        ];
    }
    let Surface::Torus(fr, major, minor) = *surface else {
        return [None, None, None];
    };
    let (u, v) = torus_angles(&fr, major, p);
    let (sv, cv) = sincos(v);
    [
        Some(vec![meridian(&fr, major, minor, u, v, TAU)]),
        // A parallel's plane is tangent to the torus where `cos v = 0`.
        (cv.abs() >= 1e-3).then(|| vec![parallel(&fr, major + minor * cv, minor * sv, u, TAU)]),
        None,
    ]
}

/// Candidate paths from `p` that pass through `target`.
fn paths(surface: &Surface, p: Vec3, target: Vec3) -> [Option<Vec<Leg>>; 2] {
    match *surface {
        Surface::Plane(fr) => {
            let line = (|| {
                let d = target - p;
                let d = (d - fr.z * d.dot(fr.z)).normalized()?;
                Some(vec![Leg::Straight {
                    o: p,
                    d,
                    n: d.cross(fr.z),
                    len: f64::INFINITY,
                    size: 1.0,
                }])
            })();
            [line, None]
        }
        Surface::Cyl(..) | Surface::Cone(_) => {
            let Some(ruled) = Ruled::of(surface) else {
                return [None, None];
            };
            let (up, hp) = ruled.uh(p);
            let (ub, hb) = ruled.uh(target);
            [
                Some(vec![
                    ruled.circle(hp, up, norm_angle(ub - up)),
                    ruled.ruling(ub, hp, hb >= hp, f64::INFINITY),
                ]),
                Some(vec![
                    ruled.ruling(up, hp, hb >= hp, (hb - hp).abs()),
                    ruled.circle(hb, up, TAU),
                ]),
            ]
        }
        Surface::Sphere(fr, radius) => {
            let (a, b) = (p - fr.o, target - fr.o);
            let great = (|| {
                let e1 = a.normalized()?;
                let n = a.cross(b);
                if n.norm() <= 1e-6 * radius * radius {
                    return None;
                }
                let n = n.normalized()?;
                Some(vec![Leg::Arc {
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
            let around = |v: f64, sweep: f64| {
                let (sv, cv) = sincos(v);
                parallel(&fr, major + minor * cv, minor * sv, up, sweep)
            };
            let tube = |u: f64, sweep: f64| meridian(&fr, major, minor, u, vp, sweep);
            let transversal = |v: f64| sincos(v).1.abs() >= 1e-3;
            [
                transversal(vb).then(|| vec![tube(up, norm_angle(vb - vp)), around(vb, TAU)]),
                transversal(vp).then(|| vec![around(vp, norm_angle(ub - up)), tube(ub, TAU)]),
            ]
        }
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
/// (an intersection curve: where `matters`).
fn plane_roots(
    piece: &Piece3,
    c: Vec3,
    n: Vec3,
    guard: f64,
    matters: &dyn Fn(Vec3) -> bool,
) -> Option<Vec<f64>> {
    match *piece {
        Piece3::Section(ref m) => m.plane_roots(c, n, guard, matters),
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
        let (origin, normal) = leg.plane();
        let length = leg.length();
        let last = index + 1 == legs.len();
        for u in loops.iter().flatten() {
            // A touch off the leg decides nothing.
            let matters = |x: Vec3| {
                leg.offset(x, guard).is_some_and(|(at, back)| {
                    let slack = 1e-3 * (1.0 + x.dist(p));
                    at.min(back) >= -slack && (at <= length + slack || back <= slack)
                })
            };
            let Some(roots) = plane_roots(&u.piece, origin, normal, guard, &matters) else {
                return Walk::Invalid;
            };
            for root in roots {
                let t = if let Piece3::Conic { .. } = u.piece {
                    u.range.0 + norm_angle(root - u.range.0)
                } else {
                    root
                };
                let x = u.piece.eval(t);
                let inside = t >= u.range.0 && t <= u.range.1;
                let near_end = !u.ring
                    && (x.dist(u.piece.eval(u.range.0)) <= guard
                        || x.dist(u.piece.eval(u.range.1)) <= guard);
                if !inside && !near_end {
                    continue;
                }
                // On the edge itself, not on its extension.
                if x.dist(p) <= guard {
                    return Walk::Decided(Membership::Unknown);
                }
                // Another component of the plane section, or off the leg.
                let Some((offset, back)) = leg.offset(x, guard) else {
                    continue;
                };
                if offset.abs().min(back) <= guard {
                    // At a junction (the start is `p` itself only on the
                    // first leg, which the distance test above covers).
                    return Walk::Invalid;
                }
                if offset < 0.0 {
                    continue;
                }
                if offset > length {
                    if offset - length <= guard && !last {
                        return Walk::Invalid;
                    }
                    continue;
                }
                if length - offset <= guard && !last {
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
                let side = leg.direction(offset).dot(left) / scale;
                if side.abs() < TRANSVERSAL {
                    return Walk::Invalid;
                }
                crossings.push(Crossing {
                    at: start + offset,
                    side,
                });
            }
        }
        start += length;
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
