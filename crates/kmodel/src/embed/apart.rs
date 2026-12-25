//! Separation by a plane: of two faces, and of an edge from a face.
//!
//! Used where the intersection of the carriers is not available (a torus
//! against a cylinder it continues) or not decided. With the edge stage
//! passed, faces on opposite closed sides of a plane have no common interior
//! point as soon as one of them keeps its interior off the plane: a common
//! point would lie in the plane.
//!
//! A linear function has no interior extreme on a plane face it is not
//! constant on, nor on a cylinder or cone face unless it is constant along
//! some ruling, and then the ruling reaches the boundary at the same height.
//! On spheres and tori the critical points are located.

use kgeom::vec::Vec3;

use super::scene::{Edge, Scene};
use crate::boolean::apart::critical_points;
use crate::boolean::locate::Loc;
use crate::geom::{Curve, Fr, Surface, TAU, norm_angle};
use crate::geom_meet::mid;
use crate::numeric::{EPS_OFF, EPS_ON, Mag, ipt};

/// Position of a face relative to a closed half space holding its edges.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Hold {
    /// The interior lies in the open half space.
    Strict,
    /// The face lies in the closed half space.
    Closed,
    /// Not shown to lie in it.
    Open,
}

/// Whether a plane certainly separates the interiors of the two faces.
pub(super) fn separated(scene: &Scene<'_>, f: usize, g: usize) -> bool {
    let mut normals: Vec<Vec3> = Vec::new();
    let mut offer = |n: Vec3| {
        if !normals.iter().any(|m| m.cross(n).norm() <= 1e-12) {
            normals.push(n);
        }
    };
    for x in [f, g] {
        let fr = scene.faces[x].surf.frame();
        offer(fr.z);
    }
    for e in scene.shared_edges(f, g) {
        if let Curve::Circle(c, _) | Curve::Ellipse(c, ..) = scene.edges[e].curve {
            offer(c.z);
        }
    }
    for x in [f, g] {
        let face = &scene.faces[x];
        let fr = face.surf.frame();
        offer(fr.x);
        offer(fr.y);
        for &e in face.edges.iter().take(16) {
            if let Curve::Circle(c, _) | Curve::Ellipse(c, ..) = scene.edges[e].curve {
                offer(c.z);
            }
        }
    }
    normals
        .iter()
        .any(|&n| separates(scene, f, g, n) || separates(scene, g, f, n))
}

/// Whether the whole face certainly lies on or above the plane through `o`
/// with normal `n`.
pub(super) fn beyond(scene: &Scene<'_>, f: usize, o: Vec3, n: Vec3) -> bool {
    let level = o.dot(n);
    lowest(scene, f, n).is_some_and(|low| low >= level - EPS_ON)
        && hold(scene, f, n, level) != Hold::Open
}

/// Whether `up` lies above and `down` below some plane of normal `n`.
fn separates(scene: &Scene<'_>, up: usize, down: usize, n: Vec3) -> bool {
    let (Some(low), Some(high)) = (lowest(scene, up, n), lowest(scene, down, -n).map(|h| -h))
    else {
        return false;
    };
    if low - high < -EPS_ON {
        return false;
    }
    let level = low.midpoint(high);
    let (a, b) = (hold(scene, up, n, level), hold(scene, down, -n, -level));
    a != Hold::Open && b != Hold::Open && (a == Hold::Strict || b == Hold::Strict)
}

/// Whether a plane certainly keeps edge `e` off face `f` except at its ends:
/// the face lies on one closed side, the edge on the other, meeting the
/// plane at most at its ends. The caller has certified the ends: shared, or
/// off the face.
pub(super) fn edge_apart(scene: &Scene<'_>, e: usize, f: usize) -> bool {
    let edge = &scene.edges[e];
    let face = &scene.faces[f];
    let mut normals: Vec<Vec3> = Vec::new();
    if edge.verts.is_some() {
        for t in [edge.t0, edge.t1] {
            let d = edge.curve.ideriv(ipt(t));
            normals.extend(Vec3::new(mid(d.x), mid(d.y), mid(d.z)).normalized());
        }
    }
    let fr = face.surf.frame();
    normals.extend([fr.z, fr.x, fr.y]);
    normals
        .into_iter()
        .flat_map(|n| [n, -n])
        .any(|n| edge_above(scene, e, f, n))
}

/// Whether edge `e` lies above some plane of normal `n` with face `f` below.
fn edge_above(scene: &Scene<'_>, e: usize, f: usize, n: Vec3) -> bool {
    let edge = &scene.edges[e];
    let Some(high) = lowest(scene, f, -n).map(|h| -h) else {
        return false;
    };
    let (low, inside) = edge_lowest(edge, n);
    if low - high < if inside { EPS_OFF } else { -EPS_ON } {
        return false;
    }
    let ends = edge.ends().map(|p| p.dot(n));
    // An edge between two ends at the plane has to rise from it.
    if ends.iter().all(|h| h - high <= EPS_OFF) && edge.mid().dot(n) - high <= EPS_OFF {
        return false;
    }
    hold(scene, f, -n, -low.max(high)) != Hold::Open
}

/// Whether the height `a cos t + b sin t` of a conic edge may have a minimum
/// inside its span.
fn dips((t0, t1): (f64, f64), a: f64, b: f64) -> bool {
    let least = kcore::math::atan2(-b, -a);
    let at = norm_angle(least - t0);
    let slack = 1e-9;
    at > slack && at < t1 - t0 - slack
}

/// Least height along `n` over the part of an edge within `reach` of `c`;
/// `None` when no part is.
pub(super) fn lowest_near(edge: &Edge, c: Vec3, reach: f64, n: Vec3) -> Option<f64> {
    let (whole, _) = edge_lowest(edge, n);
    // Parameters of points within `reach`: about the parameter of `c`.
    let at = edge.curve.param(c);
    let wide = match edge.curve {
        Curve::Line { .. } => reach,
        Curve::Circle(_, r) | Curve::Ellipse(_, _, r) => {
            if reach >= 0.5 * r {
                return Some(whole);
            }
            0.5 * core::f64::consts::PI * reach / r
        }
    };
    let (lo, hi) = (at - wide - 1e-9, at + wide + 1e-9);
    if edge.ring {
        return Some(span_lowest(&edge.curve, (lo, hi), false, n).0);
    }
    let turns: &[f64] = if edge.curve.is_closed() {
        &[-TAU, 0.0, TAU]
    } else {
        &[0.0]
    };
    turns
        .iter()
        .map(|k| (edge.t0.max(lo + k), edge.t1.min(hi + k)))
        .filter(|(a, b)| a <= b)
        .map(|span| span_lowest(&edge.curve, span, false, n).0)
        .reduce(f64::min)
}

/// Least height along `n` over the edges of a face; for a face without
/// edges, over its whole carrier.
fn lowest(scene: &Scene<'_>, f: usize, n: Vec3) -> Option<f64> {
    let face = &scene.faces[f];
    if face.edges.is_empty() {
        let c = face.surf.frame().o.dot(n);
        return match &face.surf {
            Surface::Sphere(_, r) => Some(c - r),
            Surface::Torus(fr, big, small) => Some(c - fr.z.cross(n).norm() * big - small),
            _ => None,
        };
    }
    face.edges
        .iter()
        .map(|&e| edge_lowest(&scene.edges[e], n).0)
        .reduce(f64::min)
}

/// Least height of an edge along `n`, and whether it may be reached inside
/// the edge.
fn edge_lowest(edge: &Edge, n: Vec3) -> (f64, bool) {
    span_lowest(&edge.curve, (edge.t0, edge.t1), edge.ring, n)
}

/// [`edge_lowest`] over a span of a curve.
pub(super) fn span_lowest(curve: &Curve, (t0, t1): (f64, f64), ring: bool, n: Vec3) -> (f64, bool) {
    let [a, b] = [t0, t1].map(|t| curve.eval(t).dot(n));
    match waves(curve, n) {
        Some((c, x, y)) if ring || dips((t0, t1), x, y) => {
            (a.min(b).min(c - (x * x + y * y).sqrt()), true)
        }
        _ => (a.min(b), false),
    }
}

/// The height along `n` of a closed curve as `c + a cos t + b sin t`.
/// Computed from the axes directly: a box in a frame along `n` loses half
/// the digits where the curve lies level.
fn waves(curve: &Curve, n: Vec3) -> Option<(f64, f64, f64)> {
    match *curve {
        Curve::Line { .. } => None,
        Curve::Circle(f, r) => Some((f.o.dot(n), f.x.dot(n) * r, f.y.dot(n) * r)),
        Curve::Ellipse(f, a, b) => Some((f.o.dot(n), f.x.dot(n) * a, f.y.dot(n) * b)),
    }
}

/// Position of the interior of `f`, whose edges reach down to `level` at
/// most (within `EPS_ON`), relative to the plane at `level`.
fn hold(scene: &Scene<'_>, f: usize, n: Vec3, level: f64) -> Hold {
    let face = &scene.faces[f];
    // A critical height: above the plane it is harmless; below, a ruling
    // there would carry the boundary with it; at it, the face may touch.
    let ruled = |h: f64| {
        if (h - level).abs() > EPS_OFF {
            Hold::Strict
        } else {
            Hold::Closed
        }
    };
    let clear =
        |p: Vec3| p.dot(n) - level > EPS_OFF || matches!(scene.locate(f, p), Ok(Loc::Outside));
    match &face.surf {
        Surface::Plane(fr) => {
            if fr.z.cross(n).norm() > 1e-6 {
                Hold::Strict
            } else {
                ruled(fr.o.dot(n))
            }
        }
        Surface::Cyl(fr, r) => {
            if fr.z.dot(n).abs() > 1e-6 {
                Hold::Strict
            } else {
                ruled(fr.o.dot(n) - r)
            }
        }
        Surface::Cone(c) => {
            if (c.f.z.dot(n).abs() - c.sa).abs() > 1e-6 {
                Hold::Strict
            } else {
                ruled(c.apex().dot(n))
            }
        }
        surf => match critical_points(
            surf,
            &Fr {
                z: n,
                ..*surf.frame()
            },
        ) {
            Some(points) => {
                if points.into_iter().all(clear) {
                    Hold::Strict
                } else {
                    Hold::Open
                }
            }
            None => crown(scene, f, n, level),
        },
    }
}

/// A torus face seen along its axis: the critical set is the circle of the
/// tube's lowest points, met by no edge below `level`.
fn crown(scene: &Scene<'_>, f: usize, n: Vec3, level: f64) -> Hold {
    let Surface::Torus(fr, big, small) = &scene.faces[f].surf else {
        return Hold::Open;
    };
    let h = fr.o.dot(n) - small;
    let p = fr.o + fr.x * *big - n * *small;
    if h - level > EPS_OFF {
        return Hold::Strict;
    }
    if h - level < -EPS_OFF {
        return match scene.locate(f, p) {
            Ok(Loc::Outside) => Hold::Strict,
            _ => Hold::Open,
        };
    }
    // The circle at the level itself: harmless when it is an edge.
    let edge = scene.faces[f]
        .edges
        .iter()
        .any(|&e| scene.edges[e].ring && scene.edges[e].near(p) == Mag::On);
    if edge { Hold::Strict } else { Hold::Closed }
}
