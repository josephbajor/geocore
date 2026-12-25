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

use super::scene::Scene;
use crate::boolean::apart::critical_points;
use crate::boolean::locate::Loc;
use crate::geom::{Fr, Surface};
use crate::numeric::{EPS_OFF, EPS_ON, Mag};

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
        let Ok(surf) = scene.faces[x].surf() else {
            return false;
        };
        offer(surf.frame().z);
    }
    for e in scene.shared_edges(f, g) {
        scene.edges[e].plane().into_iter().for_each(&mut offer);
    }
    for x in [f, g] {
        let face = &scene.faces[x];
        if let Ok(surf) = face.surf() {
            offer(surf.frame().x);
            offer(surf.frame().y);
        }
        for &e in face.edges.iter().take(16) {
            scene.edges[e].plane().into_iter().for_each(&mut offer);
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
        normals.extend([edge.t0, edge.t1].iter().filter_map(|&t| edge.heading(t)));
    }
    let Ok(surf) = face.surf() else {
        return false;
    };
    let fr = surf.frame();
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
    let (low, inside) = edge.lowest(n);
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

/// Least height along `n` over the edges of a face; for a face without
/// edges, over its whole carrier.
fn lowest(scene: &Scene<'_>, f: usize, n: Vec3) -> Option<f64> {
    let face = &scene.faces[f];
    if face.edges.is_empty() {
        let surf = face.surf().ok()?;
        let c = surf.frame().o.dot(n);
        return match surf {
            Surface::Sphere(_, r) => Some(c - r),
            Surface::Torus(fr, big, small) => Some(c - fr.z.cross(n).norm() * big - small),
            _ => None,
        };
    }
    face.edges
        .iter()
        .map(|&e| scene.edges[e].lowest(n).0)
        .reduce(f64::min)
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
    let Ok(surf) = face.surf() else {
        return Hold::Open;
    };
    match surf {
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
    let Ok(Surface::Torus(fr, big, small)) = scene.faces[f].surf() else {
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
