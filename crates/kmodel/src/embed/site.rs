//! What the subdivisions ([`super::sift`], [`super::thread`]) ask about a
//! face near a point: how curved its carrier is there, whether everything
//! near the point lies inside or outside the face, and whether the face
//! stays on one side of a plane there.

use std::rc::Rc;

use kgeom::vec::Vec3;

use super::apart::lowest_near;
use super::scene::{Edge, Face, Scene, clip};
use crate::boolean::locate::Loc;
use crate::geom::Surface;
use crate::geom_meet::mid;
use crate::numeric::{EPS_OFF, EPS_ON, ipt};

/// Radius, in radii of a cell, in which its edges are kept and the argument
/// of [`Site::keeps`] takes place.
pub(super) const WIDE: f64 = 6.0;

/// What a ball of radius `reach` about `c` meets of a carrier.
pub(super) struct Near {
    /// Bound of the second derivative of the signed distance in the ball.
    pub curvature: f64,
    /// The carrier's points in the ball lie in a connected patch of it
    /// within this distance of `c`.
    pub patch: f64,
}

/// `None` when the ball comes too near the carrier's axis, spine, centre or
/// apex, where the distance function is not smooth.
pub(super) fn near(surf: &Surface, c: Vec3, reach: f64) -> Option<Near> {
    // The two bounds of a turn about an axis at distance `rho`: hoop
    // curvature, and the length of the arc seen from the axis under the
    // ball, on a circle of radius at most `r`.
    let turn = |rho: f64, r: f64| {
        (rho > 2.0 * reach).then(|| (1.0 / (rho - reach), 0.5 * core::f64::consts::PI * r / rho))
    };
    let l = surf.frame().local(c);
    let rho = (l.x * l.x + l.y * l.y).sqrt();
    Some(match *surf {
        Surface::Plane(_) => Near {
            curvature: 0.0,
            patch: reach,
        },
        Surface::Sphere(..) => {
            let (curvature, _) = turn(l.norm(), 0.0)?;
            Near {
                curvature,
                patch: reach,
            }
        }
        Surface::Cyl(_, r) => {
            let (curvature, arc) = turn(rho, r)?;
            Near {
                curvature,
                patch: (2.0 + arc) * reach,
            }
        }
        Surface::Cone(cone) => {
            // Clear of the apex' height the ball sees one nappe.
            if (l.z - cone.apex_h()).abs() <= reach {
                return None;
            }
            let foot = surf.frame().local(surf.project(c));
            let wide = (foot.x * foot.x + foot.y * foot.y).sqrt() + reach * cone.sa;
            let (curvature, arc) = turn(rho, wide)?;
            Near {
                curvature,
                patch: (2.0 + arc) * reach,
            }
        }
        Surface::Torus(_, big, small) => {
            let tube = ((rho - big) * (rho - big) + l.z * l.z).sqrt();
            let (inner, bow) = turn(tube, small)?;
            let (hoop, arc) = turn(rho, big + small)?;
            Near {
                curvature: inner.max(hoop),
                patch: (2.0 + arc + bow) * reach,
            }
        }
    })
}

/// Position of a cell relative to a face.
#[derive(PartialEq)]
pub(super) enum Place {
    Inside,
    Outside,
    Open,
}

/// What is known of a face near a cell. Cells inherit it.
#[derive(Clone)]
pub(super) struct Stock {
    /// The face's edges within [`WIDE`] radii of the cell.
    edges: Rc<[usize]>,
    /// The cell is known to lie inside the face.
    inside: bool,
}

/// One face of a scene.
#[derive(Clone, Copy)]
pub(super) struct Site<'a> {
    pub scene: &'a Scene<'a>,
    pub index: usize,
}

impl<'a> Site<'a> {
    pub fn face(&self) -> &'a Face {
        &self.scene.faces[self.index]
    }

    pub fn stock(&self) -> Stock {
        let edges = self.face().edges.as_slice();
        Stock {
            edges: Rc::from(edges),
            inside: edges.is_empty(),
        }
    }

    pub fn holds(&self, p: Vec3) -> bool {
        matches!(self.scene.locate(self.index, p), Ok(Loc::Interior))
    }

    /// Place in the face of everything on its carrier within `reach` of `p`,
    /// a point of the carrier.
    pub fn place(&self, stock: &mut Stock, p: Vec3, reach: f64) -> Place {
        if stock.inside {
            return Place::Inside;
        }
        let close = |e: usize, reach: f64| {
            let edge = &self.scene.edges[e];
            clip((p, p), edge.bx, reach).is_some() && edge.near_dist(p) <= reach
        };
        let left: Vec<usize> = {
            let near = |&e: &usize| close(e, (WIDE + 2.0) * reach);
            stock.edges.iter().copied().filter(near).collect()
        };
        if left.len() < stock.edges.len() {
            stock.edges = Rc::from(left);
        }
        if stock.edges.iter().any(|&e| close(e, reach)) {
            return Place::Open;
        }
        match self.scene.locate(self.index, p) {
            Ok(Loc::Outside) => Place::Outside,
            Ok(Loc::Interior) => {
                stock.inside = true;
                Place::Inside
            }
            _ => Place::Open,
        }
    }

    /// Whether the face has no point within `reach` of `c` below the plane
    /// through `o` with normal `n`.
    ///
    /// Let the carrier be so flat about `c`, for its angle with the plane,
    /// that from any two of its points below the plane one can go down the
    /// slope by `reach` and then across without rising to the plane again:
    /// its points below the plane then lie in one connected part of it
    /// within `WIDE * reach` of `c`. If no edge of the face there goes below
    /// the plane, that part is inside or outside the face as a whole, and
    /// one located point decides.
    pub fn keeps(&self, stock: &Stock, c: Vec3, reach: f64, o: Vec3, n: Vec3) -> bool {
        let surf = &self.face().surf;
        let height = |p: Vec3| (p - o).dot(n);
        if height(c) > reach + EPS_ON {
            return true;
        }
        let Some(near) = near(surf, c, WIDE * reach) else {
            return false;
        };
        // Going down by `reach` on a slope of at least `slope` gains
        // `slope * reach`; a way of at most `2 pi reach` across bulges back
        // by at most `5 curvature reach^2`.
        let foot = surf.project(c);
        let normal = surf.normal_at(foot);
        let fall = normal * normal.dot(n) - n;
        let slope = fall.norm();
        if slope < 11.0 * near.curvature * reach || slope < 1e-3 {
            return false;
        }
        let clear = |&e: &usize| {
            lowest_near(&self.scene.edges[e], c, WIDE * reach, n)
                .is_none_or(|h| h - o.dot(n) >= -EPS_ON)
        };
        if stock.inside || !stock.edges.iter().all(clear) {
            return false;
        }
        let far = (height(foot).max(0.0) + reach) / slope;
        let below = surf.project(foot + fall * (far / slope));
        (below - c).norm() <= WIDE * reach
            && height(below) < -EPS_OFF
            && matches!(self.scene.locate(self.index, below), Ok(Loc::Outside))
    }
}

/// Unit direction of an edge at a parameter.
pub(super) fn heading(edge: &Edge, t: f64) -> Option<Vec3> {
    let d = edge.curve.ideriv(ipt(t));
    Vec3::new(mid(d.x), mid(d.y), mid(d.z)).normalized()
}

/// Directions in which the edges of face `f` leave the point `v`.
pub(super) fn spokes(scene: &Scene<'_>, f: usize, v: Vec3) -> Vec<(usize, Vec3)> {
    use crate::numeric::{Mag, same_point};
    let mut out = Vec::new();
    for &e in &scene.faces[f].edges {
        let edge = &scene.edges[e];
        if edge.ring {
            continue;
        }
        for (t, way) in [(edge.t0, 1.0), (edge.t1, -1.0)] {
            if same_point(edge.curve.eval(t), v) == Mag::On {
                out.extend(heading(edge, t).map(|d| (e, d * way)));
            }
        }
    }
    out
}

/// The mean of the directions in which the edges of a face leave a point.
pub(super) fn lean(scene: &Scene<'_>, f: usize, v: Vec3) -> Option<Vec3> {
    let start = Vec3::new(0.0, 0.0, 0.0);
    let sum = |a: Vec3, (_, d): (usize, Vec3)| a + d;
    spokes(scene, f, v)
        .into_iter()
        .fold(start, sum)
        .normalized()
}
