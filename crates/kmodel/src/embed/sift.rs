//! Two faces decided by subdivision, for carriers whose intersection is not
//! available.
//!
//! One face's carrier is parametrized and split into cells. A cell holds no
//! common point of the two faces, and is dropped, when it is certified
//!
//! * off the other carrier: the signed distance to it, a function with unit
//!   gradient and bounded curvature, keeps its sign beyond `EPS_OFF` over
//!   the cell (value at the centre, exact first-order terms, bounds on the
//!   second-order ones);
//! * outside its own face: no edge of the face comes near the cell and the
//!   centre lies outside; or
//! * outside the other face: no edge of that face comes near the patch of
//!   its carrier the cell can reach, and the patch's centre lies outside.
//!
//! Where the faces share an edge or vertex no cell around it is ever off
//! the other face. There a cell is dropped when a plane through the shared
//! part keeps the two faces apart near the cell (see [`Site::keeps`]), or
//! when the carriers meet at an angle along a shared edge and therefore
//! nowhere else near it (see [`Sift::only_edge`]).
//!
//! What is left is split; when nothing is, the faces have no common point.
//! From the centre of a cell that is left a common point of the carriers is
//! sought by Newton steps; one certified on both carriers and inside both
//! faces is a violation, if they cross there by more than the guard band.
//! Faces a positive distance apart, and faces that cross, are both decided
//! after finitely many cells: the work grows with the logarithm of the gap
//! at an isolated nearest point, and with its inverse square root along a
//! nearest curve. Not decided: faces that continue each other tangentially
//! across a shared edge that no plane runs along.
//!
//! Every carrier enters through three facts only: its points, a curvature
//! bound of its distance function, and the size of its patches. No pair of
//! classes is treated apart.

use kgeom::vec::Vec3;

use super::apart::beyond;
use super::scene::{Bx, Face, Scene, clip};
use super::site::{Place, Site, Stock, WIDE, lean, near};
use super::track::Track;
use super::{Unsure, ViolationKind};
use crate::boolean::locate::Loc;
use crate::geom::{Fr, Surface, TAU};
use crate::numeric::{EPS_OFF, EPS_ON, Mag, Side, iabs, mag, side};

/// Most cells examined for one pair of faces.
const MAX_CELLS: usize = 400_000;
/// Newton steps toward a common point of the carriers.
const STEPS: usize = 8;

/// A carrier under parameters `(u, s)`: Cartesian on a plane; elsewhere the
/// angle about the axis and the arc length along the meridian.
struct Host {
    fr: Fr,
    meridian: Option<Meridian>,
}

/// The curve turned about the axis, as `(radius, height)`.
enum Meridian {
    /// `(r + s sin, s cos)`.
    Ruling { r: f64, sin: f64, cos: f64 },
    /// `(big + small cos(s / small), small sin(s / small))`.
    Circle { big: f64, small: f64 },
}

/// A carrier point with its derivatives in both parameters.
struct Jet {
    p: Vec3,
    du: Vec3,
    /// Of unit length.
    ds: Vec3,
}

impl Host {
    fn new(surf: &Surface) -> Host {
        let meridian = match *surf {
            Surface::Plane(_) => None,
            Surface::Cyl(_, r) => Some(Meridian::Ruling {
                r,
                sin: 0.0,
                cos: 1.0,
            }),
            Surface::Cone(c) => Some(Meridian::Ruling {
                r: c.r,
                sin: c.sa,
                cos: c.ca,
            }),
            Surface::Sphere(_, small) => Some(Meridian::Circle { big: 0.0, small }),
            Surface::Torus(_, big, small) => Some(Meridian::Circle { big, small }),
        };
        Host {
            fr: *surf.frame(),
            meridian,
        }
    }

    /// Centre and half-widths of the parameters covering a face.
    fn domain(&self, face: &Face) -> ([f64; 2], [f64; 2]) {
        let span = |a: f64, b: f64| (0.5 * (a + b), 0.5 * (b - a) + EPS_OFF);
        let (lo, hi) = face.own;
        let (u, s) = match &self.meridian {
            None => (span(lo.x, hi.x), span(lo.y, hi.y)),
            Some(Meridian::Ruling { cos, .. }) => {
                ((0.5 * TAU, 0.5 * TAU), span(lo.z / cos, hi.z / cos))
            }
            // Half a meridian covers a sphere, a whole one a torus.
            Some(Meridian::Circle { big, small }) => {
                let half = if *big > 0.0 { 0.5 } else { 0.25 } * TAU * small;
                ((0.5 * TAU, 0.5 * TAU), (0.0, half))
            }
        };
        ([u.0, s.0], [u.1, s.1])
    }

    fn at(&self, [u, s]: [f64; 2]) -> Jet {
        let fr = &self.fr;
        let (rho, h, slope, rise) = match self.meridian {
            None => {
                return Jet {
                    p: fr.at(u, s, 0.0),
                    du: fr.x,
                    ds: fr.y,
                };
            }
            Some(Meridian::Ruling { r, sin, cos }) => (r + s * sin, s * cos, sin, cos),
            Some(Meridian::Circle { big, small }) => {
                let (y, x) = kcore::math::sincos(s / small);
                (big + small * x, small * y, -y, x)
            }
        };
        let (y, x) = kcore::math::sincos(u);
        let out = fr.x * x + fr.y * y;
        Jet {
            p: fr.o + out * rho + fr.z * h,
            du: (fr.y * x - fr.x * y) * rho,
            ds: out * slope + fr.z * rise,
        }
    }

    /// Largest curvature of the meridian or the parallels, away from the
    /// axis.
    fn curl(&self) -> f64 {
        match self.meridian {
            None => 0.0,
            Some(Meridian::Ruling { r, .. }) => 1.0 / r,
            Some(Meridian::Circle { small, .. }) => 1.0 / small,
        }
    }

    /// Bound of the distance between the carrier and its first-order
    /// expansion about a centre with `|du| = turn`, over the half-widths.
    fn bend(&self, turn: f64, [hu, hs]: [f64; 2]) -> f64 {
        match self.meridian {
            None => 0.0,
            Some(ref m) => {
                let curl = match m {
                    Meridian::Ruling { .. } => 0.0,
                    Meridian::Circle { small, .. } => 1.0 / small,
                };
                0.5 * (turn + hs) * hu * hu + hu * hs + 0.5 * curl * hs * hs
            }
        }
    }
}

/// A cell and what is known about it.
#[derive(Clone)]
struct Cell {
    mid: [f64; 2],
    half: [f64; 2],
    /// What is known of the two faces there.
    stock: [Stock; 2],
}

/// A plane through a shared edge or vertex.
struct Plane {
    /// The edge, or none for a vertex.
    edge: Option<usize>,
    at: Vec3,
    /// Points toward the parametrized face.
    n: Vec3,
    /// Per face: the whole of it lies on its side of the plane.
    held: [bool; 2],
}

struct Sift<'a> {
    scene: &'a Scene<'a>,
    /// The parametrized face and the other one.
    pair: [Site<'a>; 2],
    host: Host,
    world: Bx,
    /// Planes through shared edges and vertices.
    planes: Vec<Plane>,
    /// The shared edges, and the points of all shared vertices.
    edges: Vec<usize>,
    vertices: Vec<Vec3>,
    /// Rounding of positions.
    noise: f64,
}

/// Common points of the interiors of two faces whose edges are certified
/// clear of the other face but for the given shared vertices and edges.
pub(super) fn decide(
    scene: &Scene<'_>,
    (f, g): (usize, usize),
    world: Bx,
    vertices: &[Vec3],
    edges: &[usize],
) -> Result<Option<(ViolationKind, Vec3)>, Unsure> {
    let size = |x: usize| (scene.faces[x].bx.1 - scene.faces[x].bx.0).norm();
    let pair = if size(f) <= size(g) { [f, g] } else { [g, f] };
    let mut planes = planes(scene, pair, vertices, edges);
    // Of a face on one side of a plane as a whole nothing is left to decide
    // there: the other one is split.
    let held = |k: usize| planes.iter().any(|p| p.held[k]);
    let pair = if held(0) && !held(1) {
        for plane in &mut planes {
            plane.n = -plane.n;
            plane.held.reverse();
        }
        [pair[1], pair[0]]
    } else {
        pair
    };
    let bounds = pair.map(|x| {
        let (lo, hi) = scene.faces[x].bx;
        lo.norm().max(hi.norm()) + size(x)
    });
    let host = Host::new(scene.faces[pair[0]].surf()?);
    let (mid, half) = host.domain(&scene.faces[pair[0]]);
    let pair = [Site::new(scene, pair[0])?, Site::new(scene, pair[1])?];
    let sift = Sift {
        scene,
        pair,
        host,
        world,
        planes,
        edges: edges.to_vec(),
        vertices: vertices.to_vec(),
        noise: 64.0 * f64::EPSILON * bounds[0].max(bounds[1]),
    };
    let mut stack = vec![Cell {
        mid,
        half,
        stock: pair.map(|site| site.stock()),
    }];
    let mut count = 0;
    while let Some(mut cell) = stack.pop() {
        count += 1;
        if count > MAX_CELLS {
            return Err(Unsure::at(
                "distance between faces: too many cells",
                sift.host.at(cell.mid).p,
            ));
        }
        match sift.judge(&mut cell)? {
            Verdict::Clear => {}
            Verdict::Meet(kind, at) => return Ok(Some((kind, at))),
            Verdict::Split(axis) => {
                let step = 0.5 * cell.half[axis];
                cell.half[axis] = step;
                let mut other = cell.clone();
                cell.mid[axis] -= step;
                other.mid[axis] += step;
                stack.push(other);
                stack.push(cell);
            }
        }
    }
    Ok(None)
}

enum Verdict {
    Clear,
    Meet(ViolationKind, Vec3),
    Split(usize),
}

impl Sift<'_> {
    fn face(&self, k: usize) -> &Face {
        self.pair[k].face()
    }

    fn judge(&self, cell: &mut Cell) -> Result<Verdict, Unsure> {
        let other = self.pair[1].surf;
        let jet = self.host.at(cell.mid);
        let turn = jet.du.norm();
        let [hu, hs] = cell.half;
        let bend = self.host.bend(turn, cell.half);
        let reach = (turn * turn * hu * hu + hs * hs).sqrt() + bend + self.noise;
        // The cell lies in the ball of radius `reach`: off the common box of
        // the faces, in model axes or in the frame of either carrier?
        let off = |p: Vec3, b: Bx| clip((p, p), b, reach + EPS_OFF).is_none();
        if off(jet.p, self.world)
            || (0..2).any(|k| {
                let face = self.face(k);
                off(self.pair[k].surf.frame().local(jet.p), face.own)
            })
        {
            return Ok(Verdict::Clear);
        }
        let gap = other.signed_dist(jet.p);
        let low = iabs(gap).lo();
        let around = near(other, jet.p, reach);
        let slope = other.normal_at(jet.p);
        let mut sway = reach;
        if let Some(n) = &around {
            let first = slope.dot(jet.du).abs() * hu + slope.dot(jet.ds).abs() * hs;
            sway = sway.min(first + bend + 0.5 * n.curvature * reach * reach + self.noise);
        }
        if low > sway + EPS_OFF {
            return Ok(Verdict::Clear);
        }
        if self.pair[0].place(&mut cell.stock[0], jet.p, reach) == Place::Outside {
            return Ok(Verdict::Clear);
        }
        if let Some(n) = &around
            && self.pair[1].place(&mut cell.stock[1], other.project(jet.p), n.patch + reach)
                == Place::Outside
        {
            return Ok(Verdict::Clear);
        }
        if self.parted(cell, jet.p, reach) || self.only_edge(jet.p, reach) {
            return Ok(Verdict::Clear);
        }
        if let Some((at, p)) = self.common(cell.mid, reach) {
            return if self.crosses(at) {
                Ok(Verdict::Meet(ViolationKind::FacesMeet, p))
            } else {
                Err(Unsure::at("faces crossing by less than the guard band", p))
            };
        }
        if sway <= 0.25 * EPS_ON {
            // The gap is known here as well as it can be used.
            if mag(iabs(gap)) == Mag::On && self.in_both(jet.p) {
                return Ok(Verdict::Meet(ViolationKind::FacesTouch, jet.p));
            }
            return Err(Unsure::at("faces near each other", jet.p));
        }
        Ok(Verdict::Split(usize::from(hs > turn * hu)))
    }

    /// A point certified on both carriers and inside both faces, sought from
    /// `from` on no farther than a few times `reach`.
    fn common(&self, from: [f64; 2], reach: f64) -> Option<([f64; 2], Vec3)> {
        let other = self.pair[1].surf;
        let start = self.host.at(from).p;
        let mut at = from;
        for _ in 0..STEPS {
            let jet = self.host.at(at);
            if (jet.p - start).norm() > 4.0 * reach {
                return None;
            }
            let gap = other.signed_dist(jet.p);
            let mid = 0.5 * (gap.lo() + gap.hi());
            if mid.abs() <= 1e-3 * EPS_ON + self.noise {
                let on = mag(iabs(gap)) == Mag::On;
                return (on && self.in_both(jet.p)).then_some((at, jet.p));
            }
            let n = other.normal_at(jet.p);
            let turn = jet.du.norm();
            let (a, b) = (n.dot(jet.du) / turn, n.dot(jet.ds));
            let steep = a * a + b * b;
            // Carriers nearly parallel here: no crossing within reach.
            if turn <= 0.0 || mid.abs() > 8.0 * reach * steep.sqrt() {
                return None;
            }
            at[0] -= mid * a / (steep * turn);
            at[1] -= mid * b / steep;
        }
        None
    }

    /// Whether the carriers certainly cross at the common point with
    /// parameters `from`: walking up and down the gap from there, one runs
    /// beyond `EPS_OFF` on both sides of the other. The steps are those of
    /// descent under a curvature bound, so a shallow overlap is followed to
    /// its deepest point.
    fn crosses(&self, from: [f64; 2]) -> bool {
        let other = self.pair[1].surf;
        let size = |x: usize| {
            let (lo, hi) = self.face(x).bx;
            (hi - lo).norm()
        };
        let start = self.host.at(from).p;
        let curl = near(other, start, 0.0).map_or(0.0, |n| n.curvature)
            + self.host.curl()
            + 1.0 / size(0).min(size(1));
        let reaches = |way: f64, goal: Side| {
            let mut at = from;
            for _ in 0..STEPS {
                let jet = self.host.at(at);
                let n = other.normal_at(jet.p);
                let turn = jet.du.norm();
                if turn <= 0.0 {
                    return false;
                }
                at[0] += way * n.dot(jet.du) / (curl * turn * turn);
                at[1] += way * n.dot(jet.ds) / curl;
                if side(other.signed_dist(self.host.at(at).p)) == goal {
                    return true;
                }
            }
            false
        };
        reaches(1.0, Side::Pos) && reaches(-1.0, Side::Neg)
    }

    /// Whether some plane through shared topology keeps the faces apart
    /// within `reach` of the cell's centre `c`. A common point of the two
    /// interiors would lie in the plane, where a face that [`Site::keeps`]
    /// shows above it has no interior points: it would run on beyond it.
    fn parted(&self, cell: &Cell, c: Vec3, reach: f64) -> bool {
        self.planes.iter().any(|plane| {
            let keeps = |k: usize| {
                let n = if k == 0 { plane.n } else { -plane.n };
                self.pair[k].keeps(&cell.stock[k], c, reach, plane.at, n)
            };
            let near = || match plane.edge {
                Some(e) => !self.scene.edges[e].clears(c, WIDE * reach),
                None => (c - plane.at).norm() <= WIDE * reach,
            };
            match plane.held {
                [_, true] => keeps(0),
                [true, _] => keeps(1),
                _ => near() && keeps(0) && keeps(1),
            }
        })
    }

    /// Whether the interiors of the faces certainly have no common point
    /// within `reach` of `c`, because the carriers meet there only in a
    /// shared edge or its continuation.
    ///
    /// Let `f` and `g` be the signed distances to the carriers and `d` the
    /// direction of the edge near `c`. If the gradients of `f` and `g`, unit
    /// normals, turn so little over a ball that the determinant of any two of
    /// them with `d` stays positive, the map `x -> (f, g, d·x)` is one to one
    /// on the ball: at every height along `d` the carriers have at most one
    /// common point there, and the common points form one curve that never
    /// turns back. The ball is chosen so large that the edge crosses all
    /// heights met within `reach` before it leaves the ball; all common
    /// points are then on the edge. Beyond an end of the edge they are on its
    /// continuation, a piece of the carriers' intersection that leaves both
    /// faces or none (see [`super`]): one of its points decides.
    fn only_edge(&self, c: Vec3, reach: f64) -> bool {
        let surfs = [0, 1].map(|k| self.pair[k].surf);
        self.edges.iter().any(|&e| {
            let edge = &self.scene.edges[e];
            if clip((c, c), edge.bx, reach).is_none() || edge.clears(c, 2.0 * reach) {
                return false;
            }
            let t = edge.foot(c);
            let (q, Some(d)) = (edge.eval(t), edge.heading(t)) else {
                return false;
            };
            if (q - c).norm() > 2.5 * reach {
                return false;
            }
            let [m, n] = surfs.map(|s| s.normal_at(q));
            let angle = m.cross(n).dot(d).abs();
            if angle < 1e-3 {
                return false;
            }
            // Heights up to `3.5 reach` away from the foot, at a rate of at
            // least half the determinant.
            let ball = reach * (2.5 + 2.0 * 3.5 / angle);
            let [Some(a), Some(b)] = surfs.map(|s| near(s, c, ball)) else {
                return false;
            };
            let turn = |x: f64| x * (ball + 2.5 * reach);
            let (a, b) = (turn(a.curvature), turn(b.curvature));
            if a + b + a * b > 0.499 * angle {
                return false;
            }
            let Some(ends) = edge.verts else { return true };
            let (v, w) = (self.scene.points[ends[0]], self.scene.points[ends[1]]);
            // No other shared vertex may end the continuation in the ball.
            let foreign = |p: &Vec3| {
                (*p - c).norm() <= ball + EPS_OFF && (*p - v).norm() > 0.0 && (*p - w).norm() > 0.0
            };
            // The continuation from an end, the way `d` or against it,
            // followed so far that it cannot have left the ball.
            let passed = |p: Vec3, way: f64| {
                let beyond = reach + (c - p).dot(d) * way;
                let room = (ball - (p - c).norm()) * 0.5 * angle / 1.5;
                beyond <= 0.0 || self.leaves_beyond(p, d * (way * room))
            };
            // The edge may end in the ball: near the foot it runs along `d`.
            let near_end = |p: Vec3| (p - c).norm() <= ball + EPS_OFF;
            match (near_end(v), near_end(w)) {
                (false, false) => true,
                _ if self.vertices.iter().any(foreign) => false,
                (true, false) => passed(v, -1.0),
                (false, true) => passed(w, 1.0),
                (true, true) => passed(v, -1.0) && passed(w, 1.0),
            }
        })
    }

    /// Whether the intersection of the carriers, continued from the end `p`
    /// of a shared edge by `step`, is outside one of the faces.
    fn leaves_beyond(&self, p: Vec3, step: Vec3) -> bool {
        let surfs = [0, 1].map(|k| self.pair[k].surf);
        let mut x = p + step;
        for _ in 0..STEPS {
            let [f, g] = surfs.map(|s| {
                let d = s.signed_dist(x);
                0.5 * (d.lo() + d.hi())
            });
            let [m, n] = surfs.map(|s| s.normal_at(x));
            // The least step to both tangent planes.
            let k = m.dot(n);
            let det = 1.0 - k * k;
            if det < 1e-8 {
                return false;
            }
            x = x - m * ((f - k * g) / det) - n * ((g - k * f) / det);
        }
        // On the continuation itself, not on some other common point.
        let stays = (x - p).dot(step) > 0.5 * step.norm_sq()
            && (x - p - step).norm() <= 0.5 * step.norm()
            && surfs.iter().all(|s| mag(iabs(s.signed_dist(x))) == Mag::On);
        let out = |k: usize| {
            let index = self.pair[k].index;
            matches!(self.scene.locate(index, x), Ok(Loc::Outside))
        };
        stays && (out(0) || out(1))
    }

    fn in_both(&self, p: Vec3) -> bool {
        self.pair.iter().all(|site| site.holds(p))
    }
}

/// The planes tried around shared topology: that of a shared conic edge;
/// along a shared line, and at a shared vertex, the one across the
/// difference of the directions in which the two faces leave.
fn planes(scene: &Scene<'_>, pair: [usize; 2], vertices: &[Vec3], edges: &[usize]) -> Vec<Plane> {
    // Direction from the edge into the face, at the middle of the edge.
    let inward = |f: usize, e: usize| {
        let edge = &scene.edges[e];
        let p = edge.mid();
        let along = edge.heading(0.5 * (edge.t0 + edge.t1))?;
        let face = &scene.faces[f];
        let across = face.surf().ok()?.normal_at(p).cross(along).normalized()?;
        Some(if scene.runs_along(f, e) == face.forward {
            across
        } else {
            across * -1.0
        })
    };
    let mut out = Vec::new();
    let mut add = |edge: Option<usize>, at: Vec3, n: Option<Vec3>| {
        let Some(n) = n else { return };
        let held = [(pair[0], n), (pair[1], -n)].map(|(x, n)| beyond(scene, x, at, n));
        out.push(Plane { edge, at, n, held });
    };
    for &e in edges {
        let (Some(a), Some(b)) = (inward(pair[0], e), inward(pair[1], e)) else {
            continue;
        };
        let n = match (&scene.edges[e].curve, scene.edges[e].plane()) {
            (Track::Section(_), _) => continue,
            (_, None) => (a - b).normalized(),
            (_, Some(z)) => Some(if z.dot(a) >= 0.0 { z } else { -z }),
        };
        add(Some(e), scene.edges[e].mid(), n);
    }
    for &v in vertices {
        if let (Some(a), Some(b)) = (lean(scene, pair[0], v), lean(scene, pair[1], v)) {
            add(None, v, (a - b).normalized());
        }
    }
    out
}
