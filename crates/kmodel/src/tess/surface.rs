//! Charts of the carrier surfaces: evaluation, target sizes, and the
//! closed-form bounds that certify each triangle.
//!
//! # Chord bounds
//!
//! `d` is the largest distance from a point of a flat triangle to the
//! carrier; `e` the largest distance of its corners from their chart images
//! (rounding, or the modelling tolerance on a shared edge), which is added
//! to every bound since moving the corners by `e` moves each convex
//! combination by at most `e`.
//!
//! * **Plane**: `d <= e`.
//! * **Cylinder, cone** (half angle `a`, zero for a cylinder), corners at
//!   radii `p_i` within an arc of `w <= pi` about the axis: the triangle lies
//!   inside the solid cone, where the distance to the surface is
//!   `cos a (sum l_i p_i - |sum l_i p_i e(u_i)|)`. Projecting on the bisector
//!   of the arc bounds the norm below by `cos(w/2) sum l_i p_i`, so
//!   `d <= 2 cos a max(p_i) sin^2(w/4)`. The position along the rulings does
//!   not enter. For a cylinder the bound is attained.
//! * **Sphere** of radius `R`: the point of the triangle nearest the centre
//!   is at distance `sqrt(R^2 - m^2)`, `m` the radius of the smallest disc
//!   containing the triangle, so `d = R - sqrt(R^2 - m^2)`, and `m` is at
//!   most both the circumradius and the longest side over `sqrt 3`.
//! * **Torus** `(R, r)`, two bounds, the second using the first:
//!   1. With `p` the largest axial distance over the triangle's tube-angle
//!      interval, a chart step `(h, k)` has
//!      `|D^2S(h,k)| <= M (p h^2 + r k^2)`, `M = sqrt(1 + r/p)`. (Expand the
//!      square of `D^2S = -(p' h^2 + r cos v k^2) e - 2 r sin v h k e' -
//!      r sin v k^2 z`, `p' <= p`, and use `4XY <= (X+Y)^2` for `X = p h^2`,
//!      `Y = r k^2`.) Taylor's formula about a point `q` of the chart
//!      triangle gives `|sum l_i S(q_i) - S(q)| <= M/2 sum l_i |q_i - q|^2
//!      <= M m^2 / 2`, `m` the smallest-disc radius of the chart triangle
//!      measured in `(sqrt(p) u, sqrt(r) v)`.
//!   2. The distance `t` to the spine circle has, at axial distance `p` and
//!      tube angle `v`, the Hessian `(1/t) I'` on the plane across the
//!      tube's radius except for the value `cos v / p` in the direction `e'`
//!      about the axis. So `|w' D^2t w| <= |w|^2/T + (c - 1/T)(w.e')^2` with
//!      `T <= t` and `|cos v|/p <= c` over the triangle: bound 1 gives
//!      `t >= T = r - d1`, and `|cos v| = |p - R|/t` gives `c`. Over the
//!      triangle `e'` turns by at most `n = w/2 < 1` from its direction `e0`
//!      at the middle of the arc `w`; with `a = w.e0`,
//!      `(1-n) a^2 - n(1-n) |w|^2 <= (w.e')^2 <= (1+n) a^2 + n(1+n) |w|^2`.
//!      The left side serves `c <= 1/T`, the right side `c > 1/T` (the inner
//!      side of fat tori), and either way a fixed quadratic form `G(w)`
//!      dominates. `t - r` vanishes at the corners; Taylor's formula along
//!      the triangle gives `|t - r| <= sum l_i G(P_i - x) / 2 <= m^2 / 2`,
//!      `m` the smallest-disc radius in the metric `G`. Unlike the first,
//!      this bound knows that the torus is flat about its axis near
//!      `v = +-pi/2`.

use kcore::interval::Interval;
use kcore::math::{atan2, cos, sincos};
use kgeom::vec::Vec3;
use ktopo::entity::Sense;

use super::TessOptions;
use crate::brep::BrepSurface;
use crate::geom::Fr;
use crate::numeric::{IVec3, ipt, isqrt};
use crate::ssi::metric::Angle;

pub(super) const TAU: f64 = core::f64::consts::TAU;
const PI: f64 = core::f64::consts::PI;
/// Relative guard on bounds evaluated in plain arithmetic: far above the
/// accumulated rounding of their few well-conditioned operations.
const GUARD: f64 = 1.0 + 1.0e-12;
/// Fraction of the tolerance the target sizes aim at, leaving room for the
/// corner residuals added to each bound.
const AIM: f64 = 0.995;
/// Lattice pitch relative to that of the largest admissible right isosceles
/// triangle. Rows hold different numbers of points, so somewhere between
/// two rows an apex stands over the end of its base; square cells are the
/// largest for which that triangle is admissible too.
const FILL: f64 = 0.985;
/// Widest arc one segment or triangle may span about an axis.
pub(super) const WIDEST: f64 = TAU / 3.0;
/// Angle from a seam within which a point is on it, in radians.
const ON_SEAM: f64 = 1.0e-11;
/// Seam positions tried around a periodic direction.
const SEAMS: usize = 360;

/// Carrier class and dimensions.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Kind {
    /// Chart: frame coordinates.
    Plane,
    /// Chart: angle and height. A cylinder has `sin = 0`, `cos = 1`; a cone
    /// is framed so that the face lies where `radius + v sin > 0`.
    Cone { radius: f64, sin: f64, cos: f64 },
    /// Chart: stereographic projection from the frame's `+z` pole.
    Sphere { radius: f64 },
    /// Chart: angle about the axis and about the tube.
    Torus { major: f64, minor: f64 },
}

/// Limits every segment and triangle obeys besides the chord tolerance.
#[derive(Debug, Clone, Copy)]
pub(super) struct Limits {
    pub chord: f64,
    /// Largest angle between two corner normals.
    pub angle: f64,
    /// Largest edge length.
    pub length: f64,
}

impl Limits {
    pub fn of(options: &TessOptions) -> Limits {
        Limits {
            chord: options.chord_tol,
            angle: options.angle_tol.unwrap_or(PI),
            length: options.max_edge_len.unwrap_or(f64::INFINITY),
        }
    }
}

/// Which limit a triangle exceeds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Excess {
    /// Chord bound, corner normals, or facet orientation.
    Curvature,
    /// Edge length.
    Length,
}

/// A mesh point as a chart sees it.
#[derive(Debug, Clone, Copy)]
pub(super) struct Corner {
    pub p: Vec3,
    pub uv: [f64; 2],
}

/// A face's chart: `uv` are surface parameters, `xy` the scaled (and
/// possibly mirrored) coordinates triangulated, in which the face lies to
/// the left of its loops.
#[derive(Debug, Clone, Copy)]
pub(super) struct Chart {
    pub kind: Kind,
    fr: Fr,
    scale: [f64; 2],
    outward: f64,
    limits: Limits,
    /// Seam angle of each periodic direction.
    pub seams: [Option<f64>; 2],
    /// Largest arc of a triangle about the axis of a cylinder or cone.
    arc: f64,
    /// Target side: length on a sphere, tube angle on a torus.
    step: f64,
    /// Sphere: largest angle of the face from the chart centre.
    spread: f64,
}

/// `asin` on `[0, 1]`.
fn asin(x: f64) -> f64 {
    let x = x.clamp(0.0, 1.0);
    atan2(x, (1.0 - x * x).sqrt())
}

/// Largest arc whose sagitta on radius `r` is at most `chord`.
pub(super) fn arc_limit(r: f64, chord: f64) -> f64 {
    (4.0 * asin((chord / (2.0 * r)).sqrt())).min(WIDEST)
}

/// `angle` moved by whole turns to within half a turn of `near`.
fn lift(near: f64, angle: f64) -> f64 {
    angle + TAU * ((near - angle) / TAU).round()
}

fn gap(a: f64, b: f64) -> f64 {
    let d = (a - b).rem_euclid(TAU);
    d.min(TAU - d)
}

/// The seam angle farthest from the loops that do not wind in direction
/// `axis` and from the ends of edges.
fn seam(loops: &[Vec<[f64; 2]>], corners: &[[f64; 2]], axis: usize) -> f64 {
    let mut avoid: Vec<f64> = corners.iter().map(|uv| uv[axis]).collect();
    for samples in loops {
        let mut angle = samples.first().map_or(0.0, |uv| uv[axis]);
        let start = angle;
        for uv in samples.iter().chain(samples.first()) {
            angle = lift(angle, uv[axis]);
        }
        if (angle - start).abs() < PI {
            avoid.extend(samples.iter().map(|uv| uv[axis]));
        }
    }
    avoid.iter_mut().for_each(|a| *a = a.rem_euclid(TAU));
    avoid.sort_by(f64::total_cmp);
    avoid.dedup();
    let mut best = (-1.0, 0.0);
    for k in 0..SEAMS {
        let at = TAU * (k as f64 / SEAMS as f64);
        let after = avoid.partition_point(|a| *a < at);
        let clearance = if avoid.is_empty() {
            PI
        } else {
            let count = avoid.len();
            gap(avoid[after % count], at).min(gap(avoid[(after + count - 1) % count], at))
        };
        if clearance > best.0 + 1e-9 {
            best = (clearance, at);
        }
    }
    best.1
}

/// Class, dimensions and frame of a carrier.
fn carrier(surface: &BrepSurface) -> (Kind, Fr) {
    match surface {
        BrepSurface::Plane(plane) => (Kind::Plane, Fr::of(plane.frame())),
        BrepSurface::Cylinder(cylinder) => (
            Kind::Cone {
                radius: cylinder.radius(),
                sin: 0.0,
                cos: 1.0,
            },
            Fr::of(cylinder.frame()),
        ),
        BrepSurface::Cone(cone) => {
            let (sin, cos) = sincos(cone.half_angle());
            let radius = cone.radius();
            (Kind::Cone { radius, sin, cos }, Fr::of(cone.frame()))
        }
        BrepSurface::Sphere(sphere) => {
            let radius = sphere.radius();
            (Kind::Sphere { radius }, Fr::of(sphere.frame()))
        }
        BrepSurface::Torus(torus) => (
            Kind::Torus {
                major: torus.major_radius(),
                minor: torus.minor_radius(),
            },
            Fr::of(torus.frame()),
        ),
        // Such faces have a chart of their own, see `super::spline`.
        BrepSurface::Spline(_) => (Kind::Plane, Fr::of(&kgeom::frame::Frame::world())),
    }
}

/// The angles that are periodic parameters of a surface.
pub(super) fn angles_of(surface: &BrepSurface) -> [Option<Angle>; 2] {
    let (kind, fr) = carrier(surface);
    angles(&kind, &fr)
}

fn angles(kind: &Kind, fr: &Fr) -> [Option<Angle>; 2] {
    let (o, z) = (fr.o, fr.z);
    let longitude = Some(Angle::Longitude {
        o,
        x: fr.x,
        y: fr.y,
    });
    match *kind {
        Kind::Plane | Kind::Sphere { .. } => [None; 2],
        Kind::Cone { .. } => [longitude, None],
        Kind::Torus { major, .. } => [longitude, Some(Angle::Tube { o, z, major })],
    }
}

impl Chart {
    /// The chart of a face on `surface` bounded by densely sampled `loops`,
    /// with the positions of its vertices in `corners`. `None` when a
    /// sphere face leaves no pole to project from.
    pub fn new(
        surface: &BrepSurface,
        sense: Sense,
        loops: &[Vec<Vec3>],
        corners: &[Vec3],
        limits: Limits,
    ) -> Option<Chart> {
        let outward = if sense == Sense::Forward { 1.0 } else { -1.0 };
        let (kind, mut fr) = carrier(surface);
        if let (BrepSurface::Cone(cone), Some(p)) = (surface, loops.iter().flatten().next()) {
            let apex = cone.apex();
            if (*p - apex).dot(fr.z) < 0.0 {
                // Frame the double cone from the nappe the face lies on.
                fr = Fr {
                    o: apex + (apex - fr.o),
                    x: fr.x,
                    y: -fr.y,
                    z: -fr.z,
                };
            }
        }
        let mut chart = Chart {
            kind,
            fr,
            scale: [outward, 1.0],
            outward,
            limits,
            seams: [None; 2],
            arc: WIDEST,
            step: f64::INFINITY,
            spread: PI,
        };
        if let Kind::Sphere { radius } = kind {
            chart.step = sphere_step(radius, &limits);
            return if loops.is_empty() {
                Some(chart)
            } else {
                chart.choose_pole(loops)
            };
        }
        let images: Vec<Vec<[f64; 2]>> = loops
            .iter()
            .map(|l| l.iter().map(|p| chart.param(*p)).collect())
            .collect();
        let ends: Vec<[f64; 2]> = corners.iter().map(|p| chart.param(*p)).collect();
        match kind {
            Kind::Cone { radius, sin, cos } => {
                let heights = || images.iter().flatten().map(|uv| uv[1]);
                let low = heights().fold(f64::INFINITY, f64::min);
                let high = heights().fold(f64::NEG_INFINITY, f64::max);
                // The radius is affine along rulings, so its maximum is on
                // the boundary; samples miss it by far less than 1%.
                let widest = if sin > 0.0 {
                    1.01 * (radius + high * sin)
                } else {
                    radius
                };
                let bend = widest * cos;
                chart.arc = arc_limit(bend, AIM * limits.chord).min(limits.angle) * (1.0 - 1e-9);
                let along = limits.length.min(4.0 * (high - low)).max(f64::MIN_POSITIVE);
                // Rulings are straight: flatten the chart along them so
                // that the triangulation prefers narrow arcs.
                chart.scale = [outward * widest, (chart.arc * widest / along).min(1.0)];
                chart.seams[0] = Some(seam(&images, &ends, 0));
            }
            Kind::Torus { minor, .. } => {
                chart.step = (FILL * (4.0 * AIM * limits.chord / minor).sqrt())
                    .min(0.6 * limits.angle)
                    .min(0.7 * limits.length / minor)
                    .min(0.5 * WIDEST);
                // Make the widest cells square: where rows are denser than
                // that, triangles still join neighbouring rows.
                let widest = (0..64)
                    .map(|k| chart.pitch(TAU * f64::from(k) / 64.0))
                    .fold(0.0, f64::max);
                chart.scale = [outward * chart.step / widest, 1.0];
                chart.seams = [Some(seam(&images, &ends, 0)), Some(seam(&images, &ends, 1))];
            }
            Kind::Plane | Kind::Sphere { .. } => {}
        }
        Some(chart)
    }

    /// The two charts of a whole sphere, projected from opposite poles of
    /// its frame; the first covers the half about `+z`.
    pub fn halves(&self) -> [Chart; 2] {
        [-self.fr.z, self.fr.z].map(|pole| {
            let mut half = self.with_pole(pole, self.fr.x);
            half.spread = 0.5 * PI;
            half
        })
    }

    /// The periodic parameters as angles along a curve.
    pub fn angles(&self) -> [Option<Angle>; 2] {
        angles(&self.kind, &self.fr)
    }

    /// Whether the solid lies on the side of the natural normal.
    pub fn is_reversed(&self) -> bool {
        self.outward < 0.0
    }

    /// Point of the equator of a whole sphere's frame.
    pub fn equator(&self, angle: f64) -> Vec3 {
        match self.kind {
            Kind::Sphere { radius } => self.fr.o + self.fr.radial(angle) * radius,
            _ => self.fr.o,
        }
    }

    fn with_pole(&self, pole: Vec3, hint: Vec3) -> Chart {
        let x = (hint - pole * hint.dot(pole))
            .normalized()
            .unwrap_or(self.fr.x);
        let radius = match self.kind {
            Kind::Sphere { radius } => radius,
            _ => 1.0,
        };
        Chart {
            fr: Fr {
                o: self.fr.o,
                x,
                y: pole.cross(x),
                z: pole,
            },
            // The projection seen from outside reverses orientation.
            scale: [-self.outward * radius, radius],
            ..*self
        }
    }

    /// Project a sphere from the point farthest from the loops that is not
    /// on the face. The image of the face is then bounded, with the loops
    /// counter-clockwise in total; from a point of the face the total is
    /// negative, because the loops enclose the complement.
    fn choose_pole(&self, loops: &[Vec<Vec3>]) -> Option<Chart> {
        let unit = |p: &Vec3| (*p - self.fr.o).normalized();
        let mut poles = vec![self.fr.x, self.fr.y, self.fr.z];
        for sx in [-1.0, 1.0] {
            for sy in [-1.0, 1.0] {
                poles.extend((self.fr.x * sx + self.fr.y * sy + self.fr.z).normalized());
            }
        }
        for samples in loops {
            // Area normal and mean direction of the loop.
            let mut normal = Vec3::default();
            let mut mean = Vec3::default();
            for (k, p) in samples.iter().enumerate() {
                let q = samples[(k + 1) % samples.len()];
                normal += (*p - self.fr.o).cross(q - self.fr.o);
                mean += *p - self.fr.o;
            }
            poles.extend(normal.normalized());
            poles.extend(mean.normalized());
        }
        for k in 0..64 {
            let z = 1.0 - (2.0 * k as f64 + 1.0) / 128.0;
            let (s, c) = sincos(2.399_963_229_728_653 * k as f64);
            let r = (1.0 - z * z).sqrt();
            poles.push(self.fr.x * (r * c) + self.fr.y * (r * s) + self.fr.z * z);
        }
        let mut ranked: Vec<(f64, usize, Vec3)> = Vec::with_capacity(2 * poles.len());
        for pole in poles.iter().flat_map(|p| [*p, -*p]) {
            let nearest = loops
                .iter()
                .flatten()
                .filter_map(unit)
                .map(|q| q.dot(pole))
                .fold(-1.0, f64::max);
            ranked.push((nearest, ranked.len(), pole));
        }
        ranked.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        for (nearest, _, pole) in ranked {
            if nearest > 1.0 - 1e-9 {
                return None;
            }
            let hint = if pole.dot(self.fr.x).abs() < 0.6 {
                self.fr.x
            } else {
                self.fr.y
            };
            let mut chart = self.with_pole(pole, hint);
            let (mut total, mut size) = (0.0, 0.0);
            for samples in loops {
                let image: Vec<[f64; 2]> =
                    samples.iter().map(|p| chart.xy(chart.param(*p))).collect();
                for (k, a) in image.iter().enumerate() {
                    let b = image[(k + 1) % image.len()];
                    total += a[0] * b[1] - a[1] * b[0];
                    size += (a[0] * b[1]).abs() + (a[1] * b[0]).abs();
                }
            }
            if total > 1e-9 * size {
                let far = loops
                    .iter()
                    .flatten()
                    .filter_map(unit)
                    .map(|q| {
                        let c = -q.dot(pole);
                        atan2(q.cross(pole).norm(), c)
                    })
                    .fold(0.0, f64::max);
                chart.spread = far;
                return Some(chart);
            }
        }
        None
    }

    /// Principal surface parameters of a point on or near the surface.
    pub fn param(&self, p: Vec3) -> [f64; 2] {
        let l = self.fr.local(p);
        match self.kind {
            Kind::Plane => [l.x, l.y],
            Kind::Cone { cos, .. } => [atan2(l.y, l.x), l.z / cos],
            Kind::Sphere { .. } => {
                let away = l.norm() - l.z;
                // `|l| - z` without cancellation near the pole.
                let away = if l.z > 0.0 {
                    (l.x * l.x + l.y * l.y) / (l.norm() + l.z)
                } else {
                    away
                };
                [l.x / away, l.y / away]
            }
            Kind::Torus { major, .. } => {
                let rho = (l.x * l.x + l.y * l.y).sqrt();
                [atan2(l.y, l.x), atan2(l.z, rho - major)]
            }
        }
    }

    /// Surface point at parameters `uv`.
    pub fn eval(&self, uv: [f64; 2]) -> Vec3 {
        let [u, v] = uv;
        match self.kind {
            Kind::Plane => self.fr.at(u, v, 0.0),
            Kind::Cone { radius, sin, cos } => {
                self.fr.o + self.fr.radial(u) * (radius + v * sin) + self.fr.z * (v * cos)
            }
            Kind::Sphere { radius } => {
                let s = u * u + v * v;
                let k = radius / (s + 1.0);
                self.fr.at(2.0 * u * k, 2.0 * v * k, (s - 1.0) * k)
            }
            Kind::Torus { major, minor } => {
                let (s, c) = sincos(v);
                self.fr.o + self.fr.radial(u) * (major + minor * c) + self.fr.z * (minor * s)
            }
        }
    }

    /// Unit normal of the solid at a point of the surface.
    pub fn normal(&self, p: Vec3) -> Vec3 {
        let l = self.fr.local(p);
        let rho = (l.x * l.x + l.y * l.y).sqrt();
        let n = match self.kind {
            Kind::Plane => self.fr.z,
            Kind::Cone { sin, cos, .. } => {
                (self.fr.x * l.x + self.fr.y * l.y) * (cos / rho) - self.fr.z * sin
            }
            Kind::Sphere { .. } => p - self.fr.o,
            Kind::Torus { major, .. } => {
                let k = 1.0 - major / rho;
                self.fr.x * (l.x * k) + self.fr.y * (l.y * k) + self.fr.z * l.z
            }
        };
        n.normalized().unwrap_or_default() * self.outward
    }

    /// Triangulated coordinates of parameters `uv`.
    pub fn xy(&self, uv: [f64; 2]) -> [f64; 2] {
        [uv[0] * self.scale[0], uv[1] * self.scale[1]]
    }

    /// Parameters of triangulated coordinates `xy`.
    pub fn uv(&self, xy: [f64; 2]) -> [f64; 2] {
        [xy[0] / self.scale[0], xy[1] / self.scale[1]]
    }

    /// `next`'s parameters continued from `from` without a jump.
    pub fn follow(&self, from: [f64; 2], next: [f64; 2]) -> [f64; 2] {
        [0, 1].map(|k| {
            if self.seams[k].is_some() {
                lift(from[k], next[k])
            } else {
                next[k]
            }
        })
    }

    /// Whole turns of lifted parameter `value` past the seam of direction
    /// `axis`, and whether the point is on the seam. The decision uses only
    /// the value modulo a turn's rounding, far below [`ON_SEAM`].
    pub fn sheet(&self, axis: usize, value: f64) -> (i64, bool) {
        let Some(seam) = self.seams[axis] else {
            return (0, false);
        };
        let turns = (value - seam) / TAU;
        let near = turns.round();
        if (turns - near).abs() * TAU <= ON_SEAM {
            (near as i64, true)
        } else {
            (turns.floor() as i64, false)
        }
    }

    /// Largest arc about the axis of a torus cell at tube angle `v`: the one
    /// whose size in the metric `G` equals that of a cell's tube arc.
    fn pitch(&self, v: f64) -> f64 {
        let Kind::Torus { major, minor } = self.kind else {
            return self.arc;
        };
        let rho = Self::reach(major, minor, v - self.step, v + self.step);
        // `|cos|` over the neighbouring rows.
        let half = 0.5 * TAU;
        let across = Self::reach(0.0, 1.0, v - self.step, v + self.step);
        let opposite = Self::reach(0.0, 1.0, v + half - self.step, v + half + self.step);
        let inner =
            2.0 * major - Self::reach(major, minor, v + half - self.step, v + half + self.step);
        let c = (across / rho)
            .max(opposite / inner.max(1e-3 * minor))
            .max(0.0);
        let side = minor.sqrt() * self.step / rho;
        let mut arc = WIDEST;
        for _ in 0..24 {
            arc = (side / (c + 0.5 * (1.0 / minor - c).abs() * arc).sqrt()).min(WIDEST);
        }
        arc.min(0.6 * self.limits.angle)
            .min(0.7 * self.limits.length / rho)
    }

    /// Largest axial distance of a torus over tube angles `a..=b`.
    fn reach(major: f64, minor: f64, a: f64, b: f64) -> f64 {
        let (a, b) = (a.min(b), a.max(b));
        // Whether a multiple of a turn lies in the interval.
        let top = (b / TAU).floor() * TAU >= a - 1e-12;
        let c = if top { 1.0 } else { cos(a).max(cos(b)) };
        (major + minor * c) * GUARD
    }

    /// Size of a segment relative to what a triangle of this face can take:
    /// at most one is admissible.
    pub fn measure(&self, a: &Corner, b: &Corner) -> f64 {
        let (du, dv) = (b.uv[0] - a.uv[0], b.uv[1] - a.uv[1]);
        let curved = match self.kind {
            Kind::Plane => return (b.p - a.p).norm() / self.limits.length,
            Kind::Cone { .. } => du.abs() / self.arc,
            Kind::Sphere { .. } => (b.p - a.p).norm() / self.step,
            Kind::Torus { .. } => {
                let (h, k) = (du / self.pitch(0.5 * (a.uv[1] + b.uv[1])), dv / self.step);
                (h * h + k * k).sqrt()
            }
        };
        let (m, n) = (self.normal(a.p), self.normal(b.p));
        let turn = if self.limits.angle < PI {
            atan2(m.cross(n).norm(), m.dot(n)) / self.limits.angle
        } else {
            0.0
        };
        curved
            .max(turn)
            .max((b.p - a.p).norm() / self.limits.length)
    }

    /// Extent of an edge in the direction the chord bound depends on.
    pub fn bend(&self, a: &Corner, b: &Corner) -> f64 {
        match self.kind {
            Kind::Cone { .. } => (b.uv[0] - a.uv[0]).abs(),
            Kind::Torus { .. } => self.measure(a, b),
            Kind::Plane | Kind::Sphere { .. } => (b.p - a.p).norm_sq(),
        }
    }

    /// Certified upper bound of the distance from the flat triangle to the
    /// surface; see the module documentation.
    pub fn chord_bound(&self, t: &[Corner; 3]) -> f64 {
        let slack = 1e-15 * t.iter().map(|c| c.p.norm()).fold(0.0, f64::max);
        let off = |c: &Corner| (c.p - self.eval(c.uv)).norm() + slack;
        let e = t.iter().map(off).fold(0.0, f64::max);
        match self.kind {
            Kind::Plane => e,
            Kind::Cone { radius, sin, cos } => {
                let [a, b, c] = t.map(|c| c.uv[0]);
                let arc = a.max(b).max(c) - a.min(b).min(c) + 1e-15 * (a.abs() + b.abs());
                if arc > PI {
                    return f64::INFINITY;
                }
                let widest = t.iter().map(|c| radius + c.uv[1] * sin).fold(0.0, f64::max);
                let s = kcore::math::sin(0.25 * arc);
                2.0 * cos * widest * s * s * GUARD + e
            }
            Kind::Sphere { radius } => {
                let sag = |m2: f64| {
                    let rest = radius * radius - m2 * GUARD;
                    if rest <= 0.0 {
                        f64::INFINITY
                    } else {
                        m2 * GUARD * GUARD / (radius + rest.sqrt()) + e
                    }
                };
                let side = |i: usize, j: usize| (t[i].p - t[j].p).norm() + 2.0 * e;
                let longest = side(0, 1).max(side(1, 2)).max(side(2, 0));
                let quick = sag(longest * longest / 3.0);
                if quick <= self.limits.chord {
                    return quick;
                }
                let edge = |i: usize, j: usize| IVec3::diff(t[i].p, t[j].p);
                let (a, b, c) = (edge(1, 0), edge(2, 0), edge(2, 1));
                let area = a.cross(b).norm2();
                let round = disc_radius_sq(a.norm2(), b.norm2(), c.norm2(), area);
                let m = round.sqrt() + 2.0 * e;
                quick.min(sag(m * m))
            }
            Kind::Torus { major, minor } => {
                let first = Self::taylor_bound(major, minor, t);
                if first + e <= self.limits.chord {
                    return first + e;
                }
                first.min(self.spine_bound(major, minor, t, first, e)) + e
            }
        }
    }

    /// The first torus bound, without the corner residual.
    fn taylor_bound(major: f64, minor: f64, t: &[Corner; 3]) -> f64 {
        let v = t.map(|c| c.uv[1]);
        let low = v[0].min(v[1]).min(v[2]);
        let high = v[0].max(v[1]).max(v[2]);
        let rho = Self::reach(major, minor, low, high);
        let m = (1.0 + minor / rho).sqrt();
        let d = |i: usize, j: usize| [0, 1].map(|k| ipt(t[j].uv[k]) - ipt(t[i].uv[k]));
        let (a, b, c) = (d(0, 1), d(0, 2), d(1, 2));
        let norm = |w: &[Interval; 2]| w[0].square() * ipt(rho) + w[1].square() * ipt(minor);
        let cross = a[0] * b[1] - a[1] * b[0];
        let area = cross.square() * ipt(rho) * ipt(minor);
        0.5 * m * disc_radius_sq(norm(&a), norm(&b), norm(&c), area) * GUARD * GUARD
    }

    /// The second torus bound, given the first and the corner residual.
    fn spine_bound(&self, major: f64, minor: f64, t: &[Corner; 3], first: f64, e: f64) -> f64 {
        let tube = minor - (first + e) * GUARD;
        let [a, b, c] = t.map(|c| c.uv[0]);
        let (low, high) = (a.min(b).min(c), a.max(b).max(c));
        let arc = high - low + 1e-15 * (low.abs() + high.abs());
        // Negated so that undefined values are refused too.
        let usable = tube > 0.0 && arc <= 1.0;
        if !usable {
            return f64::INFINITY;
        }
        let half = 0.5 * arc;
        let rho = t.map(|c| {
            let l = self.fr.local(c.p);
            (l.x * l.x + l.y * l.y).sqrt()
        });
        let far = rho[0].max(rho[1]).max(rho[2]) * GUARD;
        let near = rho[0].min(rho[1]).min(rho[2]) * cos(half) / GUARD;
        let stiff = GUARD / tube;
        let bend = ((far - major).abs().max((near - major).abs()) + 1e-14 * far) * stiff / near;
        // `G(w) = whole |w|^2 + along (w.e0)^2`.
        let extra = bend * GUARD - stiff;
        let (whole, along) = if extra <= 0.0 {
            (stiff - extra * half, extra * (1.0 - half) / GUARD)
        } else {
            let turned = 1.0 + half;
            (stiff + extra * half * turned, extra * turned * GUARD)
        };
        let (s, c) = sincos(0.5 * (low + high));
        let about = IVec3::of(self.fr.y * c - self.fr.x * s);
        let (whole, along) = (ipt(whole * GUARD), ipt(along));
        let dot = |v: &IVec3, w: &IVec3| v.dot(*w) * whole + v.dot(about) * w.dot(about) * along;
        let (a, b) = (IVec3::diff(t[1].p, t[0].p), IVec3::diff(t[2].p, t[0].p));
        let c = IVec3::diff(t[2].p, t[1].p);
        let (aa, bb, cc, ab) = (dot(&a, &a), dot(&b, &b), dot(&c, &c), dot(&a, &b));
        // Gram's determinant: four times the squared area.
        let area = aa * bb - ab * ab;
        0.5 * disc_radius_sq(aa, bb, cc, area) * GUARD
    }

    /// The limit triangle `t` exceeds, if any.
    pub fn excess(&self, t: &[Corner; 3]) -> Option<Excess> {
        if !facing(t, &t.map(|c| self.normal(c.p))) {
            return Some(Excess::Curvature);
        }
        // Negated so that an undefined bound counts as exceeded.
        let within = self.chord_bound(t) <= self.limits.chord;
        if !within {
            return Some(Excess::Curvature);
        }
        if self.limits.angle < PI && self.kind != Kind::Plane {
            let n = t.map(|c| self.normal(c.p));
            let turned = |i: usize, j: usize| {
                atan2(n[i].cross(n[j]).norm(), n[i].dot(n[j])) > self.limits.angle
            };
            if turned(0, 1) || turned(1, 2) || turned(2, 0) {
                return Some(Excess::Curvature);
            }
        }
        let long = |i: usize, j: usize| (t[i].p - t[j].p).norm() > self.limits.length;
        (long(0, 1) || long(1, 2) || long(2, 0)).then_some(Excess::Length)
    }

    /// Rows of a lattice of near-square cells in the metric of the chord
    /// bound.
    pub fn lattice(&self) -> Lattice {
        match self.kind {
            Kind::Plane | Kind::Cone { .. } => Lattice::default(),
            Kind::Sphere { radius } => {
                let height = self.step / radius;
                Lattice {
                    rows: (self.spread / height).ceil() + 1.0,
                    height,
                }
            }
            Kind::Torus { .. } => {
                // An even number of rows, so that alternate rows can be
                // shifted and still close up.
                let rows = 2.0 * (0.5 * TAU / self.step).ceil();
                Lattice {
                    rows,
                    height: TAU / rows,
                }
            }
        }
    }

    /// Number of points of lattice row `row`.
    pub fn row_count(&self, lattice: &Lattice, row: usize) -> f64 {
        let at = row as f64 * lattice.height;
        match self.kind {
            Kind::Plane | Kind::Cone { .. } => 0.0,
            Kind::Sphere { radius } => {
                if row == 0 {
                    1.0
                } else {
                    (TAU * radius * kcore::math::sin(at.min(PI)) / self.step)
                        .ceil()
                        .max(3.0)
                }
            }
            Kind::Torus { .. } => (TAU / self.pitch(self.seams[1].unwrap_or(0.0) + at)).ceil(),
        }
    }

    /// Parameters of point `k` of lattice row `row` holding `count` points.
    pub fn row_point(&self, lattice: &Lattice, row: usize, count: f64, k: usize) -> [f64; 2] {
        let shift = if row % 2 == 1 { 0.5 } else { 0.0 };
        let turn = TAU * ((k as f64 + shift) / count);
        let at = row as f64 * lattice.height;
        match self.kind {
            Kind::Sphere { .. } => {
                let (s, c) = sincos(at);
                let r = s / (1.0 + c);
                let (s, c) = sincos(turn);
                [r * c, r * s]
            }
            _ => [
                self.seams[0].unwrap_or(0.0) + turn,
                self.seams[1].unwrap_or(0.0) + at,
            ],
        }
    }

    /// Half axes, in `xy`, of the ellipse about a lattice point that must be
    /// clear of the boundary.
    pub fn clearance(&self, uv: [f64; 2]) -> [f64; 2] {
        match self.kind {
            Kind::Sphere { .. } => {
                [0.5 * self.step * 0.5 * (1.0 + uv[0] * uv[0] + uv[1] * uv[1]); 2]
            }
            _ => [
                0.5 * self.pitch(uv[1]) * self.scale[0].abs(),
                0.5 * self.step * self.scale[1],
            ],
        }
    }
}

/// Target side length on a sphere.
fn sphere_step(radius: f64, limits: &Limits) -> f64 {
    let chord = (AIM * limits.chord).min(radius);
    let disc = (chord * (2.0 * radius - chord)).sqrt();
    (FILL * 2.0_f64.sqrt() * disc)
        .min(radius)
        .min(0.85 * 2.0 * radius * kcore::math::sin(0.5 * limits.angle))
        .min(0.85 * limits.length)
}

/// Upper bound of the squared radius of the smallest disc containing a
/// triangle, from enclosures of its squared sides and of four times its
/// squared area: the lesser of the circumradius and the longest side over
/// `sqrt 3`.
pub(super) fn disc_radius_sq(a: Interval, b: Interval, c: Interval, area: Interval) -> f64 {
    let quick = a.hi().max(b.hi()).max(c.hi()) / 3.0 * GUARD;
    let product = a * b * c;
    product
        .checked_div(area * ipt(4.0))
        .map_or(quick, |q| quick.min(q.hi()))
        .max(0.0)
}

/// Whether the facet normal of `t` has a certified positive component along
/// each of the corner normals.
pub(super) fn facing(t: &[Corner; 3], normals: &[Vec3; 3]) -> bool {
    facing_points(&t.map(|c| c.p), normals)
}

/// [`facing`] for the triangle's points.
pub(super) fn facing_points(t: &[Vec3; 3], normals: &[Vec3; 3]) -> bool {
    let (a, b) = (t[1] - t[0], t[2] - t[0]);
    let cross = a.cross(b);
    // Rounding of the differences and of the determinant.
    let size = t.iter().map(|p| p.norm()).fold(0.0, f64::max);
    let (la, lb) = (a.norm(), b.norm());
    let error = 1e-15 * (la * lb + size * (la + lb));
    if normals.iter().all(|n| cross.dot(*n) > 2.0 * error) {
        return true;
    }
    let exact = IVec3::diff(t[1], t[0]).cross(IVec3::diff(t[2], t[0]));
    // The normals themselves are rounded: ask for a margin above that.
    let margin = 1e-14 * isqrt(exact.norm2()).hi();
    normals
        .iter()
        .all(|n| exact.dot(IVec3::of(*n)).lo() > margin)
}

/// Row layout of a lattice.
#[derive(Debug, Clone, Copy, Default)]
pub(super) struct Lattice {
    /// Number of rows, possibly enormous for tiny tolerances.
    pub rows: f64,
    /// Angle between rows.
    pub height: f64,
}
