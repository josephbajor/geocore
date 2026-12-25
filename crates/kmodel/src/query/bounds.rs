//! Tight axis-aligned bounding boxes.
//!
//! The extreme of a linear function `d·x` over a face is attained on its
//! boundary or at an interior critical point of the carrier, where the
//! normal is `±d`:
//!
//! * every edge contributes its exact extremes: line ends, and for a circle
//!   or ellipse arc `o + a cos t + b sin t` its ends and the critical
//!   parameters `atan2(d·b, d·a)` (and that plus `π`) inside its range; an
//!   arc of an intersection curve its certified extremes, found by branch
//!   and bound on its polynomial model and rounded outward;
//! * on a plane, a cylinder and a cone (whose faces never reach the apex)
//!   the critical set is empty or a union of rulings along which `d·x` is
//!   constant, so it meets the face only in segments ending on the face
//!   boundary: the edges already attain those values;
//! * a sphere has the two critical points `c ± R d`, a torus the four
//!   `o ± R e ± r d`, where `e` is the unit radial direction of `d` (any one
//!   when `d` is along the axis: the critical set is then the top and bottom
//!   circles, which either cross the boundary or lie wholly on one side).
//!
//! * a spline surface has isolated ones, found by branch and bound
//!   ([`super::descent`]) and located in its parameter plane, their values to
//!   `1e-10`.
//!
//! A critical point extends the box only when it lies on its face, decided
//! by the certified location of [`super::onface`]. A point whose location
//! cannot be certified lies within the guard band of the face boundary;
//! when its value is within the guard length of the box already certified
//! it is dropped (the boundary point next to it attains that value up to
//! the guard), otherwise the query is refused.

use super::descent::{Judge, Target, descend};
use super::onface::{Membership, locate};
use super::pieces::{Piece3, Pieces, Use, face_surface};
use super::skin::Skin;
use super::{QueryError, finite_frame};
use crate::brep::{Brep, BrepSurface};
use crate::geom::{Fr, Surface, norm_angle};
use kcore::math::atan2;
use kgeom::frame::Frame;
use kgeom::vec::{Point3, Vec3};

const PI: f64 = core::f64::consts::PI;

/// Guard length as a fraction of the model's extent.
pub const GUARD: f64 = 1e-9;

/// An axis-aligned box in the coordinates of some frame.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bounds {
    /// Smallest coordinates.
    pub min: Point3,
    /// Largest coordinates.
    pub max: Point3,
}

impl Bounds {
    /// Side lengths.
    pub fn extents(&self) -> Vec3 {
        self.max - self.min
    }

    /// Center of the box.
    pub fn center(&self) -> Point3 {
        (self.min + self.max) * 0.5
    }
}

/// The tight box of `b` in the world frame.
pub fn bounds(b: &Brep) -> Result<Bounds, QueryError> {
    bounds_in(b, &Frame::world())
}

/// The tight box of `b` in the coordinates of `frame`.
pub fn bounds_in(b: &Brep, frame: &Frame) -> Result<Bounds, QueryError> {
    tight(&Pieces::of(b), &finite_frame(frame)?)
}

/// The tight box of prepared edges' form in the coordinates of `fr`.
pub(super) fn tight(pieces: &Pieces<'_>, fr: &Fr) -> Result<Bounds, QueryError> {
    let b = pieces.brep();
    let axes = [fr.x, fr.y, fr.z];
    let (mut lo, mut hi) = edge_bounds(b, pieces, fr)?;
    let reach = lo
        .iter()
        .chain(&hi)
        .fold(0.0_f64, |m, v| m.max(v.abs()))
        .max(closed_reach(b, fr)?);
    let guard = GUARD * (1.0 + reach);
    for (k, axis) in axes.iter().enumerate() {
        // `+d` for the maximum, `-d` for the minimum.
        hi[k] = extend(b, pieces, *axis, fr.o, hi[k], guard)?;
        lo[k] = -extend(b, pieces, -*axis, fr.o, -lo[k], guard)?;
    }
    Ok(Bounds {
        min: Vec3::from_array(lo),
        max: Vec3::from_array(hi),
    })
}

/// A box containing `b` in the coordinates of `fr` that needs no point
/// location: the edges' exact box joined with the whole boxes of sphere and
/// torus carriers.
pub(crate) fn loose_bounds_in(b: &Brep, fr: &Fr) -> Result<Bounds, QueryError> {
    loose(&Pieces::of(b), fr)
}

/// [`loose_bounds_in`] of prepared edges' form.
pub(super) fn loose(pieces: &Pieces<'_>, fr: &Fr) -> Result<Bounds, QueryError> {
    let b = pieces.brep();
    let (mut lo, mut hi) = edge_bounds(b, pieces, fr)?;
    let axes = [fr.x, fr.y, fr.z];
    for face in 0..b.faces.len() {
        let (surface, _) = face_surface(b, face)?;
        if let BrepSurface::Spline(handle) = surface {
            // Control points enclose the surface.
            let s = b.splines.surface(handle);
            let s = s.ok_or(QueryError::InvalidForm { face })?;
            for p in s.nurbs().points() {
                let p = fr.local(*p).to_array();
                for k in 0..3 {
                    lo[k] = lo[k].min(p[k]);
                    hi[k] = hi[k].max(p[k]);
                }
            }
            continue;
        }
        let s = Surface::of(&surface).ok_or(QueryError::InvalidForm { face })?;
        let (f, reach) = match s {
            Surface::Sphere(f, r) => (f, [r; 3]),
            Surface::Torus(f, big, small) => (
                f,
                axes.map(|d| {
                    let along = d.dot(f.z);
                    big * (1.0 - along * along).max(0.0).sqrt() + small
                }),
            ),
            _ => continue,
        };
        let centre = fr.local(f.o).to_array();
        for k in 0..3 {
            lo[k] = lo[k].min(centre[k] - reach[k]);
            hi[k] = hi[k].max(centre[k] + reach[k]);
        }
    }
    Ok(Bounds {
        min: Vec3::from_array(lo),
        max: Vec3::from_array(hi),
    })
}

/// Exact box of every edge used by a face, in frame coordinates; faces
/// without edges (whole spheres and tori) contribute their centres so that
/// the box is never empty.
fn edge_bounds(b: &Brep, pieces: &Pieces<'_>, fr: &Fr) -> Result<([f64; 3], [f64; 3]), QueryError> {
    if b.faces.is_empty() {
        return Err(QueryError::Empty);
    }
    let mut used = vec![false; b.edges.len()];
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    let add = |p: Vec3, lo: &mut [f64; 3], hi: &mut [f64; 3]| {
        let l = fr.local(p).to_array();
        for k in 0..3 {
            lo[k] = lo[k].min(l[k]);
            hi[k] = hi[k].max(l[k]);
        }
    };
    for (face, f) in b.faces.iter().enumerate() {
        let (surface, _) = face_surface(b, face)?;
        if f.loops.is_empty() {
            let inner = match surface {
                BrepSurface::Spline(handle) => b.splines.surface(handle).map(|s| {
                    let [u, v] = s.domain();
                    s.eval([u.0.midpoint(u.1), v.0.midpoint(v.1)])
                }),
                _ => Surface::of(&surface).map(|s| s.frame().o),
            };
            let inner = inner.ok_or(QueryError::InvalidForm { face })?;
            add(inner, &mut lo, &mut hi);
        }
        for u in f.loops.iter().flat_map(|lp| &lp.uses) {
            let index = u.edge.0;
            if used.get(index).copied().unwrap_or(true) {
                if index >= used.len() {
                    return Err(QueryError::InvalidForm { face });
                }
                continue;
            }
            used[index] = true;
            let edge = pieces.edge(index, face)?;
            for k in 0..3 {
                let axis = [fr.x, fr.y, fr.z][k];
                let (min, max) = edge_extremes(&edge, axis);
                let (min, max) = (min - fr.o.dot(axis), max - fr.o.dot(axis));
                lo[k] = lo[k].min(min);
                hi[k] = hi[k].max(max);
            }
        }
    }
    if lo.iter().chain(&hi).all(|v| v.is_finite()) {
        Ok((lo, hi))
    } else {
        Err(QueryError::InvalidForm { face: 0 })
    }
}

/// Exact `(min, max)` of `d·x` over an edge; on an intersection curve
/// certified bounds of them, outward by rounding.
pub(crate) fn edge_extremes(edge: &Use, d: Vec3) -> (f64, f64) {
    let (t0, t1) = edge.range;
    let mut min = f64::INFINITY;
    let mut max = f64::NEG_INFINITY;
    let mut take = |value: f64| {
        min = min.min(value);
        max = max.max(value);
    };
    match edge.piece {
        Piece3::Section(ref m) => return m.extremes(d),
        Piece3::Line { .. } => {
            take(d.dot(edge.piece.eval(t0)));
            take(d.dot(edge.piece.eval(t1)));
        }
        Piece3::Conic { o, a, b } => {
            let (alpha, beta) = (d.dot(a), d.dot(b));
            let amplitude = (alpha * alpha + beta * beta).sqrt();
            let peak = atan2(beta, alpha);
            for (critical, value) in [(peak, amplitude), (peak + PI, -amplitude)] {
                if edge.ring || t0 + norm_angle(critical - t0) <= t1 {
                    take(d.dot(o) + value);
                }
            }
            if !edge.ring {
                take(d.dot(edge.piece.eval(t0)));
                take(d.dot(edge.piece.eval(t1)));
            }
        }
    }
    (min, max)
}

/// Largest distance from the frame origin of a sphere, torus or spline
/// carrier.
fn closed_reach(b: &Brep, fr: &Fr) -> Result<f64, QueryError> {
    let mut reach = 0.0_f64;
    for face in 0..b.faces.len() {
        let (surface, _) = face_surface(b, face)?;
        if let BrepSurface::Spline(handle) = surface {
            let s = b.splines.surface(handle);
            reach = reach.max(s.map_or(0.0, |s| s.reach()) + fr.o.norm());
            continue;
        }
        let s = Surface::of(&surface).ok_or(QueryError::InvalidForm { face })?;
        reach = reach.max(match s {
            Surface::Sphere(f, r) => f.o.dist(fr.o) + r,
            Surface::Torus(f, big, small) => f.o.dist(fr.o) + big + small,
            _ => 0.0,
        });
    }
    Ok(reach)
}

/// Interior critical points of `d·x` on a face's carrier.
pub(crate) fn critical_points(s: &Surface, d: Vec3) -> Vec<Vec3> {
    match *s {
        Surface::Sphere(f, r) => vec![f.o + d * r, f.o - d * r],
        Surface::Torus(f, big, small) => {
            let radial = f.x * d.dot(f.x) + f.y * d.dot(f.y);
            let e = radial.normalized().unwrap_or(f.x);
            let e = if e.norm() > 0.5 { e } else { f.x };
            let mut out = Vec::new();
            for along in [1.0, -1.0] {
                for across in [1.0, -1.0] {
                    out.push(f.o + e * (along * big) + d * (across * small));
                }
            }
            out
        }
        _ => Vec::new(),
    }
}

/// The search for a point of a spline face farther out than known.
struct Farther<'a> {
    skin: &'a Skin,
    /// Largest value certified.
    best: f64,
    guard: f64,
    /// A point near which there may be a larger one.
    unsure: Option<(f64, Vec3)>,
}

impl Judge for Farther<'_> {
    fn limit(&self) -> f64 {
        -self.best
    }

    fn offer(&mut self, x: [f64; 4], value: f64, _: f64) {
        if -value <= self.best {
            return;
        }
        let uv = [x[0], x[1]];
        match self.skin.member(uv) {
            Membership::In => self.best = -value,
            Membership::Out => {}
            Membership::Unknown if -value <= self.best + self.guard => {}
            Membership::Unknown => {
                let known = self.unsure.map_or(f64::NEG_INFINITY, |u| u.0);
                self.unsure = Some((known.max(-value), self.skin.surface().eval(uv)));
            }
        }
    }

    fn stuck(&mut self, low: f64, x: [f64; 4]) {
        let known = self.unsure.map_or(f64::NEG_INFINITY, |u| u.0);
        let at = self.skin.surface().eval([x[0], x[1]]);
        self.unsure = Some((known.max(-low), at));
    }
}

/// The largest `d·(x − o)` over the solid, given the value `current`
/// certified on the boundary edges.
fn extend(
    b: &Brep,
    pieces: &Pieces<'_>,
    d: Vec3,
    o: Vec3,
    mut current: f64,
    guard: f64,
) -> Result<f64, QueryError> {
    for face in 0..b.faces.len() {
        if !matches!(face_surface(b, face)?.0, BrepSurface::Spline(_)) {
            continue;
        }
        let skin = pieces.skin(face)?;
        let level = d.dot(o);
        let mut farther = Farther {
            skin: &skin,
            best: current + level,
            guard,
            unsure: None,
        };
        descend(&skin, &Target::Height(d), &mut farther);
        if let Some((value, at)) = farther.unsure
            && value > farther.best + guard
        {
            return Err(QueryError::Ambiguous {
                what: "critical point near a face boundary",
                at: at.to_array(),
            });
        }
        current = current.max(farther.best - level);
    }
    // Candidates beyond the edges, largest first.
    let mut candidates: Vec<(f64, usize, Vec3)> = Vec::new();
    for face in 0..b.faces.len() {
        let (surface, _) = face_surface(b, face)?;
        let Some(s) = Surface::of(&surface) else {
            continue;
        };
        for p in critical_points(&s, d) {
            let value = d.dot(p - o);
            if value > current {
                candidates.push((value, face, p));
            }
        }
    }
    candidates.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    let mut loops_cache: Vec<Option<Vec<Vec<Use>>>> = vec![None; b.faces.len()];
    for (value, face, p) in candidates {
        if value <= current {
            break;
        }
        let (surface, sign) = face_surface(b, face)?;
        let s = Surface::of(&surface).ok_or(QueryError::InvalidForm { face })?;
        if loops_cache[face].is_none() {
            loops_cache[face] = Some(pieces.loops(face)?);
        }
        let loops = loops_cache[face].as_deref().unwrap_or(&[]);
        match locate(&s, sign, loops, p, guard) {
            Membership::In => return Ok(value),
            Membership::Out => {}
            Membership::Unknown if value <= current + guard => {}
            Membership::Unknown => {
                return Err(QueryError::Ambiguous {
                    what: "critical point near a face boundary",
                    at: p.to_array(),
                });
            }
        }
    }
    Ok(current)
}
