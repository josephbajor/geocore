//! Embedding of a face's boundary in its carrier.
//!
//! A substitution can carry one loop of a planar face through another — a
//! hole moved over the edge of its plate, a boss moved off its block —
//! while every edge and vertex stays well defined. Two necessary conditions
//! are checked on every planar face with a re-solved edge, in the face's
//! chart seen from outside:
//!
//! 1. **No crossing.** Two edges that share no vertex do not meet. Lines
//!    and circles are decided with the guarded contacts of
//!    [`super::section`]; a contact not certified clear of both edges'
//!    extents is refused.
//! 2. **Nesting.** Seen from a point of one loop, the others wind once in
//!    total around it when it is a hole and not at all when it is the outer
//!    boundary (its signed area tells which).
//!
//! With lines and circles the two together certify that the loops bound one
//! region. Elliptical edges take part in the second condition only, from
//! one point per edge, so an ellipse that grazes another edge between those
//! points is not detected; nor are two edges that share a vertex and meet
//! again.
//!
//! An edge on an intersection curve is held against the other edges of its
//! faces whatever their carrier ([`general_edges`]): both edges lie on the
//! face, so they cross exactly where the first meets the second's *other*
//! carrier on the second edge. Crossings of lines and conics on faces that
//! are not planar are not detected.

use kcore::math::{atan2, sincos};
use kgeom::surface::Plane;
use kgeom::vec::{Vec2, Vec3};

use super::carrier::{ambiguous, curve_eval, decide, project};
use super::section::{self, Meets, Shape};
use super::vertex::turn;
use super::{ResurfaceError, edge_users, sense_sign};
use crate::brep::{Brep, BrepCurve, BrepSurface, EdgeIx, EdgeSpan, EdgeUse, FaceIx};
use crate::numeric::{EPS_OFF, Side};
use crate::ssi::metric::{Angle, turning};
use crate::ssi::{SsiCurve, SsiError, query, reach};

const TAU: f64 = core::f64::consts::TAU;

/// The carrier of an edge in the chart.
// Short-lived values, one per edge use of a face.
#[allow(clippy::large_enum_variant)]
#[derive(Clone, Copy)]
enum Flat {
    /// `p + d t`.
    Line { p: Vec2, d: Vec2 },
    /// `c + x cos t + y sin t`, with `x`, `y` the scaled semi-axes.
    Conic { c: Vec2, x: Vec2, y: Vec2 },
    /// An intersection curve, with the chart's origin and axes.
    General {
        curve: SsiCurve,
        o: Vec3,
        x: Vec3,
        y: Vec3,
    },
}

/// One edge use in the chart, with its edge's parameter range.
struct Piece {
    flat: Flat,
    range: (f64, f64),
    ring: bool,
    forward: bool,
    /// End vertices (none for a ring).
    vertices: Option<[usize; 2]>,
    /// Whether the edge was solved again.
    changed: bool,
    /// Whether the carrier is a line or a circle.
    exact: bool,
}

impl Piece {
    fn eval(&self, t: f64) -> Vec2 {
        match self.flat {
            Flat::Line { p, d } => p + d * t,
            Flat::Conic { c, x, y } => {
                let (sin, cos) = sincos(t);
                c + x * cos + y * sin
            }
            Flat::General { curve, o, x, y } => {
                let p = curve.eval(t) - o;
                Vec2::new(p.dot(x), p.dot(y))
            }
        }
    }

    /// Start and end in the direction of the loop.
    fn ends(&self) -> (f64, f64) {
        if self.forward {
            self.range
        } else {
            (self.range.1, self.range.0)
        }
    }

    fn middle(&self) -> Vec2 {
        self.eval(0.5 * (self.range.0 + self.range.1))
    }

    /// Contribution to twice the enclosed area, `∫ P × dP`.
    fn area2(&self) -> f64 {
        let (s, e) = self.ends();
        let (from, to) = (self.eval(s), self.eval(e));
        match self.flat {
            Flat::Line { .. } => from.cross(to),
            Flat::Conic { c, x, y } => c.cross(to - from) + x.cross(y) * (e - s),
            Flat::General { curve, o, x, y } => {
                // Midpoint rule; only the sign of a loop's sum is read.
                let prep = curve.prepare();
                let steps = 128;
                let h = (e - s) / f64::from(steps);
                let each = |k: i32| {
                    let d = prep.derivs(s + h * (f64::from(k) + 0.5), 1).d;
                    let flat = |v: Vec3| Vec2::new(v.dot(x), v.dot(y));
                    flat(d[0] - o).cross(flat(d[1])) * h
                };
                (0..steps).map(each).sum()
            }
        }
    }

    /// The angle this piece subtends at `p`, signed counter-clockwise.
    fn angle(&self, p: Vec2) -> f64 {
        if let Flat::General { curve, o, x, y } = self.flat {
            let o = o + x * p.x + y * p.y;
            let turned = turning(&curve.prepare(), self.range, Angle::Longitude { o, x, y });
            let way = if self.forward { 1.0 } else { -1.0 };
            return turned.map_or(f64::NAN, |(angle, _)| way * angle);
        }
        let (s, e) = self.ends();
        let (from, to) = (self.eval(s) - p, self.eval(e) - p);
        let chord = atan2(from.cross(to), from.dot(to));
        let Flat::Conic { c, x, y } = self.flat else {
            return chord;
        };
        // The arc and its chord enclose a region on one side of the chord;
        // seen from inside it the two differ by a turn. A point on the
        // chord itself counts as outside.
        let q = p - c;
        let inside = {
            let (u, v) = (q.cross(y) / x.cross(y), x.cross(q) / x.cross(y));
            u * u + v * v < 1.0
        };
        let way = if x.cross(y) * (e - s) >= 0.0 {
            1.0
        } else {
            -1.0
        };
        if self.ring {
            return if inside { way * TAU } else { 0.0 };
        }
        if from.cross(to) * way >= 0.0 {
            way * chord.abs()
        } else {
            let turn = if inside { way * TAU } else { 0.0 };
            turn - way * chord.abs()
        }
    }

    /// Corners of a box around the piece.
    fn bounds(&self) -> (Vec2, Vec2) {
        let (mut lo, mut hi) = (self.eval(self.range.0), self.eval(self.range.0));
        let mut include = |p: Vec2| {
            lo = Vec2::new(lo.x.min(p.x), lo.y.min(p.y));
            hi = Vec2::new(hi.x.max(p.x), hi.y.max(p.y));
        };
        include(self.eval(self.range.1));
        if let Flat::Conic { x, y, .. } = self.flat {
            for extreme in [atan2(y.x, x.x), atan2(y.y, x.y)] {
                for t in [extreme, extreme + 0.5 * TAU] {
                    if self.ring || turn(t - self.range.0) <= self.range.1 - self.range.0 {
                        include(self.eval(t));
                    }
                }
            }
        }
        (lo, hi)
    }

    /// Whether a point of the carrier may lie on the edge: not certified
    /// beyond both ends.
    fn may_hold(&self, p: Vec2) -> bool {
        match self.flat {
            Flat::Line { p: o, d } => {
                let t = (p - o).dot(d);
                t >= self.range.0 - EPS_OFF && t <= self.range.1 + EPS_OFF
            }
            Flat::Conic { c, x, y } => {
                let q = p - c;
                let t = atan2(x.cross(q) / x.cross(y), q.cross(y) / x.cross(y));
                let slack = EPS_OFF / y.norm();
                self.ring
                    || turn(t - self.range.0 + slack) <= self.range.1 - self.range.0 + 2.0 * slack
            }
            // Never asked: such pieces are not `exact`.
            Flat::General { .. } => true,
        }
    }

    /// The carrier of an `exact` piece.
    fn shape(&self) -> Option<Shape> {
        match self.flat {
            Flat::Line { p, d } => Some(Shape::Line { p, d }),
            Flat::Conic { c, x, .. } => Some(Shape::Circle { c, r: x.norm() }),
            Flat::General { .. } => None,
        }
    }
}

/// Whether two pieces on lines or circles may meet.
fn may_meet(a: &Piece, b: &Piece, scale: f64, at: Vec3) -> Result<bool, ResurfaceError> {
    let ((alo, ahi), (blo, bhi)) = (a.bounds(), b.bounds());
    let gap = (blo.x - ahi.x)
        .max(alo.x - bhi.x)
        .max(blo.y - ahi.y)
        .max(alo.y - bhi.y);
    if decide(gap, scale) == Side::Pos {
        return Ok(false);
    }
    let (Some(one), Some(two)) = (a.shape(), b.shape()) else {
        return Ok(false);
    };
    Ok(match section::meet(one, two, scale, at)? {
        Meets::Points(points) => points
            .iter()
            .any(|c| a.may_hold(c.point) && b.may_hold(c.point)),
        // On one carrier two extents overlap where an end of one lies in
        // the other.
        Meets::Coincident => {
            let ends = |p: &Piece| [p.eval(p.range.0), p.eval(p.range.1)];
            ends(a).into_iter().any(|p| b.may_hold(p)) || ends(b).into_iter().any(|p| a.may_hold(p))
        }
    })
}

/// One edge use of a planar face in its chart, seen from outside.
fn piece(brep: &Brep, plane: &Plane, sign: f64, u: &EdgeUse, changed: bool) -> Piece {
    let frame = plane.frame();
    // `x`, and `y` turned over with the normal.
    let vector = |v: Vec3| Vec2::new(v.dot(frame.x()), v.dot(frame.y()) * sign);
    let point = |p: Vec3| vector(p - frame.origin());
    let edge = &brep.edges[u.edge.0];
    let curve = &brep.curves[edge.curve.0];
    let conic = |f: &kgeom::frame::Frame, a: f64, b: f64| Flat::Conic {
        c: point(f.origin()),
        x: vector(f.x()) * a,
        y: vector(f.y()) * b,
    };
    let flat = match curve {
        BrepCurve::Line(l) => Flat::Line {
            p: point(l.origin()),
            d: vector(l.dir()),
        },
        BrepCurve::Circle(c) => conic(c.frame(), c.radius(), c.radius()),
        BrepCurve::Ellipse(e) => conic(e.frame(), e.major_radius(), e.minor_radius()),
        BrepCurve::Intersection(c) => Flat::General {
            curve: *c,
            o: frame.origin(),
            x: frame.x(),
            y: frame.y() * sign,
        },
        // Refused by `refuse_splines` before any carrier moves; nothing is
        // decided from it.
        BrepCurve::Spline(_) => Flat::Line {
            p: Vec2::new(f64::NAN, f64::NAN),
            d: Vec2::new(f64::NAN, f64::NAN),
        },
    };
    let (range, vertices) = match edge.span {
        EdgeSpan::Bounded { range, vertices } => (range, Some(vertices.map(|v| v.0))),
        EdgeSpan::Ring => ((0.0, curve.period().unwrap_or(TAU)), None),
    };
    Piece {
        flat,
        range,
        ring: vertices.is_none(),
        forward: sense_sign(u.sense) > 0.0,
        vertices,
        changed,
        exact: matches!(curve, BrepCurve::Line(_) | BrepCurve::Circle(_)),
    }
}

/// How often the boundary of a planar face winds around a point of its
/// plane, seen from outside: 1 on the face, 0 off it. `None` for other
/// carriers, and where an edge's angle does not resolve. The point must lie
/// clear of every edge.
pub(super) fn winding(brep: &Brep, face: FaceIx, p: Vec3) -> Option<f64> {
    let record = &brep.faces[face.0];
    let BrepSurface::Plane(plane) = brep.surfaces[record.surface.0] else {
        return None;
    };
    let (frame, sign) = (plane.frame(), sense_sign(record.sense));
    let q = p - frame.origin();
    let q = Vec2::new(q.dot(frame.x()), q.dot(frame.y()) * sign);
    let uses = record.loops.iter().flat_map(|l| &l.uses);
    let mut angle = 0.0;
    for u in uses {
        angle += piece(brep, &plane, sign, u, false).angle(q);
    }
    angle.is_finite().then(|| (angle / TAU).round())
}

/// Check every planar face with a re-solved edge (`changed[e]`).
pub(super) fn planar_faces(
    brep: &Brep,
    changed: &[bool],
    scale: f64,
) -> Result<(), ResurfaceError> {
    for (index, face) in brep.faces.iter().enumerate() {
        let BrepSurface::Plane(plane) = brep.surfaces[face.surface.0] else {
            continue;
        };
        let uses = || face.loops.iter().flat_map(|l| &l.uses);
        if !uses().any(|u| changed[u.edge.0]) {
            continue;
        }
        let frame = plane.frame();
        let piece = |u: &EdgeUse| piece(brep, &plane, sense_sign(face.sense), u, changed[u.edge.0]);
        let loops: Vec<Vec<Piece>> = face
            .loops
            .iter()
            .map(|l| l.uses.iter().map(piece).collect())
            .collect();
        let crosses = ResurfaceError::BoundaryCrosses {
            face: FaceIx(index),
        };

        let pieces: Vec<&Piece> = loops.iter().flatten().collect();
        for (i, a) in pieces.iter().enumerate() {
            for b in &pieces[i + 1..] {
                let joined = match (a.vertices, b.vertices) {
                    (Some(a), Some(b)) => a.iter().any(|v| b.contains(v)),
                    _ => false,
                };
                if joined || !(a.changed || b.changed) || !(a.exact && b.exact) {
                    continue;
                }
                if may_meet(a, b, scale, frame.origin())? {
                    return Err(crosses);
                }
            }
        }
        if loops.len() < 2 {
            continue;
        }
        for (i, own) in loops.iter().enumerate() {
            let hole = own.iter().map(Piece::area2).sum::<f64>() < 0.0;
            for p in own.iter().map(Piece::middle) {
                let others = loops.iter().enumerate().filter(|&(j, _)| j != i);
                let turns = others
                    .flat_map(|(_, l)| l)
                    .map(|other| other.angle(p))
                    .sum::<f64>()
                    / TAU;
                if !turns.is_finite() {
                    return Err(ambiguous("nesting of a face's loops", frame.origin()));
                }
                if turns.round() != if hole { 1.0 } else { 0.0 } {
                    return Err(crosses);
                }
            }
        }
    }
    Ok(())
}

/// Whether point `p` of an edge's carrier lies on the edge, up to the guard
/// band.
fn holds(curve: &BrepCurve, span: &EdgeSpan, p: Vec3) -> bool {
    let t = project(curve, p);
    if curve_eval(curve, t).0.dist(p) > EPS_OFF {
        return false;
    }
    let EdgeSpan::Bounded { range, .. } = *span else {
        return true;
    };
    let ends = [range.0, range.1].map(|t| curve_eval(curve, t).0.dist(p));
    let t = match curve.period() {
        Some(period) => t + period * ((range.0 - t) / period).ceil(),
        None => t,
    };
    (range.0..=range.1).contains(&t) || ends.into_iter().any(|d| d <= EPS_OFF)
}

/// Check every edge on an intersection curve against the other edges of its
/// two faces, where either was solved again (`changed[e]`).
pub(super) fn general_edges(brep: &Brep, changed: &[bool]) -> Result<(), ResurfaceError> {
    let users = edge_users(brep);
    let surface = |f: FaceIx| &brep.surfaces[brep.faces[f.0].surface.0];
    let range = |e: EdgeIx| match brep.edges[e.0].span {
        EdgeSpan::Bounded { range, .. } => range,
        EdgeSpan::Ring => (
            0.0,
            brep.curves[brep.edges[e.0].curve.0].period().unwrap_or(TAU),
        ),
    };
    let general = |e: EdgeIx| match &brep.curves[brep.edges[e.0].curve.0] {
        BrepCurve::Intersection(curve) => Some(curve),
        _ => None,
    };
    let bounds = |e: EdgeIx| {
        let (lo, hi) = range(e);
        let whole = kgeom::param::ParamRange::new(lo, hi);
        use kgeom::curve::Curve;
        match &brep.curves[brep.edges[e.0].curve.0] {
            BrepCurve::Line(c) => Some(c.bounding_box(whole)).map(|b| (b.min, b.max)),
            BrepCurve::Circle(c) => Some(c.bounding_box(whole)).map(|b| (b.min, b.max)),
            BrepCurve::Ellipse(c) => Some(c.bounding_box(whole)).map(|b| (b.min, b.max)),
            BrepCurve::Intersection(c) => reach::coarse_box(c, lo, hi),
            BrepCurve::Spline(_) => None,
        }
    };
    for (index, face) in brep.faces.iter().enumerate() {
        let face_ix = FaceIx(index);
        let mut edges: Vec<EdgeIx> = face
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .map(|u| u.edge)
            .collect();
        edges.sort();
        edges.dedup();
        if !edges.iter().any(|&e| general(e).is_some()) {
            continue;
        }
        let boxes: Vec<_> = edges.iter().map(|&e| bounds(e)).collect();
        for (i, &one) in edges.iter().enumerate() {
            for (j, &two) in edges.iter().enumerate().skip(i + 1) {
                if !(changed[one.0] || changed[two.0]) {
                    continue;
                }
                let (e, g, curve) = match (general(one), general(two)) {
                    (Some(curve), _) => (one, two, curve),
                    (None, Some(curve)) => (two, one, curve),
                    (None, None) => continue,
                };
                let joined = match (brep.edges[e.0].span, brep.edges[g.0].span) {
                    (
                        EdgeSpan::Bounded { vertices: a, .. },
                        EdgeSpan::Bounded { vertices: b, .. },
                    ) => a.iter().any(|v| b.contains(v)),
                    _ => false,
                };
                let apart = match (&boxes[i], &boxes[j]) {
                    (Some(a), Some(b)) => {
                        let gap = |k: fn(Vec3) -> f64| (k(b.0) - k(a.1)).max(k(a.0) - k(b.1));
                        gap(|p| p.x).max(gap(|p| p.y)).max(gap(|p| p.z)) > EPS_OFF
                    }
                    _ => false,
                };
                let beyond = |e: EdgeIx| users[e.0].into_iter().find(|&f| f != face_ix);
                let (Some(over), Some(under)) = (beyond(g), beyond(e)) else {
                    continue;
                };
                // Meeting curves of one pair of carriers cross only at
                // their nodes.
                if joined
                    || apart
                    || surface(over) == surface(under)
                    || surface(over) == surface(face_ix)
                {
                    continue;
                }
                let (lo, hi) = range(e);
                let found = query::meet_surface(curve, lo, hi, surface(over)).map_err(|e| {
                    let near = match e {
                        SsiError::Ambiguous { near: Some(p), .. } => p,
                        _ => curve.eval(lo),
                    };
                    ambiguous("contact of two edges of one face", near)
                })?;
                let other = &brep.edges[g.0];
                let on = |p: Vec3| holds(&brep.curves[other.curve.0], &other.span, p);
                if found.iter().any(|m| on(m.point)) {
                    return Err(ResurfaceError::BoundaryCrosses { face: face_ix });
                }
            }
        }
    }
    Ok(())
}
