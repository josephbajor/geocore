//! Loops of a curved face bound one region.
//!
//! A loop can end up on the wrong side of another without crossing it: a
//! cross hole moved past the end of its shaft leaves its two rims on the
//! shaft's carrier, beyond the cap; two caps cut from one ball can come to
//! bound "one" face of two pieces. Every edge, vertex and winding is in
//! order then. What fails is read along one *section* of the face, the curve
//! its carrier has in common with a plane: a ruling of a cylinder or cone, a
//! tube circle of a torus or a circle around its axis, a great circle of a
//! sphere. Crossing after
//! crossing, a section enters a face and leaves it in turn.
//!
//! * On cylinders, cones and tori the section through a point of every loop
//!   must do so. A loop without other loops around its section, or on the far
//!   side of one, breaks the turn.
//! * On a sphere every loop has two sides, and the face is one piece exactly
//!   when each loop lies on the inner side of every other: between the last
//!   crossing with the one and the first with the other, a great circle
//!   through both runs inside.
//!
//! A section that grazes an edge or runs through a vertex says nothing and
//! the next sample is taken; when none is left the face is refused.

use kcore::math::atan2;
use kgeom::frame::Frame;
use kgeom::surface::Plane;
use kgeom::vec::Vec3;

use super::carrier::{ambiguous, curve_eval, distance, perp};
use super::{ResurfaceError, sense_sign};
use crate::brep::{Brep, BrepCurve, BrepSurface, EdgeSpan, FaceIx};
use crate::numeric::{ANGLE_DISTINCT, EPS_OFF};
use crate::ssi::query;

const TAU: f64 = core::f64::consts::TAU;

/// Where on an edge sections are tried, as fractions of its range.
const SAMPLES: [f64; 5] = [0.37, 0.71, 0.13, 0.55, 0.89];

/// A crossing of a section with the face's boundary.
struct Crossing {
    /// Position along the section.
    at: f64,
    /// Whether the section enters the face here.
    enters: bool,
    of: usize,
}

/// A plane section of a carrier with a coordinate along it.
struct Cut {
    plane: Plane,
    o: Vec3,
    /// The section's plane axes; for rulings `v` runs up and only the side
    /// of positive `u` counts.
    u: Vec3,
    v: Vec3,
    kind: Kind,
    /// Whether `o` is the apex all rulings run through.
    apex: bool,
}

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Ruling,
    Circle,
    /// A circle on one side of the axis: axis point and direction.
    Tube(Vec3, Vec3),
    /// A circle around the axis, on one side of the tube's spine: the
    /// spine's radius, and the side (`±1`).
    Round(f64, f64),
}

impl Cut {
    fn new(o: Vec3, u: Vec3, v: Vec3, kind: Kind) -> Option<Cut> {
        let plane = Plane::new(Frame::new(o, u.cross(v), u).ok()?);
        Some(Cut {
            plane,
            o,
            u,
            v,
            kind,
            apex: false,
        })
    }

    /// The section of a torus through `p` around its axis.
    fn around(surface: &BrepSurface, p: Vec3) -> Option<Cut> {
        let BrepSurface::Torus(t) = surface else {
            return None;
        };
        let (o, x, z) = (t.frame().origin(), t.frame().x(), t.frame().z());
        let out = perp(p - o, z).norm() - t.major_radius();
        let o = o + z * (p - o).dot(z);
        let kind = Kind::Round(t.major_radius(), out.signum());
        // Near the crown the plane touches the torus.
        (out.abs() > 0.1 * t.minor_radius()).then_some(())?;
        Cut::new(o, x, z.cross(x), kind)
    }

    /// The section through `p` holding the axis.
    fn through(surface: &BrepSurface, p: Vec3) -> Option<Cut> {
        let (o, z) = match surface {
            BrepSurface::Cylinder(c) => (c.frame().origin(), c.frame().z()),
            BrepSurface::Cone(c) => (c.apex(), c.frame().z()),
            BrepSurface::Torus(t) => {
                let (o, z) = (t.frame().origin(), t.frame().z());
                let x = perp(p - o, z).normalized()?;
                return Cut::new(o + x * t.major_radius(), x, z, Kind::Tube(o, x));
            }
            _ => return None,
        };
        let cut = Cut::new(o, perp(p - o, z).normalized()?, z, Kind::Ruling)?;
        let apex = matches!(surface, BrepSurface::Cone(_));
        Some(Cut { apex, ..cut })
    }

    /// Position along the section and its direction; `None` on the half of
    /// the plane the section is not in.
    fn place(&self, p: Vec3) -> Option<(f64, Vec3)> {
        let q = p - self.o;
        let (a, b) = (q.dot(self.u), q.dot(self.v));
        match self.kind {
            Kind::Ruling if a <= 0.0 => None,
            Kind::Ruling => {
                let lean = if self.apex { a / b } else { 0.0 };
                Some((b, self.v + self.u * lean))
            }
            Kind::Tube(o, x) if (p - o).dot(x) <= 0.0 => None,
            Kind::Round(r, side) if ((a * a + b * b).sqrt() - r) * side <= 0.0 => None,
            _ => Some((atan2(b, a), self.v * a - self.u * b)),
        }
    }
}

/// Parameters where a line or conic crosses a plane.
fn roots(curve: &BrepCurve, plane: &Plane) -> Vec<f64> {
    let (o, n) = (plane.frame().origin(), plane.frame().z());
    let (c, x, y) = match curve {
        BrepCurve::Line(l) => {
            let slope = l.dir().dot(n);
            let t = (o - l.origin()).dot(n) / slope;
            return if t.is_finite() { vec![t] } else { Vec::new() };
        }
        BrepCurve::Circle(c) => {
            let (f, r) = (c.frame(), c.radius());
            (f.origin(), f.x() * r, f.y() * r)
        }
        BrepCurve::Ellipse(e) => {
            let f = e.frame();
            (
                f.origin(),
                f.x() * e.major_radius(),
                f.y() * e.minor_radius(),
            )
        }
        BrepCurve::Intersection(_) | BrepCurve::Spline(_) => return Vec::new(),
    };
    let (h, a, b) = ((o - c).dot(n), x.dot(n), y.dot(n));
    let r = (a * a + b * b).sqrt();
    if h.abs() >= r {
        return Vec::new();
    }
    let (mid, half) = (atan2(b, a), atan2((r * r - h * h).sqrt(), h));
    vec![mid - half, mid + half]
}

/// The crossings of a section with a face's boundary in order; `None` when
/// one is not transversal or lies at a vertex.
fn crossings(brep: &Brep, face: FaceIx, cut: &Cut) -> Option<Vec<Crossing>> {
    let record = &brep.faces[face.0];
    let surface = &brep.surfaces[record.surface.0];
    let mut found = Vec::new();
    for (of, boundary) in record.loops.iter().enumerate() {
        for u in &boundary.uses {
            let edge = &brep.edges[u.edge.0];
            let curve = &brep.curves[edge.curve.0];
            let (lo, hi) = match edge.span {
                EdgeSpan::Bounded { range, .. } => range,
                EdgeSpan::Ring => (0.0, curve.period()?),
            };
            let ts = match curve {
                BrepCurve::Intersection(c) => {
                    let plane = BrepSurface::Plane(cut.plane);
                    let met = query::meet_surface(c, lo, hi, &plane).ok()?;
                    met.into_iter().map(|m| m.t).collect()
                }
                _ => roots(curve, &cut.plane),
            };
            for t in ts {
                let t = match curve.period() {
                    Some(period) => t - period * ((t - lo) / period).floor(),
                    None => t,
                };
                let (p, d) = curve_eval(curve, t);
                let Some((at, along)) = cut.place(p) else {
                    continue;
                };
                if edge.span != EdgeSpan::Ring {
                    let ends = [lo, hi].map(|e| curve_eval(curve, e).0.dist(p));
                    if ends.into_iter().any(|gap| gap <= EPS_OFF) {
                        return None;
                    }
                    if !(lo..=hi).contains(&t) {
                        continue;
                    }
                }
                let normal = distance(surface, p)?.1 * sense_sign(record.sense);
                let inward = normal.cross(d.normalized()? * sense_sign(u.sense));
                let rate = inward.dot(along.normalized()?);
                if rate.abs() < ANGLE_DISTINCT {
                    return None;
                }
                let enters = rate > 0.0;
                found.push(Crossing { at, enters, of });
            }
        }
    }
    found.sort_by(|a, b| a.at.total_cmp(&b.at));
    Some(found)
}

/// Sample points of a loop.
fn samples(brep: &Brep, face: FaceIx, of: usize) -> Vec<Vec3> {
    let mut points = Vec::new();
    for fraction in SAMPLES {
        for u in &brep.faces[face.0].loops[of].uses {
            let edge = &brep.edges[u.edge.0];
            let curve = &brep.curves[edge.curve.0];
            let (lo, hi) = match edge.span {
                EdgeSpan::Bounded { range, .. } => range,
                EdgeSpan::Ring => (0.0, curve.period().unwrap_or(TAU)),
            };
            points.push(curve_eval(curve, lo + (hi - lo) * fraction).0);
        }
    }
    points
}

/// Whether loop `one` of a sphere has loop `two` on its inner side.
fn faces_loop(brep: &Brep, face: FaceIx, centre: Vec3, one: usize, two: usize) -> Option<bool> {
    let (from, to) = (samples(brep, face, one), samples(brep, face, two));
    for (p, q) in from.iter().zip(&to) {
        let Some(u) = (*p - centre).normalized() else {
            continue;
        };
        let Some(v) = perp(*q - centre, u).normalized() else {
            continue;
        };
        let cut = Cut::new(centre, u, v, Kind::Circle)?;
        let Some(met) = crossings(brep, face, &cut) else {
            continue;
        };
        // The crossing of `one` right before one of `two`, other loops left
        // aside.
        let met: Vec<&Crossing> = met.iter().filter(|c| c.of == one || c.of == two).collect();
        let next = |i: usize| met[(i + 1) % met.len()];
        if let Some(i) = (0..met.len()).find(|&i| met[i].of == one && next(i).of == two) {
            return Some(met[i].enters);
        }
    }
    None
}

/// Check the curved faces of several loops with an edge solved again.
pub(super) fn curved_faces(brep: &Brep, changed: &[bool]) -> Result<(), ResurfaceError> {
    for (index, record) in brep.faces.iter().enumerate() {
        let face = FaceIx(index);
        let surface = &brep.surfaces[record.surface.0];
        let mut uses = record.loops.iter().flat_map(|l| &l.uses);
        if matches!(surface, BrepSurface::Plane(_))
            || record.loops.len() < 2
            || !uses.any(|u| changed[u.edge.0])
        {
            continue;
        }
        let crosses = ResurfaceError::BoundaryCrosses { face };
        let unclear = |p| ambiguous("sides of a face's loops", p);
        for one in 0..record.loops.len() {
            if let BrepSurface::Sphere(ball) = surface {
                let centre = ball.frame().origin();
                for two in (0..record.loops.len()).filter(|&two| two != one) {
                    match faces_loop(brep, face, centre, one, two) {
                        Some(true) => {}
                        Some(false) => return Err(crosses),
                        None => return Err(unclear(centre)),
                    }
                }
                continue;
            }
            let points = samples(brep, face, one);
            let mut read = false;
            for section in [Cut::through, Cut::around] {
                let met = points.iter().find_map(|&p| {
                    let cut = section(surface, p)?;
                    Some((crossings(brep, face, &cut)?, cut.kind))
                });
                let Some((met, kind)) = met else {
                    continue;
                };
                read = true;
                let in_turn = met.windows(2).all(|w| w[0].enters != w[1].enters);
                let closes = kind == Kind::Ruling || met.len() % 2 == 0;
                if !in_turn || !closes {
                    return Err(crosses);
                }
            }
            if !read {
                return Err(unclear(points[0]));
            }
        }
    }
    Ok(())
}
