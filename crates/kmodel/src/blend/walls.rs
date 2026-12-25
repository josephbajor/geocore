//! The faces a tool has to be cut by at the end of its edge.
//!
//! An edge ends on one face, the *wall*. The blend also covers a strip of
//! each of the edge's two faces, and the wall may be narrower than that
//! strip: it turns away, or it stops, and the strip goes on along the next
//! face. Which faces bound the strip is read from the boundary of the strip's
//! own face: followed from the vertex, it passes the walls one after another
//! until it crosses the contact line. The tool must end where the strip does,
//! on the walls' carriers. At a convex corner of the strip's face the tool is
//! kept in front of both walls, at a re-entrant one in front of either.
//!
//! The boundary has to run steadily outward and all its corners must be of
//! one kind; anything else has no single way to continue the walls through
//! the solid and is refused.

use kgeom::curve::Curve;
use kgeom::vec::{Point2, Point3, Vec3};
use ktopo::entity::Sense;

use super::ends::MIN_CUT;
use super::rail::{Motion, Rail, outward};
use super::section::Piece;
use super::{BlendDomain, BlendError};
use crate::brep::{Brep, BrepCurve, EdgeIx, EdgeSpan, EdgeUse, VertexIx};
use crate::geom::Surface;
use crate::numeric::EPS_OFF;

/// Points looked at along a boundary edge. Where one crosses the contact line
/// and comes back between two of them a wall too many is found, which the
/// certificates on the result do not let pass.
const STEPS: usize = 32;

/// One face to cut by: its index and the sign of the signed distance from
/// its carrier on the side the tool is kept on.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Wall {
    pub(super) face: usize,
    pub(super) keep: f64,
}

/// The walls at one end, the face the edge itself ends on first.
#[derive(Debug, Clone)]
pub(super) struct Walls {
    pub(super) list: Vec<Wall>,
    /// Whether the tool is kept in front of any of the walls, not of all.
    pub(super) any: bool,
    /// Per strip, whether its face goes on past the vertex: its boundary
    /// turns away from the strip there, so no wall bounds the strip and the
    /// blend stops where the edge does.
    pub(super) free: [bool; 2],
}

/// Distance of a section point from the corner, measured along a strip.
fn along(strip: &Piece, p: Point2) -> f64 {
    match strip.round {
        None => {
            let way = strip.to - strip.from;
            (p - strip.from).dot(way) / way.norm()
        }
        Some((center, radius, ccw)) => {
            let (a, b) = (strip.from - center, p - center);
            let angle = kcore::math::atan2(a.cross(b), a.dot(b));
            radius * if ccw { angle } else { -angle }
        }
    }
}

fn length(strip: &Piece) -> f64 {
    match strip.round {
        None => strip.to.dist(strip.from),
        Some((_, radius, _)) => radius * strip.angle(),
    }
}

/// Section coordinates of a point.
fn section_point(motion: &Motion, p: Point3) -> Point2 {
    match motion {
        Motion::Slide { origin, x, y, .. } => {
            let to = p - *origin;
            Point2::new(to.dot(*x), to.dot(*y))
        }
        Motion::Turn { frame } => {
            let to = p - frame.origin();
            let height = to.dot(frame.z());
            Point2::new((to - frame.z() * height).norm(), height)
        }
    }
}

/// The point and direction of travel at parameter `t`.
fn moving(curve: &BrepCurve, t: f64) -> Option<(Point3, Vec3)> {
    let (point, way) = match curve {
        BrepCurve::Line(line) => (line.eval(t), line.dir()),
        BrepCurve::Circle(circle) => {
            let point = circle.eval(t);
            let f = circle.frame();
            (point, f.z().cross(point - f.origin()))
        }
        BrepCurve::Ellipse(ellipse) => {
            let d = ellipse.eval_derivs(t, 1);
            (d.d[0], d.d[1])
        }
        BrepCurve::Intersection(curve) => {
            let d = curve.eval_derivs(t, 1);
            (d.d[0], d.d[1])
        }
        BrepCurve::Spline(_) => return None,
    };
    Some((point, way.normalized()?))
}

/// The other face using the edge of `use_`, a use on `face`.
fn across(brep: &Brep, face: usize, edge: EdgeIx) -> Option<usize> {
    (0..brep.faces.len()).find(|other| {
        *other != face
            && brep.faces[*other]
                .loops
                .iter()
                .any(|lp| lp.uses.iter().any(|use_| use_.edge == edge))
    })
}

/// A boundary edge of a strip's face, followed away from the edge's end.
struct Run {
    face: usize,
    /// Where it leaves, in which direction, and its other end.
    from: Point3,
    way: Vec3,
    to: VertexIx,
    /// Into the strip's face at `from`.
    inward: Vec3,
    /// Points along it, the last at its end.
    points: Vec<Point3>,
}

fn run(brep: &Brep, face: usize, use_: EdgeUse, onward: bool) -> Option<Run> {
    let data = &brep.edges[use_.edge.0];
    let EdgeSpan::Bounded { range, vertices } = data.span else {
        return None;
    };
    // Whether the walk follows the edge's own direction.
    let forward = (use_.sense == Sense::Forward) == onward;
    let (start, stop, to) = if forward {
        (range.0, range.1, vertices[1])
    } else {
        (range.1, range.0, vertices[0])
    };
    let curve = &brep.curves[data.curve.0];
    let (from, own) = moving(curve, start)?;
    let way = if forward { own } else { -own };
    // The face lies on the left of its loop.
    let travel = if onward { way } else { -way };
    let mut points = Vec::with_capacity(STEPS);
    for k in 1..=STEPS {
        let f = k as f64 / STEPS as f64;
        points.push(moving(curve, start + (stop - start) * f)?.0);
    }
    Some(Run {
        face: across(brep, face, use_.edge)?,
        from,
        way,
        to,
        inward: outward(brep, face, from)?.cross(travel),
        points,
    })
}

/// The walls at end `end` of the edge of `rail`, which ends on `first`.
pub(super) fn walls(
    brep: &Brep,
    rail: &Rail,
    end: usize,
    first: usize,
) -> Result<Walls, BlendError> {
    let refuse = BlendError::OutsideDomain {
        edge: rail.edge,
        reason: BlendDomain::End,
    };
    let interferes = BlendError::Interference { edge: rail.edge };
    let (Some((_, vertices)), Some(outgoing)) = (rail.span, rail.outgoing(end)) else {
        return Err(refuse);
    };
    let normal = |face: usize, at: Point3| -> Option<Vec3> {
        Some(Surface::of(&brep.surfaces[brep.faces[face].surface.0])?.normal_at(at))
    };
    let corner = brep.vertices[vertices[end].0].point;
    let slope = normal(first, corner).ok_or(refuse.clone())?.dot(outgoing);
    let mut list = vec![Wall {
        face: first,
        keep: if slope > 0.0 { -1.0 } else { 1.0 },
    }];
    let mut kind: Option<bool> = None;
    let mut free = [false; 2];
    for (side, open) in free.iter_mut().enumerate() {
        let face = rail.faces[side];
        let strip = &rail.section.strips[side];
        let width = length(strip);
        let place = |p: Point3| along(strip, section_point(&rail.motion, p));
        // The edge in the boundary of the strip's face.
        let found = brep.faces[face].loops.iter().find_map(|lp| {
            let at = lp.uses.iter().position(|use_| use_.edge == rail.at)?;
            Some((&lp.uses, at))
        });
        let (uses, at) = found.ok_or(BlendError::InvalidIndex)?;
        let onward = (uses[at].sense == Sense::Forward) == (end == 1);
        let count = uses.len();
        let step = |k: usize| uses[if onward { at + k } else { at + count - k } % count];
        let mut wall = list[0];
        let mut last = run(brep, face, step(1), onward).ok_or(refuse.clone())?;
        if last.face != first {
            return Err(refuse);
        }
        // Which way the strip lies, seen from the vertex.
        let t = rail
            .span
            .map_or(0.0, |((a, b), _)| if end == 0 { a } else { b });
        let across = rail.motion.lift(t, strip.at(1.0e-3) - strip.from);
        if last.way.dot(across) < 0.0 {
            *open = true;
            continue;
        }
        let mut reached = 0.0;
        for k in 2..=count {
            let most = last
                .points
                .iter()
                .fold(0.0, |most: f64, p| most.max(place(*p)));
            if most >= width - EPS_OFF {
                break;
            }
            let there = place(brep.vertices[last.to.0].point);
            // Back at the edge's own line, or turning back to it.
            if k == count || there <= reached + EPS_OFF {
                return Err(interferes);
            }
            reached = there;
            let next = run(brep, face, step(k), onward).ok_or(refuse.clone())?;
            let before = normal(wall.face, next.from).ok_or(refuse.clone())? * wall.keep;
            let n = normal(next.face, next.from).ok_or(refuse.clone())?;
            let (turn, into) = (before.dot(next.way), n.dot(next.inward));
            if turn.abs() < MIN_CUT || into.abs() < MIN_CUT {
                return Err(refuse);
            }
            let any = turn < 0.0;
            if kind.replace(any).is_some_and(|kind| kind != any) {
                return Err(refuse);
            }
            wall = Wall {
                face: next.face,
                keep: into.signum(),
            };
            if !list.contains(&wall) {
                list.push(wall);
            }
            last = next;
        }
    }
    Ok(Walls {
        list,
        any: kind.unwrap_or(false),
        free,
    })
}
