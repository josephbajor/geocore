//! Edge blends: chamfers and constant-radius fillets.
//!
//! A blend replaces a sharp edge by a face that meets the two neighbouring
//! faces at a set distance from the edge (chamfer) or tangentially (fillet).
//! Here it is built from the pieces the layer already has: for each edge a
//! *tool* solid is generated that fills exactly the region between the edge
//! and the blend face, and the general Boolean engine subtracts it (convex
//! edge, material is removed) or unites it (concave edge, material is
//! added). The tool lies inside the wedge between the two faces, so nothing
//! away from the edge is touched.
//!
//! In the plane perpendicular to the edge the two faces leave the edge along
//! unit directions `b₁`, `b₂` enclosing the angle `θ`. The tool's section is
//!
//! * chamfer of distance `d`: the triangle `E, E + d·b₁, E + d·b₂`;
//! * fillet of radius `r`: the region between the corner `E` and the circle
//!   of radius `r` tangent to both faces at `E + a·bᵢ`, `a = r / tan(θ/2)`.
//!
//! The section is swept along the edge:
//!
//! * a straight edge between two planar faces: extruded. At each end the
//!   tool stops on the plane of the third face that meets the edge there
//!   (flat or oblique), or flat where the edge continues smoothly into a
//!   neighbouring edge;
//! * a circle or circular arc between faces of revolution about its axis
//!   (plane normal to the axis, coaxial cylinder or cone): revolved through
//!   the edge's angle. An arc must end on a plane through the axis or
//!   continue smoothly.
//!
//! Other edges are refused with a typed reason. So is a tool that does not
//! lie wholly inside the solid (convex edge) or wholly outside it (concave
//! edge): the blend is larger than a neighbouring face or runs into other
//! geometry. The test is exact in volume: applying the tool to the input
//! must change its volume by the tool's own.
//!
//! Chamfers of edges that meet at a vertex are made independently and
//! mitre. Three fillets that meet at a corner of three planes, all convex
//! or all concave, get the rolling ball's spherical patch (see
//! [`corner`](self::corner)): each fillet starts at the ball's cross-section
//! and the corner cell less the ball is one more tool. Two fillets meeting
//! at a vertex are made independently; fillets of equal radius mitre along
//! the ellipse in which their cylinders cross, and fillets of unequal radii
//! cross in a quartic the Boolean engine refuses today.

use kcore::math::sincos;
use kgeom::curve::Curve;
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Point3, Vec2, Vec3};
use ktopo::entity::Sense;

use crate::boolean::{BoolOp, BooleanError, boolean};
use crate::brep::{Brep, BrepCurve, BrepSurface, EdgeIx, EdgeSpan, VertexIx};
use crate::build::{
    BuildError, Profile, ProfileSegment, RevolveAxis, RevolveSweep, block, extrude_profile,
    revolve_profile,
};

mod corner;
#[cfg(test)]
mod tests;
#[cfg(test)]
pub(crate) mod tests_occt;

/// Smallest angle, in radians, by which the two faces must differ from a
/// knife edge and from a smooth junction for a blend to be defined.
const MIN_BEND: f64 = 1.0e-3;
/// Relative tolerance for "parallel" and "coaxial" decisions on carriers.
const ALIGNED: f64 = 1.0e-9;
/// Largest volume, relative to the solid's, by which a tool may fail to lie
/// inside (or outside) the solid; the boundary integrals are exact to
/// rounding, three orders below this.
const CONTAINED: f64 = 1.0e-9;

/// The shape of a blend.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum EdgeBlend {
    /// A flat face meeting both neighbours at `distance` from the edge.
    Chamfer {
        /// Distance from the edge along each neighbouring face.
        distance: f64,
    },
    /// A circular face of `radius` tangent to both neighbours.
    Fillet {
        /// Radius of the blend.
        radius: f64,
    },
}

/// Why an edge is outside what [`blend_edges`] handles.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BlendDomain {
    /// The edge is neither a straight segment nor a circle or circular arc.
    Carrier,
    /// The neighbouring faces are not two planes (straight edge) or not
    /// faces of revolution about the circle's axis (circular edge).
    Faces,
    /// The faces meet smoothly, or nearly so: there is nothing to blend.
    Smooth,
    /// The faces meet at a knife edge.
    Sharp,
    /// An end of the edge is not a vertex of at most three faces whose third
    /// face is planar or continues one of the two smoothly; or an arc ends on
    /// a plane that does not hold its axis.
    End,
    /// Three fillets meet at a vertex that is not a corner of three planar
    /// faces with all three edges convex or all three concave.
    Corner,
}

/// Typed refusal of a blend.
#[derive(Debug, Clone, PartialEq)]
pub enum BlendError {
    /// An edge index is out of range, or the form is not a valid solid.
    InvalidIndex,
    /// The blend size is not finite and positive.
    InvalidSize,
    /// An edge is listed twice.
    DuplicateEdge {
        /// The repeated edge.
        edge: EdgeIx,
    },
    /// The edge is outside the supported configurations.
    OutsideDomain {
        /// The edge.
        edge: EdgeIx,
        /// What rules it out.
        reason: BlendDomain,
    },
    /// The tool could not be generated (for example a blend that would
    /// reach the axis of a circular edge).
    Tool {
        /// The edge.
        edge: EdgeIx,
        /// The generator's refusal.
        error: BuildError,
    },
    /// The Boolean engine refused to shape or to apply the tool.
    Boolean {
        /// The edge.
        edge: EdgeIx,
        /// The engine's refusal.
        error: BooleanError,
    },
    /// The tool does not lie wholly inside the solid (convex edge) or wholly
    /// outside it (concave edge), or applying it changes the number of
    /// solids: the blend is too large for a neighbouring face or runs into
    /// other geometry.
    Interference {
        /// The edge whose tool interferes.
        edge: EdgeIx,
    },
    /// A volume needed for the interference test could not be measured.
    Measure {
        /// The edge.
        edge: EdgeIx,
    },
}

impl core::fmt::Display for BlendError {
    fn fmt(&self, formatter: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(formatter, "edge blend refused: {self:?}")
    }
}

impl std::error::Error for BlendError {}

/// One use of an edge by a face.
#[derive(Clone, Copy)]
struct Side {
    face: usize,
    /// Whether the face's loop runs along the edge's own direction.
    forward: bool,
}

/// The local wedge at a point `at` of an edge with tangent `along`.
struct Wedge {
    /// Unit directions leaving the edge inside each face.
    leave: [Vec3; 2],
    /// Cosine of the angle between the two directions.
    cos: f64,
    /// Whether material fills the wedge (the blend removes material).
    convex: bool,
}

/// Outward normal of a planar, cylindrical or conical face at `point`.
fn outward(brep: &Brep, face: usize, point: Point3) -> Option<Vec3> {
    let face = brep.faces.get(face)?;
    let natural = match brep.surfaces.get(face.surface.0)? {
        BrepSurface::Plane(plane) => plane.frame().z(),
        BrepSurface::Cylinder(cylinder) => {
            let frame = cylinder.frame();
            let offset = point - frame.origin();
            (offset - frame.z() * offset.dot(frame.z())).normalized()?
        }
        BrepSurface::Cone(cone) => {
            let frame = cone.frame();
            let offset = point - frame.origin();
            let height = offset.dot(frame.z());
            let radial = (offset - frame.z() * height).normalized()?;
            let (sin, cos) = sincos(cone.half_angle());
            // `∂u × ∂v` turns over with the sign of the chart radius, which
            // is negative on the nappe beyond the apex.
            if cone.radius() + height * sin / cos >= 0.0 {
                radial * cos - frame.z() * sin
            } else {
                radial * cos + frame.z() * sin
            }
        }
        BrepSurface::Sphere(_) | BrepSurface::Torus(_) => return None,
    };
    Some(if face.sense == Sense::Forward {
        natural
    } else {
        -natural
    })
}

/// The two uses of `edge`.
fn sides(brep: &Brep, edge: EdgeIx) -> Option<[Side; 2]> {
    let mut found = Vec::with_capacity(2);
    for (face, data) in brep.faces.iter().enumerate() {
        for use_ in data.loops.iter().flat_map(|lp| lp.uses.iter()) {
            if use_.edge == edge {
                found.push(Side {
                    face,
                    forward: use_.sense == Sense::Forward,
                });
            }
        }
    }
    match found[..] {
        [a, b] if a.face != b.face => Some([a, b]),
        _ => None,
    }
}

/// Faces with an edge ending at `vertex`.
fn faces_at(brep: &Brep, vertex: VertexIx) -> Vec<usize> {
    let mut out = Vec::new();
    for (face, data) in brep.faces.iter().enumerate() {
        let touches = data.loops.iter().flat_map(|lp| lp.uses.iter()).any(|use_| {
            matches!(
                brep.edges.get(use_.edge.0).map(|edge| edge.span),
                Some(EdgeSpan::Bounded { vertices, .. }) if vertices.contains(&vertex)
            )
        });
        if touches {
            out.push(face);
        }
    }
    out
}

fn wedge(
    brep: &Brep,
    edge: EdgeIx,
    sides: [Side; 2],
    at: Point3,
    along: Vec3,
) -> Result<Wedge, BlendError> {
    let refuse = |reason| BlendError::OutsideDomain { edge, reason };
    let mut normals = [Vec3::new(0.0, 0.0, 0.0); 2];
    let mut leave = normals;
    for (index, side) in sides.iter().enumerate() {
        let normal = outward(brep, side.face, at).ok_or(refuse(BlendDomain::Faces))?;
        // With the outward normal toward the viewer the face lies on the
        // left of its loop.
        let travel = if side.forward { along } else { -along };
        normals[index] = normal;
        leave[index] = normal
            .cross(travel)
            .normalized()
            .ok_or(refuse(BlendDomain::Faces))?;
    }
    let cos = leave[0].dot(leave[1]);
    let (min_cos, max_cos) = {
        let (_, cos_min_bend) = sincos(MIN_BEND);
        (-cos_min_bend, cos_min_bend)
    };
    if cos > max_cos {
        return Err(refuse(BlendDomain::Sharp));
    }
    if cos < min_cos {
        return Err(refuse(BlendDomain::Smooth));
    }
    // Material fills the wedge when each face falls away below the other.
    let below = [leave[0].dot(normals[1]), leave[1].dot(normals[0])];
    if below[0] * below[1] <= 0.0 {
        return Err(refuse(BlendDomain::Smooth));
    }
    Ok(Wedge {
        leave,
        cos,
        convex: below[0] < 0.0,
    })
}

/// The tool's section in the coordinates `(α, β)` of a point
/// `E + α·b₁ + β·b₂`, as a closed loop starting and ending at `E`, and its
/// reach (the largest distance of the section from the edge).
struct Section {
    /// End of the section on the first face.
    first: f64,
    /// Centre of the fillet circle, when the blend is a fillet.
    center: Option<[f64; 2]>,
}

fn section(blend: EdgeBlend, cos: f64) -> Result<Section, BlendError> {
    let positive = |value: f64| {
        if value.is_finite() && value > 0.0 {
            Ok(value)
        } else {
            Err(BlendError::InvalidSize)
        }
    };
    match blend {
        EdgeBlend::Chamfer { distance } => Ok(Section {
            first: positive(distance)?,
            center: None,
        }),
        EdgeBlend::Fillet { radius } => {
            let radius = positive(radius)?;
            // tan(θ/2) and the centre `E + c·(b₁ + b₂)`, at distance
            // `r / sin(θ/2)` from the corner along the bisector, whose
            // length is `|b₁ + b₂| = 2 cos(θ/2)`.
            let tan_half = ((1.0 - cos) / (1.0 + cos)).sqrt();
            let sin_half = (0.5 * (1.0 - cos)).sqrt();
            let cos_half = (0.5 * (1.0 + cos)).sqrt();
            let along_sum = radius / (sin_half * 2.0 * cos_half);
            let first = positive(radius / tan_half)?;
            Ok(Section {
                first,
                center: Some([positive(along_sum)?, along_sum]),
            })
        }
    }
}

/// The section as a profile, given the sketch coordinates of `E`, `b₁`
/// and `b₂`.
fn profile(section: &Section, corner: Point2, leave: [Vec2; 2]) -> Profile {
    let at = |alpha: f64, beta: f64| {
        Point2::new(
            corner.x + leave[0].x * alpha + leave[1].x * beta,
            corner.y + leave[0].y * alpha + leave[1].y * beta,
        )
    };
    let (start, end) = (at(section.first, 0.0), at(0.0, section.first));
    let across = match section.center {
        None => ProfileSegment::Line { to: end },
        Some([alpha, beta]) => {
            let center = at(alpha, beta);
            // The blend is the arc on the corner's side of the circle.
            let (from, to) = (start - center, end - center);
            ProfileSegment::Arc {
                to: end,
                center,
                ccw: from.x * to.y - from.y * to.x > 0.0,
            }
        }
    };
    Profile {
        outer: vec![
            ProfileSegment::Line { to: start },
            across,
            ProfileSegment::Line { to: corner },
        ],
        holes: Vec::new(),
    }
}

/// How the tool of a straight edge stops at one end.
enum Stop {
    /// A flat cap through the vertex.
    Flat,
    /// A flat cap this far inside the edge, where a corner patch takes over.
    Inset(f64),
    /// The plane through the vertex with unit normal `keep` pointing to the
    /// side of the edge, reached after extending the tool by `beyond`.
    Plane { keep: Vec3, beyond: f64 },
}

/// Decide how the tool stops at `vertex`, where the edge leaves along
/// `outgoing` (unit, pointing away from the edge's interior).
fn stop(
    brep: &Brep,
    edge: EdgeIx,
    sides: [Side; 2],
    vertex: VertexIx,
    outgoing: Vec3,
    reach: f64,
) -> Result<Stop, BlendError> {
    let refuse = BlendError::OutsideDomain {
        edge,
        reason: BlendDomain::End,
    };
    let point = brep
        .vertices
        .get(vertex.0)
        .ok_or(BlendError::InvalidIndex)?
        .point;
    let others: Vec<usize> = faces_at(brep, vertex)
        .into_iter()
        .filter(|face| sides.iter().all(|side| side.face != *face))
        .collect();
    let third = match others[..] {
        // The two faces alone: the edge continues along their meeting line.
        [] => return Ok(Stop::Flat),
        [third] => third,
        _ => return Err(refuse),
    };
    let normal = outward(brep, third, point).ok_or(refuse.clone())?;
    // A face that continues one of the two smoothly: the neighbouring edge
    // carries the blend on, and the tool ends flat at the vertex.
    if sides.iter().any(|side| {
        outward(brep, side.face, point).is_some_and(|own| own.dot(normal) > 1.0 - ALIGNED)
    }) {
        return Ok(Stop::Flat);
    }
    if !matches!(
        brep.surfaces
            .get(brep.faces[third].surface.0)
            .ok_or(BlendError::InvalidIndex)?,
        BrepSurface::Plane(_)
    ) {
        return Err(refuse);
    }
    let across = normal.dot(outgoing);
    if across.abs() > 1.0 - ALIGNED {
        return Ok(Stop::Flat);
    }
    if across.abs() < 1.0e-6 {
        return Err(refuse);
    }
    // Keep the side of the third face's plane that holds the edge.
    let keep = if across > 0.0 { -normal } else { normal };
    let slope = (1.0 - across * across).sqrt() / across.abs();
    Ok(Stop::Plane {
        keep,
        beyond: reach * (1.0 + slope),
    })
}

/// Tool for a straight edge between two planar faces.
fn straight_tool(
    brep: &Brep,
    edge: EdgeIx,
    sides: [Side; 2],
    blend: EdgeBlend,
    insets: [Option<f64>; 2],
) -> Result<(Brep, bool), BlendError> {
    let data = &brep.edges[edge.0];
    let (BrepCurve::Line(line), EdgeSpan::Bounded { range, vertices }) =
        (&brep.curves[data.curve.0], data.span)
    else {
        return Err(BlendError::OutsideDomain {
            edge,
            reason: BlendDomain::Carrier,
        });
    };
    for side in sides {
        if !matches!(
            brep.surfaces[brep.faces[side.face].surface.0],
            BrepSurface::Plane(_)
        ) {
            return Err(BlendError::OutsideDomain {
                edge,
                reason: BlendDomain::Faces,
            });
        }
    }
    let along = line.dir();
    let (start, end) = (line.eval(range.0), line.eval(range.1));
    let middle = line.eval(0.5 * (range.0 + range.1));
    let wedge = wedge(brep, edge, sides, middle, along)?;
    let section = section(blend, wedge.cos)?;
    let reach = section.first;
    let stop_at = |end: usize, outgoing: Vec3| match insets[end] {
        Some(inset) => Ok(Stop::Inset(inset)),
        None => stop(brep, edge, sides, vertices[end], outgoing, reach),
    };
    let stops = [stop_at(0, -along)?, stop_at(1, along)?];
    let beyond = |stop: &Stop| match stop {
        Stop::Flat => 0.0,
        Stop::Inset(inset) => -*inset,
        Stop::Plane { beyond, .. } => *beyond,
    };
    let (before, after) = (beyond(&stops[0]), beyond(&stops[1]));
    let length = (end - start).norm() + before + after;
    let tool_error = |error| BlendError::Tool { edge, error };
    let frame = Frame::new(start - along * before, along, wedge.leave[0])
        .map_err(|_| tool_error(BuildError::InvalidFrame))?;
    let in_frame = |v: Vec3| Vec2::new(v.dot(frame.x()), v.dot(frame.y()));
    let outline = profile(
        &section,
        Point2::new(0.0, 0.0),
        [in_frame(wedge.leave[0]), in_frame(wedge.leave[1])],
    );
    let mut tool = extrude_profile(&frame, &outline, length).map_err(tool_error)?;
    // Trim to the planes of oblique end faces with a block standing on each.
    let span = 4.0 * (length + reach);
    for (stop, corner) in stops.iter().zip([start, end]) {
        let Stop::Plane { keep, .. } = stop else {
            continue;
        };
        let stand = Frame::new(corner + *keep * (0.5 * span), *keep, along)
            .map_err(|_| tool_error(BuildError::InvalidFrame))?;
        let half_space = block(&stand, [span, span, span]).map_err(tool_error)?;
        tool = boolean(&tool, &half_space, BoolOp::Intersect)
            .map_err(|error| BlendError::Boolean { edge, error })?;
    }
    Ok((tool, wedge.convex))
}

/// Tool for a circle or circular arc between faces of revolution about its
/// axis.
fn ring_tool(
    brep: &Brep,
    edge: EdgeIx,
    sides: [Side; 2],
    blend: EdgeBlend,
) -> Result<(Brep, bool), BlendError> {
    let data = &brep.edges[edge.0];
    let BrepCurve::Circle(circle) = &brep.curves[data.curve.0] else {
        return Err(BlendError::OutsideDomain {
            edge,
            reason: BlendDomain::Carrier,
        });
    };
    let (center, axis) = (circle.frame().origin(), circle.frame().z());
    let scale = circle.radius();
    let coaxial = |origin: Point3, direction: Vec3| {
        let offset = origin - center;
        direction.cross(axis).norm() <= ALIGNED
            && (offset - axis * offset.dot(axis)).norm() <= ALIGNED * (1.0 + scale)
    };
    for side in sides {
        let revolved = match &brep.surfaces[brep.faces[side.face].surface.0] {
            BrepSurface::Plane(plane) => plane.frame().z().cross(axis).norm() <= ALIGNED,
            BrepSurface::Cylinder(cylinder) => {
                coaxial(cylinder.frame().origin(), cylinder.frame().z())
            }
            BrepSurface::Cone(cone) => coaxial(cone.frame().origin(), cone.frame().z()),
            BrepSurface::Sphere(_) | BrepSurface::Torus(_) => false,
        };
        if !revolved {
            return Err(BlendError::OutsideDomain {
                edge,
                reason: BlendDomain::Faces,
            });
        }
    }
    // Radial direction and tangent at a carrier parameter.
    let radial_at = |t: f64| {
        let (sin, cos) = sincos(t);
        (
            circle.frame().x() * cos + circle.frame().y() * sin,
            circle.frame().y() * cos - circle.frame().x() * sin,
        )
    };
    let (start, middle, sweep) = match data.span {
        EdgeSpan::Ring => (0.0, 0.0, RevolveSweep::Full),
        EdgeSpan::Bounded { range, .. } => (
            range.0,
            0.5 * (range.0 + range.1),
            RevolveSweep::Angle(range.1 - range.0),
        ),
    };
    let (radial, tangent) = radial_at(middle);
    let wedge = wedge(
        brep,
        edge,
        sides,
        center + radial * circle.radius(),
        tangent,
    )?;
    let section = section(blend, wedge.cos)?;
    if let EdgeSpan::Bounded { range, vertices } = data.span {
        // The tool ends on the meridian planes through the arc's ends.
        for (vertex, t, outgoing) in [(vertices[0], range.0, -1.0), (vertices[1], range.1, 1.0)] {
            let (_, tangent) = radial_at(t);
            let stop = stop(brep, edge, sides, vertex, tangent * outgoing, section.first)?;
            if !matches!(stop, Stop::Flat) {
                return Err(BlendError::OutsideDomain {
                    edge,
                    reason: BlendDomain::End,
                });
            }
        }
    }
    let tool_error = |error| BlendError::Tool { edge, error };
    // Sketch plane through the axis at the edge's start: x away from the
    // axis, y along it; the sweep then follows the carrier's direction.
    let (first, _) = radial_at(start);
    let frame = Frame::new(center, first.cross(axis), first)
        .map_err(|_| tool_error(BuildError::InvalidFrame))?;
    let in_sketch = |v: Vec3| Vec2::new(v.dot(radial), v.dot(axis));
    let outline = profile(
        &section,
        Point2::new(circle.radius(), 0.0),
        [in_sketch(wedge.leave[0]), in_sketch(wedge.leave[1])],
    );
    let turn = RevolveAxis {
        origin: Point2::new(0.0, 0.0),
        direction: Vec2::new(0.0, 1.0),
    };
    let tool = revolve_profile(&frame, &outline, turn, sweep).map_err(tool_error)?;
    Ok((tool, wedge.convex))
}

/// A corner patch and the edges it joins.
struct Patch {
    vertex: VertexIx,
    edges: [EdgeIx; 3],
    setback: [f64; 3],
    tool: Brep,
    convex: bool,
}

/// Find the vertices where three of the straight `edges` meet and build a
/// corner patch of `radius` at each.
fn corners(brep: &Brep, edges: &[EdgeIx], radius: f64) -> Result<Vec<Patch>, BlendError> {
    // Straight edges by end vertex, in the order given.
    let mut meeting: Vec<(VertexIx, Vec<EdgeIx>)> = Vec::new();
    for &edge in edges {
        let data = &brep.edges[edge.0];
        let (Some(BrepCurve::Line(_)), EdgeSpan::Bounded { vertices, .. }) =
            (brep.curves.get(data.curve.0), data.span)
        else {
            continue;
        };
        for vertex in vertices {
            match meeting.iter_mut().find(|(at, _)| *at == vertex) {
                Some((_, members)) => members.push(edge),
                None => meeting.push((vertex, vec![edge])),
            }
        }
    }
    let mut patches = Vec::new();
    for (vertex, members) in meeting {
        if members.len() < 3 {
            continue;
        }
        let refuse = BlendError::OutsideDomain {
            edge: members[0],
            reason: BlendDomain::Corner,
        };
        let around = faces_at(brep, vertex);
        let (Ok(members), Ok([f0, f1, f2])) = (
            <[EdgeIx; 3]>::try_from(members),
            <[usize; 3]>::try_from(around),
        ) else {
            return Err(refuse);
        };
        let point = brep
            .vertices
            .get(vertex.0)
            .ok_or(BlendError::InvalidIndex)?
            .point;
        let mut leave = [Vec3::new(0.0, 0.0, 0.0); 3];
        let mut normals = leave;
        let mut convex = [false; 3];
        for (slot, &edge) in members.iter().enumerate() {
            let data = &brep.edges[edge.0];
            let (BrepCurve::Line(line), EdgeSpan::Bounded { range, vertices }) =
                (&brep.curves[data.curve.0], data.span)
            else {
                return Err(refuse);
            };
            let sides = sides(brep, edge).ok_or(BlendError::InvalidIndex)?;
            leave[slot] = if vertices[0] == vertex {
                line.dir()
            } else {
                -line.dir()
            };
            // The face opposite this edge is the one it does not bound.
            let Some(opposite) = [f0, f1, f2]
                .into_iter()
                .find(|face| sides.iter().all(|side| side.face != *face))
            else {
                return Err(refuse);
            };
            let planar = |face: usize| {
                matches!(
                    brep.surfaces.get(brep.faces[face].surface.0),
                    Some(BrepSurface::Plane(_))
                )
            };
            if !planar(opposite) || !sides.iter().all(|side| planar(side.face)) {
                return Err(refuse);
            }
            normals[slot] = outward(brep, opposite, point).ok_or(refuse.clone())?;
            let middle = line.eval(0.5 * (range.0 + range.1));
            convex[slot] = wedge(brep, edge, sides, middle, line.dir())?.convex;
        }
        if convex[1] != convex[0] || convex[2] != convex[0] {
            return Err(refuse);
        }
        let made = corner::corner(point, leave, normals, radius, convex[0]).ok_or(refuse)?;
        patches.push(Patch {
            vertex,
            edges: members,
            setback: made.setback,
            tool: made.tool,
            convex: convex[0],
        });
    }
    Ok(patches)
}

/// Blend `edges` of `brep`.
///
/// Every edge is named by its index in the input; all tools are generated
/// from the input and applied in the order given. The result is produced by
/// the Boolean engine, so its indices are new; faces keep their `sources`.
/// See the module documentation for the supported edges and the refusals.
pub fn blend_edges(brep: &Brep, edges: &[EdgeIx], blend: EdgeBlend) -> Result<Brep, BlendError> {
    match blend {
        EdgeBlend::Chamfer { distance: size } | EdgeBlend::Fillet { radius: size } => {
            if !(size.is_finite() && size > 0.0) {
                return Err(BlendError::InvalidSize);
            }
        }
    }
    for (position, &edge) in edges.iter().enumerate() {
        if edges[..position].contains(&edge) {
            return Err(BlendError::DuplicateEdge { edge });
        }
        if edge.0 >= brep.edges.len() {
            return Err(BlendError::InvalidIndex);
        }
    }
    let corners = match blend {
        EdgeBlend::Fillet { radius } => corners(brep, edges, radius)?,
        EdgeBlend::Chamfer { .. } => Vec::new(),
    };
    let mut tools = Vec::with_capacity(edges.len() + corners.len());
    for patch in &corners {
        tools.push((patch.edges[0], (patch.tool.clone(), patch.convex)));
    }
    for &edge in edges {
        let data = brep.edges.get(edge.0).ok_or(BlendError::InvalidIndex)?;
        let curve = brep
            .curves
            .get(data.curve.0)
            .ok_or(BlendError::InvalidIndex)?;
        let sides = sides(brep, edge).ok_or(BlendError::InvalidIndex)?;
        let tool = match (curve, data.span) {
            (BrepCurve::Line(_), EdgeSpan::Bounded { vertices, .. }) => {
                // Where a corner patch sits at an end, start at its setback.
                let inset = |vertex: VertexIx| {
                    corners.iter().find_map(|patch| {
                        let slot = patch.edges.iter().position(|member| *member == edge)?;
                        (patch.vertex == vertex).then_some(patch.setback[slot])
                    })
                };
                let insets = [inset(vertices[0]), inset(vertices[1])];
                straight_tool(brep, edge, sides, blend, insets)?
            }
            (BrepCurve::Circle(_), _) => ring_tool(brep, edge, sides, blend)?,
            _ => {
                return Err(BlendError::OutsideDomain {
                    edge,
                    reason: BlendDomain::Carrier,
                });
            }
        };
        tools.push((edge, tool));
    }
    let volume = |solid: &Brep, edge| {
        crate::measure::volume(solid).map_err(|_| BlendError::Measure { edge })
    };
    let mut result: Option<Brep> = None;
    for (edge, (tool, convex)) in &tools {
        let edge = *edge;
        let (op, sign) = if *convex {
            (BoolOp::Subtract, -1.0)
        } else {
            (BoolOp::Unite, 1.0)
        };
        let apply = |target: &Brep| {
            boolean(target, tool, op).map_err(|error| BlendError::Boolean { edge, error })
        };
        // Against the input alone the tool must move exactly its own volume.
        let alone = apply(brep)?;
        let (before, moved) = (volume(brep, edge)?, volume(tool, edge)?);
        let expected = before + sign * moved;
        if alone.solids.len() != brep.solids.len()
            || (volume(&alone, edge)? - expected).abs() > CONTAINED * before.abs().max(moved)
        {
            return Err(BlendError::Interference { edge });
        }
        let next = match &result {
            None => alone,
            Some(current) => apply(current)?,
        };
        if next.solids.len() != brep.solids.len() {
            return Err(BlendError::Interference { edge });
        }
        result = Some(next);
    }
    Ok(result.unwrap_or_else(|| brep.clone()))
}
