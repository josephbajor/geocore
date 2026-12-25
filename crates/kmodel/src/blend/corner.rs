//! The spherical patch where three fillets meet.
//!
//! At a vertex of three faces whose three edges are all filleted with one
//! radius `r`, a ball of that radius rolls into the corner until it touches
//! all three faces. Its centre `c` is where the centre line of each edge's
//! fillet comes to distance `r` from the third face, so the three centre
//! lines meet in `c`. The blend is then made of
//!
//! * each edge's fillet, starting not at the vertex but at the edge's
//!   cross-section through `c` (the *setback*), and
//! * the corner itself: the cell bounded by the three faces and the three
//!   cross-sections, less the ball.
//!
//! The cell less the ball is built here directly as a seven-face solid:
//! three quadrilaterals `V, eⱼ, fₖ, eₗ` in the faces (`eⱼ` is the corner of
//! cross-section `j`, `fₖ` the ball's contact with face `k`), the three
//! cross-sections `eᵢ, fⱼ, fₗ` closed by an arc of the ball, and the
//! spherical triangle `f₀ f₁ f₂`. The faces may be any the edges' sections
//! are defined for ([`super::rail`]); the three edges must be all convex or
//! all concave.

use kcore::math::atan2;
use kgeom::frame::Frame;
use kgeom::surface::Sphere;
use kgeom::vec::Point3;
use ktopo::entity::Sense;

use super::cell::{BROKEN, Cap, Cell, MATCH, Shape, carrier, section_plane, strip_outward};
use super::rail::{Motion, Rail};
use super::trace::{FaceTag, Labels};
use crate::brep::{Brep, BrepSurface};
use crate::build::BuildError;
use crate::geom::Surface;

/// Steps in which an edge is searched for the ball's position.
const STEPS: usize = 64;

/// Where the ball sits: the parameter of its cross-section on each edge.
#[derive(Debug, Clone, Copy)]
pub(super) struct Seat {
    /// The face opposite each edge.
    pub(super) opposite: [usize; 3],
    pub(super) center: Point3,
    pub(super) radius: f64,
    pub(super) at: [f64; 3],
}

/// Why no ball sits in the corner.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum NoSeat {
    /// The three edges and faces do not form a corner.
    Shape,
    /// The ball touches a face beyond the end of an edge.
    TooLarge,
}

/// The edge parameter of the cross-section holding `p`, taken nearest to
/// `near` on a circle.
fn parameter(motion: &Motion, p: Point3, near: f64) -> f64 {
    match motion {
        Motion::Slide { origin, dir, .. } => (p - *origin).dot(*dir),
        Motion::Turn { frame } => {
            let local = frame.to_local(p);
            let angle = atan2(local.y, local.x);
            let turn = core::f64::consts::TAU;
            angle + turn * ((near - angle) / turn).round()
        }
    }
}

/// Three edges meeting at a vertex.
pub(super) struct Meeting<'a> {
    pub(super) vertex: Point3,
    pub(super) rails: [&'a Rail; 3],
    /// Which end of each edge the vertex is.
    pub(super) ends: [usize; 3],
    /// The jobs of the edges, for labels.
    pub(super) jobs: [usize; 3],
}

/// Roll the ball of the three fillets into their common vertex.
pub(super) fn seat(brep: &Brep, meeting: &Meeting) -> Result<Seat, NoSeat> {
    let (rails, ends) = (meeting.rails, meeting.ends);
    let mut around: Vec<usize> = Vec::new();
    for face in rails.iter().flat_map(|rail| rail.faces) {
        if !around.contains(&face) {
            around.push(face);
        }
    }
    let faces = <[usize; 3]>::try_from(around).map_err(|_| NoSeat::Shape)?;
    let mut opposite = [0; 3];
    for (slot, rail) in opposite.iter_mut().zip(rails) {
        *slot = faces
            .into_iter()
            .find(|face| !rail.faces.contains(face))
            .ok_or(NoSeat::Shape)?;
    }
    if rails[1].convex != rails[0].convex || rails[2].convex != rails[0].convex {
        return Err(NoSeat::Shape);
    }
    let round = |rail: &Rail| rail.section.blend.round.ok_or(NoSeat::Shape);
    let (_, radius, _) = round(rails[0])?;
    // Along the first edge's centre line, how much closer than the radius
    // the third face is.
    let third = &brep.faces[opposite[0]];
    let surface = Surface::of(&brep.surfaces[third.surface.0]).ok_or(NoSeat::Shape)?;
    let sign = match (third.sense, rails[0].convex) {
        (Sense::Forward, true) | (Sense::Reversed, false) => 1.0,
        _ => -1.0,
    };
    let (middle, ..) = round(rails[0])?;
    let short = |t: f64| {
        let gap = surface.signed_dist(rails[0].motion.at(t, middle));
        radius + sign * 0.5 * (gap.lo() + gap.hi())
    };
    let ((start, stop), _) = rails[0].span.ok_or(NoSeat::Shape)?;
    let (from, to) = if ends[0] == 0 {
        (start, stop)
    } else {
        (stop, start)
    };
    if short(from) <= 0.0 {
        return Err(NoSeat::Shape);
    }
    let step = |k: usize| from + (to - from) * (k as f64 / STEPS as f64);
    let first = (1..=STEPS)
        .find(|k| short(step(*k)) <= 0.0)
        .ok_or(NoSeat::TooLarge)?;
    let (mut near, mut far) = (step(first - 1), step(first));
    loop {
        let half = 0.5 * (near + far);
        if half == near || half == far {
            break;
        }
        if short(half) > 0.0 {
            near = half;
        } else {
            far = half;
        }
    }
    let center = rails[0].motion.at(far, middle);
    let slack = MATCH * (1.0 + center.norm() + radius);
    let mut at = [far; 3];
    for index in 0..3 {
        let rail = rails[index];
        let ((start, stop), _) = rail.span.ok_or(NoSeat::Shape)?;
        let vertex = if ends[index] == 0 { start } else { stop };
        if index > 0 {
            at[index] = parameter(&rail.motion, center, vertex);
        }
        let (middle, own, _) = round(rail)?;
        let inward = if ends[index] == 0 { 1.0 } else { -1.0 };
        if own != radius
            || rail.motion.at(at[index], middle).dist(center) > slack
            || inward * (at[index] - vertex) <= 0.0
        {
            return Err(NoSeat::Shape);
        }
        if !(start..=stop).contains(&at[index]) {
            return Err(NoSeat::TooLarge);
        }
    }
    Ok(Seat {
        opposite,
        center,
        radius,
        at,
    })
}

/// Build the corner cell for a seated ball; cross-section `i` of the result
/// is the one of edge `i`. `patch` labels the ball's face.
pub(super) fn corner(
    brep: &Brep,
    meeting: &Meeting,
    seat: &Seat,
    patch: usize,
    labels: &mut Labels,
) -> Result<Cell, BuildError> {
    let Meeting {
        vertex,
        rails,
        ends,
        jobs,
    } = *meeting;
    let mut shape = Shape::default();
    let tip = shape.vertex(vertex);
    let mut feet = [0; 3];
    let mut along = [0; 3];
    for (i, rail) in rails.into_iter().enumerate() {
        let corner = rail.section.corner;
        feet[i] = shape.vertex(rail.motion.at(seat.at[i], corner));
        let ((start, stop), _) = rail.span.ok_or(BROKEN)?;
        let bounds = if ends[i] == 0 {
            ((start, seat.at[i]), [tip, feet[i]])
        } else {
            ((seat.at[i], stop), [feet[i], tip])
        };
        let path = rail.motion.path(corner).ok_or(BROKEN)?;
        along[i] = shape.edge(path, Some(bounds), Vec::new());
    }
    // The ball's contact with face `k`, from an edge of that face.
    let contact = |rail: &Rail, side: usize| {
        let blend = &rail.section.blend;
        [blend.from, blend.to][side]
    };
    let mut contacts = [0; 3];
    for (k, slot) in contacts.iter_mut().enumerate() {
        let i = (k + 1) % 3;
        let side = usize::from(rails[i].faces[1] == seat.opposite[k]);
        let p = rails[i].motion.at(seat.at[i], contact(rails[i], side));
        *slot = shape.vertex(p);
    }
    let on = |face: usize| {
        let k = seat.opposite.iter().position(|other| *other == face)?;
        Some(contacts[k])
    };
    let mut caps = Vec::with_capacity(3);
    for (i, rail) in rails.into_iter().enumerate() {
        let t = seat.at[i];
        let mut ring = [feet[i]; 3];
        for side in 0..2 {
            ring[1 + side] = on(rail.faces[side]).ok_or(BROKEN)?;
        }
        let mut edges = [0; 3];
        for (slot, (piece, ends)) in edges.iter_mut().zip([
            (rail.section.strips[0], [ring[0], ring[1]]),
            (rail.section.strips[1], [ring[0], ring[2]]),
            (rail.section.blend, [ring[1], ring[2]]),
        ]) {
            let (curve, range) = rail.motion.across(t, &piece).ok_or(BROKEN)?;
            *slot = shape.edge(curve, Some((range, ends)), Vec::new());
        }
        let outward = rail.motion.tangent(t) * if ends[i] == 0 { 1.0 } else { -1.0 };
        let label = labels.face(FaceTag::Cap(jobs[i], [false; 2]));
        let face = shape.patch(
            section_plane(rail, t)?,
            outward,
            feet[i],
            &[edges[0], edges[2], edges[1]],
            label,
        )?;
        caps.push(Some(Cap {
            face,
            vertices: ring,
            edges,
        }));
    }
    for k in 0..3 {
        // Face `k` holds the other two edges.
        let (j, l) = ((k + 1) % 3, (k + 2) % 3);
        let side = |i: usize| usize::from(rails[i].faces[1] == seat.opposite[k]);
        let strip = |i: usize| caps[i].map(|cap| cap.edges[side(i)]).ok_or(BROKEN);
        let chain = [along[j], strip(j)?, strip(l)?, along[l]];
        let label = labels.face(FaceTag::Strip(jobs[j]));
        shape.patch(
            carrier(brep, rails[j], side(j)),
            strip_outward(brep, rails[j], side(j), vertex)?,
            tip,
            &chain,
            label,
        )?;
    }
    // The ball's face: the tool is outside the ball.
    let start = contacts[0];
    let point = shape.brep.vertices[start].point;
    let arc = |i: usize| caps[i].map(|cap| cap.edges[2]).ok_or(BROKEN);
    let frame = Frame::from_z(seat.center, vertex - seat.center).map_err(|_| BROKEN)?;
    let ball = Sphere::new(frame, seat.radius).map_err(|_| BROKEN)?;
    let label = labels.face(FaceTag::Ball(patch));
    // Arc `i` joins the contacts with the two faces of edge `i`.
    shape.patch(
        BrepSurface::Sphere(ball),
        seat.center - point,
        start,
        &[arc(2)?, arc(0)?, arc(1)?],
        label,
    )?;
    Ok(Cell {
        brep: shape.close(),
        caps,
    })
}
