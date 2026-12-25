//! How the tool of an edge ends at a vertex.
//!
//! The tool stops flat at the vertex where the edge continues smoothly into
//! a neighbouring edge, or where the third face is a plane across the edge.
//! On any other third face it is extended past the vertex and cut by the
//! solid bounded by that face's carrier. The extension is proposed by
//! following the section's outline until it has crossed the carrier, and
//! checked afterwards: nothing of the extension's end may be left.

use kgeom::frame::Frame;
use kgeom::vec::{Point2, Point3};
use ktopo::entity::FaceId;

use super::cell::{Cap, Cell, Joint, find_cap, glue, swept};
use super::rail::{Motion, Rail, outward};
use super::trace::{FaceTag, Labels};
use super::{ALIGNED, BlendDomain, BlendError};
use crate::boolean::{BoolOp, boolean};
use crate::brep::{Brep, BrepSurface, EdgeSpan, VertexIx};
use crate::build::{BuildError, block, cone, cylinder, sphere, torus};
use crate::geom::{Fr, Surface};
use crate::numeric::EPS_OFF;
use crate::query::bounds::loose_bounds_in;

/// Smallest sine between an edge and the face it ends on.
const MIN_CUT: f64 = 1.0e-6;
/// Farthest a tool is extended to cross a curved face, in section sizes.
const FARTHEST: f64 = 32.0;
/// Largest angle a revolved piece with an extended end may span: it must not
/// run into itself.
const MOST_TURN: f64 = core::f64::consts::TAU - 0.1;

/// What an edge ends on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum End {
    /// The faces beyond continue the edge's own two smoothly.
    Smooth,
    /// A plane across the edge.
    Across(usize),
    /// Another face, which the tool has to be cut by.
    Cut(usize),
}

/// Faces with an edge ending at `vertex`.
pub(super) fn faces_at(brep: &Brep, vertex: VertexIx) -> Vec<usize> {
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

/// Decide what end `end` of a bounded edge ends on.
pub(super) fn ending(brep: &Brep, rail: &Rail, end: usize) -> Result<End, BlendError> {
    let refuse = BlendError::OutsideDomain {
        edge: rail.edge,
        reason: BlendDomain::End,
    };
    let (Some((_, vertices)), Some(outgoing)) = (rail.span, rail.outgoing(end)) else {
        return Err(refuse);
    };
    let vertex = vertices[end];
    let point = brep
        .vertices
        .get(vertex.0)
        .ok_or(BlendError::InvalidIndex)?
        .point;
    let mut third = None;
    let mut smooth = false;
    for face in faces_at(brep, vertex) {
        if rail.faces.contains(&face) {
            continue;
        }
        let normal = outward(brep, face, point).ok_or(BlendError::InvalidIndex)?;
        let continues = rail.faces.iter().any(|own| {
            outward(brep, *own, point).is_some_and(|own| own.dot(normal) > 1.0 - ALIGNED)
        });
        if continues {
            smooth = true;
        } else if third.replace((face, normal)).is_some() {
            return Err(refuse);
        }
    }
    let Some((face, normal)) = third else {
        return Ok(End::Smooth);
    };
    let across = normal.dot(outgoing).abs();
    if smooth || across < MIN_CUT {
        return Err(refuse);
    }
    let planar = matches!(
        brep.surfaces[brep.faces[face].surface.0],
        BrepSurface::Plane(_)
    );
    Ok(if planar && across > 1.0 - ALIGNED {
        End::Across(face)
    } else {
        End::Cut(face)
    })
}

/// A cut by the carrier of a face an edge ends on.
#[derive(Debug, Clone, Copy)]
pub(super) struct Cut {
    carrier: BrepSurface,
    surface: Surface,
    /// Sign of the signed distance on the edge's side.
    keep: f64,
    /// Parameter the tool is extended to.
    pub(super) to: f64,
    /// Parameter, inside the edge, by which the whole section is on the
    /// edge's side.
    pub(super) clear: f64,
    /// Whether the carrier can cross the tool only once.
    pub(super) single: bool,
}

/// Plan the cut of end `end` by `face`.
pub(super) fn cut(brep: &Brep, rail: &Rail, end: usize, face: usize) -> Result<Cut, BlendError> {
    let refuse = BlendError::OutsideDomain {
        edge: rail.edge,
        reason: BlendDomain::End,
    };
    let carrier = brep.surfaces[brep.faces[face].surface.0];
    let (Some(surface), Some((range, _)), Some(outgoing)) =
        (Surface::of(&carrier), rail.span, rail.outgoing(end))
    else {
        return Err(refuse);
    };
    let (at, way) = if end == 0 {
        (range.0, -1.0)
    } else {
        (range.1, 1.0)
    };
    let motion = &rail.motion;
    let slope = surface
        .normal_at(motion.at(at, rail.section.corner))
        .dot(outgoing);
    let keep = if slope > 0.0 { -1.0 } else { 1.0 };
    let side = |p: Point3| {
        let gap = surface.signed_dist(p);
        keep * 0.5 * (gap.lo() + gap.hi())
    };
    let reach = rail.section.reach();
    let speed = motion.speed(&rail.section);
    let flat = matches!(
        (motion, &surface),
        (Motion::Slide { .. }, Surface::Plane(_))
    );
    // How far from the vertex the section point `p` crosses the carrier,
    // walking `along` the edge from the side `p` starts on.
    let crossing = |p: Point2, along: f64| -> Option<f64> {
        let start = side(motion.at(at, p)) < 0.0;
        if flat {
            return Some(side(motion.at(at, p)).abs() / slope.abs());
        }
        let crossed = |s: f64| (side(motion.at(at + along * s, p)) < 0.0) != start;
        // Walk until the carrier is crossed, then close in.
        let mut near = 0.0;
        let mut far = 0.03 * reach / speed;
        while !crossed(far) {
            near = far;
            far *= 1.25;
            if far * speed > FARTHEST * reach {
                return None;
            }
        }
        for _ in 0..60 {
            let half = 0.5 * (near + far);
            if crossed(half) {
                far = half;
            } else {
                near = half;
            }
        }
        Some(far)
    };
    let (mut beyond, mut within) = (0.0_f64, 0.0_f64);
    for p in rail.section.samples() {
        if side(motion.at(at, p)) < 0.0 {
            within = within.max(crossing(p, -way).ok_or(refuse.clone())?);
        } else {
            beyond = beyond.max(crossing(p, way).ok_or(refuse.clone())?);
        }
    }
    let margin = 0.1 * reach / speed;
    Ok(Cut {
        carrier,
        surface,
        keep,
        to: at + way * (beyond + margin),
        clear: at - way * (within + margin),
        single: flat,
    })
}

/// The part of `piece` beyond the face the edge of `rail` ends on.
pub(super) fn beyond(
    brep: &Brep,
    rail: &Rail,
    end: usize,
    face: usize,
    piece: &Brep,
) -> Result<Brep, BlendError> {
    let edge = rail.edge;
    let mut cut = cut(brep, rail, end, face)?;
    cut.keep = -cut.keep;
    let (region, op) = beside(&cut, piece).map_err(|error| BlendError::Tool { edge, error })?;
    boolean(piece, &region, op).map_err(|error| BlendError::Boolean { edge, error })
}

/// The solid bounded by the carrier alone on one side of it, large enough
/// for `tool`, and the operation that keeps the edge's side of the tool.
fn beside(cut: &Cut, tool: &Brep) -> Result<(Brep, BoolOp), BuildError> {
    let f = cut.surface.frame();
    let broken = BuildError::Geometry("end face region");
    let bounds = loose_bounds_in(tool, &Fr { ..*f }).map_err(|_| broken)?;
    let (low, high) = (bounds.min, bounds.max);
    let margin = 0.25 * (high - low).norm();
    let inside = if cut.keep < 0.0 {
        BoolOp::Intersect
    } else {
        BoolOp::Subtract
    };
    let place = |height: f64, z| Frame::new(f.o + f.z * height, z, f.x).map_err(|_| broken);
    let height = high.z - low.z + 2.0 * margin;
    Ok(match &cut.carrier {
        BrepSurface::Plane(_) => {
            let depth = (high.z.abs().max(low.z.abs())) + margin;
            let middle = f.at(
                0.5 * (low.x + high.x),
                0.5 * (low.y + high.y),
                0.5 * cut.keep * depth,
            );
            let stand = Frame::new(middle, f.z, f.x).map_err(|_| broken)?;
            let extents = [
                high.x - low.x + 2.0 * margin,
                high.y - low.y + 2.0 * margin,
                depth,
            ];
            (block(&stand, extents)?, BoolOp::Intersect)
        }
        BrepSurface::Cylinder(c) => (
            cylinder(&place(low.z - margin, f.z)?, c.radius(), height)?,
            inside,
        ),
        BrepSurface::Cone(_) => {
            let Surface::Cone(c) = &cut.surface else {
                return Err(broken);
            };
            // Stay on the tool's nappe, short of the apex.
            let apex = c.apex_h();
            let ends = if low.z > apex {
                [(0.5 * (low.z + apex)).max(low.z - margin), high.z + margin]
            } else if high.z < apex {
                [low.z - margin, (0.5 * (high.z + apex)).min(high.z + margin)]
            } else {
                return Err(BuildError::ConeApex { loop_index: 0 });
            };
            let [bottom, top] = ends.map(|h| c.srad(h).abs());
            (
                cone(&place(ends[0], f.z)?, bottom, top, ends[1] - ends[0])?,
                inside,
            )
        }
        BrepSurface::Sphere(s) => (sphere(s.frame(), s.radius())?, inside),
        BrepSurface::Torus(t) => (
            torus(t.frame(), t.major_radius(), t.minor_radius())?,
            inside,
        ),
        BrepSurface::Spline(_) => return Err(broken),
    })
}

/// Whether anything of a cell's cross-section is on the boundary of `brep`.
fn left(cell: &Cell, cap: &Cap, brep: &Brep) -> bool {
    let label = &cell.brep.faces[cap.face].sources;
    brep.faces
        .iter()
        .any(|face| label.iter().any(|id| face.sources.contains(id)))
}

/// Whether the edge of `rail` runs on past its end `end` into the kind of
/// space its tool fills (material for a convex edge, empty space for a
/// concave one) when it ends on `face`.
pub(super) fn open(brep: &Brep, rail: &Rail, end: usize, face: usize) -> bool {
    let (Some((_, vertices)), Some(outgoing)) = (rail.span, rail.outgoing(end)) else {
        return false;
    };
    let point = brep.vertices[vertices[end].0].point;
    outward(brep, face, point).is_some_and(|normal| (normal.dot(outgoing) < 0.0) == rail.convex)
}

/// The piece two tools leave out between them at an open vertex.
///
/// Each tool stops on the other edge's own face there. Beyond both faces the
/// blends go on until they meet, and what they remove (or add) is what lies
/// under both of them: the common part of the two tools, each extended past
/// the vertex.
pub(super) fn mitre(
    brep: &Brep,
    rails: [&Rail; 2],
    ends: [usize; 2],
    jobs: [usize; 2],
    labels: &mut Labels,
) -> Result<Brep, BlendError> {
    let edge = rails[0].edge;
    let refuse = BlendError::OutsideDomain {
        edge,
        reason: BlendDomain::End,
    };
    let (Some(first), Some(second)) = (rails[0].outgoing(ends[0]), rails[1].outgoing(ends[1]))
    else {
        return Err(refuse);
    };
    // Strips this wide, crossing at this angle, overlap at most this far.
    let width = rails[0].section.reach() + rails[1].section.reach();
    let far = 1.25 * width / first.cross(second).norm().max(MIN_CUT);
    let mut long = Vec::with_capacity(2);
    for index in 0..2 {
        let rail = rails[index];
        let Some((range, _)) = rail.span else {
            return Err(refuse);
        };
        let at = [range.0, range.1][ends[index]];
        let mut far = far / rail.motion.speed(&rail.section);
        if matches!(rail.motion, Motion::Turn { .. }) {
            far = far.min(0.45 * core::f64::consts::TAU);
        }
        let cell = swept(brep, rail, Some((at - far, at + far)), jobs[index], labels)
            .map_err(|error| BlendError::Tool { edge, error })?;
        long.push(cell);
    }
    let common = boolean(&long[0].brep, &long[1].brep, BoolOp::Intersect)
        .map_err(|error| BlendError::Boolean { edge, error })?;
    let loose = long.iter().any(|cell| {
        cell.caps
            .iter()
            .flatten()
            .any(|cap| left(cell, cap, &common))
    });
    if loose || common.solids.len() != 1 {
        return Err(refuse);
    }
    Ok(common)
}

/// Build the tool of `rail` over `range`, whose ends with a cut are extended,
/// and cut those ends. Tool faces are labelled by `job`.
///
/// A carrier may cross the tool again far from the vertex it is cut at: the
/// plane of a slot's wall crosses the ring around a shaft's end twice. Where
/// that is possible the ends are cut on pieces of their own, short enough to
/// hold the vertex's crossing only, and glued to the rest.
pub(super) fn ended(
    brep: &Brep,
    rail: &Rail,
    range: [f64; 2],
    cuts: [Option<Cut>; 2],
    job: usize,
    labels: &mut Labels,
) -> Result<Cell, BlendError> {
    let edge = rail.edge;
    let refuse = BlendError::OutsideDomain {
        edge,
        reason: BlendDomain::End,
    };
    let room = EPS_OFF / rail.motion.speed(&rail.section);
    let mut inner = range;
    for (at, cut) in inner.iter_mut().zip(&cuts) {
        if let Some(cut) = cut.filter(|cut| !cut.single) {
            *at = cut.clear;
        }
    }
    let apart = inner != range && inner[1] - inner[0] > room;
    if !apart {
        inner = range;
    }
    let mut piece = |from: f64, to: f64, cuts: [Option<Cut>; 2]| {
        let turns = matches!(rail.motion, Motion::Turn { .. });
        if turns && cuts.iter().any(Option::is_some) && to - from >= MOST_TURN {
            return Err(refuse.clone());
        }
        let cell = swept(brep, rail, Some((from, to)), job, labels)
            .map_err(|error| BlendError::Tool { edge, error })?;
        let own = [0, 1].map(|_| labels.face(FaceTag::Cap(job)));
        trim(rail, cell, cuts, own)
    };
    if !apart {
        return piece(range[0], range[1], cuts);
    }
    let split = [0, 1].map(|end| inner[end] != range[end]);
    let mut cells = Vec::with_capacity(3);
    if split[0] {
        cells.push(piece(range[0], inner[0], [cuts[0], None])?);
    }
    let middle = [0, 1].map(|end| cuts[end].filter(|_| !split[end]));
    cells.push(piece(inner[0], inner[1], middle)?);
    if split[1] {
        cells.push(piece(inner[1], range[1], [None, cuts[1]])?);
    }
    let joints: Vec<Joint> = (1..cells.len()).map(|k| [(k - 1, 1), (k, 0)]).collect();
    let whole = glue(&cells, &joints).map_err(|error| BlendError::Tool { edge, error })?;
    let section = &rail.section;
    let points = [section.corner, section.blend.from, section.blend.to];
    let mut caps = Vec::with_capacity(2);
    for end in 0..2 {
        caps.push(if cuts[end].is_some() {
            None
        } else {
            let there = points.map(|p| rail.motion.at(range[end], p));
            Some(find_cap(&whole, there).ok_or(refuse.clone())?)
        });
    }
    Ok(Cell { brep: whole, caps })
}

/// Cut the ends of `cell` that have a cut; it was built with those ends
/// extended. The face made at each end gets that end's label.
///
/// Certified afterwards: one piece is left, nothing of an extension's end
/// remains, the ends without a cut are whole, and each carrier has cut one
/// face, so it has crossed the tool once and at that end.
fn trim(
    rail: &Rail,
    cell: Cell,
    cuts: [Option<Cut>; 2],
    own: [FaceId; 2],
) -> Result<Cell, BlendError> {
    if cuts.iter().all(Option::is_none) {
        return Ok(cell);
    }
    let edge = rail.edge;
    let refuse = BlendError::OutsideDomain {
        edge,
        reason: BlendDomain::End,
    };
    let mut brep = cell.brep.clone();
    for (cut, label) in cuts.iter().zip(own) {
        let Some(cut) = cut else {
            continue;
        };
        let (mut region, op) =
            beside(cut, &brep).map_err(|error| BlendError::Tool { edge, error })?;
        for face in &mut region.faces {
            face.sources = vec![label];
        }
        brep = boolean(&brep, &region, op).map_err(|error| BlendError::Boolean { edge, error })?;
    }
    if brep.solids.len() != 1 {
        return Err(refuse);
    }
    let mut caps = Vec::with_capacity(2);
    for ((cap, cut), label) in cell.caps.iter().zip(cuts).zip(own) {
        let cap = cap.ok_or(refuse.clone())?;
        if cut.is_none() {
            // An end that was not cut keeps its cross-section.
            let points = cap.vertices.map(|v| cell.brep.vertices[v].point);
            caps.push(Some(find_cap(&brep, points).ok_or(refuse.clone())?));
            continue;
        }
        let made = brep.faces.iter().filter(|f| f.sources.contains(&label));
        if left(&cell, &cap, &brep) || made.count() != 1 {
            return Err(refuse);
        }
        caps.push(None);
    }
    Ok(Cell { brep, caps })
}
