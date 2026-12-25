//! From edges to tools to the blended solid.
//!
//! One pass blends a set of edges of one solid: it solves each edge's
//! section, decides how each tool ends, joins the tools of smoothly
//! connected edges and of corner patches, and applies the joined tools one
//! after another. Where three blended edges of both kinds (convex and
//! concave) meet at a vertex, the edge that is alone in its kind is blended
//! by an earlier pass; its blend face then separates the two others, and the
//! later pass blends them together with the edge that the first blend left
//! between them.

use kgeom::frame::Frame;

use super::cell::{Cell, Joint, glue, swept};
use super::corner::{Meeting, NoSeat, Seat, corner, seat};
use super::ends::{Cut, End, Stopped, beyond, ended, ending, faces_at, mitre, open, stopped};
use super::rail::{Motion, Rail, rail};
use super::section::Size;
use super::trace::{EdgeTag, FaceTag, Labels};
use super::{ALIGNED, BlendDomain, BlendError, CONTAINED, FaceOrigin};
use crate::boolean::{BoolOp, boolean};
use crate::brep::{Brep, EdgeIx, EdgeSpan, FaceIx, VertexIx};
use crate::build::BuildError;
use crate::geom::Fr;
use crate::query::bounds::{Bounds, loose_bounds_in};

/// One edge to blend in a pass.
#[derive(Debug, Clone)]
pub(super) struct Job {
    /// The edge, in the pass's input.
    pub(super) edge: EdgeIx,
    /// What the blend face replaces, in the caller's solid.
    pub(super) origin: FaceOrigin,
    /// The caller's edge to name in a refusal.
    pub(super) report: EdgeIx,
    /// The caller's vertices the edge ended at before an earlier pass cut it
    /// back; the edges that met there may still overlap in a mitre.
    pub(super) near: Vec<VertexIx>,
}

/// What is asked of every edge of a pass.
#[derive(Debug, Clone)]
pub(super) struct Order {
    pub(super) size: Size,
    /// The faces the size's first number is measured on.
    pub(super) reference: Option<Vec<usize>>,
}

/// A solid with the lineage of its entities to the caller's solid.
#[derive(Debug, Clone)]
pub(super) struct Traced {
    pub(super) brep: Brep,
    pub(super) faces: Vec<Vec<FaceOrigin>>,
    pub(super) vertices: Vec<Option<VertexIx>>,
}

/// End `end` of the edge of job `job`.
type JobEnd = (usize, usize);

impl Traced {
    /// A solid that is its own source.
    pub(super) fn itself(brep: Brep) -> Self {
        Self {
            faces: (0..brep.faces.len())
                .map(|face| vec![FaceOrigin::Face(FaceIx(face))])
                .collect(),
            vertices: (0..brep.vertices.len())
                .map(|vertex| Some(VertexIx(vertex)))
                .collect(),
            brep,
        }
    }
}

/// Blended edges by end vertex, in the order given.
fn meetings(rails: &[Rail]) -> Vec<(VertexIx, Vec<JobEnd>)> {
    let mut out: Vec<(VertexIx, Vec<JobEnd>)> = Vec::new();
    for (job, rail) in rails.iter().enumerate() {
        let Some((_, vertices)) = rail.span else {
            continue;
        };
        for (end, vertex) in vertices.into_iter().enumerate() {
            match out.iter_mut().find(|(at, _)| *at == vertex) {
                Some((_, members)) => members.push((job, end)),
                None => out.push((vertex, vec![(job, end)])),
            }
        }
    }
    out
}

/// A corner patch to build.
pub(super) struct Patch {
    vertex: VertexIx,
    members: [JobEnd; 3],
    seat: Seat,
}

fn meeting<'a>(
    input: &Brep,
    rails: &'a [Rail],
    vertex: VertexIx,
    members: [JobEnd; 3],
) -> Meeting<'a> {
    Meeting {
        vertex: input.vertices[vertex.0].point,
        rails: members.map(|(job, _)| &rails[job]),
        ends: members.map(|(_, end)| end),
        jobs: members.map(|(job, _)| job),
    }
}

/// How one end of a tool is made.
#[derive(Debug, Clone, Copy)]
enum Stop {
    /// Flat at the vertex.
    Flat,
    /// Flat at the vertex and joined to another tool's end.
    Joined(JobEnd),
    /// Flat at this parameter and joined to cross-section `.2` of patch `.1`.
    Corner(f64, usize, usize),
    /// Extended past the vertex, to be cut.
    Cut,
}

/// Blend the edges of `jobs` on `site`.
pub(super) fn run(site: &Traced, jobs: &[Job], order: &Order) -> Result<Traced, BlendError> {
    let input = &site.brep;
    let rails = jobs
        .iter()
        .map(|job| {
            rail(
                input,
                job.edge,
                job.report,
                order.size,
                order.reference.as_deref(),
            )
        })
        .collect::<Result<Vec<Rail>, _>>()?;
    let rolls = matches!(order.size, Size::Radius(_));
    let mut patches = Vec::new();
    // `before[j]`: jobs that must be blended before job `j`.
    let mut before: Vec<Vec<usize>> = vec![Vec::new(); jobs.len()];
    let mut mixed: Vec<VertexIx> = Vec::new();
    let meetings = meetings(&rails);
    for (vertex, members) in &meetings {
        if members.len() < 3 {
            continue;
        }
        let refuse = BlendError::OutsideDomain {
            edge: rails[members[0].0].edge,
            reason: BlendDomain::Corner,
        };
        let three = <[JobEnd; 3]>::try_from(members.as_slice()).ok();
        let Some(three) = three.filter(|_| faces_at(input, *vertex).len() == 3) else {
            if rolls {
                return Err(refuse);
            }
            // Flat blends end on the other faces or are refused there.
            continue;
        };
        let convex = three.map(|(job, _)| rails[job].convex);
        if let Some(alone) = (0..3).find(|i| {
            convex[*i] != convex[(i + 1) % 3] && convex[(i + 1) % 3] == convex[(i + 2) % 3]
        }) {
            mixed.push(*vertex);
            for (index, (job, _)) in three.into_iter().enumerate() {
                if index != alone {
                    before[job].push(three[alone].0);
                }
            }
        } else if rolls {
            let meeting = meeting(input, &rails, *vertex, three);
            let seat = seat(input, &meeting).map_err(|why| match why {
                NoSeat::Shape => refuse,
                NoSeat::TooLarge => BlendError::Interference {
                    edge: rails[three[0].0].edge,
                },
            })?;
            patches.push(Patch {
                vertex: *vertex,
                members: three,
                seat,
            });
        }
    }
    if !mixed.is_empty() {
        return in_passes(site, jobs, order, &rails, &before, &mixed, &meetings);
    }

    let mut labels = Labels::new().ok_or(BlendError::InvalidIndex)?;
    let labelled = labels.label(input);
    let (cells, joints) = cells(input, &rails, &patches, &meetings, &mut labels)?;
    let tools = tools(&rails, &patches, &cells, &joints)?;
    apart(site, jobs, &rails, &patches, &cells, &joints)?;
    let mut blended = apply(&labelled, &rails, &patches, &cells, &tools)?;
    let mitres = mitres(input, &rails, &meetings, &mut labels)?;
    overlaps(input, &rails, &mitres)?;
    let mut current = None;
    for piece in &mitres {
        let rail = &rails[piece.members[0].0];
        let next = place(
            &blended,
            current.as_ref(),
            &piece.brep,
            rail.convex,
            rail.edge,
        )?;
        current = Some(next);
    }
    blended = current.unwrap_or(blended);
    let faces = lineage(&blended, &labels, site, jobs, &rails, &patches)?;
    let vertices = (0..blended.vertices.len())
        .map(|vertex| {
            let kept = labels.vertex_tag(&blended, vertex)?;
            site.vertices[kept]
        })
        .collect();
    labels.restore(&mut blended, input);
    Ok(Traced {
        brep: blended,
        faces,
        vertices,
    })
}

/// Blend the edges that must come first, then the others with the edges the
/// first blends left between them.
fn in_passes(
    site: &Traced,
    jobs: &[Job],
    order: &Order,
    rails: &[Rail],
    before: &[Vec<usize>],
    mixed: &[VertexIx],
    meetings: &[(VertexIx, Vec<JobEnd>)],
) -> Result<Traced, BlendError> {
    let input = &site.brep;
    let leads: Vec<usize> = (0..jobs.len())
        .filter(|job| before[*job].is_empty() && before.iter().any(|list| list.contains(job)))
        .collect();
    if leads.is_empty() {
        let first = before.iter().position(|list| !list.is_empty()).unwrap_or(0);
        return Err(BlendError::OutsideDomain {
            edge: jobs[first].report,
            reason: BlendDomain::Corner,
        });
    }
    // Follow this pass's own entities through the first blends.
    let first: Vec<Job> = leads
        .iter()
        .map(|&job| Job {
            origin: FaceOrigin::Edge(jobs[job].edge),
            near: Vec::new(),
            ..jobs[job].clone()
        })
        .collect();
    let mut labels = Labels::new().ok_or(BlendError::InvalidIndex)?;
    let marked = Traced::itself(labels.label(input));
    let mut half = run(&marked, &first, order)?;
    let mut rest: Vec<Job> = Vec::new();
    let mut pieces: Vec<Vec<usize>> = vec![Vec::new(); jobs.len()];
    for (index, job) in jobs.iter().enumerate() {
        if leads.contains(&index) {
            continue;
        }
        pieces[index] = (0..half.brep.edges.len())
            .filter(|edge| {
                let tags = labels.edge_tags(&half.brep, *edge);
                tags.contains(&EdgeTag::Kept(job.edge.0))
            })
            .collect();
        if pieces[index].is_empty() {
            return Err(BlendError::Interference { edge: job.report });
        }
        let near = touched_vertices(site, job, &rails[index]);
        rest.extend(pieces[index].iter().map(|&edge| Job {
            edge: EdgeIx(edge),
            near: near.clone(),
            ..job.clone()
        }));
    }
    // The edge a first blend left between two others, where the ball or the
    // chamfer has to turn from one to the other.
    let rolls = matches!(order.size, Size::Radius(_));
    for (vertex, members) in meetings {
        let Some(&(lead, _)) = members.iter().find(|(job, _)| leads.contains(job)) else {
            continue;
        };
        if members.len() != 3 || !(rolls || mixed.contains(vertex)) {
            continue;
        }
        for edge in between(&half, rails, jobs, lead, members, &pieces) {
            if rest.iter().all(|job| job.edge != edge) {
                rest.push(Job {
                    edge,
                    origin: site.vertices[vertex.0].map_or(jobs[lead].origin, FaceOrigin::Vertex),
                    report: jobs[lead].report,
                    near: site.vertices[vertex.0].into_iter().collect(),
                });
            }
        }
    }
    let order = Order {
        size: order.size,
        reference: order.reference.as_ref().map(|faces| {
            (0..half.brep.faces.len())
                .filter(|face| {
                    half.faces[*face].iter().any(|origin| {
                        matches!(origin, FaceOrigin::Face(face) if faces.contains(&face.0))
                    })
                })
                .collect()
        }),
    };
    labels.restore(&mut half.brep, input);
    run(&to_caller(half, site, jobs), &rest, &order)
}

/// The edges the blend of `lead` left between the other two `members`:
/// beside the blend face and the face opposite the lead, from one of the
/// others' remaining `pieces` to the other's.
fn between(
    half: &Traced,
    rails: &[Rail],
    jobs: &[Job],
    lead: usize,
    members: &[JobEnd],
    pieces: &[Vec<usize>],
) -> Vec<EdgeIx> {
    let ends = |edge: usize| match half.brep.edges[edge].span {
        EdgeSpan::Bounded { vertices, .. } => Some(vertices),
        EdgeSpan::Ring => None,
    };
    let touched: Vec<VertexIx> = members
        .iter()
        .filter(|(job, _)| *job != lead)
        .flat_map(|(job, _)| &pieces[*job])
        .filter_map(|&edge| ends(edge))
        .flatten()
        .collect();
    let third = members
        .iter()
        .flat_map(|(job, _)| rails[*job].faces)
        .find(|face| !rails[lead].faces.contains(face));
    let Some(third) = third else {
        return Vec::new();
    };
    let around = |origin: FaceOrigin| -> Vec<usize> {
        let faces = half.brep.faces.iter().zip(&half.faces);
        faces
            .filter(|(_, origins)| origins.contains(&origin))
            .flat_map(|(face, _)| face.loops.iter().flat_map(|lp| &lp.uses))
            .map(|use_| use_.edge.0)
            .collect()
    };
    let blend = around(FaceOrigin::Edge(jobs[lead].edge));
    let opposite = around(FaceOrigin::Face(FaceIx(third)));
    (0..half.brep.edges.len())
        .filter(|edge| {
            blend.contains(edge)
                && opposite.contains(edge)
                && ends(*edge).is_some_and(|ends| ends.iter().all(|end| touched.contains(end)))
        })
        .map(EdgeIx)
        .collect()
}

/// Rewrite the lineage of a first pass from this pass's entities to the
/// caller's.
fn to_caller(half: Traced, site: &Traced, jobs: &[Job]) -> Traced {
    let mapped = |origin: &FaceOrigin| -> Vec<FaceOrigin> {
        match origin {
            FaceOrigin::Face(face) => site.faces[face.0].clone(),
            FaceOrigin::Edge(edge) => jobs
                .iter()
                .filter(|job| job.edge == *edge)
                .map(|job| job.origin)
                .collect(),
            FaceOrigin::Vertex(vertex) => site.vertices[vertex.0]
                .map(FaceOrigin::Vertex)
                .into_iter()
                .collect(),
        }
    };
    let faces = half.faces.iter().map(|origins| {
        let mut out = Vec::new();
        for origin in origins {
            merge(&mut out, &mapped(origin));
        }
        out
    });
    let vertices = half
        .vertices
        .iter()
        .map(|vertex| vertex.and_then(|vertex| site.vertices[vertex.0]));
    Traced {
        faces: faces.collect(),
        vertices: vertices.collect(),
        brep: half.brep,
    }
}

/// The caller's vertices an edge ends at, or ended at before earlier passes.
fn touched_vertices(site: &Traced, job: &Job, rail: &Rail) -> Vec<VertexIx> {
    let ends = rail.span.map_or(Vec::new(), |(_, ends)| ends.to_vec());
    let own = ends
        .into_iter()
        .filter_map(|vertex| site.vertices[vertex.0]);
    job.near.iter().copied().chain(own).collect()
}

fn merge(into: &mut Vec<FaceOrigin>, more: &[FaceOrigin]) {
    for origin in more {
        if !into.contains(origin) {
            into.push(*origin);
        }
    }
}

/// Build the tool cells: one per job, then one per patch; and where they
/// join.
fn cells(
    input: &Brep,
    rails: &[Rail],
    patches: &[Patch],
    meetings: &[(VertexIx, Vec<JobEnd>)],
    labels: &mut Labels,
) -> Result<(Vec<Cell>, Vec<Joint>), BlendError> {
    let mut cells = Vec::with_capacity(rails.len() + patches.len());
    let mut joints: Vec<Joint> = Vec::new();
    for (job, rail) in rails.iter().enumerate() {
        let edge = rail.edge;
        let tool_error = |error| BlendError::Tool { edge, error };
        let Some(((start, stop), vertices)) = rail.span else {
            cells.push(swept(input, rail, None, job, labels).map_err(tool_error)?);
            continue;
        };
        let mut range = [start, stop];
        let mut stops = [Stop::Flat; 2];
        let mut cuts: [Option<Cut>; 2] = [None, None];
        let mut free = [[false; 2]; 2];
        for end in 0..2 {
            let patch = patches.iter().enumerate().find_map(|(index, patch)| {
                let slot = patch.members.iter().position(|at| *at == (job, end))?;
                Some(Stop::Corner(patch.seat.at[slot], index, slot))
            });
            stops[end] = match patch {
                Some(stop) => stop,
                None => match ending(input, rail, end)? {
                    End::Smooth => match next(rails, meetings, vertices[end], (job, end)) {
                        Some(other) => Stop::Joined(other),
                        None => {
                            free[end] = [true; 2];
                            Stop::Flat
                        }
                    },
                    end_on @ (End::Across(face) | End::Cut(face)) => {
                        let flat = matches!(end_on, End::Across(_));
                        match stopped(input, rail, end, face, flat)? {
                            Stopped::Flat(sides) => {
                                free[end] = sides;
                                Stop::Flat
                            }
                            Stopped::Cut(cut) => {
                                range[end] = cut.to;
                                cuts[end] = Some(cut);
                                Stop::Cut
                            }
                        }
                    }
                },
            };
            match stops[end] {
                Stop::Flat | Stop::Cut => {}
                Stop::Joined(other) => {
                    // Each joint is found from both sides.
                    if (job, end) < other {
                        joints.push([(job, end), other]);
                    }
                }
                Stop::Corner(at, index, slot) => {
                    range[end] = at;
                    joints.push([(job, end), (rails.len() + index, slot)]);
                }
            }
        }
        // Setbacks from both ends must leave a piece of the edge.
        let speed = rail.motion.speed(&rail.section);
        if (range[1] - range[0]) * speed <= crate::numeric::EPS_OFF {
            return Err(BlendError::Interference { edge });
        }
        let mut cell = ended(input, rail, range, cuts, job, labels)?;
        for (cap, free) in cell.caps.iter().zip(free) {
            if let Some(cap) = cap {
                let label = labels.face(FaceTag::Cap(job, free));
                cell.brep.faces[cap.face].sources = vec![label];
            }
        }
        cells.push(cell);
    }
    for (index, patch) in patches.iter().enumerate() {
        let meeting = meeting(input, rails, patch.vertex, patch.members);
        let edge = meeting.rails[0].edge;
        cells.push(
            corner(input, &meeting, &patch.seat, index, labels)
                .map_err(|error| BlendError::Tool { edge, error })?,
        );
    }
    Ok((cells, joints))
}

/// What two tools leave out between them at an open vertex.
struct Mitre {
    members: [JobEnd; 2],
    /// The face each member's edge ends on: the other member's own.
    faces: [usize; 2],
    brep: Brep,
}

/// The pieces missing where two blended edges meet at an open vertex: the
/// top edges beside the inner corner of an L, or the foot of a boss around
/// its corner. They lie outside every tool and are applied last.
fn mitres(
    input: &Brep,
    rails: &[Rail],
    meetings: &[(VertexIx, Vec<JobEnd>)],
    labels: &mut Labels,
) -> Result<Vec<Mitre>, BlendError> {
    let mut out = Vec::new();
    for (_, members) in meetings {
        let [a, b] = members[..] else {
            continue;
        };
        let (first, second) = (&rails[a.0], &rails[b.0]);
        let past = |rail: &Rail, end: usize, other: &Rail| -> Result<_, BlendError> {
            Ok(match ending(input, rail, end)? {
                End::Across(face) | End::Cut(face) => {
                    (open(input, rail, end, face) && other.faces.contains(&face)).then_some(face)
                }
                End::Smooth => None,
            })
        };
        if first.convex == second.convex
            && let Some(over) = past(first, a.1, second)?
            && let Some(under) = past(second, b.1, first)?
        {
            out.push(Mitre {
                members: [a, b],
                faces: [over, under],
                brep: mitre(input, [first, second], [a.1, b.1], [a.0, b.0], labels)?,
            });
        }
    }
    Ok(out)
}

/// Certify that mitres reaching into each other agree.
///
/// Beside a short edge `C` between edges `A` and `B` the mitres `A ∩ C` and
/// `C ∩ B` may overlap. Where both ends of `C` lie open, all three blends
/// bound the region together, so the part of each mitre beyond both ends
/// must be exactly what the two have in common.
fn overlaps(input: &Brep, rails: &[Rail], mitres: &[Mitre]) -> Result<(), BlendError> {
    for (index, second) in mitres.iter().enumerate() {
        for first in &mitres[..index] {
            let edge = rails[second.members[0].0].edge;
            let volume = |solid: &Brep| {
                if solid.solids.is_empty() {
                    return Ok(0.0);
                }
                crate::measure::volume(solid).map_err(|_| BlendError::Measure { edge })
            };
            let common = boolean(&first.brep, &second.brep, BoolOp::Intersect)
                .map_err(|error| BlendError::Boolean { edge, error })?;
            if common.solids.is_empty() {
                continue;
            }
            let common = volume(&common)?;
            let mut shared = false;
            for (piece, other) in [(first, second), (second, first)] {
                for side in 0..2 {
                    let (job, end) = other.members[side];
                    if !piece.members.iter().any(|(own, _)| *own == job) {
                        continue;
                    }
                    shared = true;
                    let face = other.faces[side];
                    let deep = beyond(input, &rails[job], end, face, &piece.brep)?;
                    let whole = volume(&piece.brep)?;
                    if (volume(&deep)? - common).abs() > CONTAINED * whole {
                        return Err(BlendError::Interference { edge });
                    }
                }
            }
            if !shared {
                return Err(BlendError::Interference { edge });
            }
        }
    }
    Ok(())
}

/// The blended edge that continues `at` smoothly beyond `vertex`.
fn next(
    rails: &[Rail],
    meetings: &[(VertexIx, Vec<JobEnd>)],
    vertex: VertexIx,
    at: JobEnd,
) -> Option<JobEnd> {
    let along = rails[at.0].outgoing(at.1)?;
    let (_, members) = meetings.iter().find(|(here, _)| *here == vertex)?;
    members.iter().copied().find(|other| {
        *other != at
            && rails[other.0]
                .outgoing(other.1)
                .is_some_and(|way| way.dot(along) < 0.0 && way.cross(along).norm() <= ALIGNED)
    })
}

/// A tool to apply: its cells, joined.
struct Tool {
    cells: Vec<usize>,
    brep: Brep,
    convex: bool,
}

/// Name of a cell in a refusal: its edge, or its corner's first edge.
fn named(rails: &[Rail], patches: &[Patch], cell: usize) -> EdgeIx {
    match rails.get(cell) {
        Some(rail) => rail.edge,
        None => rails[patches[cell - rails.len()].members[0].0].edge,
    }
}

/// Join the cells into connected tools, in the order of their first edges.
fn tools(
    rails: &[Rail],
    patches: &[Patch],
    cells: &[Cell],
    joints: &[Joint],
) -> Result<Vec<Tool>, BlendError> {
    let mut group: Vec<usize> = (0..cells.len()).collect();
    for [(a, _), (b, _)] in joints {
        let (a, b) = (group[*a], group[*b]);
        for slot in &mut group {
            if *slot == a.max(b) {
                *slot = a.min(b);
            }
        }
    }
    let mut out = Vec::new();
    for lead in 0..cells.len() {
        if group[lead] != lead {
            continue;
        }
        let members: Vec<usize> = (0..cells.len()).filter(|c| group[*c] == lead).collect();
        let place = |cell: usize| members.iter().position(|member| *member == cell);
        let inner: Vec<Joint> = joints
            .iter()
            .filter_map(|[(a, i), (b, j)]| Some([(place(*a)?, *i), (place(*b)?, *j)]))
            .collect();
        let own: Vec<Cell> = members.iter().map(|cell| cells[*cell].clone()).collect();
        let edge = named(rails, patches, lead);
        let brep = glue(&own, &inner).map_err(|error| match error {
            // Tools of a chain that do not meet: the section changes.
            BuildError::Geometry(_) => BlendError::OutsideDomain {
                edge,
                reason: BlendDomain::End,
            },
            error => BlendError::Tool { edge, error },
        })?;
        out.push(Tool {
            cells: members,
            brep,
            convex: rails[lead].convex,
        });
    }
    Ok(out)
}

/// Refuse blends that run into each other: the tools of edges without a
/// common vertex may not overlap. (Tools of edges sharing a vertex may; that
/// is their mitre.) Beside a short edge between them they may, as long as
/// the tool of that edge covers all they have in common: then the three
/// blends meet as they would two by two.
fn apart(
    site: &Traced,
    jobs: &[Job],
    rails: &[Rail],
    patches: &[Patch],
    cells: &[Cell],
    joints: &[Joint],
) -> Result<(), BlendError> {
    let world = Fr::of(&Frame::world());
    let vertices = |cell: usize| -> Vec<VertexIx> {
        match rails.get(cell) {
            Some(rail) => touched_vertices(site, &jobs[cell], rail),
            None => {
                let at = patches[cell - rails.len()].vertex;
                site.vertices[at.0].into_iter().collect()
            }
        }
    };
    let here = |cell: usize| -> Vec<VertexIx> {
        match rails.get(cell) {
            Some(rail) => rail.span.map_or(Vec::new(), |(_, ends)| ends.to_vec()),
            None => vec![patches[cell - rails.len()].vertex],
        }
    };
    let convex = |cell: usize| match rails.get(cell) {
        Some(rail) => rail.convex,
        None => rails[patches[cell - rails.len()].members[0].0].convex,
    };
    let mut boxes = Vec::with_capacity(cells.len());
    for (index, cell) in cells.iter().enumerate() {
        let edge = named(rails, patches, index);
        boxes.push(loose_bounds_in(&cell.brep, &world).map_err(|_| BlendError::Measure { edge })?);
    }
    let clear = |a: &Bounds, b: &Bounds| {
        let gap = crate::numeric::EPS_OFF;
        a.min.x > b.max.x + gap
            || b.min.x > a.max.x + gap
            || a.min.y > b.max.y + gap
            || b.min.y > a.max.y + gap
            || a.min.z > b.max.z + gap
            || b.min.z > a.max.z + gap
    };
    let joined = |a: usize, b: usize| {
        joints
            .iter()
            .any(|[(p, _), (q, _)]| (*p, *q) == (a, b) || (*p, *q) == (b, a))
    };
    // Whether two cells share a vertex of this pass, or one of the caller's.
    let meet = |a: usize, b: usize| {
        let share = |f: &dyn Fn(usize) -> Vec<VertexIx>| {
            let own = f(b);
            f(a).iter().any(|vertex| own.contains(vertex))
        };
        share(&here) || share(&vertices)
    };
    for b in 0..cells.len() {
        for a in 0..b {
            // One adds outside the solid, the other removes inside.
            if convex(a) != convex(b) || joined(a, b) || clear(&boxes[a], &boxes[b]) {
                continue;
            }
            if meet(a, b) {
                continue;
            }
            let edge = named(rails, patches, b);
            let act = |x: &Brep, y: &Brep, op| {
                boolean(x, y, op).map_err(|error| BlendError::Boolean { edge, error })
            };
            let mut common = act(&cells[a].brep, &cells[b].brep, BoolOp::Intersect)?;
            for (c, between) in cells.iter().enumerate() {
                if common.solids.is_empty() {
                    break;
                }
                if c != a && c != b && convex(c) == convex(a) && meet(a, c) && meet(c, b) {
                    common = act(&common, &between.brep, BoolOp::Subtract)?;
                }
            }
            if !common.solids.is_empty() {
                return Err(BlendError::Interference { edge });
            }
        }
    }
    Ok(())
}

/// Apply a joined tool in pieces, where the engine has given `refusal` for
/// the whole.
///
/// The cells' cross-sections, gone from the whole, are planes the engine may
/// need to prove that faces on surfaces crossing in a curve it cannot
/// represent touch at a vertex only. Which of them it has depends on what is
/// already gone, so the order matters to it: corner patches and pieces around
/// arcs, which cross their neighbours' carriers, go first while the faces
/// beside them are whole; if that is refused as well they go last. Every
/// order removes or adds the same region.
fn cell_by_cell(
    input: &Brep,
    earlier: Option<&Brep>,
    rails: &[Rail],
    patches: &[Patch],
    cells: &[Cell],
    tool: &Tool,
    refusal: BlendError,
) -> Result<Brep, BlendError> {
    let rank = |cell: usize| match rails.get(cell) {
        None => 0,
        Some(rail) if matches!(rail.motion, Motion::Turn { .. }) => 1,
        Some(_) => 2,
    };
    let mut order = tool.cells.clone();
    order.sort_by_key(|cell| (rank(*cell), *cell));
    for _ in 0..2 {
        let mut current = earlier.cloned();
        let mut refused = false;
        for &cell in &order {
            let edge = named(rails, patches, cell);
            let piece = &cells[cell].brep;
            // Cells of one tool do not overlap: without earlier tools each
            // moves its own volume from what is there.
            let placed = match (earlier, &current) {
                (None, Some(so_far)) => place(so_far, None, piece, tool.convex, edge),
                _ => place(input, current.as_ref(), piece, tool.convex, edge),
            };
            match placed {
                Ok(next) => current = Some(next),
                Err(BlendError::Boolean { .. }) => {
                    refused = true;
                    break;
                }
                Err(other) => return Err(other),
            }
        }
        if let Some(made) = current.filter(|_| !refused) {
            return Ok(made);
        }
        order.reverse();
    }
    Err(refusal)
}

/// Apply every tool in turn, whole or, where the engine refuses that, cell by
/// cell.
fn apply(
    input: &Brep,
    rails: &[Rail],
    patches: &[Patch],
    cells: &[Cell],
    tools: &[Tool],
) -> Result<Brep, BlendError> {
    let mut result: Option<Brep> = None;
    for tool in tools {
        let lead = named(rails, patches, tool.cells[0]);
        let whole = place(input, result.as_ref(), &tool.brep, tool.convex, lead);
        let next = match whole {
            Err(BlendError::Boolean { edge, error }) if tool.cells.len() > 1 => {
                let refusal = BlendError::Boolean { edge, error };
                cell_by_cell(input, result.as_ref(), rails, patches, cells, tool, refusal)?
            }
            Err(BlendError::Interference { edge }) => {
                // Name the edge at fault when one alone already does not fit.
                let mut alone = tool.cells.iter().filter_map(|cell| {
                    let rail = rails.get(*cell)?;
                    let piece = &cells[*cell].brep;
                    match place(input, None, piece, rail.convex, rail.edge) {
                        Err(BlendError::Interference { edge }) => Some(edge),
                        _ => None,
                    }
                });
                let edge = alone.next().unwrap_or(edge);
                return Err(BlendError::Interference { edge });
            }
            other => other?,
        };
        result = Some(next);
    }
    Ok(result.unwrap_or_else(|| input.clone()))
}

/// Remove `tool` from (or add it to) `current`, the input with earlier tools
/// applied. Applied to the input alone it must move exactly its own volume.
pub(super) fn place(
    input: &Brep,
    current: Option<&Brep>,
    tool: &Brep,
    convex: bool,
    edge: EdgeIx,
) -> Result<Brep, BlendError> {
    let volume =
        |solid: &Brep| crate::measure::volume(solid).map_err(|_| BlendError::Measure { edge });
    let (op, sign) = if convex {
        (BoolOp::Subtract, -1.0)
    } else {
        (BoolOp::Unite, 1.0)
    };
    let act = |target: &Brep| {
        boolean(target, tool, op).map_err(|error| BlendError::Boolean { edge, error })
    };
    let alone = act(input)?;
    let (before, moved) = (volume(input)?, volume(tool)?);
    let expected = before + sign * moved;
    if alone.solids.len() != input.solids.len()
        || (volume(&alone)? - expected).abs() > CONTAINED * before.abs().max(moved)
    {
        return Err(BlendError::Interference { edge });
    }
    let next = match current {
        None => alone,
        Some(current) => act(current)?,
    };
    if next.solids.len() != input.solids.len() {
        return Err(BlendError::Interference { edge });
    }
    Ok(next)
}

/// The job, if any, whose tool ends on one of the two `faces` of an edge that
/// was not there before while the other is a neighbour of its blend.
fn cut_short(rails: &[Rail], tags: &[Vec<FaceTag>], faces: &[usize]) -> Option<usize> {
    let [a, b] = faces[..] else {
        return None;
    };
    [(a, b), (b, a)].into_iter().find_map(|(end, side)| {
        tags[end].iter().find_map(|tag| match tag {
            FaceTag::Cap(job, free) => (0..2)
                .any(|own| {
                    !free[own] && tags[side].contains(&FaceTag::Kept(rails[*job].faces[own]))
                })
                .then_some(*job),
            _ => None,
        })
    })
}

/// Read what every face of the result comes from, and check that every
/// blend lies on, and still meets, both faces it was made between.
///
/// A tool's strips lie on the carriers of the two neighbours. Where a strip
/// lies on the neighbour itself, it and the neighbour vanish together; a
/// piece of strip in the result is a place where the tool has left the
/// neighbour, over a hole it has bridged or past the neighbour's end.
///
/// The other way round, a new edge between a neighbour and a face the tool
/// ends on is a place where the neighbour goes on beside the blend: the tool
/// has stopped before the neighbour did and has left a sliver.
///
/// The contact of a blend with a neighbour may be cut short by other blends,
/// but it must exist, and beyond it there must be the neighbour itself: a
/// blend that reaches exactly to the far side of a face moves its own volume
/// and yet leaves nothing of the face to be tangent to.
pub(super) fn lineage(
    result: &Brep,
    labels: &Labels,
    site: &Traced,
    jobs: &[Job],
    rails: &[Rail],
    patches: &[Patch],
) -> Result<Vec<Vec<FaceOrigin>>, BlendError> {
    let tags: Vec<Vec<FaceTag>> = (0..result.faces.len())
        .map(|face| labels.face_tags(result, face))
        .collect();
    for tag in tags.iter().flatten() {
        if let FaceTag::Strip(job) = tag {
            return Err(BlendError::Interference {
                edge: rails[*job].edge,
            });
        }
    }
    let mut beside: Vec<Vec<usize>> = vec![Vec::new(); result.edges.len()];
    for (face, data) in result.faces.iter().enumerate() {
        for use_ in data.loops.iter().flat_map(|lp| lp.uses.iter()) {
            beside[use_.edge.0].push(face);
        }
    }
    let mut met = vec![[false; 2]; rails.len()];
    for (edge, faces) in beside.iter().enumerate() {
        let own = labels.edge_tags(result, edge);
        if own.is_empty()
            && let Some(job) = cut_short(rails, &tags, faces)
        {
            return Err(BlendError::Interference {
                edge: rails[job].edge,
            });
        }
        for tag in own {
            let EdgeTag::Contact(job, side) = tag else {
                continue;
            };
            let has = |tag: FaceTag| faces.iter().any(|face| tags[*face].contains(&tag));
            if !has(FaceTag::Blend(job)) || !has(FaceTag::Kept(rails[job].faces[side])) {
                return Err(BlendError::Interference {
                    edge: rails[job].edge,
                });
            }
            met[job][side] = true;
        }
    }
    for (job, rail) in rails.iter().enumerate() {
        let contacts = [rail.section.blend.from, rail.section.blend.to];
        for side in 0..2 {
            // A contact at a point of the axis is no edge.
            if !met[job][side] && !rail.motion.fixes(contacts[side]) {
                return Err(BlendError::Interference { edge: rail.edge });
            }
        }
    }
    let mut out = Vec::with_capacity(tags.len());
    for tags in tags {
        let mut origins = Vec::new();
        let mut made = Vec::new();
        for tag in tags {
            match tag {
                FaceTag::Kept(face) => merge(&mut origins, &site.faces[face]),
                FaceTag::Blend(job) => merge(&mut origins, &[jobs[job].origin]),
                FaceTag::Ball(patch) => {
                    let patch = &patches[patch];
                    let origin = site.vertices[patch.vertex.0]
                        .map_or(jobs[patch.members[0].0].origin, FaceOrigin::Vertex);
                    merge(&mut origins, &[origin]);
                }
                // A tool's end shows where a blend stops at a vertex the
                // edge could run past.
                FaceTag::Cap(job, _) => merge(&mut made, &[jobs[job].origin]),
                // Refused above.
                FaceTag::Strip(_) => {}
            }
        }
        if origins.is_empty() {
            origins = made;
        }
        out.push(origins);
    }
    Ok(out)
}
