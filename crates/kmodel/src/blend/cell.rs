//! Tool solids, built directly in the neutral form.
//!
//! A *cell* fills the region between an edge and its blend face over a range
//! of the edge: two strips on the neighbouring faces' own carriers, the
//! blend face, and a cross-section at each end. A section point on the axis
//! of a circular edge stays put, and the faces beside it come to a point
//! there. [`glue`] joins cells along equal cross-sections into one solid, so
//! a chain of edges that run smoothly into each other, or edges meeting in a
//! corner patch ([`super::corner`]), is one tool.

use kgeom::curve::Curve;
use kgeom::vec::{Point3, Vec3};
use ktopo::entity::{EdgeId, FaceId, Sense};

use super::rail::Rail;
use super::trace::{EdgeTag, FaceTag, Labels};
use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, BrepVertex,
    CurveIx, EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use crate::build::BuildError;
use crate::geom::Surface;

pub(super) const BROKEN: BuildError = BuildError::Geometry("blend tool boundary does not close");

/// Relative distance within which two computed copies of one point agree.
pub(super) const MATCH: f64 = 1.0e-9;

/// A cross-section closing a cell: its face, the corner and the two
/// contacts, and the edges corner–first, corner–second, first–second.
#[derive(Debug, Clone, Copy)]
pub(super) struct Cap {
    pub(super) face: usize,
    pub(super) vertices: [usize; 3],
    pub(super) edges: [usize; 3],
}

/// A tool piece and its cross-sections: at the start and the end of an edge,
/// or one per edge of a corner.
#[derive(Debug, Clone)]
pub(super) struct Cell {
    pub(super) brep: Brep,
    pub(super) caps: Vec<Option<Cap>>,
}

/// Assembles a boundary entity by entity.
#[derive(Default)]
pub(super) struct Shape {
    pub(super) brep: Brep,
}

impl Shape {
    pub(super) fn vertex(&mut self, point: Point3) -> usize {
        self.brep.vertices.push(BrepVertex {
            point,
            source: None,
        });
        self.brep.vertices.len() - 1
    }

    pub(super) fn edge(
        &mut self,
        curve: BrepCurve,
        bounds: Option<((f64, f64), [usize; 2])>,
        sources: Vec<EdgeId>,
    ) -> usize {
        self.brep.curves.push(curve);
        self.brep.edges.push(BrepEdge {
            curve: CurveIx(self.brep.curves.len() - 1),
            span: match bounds {
                Some((range, [from, to])) => EdgeSpan::Bounded {
                    range,
                    vertices: [VertexIx(from), VertexIx(to)],
                },
                None => EdgeSpan::Ring,
            },
            sources,
        });
        self.brep.edges.len() - 1
    }

    /// Direction in which an edge leaves `vertex`, one of its ends, and
    /// whether that is the edge's own direction.
    fn leaving(&self, edge: usize, vertex: usize) -> Option<(Vec3, bool)> {
        let data = &self.brep.edges[edge];
        let EdgeSpan::Bounded { range, vertices } = data.span else {
            return None;
        };
        let forward = vertices[0].0 == vertex;
        if !forward && vertices[1].0 != vertex {
            return None;
        }
        let t = if forward { range.0 } else { range.1 };
        let along = match &self.brep.curves[data.curve.0] {
            BrepCurve::Line(line) => line.dir(),
            BrepCurve::Circle(circle) => circle
                .frame()
                .z()
                .cross(circle.eval(t) - circle.frame().origin()),
            _ => return None,
        };
        Some((if forward { along } else { -along }, forward))
    }

    pub(super) fn face(
        &mut self,
        surface: BrepSurface,
        outward: Vec3,
        at: Point3,
        loops: Vec<BrepLoop>,
        label: FaceId,
    ) -> Result<usize, BuildError> {
        let natural = Surface::of(&surface).ok_or(BROKEN)?.normal_at(at);
        self.brep.surfaces.push(surface);
        self.brep.faces.push(BrepFace {
            surface: SurfaceIx(self.brep.surfaces.len() - 1),
            sense: if natural.dot(outward) > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            },
            loops,
            sources: vec![label],
        });
        Ok(self.brep.faces.len() - 1)
    }

    /// A face bounded by the closed chain `edges` starting at vertex
    /// `start`, where its first and last edge cross transversally and its
    /// outward normal is `outward`.
    pub(super) fn patch(
        &mut self,
        surface: BrepSurface,
        outward: Vec3,
        start: usize,
        edges: &[usize],
        label: FaceId,
    ) -> Result<usize, BuildError> {
        let (Some(&first), Some(&last)) = (edges.first(), edges.last()) else {
            return Err(BROKEN);
        };
        let (out, _) = self.leaving(first, start).ok_or(BROKEN)?;
        let (back, _) = self.leaving(last, start).ok_or(BROKEN)?;
        let mut order = edges.to_vec();
        if out.cross(back).dot(outward) < 0.0 {
            order.reverse();
        }
        let mut at = start;
        let mut uses = Vec::with_capacity(order.len());
        for edge in order {
            let (_, forward) = self.leaving(edge, at).ok_or(BROKEN)?;
            uses.push(EdgeUse {
                edge: EdgeIx(edge),
                sense: if forward {
                    Sense::Forward
                } else {
                    Sense::Reversed
                },
            });
            let EdgeSpan::Bounded { vertices, .. } = self.brep.edges[edge].span else {
                return Err(BROKEN);
            };
            at = vertices[usize::from(forward)].0;
        }
        if at != start {
            return Err(BROKEN);
        }
        let point = self.brep.vertices[start].point;
        self.face(surface, outward, point, vec![BrepLoop { uses }], label)
    }

    /// Close the shape as one solid without cavities.
    pub(super) fn close(mut self) -> Brep {
        self.brep.solids.push(BrepSolid {
            outer: BrepShell {
                faces: (0..self.brep.faces.len()).map(FaceIx).collect(),
            },
            cavities: Vec::new(),
        });
        self.brep
    }
}

/// Direction out of the tool on the blend at its first (`false`) or second
/// contact, in the section.
fn blend_outward(rail: &Rail, second: bool) -> kgeom::vec::Vec2 {
    let blend = &rail.section.blend;
    let at = if second { blend.to } else { blend.from };
    match blend.round {
        Some((center, ..)) => center - at,
        None => {
            let across = (blend.to - blend.from).perp();
            if across.dot(rail.section.corner - at) > 0.0 {
                -across
            } else {
                across
            }
        }
    }
}

/// Outward normal of the tool where it lies on the neighbour `side`: the
/// solid's own when material is removed, the opposite when it is added.
pub(super) fn strip_outward(
    brep: &Brep,
    rail: &Rail,
    side: usize,
    at: Point3,
) -> Result<Vec3, BuildError> {
    let normal = super::rail::outward(brep, rail.faces[side], at).ok_or(BROKEN)?;
    Ok(if rail.convex { normal } else { -normal })
}

pub(super) fn carrier(brep: &Brep, rail: &Rail, side: usize) -> BrepSurface {
    brep.surfaces[brep.faces[rail.faces[side]].surface.0]
}

/// The tool of `rail` over the parameter range `range`, or all around.
/// `job` labels its faces and contact edges.
pub(super) fn swept(
    brep: &Brep,
    rail: &Rail,
    range: Option<(f64, f64)>,
    job: usize,
    labels: &mut Labels,
) -> Result<Cell, BuildError> {
    // The outline must be simple: a chamfer may cut through a bulging face.
    crate::build::extrude_profile(&kgeom::frame::Frame::world(), &rail.section.profile(), 1.0)?;
    let motion = &rail.motion;
    let outline = &rail.section;
    let points = [outline.corner, outline.blend.from, outline.blend.to];
    for side in 0..2 {
        if motion.fixes(points[1 + side])
            && matches!(carrier(brep, rail, side), BrepSurface::Cone(_))
        {
            return Err(BuildError::ConeApex { loop_index: 0 });
        }
    }
    let blend = motion.swept(&outline.blend)?;
    let contact = |labels: &mut Labels, side: usize| vec![labels.edge(EdgeTag::Contact(job, side))];
    let mut shape = Shape::default();
    let Some((start, stop)) = range else {
        return all_around(brep, rail, blend, job, labels);
    };

    let stations = [start, stop];
    let mut vertices = [[0; 3]; 2];
    for (index, p) in points.into_iter().enumerate() {
        vertices[0][index] = shape.vertex(motion.at(start, p));
        vertices[1][index] = if motion.fixes(p) {
            vertices[0][index]
        } else {
            shape.vertex(motion.at(stop, p))
        };
    }
    let mut paths = [None; 3];
    for (index, path) in paths.iter_mut().enumerate() {
        if motion.fixes(points[index]) {
            continue;
        }
        let sources = if index == 0 {
            Vec::new()
        } else {
            contact(labels, index - 1)
        };
        *path = Some(shape.edge(
            motion.path(points[index]).ok_or(BROKEN)?,
            Some(((start, stop), [vertices[0][index], vertices[1][index]])),
            sources,
        ));
    }
    let pieces = [
        (outline.strips[0], [0, 1]),
        (outline.strips[1], [0, 2]),
        (outline.blend, [1, 2]),
    ];
    let mut across = [[0; 3]; 2];
    for (station, t) in stations.into_iter().enumerate() {
        for (index, (piece, [from, to])) in pieces.iter().enumerate() {
            let (curve, range) = motion.across(t, piece).ok_or(BROKEN)?;
            let ends = [vertices[station][*from], vertices[station][*to]];
            across[station][index] = shape.edge(curve, Some((range, ends)), Vec::new());
        }
    }
    for (index, (_, [from, to])) in pieces.iter().enumerate() {
        // Start where the path runs, across the section.
        let (near, far) = if paths[*from].is_some() {
            (*from, *to)
        } else {
            (*to, *from)
        };
        let mut chain = vec![paths[near].ok_or(BROKEN)?, across[1][index]];
        chain.extend(paths[far]);
        chain.push(across[0][index]);
        let at = motion.at(start, points[near]);
        let (surface, outward, tag) = if index < 2 {
            (
                carrier(brep, rail, index),
                strip_outward(brep, rail, index, at)?,
                FaceTag::Strip(job),
            )
        } else {
            (
                blend,
                motion.lift(start, blend_outward(rail, near == 2)),
                FaceTag::Blend(job),
            )
        };
        let label = labels.face(tag);
        shape.patch(surface, outward, vertices[0][near], &chain, label)?;
    }
    let mut caps = Vec::with_capacity(2);
    for (station, t) in stations.into_iter().enumerate() {
        let outward = motion.tangent(t) * if station == 0 { -1.0 } else { 1.0 };
        let label = labels.face(FaceTag::Cap(job, [false; 2]));
        let edges = across[station];
        let face = shape.patch(
            section_plane(rail, t)?,
            outward,
            vertices[station][0],
            &[edges[0], edges[2], edges[1]],
            label,
        )?;
        caps.push(Some(Cap {
            face,
            vertices: vertices[station],
            edges,
        }));
    }
    Ok(Cell {
        brep: shape.close(),
        caps,
    })
}

/// The tool of a closed circular edge.
fn all_around(
    brep: &Brep,
    rail: &Rail,
    blend: BrepSurface,
    job: usize,
    labels: &mut Labels,
) -> Result<Cell, BuildError> {
    let motion = &rail.motion;
    let outline = &rail.section;
    let points = [outline.corner, outline.blend.from, outline.blend.to];
    let mut shape = Shape::default();
    // A contact on the axis is a point, not a ring.
    let mut rings = [None; 3];
    for (index, ring) in rings.iter_mut().enumerate() {
        if motion.fixes(points[index]) {
            continue;
        }
        let sources = if index == 0 {
            Vec::new()
        } else {
            vec![labels.edge(EdgeTag::Contact(job, index - 1))]
        };
        *ring = Some(shape.edge(motion.path(points[index]).ok_or(BROKEN)?, None, sources));
    }
    for (surface, piece, ends) in [
        (carrier(brep, rail, 0), outline.strips[0], [0, 1]),
        (carrier(brep, rail, 1), outline.strips[1], [0, 2]),
        (blend, outline.blend, [1, 2]),
    ] {
        let at = motion.at(0.0, piece.from);
        let (outward, tag) = match ends {
            [0, other] => (
                strip_outward(brep, rail, other - 1, at)?,
                FaceTag::Strip(job),
            ),
            _ => (
                motion.lift(0.0, blend_outward(rail, false)),
                FaceTag::Blend(job),
            ),
        };
        let across = motion.lift(0.0, piece.at(1.0e-3) - piece.from);
        let left = motion.tangent(0.0).cross(across).dot(outward) > 0.0;
        let ring = |edge: usize, forward: bool| BrepLoop {
            uses: vec![EdgeUse {
                edge: EdgeIx(edge),
                sense: if forward {
                    Sense::Forward
                } else {
                    Sense::Reversed
                },
            }],
        };
        let loops = [(ends[0], left), (ends[1], !left)]
            .into_iter()
            .filter_map(|(end, forward)| Some(ring(rings[end]?, forward)))
            .collect();
        let label = labels.face(tag);
        shape.face(surface, outward, at, loops, label)?;
    }
    Ok(Cell {
        brep: shape.close(),
        caps: Vec::new(),
    })
}

/// The plane of the section at `t`.
pub(super) fn section_plane(rail: &Rail, t: f64) -> Result<BrepSurface, BuildError> {
    let motion = &rail.motion;
    let x = motion.lift(t, rail.section.blend.from - rail.section.corner);
    let frame = kgeom::frame::Frame::new(motion.at(t, rail.section.corner), motion.tangent(t), x)
        .map_err(|_| BROKEN)?;
    Ok(BrepSurface::Plane(kgeom::surface::Plane::new(frame)))
}

/// Find the cross-section with the given corner and contacts in a cell that
/// went through the Boolean engine.
pub(super) fn find_cap(brep: &Brep, points: [Point3; 3]) -> Option<Cap> {
    let scale = points.iter().fold(1.0, |most: f64, p| most.max(p.norm()));
    let mut vertices = [0; 3];
    for (slot, point) in vertices.iter_mut().zip(points) {
        *slot = brep
            .vertices
            .iter()
            .position(|vertex| vertex.point.dist(point) <= MATCH * scale)?;
    }
    let joins = |edge: usize, a: usize, b: usize| match brep.edges[edge].span {
        EdgeSpan::Bounded { vertices: ends, .. } => {
            [ends[0].0, ends[1].0] == [a, b] || [ends[0].0, ends[1].0] == [b, a]
        }
        EdgeSpan::Ring => false,
    };
    let [e, first, second] = vertices;
    brep.faces.iter().enumerate().find_map(|(face, data)| {
        let [boundary] = &data.loops[..] else {
            return None;
        };
        if boundary.uses.len() != 3 {
            return None;
        }
        let find = |a: usize, b: usize| {
            boundary
                .uses
                .iter()
                .map(|use_| use_.edge.0)
                .find(|edge| joins(*edge, a, b))
        };
        Some(Cap {
            face,
            vertices,
            edges: [find(e, first)?, find(e, second)?, find(first, second)?],
        })
    })
}

/// Two cells' cross-sections to be joined: `(cell, end)` on each side.
pub(super) type Joint = [(usize, usize); 2];

/// Join `cells` along `joints` into one solid: the joined cross-sections
/// disappear and their vertices and edges are shared.
pub(super) fn glue(cells: &[Cell], joints: &[Joint]) -> Result<Brep, BuildError> {
    let mut all = Brep::default();
    let mut bases = Vec::with_capacity(cells.len());
    for cell in cells {
        bases.push((all.vertices.len(), all.edges.len(), all.faces.len()));
        all.append(&cell.brep);
    }
    if joints.is_empty() && cells.len() == 1 {
        return Ok(all);
    }
    let mut vertex: Vec<usize> = (0..all.vertices.len()).collect();
    let mut edge: Vec<(usize, bool)> = (0..all.edges.len()).map(|index| (index, false)).collect();
    let mut gone = vec![false; all.faces.len()];
    let root = |vertex: &[usize], mut index: usize| {
        while vertex[index] != index {
            index = vertex[index];
        }
        index
    };
    let cap = |(cell, end): (usize, usize)| -> Option<Cap> {
        let (v, e, f) = bases[cell];
        let own = (*cells[cell].caps.get(end)?)?;
        Some(Cap {
            face: own.face + f,
            vertices: own.vertices.map(|index| index + v),
            edges: own.edges.map(|index| index + e),
        })
    };
    for [a, b] in joints {
        let (a, b) = (cap(*a).ok_or(BROKEN)?, cap(*b).ok_or(BROKEN)?);
        let point = |index: usize| all.vertices[index].point;
        let scale = a
            .vertices
            .iter()
            .fold(1.0, |most: f64, v| most.max(point(*v).norm()));
        let same = |x: usize, y: usize| point(x).dist(point(y)) <= MATCH * scale;
        // The two sides may be numbered in either order.
        let straight = same(a.vertices[1], b.vertices[1]) && same(a.vertices[2], b.vertices[2]);
        let crossed = same(a.vertices[1], b.vertices[2]) && same(a.vertices[2], b.vertices[1]);
        if !same(a.vertices[0], b.vertices[0]) || straight == crossed {
            return Err(BuildError::Geometry("cross-sections of a chain differ"));
        }
        let (vertices, edges) = if straight {
            (b.vertices, b.edges)
        } else {
            let ([v0, v1, v2], [e0, e1, e2]) = (b.vertices, b.edges);
            ([v0, v2, v1], [e1, e0, e2])
        };
        for (keep, drop) in a.vertices.into_iter().zip(vertices) {
            let (keep, drop) = (root(&vertex, keep), root(&vertex, drop));
            vertex[keep.max(drop)] = keep.min(drop);
        }
        for (keep, drop) in a.edges.into_iter().zip(edges) {
            edge[drop] = (keep, true);
        }
        gone[a.face] = true;
        gone[b.face] = true;
    }
    // Renumber what is left.
    let mut out = Brep {
        surfaces: all.surfaces.clone(),
        curves: all.curves.clone(),
        ..Brep::default()
    };
    let mut place = vec![0; all.vertices.len()];
    for index in 0..all.vertices.len() {
        if vertex[index] == index {
            place[index] = out.vertices.len();
            out.vertices.push(all.vertices[index].clone());
        }
    }
    let end = |index: usize| place[root(&vertex, index)];
    let ends = |index: usize| match all.edges[index].span {
        EdgeSpan::Bounded { vertices, .. } => Some(vertices.map(|v| end(v.0))),
        EdgeSpan::Ring => None,
    };
    let mut kept = vec![0; all.edges.len()];
    for (index, data) in all.edges.iter().enumerate() {
        if edge[index].1 {
            continue;
        }
        kept[index] = out.edges.len();
        let mut data = data.clone();
        if let EdgeSpan::Bounded { vertices, .. } = &mut data.span {
            *vertices = vertices.map(|v| VertexIx(end(v.0)));
        }
        out.edges.push(data);
    }
    for (index, data) in all.faces.iter().enumerate() {
        if gone[index] {
            continue;
        }
        let mut data = data.clone();
        for use_ in data.loops.iter_mut().flat_map(|lp| lp.uses.iter_mut()) {
            let (target, replaced) = edge[use_.edge.0];
            if replaced && ends(target) != ends(use_.edge.0) {
                use_.sense = use_.sense.flipped();
            }
            use_.edge = EdgeIx(kept[target]);
        }
        out.faces.push(data);
    }
    out.solids.push(BrepSolid {
        outer: BrepShell {
            faces: (0..out.faces.len()).map(FaceIx).collect(),
        },
        cavities: Vec::new(),
    });
    // Unused carriers would only enlarge the engine's working extent.
    compact(&mut out);
    Ok(out)
}

/// Drop carriers nothing refers to.
fn compact(brep: &mut Brep) {
    let mut curves = Vec::new();
    for edge in &mut brep.edges {
        curves.push(brep.curves[edge.curve.0]);
        edge.curve = CurveIx(curves.len() - 1);
    }
    brep.curves = curves;
    let mut surfaces = Vec::new();
    for face in &mut brep.faces {
        surfaces.push(brep.surfaces[face.surface.0]);
        face.surface = SurfaceIx(surfaces.len() - 1);
    }
    brep.surfaces = surfaces;
}
