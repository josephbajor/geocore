//! The prepared form of a solid that every point, ray and distance inquiry
//! works on: carriers converted once, a tight box per face and edge, and the
//! three-way location of a carrier point on a face, an edge or a vertex.
//!
//! Location is decided in two steps. First the certified distances
//! ([`crate::numeric`]) to the face's vertices and edges: within the
//! coincidence threshold the point *is* that vertex or edge, inside the
//! guard band it is [`Place::Unsure`]. A point certified away from the whole
//! boundary is then located by a path along the carrier
//! ([`super::onface`]), on a spline in its parameter plane
//! ([`super::skin`]).

use super::bounds::{Bounds, critical_points, edge_extremes, tight};
use super::onface::{Membership, locate};
use super::pieces::{Piece3, Pieces, Use, face_surface};
use super::skin::Skin;
use super::track::Track;
use super::tree::FaceTree;
use super::{Entity, QueryError, finite_frame};
use crate::brep::{Brep, BrepSurface, EdgeIx, EdgeSpan, FaceIx, VertexIx};
use crate::geom::{Curve, Surface, finite3};
use crate::numeric::{EPS_OFF, EPS_ON, Mag, mag, point_distance};
use kgeom::aabb::Aabb3;
use kgeom::bvh::AabbBvh;
use kgeom::frame::Frame;
use kgeom::vec::Vec3;
use std::sync::Arc;

/// Largest coordinate magnitude admitted: beyond it one unit in the last
/// place is no longer far below the coincidence threshold.
pub(super) const REACH: f64 = 1e5;

/// One edge.
#[derive(Debug, Clone)]
pub(super) struct EdgeData {
    /// Carrier.
    pub curve: Track,
    /// The edge as an explicit parametric piece.
    pub piece: Use,
    /// Carrier parameter range (one period from zero for a ring).
    pub range: (f64, f64),
    /// Complete closed carrier.
    pub ring: bool,
    /// End vertices, absent for a ring.
    pub ends: Option<[usize; 2]>,
    /// Tight box.
    pub bbox: Aabb3,
}

/// A face's carrier.
#[derive(Debug, Clone)]
pub(super) enum Sheet {
    /// Analytic.
    Plain(Surface),
    /// A spline, with the face's edges followed on it.
    Spline(Arc<Skin>),
}

impl Sheet {
    /// The analytic carrier.
    pub(super) fn plain(&self) -> Option<&Surface> {
        match self {
            Sheet::Plain(s) => Some(s),
            Sheet::Spline(_) => None,
        }
    }

    /// The point of the carrier nearest to `p`, a point close to it.
    pub(super) fn project(&self, p: Vec3) -> Vec3 {
        match self {
            Sheet::Plain(s) => s.project(p),
            Sheet::Spline(s) => s.surface().eval(s.foot(p).0),
        }
    }

    /// Unit natural normal at a point of the carrier.
    pub(super) fn normal_at(&self, p: Vec3) -> Vec3 {
        match self {
            Sheet::Plain(s) => s.normal_at(p),
            Sheet::Spline(s) => s.normal(s.foot(p).0),
        }
    }

    /// Some point of the carrier: the origin of an analytic one's frame.
    pub(super) fn anchor(&self) -> Vec3 {
        match self {
            Sheet::Plain(s) => s.frame().o,
            Sheet::Spline(s) => s.surface().eval(s.root().middle()),
        }
    }
}

/// One face.
#[derive(Debug, Clone)]
pub(super) struct FaceData {
    /// Carrier.
    pub surf: Sheet,
    /// Outward normal relative to the natural normal.
    pub sign: f64,
    /// For a cone, the sign of the signed radius on the face's nappe.
    pub nappe: f64,
    /// Boundary loops.
    pub loops: Vec<Vec<Use>>,
    /// Boundary edges.
    pub edges: Vec<usize>,
    /// Box containing the face, tight up to undecided extreme points.
    pub bbox: Aabb3,
}

/// Where a point lies relative to one face or edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Place {
    /// Inside, certified away from the boundary.
    Interior,
    /// On this edge, away from its ends.
    Edge(usize),
    /// On this vertex.
    Vertex(usize),
    /// Certified outside.
    Outside,
    /// Inside the guard band of the boundary, or undecided.
    Unsure,
}

/// A solid prepared for repeated inquiries.
///
/// Building it costs one pass over the faces; every query then works on the
/// prepared carriers and boxes. The free functions of [`crate::query`]
/// build one per call, so prepare an `Inquiry` when asking more than once.
#[derive(Debug, Clone)]
pub struct Inquiry {
    pub(super) brep: Brep,
    pub(super) faces: Vec<FaceData>,
    pub(super) edges: Vec<EdgeData>,
    pub(super) vertices: Vec<Vec3>,
    /// Vertices that end some edge.
    pub(super) used: Vec<bool>,
    /// Hierarchy of the faces for rays.
    pub(super) tree: FaceTree,
    pub(super) bbox: Aabb3,
}

fn edge_box(edge: &Use) -> Aabb3 {
    let axes = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let e = axes.map(|d| edge_extremes(edge, d));
    Aabb3::from_points(&[
        Vec3::new(e[0].0, e[1].0, e[2].0),
        Vec3::new(e[0].1, e[1].1, e[2].1),
    ])
}

impl Inquiry {
    /// The edges in the form the bounds work on.
    pub(super) fn pieces(&self) -> Pieces<'_> {
        Pieces::with(
            &self.brep,
            self.edges.iter().map(|e| match &e.curve {
                Track::Section(model) => Some(model.clone()),
                Track::Plain(_) => None,
            }),
            self.faces.iter().map(|f| match &f.surf {
                Sheet::Spline(skin) => Some(skin.clone()),
                Sheet::Plain(_) => None,
            }),
        )
    }

    /// The tight box in the coordinates of `frame` (see
    /// [`super::bounds::bounds_in`]).
    pub fn bounds_in(&self, frame: &Frame) -> Result<Bounds, QueryError> {
        tight(&self.pieces(), &finite_frame(frame)?)
    }

    /// Prepare a copy of `b`, which must satisfy the conventions of
    /// [`crate::brep`] (every extracted, built or combined form does).
    /// Indices, ranges and carriers are checked; a form with an entity
    /// outside the supported classes is refused.
    pub fn new(b: &Brep) -> Result<Inquiry, QueryError> {
        if b.faces.is_empty() {
            return Err(QueryError::Empty);
        }
        let mut owner = vec![0usize; b.edges.len()];
        for (face, f) in b.faces.iter().enumerate() {
            for u in f.loops.iter().flat_map(|lp| &lp.uses) {
                *owner
                    .get_mut(u.edge.0)
                    .ok_or(QueryError::InvalidForm { face })? = face;
            }
        }
        let vertices: Vec<Vec3> = b.vertices.iter().map(|v| v.point).collect();
        let near = |p: Vec3| finite3(p) && p.to_array().iter().all(|c| c.abs() <= REACH);
        let mut used = vec![false; vertices.len()];
        let pieces = Pieces::of(b);
        let mut edges = Vec::with_capacity(b.edges.len());
        for (index, e) in b.edges.iter().enumerate() {
            let face = owner[index];
            let invalid = || QueryError::InvalidForm { face };
            let piece = pieces.edge(index, face)?;
            let curve = match &piece.piece {
                Piece3::Section(model) => Track::Section(model.clone()),
                _ => Track::Plain(
                    b.curves
                        .get(e.curve.0)
                        .and_then(Curve::of)
                        .ok_or_else(invalid)?,
                ),
            };
            let ends = match e.span {
                EdgeSpan::Ring => None,
                EdgeSpan::Bounded { vertices: ends, .. } => {
                    for v in ends {
                        if !vertices.get(v.0).copied().is_some_and(near) {
                            return Err(invalid());
                        }
                        used[v.0] = true;
                    }
                    Some([ends[0].0, ends[1].0])
                }
            };
            let bbox = edge_box(&piece);
            if !(near(bbox.min) && near(bbox.max)) {
                return Err(invalid());
            }
            edges.push(EdgeData {
                curve,
                range: piece.range,
                ring: piece.ring,
                piece,
                ends,
                bbox,
            });
        }
        let mut faces = Vec::with_capacity(b.faces.len());
        let mut bbox = Aabb3::empty();
        for face in 0..b.faces.len() {
            let data = prepare_face(b, &pieces, face, &edges)?;
            if !(near(data.bbox.min) && near(data.bbox.max)) {
                return Err(QueryError::InvalidForm { face });
            }
            bbox = bbox.union(data.bbox);
            faces.push(data);
        }
        Ok(Inquiry {
            brep: b.clone(),
            tree: FaceTree::new(&faces),
            faces,
            edges,
            vertices,
            used,
            bbox,
        })
    }

    /// The prepared form.
    pub fn brep(&self) -> &Brep {
        &self.brep
    }

    /// Length scale of rounding: the largest coordinate of the solid and
    /// its size, at least one.
    pub(super) fn scale(&self) -> f64 {
        let b = self.bbox;
        [b.min, b.max]
            .iter()
            .flat_map(|p| p.to_array())
            .fold(1.0, |m, c| m.max(c.abs()))
    }

    /// Outward unit normal of a face at a point on it.
    pub(super) fn normal(&self, face: usize, p: Vec3) -> Vec3 {
        let f = &self.faces[face];
        f.surf.normal_at(p) * f.sign
    }

    /// Locate `p`, a point on or within rounding of the carrier of `face`.
    pub(super) fn place(&self, face: usize, p: Vec3) -> Place {
        let f = &self.faces[face];
        if !f.bbox.inflated(EPS_OFF).contains(p) {
            return Place::Outside;
        }
        if let Sheet::Plain(Surface::Cone(c)) = &f.surf
            && c.srad(c.f.local(p).z) * f.nappe <= 0.0
        {
            return Place::Outside;
        }
        let mut found = None;
        let mut unsure = false;
        for &e in &f.edges {
            match self.place_on_edge(e, p) {
                Place::Vertex(v) => return Place::Vertex(v),
                Place::Edge(e) => found = found.or(Some(e)),
                Place::Unsure => unsure = true,
                Place::Interior | Place::Outside => {}
            }
        }
        if unsure {
            return Place::Unsure;
        }
        if let Some(e) = found {
            return Place::Edge(e);
        }
        let found = match &f.surf {
            Sheet::Plain(surf) => locate(surf, f.sign, &f.loops, p, EPS_ON),
            Sheet::Spline(skin) => skin.member(skin.foot(p).0),
        };
        match found {
            Membership::In => Place::Interior,
            Membership::Out => Place::Outside,
            Membership::Unknown => Place::Unsure,
        }
    }

    /// Bounds of `d·x` over a face; tight unless the face's carrier is a
    /// sphere or torus, whose own extremes count wherever they lie, or a
    /// spline, of which boxes around its parts count.
    pub(super) fn span_along(&self, face: usize, d: Vec3) -> (f64, f64) {
        let f = &self.faces[face];
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
        for &e in &f.edges {
            let s = edge_extremes(&self.edges[e].piece, d);
            low = low.min(s.0);
            high = high.max(s.1);
        }
        match &f.surf {
            Sheet::Plain(surf) => {
                for p in critical_points(surf, d) {
                    let s = d.dot(p);
                    low = low.min(s);
                    high = high.max(s);
                }
            }
            Sheet::Spline(skin) => {
                let s = skin.span_along(d);
                low = low.min(s.0);
                high = high.max(s.1);
            }
        }
        (low, high)
    }

    /// Whether `p` lies on edge `e`: on one of its end vertices, on the edge
    /// itself, or off it.
    pub(super) fn place_on_edge(&self, e: usize, p: Vec3) -> Place {
        let edge = &self.edges[e];
        if !edge.bbox.inflated(EPS_OFF).contains(p) {
            return Place::Outside;
        }
        let mut unsure = false;
        for v in edge.ends.into_iter().flatten() {
            match mag(point_distance(self.vertices[v], p)) {
                Mag::On => return Place::Vertex(v),
                Mag::Off => {}
                Mag::Ambiguous => unsure = true,
            }
        }
        match edge.curve.meets(p, edge.range, edge.ring) {
            Mag::Off => Place::Outside,
            Mag::On if !unsure => Place::Edge(e),
            _ => Place::Unsure,
        }
    }

    /// Every face, edge and used vertex with its box, in the order vertices,
    /// edges, faces.
    pub(super) fn entities(&self) -> Vec<(Item, Aabb3)> {
        let mut out = Vec::with_capacity(self.faces.len() + self.edges.len() + self.used.len());
        for (v, p) in self.vertices.iter().enumerate() {
            if self.used[v] {
                out.push((Item::Vertex(v), Aabb3::from_point(*p)));
            }
        }
        out.extend(
            self.edges
                .iter()
                .enumerate()
                .map(|(e, d)| (Item::Edge(e), d.bbox)),
        );
        out.extend(
            self.faces
                .iter()
                .enumerate()
                .map(|(f, d)| (Item::Face(f), d.bbox)),
        );
        out
    }

    /// Hierarchy over [`Inquiry::entities`].
    pub(super) fn tree(entities: &[(Item, Aabb3)]) -> Result<AabbBvh, QueryError> {
        let boxes: Vec<Aabb3> = entities.iter().map(|e| e.1).collect();
        AabbBvh::build(&boxes).map_err(|_| QueryError::InvalidForm { face: 0 })
    }
}

/// An entity by table index.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum Item {
    /// Vertex.
    Vertex(usize),
    /// Edge.
    Edge(usize),
    /// Face.
    Face(usize),
}

impl Item {
    /// The public name of the entity.
    pub(super) fn entity(self) -> Entity {
        match self {
            Item::Vertex(v) => Entity::Vertex(VertexIx(v)),
            Item::Edge(e) => Entity::Edge(EdgeIx(e)),
            Item::Face(f) => Entity::Face(FaceIx(f)),
        }
    }
}

fn prepare_face(
    b: &Brep,
    pieces: &Pieces<'_>,
    face: usize,
    edges: &[EdgeData],
) -> Result<FaceData, QueryError> {
    let invalid = QueryError::InvalidForm { face };
    let (surface, sign) = face_surface(b, face)?;
    let loops = pieces.loops(face)?;
    if let BrepSurface::Spline(_) = surface {
        let skin = pieces.skin(face)?;
        let uses = b.faces[face].loops.iter().flat_map(|lp| &lp.uses);
        return Ok(FaceData {
            bbox: skin.bbox(),
            surf: Sheet::Spline(skin),
            sign,
            nappe: 1.0,
            loops,
            edges: uses.map(|u| u.edge.0).collect(),
        });
    }
    let surf = Surface::of(&surface).ok_or(invalid.clone())?;
    if loops.is_empty() && !surf.is_closed() || loops.iter().any(Vec::is_empty) {
        return Err(invalid);
    }
    let used: Vec<usize> = b.faces[face]
        .loops
        .iter()
        .flat_map(|lp| lp.uses.iter().map(|u| u.edge.0))
        .collect();
    let nappe = match (&surf, loops.first().and_then(|l| l.first())) {
        (Surface::Cone(c), Some(u)) => {
            let p = u.piece.eval(0.5 * (u.range.0 + u.range.1));
            if c.srad(c.f.local(p).z) >= 0.0 {
                1.0
            } else {
                -1.0
            }
        }
        _ => 1.0,
    };
    let mut bbox = used
        .iter()
        .fold(Aabb3::empty(), |bx, &e| bx.union(edges[e].bbox));
    if surf.is_closed() {
        for d in [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ] {
            for p in critical_points(&surf, d) {
                if !bbox.contains(p) && locate(&surf, sign, &loops, p, EPS_ON) != Membership::Out {
                    bbox = bbox.including(p);
                }
            }
        }
    }
    Ok(FaceData {
        surf: Sheet::Plain(surf),
        sign,
        nappe,
        loops,
        edges: used,
        bbox,
    })
}

/// A lower bound of the distance between a box and a line.
pub(super) fn box_line_gap(b: &Aabb3, o: Vec3, d: Vec3) -> f64 {
    let center = (b.min + b.max) * 0.5;
    let w = center - o;
    (w - d * w.dot(d)).norm() - 0.5 * (b.max - b.min).norm()
}
