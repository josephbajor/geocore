//! Lineage of a blend.
//!
//! The Boolean engine carries the `sources` of faces and edges from its
//! operands to its result and only compares them for equality. For the
//! duration of a blend every face and edge of the input and of the tools is
//! given a *label*, a fresh identity from arenas private to the operation;
//! the labels found on the result say exactly which entity each piece comes
//! from. The input's own sources are put back at the end.

use std::collections::HashMap;

use kcore::arena::Arena;
use kgeom::frame::Frame;
use kgeom::surface::Plane;
use kgeom::vec::Point3;
use kgraph::GeometryGraph;
use ktopo::entity::{
    Body, BodyKind, Edge, EdgeId, Face, FaceId, Region, RegionKind, Sense, Shell, Vertex, VertexId,
};

use crate::brep::Brep;

/// What a labelled face is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum FaceTag {
    /// Face of the input.
    Kept(usize),
    /// The blend face of a job.
    Blend(usize),
    /// The ball's face of a corner patch.
    Ball(usize),
    /// A tool face on a neighbour of the job's edge.
    Strip(usize),
    /// A face the job's tool ends on. For each of the edge's two faces,
    /// whether that face goes on past the end, so that the blend stops inside
    /// it.
    Cap(usize, [bool; 2]),
}

/// What a labelled edge is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum EdgeTag {
    /// Edge of the input.
    Kept(usize),
    /// Where the job's blend meets its neighbour on this side.
    Contact(usize, usize),
}

/// Mints and reads labels. The maps are lookup-only, so nothing depends on
/// hashing.
pub(super) struct Labels {
    face: Face,
    faces: Arena<Face>,
    edges: Arena<Edge>,
    vertices: Arena<Vertex>,
    face_tags: HashMap<FaceId, FaceTag>,
    edge_tags: HashMap<EdgeId, EdgeTag>,
    vertex_tags: HashMap<VertexId, usize>,
}

impl Labels {
    pub(super) fn new() -> Option<Labels> {
        // A face record needs an owner and a surface to exist; these are
        // never looked at.
        let body = Arena::new().insert(Body {
            kind: BodyKind::Solid,
            regions: Vec::new(),
        });
        let region = Arena::new().insert(Region {
            body,
            kind: RegionKind::Solid,
            shells: Vec::new(),
        });
        let shell = Arena::new().insert(Shell {
            region,
            faces: Vec::new(),
            edges: Vec::new(),
            vertex: None,
        });
        let surface = GeometryGraph::new()
            .insert_surface(Plane::new(Frame::world()))
            .ok()?;
        Some(Labels {
            face: Face {
                shell,
                loops: Vec::new(),
                surface,
                sense: Sense::Forward,
                domain: None,
                tolerance: None,
            },
            faces: Arena::new(),
            edges: Arena::new(),
            vertices: Arena::new(),
            face_tags: HashMap::new(),
            edge_tags: HashMap::new(),
            vertex_tags: HashMap::new(),
        })
    }

    pub(super) fn face(&mut self, tag: FaceTag) -> FaceId {
        let id = self.faces.insert(self.face.clone());
        self.face_tags.insert(id, tag);
        id
    }

    pub(super) fn edge(&mut self, tag: EdgeTag) -> EdgeId {
        let id = self.edges.insert(Edge {
            curve: None,
            vertices: [None, None],
            bounds: None,
            fins: Vec::new(),
            tolerance: None,
        });
        self.edge_tags.insert(id, tag);
        id
    }

    /// `brep` with every face, edge and vertex labelled by its own index.
    pub(super) fn label(&mut self, brep: &Brep) -> Brep {
        let mut out = brep.clone();
        for (index, face) in out.faces.iter_mut().enumerate() {
            face.sources = vec![self.face(FaceTag::Kept(index))];
        }
        for (index, edge) in out.edges.iter_mut().enumerate() {
            edge.sources = vec![self.edge(EdgeTag::Kept(index))];
        }
        let point = Arena::<Point3>::new().insert(Point3::new(0.0, 0.0, 0.0));
        for (index, vertex) in out.vertices.iter_mut().enumerate() {
            let id = self.vertices.insert(Vertex {
                point,
                tolerance: None,
            });
            self.vertex_tags.insert(id, index);
            vertex.source = Some(id);
        }
        out
    }

    /// Tags of a face of a labelled result.
    pub(super) fn face_tags(&self, brep: &Brep, face: usize) -> Vec<FaceTag> {
        let ids = &brep.faces[face].sources;
        ids.iter()
            .filter_map(|id| self.face_tags.get(id).copied())
            .collect()
    }

    /// Tags of an edge of a labelled result.
    pub(super) fn edge_tags(&self, brep: &Brep, edge: usize) -> Vec<EdgeTag> {
        let ids = &brep.edges[edge].sources;
        ids.iter()
            .filter_map(|id| self.edge_tags.get(id).copied())
            .collect()
    }

    /// The input vertex a vertex of a labelled result is.
    pub(super) fn vertex_tag(&self, brep: &Brep, vertex: usize) -> Option<usize> {
        let id = brep.vertices[vertex].source?;
        self.vertex_tags.get(&id).copied()
    }

    /// Replace the labels of `result` by the sources `input` had.
    pub(super) fn restore(&self, result: &mut Brep, input: &Brep) {
        for index in 0..result.faces.len() {
            let mut sources = Vec::new();
            for tag in self.face_tags(result, index) {
                if let FaceTag::Kept(face) = tag {
                    for id in &input.faces[face].sources {
                        if !sources.contains(id) {
                            sources.push(*id);
                        }
                    }
                }
            }
            result.faces[index].sources = sources;
        }
        for index in 0..result.edges.len() {
            let mut sources = Vec::new();
            for tag in self.edge_tags(result, index) {
                if let EdgeTag::Kept(edge) = tag {
                    for id in &input.edges[edge].sources {
                        if !sources.contains(id) {
                            sources.push(*id);
                        }
                    }
                }
            }
            result.edges[index].sources = sources;
        }
        for index in 0..result.vertices.len() {
            let tag = self.vertex_tag(result, index);
            result.vertices[index].source = tag.and_then(|vertex| input.vertices[vertex].source);
        }
    }
}
