//! Working tables of the embedding check: internal geometry, exact boxes,
//! topology of every edge and face, and one lazily built locating model per
//! face.

use std::cell::OnceCell;
use std::collections::BTreeMap;
use std::rc::Rc;

use kgeom::aabb::Aabb3;
use kgeom::vec::Vec3;
use ktopo::entity::Sense;

use super::sheet::Sheet;
use super::track::{Edge, Track};
use super::{EmbedError, Entity, GapKind, Indeterminate, Unsure, walk};
use crate::boolean::BooleanError;
use crate::boolean::locate::{Loc, point_in_face};
use crate::boolean::model::{Model as FaceModel, box_union};
use crate::boolean::{events, supports};
use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepFace, BrepLoop, BrepShell, BrepSolid, BrepSurface, CurveIx,
    EdgeIx, EdgeSpan, EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use crate::freeform::SplineSurface;
use crate::freeform::arc::Arc;
use crate::geom::{Curve, Fr, Surface};
use crate::geom_meet::Extent;
use crate::numeric::{EPS_OFF, Mag, same_point};
use crate::ssi::fiber::Quad;
use crate::ssi::model::Model;
use crate::ssi::num::Iv;

/// An axis-aligned box `(lo, hi)`.
pub(super) type Bx = (Vec3, Vec3);

/// The model axes.
const WORLD: Fr = Fr {
    o: Vec3::new(0.0, 0.0, 0.0),
    x: Vec3::new(1.0, 0.0, 0.0),
    y: Vec3::new(0.0, 1.0, 0.0),
    z: Vec3::new(0.0, 0.0, 1.0),
};

/// Answer of a question that only faces on analytic carriers take.
const ON_SPLINE: Unsure = Unsure {
    what: "closed form of a spline carrier",
    near: None,
};

/// A face with its geometry and topology.
pub(super) struct Face {
    /// The carrier in closed form and in the form jets of a curve take; none
    /// for a spline.
    plain: Option<(Surface, Quad)>,
    /// Outward normal agrees with the natural normal.
    pub forward: bool,
    /// Edges of every loop.
    pub loops: Vec<Vec<usize>>,
    /// All edges, sorted.
    pub edges: Vec<usize>,
    /// All vertices, sorted.
    pub verts: Vec<usize>,
    /// Conservative box.
    pub bx: Bx,
    /// Conservative box in the surface's own frame.
    pub own: Bx,
    /// Shell index (over all solids) and solid.
    pub shell: usize,
    pub solid: usize,
    /// Points are located by walks on the carrier ([`super::walk`]): the
    /// engine's model does not read an edge or knows no chart for them.
    pub walked: bool,
    /// The carrier or an edge is a spline: the face is examined as a
    /// [`Sheet`] throughout.
    pub free: bool,
}

impl Face {
    /// The carrier in closed form.
    pub fn surf(&self) -> Result<&Surface, Unsure> {
        self.plain.as_ref().map(|p| &p.0).ok_or(ON_SPLINE)
    }

    /// The carrier in the form jets of a curve take.
    pub fn quad(&self) -> Result<&Quad, Unsure> {
        self.plain.as_ref().map(|p| &p.1).ok_or(ON_SPLINE)
    }

    pub fn has_edge(&self, e: usize) -> bool {
        self.edges.binary_search(&e).is_ok()
    }

    pub fn has_vertex(&self, v: usize) -> bool {
        self.verts.binary_search(&v).is_ok()
    }
}

/// A shell: its faces and its place in its solid.
pub(super) struct Shell {
    pub solid: usize,
    pub index: usize,
    pub faces: Vec<usize>,
    pub bx: Bx,
}

pub(super) struct Scene<'a> {
    pub brep: &'a Brep,
    /// Distance the edges may keep from their faces.
    tolerance: f64,
    pub points: Vec<Vec3>,
    pub edges: Vec<Edge>,
    pub faces: Vec<Face>,
    pub shells: Vec<Shell>,
    /// Shell indices of every solid, outer first.
    pub solids: Vec<Vec<usize>>,
    models: Vec<OnceCell<Result<FaceModel, Unsure>>>,
    sheets: Vec<OnceCell<Result<Sheet, Unsure>>>,
}

pub(super) fn face_entity(f: usize) -> Entity {
    Entity::Face(FaceIx(f))
}

pub(super) fn edge_entity(e: usize) -> Entity {
    Entity::Edge(EdgeIx(e))
}

pub(super) fn vertex_entity(v: usize) -> Entity {
    Entity::Vertex(VertexIx(v))
}

pub(super) fn aabb(b: Bx) -> Aabb3 {
    Aabb3 { min: b.0, max: b.1 }
}

/// The part common to two boxes inflated by `pad`; `None` when disjoint.
pub(super) fn clip(a: Bx, b: Bx, pad: f64) -> Option<Bx> {
    let p = Vec3::new(pad, pad, pad);
    let out = ((a.0 - p).max(b.0 - p), (a.1 + p).min(b.1 + p));
    (out.0.x <= out.1.x && out.0.y <= out.1.y && out.0.z <= out.1.z).then_some(out)
}

/// The region of interest spanned by a box.
pub(super) fn extent(b: Bx) -> Extent {
    Extent {
        center: (b.0 + b.1) * 0.5,
        len: (b.1 - b.0).norm().max(1e-3),
    }
}

/// Refusal of an engine predicate.
pub(super) fn refused(e: &BooleanError) -> Unsure {
    let (what, at) = match *e {
        BooleanError::AmbiguousGeometry { predicate, at } => (predicate, Some(at)),
        BooleanError::TangentContact { what, at }
        | BooleanError::NonRepresentableIntersection { what, at }
        | BooleanError::NonManifoldResult { what, at } => (what, Some(at)),
        BooleanError::DegenerateSliver { at } => ("region too thin to locate points in", Some(at)),
        BooleanError::InvalidOperand { reason, .. }
        | BooleanError::InternalInconsistency { reason } => (reason, None),
    };
    Unsure {
        what,
        near: at.map(Vec3::from_array),
    }
}

/// Copy some faces with everything they reference into a form of its own.
/// Solids are left to the caller.
pub(super) fn excerpt(brep: &Brep, faces: &[usize]) -> Brep {
    let mut out = Brep::default();
    let mut surfaces: BTreeMap<usize, usize> = BTreeMap::new();
    let mut curves: BTreeMap<usize, usize> = BTreeMap::new();
    let mut vertices: BTreeMap<usize, usize> = BTreeMap::new();
    let mut edges: BTreeMap<usize, usize> = BTreeMap::new();
    for &f in faces {
        let face = &brep.faces[f];
        let surface = *surfaces.entry(face.surface.0).or_insert_with(|| {
            out.surfaces.push(brep.surfaces[face.surface.0]);
            out.surfaces.len() - 1
        });
        let mut loops = Vec::with_capacity(face.loops.len());
        for l in &face.loops {
            let mut uses = Vec::with_capacity(l.uses.len());
            for u in &l.uses {
                let edge = *edges.entry(u.edge.0).or_insert_with(|| {
                    let e = &brep.edges[u.edge.0];
                    let curve = *curves.entry(e.curve.0).or_insert_with(|| {
                        out.curves.push(brep.curves[e.curve.0]);
                        out.curves.len() - 1
                    });
                    let span = match e.span {
                        EdgeSpan::Ring => EdgeSpan::Ring,
                        EdgeSpan::Bounded { range, vertices: v } => EdgeSpan::Bounded {
                            range,
                            vertices: v.map(|v| {
                                VertexIx(*vertices.entry(v.0).or_insert_with(|| {
                                    out.vertices.push(brep.vertices[v.0].clone());
                                    out.vertices.len() - 1
                                }))
                            }),
                        },
                    };
                    out.edges.push(BrepEdge {
                        curve: CurveIx(curve),
                        span,
                        sources: Vec::new(),
                    });
                    out.edges.len() - 1
                });
                uses.push(EdgeUse {
                    edge: EdgeIx(edge),
                    sense: u.sense,
                });
            }
            loops.push(BrepLoop { uses });
        }
        out.faces.push(BrepFace {
            surface: SurfaceIx(surface),
            sense: face.sense,
            loops,
            sources: Vec::new(),
        });
    }
    out
}

/// One solid of a form as a form of its own.
pub(super) fn solid_alone(brep: &Brep, solid: usize) -> Brep {
    let s = &brep.solids[solid];
    let mut faces = Vec::new();
    let mut take = |shell: &BrepShell| {
        let first = faces.len();
        faces.extend(shell.faces.iter().map(|f| f.0));
        BrepShell {
            faces: (first..faces.len()).map(FaceIx).collect(),
        }
    };
    let record = BrepSolid {
        outer: take(&s.outer),
        cavities: s.cavities.iter().map(take).collect(),
    };
    let mut out = excerpt(brep, &faces);
    out.solids.push(record);
    out
}

/// The locating model of one face (the face is number 0 in it).
fn face_model(brep: &Brep, f: usize) -> Result<FaceModel, Unsure> {
    let alone = excerpt(brep, &[f]);
    let mut m = supports::build(&[&alone]).map_err(|e| refused(&e))?;
    events::run(&mut m).map_err(|e| refused(&e))?;
    Ok(m)
}

impl<'a> Scene<'a> {
    /// Tables of a form that passed [`crate::check::check_brep`].
    pub fn new(brep: &'a Brep, tolerance: f64) -> Result<Scene<'a>, EmbedError> {
        let bad = |what, e| {
            EmbedError::Indeterminate(Indeterminate {
                kind: GapKind::Undecided,
                what,
                entities: [e, e],
                near: None,
            })
        };
        let splined = |e: usize| matches!(brep.curves[brep.edges[e].curve.0], BrepCurve::Spline(_));
        let mut users: Vec<Vec<usize>> = vec![Vec::new(); brep.edges.len()];
        for (f, face) in brep.faces.iter().enumerate() {
            for u in face.loops.iter().flat_map(|l| &l.uses) {
                users[u.edge.0].push(f);
            }
        }
        let mut edges = Vec::with_capacity(brep.edges.len());
        for (i, e) in brep.edges.iter().enumerate() {
            let outside = || bad("curve outside the supported classes", edge_entity(i));
            let carrier = &brep.curves[e.curve.0];
            let (t0, t1, ring, verts) = match e.span {
                EdgeSpan::Ring => (0.0, carrier.period().ok_or_else(outside)?, true, None),
                EdgeSpan::Bounded { range, vertices } => {
                    (range.0, range.1, false, Some(vertices.map(|v| v.0)))
                }
            };
            let curve = match carrier {
                BrepCurve::Intersection(c) => Model::new(c, (t0, t1), ring)
                    .map(|m| Track::Section(Rc::new(m.bare())))
                    .ok_or_else(|| {
                        bad("intersection curve without an enclosure", edge_entity(i))
                    })?,
                BrepCurve::Spline(_) => Arc::of(carrier, &brep.splines)
                    .and_then(|arc| Model::of_spline(&arc, (t0, t1), ring))
                    .map(|m| Track::Section(Rc::new(m)))
                    .ok_or_else(|| bad("spline without an enclosure", edge_entity(i)))?,
                plain => Track::Plain(Curve::of(plain).ok_or_else(outside)?),
            };
            let faces = match users[i][..] {
                [a, b] => [a, b],
                _ => return Err(bad("edge without two faces", edge_entity(i))),
            };
            edges.push(Edge {
                bx: curve.box_in((t0, t1), ring, &WORLD),
                curve,
                t0,
                t1,
                ring,
                verts,
                faces,
            });
        }
        let mut faces = Vec::with_capacity(brep.faces.len());
        for (f, face) in brep.faces.iter().enumerate() {
            let made = match &brep.surfaces[face.surface.0] {
                BrepSurface::Spline(handle) => {
                    let surface = brep.splines.surface(*handle);
                    surface.map(|s| spline_tables(s, face, &edges))
                }
                plain => {
                    let surf = Surface::of(plain).ok_or_else(|| {
                        bad("surface outside the supported classes", face_entity(f))
                    })?;
                    let mut made = face_tables((surf, Quad::of(plain)), face, &edges);
                    if let Some(made) = &mut made {
                        made.free = made.edges.iter().any(|&e| splined(e));
                    }
                    made
                }
            };
            faces.push(made.ok_or_else(|| bad("face without extent", face_entity(f)))?);
        }
        let mut shells = Vec::new();
        let mut solids = Vec::new();
        for (solid, s) in brep.solids.iter().enumerate() {
            let mut own = Vec::new();
            for (index, shell) in core::iter::once(&s.outer).chain(&s.cavities).enumerate() {
                let list: Vec<usize> = shell.faces.iter().map(|f| f.0).collect();
                let mut bx: Option<Bx> = None;
                for &f in &list {
                    faces[f].shell = shells.len();
                    faces[f].solid = solid;
                    bx = Some(bx.map_or(faces[f].bx, |b| box_union(b, faces[f].bx)));
                }
                let bx = bx.ok_or_else(|| {
                    bad(
                        "empty shell",
                        Entity::Shell {
                            solid,
                            shell: index,
                        },
                    )
                })?;
                own.push(shells.len());
                shells.push(Shell {
                    solid,
                    index,
                    faces: list,
                    bx,
                });
            }
            solids.push(own);
        }
        Ok(Scene {
            brep,
            tolerance,
            points: brep.vertices.iter().map(|v| v.point).collect(),
            edges,
            models: (0..faces.len()).map(|_| OnceCell::new()).collect(),
            sheets: (0..faces.len()).map(|_| OnceCell::new()).collect(),
            faces,
            shells,
            solids,
        })
    }

    /// The locating model of a face.
    pub fn model(&self, f: usize) -> Result<&FaceModel, Unsure> {
        self.models[f]
            .get_or_init(|| face_model(self.brep, f))
            .as_ref()
            .map_err(|e| *e)
    }

    /// A face as a traced spline surface.
    pub fn sheet(&self, f: usize) -> Result<&Sheet, Unsure> {
        self.sheets[f]
            .get_or_init(|| Sheet::new(self.brep, f, self.tolerance))
            .as_ref()
            .map_err(|e| *e)
    }

    /// Certified location of a point on or near a face's surface.
    pub fn locate(&self, f: usize, p: Vec3) -> Result<Loc, Unsure> {
        let b = self.faces[f].bx;
        if clip((p, p), b, EPS_OFF).is_none() {
            return Ok(Loc::Outside);
        }
        if self.faces[f].walked {
            return walk::locate(self, f, p);
        }
        point_in_face(self.model(f)?, 0, p, None).map_err(|e| refused(&e))
    }

    /// Whether `p` is one of the given vertices.
    pub fn among(&self, vertices: &[usize], p: Vec3) -> Mag {
        let mut out = Mag::Off;
        for &v in vertices {
            match same_point(self.points[v], p) {
                Mag::On => return Mag::On,
                Mag::Off => {}
                Mag::Ambiguous => out = Mag::Ambiguous,
            }
        }
        out
    }

    /// The vertex at which loop `l` of face `f` leaves its use `k` (none for
    /// a ring).
    pub fn exit(&self, f: usize, l: usize, k: usize) -> Option<usize> {
        let u = &self.brep.faces[f].loops[l].uses[k];
        let [a, b] = self.edges[u.edge.0].verts?;
        Some(if u.sense == Sense::Forward { b } else { a })
    }

    /// Whether face `f` runs along edge `e` in the edge's own direction.
    pub fn runs_along(&self, f: usize, e: usize) -> bool {
        self.brep.faces[f]
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .any(|u| u.edge.0 == e && u.sense == Sense::Forward)
    }

    /// Vertices used by both faces.
    pub fn shared_vertices(&self, f: usize, g: usize) -> Vec<usize> {
        common(&self.faces[f].verts, &self.faces[g].verts)
    }

    /// Edges used by both faces.
    pub fn shared_edges(&self, f: usize, g: usize) -> Vec<usize> {
        common(&self.faces[f].edges, &self.faces[g].edges)
    }

    pub fn shell_entity(&self, shell: usize) -> Entity {
        Entity::Shell {
            solid: self.shells[shell].solid,
            shell: self.shells[shell].index,
        }
    }
}

/// Whether a curve on a torus is a parallel or a meridian, the only ones its
/// charts represent.
fn on_grid(curve: &Curve, fr: &Fr, big: f64, small: f64) -> bool {
    let Curve::Circle(c, r) = curve else {
        return false;
    };
    let across = c.z.cross(fr.z).norm();
    across <= 1e-6 || (across >= 1.0 - 1e-6 && (r - small).abs() <= EPS_OFF && *r < big)
}

/// Elements of the shorter sorted list found in the other.
fn common(a: &[usize], b: &[usize]) -> Vec<usize> {
    let (a, b) = if a.len() <= b.len() { (a, b) } else { (b, a) };
    a.iter()
        .copied()
        .filter(|x| b.binary_search(x).is_ok())
        .collect()
}

/// Edges of every loop, all edges and all vertices of a face, the last two
/// sorted.
fn topology(face: &BrepFace, edges: &[Edge]) -> (Vec<Vec<usize>>, Vec<usize>, Vec<usize>) {
    let loops: Vec<Vec<usize>> = face
        .loops
        .iter()
        .map(|l| l.uses.iter().map(|u| u.edge.0).collect())
        .collect();
    let mut all: Vec<usize> = loops.iter().flatten().copied().collect();
    all.sort_unstable();
    let mut verts: Vec<usize> = all
        .iter()
        .filter_map(|&e| edges[e].verts)
        .flatten()
        .collect();
    verts.sort_unstable();
    verts.dedup();
    (loops, all, verts)
}

/// Tables of a face on a spline surface, in the box of the whole surface.
fn spline_tables(surface: &SplineSurface, face: &BrepFace, edges: &[Edge]) -> Face {
    let (loops, all, verts) = topology(face, edges);
    let bx = surface
        .patches()
        .iter()
        .map(|p| p.over(p.domain(), false).p)
        .map(|b| {
            let end = |f: fn(Iv) -> f64| Vec3::from_array(b.map(f));
            (end(Iv::lo), end(Iv::hi))
        })
        .chain(all.iter().map(|&e| edges[e].bx))
        .reduce(box_union)
        .unwrap_or_default();
    Face {
        plain: None,
        forward: face.sense == Sense::Forward,
        loops,
        edges: all,
        verts,
        bx,
        own: bx,
        shell: 0,
        solid: 0,
        walked: false,
        free: true,
    }
}

fn face_tables((surf, quad): (Surface, Quad), face: &BrepFace, edges: &[Edge]) -> Option<Face> {
    let (loops, all, verts) = topology(face, edges);
    // Extremes of a linear function over plane, cylinder and cone faces lie
    // on their edges; a sphere or torus face may hold interior ones.
    let frame = *surf.frame();
    let mut bx = surf.closed_box();
    let mut own = surf.closed_in_frame(&frame).and_then(|s| s.closed_box());
    for &e in &all {
        let (b, o) = (edges[e].bx, edges[e].box_in(&frame));
        bx = Some(bx.map_or(b, |x| box_union(x, b)));
        own = Some(own.map_or(o, |x| box_union(x, o)));
    }
    let charted = |&e: &usize| match (&edges[e].curve, &surf) {
        (Track::Section(_), _) => false,
        (Track::Plain(c), Surface::Torus(fr, big, small)) => on_grid(c, fr, *big, *small),
        _ => true,
    };
    let walked = !all.iter().all(charted);
    Some(Face {
        plain: Some((surf, quad)),
        forward: face.sense == Sense::Forward,
        loops,
        edges: all,
        verts,
        bx: bx?,
        own: own?,
        shell: 0,
        solid: 0,
        walked,
        free: false,
    })
}
