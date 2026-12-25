//! Pairs of faces: the edge stage, then the interiors.
//!
//! [`check_pairs`] first certifies every edge against every face near it.
//! Given that, a component of the intersection of two faces' carriers can
//! only enter or leave both faces at shared vertices or at tangency nodes
//! of the carriers, so between consecutive such points it lies in both
//! faces entirely or not at all, and one located point decides each arc
//! (see [`super`]).

use kgeom::bvh::AabbBvh;
use kgeom::vec::Vec3;

use super::meet::edge_face;
use super::scene::{Bx, Scene, aabb, clip, edge_entity, extent, face_entity, vertex_entity};
use super::{EmbedError, Entity, Findings, Unsure, ViolationKind, apart, sift, violation, weave};
use crate::boolean::cull::line_in_box;
use crate::boolean::locate::Loc;
use crate::boolean::model::{box_union, curve_box};
use crate::brep::BrepCurve;
use crate::geom::{Curve, Fr, Surface, TAU};
use crate::geom_meet::{Rel, SurfMeet, Tangency, same_surface, surface_meet};
use crate::numeric::{EPS_OFF, Mag, mag, same_point};
use crate::ssi::{self, Component, Domain, Singular, SsiCurve, SsiError};

/// Two solids whose boundaries touch, or may touch.
#[derive(Debug, Clone, Copy)]
pub(super) struct Contact {
    /// The solids, ascending.
    pub solids: (usize, usize),
    /// What was found.
    pub finding: EmbedError,
}

impl Contact {
    /// A point where they do, when one is known.
    pub fn at(&self) -> Option<Vec3> {
        match &self.finding {
            EmbedError::Violation(v) => Some(v.at),
            EmbedError::Indeterminate(i) => i.near,
            EmbedError::Form(_) => None,
        }
    }
}

/// Fractions of an arc at which its position is tried; any decided one
/// decides the arc.
const TRIES: [f64; 5] = [0.5, 0.3, 0.7, 0.12, 0.88];

/// Check every pair of faces. Contacts between different solids are
/// returned for [`super::nest`] to judge; one that certainly pierces is a
/// violation here.
pub(super) fn check_pairs(scene: &Scene<'_>) -> Result<Vec<Contact>, EmbedError> {
    let mut contacts: Vec<Contact> = Vec::new();
    let mut findings = Findings::default();
    let face_boxes: Vec<_> = scene.faces.iter().map(|f| aabb(f.bx)).collect();
    let edge_boxes: Vec<_> = scene.edges.iter().map(|e| aabb(e.bx)).collect();
    let bounds = |_| {
        EmbedError::Indeterminate(super::Indeterminate {
            kind: super::GapKind::Undecided,
            what: "non-finite bounds",
            entities: [Entity::Solid(0); 2],
            near: None,
        })
    };
    let faces = AabbBvh::build(&face_boxes).map_err(bounds)?;
    let edges = AabbBvh::build(&edge_boxes).map_err(bounds)?;
    let mut settle = |solids: (usize, usize), found: EmbedError, through: Option<Vec3>| {
        if solids.0 != solids.1 {
            let solids = (solids.0.min(solids.1), solids.0.max(solids.1));
            if let Some(at) = through {
                return Err(violation(
                    ViolationKind::SolidsOverlap,
                    Entity::Solid(solids.0),
                    Entity::Solid(solids.1),
                    at,
                ));
            }
            if !contacts.iter().any(|c| c.solids == solids) {
                contacts.push(Contact {
                    solids,
                    finding: found,
                });
            }
            return Ok(());
        }
        match found {
            EmbedError::Indeterminate(i) => {
                findings.unsure(i);
                Ok(())
            }
            other => Err(other),
        }
    };
    let near = edges
        .overlapping_pairs(&faces, 2.0 * EPS_OFF)
        .map_err(bounds)?;
    for (e, f) in near {
        // Faces with splines are compared whole, their edges included.
        let free = |f: usize| scene.faces[f].free;
        if scene.faces[f].has_edge(e) || free(f) || scene.edges[e].faces.into_iter().all(free) {
            continue;
        }
        let solids = (
            scene.faces[scene.edges[e].faces[0]].solid,
            scene.faces[f].solid,
        );
        match edge_face(scene, e, f) {
            Ok(None) => {}
            Ok(Some(hit)) => {
                let part = hit.vertex.map_or(edge_entity(e), vertex_entity);
                settle(
                    solids,
                    violation(hit.kind, part, face_entity(f), hit.at),
                    hit.through.then_some(hit.at),
                )?;
            }
            Err(u) => settle(
                solids,
                EmbedError::Indeterminate(u.with(edge_entity(e), face_entity(f))),
                None,
            )?,
        }
    }
    let near = faces
        .overlapping_pairs(&faces, 2.0 * EPS_OFF)
        .map_err(bounds)?;
    for (f, g) in near.into_iter().filter(|(f, g)| f < g) {
        let solids = (scene.faces[f].solid, scene.faces[g].solid);
        // Sheets that cross certainly pass through each other.
        let sheets = scene.faces[f].free || scene.faces[g].free;
        let found = if sheets {
            weave::decide(scene, (f, g))
        } else {
            interiors(scene, f, g)
        };
        match found {
            Ok(None) => {}
            Ok(Some((kind, at))) => settle(
                solids,
                violation(kind, face_entity(f), face_entity(g), at),
                (sheets && kind == ViolationKind::FacesMeet).then_some(at),
            )?,
            Err(u) => settle(
                solids,
                EmbedError::Indeterminate(u.with(face_entity(f), face_entity(g))),
                None,
            )?,
        }
    }
    findings.finish()?;
    Ok(contacts)
}

/// Conservative box of a face in another frame.
fn box_in(scene: &Scene<'_>, f: usize, fr: &Fr) -> Option<Bx> {
    let face = &scene.faces[f];
    let closed = face.surf().ok()?.closed_in_frame(fr);
    let closed = closed.and_then(|s| s.closed_box());
    face.edges
        .iter()
        .map(|&e| scene.edges[e].box_in(fr))
        .chain(closed)
        .reduce(box_union)
}

type Meeting = Option<(ViolationKind, Vec3)>;

/// What the two faces share.
struct Shared {
    vertices: Vec<Vec3>,
    edges: Vec<usize>,
}

/// Common points of the interiors of two faces whose edges are clear.
fn interiors(scene: &Scene<'_>, f: usize, g: usize) -> Result<Meeting, Unsure> {
    let (ff, gg) = (&scene.faces[f], &scene.faces[g]);
    let (fs, gs) = (ff.surf()?, gg.surf()?);
    let Some(world) = clip(ff.bx, gg.bx, EPS_OFF) else {
        return Ok(None);
    };
    let shared = Shared {
        vertices: scene
            .shared_vertices(f, g)
            .into_iter()
            .map(|v| scene.points[v])
            .collect(),
        edges: scene.shared_edges(f, g),
    };
    let flat = matches!((fs, gs), (Surface::Plane(_), Surface::Plane(_)));
    if shared.edges.is_empty() {
        let (few, many) = if ff.edges.len() <= gg.edges.len() {
            (f, g)
        } else {
            (g, f)
        };
        let host = &scene.faces[many];
        if box_in(scene, few, host.surf()?.frame())
            .is_some_and(|b| clip(b, host.own, EPS_OFF).is_none())
        {
            return Ok(None);
        }
    }
    let ext = extent(box_union(ff.bx, gg.bx));
    let found = match same_surface(fs, gs, &ext) {
        Rel::Yes => return coincident(scene, f, g, &shared),
        Rel::Ambiguous(what) => Err(Unsure::at(what, world.0)),
        // Two planes meet in one line, which no pair of faces shares
        // without two common ends.
        Rel::No if flat && shared.vertices.len() < 2 => return Ok(None),
        Rel::No => carriers(scene, (f, g), &ext)
            .and_then(|s| on_section(scene, (f, g), world, &shared, &s)),
    };
    match found {
        Err(_) if apart::separated(scene, f, g) => Ok(None),
        // Subdivision with the closed forms, then the two as spline sheets,
        // whose argument along a shared edge takes every angle.
        Err(_) => sift::decide(scene, (f, g), world, &shared.vertices, &shared.edges)
            .or_else(|u| weave::decide(scene, (f, g)).map_err(|_| u)),
        other => other,
    }
}

/// Two faces of one carrier whose boundaries do not cross and lie outside
/// each other's interiors overlap only when they are the same region: then
/// they share edges and lie on the same side of them, which opposed uses
/// show as opposite senses.
fn coincident(scene: &Scene<'_>, f: usize, g: usize, shared: &Shared) -> Result<Meeting, Unsure> {
    let (ff, gg) = (&scene.faces[f], &scene.faces[g]);
    let surf = ff.surf()?;
    let agree = match (surf, gg.surf()?) {
        (Surface::Plane(a), Surface::Plane(b)) => a.z.dot(b.z) > 0.0,
        _ => true,
    };
    let same_side = (ff.forward == gg.forward) != agree;
    if let Some(&e) = shared.edges.first() {
        return Ok(same_side.then(|| (ViolationKind::FacesOverlap, scene.edges[e].mid())));
    }
    Ok((ff.edges.is_empty() && gg.edges.is_empty()).then(|| {
        let fr = surf.frame();
        let p = surf.project(fr.o + fr.x);
        (ViolationKind::FacesOverlap, p)
    }))
}

/// One connected component of a carrier intersection.
enum Piece {
    Conic(Curve),
    General(Box<SsiCurve>),
}

/// The intersection of two carriers.
#[derive(Default)]
struct Section {
    pieces: Vec<Piece>,
    /// Points where the carriers are tangent and components cross.
    nodes: Vec<Vec3>,
    /// Isolated common points.
    points: Vec<Vec3>,
}

fn carriers(
    scene: &Scene<'_>,
    (f, g): (usize, usize),
    ext: &crate::geom_meet::Extent,
) -> Result<Section, Unsure> {
    let (ff, gg) = (&scene.faces[f], &scene.faces[g]);
    let mut out = Section::default();
    if let SurfMeet::Meet {
        curves,
        tangents,
        crossings,
    } = surface_meet(ff.surf()?, gg.surf()?, ext)
    {
        out.pieces.extend(curves.into_iter().map(Piece::Conic));
        out.nodes = crossings;
        for t in tangents {
            match t {
                Tangency::Curve(c) => out.pieces.push(Piece::Conic(c)),
                Tangency::Point(p) => out.points.push(p),
            }
        }
        return Ok(out);
    }
    let brep = scene.brep;
    let carrier = |x: usize| &brep.surfaces[brep.faces[x].surface.0];
    let section = ssi::components(carrier(f), carrier(g)).map_err(|e| match e {
        SsiError::NotSupported { reason, .. } => Unsure {
            what: reason,
            near: None,
        },
        SsiError::Ambiguous { what, near } => Unsure { what, near },
        SsiError::InvalidInput(what) | SsiError::Limit(what) => Unsure { what, near: None },
        SsiError::Coincident | SsiError::OutOfDomain => Unsure {
            what: "carrier intersection",
            near: None,
        },
    })?;
    for c in section.components {
        let conic = match c {
            Component::Line(l) => BrepCurve::Line(l),
            Component::Circle(c) => BrepCurve::Circle(c),
            Component::Ellipse(e) => BrepCurve::Ellipse(e),
            Component::Curve(c) => {
                out.pieces.push(Piece::General(Box::new(c)));
                continue;
            }
        };
        let conic = Curve::of(&conic).ok_or(Unsure {
            what: "non-finite carrier intersection",
            near: None,
        })?;
        out.pieces.push(Piece::Conic(conic));
    }
    for s in section.singular {
        match s {
            Singular::Node { point, .. } => out.nodes.push(point),
            Singular::Isolated { point } => out.points.push(point),
            Singular::Touch { .. } => {}
        }
    }
    Ok(out)
}

fn on_section(
    scene: &Scene<'_>,
    pair: (usize, usize),
    world: Bx,
    shared: &Shared,
    section: &Section,
) -> Result<Meeting, Unsure> {
    let mut ends = shared.vertices.clone();
    for &p in &section.nodes {
        if !ends.iter().any(|&q| same_point(p, q) == Mag::On) {
            ends.push(p);
        }
    }
    let mut open = None;
    for piece in &section.pieces {
        let found = match piece {
            Piece::Conic(c) => on_conic(scene, pair, world, shared, &ends, c),
            Piece::General(c) => on_general(scene, pair, shared, &ends, c),
        };
        match found {
            Ok(None) => {}
            Ok(found) => return Ok(found),
            Err(u) => {
                open.get_or_insert(u);
            }
        }
    }
    for &p in &section.points {
        if shared.vertices.iter().any(|&q| same_point(p, q) == Mag::On)
            || shared
                .edges
                .iter()
                .any(|&e| scene.edges[e].near(p) == Mag::On)
        {
            continue;
        }
        match in_both(scene, pair, p) {
            Ok(false) => {}
            Ok(true) => return Ok(Some((ViolationKind::FacesTouch, p))),
            Err(u) => {
                open.get_or_insert(u);
            }
        }
    }
    open.map_or(Ok(None), Err)
}

/// Whether a point of both carriers lies inside both faces. A point outside
/// either is decided whatever the other says.
fn in_both(scene: &Scene<'_>, (f, g): (usize, usize), p: Vec3) -> Result<bool, Unsure> {
    let (a, b) = (scene.locate(f, p), scene.locate(g, p));
    if matches!(a, Ok(Loc::Outside)) || matches!(b, Ok(Loc::Outside)) {
        return Ok(false);
    }
    match (a?, b?) {
        (Loc::Interior, Loc::Interior) => Ok(true),
        _ => Err(Unsure::at("carrier intersection along a face boundary", p)),
    }
}

/// Decide one arc from the first of its points that can be.
fn on_arc(
    scene: &Scene<'_>,
    pair: (usize, usize),
    shared: &Shared,
    at: impl Fn(f64) -> Vec3,
) -> Result<Meeting, Unsure> {
    let mut open = None;
    for s in TRIES {
        let p = at(s);
        if shared
            .edges
            .iter()
            .any(|&e| scene.edges[e].near(p) == Mag::On)
        {
            return Ok(None);
        }
        match in_both(scene, pair, p) {
            Ok(false) => return Ok(None),
            Ok(true) => return Ok(Some((ViolationKind::FacesMeet, p))),
            Err(u) => {
                open.get_or_insert(u);
            }
        }
    }
    open.map_or(Ok(None), Err)
}

/// Decide every arc between consecutive parameters `ts` of a component;
/// `period` closes it.
fn on_arcs(
    scene: &Scene<'_>,
    pair: (usize, usize),
    shared: &Shared,
    mut ts: Vec<f64>,
    period: Option<f64>,
    eval: impl Fn(f64) -> Vec3,
) -> Result<Meeting, Unsure> {
    ts.sort_by(f64::total_cmp);
    match (period, ts.first()) {
        (Some(p), Some(&t)) => ts.push(t + p),
        (Some(p), None) => ts = vec![0.0, p],
        (None, _) => {}
    }
    let mut open = None;
    for w in ts.windows(2) {
        match on_arc(scene, pair, shared, |s| eval(w[0] + (w[1] - w[0]) * s)) {
            Ok(None) => {}
            Ok(found) => return Ok(found),
            Err(u) => {
                open.get_or_insert(u);
            }
        }
    }
    open.map_or(Ok(None), Err)
}

fn on_conic(
    scene: &Scene<'_>,
    pair: (usize, usize),
    world: Bx,
    shared: &Shared,
    ends: &[Vec3],
    c: &Curve,
) -> Result<Meeting, Unsure> {
    let reaches = match *c {
        Curve::Line { o, d } => line_in_box(o, d, world, EPS_OFF).is_some(),
        _ => clip(curve_box(c, 0.0, TAU, true), world, EPS_OFF).is_some(),
    };
    if !reaches {
        return Ok(None);
    }
    let mut ts = Vec::new();
    for &p in ends {
        match mag(c.dist_full(p)) {
            Mag::On => ts.push(c.param(p)),
            Mag::Off => {}
            Mag::Ambiguous => {
                return Err(Unsure::at("shared vertex near a carrier intersection", p));
            }
        }
    }
    let period = c.is_closed().then_some(TAU);
    on_arcs(scene, pair, shared, ts, period, |t| c.eval(t))
}

fn on_general(
    scene: &Scene<'_>,
    pair: (usize, usize),
    shared: &Shared,
    ends: &[Vec3],
    c: &SsiCurve,
) -> Result<Meeting, Unsure> {
    let mut ts = Vec::new();
    for &p in ends {
        match ssi::query::param_of(c, p) {
            Ok(t) => ts.push(t),
            Err(SsiError::OutOfDomain) => {}
            Err(_) => {
                return Err(Unsure::at("shared vertex near a carrier intersection", p));
            }
        }
    }
    let period = match c.domain() {
        Domain::Periodic { period } => Some(period),
        Domain::Open { .. } => None,
    };
    let prepared = c.prepare();
    on_arcs(scene, pair, shared, ts, period, |t| prepared.eval(t))
}
