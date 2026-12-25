//! The boundary of a plane section, traced on the solid.
//!
//! 1. *Nodes.* The plane passes an edge at the certified contacts of
//!    [`super::contact`] and a vertex that lies on it.
//! 2. *Arcs.* On a face the plane cuts the face's carrier in the components
//!    of [`crate::ssi`], or on a spline of [`super::slice`], carried by
//!    splines within [`FIT`] of the surface. Nodes on the face's boundary split them; between
//!    two consecutive nodes an arc meets no edge, so one point of it tells
//!    whether it lies in the face. An arc runs along `z × n` (`n` the
//!    outward normal), with the material on its left.
//! 3. *Edges in the plane* bound the section where the material fills
//!    exactly one of the plane's two sides of the edge, which the outward
//!    normals of the two faces tell.
//! 4. *Chains.* Arcs are linked at the nodes; where several leave one node,
//!    the first one clockwise from the way back keeps to the same piece of
//!    material.
//!
//! The same steps serve every carrier class. A contact without a crossing
//! is refused as [`QueryError::Tangent`]: the section would change
//! there under any small motion of the plane.

use super::contact::Kind;
use super::index::{Inquiry, Place, Sheet};
use super::pieces::{Piece3, Use};
use super::skin::Skin;
use super::slice::slice;
use super::thread::Thread;
use super::{QueryError, onface, track};
use crate::brep::{BrepCurve, BrepSurface};
use crate::geom::{Curve, Fr, Surface, TAU, norm_angle};
use crate::numeric::{EPS_OFF, EPS_ON, IVec3, Mag, iabs, mag};
use crate::ssi::model::Model;
use crate::ssi::query::nearest;
use crate::ssi::{Component, Domain, Prepared, Singular, SsiError, components};
use kcore::math::atan2;
use kgeom::vec::Vec3;
use ktopo::entity::Sense;
use std::sync::Arc;

/// Places on one curve closer than this are the same.
const SAME: f64 = 1e-6;
/// Length over which an edge ending in the plane may stay in the guard band:
/// it then leaves at an angle of 1e-3 or more.
const SHALLOW: f64 = 1e-4;
/// Distance of the carrier of a spline face's section from the surface and
/// the plane, as a share of the surface's reach.
const FIT: f64 = 1e-9;
/// Sines below this count as tangent.
const FLAT: f64 = 1e-7;

/// Where arcs of the outline meet.
#[derive(Debug, Clone)]
struct Node {
    at: Vec3,
    /// The vertex, or the edge the plane crosses here.
    vertex: Option<usize>,
    edge: usize,
}

/// A parameter range.
type Span = (f64, f64);
/// Nodes at the start and the end of an arc; a closed one has none.
type Ends = Option<(usize, usize)>;

/// One directed arc.
#[derive(Debug, Clone)]
struct Arc1 {
    path: Use,
    ends: Ends,
}

fn tangent(at: Vec3) -> QueryError {
    QueryError::Tangent { at: at.to_array() }
}

fn unsure(what: &'static str, at: Vec3) -> QueryError {
    QueryError::Ambiguous {
        what,
        at: at.to_array(),
    }
}

/// A component of the carrier's section, ready for evaluation.
enum Strand {
    Plain(Curve),
    General(Box<Prepared>),
    Spline(Arc<Thread>),
}

impl Strand {
    fn of(c: &Component) -> Option<Strand> {
        let plain = |c: BrepCurve| Curve::of(&c).map(Strand::Plain);
        match *c {
            Component::Line(l) => plain(BrepCurve::Line(l)),
            Component::Circle(c) => plain(BrepCurve::Circle(c)),
            Component::Ellipse(e) => plain(BrepCurve::Ellipse(e)),
            Component::Curve(c) => Some(Strand::General(Box::new(c.prepare()))),
        }
    }

    /// Parameter of the point nearest to `p` and its distance.
    fn nearest(&self, p: Vec3) -> (f64, f64) {
        match self {
            Strand::Plain(c) => {
                let t = c.param(p);
                (t, c.eval(t).dist(p))
            }
            Strand::General(c) => nearest(c, p).unwrap_or((0.0, f64::INFINITY)),
            Strand::Spline(c) => c.nearest(p),
        }
    }

    fn period(&self) -> Option<f64> {
        match self {
            Strand::Plain(Curve::Line { .. }) => None,
            Strand::Plain(_) => Some(TAU),
            Strand::General(c) => match c.curve().domain() {
                Domain::Periodic { period } => Some(period),
                Domain::Open { .. } => None,
            },
            Strand::Spline(c) => c.period(),
        }
    }

    fn eval(&self, t: f64) -> Vec3 {
        match self {
            Strand::Plain(c) => c.eval(t),
            Strand::General(c) => c.eval(t),
            Strand::Spline(c) => c.eval(t),
        }
    }

    fn path(&self, range: (f64, f64), ring: bool) -> Option<Use> {
        let piece = match self {
            Strand::Plain(Curve::Line { o, d }) => Piece3::Line { o: *o, d: *d },
            Strand::Plain(Curve::Circle(f, r)) => Piece3::Conic {
                o: f.o,
                a: f.x * *r,
                b: f.y * *r,
            },
            Strand::Plain(Curve::Ellipse(f, a, b)) => Piece3::Conic {
                o: f.o,
                a: f.x * *a,
                b: f.y * *b,
            },
            Strand::General(c) => {
                let model = Model::new(c.curve(), range, ring)?;
                Piece3::Section(track::Strand::Model(Arc::new(model)))
            }
            Strand::Spline(c) => {
                let thread = Thread::new(c.curve(), range, ring)?;
                Piece3::Section(track::Strand::Thread(Arc::new(thread)))
            }
        };
        Some(Use {
            piece,
            range,
            ring,
            forward: true,
        })
    }
}

/// The tracing of one section.
struct Tracer<'a> {
    solid: &'a Inquiry,
    plane: BrepSurface,
    fr: Fr,
    nodes: Vec<Node>,
    arcs: Vec<Arc1>,
    /// Edges lying in the plane.
    flat: Vec<bool>,
}

/// The closed boundary chains of the section of `solid` by the plane
/// `plane` with frame `fr`, each with the material on its left.
pub(super) fn chains(
    solid: &Inquiry,
    plane: BrepSurface,
    fr: Fr,
) -> Result<Vec<Vec<Use>>, QueryError> {
    let mut t = Tracer {
        solid,
        plane,
        fr,
        nodes: Vec::new(),
        arcs: Vec::new(),
        flat: vec![false; solid.edges.len()],
    };
    t.find_nodes()?;
    t.edges_in_plane()?;
    for face in 0..solid.faces.len() {
        t.cut_face(face)?;
    }
    t.link()
}

impl Tracer<'_> {
    fn find_nodes(&mut self) -> Result<(), QueryError> {
        let wall = Surface::Plane(self.fr);
        let mut on = vec![false; self.solid.vertices.len()];
        for (v, &p) in self.solid.vertices.iter().enumerate() {
            if !self.solid.used[v] {
                continue;
            }
            match mag(iabs(self.fr.ilocal(IVec3::of(p)).z)) {
                Mag::Off => {}
                Mag::Ambiguous => return Err(unsure("vertex near the section plane", p)),
                Mag::On => {
                    on[v] = true;
                    self.nodes.push(Node {
                        at: p,
                        vertex: Some(v),
                        edge: usize::MAX,
                    });
                }
            }
        }
        for (e, edge) in self.solid.edges.iter().enumerate() {
            for c in self.solid.edge_contacts(&wall, 1.0, e) {
                let p = edge.curve.eval(c.t);
                if c.kind == Kind::Along {
                    self.flat[e] = true;
                    continue;
                }
                // Leaving the plane at its end, an edge meets it nowhere else;
                // how long it stays near depends on the angle.
                let reach = if c.cut_off { SHALLOW } else { SAME };
                let long = self.solid.edge_length(e, c.span) > reach;
                let at_end = edge
                    .ends
                    .into_iter()
                    .flatten()
                    .any(|v| on[v] && self.solid.vertices[v].dist(p) <= 2.0 * SAME);
                match c.kind {
                    _ if at_end && !long => {}
                    Kind::Cross { flat: false } if !at_end => self.nodes.push(Node {
                        at: p,
                        vertex: None,
                        edge: e,
                    }),
                    Kind::Unsure => return Err(unsure("edge near the section plane", p)),
                    _ => return Err(tangent(p)),
                }
            }
        }
        Ok(())
    }

    /// The two faces of every edge with the sense they use it in.
    fn sides(&self, e: usize) -> Vec<(usize, f64)> {
        let mut out = Vec::new();
        for (face, f) in self.solid.brep.faces.iter().enumerate() {
            for u in f.loops.iter().flat_map(|lp| &lp.uses) {
                if u.edge.0 == e {
                    let sense = if u.sense == Sense::Forward { 1.0 } else { -1.0 };
                    out.push((face, sense));
                }
            }
        }
        out
    }

    fn edges_in_plane(&mut self) -> Result<(), QueryError> {
        for e in 0..self.solid.edges.len() {
            if !self.flat[e] {
                continue;
            }
            let edge = &self.solid.edges[e];
            let t = 0.5 * (edge.range.0 + edge.range.1);
            let p = edge.curve.eval(t);
            let along = edge.piece.piece.deriv(t).normalized();
            let sides = self.sides(e);
            let (Some(d), &[(f, _), (g, sg)]) = (along, &sides[..]) else {
                return Err(QueryError::InvalidForm {
                    face: sides.first().map_or(0, |s| s.0),
                });
            };
            let (n, m) = (self.solid.normal(f, p), self.solid.normal(g, p));
            // Direction into the second face, and to the left in the plane.
            let into = m.cross(d * sg);
            let convex = into.dot(n) < 0.0;
            let left = self.fr.z.cross(d);
            let mut filled = [false; 2];
            for (slot, side) in filled.iter_mut().zip([left, -left]) {
                let (a, b) = (side.dot(n), side.dot(m));
                if a.abs() <= FLAT || b.abs() <= FLAT {
                    return Err(tangent(p));
                }
                *slot = if convex {
                    a < 0.0 && b < 0.0
                } else {
                    a < 0.0 || b < 0.0
                };
            }
            if filled[0] == filled[1] {
                return Err(tangent(p));
            }
            let mut path = edge.piece.clone();
            path.forward = filled[0];
            let ends = match edge.ends {
                None => None,
                Some([a, b]) => {
                    let find = |v| self.nodes.iter().position(|n| n.vertex == Some(v));
                    let (Some(a), Some(b)) = (find(a), find(b)) else {
                        return Err(unsure("edge near the section plane", p));
                    };
                    Some(if filled[0] { (a, b) } else { (b, a) })
                }
            };
            self.arcs.push(Arc1 { path, ends });
        }
        Ok(())
    }

    /// Range of the plane's normal coordinate over a face, or beyond.
    fn heights(&self, face: usize) -> (f64, f64) {
        let (lo, hi) = self.solid.span_along(face, self.fr.z);
        let level = self.fr.z.dot(self.fr.o);
        (lo - level, hi - level)
    }

    fn cut_face(&mut self, face: usize) -> Result<(), QueryError> {
        let (lo, hi) = self.heights(face);
        if lo > EPS_OFF || hi < -EPS_OFF {
            return Ok(());
        }
        let f = &self.solid.faces[face];
        let surf = match &f.surf {
            Sheet::Plain(surf) => surf,
            Sheet::Spline(skin) => {
                let strands = self.cut_skin(face, skin)?;
                return self.keep(face, &strands, &|_| false);
            }
        };
        let carrier = &self.solid.brep.surfaces[self.solid.brep.faces[face].surface.0];
        let found = components(carrier, &self.plane).map_err(|error| match error {
            SsiError::Coincident => QueryError::Coincident { face },
            SsiError::Ambiguous { what, near } => {
                unsure(what, near.unwrap_or(self.solid.boundary_point(face)))
            }
            SsiError::NotSupported { reason, .. }
            | SsiError::InvalidInput(reason)
            | SsiError::Limit(reason) => unsure(reason, self.solid.boundary_point(face)),
            SsiError::OutOfDomain => unsure("face near the section plane", surf.frame().o),
        })?;
        for s in &found.singular {
            if let Singular::Node { point, .. } | Singular::Isolated { point } = s {
                // A cone's apex is not part of any face.
                let apex = matches!(surf, Surface::Cone(c) if c.apex().dist(*point) <= SAME);
                if !apex && self.solid.place(face, surf.project(*point)) != Place::Outside {
                    return Err(tangent(*point));
                }
            }
        }
        let strands: Vec<Strand> = found.components.iter().filter_map(Strand::of).collect();
        if strands.len() != found.components.len() {
            return Err(QueryError::InvalidForm { face });
        }
        let touch = |k: usize| {
            found
                .singular
                .iter()
                .any(|s| matches!(s, Singular::Touch { component } if *component == k))
        };
        self.keep(face, &strands, &touch)
    }

    /// The components of a face's spline carrier in the plane.
    fn cut_skin(&self, face: usize, skin: &Skin) -> Result<Vec<Strand>, QueryError> {
        let surface = skin.surface();
        let tolerance = FIT * surface.reach().max(1.0);
        let mut out = Vec::new();
        for curve in slice(surface, self.fr.o, self.fr.z, tolerance)? {
            let (range, ring) = (curve.domain(), curve.period().is_some());
            let thread = Thread::new(&Arc::new(curve), range, ring)
                .ok_or(QueryError::InvalidForm { face })?;
            out.push(Strand::Spline(Arc::new(thread)));
        }
        Ok(out)
    }

    /// Keep what lies in the face of the strands on its carrier; `touch`
    /// tells those along which the plane is tangent.
    fn keep(
        &mut self,
        face: usize,
        strands: &[Strand],
        touch: &dyn Fn(usize) -> bool,
    ) -> Result<(), QueryError> {
        let stops = self.stops(face, strands)?;
        for (k, (strand, mut stops)) in strands.iter().zip(stops).enumerate() {
            stops.sort_by(|a, b| a.0.total_cmp(&b.0));
            let before = self.arcs.len();
            self.split(face, strand, &stops)?;
            if touch(k) && self.arcs.len() > before {
                return Err(tangent(strand.eval(stops.first().map_or(0.0, |s| s.0))));
            }
        }
        Ok(())
    }

    /// The nodes on the boundary of a face as parameters of the strand each
    /// lies on.
    fn stops(&self, face: usize, strands: &[Strand]) -> Result<Vec<Vec<(f64, usize)>>, QueryError> {
        let f = &self.solid.faces[face];
        let mut out = vec![Vec::new(); strands.len()];
        for (k, node) in self.nodes.iter().enumerate() {
            let mine = match node.vertex {
                Some(v) => f
                    .edges
                    .iter()
                    .any(|&e| self.solid.edges[e].ends.is_some_and(|x| x.contains(&v))),
                None => f.edges.contains(&node.edge),
            };
            if !mine {
                continue;
            }
            let mut near: Vec<(f64, f64, usize)> = strands
                .iter()
                .enumerate()
                .map(|(s, strand)| {
                    let (t, d) = strand.nearest(node.at);
                    (d, t, s)
                })
                .collect();
            near.sort_by(|a, b| a.0.total_cmp(&b.0));
            match near[..] {
                [(d, t, s), ref rest @ ..]
                    if d <= SAME && rest.first().is_none_or(|r| r.0 > 10.0 * SAME) =>
                {
                    let t = strands[s].period().map_or(t, |p| wrap(t, p));
                    out[s].push((t, k));
                }
                // A vertex may touch the plane without the face reaching
                // through it only on a tangent carrier.
                _ => return Err(unsure("where the section passes an edge", node.at)),
            }
        }
        Ok(out)
    }

    /// Keep the arcs of a strand, between consecutive stops, inside a face.
    fn split(
        &mut self,
        face: usize,
        strand: &Strand,
        stops: &[(f64, usize)],
    ) -> Result<(), QueryError> {
        let mut spans: Vec<(Span, Ends)> = stops
            .windows(2)
            .map(|w| ((w[0].0, w[1].0), Some((w[0].1, w[1].1))))
            .collect();
        match (strand.period(), stops) {
            (Some(period), []) => spans.push(((0.0, period), None)),
            (Some(period), [first, .., last]) => {
                spans.push(((last.0, first.0 + period), Some((last.1, first.1))));
            }
            (Some(period), [only]) => {
                spans.push(((only.0, only.0 + period), Some((only.1, only.1))));
            }
            // An open strand leaves every bounded face through its boundary.
            (None, _) => {}
        }
        let f = &self.solid.faces[face];
        for (range, ends) in spans {
            let at = |s: f64| strand.eval(range.0 + s * (range.1 - range.0));
            let m = at(0.5);
            if ends.is_some() && at(0.25).dist(m) + m.dist(at(0.75)) <= SAME {
                return Err(unsure("two edges meet the plane next to each other", m));
            }
            match self.solid.place(face, f.surf.project(m)) {
                Place::Outside => continue,
                // An edge in the plane is an arc of its own.
                Place::Edge(e) if self.flat[e] => continue,
                Place::Interior => {}
                _ => return Err(unsure("section near an edge", m)),
            }
            let mut path = strand
                .path(range, ends.is_none())
                .ok_or(QueryError::InvalidForm { face })?;
            let way = self.fr.z.cross(self.solid.normal(face, m));
            let t = 0.5 * (range.0 + range.1);
            let run = path.piece.deriv(t);
            let along = run.dot(way);
            if way.norm() <= FLAT || along.abs() < 0.5 * run.norm() * way.norm() {
                return Err(tangent(m));
            }
            path.forward = along > 0.0;
            let ends = ends.map(|(a, b)| if path.forward { (a, b) } else { (b, a) });
            self.arcs.push(Arc1 { path, ends });
        }
        Ok(())
    }

    /// Unit direction in which an arc leaves its start or arrives at its
    /// end.
    fn heading(&self, arc: usize, start: bool) -> Option<Vec3> {
        let u = &self.arcs[arc].path;
        let t = if start == u.forward {
            u.range.0
        } else {
            u.range.1
        };
        let d = u.piece.deriv(t).normalized()?;
        Some(if u.forward { d } else { -d })
    }

    fn link(self) -> Result<Vec<Vec<Use>>, QueryError> {
        let mut leaving: Vec<Vec<usize>> = vec![Vec::new(); self.nodes.len()];
        let mut arriving = vec![0usize; self.nodes.len()];
        for (k, a) in self.arcs.iter().enumerate() {
            if let Some((from, to)) = a.ends {
                leaving[from].push(k);
                arriving[to] += 1;
            }
        }
        for (k, node) in self.nodes.iter().enumerate() {
            if leaving[k].len() != arriving[k] {
                return Err(unsure("section outline does not close", node.at));
            }
            // The plane touches the solid's boundary here from one side.
            if arriving[k] == 0 {
                return Err(tangent(node.at));
            }
        }
        let mut next = vec![usize::MAX; self.arcs.len()];
        let mut taken = vec![false; self.arcs.len()];
        for (k, a) in self.arcs.iter().enumerate() {
            let Some((_, node)) = a.ends else { continue };
            let at = self.nodes[node].at;
            let bad = || unsure("two outlines meet tangentially", at);
            let choice = if let [only] = leaving[node][..] {
                only
            } else {
                let back = -self.heading(k, false).ok_or_else(bad)?;
                let mut turns: Vec<(f64, usize)> = Vec::new();
                for &out in &leaving[node] {
                    let d = self.heading(out, true).ok_or_else(bad)?;
                    let clockwise = -atan2(back.cross(d).dot(self.fr.z), back.dot(d));
                    turns.push((norm_angle(clockwise), out));
                }
                turns.sort_by(|a, b| a.0.total_cmp(&b.0));
                let close = turns.windows(2).any(|w| w[1].0 - w[0].0 <= FLAT);
                if close || turns.iter().any(|t| t.0 <= FLAT || t.0 >= TAU - FLAT) {
                    return Err(bad());
                }
                turns[0].1
            };
            if core::mem::replace(&mut taken[choice], true) {
                return Err(bad());
            }
            next[k] = choice;
        }
        let mut done = vec![false; self.arcs.len()];
        let mut out = Vec::new();
        for first in 0..self.arcs.len() {
            let mut chain = Vec::new();
            let mut k = first;
            while !core::mem::replace(&mut done[k], true) {
                chain.push(self.arcs[k].path.clone());
                if self.arcs[k].ends.is_none() {
                    break;
                }
                k = next[k];
            }
            if !chain.is_empty() {
                out.push(chain);
            }
        }
        Ok(out)
    }
}

fn wrap(t: f64, period: f64) -> f64 {
    let t = t.rem_euclid(period);
    if t < period { t } else { 0.0 }
}

/// Whether a chain lies inside the region left of another one.
pub(super) fn encloses(fr: &Fr, outer: &[Use], inner: &[Use]) -> Result<bool, QueryError> {
    let loops = [outer.to_vec()];
    for u in inner {
        for share in [0.5, 0.31, 0.77] {
            let p = u.piece.eval(u.range.0 + share * (u.range.1 - u.range.0));
            let place = onface::locate(&Surface::Plane(*fr), 1.0, &loops, p, EPS_ON);
            match place {
                onface::Membership::In => return Ok(true),
                onface::Membership::Out => return Ok(false),
                onface::Membership::Unknown => {}
            }
        }
    }
    let at = inner.first().map_or(fr.o, |u| u.piece.eval(u.range.0));
    Err(unsure("which outline a hole lies in", at))
}
