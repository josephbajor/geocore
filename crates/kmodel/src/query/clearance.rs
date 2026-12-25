//! Minimum distance between two solids.
//!
//! 1. *Upper bound.* Alternating nearest-point steps from the closest pair
//!    of boxes give a pair of boundary points near a local minimum.
//! 2. *Contact.* An edge of one solid meeting a face of the other is a
//!    certified contact of [`super::contact`] located on the face.
//! 3. *Minimum.* Every pair of a vertex, edge or face of one solid with one
//!    of the other whose boxes are closer than the best distance contributes
//!    its critical pairs ([`super::critical`]), located on both entities.
//!    The smallest located distance is the minimum over the boundaries.
//! 4. *Crossing faces.* When no edge comes near the other solid's boundary,
//!    two faces can still cross in closed curves inside both. Each
//!    connected component of the intersection of the carriers then lies in
//!    both faces or in neither pair's interior as a whole, so one point per
//!    component ([`crate::ssi`]) decides. A torus against a cylinder, cone
//!    or torus has no such section; there the torus is covered by cells,
//!    each certified to miss the other face, until none is left or a
//!    common point inside both faces turns up.
//! 5. *Nesting.* Disjoint boundaries: one solid lies inside the other
//!    exactly when some shell of it does, decided by one point per shell.
//!
//! When the boundaries touch, whether the interiors overlap as well is
//! decided by an edge passing through a face into the material, a vertex
//! inside the other solid, or else by the general Boolean's intersection.

use super::contact::{Kind, offset};
use super::cover::{Angles, Trig, along};
use super::critical::{Carrier, Conic, Pair, Skeleton};
use super::index::{Inquiry, Item, Place};
use super::nearest::{PointClass, Search, Side, box_distance, rounding};
use super::{Entity, QueryError};
use crate::boolean::{BoolOp, boolean};
use crate::brep::Brep;
use crate::geom::{Surface, TAU, finite3, torus_eval};
use crate::numeric::{EPS_OFF, EPS_ON, IVec3, Mag, iabs, ipt, isincos, ispan, mag};
use crate::ssi::{Component, Domain, Singular, SsiError, components};
use kgeom::aabb::Aabb3;
use kgeom::vec::{Point3, Vec3};
use std::collections::VecDeque;

/// Work cap of a two-parameter subdivision, in cells.
const CELLS: usize = 60_000;

/// Offset at which a common point of two carriers counts as found; far
/// below the coincidence threshold divided by the least crossing angle.
const CONVERGED: f64 = 1e-12;
/// Distances between ellipse arcs are resolved to this.
const RESOLVED: f64 = 1e-3 * EPS_ON;

/// A boundary point of one solid.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Witness {
    /// The point.
    pub point: Point3,
    /// The entity it lies on.
    pub entity: Entity,
}

/// How two solids lie to each other.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Clearance {
    /// Disjoint, with a positive minimum distance.
    Apart {
        /// Minimum distance.
        distance: f64,
        /// No two points are nearer than `distance - tolerance`.
        tolerance: f64,
        /// Nearest points: on the first solid and on the second.
        witness: [Witness; 2],
    },
    /// The boundaries meet within [`EPS_ON`] and the interiors do not
    /// overlap.
    Touching {
        /// Points in contact.
        witness: [Witness; 2],
    },
    /// The interiors overlap.
    Interfering {
        /// A point of the common region or of its boundary.
        at: Point3,
    },
}

impl Clearance {
    /// The minimum distance: zero for touching and interfering solids.
    pub fn distance(&self) -> f64 {
        match self {
            Clearance::Apart { distance, .. } => *distance,
            _ => 0.0,
        }
    }

    /// The nearest points, absent for interfering solids.
    pub fn witness(&self) -> Option<[Witness; 2]> {
        match self {
            Clearance::Apart { witness, .. } | Clearance::Touching { witness } => Some(*witness),
            Clearance::Interfering { .. } => None,
        }
    }
}

/// A contact between an edge of one solid and the boundary of the other.
enum Touch {
    None,
    /// The edge meets the boundary.
    Point(Vec3),
    /// The edge passes through a face into the material.
    Pierce(Vec3),
}

fn undecided(what: &'static str, at: Vec3) -> QueryError {
    QueryError::Ambiguous {
        what,
        at: at.to_array(),
    }
}

impl Inquiry {
    /// The minimum distance to another solid (see [`distance`]).
    pub fn distance(&self, other: &Inquiry) -> Result<Clearance, QueryError> {
        let search = self.boundary_distance(other)?;
        let round = rounding(self.scale().max(other.scale()));
        let Some((x, ix, y, iy)) = search.best else {
            search.tolerance(round)?;
            return Err(undecided("nearest points", self.boundary_point(0)));
        };
        let witness = [(x, ix), (y, iy)].map(|(point, item)| Witness {
            point,
            entity: item.entity(),
        });
        if search.value <= EPS_ON {
            return self.overlap(other, witness);
        }
        let tolerance = search.tolerance(round)?;
        if search.value - tolerance <= EPS_OFF {
            return Err(undecided("gap in the guard band", x));
        }
        if let Some(at) = self.faces_cross(other)? {
            return Ok(Clearance::Interfering { at });
        }
        for (solid, inner) in [(self, other), (other, self)] {
            if let Some(at) = solid.holds_shell_of(inner)? {
                return Ok(Clearance::Interfering { at });
            }
        }
        Ok(Clearance::Apart {
            distance: search.value,
            tolerance,
            witness,
        })
    }

    /// The nearest pair of boundary points, `value ≤ EPS_ON` for contact.
    fn boundary_distance(&self, other: &Inquiry) -> Result<Search, QueryError> {
        let round = rounding(self.scale().max(other.scale()));
        let mut search = Search::new(f64::INFINITY);
        self.first_guess(other, &mut search)?;
        if search.value <= EPS_ON {
            return Ok(search);
        }
        let (mine, theirs) = (self.entities(), other.entities());
        let (ta, tb) = (Inquiry::tree(&mine)?, Inquiry::tree(&theirs)?);
        // Edges through faces: only where the boxes meet.
        for (i, j) in ta
            .overlapping_pairs(&tb, EPS_OFF)
            .map_err(|_| QueryError::Empty)?
        {
            let touch = match (mine[i].0, theirs[j].0) {
                (Item::Edge(e), Item::Face(f)) => self.edge_meets(e, other, f)?,
                (Item::Face(f), Item::Edge(e)) => other.edge_meets(e, self, f)?,
                _ => Touch::None,
            };
            if let Touch::Point(p) | Touch::Pierce(p) = touch {
                let mut zero = Search::new(f64::INFINITY);
                zero.offer(
                    Side::On(self, mine[i].0),
                    Side::On(other, theirs[j].0),
                    Pair {
                        a: self.on_item(mine[i].0, p),
                        b: other.on_item(theirs[j].0, p),
                        slack: 0.0,
                    },
                );
                if zero.value <= EPS_ON {
                    return Ok(zero);
                }
                return Err(undecided("edge meeting a face boundary", p));
            }
        }
        let margin = search.value + 2.0 * round;
        let mut pairs: Vec<(f64, usize, usize)> = ta
            .overlapping_pairs(&tb, margin)
            .map_err(|_| QueryError::Empty)?
            .into_iter()
            .map(|(i, j)| {
                let gap = mine[i].1.squared_distance_lower_bound(theirs[j].1).sqrt();
                ((gap - round).max(0.0), i, j)
            })
            .collect();
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0).then((a.1, a.2).cmp(&(b.1, b.2))));
        for (bound, i, j) in pairs {
            if search.beyond(bound) {
                break;
            }
            self.pair(other, mine[i].0, theirs[j].0, bound, &mut search);
        }
        Ok(search)
    }

    fn carrier(&self, item: Item) -> Carrier {
        match item {
            Item::Vertex(v) => Carrier::point(self.vertices[v]),
            Item::Edge(e) => Carrier::edge(&self.edges[e]),
            Item::Face(f) => Carrier::face(&self.faces[f]),
        }
    }

    /// The point of an entity's carrier nearest to `p`, a point on it to
    /// within the coincidence threshold.
    fn on_item(&self, item: Item, p: Vec3) -> Vec3 {
        match item {
            Item::Vertex(v) => self.vertices[v],
            Item::Edge(e) => {
                let c = &self.edges[e].curve;
                c.eval(c.param(p))
            }
            Item::Face(f) => self.faces[f].surf.project(p),
        }
    }

    fn pair(&self, other: &Inquiry, a: Item, b: Item, bound: f64, search: &mut Search) {
        let (ca, cb) = (self.carrier(a), other.carrier(b));
        let (sa, sb) = (Side::On(self, a), Side::On(other, b));
        if let (Skeleton::Conic(p), Skeleton::Conic(q)) = (&ca.skeleton, &cb.skeleton)
            && !p.circle
            && !q.circle
        {
            ellipses((sa, p), (sb, q), bound, search);
            return;
        }
        search.carriers((sa, &ca), (sb, &cb), bound);
    }

    /// Alternate nearest points between the solids from the nearest boxes.
    fn first_guess(&self, other: &Inquiry, search: &mut Search) -> Result<(), QueryError> {
        let gap = |a: &Aabb3, b: &Aabb3| (a.min - b.max).max(b.min - a.max);
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let mut start: Option<(f64, Vec3)> = None;
        for f in &self.faces {
            for g in &other.faces {
                let d = gap(&f.bbox, &g.bbox).max(zero).norm();
                if start.is_none_or(|s| d < s.0) {
                    let lo = f.bbox.min.max(g.bbox.min.min(f.bbox.max));
                    let hi = f.bbox.max.min(g.bbox.max.max(f.bbox.min));
                    start = Some((d, (lo + hi) * 0.5));
                }
            }
        }
        let Some((_, mut p)) = start else {
            return Err(QueryError::Empty);
        };
        for _ in 0..6 {
            // A refusal here only costs the shortcut.
            let Ok(x) = self.closest_point(p) else { break };
            let Ok(y) = other.closest_point(x.point) else {
                break;
            };
            if y.distance < search.value {
                let before = search.value;
                search.value = y.distance;
                search.best = Some((x.point, item_of(x.entity), y.point, item_of(y.entity)));
                if before - y.distance <= 1e-9 * before {
                    break;
                }
            } else {
                break;
            }
            p = y.point;
        }
        // Any two boundary points bound the distance when the walk was
        // refused.
        if search.best.is_none() {
            let far = self.boundary_point(0).dist(other.boundary_point(0));
            search.value = far * (1.0 + 1e-9) + EPS_OFF;
        }
        Ok(())
    }

    /// Whether edge `e` meets face `f` of `other`.
    fn edge_meets(&self, e: usize, other: &Inquiry, f: usize) -> Result<Touch, QueryError> {
        let (edge, face) = (&self.edges[e], &other.faces[f]);
        let mut touch = Touch::None;
        // An end on the face cuts a contact short: decide it by itself.
        for v in edge.ends.into_iter().flatten() {
            let p = self.vertices[v];
            let gap = offset(&face.surf, face.nappe, IVec3::of(p));
            match (mag(iabs(gap)), other.place(f, face.surf.project(p))) {
                (Mag::Off, _) | (_, Place::Outside) => {}
                (Mag::Ambiguous, _) | (_, Place::Unsure) => {
                    return Err(undecided("vertex in the guard band of a face", p));
                }
                _ => touch = Touch::Point(p),
            }
        }
        for c in self.edge_contacts(&face.surf, face.nappe, e) {
            let p = edge.curve.eval(c.t);
            match (c.kind, other.place(f, face.surf.project(p))) {
                (Kind::Cross { flat: false }, Place::Interior)
                    if self.place_on_edge(e, p) == Place::Edge(e) =>
                {
                    return Ok(Touch::Pierce(p));
                }
                // An edge on the carrier meets the face at a vertex, at an
                // edge or as a whole: the critical pairs find it.
                (Kind::Along, _) => {}
                (Kind::Unsure, Place::Outside) => {
                    let foot = face.surf.project(p);
                    let reach = self.edge_length(e, c.span) + 2.0 * EPS_OFF;
                    if reach > 0.5 * bend(&face.surf, foot) || !other.outside_by(f, foot, reach) {
                        return Err(undecided("edge near a face's carrier", p));
                    }
                }
                (_, Place::Outside) => {}
                (Kind::Unsure, _) if matches!(touch, Touch::Point(_)) => {}
                (Kind::Unsure, _) | (_, Place::Unsure) => {
                    return Err(undecided("edge meeting a face", p));
                }
                _ => touch = Touch::Point(p),
            }
        }
        Ok(touch)
    }

    /// Bound of the length of edge `e` over a parameter span.
    fn edge_length(&self, e: usize, span: (f64, f64)) -> f64 {
        let speed = self.edges[e].curve.ideriv(ispan(span.0, span.1)).norm();
        speed.hi() * (span.1 - span.0)
    }

    /// Decide overlap for solids whose boundaries meet.
    fn overlap(&self, other: &Inquiry, witness: [Witness; 2]) -> Result<Clearance, QueryError> {
        for (a, b) in [(self, other), (other, self)] {
            for e in 0..a.edges.len() {
                for f in 0..b.faces.len() {
                    if !a.edges[e].bbox.intersects(b.faces[f].bbox) {
                        continue;
                    }
                    if let Ok(Touch::Pierce(at)) = a.edge_meets(e, b, f) {
                        return Ok(Clearance::Interfering { at });
                    }
                }
            }
            for (v, &at) in a.vertices.iter().enumerate() {
                if a.used[v] && b.bbox.contains(at) && b.classify(at) == Ok(PointClass::Inside) {
                    return Ok(Clearance::Interfering { at });
                }
            }
        }
        let common =
            boolean(&self.brep, &other.brep, BoolOp::Intersect).map_err(QueryError::Boolean)?;
        if common.solids.is_empty() {
            return Ok(Clearance::Touching { witness });
        }
        Ok(Clearance::Interfering {
            at: Inquiry::new(&common)?.boundary_point(0),
        })
    }

    /// Some point of a face's boundary, or of the face when it has none.
    fn boundary_point(&self, face: usize) -> Vec3 {
        let f = &self.faces[face];
        match f.edges.first() {
            Some(&e) => {
                let (t0, t1) = self.edges[e].range;
                self.edges[e].curve.eval(0.5 * (t0 + t1))
            }
            None => {
                let fr = f.surf.frame();
                let out = match f.surf {
                    Surface::Torus(_, big, small) => big + small,
                    Surface::Sphere(_, r) | Surface::Cyl(_, r) => r,
                    _ => 0.0,
                };
                fr.o + fr.x * out
            }
        }
    }

    /// A point of a shell of `inner` inside this solid; the boundaries are
    /// known to be apart.
    fn holds_shell_of(&self, inner: &Inquiry) -> Result<Option<Vec3>, QueryError> {
        for solid in &inner.brep.solids {
            for shell in core::iter::once(&solid.outer).chain(&solid.cavities) {
                let Some(face) = shell.faces.first() else {
                    continue;
                };
                if face.0 >= inner.faces.len() {
                    return Err(QueryError::InvalidForm { face: face.0 });
                }
                let p = inner.boundary_point(face.0);
                if self.bbox.contains(p) && self.classify(p)? == PointClass::Inside {
                    return Ok(Some(p));
                }
            }
        }
        Ok(None)
    }

    /// A common point of two faces whose carriers have no section in closed
    /// form (one is a torus), or `None` when they certainly miss each other.
    fn torus_crosses(
        &self,
        i: usize,
        other: &Inquiry,
        j: usize,
    ) -> Result<Option<Vec3>, QueryError> {
        let found = match self.faces[i].surf {
            Surface::Torus(..) => self.cover_torus(i, other, j),
            _ => other.cover_torus(j, self, i),
        };
        let (f, g) = (&self.faces[i].bbox, &other.faces[j].bbox);
        found.ok_or(undecided(
            "whether two faces cross",
            (f.min.max(g.min) + f.max.min(g.max)) * 0.5,
        ))
    }

    /// Cover the torus of face `k` by cells of its two angles. A cell is
    /// dropped when it misses one of the boxes or keeps one sign of the
    /// distance from the other carrier, or when it, or the part of the other
    /// carrier within its reach, lies outside the trimmed face. Common points
    /// are searched from the cells' middles. `None` when undecided.
    fn cover_torus(&self, k: usize, other: &Inquiry, l: usize) -> Option<Option<Vec3>> {
        let (f, g) = (&self.faces[k], &other.faces[l]);
        let Surface::Torus(fr, big, small) = f.surf else {
            return None;
        };
        let misses = |p: &IVec3, b: &Aabb3| {
            let (lo, hi) = (b.min, b.max);
            p.x.hi() < lo.x
                || p.x.lo() > hi.x
                || p.y.hi() < lo.y
                || p.y.lo() > hi.y
                || p.z.hi() < lo.z
                || p.z.lo() > hi.z
        };
        let (fb, gb) = (f.bbox.inflated(EPS_OFF), g.bbox.inflated(EPS_OFF));
        let full = (0.0, TAU);
        let mut queue = VecDeque::from([(full, full)]);
        let mut work = 0;
        while let Some((u, v)) = queue.pop_front() {
            work += 1;
            if work > CELLS {
                return None;
            }
            let ((su, cu), (sv, cv)) = (isincos(ispan(u.0, u.1)), isincos(ispan(v.0, v.1)));
            let rho = ipt(big) + cv * ipt(small);
            let p = IVec3::of(fr.o)
                .add(IVec3::of(fr.x).scale(cu * rho))
                .add(IVec3::of(fr.y).scale(su * rho))
                .add(IVec3::of(fr.z).scale(sv * ipt(small)));
            if misses(&p, &fb) || misses(&p, &gb) || !offset(&g.surf, g.nappe, p).contains_zero() {
                continue;
            }
            let (mu, mv) = (0.5 * (u.0 + u.1), 0.5 * (v.0 + v.1));
            let (lu, lv) = ((u.1 - u.0) * (big + small), (v.1 - v.0) * small);
            let middle = torus_eval(&fr, big, small, mu, mv);
            if work > 1 {
                if let Some(q) = common_point(&f.surf, &g.surf, middle)
                    && self.place(k, q) == Place::Interior
                    && other.place(l, q) == Place::Interior
                {
                    return Some(Some(q));
                }
                // Every point of the cell is this near its middle.
                let reach = 0.5 * (lu + lv) * (1.0 + 1e-12) + EPS_OFF;
                if self.outside_by(k, middle, reach) {
                    continue;
                }
                let foot = g.surf.project(middle);
                let apart = middle.dist(foot);
                if apart > reach
                    || (reach + apart < 0.5 * bend(&g.surf, foot)
                        && other.outside_by(l, foot, reach + apart))
                {
                    continue;
                }
            }
            if lu >= lv {
                queue.push_back(((u.0, mu), v));
                queue.push_back(((mu, u.1), v));
            } else {
                queue.push_back((u, (v.0, mv)));
                queue.push_back((u, (mv, v.1)));
            }
        }
        Some(None)
    }

    /// Whether a carrier point lies outside a face and farther than `reach`
    /// from every edge of it.
    fn outside_by(&self, face: usize, p: Vec3, reach: f64) -> bool {
        self.place(face, p) == Place::Outside
            && self.faces[face].edges.iter().all(|&e| {
                let data = &self.edges[e];
                if box_distance(&data.bbox, p) > reach {
                    return true;
                }
                let mut near = Search::new(reach);
                for v in data.ends.into_iter().flatten() {
                    let pair = Pair {
                        a: p,
                        b: self.vertices[v],
                        slack: 0.0,
                    };
                    near.offer(Side::Point, Side::On(self, Item::Vertex(v)), pair);
                }
                let (from, to) = (Carrier::point(p), Carrier::edge(data));
                let on = Side::On(self, Item::Edge(e));
                near.carriers((Side::Point, &from), (on, &to), 0.0);
                near.found_nothing()
            })
    }

    /// A common point of two crossing faces; no edge of either solid comes
    /// near the other's boundary.
    fn faces_cross(&self, other: &Inquiry) -> Result<Option<Vec3>, QueryError> {
        for (i, f) in self.faces.iter().enumerate() {
            for (j, g) in other.faces.iter().enumerate() {
                if !f.bbox.inflated(EPS_OFF).intersects(g.bbox) {
                    continue;
                }
                if separated(self, i, other, j) {
                    continue;
                }
                let (sa, sb) = (
                    &self.brep.surfaces[self.brep.faces[i].surface.0],
                    &other.brep.surfaces[other.brep.faces[j].surface.0],
                );
                let section = match components(sa, sb) {
                    Ok(section) => section,
                    // One carrier: the faces are apart or share an edge
                    // point, and no edge comes near.
                    Err(SsiError::Coincident) => {
                        for (s, k, t, l) in [(self, i, other, j), (other, j, self, i)] {
                            let p = s.boundary_point(k);
                            if t.place(l, p) != Place::Outside {
                                return Ok(Some(p));
                            }
                        }
                        continue;
                    }
                    Err(_) => {
                        if let Some(at) = self.torus_crosses(i, other, j)? {
                            return Ok(Some(at));
                        }
                        continue;
                    }
                };
                let mut samples: Vec<Vec3> = Vec::new();
                for c in &section.components {
                    match c {
                        // Runs to infinity: not inside a bounded face.
                        Component::Line(_) => {}
                        Component::Circle(c) => {
                            samples.push(c.frame().origin() + c.frame().x() * c.radius());
                        }
                        Component::Ellipse(e) => {
                            samples.push(e.frame().origin() + e.frame().x() * e.major_radius());
                        }
                        Component::Curve(c) => {
                            // An open component runs to infinity too.
                            if let Domain::Periodic { .. } = c.domain() {
                                samples.push(c.eval(0.0));
                            }
                        }
                    }
                }
                for s in &section.singular {
                    if let Singular::Node { point, .. } | Singular::Isolated { point } = s {
                        samples.push(*point);
                    }
                }
                for p in samples {
                    let places = (
                        self.place(i, f.surf.project(p)),
                        other.place(j, g.surf.project(p)),
                    );
                    match places {
                        (Place::Outside, _) | (_, Place::Outside) => {}
                        (Place::Interior, Place::Interior) => return Ok(Some(p)),
                        _ => return Err(undecided("whether two faces cross", p)),
                    }
                }
            }
        }
        Ok(None)
    }
}

fn item_of(e: Entity) -> Item {
    match e {
        Entity::Vertex(v) => Item::Vertex(v.0),
        Entity::Edge(e) => Item::Edge(e.0),
        Entity::Face(f) => Item::Face(f.0),
    }
}

/// Whether one of the faces is planar and the other lies wholly on one side
/// of its plane.
fn separated(a: &Inquiry, i: usize, b: &Inquiry, j: usize) -> bool {
    use super::bounds::{critical_points, edge_extremes};
    let side = |x: &Inquiry, i: usize, y: &Inquiry, j: usize| {
        let Surface::Plane(fr) = x.faces[i].surf else {
            return false;
        };
        let g = &y.faces[j];
        let mut low = f64::INFINITY;
        let mut high = f64::NEG_INFINITY;
        for &e in &g.edges {
            let edge = &y.edges[e];
            let s = edge_extremes(&edge.piece, fr.z);
            low = low.min(s.0);
            high = high.max(s.1);
        }
        for p in critical_points(&g.surf, fr.z) {
            let s = fr.z.dot(p);
            low = low.min(s);
            high = high.max(s);
        }
        let level = fr.z.dot(fr.o);
        low > level + EPS_OFF || high < level - EPS_OFF
    };
    side(a, i, b, j) || side(b, j, a, i)
}

/// A point on both carriers, to rounding, where they meet at a clear angle:
/// Newton steps on the two distances from `p`.
fn common_point(a: &Surface, b: &Surface, mut p: Vec3) -> Option<Vec3> {
    for _ in 0..12 {
        let (x, y) = (a.project(p), b.project(p));
        let (m, n) = (a.normal_at(x), b.normal_at(y));
        let (d, e) = ((p - x).dot(m), (p - y).dot(n));
        let c = m.dot(n);
        let s2 = 1.0 - c * c;
        // Too flat an angle, or a point where a normal fails.
        if s2.is_nan() || s2 <= 1e-4 {
            return None;
        }
        if d.abs().max(e.abs()) <= CONVERGED {
            return Some(p);
        }
        p = p - m * ((d - c * e) / s2) - n * ((e - c * d) / s2);
        if !finite3(p) {
            return None;
        }
    }
    None
}

/// A radius below which the part of a carrier in a ball about its point `p`
/// is in one piece.
fn bend(surf: &Surface, p: Vec3) -> f64 {
    match surf {
        Surface::Plane(_) => f64::INFINITY,
        Surface::Cyl(_, r) | Surface::Sphere(_, r) => *r,
        // The hole of a ring can be narrower than its tube.
        Surface::Torus(_, big, small) => small.min(big - small),
        Surface::Cone(k) => p.dist(k.apex()) * k.sa.min(k.ca),
    }
}

/// The least distance between two ellipse arcs: branch and bound over the
/// parameter rectangle. A cell is dropped when its distance is certainly
/// no better than the best found, or when the squared distance is strictly
/// monotone in one parameter over it (its least value then lies on the
/// cell's rim, in a neighbour, or at an arc end, which the vertex pairs
/// cover).
fn ellipses(
    (sa, p): (Side<'_>, &Conic),
    (sb, q): (Side<'_>, &Conic),
    bound: f64,
    search: &mut Search,
) {
    // Differences in the frame of the second ellipse, where arcs of
    // parallel ellipses keep a constant normal offset.
    let x = q.a * (1.0 / q.a.norm());
    let y = q.b * (1.0 / q.b.norm());
    let axes = [x, y, x.cross(y)];
    let trig = |c: &Conic, d: Vec3| {
        let [o, a, b] = along(c.o, c.a, c.b, q.o, d);
        Trig::first(o, a, b)
    };
    let first = axes.map(|d| trig(p, d));
    let second = axes.map(|d| trig(q, d));
    let (first_d, second_d) = (
        first.each_ref().map(Trig::deriv),
        second.each_ref().map(Trig::deriv),
    );
    let mut stack = Vec::new();
    let steps = 8;
    let at = |r: (f64, f64), k: i32| r.0 + (r.1 - r.0) * f64::from(k) / f64::from(steps);
    for i in 0..steps {
        for j in 0..steps {
            stack.push((
                (at(p.range, i), at(p.range, i + 1)),
                (at(q.range, j), at(q.range, j + 1)),
            ));
        }
    }
    let mut work = 0;
    while let Some((s, t)) = stack.pop() {
        work += 1;
        if work > CELLS {
            search.unresolved(bound, p.o);
            return;
        }
        search.blur(RESOLVED);
        let (hs, ht) = (0.5 * (s.1 - s.0), 0.5 * (t.1 - t.0));
        let (ms, mt) = (s.0 + hs, t.0 + ht);
        let (a, b) = (Angles::of(ispan(s.0, s.1)), Angles::of(ispan(t.0, t.1)));
        let mut d2 = kcore::interval::Interval::point(0.0);
        let mut ds = d2;
        let mut dt = d2;
        for k in 0..3 {
            let w = first[k].at(&a) - second[k].at(&b);
            d2 = d2 + w.square();
            ds = ds + w * first_d[k].at(&a);
            dt = dt - w * second_d[k].at(&b);
        }
        let floor = d2.lo().max(0.0).sqrt();
        if search.beyond(floor) {
            continue;
        }
        if !ds.contains_zero() || !dt.contains_zero() {
            continue;
        }
        let (x, y) = (p.at(ms), q.at(mt));
        let middle = (x - y).dot(x - y);
        let spread = |i: kcore::interval::Interval| i.lo().abs().max(i.hi().abs());
        // Mean value: d² changes by at most 2|∂|·h over the half-cell.
        let mean = middle - 2.0 * (spread(ds) * hs + spread(dt) * ht);
        if mean > 0.0 && search.beyond(mean.sqrt() * (1.0 - 1e-14) + RESOLVED) {
            continue;
        }
        let blur = hs * p.speed() + ht * q.speed();
        search.offer(
            sa,
            sb,
            Pair {
                a: x,
                b: y,
                slack: 0.0,
            },
        );
        if blur <= RESOLVED {
            continue;
        }
        if hs * p.speed() >= ht * q.speed() {
            stack.push(((s.0, ms), t));
            stack.push(((ms, s.1), t));
        } else {
            stack.push((s, (t.0, mt)));
            stack.push((s, (mt, t.1)));
        }
    }
}

/// The minimum distance between two solids with a pair of points that
/// attains it, zero with a contact pair when they touch, or the verdict
/// that their interiors overlap.
///
/// The witness points lie on the named entities; no pair of boundary
/// points is nearer by more than the returned tolerance. Gaps inside the
/// guard band between [`EPS_ON`] and [`EPS_OFF`] are refused. Overlap in
/// contact is decided by the general Boolean when no edge or vertex shows
/// it; use [`crate::boolean`] for the common volume.
pub fn distance(a: &Brep, b: &Brep) -> Result<Clearance, QueryError> {
    Inquiry::new(a)?.distance(&Inquiry::new(b)?)
}
