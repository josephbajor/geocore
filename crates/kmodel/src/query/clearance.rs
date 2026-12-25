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
//!    common point inside both faces turns up; so is a face on a spline
//!    against an analytic one. Two faces on splines that cross have
//!    distance zero, which step 3 finds.
//! 5. *Nesting.* Disjoint boundaries: one solid lies inside the other
//!    exactly when some shell of it does, decided by one point per shell.
//!
//! When the boundaries touch, whether the interiors overlap as well is
//! decided by an edge passing through a face into the material or a vertex
//! inside the other solid. When no edge comes near the other boundary, the
//! faces cross (step 4) or are tangent between the insides of two faces; then
//! nesting (step 5) decides. Contact along edges is left to the general
//! Boolean's intersection.

use super::arcs::{least, two_parameter};
use super::contact::{Kind, offset};
use super::critical::{Carrier, Pair};
use super::descent::{self, Target};
use super::index::{Inquiry, Item, Place, Sheet};
use super::nearest::{PointClass, Search, Side, box_distance, rounding};
use super::skin::{Fence, Skin};
use super::{Entity, QueryError};
use crate::boolean::{BoolOp, boolean};
use crate::brep::{Brep, BrepShell};
use crate::freeform::form::Form;
use crate::geom::{Surface, TAU, finite3, torus_eval};
use crate::numeric::{EPS_OFF, EPS_ON, IVec3, Mag, iabs, ipt, isincos, ispan, mag};
use crate::ssi::{Component, Domain, Singular, SsiError, components};
use kgeom::aabb::Aabb3;
use kgeom::vec::{Point3, Vec3};
use std::collections::VecDeque;

/// Work cap of the cover of a torus, in cells.
const CELLS: usize = 60_000;

/// Offset at which a common point of two carriers counts as found; far
/// below the coincidence threshold divided by the least crossing angle.
const CONVERGED: f64 = 1e-12;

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
        if let Some(at) = self.faces_cross(other, false)? {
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

    /// The carrier of an entity by its skeleton; `None` for a spline face.
    fn carrier(&self, item: Item) -> Option<Carrier> {
        match item {
            Item::Vertex(v) => Some(Carrier::point(self.vertices[v])),
            Item::Edge(e) => Some(Carrier::edge(&self.edges[e])),
            Item::Face(f) => Carrier::face(&self.faces[f]),
        }
    }

    /// The point of an entity's carrier nearest to `p`, a point on it to
    /// within the coincidence threshold.
    fn on_item(&self, item: Item, p: Vec3) -> Vec3 {
        match item {
            Item::Vertex(v) => self.vertices[v],
            Item::Edge(e) => self.edges[e].curve.project(p),
            Item::Face(f) => self.faces[f].surf.project(p),
        }
    }

    fn pair(&self, other: &Inquiry, a: Item, b: Item, bound: f64, search: &mut Search) {
        let (sa, sb) = (Side::On(self, a), Side::On(other, b));
        let (Some(ca), Some(cb)) = (self.carrier(a), other.carrier(b)) else {
            return self.spline_pair(other, a, b, search);
        };
        if two_parameter(&ca.skeleton, &cb.skeleton) {
            least((sa, &ca.skeleton), (sb, &cb.skeleton), bound, search);
            return;
        }
        search.carriers((sa, &ca), (sb, &cb), bound);
    }

    /// The nearest pair of two entities of which one at least is a face on
    /// a spline.
    fn spline_pair(&self, other: &Inquiry, a: Item, b: Item, search: &mut Search) {
        let sides = (Side::On(self, a), Side::On(other, b));
        let skin = |solid: &Inquiry, item: Item| match item {
            Item::Face(f) => match &solid.faces[f].surf {
                Sheet::Spline(skin) => Some(skin.clone()),
                Sheet::Plain(_) => None,
            },
            _ => None,
        };
        let (skin, partner, item, swapped) = match (skin(self, a), skin(other, b)) {
            (Some(skin), _) => (skin, other, b, false),
            (None, Some(skin)) => (skin, self, a, true),
            (None, None) => return,
        };
        let here = |p: Vec3| p;
        match item {
            Item::Vertex(v) => {
                let target = Target::Point(partner.vertices[v]);
                descent::nearest(&skin, &target, &here, sides, swapped, search);
            }
            Item::Edge(e) => {
                let edge = &partner.edges[e];
                let target = Target::Edge(&edge.curve, edge.range);
                descent::nearest(&skin, &target, &here, sides, swapped, search);
            }
            Item::Face(f) => {
                let face = &partner.faces[f];
                match &face.surf {
                    Sheet::Plain(surf) => {
                        let form = Form::of_class(surf, face.nappe);
                        let target = Target::Form(&form);
                        let foot = |p: Vec3| surf.project(p);
                        descent::nearest(&skin, &target, &foot, sides, swapped, search);
                    }
                    Sheet::Spline(other) => {
                        let target = Target::Skin(other);
                        descent::nearest(&skin, &target, &here, sides, swapped, search);
                    }
                }
            }
        }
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
            let foot = face.surf.project(p);
            let gap = match &face.surf {
                Sheet::Plain(surf) => iabs(offset(surf, face.nappe, IVec3::of(p))),
                // Another part of the surface may be as near: a point off
                // its foot counts as on the face only where it is found.
                Sheet::Spline(skin) => skin.gap(p),
            };
            match (mag(gap), other.place(f, foot)) {
                (Mag::Off, _) | (_, Place::Outside) => {}
                (Mag::Ambiguous, _) | (_, Place::Unsure) => {
                    return Err(undecided("vertex in the guard band of a face", p));
                }
                _ => touch = Touch::Point(p),
            }
        }
        for c in self.face_meets(face, e) {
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
    pub(super) fn edge_length(&self, e: usize, span: (f64, f64)) -> f64 {
        let speed = self.edges[e].curve.ideriv(ispan(span.0, span.1)).norm();
        speed.hi() * (span.1 - span.0)
    }

    /// Decide overlap for solids whose boundaries meet.
    fn overlap(&self, other: &Inquiry, witness: [Witness; 2]) -> Result<Clearance, QueryError> {
        // Two faces that meet at an angle inside both cross.
        if let [Entity::Face(f), Entity::Face(g)] = witness.map(|w| w.entity)
            && let (f, g) = (f.0, g.0)
            && let Some(at) =
                common_point(&self.faces[f].surf, &other.faces[g].surf, witness[0].point)
            && self.place(f, at) == Place::Interior
            && other.place(g, at) == Place::Interior
        {
            return Ok(Clearance::Interfering { at });
        }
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
        // A refusal here leaves the decision to the Boolean.
        if let Ok(found) = self.smooth_contact(other, witness) {
            return Ok(found);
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

    /// Decide overlap for boundaries that meet only between the insides of
    /// faces: with no edge near the other boundary they cross in whole
    /// closed curves or touch without crossing, and solids whose boundaries
    /// do not cross are nested or have no common interior point.
    fn smooth_contact(
        &self,
        other: &Inquiry,
        witness: [Witness; 2],
    ) -> Result<Clearance, QueryError> {
        for (a, b) in [(self, other), (other, self)] {
            for (e, edge) in a.edges.iter().enumerate() {
                let near = edge.bbox.inflated(EPS_OFF);
                for (f, face) in b.faces.iter().enumerate() {
                    if !near.intersects(face.bbox) {
                        continue;
                    }
                    let along = || {
                        let found = a.face_meets(face, e);
                        found.iter().any(|c| c.kind == Kind::Along)
                    };
                    if !matches!(a.edge_meets(e, b, f)?, Touch::None) || along() {
                        return Err(undecided("contact at an edge", witness[0].point));
                    }
                }
            }
        }
        if let Some(at) = self.faces_cross(other, true)? {
            return Ok(Clearance::Interfering { at });
        }
        for (solid, inner) in [(self, other), (other, self)] {
            for shell in inner.shells() {
                let mut points = inner.shell_points(shell)?.into_iter();
                let (at, class) = loop {
                    let Some(p) = points.next() else {
                        return Err(undecided("contact all over a shell", witness[0].point));
                    };
                    let class = solid.classify(p)?;
                    if !matches!(class, PointClass::OnBoundary(_)) {
                        break (p, class);
                    }
                };
                if class == PointClass::Inside {
                    return Ok(Clearance::Interfering { at });
                }
            }
        }
        Ok(Clearance::Touching { witness })
    }

    fn shells(&self) -> impl Iterator<Item = &BrepShell> {
        let solids = self.brep.solids.iter();
        solids.flat_map(|s| core::iter::once(&s.outer).chain(&s.cavities))
    }

    /// Points of a shell, more than one where it has no edges.
    fn shell_points(&self, shell: &BrepShell) -> Result<Vec<Vec3>, QueryError> {
        let Some(face) = shell.faces.first() else {
            return Err(QueryError::Empty);
        };
        let Some(f) = self.faces.get(face.0) else {
            return Err(QueryError::InvalidForm { face: face.0 });
        };
        let first = self.boundary_point(face.0);
        let mut out = vec![first];
        if f.edges.is_empty() {
            match &f.surf {
                Sheet::Plain(surf) => {
                    let fr = surf.frame();
                    let r = first.dist(fr.o);
                    // On a sphere and on a torus alike, about its axis.
                    out.extend([fr.x * -r, fr.y * r, fr.y * -r].map(|d| fr.o + d));
                }
                Sheet::Spline(skin) => {
                    let at = |s: f64, t: f64| {
                        let [u, v] = skin.surface().domain();
                        let uv = [u.0 + s * (u.1 - u.0), v.0 + t * (v.1 - v.0)];
                        skin.surface().eval(uv)
                    };
                    out.extend([at(0.1, 0.3), at(0.4, 0.8), at(0.8, 0.4)]);
                }
            }
        }
        Ok(out)
    }

    /// Some point of a face's boundary, or of the face when it has none.
    pub(super) fn boundary_point(&self, face: usize) -> Vec3 {
        let f = &self.faces[face];
        match f.edges.first() {
            Some(&e) => {
                let (t0, t1) = self.edges[e].range;
                self.edges[e].curve.eval(0.5 * (t0 + t1))
            }
            None => {
                let Sheet::Plain(surf) = &f.surf else {
                    return f.surf.anchor();
                };
                let fr = surf.frame();
                let out = match *surf {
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
    /// form (one is a torus or a spline), or `None` when they certainly miss each other.
    fn cover_crosses(
        &self,
        i: usize,
        other: &Inquiry,
        j: usize,
    ) -> Result<Option<Vec3>, QueryError> {
        let found = match (&self.faces[i].surf, &other.faces[j].surf) {
            (Sheet::Spline(skin), Sheet::Plain(surf)) => self.cover_skin(i, skin, other, j, surf),
            (Sheet::Plain(surf), Sheet::Spline(skin)) => other.cover_skin(j, skin, self, i, surf),
            // Decided with the distance of the two.
            (Sheet::Spline(_), Sheet::Spline(_)) => Some(None),
            (Sheet::Plain(Surface::Torus(..)), _) => self.cover_torus(i, other, j),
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
        let Some(&Surface::Torus(fr, big, small)) = f.surf.plain() else {
            return None;
        };
        let surf = g.surf.plain()?;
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
            if misses(&p, &fb) || misses(&p, &gb) || !offset(surf, g.nappe, p).contains_zero() {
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

    /// The same for the face `k` on a spline and the analytic face `l`,
    /// over the cells of the spline.
    fn cover_skin(
        &self,
        k: usize,
        skin: &Skin,
        other: &Inquiry,
        l: usize,
        surf: &Surface,
    ) -> Option<Option<Vec3>> {
        let g = &other.faces[l];
        let (lo, hi) = (g.bbox.min.to_array(), g.bbox.max.to_array());
        let form = Form::of_class(surf, g.nappe);
        let mut queue = VecDeque::from([skin.root()]);
        let mut work = 0;
        while let Some(cell) = queue.pop_front() {
            work += 1;
            if work > CELLS {
                return None;
            }
            let p = cell.place;
            let misses = (0..3).any(|i| p[i].hi() < lo[i] - EPS_OFF || p[i].lo() > hi[i] + EPS_OFF);
            if misses || matches!(cell.fence, Fence::Out) || !form.distance(p).has_zero() {
                continue;
            }
            if skin.is_fine(&cell) {
                let middle = skin.surface().eval(cell.middle());
                if let Some(q) = common_point(&self.faces[k].surf, &g.surf, middle)
                    && self.place(k, q) == Place::Interior
                    && other.place(l, q) == Place::Interior
                {
                    return Some(Some(q));
                }
                // Every point of the cell is this near its middle.
                let reach = cell.size() + EPS_OFF;
                let foot = surf.project(middle);
                let apart = middle.dist(foot);
                if apart > reach
                    || (reach + apart < 0.5 * bend(&g.surf, foot)
                        && other.outside_by(l, foot, reach + apart))
                {
                    continue;
                }
            }
            queue.extend(skin.split(&cell)?);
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
    /// near the other's boundary. With `touching`, tangency is no crossing,
    /// and pairs that need more than their section are refused.
    fn faces_cross(&self, other: &Inquiry, touching: bool) -> Result<Option<Vec3>, QueryError> {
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
                let splines = [&f.surf, &g.surf].map(|s| s.plain().is_none());
                if splines == [true; 2] && touching {
                    // Two faces may cross and touch; the pair found tells
                    // of one place only.
                    return Err(undecided("whether two faces cross", self.boundary_point(i)));
                }
                if splines.contains(&true) {
                    if let Some(at) = self.cover_crosses(i, other, j)? {
                        return Ok(Some(at));
                    }
                    continue;
                }
                let section = match components(sa, sb) {
                    Ok(section) => section,
                    // One carrier: the faces are apart or share an edge
                    // point, and no edge comes near.
                    Err(SsiError::Coincident) => {
                        for (s, k, t, l) in [(self, i, other, j), (other, j, self, i)] {
                            let p = s.boundary_point(k);
                            if t.place(l, p) != Place::Outside {
                                if touching {
                                    return Err(undecided("faces on one carrier", p));
                                }
                                return Ok(Some(p));
                            }
                        }
                        continue;
                    }
                    Err(_) if touching => {
                        return Err(undecided("whether two faces cross", self.boundary_point(i)));
                    }
                    Err(_) => {
                        if let Some(at) = self.cover_crosses(i, other, j)? {
                            return Ok(Some(at));
                        }
                        continue;
                    }
                };
                let mut samples: Vec<Vec3> = Vec::new();
                let tangent = |k: usize| {
                    let same = |s: &Singular| matches!(s, Singular::Touch { component } if *component == k);
                    touching && section.singular.iter().any(same)
                };
                for (k, c) in section.components.iter().enumerate() {
                    match c {
                        _ if tangent(k) => {}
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
                    match s {
                        Singular::Isolated { .. } if touching => {}
                        Singular::Node { point, .. } | Singular::Isolated { point } => {
                            samples.push(*point);
                        }
                        Singular::Touch { .. } => {}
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
    let side = |x: &Inquiry, i: usize, y: &Inquiry, j: usize| {
        let Some(Surface::Plane(fr)) = x.faces[i].surf.plain() else {
            return false;
        };
        let (low, high) = y.span_along(j, fr.z);
        let level = fr.z.dot(fr.o);
        low > level + EPS_OFF || high < level - EPS_OFF
    };
    side(a, i, b, j) || side(b, j, a, i)
}

/// A point on both carriers, to rounding, where they meet at a clear angle:
/// Newton steps on the two distances from `p`.
fn common_point(a: &Sheet, b: &Sheet, mut p: Vec3) -> Option<Vec3> {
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
            // Beyond the border of a spline the foot is off to the side,
            // and the normals tell nothing of the distance.
            let on = p.dist(x).max(p.dist(y)) <= EPS_ON;
            return on.then_some(p);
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
fn bend(surf: &Sheet, p: Vec3) -> f64 {
    let Sheet::Plain(surf) = surf else {
        // Not known for a spline.
        return 0.0;
    };
    match surf {
        Surface::Plane(_) => f64::INFINITY,
        Surface::Cyl(_, r) | Surface::Sphere(_, r) => *r,
        // The hole of a ring can be narrower than its tube.
        Surface::Torus(_, big, small) => small.min(big - small),
        Surface::Cone(k) => p.dist(k.apex()) * k.sa.min(k.ca),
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
