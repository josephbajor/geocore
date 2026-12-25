//! Ray casting against the boundary of a solid.
//!
//! The ray is a line restricted to parameters from its origin on. Its
//! contacts with every face's carrier come from [`super::contact`]; each is
//! located on the face, and one on a vertex or edge is reported once under
//! that entity. A stretch of the ray lying in a face is cut where it meets
//! the face's edges, so contact along a face, and along an edge, is reported
//! with its extent. Whether the ray enters or leaves the material at a
//! contact follows from what lies just before and just after it: certified
//! crossings of face interiors tell directly, elsewhere the middle of the
//! gap between two contacts is classified.

use super::contact::{Contact, Kind, contacts};
use super::index::{Inquiry, Item, Place, Sheet};
use super::nearest::admit;
use super::pierce;
use super::track::Track;
use super::tree::margin;
use super::{Entity, QueryError};
use crate::brep::Brep;
use crate::geom::{Curve, Fr, Surface, finite3};
use crate::numeric::{EPS_OFF, EPS_ON, Mag, mag};
use kgeom::vec::{Point3, Vec3};

/// Contacts of one entity closer along the ray than this are one hit.
const SAME: f64 = 1e-6;

/// Fixed directions of the membership rays.
const DIRECTIONS: [[f64; 3]; 12] = [
    [0.267_261_241_9, 0.534_522_483_8, 0.801_783_725_7],
    [-0.618_033_988_7, 0.271_828_182_8, 0.737_208_6],
    [0.7, -0.316_227_766, 0.632_455_532],
    [-0.412_310_562_6, -0.577_350_269_2, 0.704_591_8],
    [0.141_421_356_2, 0.948_683_298, -0.282_842_712_5],
    [0.912_870_929_2, 0.182_574_185_8, -0.365_148_371_7],
    [-0.235_702_260_4, 0.471_404_520_8, -0.849_836_585_6],
    [0.534_522_483_8, -0.801_783_725_7, -0.267_261_241_9],
    [-0.866_025_403_8, -0.353_553_390_6, 0.353_553_390_6],
    [0.3, 0.4, -0.866_025_403_8],
    [-0.123_456_789, -0.987_654_321, 0.055_555_1],
    [0.977_111_3, 0.044_332_2, 0.208_134_5],
];

/// What the ray does at a hit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Crossing {
    /// Passes from outside, or from along the boundary, into the material.
    Enter,
    /// Passes out of the material, or from it to along the boundary.
    Leave,
    /// Touches the boundary without entering or leaving: tangent to a face,
    /// past an edge or vertex, or running along a face or edge.
    Graze,
}

/// One contact of a ray with the boundary.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Hit {
    /// Distance from the ray's origin.
    pub parameter: f64,
    /// Distance at which the contact ends: equal to `parameter` except
    /// where the ray runs along a face or an edge.
    pub end: f64,
    /// The point at `parameter`.
    pub point: Point3,
    /// The face hit in its interior, or the edge or vertex.
    pub entity: Entity,
    /// Outward unit normal at `point`; absent on edges and vertices.
    pub normal: Option<Vec3>,
    /// Entering, leaving or grazing.
    pub crossing: Crossing,
}

/// A located contact.
#[derive(Debug, Clone, Copy)]
struct Event {
    t: f64,
    end: f64,
    item: Item,
    /// Material after the contact, when a clean crossing tells.
    enters: Option<bool>,
}

/// State of the ray between contacts.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum State {
    Out,
    In,
    Along,
}

fn grazing(at: Vec3) -> QueryError {
    QueryError::Ambiguous {
        what: "ray in the guard band of a grazing contact",
        at: at.to_array(),
    }
}

/// A finite origin and the unit direction.
pub(super) fn ray_of(origin: Vec3, direction: Vec3) -> Result<(Vec3, Vec3), QueryError> {
    admit(origin)?;
    let d = finite3(direction)
        .then(|| direction.normalized())
        .flatten()
        .ok_or(QueryError::InvalidInput {
            what: "ray direction is zero or not finite",
        })?;
    Ok((origin, d))
}

impl Inquiry {
    /// Parameters over which the line `o + t·d`, `t ≥ from`, passes the box
    /// of a face, with a margin that carries it clear of a face it crosses
    /// at the rim of the box.
    pub(super) fn pass(&self, face: usize, o: Vec3, d: Vec3, from: f64) -> Option<(f64, f64)> {
        let b = self.faces[face].bbox.inflated(EPS_OFF);
        let (lo, hi) = (b.min.to_array(), b.max.to_array());
        let (o, d) = (o.to_array(), d.to_array());
        let (mut t0, mut t1) = (f64::NEG_INFINITY, f64::INFINITY);
        for k in 0..3 {
            if d[k].abs() < 1e-300 {
                if o[k] < lo[k] || o[k] > hi[k] {
                    return None;
                }
            } else {
                let (a, b) = ((lo[k] - o[k]) / d[k], (hi[k] - o[k]) / d[k]);
                t0 = t0.max(a.min(b));
                t1 = t1.min(a.max(b));
            }
        }
        let slip = 1e-12 * (1.0 + t0.abs().max(t1.abs()));
        let margin = margin(&b);
        let (t0, t1) = ((t0 - slip - margin).max(from - margin), t1 + slip + margin);
        (t0 <= t1 && t1 - slip - margin >= from - EPS_OFF).then_some((t0, t1))
    }

    fn face_contacts(&self, face: usize, o: Vec3, d: Vec3, range: (f64, f64)) -> Vec<Contact> {
        let f = &self.faces[face];
        let ray = Track::Plain(Curve::Line { o, d });
        match &f.surf {
            Sheet::Plain(surf) => contacts(surf, f.nappe, &ray, range),
            Sheet::Spline(skin) => pierce::contacts(skin, &ray, range),
        }
    }

    /// Whether the stretch `span` of the line stays off the edges of a
    /// face, so that it lies outside the face when one point of it does.
    fn off_edges(&self, face: usize, o: Vec3, d: Vec3, span: (f64, f64)) -> bool {
        self.faces[face].edges.iter().all(|&e| {
            self.approach((o, d), span, e)
                .is_some_and(|(gap, ..)| gap > EPS_OFF)
        })
    }

    /// Whether a point off the boundary lies in the material: the first
    /// boundary crossing along a generic ray tells the side.
    pub(super) fn inside(&self, p: Vec3) -> Result<bool, QueryError> {
        if !self.bbox.inflated(EPS_OFF).contains(p) {
            return Ok(false);
        }
        'rays: for raw in DIRECTIONS {
            let Some(d) = Vec3::from_array(raw).normalized() else {
                continue;
            };
            let mut found: Vec<(Contact, usize)> = Vec::new();
            for face in self.tree.along(p, d, 0.0) {
                if let Some(range) = self.pass(face, p, d, 0.0) {
                    let range = (range.0.max(0.0), range.1);
                    found.extend(
                        self.face_contacts(face, p, d, range)
                            .into_iter()
                            .map(|c| (c, face)),
                    );
                }
            }
            found.sort_by(|a, b| a.0.span.0.total_cmp(&b.0.span.0).then(a.1.cmp(&b.1)));
            for (c, face) in found {
                let f = &self.faces[face];
                let place = self.place(face, f.surf.project(p + d * c.t));
                match (c.kind, place) {
                    (Kind::Cross { flat: false }, Place::Outside) => {}
                    (Kind::Cross { flat: false }, Place::Interior) => {
                        // Rising along the outward normal: leaving.
                        return Ok(c.rising == (f.sign > 0.0));
                    }
                    (Kind::Along, _) => continue 'rays,
                    (_, Place::Outside) if self.off_edges(face, p, d, c.span) => {}
                    _ => continue 'rays,
                }
            }
            return Ok(false);
        }
        Err(QueryError::Ambiguous {
            what: "every membership ray grazes the boundary",
            at: p.to_array(),
        })
    }

    /// Every contact of the ray with the boundary (see [`ray_cast`]).
    pub fn ray_cast(&self, origin: Point3, direction: Vec3) -> Result<Vec<Hit>, QueryError> {
        let (o, d) = ray_of(origin, direction)?;
        let events = self.events(o, d)?;
        let states = self.states(o, d, &events)?;
        Ok(events
            .iter()
            .zip(states)
            .map(|(e, (before, after))| {
                let point = o + d * e.t;
                Hit {
                    parameter: e.t,
                    end: e.end,
                    point,
                    entity: e.item.entity(),
                    normal: match e.item {
                        Item::Face(f) => Some(self.normal(f, point)),
                        _ => None,
                    },
                    crossing: match (before, after) {
                        // A stretch ends at an edge or vertex with a hit of
                        // its own, which carries the entry or exit.
                        _ if e.end > e.t => Crossing::Graze,
                        (State::In, State::In) => Crossing::Graze,
                        (_, State::In) => Crossing::Enter,
                        (State::In, _) => Crossing::Leave,
                        _ => Crossing::Graze,
                    },
                }
            })
            .collect())
    }

    /// Located contacts in order along the ray, one per entity and place.
    fn events(&self, o: Vec3, d: Vec3) -> Result<Vec<Event>, QueryError> {
        let mut out: Vec<Event> = Vec::new();
        for face in self.tree.along(o, d, 0.0) {
            let Some(range) = self.pass(face, o, d, 0.0) else {
                continue;
            };
            for c in self.face_contacts(face, o, d, range) {
                self.locate_contact(face, o, d, &c, &mut out)?;
            }
        }
        let mut kept: Vec<Event> = Vec::with_capacity(out.len());
        for mut e in out {
            if e.end < -EPS_OFF {
                continue;
            }
            if e.end < -EPS_ON {
                return Err(QueryError::Ambiguous {
                    what: "ray origin in the guard band of the boundary",
                    at: o.to_array(),
                });
            }
            e.t = e.t.max(0.0);
            e.end = e.end.max(e.t);
            let twin = kept
                .iter_mut()
                .find(|k| k.item == e.item && e.t <= k.end + SAME && k.t <= e.end + SAME);
            match twin {
                Some(k) if !matches!(e.item, Item::Face(_)) => {
                    k.t = k.t.min(e.t);
                    k.end = if k.end - k.t > SAME || e.end - e.t > SAME {
                        k.end.max(e.end)
                    } else {
                        k.t
                    };
                }
                _ => kept.push(e),
            }
        }
        kept.sort_by(|a, b| {
            a.t.total_cmp(&b.t)
                .then(a.end.total_cmp(&b.end))
                .then(a.item.cmp(&b.item))
        });
        Ok(kept)
    }

    fn locate_contact(
        &self,
        face: usize,
        o: Vec3,
        d: Vec3,
        c: &Contact,
        out: &mut Vec<Event>,
    ) -> Result<(), QueryError> {
        if c.kind == Kind::Along {
            return self.along(face, o, d, c.span, out);
        }
        let f = &self.faces[face];
        let p = o + d * c.t;
        let place = self.place(face, f.surf.project(p));
        let clean = c.kind == (Kind::Cross { flat: false });
        let item = match place {
            Place::Outside if clean || self.off_edges(face, o, d, c.span) => return Ok(()),
            Place::Interior if c.kind != Kind::Unsure => Item::Face(face),
            Place::Edge(e) if c.kind != Kind::Unsure => Item::Edge(e),
            Place::Vertex(v) if c.kind != Kind::Unsure => Item::Vertex(v),
            _ if c.t < -SAME && c.span.1 < -SAME => return Ok(()),
            _ => return Err(grazing(p)),
        };
        let enters = match (item, c.kind) {
            (Item::Face(_), Kind::Cross { .. }) => Some(c.rising != (f.sign > 0.0)),
            _ => None,
        };
        out.push(Event {
            t: c.t,
            end: c.t,
            item,
            enters,
        });
        Ok(())
    }

    /// Contacts of a stretch of the ray that lies on the carrier of `face`:
    /// where it meets the face's edges and vertices, and the pieces between
    /// them inside the face.
    fn along(
        &self,
        face: usize,
        o: Vec3,
        d: Vec3,
        span: (f64, f64),
        out: &mut Vec<Event>,
    ) -> Result<(), QueryError> {
        let f = &self.faces[face];
        let ray = Curve::Line { o, d };
        let foot = |q: Vec3| (q - o).dot(d);
        let mut cuts = vec![span.0, span.1];
        let mut push = |t: f64, end: f64, item: Item| {
            cuts.extend([t, end]);
            out.push(Event {
                t,
                end,
                item,
                enters: None,
            });
        };
        let mut on = std::collections::BTreeMap::new();
        for v in f.edges.iter().flat_map(|&e| self.edges[e].ends).flatten() {
            if on.contains_key(&v) {
                continue;
            }
            let q = self.vertices[v];
            let hit = match mag(ray.dist_full(q)) {
                Mag::On => true,
                Mag::Off => false,
                Mag::Ambiguous => return Err(grazing(q)),
            };
            if hit {
                push(foot(q), foot(q), Item::Vertex(v));
            }
            on.insert(v, hit);
        }
        // The section of the carrier by the plane through the ray and the
        // face's normal is the ray itself (and, on a cylinder or cone, the
        // opposite ruling).
        let n = f.surf.normal_at(o + d * (0.5 * (span.0 + span.1)));
        let Some(across) = d.cross(n).normalized() else {
            return Err(grazing(o));
        };
        let wall = Surface::Plane(Fr {
            o,
            x: d,
            y: across.cross(d),
            z: across,
        });
        for &e in &f.edges {
            let edge = &self.edges[e];
            if let (Track::Plain(Curve::Line { .. }), Some([a, b])) = (&edge.curve, edge.ends)
                && on.get(&a) == Some(&true)
                && on.get(&b) == Some(&true)
            {
                let (ta, tb) = (foot(self.vertices[a]), foot(self.vertices[b]));
                push(ta.min(tb), ta.max(tb), Item::Edge(e));
                continue;
            }
            for c in self.edge_contacts(&wall, 1.0, e) {
                let q = edge.curve.eval(c.t);
                let near = [c.span.0, c.t, c.span.1]
                    .iter()
                    .map(|&t| ray.dist_full(edge.curve.eval(t)).lo())
                    .fold(f64::INFINITY, f64::min);
                if near > SAME {
                    continue;
                }
                // Contacts at an end belong to the vertex found above.
                let at_end = edge
                    .ends
                    .into_iter()
                    .flatten()
                    .any(|v| on.get(&v) == Some(&true) && self.vertices[v].dist(q) <= SAME);
                if at_end {
                    continue;
                }
                match (c.kind, mag(ray.dist_full(q))) {
                    (Kind::Cross { .. } | Kind::Touch, Mag::On) => {
                        push(foot(q), foot(q), Item::Edge(e));
                    }
                    (Kind::Cross { .. } | Kind::Touch, Mag::Off) => {}
                    _ => return Err(grazing(q)),
                }
            }
        }
        cuts.sort_by(f64::total_cmp);
        for w in cuts.windows(2) {
            if w[1] - w[0] <= EPS_OFF {
                continue;
            }
            let m = o + d * (0.5 * (w[0] + w[1]));
            match self.place(face, f.surf.project(m)) {
                Place::Interior => out.push(Event {
                    t: w[0],
                    end: w[1],
                    item: Item::Face(face),
                    enters: None,
                }),
                Place::Edge(_) | Place::Outside => {}
                Place::Vertex(_) | Place::Unsure => return Err(grazing(m)),
            }
        }
        Ok(())
    }

    /// The state before and after every event.
    fn states(
        &self,
        o: Vec3,
        d: Vec3,
        events: &[Event],
    ) -> Result<Vec<(State, State)>, QueryError> {
        // Distinct positions along the ray.
        let mut stops: Vec<f64> = events.iter().flat_map(|e| [e.t, e.end]).collect();
        stops.sort_by(f64::total_cmp);
        stops.dedup_by(|b, a| *b - *a <= EPS_OFF);
        let place = |t: f64| {
            stops
                .iter()
                .position(|s| (t - s).abs() <= 2.0 * EPS_OFF)
                .unwrap_or(0)
        };
        // `gaps[k]` lies before stop `k`; the last one after every stop.
        let mut gaps: Vec<Option<State>> = vec![None; stops.len() + 1];
        gaps[stops.len()] = Some(State::Out);
        for e in events {
            let (i, j) = (place(e.t), place(e.end));
            for gap in &mut gaps[i + 1..=j] {
                *gap = Some(State::Along);
            }
        }
        for e in events {
            let Some(enters) = e.enters else { continue };
            let i = place(e.t);
            for (k, inside) in [(i, !enters), (i + 1, enters)] {
                let state = if inside { State::In } else { State::Out };
                match gaps[k] {
                    None => gaps[k] = Some(state),
                    Some(known) if known == state || known == State::Along => {}
                    Some(_) => return Err(grazing(o + d * e.t)),
                }
            }
        }
        for k in 0..stops.len() {
            if gaps[k].is_some() {
                continue;
            }
            let t = if k > 0 {
                0.5 * (stops[k - 1] + stops[k])
            } else if stops[0] > 1e-5 {
                0.5 * stops[0]
            } else {
                gaps[0] = Some(self.behind(o + d * stops[0], d)?);
                continue;
            };
            let p = o + d * t;
            let near = self.nearest_within(p, 2.0 * EPS_OFF)?;
            if near.is_some() {
                return Err(grazing(p));
            }
            gaps[k] = Some(if self.inside(p)? {
                State::In
            } else {
                State::Out
            });
        }
        let state = |k: usize| gaps[k].unwrap_or(State::Out);
        Ok(events
            .iter()
            .map(|e| {
                let (i, j) = (place(e.t), place(e.end));
                (state(i), state(j + 1))
            })
            .collect())
    }

    /// The state just behind a point of the boundary: that of a point back
    /// along the ray, far enough to be clear of the boundary, with nothing
    /// in between.
    fn behind(&self, q: Vec3, d: Vec3) -> Result<State, QueryError> {
        for step in [1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0] {
            let p = q - d * step;
            if !matches!(self.nearest_within(p, 2.0 * EPS_OFF), Ok(None)) {
                continue;
            }
            let clear = self
                .first_contact(p, d)?
                .is_none_or(|t| t >= step - 2.0 * SAME);
            if !clear {
                break;
            }
            return Ok(if self.inside(p)? {
                State::In
            } else {
                State::Out
            });
        }
        Err(grazing(q))
    }

    /// Distance to the first contact along the ray, whatever it is.
    pub(super) fn first_contact(&self, o: Vec3, d: Vec3) -> Result<Option<f64>, QueryError> {
        Ok(self.events(o, d)?.first().map(|e| e.t))
    }
}

/// Every contact of the ray from `origin` along `direction` with the
/// boundary of `b`, in order; parameters are distances from the origin
/// (`direction` need not be a unit vector).
///
/// A contact within the coincidence threshold of an edge or vertex is
/// reported once, with that entity. Crossings of face interiors are
/// certified roots; tangential contact, and running along a face or an
/// edge, is reported as [`Crossing::Graze`] with its extent. Entries and
/// exits balance: from outside they alternate. A contact at the origin
/// itself is included. A ray that passes the boundary inside the guard band
/// between touching and missing is refused with [`QueryError::Ambiguous`].
pub fn ray_cast(b: &Brep, origin: Point3, direction: Vec3) -> Result<Vec<Hit>, QueryError> {
    Inquiry::new(b)?.ray_cast(origin, direction)
}
