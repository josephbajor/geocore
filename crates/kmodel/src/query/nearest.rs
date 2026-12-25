//! The boundary point nearest to a point, signed distance, and three-way
//! classification.
//!
//! The nearest boundary point is a vertex, a critical point of an edge
//! inside its range, or a critical point of a face's carrier inside the
//! face. Every candidate of [`super::critical`], or on a spline face of
//! [`super::descent`], whose distance could beat
//! the best one so far is located on its entity; the answer is refused when
//! a nearer candidate cannot be located outside the guard band of a
//! boundary that does not already come within the tolerance of it.

use super::critical::{Carrier, Pair, critical_pairs};
use super::descent::{self, Target};
use super::index::{Inquiry, Item, Place, REACH, Sheet};
use super::{Entity, QueryError};
use crate::brep::Brep;
use crate::geom::finite3;
use crate::numeric::{EPS_OFF, EPS_ON};
use kgeom::vec::{Point3, Vec3};

/// The nearest boundary point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Nearest {
    /// The point on the boundary. When several are equally near, one of
    /// them.
    pub point: Point3,
    /// The entity it lies on: the vertex or edge when it is within the
    /// coincidence threshold of one.
    pub entity: Entity,
    /// Its distance.
    pub distance: f64,
    /// No boundary point is nearer than `distance - tolerance`; at most
    /// `2e-8`, and at rounding level unless a candidate was undecided.
    pub tolerance: f64,
}

/// A distance with the side of the boundary.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SignedDistance {
    /// The nearest boundary point.
    pub nearest: Nearest,
    /// Where the point lies.
    pub class: PointClass,
}

impl SignedDistance {
    /// The distance, negative inside the solid and zero on its boundary.
    pub fn value(&self) -> f64 {
        match self.class {
            PointClass::Inside => -self.nearest.distance,
            PointClass::Outside => self.nearest.distance,
            PointClass::OnBoundary(_) => 0.0,
        }
    }
}

/// Where a point lies relative to a solid, at the tolerance of
/// [`crate::numeric`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PointClass {
    /// In the material, farther than [`EPS_OFF`] from the boundary.
    Inside,
    /// Off the material, farther than [`EPS_OFF`] from the boundary.
    Outside,
    /// Within [`EPS_ON`] of the boundary, on this entity.
    OnBoundary(Entity),
}

/// One side of a pair search.
#[derive(Clone, Copy)]
pub(super) enum Side<'a> {
    /// A free point.
    Point,
    /// An entity of a solid.
    On(&'a Inquiry, Item),
}

impl Side<'_> {
    /// The entity of lowest dimension `p` lies on: `Ok(None)` when it is
    /// off, `Err` when that is undecided.
    fn locate(&self, p: Vec3) -> Result<Option<Item>, ()> {
        let Side::On(solid, item) = *self else {
            return Ok(Some(Item::Vertex(0)));
        };
        let place = match item {
            Item::Vertex(_) => return Ok(Some(item)),
            Item::Edge(e) => solid.place_on_edge(e, p),
            Item::Face(f) => solid.place(f, p),
        };
        match place {
            Place::Interior => Ok(Some(item)),
            Place::Edge(e) => Ok(Some(Item::Edge(e))),
            Place::Vertex(v) => Ok(Some(Item::Vertex(v))),
            Place::Outside => Ok(None),
            Place::Unsure => Err(()),
        }
    }
}

/// The closest pair found so far and what is known about the rest.
pub(super) struct Search {
    /// Smallest distance found.
    pub value: f64,
    /// Its points and entities.
    pub best: Option<(Vec3, Item, Vec3, Item)>,
    /// Lower bound of every located pair.
    lower: f64,
    /// Lower bounds of candidates that could not be located.
    unsure: Vec<(f64, Vec3)>,
    /// Resolution of searches that drop pairs barely better than the best.
    blur: f64,
    scratch: Vec<Pair>,
}

impl Search {
    pub(super) fn new(cutoff: f64) -> Search {
        Search {
            value: cutoff,
            best: None,
            lower: cutoff,
            unsure: Vec::new(),
            blur: 0.0,
            scratch: Vec::new(),
        }
    }

    /// Whether a pair at least `bound` apart can be ignored.
    pub(super) fn beyond(&self, bound: f64) -> bool {
        bound >= self.value
    }

    /// Consider one candidate pair.
    pub(super) fn offer(&mut self, a: Side<'_>, b: Side<'_>, pair: Pair) {
        let v = (pair.a - pair.b).norm();
        let low = v - pair.slack;
        if !v.is_finite() || self.beyond(low) {
            return;
        }
        let (Ok(la), Ok(lb)) = (a.locate(pair.a), b.locate(pair.b)) else {
            self.unsure.push((low, pair.a));
            return;
        };
        let (Some(la), Some(lb)) = (la, lb) else {
            return;
        };
        self.lower = self.lower.min(low);
        if v < self.value {
            self.value = v;
            self.best = Some((pair.a, la, pair.b, lb));
        }
    }

    /// Consider every critical pair of two carriers whose boxes are at
    /// least `bound` apart.
    pub(super) fn carriers(
        &mut self,
        (a, ca): (Side<'_>, &Carrier),
        (b, cb): (Side<'_>, &Carrier),
        bound: f64,
    ) {
        let mut pairs = core::mem::take(&mut self.scratch);
        pairs.clear();
        let resolved = critical_pairs(ca, cb, self.value, &mut pairs);
        for pair in &pairs {
            self.offer(a, b, *pair);
        }
        if !resolved {
            let at = pairs.first().map_or(Vec3::new(0.0, 0.0, 0.0), |p| p.a);
            self.unresolved(bound, at);
        }
        self.scratch = pairs;
    }

    /// Whether certainly no pair is nearer than the cutoff.
    pub(super) fn found_nothing(&self) -> bool {
        self.best.is_none() && self.unsure.is_empty()
    }

    /// Record that pairs down to the distance `low` could not be decided.
    pub(super) fn unresolved(&mut self, low: f64, at: Vec3) {
        self.unsure.push((low, at));
    }

    /// Record that pairs up to `blur` nearer than the best were dropped.
    pub(super) fn blur(&mut self, blur: f64) {
        self.blur = self.blur.max(blur);
    }

    /// The certified shortfall of the best value, with `rounding` added.
    pub(super) fn tolerance(&self, rounding: f64) -> Result<f64, QueryError> {
        let mut lower = self.lower.min(self.value);
        for &(low, at) in &self.unsure {
            if low < self.value - EPS_ON {
                return Err(QueryError::Ambiguous {
                    what: "nearest point near a face or edge boundary",
                    at: at.to_array(),
                });
            }
            lower = lower.min(low);
        }
        let tolerance = self.value - lower + self.blur + rounding;
        if tolerance > 2.0 * EPS_ON {
            return Err(QueryError::Ambiguous {
                what: "nearest distance not resolved to the tolerance",
                at: self.best.map_or([0.0; 3], |b| b.0.to_array()),
            });
        }
        Ok(tolerance)
    }
}

/// Bound of the floating-point error of a distance between points of
/// magnitude `scale`.
pub(super) fn rounding(scale: f64) -> f64 {
    256.0 * f64::EPSILON * scale
}

/// Refuse a point no certified arithmetic is possible at.
pub(super) fn admit(p: Vec3) -> Result<(), QueryError> {
    if finite3(p) && p.to_array().iter().all(|c| c.abs() <= REACH) {
        Ok(())
    } else {
        Err(QueryError::InvalidInput {
            what: "point is not finite or beyond the modeling range",
        })
    }
}

/// Distance from `p` to a box.
pub(super) fn box_distance(b: &kgeom::aabb::Aabb3, p: Vec3) -> f64 {
    let gap = (b.min - p).max(p - b.max).max(Vec3::new(0.0, 0.0, 0.0));
    gap.norm()
}

impl Inquiry {
    /// The nearest boundary point closer than `cutoff`, or `None` when
    /// there is none.
    pub(super) fn nearest_within(
        &self,
        p: Vec3,
        cutoff: f64,
    ) -> Result<Option<Nearest>, QueryError> {
        admit(p)?;
        let mut search = Search::new(cutoff);
        let round = rounding(self.scale().max(p.norm()));
        let source = Carrier::point(p);
        for (v, q) in self.vertices.iter().enumerate() {
            if self.used[v] {
                let pair = Pair {
                    a: p,
                    b: *q,
                    slack: 0.0,
                };
                search.offer(Side::Point, Side::On(self, Item::Vertex(v)), pair);
            }
        }
        // Nearest boxes first; edges before faces at equal distance.
        let mut queue: Vec<(f64, Item)> = Vec::new();
        for (e, d) in self.edges.iter().enumerate() {
            queue.push((box_distance(&d.bbox, p), Item::Edge(e)));
        }
        for (f, d) in self.faces.iter().enumerate() {
            queue.push((box_distance(&d.bbox, p), Item::Face(f)));
        }
        queue.retain(|q| !search.beyond(q.0 - round));
        queue.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        for (gap, item) in queue {
            let bound = (gap - round).max(0.0);
            if search.beyond(bound) {
                break;
            }
            let on = Side::On(self, item);
            let target = match item {
                Item::Edge(e) => Carrier::edge(&self.edges[e]),
                Item::Face(f) => match (&self.faces[f].surf, Carrier::face(&self.faces[f])) {
                    (_, Some(carrier)) => carrier,
                    (Sheet::Spline(skin), None) => {
                        let sides = (Side::Point, on);
                        let target = Target::Point(p);
                        descent::nearest(skin, &target, &|_| p, sides, true, &mut search);
                        continue;
                    }
                    (Sheet::Plain(_), None) => continue,
                },
                Item::Vertex(_) => continue,
            };
            search.carriers((Side::Point, &source), (on, &target), bound);
        }
        let tolerance = search.tolerance(round)?;
        Ok(search.best.map(|(_, _, point, item)| Nearest {
            point,
            entity: item.entity(),
            distance: search.value,
            tolerance,
        }))
    }

    /// The boundary point nearest to `p` (see [`closest_point`]).
    pub fn closest_point(&self, p: Point3) -> Result<Nearest, QueryError> {
        self.nearest_within(p, f64::INFINITY)?
            .ok_or(QueryError::Empty)
    }

    /// Where `p` lies (see [`classify`]).
    pub fn classify(&self, p: Point3) -> Result<PointClass, QueryError> {
        let near = self.nearest_within(p, 2.0 * EPS_OFF)?;
        if let Some(class) = near.as_ref().and_then(on_boundary) {
            return Ok(class);
        }
        self.off_boundary(p, near.as_ref())
    }

    /// The signed distance of `p` (see [`signed_distance`]).
    pub fn signed_distance(&self, p: Point3) -> Result<SignedDistance, QueryError> {
        let nearest = self.closest_point(p)?;
        let class = match on_boundary(&nearest) {
            Some(class) => class,
            None => self.off_boundary(p, Some(&nearest))?,
        };
        Ok(SignedDistance { nearest, class })
    }

    /// Classify a point whose nearest boundary point, when known, is not
    /// within the coincidence threshold.
    fn off_boundary(&self, p: Vec3, near: Option<&Nearest>) -> Result<PointClass, QueryError> {
        if let Some(n) = near {
            if n.distance - n.tolerance <= EPS_OFF {
                return Err(QueryError::Ambiguous {
                    what: "point in the guard band of the boundary",
                    at: p.to_array(),
                });
            }
            // The segment to the nearest point crosses no boundary and
            // meets the face along its normal: the normal tells the side.
            if let Entity::Face(f) = n.entity {
                let side = (p - n.point).dot(self.normal(f.0, n.point));
                if side.abs() > 0.5 * n.distance {
                    return Ok(if side > 0.0 {
                        PointClass::Outside
                    } else {
                        PointClass::Inside
                    });
                }
            }
        }
        Ok(if self.inside(p)? {
            PointClass::Inside
        } else {
            PointClass::Outside
        })
    }

    /// The nearest points of a line segment and an edge: distance, segment
    /// parameter, and point of the edge.
    pub(super) fn approach(
        &self,
        (o, d): (Vec3, Vec3),
        (t0, t1): (f64, f64),
        e: usize,
    ) -> Option<(f64, f64, Vec3)> {
        let edge = Carrier::edge(&self.edges[e]);
        let line = Carrier {
            skeleton: super::critical::Skeleton::Line { o, d },
            r: 0.0,
        };
        let data = &self.edges[e];
        let mut best: Option<(f64, f64, Vec3)> = None;
        let mut take = |t: f64, q: Vec3| {
            let v = (o + d * t - q).norm();
            if best.is_none_or(|b| v < b.0) {
                best = Some((v, t, q));
            }
        };
        let on_edge = |q: Vec3| !matches!(self.place_on_edge(e, q), Place::Outside);
        for v in data.ends.into_iter().flatten() {
            let q = self.vertices[v];
            take((q - o).dot(d).clamp(t0, t1), q);
        }
        let mut pairs = Vec::new();
        let mut resolved = critical_pairs(&line, &edge, f64::INFINITY, &mut pairs);
        for p in &pairs {
            let t = (p.a - o).dot(d);
            if t >= t0 && t <= t1 && on_edge(p.b) {
                take(t, p.b);
            }
        }
        for t in [t0, t1] {
            if t.is_finite() {
                pairs.clear();
                let p = o + d * t;
                resolved &= critical_pairs(&Carrier::point(p), &edge, f64::INFINITY, &mut pairs);
                for q in &pairs {
                    if on_edge(q.b) {
                        take(t, q.b);
                    }
                }
            }
        }
        best.filter(|_| resolved)
    }
}

/// On the boundary, when certified within the threshold.
fn on_boundary(n: &Nearest) -> Option<PointClass> {
    (n.distance <= EPS_ON).then_some(PointClass::OnBoundary(n.entity))
}

/// The point of the boundary of `b` nearest to `p`, the entity it lies on
/// and its distance: `|p − point|` is attained, and no boundary point is
/// nearer by more than the returned tolerance (at most `2e-8`, typically
/// rounding).
///
/// Refused with [`QueryError::Ambiguous`] when a nearer candidate lies in
/// the guard band of its face's boundary.
pub fn closest_point(b: &Brep, p: Point3) -> Result<Nearest, QueryError> {
    Inquiry::new(b)?.closest_point(p)
}

/// Whether `p` lies inside, outside or on the boundary of `b`: on within
/// [`EPS_ON`] of it, off beyond [`EPS_OFF`], refused in between.
pub fn classify(b: &Brep, p: Point3) -> Result<PointClass, QueryError> {
    Inquiry::new(b)?.classify(p)
}

/// The nearest boundary point of `b` together with the side `p` lies on.
pub fn signed_distance(b: &Brep, p: Point3) -> Result<SignedDistance, QueryError> {
    Inquiry::new(b)?.signed_distance(p)
}
