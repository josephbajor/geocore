//! Picking: the vertex, edge or face a viewport selection means.

use super::index::{Inquiry, box_line_gap};
use super::ray::ray_of;
use super::{Entity, QueryError};
use crate::brep::{Brep, EdgeIx, VertexIx};
use kgeom::vec::{Point3, Vec3};

/// Slack on the depth of a candidate seen past the first contact.
const DEPTH: f64 = 1e-6;

/// How far from the pick ray an edge or vertex may lie, as a function of
/// depth: `radius + spread · depth`. A parallel view uses a constant
/// radius, a perspective view from the ray's origin a spread (the tangent
/// of the angle a few pixels subtend).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Aperture {
    /// Radius at the ray's origin.
    pub radius: f64,
    /// Growth of the radius per unit of depth.
    pub spread: f64,
}

impl Aperture {
    /// The same radius at every depth.
    pub fn radius(radius: f64) -> Aperture {
        Aperture {
            radius,
            spread: 0.0,
        }
    }
}

/// A picked entity.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pick {
    /// The entity.
    pub entity: Entity,
    /// The point of the entity nearest to the ray (on a face, the hit).
    pub point: Point3,
    /// Depth of `point` along the ray.
    pub depth: f64,
    /// Distance of `point` from the ray.
    pub offset: f64,
}

impl Inquiry {
    /// The entity a selection ray means (see [`pick`]).
    pub fn pick(
        &self,
        origin: Point3,
        direction: Vec3,
        aperture: Aperture,
    ) -> Result<Option<Pick>, QueryError> {
        let (o, d) = ray_of(origin, direction)?;
        let Aperture { radius, spread } = aperture;
        if !(radius >= 0.0 && spread >= 0.0 && radius.is_finite() && spread.is_finite()) {
            return Err(QueryError::InvalidInput {
                what: "aperture is negative or not finite",
            });
        }
        let reach = |depth: f64| radius + spread * depth;
        let far = (self.bbox.max - self.bbox.min).norm()
            + (o - (self.bbox.min + self.bbox.max) * 0.5).norm();
        let mut seen: Vec<Pick> = Vec::new();
        for (v, &q) in self.vertices.iter().enumerate() {
            let depth = (q - o).dot(d);
            let offset = (q - o - d * depth).norm();
            if self.used[v] && depth >= 0.0 && offset <= reach(depth) {
                seen.push(Pick {
                    entity: Entity::Vertex(VertexIx(v)),
                    point: q,
                    depth,
                    offset,
                });
            }
        }
        // Vertices first, then edges; each by distance from the ray.
        let order = |list: &mut Vec<Pick>| {
            list.sort_by(|a, b| {
                (a.offset.total_cmp(&b.offset))
                    .then(a.depth.total_cmp(&b.depth))
                    .then(a.entity.cmp(&b.entity))
            });
        };
        order(&mut seen);
        if let Some(found) = self.first_visible(o, d, aperture, &seen)? {
            return Ok(Some(found));
        }
        seen.clear();
        for (e, data) in self.edges.iter().enumerate() {
            if box_line_gap(&data.bbox, o, d) > reach(far) {
                continue;
            }
            let Some((offset, depth, point)) = self.approach((o, d), (0.0, far), e) else {
                continue;
            };
            if offset <= reach(depth) {
                seen.push(Pick {
                    entity: Entity::Edge(EdgeIx(e)),
                    point,
                    depth,
                    offset,
                });
            }
        }
        order(&mut seen);
        if let Some(found) = self.first_visible(o, d, aperture, &seen)? {
            return Ok(Some(found));
        }
        Ok(self.ray_cast(o, d)?.first().map(|hit| Pick {
            entity: hit.entity,
            point: hit.point,
            depth: hit.parameter,
            offset: 0.0,
        }))
    }

    /// The first candidate not hidden behind the solid, seen along the ray
    /// of the view through it.
    fn first_visible(
        &self,
        o: Vec3,
        d: Vec3,
        aperture: Aperture,
        candidates: &[Pick],
    ) -> Result<Option<Pick>, QueryError> {
        for c in candidates {
            // The view ray through the candidate starts at the point of the
            // origin's plane it maps to: the same share of the aperture.
            let side = c.point - o - d * c.depth;
            let share = if aperture.spread > 0.0 {
                aperture.radius / (aperture.radius + aperture.spread * c.depth).max(1e-300)
            } else {
                1.0
            };
            let from = o + side * share;
            let sight = c.point - from;
            let length = sight.norm();
            let hidden = match sight.normalized() {
                Some(dir) => self
                    .first_contact(from, dir)?
                    .is_some_and(|t| t < length - DEPTH),
                None => false,
            };
            if !hidden {
                return Ok(Some(*c));
            }
        }
        Ok(None)
    }
}

/// The entity of `b` that a selection ray from `origin` along `direction`
/// means: the visible vertex nearest to the ray within the aperture, else
/// the visible edge nearest to it, else the first entity the ray hits;
/// `None` when it misses. Visible means that nothing of the solid lies in
/// front, seen along the view ray through the candidate (parallel to
/// `direction` for a constant aperture, from the apex of the aperture cone
/// otherwise).
pub fn pick(
    b: &Brep,
    origin: Point3,
    direction: Vec3,
    aperture: Aperture,
) -> Result<Option<Pick>, QueryError> {
    Inquiry::new(b)?.pick(origin, direction, aperture)
}
