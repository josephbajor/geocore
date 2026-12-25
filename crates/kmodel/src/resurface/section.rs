//! Lines and circles in a plane, and how two of them meet.
//!
//! The meeting configurations of [`super::meet`] reduce two carriers to two
//! plane shapes — meridians about a common axis, cross sections along a
//! common direction — so that every meeting curve of the carriers is swept
//! by a meeting point of the shapes. [`meet`] classifies each meeting point
//! with one guarded comparison of a *gap*, a signed length: two shapes that
//! cross have a negative gap (two points), shapes that touch a gap certified
//! zero (one point, where the carriers are tangent), and shapes that miss a
//! positive gap. A touching point is within the guard of both shapes, so the
//! curve it sweeps lies on both carriers to the same bound.

use kgeom::vec::{Vec2, Vec3};

use super::ResurfaceError;
use super::carrier::{ambiguous, decide};
use crate::numeric::Side;

/// A line through `p` along the unit vector `d`, or a circle.
#[derive(Debug, Clone, Copy)]
pub(super) enum Shape {
    /// A line.
    Line {
        /// A point on the line.
        p: Vec2,
        /// Unit direction.
        d: Vec2,
    },
    /// A circle.
    Circle {
        /// Center.
        c: Vec2,
        /// Radius.
        r: f64,
    },
}

impl Shape {
    /// The mirror image across the second coordinate axis (`x ↦ −x`).
    pub(super) fn mirrored(self) -> Shape {
        let flip = |v: Vec2| Vec2::new(-v.x, v.y);
        match self {
            Shape::Line { p, d } => Shape::Line {
                p: flip(p),
                d: flip(d),
            },
            Shape::Circle { c, r } => Shape::Circle { c: flip(c), r },
        }
    }
}

/// One meeting point of two shapes.
#[derive(Debug, Clone, Copy)]
pub(super) struct Contact {
    /// The point.
    pub(super) point: Vec2,
    /// Whether the shapes touch there rather than cross.
    pub(super) touching: bool,
}

/// How two shapes meet.
#[derive(Debug, Clone)]
pub(super) enum Meets {
    /// Finitely many meeting points (possibly none).
    Points(Vec<Contact>),
    /// The shapes coincide.
    Coincident,
}

fn crossing(point: Vec2) -> Contact {
    Contact {
        point,
        touching: false,
    }
}

fn touching(point: Vec2) -> Contact {
    Contact {
        point,
        touching: true,
    }
}

/// The meeting points of two shapes, each decided by a guarded gap at
/// model scale `scale`; `at` locates a refusal.
pub(super) fn meet(a: Shape, b: Shape, scale: f64, at: Vec3) -> Result<Meets, ResurfaceError> {
    let band = || ambiguous("contact of two meridians or sections", at);
    match (a, b) {
        (Shape::Line { p: p1, d: d1 }, Shape::Line { p: p2, d: d2 }) => {
            let sine = d1.cross(d2);
            match decide(sine.abs() * scale, scale) {
                Side::Ambiguous => Err(band()),
                Side::On => match decide((p2 - p1).cross(d1).abs(), scale) {
                    Side::On => Ok(Meets::Coincident),
                    Side::Pos | Side::Neg => Ok(Meets::Points(Vec::new())),
                    Side::Ambiguous => Err(band()),
                },
                Side::Pos | Side::Neg => Ok(Meets::Points(vec![crossing(
                    p1 + d1 * ((p2 - p1).cross(d2) / sine),
                )])),
            }
        }
        (Shape::Line { p, d }, Shape::Circle { c, r })
        | (Shape::Circle { c, r }, Shape::Line { p, d }) => {
            let foot = p + d * (c - p).dot(d);
            let reach = (c - foot).norm();
            Ok(Meets::Points(match decide(reach - r, scale) {
                Side::Ambiguous => return Err(band()),
                Side::On => vec![touching(foot)],
                Side::Pos => Vec::new(),
                Side::Neg => {
                    let h = (r * r - reach * reach).max(0.0).sqrt();
                    vec![crossing(foot + d * h), crossing(foot - d * h)]
                }
            }))
        }
        (Shape::Circle { c: c1, r: r1 }, Shape::Circle { c: c2, r: r2 }) => {
            let between = c2 - c1;
            let dist = between.norm();
            match decide(dist, scale) {
                Side::Ambiguous => return Err(band()),
                Side::On => {
                    return match decide((r1 - r2).abs(), scale) {
                        Side::On => Ok(Meets::Coincident),
                        Side::Pos | Side::Neg => Ok(Meets::Points(Vec::new())),
                        Side::Ambiguous => Err(band()),
                    };
                }
                Side::Pos | Side::Neg => {}
            }
            let u = between / dist;
            let outer = decide(dist - (r1 + r2), scale);
            let inner = decide((r1 - r2).abs() - dist, scale);
            Ok(Meets::Points(match (outer, inner) {
                (Side::Ambiguous, _) | (_, Side::Ambiguous) => return Err(band()),
                (Side::On, _) => vec![touching(c1 + u * r1)],
                (_, Side::On) => {
                    let reach = if r1 >= r2 { r1 } else { -r1 };
                    vec![touching(c1 + u * reach)]
                }
                (Side::Pos, _) | (_, Side::Pos) => Vec::new(),
                (Side::Neg, Side::Neg) => {
                    let along = (r1 * r1 - r2 * r2 + dist * dist) / (2.0 * dist);
                    let h = (r1 * r1 - along * along).max(0.0).sqrt();
                    let base = c1 + u * along;
                    let across = Vec2::new(-u.y, u.x) * h;
                    vec![crossing(base + across), crossing(base - across)]
                }
            }))
        }
    }
}
