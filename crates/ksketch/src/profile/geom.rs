//! Planar geometry for profile validation: oriented segments, signed area,
//! winding numbers.

use core::f64::consts::PI;

use kcore::math::{atan2, sincos};
use kcore::predicates::{Orientation, orient2d};

use std::rc::Rc;

use super::ProfileSource;
use super::free::{Piece, pieces, subtended};
use crate::spline::SplineCurve;

pub(crate) type Pt = [f64; 2];

pub(crate) fn sub(a: Pt, b: Pt) -> Pt {
    [a[0] - b[0], a[1] - b[1]]
}

pub(crate) fn cross(a: Pt, b: Pt) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

pub(crate) fn dot(a: Pt, b: Pt) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

pub(crate) fn dist(a: Pt, b: Pt) -> f64 {
    let d = sub(a, b);
    dot(d, d).sqrt()
}

/// Shape of an oriented profile segment.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Shape {
    Line,
    Arc {
        center: Pt,
        radius: f64,
        ccw: bool,
    },
    Circle {
        center: Pt,
        radius: f64,
        ccw: bool,
    },
    /// Center, first semi-axis vector, second semi-axis length.
    EllipticArc {
        center: Pt,
        axis: Pt,
        minor: f64,
        ccw: bool,
    },
    Ellipse {
        center: Pt,
        axis: Pt,
        minor: f64,
        ccw: bool,
    },
    /// The curve is [`Seg::curve`], oriented along the segment.
    Spline,
}

/// An oriented segment of a loop, with its junction node ids.
#[derive(Debug, Clone)]
pub(crate) struct Seg {
    pub(crate) source: ProfileSource,
    pub(crate) start: Pt,
    pub(crate) end: Pt,
    pub(crate) nodes: Option<(usize, usize)>,
    pub(crate) shape: Shape,
    pub(crate) curve: Option<Rc<SplineCurve>>,
    /// Traversed against its entity's own direction.
    pub(crate) reversed: bool,
}

impl Seg {
    pub(crate) fn reversed(self) -> Self {
        let shape = match self.shape {
            Shape::Line => Shape::Line,
            Shape::Arc {
                center,
                radius,
                ccw,
            } => Shape::Arc {
                center,
                radius,
                ccw: !ccw,
            },
            Shape::Circle {
                center,
                radius,
                ccw,
            } => Shape::Circle {
                center,
                radius,
                ccw: !ccw,
            },
            Shape::EllipticArc {
                center,
                axis,
                minor,
                ccw,
            } => Shape::EllipticArc {
                center,
                axis,
                minor,
                ccw: !ccw,
            },
            Shape::Ellipse {
                center,
                axis,
                minor,
                ccw,
            } => Shape::Ellipse {
                center,
                axis,
                minor,
                ccw: !ccw,
            },
            Shape::Spline => Shape::Spline,
        };
        Self {
            source: self.source,
            start: self.end,
            end: self.start,
            nodes: self.nodes.map(|(a, b)| (b, a)),
            shape,
            curve: self.curve.map(|c| Rc::new(c.reversed())),
            reversed: !self.reversed,
        }
    }

    /// Whether the closed-form line and circle code does not apply.
    pub(crate) fn is_free(&self) -> bool {
        matches!(
            self.shape,
            Shape::EllipticArc { .. } | Shape::Ellipse { .. } | Shape::Spline
        )
    }

    /// Lower and upper corner of a box around the segment.
    pub(crate) fn bounds(&self) -> [Pt; 2] {
        let corners: Vec<Pt> = match self.shape {
            Shape::Line => vec![self.start, self.end],
            Shape::Arc { center, radius, .. } | Shape::Circle { center, radius, .. } => vec![
                [center[0] - radius, center[1] - radius],
                [center[0] + radius, center[1] + radius],
            ],
            _ => pieces(self).iter().flat_map(Piece::corners).collect(),
        };
        let bound = |k: usize, f: fn(f64, f64) -> f64| {
            corners.iter().map(|p| p[k]).reduce(f).unwrap_or(f64::NAN)
        };
        [
            [bound(0, f64::min), bound(1, f64::min)],
            [bound(0, f64::max), bound(1, f64::max)],
        ]
    }

    /// Carrier circle and counter-clockwise angular interval
    /// `(center, radius, interval start point, sweep in (0, 2π])`.
    fn carrier(&self) -> Option<(Pt, f64, Pt, f64)> {
        match self.shape {
            Shape::Line | Shape::EllipticArc { .. } | Shape::Ellipse { .. } | Shape::Spline => None,
            Shape::Circle { center, radius, .. } => {
                Some((center, radius, [center[0] + radius, center[1]], 2.0 * PI))
            }
            Shape::Arc {
                center,
                radius,
                ccw,
            } => {
                let (s, e) = if ccw {
                    (self.start, self.end)
                } else {
                    (self.end, self.start)
                };
                Some((center, radius, s, ccw_sweep(center, s, e)))
            }
        }
    }
}

/// Counter-clockwise sweep from `s` to `e` about `c`, in `(0, 2π]`.
pub(crate) fn ccw_sweep(c: Pt, s: Pt, e: Pt) -> f64 {
    let (u, v) = (sub(s, c), sub(e, c));
    let theta = atan2(cross(u, v), dot(u, v));
    if theta <= 0.0 {
        theta + 2.0 * PI
    } else {
        theta
    }
}

/// Counter-clockwise angle from `s - c` to `p - c` in `[0, 2π)`.
pub(crate) fn angle_from(c: Pt, s: Pt, p: Pt) -> f64 {
    let (u, v) = (sub(s, c), sub(p, c));
    let phi = atan2(cross(u, v), dot(u, v));
    if phi < 0.0 { phi + 2.0 * PI } else { phi }
}

/// Exact-formula signed area of a closed loop (chord shoelace terms plus
/// circular-segment terms `±r²/2 (θ - sin θ)`).
pub(crate) fn signed_area(segs: &[Seg]) -> f64 {
    let mut area = 0.0;
    for seg in segs {
        match seg.shape {
            Shape::Line => area += 0.5 * cross(seg.start, seg.end),
            Shape::Circle { radius, ccw, .. } => {
                let a = PI * radius * radius;
                area += if ccw { a } else { -a };
            }
            Shape::Arc {
                center,
                radius,
                ccw,
            } => {
                let (s, e) = if ccw {
                    (seg.start, seg.end)
                } else {
                    (seg.end, seg.start)
                };
                let theta = ccw_sweep(center, s, e);
                let sin_theta = cross(sub(s, center), sub(e, center)) / (radius * radius);
                let segment = 0.5 * radius * radius * (theta - sin_theta);
                area += 0.5 * cross(seg.start, seg.end);
                area += if ccw { segment } else { -segment };
            }
            _ => area += 0.5 * pieces(seg).iter().map(Piece::sweep_area).sum::<f64>(),
        }
    }
    area
}

/// Winding number of a closed loop about `q` (`q` must not lie on it).
pub(crate) fn winding(segs: &[Seg], q: Pt) -> i64 {
    let mut total = 0.0;
    for seg in segs {
        match seg.shape {
            Shape::Circle {
                center,
                radius,
                ccw,
            } => {
                if dist(q, center) < radius {
                    total += if ccw { 2.0 * PI } else { -2.0 * PI };
                }
            }
            _ if seg.is_free() => {
                total += pieces(seg).iter().map(|p| subtended(p, q)).sum::<f64>();
            }
            _ => {
                let (a, b) = (sub(seg.start, q), sub(seg.end, q));
                total += atan2(cross(a, b), dot(a, b));
                if let Shape::Arc {
                    center,
                    radius,
                    ccw,
                } = seg.shape
                {
                    let side = orient2d(seg.start, seg.end, q);
                    let bulge_side = if ccw {
                        Orientation::Negative
                    } else {
                        Orientation::Positive
                    };
                    if dist(q, center) < radius && side == bulge_side {
                        total += if ccw { 2.0 * PI } else { -2.0 * PI };
                    }
                }
            }
        }
    }
    (total / (2.0 * PI)).round() as i64
}

/// A point on the segment away from its ends (used for containment).
pub(crate) fn sample(seg: &Seg) -> Pt {
    if seg.is_free() {
        return pieces(seg).first().map_or([f64::NAN; 2], |p| p.point(0.5));
    }
    match seg.carrier() {
        None => [
            0.5 * (seg.start[0] + seg.end[0]),
            0.5 * (seg.start[1] + seg.end[1]),
        ],
        Some((c, r, s, sweep)) => {
            let (sn, cs) = sincos(0.5 * sweep);
            let u = [(s[0] - c[0]) / r, (s[1] - c[1]) / r];
            [
                c[0] + r * (u[0] * cs - u[1] * sn),
                c[1] + r * (u[0] * sn + u[1] * cs),
            ]
        }
    }
}
