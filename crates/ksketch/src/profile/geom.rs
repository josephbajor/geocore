//! Planar geometry for profile validation: oriented segments, crossing
//! tests, signed area, winding numbers.

use core::f64::consts::PI;

use kcore::math::{atan2, sincos};
use kcore::predicates::{Orientation, orient2d};

use super::ProfileSource;

pub(crate) type Pt = [f64; 2];

fn sub(a: Pt, b: Pt) -> Pt {
    [a[0] - b[0], a[1] - b[1]]
}

fn cross(a: Pt, b: Pt) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn dot(a: Pt, b: Pt) -> f64 {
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
    Arc { center: Pt, radius: f64, ccw: bool },
    Circle { center: Pt, radius: f64, ccw: bool },
}

/// An oriented segment of a loop, with its junction node ids.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Seg {
    pub(crate) source: ProfileSource,
    pub(crate) start: Pt,
    pub(crate) end: Pt,
    pub(crate) nodes: Option<(usize, usize)>,
    pub(crate) shape: Shape,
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
        };
        Self {
            source: self.source,
            start: self.end,
            end: self.start,
            nodes: self.nodes.map(|(a, b)| (b, a)),
            shape,
        }
    }

    /// Carrier circle and counter-clockwise angular interval
    /// `(center, radius, interval start point, sweep in (0, 2π])`.
    fn carrier(&self) -> Option<(Pt, f64, Pt, f64)> {
        match self.shape {
            Shape::Line => None,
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

/// Whether `p` (on the carrier) lies on the arc interval, inclusive within
/// angular tolerance `ang_tol`.
fn on_interval(c: Pt, s: Pt, sweep: f64, p: Pt, ang_tol: f64) -> bool {
    if sweep >= 2.0 * PI {
        return true;
    }
    let phi = angle_from(c, s, p);
    phi <= sweep + ang_tol || phi >= 2.0 * PI - ang_tol
}

/// Counter-clockwise angle from `s - c` to `p - c` in `[0, 2π)`.
fn angle_from(c: Pt, s: Pt, p: Pt) -> f64 {
    let (u, v) = (sub(s, c), sub(p, c));
    let phi = atan2(cross(u, v), dot(u, v));
    if phi < 0.0 { phi + 2.0 * PI } else { phi }
}

fn shared_nodes(a: &Seg, b: &Seg) -> Vec<usize> {
    let (Some((a0, a1)), Some((b0, b1))) = (a.nodes, b.nodes) else {
        return Vec::new();
    };
    let mut out: Vec<usize> = [a0, a1]
        .into_iter()
        .filter(|n| *n == b0 || *n == b1)
        .collect();
    out.dedup();
    out
}

fn node_point(seg: &Seg, node: usize) -> Option<Pt> {
    let (n0, n1) = seg.nodes?;
    if n0 == node {
        Some(seg.start)
    } else if n1 == node {
        Some(seg.end)
    } else {
        None
    }
}

/// Whether two segments intersect anywhere other than their shared
/// junctions (crossing, overlap, or touching all count).
pub(crate) fn segments_conflict(a: &Seg, b: &Seg, tol: f64) -> bool {
    let shared = shared_nodes(a, b);
    if matches!(a.shape, Shape::Line) && matches!(b.shape, Shape::Line) {
        return lines_conflict(a, b, &shared, tol);
    }
    let points = match (a.carrier(), b.carrier()) {
        (None, Some(cb)) => line_circle_points(a, cb, tol),
        (Some(ca), None) => line_circle_points(b, ca, tol),
        (Some(ca), Some(cb)) => match circle_circle_points(ca, cb, tol) {
            Some(points) => points,
            None => return true, // same carrier, overlapping intervals
        },
        (None, None) => Vec::new(),
    };
    let exclusion = 10.0 * tol;
    points.into_iter().any(|p| {
        !shared
            .iter()
            .any(|&n| node_point(a, n).is_some_and(|q| dist(p, q) <= exclusion))
    })
}

fn lines_conflict(a: &Seg, b: &Seg, shared: &[usize], tol: f64) -> bool {
    match shared {
        [] => {
            exact_segments_touch(a.start, a.end, b.start, b.end)
                || point_segment_distance(a.start, b.start, b.end) <= tol
                || point_segment_distance(a.end, b.start, b.end) <= tol
                || point_segment_distance(b.start, a.start, a.end) <= tol
                || point_segment_distance(b.end, a.start, a.end) <= tol
        }
        [n] => {
            let (Some(o), Some(pa), Some(pb)) =
                (node_point(a, *n), other_end(a, *n), other_end(b, *n))
            else {
                return true;
            };
            // Two segments from one junction meet elsewhere only if they
            // run along the same ray.
            orient2d(o, pa, pb) == Orientation::Zero && dot(sub(pa, o), sub(pb, o)) > 0.0
        }
        _ => true, // same two junctions: coincident segments
    }
}

fn other_end(seg: &Seg, node: usize) -> Option<Pt> {
    let (n0, n1) = seg.nodes?;
    if n0 == node {
        Some(seg.end)
    } else if n1 == node {
        Some(seg.start)
    } else {
        None
    }
}

fn exact_segments_touch(a: Pt, b: Pt, c: Pt, d: Pt) -> bool {
    let o1 = orient2d(a, b, c).as_i8();
    let o2 = orient2d(a, b, d).as_i8();
    let o3 = orient2d(c, d, a).as_i8();
    let o4 = orient2d(c, d, b).as_i8();
    if o1 * o2 < 0 && o3 * o4 < 0 {
        return true;
    }
    let within = |p: Pt, q: Pt, r: Pt| {
        r[0] >= p[0].min(q[0])
            && r[0] <= p[0].max(q[0])
            && r[1] >= p[1].min(q[1])
            && r[1] <= p[1].max(q[1])
    };
    (o1 == 0 && within(a, b, c))
        || (o2 == 0 && within(a, b, d))
        || (o3 == 0 && within(c, d, a))
        || (o4 == 0 && within(c, d, b))
}

fn point_segment_distance(p: Pt, a: Pt, b: Pt) -> f64 {
    let d = sub(b, a);
    let len2 = dot(d, d);
    if len2 == 0.0 {
        return dist(p, a);
    }
    let t = (dot(sub(p, a), d) / len2).clamp(0.0, 1.0);
    dist(p, [a[0] + t * d[0], a[1] + t * d[1]])
}

/// Intersections of a line segment with a carrier interval.
fn line_circle_points(line: &Seg, carrier: (Pt, f64, Pt, f64), tol: f64) -> Vec<Pt> {
    let (c, r, s, sweep) = carrier;
    let (a, b) = (line.start, line.end);
    let d = sub(b, a);
    let len = dot(d, d).sqrt();
    if len == 0.0 {
        return Vec::new();
    }
    let t0 = dot(sub(c, a), d) / (len * len);
    let foot = [a[0] + t0 * d[0], a[1] + t0 * d[1]];
    let h = cross(d, sub(c, a)).abs() / len;
    let mut candidates: Vec<(f64, Pt)> = Vec::new();
    if h > r + tol {
        return Vec::new();
    }
    if (h - r).abs() <= tol {
        candidates.push((t0, foot));
    } else {
        let w = (r * r - h * h).max(0.0).sqrt() / len;
        for t in [t0 - w, t0 + w] {
            candidates.push((t, [a[0] + t * d[0], a[1] + t * d[1]]));
        }
    }
    let t_tol = tol / len;
    let ang_tol = tol / r;
    candidates
        .into_iter()
        .filter(|&(t, p)| t >= -t_tol && t <= 1.0 + t_tol && on_interval(c, s, sweep, p, ang_tol))
        .map(|(_, p)| p)
        .collect()
}

/// Intersections of two carrier intervals; `None` when they share a carrier
/// and overlap in a set of positive length.
fn circle_circle_points(
    ca: (Pt, f64, Pt, f64),
    cb: (Pt, f64, Pt, f64),
    tol: f64,
) -> Option<Vec<Pt>> {
    let (c1, r1, s1, w1) = ca;
    let (c2, r2, s2, w2) = cb;
    let d = dist(c1, c2);
    if d <= tol && (r1 - r2).abs() <= tol {
        let ang_tol = tol / r1.min(r2);
        let strictly_inside = |c: Pt, s: Pt, w: f64, p: Pt| {
            w >= 2.0 * PI || {
                let phi = angle_from(c, s, p);
                phi > ang_tol && phi < w - ang_tol
            }
        };
        let same_start = dist(s1, s2) <= tol;
        let overlap =
            same_start || strictly_inside(c1, s1, w1, s2) || strictly_inside(c2, s2, w2, s1);
        return if overlap { None } else { Some(Vec::new()) };
    }
    let mut points = Vec::new();
    if d <= tol || d > r1 + r2 + tol || d < (r1 - r2).abs() - tol {
        return Some(points);
    }
    let u = [(c2[0] - c1[0]) / d, (c2[1] - c1[1]) / d];
    if (d - (r1 + r2)).abs() <= tol {
        points.push([c1[0] + u[0] * r1, c1[1] + u[1] * r1]);
    } else if (d - (r1 - r2).abs()).abs() <= tol {
        let k = if r1 >= r2 { r1 } else { -r1 };
        points.push([c1[0] + u[0] * k, c1[1] + u[1] * k]);
    } else {
        let a = (d * d + r1 * r1 - r2 * r2) / (2.0 * d);
        let h = (r1 * r1 - a * a).max(0.0).sqrt();
        let base = [c1[0] + a * u[0], c1[1] + a * u[1]];
        points.push([base[0] - h * u[1], base[1] + h * u[0]]);
        points.push([base[0] + h * u[1], base[1] - h * u[0]]);
    }
    points
        .retain(|&p| on_interval(c1, s1, w1, p, tol / r1) && on_interval(c2, s2, w2, p, tol / r2));
    Some(points)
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
            Shape::Line | Shape::Arc { .. } => {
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
