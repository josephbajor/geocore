//! Carrier-curve parameters and range normalization (step 1).

use std::f64::consts::TAU;

use kcore::math;
use kgeom::curve::{Circle, Curve, Ellipse, Line};
use kgeom::vec::{Point3, Vec3};

use super::{NormalizeError, Work};
use crate::brep::{BrepCurve, EdgeIx, EdgeSpan, VertexIx};

/// Wrap an angle into `[0, 2π)`.
pub(super) fn wrap_angle(a: f64) -> f64 {
    let mut a = a % TAU;
    if a < 0.0 {
        a += TAU;
    }
    if a >= TAU { a - TAU } else { a }
}

pub(super) fn line_param(line: &Line, p: Point3) -> f64 {
    (p - line.origin()).dot(line.dir())
}

pub(super) fn line_distance(line: &Line, p: Point3) -> f64 {
    let t = line_param(line, p);
    (p - (line.origin() + line.dir() * t)).norm()
}

fn circle_angle(circle: &Circle, p: Point3) -> f64 {
    let l = circle.frame().to_local(p);
    wrap_angle(math::atan2(l.y, l.x))
}

fn circle_distance(circle: &Circle, p: Point3) -> f64 {
    let l = circle.frame().to_local(p);
    let rho = (l.x * l.x + l.y * l.y).sqrt();
    let dr = rho - circle.radius();
    (dr * dr + l.z * l.z).sqrt()
}

/// Parametric angle in `[0, 2π)` of the point of `ellipse` nearest to the
/// projection of `p` into its plane: the eccentric-angle estimate refined by
/// Newton steps on the squared distance.
pub(super) fn ellipse_param(ellipse: &Ellipse, p: Point3) -> f64 {
    let l = ellipse.frame().to_local(p);
    let (a, b) = (ellipse.major_radius(), ellipse.minor_radius());
    let mut t = math::atan2(l.y * a, l.x * b);
    for _ in 0..8 {
        let (s, c) = math::sincos(t);
        let (dx, dy) = (a * c - l.x, b * s - l.y);
        let (tx, ty) = (-a * s, b * c);
        let g = dx * tx + dy * ty;
        let dg = tx * tx + ty * ty + dx * (-a * c) + dy * (-b * s);
        if dg.is_nan() || dg <= 0.0 {
            break;
        }
        let step = g / dg;
        t -= step.clamp(-0.5, 0.5);
        if step.abs() < 1e-15 {
            break;
        }
    }
    wrap_angle(t)
}

fn ellipse_distance(ellipse: &Ellipse, p: Point3) -> f64 {
    ellipse.eval(ellipse_param(ellipse, p)).dist(p)
}

/// Parameter of `p` on a closed carrier (circle angle or ellipse parametric
/// angle), in `[0, 2π)`.
pub(super) fn conic_param(curve: &BrepCurve, p: Point3) -> f64 {
    match curve {
        BrepCurve::Circle(c) => circle_angle(c, p),
        BrepCurve::Ellipse(e) => ellipse_param(e, p),
        BrepCurve::Line(l) => line_param(l, p),
        BrepCurve::Intersection(_) => f64::NAN,
    }
}

/// Distance from `p` to a carrier curve.
pub(super) fn curve_distance(curve: &BrepCurve, p: Point3) -> f64 {
    match curve {
        BrepCurve::Line(l) => line_distance(l, p),
        BrepCurve::Circle(c) => circle_distance(c, p),
        BrepCurve::Ellipse(e) => ellipse_distance(e, p),
        BrepCurve::Intersection(_) => f64::NAN,
    }
}

/// Unnormalized tangent of a carrier at parameter `t`.
pub(super) fn tangent(curve: &BrepCurve, t: f64) -> Vec3 {
    match curve {
        BrepCurve::Line(l) => l.dir(),
        BrepCurve::Circle(c) => c.eval_derivs(t, 1).d[1],
        BrepCurve::Ellipse(e) => e.eval_derivs(t, 1).d[1],
        BrepCurve::Intersection(c) => c.eval_derivs(t, 1).d[1],
    }
}

/// Position on a carrier at parameter `t`.
pub(super) fn eval(curve: &BrepCurve, t: f64) -> Point3 {
    match curve {
        BrepCurve::Line(l) => l.eval(t),
        BrepCurve::Circle(c) => c.eval(t),
        BrepCurve::Ellipse(e) => e.eval(t),
        BrepCurve::Intersection(c) => c.eval(t),
    }
}

/// Largest radius of a closed carrier (scales angular slack to length).
pub(super) fn conic_radius(curve: &BrepCurve) -> Option<f64> {
    match curve {
        BrepCurve::Circle(c) => Some(c.radius()),
        BrepCurve::Ellipse(e) => Some(e.major_radius()),
        BrepCurve::Line(_) | BrepCurve::Intersection(_) => None,
    }
}

impl Work<'_> {
    pub(super) fn normalize_ranges(&mut self) -> Result<(), NormalizeError> {
        let mut flipped = vec![false; self.edges.len()];
        #[allow(clippy::needless_range_loop)] // `self` is borrowed mutably inside.
        for ix in 0..self.edges.len() {
            if matches!(self.curve(self.edges[ix].curve), BrepCurve::Intersection(_)) {
                return Err(NormalizeError::CarrierClass { edge: EdgeIx(ix) });
            }
            let EdgeSpan::Bounded { range, vertices } = self.edges[ix].span else {
                continue;
            };
            let edge = EdgeIx(ix);
            let curve = *self.curve(self.edges[ix].curve);
            for v in vertices {
                let distance = curve_distance(&curve, self.point(v));
                if distance.is_nan() || distance > self.tol {
                    return Err(NormalizeError::VertexOffCurve {
                        edge,
                        vertex: v,
                        distance,
                    });
                }
            }
            let (span, flip) = match &curve {
                BrepCurve::Line(l) => {
                    if vertices[0] == vertices[1] && (range.1 - range.0).abs() <= self.tol {
                        self.point[ix] = true;
                        self.alive[ix] = false;
                        continue;
                    }
                    self.line_span(edge, l, range, vertices)?
                }
                _ => self.conic_span(edge, &curve, range, vertices)?,
            };
            self.edges[ix].span = span;
            flipped[ix] = flip;
        }
        self.flip_uses_of(&flipped);
        Ok(())
    }

    fn line_span(
        &self,
        edge: EdgeIx,
        line: &Line,
        range: (f64, f64),
        v: [VertexIx; 2],
    ) -> Result<(EdgeSpan, bool), NormalizeError> {
        if v[0] == v[1] {
            return Err(NormalizeError::ClosedLine { edge });
        }
        let t0 = line_param(line, self.point(v[0]));
        let t1 = line_param(line, self.point(v[1]));
        if (t1 - t0).abs() <= self.tol {
            return Err(NormalizeError::DegenerateEdge { edge });
        }
        let stated = range.1 - range.0;
        if stated != 0.0 && (stated > 0.0) != (t1 > t0) {
            return Err(NormalizeError::InconsistentRange { edge });
        }
        Ok(if t0 < t1 {
            (
                EdgeSpan::Bounded {
                    range: (t0, t1),
                    vertices: v,
                },
                false,
            )
        } else {
            (
                EdgeSpan::Bounded {
                    range: (t1, t0),
                    vertices: [v[1], v[0]],
                },
                true,
            )
        })
    }

    /// Circle or ellipse arc: one increasing window starting in `[0, 2π)`.
    fn conic_span(
        &self,
        edge: EdgeIx,
        curve: &BrepCurve,
        range: (f64, f64),
        v: [VertexIx; 2],
    ) -> Result<(EdgeSpan, bool), NormalizeError> {
        let stated = range.1 - range.0;
        let r = conic_radius(curve).unwrap_or(1.0);
        let slack = 4.0 * self.tol;
        if stated == 0.0 {
            return Err(NormalizeError::InconsistentRange { edge });
        }
        let reversed = stated < 0.0;
        let (start, end) = if reversed { (v[1], v[0]) } else { (v[0], v[1]) };
        let ts = conic_param(curve, self.point(start));
        let sweep = if start == end {
            TAU
        } else {
            if self.point(start).dist(self.point(end)) <= self.tol {
                return Err(NormalizeError::DegenerateEdge { edge });
            }
            wrap_angle(conic_param(curve, self.point(end)) - ts)
        };
        if (stated.abs() - sweep).abs() * r > slack {
            return Err(NormalizeError::InconsistentRange { edge });
        }
        Ok((
            EdgeSpan::Bounded {
                range: (ts, ts + sweep),
                vertices: [start, end],
            },
            reversed,
        ))
    }
}
