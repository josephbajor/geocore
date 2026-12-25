//! Carrier-curve parameters and range normalization (step 1).

use std::f64::consts::TAU;

use kcore::math;
use kgeom::curve::{Circle, Curve, Ellipse, Line};
use kgeom::vec::{Point3, Vec3};

use super::{NormalizeError, Work};
use crate::brep::{BrepCurve, EdgeIx, EdgeSpan, VertexIx};
use crate::ssi::query::{nearest, refine};
use crate::ssi::{Domain, SsiCurve, metric};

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

/// Reduce a parameter of a closed carrier into `[0, period)`.
pub(super) fn wrap_period(t: f64, period: f64) -> f64 {
    let t = t % period;
    let t = if t < 0.0 { t + period } else { t };
    if t >= period { t - period } else { t }
}

/// Parameter of the point of a carrier nearest `p`: a circle angle or an
/// ellipse parametric angle in `[0, 2π)`, a parameter in `[0, P)` of a
/// closed intersection curve (NaN when an open one has none).
pub(super) fn conic_param(curve: &BrepCurve, p: Point3) -> f64 {
    match curve {
        BrepCurve::Circle(c) => circle_angle(c, p),
        BrepCurve::Ellipse(e) => ellipse_param(e, p),
        BrepCurve::Line(l) => line_param(l, p),
        BrepCurve::Intersection(c) => nearest(&c.prepare(), p).map_or(f64::NAN, |(t, _)| t),
        BrepCurve::Spline(_) => f64::NAN,
    }
}

/// Distance from `p` to a carrier curve (NaN for a spline, which needs its
/// table: see [`super::freeform`]).
pub(super) fn curve_distance(curve: &BrepCurve, p: Point3) -> f64 {
    match curve {
        BrepCurve::Line(l) => line_distance(l, p),
        BrepCurve::Circle(c) => circle_distance(c, p),
        BrepCurve::Ellipse(e) => ellipse_distance(e, p),
        BrepCurve::Intersection(c) => nearest(&c.prepare(), p).map_or(f64::NAN, |(_, d)| d),
        BrepCurve::Spline(_) => f64::NAN,
    }
}

/// Unnormalized tangent of a carrier at parameter `t`.
pub(super) fn tangent(curve: &BrepCurve, t: f64) -> Vec3 {
    match curve {
        BrepCurve::Line(l) => l.dir(),
        BrepCurve::Circle(c) => c.eval_derivs(t, 1).d[1],
        BrepCurve::Ellipse(e) => e.eval_derivs(t, 1).d[1],
        BrepCurve::Intersection(c) => c.eval_derivs(t, 1).d[1],
        BrepCurve::Spline(_) => curve.eval(t),
    }
}

/// Position on a carrier at parameter `t`.
pub(super) fn eval(curve: &BrepCurve, t: f64) -> Point3 {
    match curve {
        BrepCurve::Line(l) => l.eval(t),
        BrepCurve::Circle(c) => c.eval(t),
        BrepCurve::Ellipse(e) => e.eval(t),
        BrepCurve::Intersection(c) => c.eval(t),
        BrepCurve::Spline(_) => curve.eval(t),
    }
}

/// Largest speed `|dP/dt|` of a carrier over a parameter interval (scales
/// parameter slack to length).
pub(super) fn speed(curve: &BrepCurve, range: (f64, f64)) -> f64 {
    match curve {
        BrepCurve::Line(_) => 1.0,
        BrepCurve::Circle(c) => c.radius(),
        BrepCurve::Ellipse(e) => e.major_radius(),
        BrepCurve::Intersection(c) => metric::speed(&c.prepare(), range).unwrap_or(f64::INFINITY),
        BrepCurve::Spline(_) => f64::INFINITY,
    }
}

impl Work<'_> {
    pub(super) fn normalize_ranges(&mut self) -> Result<(), NormalizeError> {
        let mut flipped = vec![false; self.edges.len()];
        #[allow(clippy::needless_range_loop)] // `self` is borrowed mutably inside.
        for ix in 0..self.edges.len() {
            let EdgeSpan::Bounded { range, vertices } = self.edges[ix].span else {
                continue;
            };
            let edge = EdgeIx(ix);
            let curve = *self.curve(self.edges[ix].curve);
            if let Some(spline) = self.spline(&curve) {
                let (span, flip) = self.spline_span(edge, spline, range, vertices)?;
                self.edges[ix].span = span;
                flipped[ix] = flip;
                continue;
            }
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
                BrepCurve::Intersection(c) => self.section_span(edge, c, range, vertices)?,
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

    /// Arc of a general intersection curve. The curve may pass through one
    /// point twice, so each end is the critical point reached from the
    /// stated parameter, which must stay within slack of it; the window
    /// keeps the stated sweep direction and, on a closed curve, starts in
    /// `[0, P)`.
    fn section_span(
        &self,
        edge: EdgeIx,
        curve: &SsiCurve,
        range: (f64, f64),
        v: [VertexIx; 2],
    ) -> Result<(EdgeSpan, bool), NormalizeError> {
        let inconsistent = NormalizeError::InconsistentRange { edge };
        let reversed = range.1 < range.0;
        let ([start, end], (lo, hi)) = if reversed {
            ([v[1], v[0]], (range.1, range.0))
        } else {
            (v, range)
        };
        let inside = match curve.domain() {
            Domain::Open { lo: a, hi: b } => a < lo && hi < b,
            Domain::Periodic { .. } => true,
        };
        if !inside || lo == hi {
            return Err(inconsistent);
        }
        if start != end && self.point(start).dist(self.point(end)) <= self.tol {
            return Err(NormalizeError::DegenerateEdge { edge });
        }
        let prep = curve.prepare();
        let pace = metric::speed(&prep, (lo, hi)).ok_or(inconsistent.clone())?;
        let slack = 4.0 * self.tol;
        let settle = |vertex: VertexIx, stated: f64| {
            let t = refine(&prep, self.point(vertex), stated);
            let near = (t - stated).abs() * pace <= slack
                && prep.eval(t).dist(self.point(vertex)) <= self.tol;
            near.then_some(t).ok_or(inconsistent.clone())
        };
        let (t0, mut t1) = (settle(start, lo)?, settle(end, hi)?);
        let mut shift = 0.0;
        match curve.period() {
            Some(period) => {
                if start == end {
                    if (hi - lo - period).abs() * pace > slack {
                        return Err(inconsistent);
                    }
                    t1 = t0 + period;
                } else if t1 - t0 >= period {
                    return Err(NormalizeError::ArcTooLong { edge });
                }
                shift = wrap_period(t0, period) - t0;
            }
            None if start == end => return Err(inconsistent),
            None => {}
        }
        if t1 <= t0 {
            return Err(inconsistent);
        }
        Ok((
            EdgeSpan::Bounded {
                range: (t0 + shift, t1 + shift),
                vertices: [start, end],
            },
            reversed,
        ))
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
        let r = speed(curve, range);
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
