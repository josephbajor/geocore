//! Edges as the check sees them: a carrier in closed form (line, circle,
//! ellipse) or the certified polynomial model of an arc of an intersection
//! curve or a spline ([`crate::ssi::model`]), behind one set of certified questions.
//!
//! The rest of the check asks an edge for positions, derivative bounds,
//! distances, boxes and extreme heights, and does not see the class. Only
//! the searches with closed forms of their own ([`super::meet`]) look at
//! [`Track::Plain`].

use std::rc::Rc;

use kgeom::vec::Vec3;

use super::scene::Bx;
use crate::boolean::model::curve_box;
use crate::geom::{Curve, Fr, TAU, norm_angle};
use crate::numeric::{Mag, mag};
use crate::ssi::metric::Trace;
use crate::ssi::model::Model;
use crate::ssi::num::{Iv, JV, Jet, Num};

/// The carrier of an edge.
#[derive(Debug, Clone)]
pub(super) enum Track {
    /// Closed form.
    Plain(Curve),
    /// The arc of an intersection curve or a spline over the edge's range.
    Section(Rc<Model<()>>),
}

/// An edge with its geometry and topology.
pub(super) struct Edge {
    pub curve: Track,
    pub t0: f64,
    pub t1: f64,
    pub ring: bool,
    /// End vertices (none for a ring).
    pub verts: Option<[usize; 2]>,
    /// Exact box.
    pub bx: Bx,
    /// The two faces using it.
    pub faces: [usize; 2],
}

/// A constant vector as jets.
fn lift<const N: usize>(v: Vec3) -> JV<Iv, N> {
    v.to_array().map(|x| Jet::cst(Iv::pt(x)))
}

impl Track {
    /// Box of the span in the local coordinates of a frame.
    pub fn box_in(&self, (t0, t1): (f64, f64), ring: bool, f: &Fr) -> Bx {
        match self {
            Track::Plain(c) => curve_box(&c.in_frame(f), t0, t1, ring),
            Track::Section(m) => {
                let e = [f.x, f.y, f.z].map(|d| {
                    let (lo, hi) = m.extremes(d);
                    let o = f.o.dot(d);
                    let blur = 8.0 * f64::EPSILON * (f.o.norm() + lo.abs().max(hi.abs()));
                    (lo - o - blur, hi - o + blur)
                });
                (
                    Vec3::new(e[0].0, e[1].0, e[2].0),
                    Vec3::new(e[0].1, e[1].1, e[2].1),
                )
            }
        }
    }
}

impl Edge {
    /// The closed-form carrier, when it has one.
    pub fn plain(&self) -> Option<&Curve> {
        match &self.curve {
            Track::Plain(c) => Some(c),
            Track::Section(_) => None,
        }
    }

    /// Normal of the plane the edge bends in, for a circle or ellipse.
    pub fn plane(&self) -> Option<Vec3> {
        match self.plain()? {
            Curve::Circle(f, _) | Curve::Ellipse(f, ..) => Some(f.z),
            Curve::Line { .. } => None,
        }
    }

    pub fn eval(&self, t: f64) -> Vec3 {
        match &self.curve {
            Track::Plain(c) => c.eval(t),
            Track::Section(m) => m.eval(t),
        }
    }

    /// Derivative of the position.
    pub fn slope(&self, t: f64) -> Vec3 {
        match &self.curve {
            Track::Plain(Curve::Line { d, .. }) => *d,
            Track::Plain(Curve::Circle(f, r)) => {
                let (s, c) = kcore::math::sincos(t);
                (f.y * c - f.x * s) * *r
            }
            Track::Plain(Curve::Ellipse(f, a, b)) => {
                let (s, c) = kcore::math::sincos(t);
                f.y * (b * c) - f.x * (a * s)
            }
            Track::Section(m) => m.deriv(t),
        }
    }

    /// Unit direction at a parameter.
    pub fn heading(&self, t: f64) -> Option<Vec3> {
        self.slope(t).normalized()
    }

    /// Bounds of the lengths of the first and second derivative over
    /// `mid ± half`.
    pub fn rates(&self, mid: f64, half: f64) -> (f64, f64) {
        match &self.curve {
            Track::Plain(Curve::Line { .. }) => (1.0, 0.0),
            Track::Plain(Curve::Circle(_, r)) => (*r, *r),
            Track::Plain(Curve::Ellipse(_, a, _)) => (*a, *a),
            Track::Section(m) => {
                let x = m.jets::<3>(Iv::new(mid - half, mid + half));
                let size = |j: usize| {
                    let s: f64 = x.iter().map(|c| c.c[j].mag() * c.c[j].mag()).sum();
                    s.sqrt() * (1.0 + 1e-12)
                };
                (size(1), 2.0 * size(2))
            }
        }
    }

    /// Enclosure of the first Taylor coefficients of the position.
    pub fn jets<const N: usize>(&self, t: Iv) -> JV<Iv, N> {
        let conic = |f: &Fr, a: f64, b: f64| {
            let (s, c) = Jet::<Iv, N>::var(t).sincos();
            let (o, x, y) = (lift::<N>(f.o), f.x.to_array(), f.y.to_array());
            let part = |i: usize| {
                let along = c.mul_s(<Iv as Num>::cst(x[i]) * Iv::pt(a));
                o[i] + along + s.mul_s(Iv::pt(y[i]) * Iv::pt(b))
            };
            [part(0), part(1), part(2)]
        };
        match &self.curve {
            Track::Plain(Curve::Line { o, d }) => {
                let (o, d) = (lift::<N>(*o), d.to_array());
                [0, 1, 2].map(|i| o[i] + Jet::<Iv, N>::var(t).mul_s(Iv::pt(d[i])))
            }
            Track::Plain(Curve::Circle(f, r)) => conic(f, *r, *r),
            Track::Plain(Curve::Ellipse(f, a, b)) => conic(f, *a, *b),
            Track::Section(m) => m.jets::<N>(t),
        }
    }

    /// Three-way membership of a point in the closed edge.
    pub fn near(&self, p: Vec3) -> Mag {
        match &self.curve {
            Track::Plain(c) => mag(c.dist_span(p, self.t0, self.t1, self.ring)),
            Track::Section(m) => m.meets(p),
        }
    }

    /// Whether the closed edge is certified farther than `reach` from a
    /// point.
    pub fn clears(&self, p: Vec3, reach: f64) -> bool {
        match &self.curve {
            Track::Plain(c) => c.dist_span(p, self.t0, self.t1, self.ring).lo() > reach,
            Track::Section(m) => m.clears(p, reach),
        }
    }

    /// Parameter of the point of the edge nearest to `p`, a point close to
    /// it.
    pub fn foot(&self, p: Vec3) -> f64 {
        match &self.curve {
            Track::Plain(c) => {
                let t = c.param(p);
                if self.ring {
                    return t;
                }
                if !c.is_closed() {
                    return t.clamp(self.t0, self.t1);
                }
                // Turned to the period about the middle of the span.
                let start = 0.5 * (self.t0 + self.t1 - TAU);
                (start + norm_angle(t - start)).clamp(self.t0, self.t1)
            }
            Track::Section(m) => m.nearest(p).0,
        }
    }

    pub fn mid(&self) -> Vec3 {
        self.eval(0.5 * (self.t0 + self.t1))
    }

    /// Curve points at both ends of the parameter range.
    pub fn ends(&self) -> [Vec3; 2] {
        [self.t0, self.t1].map(|t| self.eval(t))
    }

    /// Whether a parameter belongs to the edge (any does to a ring).
    pub fn has(&self, t: f64) -> bool {
        self.ring || self.t0 <= t && t <= self.t1
    }

    pub fn has_vertex(&self, v: usize) -> bool {
        self.verts.is_some_and(|w| w.contains(&v))
    }

    /// The parameters at which the edge ends in vertex `v`, each with the
    /// sense in which the edge leaves it.
    pub fn leaves(&self, v: usize) -> impl Iterator<Item = (f64, f64)> {
        let [a, b] = self.verts.map_or([false; 2], |w| w.map(|w| w == v));
        let (from, to) = ((self.t0, 1.0), (self.t1, -1.0));
        a.then_some(from).into_iter().chain(b.then_some(to))
    }

    /// Box in the local coordinates of a frame.
    pub fn box_in(&self, f: &Fr) -> Bx {
        self.curve.box_in((self.t0, self.t1), self.ring, f)
    }

    /// Least height of the edge along `n`, and whether it may be reached
    /// inside the edge.
    pub fn lowest(&self, n: Vec3) -> (f64, bool) {
        match &self.curve {
            Track::Plain(c) => conic_lowest(c, (self.t0, self.t1), self.ring, n),
            Track::Section(m) => {
                let low = m.extremes(n).0;
                let ends = self.ends().map(|p| p.dot(n));
                let slack = 1e-12 * (1.0 + low.abs());
                (low, self.ring || low < ends[0].min(ends[1]) - slack)
            }
        }
    }

    /// Least height along `n` over a part of the parameter range.
    pub fn span_lowest(&self, span: (f64, f64), n: Vec3) -> f64 {
        match &self.curve {
            Track::Plain(c) => conic_lowest(c, span, false, n).0,
            Track::Section(m) => {
                let ends = [span.0, span.1].map(|t| m.eval(t).dot(n));
                let inside = m.least_where(n, &|(t, w), _| t + w > span.0 && t - w < span.1);
                inside.unwrap_or(f64::INFINITY).min(ends[0]).min(ends[1])
            }
        }
    }

    /// Least height along `n` over the part of the edge within `reach` of
    /// `c`; `None` when no part is.
    pub fn lowest_near(&self, c: Vec3, reach: f64, n: Vec3) -> Option<f64> {
        let curve = match &self.curve {
            Track::Plain(curve) => curve,
            Track::Section(m) => {
                return m.least_where(n, &|_, (x, r)| x.dist(c) - r <= reach);
            }
        };
        // Parameters of points within `reach`: about the parameter of `c`.
        let at = curve.param(c);
        let wide = match curve {
            Curve::Line { .. } => reach,
            Curve::Circle(_, r) | Curve::Ellipse(_, _, r) => {
                if reach >= 0.5 * r {
                    return Some(self.lowest(n).0);
                }
                0.5 * core::f64::consts::PI * reach / r
            }
        };
        let (lo, hi) = (at - wide - 1e-9, at + wide + 1e-9);
        if self.ring {
            return Some(conic_lowest(curve, (lo, hi), false, n).0);
        }
        let turns: &[f64] = if curve.is_closed() {
            &[-TAU, 0.0, TAU]
        } else {
            &[0.0]
        };
        turns
            .iter()
            .map(|k| (self.t0.max(lo + k), self.t1.min(hi + k)))
            .filter(|(a, b)| a <= b)
            .map(|span| conic_lowest(curve, span, false, n).0)
            .reduce(f64::min)
    }
}

impl Trace for Edge {
    fn admits(&self, t: f64) -> bool {
        self.has(t)
    }

    fn point(&self, t: f64) -> Vec3 {
        self.eval(t)
    }

    fn jets<const N: usize>(&self, t: Iv) -> JV<Iv, N> {
        Edge::jets(self, t)
    }
}

/// Whether the height `a cos t + b sin t` of a conic edge may have a minimum
/// inside its span.
fn dips((t0, t1): (f64, f64), a: f64, b: f64) -> bool {
    let least = kcore::math::atan2(-b, -a);
    let at = norm_angle(least - t0);
    let slack = 1e-9;
    at > slack && at < t1 - t0 - slack
}

/// Least height along `n` over a span of a conic or line, and whether it may
/// be reached inside the span.
fn conic_lowest(curve: &Curve, (t0, t1): (f64, f64), ring: bool, n: Vec3) -> (f64, bool) {
    let [a, b] = [t0, t1].map(|t| curve.eval(t).dot(n));
    match waves(curve, n) {
        Some((c, x, y)) if ring || dips((t0, t1), x, y) => {
            (a.min(b).min(c - (x * x + y * y).sqrt()), true)
        }
        _ => (a.min(b), false),
    }
}

/// The height along `n` of a closed curve as `c + a cos t + b sin t`.
/// Computed from the axes directly: a box in a frame along `n` loses half
/// the digits where the curve lies level.
fn waves(curve: &Curve, n: Vec3) -> Option<(f64, f64, f64)> {
    match *curve {
        Curve::Line { .. } => None,
        Curve::Circle(f, r) => Some((f.o.dot(n), f.x.dot(n) * r, f.y.dot(n) * r)),
        Curve::Ellipse(f, a, b) => Some((f.o.dot(n), f.x.dot(n) * a, f.y.dot(n) * b)),
    }
}
