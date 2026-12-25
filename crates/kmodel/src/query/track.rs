//! The carrier of an edge for certified work: a line, circle or ellipse in
//! closed form, or a [`Strand`]: an arc of a general intersection curve
//! through its polynomial model ([`crate::ssi::model`]) or of a spline.

use super::thread::Thread;
use crate::geom::{Curve, Surface, TAU};
use crate::numeric::{IVec3, Mag, ipt, mag};
use crate::ssi::fiber::Quad;
use crate::ssi::model::{Model, Scalar};
use crate::ssi::num::{Iv, JV, Jet};
use kcore::interval::Interval;
use kgeom::vec::Vec3;
use std::sync::Arc;

/// An edge's carrier.
#[derive(Debug, Clone)]
pub(super) enum Track {
    /// Closed form.
    Plain(Curve),
    /// An intersection curve or a spline over the edge's range.
    Section(Strand),
}

/// An arc without closed form, worked on through polynomials.
#[derive(Debug, Clone)]
pub(crate) enum Strand {
    /// Of a general intersection curve.
    Model(Arc<Model>),
    /// Of a spline.
    Thread(Arc<Thread>),
}

impl Strand {
    pub(crate) fn range(&self) -> (f64, f64) {
        match self {
            Strand::Model(m) => m.range(),
            Strand::Thread(t) => t.range(),
        }
    }

    pub(crate) fn eval(&self, t: f64) -> Vec3 {
        match self {
            Strand::Model(m) => m.eval(t),
            Strand::Thread(s) => s.eval(t),
        }
    }

    pub(crate) fn deriv(&self, t: f64) -> Vec3 {
        match self {
            Strand::Model(m) => m.deriv(t),
            Strand::Thread(s) => s.deriv(t),
        }
    }

    pub(crate) fn second(&self, t: f64) -> Vec3 {
        match self {
            Strand::Model(m) => m.second(t),
            Strand::Thread(s) => s.second(t),
        }
    }

    /// Enclosure of the first `K` Taylor coefficients at every parameter of
    /// `t`; on a spline those above the second are not bounded.
    pub(crate) fn jets<const K: usize>(&self, t: Iv) -> JV<Iv, K> {
        match self {
            Strand::Model(m) => m.jets::<K>(t),
            Strand::Thread(s) => {
                let d = s.over(t);
                [0, 1, 2].map(|i| Jet {
                    c: core::array::from_fn(|k| match k {
                        0 | 1 => d[k][i],
                        2 => d[2][i] * Iv::pt(0.5),
                        _ => Iv::WHOLE,
                    }),
                })
            }
        }
    }

    /// Consecutive parameter cells of a range.
    pub(crate) fn pieces(&self, range: (f64, f64)) -> Vec<(f64, f64)> {
        match self {
            Strand::Model(m) => m.pieces(range),
            Strand::Thread(s) => s.pieces(range),
        }
    }

    /// Upper bound of the speed.
    pub(crate) fn speed(&self) -> f64 {
        match self {
            Strand::Model(m) => m.speed(),
            Strand::Thread(s) => s.speed(),
        }
    }

    /// A function of the point, or its derivative, over the whole arc from
    /// Taylor series ([`Model::series`]); not available on a spline.
    pub(crate) fn series(&self, f: Scalar<'_>, derived: bool) -> Option<Iv> {
        match self {
            Strand::Model(m) => m.series(f, derived),
            Strand::Thread(_) => None,
        }
    }

    /// Certified extremes of `d·P`.
    pub(crate) fn extremes(&self, d: Vec3) -> (f64, f64) {
        match self {
            Strand::Model(m) => m.extremes(d),
            Strand::Thread(s) => s.extremes(d),
        }
    }

    /// Parameter of the point nearest to `p`, a point near the arc, and its
    /// distance.
    pub(crate) fn nearest(&self, p: Vec3) -> (f64, f64) {
        match self {
            Strand::Model(m) => m.nearest(p),
            Strand::Thread(s) => s.nearest(p),
        }
    }

    pub(crate) fn meets(&self, p: Vec3) -> Mag {
        match self {
            Strand::Model(m) => m.meets(p),
            Strand::Thread(s) => s.meets(p),
        }
    }

    /// See [`Thread::plane_roots`].
    pub(crate) fn plane_roots(
        &self,
        c: Vec3,
        n: Vec3,
        guard: f64,
        matters: &dyn Fn(Vec3) -> bool,
    ) -> Option<Vec<f64>> {
        match self {
            Strand::Model(m) => m.plane_roots(c, n, guard, matters),
            Strand::Thread(s) => s.plane_roots(c, n, guard, matters),
        }
    }

    /// Whether the arc lies on a surface within the coincidence threshold.
    pub(super) fn follows(&self, surface: &Surface, nappe: f64) -> bool {
        match self {
            Strand::Model(m) => m.follows(&quad(surface)),
            Strand::Thread(s) => s.follows(surface, nappe, s.range()),
        }
    }

    /// Period of the whole carrier when it is closed.
    pub(crate) fn period(&self) -> Option<f64> {
        match self {
            Strand::Model(m) => m.curve().period(),
            Strand::Thread(s) => s.period(),
        }
    }
}

impl Track {
    /// Position at `t`.
    pub(super) fn eval(&self, t: f64) -> Vec3 {
        match self {
            Track::Plain(c) => c.eval(t),
            Track::Section(m) => m.eval(t),
        }
    }

    /// Position and derivative at `t`.
    pub(super) fn first(&self, t: f64) -> (Vec3, Vec3) {
        match self {
            Track::Plain(c) => (c.eval(t), middle(c.ideriv(ipt(t)))),
            Track::Section(m) => (m.eval(t), m.deriv(t)),
        }
    }

    /// Enclosure of the position over a parameter interval.
    pub(super) fn ieval(&self, t: Interval) -> IVec3 {
        match self {
            Track::Plain(c) => c.ieval(t),
            Track::Section(m) => {
                let j = m.jets::<1>(Iv::of(t));
                vector([j[0].c[0], j[1].c[0], j[2].c[0]])
            }
        }
    }

    /// Enclosures of the position and the derivative over a parameter
    /// interval.
    pub(super) fn both(&self, t: Interval) -> (IVec3, IVec3) {
        match self {
            Track::Plain(c) => (c.ieval(t), c.ideriv(t)),
            Track::Section(m) => {
                let j = m.jets::<2>(Iv::of(t));
                (
                    vector([j[0].c[0], j[1].c[0], j[2].c[0]]),
                    vector([j[0].c[1], j[1].c[1], j[2].c[1]]),
                )
            }
        }
    }

    /// Enclosure of the derivative over a parameter interval.
    pub(super) fn ideriv(&self, t: Interval) -> IVec3 {
        match self {
            Track::Plain(c) => c.ideriv(t),
            Track::Section(_) => self.both(t).1,
        }
    }

    /// Enclosures of the position and two derivatives over a parameter
    /// interval.
    pub(super) fn enclose(&self, t: Interval) -> [[Iv; 3]; 3] {
        match self {
            Track::Plain(c) => {
                let p = numbers(c.ieval(t));
                // On a conic the second derivative points to the centre.
                let bend = match c {
                    Curve::Line { .. } => [Iv::ZERO; 3],
                    Curve::Circle(f, _) | Curve::Ellipse(f, ..) => {
                        let o = f.o.to_array();
                        core::array::from_fn(|k| Iv::pt(o[k]) - p[k])
                    }
                };
                [p, numbers(c.ideriv(t)), bend]
            }
            Track::Section(m) => {
                let j = m.jets::<3>(Iv::of(t));
                let row = |k: usize, scale: f64| j.map(|x| x.c[k] * Iv::pt(scale));
                [row(0, 1.0), row(1, 1.0), row(2, 2.0)]
            }
        }
    }

    /// Consecutive parameter cells a search over a range starts with.
    pub(super) fn cells(&self, range: (f64, f64)) -> Vec<(f64, f64)> {
        match self {
            Track::Plain(Curve::Line { .. }) => vec![range],
            Track::Plain(_) => {
                let at = |k: usize| match k {
                    8 => range.1,
                    _ => range.0 + (range.1 - range.0) * k as f64 / 8.0,
                };
                (0..8).map(|k| (at(k), at(k + 1))).collect()
            }
            Track::Section(m) => m.pieces(range),
        }
    }

    /// The point of the carrier nearest to `p`, a point close to it.
    pub(super) fn project(&self, p: Vec3) -> Vec3 {
        match self {
            Track::Plain(c) => c.eval(c.param(p)),
            Track::Section(m) => m.eval(m.nearest(p).0),
        }
    }

    /// Three-way distance of `p` from the edge over `range`.
    pub(super) fn meets(&self, p: Vec3, range: (f64, f64), ring: bool) -> Mag {
        match self {
            Track::Plain(c) => mag(c.dist_span(p, range.0, range.1, ring)),
            Track::Section(m) => m.meets(p),
        }
    }

    /// Period of the carrier when it is closed.
    pub(super) fn period(&self) -> f64 {
        match self {
            Track::Plain(_) => TAU,
            Track::Section(m) => m.period().unwrap_or(TAU),
        }
    }
}

fn middle(v: IVec3) -> Vec3 {
    let [x, y, z] = [v.x, v.y, v.z].map(|i| i.lo().midpoint(i.hi()));
    Vec3::new(x, y, z)
}

fn numbers(v: IVec3) -> [Iv; 3] {
    [v.x, v.y, v.z].map(Iv::of)
}

fn vector(v: [Iv; 3]) -> IVec3 {
    let [x, y, z] = v.map(Iv::to_interval);
    IVec3 { x, y, z }
}

/// A carrier surface in the form the intersection curves' jets take.
fn quad(s: &Surface) -> Quad {
    match *s {
        Surface::Plane(f) => Quad::Plane {
            o: f.o.to_array(),
            n: f.z.to_array(),
        },
        Surface::Cyl(f, r) => Quad::Cyl {
            o: f.o.to_array(),
            w: f.z.to_array(),
            r,
        },
        Surface::Cone(c) => Quad::Cone {
            k: c.apex().to_array(),
            w: c.f.z.to_array(),
            sb: c.sa,
            cb: c.ca,
        },
        Surface::Sphere(f, r) => Quad::Sphere {
            c: f.o.to_array(),
            r,
        },
        Surface::Torus(f, big, small) => Quad::Torus {
            o: f.o.to_array(),
            w: f.z.to_array(),
            big,
            small,
        },
    }
}
