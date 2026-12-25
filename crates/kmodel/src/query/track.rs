//! The carrier of an edge for certified work: a line, circle or ellipse in
//! closed form, or an arc of a general intersection curve through its
//! polynomial model ([`crate::ssi::model`]).

use crate::geom::{Curve, Surface, TAU};
use crate::numeric::{IVec3, Mag, mag};
use crate::ssi::fiber::Quad;
use crate::ssi::model::Model;
use crate::ssi::num::Iv;
use kcore::interval::Interval;
use kgeom::vec::Vec3;
use std::sync::Arc;

/// An edge's carrier.
#[derive(Debug, Clone)]
pub(super) enum Track {
    /// Closed form.
    Plain(Curve),
    /// An intersection curve over the edge's range.
    Section(Arc<Model>),
}

impl Track {
    /// Position at `t`.
    pub(super) fn eval(&self, t: f64) -> Vec3 {
        match self {
            Track::Plain(c) => c.eval(t),
            Track::Section(m) => m.eval(t),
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
            Track::Section(m) => m.curve().period().unwrap_or(TAU),
        }
    }
}

fn vector(v: [Iv; 3]) -> IVec3 {
    let [x, y, z] = v.map(Iv::to_interval);
    IVec3 { x, y, z }
}

/// A carrier surface in the form the intersection curves' jets take.
pub(super) fn quad(s: &Surface) -> Quad {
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
