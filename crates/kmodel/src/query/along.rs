//! Critical pairs of an intersection curve with the other skeletons.
//!
//! The distance of a curve point from a point, line, plane, circle or cone
//! nappe is an explicit function of the point, so along the curve it is a
//! function of the parameter whose value and derivatives the curve's
//! polynomial model encloses ([`crate::ssi::model`]). The zeros of its
//! derivative are covered as for conics. Cells certainly farther than the
//! best distance known are dropped first, which leaves a few near the
//! answer. A curve that keeps its distance (a bore's rim about the bore's
//! axis) is recognized by the function's Taylor series on every cell.

use super::cover::{Cover, cover_cells};
use super::critical::{Conic, FLOOR, Nappe, Out, Skeleton, circle_feet, cone_feet, each_cell};
use crate::ssi::model::Model;
use crate::ssi::num::{Iv, JV, Jet, Num, jcross, jdot, jvec};
use kcore::interval::Interval;
use kgeom::vec::Vec3;

/// A distance is constant when its derivative integrates to less than this
/// share of the solid's size.
const LEVEL: f64 = 1e-11;

/// The function of a curve point whose critical points are sought.
enum Measure<'a> {
    /// Squared distance from a point.
    Point(Vec3),
    /// Squared distance from the line through a point along a unit vector.
    Line(Vec3, Vec3),
    /// Signed distance from a plane.
    Plane(Vec3, Vec3),
    /// Squared distance from the nearest (`1`) or farthest (`-1`) point of
    /// a circle.
    Circle(&'a Conic, f64),
    /// Signed distance along the near (`1`) or far (`-1`) ruling's normal.
    Cone(&'a Nappe, f64),
}

impl Measure<'_> {
    fn at<T: Num, const N: usize>(&self, x: &JV<T, N>) -> Jet<T, N> {
        let from = |o: Vec3| -> JV<T, N> {
            let o = o.to_array();
            [0, 1, 2].map(|i| x[i].add_s(T::cst(-o[i])))
        };
        let v = |d: Vec3| jvec::<T, N>(d.to_array());
        match *self {
            Measure::Point(p) => {
                let w = from(p);
                jdot(&w, &w)
            }
            Measure::Line(o, d) => {
                let w = jcross(&from(o), &v(d));
                jdot(&w, &w)
            }
            Measure::Plane(o, n) => jdot(&from(o), &v(n)),
            Measure::Circle(k, side) => {
                let big = k.a.norm();
                let w = from(k.o);
                let (a, b) = (jdot(&w, &v(k.a / big)), jdot(&w, &v(k.b / big)));
                let h = jdot(&w, &v(k.a.cross(k.b) / (big * big)));
                let rho = (a.sq() + b.sq()).sqrt();
                rho.add_s(T::cst(-side * big)).sq() + h.sq()
            }
            Measure::Cone(k, side) => {
                let w = from(k.apex);
                let (a, b) = (jdot(&w, &v(k.x)), jdot(&w, &v(k.y)));
                let rho = (a.sq() + b.sq()).sqrt();
                rho.scale(side * k.ca) - jdot(&w, &v(k.w)).scale(k.sa)
            }
        }
    }

    /// Enclosure of the distance itself from that of the function.
    fn distance(&self, value: Iv) -> Iv {
        match self {
            Measure::Plane(..) | Measure::Cone(..) => value.abs(),
            _ => <Iv as Num>::sqrt(value),
        }
    }
}

/// Critical pairs of the curve (first in `out`) with another skeleton;
/// pairs farther apart than `within` may be left out.
pub(super) fn section_pairs(out: &mut Out<'_>, m: &Model, other: &Skeleton, within: f64) {
    match other {
        Skeleton::Point(p) => {
            let zero = Vec3::new(0.0, 0.0, 0.0);
            search(out, m, &Measure::Point(*p), within, |out, t, blur| {
                let q = m.eval(t);
                out.join(q, *p, m.deriv(t), zero, blur);
                Some(q.dist(*p))
            });
        }
        Skeleton::Line { o, d } => {
            search(out, m, &Measure::Line(*o, *d), within, |out, t, blur| {
                let q = m.eval(t);
                let x = *o + *d * (q - *o).dot(*d);
                out.join(q, x, m.deriv(t), *d, blur);
                Some(q.dist(x))
            });
        }
        Skeleton::Plane { o, n } => {
            search(out, m, &Measure::Plane(*o, *n), within, |out, t, blur| {
                let q = m.eval(t);
                out.emit(q, q - *n * (q - *o).dot(*n), *n, 2.0 * blur);
                Some(1.0)
            });
        }
        Skeleton::Conic(k) if k.circle => {
            for side in [1.0, -1.0] {
                let measure = Measure::Circle(k, side);
                search(out, m, &measure, within, |out, t, blur| {
                    circle_feet(out, m.eval(t), m.deriv(t), k, side, blur)
                });
            }
        }
        Skeleton::Cone(k) => {
            for side in [1.0, -1.0] {
                let measure = Measure::Cone(k, side);
                search(out, m, &measure, within, |out, t, blur| {
                    cone_feet(out, m.eval(t), m.deriv(t), k, side, blur)
                });
            }
        }
        // Two parameters: see `super::clearance`.
        Skeleton::Conic(_) | Skeleton::Section(_) => out.resolved = false,
    }
}

fn search(
    out: &mut Out<'_>,
    m: &Model,
    measure: &Measure<'_>,
    within: f64,
    visit: impl FnMut(&mut Out<'_>, f64, f64) -> Option<f64>,
) {
    let r = out.rb;
    let f = |t: Interval| {
        let j = measure.at(&m.jets::<3>(Iv::of(t)));
        (j.c[1].to_interval(), (j.c[2] * Iv::pt(2.0)).to_interval())
    };
    // The surface points of a pair whose skeleton points are `g` apart are
    // at least `|g − r|` apart.
    let far = |t: Interval| {
        let g = measure.distance(measure.at(&m.jets::<2>(Iv::of(t))).c[0]);
        (g.lo() - r).max(r - g.hi()) >= within
    };
    let range = m.range();
    let cells: Vec<(f64, f64)> = m
        .pieces(range)
        .into_iter()
        .filter(|&(a, b)| !far(crate::numeric::ispan(a, b)))
        .collect();
    if cells.is_empty() {
        return;
    }
    let speed = m.speed().max(1e-300);
    let level = cells
        .iter()
        .all(|&(a, b)| f(crate::numeric::ispan(a, b)).0.contains_zero());
    if level && let Some(slope) = m.series(&|x| measure.at(x), true) {
        let flat = slope.mag();
        let size = m.eval(range.0).norm() + speed;
        if flat * (range.1 - range.0) <= LEVEL * size.max(1.0) {
            each_cell(out, range, speed, Cover::All, flat, visit);
            return;
        }
    }
    let found = cover_cells(&f, &far, cells, FLOOR / speed);
    each_cell(out, range, speed, found, 0.0, visit);
}
