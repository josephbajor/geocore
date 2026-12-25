//! Edge carriers of every class as piecewise analytic paths.

use std::sync::Arc as Shared;

use kgeom::curve::{Curve, Line};
use kgeom::vec::{Point3, Vec3};

use super::SplineCurve;
use super::ring::Ring;
use crate::brep::{BrepCurve, SplineTable};
use crate::ssi::Prepared;
use crate::ssi::num::{Iv, Jet};

/// A carrier curve prepared for enclosures.
#[derive(Debug, Clone)]
pub enum Arc {
    /// `o + t d`.
    Line {
        /// Origin.
        o: Point3,
        /// Direction.
        d: Vec3,
    },
    /// `o + x cos t + y sin t`.
    Conic {
        /// Centre.
        o: Point3,
        /// Vector at `t = 0`.
        x: Vec3,
        /// Vector at `t = π/2`.
        y: Vec3,
    },
    /// A spline.
    Spline(Shared<SplineCurve>),
    /// A general intersection curve of two analytic surfaces.
    Section(Box<Prepared>),
}

/// A parameter interval on which a carrier is one analytic function.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Span {
    /// Start.
    pub lo: f64,
    /// End.
    pub hi: f64,
    /// Polynomial piece of a spline.
    pub(super) piece: usize,
    /// Whole periods between the span and the piece.
    pub(super) turns: f64,
}

impl Arc {
    /// The path of a carrier; `None` for a dangling spline handle.
    pub fn of(curve: &BrepCurve, splines: &SplineTable) -> Option<Arc> {
        let conic = |f: &kgeom::frame::Frame, a: f64, b: f64| Arc::Conic {
            o: f.origin(),
            x: f.x() * a,
            y: f.y() * b,
        };
        Some(match curve {
            BrepCurve::Line(l) => Arc::line(l),
            BrepCurve::Circle(c) => conic(c.frame(), c.radius(), c.radius()),
            BrepCurve::Ellipse(e) => conic(e.frame(), e.major_radius(), e.minor_radius()),
            BrepCurve::Intersection(c) => Arc::Section(Box::new(c.prepare())),
            BrepCurve::Spline(handle) => Arc::Spline(splines.curve(*handle)?.clone()),
        })
    }

    fn line(l: &Line) -> Arc {
        Arc::Line {
            o: l.eval(0.0),
            d: l.dir(),
        }
    }

    /// Position.
    pub fn eval(&self, t: f64) -> Point3 {
        match self {
            Arc::Line { o, d } => *o + *d * t,
            Arc::Conic { o, x, y } => {
                let (s, c) = kcore::math::sincos(t);
                *o + *x * c + *y * s
            }
            Arc::Spline(curve) => curve.eval(t),
            Arc::Section(curve) => curve.eval(t),
        }
    }

    /// Position and first derivative.
    pub fn eval_1(&self, t: f64) -> (Point3, Vec3) {
        match self {
            Arc::Line { d, .. } => (self.eval(t), *d),
            Arc::Conic { x, y, .. } => {
                let (s, c) = kcore::math::sincos(t);
                (self.eval(t), *y * c - *x * s)
            }
            Arc::Spline(curve) => {
                let d = curve.eval_derivs(t, 1).d;
                (d[0], d[1])
            }
            Arc::Section(curve) => {
                let d = curve.derivs(t, 1).d;
                (d[0], d[1])
            }
        }
    }

    /// The analytic pieces of a range, in order.
    pub fn spans(&self, (lo, hi): (f64, f64)) -> Vec<Span> {
        match self {
            Arc::Spline(curve) => curve
                .spans((lo, hi))
                .into_iter()
                .map(|(lo, hi, piece, turns)| Span {
                    lo,
                    hi,
                    piece,
                    turns,
                })
                .collect(),
            _ => vec![Span {
                lo,
                hi,
                piece: 0,
                turns: 0.0,
            }],
        }
    }

    /// Taylor coefficients along `t`, which must stay in `span`.
    pub fn jet<const N: usize>(&self, span: &Span, t: Jet<Iv, N>) -> [Jet<Iv, N>; 3] {
        let along = |o: Vec3, terms: &[(Vec3, Jet<Iv, N>)]| {
            core::array::from_fn(|k| {
                terms
                    .iter()
                    .fold(Jet::of(Iv::pt(o.to_array()[k])), |acc, (v, f)| {
                        acc + f.times(Iv::pt(v.to_array()[k]))
                    })
            })
        };
        match self {
            Arc::Line { o, d } => along(*o, &[(*d, t)]),
            Arc::Conic { o, x, y } => {
                let (s, c) = t.sincos();
                along(*o, &[(*x, c), (*y, s)])
            }
            Arc::Spline(curve) => {
                let (lo, hi) = curve.domain();
                let shift = Iv::pt(span.turns) * (Iv::pt(hi) - Iv::pt(lo));
                curve.pieces()[span.piece].point(t.add_s(-shift))
            }
            Arc::Section(curve) => curve.point_t(t),
        }
    }

    /// Taylor coefficients in `x`, `t = m + (e − m) x`, for `x` in
    /// `[−1, 1]`.
    pub(crate) fn about<const N: usize>(
        &self,
        span: &Span,
        m: f64,
        e: f64,
        x: Jet<Iv, N>,
    ) -> [Jet<Iv, N>; 3] {
        if let Arc::Spline(curve) = self {
            let (lo, hi) = curve.domain();
            let shift = Iv::pt(span.turns) * (Iv::pt(hi) - Iv::pt(lo));
            return curve.pieces()[span.piece].about(Iv::pt(m) - shift, Iv::pt(e) - shift, x);
        }
        let t = x.mul_s(Iv::pt(e) - Iv::pt(m)).add_s(Iv::pt(m));
        self.jet(span, t)
    }

    /// Enclosure of position and derivative over an interval inside a span.
    pub fn over(&self, span: &Span, t: Iv) -> [[Iv; 3]; 2] {
        if let Arc::Spline(curve) = self {
            // Hulls of the Bernstein coefficients on the interval.
            let (lo, hi) = curve.domain();
            let shift = Iv::pt(span.turns) * (Iv::pt(hi) - Iv::pt(lo));
            let [p, d, _] = curve.pieces()[span.piece].over(t - shift);
            return [p, d];
        }
        let j = self.jet(span, Jet::<Iv, 2>::var(t));
        [j.map(|x| x.c[0]), j.map(|x| x.c[1])]
    }

    /// Box around a range of the curve.
    pub fn place(&self, range: (f64, f64)) -> [Iv; 3] {
        let mut out: Option<[Iv; 3]> = None;
        for span in self.spans(range) {
            let p = self.over(&span, Iv::new(span.lo, span.hi))[0];
            out = Some(out.map_or(p, |o| core::array::from_fn(|k| o[k].hull(p[k]))));
        }
        out.unwrap_or([Iv::WHOLE; 3])
    }

    /// Change of the angle of `p − o` from `x` towards `y` along a range,
    /// and a lower bound of the distance from the axis `o + ℝ (x × y)`.
    /// `None` when the curve comes too close to the axis to follow it.
    pub fn turning(&self, range: (f64, f64), o: Point3, x: Vec3, y: Vec3) -> Option<(f64, f64)> {
        const CELLS: usize = 1 << 14;
        let around = |range: (f64, f64)| -> [Iv; 2] {
            let p = self.place(range);
            [x, y].map(|axis| {
                (0..3).fold(Iv::ZERO, |s, k| {
                    s + (p[k] - Iv::pt(o.to_array()[k])) * Iv::pt(axis.to_array()[k])
                })
            })
        };
        let angle = |t: f64| {
            let d = self.eval(t) - o;
            kcore::math::atan2(d.dot(y), d.dot(x))
        };
        let (mut total, mut least) = (0.0, f64::INFINITY);
        let (mut stack, mut cells) = (vec![range], 0);
        while let Some((a, b)) = stack.pop() {
            cells += 1;
            let [u, v] = around((a, b));
            let away = (u.mig() * u.mig() + v.mig() * v.mig()).sqrt();
            if away > 0.0 && u.width().max(v.width()) < away {
                // The box is seen under less than a right angle.
                let turn = angle(b) - angle(a);
                let whole = (turn / core::f64::consts::TAU).round();
                total += turn - whole * core::f64::consts::TAU;
                least = least.min(away);
                continue;
            }
            let m = 0.5 * (a + b);
            if cells > CELLS || !(a < m && m < b) {
                return None;
            }
            stack.push((m, b));
            stack.push((a, m));
        }
        Some((total, least))
    }

    /// Upper bound of the speed over a range.
    pub fn speed(&self, range: (f64, f64)) -> f64 {
        const CELLS: usize = 8;
        let mut top = 0.0_f64;
        for span in self.spans(range) {
            let step = (span.hi - span.lo) / CELLS as f64;
            for k in 0..CELLS {
                let a = span.lo + step * k as f64;
                let b = if k + 1 == CELLS { span.hi } else { a + step };
                top = top.max(super::ring::norm(&self.over(&span, Iv::new(a, b))[1]).hi());
            }
        }
        top
    }
}
