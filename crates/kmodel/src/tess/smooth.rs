//! Splines, and any curve bounding a face on a spline, as edges to divide;
//! see [`super::course`].

use kgeom::vec::Vec3;

use super::course::{Course, between, follow};
use crate::freeform::arc::Arc;
use crate::freeform::ring;
use crate::numeric::{IVec3, isqrt};
use crate::ssi::metric::{self, Angle, Bend};
use crate::ssi::num::{Iv, JV, Jet, Num};

/// Parts of an arc its bend is bounded on.
const PARTS: u32 = 4;

/// A line, conic or spline ready for division over one edge.
#[derive(Debug, Clone)]
pub(super) struct Smooth {
    arc: Arc,
    /// Parameter length of the edge.
    length: f64,
    /// Samples over the edge, ends included.
    dense: Vec<(f64, Vec3)>,
}

impl Smooth {
    /// `None` when the curve cannot be followed or is of another class.
    pub fn of(arc: Arc, range: (f64, f64), angles: &[Angle]) -> Option<Smooth> {
        let (lo, hi) = range;
        let mut starts = vec![lo];
        match &arc {
            Arc::Spline(curve) => {
                let spans = curve.spans_from(range);
                starts.extend(spans.iter().map(|s| s.1).filter(|t| *t < hi));
            }
            Arc::Conic { .. } => {
                starts.extend((1..8_u32).map(|k| lo + (hi - lo) * f64::from(k) / 8.0));
            }
            Arc::Line { .. } => {}
            Arc::Section(_) => return None,
        }
        starts.push(hi);
        let mut smooth = Smooth {
            arc,
            length: hi - lo,
            dense: Vec::new(),
        };
        smooth.dense = follow(&smooth, &starts, angles)?;
        Some(smooth)
    }

    /// Parameter length of the edge, a ring's period.
    pub fn period(&self) -> f64 {
        self.length
    }

    /// Position and two derivatives over a parameter interval.
    fn over(&self, t: Iv) -> [[Iv; 3]; 3] {
        match &self.arc {
            Arc::Line { o, d } => [
                [0, 1, 2].map(|k| Iv::pt(o.to_array()[k]) + Iv::pt(d.to_array()[k]) * t),
                ring::point(*d),
                [Iv::ZERO; 3],
            ],
            Arc::Conic { o, x, y } => {
                let (s, c) = Jet::<Iv, 1>::cst(t).sincos();
                let (s, c) = (s.v(), c.v());
                let (o, x, y) = (ring::point(*o), ring::point(*x), ring::point(*y));
                let radius = [0, 1, 2].map(|k| x[k] * c + y[k] * s);
                [
                    [0, 1, 2].map(|k| o[k] + radius[k]),
                    [0, 1, 2].map(|k| y[k] * c - x[k] * s),
                    radius.map(|r| -r),
                ]
            }
            Arc::Spline(curve) => curve.enclose(t),
            Arc::Section(_) => [[Iv::WHOLE; 3]; 3],
        }
    }
}

impl metric::Trace for Smooth {
    fn admits(&self, t: f64) -> bool {
        t.is_finite()
    }

    fn point(&self, t: f64) -> Vec3 {
        self.arc.eval(t)
    }

    /// At most two derivatives are known.
    fn jets<const N: usize>(&self, t: Iv) -> JV<Iv, N> {
        let d = self.over(t);
        [0, 1, 2].map(|k| Jet {
            c: core::array::from_fn(|j| match j {
                0 | 1 => d[j][k],
                2 => d[2][k].scale(0.5),
                _ => Iv::WHOLE,
            }),
        })
    }
}

impl Course for Smooth {
    fn eval(&self, t: f64) -> Vec3 {
        self.arc.eval(t)
    }

    fn samples(&self, s: f64, t: f64) -> Vec<(f64, Vec3)> {
        between(self, &self.dense, self.length, (s, t))
    }

    fn derivs(&self, t: f64) -> [Vec3; 2] {
        match &self.arc {
            Arc::Spline(curve) => {
                let d = curve.eval_derivs(t, 2).d;
                [d[1], d[2]]
            }
            Arc::Conic { o, .. } => {
                let (p, d) = self.arc.eval_1(t);
                [d, *o - p]
            }
            _ => [self.arc.eval_1(t).1, Vec3::default()],
        }
    }

    fn offset(&self, t: f64, p: Vec3) -> Option<f64> {
        let d = self.over(Iv::pt(t))[0];
        let q = p.to_array();
        let square = (0..3).fold(Iv::ZERO, |sum, k| sum + (d[k] - Iv::pt(q[k])).sqr());
        let distance = Num::sqrt(square).hi();
        distance.is_finite().then_some(distance)
    }

    /// `h²/8 · max |P'' × d|` across the chord's direction `d`, and
    /// `∫ |P' × P''| / |P'|²`; see [`metric::bend`]. The widths of the
    /// enclosures shrink with the arc, so no slack is asked for.
    fn bend(&self, (s, t): (f64, f64), _: (f64, f64)) -> Option<Bend> {
        if matches!(self.arc, Arc::Line { .. }) {
            return Some(Bend {
                deviation: 0.0,
                turning: 0.0,
            });
        }
        let chord = IVec3::diff(self.arc.eval(t), self.arc.eval(s));
        let length = isqrt(chord.norm2());
        let chord = [chord.x, chord.y, chord.z].map(Iv::of);
        let directed = length.lo() > 1e-9 * (1.0 + self.arc.eval(s).norm());
        let h = (t - s).next_up();
        let (mut across, mut turning) = (0.0_f64, 0.0_f64);
        for k in 0..PARTS {
            let at = |k: u32| {
                if k == PARTS {
                    t
                } else {
                    s + (t - s) * f64::from(k) / f64::from(PARTS)
                }
            };
            let [_, first, second] = self.over(Iv::new(at(k), at(k + 1)));
            let bow = if directed {
                ring::norm(&ring::cross(&second, &chord)).div(Iv::of(length))
            } else {
                ring::norm(&second)
            };
            let square = ring::norm(&first).sqr();
            let rate = ring::norm(&ring::cross(&first, &second)).div(square);
            across = across.max(bow.hi());
            turning += rate.hi() * (at(k + 1) - at(k));
        }
        let guard = 1.0 + 1024.0 * f64::EPSILON;
        let bend = Bend {
            deviation: 0.125 * h * h * across * guard,
            turning: turning * guard,
        };
        (bend.deviation.is_finite() && bend.turning.is_finite()).then_some(bend)
    }

    fn turning(&self, range: (f64, f64), angle: Angle) -> Option<(f64, f64)> {
        metric::turning(self, range, angle)
    }
}
