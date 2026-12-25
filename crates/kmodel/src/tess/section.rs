//! Division of general intersection curves.
//!
//! The parameter of an [`SsiCurve`] runs unevenly along the curve, so its
//! edges are divided by *size*, not by parameter: the size of a piece is the
//! largest of its certified quantities relative to their limits, one at most
//! being admissible. Sizes of short pieces add up along the curve; the
//! number of segments is their sum rounded up, and the division points give
//! every segment the same share.
//!
//! # Bounds
//!
//! For a segment over parameters `s..t`, all from [`metric`], in interval
//! arithmetic over the whole piece:
//!
//! * **Chord.** The part of the curve across the chord direction `d`
//!   vanishes at both ends, so it is at most `(t-s)^2/8 max|P'' x d|`, and by
//!   continuity every chord point has a curve point straight across from it
//!   ([`metric::bend`]). The certified distances of the two mesh points from
//!   `P(s)` and `P(t)` are added: moving the ends of a segment by `e` moves
//!   its points by at most `e`.
//! * **Turning.** The total curvature `int |P' x P''|/|P'|^2 dt` bounds the
//!   angle between any two tangents. It is kept to a third of a turn even
//!   without an angle limit. By Fenchel's theorem a closed curve turns at
//!   least once in total, so a ring always has three segments.
//! * **Course.** The change of each periodic parameter of the two faces is
//!   certified along the piece ([`metric::turning`]), so that a chord never
//!   passes an axis on the other side than its curve.

use kcore::math::atan2;
use kgeom::vec::Vec3;

use super::edges::{Demand, EdgeError, HALVINGS, corner};
use super::surface::{WIDEST, angles_of};
use crate::brep::BrepSurface;
use crate::ssi::metric::{self, Angle};
use crate::ssi::{Prepared, SsiCurve};

/// Largest turn of the tangent and of each periodic parameter between
/// neighbouring samples, in radians.
const FLAT: f64 = 0.2;
/// Most samples of one edge.
const SAMPLES: usize = 1 << 14;
/// Pieces the sampling starts from.
const PIECES: u32 = 8;
/// Slack of the bend bounds relative to their limits.
const SLACK: f64 = 0.05;
/// Times the division points are moved before segments are halved.
const ROUNDS: u32 = 4;

/// An intersection curve ready for division over one edge.
#[derive(Debug, Clone)]
pub(super) struct Section {
    prep: Prepared,
    /// Parameter length of the edge.
    length: f64,
    /// Samples over the edge, ends included.
    dense: Vec<(f64, Vec3)>,
}

impl Section {
    /// `None` when the curve cannot be followed, as where a
    /// periodic parameter of a face is undefined on it.
    pub fn of(curve: &SsiCurve, range: (f64, f64), surfaces: &[&BrepSurface]) -> Option<Section> {
        let prep = curve.prepare();
        let angles: Vec<Angle> = surfaces
            .iter()
            .flat_map(|s| angles_of(s))
            .flatten()
            .collect();
        let at = |k: u32| {
            if k == PIECES {
                range.1
            } else {
                range.0 + (range.1 - range.0) * (f64::from(k) / f64::from(PIECES))
            }
        };
        let mut stack: Vec<(f64, f64)> = (0..PIECES).rev().map(|k| (at(k), at(k + 1))).collect();
        let mut dense = vec![(range.0, prep.eval(range.0))];
        while let Some((a, b)) = stack.pop() {
            // Cut what plainly turns too far before bounding anything.
            let (d, e) = (prep.derivs(a, 1).d[1], prep.derivs(b, 1).d[1]);
            let bent = atan2(d.cross(e).norm(), d.dot(e)) > FLAT;
            let slack = (f64::INFINITY, 0.25 * FLAT);
            let straight = !bent
                && metric::bend(&prep, (a, b), slack).is_some_and(|bend| bend.turning <= FLAT);
            let followed = straight
                && angles.iter().all(|angle| {
                    metric::turning(&prep, (a, b), *angle)
                        .is_some_and(|(change, most)| change.abs() <= FLAT && most <= 1.0)
                });
            if followed {
                dense.push((b, prep.eval(b)));
                continue;
            }
            let m = 0.5 * (a + b);
            if !(a < m && m < b) || dense.len() + stack.len() > SAMPLES {
                return None;
            }
            stack.push((m, b));
            stack.push((a, m));
        }
        Some(Section {
            prep,
            length: range.1 - range.0,
            dense,
        })
    }

    pub fn eval(&self, t: f64) -> Vec3 {
        self.prep.eval(t)
    }

    /// Parameter length of the edge, a ring's period.
    pub fn period(&self) -> f64 {
        self.length
    }

    /// The samples inside `s..t` and its two ends. On a ring the interval
    /// may run on into the next period.
    pub fn samples(&self, s: f64, t: f64) -> Vec<(f64, Vec3)> {
        let mut out = vec![(s, self.eval(s))];
        let next = self.dense.iter().map(|&(at, p)| (at + self.length, p));
        for (at, p) in self.dense.iter().copied().chain(next) {
            if at > out[out.len() - 1].0 && at < t {
                out.push((at, p));
            }
        }
        out.push((t, self.eval(t)));
        out
    }

    /// Division points between consecutive `nodes`, which are among them.
    pub fn divide(
        &self,
        nodes: &[f64],
        ends: Option<[Vec3; 2]>,
        demand: &Demand<'_>,
    ) -> Result<Vec<f64>, EdgeError> {
        let (first, last) = (nodes[0], nodes[nodes.len() - 1]);
        let [start, end] = ends.unwrap_or([self.eval(first); 2]);
        let line = Line {
            section: self,
            demand,
            first,
            last,
            start,
            end,
        };
        let mut parameters = vec![first];
        for pair in nodes.windows(2) {
            let least = if nodes.len() == 2 { demand.least } else { 1 };
            let taken = parameters.len();
            let inner = line.divide(pair[0], pair[1], least, taken)?;
            parameters.extend_from_slice(&inner[1..]);
        }
        Ok(parameters)
    }
}

/// An edge under division.
struct Line<'a> {
    section: &'a Section,
    demand: &'a Demand<'a>,
    first: f64,
    last: f64,
    /// Mesh points at the ends.
    start: Vec3,
    end: Vec3,
}

impl Line<'_> {
    /// The mesh point at parameter `t`.
    fn point(&self, t: f64) -> Vec3 {
        if t == self.first {
            self.start
        } else if t == self.last {
            self.end
        } else {
            self.section.eval(t)
        }
    }

    /// Certified size of the segment over `s..t`: admissible when at most
    /// one, infinite when nothing can be certified.
    fn size(&self, s: f64, t: f64) -> f64 {
        self.bounds(s, t).unwrap_or(f64::INFINITY)
    }

    /// Uncertified size of a short piece between two samples, from the
    /// curve's derivatives in its middle: where a division starts.
    fn estimate(&self, (s, a): (f64, Vec3), (t, b): (f64, Vec3)) -> f64 {
        let limits = self.demand.limits;
        let at = self.section.prep.derivs(0.5 * (s + t), 2).d;
        let (h, speed) = (t - s, at[1].norm());
        let bow = at[1].cross(at[2]).norm() / speed;
        let size = (0.125 * h * h * bow / limits.chord)
            .sqrt()
            .max(h * bow / speed / limits.angle.min(WIDEST));
        self.demand.charts.iter().fold(size, |size, chart| {
            let from = corner(chart, None, a);
            let to = corner(chart, Some(&from), b);
            size.max(chart.measure(&from, &to))
        })
    }

    fn bounds(&self, s: f64, t: f64) -> Option<f64> {
        let (prep, limits) = (&self.section.prep, self.demand.limits);
        let (a, b) = (self.point(s), self.point(t));
        let off = metric::point_distance(prep, s, a)?.max(metric::point_distance(prep, t, b)?);
        let room = limits.chord - off;
        if room <= 0.0 {
            return None;
        }
        let turn = limits.angle.min(WIDEST);
        let bend = metric::bend(prep, (s, t), (SLACK * room, SLACK * turn))?;
        let mut size = (bend.deviation / room)
            .sqrt()
            .max(bend.turning / turn)
            .max((b - a).norm() / limits.length);
        for chart in self.demand.charts {
            let from = corner(chart, None, a);
            let to = corner(chart, Some(&from), b);
            size = size.max(chart.measure(&from, &to));
            for (axis, angle) in chart.angles().into_iter().enumerate() {
                let Some(angle) = angle else { continue };
                let (change, _) = metric::turning(prep, (s, t), angle)?;
                if (to.uv[axis] - from.uv[axis] - change).abs() > 1.0 {
                    return None;
                }
            }
        }
        // Above the rounding of the quotients.
        size.is_finite().then_some(size * (1.0 + 1e-12))
    }

    fn sizes(&self, knots: &[f64]) -> Vec<f64> {
        knots.windows(2).map(|w| self.size(w[0], w[1])).collect()
    }

    /// Division points over `s..=t`, `taken` points being in use already.
    fn divide(&self, s: f64, t: f64, least: usize, taken: usize) -> Result<Vec<f64>, EdgeError> {
        let budget = self.demand.budget as f64 - taken as f64;
        let dense = self.section.samples(s, t);
        let mut knots: Vec<f64> = dense.iter().map(|x| x.0).collect();
        let mut sizes: Vec<f64> = dense
            .windows(2)
            .map(|w| self.estimate(w[0], w[1]))
            .collect();
        let mut least = least as f64;
        for round in 0..ROUNDS {
            let total: f64 = sizes.iter().sum();
            if !total.is_finite() {
                break;
            }
            // Ask for a little more each time the sizes do not even out.
            let need = (total * (1.0 + 1e-9 + 0.01 * f64::from(round))).ceil();
            let need = if round == 0 {
                need.max(least) * self.demand.boost
            } else {
                need.max(least)
            };
            if need > budget {
                return Err(EdgeError::Budget);
            }
            least = need;
            knots = spread(&knots, &sizes, need as usize);
            sizes = self.sizes(&knots);
            if sizes.iter().all(|size| *size <= 1.0) {
                return Ok(knots);
            }
        }
        self.halve(knots, sizes, budget)
    }

    /// Halve segments until each is admissible.
    fn halve(
        &self,
        mut knots: Vec<f64>,
        mut sizes: Vec<f64>,
        budget: f64,
    ) -> Result<Vec<f64>, EdgeError> {
        for _ in 0..HALVINGS {
            let mut next = (vec![knots[0]], Vec::with_capacity(sizes.len()));
            for (pair, &size) in knots.windows(2).zip(&sizes) {
                let (s, t) = (pair[0], pair[1]);
                if size <= 1.0 {
                    next.1.push(size);
                } else {
                    let m = 0.5 * (s + t);
                    if !(s < m && m < t) {
                        return Err(EdgeError::Unresolved);
                    }
                    next.0.push(m);
                    next.1.extend([self.size(s, m), self.size(m, t)]);
                }
                next.0.push(t);
            }
            (knots, sizes) = next;
            if sizes.iter().all(|size| *size <= 1.0) {
                return Ok(knots);
            }
            if knots.len() as f64 > budget {
                return Err(EdgeError::Budget);
            }
        }
        Err(EdgeError::Unresolved)
    }
}

/// `count` pieces of equal size over the span of `knots`, the size of each
/// knot interval being spread evenly over it.
fn spread(knots: &[f64], sizes: &[f64], count: usize) -> Vec<f64> {
    let (first, last) = (knots[0], knots[knots.len() - 1]);
    let total: f64 = sizes.iter().sum();
    let mut out = Vec::with_capacity(count + 1);
    out.push(first);
    let (mut index, mut before) = (0, 0.0);
    for k in 1..count {
        let goal = total * (k as f64 / count as f64);
        while index + 1 < sizes.len() && before + sizes[index] < goal {
            before += sizes[index];
            index += 1;
        }
        let part = if sizes[index] > 0.0 {
            ((goal - before) / sizes[index]).clamp(0.0, 1.0)
        } else {
            0.5
        };
        let at = knots[index] + (knots[index + 1] - knots[index]) * part;
        if at > out[out.len() - 1] && at < last {
            out.push(at);
        }
    }
    out.push(last);
    out
}
