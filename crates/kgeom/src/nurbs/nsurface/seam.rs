//! Geometric periodicity across a clamped seam.

use super::NurbsSurface;
use crate::surface::Dir;
use crate::vec::{Point3, Vec3};
use kcore::error::{Error, Result};
use kcore::interval::Interval;

/// A homogeneous row about a centre, enclosed.
type Row = [Interval; 4];

fn zip(a: &Row, b: &Row, f: impl Fn(Interval, Interval) -> Interval) -> Row {
    core::array::from_fn(|k| f(a[k], b[k]))
}

fn magnitude(x: Interval) -> f64 {
    x.lo().abs().max(x.hi().abs())
}

impl NurbsSurface {
    /// Certify selected clamped directions as periodic by their geometry.
    ///
    /// [`NurbsSurface::with_certified_periodicity`] compares homogeneous
    /// derivatives, which differ across the seam of a rational full turn
    /// although the surface is smooth there. This certificate allows for the
    /// freedom of homogeneous coordinates: with `X` the homogeneous
    /// boundary row, it finds constants `α > 0` and `β` such that
    /// `X′(start) = α X′(end) + β X` along the whole seam. The term in `β`
    /// has no effect on the surface, so the derivatives across the seam are
    /// `S′(start) = α S′(end)`: one tangent plane, and the same derivative
    /// when `α` is one, as on a turn with equal knot spans.
    ///
    /// The residual is enclosed in interval arithmetic and bounded over the
    /// seam with the least weight. Accepted seams close in position within
    /// `linear_tolerance`, with equal weights, and in the derivative within
    /// `linear_tolerance` per width of the knot domain. The condition is
    /// sufficient: a seam whose `α` would have to vary along it is refused.
    pub fn with_certified_geometric_periodicity(
        mut self,
        periodic: [bool; 2],
        linear_tolerance: f64,
    ) -> Result<NurbsSurface> {
        if !linear_tolerance.is_finite() || linear_tolerance < 0.0 {
            return Err(Error::InvalidGeometry {
                reason: "periodic NURBS seam tolerance must be finite and nonnegative",
            });
        }
        for (axis, dir) in [Dir::U, Dir::V].into_iter().enumerate() {
            if periodic[axis] {
                self.certify_geometric_seam(dir, linear_tolerance)?;
                self.periodicity[axis] = Some(self.knots(dir).domain().width());
            }
        }
        Ok(self)
    }

    fn certify_geometric_seam(&self, dir: Dir, tolerance: f64) -> Result<()> {
        const OPEN: Error = Error::InvalidGeometry {
            reason: "NURBS seam is not certified to close with one tangent plane",
        };
        let knots = self.knots(dir);
        let (degree, count) = (knots.degree(), knots.control_count());
        let raw = knots.as_slice();
        if !knots.is_clamped() || degree == 0 || count < 3 {
            return Err(OPEN);
        }
        let (nu, nv) = self.net_size();
        let across = if dir == Dir::U { nv } else { nu };
        let index = |along: usize, seam: usize| match dir {
            Dir::U => along * nv + seam,
            Dir::V => seam * nv + along,
        };
        let weight = |i: usize| self.weights.as_ref().map_or(1.0, |w| w[i]);
        // About the middle of the seam the products of position and weight
        // error stay small.
        let boundary = || (0..across).map(|j| self.points[index(0, j)]);
        let centre: Point3 =
            boundary().fold(Vec3::new(0.0, 0.0, 0.0), |s, p| s + p) * (1.0 / across as f64);
        let row = |i: usize| -> Row {
            let w = Interval::point(weight(i));
            let (p, c) = (self.points[i].to_array(), centre.to_array());
            core::array::from_fn(|k| {
                if k < 3 {
                    (Interval::point(p[k]) - Interval::point(c[k])) * w
                } else {
                    w
                }
            })
        };
        let rate = |from: f64, to: f64| {
            Interval::point(degree as f64)
                .checked_div(Interval::point(to) - Interval::point(from))
                .ok_or(OPEN)
        };
        let first = rate(raw[degree], raw[degree + 1])?;
        let last = rate(raw[count - 1], raw[count])?;
        let mut rows: Vec<[Row; 3]> = Vec::with_capacity(across);
        let (mut reach, mut least) = (0.0_f64, f64::INFINITY);
        for j in 0..across {
            let (start, end) = (index(0, j), index(count - 1, j));
            if weight(start) != weight(end)
                || !within(self.points[start].dist(self.points[end]), tolerance)
            {
                return Err(OPEN);
            }
            least = least.min(weight(start));
            let [x, next, before] = [start, index(1, j), index(count - 2, j)].map(row);
            // The homogeneous end row, taken as the start row, moves the
            // derivative by no more than the closure does; use its own.
            let tail = row(end);
            let off = (self.points[start] - centre).to_array();
            reach = off.iter().fold(reach, |m, x| m.max(x.abs()));
            rows.push([
                x,
                zip(&next, &x, |a, b| (a - b) * first),
                zip(&tail, &before, |a, b| (a - b) * last),
            ]);
        }
        // Least squares for (α, β) on midpoints; any values will do for the
        // certificate.
        let middle = |x: Interval| 0.5 * (x.lo() + x.hi());
        let (mut m, mut r) = ([[0.0; 2]; 2], [0.0; 2]);
        for [x, after, before] in &rows {
            for k in 0..4 {
                let (a, b, y) = (middle(before[k]), middle(x[k]), middle(after[k]));
                m[0][0] += a * a;
                m[0][1] += a * b;
                m[1][1] += b * b;
                r[0] += a * y;
                r[1] += b * y;
            }
        }
        let det = m[0][0] * m[1][1] - m[0][1] * m[0][1];
        if within(det, 1e-24 * m[0][0] * m[1][1]) || det.is_nan() {
            return Err(OPEN);
        }
        let alpha = (r[0] * m[1][1] - r[1] * m[0][1]) / det;
        let beta = (r[1] * m[0][0] - r[0] * m[0][1]) / det;
        // Equal spans mean equal derivatives; do not let rounding hide it.
        let alpha = if (alpha - 1.0).abs() < 1e-12 {
            1.0
        } else {
            alpha
        };
        if !(alpha > 0.0 && alpha.is_finite() && beta.is_finite()) {
            return Err(OPEN);
        }
        let (alpha, beta) = (Interval::point(alpha), Interval::point(beta));
        let mut worst = 0.0_f64;
        for [x, after, before] in &rows {
            let miss = zip(
                after,
                &zip(before, x, |d, x| alpha * d + beta * x),
                |a, b| a - b,
            );
            // |S′₊ − α S′₋| ≤ (|e| + |S| |e_w|) / W along the seam.
            let space = (0..3).fold(0.0, |s, k| s + magnitude(miss[k]));
            worst = worst.max(space + 3.0 * reach * magnitude(miss[3]));
        }
        let width = knots.domain().width();
        // S′ = (X′ − W′ S) / W: the closure gap enters with α W′(end) / W.
        let slope = (rows.iter()).fold(0.0_f64, |s, r| s.max(magnitude(alpha * r[2][3])));
        let gap = (0..across).fold(0.0_f64, |g, j| {
            g.max(self.points[index(0, j)].dist(self.points[index(count - 1, j)]))
        });
        let bound = (worst + slope * gap) / least * (1.0 + 1e-12);
        if bound * width <= tolerance {
            Ok(())
        } else {
            Err(OPEN)
        }
    }
}

/// At most the limit, and a number.
fn within(value: f64, limit: f64) -> bool {
    value <= limit
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::nurbs::{NurbsCurve, Piecewise, Quadratic};
    use crate::param::ParamRange;
    use crate::surface::Surface;

    /// Nine-point ellipse in the plane `z = 0` as `(point, weight)`, with
    /// quarter spans of the given widths.
    fn ellipse(a: f64, b: f64, widths: [f64; 4]) -> (Vec<f64>, Vec<(Point3, f64)>) {
        let w = 0.5_f64.sqrt();
        let corner = [
            (1., 0.),
            (1., 1.),
            (0., 1.),
            (-1., 1.),
            (-1., 0.),
            (-1., -1.),
            (0., -1.),
            (1., -1.),
            (1., 0.),
        ];
        let rows = (corner.iter().enumerate())
            .map(|(i, &(x, y))| {
                (
                    Point3::new(a * x, b * y, 0.0),
                    if i % 2 == 0 { 1.0 } else { w },
                )
            })
            .collect();
        let mut knots = vec![0.0; 3];
        let mut t = 0.0;
        for h in &widths[..3] {
            t += h;
            knots.extend([t; 2]);
        }
        knots.extend([t + widths[3]; 3]);
        (knots, rows)
    }

    /// The conic swept along a rational meridian `(scale, height, weight)`.
    fn turned(knots: &[f64], rows: &[(Point3, f64)], shift: Vec3) -> NurbsSurface {
        let meridian = [(2.0, -1.0, 1.0), (3.0, 0.5, 0.7), (1.0, 2.0, 1.4)];
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for (p, w) in rows {
            for (scale, height, v) in meridian {
                points.push(*p * scale + Vec3::new(0.0, 0.0, height) + shift);
                weights.push(w * v);
            }
        }
        let v = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        NurbsSurface::new(2, 2, knots.to_vec(), v, points, Some(weights)).unwrap()
    }

    #[test]
    fn rational_turns_are_periodic_by_their_geometry() {
        for (a, b) in [(1.0, 1.0), (2.0, 0.7)] {
            for shift in [Vec3::new(0.0, 0.0, 0.0), Vec3::new(3e3, -4e3, 1e3)] {
                let (knots, rows) = ellipse(a, b, [0.25; 4]);
                let s = turned(&knots, &rows, shift);
                assert!(
                    s.clone()
                        .with_certified_periodicity([true, false], 1e-8)
                        .is_err()
                );
                let s = s
                    .with_certified_geometric_periodicity([true, false], 1e-8)
                    .unwrap();
                assert_eq!(s.periodicity(), [Some(1.0), None]);
                for v in [0.0, 0.3, 0.9] {
                    // Position and derivative against the closed form at
                    // the seam and across it: the speed there is 4 · √2 b
                    // times the scale.
                    let (x, y) = (
                        s.eval_derivs([0.0, v], 1),
                        s.eval_derivs([1.0 - 1e-13, v], 1),
                    );
                    assert!((x.du - y.du).norm() < 1e-7 * (1.0 + shift.norm()));
                    let scale = (x.p.x - shift.x) / a;
                    assert!((x.du.y - 4.0 * 2.0_f64.sqrt() * b * scale).abs() < 1e-7);
                    assert!((s.eval([1.2, v]) - s.eval([0.2, v])).norm() < 1e-11);
                }
            }
        }
    }

    /// Unequal spans and another weight function: one tangent plane with
    /// derivatives of a fixed ratio.
    #[test]
    fn a_seam_may_change_the_speed() {
        let (knots, rows) = ellipse(1.5, 1.0, [0.1, 0.3, 0.4, 0.2]);
        let s = turned(&knots, &rows, Vec3::new(0.0, 0.0, 0.0));
        let s = s
            .with_certified_geometric_periodicity([true, false], 1e-8)
            .unwrap();
        for v in [0.0, 0.5, 1.0] {
            let (x, y) = (
                s.eval_derivs([0.0, v], 1).du,
                s.eval_derivs([1.0 - 1e-13, v], 1).du,
            );
            assert!((x - y * 2.0).norm() < 1e-9 * x.norm());
        }
    }

    #[test]
    fn a_scaled_weight_function_does_not_matter() {
        // The circle times a positive function with unequal end slopes.
        let (knots, rows) = ellipse(1.0, 1.0, [0.25; 4]);
        let (points, weights) = rows.into_iter().unzip();
        let circle = NurbsCurve::new(2, knots, points, Some(weights)).unwrap();
        let factor = Quadratic::positive([1.0, 1.0], [0.8, 0.5]).unwrap();
        let c = Piecewise::of(&circle)
            .unwrap()
            .times(&factor)
            .curve()
            .unwrap();
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for (p, w) in c.points().iter().zip(c.weights().unwrap()) {
            points.extend([*p, *p + Vec3::new(0.0, 0.0, 2.0)]);
            weights.extend([*w; 2]);
        }
        let last = points.len() - 2;
        for k in 0..2 {
            points[last + k] = points[k];
            weights[last + k] = weights[k];
        }
        let v = vec![0.0, 0.0, 1.0, 1.0];
        let knots = c.knots().as_slice().to_vec();
        let s = NurbsSurface::new(c.degree(), 1, knots, v, points, Some(weights)).unwrap();
        assert!(
            s.clone()
                .with_certified_periodicity([true, false], 1e-8)
                .is_err()
        );
        assert!(
            s.with_certified_geometric_periodicity([true, false], 1e-8)
                .is_ok()
        );
    }

    #[test]
    fn corners_and_gaps_are_not_periodic() {
        let (knots, rows) = ellipse(1.0, 1.0, [0.25; 4]);
        let refused = |rows: &[(Point3, f64)]| {
            turned(&knots, rows, Vec3::new(0.0, 0.0, 0.0))
                .with_certified_geometric_periodicity([true, false], 1e-8)
                .is_err()
        };
        assert!(!refused(&rows));
        // A corner of a microradian, and one of a right angle.
        for (x, y) in [(1e-6, 0.0), (1.0, 0.0)] {
            let mut bent = rows.clone();
            bent[7].0 += Vec3::new(x, y, 0.0);
            assert!(refused(&bent));
        }
        let mut open = rows.clone();
        open[8].0 += Vec3::new(0.0, 1e-7, 0.0);
        assert!(refused(&open));
        // Half a turn does not close at all.
        let s = turned(&knots, &rows, Vec3::new(0.0, 0.0, 0.0));
        let half = s
            .restricted_to([ParamRange::new(0.0, 0.5), ParamRange::new(0.0, 1.0)])
            .unwrap();
        assert!(
            half.with_certified_geometric_periodicity([true, false], 1e-8)
                .is_err()
        );
    }
}
