//! Edge polylines: every edge is divided once, finely enough for its own
//! curve and for both faces it bounds.
//!
//! # Chord bounds
//!
//! A straight segment of a line is exact. A circle segment turning `w` has
//! sagitta `2 r sin^2(w/4)`. On an ellipse with semi-axes `a >= b` the
//! chord's linear interpolation differs from the curve point of the same
//! parameter by at most `w^2/8 max|C''| <= a w^2/8`. Where a segment ends at
//! a vertex, the distance of the stored vertex from the curve is added.

use kcore::math::sincos;
use kgeom::vec::Vec3;

use super::surface::{Chart, Corner, Limits, TAU, arc_limit};
use crate::brep::{BrepCurve, BrepEdge, EdgeSpan};
use crate::geom::Fr;

/// Samples per turn of a conic when choosing charts and counts.
const DENSITY: f64 = 128.0;
/// Parameter distance within which two division points are one.
const SAME: f64 = 1.0e-12;
/// Halvings allowed when a uniform division is too coarse somewhere.
const HALVINGS: usize = 24;

/// A carrier curve in evaluated form.
#[derive(Debug, Clone, Copy)]
pub(super) enum Path {
    /// `o + d t`.
    Line { o: Vec3, d: Vec3 },
    /// `o + x cos t + y sin t`, `|x| = a >= |y| = b`.
    Conic {
        o: Vec3,
        x: Vec3,
        y: Vec3,
        a: f64,
        b: f64,
    },
}

impl Path {
    /// `None` for a general intersection curve, which is not divided yet.
    pub fn of(curve: &BrepCurve) -> Option<Path> {
        Some(match curve {
            BrepCurve::Line(line) => Path::Line {
                o: line.origin(),
                d: line.dir(),
            },
            BrepCurve::Circle(circle) => {
                Self::conic(&Fr::of(circle.frame()), circle.radius(), circle.radius())
            }
            BrepCurve::Ellipse(ellipse) => Self::conic(
                &Fr::of(ellipse.frame()),
                ellipse.major_radius(),
                ellipse.minor_radius(),
            ),
            BrepCurve::Intersection(_) => return None,
        })
    }

    fn conic(fr: &Fr, a: f64, b: f64) -> Path {
        Path::Conic {
            o: fr.o,
            x: fr.x * a,
            y: fr.y * b,
            a: a.max(b),
            b: a.min(b),
        }
    }

    pub fn eval(&self, t: f64) -> Vec3 {
        match *self {
            Path::Line { o, d } => o + d * t,
            Path::Conic { o, x, y, .. } => {
                let (s, c) = sincos(t);
                o + x * c + y * s
            }
        }
    }

    /// Segments needed over parameter length `w` by the curve alone.
    fn count(&self, w: f64, limits: &Limits) -> f64 {
        match *self {
            Path::Line { .. } => w / limits.length,
            Path::Conic { a, b, .. } => {
                let chord = 0.995 * limits.chord;
                let step = if a == b {
                    arc_limit(a, chord)
                } else {
                    (8.0 * chord / a).sqrt().min(TAU / 3.0)
                };
                w / step.min(limits.angle * (b / a)).min(limits.length / a)
            }
        }
    }

    /// Upper bound of the distance from the chord over parameters `s..t`
    /// to the curve.
    fn chord_bound(&self, s: f64, t: f64) -> f64 {
        let w = (t - s).abs();
        match *self {
            Path::Line { .. } => 0.0,
            Path::Conic { a, b, .. } if a == b => {
                let h = kcore::math::sin(0.25 * w);
                2.0 * a * h * h * (1.0 + 1e-12)
            }
            Path::Conic { a, .. } => a * w * w / 8.0 * (1.0 + 1e-12),
        }
    }

    /// Bound of the angle the tangent turns over parameter length `w`.
    fn turn_bound(&self, w: f64) -> f64 {
        match *self {
            Path::Line { .. } => 0.0,
            Path::Conic { a, b, .. } => w * (a / b),
        }
    }
}

/// Parameter interval of an edge; a full turn for a ring.
pub(super) fn span(edge: &BrepEdge) -> (f64, f64) {
    match edge.span {
        EdgeSpan::Bounded { range, .. } => range,
        EdgeSpan::Ring => (0.0, TAU),
    }
}

/// Even samples of `path` over `s..=t`, ends included.
pub(super) fn samples(path: &Path, s: f64, t: f64) -> Vec<(f64, Vec3)> {
    let n = match path {
        Path::Line { .. } => 2,
        Path::Conic { .. } => ((t - s) / TAU * DENSITY).ceil().clamp(8.0, DENSITY) as usize,
    };
    (0..=n)
        .map(|k| {
            let at = if k == n {
                t
            } else {
                s + (t - s) * (k as f64 / n as f64)
            };
            (at, path.eval(at))
        })
        .collect()
}

/// Why an edge has no polyline.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum EdgeError {
    /// More than the allowed number of points.
    Budget,
    /// A certified limit could not be met.
    Unresolved,
}

/// What an edge is divided for.
pub(super) struct Demand<'a> {
    pub charts: &'a [Chart],
    pub limits: &'a Limits,
    /// Fewest segments of a bounded edge.
    pub least: usize,
    /// Factor on the segment count.
    pub boost: f64,
    /// Most points allowed.
    pub budget: usize,
}

/// Parameters where the curve crosses a seam of `chart`.
fn crossings(path: &Path, dense: &[(f64, Vec3)], chart: &Chart, out: &mut Vec<f64>) {
    for axis in 0..2 {
        if chart.seams[axis].is_none() {
            continue;
        }
        let mut last = chart.param(dense[0].1);
        for pair in dense.windows(2) {
            let uv = chart.follow(last, chart.param(pair[1].1));
            let (k0, on0) = chart.sheet(axis, last[axis]);
            let (k1, on1) = chart.sheet(axis, uv[axis]);
            if on0 {
                out.push(pair[0].0);
            } else if !on1 && k0 != k1 {
                let (mut lo, mut hi) = (pair[0].0, pair[1].0);
                for _ in 0..80 {
                    let mid = 0.5 * (lo + hi);
                    if mid <= lo || mid >= hi {
                        break;
                    }
                    let at = chart.follow(last, chart.param(path.eval(mid)));
                    let (k, on) = chart.sheet(axis, at[axis]);
                    if on {
                        lo = mid;
                        break;
                    }
                    if k == k0 {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                out.push(lo);
            }
            last = uv;
        }
    }
}

/// Divide `edge`, whose stored end points are `ends`: its interior points
/// (all points, for a ring) in edge direction.
pub(super) fn divide(
    edge: &BrepEdge,
    path: &Path,
    ends: Option<[Vec3; 2]>,
    demand: &Demand<'_>,
) -> Result<Vec<Vec3>, EdgeError> {
    let (t0, t1) = span(edge);
    let dense = samples(path, t0, t1);
    let mut cuts = Vec::new();
    for chart in demand.charts {
        crossings(path, &dense, chart, &mut cuts);
    }
    cuts.sort_by(f64::total_cmp);
    let ring = ends.is_none();
    let mut nodes = Vec::with_capacity(cuts.len() + 2);
    if ring && !cuts.is_empty() {
        // Start a ring at a seam, so that the seam adds no point.
        nodes.extend(cuts.iter().copied());
        nodes.push(cuts[0] + TAU);
    } else {
        nodes.push(t0);
        nodes.extend(
            cuts.iter()
                .copied()
                .filter(|t| *t > t0 + SAME && *t < t1 - SAME),
        );
        nodes.push(t1);
    }
    let end = nodes[nodes.len() - 1];
    nodes.dedup_by(|later, kept| *later - *kept <= SAME);
    if let Some(last) = nodes.last_mut() {
        *last = end;
    }

    let mut parameters = vec![nodes[0]];
    for pair in nodes.windows(2) {
        let (s, t) = (pair[0], pair[1]);
        let mut need = path.count(t - s, demand.limits);
        let dense = samples(path, s, t);
        for chart in demand.charts {
            let mut last = corner(chart, None, dense[0].1);
            let mut total = 0.0;
            for (_, p) in &dense[1..] {
                let here = corner(chart, Some(&last), *p);
                total += chart.measure(&last, &here);
                last = here;
            }
            need = need.max(total);
        }
        let least = if nodes.len() == 2 { demand.least } else { 1 };
        let need = ((need * (1.0 + 1e-9)).ceil().max(least as f64) * demand.boost).max(1.0);
        // Negated so that an undefined count is refused too.
        let fits = need + parameters.len() as f64 <= demand.budget as f64;
        if !fits {
            return Err(EdgeError::Budget);
        }
        let n = need as usize;
        for k in 1..=n {
            let at = if k == n {
                t
            } else {
                s + (t - s) * (k as f64 / n as f64)
            };
            parameters.push(at);
        }
    }
    let parameters = refine(path, ends, parameters, demand)?;
    let inner = if ring {
        &parameters[..parameters.len() - 1]
    } else {
        &parameters[1..parameters.len() - 1]
    };
    Ok(inner.iter().map(|t| path.eval(*t)).collect())
}

fn corner(chart: &Chart, from: Option<&Corner>, p: Vec3) -> Corner {
    let uv = chart.param(p);
    Corner {
        p,
        uv: from.map_or(uv, |from| chart.follow(from.uv, uv)),
    }
}

/// Halve segments until each meets the limits of the curve and the faces.
fn refine(
    path: &Path,
    ends: Option<[Vec3; 2]>,
    mut parameters: Vec<f64>,
    demand: &Demand<'_>,
) -> Result<Vec<f64>, EdgeError> {
    let limits = demand.limits;
    for _ in 0..HALVINGS {
        let last = parameters.len() - 1;
        let mut out = Vec::with_capacity(parameters.len());
        out.push(parameters[0]);
        let mut changed = false;
        for (k, pair) in parameters.windows(2).enumerate() {
            let (s, t) = (pair[0], pair[1]);
            let (mut a, mut b) = (path.eval(s), path.eval(t));
            let mut off: f64 = 0.0;
            if let Some([start, end]) = ends {
                if k == 0 {
                    off = (a - start).norm();
                    a = start;
                }
                if k + 1 == last {
                    off = off.max((b - end).norm());
                    b = end;
                }
            }
            if off > limits.chord {
                return Err(EdgeError::Unresolved);
            }
            let fine = path.chord_bound(s, t) + off <= limits.chord
                && path.turn_bound(t - s) <= limits.angle
                && (b - a).norm() <= limits.length
                && demand.charts.iter().all(|chart| {
                    let a = corner(chart, None, a);
                    let b = corner(chart, Some(&a), b);
                    chart.measure(&a, &b) <= 1.0
                });
            if !fine {
                out.push(0.5 * (s + t));
                changed = true;
            }
            out.push(t);
        }
        parameters = out;
        if !changed {
            return Ok(parameters);
        }
        if parameters.len() > demand.budget {
            return Err(EdgeError::Budget);
        }
    }
    Err(EdgeError::Unresolved)
}
