//! Intersection-curve edges in the store.
//!
//! The store has no general procedural intersection node: its certified
//! intersection descriptors are per surface pair and per parametrization.
//! An edge on a [`BrepCurve::Intersection`] carrier is therefore stored as
//! a cubic B-spline, parametrized by the curve's own parameter, with one
//! cubic B-spline pcurve per use (dropped, as everywhere in this planner,
//! when another use of a periodic face has no exact pcurve). Each of the three is within [`ACCURACY`]
//! of the exact curve at every parameter (proven by interval Taylor jets,
//! [`crate::ssi::approx`]), a tenth of the session resolution, so the edge
//! is exact in the store's sense (it lies on both faces to resolution) and
//! carries no entity tolerance. The three share their enclosures of the
//! curve ([`SharedArcs`]). [`crate::extract`] recovers the exact curve
//! from the two face surfaces.
//!
//! The store's splines are not periodic, and a ring edge needs a periodic
//! carrier, so a ring on an intersection curve is stored as a closed edge
//! through one vertex ([`cut_rings`]); extraction removes that vertex.

use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;

use kgeom::curve2d::NurbsCurve2d;
use kgeom::frame::Frame;
use kgeom::nurbs::NurbsCurve;
use kgeom::vec::Point2;
use ktopo::geom::{Curve2dGeom, CurveGeom};

use super::pcurves::{self, Chart, Exact};
use crate::brep::{Brep, BrepCurve, BrepSurface, BrepVertex, EdgeIx, EdgeSpan, FaceIx, VertexIx};
use crate::check::FULL_TURN;
use crate::ssi::SsiCurve;
use crate::ssi::approx::{self, SharedCells};
use crate::ssi::metric::{Angle, turning};

/// Proven bound, in metres, on the distance of a stored spline (or a lifted
/// pcurve) from the exact curve at the same parameter.
pub(in crate::materialize) const ACCURACY: f64 = 1.0e-9;

/// Enclosures (a quarter kilobyte each) kept at a time.
const MAX_SHARED_CELLS: usize = 100_000;

/// Samples per period used to propose where a ring starts.
const START_SAMPLES: usize = 256;

fn neutral(chart: &Chart) -> BrepSurface {
    match *chart {
        Chart::Plane(s) => BrepSurface::Plane(s),
        Chart::Cylinder(s) => BrepSurface::Cylinder(s),
        Chart::Cone(s) => BrepSurface::Cone(s),
        Chart::Sphere(s) => BrepSurface::Sphere(s),
        Chart::Torus(s) => BrepSurface::Torus(s),
    }
}

/// Whether an edge span is the whole of its closed carrier.
fn closed(ends: Option<[VertexIx; 2]>) -> bool {
    ends.is_none_or(|[a, b]| a == b)
}

/// The curve enclosures the splines of one edge share, by edge: its carrier
/// and the pcurve of each of its uses bisect the same arc.
#[derive(Default)]
pub(in crate::materialize) struct SharedArcs(RefCell<HashMap<EdgeIx, Rc<SharedCells>>>);

impl SharedArcs {
    pub(in crate::materialize) fn of(&self, edge: EdgeIx, curve: &SsiCurve) -> Rc<SharedCells> {
        let mut arcs = self.0.borrow_mut();
        // Forgetting costs time only.
        if arcs.values().map(|arc| arc.len()).sum::<usize>() > MAX_SHARED_CELLS {
            arcs.clear();
        }
        let cells = || Rc::new(SharedCells::new(curve));
        Rc::clone(arcs.entry(edge).or_insert_with(cells))
    }

    /// Drop the enclosures of an edge whose last spline is made.
    pub(in crate::materialize) fn finish(&self, edge: EdgeIx) {
        self.0.borrow_mut().remove(&edge);
    }
}

/// The stored carrier of the arc over `range`; a closed edge (equal ends, or
/// none) closes exactly.
pub(in crate::materialize) fn carrier(
    curve: &SharedCells,
    range: (f64, f64),
    ends: Option<[VertexIx; 2]>,
) -> Result<CurveGeom, &'static str> {
    let spline = approx::cubic_spline_shared(curve, range.0, range.1, ACCURACY)
        .map_err(|_| "no spline of the intersection curve within the store's accuracy")?;
    if spline.error_bound.is_nan() || spline.error_bound > ACCURACY {
        return Err("no spline of the intersection curve within the store's accuracy");
    }
    // Interior knots of multiplicity 3 become 2: the pieces join with equal
    // tangents, so the pole at a joint lies on the line of its neighbours.
    let pieces = (spline.poles.len() - 1) / 3;
    let mut knots = vec![range.0; 4];
    let mut poles = vec![spline.poles[0]];
    for piece in 0..pieces {
        poles.extend_from_slice(&spline.poles[3 * piece + 1..3 * piece + 3]);
        let last = piece + 1 == pieces;
        let stop = if last {
            range.1
        } else {
            spline.knots[3 * piece + 4]
        };
        knots.extend(core::iter::repeat_n(stop, if last { 4 } else { 2 }));
    }
    poles.push(if closed(ends) {
        spline.poles[0]
    } else {
        spline.poles[3 * pieces]
    });
    NurbsCurve::new(3, knots, poles, None)
        .map(CurveGeom::Nurbs)
        .map_err(|_| "the intersection curve's spline is degenerate")
}

/// The pcurve of the arc over `range` on `chart`.
pub(super) fn pcurve(
    chart: &Chart,
    curve: &SharedCells,
    range: (f64, f64),
    ends: Option<[VertexIx; 2]>,
) -> Result<Exact, &'static str> {
    let image = approx::chart_spline_shared(curve, range.0, range.1, &neutral(chart), ACCURACY)
        .map_err(|_| "no spline image of the intersection curve in the surface chart")?;
    let mut poles: Vec<Point2> = image
        .poles
        .iter()
        .map(|p| Point2::new(p[0], p[1]))
        .collect();
    let mut turn = [0, 0];
    if closed(ends)
        && let [first, .., last] = poles.as_mut_slice()
    {
        // The image closes up to whole periods and rounding: make it exact.
        let whole = |delta: f64, period: Option<f64>| {
            period.map_or(0, |period| (delta / period).round() as i32)
        };
        let periods = chart.periods();
        turn = [
            whole(last.x - first.x, periods[0]),
            whole(last.y - first.y, periods[1]),
        ];
        *last = Point2::new(
            first.x + f64::from(turn[0]) * FULL_TURN,
            first.y + f64::from(turn[1]) * FULL_TURN,
        );
    }
    let curve = NurbsCurve2d::new(3, image.knots, poles, None)
        .map_err(|_| "the intersection curve's pcurve is degenerate")?;
    Ok(Exact {
        curve: Curve2dGeom::Nurbs(curve),
        map: (1.0, 0.0),
        turn,
    })
}

/// The angles of a chart's periodic directions.
fn angles(chart: &Chart) -> [Option<Angle>; 2] {
    let longitude = |f: &Frame| Angle::Longitude {
        o: f.origin(),
        x: f.x(),
        y: f.y(),
    };
    match chart {
        Chart::Plane(_) => [None, None],
        Chart::Cylinder(s) => [Some(longitude(s.frame())), None],
        Chart::Cone(s) => [Some(longitude(s.frame())), None],
        Chart::Sphere(s) => [Some(longitude(s.frame())), None],
        Chart::Torus(s) => [
            Some(longitude(s.frame())),
            Some(Angle::Tube {
                o: s.frame().origin(),
                z: s.frame().z(),
                major: s.major_radius(),
            }),
        ],
    }
}

/// `brep` with every ring on an intersection curve turned into a closed
/// edge through one new vertex; `None` when there is none.
///
/// A face whose loops wind around its surface is charted on one period that
/// starts where its rings start, so on such a face the rings are started at
/// a common angle: that of the first circle ring, else the one farthest from
/// the face's holes, else that of the first intersection ring. A ring is
/// moved once, for the first face that asks. The choice only places the
/// vertex; every start gives a valid edge.
pub(in crate::materialize) fn cut_rings(brep: &Brep) -> Option<Brep> {
    let ring_of = |edge: EdgeIx| -> Option<(&BrepCurve, bool)> {
        let record = brep.edges.get(edge.0)?;
        let curve = brep.curves.get(record.curve.0)?;
        matches!(record.span, EdgeSpan::Ring)
            .then_some((curve, matches!(curve, BrepCurve::Intersection(_))))
    };
    if !(0..brep.edges.len()).any(|e| ring_of(EdgeIx(e)).is_some_and(|(_, section)| section)) {
        return None;
    }
    let mut starts: Vec<Option<f64>> = vec![None; brep.edges.len()];
    for (index, face) in brep.faces.iter().enumerate() {
        let rings: Vec<(EdgeIx, &BrepCurve, bool)> = face
            .loops
            .iter()
            .flat_map(|loop_| &loop_.uses)
            .filter_map(|use_| ring_of(use_.edge).map(|(curve, is)| (use_.edge, curve, is)))
            .collect();
        if !rings.iter().any(|ring| ring.2) {
            continue;
        }
        // An unchartable face is refused, with its reason, by the planner.
        let Ok((chart, _)) = super::chart_of(brep, FaceIx(index)) else {
            continue;
        };
        for (k, angle) in angles(&chart).into_iter().enumerate() {
            let Some(angle) = angle else { continue };
            let mut reference = rings.iter().find_map(|(_, curve, section)| {
                let exact = (!section)
                    .then(|| pcurves::exact(&chart, curve, None, f64::INFINITY))
                    .flatten()?;
                (exact.turn[k] != 0)
                    .then(|| super::coordinate(exact.curve.as_curve().eval(exact.map.1), k))
            });
            reference = reference.or_else(|| clear_angle(brep, FaceIx(index), &chart, k));
            for (edge, curve, _) in &rings {
                let BrepCurve::Intersection(curve) = curve else {
                    continue;
                };
                let (Some(period), slot) = (curve.period(), &mut starts[edge.0]) else {
                    continue;
                };
                let winds = turning(&curve.prepare(), (0.0, period), angle)
                    .is_some_and(|(change, _)| change.abs() > 0.5 * FULL_TURN);
                if !winds {
                    continue;
                }
                let trace = Trace::of(curve, &chart, k, period);
                match (reference, *slot) {
                    (None, at) => {
                        let at = at.unwrap_or(0.0);
                        *slot = Some(at);
                        reference = Some(trace.at(at));
                    }
                    (Some(target), None) => *slot = Some(trace.start(target)),
                    (Some(_), Some(_)) => {}
                }
            }
        }
    }
    let mut out = brep.clone();
    for (index, start) in starts.into_iter().enumerate() {
        let Some((BrepCurve::Intersection(curve), _)) = ring_of(EdgeIx(index)) else {
            continue;
        };
        let (Some(period), start) = (curve.period(), start.unwrap_or(0.0)) else {
            continue;
        };
        let vertex = VertexIx(out.vertices.len());
        out.vertices.push(BrepVertex {
            point: curve.eval(start),
            source: None,
        });
        out.edges[index].span = EdgeSpan::Bounded {
            range: (start, start + period),
            vertices: [vertex; 2],
        };
    }
    Some(out)
}

/// The angle in direction `k` farthest from the loops that do not wind in
/// it; `None` when there is no such loop. On a sphere the opposite meridian
/// counts too: the store splits a polar cap there.
fn clear_angle(brep: &Brep, face: FaceIx, chart: &Chart, k: usize) -> Option<f64> {
    let mut holes: Vec<(f64, f64)> = Vec::new();
    for loop_ in &brep.faces.get(face.0)?.loops {
        let (mut last, mut first) = (None::<f64>, 0.0);
        let mut extent = (f64::INFINITY, f64::NEG_INFINITY);
        for use_ in &loop_.uses {
            let edge = brep.edges.get(use_.edge.0)?;
            let curve = brep.curves.get(edge.curve.0)?;
            let (lo, hi) = match edge.span {
                EdgeSpan::Bounded { range, .. } => range,
                EdgeSpan::Ring => (0.0, curve.period()?),
            };
            let section = match curve {
                BrepCurve::Intersection(curve) => Some(curve.prepare()),
                _ => None,
            };
            for step in 0..=64 {
                let f = f64::from(step) / 64.0;
                let f = if use_.sense.is_forward() { f } else { 1.0 - f };
                let t = lo + (hi - lo) * f;
                let point = section.as_ref().map_or_else(
                    || brep.curve_point(edge.curve, t),
                    |section| section.eval(t),
                );
                let angle = super::coordinate(chart.invert(point), k);
                let angle = match last {
                    None => {
                        first = angle;
                        angle
                    }
                    Some(last) => angle + FULL_TURN * ((last - angle) / FULL_TURN).round(),
                };
                last = Some(angle);
                extent = (extent.0.min(angle), extent.1.max(angle));
            }
        }
        if (last? - first).abs() < 0.5 * FULL_TURN {
            holes.push(extent);
        }
    }
    let mirror = matches!(chart, Chart::Sphere(_));
    let gap = |a: f64| {
        let clear = |a: f64| {
            holes
                .iter()
                .map(|&hole| super::circular_gap(a, hole, FULL_TURN))
                .fold(f64::INFINITY, f64::min)
        };
        if mirror {
            clear(a).min(clear(a + 0.5 * FULL_TURN))
        } else {
            clear(a)
        }
    };
    let mut best: Option<(f64, f64)> = None;
    if !holes.is_empty() {
        for step in 0..START_SAMPLES {
            let angle = FULL_TURN * step as f64 / START_SAMPLES as f64;
            let gap = gap(angle);
            if best.is_none_or(|(known, _)| gap > known + 1.0e-9) {
                best = Some((gap, angle));
            }
        }
    }
    best.map(|(_, angle)| angle)
}

/// One periodic chart coordinate along a winding closed curve.
struct Trace<'a> {
    curve: crate::ssi::Prepared,
    chart: &'a Chart,
    k: usize,
    period: f64,
}

impl<'a> Trace<'a> {
    fn of(curve: &SsiCurve, chart: &'a Chart, k: usize, period: f64) -> Self {
        Trace {
            curve: curve.prepare(),
            chart,
            k,
            period,
        }
    }

    /// Principal angle at `t`.
    fn at(&self, t: f64) -> f64 {
        super::coordinate(self.chart.invert(self.curve.eval(t)), self.k)
    }

    /// Signed principal difference of the angle at `t` from `target`.
    fn from(&self, target: f64, t: f64) -> f64 {
        let delta = self.at(t) - target;
        delta - FULL_TURN * (delta / FULL_TURN).round()
    }

    /// A parameter in `[0, P)` where the angle is `target`: of all of them,
    /// the one from which the curve strays least outside one period. (Any
    /// start is correct; this one lets the face declare its work box.)
    fn start(&self, target: f64) -> f64 {
        let step = self.period / START_SAMPLES as f64;
        let values: Vec<f64> = (0..=START_SAMPLES)
            .map(|i| self.from(target, step * i as f64))
            .collect();
        let mut best = (f64::INFINITY, 0.0);
        for i in 0..START_SAMPLES {
            let (a, b) = (values[i], values[i + 1]);
            // A sign change by continuity, not across the cut at ±π.
            if a * b > 0.0 || (a - b).abs() > 0.5 * FULL_TURN {
                continue;
            }
            let mut lifted = 0.0;
            let mut last = 0.0;
            let mut seen = (0.0_f64, 0.0_f64);
            for j in 1..=START_SAMPLES {
                let next = values[(i + j) % START_SAMPLES];
                let delta: f64 = next - last;
                lifted += delta - FULL_TURN * (delta / FULL_TURN).round();
                last = next;
                seen = (seen.0.min(lifted), seen.1.max(lifted));
            }
            let spread = seen.1 - seen.0;
            if spread < best.0 - 1.0e-9 {
                let (mut lo, mut hi) = (step * i as f64, step * (i + 1) as f64);
                for _ in 0..80 {
                    let mid = 0.5 * (lo + hi);
                    if (self.from(target, mid) < 0.0) == (a < 0.0) {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                best = (spread, 0.5 * (lo + hi));
            }
        }
        best.1
    }
}
