//! Planning faces on cones, spheres, and tori, and faces that use ellipses
//! or intersection curves.
//!
//! Every fin gets the exact pcurve of its carrier when one exists
//! ([`pcurves`]), and on an intersection curve a spline within a proven
//! bound of it ([`section`]); on a periodic surface a face with any fin lacking one is
//! lowered entirely without pcurves (the store then inverts the surface;
//! the tessellator refuses mixed periodic loops). On a plane only the
//! ellipse fins lack a pcurve.
//!
//! Each loop is chained use by use with whole-period chart shifts in every
//! periodic direction, which yields its winding. With `σ = ±1` the face
//! sense, the sense-normalized windings must form one of the layouts the
//! store charts and tessellates:
//!
//! * no winding loop: one counterclockwise outer loop, clockwise holes;
//! * a band: one loop winding `+1` and one `-1` in the same periodic
//!   direction, in the order the sense requires (the `+1` loop below the
//!   `-1` loop for `u`; to its right for `v`), with non-winding holes. The
//!   order is read from both extremes of each loop across the band, so
//!   winding loops whose ranges overlap (oblique ellipses on a cone) are
//!   ordered too, and contradictory extremes are refused;
//! * on a sphere, a cap: one winding loop around the pole in the face, with
//!   non-winding holes;
//! * on a torus, a pierced face: only clockwise holes, no outer loop (the
//!   torus minus discs), with full windows in both directions.
//!
//! Anything else is refused with [`MaterializeError::ChartLayout`], as is a
//! band whose loops contradict the face sense. In a winding direction the
//! face domain is one full period `[a, a + P]`; `a` is chosen so that no
//! bounded use or hole straddles it (and, for a cap, so that the opposite
//! meridian `a + π` also avoids the holes, which is where the tessellator
//! splits a cap), or is where the
//! first winding ring starts, as a ring's image is fixed by its carrier.
//! When some use leaves the window, a second ring starting elsewhere for
//! one, the face declares no domain, as the plane/cylinder planner does. Other directions get the padded box of the aligned loops.

use std::sync::Arc as Shared;

use kgeom::curve::{Circle, Curve};
use kgeom::curve2d::Line2d;
use kgeom::param::ParamRange;
use kgeom::surface::{Cone, Sphere};
use kgeom::vec::{Point2, Vec2};
use ktopo::entity::{FaceDomain, PcurveChart, Sense};
use ktopo::geom::Curve2dGeom;

use super::MaterializeError;
use super::charts::{FacePlan, FinPlan, decorrelate_circles};
use crate::brep::{Brep, BrepCurve, BrepSurface, EdgeIx, EdgeSpan, FaceIx};
use crate::check::{FULL_TURN, eval_curve};
use crate::freeform::SplineCurve;

pub(super) mod pcurves;
pub(super) mod section;
mod sphere_frame;

use pcurves::{Chart, Exact};

/// Whether `face` is planned here rather than by the plane/cylinder planner.
pub(super) fn applies(brep: &Brep, face: FaceIx) -> bool {
    let Some(record) = brep.faces.get(face.0) else {
        return false;
    };
    let curved = matches!(
        brep.surfaces.get(record.surface.0),
        Some(BrepSurface::Cone(_) | BrepSurface::Sphere(_) | BrepSurface::Torus(_))
    );
    curved
        || record.loops.iter().flat_map(|l| &l.uses).any(|use_| {
            brep.edges
                .get(use_.edge.0)
                .and_then(|edge| brep.curves.get(edge.curve.0))
                .is_some_and(|curve| {
                    matches!(
                        curve,
                        BrepCurve::Ellipse(_) | BrepCurve::Intersection(_) | BrepCurve::Spline(_)
                    )
                })
                || closed_edge(brep, use_.edge)
        })
}

/// Whether an edge runs from one vertex back to it, as cut rings do.
fn closed_edge(brep: &Brep, edge: EdgeIx) -> bool {
    let span = brep.edges.get(edge.0).map(|edge| edge.span);
    matches!(span, Some(EdgeSpan::Bounded { vertices: [a, b], .. }) if a == b)
}

fn layout(face: FaceIx, reason: &'static str) -> MaterializeError {
    MaterializeError::ChartLayout { face, reason }
}

fn geometry(face: FaceIx, edge: Option<EdgeIx>, reason: &'static str) -> MaterializeError {
    MaterializeError::Geometry { face, edge, reason }
}

/// One use being planned.
struct Piece {
    edge: EdgeIx,
    sense: Sense,
    curve: BrepCurve,
    /// The spline behind a spline carrier.
    spline: Option<Shared<SplineCurve>>,
    ring: bool,
    /// A bounded edge through one vertex: the whole of a closed carrier.
    closed: bool,
    /// Edge parameter window (a ring's chosen full period).
    range: (f64, f64),
    exact: Option<Exact>,
    /// UV samples in traversal order on the current chart shift.
    samples: Vec<Point2>,
    shift: [i32; 2],
}

impl Piece {
    fn start(&self) -> Point2 {
        self.samples
            .first()
            .copied()
            .unwrap_or(Point2::new(0.0, 0.0))
    }

    fn end(&self) -> Point2 {
        self.samples
            .last()
            .copied()
            .unwrap_or(Point2::new(0.0, 0.0))
    }

    fn extent(&self, k: usize) -> (f64, f64) {
        self.samples
            .iter()
            .map(|p| coordinate(*p, k))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                (lo.min(x), hi.max(x))
            })
    }

    fn move_by(&mut self, k: usize, turns: i32, period: f64) {
        if turns == 0 {
            return;
        }
        self.shift[k] = self.shift[k].saturating_add(turns);
        let delta = f64::from(turns) * period;
        for sample in &mut self.samples {
            if k == 0 {
                sample.x += delta;
            } else {
                sample.y += delta;
            }
        }
    }
}

fn coordinate(point: Point2, k: usize) -> f64 {
    if k == 0 { point.x } else { point.y }
}

fn turns_between(target: f64, value: f64, period: f64) -> Option<i32> {
    let turns = ((target - value) / period).round();
    (turns.is_finite() && turns.abs() < f64::from(i32::MAX / 2)).then_some(turns as i32)
}

/// UV samples of a piece on `chart`, continuous, in traversal order.
fn sample(piece: &mut Piece, chart: &Chart) {
    let periods = chart.periods();
    let (lo, hi) = piece.range;
    let count = match piece.curve {
        BrepCurve::Line(_) => 16,
        BrepCurve::Spline(_) => (piece.spline.as_ref())
            .map_or(16, |spline| 16 * spline.spans((lo, hi)).len())
            .clamp(16, 4096),
        _ => ((48.0 * (hi - lo) / FULL_TURN).ceil() as usize).clamp(16, 4096),
    };
    let mut samples: Vec<Point2> = Vec::with_capacity(count + 1);
    for step in 0..=count {
        let t = lo + (hi - lo) * step as f64 / count as f64;
        let mut uv = match &piece.exact {
            Some(exact) => exact.curve.as_curve().eval(exact.map.0 * t + exact.map.1),
            None => chart.invert(match &piece.spline {
                Some(spline) => spline.eval(t),
                None => eval_curve(&piece.curve, t),
            }),
        };
        if let Some(previous) = samples.last() {
            for (k, period) in periods.iter().enumerate() {
                let Some(period) = period else { continue };
                let turns = ((coordinate(*previous, k) - coordinate(uv, k)) / period).round();
                if k == 0 {
                    uv.x += turns * period;
                } else {
                    uv.y += turns * period;
                }
            }
        }
        samples.push(uv);
    }
    if piece.sense == Sense::Reversed {
        samples.reverse();
    }
    let shift = piece.shift;
    piece.samples = samples;
    piece.shift = [0, 0];
    for (k, period) in periods.iter().enumerate() {
        if let Some(period) = period {
            piece.move_by(k, shift[k], *period);
        }
    }
}

/// The store chart of the face's surface (re-framed where the neutral
/// frame carries no topology), and whether a sphere face contains a pole.
fn chart_of(brep: &Brep, face: FaceIx) -> Result<(Chart, bool), MaterializeError> {
    let record = &brep.faces[face.0];
    let surface = brep.surfaces[record.surface.0];
    Ok(match surface {
        BrepSurface::Plane(plane) => (Chart::Plane(plane), false),
        BrepSurface::Cylinder(cylinder) => (Chart::Cylinder(cylinder), false),
        BrepSurface::Cone(cone) => (Chart::Cone(upper_nappe(brep, face, cone)?), false),
        BrepSurface::Torus(torus) => (Chart::Torus(torus), false),
        BrepSurface::Spline(_) => return Err(layout(face, "spline surface")),
        BrepSurface::Sphere(sphere) if record.loops.is_empty() => (Chart::Sphere(sphere), false),
        BrepSurface::Sphere(sphere) => {
            let (frame, pole) = sphere_frame::choose(brep, record, &sphere).ok_or(layout(
                face,
                "no sphere frame keeps every edge clear of the chart poles with at most one pole in the face",
            ))?;
            let reframed =
                Sphere::new(frame, sphere.radius()).map_err(|_| geometry(face, None, "sphere"))?;
            (Chart::Sphere(reframed), pole)
        }
    })
}

/// The cone re-framed so the face lies on its `v > apex` nappe (the store
/// orients only that nappe away from the axis).
fn upper_nappe(brep: &Brep, face: FaceIx, cone: Cone) -> Result<Cone, MaterializeError> {
    let record = &brep.faces[face.0];
    let Some(use_) = record.loops.first().and_then(|l| l.uses.first()) else {
        return Ok(cone);
    };
    let edge = &brep.edges[use_.edge.0];
    let t = match edge.span {
        EdgeSpan::Bounded { range, .. } => range.0,
        EdgeSpan::Ring => 0.0,
    };
    let point = brep.curve_point(edge.curve, t);
    let apex = cone.apex();
    let frame = cone.frame();
    if (point - apex).dot(frame.z()) >= 0.0 {
        return Ok(cone);
    }
    let mirrored = apex + (apex - frame.origin());
    let flipped = kgeom::frame::Frame::new(mirrored, -frame.z(), frame.x())
        .map_err(|_| geometry(face, None, "cone frame"))?;
    Cone::new(flipped, cone.radius(), cone.half_angle()).map_err(|_| geometry(face, None, "cone"))
}

/// Mint the inverse sphere chart of a circle piece on its sampled branch:
/// endpoint longitudes and a `[longitude, latitude]` window padded by the
/// largest sample step are proposals only; the certifier verifies the
/// window encloses the pcurve, the radial residual, and pole clearance.
fn spherical_exact(
    sphere: &Sphere,
    circle: &Circle,
    range: (f64, f64),
    tolerance: f64,
) -> Option<Exact> {
    let samples = pcurves::sphere_samples(sphere, |t| circle.eval(t), range, 256);
    let (first, last) = (*samples.first()?, *samples.last()?);
    let longitudes = [first.x, last.x];
    let mut step = 0.0_f64;
    for pair in samples.windows(2) {
        step = step.max(
            (pair[1].x - pair[0].x)
                .abs()
                .max((pair[1].y - pair[0].y).abs()),
        );
    }
    let pad = step + 1.0e-9;
    let (mut ulo, mut uhi, mut vlo, mut vhi) = (
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    );
    for sample in &samples {
        ulo = ulo.min(sample.x);
        uhi = uhi.max(sample.x);
        vlo = vlo.min(sample.y);
        vhi = vhi.max(sample.y);
    }
    let half = core::f64::consts::FRAC_PI_2;
    let window = [
        ParamRange::new(ulo - pad, uhi + pad),
        ParamRange::new((vlo - pad).max(-half), (vhi + pad).min(half)),
    ];
    pcurves::spherical(sphere, circle, range, window, longitudes, tolerance)
}

/// Build every piece of every loop with its exact pcurve where one exists.
fn pieces_of(
    brep: &Brep,
    face: FaceIx,
    chart: &Chart,
    tolerance: f64,
    arcs: &section::SharedArcs,
) -> Result<Vec<Vec<Piece>>, MaterializeError> {
    let record = &brep.faces[face.0];
    // A section image is always declared; the circles beside it on a cylinder
    // are then declared too, as a periodic face declares all pcurves or none.
    // So are circles cut at a vertex, which the ruling planner does not take.
    // (Without section edges those circles keep their undeclared form.)
    let sectioned = record.loops.iter().flat_map(|l| &l.uses).any(|use_| {
        let curve = brep.edges.get(use_.edge.0).map(|edge| edge.curve.0);
        matches!(
            curve.and_then(|curve| brep.curves.get(curve)),
            Some(BrepCurve::Intersection(_))
        ) || closed_edge(brep, use_.edge)
    });
    let mut loops = Vec::with_capacity(record.loops.len());
    for loop_ in &record.loops {
        let mut pieces = Vec::with_capacity(loop_.uses.len());
        for use_ in &loop_.uses {
            let edge =
                brep.edges
                    .get(use_.edge.0)
                    .ok_or(geometry(face, Some(use_.edge), "edge index"))?;
            let curve = *brep.curves.get(edge.curve.0).ok_or(geometry(
                face,
                Some(use_.edge),
                "curve index",
            ))?;
            let (range, ends) = match edge.span {
                EdgeSpan::Bounded { range, vertices } => (range, Some(vertices)),
                EdgeSpan::Ring => ((0.0, FULL_TURN), None),
            };
            let spline = match &curve {
                BrepCurve::Spline(handle) => brep.splines.curve(*handle).cloned(),
                _ => None,
            };
            let ring = ends.is_none();
            let bounded = (!ring).then_some(range);
            let exact = match (chart, &curve) {
                (_, BrepCurve::Intersection(curve)) => Some(
                    section::pcurve(chart, &arcs.of(use_.edge, curve), range, ends)
                        .map_err(|reason| geometry(face, Some(use_.edge), reason))?,
                ),
                (Chart::Plane(plane), BrepCurve::Spline(_)) => spline
                    .as_ref()
                    .and_then(|spline| super::spline::on_plane(plane, spline.nurbs()))
                    .map(|curve| Exact {
                        curve,
                        map: (1.0, 0.0),
                        turn: [0, 0],
                    }),
                (Chart::Cylinder(cylinder), BrepCurve::Circle(circle)) if sectioned => {
                    pcurves::cylinder_circle(cylinder, circle, tolerance)
                }
                (Chart::Sphere(sphere), BrepCurve::Circle(circle)) => {
                    pcurves::exact(chart, &curve, bounded, tolerance)
                        .or_else(|| spherical_exact(sphere, circle, range, tolerance))
                }
                _ => pcurves::exact(chart, &curve, bounded, tolerance),
            };
            pieces.push(Piece {
                edge: use_.edge,
                sense: use_.sense,
                curve,
                spline,
                ring,
                closed: ends.is_some_and(|[a, b]| a == b),
                range,
                exact,
                samples: Vec::new(),
                shift: [0, 0],
            });
        }
        loops.push(pieces);
    }
    let periodic = chart.periods().iter().any(Option::is_some);
    if periodic && loops.iter().flatten().any(|piece| piece.exact.is_none()) {
        for piece in loops.iter_mut().flatten() {
            piece.exact = None;
        }
    }
    for piece in loops.iter_mut().flatten() {
        sample(piece, chart);
    }
    Ok(loops)
}

/// Chain one loop with whole-period shifts; returns its winding.
fn chain(
    face: FaceIx,
    pieces: &mut [Piece],
    periods: [Option<f64>; 2],
) -> Result<[i32; 2], MaterializeError> {
    let closes = || layout(face, "a loop does not close in the surface chart");
    for index in 1..pieces.len() {
        let previous = pieces[index - 1].end();
        for (k, period) in periods.iter().enumerate() {
            let Some(period) = period else { continue };
            let start = coordinate(pieces[index].start(), k);
            let turns =
                turns_between(coordinate(previous, k), start, *period).ok_or_else(closes)?;
            pieces[index].move_by(k, turns, *period);
        }
    }
    let (Some(first), Some(last)) = (pieces.first(), pieces.last()) else {
        return Err(closes());
    };
    let mut winding = [0, 0];
    for k in 0..2 {
        let delta = coordinate(last.end(), k) - coordinate(first.start(), k);
        let (turns, period) = match periods[k] {
            Some(period) => (
                turns_between(delta, 0.0, period).ok_or_else(closes)?,
                period,
            ),
            None => (0, 1.0),
        };
        let scale = 1.0 + delta.abs();
        if (delta - f64::from(turns) * period).abs() > 1.0e-6 * scale {
            return Err(closes());
        }
        winding[k] = turns;
    }
    Ok(winding)
}

fn shoelace(pieces: &[Piece]) -> f64 {
    let points: Vec<Point2> = pieces
        .iter()
        .flat_map(|p| p.samples.iter().copied())
        .collect();
    points
        .windows(2)
        .map(|pair| pair[0].x * pair[1].y - pair[1].x * pair[0].y)
        .sum::<f64>()
        + points
            .last()
            .zip(points.first())
            .map_or(0.0, |(a, b)| a.x * b.y - b.x * a.y)
}

/// The face's sense-normalized loop layout.
enum Layout {
    /// No loop winds.
    Disc,
    /// Loops `(plus, minus)` wind `+1` and `-1` in direction `k`.
    Band { k: usize, plus: usize, minus: usize },
    /// One loop winds about the sphere pole contained in the face.
    Cap { winding: usize },
    /// On a torus, no loop winds and every loop is a clockwise hole: the
    /// face is the whole torus minus discs, charted on both full periods.
    Pierced,
}

fn classify(
    face: FaceIx,
    chart: &Chart,
    loops: &[Vec<Piece>],
    windings: &[[i32; 2]],
    orientation: i32,
) -> Result<Layout, MaterializeError> {
    let mut winding_loops: Vec<(usize, usize, i32)> = Vec::new();
    for (index, winding) in windings.iter().enumerate() {
        match (winding[0], winding[1]) {
            (0, 0) => {}
            (w, 0) if w.abs() == 1 => winding_loops.push((index, 0, w * orientation)),
            (0, w) if w.abs() == 1 => winding_loops.push((index, 1, w * orientation)),
            _ => {
                return Err(layout(
                    face,
                    "a loop winds more than once or in both directions",
                ));
            }
        }
    }
    let holes_clockwise = |skip: &[usize]| {
        loops.iter().enumerate().all(|(index, pieces)| {
            skip.contains(&index) || f64::from(orientation) * shoelace(pieces) < 0.0
        })
    };
    match winding_loops[..] {
        [] => {
            let outer: Vec<usize> = loops
                .iter()
                .enumerate()
                .filter(|(_, pieces)| f64::from(orientation) * shoelace(pieces) > 0.0)
                .map(|(index, _)| index)
                .collect();
            match outer[..] {
                [outer] if holes_clockwise(&[outer]) => Ok(Layout::Disc),
                [] if matches!(chart, Chart::Torus(_)) && holes_clockwise(&[]) => {
                    Ok(Layout::Pierced)
                }
                _ => Err(layout(
                    face,
                    "the loops do not form one counterclockwise outer loop with clockwise holes for the face sense",
                )),
            }
        }
        [(index, 0, _)] if matches!(chart, Chart::Sphere(_)) => {
            if holes_clockwise(&[index]) {
                Ok(Layout::Cap { winding: index })
            } else {
                Err(layout(face, "a hole of a spherical cap is not clockwise"))
            }
        }
        [(a, ka, wa), (b, kb, wb)] if ka == kb && wa + wb == 0 => {
            let (plus, minus) = if wa > 0 { (a, b) } else { (b, a) };
            if !holes_clockwise(&[a, b]) {
                return Err(layout(face, "a hole of a band face is not clockwise"));
            }
            Ok(Layout::Band { k: ka, plus, minus })
        }
        _ => Err(layout(
            face,
            "the winding loops form no band or cap the store can chart",
        )),
    }
}

/// Order check for a band: across direction `k`, the `+1` loop must lie on
/// the side the face sense puts it (below for `k = u`, right for `k = v`).
/// Periodic across-directions are aligned first. Returns the alignment
/// turns for the `minus` loop.
///
/// Two disjoint loops winding once in `k` are linearly ordered across it
/// (on a doubly periodic surface: in the cover, between consecutive copies),
/// and the lower loop has both the lower minimum and the lower maximum: the
/// ray from a loop's lowest point downward meets no other point of it, so
/// were the other loop's minimum higher, that ray would join the other loop
/// to the lower end. The ranges may overlap (an oblique cut of a cone);
/// both extremes must agree on the order, else the band is refused.
fn band_order(
    face: FaceIx,
    loops: &[Vec<Piece>],
    plus: usize,
    minus: usize,
    k: usize,
    period: Option<f64>,
) -> Result<i32, MaterializeError> {
    let across = 1 - k;
    let extent = |index: usize| {
        loops[index]
            .iter()
            .map(|piece| piece.extent(across))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), (a, b)| {
                (lo.min(a), hi.max(b))
            })
    };
    let (p, m) = (extent(plus), extent(minus));
    // For k = u the +1 loop is below; for k = v it is on the right.
    let (low, high, high_is_minus) = if k == 0 { (p, m, true) } else { (m, p, false) };
    let wrong = || layout(face, "the band's winding loops contradict the face sense");
    match period {
        None => {
            if low.0 < high.0 && low.1 < high.1 {
                Ok(0)
            } else {
                Err(wrong())
            }
        }
        Some(period) => {
            // Lift `high` to the first copy whose minimum is above `low`'s.
            let turns = ((low.0 - high.0) / period).floor() + 1.0;
            if !turns.is_finite() || turns.abs() > f64::from(i32::MAX / 2) {
                return Err(wrong());
            }
            let lifted = (high.0 + turns * period, high.1 + turns * period);
            if !(lifted.0 > low.0
                && lifted.0 < low.0 + period
                && lifted.1 > low.1
                && lifted.1 < low.1 + period)
            {
                return Err(wrong());
            }
            let turns = turns as i32;
            Ok(if high_is_minus { turns } else { -turns })
        }
    }
}

/// Circular distance from `value` to the interval `[lo, hi]` modulo `period`.
fn circular_gap(value: f64, (lo, hi): (f64, f64), period: f64) -> f64 {
    let turns = ((value - lo) / period).floor();
    let x = value - turns * period;
    if x <= hi {
        return 0.0;
    }
    (x - hi).min(lo + period - x)
}

/// Window start in winding direction `k`: every non-ring piece must fit
/// `[a, a + P]` after a whole shift; holes are kept away from `a` (and from
/// `a + P/2` for a cap).
fn window_start(
    loops: &[Vec<Piece>],
    winding: &[usize],
    k: usize,
    period: f64,
    cap: bool,
) -> Option<f64> {
    let slack = 64.0 * f64::EPSILON * (1.0 + period);
    let mut fitted: Vec<(f64, f64)> = Vec::new();
    let mut holes: Vec<(f64, f64)> = Vec::new();
    for (index, pieces) in loops.iter().enumerate() {
        let winds = winding.contains(&index);
        for piece in pieces {
            if winds && piece.ring {
                continue;
            }
            let extent = piece.extent(k);
            fitted.push(extent);
            if !winds {
                holes.push(extent);
            }
        }
    }
    let mut candidates = vec![0.0];
    for &(lo, hi) in &fitted {
        candidates.push(lo);
        candidates.push(hi);
    }
    // Gap midpoints between hole intervals, modulo the period.
    let mut marks: Vec<(f64, f64)> = holes
        .iter()
        .map(|&(lo, hi)| {
            let base = (lo / period).floor() * period;
            (lo - base, hi - base)
        })
        .collect();
    marks.sort_by(|a, b| a.0.total_cmp(&b.0));
    for pair in marks.windows(2) {
        candidates.push(0.5 * (pair[0].1 + pair[1].0));
    }
    if let (Some(first), Some(last)) = (marks.first(), marks.last()) {
        candidates.push(0.5 * (last.1 + first.0 + period));
    }
    let mut best: Option<(f64, f64)> = None;
    for a in candidates {
        let fits = fitted.iter().all(|&(lo, hi)| {
            let turns = ((a - slack - lo) / period).ceil();
            hi + turns * period <= a + period + slack
        });
        if !fits {
            continue;
        }
        let mut score = f64::INFINITY;
        for &hole in &holes {
            score = score.min(circular_gap(a, hole, period));
            if cap {
                score = score.min(circular_gap(a + 0.5 * period, hole, period));
            }
        }
        if best.is_none_or(|(known, _)| score > known + 1.0e-12) {
            best = Some((score, a));
        }
    }
    best.map(|(_, a)| a)
}

/// Snap every ruling (vertical line) of a loop onto its neighbouring
/// horizontal rows: its `u` is where the next row starts (else where the
/// previous one ends) and its traversal starts exactly on the previous row.
fn snap_rulings(face: FaceIx, pieces: &mut [Piece]) -> Result<(), MaterializeError> {
    let count = pieces.len();
    let horizontal = |piece: &Piece| matches!(&piece.exact, Some(Exact { curve: Curve2dGeom::Line(l), .. }) if l.dir().y == 0.0);
    for index in 0..count {
        let vertical = matches!(
            &pieces[index].exact,
            Some(Exact { curve: Curve2dGeom::Line(l), .. }) if l.dir().x == 0.0
        );
        if !vertical || pieces[index].ring {
            continue;
        }
        let next = (index + 1) % count;
        let previous = (index + count - 1) % count;
        let (u, shift) = if next != index && horizontal(&pieces[next]) {
            (pieces[next].start().x, pieces[next].shift[0])
        } else if previous != index && horizontal(&pieces[previous]) {
            (pieces[previous].end().x, pieces[previous].shift[0])
        } else {
            continue;
        };
        let v = if previous != index && horizontal(&pieces[previous]) {
            pieces[previous].end().y
        } else {
            pieces[index].start().y
        };
        let piece = &mut pieces[index];
        let Some(exact) = piece.exact.as_mut() else {
            continue;
        };
        let rate = exact.map.0;
        let start = match piece.sense {
            Sense::Forward => piece.range.0,
            Sense::Reversed => piece.range.1,
        };
        let unshifted = u - f64::from(shift) * FULL_TURN;
        exact.curve = Curve2dGeom::Line(
            Line2d::new(Point2::new(unshifted, v), Vec2::new(0.0, 1.0))
                .map_err(|_| geometry(face, Some(piece.edge), "ruling pcurve is degenerate"))?,
        );
        exact.map = (rate, -(rate * start));
        piece.shift = [shift, piece.shift[1]];
        let end = match piece.sense {
            Sense::Forward => piece.range.1,
            Sense::Reversed => piece.range.0,
        };
        let tip = v + rate * end - rate * start;
        let samples = piece.samples.len().max(2);
        piece.samples = (0..samples)
            .map(|step| {
                let f = step as f64 / (samples - 1) as f64;
                Point2::new(u, v + (tip - v) * f)
            })
            .collect();
    }
    Ok(())
}

/// Plan one face.
pub(super) fn plan_face(
    brep: &Brep,
    face: FaceIx,
    tolerance: f64,
    arcs: &section::SharedArcs,
) -> Result<FacePlan, MaterializeError> {
    let record = brep
        .faces
        .get(face.0)
        .ok_or(geometry(face, None, "face index"))?;
    let (chart, _) = chart_of(brep, face)?;
    let periods = chart.periods();
    if record.loops.is_empty() {
        // A whole sphere or torus: the domain covers the natural surface.
        let v = chart.v_limits().unwrap_or((0.0, FULL_TURN));
        let domain = FaceDomain::from_bounds(0.0, FULL_TURN, v.0, v.1)
            .map_err(|_| geometry(face, None, "closed face domain"))?;
        return Ok(FacePlan {
            domain: Some(domain),
            loops: Vec::new(),
            surface: Some(chart.geometry()),
        });
    }
    let mut loops = pieces_of(brep, face, &chart, tolerance, arcs)?;
    let mut windings = Vec::with_capacity(loops.len());
    for pieces in loops.iter_mut() {
        windings.push(chain(face, pieces, periods)?);
    }
    let orientation = match record.sense {
        Sense::Forward => 1,
        Sense::Reversed => -1,
    };
    let shape = classify(face, &chart, &loops, &windings, orientation)?;
    let winding_loops: Vec<usize> = match shape {
        Layout::Disc | Layout::Pierced => Vec::new(),
        Layout::Band { plus, minus, .. } => vec![plus, minus],
        Layout::Cap { winding } => vec![winding],
    };
    let full = [0, 1].map(|k| match shape {
        Layout::Band { k: band, .. } => band == k,
        Layout::Cap { .. } => k == 0,
        Layout::Pierced => true,
        Layout::Disc => false,
    });
    if let Layout::Band { k, plus, minus } = shape {
        let turns = band_order(face, &loops, plus, minus, k, periods[1 - k])?;
        if let Some(period) = periods[1 - k] {
            for piece in &mut loops[minus] {
                piece.move_by(1 - k, turns, period);
            }
        }
    }
    // Align the other loops across non-full periodic directions to the
    // first loop (and to the band, whose loops are already aligned).
    for k in 0..2 {
        let Some(period) = periods[k] else { continue };
        if full[k] {
            continue;
        }
        let mean = |pieces: &[Piece]| {
            let count = pieces.iter().map(|p| p.samples.len()).sum::<usize>().max(1);
            pieces
                .iter()
                .flat_map(|p| p.samples.iter())
                .map(|p| coordinate(*p, k))
                .sum::<f64>()
                / count as f64
        };
        let anchor = winding_loops.first().copied().unwrap_or(0);
        let reference = mean(&loops[anchor]);
        for (index, pieces) in loops.iter_mut().enumerate() {
            if index == anchor || winding_loops.contains(&index) {
                continue;
            }
            let turns = turns_between(reference, mean(pieces), period)
                .ok_or(layout(face, "loop alignment overflowed"))?;
            for piece in pieces.iter_mut() {
                piece.move_by(k, turns, period);
            }
        }
    }
    // Full-period windows. A winding ring's chart image is fixed by its
    // carrier parameterization (`[u0, u0 + P]` from its parameter origin),
    // so the window starts at the first winding ring's phase; without
    // rings the start is searched. When some use does not fit the window
    // the face declares no domain (as the plane/cylinder planner does).
    let mut window = [None, None];
    let mut declared = true;
    for k in 0..2 {
        let (true, Some(period)) = (full[k], periods[k]) else {
            continue;
        };
        let slack = 64.0 * f64::EPSILON * (1.0 + period);
        let phase = winding_loops
            .iter()
            .flat_map(|&index| &loops[index])
            .find(|piece| piece.ring || piece.closed)
            .map(|piece| piece.extent(k).0);
        let cap = matches!(shape, Layout::Cap { .. });
        // When no window keeps every bounded use inside one period (two
        // winding loops of bounded arcs whose vertices share no angle), the
        // face declares no domain, as the plane/cylinder planner does.
        let a = match phase {
            Some(phase) => phase,
            None => window_start(&loops, &winding_loops, k, period, cap)
                .or_else(|| loops.iter().flatten().next().map(|piece| piece.extent(k).0))
                .ok_or(layout(face, "a face loop has no use"))?,
        };
        for pieces in loops.iter_mut() {
            for piece in pieces.iter_mut() {
                let (lo, _) = piece.extent(k);
                let turns = ((a - slack - lo) / period).ceil();
                if !turns.is_finite() || turns.abs() > f64::from(i32::MAX / 2) {
                    return Err(layout(face, "window shift overflowed"));
                }
                piece.move_by(k, turns as i32, period);
                let (lo, hi) = piece.extent(k);
                declared &= lo >= a - slack && hi <= a + period + slack;
            }
        }
        window[k] = Some(a);
    }
    for pieces in loops.iter_mut() {
        if matches!(chart, Chart::Cylinder(_) | Chart::Cone(_)) {
            snap_rulings(face, pieces)?;
        }
    }
    let domain = if declared {
        Some(domain_of(
            face,
            &chart,
            &loops,
            window,
            &shape,
            orientation,
        )?)
    } else {
        None
    };
    let mut planned = Vec::with_capacity(loops.len());
    for pieces in loops {
        let mut fins = Vec::with_capacity(pieces.len());
        for piece in pieces {
            fins.push(fin_plan(face, piece)?);
        }
        if matches!(chart, Chart::Plane(_)) {
            decorrelate_circles(face, &mut fins)?;
        }
        planned.push(fins);
    }
    Ok(FacePlan {
        domain,
        loops: planned,
        surface: Some(chart.geometry()),
    })
}

fn domain_of(
    face: FaceIx,
    chart: &Chart,
    loops: &[Vec<Piece>],
    window: [Option<f64>; 2],
    shape: &Layout,
    orientation: i32,
) -> Result<FaceDomain, MaterializeError> {
    let periods = chart.periods();
    let mut bounds = [(0.0, 0.0); 2];
    for k in 0..2 {
        if let (Some(a), Some(period)) = (window[k], periods[k]) {
            bounds[k] = (a, a + period);
            continue;
        }
        let (lo, hi) = loops
            .iter()
            .flatten()
            .map(|piece| piece.extent(k))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), (a, b)| {
                (lo.min(a), hi.max(b))
            });
        if !(lo.is_finite() && hi.is_finite()) {
            return Err(geometry(face, None, "face domain is empty or not finite"));
        }
        let scale = lo.abs().max(hi.abs()).max(1.0);
        let pad = 1.0e-9 * scale;
        let (mut lo, mut hi) = (lo - pad, hi + pad);
        if let Some(period) = periods[k]
            && hi - lo >= period
        {
            return Err(layout(face, "a non-winding face spans a whole period"));
        }
        if k == 1
            && let Some((south, north)) = chart.v_limits()
        {
            if let Layout::Cap { winding } = shape {
                // The face contains the pole on the left of its winding loop.
                let w = loops[*winding]
                    .first()
                    .zip(loops[*winding].last())
                    .map_or(0.0, |(first, last)| last.end().x - first.start().x);
                if f64::from(orientation) * w > 0.0 {
                    hi = north;
                } else {
                    lo = south;
                }
            }
            lo = lo.max(south);
            hi = hi.min(north);
        }
        bounds[k] = (lo, hi);
    }
    FaceDomain::from_bounds(bounds[0].0, bounds[0].1, bounds[1].0, bounds[1].1)
        .map_err(|_| geometry(face, None, "face domain is empty or not finite"))
}

fn fin_plan(face: FaceIx, piece: Piece) -> Result<FinPlan, MaterializeError> {
    let chart = if piece.shift == [0, 0] {
        PcurveChart::identity()
    } else {
        PcurveChart::shifted(piece.shift)
    };
    let Some(exact) = piece.exact else {
        return Ok(FinPlan {
            edge: piece.edge,
            sense: piece.sense,
            curve: None,
            map: (1.0, 0.0),
            range: ParamRange::new(piece.range.0, piece.range.1),
            chart: PcurveChart::identity(),
            closure: None,
        });
    };
    let (scale, offset) = exact.map;
    let (q0, q1) = (
        scale * piece.range.0 + offset,
        scale * piece.range.1 + offset,
    );
    if !(q0.is_finite() && q1.is_finite()) || q0 == q1 {
        return Err(geometry(
            face,
            Some(piece.edge),
            "pcurve range is degenerate",
        ));
    }
    Ok(FinPlan {
        edge: piece.edge,
        sense: piece.sense,
        curve: Some(exact.curve),
        map: exact.map,
        range: ParamRange::new(q0.min(q1), q0.max(q1)),
        chart,
        closure: (piece.ring || piece.closed).then_some(exact.turn),
    })
}
