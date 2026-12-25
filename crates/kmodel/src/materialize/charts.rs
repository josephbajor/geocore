//! Pcurves, periodic charts, and face domains for the general lowering tier.
//!
//! Every fin receives the exact pcurve of its carrier on its face surface
//! (see the module docs of [`super`]). Planar faces need no chart. On a
//! cylinder each loop is first chained use by use, choosing for every use the
//! integer period that makes it start where its predecessor ended; the
//! loop's *winding* is the whole number of turns its chained image advances
//! before closing. Then one face chart is chosen:
//!
//! * when every loop has winding zero and the aligned loops fit strictly
//!   inside one period, the domain is their padded union box (this is the
//!   chart the certified tier uses);
//! * otherwise (a ring or a winding loop) the domain is one full period
//!   `[a, a + 2π]`, with `a` the first candidate among the starts of the
//!   rings, `0`, every use's chained start angle and the middles of the gaps
//!   between holes for which each use fits the window after a per-use
//!   whole-period shift; one clear of every hole is preferred. A winding loop's closure after one turn is
//!   thus carried by the chart shifts alone: its last use ends one period
//!   from where its first use starts, and the Fast checker, tessellator, and
//!   extraction measure that displacement from the charted pcurves. Bounded
//!   uses carry no closure-winding metadata, which the store reserves for
//!   closed edges; ring uses carry it as in the certified tier.
//! * if no window fits every use (two winding loops whose vertices sit at
//!   different angles, so every cut crosses some use), the face keeps its
//!   chained pcurves and has no declared domain (`None`, "not yet known"),
//!   the same answer `ktopo::domain` gives when uses do not fit one chart.

use std::collections::HashMap;

use kgeom::curve2d::{Circle2d, Curve2d, Line2d};
use kgeom::param::ParamRange;
use kgeom::vec::{Point2, Vec2};
use kgraph::AffineParamMap1d;
use ktopo::analytic_shell::{AnalyticPcurveUse, AnalyticShellCurve, AnalyticShellPcurve};
use ktopo::entity::{FaceDomain, PcurveChart, Sense};
use ktopo::geom::Curve2dGeom;

use super::{MaterializeError, UsePcurve, padded_domain, use_pcurve};
use crate::brep::{Brep, BrepCurve, BrepSurface, EdgeIx, EdgeSpan, FaceIx};
use crate::check::{BrepCheckError, FULL_TURN};

/// One fin's planned pcurve use.
#[derive(Debug, Clone)]
pub(super) struct FinPlan {
    /// Used edge.
    pub(super) edge: EdgeIx,
    /// Traversal sense.
    pub(super) sense: Sense,
    /// Parameter-space curve on the authored chart; `None` lowers the fin
    /// without a pcurve (the store inverts the surface along the edge).
    pub(super) curve: Option<Curve2dGeom>,
    /// Edge-to-pcurve affine map `(scale, offset)`.
    pub(super) map: (f64, f64),
    /// Active pcurve parameter range.
    pub(super) range: ParamRange,
    /// Whole-period chart selection.
    pub(super) chart: PcurveChart,
    /// Closure winding of a ring use.
    pub(super) closure: Option<[i32; 2]>,
}

/// One face's planned loops and work box.
#[derive(Debug, Clone)]
pub(super) struct FacePlan {
    /// Declared UV work box, `None` when no single chart holds every use.
    pub(super) domain: Option<FaceDomain>,
    /// Planned fins per loop, in loop and use order.
    pub(super) loops: Vec<Vec<FinPlan>>,
    /// Store surface replacing the neutral carrier's descriptor (a re-framed
    /// sphere or cone); `None` lowers the neutral descriptor unchanged.
    pub(super) surface: Option<ktopo::geom::SurfaceGeom>,
}

struct Use {
    edge: EdgeIx,
    sense: Sense,
    pcurve: UsePcurve,
    edge_range: (f64, f64),
    /// `dir · axis` of a line on a cylinder (a ruling).
    ruling_rate: Option<f64>,
}

fn carrier(curve: BrepCurve) -> Option<AnalyticShellCurve> {
    match curve {
        BrepCurve::Line(line) => Some(AnalyticShellCurve::Line(line)),
        BrepCurve::Circle(circle) => Some(AnalyticShellCurve::Circle(circle)),
        BrepCurve::Ellipse(_) | BrepCurve::Intersection(_) | BrepCurve::Spline(_) => None,
    }
}

fn geometry(face: FaceIx, edge: Option<EdgeIx>, reason: &'static str) -> MaterializeError {
    MaterializeError::Geometry { face, edge, reason }
}

/// Plan every loop of `face`.
pub(super) fn plan_face(
    brep: &Brep,
    face: FaceIx,
    tolerance: f64,
    arcs: &super::curved::section::SharedArcs,
) -> Result<FacePlan, MaterializeError> {
    if super::curved::applies(brep, face) {
        return super::curved::plan_face(brep, face, tolerance, arcs);
    }
    let record =
        brep.faces
            .get(face.0)
            .ok_or(MaterializeError::Check(BrepCheckError::FaceIndex {
                solid: 0,
                face,
            }))?;
    let surface = *brep
        .surfaces
        .get(record.surface.0)
        .ok_or(MaterializeError::Check(BrepCheckError::SurfaceIndex {
            face,
            surface: record.surface,
        }))?;
    let mut loops: Vec<Vec<Use>> = Vec::with_capacity(record.loops.len());
    for (loop_index, loop_) in record.loops.iter().enumerate() {
        let mut uses = Vec::with_capacity(loop_.uses.len());
        for use_ in &loop_.uses {
            let missing = MaterializeError::Check(BrepCheckError::EdgeIndex {
                face,
                loop_index,
                edge: use_.edge,
            });
            let edge = brep.edges.get(use_.edge.0).ok_or(missing)?;
            let curve = *brep
                .curves
                .get(edge.curve.0)
                .ok_or(MaterializeError::Check(BrepCheckError::CurveIndex {
                    edge: use_.edge,
                    curve: edge.curve,
                }))?;
            let range = match edge.span {
                EdgeSpan::Bounded { range, .. } => Some(range),
                EdgeSpan::Ring => None,
            };
            let carrier = carrier(curve)
                .ok_or_else(|| geometry(face, Some(use_.edge), "curve class is not lowered"))?;
            let pcurve = use_pcurve(surface, carrier, range, use_.sense)
                .map_err(|reason| geometry(face, Some(use_.edge), reason))?;
            let ruling_rate = match (surface, curve) {
                (BrepSurface::Cylinder(cylinder), BrepCurve::Line(line)) => {
                    Some(line.dir().dot(cylinder.frame().z()))
                }
                _ => None,
            };
            uses.push(Use {
                edge: use_.edge,
                sense: use_.sense,
                pcurve,
                edge_range: range.unwrap_or((0.0, FULL_TURN)),
                ruling_rate,
            });
        }
        loops.push(uses);
    }
    let (shifts, domain) = match surface {
        BrepSurface::Plane(_) => {
            let shifts: Vec<Vec<i32>> = loops.iter().map(|uses| vec![0; uses.len()]).collect();
            let domain = padded_domain(union_box(&loops, &shifts), false)
                .ok_or_else(|| geometry(face, None, "face domain is empty or not finite"))?;
            (shifts, Some(domain))
        }
        BrepSurface::Cylinder(_) => {
            let (mut shifts, domain) = cylinder_chart(face, &mut loops)?;
            for (uses, shifts) in loops.iter_mut().zip(shifts.iter_mut()) {
                let mut snaps: Vec<Snap<'_>> = uses
                    .iter_mut()
                    .zip(shifts.iter_mut())
                    .map(|(use_, shift)| Snap {
                        edge: use_.edge,
                        sense: use_.sense,
                        edge_range: use_.edge_range,
                        ruling_rate: use_.ruling_rate,
                        pcurve: &mut use_.pcurve,
                        shift,
                    })
                    .collect();
                snap_rulings(face, &mut snaps)?;
            }
            (shifts, domain)
        }
        BrepSurface::Cone(_)
        | BrepSurface::Sphere(_)
        | BrepSurface::Torus(_)
        | BrepSurface::Spline(_) => {
            return Err(geometry(face, None, "surface class is not lowered"));
        }
    };
    let mut planned = Vec::with_capacity(loops.len());
    for (uses, shifts) in loops.into_iter().zip(shifts) {
        let mut fins = Vec::with_capacity(uses.len());
        for (use_, shift) in uses.into_iter().zip(shifts) {
            fins.push(fin_plan(face, use_, shift)?);
        }
        decorrelate_circles(face, &mut fins)?;
        planned.push(fins);
    }
    if matches!(surface, BrepSurface::Cylinder(_)) {
        super::seam::choose_starts(&mut planned);
    }
    Ok(FacePlan {
        domain,
        loops: planned,
        surface: None,
    })
}

fn fin_plan(face: FaceIx, use_: Use, shift: i32) -> Result<FinPlan, MaterializeError> {
    let analytic = use_.pcurve.pcurve;
    let curve = match analytic.curve() {
        AnalyticShellPcurve::Line(line) => Curve2dGeom::Line(line),
        AnalyticShellPcurve::Circle(circle) => Curve2dGeom::Circle(circle),
        AnalyticShellPcurve::PersistentSkewCylinderOpenSpan(_) => {
            return Err(geometry(
                face,
                Some(use_.edge),
                "unexpected composite pcurve",
            ));
        }
    };
    let map = analytic.edge_to_pcurve();
    let (q0, q1) = (
        map.scale() * use_.edge_range.0 + map.offset(),
        map.scale() * use_.edge_range.1 + map.offset(),
    );
    if !(q0.is_finite() && q1.is_finite()) || q0 == q1 {
        return Err(geometry(
            face,
            Some(use_.edge),
            "pcurve range is degenerate",
        ));
    }
    Ok(FinPlan {
        edge: use_.edge,
        sense: use_.sense,
        curve: Some(curve),
        map: (map.scale(), map.offset()),
        range: ParamRange::new(q0.min(q1), q0.max(q1)),
        chart: if shift == 0 {
            PcurveChart::identity()
        } else {
            PcurveChart::shifted([shift, 0])
        },
        closure: analytic.closure_winding(),
    })
}

/// One use of a cylinder loop as seen by [`snap_rulings`].
pub(super) struct Snap<'a> {
    /// Used edge, for diagnostics.
    pub(super) edge: EdgeIx,
    /// Traversal sense.
    pub(super) sense: Sense,
    /// Edge parameter range (`(0, 2π)` for a ring).
    pub(super) edge_range: (f64, f64),
    /// `dir · axis` when the carrier is a line (a ruling).
    pub(super) ruling_rate: Option<f64>,
    /// The use's pcurve, rebuilt in place for a ruling.
    pub(super) pcurve: &'a mut UsePcurve,
    /// The use's period shift, replaced for a ruling.
    pub(super) shift: &'a mut i32,
}

/// Rebuild every ruling pcurve of one cylinder loop so its charted image
/// meets its neighbours bit-exactly: its angle is the charted angle where
/// the following circle use starts (else where the preceding one ends), and
/// its traversal starts exactly on the preceding circle use's height row.
/// The pcurve is the vertical unit line through that start, with the
/// edge-to-pcurve map `q = rate·t − rate·t_start` so `q(t_start) == 0`.
/// Neighbouring circle uses are horizontal rows, so the face boundary then
/// has exactly collinear rows and columns in UV instead of ulp-level
/// zig-zags, which tessellation would triangulate into slivers that
/// duplicate the adjacent cap's triangles.
pub(super) fn snap_rulings(face: FaceIx, uses: &mut [Snap<'_>]) -> Result<(), MaterializeError> {
    let count = uses.len();
    for index in 0..count {
        let Some(rate) = uses[index].ruling_rate else {
            continue;
        };
        let next = (index + 1) % count;
        let previous = (index + count - 1) % count;
        let circle = |at: usize| uses[at].ruling_rate.is_none() && at != index;
        let (angle, shift) = if circle(next) {
            (uses[next].pcurve.start.x, *uses[next].shift)
        } else if circle(previous) {
            (uses[previous].pcurve.end.x, *uses[previous].shift)
        } else {
            (uses[index].pcurve.start.x, *uses[index].shift)
        };
        let height = if circle(previous) {
            uses[previous].pcurve.end.y
        } else {
            uses[index].pcurve.start.y
        };
        let use_ = &mut uses[index];
        let (start, finish) = match use_.sense {
            Sense::Forward => use_.edge_range,
            Sense::Reversed => (use_.edge_range.1, use_.edge_range.0),
        };
        let offset = -(rate * start);
        let degenerate = |reason| geometry(face, Some(use_.edge), reason);
        let map = AffineParamMap1d::new(rate, offset)
            .map_err(|_| degenerate("ruling parameter map is degenerate"))?;
        let line = Line2d::new(Point2::new(angle, height), Vec2::new(0.0, 1.0))
            .map_err(|_| degenerate("ruling pcurve is degenerate"))?;
        let tip = Point2::new(angle, height + (rate * finish + offset));
        *use_.pcurve = UsePcurve {
            pcurve: AnalyticPcurveUse::new(AnalyticShellPcurve::Line(line), map),
            start: Point2::new(angle, height),
            end: tip,
            min: Point2::new(angle, height.min(tip.y)),
            max: Point2::new(angle, height.max(tip.y)),
        };
        *use_.shift = shift;
    }
    Ok(())
}

/// A lookup key equal for equal circles.
fn circle_key(circle: &Circle2d) -> [u64; 3] {
    let bits = |x: f64| if x == 0.0 { 0 } else { x.to_bits() };
    let center = circle.center();
    [bits(center.x), bits(center.y), bits(circle.radius())]
}

/// Give repeated uses of one planar circle within a loop distinct but
/// geometrically identical `Circle2d` parameterizations.
///
/// The `k`-th repeat starts its circle a quarter or half turn later
/// (`x' = R(φ) x` with `φ ∈ {0, π, π/2, 3π/2}`, all exact rotations) and
/// its edge-to-pcurve offset absorbs `−φ`, so every fin traces the same
/// points. Consecutive repeats always differ, including the cyclic pair.
/// This sidesteps the Full loop-simplicity proof's treatment of two
/// bit-equal circle pcurves that meet across a period shift (it widens the
/// shift and reports the shared endpoint as an overlap); distinct carriers
/// are reported as a coincident-carrier proof gap instead.
pub(super) fn decorrelate_circles(
    face: FaceIx,
    fins: &mut [FinPlan],
) -> Result<(), MaterializeError> {
    const TURNS: [f64; 4] = [
        0.0,
        core::f64::consts::PI,
        core::f64::consts::FRAC_PI_2,
        3.0 * core::f64::consts::FRAC_PI_2,
    ];
    let circles: Vec<Option<Circle2d>> = fins
        .iter()
        .map(|fin| match fin.curve {
            Some(Curve2dGeom::Circle(circle)) => Some(circle),
            _ => None,
        })
        .collect();
    // Uses of every circle in fin order. The key only filters (equal circles
    // share one); the map is never iterated.
    let mut groups: HashMap<[u64; 3], Vec<(Circle2d, Vec<usize>)>> = HashMap::new();
    for (index, circle) in circles.iter().enumerate() {
        let Some(circle) = circle else { continue };
        let group = groups.entry(circle_key(circle)).or_default();
        match group.iter_mut().find(|(known, _)| known == circle) {
            Some((_, uses)) => uses.push(index),
            None => group.push((*circle, vec![index])),
        }
    }
    for (index, circle) in circles.iter().enumerate() {
        let Some(circle) = circle else { continue };
        let same = groups
            .get(&circle_key(circle))
            .and_then(|group| group.iter().find(|(known, _)| known == circle))
            .map_or(&[][..], |(_, uses)| uses.as_slice());
        let Ok(occurrence) = same.binary_search(&index) else {
            continue;
        };
        if same.len() < 2 || occurrence == 0 {
            continue;
        }
        let mut variant = occurrence % 4;
        if occurrence + 1 == same.len() && variant == 0 {
            variant = 2;
        }
        let x = circle.x_dir();
        let rotated = match variant {
            1 => -x,
            2 => x.perp(),
            _ => -x.perp(),
        };
        let turn = TURNS[variant];
        let fin = &mut fins[index];
        let repeated = Circle2d::new(circle.center(), circle.radius(), rotated)
            .map_err(|_| geometry(face, Some(fin.edge), "repeated circle pcurve is degenerate"))?;
        fin.curve = Some(Curve2dGeom::Circle(repeated));
        fin.map.1 -= turn;
        fin.range = ParamRange::new(fin.range.lo - turn, fin.range.hi - turn);
    }
    Ok(())
}

fn shifted(value: f64, shift: i32) -> f64 {
    value + f64::from(shift) * FULL_TURN
}

fn union_box(loops: &[Vec<Use>], shifts: &[Vec<i32>]) -> Option<(Point2, Point2)> {
    loops
        .iter()
        .zip(shifts)
        .filter_map(|(uses, shifts)| loop_box(uses, shifts))
        .reduce(|(lo, hi), (min, max)| {
            (
                Point2::new(lo.x.min(min.x), lo.y.min(min.y)),
                Point2::new(hi.x.max(max.x), hi.y.max(max.y)),
            )
        })
}

fn loop_box(uses: &[Use], shifts: &[i32]) -> Option<(Point2, Point2)> {
    uses.iter()
        .zip(shifts)
        .map(|(use_, &shift)| {
            (
                Point2::new(shifted(use_.pcurve.min.x, shift), use_.pcurve.min.y),
                Point2::new(shifted(use_.pcurve.max.x, shift), use_.pcurve.max.y),
            )
        })
        .reduce(|(lo, hi), (min, max)| {
            (
                Point2::new(lo.x.min(min.x), lo.y.min(min.y)),
                Point2::new(hi.x.max(max.x), hi.y.max(max.y)),
            )
        })
}

fn nearest_turns(target: f64, value: f64) -> Option<i32> {
    let turns = ((target - value) / FULL_TURN).round();
    (turns.is_finite() && turns.abs() < f64::from(i32::MAX / 2)).then_some(turns as i32)
}

/// Chain one loop: per-use shifts and the loop's winding.
fn chain_loop(face: FaceIx, uses: &[Use]) -> Result<(Vec<i32>, i32), MaterializeError> {
    let closes = || geometry(face, None, "loop does not close in the cylinder chart");
    let mut shifts = Vec::with_capacity(uses.len());
    let mut previous_end: Option<f64> = None;
    for use_ in uses {
        let shift = match previous_end {
            None => 0,
            Some(end) => nearest_turns(end, use_.pcurve.start.x).ok_or_else(closes)?,
        };
        previous_end = Some(shifted(use_.pcurve.end.x, shift));
        shifts.push(shift);
    }
    let (Some(first), Some(end)) = (uses.first(), previous_end) else {
        return Err(closes());
    };
    let delta = end - first.pcurve.start.x;
    let winding = nearest_turns(delta, 0.0).ok_or_else(closes)?;
    if (delta - f64::from(winding) * FULL_TURN).abs() > 0.25 * core::f64::consts::PI {
        return Err(closes());
    }
    Ok((shifts, winding))
}

type Chart = (Vec<Vec<i32>>, Option<FaceDomain>);

fn cylinder_chart(face: FaceIx, loops: &mut [Vec<Use>]) -> Result<Chart, MaterializeError> {
    let mut shifts = Vec::with_capacity(loops.len());
    let mut windings = Vec::with_capacity(loops.len());
    for uses in loops.iter() {
        let (chain, winding) = chain_loop(face, uses)?;
        windings.push(winding);
        shifts.push(chain);
    }
    let winds = windings.iter().any(|&winding| winding != 0);
    // Align later loops to the first loop's angular middle.
    let mut reference: Option<f64> = None;
    for (uses, chain) in loops.iter().zip(shifts.iter_mut()) {
        let middle = loop_box(uses, chain)
            .map(|(lo, hi)| 0.5 * lo.x + 0.5 * hi.x)
            .ok_or_else(|| geometry(face, None, "loop has no extent"))?;
        match reference {
            None => reference = Some(middle),
            Some(target) => {
                let whole = nearest_turns(target, middle)
                    .ok_or_else(|| geometry(face, None, "loop alignment overflowed"))?;
                for shift in chain.iter_mut() {
                    *shift = shift.saturating_add(whole);
                }
            }
        }
    }
    if !winds && let Some((lo, hi)) = union_box(loops, &shifts) {
        let rings = loops
            .iter()
            .flatten()
            .any(|use_| use_.pcurve.pcurve.closure_winding().is_some());
        if !rings && hi.x - lo.x < FULL_TURN {
            let domain = padded_domain(Some((lo, hi)), true)
                .ok_or_else(|| geometry(face, None, "face domain is empty or not finite"))?;
            return Ok((shifts, Some(domain)));
        }
    }
    if let Some((window, fitted)) = full_period_window(loops, &shifts, &windings) {
        for use_ in loops.iter_mut().flatten() {
            if is_ring(use_) {
                rerange_ring(face, use_, window)?;
            }
        }
        let (lo, hi) = union_box(loops, &fitted)
            .ok_or_else(|| geometry(face, None, "face domain is empty or not finite"))?;
        let pad = 1.0e-9 * lo.y.abs().max(hi.y.abs()).max(1.0);
        let domain = FaceDomain::from_bounds(window, window + FULL_TURN, lo.y - pad, hi.y + pad)
            .map_err(|_| geometry(face, None, "face domain is empty or not finite"))?;
        return Ok((fitted, Some(domain)));
    }
    Ok((shifts, None))
}

fn is_ring(use_: &Use) -> bool {
    use_.pcurve.pcurve.closure_winding().is_some()
}

/// The first full-period window holding every bounded use after a per-use
/// shift. Ring uses fit any window: their pcurve range is re-chosen to
/// start at the window ([`rerange_ring`]). Candidates are the ring phases,
/// then `0`, then every use's chained start angle, then the middles of the
/// gaps between the loops that do not wind.
///
/// Windows whose ends stay [`HOLE_CLEARANCE`] away from every loop that does
/// not wind are taken first: the face is cut open along the window's ends,
/// and a cut through or along a hole leaves no simply connected chart.
fn full_period_window(
    loops: &[Vec<Use>],
    chained: &[Vec<i32>],
    windings: &[i32],
) -> Option<(f64, Vec<Vec<i32>>)> {
    let mut candidates: Vec<f64> = loops
        .iter()
        .flatten()
        .filter(|use_| is_ring(use_))
        .map(|use_| use_.pcurve.min.x)
        .collect();
    candidates.push(0.0);
    for (uses, shifts) in loops.iter().zip(chained) {
        for (use_, &shift) in uses.iter().zip(shifts) {
            candidates.push(shifted(use_.pcurve.min.x, shift));
        }
    }
    let mut holes: Vec<(f64, f64)> = loops
        .iter()
        .zip(chained)
        .zip(windings)
        .filter(|&(_, &winding)| winding == 0)
        .filter_map(|((uses, shifts), _)| loop_box(uses, shifts))
        .map(|(lo, hi)| {
            let turns = (lo.x / FULL_TURN).floor() * FULL_TURN;
            (lo.x - turns, hi.x - turns)
        })
        .collect();
    // Disjoint ascending arcs: overlapping holes share their gaps.
    holes.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut blocked: Vec<(f64, f64)> = Vec::with_capacity(holes.len());
    for hole in holes {
        match blocked.last_mut() {
            Some(last) if hole.0 <= last.1 => last.1 = last.1.max(hole.1),
            _ => blocked.push(hole),
        }
    }
    let gaps = blocked.iter().enumerate().map(|(index, &(_, hi))| {
        let next = match blocked.get(index + 1) {
            Some(next) => next.0,
            None => blocked[0].0 + FULL_TURN,
        };
        0.5 * (hi + next)
    });
    candidates.extend(gaps);
    // Blocked arcs are disjoint and start in one turn, so only the last one
    // starting below an angle, and the outermost ones a turn away, matter.
    let clear = |window: f64| {
        let x = window - (window / FULL_TURN).floor() * FULL_TURN;
        let free = |arc: Option<&(f64, f64)>, x: f64| {
            arc.is_none_or(|arc| x + HOLE_CLEARANCE < arc.0 || x > arc.1 + HOLE_CLEARANCE)
        };
        let below = blocked.partition_point(|arc| arc.0 <= x + HOLE_CLEARANCE);
        free(blocked[..below].last(), x)
            && free(blocked.last(), x + FULL_TURN)
            && free(blocked.first(), x - FULL_TURN)
    };
    let fit = |window: f64| {
        let slack = 32.0 * f64::EPSILON * (1.0 + window.abs() + FULL_TURN);
        let mut fitted = Vec::with_capacity(loops.len());
        for uses in loops {
            let mut shifts = Vec::with_capacity(uses.len());
            for use_ in uses {
                if is_ring(use_) {
                    shifts.push(0);
                    continue;
                }
                let turns = ((window - slack - use_.pcurve.min.x) / FULL_TURN).ceil();
                if !turns.is_finite() || turns.abs() >= f64::from(i32::MAX / 2) {
                    return None;
                }
                let shift = turns as i32;
                if shifted(use_.pcurve.max.x, shift) > window + FULL_TURN + slack {
                    return None;
                }
                shifts.push(shift);
            }
            fitted.push(shifts);
        }
        Some((window, fitted))
    };
    let first = |clear_only: bool| {
        candidates
            .iter()
            .filter(|&&window| clear(window) == clear_only)
            .find_map(|&window| fit(window))
    };
    first(true).or_else(|| first(false))
}

/// How far, in radians, a face's cut keeps from its holes when it can.
const HOLE_CLEARANCE: f64 = 1.0e-6;

/// Re-choose a ring use's full-period pcurve range so its angular image is
/// `[window, window + 2π]` on the identity chart. The store lets every
/// endpoint-free fin choose a translated full-period window of its edge
/// parameter; the range width must equal the period exactly, so the start
/// is nudged by ulps until it does.
fn rerange_ring(face: FaceIx, use_: &mut Use, window: f64) -> Result<(), MaterializeError> {
    let AnalyticShellPcurve::Line(line) = use_.pcurve.pcurve.curve() else {
        return Err(geometry(face, Some(use_.edge), "ring pcurve is not a line"));
    };
    let phase = line.origin().x;
    let mut lo = if line.dir().x > 0.0 {
        window - phase
    } else {
        phase - window - FULL_TURN
    };
    for _ in 0..8 {
        if (lo + FULL_TURN) - lo == FULL_TURN {
            break;
        }
        lo = lo.next_up();
    }
    let hi = lo + FULL_TURN;
    if !(lo.is_finite() && hi - lo == FULL_TURN) {
        return Err(geometry(
            face,
            Some(use_.edge),
            "ring pcurve window is not one period",
        ));
    }
    let eval = |q: f64| line.eval(q);
    let (first, second) = (eval(lo), eval(hi));
    let (start, end) = match use_.sense {
        Sense::Forward => (first, second),
        Sense::Reversed => (second, first),
    };
    use_.edge_range = (lo, hi);
    use_.pcurve.start = start;
    use_.pcurve.end = end;
    use_.pcurve.min = Point2::new(first.x.min(second.x), first.y.min(second.y));
    use_.pcurve.max = Point2::new(first.x.max(second.x), first.y.max(second.y));
    Ok(())
}
