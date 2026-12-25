//! Seams, pole vertices, and vertex loops for faces on periodic carriers.
//!
//! A face on a cylinder, cone, sphere, or torus is analysed in the carrier's
//! `(u, v)` parameters (`u` the angle about the axis; `v` the height on a
//! cylinder or cone, the latitude on a sphere, the tube angle on a torus).
//! Each loop is sampled, unwrapped, and classified by how many times it winds
//! around each periodic direction; with the face sense this tells which side
//! of the parameter rectangle the face lies on:
//!
//! * **band** — two loops wind around `u` in opposite directions (a cylinder
//!   or cone band, a spherical zone, a torus band about its axis): one seam
//!   along the iso-line `u = u₀` from the loop the face lies above (`+v`) to
//!   the other;
//! * **tube band** (torus) — two loops wind around `v`: one seam along the
//!   outer equator `v = 0` (the only `v` seam a `TOROIDAL_SURFACE` has);
//! * **pole** (sphere) — one loop winds around `u`: the face contains the pole
//!   on its side; one seam from the loop to a pole vertex;
//! * **closed** — no loop winds and no loop bounds a disc on its left: a
//!   sphere containing both poles gets a pole-to-pole seam, a torus both
//!   seams through one vertex; a whole sphere is one `VERTEX_LOOP` at a pole,
//!   as OpenCascade writes it;
//! * when windows of the face block every such seam, it runs through them
//!   ([`super::cut`]);
//! * otherwise the face is a disc (with holes) in the parameter rectangle and
//!   needs no seam.
//!
//! Spline surfaces that close have a parameterization of their own
//! ([`super::patch`]) and the same cases.
//!
//! The carrier is re-framed per face (rotated about its axis; a sphere's
//! axis is chosen among candidates for the fewest boundary edges that are
//! not parameter lines (parallels or meridians: their parameter curves are
//! exact lines, so a consumer that builds parameter curves itself, as
//! OpenCascade does, reads the face exactly), then the fewest seams,
//! preferring a band or cap seam to a pole-to-pole seam, then the largest
//! clearance between poles and boundary) so that the seam lies on its
//! parameter seam `u = 0`. Seam ends on existing edges become vertices there:
//! a ring gets its single vertex, any other edge is split (in every face that
//! uses it). `u₀` is chosen among existing vertex angles first, so rings
//! shared by coaxial bands share one vertex.

use kcore::math;
use kgeom::curve::{Circle, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Cylinder, Sphere, Torus};
use kgeom::vec::{Point3, Vec3};
use kmodel::brep::{BrepCurve, BrepSurface};
use ktopo::entity::Sense;

use super::cut::{self, Chart};
use super::patch::{self, Grid};
use super::plan::{PBound, PUse, Plan, SNAP, SurfaceRef, wrap};
use crate::error::StepWriteError;

const TAU: f64 = core::f64::consts::TAU;
const PI: f64 = core::f64::consts::PI;

/// Parameter distance (radians, or metres of height on an axial carrier
/// once unwrapped) within which a sample lies on an iso-line.
const ON_ISO: f64 = 1e-12;

/// Carrier class for the parameter map.
#[derive(Debug, Clone, Copy)]
pub(super) enum Kind<'k> {
    Axial,
    Sphere {
        radius: f64,
    },
    Torus {
        major: f64,
    },
    /// A spline surface closed in the direction taken as `u`.
    Spline(&'k Grid),
}

impl Kind<'_> {
    /// Whether `v` is periodic too.
    pub fn periodic(self) -> bool {
        match self {
            Kind::Axial => false,
            Kind::Spline(grid) => grid.both(),
            Kind::Sphere { .. } | Kind::Torus { .. } => true,
        }
    }
}

pub(super) fn wrapped_diff(a: f64, b: f64) -> f64 {
    let d = wrap(a - b + PI) - PI;
    if d.is_nan() { f64::INFINITY } else { d }
}

pub(super) fn uv(kind: Kind<'_>, frame: &Frame, p: Point3) -> (f64, f64) {
    let l = frame.to_local(p);
    let rho = (l.x * l.x + l.y * l.y).sqrt();
    let u = math::atan2(l.y, l.x);
    let v = match kind {
        Kind::Spline(grid) => return grid.uv(p),
        Kind::Axial => l.z,
        Kind::Sphere { .. } => math::atan2(l.z, rho),
        Kind::Torus { major } => math::atan2(l.z, rho - major),
    };
    (u, v)
}

/// A frame turned about its `z` by `u0`.
fn turned(frame: &Frame, u0: f64) -> Option<Frame> {
    let (s, c) = math::sincos(u0);
    Frame::new(frame.origin(), frame.z(), frame.x() * c + frame.y() * s).ok()
}

#[derive(Debug, Clone, Copy)]
pub(super) struct Sample {
    /// Unwrapped `u`.
    pub u: f64,
    /// `v` (unwrapped where periodic).
    pub v: f64,
    pub edge: usize,
    pub t: f64,
    /// Reached from the sample before along a side that is one point.
    pub jump: bool,
}

pub(super) struct Trace {
    pub samples: Vec<Sample>,
    /// Effective windings (face sense applied).
    pub ku: i64,
    pub kv: i64,
    /// Effective signed `(u, v)` area (meaningful when `ku = kv = 0`).
    pub area: f64,
    /// Smallest `ρ / R` on a sphere (pole clearance).
    clearance: f64,
}

/// Sample a loop adaptively so neighbouring samples differ by less than
/// `0.3` in each periodic parameter; `None` when geometry is not finite or
/// the loop passes through a sphere pole.
fn trace(
    plan: &Plan<'_>,
    uses: &[PUse],
    kind: Kind<'_>,
    frame: &Frame,
    sign: f64,
) -> Option<Trace> {
    let mut samples: Vec<Sample> = Vec::new();
    let mut clearance = f64::INFINITY;
    let torus = matches!(kind, Kind::Torus { .. });
    for &u in uses {
        let (ta, tb) = plan.window(u);
        let line = matches!(plan.curve(plan.edges[u.edge].curve), BrepCurve::Line(_));
        let n0 = if line { 2 } else { 32 };
        let mut ts: Vec<f64> = (0..=n0)
            .map(|k| ta + (tb - ta) * (f64::from(k) / f64::from(n0)))
            .collect();
        let at = |t: f64| {
            let p = plan.eval(u.edge, t);
            (uv(kind, frame, p), p)
        };
        for _ in 0..16 {
            let mut out = Vec::with_capacity(ts.len() * 2);
            out.push(ts[0]);
            let mut changed = false;
            for w in ts.windows(2) {
                let ((ua, va), _) = at(w[0]);
                let ((ub, vb), _) = at(w[1]);
                let du = wrapped_diff(ub, ua).abs();
                let dv = if torus {
                    wrapped_diff(vb, va).abs()
                } else {
                    0.0
                };
                if du > 0.3 || dv > 0.3 {
                    out.push(0.5 * (w[0] + w[1]));
                    changed = true;
                }
                out.push(w[1]);
            }
            ts = out;
            if !changed || ts.len() > 1 << 14 {
                break;
            }
        }
        for t in ts {
            let ((su, sv), p) = at(t);
            if !(su.is_finite() && sv.is_finite()) {
                return None;
            }
            if let Kind::Sphere { radius } = kind {
                let l = frame.to_local(p);
                clearance = clearance.min((l.x * l.x + l.y * l.y).sqrt() / radius);
            }
            let (u_un, v_un) = match samples.last() {
                Some(prev) => (
                    prev.u + wrapped_diff(su, prev.u),
                    if torus {
                        prev.v + wrapped_diff(sv, prev.v)
                    } else {
                        sv
                    },
                ),
                None => (su, sv),
            };
            samples.push(Sample {
                u: u_un,
                v: v_un,
                edge: u.edge,
                t,
                jump: false,
            });
        }
    }
    if clearance < 1e-4 {
        return None;
    }
    Trace::of(samples, sign, clearance)
}

impl Trace {
    /// Windings and area of a closed walk.
    pub fn of(samples: Vec<Sample>, sign: f64, clearance: f64) -> Option<Trace> {
        let (first, last) = (samples.first()?, samples.last()?);
        let ku = ((last.u - first.u) / TAU).round() as i64;
        let kv = ((last.v - first.v) / TAU).round() as i64;
        let mut area = 0.0;
        for w in samples.windows(2) {
            area += w[0].u * w[1].v - w[1].u * w[0].v;
        }
        area += last.u * first.v - first.u * last.v;
        Some(Trace {
            samples,
            ku: ku * sign as i64,
            kv: kv * sign as i64,
            area: 0.5 * area * sign,
            clearance,
        })
    }
}

/// An iso-line of the parameterization.
#[derive(Debug, Clone, Copy)]
pub(super) enum Iso {
    /// `u = u0`; position along it is `v`.
    U(f64),
    /// `v = v0` (torus); position along it is `u`.
    V(f64),
}

#[derive(Debug, Clone, Copy)]
pub(super) struct Crossing {
    pub lp: usize,
    pub edge: usize,
    pub t: f64,
    pub point: Point3,
    pub along: f64,
}

/// Where the loops cross an iso-line (one crossing per transversal pass,
/// refined by bisection on the edge parameter).
pub(super) fn crossings(
    plan: &Plan<'_>,
    traces: &[Trace],
    kind: Kind<'_>,
    frame: &Frame,
    iso: Iso,
) -> Vec<Crossing> {
    let mut out: Vec<Crossing> = Vec::new();
    let coord = |p: Point3| {
        let (u, v) = uv(kind, frame, p);
        match iso {
            Iso::U(_) => (u, v),
            Iso::V(_) => (v, u),
        }
    };
    let x0 = match iso {
        Iso::U(u0) => u0,
        Iso::V(v0) => v0,
    };
    for (lp, tr) in traces.iter().enumerate() {
        for w in tr.samples.windows(2) {
            let (s0, s1) = (w[0], w[1]);
            if s0.edge != s1.edge || s1.jump {
                continue;
            }
            let (a, b) = match iso {
                Iso::U(_) => (s0.u, s1.u),
                Iso::V(_) => (s0.v, s1.v),
            };
            // A crossing at a sample is found from either side however the
            // unwrapped coordinate rounds there (a loop that starts on the
            // iso-line ends on it a period away).
            let (lo, hi) = (a.min(b) - ON_ISO, a.max(b) + ON_ISO);
            let x = x0 + TAU * ((lo - x0) / TAU).ceil();
            if x.is_nan() || x > hi {
                continue;
            }
            if (a - x).abs() <= ON_ISO && (b - x).abs() <= ON_ISO {
                // Along the iso-line: the neighbouring edges cross it.
                continue;
            }
            // f(t) = coordinate - x, continuous on the segment.
            let f = |t: f64| wrapped_diff(coord(plan.eval(s0.edge, t)).0, x0);
            let (mut t0, mut t1) = (s0.t, s1.t);
            let mut f0 = a - x;
            if f0.abs() <= ON_ISO {
                t1 = t0;
            } else if (b - x).abs() <= ON_ISO {
                t0 = t1;
            } else {
                for _ in 0..64 {
                    let tm = 0.5 * (t0 + t1);
                    let fm = f(tm);
                    if fm == 0.0 {
                        t0 = tm;
                        t1 = tm;
                        break;
                    }
                    if (fm > 0.0) == (f0 > 0.0) {
                        t0 = tm;
                        f0 = fm;
                    } else {
                        t1 = tm;
                    }
                }
            }
            let mut t = 0.5 * (t0 + t1);
            if plan.edges[s0.edge].ends.is_none() && Some(t) == plan.period(s0.edge) {
                // The same point of a ring, evaluated without rounding.
                t = 0.0;
            }
            let point = plan.eval(s0.edge, t);
            if out
                .iter()
                .any(|c| c.lp == lp && c.point.dist(point) <= 10.0 * SNAP)
            {
                continue;
            }
            out.push(Crossing {
                lp,
                edge: s0.edge,
                t,
                point,
                along: coord(point).1,
            });
        }
    }
    out
}

/// The next crossing after `from` moving along the iso-line in direction
/// `dir` (cyclically when `periodic`).
pub(super) fn next_along(cr: &[Crossing], from: usize, dir: f64, periodic: bool) -> Option<usize> {
    let a = cr[from];
    let mut best: Option<(usize, f64)> = None;
    for (i, c) in cr.iter().enumerate() {
        if i == from || c.point.dist(a.point) <= 10.0 * SNAP {
            continue;
        }
        let d = dir * (c.along - a.along);
        let d = if periodic { wrap(d) } else { d };
        if d > 0.0 && best.is_none_or(|(_, bd)| d < bd) {
            best = Some((i, d));
        }
    }
    best.map(|b| b.0)
}

/// A crossing on loop `a` whose next crossing along `dir` is on loop `b`.
pub(super) fn pick_band(
    cr: &[Crossing],
    a: usize,
    b: usize,
    dir: f64,
    periodic: bool,
) -> Option<(usize, usize)> {
    (0..cr.len())
        .filter(|&i| cr[i].lp == a)
        .find_map(|i| match next_along(cr, i, dir, periodic) {
            Some(j) if cr[j].lp == b => Some((i, j)),
            _ => None,
        })
}

/// A crossing on loop `a` with nothing beyond it along `dir`.
pub(super) fn pick_pole(cr: &[Crossing], a: usize, dir: f64) -> Option<usize> {
    (0..cr.len()).find(|&i| cr[i].lp == a && next_along(cr, i, dir, false).is_none())
}

/// Candidate seam angles: vertex angles of the loops of interest first, then
/// a fixed fan.
pub(super) fn u_candidates(
    plan: &Plan<'_>,
    loops: &[&[PUse]],
    kind: Kind<'_>,
    frame: &Frame,
) -> Vec<f64> {
    let mut out = Vec::new();
    for l in loops {
        for &u in *l {
            if let Some(v) = plan.use_start(u) {
                out.push(uv(kind, frame, plan.vertices[v]).0);
            }
        }
    }
    out.extend((0..32).map(|k| f64::from(k) * (TAU / 32.0)));
    out
}

pub(super) fn fail(face: usize, reason: &'static str) -> StepWriteError {
    StepWriteError::PeriodicFace { face, reason }
}

pub(super) fn edge_loops(plan: &Plan<'_>, fx: usize) -> Vec<Vec<PUse>> {
    plan.faces[fx]
        .bounds
        .iter()
        .filter_map(|b| match b {
            PBound::Edges(uses) => Some(uses.clone()),
            PBound::Vertex(_) => None,
        })
        .collect()
}

/// Rotate a loop so it starts with the use leaving vertex `h`.
fn starting_at(plan: &Plan<'_>, uses: &[PUse], h: usize) -> Option<Vec<PUse>> {
    let i = uses.iter().position(|&u| plan.use_start(u) == Some(h))?;
    Some(uses[i..].iter().chain(&uses[..i]).copied().collect())
}

/// Replace loops `a` and `b` of face `fx` by one loop through `seam`
/// (from `ha` on `a` to `hb` on `b`), or close loop `a` through a seam to a
/// pole when `b` is `None`.
pub(super) fn join(
    plan: &mut Plan<'_>,
    fx: usize,
    a: usize,
    b: Option<usize>,
    ha: usize,
    hb: usize,
    seam: usize,
) -> Result<(), StepWriteError> {
    let loops = edge_loops(plan, fx);
    let broken = || fail(fx, "seam end is not on its loop");
    let mut joined = starting_at(plan, &loops[a], ha).ok_or_else(broken)?;
    joined.push(PUse {
        edge: seam,
        forward: true,
    });
    if let Some(b) = b {
        joined.extend(starting_at(plan, &loops[b], hb).ok_or_else(broken)?);
    }
    joined.push(PUse {
        edge: seam,
        forward: false,
    });
    let mut bounds = vec![PBound::Edges(joined)];
    for (i, l) in loops.into_iter().enumerate() {
        if i != a && Some(i) != b {
            bounds.push(PBound::Edges(l));
        }
    }
    plan.faces[fx].bounds = bounds;
    Ok(())
}

/// Plan the seams of face `fx` (no-op on planes).
pub(super) fn plan_face(plan: &mut Plan<'_>, fx: usize) -> Result<(), StepWriteError> {
    let surface = plan.surface(plan.faces[fx].surface);
    let sign = match plan.faces[fx].sense {
        Sense::Forward => 1.0,
        Sense::Reversed => -1.0,
    };
    match surface {
        BrepSurface::Cylinder(c) => axial_face(plan, fx, sign, *c.frame(), &|f| {
            Cylinder::new(f, c.radius()).ok().map(BrepSurface::Cylinder)
        }),
        BrepSurface::Cone(c) => axial_face(plan, fx, sign, *c.frame(), &|f| {
            Cone::new(f, c.radius(), c.half_angle())
                .ok()
                .map(BrepSurface::Cone)
        }),
        BrepSurface::Sphere(s) => sphere_face(plan, fx, sign, &s),
        BrepSurface::Torus(t) => torus_face(plan, fx, sign, &t),
        BrepSurface::Spline(handle) => patch::plan_face(plan, fx, sign, handle),
        _ => Ok(()),
    }
}

fn traces_of(
    plan: &Plan<'_>,
    loops: &[Vec<PUse>],
    kind: Kind<'_>,
    frame: &Frame,
    sign: f64,
) -> Option<Vec<Trace>> {
    loops
        .iter()
        .map(|l| trace(plan, l, kind, frame, sign))
        .collect()
}

/// The `+1` and `−1` winding loops of a band, if the windings are exactly
/// one such pair.
pub(super) fn band_pair(windings: &[i64]) -> Option<(usize, usize)> {
    let wrapping: Vec<usize> = (0..windings.len()).filter(|&i| windings[i] != 0).collect();
    match wrapping[..] {
        [i, j] if windings[i] == 1 && windings[j] == -1 => Some((i, j)),
        [i, j] if windings[i] == -1 && windings[j] == 1 => Some((j, i)),
        _ => None,
    }
}

fn axial_face(
    plan: &mut Plan<'_>,
    fx: usize,
    sign: f64,
    frame: Frame,
    make: &dyn Fn(Frame) -> Option<BrepSurface>,
) -> Result<(), StepWriteError> {
    let kind = Kind::Axial;
    let loops = edge_loops(plan, fx);
    let traces =
        traces_of(plan, &loops, kind, &frame, sign).ok_or(fail(fx, "boundary cannot be traced"))?;
    let windings: Vec<i64> = traces.iter().map(|t| t.ku).collect();
    if windings.iter().all(|&k| k == 0) {
        return Ok(());
    }
    let (a, b) = band_pair(&windings).ok_or(fail(fx, "loops do not form a band"))?;
    for u0 in u_candidates(plan, &[&loops[a], &loops[b]], kind, &frame) {
        let cr = crossings(plan, &traces, kind, &frame, Iso::U(u0));
        let Some((ia, ib)) = pick_band(&cr, a, b, 1.0, false) else {
            continue;
        };
        let surface_frame = turned(&frame, u0).ok_or(fail(fx, "degenerate frame"))?;
        let surface = make(surface_frame).ok_or(fail(fx, "degenerate carrier"))?;
        let ha = plan.vertex_at(cr[ia].edge, cr[ia].t);
        let hb = plan.vertex_at(cr[ib].edge, cr[ib].t);
        let (pa, pb) = (plan.vertices[ha], plan.vertices[hb]);
        let line = Line::new(pa, pb - pa).map_err(|_| fail(fx, "seam has zero length"))?;
        let seam = plan.add_edge(BrepCurve::Line(line), [ha, hb], (0.0, pa.dist(pb)));
        join(plan, fx, a, Some(b), ha, hb, seam)?;
        plan.faces[fx].surface = SurfaceRef::Own(surface);
        return Ok(());
    }
    // Every ruling meets a window: a seam through the windows.
    let chart = Chart {
        kind,
        frame,
        sign,
        scale: extent(&traces),
    };
    let ruling = |plan: &mut Plan<'_>, _: Iso, ha: usize, hb: usize| {
        let (pa, pb) = (plan.vertices[ha], plan.vertices[hb]);
        let line = Line::new(pa, pb - pa).ok()?;
        Some(plan.add_edge(BrepCurve::Line(line), [ha, hb], (0.0, pa.dist(pb))))
    };
    let ends = [loops[a][0].edge, loops[b][0].edge];
    for u0 in u_candidates(plan, &[&loops[a], &loops[b]], kind, &frame) {
        let mut trial = plan.clone();
        let done = cut::band(&mut trial, fx, &chart, &traces, Iso::U(u0), ends, &ruling);
        if let (Some(()), Some(surface)) = (done, turned(&frame, u0).and_then(make)) {
            *plan = trial;
            plan.faces[fx].surface = SurfaceRef::Own(surface);
            return Ok(());
        }
    }
    Err(fail(fx, "no seam joins the ends of the band"))
}

/// Extent of a face's boundary along `v` (positive).
pub(super) fn extent(traces: &[Trace]) -> f64 {
    let v = || traces.iter().flat_map(|t| &t.samples).map(|s| s.v);
    let span = v().fold(f64::NEG_INFINITY, f64::max) - v().fold(f64::INFINITY, f64::min);
    if span > 0.0 { span } else { 1.0 }
}

/// Seam topology of a sphere face for one axis choice.
#[derive(Debug, Clone, Copy)]
pub(super) enum SphereCase {
    /// No seam.
    Disc,
    /// Seam between the `+1` loop and the `−1` loop.
    Band(usize, usize),
    /// Seam from a loop to the pole on its side (`dir` `+1`: north).
    Pole(usize, f64),
    /// Seam from pole to pole.
    BothPoles,
}

pub(super) fn sphere_case(traces: &[Trace]) -> Option<SphereCase> {
    let windings: Vec<i64> = traces.iter().map(|t| t.ku).collect();
    let disc_left = traces.iter().any(|t| t.ku == 0 && t.area > 0.0);
    let wrapping: Vec<usize> = (0..windings.len()).filter(|&i| windings[i] != 0).collect();
    match wrapping[..] {
        [] if disc_left => Some(SphereCase::Disc),
        [] => Some(SphereCase::BothPoles),
        _ if disc_left => None,
        [i] if windings[i].abs() == 1 => Some(SphereCase::Pole(i, windings[i] as f64)),
        _ => band_pair(&windings).map(|(a, b)| SphereCase::Band(a, b)),
    }
}

/// Candidate sphere axes: the carrier's frame axes, the axes of loops that
/// are single circles, the mean boundary direction, and its perpendiculars.
fn sphere_axes(plan: &Plan<'_>, loops: &[Vec<PUse>], s: &Sphere) -> Vec<Vec3> {
    let f = s.frame();
    let mut axes = vec![f.z(), f.x(), f.y()];
    let mut mean = Vec3::new(0.0, 0.0, 0.0);
    for l in loops {
        if let [u] = l[..]
            && let BrepCurve::Circle(c) = plan.curve(plan.edges[u.edge].curve)
        {
            axes.push(c.frame().z());
        }
        for &u in l {
            let (ta, tb) = plan.window(u);
            for k in 0..8 {
                let t = ta + (tb - ta) * (f64::from(k) / 8.0);
                mean += plan.eval(u.edge, t) - f.origin();
            }
        }
    }
    if let Some(d) = mean.normalized() {
        axes.push(d);
        for e in [f.x(), f.y(), f.z()] {
            if let Some(p) = d.cross(e).normalized() {
                axes.push(p);
            }
        }
    }
    axes
}

fn sphere_face(
    plan: &mut Plan<'_>,
    fx: usize,
    sign: f64,
    s: &Sphere,
) -> Result<(), StepWriteError> {
    let loops = edge_loops(plan, fx);
    let (c, r) = (s.frame().origin(), s.radius());
    if loops.is_empty() {
        // A whole sphere: one vertex loop at the south pole.
        let v = plan.add_vertex(c - s.frame().z() * r);
        plan.faces[fx].bounds = vec![PBound::Vertex(v)];
        return Ok(());
    }
    let kind = Kind::Sphere { radius: r };
    let mut options = Vec::new();
    for (order, axis) in sphere_axes(plan, &loops, s).into_iter().enumerate() {
        let Ok(frame) = Frame::from_z(c, axis) else {
            continue;
        };
        let frame = if order == 0 { *s.frame() } else { frame };
        let Some(traces) = traces_of(plan, &loops, kind, &frame, sign) else {
            continue;
        };
        let Some(case) = sphere_case(&traces) else {
            continue;
        };
        // Fewest seams; a pole-to-pole seam (both poles inside the face)
        // ranks after a band or cap seam, whose loops follow the parameter
        // lines more closely.
        let seams = match case {
            SphereCase::Disc => 0,
            SphereCase::Band(..) | SphereCase::Pole(..) => 1,
            SphereCase::BothPoles => 2,
        };
        let clearance = traces
            .iter()
            .map(|t| t.clearance)
            .fold(f64::INFINITY, f64::min);
        let bent = off_parameter_lines(plan, &loops, &frame);
        options.push((bent, seams, clearance, order, frame, case, traces));
    }
    options.sort_by(|a, b| {
        a.0.cmp(&b.0)
            .then(a.1.cmp(&b.1))
            .then(b.2.total_cmp(&a.2))
            .then(a.3.cmp(&b.3))
    });
    for (_, _, _, order, frame, case, traces) in options {
        let reframed = |plan: &mut Plan<'_>, frame: Frame| -> Result<(), StepWriteError> {
            let sphere = Sphere::new(frame, r).map_err(|_| fail(fx, "degenerate carrier"))?;
            plan.faces[fx].surface = SurfaceRef::Own(BrepSurface::Sphere(sphere));
            Ok(())
        };
        let interest: Vec<&[PUse]> = match case {
            SphereCase::Band(a, b) => vec![&loops[a], &loops[b]],
            SphereCase::Pole(a, _) => vec![&loops[a]],
            _ => Vec::new(),
        };
        if let SphereCase::Disc = case {
            if order != 0 {
                reframed(plan, frame)?;
            }
            return Ok(());
        }
        for u0 in u_candidates(plan, &interest, kind, &frame) {
            let cr = crossings(plan, &traces, kind, &frame, Iso::U(u0));
            let Some(f0) = turned(&frame, u0) else {
                continue;
            };
            let pole = |dir: f64| c + f0.z() * (r * dir);
            match case {
                SphereCase::Band(a, b) => {
                    let Some((ia, ib)) = pick_band(&cr, a, b, 1.0, false) else {
                        continue;
                    };
                    let ha = plan.vertex_at(cr[ia].edge, cr[ia].t);
                    let hb = plan.vertex_at(cr[ib].edge, cr[ib].t);
                    let seam = meridian(plan, fx, &f0, r, ha, hb)?;
                    join(plan, fx, a, Some(b), ha, hb, seam)?;
                }
                SphereCase::Pole(a, dir) => {
                    let Some(ia) = pick_pole(&cr, a, dir) else {
                        continue;
                    };
                    let ha = plan.vertex_at(cr[ia].edge, cr[ia].t);
                    let hp = plan.add_vertex(pole(dir));
                    let seam = meridian(plan, fx, &f0, r, ha, hp)?;
                    join(plan, fx, a, None, ha, hp, seam)?;
                }
                SphereCase::BothPoles => {
                    if !cr.is_empty() {
                        continue;
                    }
                    let south = plan.add_vertex(pole(-1.0));
                    let north = plan.add_vertex(pole(1.0));
                    let seam = meridian(plan, fx, &f0, r, south, north)?;
                    let mut bounds = vec![PBound::Edges(vec![
                        PUse {
                            edge: seam,
                            forward: true,
                        },
                        PUse {
                            edge: seam,
                            forward: false,
                        },
                    ])];
                    bounds.extend(loops.iter().cloned().map(PBound::Edges));
                    plan.faces[fx].bounds = bounds;
                }
                SphereCase::Disc => {}
            }
            return reframed(plan, f0);
        }
    }
    Err(fail(fx, "no seam position avoids the other loops"))
}

/// Boundary uses of a sphere face that are not parameter lines of the
/// sphere framed by `frame`: anything but a parallel (a circle about the
/// axis) or a meridian (a great circle through the poles). A consumer must
/// approximate the parameter curve of such an edge, so its reading of the
/// face is only as exact as that approximation.
fn off_parameter_lines(plan: &Plan<'_>, loops: &[Vec<PUse>], frame: &Frame) -> usize {
    const PARALLEL: f64 = 1e-12;
    let (c, z) = (frame.origin(), frame.z());
    loops
        .iter()
        .flatten()
        .filter(|u| match plan.curve(plan.edges[u.edge].curve) {
            BrepCurve::Circle(k) => {
                let (o, n) = (k.frame().origin(), k.frame().z());
                let scale = k.radius().max((o - c).norm());
                let parallel =
                    n.cross(z).norm() <= PARALLEL && (o - c).cross(z).norm() <= PARALLEL * scale;
                let meridian = n.dot(z).abs() <= PARALLEL && (o - c).norm() <= PARALLEL * scale;
                !(parallel || meridian)
            }
            _ => true,
        })
        .count()
}

/// A seam along the meridian `u = 0` of `frame` from vertex `from` to vertex
/// `to` (latitude increasing or decreasing as they lie).
fn meridian(
    plan: &mut Plan<'_>,
    fx: usize,
    frame: &Frame,
    r: f64,
    from: usize,
    to: usize,
) -> Result<usize, StepWriteError> {
    let c = frame.origin();
    let lat = |p: Point3| {
        let d = p - c;
        math::atan2(d.dot(frame.z()), d.dot(frame.x()))
    };
    let (la, lb) = (lat(plan.vertices[from]), lat(plan.vertices[to]));
    let up = if lb >= la { 1.0 } else { -1.0 };
    let y = frame.z() * up;
    let circle_frame =
        Frame::new(c, frame.x().cross(y), frame.x()).map_err(|_| fail(fx, "degenerate seam"))?;
    let circle = Circle::new(circle_frame, r).map_err(|_| fail(fx, "degenerate seam"))?;
    Ok(plan.add_edge(BrepCurve::Circle(circle), [from, to], (la * up, lb * up)))
}

fn torus_face(plan: &mut Plan<'_>, fx: usize, sign: f64, t: &Torus) -> Result<(), StepWriteError> {
    let (big, small) = (t.major_radius(), t.minor_radius());
    let kind = Kind::Torus { major: big };
    let frame = *t.frame();
    let loops = edge_loops(plan, fx);
    let traces =
        traces_of(plan, &loops, kind, &frame, sign).ok_or(fail(fx, "boundary cannot be traced"))?;
    if traces.iter().any(|t| t.ku != 0 && t.kv != 0) {
        return Err(fail(fx, "a loop winds around both torus directions"));
    }
    let ku: Vec<i64> = traces.iter().map(|t| t.ku).collect();
    let kv: Vec<i64> = traces.iter().map(|t| t.kv).collect();
    let any_u = ku.iter().any(|&k| k != 0);
    let any_v = kv.iter().any(|&k| k != 0);
    let disc_left = traces
        .iter()
        .any(|t| t.ku == 0 && t.kv == 0 && t.area > 0.0);
    let tube =
        |plan: &mut Plan<'_>, u0: f64, from: usize, to: usize| -> Result<usize, StepWriteError> {
            // The tube circle at `u0`, parameterized by the torus `v`.
            let f0 = turned(&frame, u0).ok_or(fail(fx, "degenerate frame"))?;
            let centre = f0.origin() + f0.x() * big;
            let cf = Frame::new(centre, f0.x().cross(f0.z()), f0.x())
                .map_err(|_| fail(fx, "degenerate seam"))?;
            let circle = Circle::new(cf, small).map_err(|_| fail(fx, "degenerate seam"))?;
            let v_of = |p: Point3| uv(kind, &f0, p).1;
            let va = if from == usize::MAX {
                0.0
            } else {
                v_of(plan.vertices[from])
            };
            let span = if from == to {
                TAU
            } else {
                wrap(v_of(plan.vertices[to]) - va)
            };
            let (from, to) = if from == usize::MAX {
                (to, to)
            } else {
                (from, to)
            };
            Ok(plan.add_edge(BrepCurve::Circle(circle), [from, to], (va, va + span)))
        };
    // A stretch of either seam between two vertices, for faces whose windows
    // no uninterrupted seam avoids.
    let stretch = |plan: &mut Plan<'_>, iso: Iso, from: usize, to: usize| match iso {
        Iso::U(u0) => tube(plan, u0, from, to).ok(),
        Iso::V(_) => {
            let ring = Frame::new(frame.origin(), frame.z(), frame.x()).ok()?;
            let circle = Circle::new(ring, big + small).ok()?;
            let u_of = |v: usize| uv(kind, &frame, plan.vertices[v]).0;
            let ua = u_of(from);
            let span = if from == to { TAU } else { wrap(u_of(to) - ua) };
            Some(plan.add_edge(BrepCurve::Circle(circle), [from, to], (ua, ua + span)))
        }
    };
    let chart = Chart {
        kind,
        frame,
        sign,
        scale: 1.0,
    };
    let framed = |u0: f64| {
        let torus = Torus::new(turned(&frame, u0)?, big, small).ok()?;
        Some(SurfaceRef::Own(BrepSurface::Torus(torus)))
    };
    if any_u && !any_v {
        let (a, b) = band_pair(&ku).ok_or(fail(fx, "loops do not form a band"))?;
        for u0 in u_candidates(plan, &[&loops[a], &loops[b]], kind, &frame) {
            let cr = crossings(plan, &traces, kind, &frame, Iso::U(u0));
            let Some((ia, ib)) = pick_band(&cr, a, b, 1.0, true) else {
                continue;
            };
            let f0 = turned(&frame, u0).ok_or(fail(fx, "degenerate frame"))?;
            let torus = Torus::new(f0, big, small).map_err(|_| fail(fx, "degenerate carrier"))?;
            let ha = plan.vertex_at(cr[ia].edge, cr[ia].t);
            let hb = plan.vertex_at(cr[ib].edge, cr[ib].t);
            let seam = tube(plan, u0, ha, hb)?;
            join(plan, fx, a, Some(b), ha, hb, seam)?;
            plan.faces[fx].surface = SurfaceRef::Own(BrepSurface::Torus(torus));
            return Ok(());
        }
        let ends = [loops[a][0].edge, loops[b][0].edge];
        for u0 in u_candidates(plan, &[&loops[a], &loops[b]], kind, &frame) {
            let mut trial = plan.clone();
            let done = cut::band(&mut trial, fx, &chart, &traces, Iso::U(u0), ends, &stretch);
            if let (Some(()), Some(surface)) = (done, framed(u0)) {
                *plan = trial;
                plan.faces[fx].surface = surface;
                return Ok(());
            }
        }
        return Err(fail(fx, "no seam joins the ends of the band"));
    }
    if any_v && !any_u {
        // Seam along the outer equator `v = 0`, from the loop the face lies
        // on the `−u` side of.
        let (a, b) = band_pair(&kv).ok_or(fail(fx, "loops do not form a tube band"))?;
        let cr = crossings(plan, &traces, kind, &frame, Iso::V(0.0));
        let Some((ia, ib)) = pick_band(&cr, a, b, -1.0, true) else {
            let ends = [loops[a][0].edge, loops[b][0].edge];
            return cut::band(plan, fx, &chart, &traces, Iso::V(0.0), ends, &stretch).ok_or(fail(
                fx,
                "the outer equator does not join the ends of the tube band",
            ));
        };
        let ha = plan.vertex_at(cr[ia].edge, cr[ia].t);
        let hb = plan.vertex_at(cr[ib].edge, cr[ib].t);
        let u_of = |p: Point3| uv(kind, &frame, p).0;
        let (ua, ub) = (u_of(plan.vertices[ha]), u_of(plan.vertices[hb]));
        let ef = Frame::new(frame.origin(), -frame.z(), frame.x())
            .map_err(|_| fail(fx, "degenerate seam"))?;
        let circle = Circle::new(ef, big + small).map_err(|_| fail(fx, "degenerate seam"))?;
        // On `ef` the parameter is `−u`.
        let seam = plan.add_edge(
            BrepCurve::Circle(circle),
            [ha, hb],
            (-ua, -ua + wrap(ua - ub)),
        );
        return join(plan, fx, a, Some(b), ha, hb, seam);
    }
    if disc_left {
        return Ok(());
    }
    // The whole torus, or the torus minus discs: both seams through one
    // vertex on the outer equator.
    let equator_free = crossings(plan, &traces, kind, &frame, Iso::V(0.0)).is_empty();
    for u0 in u_candidates(plan, &[], kind, &frame) {
        if !equator_free || !crossings(plan, &traces, kind, &frame, Iso::U(u0)).is_empty() {
            continue;
        }
        let f0 = turned(&frame, u0).ok_or(fail(fx, "degenerate frame"))?;
        let torus = Torus::new(f0, big, small).map_err(|_| fail(fx, "degenerate carrier"))?;
        let v = plan.add_vertex(f0.origin() + f0.x() * (big + small));
        let a = tube(plan, u0, usize::MAX, v)?;
        let ef =
            Frame::new(f0.origin(), f0.z(), f0.x()).map_err(|_| fail(fx, "degenerate seam"))?;
        let circle = Circle::new(ef, big + small).map_err(|_| fail(fx, "degenerate seam"))?;
        let b = plan.add_edge(BrepCurve::Circle(circle), [v, v], (0.0, TAU));
        // Counter-clockwise around the parameter rectangle seen from outside:
        // `+u, +v, −u, −v` on a forward face, the mirror on a reversed one.
        let order = if sign > 0.0 {
            [(b, true), (a, true), (b, false), (a, false)]
        } else {
            [(a, true), (b, true), (a, false), (b, false)]
        };
        let uses = order.map(|(edge, forward)| PUse { edge, forward }).to_vec();
        let mut bounds = vec![PBound::Edges(uses)];
        bounds.extend(loops.iter().cloned().map(PBound::Edges));
        plan.faces[fx].bounds = bounds;
        plan.faces[fx].surface = SurfaceRef::Own(BrepSurface::Torus(torus));
        return Ok(());
    }
    for u0 in u_candidates(plan, &[], kind, &frame) {
        let Some(f0) = turned(&frame, u0) else {
            continue;
        };
        let x = f0.origin() + f0.x() * (big + small);
        let mut trial = plan.clone();
        let done = cut::whole_torus(&mut trial, fx, &chart, &traces, u0, x, &stretch);
        if let (Some(()), Some(surface)) = (done, framed(u0)) {
            *plan = trial;
            plan.faces[fx].surface = surface;
            return Ok(());
        }
    }
    Err(fail(fx, "no pair of seams opens the torus face"))
}
