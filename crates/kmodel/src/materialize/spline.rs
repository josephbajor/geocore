//! Spline carriers in the store.
//!
//! A spline surface is stored with its own poles, weights and knots and an
//! edge on a spline with its own curve: nothing is refitted. Every fin of a
//! face on a spline surface has a pcurve in the edge's parameter, the
//! quintic panels of [`crate::freeform::trace`], whose lift is proven within
//! [`ACCURACY`] of the edge at every parameter; an edge without such a proof
//! is refused.
//!
//! What the store requires of closed directions and poles:
//!
//! * a spline curve has no parameter outside its domain, so no edge runs
//!   across the start of a closed one, and a whole closed curve is an edge
//!   from one vertex back to it;
//! * a pcurve is evaluated inside the surface's domain, so no edge runs
//!   across the seam of a closed spline surface;
//! * a face without loops is admitted on a sphere or a torus only, so a
//!   whole closed spline surface is cut open along its seams;
//! * an edge that ends at a pole needs nothing: its pcurve ends on the side
//!   that is the pole.
//!
//! [`cut`] brings a form into that shape by adding vertices and seam edges.
//! [`crate::extract`] removes both again. A loop around a closed direction
//! leaves the domain on one side and enters it on the other; the checker
//! does not chain pcurves, and a face is not cut along the seam it crosses.

use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;
use std::sync::Arc as Shared;

use kcore::tolerance::LINEAR_RESOLUTION;
use kgeom::curve2d::NurbsCurve2d;
use kgeom::nurbs::NurbsCurve;
use kgeom::vec::{Point2, Point3};
use ktopo::entity::{FaceDomain, PcurveChart, Sense};
use ktopo::geom::{Curve2dGeom, SurfaceGeom};

use super::MaterializeError;
use super::charts::{FacePlan, FinPlan};
use crate::brep::{
    Brep, BrepCurve, BrepEdge, BrepLoop, BrepSurface, BrepVertex, CurveIx, EdgeIx, EdgeSpan,
    EdgeUse, FaceIx, SurfaceIx, VertexIx,
};
use crate::freeform::arc::Arc;
use crate::freeform::form::Form;
use crate::freeform::ring::{minus, norm, point};
use crate::freeform::trace::{DEGREE, Panel, Trace, trace};
use crate::freeform::{SplineCurve, SplineSurface, make};
use crate::ssi::num::Iv;

/// Proven bound, in metres, on the distance of a lifted pcurve from its edge
/// at the same parameter.
pub(super) const ACCURACY: f64 = 1.0e-9;

/// Bound the panels of a trace are refined to where the edge allows it.
const AIM: f64 = 0.25 * ACCURACY;

/// Longest end of an edge, in metres, that may lie beyond a seam: rounding
/// of the vertex. Its pcurve stays on the seam.
const STUB: f64 = 0.1 * ACCURACY;

/// Room left between a pcurve and the ends of the domain, relative to them:
/// more than the rounding of a quintic's evaluation.
const ROOM: f64 = 16.0 * f64::EPSILON;

const NO_PCURVE: &str =
    "no pcurve of the edge on the spline surface within the store's accuracy of 1e-9";

fn geometry(face: FaceIx, edge: EdgeIx, reason: &'static str) -> MaterializeError {
    MaterializeError::Geometry {
        face,
        edge: Some(edge),
        reason,
    }
}

fn spline_surface(brep: &Brep, surface: SurfaceIx) -> Option<&Shared<SplineSurface>> {
    match brep.surfaces.get(surface.0)? {
        BrepSurface::Spline(handle) => brep.splines.surface(*handle),
        _ => None,
    }
}

fn spline_curve(brep: &Brep, curve: CurveIx) -> Option<&Shared<SplineCurve>> {
    match brep.curves.get(curve.0)? {
        BrepCurve::Spline(handle) => brep.splines.curve(*handle),
        _ => None,
    }
}

/// Whether `face` lies on a spline surface.
pub(super) fn applies(brep: &Brep, face: FaceIx) -> bool {
    let face = brep.faces.get(face.0);
    face.is_some_and(|face| spline_surface(brep, face.surface).is_some())
}

/// The range of an edge: one period from the carrier's start for a ring.
fn range_of(brep: &Brep, edge: &BrepEdge) -> Option<(f64, f64)> {
    match edge.span {
        EdgeSpan::Bounded { range, .. } => Some(range),
        EdgeSpan::Ring => match spline_curve(brep, edge.curve) {
            Some(spline) => Some(spline.domain()),
            None => Some((0.0, brep.curves.get(edge.curve.0)?.period()?)),
        },
    }
}

fn follow(brep: &Brep, edge: EdgeIx, surface: SurfaceIx) -> Option<Trace> {
    let record = brep.edges.get(edge.0)?;
    let arc = Arc::of(brep.curves.get(record.curve.0)?, &brep.splines)?;
    let surface = spline_surface(brep, surface)?;
    trace(surface, &arc, range_of(brep, record)?, ACCURACY, AIM).ok()
}

/// Traces of a form's edges on its spline surfaces: the incidence bounds and
/// the pcurves use the same ones.
#[derive(Default)]
pub(super) struct Traces(RefCell<HashMap<(EdgeIx, SurfaceIx), Found>>);

/// A trace, or that there is none.
type Found = Option<Rc<Trace>>;

impl Traces {
    fn of(&self, brep: &Brep, edge: EdgeIx, surface: SurfaceIx) -> Option<Rc<Trace>> {
        let known = self.0.borrow().get(&(edge, surface)).cloned();
        known.unwrap_or_else(|| {
            let found = follow(brep, edge, surface).map(Rc::new);
            self.0.borrow_mut().insert((edge, surface), found.clone());
            found
        })
    }

    fn forget(&self, edge: EdgeIx) {
        self.0.borrow_mut().retain(|key, _| key.0 != edge);
    }
}

/// The form with every edge cut where the store needs a vertex and every
/// whole closed spline surface cut along its seams; `None` when nothing is
/// to be cut. Edges keep their index, further pieces follow at the end.
/// `traces` holds those of the result that are already known.
pub(super) fn cut(brep: &Brep, traces: &Traces) -> Result<Option<Brep>, MaterializeError> {
    if !brep.has_splines() {
        return Ok(None);
    }
    let mut users: Vec<Vec<FaceIx>> = vec![Vec::new(); brep.edges.len()];
    for (index, face) in brep.faces.iter().enumerate() {
        let closed = spline_surface(brep, face.surface)
            .is_some_and(|s| (0..2).any(|k| s.period(k).is_some()));
        for use_ in face.loops.iter().flat_map(|loop_| &loop_.uses) {
            if let (true, Some(users)) = (closed, users.get_mut(use_.edge.0)) {
                users.push(FaceIx(index));
            }
        }
    }
    let mut out: Option<Brep> = None;
    for (index, users) in users.iter().enumerate() {
        let stops = stops_of(brep, EdgeIx(index), users, traces)?;
        if !stops.is_empty() {
            let edge = EdgeIx(index);
            let out = out.get_or_insert_with(|| brep.clone());
            let whole = range_of(brep, &brep.edges[index]);
            divide(out, edge, &stops);
            // A ring that gets a vertex at its start keeps its range.
            if range_of(out, &out.edges[index]) != whole {
                traces.forget(edge);
            }
        }
    }
    for index in 0..brep.faces.len() {
        let face = &brep.faces[index];
        if face.loops.is_empty()
            && let Some(surface) = spline_surface(brep, face.surface)
        {
            let surface = surface.clone();
            open_up(
                out.get_or_insert_with(|| brep.clone()),
                FaceIx(index),
                &surface,
            )?;
        }
    }
    Ok(out)
}

/// The parameters at which an edge has to be cut, increasing. A ring is cut
/// at its first stop, which may be its start.
fn stops_of(
    brep: &Brep,
    edge: EdgeIx,
    users: &[FaceIx],
    traces: &Traces,
) -> Result<Vec<f64>, MaterializeError> {
    let record = &brep.edges[edge.0];
    let ring = record.span == EdgeSpan::Ring;
    let Some((lo, hi)) = range_of(brep, record) else {
        return Ok(Vec::new());
    };
    let mut stops = Vec::new();
    if let Some(spline) = spline_curve(brep, record.curve)
        && let Some(period) = spline.period()
    {
        if ring {
            stops.push(lo);
        } else {
            let start = spline.domain().0;
            let next = start + ((lo - start) / period).floor() * period + period;
            stops.extend((lo < next && next < hi).then_some(next));
        }
    }
    let arc = Arc::of(&brep.curves[record.curve.0], &brep.splines);
    let short = |a: f64, b: f64| {
        a >= b || (arc.as_ref()).is_some_and(|arc| arc.speed((a, b)) * (b - a) <= STUB)
    };
    for &face in users {
        let surface = brep.faces[face.0].surface;
        let path = traces
            .of(brep, edge, surface)
            .ok_or_else(|| geometry(face, edge, NO_PCURVE))?;
        for pair in path.panels.windows(2) {
            if pair[0].turns != pair[1].turns {
                stops.push(pair[0].b);
            }
        }
        if let (true, Some(surface), Some(first), Some(last)) = (
            ring,
            spline_surface(brep, surface),
            path.panels.first(),
            path.panels.last(),
        ) {
            // A ring that starts on the seam and comes back from the other
            // side of it.
            let (a, b) = (first.end(false), last.end(true));
            let across = (0..2).any(|k| {
                surface
                    .period(k)
                    .is_some_and(|p| (a[k] - b[k]).abs() > 0.5 * p)
            });
            stops.extend(across.then_some(lo));
        }
    }
    stops.sort_by(f64::total_cmp);
    stops.dedup_by(|b, a| short(*a, *b));
    if ring {
        // The end of a ring is its start.
        if stops.len() > 1 && short(stops[stops.len() - 1], hi) && short(lo, stops[0]) {
            stops.pop();
        }
    } else {
        stops.retain(|&t| !short(lo, t) && !short(t, hi));
    }
    Ok(stops)
}

/// Cut an edge at `stops`: a ring into as many pieces, a bounded edge into
/// one more.
fn divide(out: &mut Brep, edge: EdgeIx, stops: &[f64]) {
    let record = out.edges[edge.0].clone();
    let added: Vec<VertexIx> = stops
        .iter()
        .map(|&t| {
            let point = out.curve_point(record.curve, t);
            out.vertices.push(BrepVertex {
                point,
                source: None,
            });
            VertexIx(out.vertices.len() - 1)
        })
        .collect();
    let (mut at, mut ends) = (stops.to_vec(), added);
    match record.span {
        EdgeSpan::Bounded { range, vertices } => {
            at.insert(0, range.0);
            at.push(range.1);
            ends.insert(0, vertices[0]);
            ends.push(vertices[1]);
        }
        EdgeSpan::Ring => {
            let (first, period) = (at[0], out.curves[record.curve.0].period().unwrap_or(0.0));
            let mut last = first + period;
            // A range may not exceed the period by rounding.
            while last - first > period {
                last = last.next_down();
            }
            at.push(last);
            ends.push(ends[0]);
        }
    }
    let spline = spline_curve(out, record.curve).cloned();
    let pieces: Vec<BrepEdge> = at
        .windows(2)
        .zip(ends.windows(2))
        .map(|(t, v)| {
            let mut range = (t[0], t[1]);
            if let Some(spline) = &spline
                && let Some(period) = spline.period()
            {
                // Into the domain, onto its ends where the cut is there.
                let (start, stop) = spline.domain();
                let shift = ((0.5 * (range.0 + range.1) - start) / period).floor() * period;
                range = (
                    (range.0 - shift).clamp(start, stop),
                    (range.1 - shift).clamp(start, stop),
                );
            }
            BrepEdge {
                curve: record.curve,
                span: EdgeSpan::Bounded {
                    range,
                    vertices: [v[0], v[1]],
                },
                sources: record.sources.clone(),
            }
        })
        .collect();
    let mut names = vec![edge];
    for (index, piece) in pieces.into_iter().enumerate() {
        if index == 0 {
            out.edges[edge.0] = piece;
        } else {
            out.edges.push(piece);
            names.push(EdgeIx(out.edges.len() - 1));
        }
    }
    if names.len() == 1 {
        return;
    }
    for loop_ in out.faces.iter_mut().flat_map(|face| &mut face.loops) {
        if !loop_.uses.iter().any(|use_| use_.edge == edge) {
            continue;
        }
        let mut uses = Vec::with_capacity(loop_.uses.len() + names.len());
        for use_ in &loop_.uses {
            if use_.edge != edge {
                uses.push(*use_);
                continue;
            }
            let sense = use_.sense;
            let piece = |&edge: &EdgeIx| EdgeUse { edge, sense };
            match sense {
                Sense::Forward => uses.extend(names.iter().map(piece)),
                Sense::Reversed => uses.extend(names.iter().rev().map(piece)),
            }
        }
        loop_.uses = uses;
    }
}

/// Bound a face that is a whole closed spline surface by its seams: from
/// pole to pole and back, or once along each closed direction and back.
fn open_up(out: &mut Brep, face: FaceIx, surface: &SplineSurface) -> Result<(), MaterializeError> {
    let refused = |reason| MaterializeError::ChartLayout { face, reason };
    let seam = |out: &mut Brep, along: usize, vertices: [VertexIx; 2]| {
        let curve = make::side(surface, 1 - along)
            .map_err(|_| refused("the seam of a closed spline surface is no carrier"))?;
        let range = curve.domain();
        let carrier = out.splines.add_curve(curve);
        out.curves.push(carrier);
        out.edges.push(BrepEdge {
            curve: CurveIx(out.curves.len() - 1),
            span: EdgeSpan::Bounded { range, vertices },
            sources: Vec::new(),
        });
        Ok(EdgeIx(out.edges.len() - 1))
    };
    let vertex = |out: &mut Brep, point: Point3| {
        out.vertices.push(BrepVertex {
            point,
            source: None,
        });
        VertexIx(out.vertices.len() - 1)
    };
    let forward = out.faces[face.0].sense == Sense::Forward;
    let one = |edge, sense| EdgeUse { edge, sense };
    let uses = match [0, 1].map(|k| surface.period(k).is_some()) {
        [true, true] => {
            let corner = vertex(out, surface.eval(surface.domain().map(|d| d.0)));
            let along_u = seam(out, 0, [corner; 2])?;
            let along_v = seam(out, 1, [corner; 2])?;
            let [first, second] = if forward {
                [along_u, along_v]
            } else {
                [along_v, along_u]
            };
            vec![
                one(first, Sense::Forward),
                one(second, Sense::Forward),
                one(first, Sense::Reversed),
                one(second, Sense::Reversed),
            ]
        }
        [false, false] => return Err(refused("a face without loops on an open spline surface")),
        [closed_u, _] => {
            let along = usize::from(closed_u);
            let [Some(low), Some(high)] = surface.poles(along) else {
                return Err(refused("a face without loops on an open spline surface"));
            };
            let ends = [vertex(out, low), vertex(out, high)];
            let meridian = seam(out, along, ends)?;
            vec![
                one(meridian, Sense::Forward),
                one(meridian, Sense::Reversed),
            ]
        }
    };
    out.faces[face.0].loops = vec![BrepLoop { uses }];
    Ok(())
}

/// Proven bound on the distance of an edge from a face's surface when either
/// is a spline: `Some(None)` when there is no such bound, `None` when
/// neither is one.
pub(super) fn edge_bound(
    brep: &Brep,
    edge: EdgeIx,
    surface: SurfaceIx,
    tolerance: f64,
    traces: &Traces,
) -> Option<Option<f64>> {
    let record = brep.edges.get(edge.0)?;
    if spline_surface(brep, surface).is_some() {
        return Some(traces.of(brep, edge, surface).map(|path| path.deviation));
    }
    spline_curve(brep, record.curve)?;
    let bound = || {
        let arc = Arc::of(brep.curves.get(record.curve.0)?, &brep.splines)?;
        let form = Form::of(brep.surfaces.get(surface.0)?)?;
        form.deviation(&arc, range_of(brep, record)?, 1e-2 * tolerance)
    };
    Some(bound())
}

/// Proven bound on the distance of a vertex from a spline edge's end; `None`
/// when the carrier is not a spline.
pub(super) fn vertex_bound(brep: &Brep, curve: CurveIx, t: f64, vertex: Point3) -> Option<f64> {
    let spline = spline_curve(brep, curve)?;
    Some(norm(&minus(&spline.over(Iv::pt(t))[0], &point(vertex))).hi())
}

/// The exact pcurve of a spline on a plane, in the spline's own parameter:
/// its poles in the plane's frame.
pub(super) fn on_plane(plane: &kgeom::surface::Plane, spline: &NurbsCurve) -> Option<Curve2dGeom> {
    let flat = |&p: &Point3| {
        let local = plane.frame().to_local(p);
        Point2::new(local.x, local.y)
    };
    NurbsCurve2d::new(
        spline.degree(),
        spline.knots().as_slice().to_vec(),
        spline.points().iter().map(flat).collect(),
        spline.weights().map(<[f64]>::to_vec),
    )
    .ok()
    .map(Curve2dGeom::Nurbs)
}

/// The surface as stored: its own poles, weights and knots. A closed
/// direction is declared periodic when the store's stricter contract (equal
/// first derivatives across the seam) holds, which exchange formats state.
pub(super) fn stored_surface(surface: &SplineSurface) -> SurfaceGeom {
    let mut stored = surface.nurbs().clone();
    for (k, periodic) in [[true, false], [false, true]].into_iter().enumerate() {
        if surface.period(k).is_some()
            && let Ok(declared) = stored
                .clone()
                .with_certified_periodicity(periodic, LINEAR_RESOLUTION)
        {
            stored = declared;
        }
    }
    SurfaceGeom::Nurbs(stored)
}

/// Plan a face on a spline surface: one pcurve per fin, the surface's whole
/// domain as work box.
pub(super) fn plan_face(
    brep: &Brep,
    face: FaceIx,
    traces: &Traces,
) -> Result<FacePlan, MaterializeError> {
    let missing = |reason| MaterializeError::ChartLayout { face, reason };
    let record = brep.faces.get(face.0).ok_or(missing("face index"))?;
    let surface = spline_surface(brep, record.surface).ok_or(missing("spline surface"))?;
    let mut loops = Vec::with_capacity(record.loops.len());
    for loop_ in &record.loops {
        let mut fins = Vec::with_capacity(loop_.uses.len());
        for use_ in &loop_.uses {
            let refused = |reason| geometry(face, use_.edge, reason);
            let edge = brep.edges.get(use_.edge.0).ok_or(refused("edge index"))?;
            let path = (traces.of(brep, use_.edge, record.surface)).ok_or(refused(NO_PCURVE))?;
            let arc = (brep.curves.get(edge.curve.0))
                .and_then(|curve| Arc::of(curve, &brep.splines))
                .ok_or(refused("curve index"))?;
            let ring = edge.span == EdgeSpan::Ring;
            // Interior on the left of the use in the parameter plane.
            let left = use_.sense == record.sense;
            let curve = image(surface, &arc, &path, left, ring).map_err(refused)?;
            let range = kgeom::curve2d::Curve2d::param_range(&curve);
            fins.push(FinPlan {
                edge: use_.edge,
                sense: use_.sense,
                curve: Some(Curve2dGeom::Nurbs(curve)),
                map: (1.0, 0.0),
                range,
                chart: PcurveChart::identity(),
                closure: ring.then_some([0, 0]),
            });
        }
        loops.push(fins);
    }
    let [u, v] = surface.domain();
    let domain = FaceDomain::from_bounds(u.0, u.1, v.0, v.1)
        .map_err(|_| missing("the domain of a spline surface"))?;
    Ok(FacePlan {
        domain: Some(domain),
        loops,
        surface: None,
    })
}

/// The panels of a trace as one quintic spline inside the domain. `left`
/// tells whether the face is on the left of the edge's own direction: an
/// edge along a seam lies on the side of the domain its face is on.
fn image(
    surface: &SplineSurface,
    arc: &Arc,
    path: &Trace,
    left: bool,
    ring: bool,
) -> Result<NurbsCurve2d, &'static str> {
    let mut panels = path.panels.clone();
    keep_inside(arc, &mut panels)?;
    let last = panels.len().checked_sub(1).ok_or(NO_PCURVE)?;
    if panels[..last].iter().any(|panel| panel.poles[1].is_some()) {
        return Err("an edge runs through a pole of its spline surface");
    }
    let domain = surface.domain();
    for (k, &(lo, hi)) in domain.iter().enumerate() {
        let on = |x: f64| panels.iter().all(|p| p.q[k].iter().all(|&q| q == x));
        if surface.period(k).is_none() || !(on(lo) || on(hi)) {
            continue;
        }
        let along = panels[last].end(true)[1 - k] - panels[0].end(false)[1 - k];
        // To the left of `+v` is `−u`, to the left of `+u` is `+v`.
        let high = ((along > 0.0) == left) == (k == 0);
        for panel in &mut panels {
            panel.q[k] = [if high { hi } else { lo }; DEGREE + 1];
        }
    }
    // The store evaluates the pcurve in rounded arithmetic and refuses a
    // result past the domain by one unit in the last place.
    let mut inset = 0.0_f64;
    for (k, (lo, hi)) in domain.into_iter().enumerate() {
        let (low, high) = (lo + ROOM * lo.abs(), hi - ROOM * hi.abs());
        for panel in &mut panels {
            for q in &mut panel.q[k] {
                *q = q.clamp(low, high);
            }
        }
        inset = inset.max(ROOM * lo.abs()).max(ROOM * hi.abs());
    }
    let mut deviation = path.deviation;
    for panel in &panels {
        let moved = slip(surface, panel, Point2::new(inset, inset));
        deviation = deviation.max(panel.deviation + moved);
    }
    let mut knots = vec![panels[0].a; DEGREE + 1];
    let mut poles = vec![at(&panels[0], 0)];
    for (index, panel) in panels.iter().enumerate() {
        // Panels share their joints up to the snapping onto patch borders.
        let start = at(panel, 0);
        let joint = poles[poles.len() - 1];
        if joint != start {
            deviation = deviation.max(panel.deviation + slip(surface, panel, joint - start));
        }
        poles.extend((1..=DEGREE).map(|i| at(panel, i)));
        let count = if index == last { DEGREE + 1 } else { DEGREE };
        knots.extend(core::iter::repeat_n(panel.b, count));
    }
    if ring {
        let (first, end) = (poles[0], poles[poles.len() - 1]);
        if first != end {
            deviation = deviation.max(path.deviation + slip(surface, &panels[last], end - first));
            let count = poles.len();
            poles[count - 1] = first;
        }
    }
    if deviation.is_nan() || deviation > ACCURACY {
        return Err(NO_PCURVE);
    }
    NurbsCurve2d::new(DEGREE, knots, poles, None).map_err(|_| "the pcurve is degenerate")
}

fn at(panel: &Panel, i: usize) -> Point2 {
    Point2::new(panel.q[0][i], panel.q[1][i])
}

/// How far a parameter shift moves a point of the panel's patch at most.
fn slip(surface: &SplineSurface, panel: &Panel, by: kgeom::vec::Vec2) -> f64 {
    let patch = &surface.patches()[surface.patch_index(panel.cell)];
    let d = patch.over(patch.domain(), false).d;
    let part = |k: usize, x: f64| norm(&d[k]) * Iv::pt(x.abs());
    // Twice: the parameters may lie past the patch by rounding.
    2.0 * (part(0, by.x) + part(1, by.y)).hi()
}

/// Pin to the seam what an edge has beyond it at its ends, when that is no
/// longer than [`STUB`].
fn keep_inside(arc: &Arc, panels: &mut Vec<Panel>) -> Result<(), &'static str> {
    let (Some(first), Some(last)) = (panels.first(), panels.last()) else {
        return Err(NO_PCURVE);
    };
    let range = (first.a, last.b);
    let middle = 0.5 * (range.0 + range.1);
    let main = panels.iter().position(|p| p.b >= middle).unwrap_or(0);
    let turns = panels[main].turns;
    let same = |p: &&Panel| p.turns == turns;
    let after = main + panels[main..].iter().take_while(same).count();
    let before = main - panels[..main].iter().rev().take_while(same).count();
    let mut kept: Vec<Panel> = panels[before..after].to_vec();
    let ends = [(range.0, kept[0].a), (kept[kept.len() - 1].b, range.1)];
    for (at_end, (a, b)) in [false, true].into_iter().zip(ends) {
        if a >= b {
            continue;
        }
        let length = arc.speed((a, b)) * (b - a);
        if length.is_nan() || length > STUB {
            return Err("an edge crosses the seam of its closed spline surface next to its end");
        }
        let next = if at_end {
            kept[kept.len() - 1].clone()
        } else {
            kept[0].clone()
        };
        let end = next.end(at_end);
        let stub = Panel {
            a,
            b,
            q: end.map(|x| [x; DEGREE + 1]),
            poles: [None; 2],
            deviation: next.deviation + length,
            ..next
        };
        if stub.deviation > ACCURACY {
            return Err(NO_PCURVE);
        }
        if at_end {
            kept.push(stub)
        } else {
            kept.insert(0, stub)
        }
    }
    *panels = kept;
    Ok(())
}
