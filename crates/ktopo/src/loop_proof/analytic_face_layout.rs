//! Certified interval layouts for multi-loop analytic faces.
//!
//! This proof is deliberately representation-driven rather than
//! constructor-driven. Plane faces may use a convex exact Line2d outer or a
//! full Circle2d outer and any number of bounded Line2d/Circle2d holes whose
//! complete interval envelopes are strictly contained and pairwise separated.
//! Cylinder faces use the intrinsic `S1 x R` topology: two whole-period
//! horizontal rings bound an open axial band, and any number of contractible
//! analytic holes must lie strictly in that band and be pairwise separated
//! modulo the authored u period. Cone and sphere faces use the same band
//! layout (their `u` is the angle about the axis and `v` is not periodic);
//! a torus face bounded by two such rings and no hole is one of the two
//! bands they cut from `S1 x S1`.
//!
//! R1/R6 are preserved throughout. Every accepted relation encloses complete
//! active carriers with outward intervals; no sampled chord stands in for an
//! arc, tolerant joins are consumed only through the independently certified
//! bounded-loop proof, and contact, overlap, nesting, unsupported winding, or
//! unresolved arithmetic fails closed.

use super::periodic_line_loop::{
    certify_piecewise_periodic_line_loop, periodic_line_loop_proof_work,
};
use super::{
    BoundedLoopSpan, LoopSimplicity, Segment2, certify_bounded_analytic_loop_orientation,
    certify_convex_polygon_circle_containment, certify_loop_orientation, certify_loop_simplicity,
    is_one_vertex_full_period_circle_edge, prepare_bounded_analytic_loop, strict_planar_ring,
};
use crate::candidates::{BoxIndex, planar_box};
use crate::entity::{EdgeId, LoopId};
use crate::geom::{Curve2dGeom, SurfaceGeom};
use crate::incidence_authority::{WholeFinIncidence, certify_whole_fin_incidence};
use crate::store::Store;
use kcore::error::{Error, Result};
use kcore::expansion;
use kcore::interval::Interval;
use kcore::math;
use kcore::operation::{
    AccountingMode, BudgetPlan, LimitSpec, OperationScope, ResourceKind, StageId,
};
use kcore::predicates::{Orientation, orient2d};
use kcore::tolerance::LINEAR_RESOLUTION;
use kgeom::aabb::{Aabb2, Aabb3};
use kgeom::curve2d::Circle2d;
use kgeom::param::ParamRange;
use kgeom::vec::Point2;

/// Cumulative structural work for one Full face-loop containment proof.
pub(crate) const FACE_LOOP_CONTAINMENT_WORK: StageId =
    match StageId::new("ktopo.check.face-loop-containment-work") {
        Ok(stage) => stage,
        Err(_) => panic!("valid face-loop containment stage"),
    };

const DEFAULT_FACE_LOOP_CONTAINMENT_WORK: u64 = 1_048_576;
const MAX_CIRCLE_CHUNKS: usize = 64;
const CIRCLE_CHUNK_WIDTH: f64 = 0.125;

/// Default Full-check allowance for analytic face-loop layouts.
pub(crate) fn face_loop_containment_budget() -> BudgetPlan {
    BudgetPlan::new([LimitSpec::new(
        FACE_LOOP_CONTAINMENT_WORK,
        ResourceKind::Work,
        AccountingMode::Cumulative,
        DEFAULT_FACE_LOOP_CONTAINMENT_WORK,
    )])
    .expect("valid face-loop containment budget")
}

/// Deterministic structural allowance for one scoped face-layout proof.
pub(crate) fn face_loop_containment_work(loop_count: usize, fin_count: usize) -> Option<u64> {
    let loops = u64::try_from(loop_count).ok()?;
    let fins = u64::try_from(fin_count).ok()?;
    let loop_pairs = loops.checked_mul(loops.saturating_sub(1))?.checked_div(2)?;
    let periodic_line_work = periodic_line_loop_proof_work(fin_count)?;
    // One loop record; one fin record plus its maximum complete interval
    // cover; three conservative base-fin pair passes for periodic edge/tail
    // identity plus cross-boundary identity; every pair in the three-layer
    // periodic universal cover; every unordered loop pair; and one
    // candidate-outer slot per ordered loop pair. This also dominates the
    // repeated bounded-simplicity consumers on nonperiodic branches.
    loops
        .checked_add(fins.checked_mul(MAX_CIRCLE_CHUNKS as u64)?)?
        .checked_add(periodic_line_work)?
        .checked_add(loop_pairs)?
        .checked_add(loops.checked_mul(loops)?)
}

pub(super) fn charge_face_loop_containment_work(
    scope: &mut OperationScope<'_, '_>,
    loop_count: usize,
    fin_count: usize,
) -> Result<()> {
    let amount = face_loop_containment_work(loop_count, fin_count).ok_or({
        Error::InvalidGeometry {
            reason: "face-loop containment work overflow",
        }
    })?;
    scope
        .ledger_mut()
        .charge(FACE_LOOP_CONTAINMENT_WORK, amount)
        .map_err(Error::from)
}

#[derive(Debug, Clone, Copy)]
struct Box2 {
    u: Interval,
    v: Interval,
}

#[derive(Debug, Clone, Copy)]
struct FullCircle {
    circle: Circle2d,
    center: Point2,
}

#[derive(Debug, Clone, Copy)]
struct LoopEnvelope {
    bounds: Box2,
    full_circle: Option<FullCircle>,
}

#[derive(Debug, Clone)]
struct PeriodicRing {
    loop_id: LoopId,
    edges: Vec<EdgeId>,
    height: Interval,
}

/// Attempt the representation-general analytic layout proof.
pub(super) fn certify_analytic_face_layout(
    store: &Store,
    face_id: crate::entity::FaceId,
) -> Result<bool> {
    let face = store.get(face_id)?;
    match store.get(face.surface)? {
        SurfaceGeom::Plane(_) => certify_plane_layout(store, face_id).map(|outer| outer.is_some()),
        SurfaceGeom::Cylinder(_) | SurfaceGeom::Cone(_) | SurfaceGeom::Sphere(_) => {
            certify_cylinder_layout(store, face_id)
        }
        SurfaceGeom::Torus(_) => certify_torus_band_layout(store, face_id),
        _ => Ok(false),
    }
}

pub(super) fn certify_plane_layout(
    store: &Store,
    face_id: crate::entity::FaceId,
) -> Result<Option<LoopId>> {
    let face = store.get(face_id)?;
    if face.loops.len() < 2 {
        return Ok(face.loops.first().copied());
    }
    let mut envelopes = Vec::with_capacity(face.loops.len());
    for &loop_id in &face.loops {
        let Some(envelope) = prepare_plane_envelope(store, face_id, loop_id)? else {
            return Ok(None);
        };
        envelopes.push(envelope);
    }

    let mut outer = None;
    for candidate in 0..face.loops.len() {
        let contains_all = if let Some(circle) = envelopes[candidate].full_circle {
            envelopes.iter().enumerate().all(|(index, inner)| {
                index == candidate || circle_contains_envelope(circle, *inner)
            })
        } else if let Some((segments, orientation)) =
            strict_planar_ring(store, face.loops[candidate])?
        {
            convex_polygon(&segments, orientation).is_some()
                && envelopes.iter().enumerate().all(|(index, inner)| {
                    index == candidate || polygon_contains_envelope(&segments, orientation, *inner)
                })
        } else {
            false
        };
        if contains_all && outer.replace(candidate).is_some() {
            return Ok(None);
        }
    }
    let Some(outer) = outer else {
        return Ok(None);
    };
    let outer_loop = face.loops[outer];
    envelopes.remove(outer);
    Ok(plane_holes_separated(&envelopes).then_some(outer_loop))
}

/// The `S1 x R` band layout on a cylinder, a cone, or a sphere (whose
/// latitude chart is `S1 x (-π/2, π/2)`): `u` is the angle about the axis
/// with period `2π` and `v` is not periodic, so two disjoint whole-period
/// horizontal rings bound one open band.
fn certify_cylinder_layout(store: &Store, face_id: crate::entity::FaceId) -> Result<bool> {
    let face = store.get(face_id)?;
    if !matches!(
        store.get(face.surface)?,
        SurfaceGeom::Cylinder(_) | SurfaceGeom::Cone(_) | SurfaceGeom::Sphere(_)
    ) {
        return Ok(false);
    }
    let period = core::f64::consts::TAU;
    let mut rings = Vec::with_capacity(2);
    let mut holes = Vec::with_capacity(face.loops.len().saturating_sub(2));
    for &loop_id in &face.loops {
        if let Some(ring) = prepare_periodic_ring(store, face_id, loop_id, [Some(period), None])? {
            rings.push(ring);
            continue;
        }
        if let Some(ring) = certify_piecewise_periodic_line_loop(store, face_id, loop_id)? {
            rings.push(PeriodicRing {
                loop_id,
                edges: ring.edges().to_vec(),
                height: ring.height(),
            });
            continue;
        }
        let Some(envelope) = prepare_bounded_envelope(store, face_id, loop_id)? else {
            return Ok(false);
        };
        holes.push(envelope);
    }
    let [first, second] = rings.as_slice() else {
        return Ok(false);
    };
    if first.loop_id == second.loop_id || first.edges.iter().any(|edge| second.edges.contains(edge))
    {
        return Ok(false);
    }
    let hole_bounds = holes.iter().map(|hole| hole.bounds).collect::<Vec<_>>();
    Ok(certify_periodic_band_layout(
        [first.height, second.height],
        &hole_bounds,
        period,
    ))
}

/// A torus face bounded by exactly two whole-period horizontal rings and no
/// hole. On `S1 x S1` two disjoint `u` rings cut the torus into two open
/// bands, and the face is one of them, whichever the ring senses select;
/// the layout is certified when the ring heights are strictly separated
/// modulo the `v` period.
fn certify_torus_band_layout(store: &Store, face_id: crate::entity::FaceId) -> Result<bool> {
    let face = store.get(face_id)?;
    let SurfaceGeom::Torus(_) = store.get(face.surface)? else {
        return Ok(false);
    };
    let period = core::f64::consts::TAU;
    let [first, second] = face.loops.as_slice() else {
        return Ok(false);
    };
    let (Some(first), Some(second)) = (
        prepare_periodic_ring(store, face_id, *first, [Some(period); 2])?,
        prepare_periodic_ring(store, face_id, *second, [Some(period); 2])?,
    ) else {
        return Ok(false);
    };
    if first.loop_id == second.loop_id || first.edges.iter().any(|edge| second.edges.contains(edge))
    {
        return Ok(false);
    }
    let Some(first_pieces) = canonical_periodic_pieces(first.height, period) else {
        return Ok(false);
    };
    let Some(second_pieces) = canonical_periodic_pieces(second.height, period) else {
        return Ok(false);
    };
    Ok(first_pieces.iter().all(|&left| {
        second_pieces
            .iter()
            .all(|&right| intervals_strictly_separated(left, right))
    }))
}

fn certify_periodic_band_layout(ring_heights: [Interval; 2], holes: &[Box2], period: f64) -> bool {
    let [first, second] = ring_heights;
    let (low, high) = if first.hi() < second.lo() {
        (first, second)
    } else if second.hi() < first.lo() {
        (second, first)
    } else {
        return false;
    };
    for hole in holes {
        let width = Interval::point(hole.u.hi()) - Interval::point(hole.u.lo());
        if !finite_interval(width)
            || width.hi() >= period
            || hole.v.lo() <= low.hi()
            || hole.v.hi() >= high.lo()
        {
            return false;
        }
    }
    periodic_holes_separated(holes, period)
}

/// Whether every two of the envelopes satisfy [`plane_envelopes_separated`].
///
/// Only pairs whose boxes come within `margin` of each other are put to the
/// predicate; it holds for every other one. For two boxes it is their strict
/// separation. Two circles whose boxes are more than `margin` apart along an
/// axis have centers further apart than the sum of the radii by a relative
/// `5e-10`, far more than the few rounding units by which the outward
/// intervals of the predicate widen either side.
fn plane_holes_separated(holes: &[LoopEnvelope]) -> bool {
    let scale = holes
        .iter()
        .flat_map(|hole| [hole.bounds.u, hole.bounds.v])
        .fold(0.0_f64, |scale, range| {
            scale.max(range.lo().abs()).max(range.hi().abs())
        });
    let margin = 1.0e-9 * scale;
    let candidates_only = margin > 1.0e-100;
    let boxes = holes
        .iter()
        .map(|hole| envelope_box(hole.bounds))
        .collect::<Vec<_>>();
    let index = BoxIndex::new(&boxes);
    (0..holes.len()).all(|left| {
        let near = if candidates_only {
            index.meeting(boxes[left].inflated(margin))
        } else {
            (left + 1..holes.len()).collect()
        };
        near.into_iter()
            .filter(|&right| right > left)
            .all(|right| plane_envelopes_separated(holes[left], holes[right]))
    })
}

/// Whether every two of the holes satisfy [`periodic_envelopes_separated`].
///
/// That predicate holds exactly when no box of one hole, cut at the seam of
/// the canonical period, meets one of the other. A hole that has no canonical
/// pieces must be separated from every other one along `v`.
fn periodic_holes_separated(holes: &[Box2], period: f64) -> bool {
    let mut owners = Vec::with_capacity(holes.len());
    let mut boxes = Vec::with_capacity(holes.len());
    for (hole, bounds) in holes.iter().enumerate() {
        let Some(pieces) = canonical_periodic_pieces(bounds.u, period) else {
            if holes.iter().enumerate().any(|(other, value)| {
                other != hole && !intervals_strictly_separated(bounds.v, value.v)
            }) {
                return false;
            }
            continue;
        };
        for u in pieces {
            owners.push(hole);
            boxes.push(envelope_box(Box2 { u, v: bounds.v }));
        }
    }
    let index = BoxIndex::new(&boxes);
    (0..boxes.len()).all(|left| {
        index.meeting(boxes[left]).into_iter().all(|right| {
            owners[left] >= owners[right]
                || periodic_envelopes_separated(holes[owners[left]], holes[owners[right]], period)
        })
    })
}

fn envelope_box(bounds: Box2) -> Aabb3 {
    planar_box(
        Point2::new(bounds.u.lo(), bounds.v.lo()),
        Point2::new(bounds.u.hi(), bounds.v.hi()),
    )
}

fn prepare_plane_envelope(
    store: &Store,
    face_id: crate::entity::FaceId,
    loop_id: LoopId,
) -> Result<Option<LoopEnvelope>> {
    if let Some(circle) = prepare_full_plane_circle(store, face_id, loop_id)? {
        return Ok(Some(circle));
    }
    prepare_bounded_envelope(store, face_id, loop_id)
}

fn prepare_bounded_envelope(
    store: &Store,
    face_id: crate::entity::FaceId,
    loop_id: LoopId,
) -> Result<Option<LoopEnvelope>> {
    if certify_loop_simplicity(store, loop_id)? != LoopSimplicity::Certified
        || certify_bounded_analytic_loop_orientation(store, face_id, loop_id)?.is_none()
    {
        return Ok(None);
    }
    let Some(prepared) = prepare_bounded_analytic_loop(store, face_id, loop_id)? else {
        return Ok(None);
    };
    let Some(bounds) = bounds_for_spans(&prepared) else {
        return Ok(None);
    };
    Ok(Some(LoopEnvelope {
        bounds,
        full_circle: None,
    }))
}

fn prepare_full_plane_circle(
    store: &Store,
    face_id: crate::entity::FaceId,
    loop_id: LoopId,
) -> Result<Option<LoopEnvelope>> {
    let face = store.get(face_id)?;
    if !matches!(store.get(face.surface)?, SurfaceGeom::Plane(_)) {
        return Ok(None);
    }
    let loop_ = store.get(loop_id)?;
    let [fin_id] = loop_.fins.as_slice() else {
        return Ok(None);
    };
    let fin = store.get(*fin_id)?;
    let edge = store.get(fin.edge)?;
    let Some(use_) = fin.pcurve else {
        return Ok(None);
    };
    let Curve2dGeom::Circle(circle) = store.get(use_.curve())? else {
        return Ok(None);
    };
    if loop_.face != face_id
        || fin.parent != loop_id
        || edge.tolerance.is_some()
        || edge.bounds.is_some()
        || edge.vertices != [None, None]
        || use_.closure_winding() != Some([0, 0])
        || use_.seam().is_some()
        || !exact_period(use_.range().lo, use_.range().hi, core::f64::consts::TAU)
        || certify_whole_fin_incidence(store, face_id, loop_id, *fin_id, LINEAR_RESOLUTION)
            != WholeFinIncidence::Certified
        || certify_loop_simplicity(store, loop_id)? != LoopSimplicity::Certified
        || certify_loop_orientation(store, face_id, loop_id)?.is_none()
    {
        return Ok(None);
    }
    let offset = use_.chart().apply(Point2::default(), [None, None])?;
    let center = circle.center() + offset;
    let radius = Interval::point(circle.radius());
    let u = Interval::point(center.x) + Interval::new(-radius.hi(), radius.hi());
    let v = Interval::point(center.y) + Interval::new(-radius.hi(), radius.hi());
    if !finite_interval(u) || !finite_interval(v) {
        return Ok(None);
    }
    Ok(Some(LoopEnvelope {
        bounds: Box2 { u, v },
        full_circle: Some(FullCircle {
            circle: *circle,
            center,
        }),
    }))
}

fn prepare_periodic_ring(
    store: &Store,
    face_id: crate::entity::FaceId,
    loop_id: LoopId,
    periods: [Option<f64>; 2],
) -> Result<Option<PeriodicRing>> {
    let loop_ = store.get(loop_id)?;
    let [fin_id] = loop_.fins.as_slice() else {
        return Ok(None);
    };
    let fin = store.get(*fin_id)?;
    let edge = store.get(fin.edge)?;
    let Some(use_) = fin.pcurve else {
        return Ok(None);
    };
    let Curve2dGeom::Line(line) = store.get(use_.curve())? else {
        return Ok(None);
    };
    let winding = use_.closure_winding();
    let endpoint_free = edge.bounds.is_none() && edge.vertices == [None, None];
    let bounded_one_vertex = is_one_vertex_full_period_circle_edge(store, edge)?;
    if loop_.face != face_id
        || fin.parent != loop_id
        || edge.tolerance.is_some()
        || !endpoint_free && !bounded_one_vertex
        || endpoint_free && !matches!(winding, Some([1 | -1, 0]))
        || bounded_one_vertex && winding.is_some()
        || use_.seam().is_some()
        || line.dir().y != 0.0
        || line.dir().x == 0.0
        || certify_whole_fin_incidence(store, face_id, loop_id, *fin_id, LINEAR_RESOLUTION)
            != WholeFinIncidence::Certified
        || certify_loop_orientation(store, face_id, loop_id)?.is_none()
    {
        return Ok(None);
    }
    let offset = use_.chart().apply(Point2::default(), periods)?;
    let height = Interval::point(line.origin().y) + Interval::point(offset.y);
    if !finite_interval(height) {
        return Ok(None);
    }
    Ok(Some(PeriodicRing {
        loop_id,
        edges: vec![fin.edge],
        height,
    }))
}

fn exact_period(lo: f64, hi: f64, period: f64) -> bool {
    if !lo.is_finite() || !hi.is_finite() || !period.is_finite() || lo >= hi || period <= 0.0 {
        return false;
    }
    let width = expansion::sum(&[hi], &expansion::negate(&[lo]));
    expansion::sign(&expansion::sum(&width, &expansion::negate(&[period]))) == 0
}

fn bounds_for_spans(spans: &[BoundedLoopSpan<'_, crate::entity::VertexId>]) -> Option<Box2> {
    let mut bounds = None;
    for span in spans {
        let next = span_bounds(span.geometry())?;
        bounds = Some(match bounds {
            None => next,
            Some(current) => union_box(current, next),
        });
    }
    bounds
}

fn span_bounds(span: super::BoundedPcurveSpan<'_>) -> Option<Box2> {
    let parameters = Interval::new(span.start().min(span.end()), span.start().max(span.end()));
    if !finite_interval(parameters) || parameters.width() == 0.0 {
        return None;
    }
    let offset = span.chart_offset();
    match span.curve() {
        Curve2dGeom::Line(line) => {
            let u = Interval::point(line.origin().x)
                + Interval::point(offset.x)
                + Interval::point(line.dir().x) * parameters;
            let v = Interval::point(line.origin().y)
                + Interval::point(offset.y)
                + Interval::point(line.dir().y) * parameters;
            (finite_interval(u) && finite_interval(v)).then_some(Box2 { u, v })
        }
        Curve2dGeom::Circle(circle) => circle_span_bounds(*circle, offset, parameters),
        _ => None,
    }
}

fn circle_span_bounds(circle: Circle2d, offset: Point2, parameters: Interval) -> Option<Box2> {
    if parameters.width() >= core::f64::consts::TAU {
        return None;
    }
    let chunks = (parameters.width() / CIRCLE_CHUNK_WIDTH).ceil() as usize;
    if chunks == 0 || chunks > MAX_CIRCLE_CHUNKS {
        return None;
    }
    let step = parameters.width() / chunks as f64;
    if !step.is_finite() || step <= 0.0 {
        return None;
    }
    let x = circle.x_dir();
    let y = x.perp();
    let radius = Interval::point(circle.radius());
    let center_u = Interval::point(circle.center().x) + Interval::point(offset.x);
    let center_v = Interval::point(circle.center().y) + Interval::point(offset.y);
    let radial_x_u = Interval::point(x.x) * radius;
    let radial_x_v = Interval::point(x.y) * radius;
    let radial_y_u = Interval::point(y.x) * radius;
    let radial_y_v = Interval::point(y.y) * radius;
    let mut bounds = None;
    for index in 0..chunks {
        let lo = parameters.lo() + step * index as f64;
        let hi = if index + 1 == chunks {
            parameters.hi()
        } else {
            parameters.lo() + step * (index + 1) as f64
        };
        let (sin, cos) = trig_cover(Interval::new(lo.min(hi), lo.max(hi)))?;
        let u = center_u + radial_x_u * cos + radial_y_u * sin;
        let v = center_v + radial_x_v * cos + radial_y_v * sin;
        let next = Box2 { u, v };
        if !finite_interval(u) || !finite_interval(v) {
            return None;
        }
        bounds = Some(match bounds {
            None => next,
            Some(current) => union_box(current, next),
        });
    }
    bounds
}

fn trig_cover(parameter: Interval) -> Option<(Interval, Interval)> {
    if !finite_interval(parameter) || parameter.width() > CIRCLE_CHUNK_WIDTH.next_up() {
        return None;
    }
    let midpoint = 0.5 * parameter.lo() + 0.5 * parameter.hi();
    let radius = (0.5 * parameter.width()).next_up();
    let (sin, cos) = math::sincos(midpoint);
    if !midpoint.is_finite() || !radius.is_finite() || !sin.is_finite() || !cos.is_finite() {
        return None;
    }
    Some((
        Interval::new(
            (-1.0_f64).max((sin.next_down() - radius).next_down()),
            1.0_f64.min((sin.next_up() + radius).next_up()),
        ),
        Interval::new(
            (-1.0_f64).max((cos.next_down() - radius).next_down()),
            1.0_f64.min((cos.next_up() + radius).next_up()),
        ),
    ))
}

fn union_box(first: Box2, second: Box2) -> Box2 {
    Box2 {
        u: Interval::new(
            first.u.lo().min(second.u.lo()),
            first.u.hi().max(second.u.hi()),
        ),
        v: Interval::new(
            first.v.lo().min(second.v.lo()),
            first.v.hi().max(second.v.hi()),
        ),
    }
}

fn convex_polygon(segments: &[Segment2], orientation: Orientation) -> Option<()> {
    if segments.len() < 3 {
        return None;
    }
    for index in 0..segments.len() {
        let first = segments[index].start;
        let second = segments[(index + 1) % segments.len()].start;
        let third = segments[(index + 2) % segments.len()].start;
        if orient2d([first.x, first.y], [second.x, second.y], [third.x, third.y]) != orientation {
            return None;
        }
    }
    Some(())
}

fn polygon_contains_envelope(
    segments: &[Segment2],
    orientation: Orientation,
    inner: LoopEnvelope,
) -> bool {
    if let Some(circle) = inner.full_circle {
        let points = segments
            .iter()
            .map(|segment| segment.start)
            .collect::<Vec<_>>();
        let Ok(translated) =
            Circle2d::new(circle.center, circle.circle.radius(), circle.circle.x_dir())
        else {
            return false;
        };
        return certify_convex_polygon_circle_containment(&points, translated);
    }
    for segment in segments {
        let edge_u = Interval::point(segment.end.x) - Interval::point(segment.start.x);
        let edge_v = Interval::point(segment.end.y) - Interval::point(segment.start.y);
        let offset_u = inner.bounds.u - Interval::point(segment.start.x);
        let offset_v = inner.bounds.v - Interval::point(segment.start.y);
        let mut side = edge_u * offset_v - edge_v * offset_u;
        if orientation == Orientation::Negative {
            side = -side;
        }
        if !finite_interval(side) || side.lo() <= 0.0 {
            return false;
        }
    }
    true
}

fn circle_contains_envelope(outer: FullCircle, inner: LoopEnvelope) -> bool {
    let outer_radius = Interval::point(outer.circle.radius());
    if let Some(inner) = inner.full_circle {
        let du = Interval::point(inner.center.x) - Interval::point(outer.center.x);
        let dv = Interval::point(inner.center.y) - Interval::point(outer.center.y);
        let Some(distance) = (du.square() + dv.square()).sqrt() else {
            return false;
        };
        let reach = distance + Interval::point(inner.circle.radius());
        return finite_interval(reach) && reach.hi() < outer_radius.lo();
    }
    let du = inner.bounds.u - Interval::point(outer.center.x);
    let dv = inner.bounds.v - Interval::point(outer.center.y);
    let distance_squared = du.square() + dv.square();
    let radius_squared = outer_radius.square();
    finite_interval(distance_squared)
        && finite_interval(radius_squared)
        && distance_squared.hi() < radius_squared.lo()
}

fn plane_envelopes_separated(first: LoopEnvelope, second: LoopEnvelope) -> bool {
    if let (Some(first), Some(second)) = (first.full_circle, second.full_circle) {
        let du = Interval::point(second.center.x) - Interval::point(first.center.x);
        let dv = Interval::point(second.center.y) - Interval::point(first.center.y);
        let distance_squared = du.square() + dv.square();
        let reach =
            Interval::point(first.circle.radius()) + Interval::point(second.circle.radius());
        return finite_interval(distance_squared)
            && finite_interval(reach)
            && distance_squared.lo() > reach.square().hi();
    }
    boxes_strictly_separated(first.bounds, second.bounds)
}

fn periodic_envelopes_separated(first: Box2, second: Box2, period: f64) -> bool {
    if intervals_strictly_separated(first.v, second.v) {
        return true;
    }
    let Some(first_pieces) = canonical_periodic_pieces(first.u, period) else {
        return false;
    };
    let Some(second_pieces) = canonical_periodic_pieces(second.u, period) else {
        return false;
    };
    first_pieces.iter().all(|&left| {
        second_pieces
            .iter()
            .all(|&right| intervals_strictly_separated(left, right))
    })
}

/// Prove strict separation of two complete chart boxes on `S1 x R`.
///
/// This is intentionally shared with specialized shell theorems rather than
/// reimplementing periodic lifting with raw midpoint arithmetic. The input
/// boxes already enclose their complete carriers; every quotient, lift, and
/// seam split below is then performed with outward intervals. Unsupported
/// widths and numerically ambiguous lifts fail closed.
pub(crate) fn certify_periodic_aabb2_separation(first: Aabb2, second: Aabb2, period: f64) -> bool {
    if first.is_empty()
        || second.is_empty()
        || !first.min.x.is_finite()
        || !first.min.y.is_finite()
        || !first.max.x.is_finite()
        || !first.max.y.is_finite()
        || !second.min.x.is_finite()
        || !second.min.y.is_finite()
        || !second.max.x.is_finite()
        || !second.max.y.is_finite()
        || first.min.x > first.max.x
        || first.min.y > first.max.y
        || second.min.x > second.max.x
        || second.min.y > second.max.y
    {
        return false;
    }
    periodic_envelopes_separated(
        Box2 {
            u: Interval::new(first.min.x, first.max.x),
            v: Interval::new(first.min.y, first.max.y),
        },
        Box2 {
            u: Interval::new(second.min.x, second.max.x),
            v: Interval::new(second.min.y, second.max.y),
        },
        period,
    )
}

/// Prove that one complete chart box fits an authored `S1 x R` window under
/// one integer longitude lift.
///
/// The lift is selected from outward quotient intervals and then rechecked
/// by interval translation. A seam-straddling box, an overwide box, a huge
/// ambiguous quotient, or axial overreach is rejected.
#[cfg(test)]
fn certify_periodic_aabb2_window_containment(
    value: Aabb2,
    window: [ParamRange; 2],
    period: f64,
) -> bool {
    certify_periodic_aabb2_window_lift(value, window, period).is_some()
}

/// Return the unique certified integer lift used by periodic containment.
///
/// Exposing the lift lets callers prove that several complete envelopes use
/// one authored chart phase instead of independently accepting equivalent
/// phases.
pub(crate) fn certify_periodic_aabb2_window_lift(
    value: Aabb2,
    window: [ParamRange; 2],
    period: f64,
) -> Option<i64> {
    if value.is_empty()
        || !value.min.x.is_finite()
        || !value.min.y.is_finite()
        || !value.max.x.is_finite()
        || !value.max.y.is_finite()
        || value.min.x > value.max.x
        || value.min.y > value.max.y
        || !window[1].is_finite()
    {
        return None;
    }
    let v = Interval::new(value.min.y, value.max.y);
    if v.lo() < window[1].lo || v.hi() > window[1].hi {
        return None;
    }
    certify_periodic_range_window_lift(ParamRange::new(value.min.x, value.max.x), window[0], period)
}

/// Return the unique integer lift placing one complete longitude range in a
/// finite authored window.
pub(crate) fn certify_periodic_range_window_lift(
    value: ParamRange,
    window: ParamRange,
    period: f64,
) -> Option<i64> {
    if !value.is_finite() || !window.is_finite() || !period.is_finite() || period <= 0.0 {
        return None;
    }
    let u = Interval::new(value.lo, value.hi);
    if u.lo() >= window.lo && u.hi() <= window.hi {
        return Some(0);
    }
    let period_interval = Interval::point(period);
    let lower_turn =
        (Interval::point(window.lo) - Interval::point(value.lo)).checked_div(period_interval)?;
    let upper_turn =
        (Interval::point(window.hi) - Interval::point(value.hi)).checked_div(period_interval)?;
    if !finite_interval(lower_turn)
        || !finite_interval(upper_turn)
        || lower_turn.width() >= 1.0
        || upper_turn.width() >= 1.0
    {
        return None;
    }
    let first = lower_turn.hi().ceil();
    let last = upper_turn.lo().floor();
    if !first.is_finite() || first != last || first.abs() > (1_u64 << 52) as f64 {
        return None;
    }
    let shifted = u + Interval::point(first) * period_interval;
    (finite_interval(shifted) && shifted.lo() >= window.lo && shifted.hi() <= window.hi)
        .then_some(first as i64)
}

fn canonical_periodic_pieces(value: Interval, period: f64) -> Option<Vec<Interval>> {
    if !finite_interval(value) || !period.is_finite() || period <= 0.0 {
        return None;
    }
    let width = Interval::point(value.hi()) - Interval::point(value.lo());
    if !finite_interval(width) || width.hi() >= period {
        return None;
    }
    let quotient_interval = Interval::point(value.lo()).checked_div(Interval::point(period))?;
    if !finite_interval(quotient_interval)
        || quotient_interval.width() >= 1.0
        || quotient_interval.lo().abs() > (1_u64 << 52) as f64
    {
        return None;
    }
    let quotient = quotient_interval.lo().floor();
    let shift = Interval::point(-quotient) * Interval::point(period);
    let mut shifted = value + shift;
    for _ in 0..2 {
        if shifted.hi() < 0.0 {
            shifted = shifted + Interval::point(period);
        } else if shifted.lo() > period {
            shifted = shifted - Interval::point(period);
        } else {
            break;
        }
    }
    if shifted.lo() >= 0.0 && shifted.hi() <= period {
        return Some(vec![shifted]);
    }
    if shifted.lo() < 0.0 && shifted.hi() < period {
        let wrapped = shifted + Interval::point(period);
        return Some(vec![
            Interval::new(0.0, shifted.hi().max(0.0)),
            Interval::new(wrapped.lo().min(period), period),
        ]);
    }
    if shifted.lo() >= 0.0 && shifted.hi() > period {
        let wrapped = shifted - Interval::point(period);
        return Some(vec![
            Interval::new(shifted.lo().min(period), period),
            Interval::new(0.0, wrapped.hi().max(0.0)),
        ]);
    }
    None
}

fn boxes_strictly_separated(first: Box2, second: Box2) -> bool {
    intervals_strictly_separated(first.u, second.u)
        || intervals_strictly_separated(first.v, second.v)
}

fn intervals_strictly_separated(first: Interval, second: Interval) -> bool {
    first.hi() < second.lo() || second.hi() < first.lo()
}

fn finite_interval(value: Interval) -> bool {
    value.lo().is_finite() && value.hi().is_finite() && value.lo() <= value.hi()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Both index passes answer as their predicate does over all pairs, for
    /// circles and boxes that touch, overlap and lie across the seam.
    #[test]
    fn indexed_hole_separation_equals_that_over_all_pairs() {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut random = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1_u64 << 53) as f64
        };
        let mut separated = [0; 2];
        for round in 0..600 {
            let pitch = 1.0 + 0.02 * random();
            let holes = (0..36_u32)
                .map(|cell| {
                    let radius = if random() < 0.9 { 0.5 } else { 0.51 };
                    let u = f64::from(cell % 6) * pitch;
                    let v = f64::from(cell / 6) * pitch;
                    let interval = |c: f64| Interval::new(c - radius, c + radius);
                    let circle =
                        Circle2d::new(Point2::new(u, v), radius, kgeom::vec::Vec2::new(1.0, 0.0));
                    let full_circle = (round % 3 != 0).then(|| FullCircle {
                        circle: circle.unwrap(),
                        center: Point2::new(u, v),
                    });
                    LoopEnvelope {
                        bounds: Box2 {
                            u: interval(u),
                            v: interval(v),
                        },
                        full_circle,
                    }
                })
                .collect::<Vec<_>>();
            let all = |predicate: &dyn Fn(usize, usize) -> bool| {
                (0..36).all(|left| (left + 1..36).all(|right| predicate(left, right)))
            };
            let plane = all(&|a, b| plane_envelopes_separated(holes[a], holes[b]));
            assert_eq!(plane_holes_separated(&holes), plane);
            // The period closes the row of six onto itself, or nearly.
            let period = 6.0 * pitch + 0.02 * (random() - 0.5);
            let shift = Interval::point(8.0 * random() - 4.0);
            let boxes = holes
                .iter()
                .map(|hole| Box2 {
                    u: hole.bounds.u + shift,
                    v: hole.bounds.v,
                })
                .collect::<Vec<_>>();
            let around = all(&|a, b| periodic_envelopes_separated(boxes[a], boxes[b], period));
            assert_eq!(periodic_holes_separated(&boxes, period), around);
            separated[0] += usize::from(plane);
            separated[1] += usize::from(around);
        }
        assert!(
            separated.iter().all(|&count| (20..580).contains(&count)),
            "{separated:?}"
        );
    }

    fn session_with_limit(allowed: u64) -> kcore::operation::SessionPolicy {
        let budget = BudgetPlan::new([LimitSpec::new(
            FACE_LOOP_CONTAINMENT_WORK,
            ResourceKind::Work,
            AccountingMode::Cumulative,
            allowed,
        )])
        .unwrap();
        kcore::operation::SessionPolicy::new(
            kcore::operation::SessionPrecision::parasolid(),
            kcore::operation::NumericalPolicy::v1(),
            kcore::operation::ExecutionPolicy::Serial,
            budget,
            kcore::operation::PolicyVersion::V1,
        )
    }

    fn bounds(u: [f64; 2], v: [f64; 2]) -> Box2 {
        Box2 {
            u: Interval::new(u[0], u[1]),
            v: Interval::new(v[0], v[1]),
        }
    }

    fn aabb(u: [f64; 2], v: [f64; 2]) -> Aabb2 {
        Aabb2 {
            min: kgeom::vec::Vec2::new(u[0], v[0]),
            max: kgeom::vec::Vec2::new(u[1], v[1]),
        }
    }

    #[test]
    fn periodic_band_accepts_any_number_of_separated_holes_and_chart_phases() {
        let period = core::f64::consts::TAU;
        let base = [
            bounds([0.4, 1.0], [0.5, 1.5]),
            bounds([2.0, 2.6], [0.5, 1.5]),
            bounds([4.0, 4.6], [0.5, 1.5]),
        ];
        for count in 0..=base.len() {
            for phase in [-3.0 * period, 0.0, 4.0 * period] {
                let shifted = base[..count]
                    .iter()
                    .map(|value| Box2 {
                        u: value.u + Interval::point(phase),
                        v: value.v,
                    })
                    .collect::<Vec<_>>();
                assert!(certify_periodic_band_layout(
                    [Interval::point(0.0), Interval::point(2.0)],
                    &shifted,
                    period
                ));
                for left in 0..shifted.len() {
                    for right in left + 1..shifted.len() {
                        assert!(periodic_envelopes_separated(
                            shifted[left],
                            shifted[right],
                            period
                        ));
                    }
                }
            }
        }
    }

    #[test]
    fn periodic_separation_tamper_table_fails_closed() {
        let period = core::f64::consts::TAU;
        let first = bounds([0.25, 1.25], [0.5, 1.5]);
        let cases = [
            ("overlap", bounds([1.0, 2.0], [0.5, 1.5])),
            ("touch", bounds([1.25, 2.0], [0.5, 1.5])),
            ("nested", bounds([0.5, 1.0], [0.75, 1.25])),
            (
                "periodic duplicate",
                bounds([0.25 + period, 1.25 + period], [0.5, 1.5]),
            ),
        ];
        for (name, second) in cases {
            assert!(
                !periodic_envelopes_separated(first, second, period),
                "{name}"
            );
        }
        let v_separated = bounds([0.5, 1.0], [1.6, 1.9]);
        assert!(periodic_envelopes_separated(first, v_separated, period));

        let band_cases = [
            (
                "duplicate ring height",
                [Interval::point(0.0), Interval::point(0.0)],
                vec![first],
            ),
            (
                "touch lower ring",
                [Interval::point(0.0), Interval::point(2.0)],
                vec![bounds([0.25, 1.25], [0.0, 1.0])],
            ),
            (
                "outside slab",
                [Interval::point(0.0), Interval::point(2.0)],
                vec![bounds([0.25, 1.25], [-0.5, 0.5])],
            ),
            (
                "whole-period hole",
                [Interval::point(0.0), Interval::point(2.0)],
                vec![bounds([0.0, period], [0.5, 1.5])],
            ),
            (
                "overlapping peers",
                [Interval::point(0.0), Interval::point(2.0)],
                vec![first, bounds([1.0, 2.0], [0.5, 1.5])],
            ),
        ];
        for (name, heights, holes) in band_cases {
            assert!(
                !certify_periodic_band_layout(heights, &holes, period),
                "{name}"
            );
        }
    }

    #[test]
    fn work_formula_accepts_exact_n_and_rejects_n_minus_one() {
        let required = face_loop_containment_work(4, 10).unwrap();
        assert_eq!(required, 4 + 650 + 3 * 45 + 435 + 6 + 16);

        let exact_session = session_with_limit(required);
        let exact_context = kcore::operation::OperationContext::new(
            &exact_session,
            kcore::tolerance::Tolerances::default(),
        )
        .unwrap();
        let mut exact_scope = OperationScope::new(&exact_context);
        charge_face_loop_containment_work(&mut exact_scope, 4, 10).unwrap();

        let short_session = session_with_limit(required - 1);
        let short_context = kcore::operation::OperationContext::new(
            &short_session,
            kcore::tolerance::Tolerances::default(),
        )
        .unwrap();
        let mut short_scope = OperationScope::new(&short_context);
        let error = charge_face_loop_containment_work(&mut short_scope, 4, 10).unwrap_err();
        assert_eq!(
            error.limit().map(|limit| limit.stage),
            Some(FACE_LOOP_CONTAINMENT_WORK)
        );

        assert!(face_loop_containment_work(usize::MAX, usize::MAX).is_none());
    }

    #[test]
    fn topological_period_and_periodic_reduction_fail_closed_at_rounding_boundaries() {
        let period = core::f64::consts::TAU;
        assert!(exact_period(0.0, period, period));
        assert!(!exact_period(0.0, period.next_up(), period));
        assert!(!exact_period(0.0, period.next_down(), period));

        let huge = period * ((1_u64 << 53) as f64);
        assert!(canonical_periodic_pieces(Interval::new(huge, huge + 1.0), period).is_none());

        let seam_left = bounds([-0.25, 0.25], [0.5, 1.5]);
        let seam_right = bounds([period - 0.1, period + 0.1], [0.5, 1.5]);
        assert!(!periodic_envelopes_separated(seam_left, seam_right, period));
    }

    #[test]
    fn periodic_window_containment_requires_one_certified_lift() {
        let period = core::f64::consts::TAU;
        let window = [ParamRange::new(0.0, period), ParamRange::new(-1.0, 1.0)];
        assert!(certify_periodic_aabb2_window_containment(
            aabb([0.5, 1.0], [-1.0, 1.0]),
            window,
            period,
        ));
        assert!(certify_periodic_aabb2_window_containment(
            aabb([0.5 + 4.0 * period, 1.0 + 4.0 * period], [-0.5, 0.5],),
            window,
            period,
        ));
        assert_eq!(
            certify_periodic_aabb2_window_lift(aabb([0.5, 1.0], [-0.5, 0.5]), window, period,),
            Some(0),
        );
        assert_eq!(
            certify_periodic_aabb2_window_lift(
                aabb([0.5 + period, 1.0 + period], [-0.5, 0.5]),
                window,
                period,
            ),
            Some(-1),
        );
        assert!(certify_periodic_aabb2_window_containment(
            aabb([0.0, period], [-1.0, 1.0]),
            window,
            period,
        ));

        let cases = [
            ("seam straddle", aabb([-0.1, 0.1], [-0.5, 0.5])),
            ("axial overreach", aabb([0.5, 1.0], [-1.1, 0.5])),
            ("overwide longitude", aabb([0.0, period + 0.1], [-0.5, 0.5])),
            (
                "ambiguous huge lift",
                aabb(
                    [
                        period * (1_u64 << 53) as f64,
                        period * (1_u64 << 53) as f64 + 1.0,
                    ],
                    [-0.5, 0.5],
                ),
            ),
        ];
        for (name, value) in cases {
            assert!(
                !certify_periodic_aabb2_window_containment(value, window, period),
                "{name}"
            );
        }
    }

    #[test]
    fn polygon_containment_uses_the_live_chart_shifted_circle_center() {
        let segments = [
            Segment2 {
                start: Point2::new(-2.0, -2.0),
                end: Point2::new(2.0, -2.0),
            },
            Segment2 {
                start: Point2::new(2.0, -2.0),
                end: Point2::new(2.0, 2.0),
            },
            Segment2 {
                start: Point2::new(2.0, 2.0),
                end: Point2::new(-2.0, 2.0),
            },
            Segment2 {
                start: Point2::new(-2.0, 2.0),
                end: Point2::new(-2.0, -2.0),
            },
        ];
        let authored =
            Circle2d::new(Point2::default(), 0.25, kgeom::vec::Vec2::new(1.0, 0.0)).unwrap();
        let shifted = LoopEnvelope {
            bounds: bounds([9.75, 10.25], [-0.25, 0.25]),
            full_circle: Some(FullCircle {
                circle: authored,
                center: Point2::new(10.0, 0.0),
            }),
        };
        assert!(!polygon_contains_envelope(
            &segments,
            Orientation::Positive,
            shifted
        ));
    }

    #[test]
    fn plane_convex_outer_accepts_multiple_line_and_circle_hole_envelopes() {
        let segments = [
            Segment2 {
                start: Point2::new(-5.0, -5.0),
                end: Point2::new(5.0, -5.0),
            },
            Segment2 {
                start: Point2::new(5.0, -5.0),
                end: Point2::new(5.0, 5.0),
            },
            Segment2 {
                start: Point2::new(5.0, 5.0),
                end: Point2::new(-5.0, 5.0),
            },
            Segment2 {
                start: Point2::new(-5.0, 5.0),
                end: Point2::new(-5.0, -5.0),
            },
        ];
        let circle =
            Circle2d::new(Point2::new(0.0, 3.0), 0.5, kgeom::vec::Vec2::new(1.0, 0.0)).unwrap();
        let holes = [
            LoopEnvelope {
                bounds: bounds([-4.0, -3.0], [-1.0, 1.0]),
                full_circle: None,
            },
            LoopEnvelope {
                bounds: bounds([3.0, 4.0], [-1.0, 1.0]),
                full_circle: None,
            },
            LoopEnvelope {
                bounds: bounds([-0.5, 0.5], [2.5, 3.5]),
                full_circle: Some(FullCircle {
                    circle,
                    center: circle.center(),
                }),
            },
        ];
        assert!(holes.iter().all(|hole| polygon_contains_envelope(
            &segments,
            Orientation::Positive,
            *hole
        )));
        for left in 0..holes.len() {
            for right in left + 1..holes.len() {
                assert!(plane_envelopes_separated(holes[left], holes[right]));
            }
        }

        let nested = LoopEnvelope {
            bounds: bounds([-0.25, 0.25], [2.75, 3.25]),
            full_circle: Some(FullCircle {
                circle: Circle2d::new(Point2::new(0.0, 3.0), 0.25, kgeom::vec::Vec2::new(1.0, 0.0))
                    .unwrap(),
                center: Point2::new(0.0, 3.0),
            }),
        };
        assert!(!plane_envelopes_separated(holes[2], nested));
    }
}
