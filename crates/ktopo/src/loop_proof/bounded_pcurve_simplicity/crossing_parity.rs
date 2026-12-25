//! Certified cross-loop disjointness and crossing-parity point location for
//! bounded Line2d/Circle2d loops in one plane chart.
//!
//! A loop is modelled as its authored spans plus straight join connectors
//! between consecutive span endpoints. Each connector is enclosed by the
//! outward hull of the two endpoint enclosures, so every relation below holds
//! for the true closed curve, not for a rounded polygon stand-in.
//!
//! * Disjointness reuses the exact/interval span-pair relation of the
//!   simplicity proof, with distinct topology keys so no cross-loop contact is
//!   ever excused as a shared endpoint, and separates every join hull from the
//!   other loop.
//! * Point location takes an outward box enclosing one true point of the
//!   witness loop, certifies the box clear of the target loop, and casts an
//!   axis ray from one exact corner. Line crossings are decided by exact
//!   expansion signs; circle crossings by the exact tangency discriminant,
//!   enclosed harmonic roots, and strict interval sides. A ray that meets a
//!   join hull, a span endpoint, a tangency, or an unresolved root is rejected
//!   and the next deterministic candidate is tried; exhaustion fails closed.
//!
//! No sampling or epsilon comparison participates in any accepted decision.

use super::{
    BoundedLoopSpan, Exact, PairRelation, RootMembership, circle_point_interval,
    circle_span_is_injective, exact_point, exact_translated, pair_relation, root_membership,
    scale_vec, solve_harmonic,
};
use crate::geom::Curve2dGeom;
use crate::loop_proof::bounded_pcurve_integral::BoundedPcurveSpan;
use kcore::interval::Interval;
use kcore::predicates::Orientation;
use kgeom::vec::Point2;

/// Maximum witness boxes tried per located loop pair.
pub(in crate::loop_proof) const MAX_WITNESS_CANDIDATES: usize = 8;
/// Axis ray directions tried from each witness box.
pub(in crate::loop_proof) const RAY_DIRECTIONS: usize = 4;
/// Covering spans used for one full circle in disjointness tests.
pub(in crate::loop_proof) const FULL_CIRCLE_COVER: usize = 4;

const WITNESS_FRACTIONS: [f64; 3] = [0.5, 0.25, 0.75];
const DIRECTIONS: [(usize, i8); RAY_DIRECTIONS] = [(0, 1), (1, 1), (0, -1), (1, -1)];

type Box2 = [Interval; 2];

/// One boundary piece of a plane loop.
#[derive(Debug, Clone, Copy)]
pub(in crate::loop_proof) enum ParityPiece<'a> {
    /// A bounded Line2d or injective Circle2d traversal.
    Span(BoundedPcurveSpan<'a>),
    /// A complete Circle2d after an exact chart translation.
    FullCircle {
        curve: &'a Curve2dGeom,
        offset: Point2,
    },
}

/// A closed plane loop prepared for cross-loop relations.
#[derive(Debug, Clone)]
pub(in crate::loop_proof) struct ParityLoop<'a> {
    pieces: Vec<ParityPiece<'a>>,
    joins: Vec<Box2>,
}

impl<'a> ParityLoop<'a> {
    /// A cyclic sequence of bounded spans whose topology closure and
    /// simplicity were certified by the caller.
    pub(in crate::loop_proof) fn bounded(spans: &[BoundedPcurveSpan<'a>]) -> Option<Self> {
        if spans.len() < 2 {
            return None;
        }
        let mut ends = Vec::with_capacity(spans.len());
        for &span in spans {
            if !span.start().is_finite()
                || !span.end().is_finite()
                || span.start() == span.end()
                || !finite_point(span.chart_offset())
            {
                return None;
            }
            match span.curve() {
                Curve2dGeom::Line(_) => {}
                Curve2dGeom::Circle(_) => {
                    if circle_span_is_injective(span) != Ok(true) {
                        return None;
                    }
                }
                _ => return None,
            }
            let start = span_point(span, Interval::point(span.start())).ok()?;
            let end = span_point(span, Interval::point(span.end())).ok()?;
            ends.push((start, end));
        }
        let joins = (0..spans.len())
            .map(|index| hull(ends[index].1, ends[(index + 1) % spans.len()].0))
            .collect();
        Some(Self {
            pieces: spans.iter().copied().map(ParityPiece::Span).collect(),
            joins,
        })
    }

    /// One complete circle certified as a whole-period loop by the caller.
    pub(in crate::loop_proof) fn full_circle(
        curve: &'a Curve2dGeom,
        offset: Point2,
    ) -> Option<Self> {
        let Curve2dGeom::Circle(circle) = curve else {
            return None;
        };
        if !finite_point(offset)
            || !finite_point(circle.center())
            || !circle.radius().is_finite()
            || circle.radius() <= 0.0
        {
            return None;
        }
        Some(Self {
            pieces: vec![ParityPiece::FullCircle { curve, offset }],
            joins: Vec::new(),
        })
    }

    /// Number of covering spans used by the disjointness relation.
    fn cover_count(&self) -> usize {
        self.pieces
            .iter()
            .map(|piece| match piece {
                ParityPiece::Span(_) => 1,
                ParityPiece::FullCircle { .. } => FULL_CIRCLE_COVER,
            })
            .sum()
    }
}

/// Certified relation between the point sets of two loops: `Some(true)` when
/// disjoint, `Some(false)` when a contact or crossing is proven, `None` when
/// neither could be established.
pub(in crate::loop_proof) fn certify_loops_disjoint(
    first: &ParityLoop<'_>,
    second: &ParityLoop<'_>,
) -> Option<bool> {
    let left_cover = cover_spans(first);
    let right_cover = cover_spans(second);
    let mut unknown = false;
    for &left in &left_cover {
        for &right in &right_cover {
            let spans = [
                BoundedLoopSpan::new(left, 0_u8, 1_u8),
                BoundedLoopSpan::new(right, 2_u8, 3_u8),
            ];
            match pair_relation(&spans, 0, 1) {
                Ok(PairRelation::Disjoint) => {}
                Ok(PairRelation::ForbiddenIntersection) => return Some(false),
                Ok(PairRelation::Indeterminate | PairRelation::Coincident) | Err(()) => {
                    unknown = true;
                }
            }
        }
    }
    if unknown {
        return None;
    }
    for (joins, other) in [(&first.joins, second), (&second.joins, first)] {
        if !joins.iter().all(|&join| box_clear_of_loop(join, other)) {
            return None;
        }
    }
    let separated = first.joins.iter().all(|&left| {
        second
            .joins
            .iter()
            .all(|&right| boxes_separated(left, right))
    });
    separated.then_some(true)
}

/// Certified location of `witness` relative to the closed curve `target`:
/// `Some(true)` inside, `Some(false)` outside. The caller must already have
/// certified the two loops disjoint, so one point locates the whole witness.
pub(in crate::loop_proof) fn certify_loop_inside(
    witness: &ParityLoop<'_>,
    target: &ParityLoop<'_>,
) -> Option<bool> {
    for (piece, parameter) in witness_candidates(witness) {
        let Ok(point) = piece_point(piece, Interval::point(parameter)) else {
            continue;
        };
        if !box_clear_of_loop(point, target) {
            continue;
        }
        let corner = [point[0].lo(), point[1].lo()];
        for (axis, sign) in DIRECTIONS {
            if let Some(odd) = ray_parity(target, corner, axis, sign) {
                return Some(odd);
            }
        }
    }
    None
}

fn witness_candidates<'a>(witness: &ParityLoop<'a>) -> Vec<(ParityPiece<'a>, f64)> {
    let mut candidates = Vec::with_capacity(MAX_WITNESS_CANDIDATES);
    for fraction in WITNESS_FRACTIONS {
        for &piece in &witness.pieces {
            if candidates.len() == MAX_WITNESS_CANDIDATES {
                return candidates;
            }
            let parameter = match piece {
                ParityPiece::Span(span) => {
                    let value = span.start() + fraction * (span.end() - span.start());
                    let (lo, hi) = (span.start().min(span.end()), span.start().max(span.end()));
                    if !(value > lo && value < hi) {
                        continue;
                    }
                    value
                }
                ParityPiece::FullCircle { .. } => fraction * 6.0,
            };
            candidates.push((piece, parameter));
        }
    }
    candidates
}

fn cover_spans<'a>(loop_: &ParityLoop<'a>) -> Vec<BoundedPcurveSpan<'a>> {
    let mut spans = Vec::with_capacity(loop_.cover_count());
    for &piece in &loop_.pieces {
        match piece {
            ParityPiece::Span(span) => spans.push(span),
            ParityPiece::FullCircle { curve, offset } => {
                // Four injective width-2 spans cover [0, 8], a superset of one
                // full period; overlap is harmless for an intersection search.
                for index in 0..FULL_CIRCLE_COVER {
                    let start = 2.0 * index as f64;
                    spans.push(BoundedPcurveSpan::new(curve, start, start + 2.0, offset));
                }
            }
        }
    }
    spans
}

/// Exact circle carrier data: center, `radius * x_dir`, and its left normal.
type CircleCarrier = ([Exact; 2], [Exact; 2], [Exact; 2]);

fn circle_carrier(curve: &Curve2dGeom, offset: Point2) -> Result<CircleCarrier, ()> {
    let circle = curve.as_circle().ok_or(())?;
    let center = exact_translated(circle.center(), offset)?;
    let cosine = scale_vec(&exact_point(circle.x_dir())?, circle.radius())?;
    let sine = [cosine[1].neg()?, cosine[0].clone()];
    Ok((center, cosine, sine))
}

fn span_point(span: BoundedPcurveSpan<'_>, parameter: Interval) -> Result<Box2, ()> {
    piece_point(ParityPiece::Span(span), parameter)
}

fn piece_point(piece: ParityPiece<'_>, parameter: Interval) -> Result<Box2, ()> {
    let (curve, offset) = match piece {
        ParityPiece::Span(span) => (span.curve(), span.chart_offset()),
        ParityPiece::FullCircle { curve, offset } => (curve, offset),
    };
    let point = match curve {
        Curve2dGeom::Line(line) => {
            let origin = exact_translated(line.origin(), offset)?;
            let direction = exact_point(line.dir())?;
            [
                origin[0].interval()? + direction[0].interval()? * parameter,
                origin[1].interval()? + direction[1].interval()? * parameter,
            ]
        }
        Curve2dGeom::Circle(_) => {
            let (center, cosine, sine) = circle_carrier(curve, offset)?;
            circle_point_interval(&center, &cosine, &sine, parameter)?
        }
        _ => return Err(()),
    };
    if point.iter().all(|value| finite(*value)) {
        Ok(point.map(exact_safe_interval))
    } else {
        Err(())
    }
}

/// Smallest nonzero box-bound magnitude: squares and products with unit-scale
/// carrier data stay inside the exact expansion guard.
const MIN_BOX_BOUND: f64 = f64::from_bits(((1023 - 200) as u64) << 52);

/// Widen an interval outward so both bounds are zero or of magnitude at least
/// [`MIN_BOX_BOUND`]. Outward rounding near zero otherwise produces subnormal
/// bounds whose exact products leave the expansion guard.
fn exact_safe_interval(value: Interval) -> Interval {
    let lo = if value.lo() > -MIN_BOX_BOUND && value.lo() < 0.0 {
        -MIN_BOX_BOUND
    } else if value.lo() > 0.0 && value.lo() < MIN_BOX_BOUND {
        0.0
    } else {
        value.lo()
    };
    let hi = if value.hi() < MIN_BOX_BOUND && value.hi() > 0.0 {
        MIN_BOX_BOUND
    } else if value.hi() < 0.0 && value.hi() > -MIN_BOX_BOUND {
        0.0
    } else {
        value.hi()
    };
    Interval::new(lo, hi)
}

fn box_clear_of_loop(region: Box2, target: &ParityLoop<'_>) -> bool {
    target
        .pieces
        .iter()
        .all(|&piece| box_clear_of_piece(region, piece) == Ok(true))
        && target
            .joins
            .iter()
            .all(|&join| boxes_separated(region, join))
}

fn box_corners(region: Box2) -> Result<[[Exact; 2]; 4], ()> {
    let [u, v] = region;
    let corner =
        |x: f64, y: f64| -> Result<[Exact; 2], ()> { Ok([Exact::scalar(x)?, Exact::scalar(y)?]) };
    Ok([
        corner(u.lo(), v.lo())?,
        corner(u.hi(), v.lo())?,
        corner(u.lo(), v.hi())?,
        corner(u.hi(), v.hi())?,
    ])
}

/// Whether the closed box is certified disjoint from one boundary piece.
fn box_clear_of_piece(region: Box2, piece: ParityPiece<'_>) -> Result<bool, ()> {
    let corners = box_corners(region)?;
    let (curve, offset) = match piece {
        ParityPiece::Span(span) => (span.curve(), span.chart_offset()),
        ParityPiece::FullCircle { curve, offset } => (curve, offset),
    };
    match curve {
        Curve2dGeom::Line(line) => {
            let ParityPiece::Span(span) = piece else {
                return Err(());
            };
            let origin = exact_translated(line.origin(), offset)?;
            let direction = exact_point(line.dir())?;
            line_box_clear(span, &origin, &direction, &corners)
        }
        Curve2dGeom::Circle(_) => {
            let (center, cosine, _) = circle_carrier(curve, offset)?;
            circle_box_clear(region, &center, &cosine, &corners)
        }
        _ => Err(()),
    }
}

fn line_box_clear(
    span: BoundedPcurveSpan<'_>,
    origin: &[Exact; 2],
    direction: &[Exact; 2],
    corners: &[[Exact; 2]; 4],
) -> Result<bool, ()> {
    // A box is a convex hull of its corners: strict one-sidedness of every
    // corner, or strict projection beyond one parameter end, excludes it.
    let mut sides = Vec::with_capacity(4);
    let mut projections = Vec::with_capacity(4);
    for corner in corners {
        let offset = [corner[0].sub(&origin[0])?, corner[1].sub(&origin[1])?];
        sides.push(
            direction[0]
                .mul(&offset[1])?
                .sub(&direction[1].mul(&offset[0])?)?
                .sign(),
        );
        projections.push(
            direction[0]
                .mul(&offset[0])?
                .add(&direction[1].mul(&offset[1])?)?,
        );
    }
    if sides.iter().all(|&side| side == Orientation::Positive)
        || sides.iter().all(|&side| side == Orientation::Negative)
    {
        return Ok(true);
    }
    let length_squared = direction[0]
        .mul(&direction[0])?
        .add(&direction[1].mul(&direction[1])?)?;
    let low = Exact::scalar(span.start().min(span.end()))?.mul(&length_squared)?;
    let high = Exact::scalar(span.start().max(span.end()))?.mul(&length_squared)?;
    let mut below = true;
    let mut above = true;
    for projection in &projections {
        below &= projection.sub(&low)?.sign() == Orientation::Negative;
        above &= projection.sub(&high)?.sign() == Orientation::Positive;
    }
    Ok(below || above)
}

fn circle_box_clear(
    region: Box2,
    center: &[Exact; 2],
    cosine: &[Exact; 2],
    corners: &[[Exact; 2]; 4],
) -> Result<bool, ()> {
    let radius_squared = cosine[0]
        .mul(&cosine[0])?
        .add(&cosine[1].mul(&cosine[1])?)?;
    // Every corner strictly inside the open disk places the convex box there.
    let mut inside = true;
    for corner in corners {
        let delta = [corner[0].sub(&center[0])?, corner[1].sub(&center[1])?];
        let distance = delta[0].mul(&delta[0])?.add(&delta[1].mul(&delta[1])?)?;
        inside &= distance.sub(&radius_squared)?.sign() == Orientation::Negative;
    }
    if inside {
        return Ok(true);
    }
    // Otherwise a certified lower bound of the box-to-center distance must
    // exceed the radius.
    let mut gap_squared = Interval::point(0.0);
    for axis in 0..2 {
        let center = center[axis].interval()?;
        let below = (Interval::point(region[axis].lo()) - center).lo();
        let above = (center - Interval::point(region[axis].hi())).lo();
        let gap = below.max(above).max(0.0);
        if !gap.is_finite() {
            return Err(());
        }
        gap_squared = gap_squared + Interval::point(gap).square();
    }
    let radius_squared = radius_squared.interval()?;
    Ok(gap_squared.lo().is_finite() && gap_squared.lo() > radius_squared.hi())
}

/// Parity of target crossings on the axis ray from `corner`, or `None` when
/// any crossing could not be classified as a strict transversal one.
fn ray_parity(target: &ParityLoop<'_>, corner: [f64; 2], axis: usize, sign: i8) -> Option<bool> {
    let level = 1 - axis;
    if target
        .joins
        .iter()
        .any(|join| !(join[level].lo() > corner[level] || join[level].hi() < corner[level]))
    {
        return None;
    }
    let corner_exact = [
        Exact::scalar(corner[0]).ok()?,
        Exact::scalar(corner[1]).ok()?,
    ];
    let mut crossings = 0_usize;
    for &piece in &target.pieces {
        let count = piece_crossings(piece, &corner_exact, corner, axis, sign).ok()??;
        crossings = crossings.checked_add(count)?;
    }
    Some(crossings % 2 == 1)
}

fn piece_crossings(
    piece: ParityPiece<'_>,
    corner: &[Exact; 2],
    corner_value: [f64; 2],
    axis: usize,
    sign: i8,
) -> Result<Option<usize>, ()> {
    let (curve, offset, span) = match piece {
        ParityPiece::Span(span) => (span.curve(), span.chart_offset(), Some(span)),
        ParityPiece::FullCircle { curve, offset } => (curve, offset, None),
    };
    match curve {
        Curve2dGeom::Line(line) => {
            let span = span.ok_or(())?;
            let origin = exact_translated(line.origin(), offset)?;
            let direction = exact_point(line.dir())?;
            line_crossings(span, &origin, &direction, corner, axis, sign)
        }
        Curve2dGeom::Circle(_) => {
            let carrier = circle_carrier(curve, offset)?;
            circle_crossings(span, &carrier, corner, corner_value, axis, sign)
        }
        _ => Err(()),
    }
}

fn line_crossings(
    span: BoundedPcurveSpan<'_>,
    origin: &[Exact; 2],
    direction: &[Exact; 2],
    corner: &[Exact; 2],
    axis: usize,
    sign: i8,
) -> Result<Option<usize>, ()> {
    let level = 1 - axis;
    let offset_level = origin[level].sub(&corner[level])?;
    let height = |parameter: f64| -> Result<Orientation, ()> {
        Ok(Exact::scalar(parameter)?
            .mul(&direction[level])?
            .add(&offset_level)?
            .sign())
    };
    let start = height(span.start())?;
    let end = height(span.end())?;
    if start == Orientation::Zero || end == Orientation::Zero {
        return Ok(None);
    }
    if start == end {
        return Ok(Some(0));
    }
    // The carrier meets the level line at t* = (c_l - o_l) / d_l; the ray
    // coordinate there minus c_a has the sign of
    // ((o_a - c_a) d_l + d_a (c_l - o_l)) * sign(d_l).
    let numerator = origin[axis]
        .sub(&corner[axis])?
        .mul(&direction[level])?
        .sub(&direction[axis].mul(&offset_level)?)?;
    let side = numerator.sign().as_i8() * direction[level].sign().as_i8();
    Ok(match side {
        0 => None,
        side => Some(usize::from(side == sign)),
    })
}

fn circle_crossings(
    span: Option<BoundedPcurveSpan<'_>>,
    (center, cosine, sine): &CircleCarrier,
    corner: &[Exact; 2],
    corner_value: [f64; 2],
    axis: usize,
    sign: i8,
) -> Result<Option<usize>, ()> {
    let level = 1 - axis;
    let constant = center[level].sub(&corner[level])?;
    let amplitude = cosine[level]
        .mul(&cosine[level])?
        .add(&sine[level].mul(&sine[level])?)?;
    match amplitude.sub(&constant.mul(&constant)?)?.sign() {
        Orientation::Negative => return Ok(Some(0)),
        Orientation::Zero => return Ok(None),
        Orientation::Positive => {}
    }
    let roots = solve_harmonic(&cosine[level], &sine[level], &constant)?;
    if roots.identity {
        return Ok(None);
    }
    let mut count = 0_usize;
    for root in roots.roots {
        let parameter = match span {
            None => root,
            Some(span) => match root_membership(root, span)? {
                RootMembership::Outside => continue,
                RootMembership::Candidate(use_) if use_.fully_inside => use_.parameter,
                RootMembership::Candidate(_) | RootMembership::Ambiguous => return Ok(None),
            },
        };
        let point = circle_point_interval(center, cosine, sine, parameter)?;
        let difference = point[axis] - Interval::point(corner_value[axis]);
        let side = if difference.lo() > 0.0 {
            1
        } else if difference.hi() < 0.0 {
            -1
        } else {
            return Ok(None);
        };
        count += usize::from(side == sign);
    }
    Ok(Some(count))
}

fn hull(first: Box2, second: Box2) -> Box2 {
    [0, 1].map(|axis| {
        Interval::new(
            first[axis].lo().min(second[axis].lo()),
            first[axis].hi().max(second[axis].hi()),
        )
    })
}

fn boxes_separated(first: Box2, second: Box2) -> bool {
    (0..2).any(|axis| first[axis].hi() < second[axis].lo() || second[axis].hi() < first[axis].lo())
}

fn finite(value: Interval) -> bool {
    value.lo().is_finite() && value.hi().is_finite() && value.lo() <= value.hi()
}

fn finite_point(point: Point2) -> bool {
    point.x.is_finite() && point.y.is_finite()
}

#[cfg(test)]
mod tests {
    use super::*;
    use kgeom::curve2d::{Circle2d, Line2d};
    use kgeom::vec::Vec2;

    const L_SHAPE: [[f64; 2]; 6] = [
        [0.0, 0.0],
        [4.0, 0.0],
        [4.0, 1.5],
        [1.5, 1.5],
        [1.5, 4.0],
        [0.0, 4.0],
    ];

    fn polygon_curves(points: &[[f64; 2]]) -> Vec<(Curve2dGeom, f64)> {
        (0..points.len())
            .map(|index| {
                let [x0, y0] = points[index];
                let [x1, y1] = points[(index + 1) % points.len()];
                let length = ((x1 - x0) * (x1 - x0) + (y1 - y0) * (y1 - y0)).sqrt();
                let line = Line2d::new(Point2::new(x0, y0), Vec2::new(x1 - x0, y1 - y0)).unwrap();
                (Curve2dGeom::Line(line), length)
            })
            .collect()
    }

    fn polygon_loop(curves: &[(Curve2dGeom, f64)]) -> ParityLoop<'_> {
        let spans = curves
            .iter()
            .map(|(curve, length)| BoundedPcurveSpan::new(curve, 0.0, *length, Point2::default()))
            .collect::<Vec<_>>();
        ParityLoop::bounded(&spans).unwrap()
    }

    /// Exact oracle: distance from a point to the axis-aligned L boundary
    /// and whether the point is inside the L.
    fn l_oracle(x: f64, y: f64) -> (f64, bool) {
        let mut distance = f64::INFINITY;
        for index in 0..L_SHAPE.len() {
            let [x0, y0] = L_SHAPE[index];
            let [x1, y1] = L_SHAPE[(index + 1) % L_SHAPE.len()];
            let cx = x.clamp(x0.min(x1), x0.max(x1));
            let cy = y.clamp(y0.min(y1), y0.max(y1));
            distance = distance.min(((x - cx) * (x - cx) + (y - cy) * (y - cy)).sqrt());
        }
        let inside = x > 0.0 && y > 0.0 && (x < 4.0 && y < 1.5 || x < 1.5 && y < 4.0);
        (distance, inside)
    }

    #[test]
    fn circle_witnesses_match_an_exact_l_shape_oracle() {
        let curves = polygon_curves(&L_SHAPE);
        let target = polygon_loop(&curves);
        let radius = 0.1;
        let mut checked = [0_usize; 3];
        for i in -4..=20 {
            for j in -4..=20 {
                let (x, y) = (0.25 * i as f64, 0.25 * j as f64);
                let circle = Curve2dGeom::Circle(
                    Circle2d::new(Point2::new(x, y), radius, Vec2::new(1.0, 0.0)).unwrap(),
                );
                let witness = ParityLoop::full_circle(&circle, Point2::default()).unwrap();
                let (distance, inside) = l_oracle(x, y);
                let disjoint = certify_loops_disjoint(&witness, &target);
                if distance < radius {
                    assert_eq!(disjoint, Some(false), "contact at ({x}, {y})");
                    checked[0] += 1;
                    continue;
                }
                assert_eq!(disjoint, Some(true), "clear at ({x}, {y})");
                assert_eq!(
                    certify_loop_inside(&witness, &target),
                    Some(inside),
                    "location at ({x}, {y})"
                );
                checked[1 + usize::from(inside)] += 1;
            }
        }
        assert!(checked.iter().all(|&count| count > 20), "{checked:?}");
    }

    #[test]
    fn polygon_witness_inside_an_arc_bounded_c_shape_matches_polar_oracle() {
        // Annular sector between radii 2 and 4 over [pi/4, 7pi/4].
        let outer = Curve2dGeom::Circle(
            Circle2d::new(Point2::default(), 4.0, Vec2::new(1.0, 0.0)).unwrap(),
        );
        let inner = Curve2dGeom::Circle(
            Circle2d::new(Point2::default(), 2.0, Vec2::new(1.0, 0.0)).unwrap(),
        );
        let (lo, hi) = (
            core::f64::consts::FRAC_PI_4,
            7.0 * core::f64::consts::FRAC_PI_4,
        );
        let corner = |radius: f64, angle: f64| {
            let (sin, cos) = kcore::math::sincos(angle);
            Point2::new(radius * cos, radius * sin)
        };
        let radial = |from: Point2, to: Point2| {
            let line = Line2d::new(from, to - from).unwrap();
            (Curve2dGeom::Line(line), (to - from).norm())
        };
        let lower = radial(corner(4.0, hi), corner(2.0, hi));
        let upper = radial(corner(2.0, lo), corner(4.0, lo));
        let spans = [
            BoundedPcurveSpan::new(&outer, lo, hi, Point2::default()),
            BoundedPcurveSpan::new(&lower.0, 0.0, lower.1, Point2::default()),
            BoundedPcurveSpan::new(&inner, hi, lo, Point2::default()),
            BoundedPcurveSpan::new(&upper.0, 0.0, upper.1, Point2::default()),
        ];
        let target = ParityLoop::bounded(&spans).unwrap();
        // Small squares at polar positions; the oracle is the polar sector.
        for (radius, degrees, inside) in [
            (3.0, 180.0, true),
            (3.0, 90.0, true),
            (3.0, 270.0, true),
            (3.0, 0.0, false),
            (1.0, 180.0, false),
            (5.0, 180.0, false),
            (0.0, 0.0, false),
        ] {
            let center = corner(radius, degrees * core::f64::consts::PI / 180.0);
            let square = [
                [center.x - 0.2, center.y - 0.2],
                [center.x + 0.2, center.y - 0.2],
                [center.x + 0.2, center.y + 0.2],
                [center.x - 0.2, center.y + 0.2],
            ];
            let curves = polygon_curves(&square);
            let witness = polygon_loop(&curves);
            assert_eq!(certify_loops_disjoint(&witness, &target), Some(true));
            assert_eq!(
                certify_loop_inside(&witness, &target),
                Some(inside),
                "r={radius} deg={degrees}"
            );
            // The witness can never contain the larger target.
            assert_eq!(certify_loop_inside(&target, &witness), Some(false));
        }
    }

    #[test]
    fn subnormal_box_bounds_widen_outward_into_the_exact_guard() {
        let tiny = Interval::new(-f64::from_bits(1), f64::from_bits(1));
        let widened = exact_safe_interval(tiny);
        assert_eq!(widened.lo(), -MIN_BOX_BOUND);
        assert_eq!(widened.hi(), MIN_BOX_BOUND);
        let positive = exact_safe_interval(Interval::new(f64::from_bits(1), 1.0));
        assert_eq!((positive.lo(), positive.hi()), (0.0, 1.0));
        assert!(Exact::scalar(MIN_BOX_BOUND).is_ok());
    }
}
