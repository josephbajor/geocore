//! Loops that visit a vertex more than once.
//!
//! A face boundary may pinch: the top of a block under a boss that is flush
//! with a side wall is the square less a disc touching its edge, and its one
//! loop passes the contact vertex twice without crossing itself. The loop is
//! split at such vertices into simple cycles, which must be certified simple,
//! meet only at their common vertices, and together bound one connected
//! region; see [`touching_cycles`](super::bounded_pcurve_simplicity::touching_cycles).

use super::bounded_pcurve_integral::BoundedPcurveSpan;
use super::bounded_pcurve_simplicity::crossing_parity::ParityLoop;
use super::bounded_pcurve_simplicity::touching_cycles::{TouchingCycle, certify_touching_cycles};
use super::{
    BoundedLoopSimplicity, BoundedLoopSpan, LoopSimplicity, SignedLineIntegralProof,
    bounded_join_chart_neighborhood, certify_bounded_loop_simplicity, certify_signed_line_integral,
    is_one_vertex_full_period_circle_edge, prepare_bounded_analytic_fins, traversal_bounds,
    traversal_orientation,
};
use crate::entity::{FinId, LoopId, VertexId};
use crate::geom::{Curve2dGeom, SurfaceGeom};
use crate::incidence_authority::{WholeFinIncidence, certify_whole_fin_incidence};
use crate::store::Store;
use kcore::error::Result;
use kcore::predicates::Orientation;
use kcore::tolerance::LINEAR_RESOLUTION;
use kgeom::param::ParamRange;
use kgeom::vec::Point2;
use std::collections::HashMap;

/// A span end: a vertex, or the cut that halves a full circle.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum End {
    Vertex(VertexId),
    Cut(FinId),
}

/// Verdict on a loop of at least two fins that visits a vertex twice, or
/// `None` when the proofs for loops without such a vertex apply.
pub(super) fn certify_repeated_vertices(
    store: &Store,
    loop_id: LoopId,
) -> Result<Option<LoopSimplicity>> {
    let loop_ = store.get(loop_id)?;
    let count = loop_.fins.len();
    let mut tails = Vec::with_capacity(count);
    let mut latest = HashMap::with_capacity(count);
    let mut repeats = Vec::new();
    for (index, &fin_id) in loop_.fins.iter().enumerate() {
        let Some(tail) = store.fin_tail(fin_id)? else {
            return Ok(Some(LoopSimplicity::Indeterminate));
        };
        if let Some(previous) = latest.insert(tail, index) {
            repeats.push((previous, index));
        }
        tails.push(tail);
    }
    if repeats.is_empty() {
        return Ok(None);
    }
    let plane = matches!(
        store.get(store.get(loop_.face)?.surface)?,
        SurfaceGeom::Plane(_)
    );
    if !plane {
        // One closed edge between two others is a ring of a periodic face,
        // which the span and band proofs decide.
        let rings_only = repeats
            .iter()
            .all(|&(first, second)| second == first + 1 || first == 0 && second + 1 == count);
        return Ok((!rings_only).then_some(LoopSimplicity::Indeterminate));
    }
    let Some(cycles) = split_into_cycles(&loop_.fins, &tails, repeats.len()) else {
        return Ok(Some(LoopSimplicity::Indeterminate));
    };
    certify_cycles(store, loop_id, &cycles).map(Some)
}

/// Cut the cyclic fin sequence at its repeated vertices. `None` when a vertex
/// is visited three times or two repeated vertices interleave: the cycles
/// would then share more than one vertex.
fn split_into_cycles<F: Copy, V: Copy + Eq>(
    fins: &[F],
    tails: &[V],
    repeats: usize,
) -> Option<Vec<Vec<F>>> {
    let mut cycles = Vec::with_capacity(repeats + 1);
    let mut open: Vec<(V, F)> = Vec::with_capacity(fins.len());
    let mut cut: Vec<V> = Vec::with_capacity(repeats);
    for (&fin, &tail) in fins.iter().zip(tails) {
        if let Some(start) = open.iter().position(|&(vertex, _)| vertex == tail) {
            if cut.contains(&tail) {
                return None;
            }
            cut.push(tail);
            cycles.push(open.drain(start..).map(|(_, fin)| fin).collect());
        }
        open.push((tail, fin));
    }
    cycles.push(open.into_iter().map(|(_, fin)| fin).collect());
    (cut.len() == repeats).then_some(cycles)
}

fn certify_cycles(store: &Store, loop_id: LoopId, cycles: &[Vec<FinId>]) -> Result<LoopSimplicity> {
    let face_id = store.get(loop_id)?.face;
    let face = store.get(face_id)?;
    let Some(tolerance) =
        bounded_join_chart_neighborhood(store.get(face.surface)?, 2.0 * LINEAR_RESOLUTION)
    else {
        return Ok(LoopSimplicity::Indeterminate);
    };
    let mut prepared = Vec::with_capacity(cycles.len());
    for fins in cycles {
        let cycle = if let [fin] = fins.as_slice() {
            full_circle_cycle(store, loop_id, *fin, 0.5 * tolerance)?
        } else {
            let Some(spans) = prepare_bounded_analytic_fins(store, face_id, loop_id, fins)? else {
                return Ok(LoopSimplicity::Indeterminate);
            };
            match certify_bounded_loop_simplicity(&spans) {
                BoundedLoopSimplicity::Certified => {}
                BoundedLoopSimplicity::SelfIntersecting => {
                    return Ok(LoopSimplicity::SelfIntersecting);
                }
                BoundedLoopSimplicity::Indeterminate(_) => {
                    return Ok(LoopSimplicity::Indeterminate);
                }
            }
            bounded_cycle(&spans, 0.5 * tolerance)
        };
        let Some((spans, curve, orientation)) = cycle else {
            return Ok(LoopSimplicity::Indeterminate);
        };
        prepared.push(TouchingCycle {
            spans,
            curve,
            encloses_face: (orientation == Orientation::Positive) == face.sense.is_forward(),
        });
    }
    Ok(match certify_touching_cycles(&prepared, tolerance) {
        Some(true) => LoopSimplicity::TouchesAtVertices,
        Some(false) => LoopSimplicity::SelfIntersecting,
        None => LoopSimplicity::Indeterminate,
    })
}

type CycleParts<'a> = (Vec<BoundedLoopSpan<'a, End>>, ParityLoop<'a>, Orientation);

fn bounded_cycle<'a>(
    spans: &[BoundedLoopSpan<'a, VertexId>],
    contact: f64,
) -> Option<CycleParts<'a>> {
    let geometry = spans.iter().map(|span| span.geometry()).collect::<Vec<_>>();
    let SignedLineIntegralProof::Certified(integral) = certify_signed_line_integral(&geometry)
    else {
        return None;
    };
    let ends = spans
        .iter()
        .map(|span| {
            BoundedLoopSpan::new(
                span.geometry(),
                End::Vertex(span.tail()),
                End::Vertex(span.head()),
            )
            .with_contact_tolerance(contact)
        })
        .collect();
    Some((
        ends,
        ParityLoop::bounded(&geometry)?,
        integral.orientation(),
    ))
}

/// One edge that is a whole circle from the touched vertex back to it.
fn full_circle_cycle<'a>(
    store: &'a Store,
    loop_id: LoopId,
    fin_id: FinId,
    contact: f64,
) -> Result<Option<CycleParts<'a>>> {
    let fin = store.get(fin_id)?;
    let edge = store.get(fin.edge)?;
    let (Some(use_), Some((lo, hi)), Some(vertex)) =
        (fin.pcurve, edge.bounds, store.fin_tail(fin_id)?)
    else {
        return Ok(None);
    };
    let curve = store.get(use_.curve())?;
    if !matches!(curve, Curve2dGeom::Circle(_))
        || use_.closure_winding().is_some()
        || use_.seam().is_some()
        || !is_one_vertex_full_period_circle_edge(store, edge)?
        || certify_whole_fin_incidence(
            store,
            store.get(loop_id)?.face,
            loop_id,
            fin_id,
            LINEAR_RESOLUTION,
        ) != WholeFinIncidence::Certified
    {
        return Ok(None);
    }
    let map = use_.edge_to_pcurve();
    let (from, to) = traversal_bounds(fin.sense, ParamRange::new(lo, hi));
    let (start, end) = (map.map(from), map.map(to));
    let middle = 0.5 * start + 0.5 * end;
    let offset = use_.chart().apply(Point2::default(), [None, None])?;
    let (Some(orientation), Some(whole)) = (
        traversal_orientation([map.scale(), 1.0], fin.sense),
        ParityLoop::full_circle(curve, offset),
    ) else {
        return Ok(None);
    };
    let half = |from, to, tail, head| {
        BoundedLoopSpan::new(BoundedPcurveSpan::new(curve, from, to, offset), tail, head)
            .with_contact_tolerance(contact)
    };
    let (vertex, cut) = (End::Vertex(vertex), End::Cut(fin_id));
    let halves = vec![
        half(start, middle, vertex, cut),
        half(middle, end, cut, vertex),
    ];
    Ok(Some((halves, whole, orientation)))
}

#[cfg(test)]
mod tests {
    use super::split_into_cycles;

    #[test]
    fn walks_split_at_doubled_vertices_unless_these_interleave() {
        let split = |tails: &str, repeats| {
            let tails = tails.chars().collect::<Vec<_>>();
            let fins = (0..tails.len()).collect::<Vec<_>>();
            split_into_cycles(&fins, &tails, repeats)
        };
        // One edge from the vertex to itself, first, last and in between.
        assert_eq!(split("ppab", 1), Some(vec![vec![0], vec![1, 2, 3]]));
        assert_eq!(split("pabp", 1), Some(vec![vec![0, 1, 2], vec![3]]));
        assert_eq!(split("appb", 1), Some(vec![vec![1], vec![0, 2, 3]]));
        // Nested and consecutive doubled vertices.
        let nested = vec![vec![2, 3], vec![1, 4], vec![0, 5]];
        assert_eq!(split("apqrqp", 2), Some(nested));
        let beside = vec![vec![0, 1], vec![3, 4], vec![2, 5]];
        assert_eq!(split("papqrq", 2), Some(beside));
        // Interleaved, and visited three times.
        assert_eq!(split("paqbpcqd", 2), None);
        assert_eq!(split("papbpc", 2), None);
    }
}
