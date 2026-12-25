//! Loop start selection for cylinder faces with two winding loops.
//!
//! A face whose loops wind once around the axis in opposite directions has
//! no seam edge; consumers that need a simply connected chart (the
//! tessellator) cut it along the straight UV segment joining the two
//! loops' start vertices, choosing the copy of the second start nearest to
//! the first. Whether that cut stays inside the face depends on which
//! vertices start the loops: a cut ending at a notch corner, or slanting
//! across a dip of the other loop, crosses the boundary. The loop order is
//! cyclic, so the start is free; this module rotates both winding loops to
//! the first start pair (by increasing angular offset, then loop order)
//! whose cut meets no boundary segment except at its own ends.
//!
//! On a cylinder every planned pcurve is an exact UV segment (rulings are
//! vertical, cross-section arcs horizontal), so the test is exact segment
//! geometry, not sampling.

use kgeom::curve2d::Curve2d;
use kgeom::vec::Point2;
use ktopo::entity::Sense;
use ktopo::geom::Curve2dGeom;

use super::charts::FinPlan;
use crate::check::FULL_TURN;

/// Charted traversal endpoints of one planned fin.
fn ends(fin: &FinPlan) -> Option<(Point2, Point2)> {
    let Some(Curve2dGeom::Line(line)) = &fin.curve else {
        return None;
    };
    let ascending = (fin.map.0 > 0.0) == (fin.sense == Sense::Forward);
    let (first, second) = if ascending {
        (fin.range.lo, fin.range.hi)
    } else {
        (fin.range.hi, fin.range.lo)
    };
    let shift = f64::from(fin.chart.period_shifts()[0]) * FULL_TURN;
    let at = |q: f64| {
        let point = line.eval(q);
        Point2::new(point.x + shift, point.y)
    };
    Some((at(first), at(second)))
}

fn winding(segments: &[(Point2, Point2)]) -> i64 {
    let advance: f64 = segments.iter().map(|(a, b)| b.x - a.x).sum();
    (advance / FULL_TURN).round() as i64
}

fn orient(a: Point2, b: Point2, c: Point2) -> f64 {
    (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)
}

fn on_segment(a: Point2, b: Point2, p: Point2) -> bool {
    p.x >= a.x.min(b.x) && p.x <= a.x.max(b.x) && p.y >= a.y.min(b.y) && p.y <= a.y.max(b.y)
}

/// Closed segment intersection, including collinear overlap and touching.
fn meets(p: (Point2, Point2), q: (Point2, Point2)) -> bool {
    let d1 = orient(q.0, q.1, p.0);
    let d2 = orient(q.0, q.1, p.1);
    let d3 = orient(p.0, p.1, q.0);
    let d4 = orient(p.0, p.1, q.1);
    if ((d1 > 0.0 && d2 < 0.0) || (d1 < 0.0 && d2 > 0.0))
        && ((d3 > 0.0 && d4 < 0.0) || (d3 < 0.0 && d4 > 0.0))
    {
        return true;
    }
    (d1 == 0.0 && on_segment(q.0, q.1, p.0))
        || (d2 == 0.0 && on_segment(q.0, q.1, p.1))
        || (d3 == 0.0 && on_segment(p.0, p.1, q.0))
        || (d4 == 0.0 && on_segment(p.0, p.1, q.1))
}

/// Whether the cut `from → to` (shrunk off its ends) avoids every boundary
/// segment of every loop and its neighbouring period copies.
fn clear(from: Point2, to: Point2, boundary: &[Vec<(Point2, Point2)>]) -> bool {
    let lerp = |t: f64| Point2::new(from.x + (to.x - from.x) * t, from.y + (to.y - from.y) * t);
    let cut = (lerp(1.0e-6), lerp(1.0 - 1.0e-6));
    boundary.iter().flatten().all(|&(a, b)| {
        (-2..=2).all(|turns: i32| {
            let shift = f64::from(turns) * FULL_TURN;
            let moved = (Point2::new(a.x + shift, a.y), Point2::new(b.x + shift, b.y));
            !meets(cut, moved)
        })
    })
}

/// Rotate the two winding loops of a cylinder face so the cut joining their
/// starts lies inside the face. Faces without exactly one `+1` and one `-1`
/// loop, or without a clear cut, are left unchanged.
pub(super) fn choose_starts(loops: &mut [Vec<FinPlan>]) {
    let Some(boundary) = loops
        .iter()
        .map(|fins| fins.iter().map(ends).collect::<Option<Vec<_>>>())
        .collect::<Option<Vec<_>>>()
    else {
        return;
    };
    let winding_loops: Vec<usize> = (0..boundary.len())
        .filter(|&index| winding(&boundary[index]) != 0)
        .collect();
    let [first, second] = winding_loops[..] else {
        return;
    };
    if winding(&boundary[first]) + winding(&boundary[second]) != 0 {
        return;
    }
    let mut pairs = Vec::new();
    for (i, &(from, _)) in boundary[first].iter().enumerate() {
        for (j, &(to, _)) in boundary[second].iter().enumerate() {
            let turns = ((to.x - from.x) / FULL_TURN).round();
            let to = Point2::new(to.x - turns * FULL_TURN, to.y);
            pairs.push(((to.x - from.x).abs(), i, j, from, to));
        }
    }
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));
    if let Some(&(_, i, j, _, _)) = pairs
        .iter()
        .find(|(_, _, _, from, to)| clear(*from, *to, &boundary))
    {
        loops[first].rotate_left(i);
        loops[second].rotate_left(j);
    }
}
