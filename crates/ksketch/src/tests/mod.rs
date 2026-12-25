//! Unit tests. Oracles are closed-form geometry, hand-derived DOF counts,
//! and exact invariants; never the solver's own earlier output.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::float_cmp)]

mod audit;
mod branch;
mod constraints;
mod continuation;
mod curves;
mod decompose;
mod derive;
mod diagnose;
mod drag;
mod free_profiles;
mod freedom;
mod intersect;
mod jacobian;
mod large;
mod linalg;
mod loops;
mod model;
mod profile;
mod recovery;
mod recut;
mod scale;
mod solve;

use crate::{LineId, PointId, Sketch, SolveOptions, SolveReport, SolveStatus};

pub(crate) fn pt(s: &mut Sketch, x: f64, y: f64) -> PointId {
    s.add_point(x, y).unwrap()
}

pub(crate) fn seg(s: &mut Sketch, a: PointId, b: PointId) -> LineId {
    s.add_line(a, b, false).unwrap()
}

pub(crate) fn xy(s: &Sketch, p: PointId) -> [f64; 2] {
    let q = s.point(p).unwrap();
    [q.x, q.y]
}

pub(crate) fn solve(s: &mut Sketch) -> SolveReport {
    s.solve(&SolveOptions::default())
}

pub(crate) fn assert_solved(s: &mut Sketch) -> SolveReport {
    let r = solve(s);
    assert_eq!(r.status, SolveStatus::Solved, "report: {r:?}");
    r
}

pub(crate) fn close(a: [f64; 2], b: [f64; 2], tol: f64) -> bool {
    (a[0] - b[0]).abs() <= tol && (a[1] - b[1]).abs() <= tol
}

/// Bit patterns of every coordinate and radius, for exact comparisons.
pub(crate) fn bits(s: &Sketch) -> Vec<u64> {
    let mut out: Vec<u64> = s
        .points()
        .flat_map(|(_, p)| [p.x.to_bits(), p.y.to_bits()])
        .collect();
    out.extend(s.circles().map(|(_, c)| c.radius.to_bits()));
    out
}
