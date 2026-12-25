//! Large sketches: the sparse path's work grows linearly along a chain
//! (counted multiply-adds, not wall time), and a 2,000-unknown sketch
//! solves and diagnoses with hand-derived verdicts.

use super::bits;
use super::diagnose::ladder;
use crate::{ConstraintStatus, SolveOptions, SolveStatus};

#[test]
fn sparse_step_work_grows_linearly_with_chain_length() {
    let opts = SolveOptions {
        diagnose: false,
        ..SolveOptions::default()
    };
    let mut per_unknown = Vec::new();
    for n in [100, 400] {
        let (mut s, _) = ladder(n);
        let r = s.solve(&opts);
        assert_eq!(r.status, SolveStatus::Solved, "{r:?}");
        per_unknown
            .push(r.factorization_ops as f64 / (r.iterations as f64 * s.unknown_count() as f64));
    }
    // Ops per unknown per iteration is flat (envelope width is bounded);
    // a dense step would grow 16-fold between these sizes.
    assert!(per_unknown[1] < 1.5 * per_unknown[0], "{per_unknown:?}");
}

#[test]
fn two_thousand_unknowns_solve_and_diagnose() {
    // 499 cells: 4 * 500 = 2,000 unknowns in one connected component.
    let (mut s, _) = ladder(499);
    assert_eq!(s.unknown_count(), 2000);
    let mut copy = s.clone();
    let r = s.solve(&SolveOptions::default());
    assert_eq!(r.status, SolveStatus::Solved, "{r:?}");
    let d = r.diagnostics.unwrap();
    assert_eq!((d.dof, d.status), (0, ConstraintStatus::FullyConstrained));
    assert!(d.entities.is_empty());
    let r2 = copy.solve(&SolveOptions::default());
    assert_eq!(r2.status, SolveStatus::Solved);
    assert_eq!(bits(&s), bits(&copy));
}
