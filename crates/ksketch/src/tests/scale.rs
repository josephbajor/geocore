//! Large sketches: the sparse path's work grows linearly along a chain
//! (counted multiply-adds, not wall time), and a 2,000-unknown sketch
//! solves and diagnoses with hand-derived verdicts.
//! Ten thousand entities also need no deep stack.

use super::diagnose::ladder;
use super::{bits, pt, seg};
use crate::{Constraint, ConstraintStatus, LineId, PointId, Sketch, SolveOptions, SolveStatus};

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

/// A closed staircase of about `n` lines, fully constrained: every line by
/// its direction and its length (`hub` false), or every corner by its
/// distances from one origin.
pub(crate) fn staircase(n: usize, hub: bool) -> Sketch {
    let mut s = Sketch::new();
    let o = pt(&mut s, 0.0, 0.0);
    s.fix_point(o).unwrap();
    let steps = n / 2;
    let mut p: Vec<PointId> = vec![o];
    for i in 0..steps {
        let (x, y) = (i as f64, 0.5 * i as f64);
        p.push(pt(&mut s, x + 1.01, y + 0.01));
        p.push(pt(&mut s, x + 1.02, y + 0.52));
    }
    p.push(pt(&mut s, 0.0, 0.5 * steps as f64));
    let k = p.len();
    let l: Vec<LineId> = (0..k).map(|i| seg(&mut s, p[i], p[(i + 1) % k])).collect();
    for (i, &line) in l.iter().enumerate() {
        s.add_constraint(if i % 2 == 0 {
            Constraint::Horizontal { line }
        } else {
            Constraint::Vertical { line }
        })
        .unwrap();
    }
    for i in 0..steps {
        let far = (i + 1) as f64;
        let [a, b] = if hub {
            [
                Constraint::HorizontalDistance {
                    a: o,
                    b: p[2 * i + 1],
                    value: far,
                },
                Constraint::VerticalDistance {
                    a: o,
                    b: p[2 * i + 2],
                    value: 0.5 * far,
                },
            ]
        } else {
            [(2 * i, 1.0), (2 * i + 1, 0.5)]
                .map(|(j, value)| Constraint::Length { line: l[j], value })
        };
        s.add_constraint(a).unwrap();
        s.add_constraint(b).unwrap();
    }
    s
}

/// Solves, diagnoses, and extracts; returns the operation count.
fn exercise(s: &mut Sketch) -> u64 {
    let r = s.solve(&SolveOptions::default());
    assert_eq!(r.status, SolveStatus::Solved);
    let d = r.diagnostics.unwrap();
    assert_eq!((d.dof, d.redundant.len(), d.conflicting.len()), (0, 0, 0));
    assert_eq!(s.profiles().unwrap().len(), 1);
    r.factorization_ops
}

#[test]
fn factorization_cost_grows_linearly() {
    for hub in [false, true] {
        let small = exercise(&mut staircase(200, hub));
        let large = exercise(&mut staircase(2000, hub));
        assert!(large <= 13 * small, "{small} {large}");
    }
}

/// Stack given to the large case. Debug builds use the most.
const STACK: usize = 256 * 1024;

#[test]
fn ten_thousand_entities_need_no_deep_stack() {
    let case = || {
        exercise(&mut staircase(10_000, false));
    };
    std::thread::Builder::new()
        .name("ksketch-bounded-stack".into())
        .stack_size(STACK)
        .spawn(case)
        .unwrap()
        .join()
        .unwrap();
}

/// Not a test: prints times (`cargo test --release -p ksketch scale_times
/// -- --ignored --nocapture`).
#[test]
#[ignore = "timing"]
fn scale_times() {
    for n in [100, 1000, 10_000] {
        for hub in [false, true] {
            let mut s = staircase(n, hub);
            let clock = std::time::Instant::now();
            let quick = SolveOptions {
                diagnose: false,
                ..SolveOptions::default()
            };
            s.solve(&quick);
            let solve = clock.elapsed();
            s.diagnose(&quick);
            let diagnose = clock.elapsed() - solve;
            s.profiles().unwrap();
            let profiles = clock.elapsed() - solve - diagnose;
            eprintln!(
                "{n} lines, hub {hub}: {solve:?} {diagnose:?} {profiles:?}, {} unknowns",
                s.unknown_count()
            );
        }
    }
}
