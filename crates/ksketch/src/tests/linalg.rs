//! Minimum-norm least squares and rank basis against closed-form answers.

use crate::linalg::{RowBasis, min_norm_lstsq};

fn cols(rows: &[&[f64]]) -> Vec<Vec<f64>> {
    let n = rows.first().map_or(0, |r| r.len());
    (0..n)
        .map(|j| rows.iter().map(|r| r[j]).collect())
        .collect()
}

#[test]
#[allow(clippy::type_complexity)]
fn min_norm_solutions_match_closed_form() {
    // (rows, rhs, expected x, expected rank)
    let cases: Vec<(Vec<&[f64]>, Vec<f64>, Vec<f64>, usize)> = vec![
        // Square nonsingular.
        (
            vec![&[2.0, 1.0], &[1.0, 3.0]],
            vec![3.0, 5.0],
            vec![0.8, 1.4],
            2,
        ),
        // Underdetermined x + y = 2 -> minimum norm (1, 1).
        (vec![&[1.0, 1.0]], vec![2.0], vec![1.0, 1.0], 1),
        // x + 2y + 2z = 9 -> (1, 2, 2) (the row direction scaled).
        (vec![&[1.0, 2.0, 2.0]], vec![9.0], vec![1.0, 2.0, 2.0], 1),
        // Rank-deficient duplicate rows, consistent.
        (
            vec![&[1.0, 1.0], &[2.0, 2.0]],
            vec![2.0, 4.0],
            vec![1.0, 1.0],
            1,
        ),
        // Overdetermined inconsistent: least squares of x = 1, x = 3 -> 2.
        (vec![&[1.0], &[1.0]], vec![1.0, 3.0], vec![2.0], 1),
        // Zero column stays exactly zero.
        (vec![&[0.0, 3.0]], vec![6.0], vec![0.0, 2.0], 1),
        // All zero.
        (vec![&[0.0, 0.0]], vec![1.0], vec![0.0, 0.0], 0),
    ];
    for (rows, b, expected, rank) in cases {
        let (x, r) = min_norm_lstsq(&cols(&rows), &b);
        assert_eq!(r, rank, "{rows:?}");
        for (xi, ei) in x.iter().zip(&expected) {
            assert!((xi - ei).abs() <= 1e-14, "{rows:?}: {x:?} vs {expected:?}");
        }
    }
}

#[test]
fn zero_columns_get_bit_exact_zero_steps() {
    let (x, _) = min_norm_lstsq(
        &cols(&[&[0.0, 1.0, 0.0, 2.0], &[0.0, 3.0, 0.0, -1.0]]),
        &[1.0, 2.0],
    );
    assert_eq!(x[0].to_bits(), 0.0_f64.to_bits());
    assert_eq!(x[2].to_bits(), 0.0_f64.to_bits());
}

#[test]
fn row_basis_rank_and_membership() {
    let mut basis = RowBasis::default();
    assert!(basis.add(&[1.0, 0.0, 0.0]));
    assert!(!basis.add(&[2.0, 0.0, 0.0]));
    assert!(basis.add(&[1.0, 1.0, 0.0]));
    assert!(!basis.add(&[3.0, -2.0, 0.0]));
    assert!(!basis.add(&[0.0, 0.0, 0.0]));
    assert_eq!(basis.rank(), 2);
    assert!(basis.contains(&[0.0, 1.0, 0.0]));
    assert!(!basis.contains(&[0.0, 0.0, 1.0]));
}
