//! Minimum-norm least squares and rank basis against closed-form answers.

#![allow(clippy::disallowed_methods, clippy::needless_range_loop)]

use super::large::Noise;
use crate::kkt::{Kkt, SparseRow};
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

/// `K x` by its definition: `[I + B, A^T; A, 0]`.
fn apply(rows: &[SparseRow], block: &[(usize, usize, f64)], n: usize, x: &[f64]) -> Vec<f64> {
    let mut y = vec![0.0; n + rows.len()];
    y[..n].copy_from_slice(&x[..n]);
    for &(a, b, v) in block {
        y[a] += v * x[b];
        if a != b {
            y[b] += v * x[a];
        }
    }
    for (r, row) in rows.iter().enumerate() {
        for (&c, &v) in row.cols.iter().zip(&row.vals) {
            y[c] += v * x[n + r];
            y[n + r] += v * x[c];
        }
    }
    y
}

#[test]
fn indefinite_saddle_systems_are_solved_and_their_inertia_known() {
    // Random rows and curvature; the inertia oracle is the Gram-Schmidt
    // null space of the rows and a dense Cholesky factorization of the
    // curvature restricted to it.
    let mut noise = Noise(11);
    let mut convex = [0_usize; 2];
    for case in 0..400 {
        let n = 4 + case % 9;
        let m = 1 + case % (n - 2);
        let mut make = |strength: f64| {
            let rows: Vec<SparseRow> = (0..m)
                .map(|r| {
                    let at = [r, (r + 2) % n, (r * r + 3) % n];
                    SparseRow::from_pairs(at.map(|c| (c, noise.next())).to_vec())
                })
                .collect();
            let block: Vec<(usize, usize, f64)> = (0..n)
                .flat_map(|a| [(a, a), (a, (a + 1).min(n - 1))])
                .map(|(a, b)| (a, b, strength * noise.next()))
                .collect();
            (rows, block)
        };
        let strength = [2.0, 1e3, 1e8][case % 3];
        let (rows, block) = make(strength);
        let first = Kkt::new(&rows, n, 0.0, 1e-12, &block);
        let (rows2, block2) = make(strength);
        let again = first.again(&rows2, 0.0, &block2);
        let tries = [(Some(first), rows, block), (again, rows2, block2)];
        for (kkt, rows, block) in tries {
            let Some(mut kkt) = kkt.filter(Kkt::finished) else {
                continue;
            };
            if (0..m).any(|r| kkt.dropped(r)) {
                continue;
            }
            let want: Vec<f64> = (0..n + m).map(|i| (i as f64).sin()).collect();
            let mut x = apply(&rows, &block, n, &want);
            let size = x.iter().fold(0.0_f64, |a, v| a.max(v.abs()));
            let b = x.clone();
            kkt.solve(&mut x);
            let back = apply(&rows, &block, n, &x);
            for (p, q) in back.iter().zip(&b) {
                assert!((p - q).abs() <= 1e-7 * size, "{case}: {p} {q}");
            }
            // Null space of the rows.
            let mut basis: Vec<Vec<f64>> = Vec::new();
            let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(p, q)| p * q).sum::<f64>();
            let mut add = |mut v: Vec<f64>| {
                for _ in 0..2 {
                    for q in &basis {
                        let k = dot(&v, q);
                        v.iter_mut().zip(q).for_each(|(a, b)| *a -= k * b);
                    }
                }
                let l = dot(&v, &v).sqrt();
                if l > 1e-6 {
                    v.iter_mut().for_each(|a| *a /= l);
                    basis.push(v);
                }
            };
            for row in &rows {
                let mut v = vec![0.0; n];
                for (&c, &w) in row.cols.iter().zip(&row.vals) {
                    v[c] = w;
                }
                add(v);
            }
            for c in 0..n {
                let mut v = vec![0.0; n];
                v[c] = 1.0;
                add(v);
            }
            if basis.len() != n {
                continue;
            }
            let null = &basis[m..];
            let mut h: Vec<Vec<f64>> = null
                .iter()
                .map(|v| {
                    let mut wide = v.clone();
                    wide.resize(n + m, 0.0);
                    let y = apply(&rows, &block, n, &wide);
                    null.iter().map(|w| dot(w, &y[..n])).collect()
                })
                .collect();
            let mut least = f64::INFINITY;
            for k in 0..h.len() {
                let d = h[k][k];
                least = least.min(d);
                for i in k + 1..h.len() {
                    let l = h[i][k] / d;
                    for j in k..h.len() {
                        h[i][j] -= l * h[k][j];
                    }
                }
            }
            if least.abs() < 1e-6 * strength {
                continue;
            }
            assert_eq!(kkt.convex(), least > 0.0, "{case} {least}");
            convex[usize::from(least > 0.0)] += 1;
        }
    }
    assert!(convex[0] > 100 && convex[1] > 50, "{convex:?}");
}
