//! The clustered analysis against two references on random sketches: one
//! dense orthogonal basis over the whole sketch, and the rank of a Jacobian
//! differenced from formulas written here.

use super::large::{Noise, families};
use super::{pt, seg};
use crate::diagnose::{Method, diagnose_with};
use crate::system::System;
use crate::{
    AnyConstraint, Constraint as K, Diagnostics, ExtendedConstraint as X, LineId, PointId, Sketch,
    SolveOptions,
};

struct Pick(Noise);

impl Pick {
    fn below(&mut self, n: usize) -> usize {
        (((self.0.next() + 0.5) * n as f64) as usize).min(n - 1)
    }
}

/// A satisfied random sketch: clouds of points and lines, each dimensioned
/// at its measured values, joined by a few dimensions between neighbors.
/// `rich` over-dimensions some clouds, so there is redundancy.
fn random(seed: u64, clouds: usize, rich: bool) -> Sketch {
    let mut s = Sketch::new();
    let mut r = Pick(Noise(seed));
    let mut all: Vec<Vec<PointId>> = Vec::new();
    let mut lines: Vec<Vec<LineId>> = Vec::new();
    for c in 0..clouds {
        let n = 3 + r.below(4);
        let p: Vec<PointId> = (0..n)
            .map(|_| {
                let (x, y) = (4.0 * r.0.next(), 4.0 * r.0.next());
                pt(&mut s, 5.0 * c as f64 + x, y)
            })
            .collect();
        let l: Vec<LineId> = (1..n).map(|i| seg(&mut s, p[i - 1], p[i])).collect();
        all.push(p);
        lines.push(l);
    }
    let add = |s: &mut Sketch, r: &mut Pick, i: usize, j: usize| {
        let (a, b) = (all[i][r.below(all[i].len())], all[j][r.below(all[j].len())]);
        let (l, m) = (
            lines[i][r.below(lines[i].len())],
            lines[j][r.below(lines[j].len())],
        );
        let c: AnyConstraint = match r.below(7) {
            0 | 1 if a != b => K::Distance { a, b, value: 1.0 }.into(),
            2 if a != b => K::HorizontalDistance { a, b, value: 1.0 }.into(),
            3 if a != b => K::VerticalDistance { a, b, value: 1.0 }.into(),
            4 if l != m => K::Angle {
                a: l,
                b: m,
                value: 1.0,
            }
            .into(),
            5 => X::SignedDistancePointLine {
                point: a,
                line: m,
                value: 1.0,
            }
            .into(),
            _ => K::Length {
                line: l,
                value: 1.0,
            }
            .into(),
        };
        let value = s.measure(c).unwrap();
        if value.abs() > 0.05 {
            s.add_any_constraint(c.with_dimension(value).unwrap())
                .unwrap();
        }
    };
    for i in 0..clouds {
        let within = if rich && r.below(3) == 0 { 14 } else { 5 };
        for _ in 0..within {
            add(&mut s, &mut r, i, i);
        }
        if i > 0 {
            for _ in 0..1 + r.below(3) {
                add(&mut s, &mut r, i - 1, i);
            }
        }
    }
    s
}

fn both(s: &Sketch) -> [Diagnostics; 2] {
    let sys = System::build(s).unwrap();
    let opts = SolveOptions::default();
    [Method::Dense, Method::Clusters].map(|m| diagnose_with(&sys, &sys.x0, &opts, m))
}

fn agree(name: &str, [a, b]: &[Diagnostics; 2]) {
    assert_eq!((a.rank, a.dof), (b.rank, b.dof), "{name}");
    assert_eq!(a.redundant, b.redundant, "{name}");
    assert_eq!(a.conflicting, b.conflicting, "{name}");
    assert_eq!(a.points, b.points, "{name}");
    assert_eq!(a.circles, b.circles, "{name}");
    assert_eq!(a.entities.len(), b.entities.len(), "{name}");
    for (p, q) in a.redundancy_sets.iter().zip(&b.redundancy_sets) {
        assert_eq!((p.constraint, &p.with), (q.constraint, &q.with), "{name}");
    }
    for (p, q) in a.entities.iter().zip(&b.entities) {
        assert_eq!((p.entity, p.dof), (q.entity, q.dof), "{name}");
        if let ([u], [v]) = (&p.directions[..], &q.directions[..]) {
            assert!(
                (u[0] * v[1] - u[1] * v[0]).abs() < 1e-6,
                "{name} {u:?} {v:?}"
            );
        }
    }
}

#[test]
fn clusters_agree_with_one_dense_basis() {
    let (mut free, mut redundant) = (0, 0);
    for seed in 0..60 {
        for rich in [false, true] {
            let s = random(1 + 7919 * seed, 6, rich);
            let d = both(&s);
            agree(&format!("seed {seed} rich {rich}"), &d);
            free += usize::from(d[0].dof > 0);
            redundant += d[0].redundant.len();
        }
    }
    // The sample holds both kinds.
    assert!(free > 20 && redundant > 100, "{free} {redundant}");
    for case in families(300) {
        let mut s = case.sketch;
        s.solve(&SolveOptions::default());
        agree(case.name, &both(&s));
    }
}

/// The residual of a dimension, written out on plain coordinates.
fn residual(s: &Sketch, x: &[f64], c: &AnyConstraint) -> f64 {
    let at = |p: PointId| {
        let k = s.points().position(|q| q.0 == p).unwrap();
        [x[2 * k], x[2 * k + 1]]
    };
    let ends = |l: LineId| {
        let l = s.line(l).unwrap();
        let (a, b) = (at(l.start), at(l.end));
        (a, [b[0] - a[0], b[1] - a[1]])
    };
    let len = |v: [f64; 2]| (v[0] * v[0] + v[1] * v[1]).sqrt();
    match *c {
        AnyConstraint::Base(K::Distance { a, b, value }) => {
            len([at(a)[0] - at(b)[0], at(a)[1] - at(b)[1]]) - value
        }
        AnyConstraint::Base(K::HorizontalDistance { a, b, value }) => at(b)[0] - at(a)[0] - value,
        AnyConstraint::Base(K::VerticalDistance { a, b, value }) => at(b)[1] - at(a)[1] - value,
        AnyConstraint::Base(K::Length { line, value }) => len(ends(line).1) - value,
        AnyConstraint::Base(K::Angle { a, b, value }) => {
            let ((_, u), (_, v)) = (ends(a), ends(b));
            let (sin, cos) = kcore::math::sincos(value);
            // Zero when v has the direction of u turned by the value.
            let w = [cos * u[0] - sin * u[1], sin * u[0] + cos * u[1]];
            (w[0] * v[1] - w[1] * v[0]) / (len(u) * len(v))
        }
        AnyConstraint::Extended(X::SignedDistancePointLine { point, line, value }) => {
            let ((a, d), p) = (ends(line), at(point));
            (d[0] * (p[1] - a[1]) - d[1] * (p[0] - a[0])) / len(d) - value
        }
        _ => unreachable!(),
    }
}

/// Rank by Gaussian elimination with full pivoting.
fn rank(mut m: Vec<Vec<f64>>) -> usize {
    let mut rank = 0;
    while !m.is_empty() {
        let mut best = (0, 0, 0.0_f64);
        for (i, row) in m.iter().enumerate() {
            for (j, v) in row.iter().enumerate() {
                if v.abs() > best.2 {
                    best = (i, j, v.abs());
                }
            }
        }
        if best.2 < 1e-6 {
            break;
        }
        let top = m.swap_remove(best.0);
        for row in &mut m {
            let f = row[best.1] / top[best.1];
            for (v, t) in row.iter_mut().zip(&top) {
                *v -= f * t;
            }
        }
        rank += 1;
    }
    rank
}

#[test]
fn ranks_match_differenced_formulas() {
    let mut deficient = 0;
    for seed in 0..40 {
        let s = random(5 + 104_729 * seed, 5, seed % 2 == 0);
        let x: Vec<f64> = s.points().flat_map(|(_, p)| [p.x, p.y]).collect();
        let h = 1e-5;
        let rows: Vec<Vec<f64>> = s
            .all_constraints()
            .map(|(_, c)| {
                assert!(residual(&s, &x, &c).abs() < 1e-12);
                (0..x.len())
                    .map(|k| {
                        let mut y = x.clone();
                        y[k] = x[k] + h;
                        let up = residual(&s, &y, &c);
                        y[k] = x[k] - h;
                        (up - residual(&s, &y, &c)) / (2.0 * h)
                    })
                    .collect()
            })
            .collect();
        let (want, m) = (rank(rows.clone()), rows.len());
        let [_, d] = both(&s);
        assert_eq!(d.rank, want, "seed {seed}");
        // Every row beyond the rank is reported.
        assert_eq!(d.redundant.len(), m - want, "seed {seed}");
        deficient += usize::from(want < m);
    }
    assert!(deficient > 5, "{deficient}");
}
