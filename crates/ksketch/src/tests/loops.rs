//! Self-crossing offsets. Oracles: closed-form areas, and for random
//! polygons the distance of sampled places from the original outline.
#![allow(clippy::disallowed_methods)]

use super::audit::area;
use super::large::Noise;
use super::{assert_solved, pt, seg, solve};
use crate::{LineId, OffsetLoop, PointId, ProfileSource as C, Sketch, SketchError};

/// A closed polygon of construction lines, its corners fixed.
fn polygon(at: &[[f64; 2]]) -> (Sketch, Vec<C>, Vec<PointId>) {
    let mut s = Sketch::new();
    let ids: Vec<PointId> = at.iter().map(|p| pt(&mut s, p[0], p[1])).collect();
    let n = ids.len();
    let lines: Vec<LineId> = (0..n)
        .map(|i| seg(&mut s, ids[i], ids[(i + 1) % n]))
        .collect();
    for &l in &lines {
        s.set_construction(C::Line(l), true).unwrap();
    }
    for &p in &ids {
        s.fix_point(p).unwrap();
    }
    (s, lines.into_iter().map(C::Line).collect(), ids)
}

/// Offsets; everything determined, nothing redundant, nothing moved.
fn offset(s: &mut Sketch, chain: &[C], d: f64) -> Vec<OffsetLoop> {
    let out = s.offset_loops(chain, d).unwrap();
    let r = solve(s);
    assert_eq!(r.iterations, 0, "{r:?}");
    let d = r.diagnostics.unwrap();
    assert_eq!(d.dof, 0);
    assert!(d.redundant.is_empty() && d.conflicting.is_empty());
    out
}

#[test]
fn a_dumbbell_falls_into_two_and_a_notch_closes() {
    // Two 4 x 4 squares joined by a neck of height 1 and length 4.
    let at = [
        [0.0, 0.0],
        [4.0, 0.0],
        [4.0, 1.5],
        [8.0, 1.5],
        [8.0, 0.0],
        [12.0, 0.0],
        [12.0, 4.0],
        [8.0, 4.0],
        [8.0, 2.5],
        [4.0, 2.5],
        [4.0, 4.0],
        [0.0, 4.0],
    ];
    let (s, chain, _) = polygon(&at);
    // Inward by 0.6: the neck is gone, 2.8 x 2.8 is left of each square.
    let mut inside = s.clone();
    let loops = offset(&mut inside, &chain, 0.6);
    assert_eq!(loops.len(), 2);
    let p = inside.profiles().unwrap();
    assert_eq!(p.len(), 2);
    assert!((area(&p) - 2.0 * 2.8 * 2.8).abs() < 1e-9, "{}", area(&p));
    // Still an offset: 0.7 leaves 2.6 x 2.6.
    for l in &loops {
        inside.set_chain_offset(&l.chain, 0.7).unwrap();
    }
    assert_solved(&mut inside);
    let p = inside.profiles().unwrap();
    assert!((area(&p) - 2.0 * 2.6 * 2.6).abs() < 1e-8);
    // By 0.3 it stays one piece: each square 3.4^2, the neck 0.4 x 4.6.
    let mut slim = s.clone();
    assert_eq!(offset(&mut slim, &chain, 0.3).len(), 1);
    let p = slim.profiles().unwrap();
    assert!((area(&p) - (2.0 * 3.4 * 3.4 + 0.4 * 4.6)).abs() < 1e-9);
    // Outward by 2.5 the space over the neck (4 wide) closes: a 17 x 9
    // rectangle.
    let mut out = s.clone();
    assert_eq!(offset(&mut out, &chain, -2.5).len(), 1);
    let p = out.profiles().unwrap();
    assert!((area(&p) - 17.0 * 9.0).abs() < 1e-9, "{}", area(&p));
    // Nothing is 2 or more from the outline.
    let mut none = s.clone();
    assert!(none.offset_loops(&chain, 2.1).is_err());
    assert_eq!(none.snapshot(), s.snapshot());
}

#[test]
fn a_bite_out_of_a_plate_splits_the_inner_offset() {
    // A 10 x 4 plate with a half disc of radius 2 bitten out of the top;
    // inward by 1.2 the bite's partner (radius 3.2) reaches the bottom's.
    let mut s = Sketch::new();
    let p = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 4.0],
        [7.0, 4.0],
        [3.0, 4.0],
        [0.0, 4.0],
        [5.0, 4.0],
    ]
    .map(|p| pt(&mut s, p[0], p[1]));
    let line = |s: &mut Sketch, i: usize, j: usize| C::Line(seg(s, p[i], p[j]));
    let chain = [
        line(&mut s, 0, 1),
        line(&mut s, 1, 2),
        line(&mut s, 2, 3),
        C::Arc(s.add_arc(p[6], p[4], p[3], false).unwrap()),
        line(&mut s, 4, 5),
        line(&mut s, 5, 0),
    ];
    for &c in &chain {
        s.set_construction(c, true).unwrap();
    }
    for q in [0, 1, 2, 4, 5, 6] {
        s.fix_point(p[q]).unwrap();
    }
    s.add_constraint(crate::Constraint::HorizontalPoints { a: p[2], b: p[3] })
        .unwrap();
    let loops = offset(&mut s, &chain, 1.2);
    assert_eq!(loops.len(), 2);
    // Each: from x = 1.2 to the circle, 1.2 <= y <= 2.8, u = 4 - y.
    let r = 3.2_f64;
    let half = |u: f64| 0.5 * (u * (r * r - u * u).sqrt() + r * r * (u / r).asin());
    let want = 3.8 * 1.6 - (half(2.8) - half(1.2));
    let profiles = s.profiles().unwrap();
    assert_eq!(profiles.len(), 2);
    let got = area(&profiles);
    assert!((got - 2.0 * want).abs() < 1e-9, "{got} {want}");
}

#[test]
fn an_open_chain_loses_the_loop_it_makes() {
    // A V-shaped dip, narrow at the bottom, offset to its inside.
    let mut s = Sketch::new();
    let p = [[0.0, 0.0], [4.0, 0.0], [5.0, -1.0], [6.0, 0.0], [10.0, 0.0]]
        .map(|p| pt(&mut s, p[0], p[1]));
    let chain: Vec<C> = p
        .windows(2)
        .map(|w| C::Line(seg(&mut s, w[0], w[1])))
        .collect();
    for q in p {
        s.fix_point(q).unwrap();
    }
    // To the left by 3 (beyond 1 + sqrt(2), where the bottom's partner
    // reaches the level ones'): the flanks' partners are used up between those of
    // the level parts, which now cover the dip as one line.
    let mut deep = s.clone();
    let loops = deep.offset_loops(&chain, 3.0).unwrap();
    assert_eq!(loops.len(), 1);
    assert_eq!(loops[0].sources, [chain[0]]);
    // By 0.5 all four stay.
    let loops = s.offset_loops(&chain, 0.5).unwrap();
    assert_eq!(loops[0].sources, chain);
    assert_solved(&mut s);
}

fn gap(p: [f64; 2], at: &[[f64; 2]]) -> f64 {
    let n = at.len();
    (0..n)
        .map(|i| {
            let (a, b) = (at[i], at[(i + 1) % n]);
            let d = [b[0] - a[0], b[1] - a[1]];
            let t = ((p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1]) / (d[0] * d[0] + d[1] * d[1]);
            let t = t.clamp(0.0, 1.0);
            (a[0] + t * d[0] - p[0]).hypot(a[1] + t * d[1] - p[1])
        })
        .fold(f64::INFINITY, f64::min)
}

fn inside(p: [f64; 2], at: &[[f64; 2]]) -> bool {
    let n = at.len();
    let mut odd = false;
    for i in 0..n {
        let (a, b) = (at[i], at[(i + 1) % n]);
        if (a[1] > p[1]) != (b[1] > p[1])
            && p[0] < a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1])
        {
            odd = !odd;
        }
    }
    odd
}

#[test]
fn random_stars_keep_exactly_what_is_far_enough_inside() {
    let mut noise = Noise(77);
    let (mut several, mut one, mut refused) = (0, 0, 0);
    for round in 0..160 {
        let n = 6 + round % 14;
        let at: Vec<[f64; 2]> = (0..n)
            .map(|i| {
                let t = std::f64::consts::TAU * (i as f64 + 0.6 * noise.next()) / n as f64;
                let r = 5.8 + 9.0 * noise.next();
                [r * t.cos(), r * t.sin()]
            })
            .collect();
        let (mut s, chain, _) = polygon(&at);
        let d = 0.2 + 1.8 * (noise.next() + 0.5);
        let before = s.snapshot();
        if let Err(e) = s.offset_loops(&chain, d) {
            assert_eq!(s.snapshot(), before);
            assert!(!matches!(e, SketchError::InvalidValue { .. }));
            refused += 1;
            eprintln!("{round} {e}");
            continue;
        }
        let r = solve(&mut s);
        let diagnosis = r.diagnostics.unwrap();
        assert!(diagnosis.redundant.is_empty() && diagnosis.dof == 0);
        let loops: Vec<Vec<[f64; 2]>> = s
            .profiles()
            .unwrap()
            .iter()
            .map(|p| {
                assert!(p.holes.is_empty());
                let start = |g: &crate::ProfileSegment| match g {
                    crate::ProfileSegment::Line { start, .. } => *start,
                    _ => unreachable!(),
                };
                p.outer.segments.iter().map(start).collect()
            })
            .collect();
        if loops.len() > 1 {
            several += 1
        } else {
            one += 1
        }
        // How far a mitred corner may reach beyond the distance.
        let turn = |i: usize| {
            let (a, b, c) = (at[(i + n - 1) % n], at[i], at[(i + 1) % n]);
            let (u, v) = ([b[0] - a[0], b[1] - a[1]], [c[0] - b[0], c[1] - b[1]]);
            (u[0] * v[1] - u[1] * v[0]).atan2(u[0] * v[0] + u[1] * v[1])
        };
        for _ in 0..600 {
            let p = [22.0 * noise.next(), 22.0 * noise.next()];
            let far = gap(p, &at);
            let kept = loops.iter().any(|l| inside(p, l));
            if kept {
                assert!(inside(p, &at) && far >= d - 1e-6, "{round} {p:?} {far} {d}");
            } else if inside(p, &at) && far > d + 1e-6 {
                let excused = (0..n).any(|i| {
                    let t = turn(i);
                    let r = (p[0] - at[i][0]).hypot(p[1] - at[i][1]);
                    t < 0.0 && r <= d / (0.5 * t).cos() + 1e-6
                });
                assert!(excused, "{round} {p:?} {far} {d}");
            }
        }
    }
    eprintln!("one {one}, several {several}, refused {refused}");
    assert!(one > 60 && several > 10 && refused < 40);
}
