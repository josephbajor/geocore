//! Dragging. Oracles: closed-form linkages and projections, distances
//! recomputed from coordinates, and random feasible motions that must not
//! come closer than the reported nearest configuration.
#![allow(clippy::disallowed_methods)]

use super::large::{Noise, families};
use super::{bits, close, pt, seg, xy};
use crate::{
    AnyConstraint, Constraint as K, DragOutcome, DragReport, ExtendedConstraint as X, LineId,
    PointId, Sketch, SketchError, SolveOptions, StallCause,
};

fn drag(s: &mut Sketch, targets: &[(PointId, [f64; 2])]) -> DragReport {
    let r = s.drag_points(targets, &SolveOptions::default()).unwrap();
    assert!(r.max_residual <= 1e-8, "{r:?}");
    let gap = targets
        .iter()
        .map(|&(p, t)| dist(xy(s, p), t))
        .fold(0.0, f64::max);
    assert!((r.gap - gap).abs() <= 1e-12);
    r
}

fn dist(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

fn length(s: &mut Sketch, line: LineId, value: f64) {
    s.add_constraint(K::Length { line, value }).unwrap();
}

/// Crank 1 about the origin, coupler 3.5, rocker 3 about (4, 0), C above the
/// diagonal BD; P rides on the coupler at (2, 1.5) in its frame.
fn coupler(theta: f64) -> [[f64; 2]; 3] {
    let b = [theta.cos(), theta.sin()];
    let d = [4.0 - b[0], -b[1]];
    let l = d[0].hypot(d[1]);
    let along = (3.5 * 3.5 - 3.0 * 3.0 + l * l) / (2.0 * l);
    let up = (3.5 * 3.5 - along * along).sqrt();
    let u = [d[0] / l, d[1] / l];
    let c = [
        b[0] + along * u[0] - up * u[1],
        b[1] + along * u[1] + up * u[0],
    ];
    let e = [(c[0] - b[0]) / 3.5, (c[1] - b[1]) / 3.5];
    let p = [
        b[0] + 2.0 * e[0] - 1.5 * e[1],
        b[1] + 2.0 * e[1] + 1.5 * e[0],
    ];
    [b, c, p]
}

fn linkage(theta: f64) -> (Sketch, [PointId; 3]) {
    let mut s = Sketch::new();
    let a = pt(&mut s, 0.0, 0.0);
    let d = pt(&mut s, 4.0, 0.0);
    s.fix_point(a).unwrap();
    s.fix_point(d).unwrap();
    let [b, c, p] = coupler(theta).map(|q| pt(&mut s, q[0], q[1]));
    for (from, to, value) in [
        (a, b, 1.0),
        (b, c, 3.5),
        (c, d, 3.0),
        (b, p, 2.5),
        (c, p, 1.5_f64.hypot(1.5)),
    ] {
        let line = seg(&mut s, from, to);
        length(&mut s, line, value);
    }
    (s, [b, c, p])
}

#[test]
fn a_linkage_follows_its_coupler_curve_all_the_way_round() {
    let (mut s, ids) = linkage(0.3);
    let steps = 90;
    for k in 1..=steps {
        let theta = 0.3 + std::f64::consts::TAU * f64::from(k) / f64::from(steps);
        let want = coupler(theta);
        let r = drag(&mut s, &[(ids[2], want[2])]);
        assert_eq!(r.outcome, DragOutcome::Reached, "{k}: {r:?}");
        for (id, w) in ids.iter().zip(want) {
            assert!(close(xy(&s, *id), w, 1e-6), "{k}: {:?} {w:?}", xy(&s, *id));
        }
    }
}

#[test]
fn off_the_coupler_curve_the_foot_of_the_normal_is_found() {
    for k in 0..24 {
        let theta = 0.2 + 0.26 * f64::from(k);
        let (mut s, ids) = linkage(theta - 0.15);
        let h = 1e-5;
        let (lo, hi) = (coupler(theta - h)[2], coupler(theta + h)[2]);
        let t = [hi[0] - lo[0], hi[1] - lo[1]];
        let n = dist(hi, lo);
        let want = coupler(theta);
        for side in [0.05, -0.05] {
            let target = [want[2][0] - side * t[1] / n, want[2][1] + side * t[0] / n];
            let r = drag(&mut s, &[(ids[2], target)]);
            assert_eq!(r.outcome, DragOutcome::Nearest, "{k}: {r:?}");
            assert!((r.gap - 0.05).abs() < 1e-8, "{k}: {r:?}");
            for (id, w) in ids.iter().zip(want) {
                assert!(close(xy(&s, *id), w, 1e-6), "{k}: {:?} {w:?}", xy(&s, *id));
            }
        }
    }
}

#[test]
fn the_rest_moves_as_little_as_it_can() {
    // A bar of length 2 dragged by one end: the other end takes the point of
    // the circle about the target nearest to where it was. What is not
    // connected does not move by a bit.
    let mut s = Sketch::new();
    let p = pt(&mut s, 0.0, 0.0);
    let q = pt(&mut s, 2.0, 0.0);
    let bar = seg(&mut s, p, q);
    length(&mut s, bar, 2.0);
    let far = pt(&mut s, 7.1, 3.3);
    let other = pt(&mut s, 9.2, 3.4);
    seg(&mut s, far, other);
    let still = [xy(&s, far), xy(&s, other)];
    let t = [0.4, 1.1];
    let r = drag(&mut s, &[(p, t)]);
    assert_eq!(r.outcome, DragOutcome::Reached);
    let away = [2.0 - t[0], -t[1]];
    let l = away[0].hypot(away[1]);
    let want = [t[0] + 2.0 * away[0] / l, t[1] + 2.0 * away[1] / l];
    assert!(close(xy(&s, q), want, 1e-7), "{:?} {want:?}", xy(&s, q));
    assert_eq!([xy(&s, far), xy(&s, other)], still);
    // An unconstrained point simply goes there.
    let r = drag(&mut s, &[(far, [1.0, -8.0])]);
    assert_eq!(
        (r.outcome, xy(&s, far)),
        (DragOutcome::Reached, [1.0, -8.0])
    );
}

#[test]
fn two_points_share_the_miss_between_them() {
    // A bar of length 2 with targets 5 apart: least squares centers it on
    // their midpoint, along their line.
    let mut s = Sketch::new();
    let p = pt(&mut s, 0.0, 0.0);
    let q = pt(&mut s, 2.0, 0.0);
    let bar = seg(&mut s, p, q);
    length(&mut s, bar, 2.0);
    let r = drag(&mut s, &[(p, [1.0, 1.0]), (q, [4.0, 5.0])]);
    assert_eq!(r.outcome, DragOutcome::Nearest, "{r:?}");
    assert!((r.gap - 1.5).abs() < 1e-7);
    assert!(close(xy(&s, p), [2.5 - 0.6, 3.0 - 0.8], 1e-7));
    assert!(close(xy(&s, q), [2.5 + 0.6, 3.0 + 0.8], 1e-7));
}

#[test]
fn a_target_straight_across_the_circle_is_rounded_to_the_near_side() {
    // The start is the farthest point of the circle: stationary, but not a
    // minimum.
    let mut s = Sketch::new();
    let o = pt(&mut s, 0.0, 0.0);
    s.fix_point(o).unwrap();
    let p = pt(&mut s, 2.0, 0.0);
    let bar = seg(&mut s, o, p);
    length(&mut s, bar, 2.0);
    let r = drag(&mut s, &[(p, [-5.0, 0.0])]);
    assert_eq!(r.outcome, DragOutcome::Nearest, "{r:?}");
    assert!(close(xy(&s, p), [-2.0, 0.0], 1e-7), "{:?}", xy(&s, p));
}

#[test]
fn one_sided_conditions_stop_and_release_a_drag() {
    let mut s = Sketch::new();
    let a = pt(&mut s, 0.0, 0.0);
    let b = pt(&mut s, 4.0, 0.0);
    s.fix_point(a).unwrap();
    s.fix_point(b).unwrap();
    let line = seg(&mut s, a, b);
    let p = pt(&mut s, 1.0, 0.0);
    s.add_extended_constraint(X::PointOnSegment { point: p, line })
        .unwrap();
    for (target, want, outcome) in [
        ([6.0, 1.0], [4.0, 0.0], DragOutcome::Nearest),
        ([2.5, 1.0], [2.5, 0.0], DragOutcome::Nearest),
        ([-3.0, -1.0], [0.0, 0.0], DragOutcome::Nearest),
        ([3.0, 0.0], [3.0, 0.0], DragOutcome::Reached),
        ([4.0, 0.0], [4.0, 0.0], DragOutcome::Reached),
    ] {
        let r = drag(&mut s, &[(p, target)]);
        assert_eq!(r.outcome, outcome, "{target:?} {r:?}");
        assert!(close(xy(&s, p), want, 1e-7), "{target:?} {:?}", xy(&s, p));
    }
    // On a quarter arc of radius 2 about the origin.
    let mut s = Sketch::new();
    let c = pt(&mut s, 0.0, 0.0);
    let a = pt(&mut s, 2.0, 0.0);
    let b = pt(&mut s, 0.0, 2.0);
    for q in [c, a, b] {
        s.fix_point(q).unwrap();
    }
    let arc = s.add_arc(c, a, b, false).unwrap();
    let p = pt(&mut s, 2.0_f64.sqrt(), 2.0_f64.sqrt());
    s.add_extended_constraint(X::PointOnArc { point: p, arc })
        .unwrap();
    for (target, want) in [
        ([3.0, -4.0], [2.0, 0.0]),
        ([3.0, 4.0], [1.2, 1.6]),
        ([-3.0, 3.0], [0.0, 2.0]),
    ] {
        let r = drag(&mut s, &[(p, target)]);
        assert_eq!(r.outcome, DragOutcome::Nearest, "{target:?} {r:?}");
        assert!(close(xy(&s, p), want, 1e-7), "{target:?} {:?}", xy(&s, p));
    }
}

#[test]
fn a_fixed_point_stays_and_bad_requests_are_refused() {
    let mut s = Sketch::new();
    let a = pt(&mut s, 1.0, 2.0);
    s.fix_point(a).unwrap();
    let r = drag(&mut s, &[(a, [3.0, 2.0])]);
    assert_eq!((r.outcome, r.gap), (DragOutcome::Nearest, 2.0));
    assert_eq!(xy(&s, a), [1.0, 2.0]);
    let opts = SolveOptions::default();
    assert!(matches!(
        s.drag_points(&[(a, [f64::NAN, 0.0])], &opts),
        Err(SketchError::InvalidValue { .. })
    ));
    assert_eq!(
        s.drag_points(&[(a, [0.0, 0.0]), (a, [1.0, 0.0])], &opts),
        Err(SketchError::DegenerateReference)
    );
    // Contradictory: nothing moves.
    let b = pt(&mut s, 5.0, 2.0);
    for value in [1.0, 2.0] {
        s.add_constraint(K::Distance { a, b, value }).unwrap();
    }
    let before = bits(&s);
    let r = s.drag_points(&[(b, [0.0, 0.0])], &opts).unwrap();
    assert!(matches!(r.outcome, DragOutcome::Unsolved(_)), "{r:?}");
    assert_eq!(bits(&s), before);
}

/// A tree of bars and pins with random extra bars; every bar's length is
/// what it is at the start.
fn framework(seed: u64) -> (Sketch, Vec<PointId>, Vec<(usize, usize, f64)>) {
    let mut noise = Noise(seed);
    let mut s = Sketch::new();
    let n = 6 + (seed % 7) as usize;
    let at: Vec<[f64; 2]> = (0..n)
        .map(|_| [8.0 * noise.next(), 8.0 * noise.next()])
        .collect();
    let ids: Vec<PointId> = at.iter().map(|q| pt(&mut s, q[0], q[1])).collect();
    s.fix_point(ids[0]).unwrap();
    let mut bars = Vec::new();
    for i in 1..n {
        let links = if noise.next() > 0.1 { 2 } else { 1 };
        for _ in 0..links {
            let j = ((noise.next() + 0.5) * i as f64) as usize;
            if bars
                .iter()
                .all(|b: &(usize, usize, f64)| (b.0, b.1) != (i, j))
            {
                bars.push((i, j, dist(at[i], at[j])));
            }
        }
    }
    for &(i, j, value) in &bars {
        let line = seg(&mut s, ids[i], ids[j]);
        length(&mut s, line, value);
    }
    (s, ids, bars)
}

#[test]
fn random_frameworks_hold_and_end_nearest() {
    let mut ends = [0_usize; 3];
    for seed in 1..=150 {
        let (mut s, ids, bars) = framework(seed);
        let mut noise = Noise(seed + 1000);
        for round in 0..4 {
            let k = 1 + ((noise.next() + 0.5) * (ids.len() - 1) as f64) as usize;
            let target = [9.0 * noise.next(), 9.0 * noise.next()];
            let mut twin = s.clone();
            let r = drag(&mut s, &[(ids[k], target)]);
            // The same call again gives the same bits.
            drag(&mut twin, &[(ids[k], target)]);
            assert_eq!(bits(&s), bits(&twin));
            for &(i, j, l) in &bars {
                let now = dist(xy(&s, ids[i]), xy(&s, ids[j]));
                assert!((now - l).abs() < 1e-8, "{seed}/{round}");
            }
            match r.outcome {
                DragOutcome::Reached => {
                    ends[0] += 1;
                    assert!(r.gap <= 1e-8, "{seed}/{round} {r:?}");
                }
                DragOutcome::Nearest => {
                    ends[1] += 1;
                    // Small feasible motions do not come closer.
                    for _ in 0..12 {
                        let mut near = s.clone();
                        for &id in &ids[1..] {
                            let q = xy(&near, id);
                            let (dx, dy) = (0.02 * noise.next(), 0.02 * noise.next());
                            near.move_point(id, q[0] + dx, q[1] + dy).unwrap();
                        }
                        if near.solve(&SolveOptions::default()).max_residual > 1e-8 {
                            continue;
                        }
                        let gap = dist(xy(&near, ids[k]), target);
                        assert!(gap >= r.gap - 1e-7, "{seed}/{round} {gap} {r:?}");
                    }
                }
                DragOutcome::Stopped(cause) => {
                    ends[2] += 1;
                    if cause == StallCause::BranchFlip {
                        assert!(!r.flips.is_empty());
                    } else {
                        eprintln!("{seed}/{round} {r:?}");
                    }
                }
                DragOutcome::Unsolved(_) => panic!("{seed}/{round} {r:?}"),
            }
        }
    }
    eprintln!("reached, nearest, stopped: {ends:?}");
    assert!(ends[0] > 100 && ends[1] > 100, "{ends:?}");
    assert!(ends[2] <= 12, "{ends:?}");
}

/// The families of large sketches, let loose from where they were pinned.
fn loose(unknowns: usize) -> Vec<(&'static str, Sketch, PointId)> {
    let mut out = Vec::new();
    for case in families(unknowns) {
        let mut s = case.sketch;
        assert!(s.solve(&SolveOptions::default()).max_residual < 1e-6);
        let pins: Vec<_> = s
            .all_constraints()
            .filter(|(_, c)| matches!(c, AnyConstraint::Base(K::Fix { .. })))
            .map(|(id, _)| id)
            .collect();
        for id in pins {
            s.remove_constraint(id).unwrap();
        }
        let held = case.want[case.want.len() / 2].0;
        out.push((case.name, s, held));
    }
    out
}

#[test]
fn loose_families_follow_the_pointer() {
    for (name, mut s, p) in loose(300) {
        let from = xy(&s, p);
        for k in 1..=5 {
            let t = [from[0] + 0.03 * f64::from(k), from[1] - 0.02 * f64::from(k)];
            let r = drag(&mut s, &[(p, t)]);
            assert_eq!(r.outcome, DragOutcome::Reached, "{name} {r:?}");
        }
    }
}

/// Not a test: prints the time of one drag call.
#[test]
#[ignore = "timing"]
fn drag_times() {
    for unknowns in [50, 500, 5000] {
        for (name, mut s, p) in loose(unknowns) {
            let from = xy(&s, p);
            let n = s.unknown_count();
            let mut times = Vec::new();
            let mut steps = 0;
            for k in 1..=20 {
                let t = [from[0] + 0.03 * f64::from(k), from[1] - 0.02 * f64::from(k)];
                let clock = std::time::Instant::now();
                let r = drag(&mut s, &[(p, t)]);
                times.push(clock.elapsed().as_secs_f64() * 1e3);
                steps = steps.max(r.iterations);
                assert_eq!(r.outcome, DragOutcome::Reached, "{name} {r:?}");
            }
            times.sort_by(f64::total_cmp);
            eprintln!(
                "{name:18} {n:5} unknowns: median {:.3} ms, worst {:.3} ms, {steps} steps",
                times[10], times[19]
            );
        }
    }
}

#[test]
fn a_tangent_disc_dragged_through_its_line_stays_on_its_side() {
    let mut s = Sketch::new();
    let a = pt(&mut s, -9.0, 0.0);
    let b = pt(&mut s, 9.0, 0.0);
    s.fix_point(a).unwrap();
    s.fix_point(b).unwrap();
    let line = seg(&mut s, a, b);
    let c = pt(&mut s, 0.0, 1.0);
    let curve = s.add_circle(c, 1.0, false).unwrap().into();
    s.add_constraint(K::TangentLineCurve { line, curve })
        .unwrap();
    s.add_constraint(K::Radius { curve, value: 1.0 }).unwrap();
    let r = drag(&mut s, &[(c, [3.0, -2.0])]);
    assert_eq!(r.outcome, DragOutcome::Nearest, "{r:?}");
    assert!(close(xy(&s, c), [3.0, 1.0], 1e-7), "{:?}", xy(&s, c));
}
