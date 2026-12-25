//! Sketches made of many loosely coupled parts. Every family has a known
//! solution, a known number of freedoms, and a size parameter, so solve and
//! diagnosis are checked against hand-derived values and timed at any size.

use super::{pt, seg, xy};
use crate::{Constraint as K, ExtendedConstraint as X, PointId, Sketch, SolveOptions, SolveStatus};

/// Deterministic offsets in `[-0.5, 0.5)`.
pub(crate) struct Noise(pub(crate) u64);

impl Noise {
    pub(crate) fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((self.0 >> 40) as f64) / ((1_u64 << 24) as f64) - 0.5
    }
}

/// A large sketch, the solution of some of its points, and its freedoms.
pub(crate) struct Case {
    pub(crate) name: &'static str,
    pub(crate) sketch: Sketch,
    pub(crate) want: Vec<(PointId, [f64; 2])>,
    pub(crate) dof: usize,
}

/// One 3 x 2 plate with a hole in its middle; `corner` is not placed.
fn plate(s: &mut Sketch, at: [f64; 2], noise: &mut Noise, wobble: f64) -> ([PointId; 4], PointId) {
    let mut put = |x: f64, y: f64| {
        let (dx, dy) = (wobble * noise.next(), wobble * noise.next());
        s.add_point(at[0] + x + dx, at[1] + y + dy).unwrap()
    };
    let p = [put(0.0, 0.0), put(3.0, 0.0), put(3.0, 2.0), put(0.0, 2.0)];
    let c = put(1.5, 1.0);
    let l = [0, 1, 2, 3].map(|i| seg(s, p[i], p[(i + 1) % 4]));
    for i in [0, 2] {
        s.add_constraint(K::Horizontal { line: l[i] }).unwrap();
        s.add_constraint(K::Vertical { line: l[i + 1] }).unwrap();
    }
    for (i, value) in [(0, 3.0), (1, 2.0)] {
        s.add_constraint(K::Length { line: l[i], value }).unwrap();
    }
    s.add_extended_constraint(X::MidpointOf {
        point: c,
        a: p[0],
        b: p[2],
    })
    .unwrap();
    let hole = s.add_circle(c, 0.4, false).unwrap();
    s.add_constraint(K::Radius {
        curve: hole.into(),
        value: 0.5,
    })
    .unwrap();
    (p, c)
}

fn corners(at: [f64; 2]) -> [[f64; 2]; 4] {
    [[0.0, 0.0], [3.0, 0.0], [3.0, 2.0], [0.0, 2.0]].map(|q| [at[0] + q[0], at[1] + q[1]])
}

/// `n` plates that share nothing: every one is its own component.
pub(crate) fn scattered(n: usize) -> Case {
    let mut s = Sketch::new();
    let mut noise = Noise(7);
    let mut want = Vec::new();
    for i in 0..n {
        let at = [4.0 * (i % 40) as f64, 3.0 * (i / 40) as f64];
        let (p, _) = plate(&mut s, at, &mut noise, 0.1);
        s.add_constraint(K::Fix {
            point: p[0],
            x: at[0],
            y: at[1],
        })
        .unwrap();
        want.extend(p.into_iter().zip(corners(at)));
    }
    Case {
        name: "scattered plates",
        sketch: s,
        want,
        dof: 0,
    }
}

/// `n` plates in a row, each a fixed step from the one before.
pub(crate) fn pattern(n: usize) -> Case {
    let mut s = Sketch::new();
    let mut noise = Noise(11);
    let mut want = Vec::new();
    let mut first = Vec::new();
    for i in 0..n {
        let at = [4.0 * i as f64, 0.5 * i as f64];
        let (p, _) = plate(&mut s, at, &mut noise, 0.1);
        first.push(p[0]);
        want.extend(p.into_iter().zip(corners(at)));
    }
    s.add_constraint(K::Fix {
        point: first[0],
        x: 0.0,
        y: 0.0,
    })
    .unwrap();
    if n > 1 {
        s.add_constraint(K::Fix {
            point: first[1],
            x: 4.0,
            y: 0.5,
        })
        .unwrap();
        s.space_evenly(&first).unwrap();
    }
    Case {
        name: "linear pattern",
        sketch: s,
        want,
        dof: 0,
    }
}

/// A strip of `n` triangles held by side lengths only, its first side fixed.
pub(crate) fn truss(n: usize) -> Case {
    let mut s = Sketch::new();
    let mut noise = Noise(3);
    let at = |i: usize| [0.5 * i as f64, if i.is_multiple_of(2) { 0.0 } else { 0.8 }];
    let p: Vec<PointId> = (0..n + 2)
        .map(|i| {
            let q = at(i);
            let k = if i < 2 { 0.0 } else { 0.05 };
            pt(&mut s, q[0] + k * noise.next(), q[1] + k * noise.next())
        })
        .collect();
    for q in &p[..2] {
        s.fix_point(*q).unwrap();
    }
    for i in 2..n + 2 {
        for back in [1, 2] {
            let (a, b) = (at(i), at(i - back));
            let value = ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt();
            s.add_constraint(K::Distance {
                a: p[i],
                b: p[i - back],
                value,
            })
            .unwrap();
        }
    }
    Case {
        name: "truss strip",
        sketch: s,
        want: p.iter().enumerate().map(|(i, &q)| (q, at(i))).collect(),
        dof: 0,
    }
}

/// `n` links hinged in a line, both ends on the ground: `n - 2` freedoms.
pub(crate) fn hinged(n: usize) -> Case {
    let mut s = Sketch::new();
    let p: Vec<PointId> = (0..=n)
        .map(|i| pt(&mut s, 0.6 * i as f64, if i % 2 == 0 { 0.0 } else { 0.81 }))
        .collect();
    for w in p.windows(2) {
        s.add_constraint(K::Distance {
            a: w[0],
            b: w[1],
            value: 1.0,
        })
        .unwrap();
    }
    for end in [p[0], p[n]] {
        s.fix_point(end).unwrap();
    }
    Case {
        name: "hinged chain",
        sketch: s,
        want: vec![(p[0], [0.0, 0.0])],
        dof: n - 2,
    }
}

/// A square lattice of `m x m` points on lengths and one diagonal per cell:
/// separators grow with `m`, and all but the first row of cells close
/// rings, so redundancy is left out by dropping the closing bars.
pub(crate) fn sheet(m: usize) -> Case {
    let mut s = Sketch::new();
    let mut noise = Noise(5);
    let mut p = Vec::new();
    for i in 0..m * m {
        let k = if i < 2 { 0.0 } else { 0.03 };
        let (x, y) = ((i % m) as f64, (i / m) as f64);
        p.push(pt(&mut s, x + k * noise.next(), y + k * noise.next()));
    }
    s.fix_point(p[0]).unwrap();
    s.fix_point(p[1]).unwrap();
    let mut bar = |a: usize, b: usize, value: f64| {
        s.add_constraint(K::Distance {
            a: p[a],
            b: p[b],
            value,
        })
        .unwrap();
    };
    let diagonal = 2.0_f64.sqrt();
    for y in 0..m {
        for x in 0..m {
            let i = y * m + x;
            match (x, y) {
                (0 | 1, 0) => {}
                // Along the first row from the two before it, one row up.
                (_, 0) => {
                    bar(i, i - 1, 1.0);
                    bar(i, i + m - 1, diagonal);
                }
                (0, _) => {
                    bar(i, i - m, 1.0);
                    bar(i, i - m + 1, diagonal);
                }
                _ => {
                    bar(i, i - m, 1.0);
                    bar(i, i - 1, 1.0);
                }
            }
        }
    }
    Case {
        name: "sheet",
        sketch: s,
        want: (0..m * m)
            .map(|i| (p[i], [(i % m) as f64, (i / m) as f64]))
            .collect(),
        dof: 0,
    }
}

/// Every family at about `unknowns` unknowns.
pub(crate) fn families(unknowns: usize) -> Vec<Case> {
    vec![
        scattered(unknowns / 11),
        pattern(unknowns / 11),
        truss(unknowns / 2 - 2),
        hinged(unknowns / 2 - 1),
        sheet(((unknowns / 2) as f64).sqrt() as usize),
    ]
}

/// Solves and checks one case; returns both times.
fn run(case: &mut Case) -> [std::time::Duration; 2] {
    let quick = SolveOptions {
        diagnose: false,
        ..SolveOptions::default()
    };
    let clock = std::time::Instant::now();
    let r = case.sketch.solve(&quick);
    let solve = clock.elapsed();
    assert_eq!(r.status, SolveStatus::Solved, "{}: {r:?}", case.name);
    // The residual tolerance is relative to the extent, and a long strip
    // turns it into a larger offset at its free end.
    let reach = case.want.iter().fold(1.0_f64, |m, w| m.max(w.1[0]));
    for (p, q) in &case.want {
        let at = xy(&case.sketch, *p);
        let off = (at[0] - q[0]).abs().max((at[1] - q[1]).abs());
        assert!(off < 1e-6 * reach.max(10.0), "{}: {at:?} {q:?}", case.name);
    }
    let clock = std::time::Instant::now();
    let d = case.sketch.diagnose(&quick).unwrap();
    let diagnose = clock.elapsed();
    assert_eq!(
        (d.dof, d.redundant.len(), d.conflicting.len()),
        (case.dof, 0, 0),
        "{}",
        case.name
    );
    [solve, diagnose]
}

#[test]
fn families_solve_to_their_known_coordinates() {
    for unknowns in [60, 700] {
        for mut case in families(unknowns) {
            run(&mut case);
        }
    }
}

/// Not a test: prints times (`cargo test --release -p ksketch family_times
/// -- --ignored --nocapture`).
#[test]
#[ignore = "timing"]
fn family_times() {
    for unknowns in [100, 1000, 5000, 20_000] {
        for case in families(unknowns) {
            let mut best = [std::time::Duration::MAX; 2];
            let (name, n) = (case.name, case.sketch.unknown_count());
            for _ in 0..3 {
                let mut again = Case {
                    sketch: case.sketch.clone(),
                    want: case.want.clone(),
                    ..case
                };
                let t = run(&mut again);
                best = [best[0].min(t[0]), best[1].min(t[1])];
            }
            eprintln!(
                "{name:17} {n:6} unknowns: solve {:8.2} ms, diagnose {:8.2} ms",
                best[0].as_secs_f64() * 1e3,
                best[1].as_secs_f64() * 1e3
            );
        }
    }
}

/// `n` plates, every one with a second, contradicting width; the ids of the
/// contradicting dimensions.
fn contradictory(n: usize) -> (Sketch, Vec<crate::ConstraintId>) {
    let mut s = scattered(n).sketch;
    let bottoms: Vec<_> = s.lines().map(|(id, _)| id).step_by(4).collect();
    let extra = bottoms
        .into_iter()
        .map(|line| s.add_constraint(K::Length { line, value: 3.5 }).unwrap())
        .collect();
    (s, extra)
}

#[test]
fn every_part_reports_its_own_contradiction() {
    let (s, extra) = contradictory(12);
    let d = s.diagnose(&SolveOptions::default()).unwrap();
    assert_eq!(d.conflicting, extra);
    // Each with the width it contradicts and nothing from another plate.
    for set in &d.conflict_sets {
        assert_eq!(set.with.len(), 1);
    }
    assert_eq!((d.dof, d.redundant.len()), (0, 0));
}

/// Not a test: prints times.
#[test]
#[ignore = "timing"]
fn conflict_times() {
    for n in [10, 100, 1000] {
        let (s, extra) = contradictory(n);
        let clock = std::time::Instant::now();
        let d = s.diagnose(&SolveOptions::default()).unwrap();
        eprintln!(
            "{n} contradictions, {} unknowns: diagnose {:.2} ms",
            d.unknowns,
            clock.elapsed().as_secs_f64() * 1e3
        );
        assert_eq!(d.conflicting, extra);
    }
}

/// Not a test: prints where the time of a solve goes.
#[test]
#[ignore = "timing"]
fn solve_stages() {
    use crate::branch::Witnesses;
    use crate::system::System;
    let time = |name: &str, f: &mut dyn FnMut()| {
        let clock = std::time::Instant::now();
        f();
        eprintln!("  {name}: {:.2} ms", clock.elapsed().as_secs_f64() * 1e3);
    };
    for case in families(5000) {
        eprintln!("{}", case.name);
        let s = &case.sketch;
        let mut sys = None;
        time("build", &mut || sys = System::build(s));
        let sys = sys.unwrap();
        let mut parts = Vec::new();
        time("split", &mut || parts = crate::parts::split(&sys));
        time("witnesses", &mut || {
            for p in &parts {
                Witnesses::take(&p.sys, &p.sys.x0, 1e-10);
            }
        });
        let opts = SolveOptions {
            diagnose: false,
            ..SolveOptions::default()
        };
        time("solve", &mut || {
            let r = s.clone().solve(&opts);
            eprintln!("  {} steps {} substeps", r.iterations, r.substeps);
        });
    }
}
