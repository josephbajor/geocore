//! Meetings of free-form pairs against OpenCascade and a brute-force oracle.
//!
//! The pairs and what `GeomAPI_IntSS` makes of them are pinned under
//! `tests/fixtures/meet` by `scripts/oracle/occt/ssx_reference.py`.

use kgeom::nurbs::NurbsSurface;
use kgeom::surface::Surface;
use kgeom::vec::Point3;

use super::invert;
use super::meet::{MeetError, MeetOptions, Meeting, meet};
use super::meet_tests::{busy, show};
use super::{FreeformError, SplineCurve, SplineSurface};

const CASES: &str = include_str!("../../tests/fixtures/meet/cases.txt");
const REFERENCE: &str = include_str!("../../tests/fixtures/meet/reference.txt");

/// One component per OpenCascade.
pub(super) struct Known {
    closed: bool,
    length: f64,
    points: Vec<Point3>,
}

fn numbers(line: &str) -> Vec<f64> {
    line.split(' ').map(|x| x.parse().unwrap()).collect()
}

fn points(line: &str) -> Vec<Point3> {
    numbers(line)
        .chunks(3)
        .map(|c| Point3::new(c[0], c[1], c[2]))
        .collect()
}

pub(super) fn cases() -> Vec<(&'static str, [SplineSurface; 2])> {
    let mut lines = CASES.lines().filter(|l| !l.starts_with('#'));
    let mut out = Vec::new();
    while let Some(line) = lines.next() {
        let name = line.strip_prefix("case ").unwrap();
        let mut surface = || {
            let head = lines.next().unwrap().strip_prefix("surface ").unwrap();
            let head: Vec<usize> = head.split(' ').map(|x| x.parse().unwrap()).collect();
            let knots = numbers(lines.next().unwrap());
            let net = points(lines.next().unwrap());
            let weights = (head[2] == 1).then(|| numbers(lines.next().unwrap()));
            let nurbs = NurbsSurface::new(head[0], head[0], knots.clone(), knots, net, weights);
            SplineSurface::new(nurbs.unwrap()).unwrap()
        };
        out.push((name, [surface(), surface()]));
    }
    out
}

fn reference(name: &str) -> Vec<Known> {
    let mut lines = REFERENCE.lines().skip_while(|l| {
        l.strip_prefix("case ")
            .is_none_or(|l| l.split(' ').next() != Some(name))
    });
    lines.next().unwrap();
    let mut out = Vec::new();
    while let Some(head) = lines.next().and_then(|l| l.strip_prefix("component ")) {
        let head: Vec<&str> = head.split(' ').collect();
        out.push(Known {
            closed: head[0] == "1",
            length: head[1].parse().unwrap(),
            points: points(lines.next().unwrap()),
        });
    }
    out
}

fn length(c: &SplineCurve) -> f64 {
    let (a, b) = c.domain();
    b - a
}

/// Every curve is on both surfaces, in independent arithmetic, and every
/// component that OpenCascade finds is exactly one of the curves.
fn agrees(name: &str, [a, b]: &[SplineSurface; 2]) -> Meeting {
    let found = meet(a, b, &MeetOptions::default()).unwrap_or_else(|e| panic!("{name}: {e:?}"));
    let known = reference(name);
    assert_eq!(found.curves.len(), known.len(), "{name}");
    assert!(found.contacts.is_empty(), "{name}");
    let far = a.nurbs().points()[0].norm() * 1e-14;
    for c in &found.curves {
        assert!(!c.touch && c.traces.iter().all(|t| t.deviation <= 1.01e-9));
        let (lo, hi) = c.curve.domain();
        for i in 0..=40 {
            let p = c.curve.eval(lo + (hi - lo) * f64::from(i) / 40.0);
            for s in [a, b] {
                let d = distance(s, p);
                assert!(d < 1.02e-9 + far, "{name}: {d:.2e} off");
            }
        }
    }
    let mut used = vec![0; known.len()];
    for k in &known {
        let on = |p: Point3| {
            (0..used.len()).find(|&i| {
                let c = &found.curves[i];
                let reach = 1.01 * c.offset + 1e-10 + far;
                !invert::on_curve(&c.curve, p, reach).unwrap().is_empty()
            })
        };
        let hits: Vec<_> = k.points.iter().map(|&p| on(p)).collect();
        let i = hits[0].unwrap_or_else(|| panic!("{name}: a component is missing"));
        assert!(hits.iter().all(|h| *h == Some(i)), "{name}: {hits:?}");
        used[i] += 1;
        let c = &found.curves[i];
        assert_eq!(c.ends.is_none(), k.closed, "{name}");
        assert!((length(&c.curve) / k.length - 1.0).abs() < 1e-3, "{name}");
    }
    assert!(used.iter().all(|&n| n == 1), "{name}: {used:?}");
    found
}

/// Distance from a point next to a surface by the evaluator of `kgeom`:
/// the nearest of a coarse net, then Gauss-Newton steps.
fn distance(s: &SplineSurface, p: Point3) -> f64 {
    let (uv, _) = foot(s, p, None);
    (s.nurbs().eval(uv) - p).norm()
}

/// Parameters of the nearest point inside the domain, and whether `p` is
/// straight over it.
fn foot(s: &SplineSurface, p: Point3, near: Option<[f64; 2]>) -> ([f64; 2], bool) {
    let n = s.nurbs();
    let mut uv = near.unwrap_or_else(|| {
        let mut best = (f64::INFINITY, [0.5; 2]);
        for i in 0..=24 {
            for j in 0..=24 {
                let uv = [f64::from(i) / 24.0, f64::from(j) / 24.0];
                let d = (n.eval(uv) - p).norm();
                if d < best.0 {
                    best = (d, uv);
                }
            }
        }
        best.1
    });
    let mut over = false;
    for _ in 0..30 {
        let d = n.eval_derivs(uv, 1);
        let (a, b, r) = (d.du, d.dv, p - d.p);
        let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
        let det = aa * bb - ab * ab;
        let (x, y) = (r.dot(a), r.dot(b));
        let step = [(x * bb - y * ab) / det, (y * aa - x * ab) / det];
        let next = [uv[0] + step[0], uv[1] + step[1]];
        let kept = next.map(|x| x.clamp(0.0, 1.0));
        over = kept == next;
        let size = (kept[0] - uv[0]).abs().max((kept[1] - uv[1]).abs());
        uv = kept;
        if size < 1e-14 {
            break;
        }
    }
    (uv, over)
}

/// Brute force: components of the sign change of one surface's height over
/// the other on a dense net, as the places of the cells they run through.
/// Cells over the rim of the other surface are left out.
fn marched(a: &SplineSurface, b: &SplineSurface, n: usize) -> Vec<Vec<Point3>> {
    let mut height = vec![None; (n + 1) * (n + 1)];
    let mut last: Option<[f64; 2]> = None;
    for i in 0..=n {
        for j in 0..=n {
            let uv = [i as f64 / n as f64, j as f64 / n as f64];
            let p = a.nurbs().eval(uv);
            let mut at = foot(b, p, last.filter(|_| j > 0));
            // Steps may settle on a far fold: compare with a fresh start.
            if !at.1 || (i * 31 + j) % 7 == 0 {
                at = foot(b, p, None);
            }
            last = at.1.then_some(at.0);
            if at.1 {
                let normal = b.normal(at.0).unwrap();
                height[i * (n + 1) + j] = Some((p - b.nurbs().eval(at.0)).dot(normal));
            }
        }
    }
    let corners = |i: usize, j: usize| {
        [[i, j], [i + 1, j], [i + 1, j + 1], [i, j + 1]].map(|[i, j]| height[i * (n + 1) + j])
    };
    let mut parent: Vec<usize> = (0..n * n).collect();
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let mut hit = vec![false; n * n];
    for i in 0..n {
        for j in 0..n {
            let c = corners(i, j);
            if c.iter().any(Option::is_none) {
                continue;
            }
            let c = c.map(|x| x.unwrap() > 0.0);
            hit[i * n + j] = c.iter().any(|x| *x != c[0]);
            // Joined with a neighbour through an edge whose ends differ.
            if i > 0 && hit[(i - 1) * n + j] && hit[i * n + j] && c[0] != c[3] {
                let (p, q) = (
                    root(&mut parent, (i - 1) * n + j),
                    root(&mut parent, i * n + j),
                );
                parent[p] = q;
            }
            if j > 0 && hit[i * n + j - 1] && hit[i * n + j] && c[0] != c[1] {
                let (p, q) = (
                    root(&mut parent, i * n + j - 1),
                    root(&mut parent, i * n + j),
                );
                parent[p] = q;
            }
        }
    }
    let mut out: Vec<(usize, Vec<Point3>)> = Vec::new();
    for (k, hit) in hit.into_iter().enumerate() {
        if hit {
            let r = root(&mut parent, k);
            let uv = [k / n, k % n].map(|x| (x as f64 + 0.5) / n as f64);
            let p = a.nurbs().eval(uv);
            match out.iter_mut().find(|o| o.0 == r) {
                Some(o) => o.1.push(p),
                None => out.push((r, vec![p])),
            }
        }
    }
    out.into_iter().map(|o| o.1).collect()
}

/// The curves of a meeting and the components on the net are the same,
/// apart from curves too short for the net.
fn marches(name: &str, [a, b]: &[SplineSurface; 2], found: &Meeting, n: usize) {
    let parts = marched(a, b, n);
    let size = (a.nurbs().eval([1.0, 1.0]) - a.nurbs().eval([0.0, 0.0])).norm();
    let cell = 2.5 * size / n as f64;
    let samples: Vec<Vec<Point3>> = found
        .curves
        .iter()
        .map(|c| {
            let (lo, hi) = c.curve.domain();
            let count = (4.0 * (hi - lo) / cell).ceil() as usize + 2;
            (0..=count)
                .map(|i| c.curve.eval(lo + (hi - lo) * i as f64 / count as f64))
                .collect()
        })
        .collect();
    let mut used = vec![0; samples.len()];
    for part in &parts {
        let near = |p: &Point3, i: usize| samples[i].iter().any(|q| (*q - *p).norm() < cell);
        let own = (0..samples.len()).find(|&i| part.iter().all(|p| near(p, i)));
        let own = own.unwrap_or_else(|| panic!("{name}: {} cells without a curve", part.len()));
        used[own] += 1;
    }
    for (i, n) in used.iter().enumerate() {
        let short = length(&found.curves[i].curve) < 4.0 * cell;
        assert!(*n == 1 || (*n == 0 && short), "{name}: {used:?}");
    }
}

fn case(name: &str) -> [SplineSurface; 2] {
    cases().into_iter().find(|c| c.0 == name).unwrap().1
}

#[test]
fn free_form_pairs_agree_with_opencascade_and_a_dense_net() {
    for name in ["bumps_2", "bumps_3", "random_01"] {
        let pair = case(name);
        let found = agrees(name, &pair);
        marches(name, &pair, &found, 48);
    }
}

#[test]
fn a_far_pair_keeps_its_curve() {
    let name = "saddle_dome_1";
    let near = agrees(name, &case(name));
    let far = agrees("saddle_dome_1_far", &case("saddle_dome_1_far"));
    let l = [&near, &far].map(|m| length(&m.curves[0].curve));
    assert!((l[0] - l[1]).abs() < 1e-7, "{l:?}");
}

/// A closed curve at `1e4` may be more than the spline class takes: it reads
/// the rounding of the seam's control points as a crease. That is a typed
/// refusal, never an open curve.
#[test]
fn a_far_loop_is_closed_or_refused() {
    let [a, b] = case("bumps_0_far");
    match meet(&a, &b, &MeetOptions::default()) {
        Ok(found) => assert!(found.curves.len() == 1 && found.curves[0].ends.is_none()),
        Err(e) => assert!(
            matches!(e, MeetError::Carrier(FreeformError::Crease { .. })),
            "{e:?}"
        ),
    }
}

/// `cargo test --release -p kmodel --lib freeform::meet_free -- --ignored every`
#[test]
#[ignore = "minutes"]
fn every_free_form_pair_agrees_with_opencascade_and_a_dense_net() {
    for (name, pair) in cases() {
        // `sheets_0` is a net of crossing lines (its height difference is a
        // product `f(x) g(y)`), which OpenCascade loses altogether.
        // `bumps_0_far` has its own test.
        if ["sheets_0", "bumps_0_far"].contains(&name) {
            continue;
        }
        let found = agrees(name, &pair);
        marches(name, &pair, &found, 160);
        println!("INFO {name} agrees");
    }
}

/// Times, and their growth with the number of patches: one pair of smooth
/// sheets whose nets are refined, so that the answer stays the same.
/// `cargo test --release -p kmodel --lib freeform::meet_free -- --ignored --nocapture times`
#[test]
#[ignore = "timing"]
fn times() {
    let wave = |amplitude: f64, turn: f64, n: usize| {
        let p = 3;
        let mut knots = vec![0.0; p + 1];
        knots.extend((1..n).map(|i| i as f64 / n as f64));
        knots.extend(vec![1.0; p + 1]);
        let count = n + p;
        let at = |i: usize| knots[i + 1..=i + p].iter().sum::<f64>() / p as f64;
        let height = |x: f64, y: f64| {
            let (s, c) = kcore::math::sincos(3.0 * x + turn);
            amplitude * (s * (1.0 - y) + c * y * y)
        };
        let net = (0..count * count)
            .map(|k| {
                let (x, y) = (at(k / count), at(k % count));
                Point3::new(x, y, height(x, y))
            })
            .collect();
        let nurbs = NurbsSurface::new(p, p, knots.clone(), knots.clone(), net, None);
        SplineSurface::new(nurbs.unwrap()).unwrap()
    };
    for n in [1, 2, 4, 8, 16] {
        let (a, b) = (wave(0.3, 0.2, n), wave(0.25, 1.9, n));
        let start = busy();
        let found = meet(&a, &b, &MeetOptions::default());
        show(&format!("{n}x{n} patches"), &found, busy() - start);
    }
}
