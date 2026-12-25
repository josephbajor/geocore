//! Inversion and distance against analytic answers and dense sampling.

use core::f64::consts::{PI, TAU};

use kgeom::vec::{Point3, Vec3};

use super::invert::{distance, on_curve, on_surface};
use super::tests::{Seeded, random_curve, random_patch};
use super::*;

const O: Point3 = Point3::new(0.5, 1.0, -2.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);
const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);

fn ball(r: f64) -> SplineSurface {
    let half = make::conic(O, Z * -r, X * r, (0.0, PI)).unwrap();
    make::revolution(&half, O, Z, (0.0, TAU), 1e-12).unwrap()
}

#[test]
fn points_of_a_surface_invert_to_their_parameters_uniquely() {
    let mut r = Seeded::new(17);
    for seed in 0..6 {
        let s = random_patch(seed, seed % 2 == 0);
        for k in 0..12 {
            let d = s.domain();
            let mut uv = [r.within(d[0].0, d[0].1), r.within(d[1].0, d[1].1)];
            // Borders and corners too.
            if k % 4 == 1 {
                uv[0] = d[0].0;
            }
            if k % 4 == 2 {
                uv[1] = d[1].1;
            }
            if k == 3 {
                uv = [d[0].1, d[1].0];
            }
            let p = s.eval(uv);
            let feet = on_surface(&s, p, 1e-8).unwrap();
            let [foot] = feet[..] else { panic!("{feet:?}") };
            assert!((s.eval(foot.uv) - p).norm() < 1e-13);
            assert!((foot.uv[0] - uv[0]).abs() < 1e-12 && (foot.uv[1] - uv[1]).abs() < 1e-12);
            assert!(foot.distance.lo() == 0.0 && foot.distance.hi() < 4e-13);

            // Lifted off along the normal by a known amount.
            let n = s.normal(uv).unwrap();
            let off = p + n * 3e-9;
            let feet = on_surface(&s, off, 1e-8).unwrap();
            assert_eq!(feet.len(), 1);
            assert!((feet[0].distance.mid() - 3e-9).abs() < 1e-14);
            assert!(feet[0].distance.width() < 4e-13);
            assert!(on_surface(&s, p + n * 2e-8, 1e-8).unwrap().is_empty());
        }
    }
}

#[test]
fn seams_and_poles_give_one_foot() {
    let s = ball(2.0);
    for (u, v) in [(0.0, 1.0), (TAU, 2.0), (1.0, 1.5), (4.0, 1e-3)] {
        let p = s.eval([u, v]);
        let feet = on_surface(&s, p, 1e-8).unwrap();
        assert_eq!(feet.len(), 1, "{u} {v}: {feet:?}");
        assert!((s.eval(feet[0].uv) - p).norm() < 1e-13);
        assert!(feet[0].pole.is_none());
    }
    let feet = on_surface(&s, O + Z * (2.0 + 1e-9), 1e-8).unwrap();
    assert_eq!(feet.len(), 1);
    assert_eq!(feet[0].pole, Some((1, true)));
    assert!((feet[0].distance.mid() - 1e-9).abs() < 1e-15);
}

#[test]
fn distances_enclose_the_analytic_ones() {
    let s = ball(2.0);
    let mut r = Seeded::new(2);
    for _ in 0..12 {
        let p = O + Vec3::new(
            r.within(-5.0, 5.0),
            r.within(-5.0, 5.0),
            r.within(-5.0, 5.0),
        );
        let exact = ((p - O).norm() - 2.0).abs();
        let d = distance(&s, p, 1e-6).unwrap();
        assert!(
            d.lo() <= exact + 1e-14 && exact <= d.hi() + 1e-14,
            "{d:?} {exact}"
        );
        assert!(d.width() <= 1.01e-6);
    }
    // Against the sampled minimum of a free-form patch.
    let s = random_patch(3, true);
    let p = Point3::new(2.0, 2.0, 2.5);
    let d = distance(&s, p, 1e-5).unwrap();
    let mut least = f64::INFINITY;
    for i in 0..=200 {
        for j in 0..=200 {
            let uv = [f64::from(i) / 200.0, -1.0 + 3.0 * f64::from(j) / 200.0];
            least = least.min((s.eval(uv) - p).norm());
        }
    }
    assert!(d.lo() <= least && d.hi() >= least - 1e-3 && d.hi() <= least + 1e-5);
}

#[test]
fn points_of_a_curve_invert_and_crossings_give_both_passes() {
    let mut r = Seeded::new(23);
    for seed in 0..8 {
        let c = random_curve(seed, seed % 2 == 0);
        for k in 0..10 {
            let t = match k {
                0 => 0.0,
                1 => 3.0,
                _ => r.within(0.0, 3.0),
            };
            let feet = on_curve(&c, c.eval(t), 1e-8).unwrap();
            assert_eq!(feet.len(), 1);
            assert!((feet[0].0 - t).abs() < 1e-12 && feet[0].2.hi() < 4e-13);
        }
    }
    // A figure eight through the origin: two passes at the crossing.
    let p = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let eight = kgeom::nurbs::NurbsCurve::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        vec![p(-1.0, -1.0), p(5.0, 3.0), p(-5.0, 3.0), p(1.0, -1.0)],
        None,
    )
    .unwrap();
    let eight = SplineCurve::new(eight).unwrap();
    // Symmetric under t ↦ 1 − t, x ↦ −x: the crossing is where x = 0 off
    // the axis of symmetry.
    let x = |t: f64| eight.eval(t).x;
    let (mut lo, mut hi) = (0.0_f64, 0.3);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if x(mid) < 0.0 { lo = mid } else { hi = mid }
    }
    let feet = on_curve(&eight, eight.eval(lo), 1e-9).unwrap();
    assert_eq!(feet.len(), 2);
    assert!((feet[0].0 + feet[1].0 - 1.0).abs() < 1e-12);
    // The ends of a closed curve are one point.
    let round = make::conic(O, X, Z, (0.0, TAU)).unwrap();
    assert_eq!(on_curve(&round, O + X, 1e-8).unwrap().len(), 1);
}

/// Closed surfaces with the seam at `u = 0`: a full-turn spline, and a loft
/// between two closed sections; `m` scales both.
fn closed_surfaces(f: &kgeom::frame::Frame, m: f64) -> [SplineSurface; 2] {
    let at = |x: f64, z: f64| f.point_at(m * x, 0.0, m * z);
    let profile = kgeom::nurbs::NurbsCurve::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0],
        vec![
            at(0.013, 0.0),
            at(0.02, 0.012),
            at(0.008, 0.02),
            at(0.017, 0.031),
            at(0.012, 0.045),
        ],
        None,
    )
    .unwrap();
    let profile = SplineCurve::new(profile).unwrap();
    let section = |r: f64, q: f64, z: f64| {
        let at = |x: f64, y: f64| f.point_at(m * r * x, m * q * y, m * z);
        let points = [
            (1.0, 0.0),
            (1.0, 1.0),
            (-1.4, 1.4),
            (-1.4, -1.4),
            (1.0, -1.0),
            (1.0, 0.0),
        ];
        let points = points.iter().map(|&(x, y)| at(x, y)).collect();
        let knots = [vec![0.0; 6], vec![1.0; 6]].concat();
        let curve = kgeom::nurbs::NurbsCurve::new(5, knots, points, None).unwrap();
        SplineCurve::new(curve).unwrap()
    };
    [
        make::revolution(&profile, f.origin(), f.z(), (0.0, TAU), 1e-12).unwrap(),
        make::ruled(&section(0.013, 0.013, 0.0), &section(0.02, 0.011, 0.04)).unwrap(),
    ]
}

/// A point at a seam or within rounding of it has one foot. Just beside the
/// seam the far side's box ends before the foot: its own least distance is
/// at its border and truly larger, so the two distances need not meet.
#[test]
fn a_foot_by_a_seam_is_found_once() {
    use kgeom::frame::Frame;
    let tilt = (Vec3::new(0.36, 0.48, 0.8), Vec3::new(0.8, -0.6, 0.0));
    let far = Point3::new(1e4, -1e4, 1e4);
    let frames = [
        Frame::world(),
        Frame::new(O, tilt.0, tilt.1).unwrap(),
        Frame::new(far, Z, X).unwrap(),
        Frame::new(far, tilt.0, tilt.1).unwrap(),
    ];
    let mut r = Seeded::new(31);
    let mut several = Vec::new();
    for (k, frame) in frames.iter().enumerate() {
        // Far away the joins of a small rational surface round to creases.
        let m = if k < 2 { 1.0 } else { 1000.0 };
        for (j, s) in closed_surfaces(frame, m).iter().enumerate() {
            let turn = s.period(0).unwrap();
            let rounding = 1e-15 * (1.0 + frame.origin().norm());
            for beside in [0.0, 1e-14, 5e-13, 1e-10, 1e-6] {
                for side in [-1.0, 1.0] {
                    let v = r.within(0.0, 1.0);
                    let u = (side * beside + turn) % turn;
                    let on = s.eval([u, v]);
                    let n = s.normal([u, v]).unwrap();
                    for off in [0.0, 1e-14, 3e-9] {
                        let p = on + n * off;
                        let feet = on_surface(s, p, 1e-8).unwrap();
                        let [foot] = feet[..] else {
                            several.push((k, j, side * beside, off, feet));
                            continue;
                        };
                        let d = (s.eval(foot.uv) - p).norm();
                        assert!((d - off).abs() <= 8.0 * rounding, "{k} {j}: {d:e} {off:e}");
                        assert!(foot.distance.lo() <= off + 8.0 * rounding);
                        assert!(off <= foot.distance.hi() + 8.0 * rounding);
                    }
                }
            }
        }
    }
    let said: Vec<_> = several
        .iter()
        .map(|s| (s.0, s.1, s.2, s.3, s.4.len()))
        .collect();
    assert!(several.is_empty(), "{} {said:?}", said.len());
}
