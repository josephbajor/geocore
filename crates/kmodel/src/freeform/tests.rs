//! Oracles of the certified primitives: splines that reproduce analytic
//! surfaces exactly, and dense sampling of seeded random splines.

use kgeom::nurbs::{NurbsCurve, NurbsSurface};
use kgeom::vec::{Point3, Vec3};

use super::ring::{Civ, Field, Ring, norm, point};
use super::*;
use crate::ssi::num::{Iv, Jet};

/// A small deterministic generator (64-bit LCG, upper bits).
pub(super) struct Seeded(u64);

impl Seeded {
    pub(super) fn new(seed: u64) -> Self {
        Self(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ 0x1234_5678_9ABC_DEF1)
    }
    pub(super) fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }
    pub(super) fn within(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.unit()
    }
}

/// A random bumpy height field: regular by construction.
pub(super) fn random_patch(seed: u64, rational: bool) -> SplineSurface {
    let mut r = Seeded::new(seed);
    let (p, q) = (3, 2);
    let ku = vec![0.0, 0.0, 0.0, 0.0, 0.4, 0.7, 1.0, 1.0, 1.0, 1.0];
    let kv = vec![-1.0, -1.0, -1.0, 0.25, 2.0, 2.0, 2.0];
    let (nu, nv) = (6, 4);
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for i in 0..nu {
        for j in 0..nv {
            points.push(Point3::new(
                f64::from(i) + r.within(-0.15, 0.15),
                1.5 * f64::from(j) + r.within(-0.15, 0.15),
                r.within(-0.8, 0.8),
            ));
            weights.push(r.within(0.8, 1.3));
        }
    }
    let nurbs = NurbsSurface::new(p, q, ku, kv, points, rational.then_some(weights)).unwrap();
    SplineSurface::new(nurbs).unwrap()
}

pub(super) fn random_curve(seed: u64, rational: bool) -> SplineCurve {
    let mut r = Seeded::new(seed);
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.5, 3.0, 3.0, 3.0, 3.0];
    let points = (0..6)
        .map(|i| {
            Point3::new(
                f64::from(i) + r.within(-0.3, 0.3),
                r.within(-1.5, 1.5),
                r.within(-1.5, 1.5),
            )
        })
        .collect();
    let weights = (0..6).map(|_| r.within(0.6, 1.6)).collect();
    SplineCurve::new(NurbsCurve::new(3, knots, points, rational.then_some(weights)).unwrap())
        .unwrap()
}

fn holds(box_: &[Iv; 3], p: Vec3, slack: f64) -> bool {
    let p = p.to_array();
    (0..3).all(|k| box_[k].lo() - slack <= p[k] && p[k] <= box_[k].hi() + slack)
}

#[test]
fn surface_enclosures_contain_every_sample() {
    let mut r = Seeded::new(5);
    for seed in 0..12 {
        let s = random_patch(seed, seed % 2 == 1);
        for size in [1.0, 0.3, 1e-2, 1e-5] {
            let b: [Iv; 2] = core::array::from_fn(|k| {
                let (lo, hi) = s.domain()[k];
                let w = size * (hi - lo);
                let a = r.within(lo, hi - w);
                Iv::new(a, (a + w).min(hi))
            });
            let over = s.over(b, true);
            for _ in 0..40 {
                let uv = b.map(|x| r.within(x.lo(), x.hi()));
                let d = s.eval_derivs(uv, 2);
                // The float evaluator itself rounds.
                let slack = 1e-12;
                assert!(holds(&over.p, d.p, slack));
                assert!(holds(&over.d[0], d.du, slack) && holds(&over.d[1], d.dv, slack));
                assert!(holds(&over.dd[0], d.duu, 10.0 * slack));
                assert!(holds(&over.dd[1], d.duv, 10.0 * slack));
                assert!(holds(&over.dd[2], d.dvv, 10.0 * slack));
            }
            // Second-order tight: the excess over the true range shrinks
            // faster than the box.
            if size <= 1e-2 {
                let c = s.eval_derivs(b.map(Iv::mid), 1);
                for k in 0..3 {
                    let first = (c.du.to_array()[k] * b[0].width()).abs()
                        + (c.dv.to_array()[k] * b[1].width()).abs();
                    assert!(over.p[k].width() <= first + 60.0 * size * size + 1e-13);
                }
            }
        }
    }
}

#[test]
fn curve_enclosures_contain_every_sample_and_jets_agree() {
    let mut r = Seeded::new(9);
    for seed in 0..12 {
        let c = random_curve(seed, seed % 2 == 1);
        for size in [2.5, 0.4, 1e-3] {
            let a = r.within(0.0, 3.0 - size);
            let over = c.over(Iv::new(a, a + size));
            for _ in 0..50 {
                let t = r.within(a, a + size);
                let d = c.eval_derivs(t, 2).d;
                for k in 0..3 {
                    assert!(holds(&over[k], d[k], 1e-11), "seed {seed} order {k}");
                }
                assert!(d[1].norm() >= c.slowest() * (1.0 - 1e-12));
                let piece = &c.pieces()[c.piece_at(t)];
                let jet = piece.point(Jet::<Iv, 4>::var(Iv::pt(t)));
                for (k, jet) in jet.iter().enumerate() {
                    assert!((jet.d(1).mid() - d[1].to_array()[k]).abs() < 1e-11);
                    assert!((jet.d(2).mid() - d[2].to_array()[k]).abs() < 1e-10);
                }
            }
        }
    }
}

#[test]
fn conics_and_revolutions_reproduce_the_analytic_surfaces() {
    let o = Point3::new(1.0, -2.0, 0.5);
    let x = Vec3::new(0.6, 0.8, 0.0);
    let y = Vec3::new(0.0, 0.0, 1.0);
    let axis = x.cross(y);
    let ellipse = conic(o, x * 3.0, y * 2.0);
    assert!((ellipse.period().unwrap() - core::f64::consts::TAU).abs() < 1e-15);
    // Implicit equation over boxes, not at samples.
    for k in 0..64 {
        let t = f64::from(k) * core::f64::consts::TAU / 64.0;
        let p = ellipse.over(Iv::new(t, t + 1e-7))[0];
        let q: [Iv; 3] = core::array::from_fn(|i| p[i] - point(o)[i]);
        let (a, b) = (ring::dot(&q, &point(x)), ring::dot(&q, &point(y)));
        let f = a.sqr() * Iv::pt(1.0 / 9.0) + b.sqr() * Iv::pt(0.25);
        assert!((f - Iv::pt(1.0)).mag() < 1e-6);
        assert!(ring::dot(&q, &point(axis)).mag() < 1e-6);
    }

    // A half circle through the axis turned once: a sphere with two poles.
    let half = make::conic(o, axis * -2.0, x * 2.0, (0.0, core::f64::consts::PI)).unwrap();
    let ball = make::revolution(&half, o, axis, (0.0, core::f64::consts::TAU), 1e-12).unwrap();
    assert!(ball.is_closed() && ball.period(0).is_some() && ball.period(1).is_none());
    assert!(ball.poles(1).iter().all(Option::is_some));
    let mut r = Seeded::new(3);
    for k in 0..200 {
        let v = match k {
            0 => 0.0,
            1 => core::f64::consts::PI,
            _ => r.within(0.0, core::f64::consts::PI),
        };
        let uv = [r.within(0.0, core::f64::consts::TAU), v];
        let p = ball.eval(uv);
        assert!(((p - o).norm() - 2.0).abs() < 1e-14);
        let n = ball.normal(uv).unwrap();
        assert!((n.dot((p - o) / 2.0).abs() - 1.0).abs() < 1e-13, "{uv:?}");
    }

    // A whole circle off the axis turned once: a torus, closed both ways.
    let tube = make::conic(o + x * 3.0, x, axis, (0.0, core::f64::consts::TAU)).unwrap();
    let ring = make::revolution(&tube, o, axis, (0.0, core::f64::consts::TAU), 0.0).unwrap();
    assert!(ring.is_closed() && ring.period(1).is_some());
    for _ in 0..100 {
        let p = ring.eval([r.within(-9.0, 9.0), r.within(-9.0, 9.0)]) - o;
        let h = p.dot(axis);
        let rho = (p - axis * h).norm();
        assert!((((rho - 3.0) * (rho - 3.0) + h * h).sqrt() - 1.0).abs() < 1e-14);
    }
}

fn conic(o: Point3, x: Vec3, y: Vec3) -> SplineCurve {
    make::conic(o, x, y, (0.0, core::f64::consts::TAU)).unwrap()
}

#[test]
fn complex_boxes_contain_the_continued_function() {
    // f(z) = √(z² + 2) / (z + 3) at complex points, against direct complex
    // arithmetic through polar form.
    let f = |z: Civ| {
        let two = Civ::of(Iv::pt(2.0));
        (z * z + two).root().over(z + Civ::of(Iv::pt(3.0)))
    };
    for (x, y) in [(0.3, 0.2), (1.0, -0.4), (-0.5, 0.6)] {
        let z = Civ {
            re: Iv::pt(x),
            im: Iv::pt(y),
        };
        let w = f(z);
        let wide = f(Civ {
            re: Iv::new(x - 0.05, x + 0.05),
            im: Iv::new(y - 0.05, y + 0.05),
        });
        // Squaring back: w² (z+3)² = z² + 2.
        let back = w * w * (z + Civ::of(Iv::pt(3.0))) * (z + Civ::of(Iv::pt(3.0)));
        assert!((back.re.mid() - (x * x - y * y + 2.0)).abs() < 1e-14);
        assert!((back.im.mid() - 2.0 * x * y).abs() < 1e-14);
        assert!(wide.re.lo() <= w.re.lo() && w.re.hi() <= wide.re.hi());
        assert!(wide.im.lo() <= w.im.lo() && w.im.hi() <= wide.im.hi());
    }
    assert_eq!(
        Civ::of(Iv::new(-0.1, 0.5)).root(),
        Civ::WHOLE,
        "a box reaching the branch cut has no bounded root"
    );
}

#[test]
fn carriers_outside_the_canonical_form_are_refused() {
    let p = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let curve = |d, k: Vec<f64>, pts| NurbsCurve::new(d, k, pts, None).unwrap();
    let kinked = curve(
        1,
        vec![0.0, 0.0, 1.0, 2.0, 2.0],
        vec![p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0)],
    );
    assert_eq!(
        SplineCurve::new(kinked),
        Err(FreeformError::Crease { at: 1.0 })
    );
    // A straight joint of two segments is no kink.
    let straight = curve(
        1,
        vec![0.0, 0.0, 1.0, 2.0, 2.0],
        vec![p(0.0, 0.0), p(1.0, 0.5), p(3.0, 1.5)],
    );
    assert!(SplineCurve::new(straight).is_ok());
    let floating = curve(
        2,
        vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0],
        vec![p(0.0, 0.0), p(1.0, 1.0), p(2.0, 0.0)],
    );
    assert!(matches!(
        SplineCurve::new(floating),
        Err(FreeformError::Invalid(_))
    ));
    // A cusp: the derivative of this cubic vanishes at 1/2.
    let cusp = curve(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        vec![p(0.0, 0.0), p(1.0, 1.0), p(0.0, 1.0), p(1.0, 0.0)],
    );
    assert!(matches!(
        SplineCurve::new(cusp),
        Err(FreeformError::Irregular { .. })
    ));
    // Bent across its middle: a creased surface.
    let creased = NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 2.0, 2.0],
        vec![0.0, 0.0, 1.0, 1.0],
        vec![
            p(0.0, 0.0),
            p(0.0, 1.0),
            p(1.0, 0.0),
            p(1.0, 1.0),
            Point3::new(1.0, 0.0, 1.0),
            Point3::new(1.0, 1.0, 1.0),
        ],
        None,
    )
    .unwrap();
    assert_eq!(
        SplineSurface::new(creased),
        Err(FreeformError::Crease { at: 1.0 })
    );
    // Folded over itself: the normal vanishes inside.
    let folded = NurbsSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        vec![
            p(0.0, 0.0),
            p(0.0, 1.0),
            p(1.0, 0.0),
            p(1.0, 1.0),
            p(0.0, 0.0),
            p(0.0, 1.0),
        ],
        None,
    )
    .unwrap();
    assert!(matches!(
        SplineSurface::new(folded),
        Err(FreeformError::Irregular { .. })
    ));
}

#[test]
fn images_and_reversals_keep_points_and_natural_normals() {
    let s = random_patch(4, true);
    let mirror = |p: Point3| Point3::new(-p.x, p.y, p.z);
    let image = s.image(mirror, true).unwrap();
    for uv in [[0.1, 0.0], [0.55, 1.3], [0.9, -0.7]] {
        let at = [-uv[0], uv[1]];
        assert!((image.eval(at) - mirror(s.eval(uv))).norm() < 1e-14);
        let n = s.normal(uv).unwrap();
        assert!((image.normal(at).unwrap() - mirror(n)).norm() < 1e-12);
    }
    assert_eq!(s.image(|p| p, true).unwrap().image(|p| p, true), Ok(s));
    let c = random_curve(4, true);
    assert_eq!(c.reversed().unwrap().reversed(), Ok(c.clone()));
    assert!((c.reversed().unwrap().eval(-1.2) - c.eval(1.2)).norm() < 1e-14);
    assert!(norm(&c.over(Iv::pt(0.0))[1]).lo() > 0.0);
}

/// A pole needs a tangent plane: the apex of a cone has none.
#[test]
fn a_conical_tip_is_not_a_pole() {
    let (o, z) = (Point3::new(1.0, 0.0, 2.0), Vec3::new(0.0, 0.0, 1.0));
    let turned = |slope: f64| {
        let tip = o + Vec3::new(1.0, 0.0, slope);
        make::revolution(
            &make::segment(o, tip).unwrap(),
            o,
            z,
            (0.0, core::f64::consts::TAU),
            1e-12,
        )
    };
    assert!(turned(0.0).is_ok());
    assert!(matches!(turned(0.5), Err(FreeformError::Irregular { .. })));
}

/// The verdict on a joint belongs to the shape: it is the same at the
/// origin and up to `1e6` away from it. A corner between legs of equal
/// length and weight is refused from `√3 · SMOOTH` on: the residual is
/// `L sin θ` across the leg, in one coordinate at least `1/√3` of that,
/// against `SMOOTH · L`.
#[test]
fn joints_are_judged_alike_far_from_the_origin() {
    let skew = Vec3::new(2.0, -3.0, 6.0) * (1.0 / 7.0);
    let (x, y) = (
        Vec3::new(3.0, 2.0, 0.0) * (1.0 / 13.0_f64.sqrt()),
        Vec3::new(-12.0, 18.0, 13.0) * (1.0 / 637.0_f64.sqrt()),
    );
    for distance in [0.0, 1e4, 1e6] {
        let at = |a: f64, b: f64| Point3::new(0.0, 0.0, 0.0) + skew * distance + x * a + y * b;
        // Rational turns with double knots, as curves and as cylinders.
        let w = 0.5_f64.sqrt();
        for (a, b) in [(3.0, 3.0), (3.0, 2.0)] {
            let corners = [
                (1.0, 0.0),
                (1.0, 1.0),
                (0.0, 1.0),
                (-1.0, 1.0),
                (-1.0, 0.0),
                (-1.0, -1.0),
                (0.0, -1.0),
                (1.0, -1.0),
                (1.0, 0.0),
            ];
            let points: Vec<Point3> = corners.iter().map(|c| at(a * c.0, b * c.1)).collect();
            let weights: Vec<f64> = (0..9).map(|i| if i % 2 == 0 { 1.0 } else { w }).collect();
            let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
            let turn =
                NurbsCurve::new(2, knots.clone(), points.clone(), Some(weights.clone())).unwrap();
            let turn = SplineCurve::new(turn).unwrap();
            assert_eq!(turn.period(), Some(4.0), "{distance:e}");
            let wall = NurbsSurface::new(
                2,
                1,
                knots,
                vec![0.0, 0.0, 1.0, 1.0],
                (points.iter())
                    .flat_map(|&p| [p, p + x.cross(y) * 2.0])
                    .collect(),
                Some(weights.iter().flat_map(|&w| [w; 2]).collect()),
            )
            .unwrap();
            let wall = SplineSurface::new(wall).unwrap();
            assert_eq!(wall.period(0), Some(4.0), "{distance:e}");
        }
        // Two quadratics that meet at a double knot, turned by an angle.
        let joint = |angle: f64| {
            let (sin, cos) = kcore::math::sincos(angle);
            let points = vec![
                at(-6.0, 2.0),
                at(-3.0, 0.0),
                at(0.0, 0.0),
                at(3.0 * cos, 3.0 * sin),
                at(6.0, 2.0),
            ];
            let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
            let curve = NurbsCurve::new(2, knots.clone(), points.clone(), None).unwrap();
            let wall = NurbsSurface::new(
                2,
                1,
                knots,
                vec![0.0, 0.0, 1.0, 1.0],
                (points.iter())
                    .flat_map(|&p| [p, p + x.cross(y) * 2.0])
                    .collect(),
                None,
            )
            .unwrap();
            (
                SplineCurve::new(curve).err(),
                SplineSurface::new(wall).err(),
            )
        };
        assert_eq!(joint(0.0), (None, None), "{distance:e}");
        let crease = Some(FreeformError::Crease { at: 1.0 });
        for angle in [2e-9, 1e-7, 1e-3, -2e-9] {
            assert_eq!(joint(angle), (crease, crease), "{distance:e} {angle:e}");
        }
    }
}
