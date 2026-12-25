//! Closed forms and integral identities, evaluated along the module's
//! curves with the tests' own quadrature (`support::integrate`) and AGM
//! routine: conic focal properties, Viviani's curve, Steinmetz solids,
//! cross-hole patch areas and common volumes.

use core::f64::consts::{FRAC_PI_2, SQRT_2, TAU};

use kgeom::curve::Curve;
use kgeom::vec::Vec3;

use super::support::*;
use crate::ssi::approx::arc_length;
use crate::ssi::query::extremes;
use crate::ssi::{Component, Domain, SsiCurve, components};
use kcore::math::{cos, sin};

const Z: [f64; 3] = [0.0, 0.0, 1.0];
const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const O: [f64; 3] = [0.0, 0.0, 0.0];

fn curves(sec: &crate::ssi::Section) -> Vec<SsiCurve> {
    sec.components
        .iter()
        .filter_map(|c| match c {
            Component::Curve(c) => Some(*c),
            _ => None,
        })
        .collect()
}

/// Cone ρ = |z|/2 with apex at the origin.
fn apex_cone(m: &Rigid) -> crate::brep::BrepSurface {
    cone(m, fr([0.0, 0.0, 1.0], Z, X), 0.5, kcore::math::atan(0.5))
}

#[test]
fn hyperbola_focal_property_vertices_and_asymptotes() {
    // Plane x = 1 against x² + y² = z²/4: z²/4 − y² = 1, so a = 2 (along
    // z), b = 1, c = √5; vertices (1, 0, ±2), foci (1, 0, ±√5),
    // asymptote directions (0, ±1, 2)/√5; ||PF₁| − |PF₂|| = 2a = 4.
    for m in [Rigid::id(), Lcg(0x4879).rigid()] {
        let sec = components(&plane(&m, fr(X, X, Y)), &apex_cone(&m)).unwrap();
        let cs = curves(&sec);
        assert_eq!(cs.len(), 2);
        let s5 = 5.0f64.sqrt();
        let f1 = m.pt(Vec3::new(1.0, 0.0, s5));
        let f2 = m.pt(Vec3::new(1.0, 0.0, -s5));
        let axis = m.dir(Vec3::new(0.0, 0.0, 1.0));
        let mut sides = Vec::new();
        for c in &cs {
            let Domain::Open { lo, hi } = c.domain() else {
                panic!("closed hyperbola")
            };
            let prep = c.prepare();
            let w = hi - lo;
            for k in 1..200 {
                let p = prep.eval(lo + w * f64::from(k) / 200.0);
                let d = ((p - f1).norm() - (p - f2).norm()).abs();
                assert!((d - 4.0).abs() < 1e-12 * (1.0 + p.norm()), "focal {d}");
            }
            // The vertex is the extreme point along the axis.
            let (tmin, tmax) = extremes(c, lo + 1e-3 * w, hi - 1e-3 * w, axis).unwrap();
            let zc = (prep.eval(0.5 * (lo + hi)) - m.t).dot(axis);
            let tv = if zc > 0.0 { tmin } else { tmax };
            sides.push(zc > 0.0);
            let v = m.pt(Vec3::new(1.0, 0.0, 2.0 * zc.signum()));
            assert!((prep.eval(tv) - v).norm() < 1e-9, "vertex");
            // Far tangents approach the two different asymptotes.
            let a1 = m.dir(Vec3::new(0.0, 1.0, 2.0) / s5);
            let a2 = m.dir(Vec3::new(0.0, -1.0, 2.0) / s5);
            let near = |t: f64| {
                let tg = prep.tangent(t);
                (tg.cross(a1).norm() < 1e-5, tg.cross(a2).norm() < 1e-5)
            };
            let ends = (near(lo + 1e-7 * w), near(hi - 1e-7 * w));
            assert!(
                ends == ((true, false), (false, true)) || ends == ((false, true), (true, false)),
                "asymptotes {ends:?}"
            );
        }
        assert_ne!(sides[0], sides[1], "one branch per nappe");
    }
}

#[test]
fn parabola_focus_and_directrix() {
    // Plane 2x − z = 2 (parallel to the generator (1, 0, 2)/√5) against
    // x² + y² = z²/4: x = (1 − y²)/2, vertex V = (1/2, 0, −1); along
    // ŵ = (1, 0, 2)/√5 the curve is (P − V)·ŵ = −(√5/2) y², so the focal
    // length is f = 1/(2√5), the focus F = V − f ŵ = (2/5, 0, −6/5), and
    // |P − F| = f − (P − V)·ŵ (the distance to the directrix).
    for m in [Rigid::id(), Lcg(0x9a2b).rigid()] {
        let pl = plane(&m, fr(X, [2.0, 0.0, -1.0], Y));
        let cs = curves(&components(&pl, &apex_cone(&m)).unwrap());
        assert_eq!(cs.len(), 1);
        let f = 1.0 / (2.0 * 5.0f64.sqrt());
        let v = m.pt(Vec3::new(0.5, 0.0, -1.0));
        let w = m.dir(Vec3::new(1.0, 0.0, 2.0) / 5.0f64.sqrt());
        let focus = m.pt(Vec3::new(0.4, 0.0, -1.2));
        let Domain::Open { lo, hi } = cs[0].domain() else {
            panic!("closed parabola")
        };
        let prep = cs[0].prepare();
        let span = hi - lo;
        for k in 1..200 {
            let p = prep.eval(lo + span * f64::from(k) / 200.0);
            let (lhs, rhs) = ((p - focus).norm(), f - (p - v).dot(w));
            assert!((lhs - rhs).abs() < 1e-12 * (1.0 + lhs), "{lhs} vs {rhs}");
        }
        let (_, tmax) = extremes(&cs[0], lo + 1e-2 * span, hi - 1e-2 * span, w).unwrap();
        assert!((prep.eval(tmax) - v).norm() < 1e-9);
    }
}

#[test]
fn viviani_length_from_the_agm() {
    // x = R cos²t, y = R cos t sin t, z = R sin t (R = 2) has speed
    // R √(1 + cos²t): length R ∮ √(1 + cos²t) = R · perimeter(√2, 1).
    let expect = 2.0 * agm_ellipse_perimeter(SQRT_2, 1.0);
    for m in [Rigid::id(), Lcg(0x7171).rigid()] {
        let sec = components(&cyl(&m, fr(X, Z, X), 1.0), &sphere(&m, O, 2.0)).unwrap();
        let cs = curves(&sec);
        assert_eq!(cs.len(), 1);
        let p = cs[0].period().unwrap();
        let own = length_of(&cs[0], 0.0, p);
        assert!((own - expect).abs() < 1e-12 * expect, "{own} vs {expect}");
        let (len, bound) = arc_length(&cs[0], 0.0, p, 1e-10).unwrap();
        assert!(bound <= 1e-10, "{bound}");
        assert!((len - expect).abs() <= bound + 1e-13 * expect, "{len}");
    }
}

#[test]
fn cross_hole_length_against_explicit_integral() {
    // On the hole (x, y) = r(cos φ, sin φ) with z = √(R² − r² cos²φ):
    // |P'|² = r² + r⁴ sin²φ cos²φ / (R² − r² cos²φ).
    let (r, big) = (0.6, 1.0);
    let speed = |phi: f64| {
        let (s, c) = (sin(phi), cos(phi));
        (r * r + (r * r * s * c).powi(2) / (big * big - r * r * c * c)).sqrt()
    };
    let expect = integrate(&speed, 0.0, TAU, 32);
    for m in [Rigid::id(), Lcg(0x31).rigid()] {
        let sec = components(&cyl(&m, fr(O, Z, X), r), &cyl(&m, fr(O, Y, X), big)).unwrap();
        let cs = curves(&sec);
        assert_eq!(cs.len(), 2);
        for c in cs {
            let (len, bound) = arc_length(&c, 0.0, c.period().unwrap(), 1e-10).unwrap();
            assert!((len - expect).abs() <= bound + 1e-13 * expect, "{len}");
        }
    }
}

type Eval = Box<dyn Fn(f64) -> (Vec3, Vec3)>;

/// `(∮ (P·a) dθ, ∫ |P·a| |dθ|)` along a closed curve, θ the angle around
/// the axis `a` through the origin, from `e1` toward `e2`.
fn moments(eval: &Eval, period: f64, a: Vec3, e1: Vec3, e2: Vec3) -> (f64, f64) {
    let g = |t: f64| {
        let (p, d) = eval(t);
        let (x, y) = (p.dot(e1), p.dot(e2));
        p.dot(a) * (x * d.dot(e2) - y * d.dot(e1)) / (x * x + y * y)
    };
    // 32 cells: the sign changes of the symmetric curves fall on cell ends.
    (
        integrate(&g, 0.0, period, 32),
        integrate(&|t| g(t).abs(), 0.0, period, 32),
    )
}

fn evaluator(c: &Component) -> (Eval, f64) {
    match *c {
        Component::Curve(c) => {
            let p = c.prepare();
            let f = move |t: f64| {
                let d = p.derivs(t, 1);
                (d.d[0], d.d[1])
            };
            (Box::new(f), c.period().unwrap())
        }
        Component::Ellipse(e) => {
            let f = move |t: f64| {
                let d = e.eval_derivs(t, 1);
                (d.d[0], d.d[1])
            };
            (Box::new(f), TAU)
        }
        _ => panic!("unexpected component"),
    }
}

#[test]
fn cross_hole_patch_areas_and_common_volume() {
    // Common solid of x² + y² ≤ r² (hole) and x² + z² ≤ R² (shaft).
    // Boundary integrals along the curves (Green on the unrolled walls):
    //   hole wall between the loops: |∮ z r dφ| summed over both loops;
    //   shaft wall inside each loop: |∮ y R dθ|.
    // For r = R the loops are ellipses crossing at the nodes and the patches
    // are bounded by half-ellipses: by the mirror symmetry in z (in y) each
    // area is Σ ∫ |z| r |dφ| (Σ ∫ |y| R |dθ|) instead.
    // Divergence theorem (x·n = r on the hole, R on the shaft):
    //   volume = (r A_hole + R A_shaft) / 3.
    // Independent one-dimensional integrals, with x = r sin φ:
    //   A_shaft = 2 ∫ 2 r² cos²φ R / √(R² − r² sin²φ) dφ,
    //   A_hole = ∫₀^{2π} 2 r √(R² − r² cos²φ) dφ,
    //   volume = ∫ 4 r² cos²φ √(R² − r² sin²φ) dφ, φ ∈ [−π/2, π/2].
    let (ex, ey, ez) = (
        Vec3::from_array(X),
        Vec3::from_array(Y),
        Vec3::from_array(Z),
    );
    for (r, big) in [(0.5, 1.0), (0.9, 1.3), (1.0, 1.0), (0.7, 0.7)] {
        let w = Rigid::id();
        let sec = components(&cyl(&w, fr(O, Z, X), r), &cyl(&w, fr(O, Y, X), big)).unwrap();
        assert_eq!(sec.components.len(), 2);
        let (mut a_hole, mut a_shaft) = (0.0, 0.0);
        for c in &sec.components {
            let (eval, period) = evaluator(c);
            let (h, h_abs) = moments(&eval, period, ez, ex, ey);
            let (s, s_abs) = moments(&eval, period, ey, ez, ex);
            if r < big {
                a_hole += r * h.abs();
                a_shaft += big * s.abs();
            } else {
                a_hole += r * h_abs;
                a_shaft += big * s_abs;
            }
        }
        // r = R: √(R² − r² sin²φ) = R |cos φ|, smooth between the limits.
        let root = |s: f64| (big * big - r * r * s * s).sqrt();
        let shaft = 2.0
            * integrate(
                &|p| 2.0 * r * r * cos(p).powi(2) * big / root(sin(p)),
                -FRAC_PI_2,
                FRAC_PI_2,
                32,
            );
        let hole = integrate(&|p| 2.0 * r * root(cos(p)), 0.0, TAU, 32);
        let vol = integrate(
            &|p| 4.0 * r * r * cos(p).powi(2) * root(sin(p)),
            -FRAC_PI_2,
            FRAC_PI_2,
            32,
        );
        if r == big {
            assert!((vol - 16.0 * r * r * r / 3.0).abs() < 1e-12);
        }
        assert!(
            (a_shaft - shaft).abs() < 1e-11,
            "shaft {a_shaft} vs {shaft}"
        );
        assert!((a_hole - hole).abs() < 1e-11, "hole {a_hole} vs {hole}");
        let v = (r * a_hole + big * a_shaft) / 3.0;
        assert!((v - vol).abs() < 1e-11, "volume {v} vs {vol}");
    }
}

#[test]
fn steinmetz_ellipses() {
    // Planes y = ±z, semi-axes √2 r and r, centre at the axes' meeting.
    let r = 1.3;
    for m in [Rigid::id(), Lcg(0x55).rigid()] {
        let sec = components(&cyl(&m, fr(O, Z, X), r), &cyl(&m, fr(O, Y, X), r)).unwrap();
        assert_eq!(sec.components.len(), 2);
        let planes = [
            m.dir(Vec3::new(0.0, 1.0, -1.0)) / SQRT_2,
            m.dir(Vec3::new(0.0, 1.0, 1.0)) / SQRT_2,
        ];
        let mut hit = [0; 2];
        for c in &sec.components {
            let Component::Ellipse(e) = c else {
                panic!("{c:?}")
            };
            assert!((e.major_radius() - SQRT_2 * r).abs() < 1e-12);
            assert!((e.minor_radius() - r).abs() < 1e-12);
            assert!((e.frame().origin() - m.t).norm() < 1e-12);
            for (h, n) in hit.iter_mut().zip(planes) {
                *h += i32::from(e.frame().z().cross(n).norm() < 1e-12);
            }
        }
        assert_eq!(hit, [1, 1]);
    }
    // The AGM routine itself, against direct quadrature.
    let p = agm_ellipse_perimeter(SQRT_2, 1.0);
    let q = integrate(&|t| (1.0 + sin(t).powi(2)).sqrt(), 0.0, TAU, 32);
    assert!((p - q).abs() < 1e-13 * p);
}

#[test]
fn coaxial_cones_with_different_apexes_meet_where_their_profiles_cross() {
    // A cone surface has both nappes: in the half-plane (ρ, z), A is
    // ρ = |z|/2. Against ρ = |z − 1| the profiles cross at (1, 2) and
    // (1/3, 2/3); against ρ = |z − 3|, built opening downwards, at (1, 2)
    // and (3, 6); against ρ = |z − 1|/4 at (1/6, 1/3) and (1/2, −1).
    let quarter = core::f64::consts::FRAC_PI_4;
    let down = [0.0, 0.0, -1.0];
    let flat = kcore::math::atan(0.25);
    let third = 1.0 / 3.0;
    for m in [Rigid::id(), Lcg(0x7c1).rigid(), Lcg(0x90d).rigid()] {
        let a = apex_cone(&m);
        let cases = [
            (
                cone(&m, fr([0.0, 0.0, 2.0], Z, X), 1.0, quarter),
                [(1.0, 2.0), (third, 2.0 * third)],
            ),
            (
                cone(&m, fr([0.0, 0.0, 2.0], down, X), 1.0, quarter),
                [(1.0, 2.0), (3.0, 6.0)],
            ),
            (
                cone(&m, fr([0.0, 0.0, 5.0], Z, X), 1.0, flat),
                [(0.5 * third, third), (0.5, -1.0)],
            ),
        ];
        let axis = m.dir(Vec3::new(0.0, 0.0, 1.0));
        for (b, expected) in &cases {
            for sec in [components(&a, b).unwrap(), components(b, &a).unwrap()] {
                assert_eq!(sec.components.len(), 2, "{:?}", sec.components);
                let mut found = [false; 2];
                for c in &sec.components {
                    let Component::Circle(k) = c else {
                        panic!("{c:?}")
                    };
                    assert!(k.frame().z().cross(axis).norm() < 1e-12);
                    for (hit, (rho, z)) in found.iter_mut().zip(expected) {
                        let centre = m.pt(Vec3::new(0.0, 0.0, *z));
                        *hit |= (k.radius() - rho).abs() < 1e-12
                            && (k.frame().origin() - centre).norm() < 1e-12;
                    }
                    for i in 0..16 {
                        let p = k.eval(TAU * f64::from(i) / 16.0);
                        assert!(residual(&a, p).abs() < 1e-11, "{}", residual(&a, p));
                        assert!(residual(b, p).abs() < 1e-11, "{}", residual(b, p));
                    }
                }
                assert_eq!(found, [true; 2], "{:?}", sec.components);
            }
        }
    }
}
