//! Closed-form oracles for the second moments and the inertia tensor.
//!
//! Each solid's volume, first moment and second moments `∫ x_i x_j dV` are
//! derived independently in the solid's own frame (slab integration of
//! polynomial profiles, polar disc moments, Pappus-type integrals over the
//! revolution angle). The expected world values follow by the rigid
//! transformation alone: the central tensor must be `R·I·Rᵀ`, the tensor
//! about the origin that plus the parallel-axis shift
//! `V(|c|²𝟙 − c cᵀ)`. Each solid is measured in the world frame and in a
//! tilted, displaced one.

#![allow(clippy::needless_range_loop)]

use super::tests::{bevelled_cylinder, frames, half_torus, spherical_cap};
use super::*;
use crate::boolean::{BoolOp, boolean};
use crate::build::{self, Profile, ProfileSegment};
use kgeom::frame::Frame;
use kgeom::vec::Point2;

const PI: f64 = core::f64::consts::PI;

/// Volume, first and second moments in a solid's own frame.
struct Local {
    volume: f64,
    /// `∫ x dV / V` in local coordinates.
    centroid: [f64; 3],
    /// `∫ x_i x_j dV` about the local origin, in local axes.
    second: [[f64; 3]; 3],
}

fn diag(d: [f64; 3]) -> [[f64; 3]; 3] {
    [[d[0], 0.0, 0.0], [0.0, d[1], 0.0], [0.0, 0.0, d[2]]]
}

fn trace_minus(s: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let t = s[0][0] + s[1][1] + s[2][2];
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = if i == j { t - s[i][j] } else { -s[i][j] };
        }
    }
    out
}

/// `R A Rᵀ` with `R`'s columns the frame axes.
fn rotate(base: &Frame, a: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let r = [
        base.x().to_array(),
        base.y().to_array(),
        base.z().to_array(),
    ];
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                for l in 0..3 {
                    out[i][j] += r[k][i] * a[k][l] * r[l][j];
                }
            }
        }
    }
    out
}

fn max_abs(a: &[[f64; 3]; 3]) -> f64 {
    a.iter().flatten().fold(0.0_f64, |m, v| m.max(v.abs()))
}

fn assert_tensor(what: &str, actual: &[[f64; 3]; 3], expected: &[[f64; 3]; 3], tolerance: f64) {
    let scale = max_abs(expected);
    let error = (0..9).fold(0.0_f64, |m, k| {
        m.max((actual[k / 3][k % 3] - expected[k / 3][k % 3]).abs())
    });
    assert!(
        error <= tolerance * scale,
        "{what}: error {:.3e} of scale {scale:.3e}\n{actual:?}\nvs {expected:?}",
        error / scale
    );
}

/// Compare `brep`'s inertia with the local closed form placed by `base`.
/// `principal` lists the expected principal moments with the local axis of
/// each when it is unique; `None` skips the principal check.
fn expect_inertia(
    what: &str,
    brep: &Brep,
    base: &Frame,
    local: &Local,
    principal: Option<[(f64, Option<[f64; 3]>); 3]>,
) {
    let mp = mass_properties(brep).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let v = local.volume;
    assert!((mp.volume - v).abs() <= 1e-12 * v, "{what}: volume");
    let cl = local.centroid;
    // Central tensor in local axes, then moved rigidly.
    let mut central = local.second;
    for i in 0..3 {
        for j in 0..3 {
            central[i][j] -= v * cl[i] * cl[j];
        }
    }
    let central_local = trace_minus(&central);
    let central_world = rotate(base, &central_local);
    let c = base.point_at(cl[0], cl[1], cl[2]).to_array();
    let c2 = c[0] * c[0] + c[1] * c[1] + c[2] * c[2];
    let mut origin = central_world;
    for i in 0..3 {
        for j in 0..3 {
            origin[i][j] += v * (if i == j { c2 } else { 0.0 } - c[i] * c[j]);
        }
    }
    assert_tensor(
        &format!("{what} about centroid"),
        &mp.inertia_centroid,
        &central_world,
        1e-12,
    );
    assert_tensor(
        &format!("{what} about origin"),
        &mp.inertia_origin,
        &origin,
        1e-12,
    );
    assert_tensor(
        &format!("{what} second moments"),
        &trace_minus(&mp.second_moments),
        &origin,
        1e-12,
    );
    let Some(mut expected) = principal else {
        return;
    };
    expected.sort_by(|a, b| a.0.total_cmp(&b.0));
    let scale = expected[2].0.abs();
    for (k, (moment, axis)) in expected.iter().enumerate() {
        assert!(
            (mp.principal.moments[k] - moment).abs() <= 1e-12 * scale,
            "{what}: principal moment {k}: {:?} vs {moment}",
            mp.principal.moments
        );
        match (axis, mp.principal.axes[k]) {
            (None, None) => {}
            (Some(l), Some(found)) => {
                let world = base.x() * l[0] + base.y() * l[1] + base.z() * l[2];
                assert!(
                    world.cross(found).norm() <= 1e-9 && (found.norm() - 1.0).abs() < 1e-12,
                    "{what}: axis {k} {found:?} vs {world:?}"
                );
            }
            (expected, found) => panic!("{what}: axis {k}: {found:?}, expected {expected:?}"),
        }
    }
}

/// `∫_a^b p(z) dz` of a polynomial with coefficients `p[k]` of `zᵏ`.
fn integral(p: &[f64], a: f64, b: f64) -> f64 {
    let mut sum = 0.0;
    let (mut za, mut zb) = (a, b);
    for (k, c) in p.iter().enumerate() {
        sum += c * (zb - za) / (k as f64 + 1.0);
        za *= a;
        zb *= b;
    }
    sum
}

fn product(p: &[f64], q: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; p.len() + q.len() - 1];
    for (i, a) in p.iter().enumerate() {
        for (j, b) in q.iter().enumerate() {
            out[i + j] += a * b;
        }
    }
    out
}

/// A solid of revolution about local `z` whose cross-section at height `z`
/// is a disc of squared radius `q(z)` (a polynomial), for `z ∈ [a, b]`.
fn disc_stack(q: &[f64], a: f64, b: f64) -> Local {
    let z = [0.0, 1.0];
    let volume = PI * integral(q, a, b);
    let first = PI * integral(&product(q, &z), a, b);
    let szz = PI * integral(&product(&product(q, &z), &z), a, b);
    // A disc of radius ρ has ∫x² dA = πρ⁴/4.
    let sxx = PI / 4.0 * integral(&product(q, q), a, b);
    Local {
        volume,
        centroid: [0.0, 0.0, first / volume],
        second: diag([sxx, sxx, szz]),
    }
}

/// Principal moments of a local central tensor `diag(d)`, with the axes
/// that are unique.
fn axes_of(d: [f64; 3]) -> [(f64, Option<[f64; 3]>); 3] {
    let unit = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let mut out = [(0.0, None); 3];
    for k in 0..3 {
        let unique = (0..3)
            .filter(|&j| j != k)
            .all(|j| (d[j] - d[k]).abs() > 1e-6 * d[k].abs());
        out[k] = (d[k], unique.then_some(unit[k]));
    }
    out
}

fn central_diag(local: &Local) -> [f64; 3] {
    let mut s = local.second;
    for i in 0..3 {
        for j in 0..3 {
            s[i][j] -= local.volume * local.centroid[i] * local.centroid[j];
        }
    }
    let i = trace_minus(&s);
    [i[0][0], i[1][1], i[2][2]]
}

fn expect_axisymmetric(what: &str, brep: &Brep, base: &Frame, local: &Local) {
    expect_inertia(what, brep, base, local, Some(axes_of(central_diag(local))));
}

#[test]
fn blocks_cylinders_spheres_frusta_and_tori_match_closed_forms() {
    for base in frames() {
        let (a, b, c) = (2.0, 3.0, 5.0);
        let v = a * b * c;
        let block = Local {
            volume: v,
            centroid: [0.0; 3],
            second: diag([v * a * a / 12.0, v * b * b / 12.0, v * c * c / 12.0]),
        };
        let solid = build::block(&base, [a, b, c]).unwrap();
        expect_axisymmetric("block", &solid, &base, &block);

        let (r, h) = (1.5, 4.0);
        let cylinder = disc_stack(&[r * r], 0.0, h);
        let solid = build::cylinder(&base, r, h).unwrap();
        expect_axisymmetric("cylinder", &solid, &base, &cylinder);

        // Hollow cylinder: an annulus profile.
        let (inner, outer) = (0.7, 1.5);
        let ring = |radius: f64| {
            vec![ProfileSegment::Circle {
                center: Point2::new(0.0, 0.0),
                radius,
            }]
        };
        let profile = Profile {
            outer: ring(outer),
            holes: vec![ring(inner)],
        };
        let solid = build::extrude_profile(&base, &profile, h).unwrap();
        let mut tube = disc_stack(&[outer * outer], 0.0, h);
        let bore = disc_stack(&[inner * inner], 0.0, h);
        for i in 0..3 {
            for j in 0..3 {
                tube.second[i][j] -= bore.second[i][j];
            }
        }
        tube.volume -= bore.volume;
        expect_axisymmetric("hollow cylinder", &solid, &base, &tube);

        let r = 1.3;
        let ball = disc_stack(&[r * r, 0.0, -1.0], -r, r);
        let solid = build::sphere(&base, r).unwrap();
        expect_axisymmetric("sphere", &solid, &base, &ball);

        for (rb, rt, h) in [
            (2.0_f64, 0.5_f64, 3.0_f64),
            (0.5, 2.0, 3.0),
            (1.0, 1.2, 0.4),
        ] {
            let k = (rt - rb) / h;
            let q = [rb * rb, 2.0 * rb * k, k * k];
            let solid = build::cone(&base, rb, rt, h).unwrap();
            expect_axisymmetric(
                &format!("frustum {rb} {rt}"),
                &solid,
                &base,
                &disc_stack(&q, 0.0, h),
            );
        }

        // Torus: the tube disc revolved; ∫ρ² dV and ∫z² dV over the disc
        // of radius `r` about `(R, 0)` times `2πρ`.
        let (major, minor) = (3.0, 0.75);
        let disc = PI * minor * minor;
        let volume = 2.0 * PI * major * disc;
        let rho2 = 2.0 * PI * (major.powi(3) * disc + 3.0 * major * PI * minor.powi(4) / 4.0);
        let z2 = 2.0 * PI * major * PI * minor.powi(4) / 4.0;
        let torus = Local {
            volume,
            centroid: [0.0; 3],
            second: diag([0.5 * rho2, 0.5 * rho2, z2]),
        };
        let solid = build::torus(&base, major, minor).unwrap();
        expect_axisymmetric("torus", &solid, &base, &torus);
    }
}

#[test]
fn caps_half_tori_and_oblique_cuts_match_closed_forms() {
    let spin = ([0.6, 0.0, 0.8], [0.0, 1.0, 0.0]);
    for base in frames() {
        // Spherical caps beyond the plane at distance `d` along `n`; along
        // `n` the cap is a disc stack of squared radius `r² − z²`.
        let r = 1.3;
        for (n, d) in [
            ([0.0_f64, 0.0, 1.0], 0.4 * r),
            ([1.0, 2.0, 2.0], 0.0),
            ([-2.0, 1.0, 2.0], -0.6 * r),
        ] {
            let length = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            let n = n.map(|c: f64| c / length);
            let stack = disc_stack(&[r * r, 0.0, -1.0], d, r);
            let (sxx, szz) = (stack.second[0][0], stack.second[2][2]);
            let mut second = [[0.0; 3]; 3];
            for i in 0..3 {
                for j in 0..3 {
                    let delta = if i == j { sxx } else { 0.0 };
                    second[i][j] = delta + (szz - sxx) * n[i] * n[j];
                }
            }
            let cap = Local {
                volume: stack.volume,
                centroid: n.map(|c| c * stack.centroid[2]),
                second,
            };
            let [ixx, _, izz] = central_diag(&stack);
            expect_inertia(
                &format!("cap {n:?} {d}"),
                &spherical_cap(&base, r, n, d, spin),
                &base,
                &cap,
                Some([(ixx, None), (ixx, None), (izz, Some(n))]),
            );
        }

        // Half torus `y ≥ 0`: revolution angle `u ∈ [0, π]` with
        // `∫cos² = ∫sin² = π/2`, `∫sin = 2`, `∫sin cos = 0`.
        let (major, minor) = (1.6_f64, 0.5_f64);
        let disc = PI * minor * minor;
        let disc_rho3 = major.powi(3) * disc + 3.0 * major * PI * minor.powi(4) / 4.0;
        let disc_rho2 = major * major * disc + PI * minor.powi(4) / 4.0;
        let volume = PI * major * disc;
        let half = Local {
            volume,
            centroid: [0.0, 2.0 * disc_rho2 / volume, 0.0],
            second: diag([
                0.5 * PI * disc_rho3,
                0.5 * PI * disc_rho3,
                PI * major * PI * minor.powi(4) / 4.0,
            ]),
        };
        expect_axisymmetric("half torus", &half_torus(&base, major, minor), &base, &half);

        // Cylinder to the plane `z = zc − x tanθ`: integrate the height
        // `H = zc − t x` and its powers over the disc with the polar
        // moments ∫x² = πr⁴/4 (odd moments vanish).
        let (r, zc) = (1.1, 3.0);
        for degrees in [12.0_f64, 25.0, 40.0] {
            let (s, c) = kcore::math::sincos(degrees.to_radians());
            let t = s / c;
            let (a0, a2) = (PI * r * r, PI * r.powi(4) / 4.0);
            let volume = a0 * zc;
            let oblique = Local {
                volume,
                centroid: [
                    -t * a2 / volume,
                    0.0,
                    0.5 * (a0 * zc * zc + t * t * a2) / volume,
                ],
                second: [
                    [zc * a2, 0.0, -zc * t * a2],
                    [0.0, zc * a2, 0.0],
                    [
                        -zc * t * a2,
                        0.0,
                        (a0 * zc.powi(3) + 3.0 * zc * t * t * a2) / 3.0,
                    ],
                ],
            };
            expect_inertia(
                &format!("bevelled cylinder {degrees}"),
                &bevelled_cylinder(&base, r, zc, degrees),
                &base,
                &oblique,
                None,
            );
        }
    }
}

fn sum(a: &[[f64; 3]; 3], b: &[[f64; 3]; 3], sign: f64) -> [[f64; 3]; 3] {
    let mut out = *a;
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] += sign * b[i][j];
        }
    }
    out
}

#[test]
fn boolean_composites_add_their_inertia() {
    let base = frames()[1];
    let at = |o: [f64; 3]| base.with_origin(base.point_at(o[0], o[1], o[2]));
    let props = |b: &Brep| mass_properties(b).unwrap();

    // Hollow sphere: a concentric cavity, isotropic (8π/15)(R⁵ − r⁵).
    let (outer, inner) = (1.5, 0.8);
    let shell = boolean(
        &build::sphere(&base, outer).unwrap(),
        &build::sphere(&base, inner).unwrap(),
        BoolOp::Subtract,
    )
    .unwrap();
    assert_eq!(shell.solids[0].cavities.len(), 1);
    let k = 8.0 * PI / 15.0 * (outer.powi(5) - inner.powi(5));
    let volume = 4.0 / 3.0 * PI * (outer.powi(3) - inner.powi(3));
    let hollow = Local {
        volume,
        centroid: [0.0; 3],
        second: diag([0.5 * k; 3]),
    };
    expect_inertia(
        "hollow sphere",
        &shell,
        &base,
        &hollow,
        Some([(k, None), (k, None), (k, None)]),
    );

    // A block drilled through by a longer cylinder: block minus the
    // cylinder of the block's height.
    let block = build::block(&base, [3.0, 2.5, 2.0]).unwrap();
    let drill = build::cylinder(&at([0.3, -0.2, -2.0]), 0.6, 4.0).unwrap();
    let plug = build::cylinder(&at([0.3, -0.2, -1.0]), 0.6, 2.0).unwrap();
    let drilled = boolean(&block, &drill, BoolOp::Subtract).unwrap();
    let expected = sum(
        &props(&block).inertia_origin,
        &props(&plug).inertia_origin,
        -1.0,
    );
    assert_tensor(
        "drilled block",
        &props(&drilled).inertia_origin,
        &expected,
        1e-12,
    );

    // Overlapping solids: I(A ∪ B) + I(A ∩ B) = I(A) + I(B).
    let ball = build::sphere(&at([0.0, 0.0, 2.2]), 1.0).unwrap();
    let post = build::cylinder(&at([0.0, 0.0, 0.0]), 0.7, 2.5).unwrap();
    let across = Frame::new(base.point_at(-2.0, 0.4, 0.3), base.x(), base.y()).unwrap();
    let bar = build::cylinder(&across, 0.5, 4.0).unwrap();
    for (what, a, b) in [
        ("sphere and post", &ball, &post),
        ("block and bar", &block, &bar),
    ] {
        let union = boolean(a, b, BoolOp::Unite).unwrap();
        let common = boolean(a, b, BoolOp::Intersect).unwrap();
        let left = sum(
            &props(&union).inertia_origin,
            &props(&common).inertia_origin,
            1.0,
        );
        let right = sum(&props(a).inertia_origin, &props(b).inertia_origin, 1.0);
        assert_tensor(what, &left, &right, 1e-12);
    }
}

#[test]
fn principal_axes_are_named_only_when_moments_separate() {
    // A symmetric tensor with eigenvalues 1, 2, 2 + 1e-12 about a turned
    // basis: the first axis is named, the near-equal pair is not.
    let base = frames()[1];
    let tensor = rotate(&base, &diag([1.0, 2.0, 2.0 + 1e-12]));
    let principal = principal_inertia(&tensor);
    assert!((principal.moments[0] - 1.0).abs() < 1e-14);
    let axis = principal.axes[0].expect("isolated moment has an axis");
    assert!(axis.cross(base.x()).norm() < 1e-12);
    assert_eq!(principal.axes[1], None);
    assert_eq!(principal.axes[2], None);
    // Distinct moments: every axis named, signs normalized.
    let tensor = rotate(&base, &diag([3.0, 1.0, 2.0]));
    let principal = principal_inertia(&tensor);
    assert_eq!(
        principal.moments.map(|m| (m * 1e12).round() / 1e12),
        [1.0, 2.0, 3.0]
    );
    for (axis, expected) in principal.axes.iter().zip([base.y(), base.z(), base.x()]) {
        let axis = axis.expect("distinct moments have axes");
        assert!(axis.cross(expected).norm() < 1e-12);
        let a = axis.to_array();
        let lead = (0..3)
            .max_by(|&i, &j| a[i].abs().total_cmp(&a[j].abs()))
            .unwrap();
        assert!(a[lead] > 0.0);
    }
    // Isotropic: no axis.
    assert_eq!(principal_inertia(&diag([2.0; 3])).axes, [None; 3]);
}
