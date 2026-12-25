//! Bounding-box oracles.
//!
//! Every expected box comes from the solid's *support function*
//! `h(d) = max_{x ∈ solid} d·x`, derived in closed form per solid from its
//! defining data (projections of discs, tube circles and caps), never from
//! the face decomposition: the box in a frame is `[−h(−e_k), h(e_k)]` minus
//! the frame origin's coordinate. Every solid is placed in the world frame
//! and in a tilted one, and boxed in the world frame and in a tilted query
//! frame.

use super::QueryError;
use super::bounds::{bounds, bounds_in};
use super::onface::{Membership, locate};
use super::pieces::{Pieces, face_surface};
use crate::boolean::{BoolOp, boolean};
use crate::brep::Brep;
use crate::build::{self, Profile, ProfileSegment, RevolveAxis, RevolveSweep};
use crate::geom::Surface;
use crate::measure::tests::{frames, half_torus, spherical_cap, torus_slice};
use kcore::math::{atan2, sincos};
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Point3, Vec2, Vec3};

const PI: f64 = core::f64::consts::PI;
const TAU: f64 = core::f64::consts::TAU;

fn query_frames() -> [Frame; 2] {
    [
        Frame::world(),
        Frame::new(
            Point3::new(0.7, -0.4, 1.1),
            Vec3::new(0.2, -0.5, 0.84),
            Vec3::new(1.0, 0.3, 0.0),
        )
        .unwrap(),
    ]
}

fn expect_box(what: &str, brep: &Brep, support: &dyn Fn(Vec3) -> f64) {
    for q in query_frames() {
        let found = bounds_in(brep, &q).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let axes = [q.x(), q.y(), q.z()];
        let (min, max) = (found.min.to_array(), found.max.to_array());
        for k in 0..3 {
            let o = q.origin().dot(axes[k]);
            let (lo, hi) = (-support(-axes[k]) - o, support(axes[k]) - o);
            let scale = 1.0 + hi.abs().max(lo.abs());
            assert!(
                (max[k] - hi).abs() <= 1e-12 * scale && (min[k] - lo).abs() <= 1e-12 * scale,
                "{what} axis {k}: [{}, {}] vs [{lo}, {hi}]",
                min[k],
                max[k]
            );
        }
    }
}

/// `sqrt(1 − (a·d)²)` for unit `a`, `d`.
fn across(a: Vec3, d: Vec3) -> f64 {
    let c = a.dot(d);
    (1.0 - c * c).max(0.0).sqrt()
}

/// Largest `c(θ) = p cos θ + q sin θ` over `θ ∈ [0, sweep]`.
fn trig_max(p: f64, q: f64, sweep: f64) -> f64 {
    let peak = atan2(q, p);
    let peak = peak - TAU * (peak / TAU).floor();
    if peak <= sweep {
        (p * p + q * q).sqrt()
    } else {
        let (s, c) = sincos(sweep);
        p.max(p * c + q * s)
    }
}

#[test]
fn primitives_in_tilted_frames_match_their_support_functions() {
    for base in frames() {
        let (x, y, z, o) = (base.x(), base.y(), base.z(), base.origin());
        let e = [2.0, 3.0, 5.0];
        expect_box("block", &build::block(&base, e).unwrap(), &|d| {
            d.dot(o) + 0.5 * (e[0] * d.dot(x).abs() + e[1] * d.dot(y).abs() + e[2] * d.dot(z).abs())
        });
        let (r, h) = (1.5, 4.0);
        expect_box("cylinder", &build::cylinder(&base, r, h).unwrap(), &|d| {
            d.dot(o + z * (0.5 * h)) + 0.5 * h * d.dot(z).abs() + r * across(z, d)
        });
        expect_box("sphere", &build::sphere(&base, 1.3).unwrap(), &|d| {
            d.dot(o) + 1.3
        });
        let (major, minor) = (3.0, 0.75);
        expect_box("torus", &build::torus(&base, major, minor).unwrap(), &|d| {
            d.dot(o) + major * across(z, d) + minor
        });
        for (rb, rt, h) in [(2.0, 0.5, 3.0), (0.5, 2.0, 3.0)] {
            expect_box("frustum", &build::cone(&base, rb, rt, h).unwrap(), &|d| {
                let s = across(z, d);
                (d.dot(o) + rb * s).max(d.dot(o + z * h) + rt * s)
            });
        }
    }
}

#[test]
fn caps_half_tori_and_partial_revolves_match_their_support_functions() {
    let spin = ([0.6, 0.0, 0.8], [0.0, 1.0, 0.0]);
    for base in frames() {
        let o = base.origin();
        let local = |v: [f64; 3]| base.x() * v[0] + base.y() * v[1] + base.z() * v[2];
        // Caps `x·n ≥ t` of a ball of radius r: the pole `r·d` when it is on
        // the cap, else the rim's extreme.
        let r: f64 = 1.3;
        for (n, t) in [
            ([0.0_f64, 0.0, 1.0], 0.4 * r),
            ([1.0, 2.0, 2.0], 0.0),
            ([-2.0, 1.0, 2.0], -0.6 * r),
            ([0.3, -0.9, 0.1], 0.85 * r),
        ] {
            let length = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            let unit = local(n.map(|c: f64| c / length));
            let rim = (r * r - t * t).sqrt();
            expect_box(
                &format!("cap {n:?} {t}"),
                &spherical_cap(&base, r, n, t, spin),
                &|d| {
                    let c = d.dot(unit);
                    d.dot(o)
                        + if r * c >= t {
                            r
                        } else {
                            t * c + rim * across(unit, d)
                        }
                },
            );
        }

        // Tube circles about the axis `a` at angles in a range: the
        // extreme of each is `R c + r sqrt(c² + (d·a)²)`, increasing in
        // `c`, so the range's largest `c` decides.
        let (major, minor) = (1.6, 0.5);
        let tube = |d: Vec3, c: f64, a: Vec3| major * c + minor * (c * c + d.dot(a).powi(2)).sqrt();
        // Half torus `y ≥ 0` about `z`: `c(u) = d_x cos u + d_y sin u`.
        expect_box("half torus", &half_torus(&base, major, minor), &|d| {
            d.dot(o) + tube(d, trig_max(d.dot(base.x()), d.dot(base.y()), PI), base.z())
        });
        // The torus above `z = cut`: the tube's circular segment above the
        // chord at `cut`, revolved. Along `(c, d_z)` (with `c` the radial
        // component at a longitude) the segment's extreme is on its arc
        // when the direction's angle lies in the arc, else at a chord end;
        // the extreme over longitudes is at `c = ±|d_⊥|` (a convex
        // function of `c`).
        let cut = 0.2;
        let chord = (minor * minor - cut * cut).sqrt();
        let v0 = atan2(cut, chord);
        expect_box(
            "torus above a cut",
            &torus_slice(&base, major, minor, cut, true),
            &|d| {
                let (dz, rho) = (d.dot(base.z()), across(base.z(), d));
                let segment = |c: f64| {
                    let angle = atan2(dz, c);
                    if angle >= v0 && angle <= PI - v0 {
                        minor * (c * c + dz * dz).sqrt()
                    } else {
                        chord * c.abs() + cut * dz
                    }
                };
                d.dot(o) + (major * rho + segment(rho)).max(-major * rho + segment(-rho))
            },
        );

        // Partial revolves about the profile's `y` axis: rotating `x`
        // toward `−z`, so the tube centre at angle θ is
        // `R (cos θ·x − sin θ·z)` with `c(θ) = d_x cos θ − d_z sin θ`.
        let axis = RevolveAxis {
            origin: Point2::new(0.0, 0.0),
            direction: Vec2::new(0.0, 1.0),
        };
        let circle = Profile {
            outer: vec![ProfileSegment::Circle {
                center: Point2::new(major, 0.0),
                radius: minor,
            }],
            holes: Vec::new(),
        };
        let (r1, r2, h1, h2) = (0.6, 1.4, -0.3, 0.8);
        let corner = |x: f64, y: f64| ProfileSegment::Line {
            to: Point2::new(x, y),
        };
        let rectangle = Profile {
            outer: vec![
                corner(r2, h1),
                corner(r2, h2),
                corner(r1, h2),
                corner(r1, h1),
            ],
            holes: Vec::new(),
        };
        for sweep in [1.0, PI, 4.5] {
            let c_max = |d: Vec3| trig_max(d.dot(base.x()), -d.dot(base.z()), sweep);
            let partial =
                build::revolve_profile(&base, &circle, axis, RevolveSweep::Angle(sweep)).unwrap();
            expect_box(&format!("torus sector {sweep}"), &partial, &|d| {
                d.dot(o) + tube(d, c_max(d), base.y())
            });
            let partial =
                build::revolve_profile(&base, &rectangle, axis, RevolveSweep::Angle(sweep))
                    .unwrap();
            expect_box(&format!("tube sector {sweep}"), &partial, &|d| {
                let c = c_max(d);
                let along = d.dot(base.y());
                d.dot(o) + (h1 * along).max(h2 * along) + if c >= 0.0 { r2 * c } else { r1 * c }
            });
        }
    }
}

#[test]
fn boolean_results_match_their_support_functions() {
    let base = frames()[1];
    let o = base.origin();
    // Ball minus everything above its equator: a hemisphere whose rim
    // carries the extremes in every direction along the cut plane.
    let r = 1.2;
    let ball = build::sphere(&base, r).unwrap();
    let lid = build::block(
        &base.with_origin(base.point_at(0.0, 0.0, 1.5)),
        [4.0, 4.0, 3.0],
    )
    .unwrap();
    let dome = boolean(&ball, &lid, BoolOp::Subtract).unwrap();
    let down = -base.z();
    expect_box("hemisphere", &dome, &|d| {
        let c = d.dot(down);
        d.dot(o) + if c >= 0.0 { r } else { r * across(down, d) }
    });
    // The hull of a union.
    let post = build::cylinder(&base.with_origin(base.point_at(0.0, 0.0, -2.0)), 0.4, 5.0).unwrap();
    let union = boolean(&ball, &post, BoolOp::Unite).unwrap();
    let z = base.z();
    expect_box("ball and post", &union, &|d| {
        let post = d.dot(base.point_at(0.0, 0.0, 0.5)) + 2.5 * d.dot(z).abs() + 0.4 * across(z, d);
        (d.dot(o) + r).max(post)
    });
}

#[test]
fn critical_points_on_and_off_curved_faces_are_located_with_certainty() {
    let base = frames()[1];
    let guard = 1e-9;
    let (r, t) = (1.3, 0.4);
    let cap = spherical_cap(
        &base,
        r,
        [0.0, 0.0, 1.0],
        t,
        ([0.6, 0.0, 0.8], [0.0, 1.0, 0.0]),
    );
    let (major, minor) = (1.6, 0.5);
    let half = half_torus(&base, major, minor);
    let mut checked = 0;
    for k in 0..40 {
        // Points spread over the carrier by a golden-angle spiral.
        let height = 1.0 - (k as f64 + 0.5) / 20.0;
        let (s, c) = sincos(2.399_963_229_728_653 * k as f64);
        let w = (1.0 - height * height).max(0.0).sqrt();
        let local = [w * c, w * s, height];
        let sphere_point = base.point_at(r * local[0], r * local[1], r * local[2]);
        let tube = sincos(PI * height);
        let ring = base.x() * c + base.y() * s;
        let torus_point =
            base.origin() + ring * (major + minor * tube.1) + base.z() * (minor * tube.0);
        for (brep, point, inside, margin) in [
            (&cap, sphere_point, r * height - t, r * height - t),
            (&half, torus_point, s, (major + minor * tube.1) * s),
        ] {
            let face = 0;
            let (surface, sign) = face_surface(brep, face).unwrap();
            let loops = Pieces::of(brep).loops(face).unwrap();
            let found = locate(&Surface::of(&surface).unwrap(), sign, &loops, point, guard);
            if margin.abs() > 1e-6 {
                let expected = if inside > 0.0 {
                    Membership::In
                } else {
                    Membership::Out
                };
                assert_eq!(found, expected, "point {k}: {point:?}");
                checked += 1;
            }
        }
    }
    assert!(checked > 70);
    // Points on the boundary are never claimed.
    let rim = base.point_at((r * r - t * t).sqrt(), 0.0, t);
    let (surface, sign) = face_surface(&cap, 0).unwrap();
    let loops = Pieces::of(&cap).loops(0).unwrap();
    assert_eq!(
        locate(&Surface::of(&surface).unwrap(), sign, &loops, rim, guard),
        Membership::Unknown
    );
}

#[test]
fn degenerate_queries_are_refused() {
    assert_eq!(bounds(&Brep::default()), Err(QueryError::Empty));
    let block = build::block(&Frame::world(), [1.0, 1.0, 1.0]).unwrap();
    let nan = Frame::world().with_origin(Point3::new(f64::NAN, 0.0, 0.0));
    assert_eq!(bounds_in(&block, &nan), Err(QueryError::InvalidFrame));
    let mut broken = block.clone();
    broken.faces[2].loops[0].uses[0].edge.0 = 999;
    assert_eq!(bounds(&broken), Err(QueryError::InvalidForm { face: 2 }));
}
