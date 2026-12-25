//! Face windows do not depend on where carriers put their parameter origins.
//!
//! Turning the frame of a surface of revolution, or of a complete circle,
//! about its own axis changes no point of a solid, only where its seam and
//! its rings start. Every such description must lower, mesh, exchange and
//! read back, with the same volume.

use core::f64::consts::{PI, TAU};

use kcore::tolerance::Tolerances;
use kgeom::curve::Circle;
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Cylinder, Sphere, Torus};
use kgeom::vec::{Point2, Point3, Vec2, Vec3};

use ktopo::store::Store;

use super::tests::{Expect, Lcg, oracle};
use super::{LoweringTier, materialize};
use crate::boolean::{BoolOp, boolean};
use crate::brep::{Brep, BrepCurve, BrepSurface, EdgeSpan, FaceIx};
use crate::build::{
    Profile, ProfileSegment, RevolveAxis, RevolveSweep, block, cone, cylinder, revolve_profile,
};
use crate::check::check_brep;
use crate::extract::extract_solid;
use crate::measure::mass_properties;
use crate::offset::offset_faces;

fn turned(frame: &Frame, angle: f64) -> Frame {
    let (sin, cos) = kcore::math::sincos(angle);
    Frame::new(frame.origin(), frame.z(), frame.x() * cos + frame.y() * sin).unwrap()
}

/// `brep` with the frame of every surface of revolution turned by
/// `next()`, and of every complete circle by another `next()`.
fn reseamed(brep: &Brep, mut next: impl FnMut() -> f64) -> Brep {
    let mut out = brep.clone();
    for surface in &mut out.surfaces {
        *surface = match *surface {
            BrepSurface::Cylinder(s) => {
                BrepSurface::Cylinder(Cylinder::new(turned(s.frame(), next()), s.radius()).unwrap())
            }
            BrepSurface::Cone(s) => {
                let frame = turned(s.frame(), next());
                BrepSurface::Cone(Cone::new(frame, s.radius(), s.half_angle()).unwrap())
            }
            BrepSurface::Sphere(s) => {
                BrepSurface::Sphere(Sphere::new(turned(s.frame(), next()), s.radius()).unwrap())
            }
            BrepSurface::Torus(s) => {
                let frame = turned(s.frame(), next());
                BrepSurface::Torus(Torus::new(frame, s.major_radius(), s.minor_radius()).unwrap())
            }
            other => other,
        };
    }
    for edge in &brep.edges {
        if edge.span == EdgeSpan::Ring
            && let BrepCurve::Circle(circle) = brep.curves[edge.curve.0]
        {
            let frame = turned(circle.frame(), next());
            out.curves[edge.curve.0] =
                BrepCurve::Circle(Circle::new(frame, circle.radius()).unwrap());
        }
    }
    check_brep(&out, Tolerances::default()).unwrap();
    out
}

/// The solid `inner < ρ < 9`, `low < h < high` within `half` of the angle
/// `at` about the axis of `frame`.
fn wedge(frame: &Frame, at: f64, half: f64, inner: f64, (low, high): (f64, f64)) -> Brep {
    let start = turned(frame, at - half);
    // The profile plane holds the radius and the axis.
    let plane = Frame::new(start.origin(), -start.y(), start.x()).unwrap();
    let corner = |rho, h| ProfileSegment::Line {
        to: Point2::new(rho, h),
    };
    let profile = Profile {
        outer: vec![
            corner(9.0, low),
            corner(9.0, high),
            corner(inner, high),
            corner(inner, low),
        ],
        holes: Vec::new(),
    };
    let axis = RevolveAxis {
        origin: Point2::new(0.0, 0.0),
        direction: Vec2::new(0.0, 1.0),
    };
    revolve_profile(&plane, &profile, axis, RevolveSweep::Angle(2.0 * half)).unwrap()
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(0.3, -1.2, 2.5),
        Vec3::new(0.2, -0.7, 0.4),
        Vec3::new(1.0, 0.3, -0.1),
    )
    .unwrap()
}

/// `∫ (r(h)² − inner²) dh` over the pocket's height times half its angle, by
/// Simpson's rule on the smooth integrand.
fn pocket_volume(r: impl Fn(f64) -> f64, half: f64, inner: f64, (low, high): (f64, f64)) -> f64 {
    let n = 2000;
    let step = (high - low) / f64::from(n);
    let f = |i: i32| r(low + step * f64::from(i)).powi(2) - inner * inner;
    let sum: f64 = (0..=n)
        .map(|i| {
            let weight = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            weight * f(i)
        })
        .sum();
    half * sum * step / 3.0
}

/// A pocket anywhere about a cylinder or a cone, whatever the seam and the
/// phases of the two rims: across the seam is the keyway that was refused.
#[test]
fn a_pocket_lowers_wherever_the_seam_is() {
    let (half, inner, heights) = (0.3, 1.2, (1.2, 1.9));
    let mut rng = Lcg(7);
    for (frame, angles) in [
        (Frame::world(), [0.0, 0.3, PI]),
        (tilted(), [0.0, 0.1, 4.0]),
    ] {
        let cylinder = cylinder(&frame, 2.0, 3.0).unwrap();
        let cone = cone(&frame, 2.0, 1.4, 3.0).unwrap();
        for at in angles {
            let pocket = wedge(&frame, at, half, inner, heights);
            for (solid, whole, slope) in [(&cylinder, 12.0 * PI, 0.0), (&cone, 8.76 * PI, -0.2)] {
                let cut = boolean(solid, &pocket, BoolOp::Subtract).unwrap();
                let expect = Expect {
                    volume: whole - pocket_volume(|h| 2.0 + slope * h, half, inner, heights),
                    curved_area: 12.0 * PI,
                };
                oracle(&cut, &[expect]);
                oracle(&reseamed(&cut, || rng.range(0.0, TAU)), &[expect]);
            }
        }
    }
}

/// Two rows of windows in one wall, staggered so that every angle meets a
/// window: no cut of the face avoids them all, so the face declares no
/// domain. (Tessellation, which cuts faces along a ruling, refuses it.)
#[test]
fn staggered_windows_leave_no_free_cut() {
    let frame = tilted();
    let mut cut = cylinder(&frame, 2.0, 3.0).unwrap();
    let half = 0.55;
    let mut volume = 12.0 * PI;
    for (row, heights) in [(0.4, 0.9), (1.7, 2.2)].into_iter().enumerate() {
        for k in 0..4 {
            let at = 0.5 * PI * (f64::from(k) + 0.5 * row as f64);
            cut = boolean(
                &cut,
                &wedge(&frame, at, half, 1.5, heights),
                BoolOp::Subtract,
            )
            .unwrap();
            volume -= pocket_volume(|_| 2.0, half, 1.5, heights);
        }
    }
    // The Full proof of this many faces is out of its default budget.
    for solid in [cut.clone(), reseamed(&cut, || 1.0)] {
        let mut store = Store::new();
        let mut transaction = store.transaction().unwrap();
        let bodies = materialize(&mut transaction, &solid, Tolerances::default()).unwrap();
        transaction.commit_checked(&bodies).unwrap();
        let back = mass_properties(&extract_solid(&store, bodies[0]).unwrap()).unwrap();
        assert!((back.volume / volume - 1.0).abs() < 1e-12);
    }
}

/// The plane face through `point` across `normal`.
fn planar(solid: &Brep, normal: Vec3, point: Point3) -> FaceIx {
    let found = solid.faces.iter().position(|face| {
        matches!(solid.surfaces[face.surface.0], BrepSurface::Plane(plane)
            if plane.frame().z().cross(normal).norm() < 1e-9
                && (plane.frame().origin() - point).dot(normal).abs() < 1e-9)
    });
    FaceIx(found.unwrap())
}

/// One end of a cylinder, or the cap a bore ends in, moved along the axis:
/// the new rim starts at another angle than the old one.
#[test]
fn one_moved_rim_lowers() {
    let frame = tilted();
    let rod = cylinder(&frame, 2.0, 3.0).unwrap();
    let base = frame.with_origin(frame.point_at(0.0, 0.0, 1.5));
    let plate = block(&base, [6.0, 6.0, 3.0]).unwrap();
    let bored = boolean(&plate, &rod, BoolOp::Subtract).unwrap();
    for (solid, section) in [(&rod, 4.0 * PI), (&bored, 36.0 - 4.0 * PI)] {
        let top = frame.point_at(0.0, 0.0, 3.0);
        let cap = planar(solid, frame.z(), top);
        for by in [-0.5, 0.5] {
            let moved = offset_faces(solid, &[(cap, by)]).unwrap();
            let expect = Expect {
                volume: section * (3.0 + by),
                curved_area: 14.0 * PI,
            };
            oracle(&moved, &[expect]);
            let mut angle = 0.0;
            let turned = reseamed(&moved, || {
                angle += TAU / 3.0;
                angle
            });
            let measured = oracle(&turned, &[expect]);
            assert_eq!(measured[0].tier, LoweringTier::General);
        }
    }
}

/// The cap of a boss that stands on the inner wall of a channel.
#[test]
fn a_boss_in_a_channel_changes_length() {
    let frame = tilted();
    let at = |x, y, z| frame.with_origin(frame.point_at(x, y, z));
    let outer = block(&frame, [10.0, 8.0, 6.0]).unwrap();
    let slot = block(&at(0.0, 0.0, 1.0), [8.0, 9.0, 6.0]).unwrap();
    let channel = boolean(&outer, &slot, BoolOp::Subtract).unwrap();
    // From inside the wall at x = -4 to x = -1.
    let axis = Frame::new(frame.point_at(-4.5, 0.0, 1.0), frame.x(), frame.y()).unwrap();
    let boss = cylinder(&axis, 1.0, 3.5).unwrap();
    let bossed = boolean(&channel, &boss, BoolOp::Unite).unwrap();
    let cap = planar(&bossed, frame.x(), frame.point_at(-1.0, 0.0, 0.0));
    for by in [-0.5, 0.5, 3.0] {
        let moved = offset_faces(&bossed, &[(cap, by)]).unwrap();
        let expect = Expect {
            volume: 480.0 - 8.0 * 8.0 * 5.0 + PI * (3.0 + by),
            curved_area: TAU * (3.0 + by),
        };
        oracle(&moved, &[expect]);
    }
}
