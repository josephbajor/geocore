//! Faces whose loops the charts of their surfaces do not follow: around a
//! torus both ways at once, through every axis a sphere's chart prefers,
//! through a cone's apex. And forms whose size, shape or distance from the
//! origin used to cost the closed forms their digits.
//!
//! The oracles are symmetry (equal shares of a whole torus), the solid
//! angle of spherical triangles, elementary wedges, and a one-dimensional
//! quadrature.

use super::tests::{Shape, circle, frames, line, spherical_cap, sub};
use super::*;
use crate::boolean::tests::fixtures::{PLoop, Pe, prism};
use crate::brep::{BrepShell, BrepSolid};
use crate::check::{check_brep, check_orientation};
use kcore::math::{atan, atan2, sincos};
use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Plane, Sphere, Torus};
use kgeom::vec::Point3;
use ktopo::entity::Sense::{Forward, Reversed};

const PI: f64 = core::f64::consts::PI;
const TAU: f64 = core::f64::consts::TAU;

fn close(what: &str, actual: f64, expected: f64, scale: f64) {
    assert!(
        (actual - expected).abs() <= scale,
        "{what}: {actual} vs {expected}"
    );
}

fn far() -> Frame {
    Frame::new(
        Point3::new(5770.0, -5333.0, 6190.0),
        Vec3::new(0.36, 0.48, 0.8),
        Vec3::new(0.8, -0.6, 0.0),
    )
    .unwrap()
}

/// A whole torus parted along circles of its bitangent planes, which run
/// once around the axis and once around the tube. Turning about the axis
/// carries them into each other, so the face between two of them has the
/// share of area and volume that the angle has of a turn.
#[test]
fn torus_faces_between_bitangent_circles_have_their_share_of_the_torus() {
    let cuts = [0.0, 0.4, 1.9, 5.8];
    for base in frames().into_iter().chain([far()]) {
        for (major, minor) in [(2.0, 0.6), (3.0, 2.7), (40.0, 0.1)] {
            for mirror in [false, true] {
                let what = format!("torus {major} {minor} {mirror}");
                let mut s = Shape::default();
                let torus = s.surface(BrepSurface::Torus(Torus::new(base, major, minor).unwrap()));
                let thin = minor / major;
                let lean = (1.0 - thin * thin).sqrt();
                let lean = if mirror { -lean } else { lean };
                let rings: Vec<usize> = cuts
                    .iter()
                    .map(|&angle| {
                        let (sin, cos) = sincos(angle);
                        let turned =
                            |x: f64, y: f64, z: f64| [x * cos - y * sin, x * sin + y * cos, z];
                        // The plane through the axis `x` touching the tube.
                        let at = turned(minor, 0.0, 0.0);
                        let normal = turned(0.0, -thin, lean);
                        let frame = sub(&base, at, normal, turned(1.0, 0.0, 0.0));
                        s.ring(circle(frame, major))
                    })
                    .collect();
                for (k, &ring) in rings.iter().enumerate() {
                    let next = rings[(k + 1) % rings.len()];
                    // Every circle runs up the tube's angle at the outer
                    // equator, so the face ahead in longitude is right of it.
                    s.face(torus, Forward, &[&[(ring, Reversed)], &[(next, Forward)]]);
                }
                let brep = s.solid();
                check_orientation(&brep, Tolerances::default())
                    .unwrap_or_else(|error| panic!("{what}: {error:?}"));
                let area = 4.0 * PI * PI * major * minor;
                let volume = 2.0 * PI * PI * major * minor * minor;
                let centre = base.origin();
                // A circle placed far away is rounded there, which moves
                // the boundary of the volume's integrand, up to `major`.
                let placed = 1e-16 * centre.norm() * area;
                let slack = [1e-11 * area + placed, 1e-11 * volume + placed * major];
                for k in 0..cuts.len() {
                    let end = cuts.get(k + 1).copied().unwrap_or(TAU);
                    let share = (end - cuts[k]) / TAU;
                    let terms = face_terms_about(&brep, k, centre).unwrap();
                    close(&what, terms.area, share * area, slack[0]);
                    close(&what, terms.volume, share * volume, slack[1]);
                }
                let mass = mass_properties(&brep).unwrap();
                close(&what, mass.volume, volume, slack[1]);
                close(&what, mass.area, area, slack[0]);
                let off = (mass.centroid - centre).norm();
                assert!(off < 1e-10 * major, "{what}: {off}");
                // About the axis and across it.
                let axial = volume * (major * major + 0.75 * minor * minor);
                let across = volume * (0.5 * major * major + 0.625 * minor * minor);
                let moments = mass.principal.moments;
                for (found, expected) in moments.iter().zip([across, across, axial]) {
                    close(&what, *found, expected, 1e-10 * axial);
                }
            }
        }
    }
}

/// The part of a ball over a spherical polygon that passes through the
/// three axes of the sphere's frame and its four diagonals: every chart
/// axis with a name lies on the boundary.
#[test]
fn a_ball_sector_through_every_named_axis_measures_by_its_solid_angle() {
    // One end of each axis, on one side of the plane across `about`.
    let about = Vec3::new(0.35, 0.2, 0.9).normalized().unwrap();
    let mut corners: Vec<Vec3> = [
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [1.0, 1.0, -1.0],
        [1.0, -1.0, 1.0],
        [-1.0, 1.0, 1.0],
    ]
    .into_iter()
    .map(|c| Vec3::from_array(c).normalized().unwrap())
    .map(|c| if c.dot(about) < 0.0 { -c } else { c })
    .collect();
    let e1 = about.cross(Vec3::new(1.0, 0.0, 0.0)).normalized().unwrap();
    let e2 = about.cross(e1);
    let longitude = |c: &Vec3| atan2(c.dot(e2), c.dot(e1));
    // A star about `about`, counterclockwise.
    corners.sort_by(|a, b| longitude(a).total_cmp(&longitude(b)));
    let n = corners.len();
    let r = 1.7;
    let (mut solid_angle, mut flat, mut vector) = (0.0, 0.0, Vec3::default());
    for k in 0..n {
        let (a, b) = (corners[k], corners[(k + 1) % n]);
        let triple = about.dot(a.cross(b));
        assert!(triple > 0.0, "the corners wind once about the middle");
        solid_angle += 2.0 * atan2(triple, 1.0 + about.dot(a) + a.dot(b) + b.dot(about));
        let theta = atan2(a.cross(b).norm(), a.dot(b));
        flat += 0.5 * theta;
        vector += a.cross(b).normalized().unwrap() * (0.5 * theta);
    }
    let volume = solid_angle * r * r * r / 3.0;
    let centroid = vector * (0.25 * r * r * r * r / volume);
    for base in frames().into_iter().chain([far()]) {
        let world = |c: Vec3| base.point_at(c.x * r, c.y * r, c.z * r) - base.origin();
        let mut s = Shape::default();
        let ball = s.surface(BrepSurface::Sphere(Sphere::new(base, r).unwrap()));
        let centre = s.vertex(base.origin());
        let tips: Vec<usize> = corners
            .iter()
            .map(|&c| s.vertex(base.origin() + world(c)))
            .collect();
        let spokes: Vec<usize> = (0..n)
            .map(|k| {
                let dir = world(corners[k]) / r;
                s.span(line(base.origin(), dir), (0.0, r), [centre, tips[k]])
            })
            .collect();
        let mut rim = Vec::new();
        for k in 0..n {
            let next = (k + 1) % n;
            let (a, b) = (world(corners[k]), world(corners[next]));
            let frame = Frame::new(base.origin(), a.cross(b), a).unwrap();
            let theta = atan2(a.cross(b).norm(), a.dot(b));
            let arc = s.span(circle(frame, r), (0.0, theta), [tips[k], tips[next]]);
            let plane = s.plane(frame);
            s.face(
                plane,
                Reversed,
                &[&[
                    (spokes[next], Forward),
                    (arc, Reversed),
                    (spokes[k], Reversed),
                ]],
            );
            rim.push((arc, Forward));
        }
        s.face(ball, Forward, &[&rim]);
        let brep = s.solid();
        check_orientation(&brep, Tolerances::default()).unwrap();
        let mass = mass_properties(&brep).unwrap();
        close("volume", mass.volume, volume, 1e-10);
        close("area", mass.area, (solid_angle + flat) * r * r, 1e-10);
        let c = base.point_at(centroid.x, centroid.y, centroid.z);
        assert!((mass.centroid - c).norm() < 1e-10, "{:?}", mass.centroid);
    }
}

/// A cone standing on its base, cut to a wedge of angle `phi` by two planes
/// through its axis: the side's boundary runs up one ruling to the apex and
/// down the other.
#[test]
fn cone_wedges_bounded_through_the_apex_match_closed_forms() {
    for base in frames().into_iter().chain([far()]) {
        for (rb, h) in [(1.0_f64, 2.0_f64), (2.5, 0.4), (0.2, 3.0)] {
            for phi in [1e-2, 0.3, 0.5 * PI, PI, 5.0] {
                let what = format!("wedge {rb} {h} {phi}");
                let mut s = Shape::default();
                let down = sub(&base, [0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
                let side = s.surface(BrepSurface::Cone(
                    Cone::new(down, rb, atan(rb / h)).unwrap(),
                ));
                let (sin, cos) = sincos(phi);
                let foot = s.vertex(base.origin());
                let apex = s.vertex(base.point_at(0.0, 0.0, h));
                let ends = [[rb, 0.0, 0.0], [rb * cos, rb * sin, 0.0]];
                let tips = ends.map(|p| s.vertex(base.point_at(p[0], p[1], p[2])));
                let slant = (rb * rb + h * h).sqrt();
                let top = base.point_at(0.0, 0.0, h);
                let axis = s.span(line(base.origin(), base.z()), (0.0, h), [foot, apex]);
                let spokes = [0, 1].map(|k| {
                    let end = base.point_at(ends[k][0], ends[k][1], 0.0);
                    let out = (end - base.origin()) / rb;
                    s.span(line(base.origin(), out), (0.0, rb), [foot, tips[k]])
                });
                let rulings = [0, 1].map(|k| {
                    let end = base.point_at(ends[k][0], ends[k][1], 0.0);
                    s.span(
                        line(end, (top - end) / slant),
                        (0.0, slant),
                        [tips[k], apex],
                    )
                });
                let arc = s.span(circle(base, rb), (0.0, phi), tips);
                s.face(
                    side,
                    Forward,
                    &[&[
                        (arc, Forward),
                        (rulings[1], Forward),
                        (rulings[0], Reversed),
                    ]],
                );
                let bottom = s.surface(BrepSurface::Plane(Plane::new(base)));
                s.face(
                    bottom,
                    Reversed,
                    &[&[(spokes[1], Forward), (arc, Reversed), (spokes[0], Reversed)]],
                );
                let first = s.plane(sub(&base, [0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]));
                s.face(
                    first,
                    Forward,
                    &[&[
                        (spokes[0], Forward),
                        (rulings[0], Forward),
                        (axis, Reversed),
                    ]],
                );
                let second = s.plane(sub(&base, [0.0; 3], [-sin, cos, 0.0], [cos, sin, 0.0]));
                s.face(
                    second,
                    Forward,
                    &[&[
                        (axis, Forward),
                        (rulings[1], Reversed),
                        (spokes[1], Reversed),
                    ]],
                );
                // Whether an apex may bound a face is the form check's
                // business, not the measures'.
                s.0.solids.push(BrepSolid {
                    outer: BrepShell {
                        faces: (0..4).map(FaceIx).collect(),
                    },
                    cavities: Vec::new(),
                });
                let brep = s.0;
                let area = 0.5 * phi * rb * (slant + rb) + rb * h;
                let volume = phi * rb * rb * h / 6.0;
                let mass = mass_properties(&brep).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                close(&what, mass.volume, volume, 1e-10 * rb * h);
                close(&what, mass.area, area, 1e-10 * area);
                let half = sincos(0.5 * phi);
                let out = rb * half.0 / phi;
                let c = base.point_at(out * half.1, out * half.0, 0.25 * h);
                let off = (mass.centroid - c).norm() * phi.min(1.0);
                assert!(off < 1e-9 * (rb + h), "{what}: {off}");
                check_orientation(&brep, Tolerances::default())
                    .unwrap_or_else(|error| panic!("{what}: {error:?}"));
                assert!(check_brep(&brep, Tolerances::default()).is_err());
            }
        }
    }
}

/// A hole of a millionth of the radius leaves all but `2.5e-13` of a
/// sphere: the area still tells it from the whole and from nothing.
#[test]
fn a_sphere_with_a_tiny_hole_is_told_from_a_whole_one() {
    let spin = ([0.6, 0.0, 0.8], [0.0, 1.0, 0.0]);
    for base in frames() {
        for a in [1e-3, 1e-5, 1e-6_f64] {
            let d = (1.0 - a * a).sqrt();
            let h = 1.0 - d;
            for (sign, volume, area) in [
                (-1.0, 4.0 / 3.0 * PI, 4.0 * PI),
                (1.0, 0.0, 2.0 * PI * h + PI * a * a),
            ] {
                // The cap itself is thinner than its coordinates' rounding
                // when the hole is a millionth wide.
                if sign > 0.0 && a < 1e-5 {
                    continue;
                }
                let brep = spherical_cap(&base, 1.0, [0.3, -0.9, 0.1], sign * d, spin);
                check_orientation(&brep, Tolerances::default()).unwrap();
                let mass = mass_properties(&brep).unwrap();
                close("volume", mass.volume, volume, 1e-12 + a * a * a * a);
                // The rim is stored to rounding of the unit radius.
                close("area", mass.area, area, 1e-13 + 1e-3 * a * a);
            }
        }
    }
}

/// A block with one side bowed out by an arc of a circle up to a million
/// times its size. The closed forms sum over the circle; the arc's share is
/// the difference of numbers `radius³` and more. The oracle integrates the
/// width of the section, written without cancellation.
#[test]
fn a_shallow_arc_keeps_the_digits_of_the_block_it_bounds() {
    let (w, height) = (1.5, 0.8);
    for base in frames() {
        for radius in [2.0, 1e2, 1e4, 1e6_f64] {
            let what = format!("radius {radius}");
            let reach = (radius * radius - 0.25).sqrt();
            let centre = [w - reach, 0.0];
            let arc = Pe::Arc {
                center: centre,
                ccw: true,
            };
            let profile = PLoop::Poly(vec![
                ([0.0, -0.5], Pe::Line),
                ([w, -0.5], arc),
                ([w, 0.5], Pe::Line),
                ([0.0, 0.5], Pe::Line),
            ]);
            let brep = prism(&base, &[profile], height);
            // Moments of the section by Simpson's rule in `y`.
            let steps = 4096;
            let (mut a, mut x, mut xx, mut yy) = (0.0, 0.0, 0.0, 0.0);
            for k in 0..=steps {
                let y = f64::from(k) / f64::from(steps) - 0.5;
                let weight = match k {
                    0 => 1.0,
                    k if k == steps => 1.0,
                    k if k % 2 == 1 => 4.0,
                    _ => 2.0,
                } / (3.0 * f64::from(steps));
                let width = w + (0.25 - y * y) / ((radius * radius - y * y).sqrt() + reach);
                a += weight * width;
                x += weight * width * width / 2.0;
                xx += weight * width * width * width / 3.0;
                yy += weight * width * y * y;
            }
            let mass = mass_properties(&brep).unwrap();
            // The circle's centre and radius are rounded to `ε radius`.
            let slack = 1e-12 + 4.0 * f64::EPSILON * radius;
            close(&what, mass.volume, a * height, slack);
            let c = base.point_at(x / a, 0.0, 0.5 * height);
            let off = (mass.centroid - c).norm();
            assert!(off < 4.0 * slack, "{what}: {off}");
            let (ix, iy) = (yy * height, (xx - x * x / a) * height);
            let iz = a * height * height * height / 12.0;
            let mut expected = [iy + iz, ix + iz, ix + iy];
            expected.sort_by(f64::total_cmp);
            for (found, expected) in mass.principal.moments.iter().zip(expected) {
                close(&what, *found, expected, 8.0 * slack);
            }
        }
    }
}
