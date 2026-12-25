//! Ellipse edges: oblique planar sections of cylinders and cones.

use core::f64::consts::PI;

use kgeom::curve::{Circle, Ellipse};
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Cylinder};
use kgeom::vec::Vec3;
use ktopo::entity::Sense::{self, Forward, Reversed};

use super::LoweringTier;
use super::tests_curved::{about, frames, local, oracle, plane};
use super::tests_winding::Form;
use crate::brep::{Brep, BrepCurve, BrepSurface, EdgeIx, VertexIx};

/// The ellipse in which the plane through local `center` with unit normal
/// `(-sin β, 0, cos β)` cuts the cylinder of `radius` about local `z`:
/// semi-major `r / cos β` along `(cos β, 0, sin β)`, semi-minor `r` along
/// `y`, normal the plane's.
fn oblique_section(frame: &Frame, center: [f64; 3], radius: f64, beta: f64) -> Ellipse {
    let (s, c) = kcore::math::sincos(beta);
    let ellipse_frame = local(frame, center, [-s, 0.0, c], [c, 0.0, s]);
    Ellipse::new(ellipse_frame, radius / c, radius).unwrap()
}

/// Cylinder of `radius` about local `z` between planes through the axis
/// points at `low` and `high`, tilted by `low_tilt` and `high_tilt` about
/// local `y` (zero tilt: a circular disc).
pub(super) fn sliced_cylinder(frame: &Frame, radius: f64, ends: [(f64, f64); 2]) -> Brep {
    let mut form = Form::default();
    let cylinder = form.surface(BrepSurface::Cylinder(
        Cylinder::new(*frame, radius).unwrap(),
    ));
    let mut rings = Vec::new();
    for (height, tilt) in ends {
        let section = oblique_section(frame, [0.0, 0.0, height], radius, tilt);
        let curve = if tilt == 0.0 {
            form.curve(BrepCurve::Circle(
                Circle::new(*section.frame(), radius).unwrap(),
            ))
        } else {
            form.curve(BrepCurve::Ellipse(section))
        };
        let ring = form.ring(curve);
        rings.push((ring, *section.frame()));
    }
    let [(low, low_frame), (high, high_frame)] = rings[..] else {
        unreachable!()
    };
    form.face(cylinder, Forward, &[&[(low, Forward)], &[(high, Reversed)]]);
    let bottom = plane(&mut form, low_frame);
    form.face(bottom, Reversed, &[&[(low, Reversed)]]);
    let top = plane(&mut form, high_frame);
    form.face(top, Forward, &[&[(high, Forward)]]);
    form.solid()
}

#[test]
fn cylinders_with_oblique_planar_ends() {
    let (r, h) = (0.9, 2.4);
    for frame in frames() {
        // Planes through the axis points at 0 and h: V = π r² h for any
        // tilts (each tilt adds and removes equal wedges).
        for ends in [[(0.0, 0.0), (h, 0.5)], [(0.0, -0.4), (h, 0.6)]] {
            let brep = sliced_cylinder(&frame, r, ends);
            let outcome = oracle(&brep, PI * r * r * h, 2.0 * PI * r * (h + 2.0 * r));
            assert_eq!(outcome.tier, LoweringTier::General);
        }
    }
}

/// Edges of a hand-built polyhedral boundary keyed by directed vertex pair.
struct Links(Vec<((VertexIx, VertexIx), EdgeIx)>);

impl Links {
    fn link(&mut self, form: &mut Form, a: VertexIx, b: VertexIx) -> (EdgeIx, Sense) {
        if let Some(&(_, edge)) = self.0.iter().find(|(key, _)| *key == (b, a)) {
            return (edge, Reversed);
        }
        let edge = form.segment(a, b);
        self.0.push(((a, b), edge));
        (edge, Forward)
    }

    fn chain(&mut self, form: &mut Form, corners: &[VertexIx]) -> Vec<(EdgeIx, Sense)> {
        (0..corners.len())
            .map(|i| self.link(form, corners[i], corners[(i + 1) % corners.len()]))
            .collect()
    }
}

/// Plate `[-a, a] × [-b, b] × [0, t]` with extra hole loops on its top and
/// bottom faces.
fn plate(
    form: &mut Form,
    frame: &Frame,
    [a, b, t]: [f64; 3],
    top_holes: &[&[(EdgeIx, Sense)]],
    bottom_holes: &[&[(EdgeIx, Sense)]],
) {
    let mut corner = |x: f64, y: f64, z: f64| form.vertex(frame.point_at(x, y, z));
    let p: Vec<VertexIx> = [
        (-a, -b, 0.0),
        (a, -b, 0.0),
        (a, b, 0.0),
        (-a, b, 0.0),
        (-a, -b, t),
        (a, -b, t),
        (a, b, t),
        (-a, b, t),
    ]
    .into_iter()
    .map(|(x, y, z)| corner(x, y, z))
    .collect();
    let mut links = Links(Vec::new());
    let faces: [([usize; 4], [f64; 3], [f64; 3]); 6] = [
        ([0, 3, 2, 1], [0.0, 0.0, 0.0], [0.0, 0.0, -1.0]),
        ([4, 5, 6, 7], [0.0, 0.0, t], [0.0, 0.0, 1.0]),
        ([0, 1, 5, 4], [0.0, -b, 0.0], [0.0, -1.0, 0.0]),
        ([2, 3, 7, 6], [0.0, b, 0.0], [0.0, 1.0, 0.0]),
        ([3, 0, 4, 7], [-a, 0.0, 0.0], [-1.0, 0.0, 0.0]),
        ([1, 2, 6, 5], [a, 0.0, 0.0], [1.0, 0.0, 0.0]),
    ];
    for (index, (corners, origin, normal)) in faces.into_iter().enumerate() {
        let outer = links.chain(form, &corners.map(|i| p[i]));
        let surface = plane(form, about(frame, origin, normal));
        let mut loops: Vec<&[(EdgeIx, Sense)]> = vec![&outer];
        match index {
            0 => loops.extend_from_slice(bottom_holes),
            1 => loops.extend_from_slice(top_holes),
            _ => {}
        }
        form.face(surface, Forward, &loops);
    }
}

#[test]
fn oblique_through_hole_in_a_plate() {
    let ([a, b, t], r) = ([2.0, 1.5, 0.8], 0.5);
    for frame in frames() {
        for gamma in [0.0, 0.35, -0.6] {
            let mut form = Form::default();
            let (s, c) = kcore::math::sincos(gamma);
            let axis = local(&frame, [0.0; 3], [s, 0.0, c], [c, 0.0, -s]);
            let hole = form.surface(BrepSurface::Cylinder(Cylinder::new(axis, r).unwrap()));
            let section = |form: &mut Form, z: f64| {
                let center = [z * s / c, 0.0, z];
                let ellipse_frame = local(&frame, center, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
                let curve = if gamma == 0.0 {
                    BrepCurve::Circle(Circle::new(ellipse_frame, r).unwrap())
                } else {
                    BrepCurve::Ellipse(Ellipse::new(ellipse_frame, r / c, r).unwrap())
                };
                let curve = form.curve(curve);
                form.ring(curve)
            };
            let (low, high) = (section(&mut form, 0.0), section(&mut form, t));
            form.face(hole, Reversed, &[&[(high, Forward)], &[(low, Reversed)]]);
            plate(
                &mut form,
                &frame,
                [a, b, t],
                &[&[(high, Reversed)]],
                &[&[(low, Forward)]],
            );
            let brep = form.solid();
            // Plate minus an oblique cylinder between parallel planes:
            // 4 a b t - (π r² / cos γ) t.
            let volume = 4.0 * a * b * t - PI * r * r / c * t;
            oracle(&brep, volume, 2.0 * PI * r / c * t / c);
        }
    }
}

#[test]
fn frustum_with_an_elliptical_section() {
    // Cone with apex at height za above a base disc of radius rb (half
    // angle atan(rb / za)), cut by the plane z = z0 + m x.
    let (rb, za, z0, m): (f64, f64, f64, f64) = (1.5, 3.0, 1.5, 0.3);
    let t = rb / za;
    // Section's major-axis ends on the cone in the y = 0 plane.
    let x1 = (za - z0) * t / (1.0 + m * t);
    let x2 = -(za - z0) * t / (1.0 - m * t);
    let (p1, p2) = ([x1, 0.0, z0 + m * x1], [x2, 0.0, z0 + m * x2]);
    let center = [0.5 * (x1 + x2), 0.0, 0.5 * (p1[2] + p2[2])];
    let major = 0.5 * ((x1 - x2).powi(2) + (p1[2] - p2[2]).powi(2)).sqrt();
    let minor = (((za - center[2]) * t).powi(2) - center[0] * center[0]).sqrt();
    let axis = [
        (x1 - x2) / (2.0 * major),
        0.0,
        (p1[2] - p2[2]) / (2.0 * major),
    ];
    // Volume: apex-to-base cone minus apex-to-section cone, each one third
    // of base area times apex distance.
    let section_distance = (za - z0) / (1.0 + m * m).sqrt();
    let volume = PI * rb * rb * za / 3.0 - PI * major * minor * section_distance / 3.0;
    for frame in frames() {
        let mut form = Form::default();
        let carrier = local(&frame, [0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
        let cone = form.surface(BrepSurface::Cone(
            Cone::new(carrier, rb, kcore::math::atan(t)).unwrap(),
        ));
        let base = form.curve(BrepCurve::Circle(Circle::new(frame, rb).unwrap()));
        let base = form.ring(base);
        let normal = Vec3::new(-axis[2], 0.0, axis[0]);
        let ellipse_frame = local(&frame, center, [normal.x, normal.y, normal.z], axis);
        let section = form.curve(BrepCurve::Ellipse(
            Ellipse::new(ellipse_frame, major, minor).unwrap(),
        ));
        let section = form.ring(section);
        form.face(cone, Forward, &[&[(base, Forward)], &[(section, Reversed)]]);
        let bottom = plane(&mut form, frame);
        form.face(bottom, Reversed, &[&[(base, Reversed)]]);
        let top = plane(&mut form, ellipse_frame);
        form.face(top, Forward, &[&[(section, Forward)]]);
        let brep = form.solid();
        oracle(&brep, volume, 2.0 * PI * rb * rb * 2.0);
    }
}
