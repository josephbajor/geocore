//! General circles on spheres: spheres clipped by blocks and planes, and
//! two intersecting spheres.

use core::f64::consts::{PI, TAU};

use kcore::math::atan2;
use kgeom::curve::Circle;
use kgeom::frame::Frame;
use kgeom::vec::Point3;
use ktopo::entity::Sense::{self, Forward, Reversed};

use super::tests_curved::{local, oracle, plane, skew_sphere, tilted};
use super::tests_winding::Form;
use crate::brep::{Brep, BrepCurve, CurveIx, EdgeIx, EdgeSpan, VertexIx};

fn cap_volume(radius: f64, height: f64) -> f64 {
    PI * height * height * (3.0 * radius - height) / 3.0
}

fn unit(axis: usize, sign: f64) -> [f64; 3] {
    let mut v = [0.0; 3];
    v[axis] = sign;
    v
}

/// Vertices deduplicated by position.
#[derive(Default)]
struct Points(Vec<(Point3, VertexIx)>);

impl Points {
    fn at(&mut self, form: &mut Form, frame: &Frame, p: [f64; 3]) -> VertexIx {
        let point = frame.point_at(p[0], p[1], p[2]);
        if let Some(&(_, vertex)) = self.0.iter().find(|(q, _)| (*q - point).norm() < 1.0e-9) {
            return vertex;
        }
        let vertex = form.vertex(point);
        self.0.push((point, vertex));
        vertex
    }
}

/// Segments deduplicated by directed vertex pair.
#[derive(Default)]
struct Segments(Vec<((VertexIx, VertexIx), EdgeIx)>);

impl Segments {
    fn link(&mut self, form: &mut Form, a: VertexIx, b: VertexIx) -> (EdgeIx, Sense) {
        if let Some(&(_, edge)) = self.0.iter().find(|(key, _)| *key == (b, a)) {
            return (edge, Reversed);
        }
        let edge = form.segment(a, b);
        self.0.push(((a, b), edge));
        (edge, Forward)
    }
}

/// A circle in the plane through local `center` with outward normal
/// `normal`, its frame, and a function giving the parameter of a point.
struct PlaneCircle {
    frame: Frame,
    curve: CurveIx,
}

impl PlaneCircle {
    fn new(form: &mut Form, frame: &Frame, center: [f64; 3], normal: [f64; 3], r: f64) -> Self {
        let x = if normal[0].abs() < 0.5 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let circle_frame = local(frame, center, normal, x);
        let curve = form.curve(BrepCurve::Circle(Circle::new(circle_frame, r).unwrap()));
        Self {
            frame: circle_frame,
            curve,
        }
    }

    fn angle(&self, point: Point3) -> f64 {
        let w = point - self.frame.origin();
        atan2(w.dot(self.frame.y()), w.dot(self.frame.x())).rem_euclid(TAU)
    }

    /// Arc running counterclockwise about the normal from `a` to `b`.
    fn arc(&self, form: &mut Form, a: VertexIx, b: VertexIx) -> EdgeIx {
        let start = self.angle(form.brep.vertices[a.0].point);
        let mut end = self.angle(form.brep.vertices[b.0].point);
        if end <= start {
            end += TAU;
        }
        form.arc(self.curve, start, end, [a, b])
    }
}

/// Chain reversed arcs into closed loops by shared vertices.
fn chain_reversed(brep: &Brep, arcs: &[EdgeIx]) -> Vec<Vec<(EdgeIx, Sense)>> {
    let ends = |edge: EdgeIx| match brep.edges[edge.0].span {
        EdgeSpan::Bounded { vertices, .. } => (vertices[1], vertices[0]),
        EdgeSpan::Ring => unreachable!(),
    };
    let mut used = vec![false; arcs.len()];
    let mut loops = Vec::new();
    for start in 0..arcs.len() {
        if used[start] {
            continue;
        }
        used[start] = true;
        let mut loop_ = vec![(arcs[start], Reversed)];
        let (origin, mut at) = ends(arcs[start]);
        while at != origin {
            let next = (0..arcs.len())
                .find(|&k| !used[k] && ends(arcs[k]).0 == at)
                .unwrap();
            used[next] = true;
            loop_.push((arcs[next], Reversed));
            at = ends(arcs[next]).1;
        }
        loops.push(loop_);
    }
    loops
}

/// Ball of radius `r` intersected with the cube `[-a, a]³`, `a < r`.
/// With `2a² > r²` the six caps beyond the faces are disjoint and the sphere
/// face has six circular holes; with `2a² < r² < 3a²` each cube face is a
/// square clipped by its circle and the sphere splits into eight triangles
/// bounded by arcs of three circles.
fn clipped_ball(frame: &Frame, r: f64, a: f64) -> Brep {
    let mut form = Form::default();
    let sphere = form.surface(skew_sphere(frame, [0.0; 3], r));
    let rho = (r * r - a * a).sqrt();
    if 2.0 * a * a > r * r {
        let mut holes = Vec::new();
        for axis in 0..3 {
            for sign in [1.0, -1.0] {
                let center = unit(axis, sign * a);
                let circle = PlaneCircle::new(&mut form, frame, center, unit(axis, sign), rho);
                let ring = form.ring(circle.curve);
                let disc = plane(&mut form, circle.frame);
                form.face(disc, Forward, &[&[(ring, Forward)]]);
                holes.push(ring);
            }
        }
        let loops: Vec<[(EdgeIx, Sense); 1]> = holes.iter().map(|&h| [(h, Reversed)]).collect();
        let loops: Vec<&[(EdgeIx, Sense)]> = loops.iter().map(|l| &l[..]).collect();
        form.face(sphere, Forward, &loops);
        return form.solid();
    }
    let c = (r * r - 2.0 * a * a).sqrt();
    let mut points = Points::default();
    let mut segments = Segments::default();
    let mut arcs = Vec::new();
    for axis in 0..3 {
        for sign in [1.0, -1.0] {
            let normal = unit(axis, sign);
            let circle = PlaneCircle::new(&mut form, frame, unit(axis, sign * a), normal, rho);
            // In-plane axes (u, w) with u × w = normal.
            let (i, j) = ((axis + 1) % 3, (axis + 2) % 3);
            let (u, w) = if sign > 0.0 { (i, j) } else { (j, i) };
            let corner = |s: f64, t: f64| {
                let mut p = unit(axis, sign * a);
                p[u] = s;
                p[w] = t;
                p
            };
            // Counterclockwise: along each side from -c to c, then the arc
            // across the clipped corner.
            let sides = [
                (a, 0.0, 0.0, 1.0),
                (0.0, a, -1.0, 0.0),
                (-a, 0.0, 0.0, -1.0),
                (0.0, -a, 1.0, 0.0),
            ];
            let mut uses = Vec::new();
            for (k, &(su, sw, du, dw)) in sides.iter().enumerate() {
                let start = corner(su - du * c, sw - dw * c);
                let end = corner(su + du * c, sw + dw * c);
                let (start, end) = (
                    points.at(&mut form, frame, start),
                    points.at(&mut form, frame, end),
                );
                uses.push(segments.link(&mut form, start, end));
                let (nu, nw, ndu, ndw) = sides[(k + 1) % 4];
                let next = points.at(&mut form, frame, corner(nu - ndu * c, nw - ndw * c));
                let arc = circle.arc(&mut form, end, next);
                arcs.push(arc);
                uses.push((arc, Forward));
            }
            let face_plane = plane(&mut form, circle.frame);
            form.face(face_plane, Forward, &[&uses]);
        }
    }
    let brep = form.brep.clone();
    for loop_ in chain_reversed(&brep, &arcs) {
        form.face(sphere, Forward, &[&loop_]);
    }
    form.solid()
}

/// `∫_a^X (√(s² − x²) − a) dx` with `X = √(s² − a²)`: the part of a disc
/// of radius `s` in the quadrant corner `x > a, y > a`.
fn corner_area(s: f64, a: f64) -> f64 {
    if s * s <= 2.0 * a * a {
        return 0.0;
    }
    let primitive = |x: f64| {
        let root = (s * s - x * x).max(0.0).sqrt();
        0.5 * (x * root + s * s * atan2(x, root))
    };
    let top = (s * s - a * a).sqrt();
    primitive(top) - primitive(a) - a * (top - a)
}

/// Volume of the ball of radius `r` inside the cube `[-a, a]³` (corners
/// outside the ball): inclusion–exclusion over the six caps
/// `V = 4/3 π r³ − 6 cap(r − a) + 12 V₂`, where the twelve pairwise cap
/// overlaps `V₂ = ∫_{-c}^{c} corner_area(√(r² − z²), a) dz`, `c = √(r² −
/// 2a²)`, are integrated by composite Simpson with 4096 panels (the
/// integrand is smooth and vanishes to second order at ±c, so the rule's
/// error is far below the mesh bound).
fn clipped_ball_volume(r: f64, a: f64) -> f64 {
    let ball = 4.0 / 3.0 * PI * r * r * r - 6.0 * cap_volume(r, r - a);
    if 2.0 * a * a >= r * r {
        return ball;
    }
    let c = (r * r - 2.0 * a * a).sqrt();
    let panels = 4096;
    let step = 2.0 * c / f64::from(panels);
    let f = |z: f64| corner_area((r * r - z * z).max(0.0).sqrt(), a);
    let mut total = f(-c) + f(c);
    for k in 1..panels {
        let z = -c + step * f64::from(k);
        total += if k % 2 == 1 { 4.0 } else { 2.0 } * f(z);
    }
    ball + 12.0 * total * step / 3.0
}

#[test]
fn ball_clipped_by_a_cube_six_holes_and_corner_triangles() {
    let r = 1.0;
    for frame in [Frame::world(), tilted()] {
        for a in [0.8, 0.62] {
            let brep = clipped_ball(&frame, r, a);
            let volume = clipped_ball_volume(r, a);
            oracle(&brep, volume, 4.0 * PI * r * r);
        }
    }
}

/// The octant `x, y, z ≥ 0` of a ball: three quarter discs and a spherical
/// triangle bounded by three quarter great circles.
pub(super) fn octant(frame: &Frame, r: f64) -> Brep {
    let mut form = Form::default();
    let sphere = form.surface(skew_sphere(frame, [0.0; 3], r));
    let mut points = Points::default();
    let mut segments = Segments::default();
    let origin = points.at(&mut form, frame, [0.0; 3]);
    let mut arcs = Vec::new();
    for axis in 0..3 {
        let normal = unit(axis, -1.0);
        let circle = PlaneCircle::new(&mut form, frame, [0.0; 3], normal, r);
        let (i, j) = ((axis + 1) % 3, (axis + 2) % 3);
        let p = points.at(&mut form, frame, unit(i, r));
        let q = points.at(&mut form, frame, unit(j, r));
        // Counterclockwise about -e_axis: O → e_j → e_i → O.
        let arc = circle.arc(&mut form, q, p);
        arcs.push(arc);
        let uses = [
            segments.link(&mut form, origin, q),
            (arc, Forward),
            segments.link(&mut form, p, origin),
        ];
        let face_plane = plane(&mut form, circle.frame);
        form.face(face_plane, Forward, &[&uses]);
    }
    let brep = form.brep.clone();
    for loop_ in chain_reversed(&brep, &arcs) {
        form.face(sphere, Forward, &[&loop_]);
    }
    form.solid()
}

#[test]
fn ball_octant() {
    for frame in [Frame::world(), tilted()] {
        let r = 1.2;
        // One eighth of 4/3 π r³.
        oracle(&octant(&frame, r), PI * r * r * r / 6.0, 4.0 * PI * r * r);
    }
}

/// Two balls of radius `r` centred at `±d` on local `x`: their lens
/// (`union = false`) or union.
pub(super) fn two_balls(frame: &Frame, r: f64, d: f64, union: bool) -> Brep {
    let mut form = Form::default();
    let left = form.surface(skew_sphere(frame, [-d, 0.0, 0.0], r));
    let right = form.surface(skew_sphere(frame, [d, 0.0, 0.0], r));
    let circle = PlaneCircle::new(
        &mut form,
        frame,
        [0.0; 3],
        [1.0, 0.0, 0.0],
        (r * r - d * d).sqrt(),
    );
    let ring = form.ring(circle.curve);
    // The left ball's cap beyond x = 0 has the ring counterclockwise about
    // +x seen from outside; its remainder has it clockwise.
    let (left_sense, right_sense) = if union {
        (Reversed, Forward)
    } else {
        (Forward, Reversed)
    };
    form.face(left, Forward, &[&[(ring, left_sense)]]);
    form.face(right, Forward, &[&[(ring, right_sense)]]);
    form.solid()
}

#[test]
fn lens_and_union_of_two_balls() {
    let (r, d) = (1.0, 0.45);
    for frame in [Frame::world(), tilted()] {
        let lens = 2.0 * cap_volume(r, r - d);
        oracle(&two_balls(&frame, r, d, false), lens, 8.0 * PI * r * r);
        let union = 2.0 * 4.0 / 3.0 * PI * r * r * r - lens;
        oracle(&two_balls(&frame, r, d, true), union, 8.0 * PI * r * r);
    }
}
