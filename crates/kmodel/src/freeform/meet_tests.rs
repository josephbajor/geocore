//! Meetings of spline surfaces against analytic answers.

use core::f64::consts::{PI, TAU};

use kgeom::curve::Curve;
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::{Point3, Vec3};

use super::meet::{ContactKind, MeetEnd, MeetError, MeetOptions, Meeting, meet};
use super::tests::Seeded;
use super::{FreeformError, SplineSurface, invert, make};
use crate::brep::BrepSurface;
use crate::ssi::curve::Domain;
use crate::ssi::{Component, Singular, components};

/// A bounded analytic surface in its own frame.
#[derive(Debug, Clone, Copy)]
pub(super) enum Shape {
    /// Half-size of a square.
    Flat(f64),
    /// Radius and half-length.
    Tube(f64, f64),
    /// Radius at the origin, half-angle, and the range along the axis.
    Funnel(f64, f64, f64, f64),
    Ball(f64),
    Ring(f64, f64),
}

/// Origin, axis and reference direction.
pub(super) type Place = ([f64; 3], [f64; 3], [f64; 3]);

const O: [f64; 3] = [0.0; 3];
const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];

/// A rigid motion.
#[derive(Clone, Copy)]
pub(super) struct Motion {
    rows: [[f64; 3]; 3],
    pub(super) shift: Vec3,
}

impl Motion {
    pub(super) const WORLD: Motion = Motion {
        rows: [X, Y, Z],
        shift: Vec3::new(0.0, 0.0, 0.0),
    };

    pub(super) fn random(seed: u64, far: f64) -> Motion {
        let mut r = Seeded::new(seed);
        let f = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(r.within(-1.0, 1.0), r.within(-1.0, 1.0), r.within(0.2, 1.0)),
            Vec3::new(r.within(0.3, 1.0), r.within(-1.0, 1.0), 0.1),
        )
        .unwrap();
        Motion {
            rows: [f.x(), f.y(), f.z()].map(Vec3::to_array),
            shift: Vec3::new(1.0, -0.7, 0.4) * far
                + Vec3::new(
                    r.within(-2.0, 2.0),
                    r.within(-2.0, 2.0),
                    r.within(-2.0, 2.0),
                ),
        }
    }

    fn turn(&self, v: [f64; 3]) -> Vec3 {
        let [a, b, c] = self.rows.map(Vec3::from_array);
        a * v[0] + b * v[1] + c * v[2]
    }

    fn frame(&self, (o, z, x): Place) -> Frame {
        Frame::new(self.turn(o) + self.shift, self.turn(z), self.turn(x)).unwrap()
    }
}

pub(super) fn both(shape: Shape, place: Place, m: &Motion) -> (SplineSurface, BrepSurface) {
    let f = m.frame(place);
    let (o, x, y, z) = (f.origin(), f.x(), f.y(), f.z());
    match shape {
        Shape::Flat(h) => {
            let side = make::segment(o - x * h - y * h, o + x * h - y * h).unwrap();
            (
                make::extrusion(&side, y * (2.0 * h)).unwrap(),
                BrepSurface::Plane(Plane::new(f)),
            )
        }
        Shape::Tube(r, h) => {
            let ring = make::conic(o - z * h, x * r, y * r, (0.0, TAU)).unwrap();
            (
                make::extrusion(&ring, z * (2.0 * h)).unwrap(),
                BrepSurface::Cylinder(Cylinder::new(f, r).unwrap()),
            )
        }
        Shape::Funnel(r, a, lo, hi) => {
            let (s, c) = kcore::math::sincos(a);
            let ring = |h: f64| {
                let r = r + h * s / c;
                make::conic(o + z * h, x * r, y * r, (0.0, TAU)).unwrap()
            };
            (
                make::ruled(&ring(lo), &ring(hi)).unwrap(),
                BrepSurface::Cone(Cone::new(f, r, a).unwrap()),
            )
        }
        Shape::Ball(r) => {
            let half = make::conic(o, z * -r, x * r, (0.0, PI)).unwrap();
            (
                make::revolution(&half, o, z, (0.0, TAU), 1e-9).unwrap(),
                BrepSurface::Sphere(Sphere::new(f, r).unwrap()),
            )
        }
        Shape::Ring(big, small) => {
            let ring = make::conic(o + x * big, x * small, z * small, (0.0, TAU)).unwrap();
            (
                make::revolution(&ring, o, z, (0.0, TAU), 0.0).unwrap(),
                BrepSurface::Torus(Torus::new(f, big, small).unwrap()),
            )
        }
    }
}

/// Milliseconds this thread has run, whatever else the machine does.
pub(super) fn busy() -> f64 {
    std::fs::read_to_string("/proc/thread-self/schedstat")
        .ok()
        .and_then(|s| s.split(' ').next()?.parse::<f64>().ok())
        .map_or(0.0, |ns| ns * 1e-6)
}

pub(super) fn show(name: &str, found: &Result<Meeting, MeetError>, time: f64) {
    match found {
        Ok(m) => {
            println!(
                "INFO {name}: {} curves {} contacts, {} pairs {} tubes, {time:.1} ms",
                m.curves.len(),
                m.contacts.len(),
                m.pairs,
                m.tubes
            );
            for c in &m.curves {
                println!(
                    "INFO    {} touch {} length {:.9} pieces {} dev {:.1e} {:.1e} offset {:.1e}",
                    if c.ends.is_none() { "closed" } else { "open" },
                    c.touch,
                    c.curve.domain().1,
                    c.curve.pieces().len(),
                    c.traces[0].deviation,
                    c.traces[1].deviation,
                    c.offset
                );
            }
            for c in &m.contacts {
                println!(
                    "INFO    {:?} gap {:.1e} r {:.1e}",
                    c.kind,
                    c.gap.mag(),
                    c.radius
                );
            }
        }
        Err(e) => println!("INFO {name}: {e:?} {time:.1} ms"),
    }
}

#[derive(Debug, Clone, Copy)]
pub(super) struct Entry {
    pub(super) name: &'static str,
    pub(super) a: (Shape, Place),
    pub(super) b: (Shape, Place),
}

pub(super) fn catalogue() -> Vec<Entry> {
    use Shape::*;
    let half = kcore::math::atan(0.5);
    let e = |name, a, b| Entry { name, a, b };
    let tilt = [0.3, -0.5, 0.8];
    vec![
        e(
            "plane plane",
            (Flat(2.0), (O, Z, X)),
            (Flat(1.5), ([0.1, 0.2, 0.0], [1.0, 0.3, 0.2], Y)),
        ),
        e(
            "plane cylinder two lines",
            (Tube(1.0, 1.0), (O, Z, X)),
            (Flat(3.0), ([0.3, 0.0, 0.0], X, Y)),
        ),
        e(
            "plane through the axis",
            (Tube(1.0, 1.0), (O, Z, X)),
            (Flat(3.0), (O, X, Y)),
        ),
        e(
            "plane cylinder circle",
            (Tube(1.0, 1.0), (O, Z, X)),
            (Flat(3.0), ([0.0, 0.0, 0.2], Z, X)),
        ),
        e(
            "plane cylinder ellipse",
            (Tube(1.0, 3.0), (O, Z, X)),
            (Flat(4.0), (O, tilt, X)),
        ),
        e(
            "plane cone circle",
            (Funnel(1.0, half, -1.0, 1.0), (O, Z, X)),
            (Flat(4.0), ([0.0, 0.0, 0.5], Z, X)),
        ),
        e(
            "plane cone ellipse",
            (Funnel(1.0, half, -1.5, 3.0), (O, Z, X)),
            (Flat(4.0), (O, [0.2, 0.1, 1.0], X)),
        ),
        e(
            "plane sphere",
            (Ball(1.0), (O, Z, X)),
            (Flat(2.0), ([0.0, 0.0, 0.3], tilt, X)),
        ),
        e(
            "plane through the poles",
            (Ball(1.0), (O, Z, X)),
            (Flat(2.0), (O, [0.6, 0.8, 0.0], Z)),
        ),
        e(
            "plane torus around",
            (Ring(2.0, 0.5), (O, Z, X)),
            (Flat(4.0), ([0.0, 0.0, 0.2], Z, X)),
        ),
        e(
            "plane torus across",
            (Ring(2.0, 0.5), (O, Z, X)),
            (Flat(4.0), (O, X, Y)),
        ),
        e(
            "plane torus one loop",
            (Ring(2.0, 0.5), (O, Z, X)),
            (Flat(4.0), ([1.8, 0.0, 0.0], [1.0, 0.1, 0.2], Y)),
        ),
        e(
            "coaxial cylinder sphere",
            (Tube(0.6, 2.0), (O, Z, X)),
            (Ball(1.0), (O, X, Y)),
        ),
        e(
            "sphere sphere",
            (Ball(1.0), (O, Z, X)),
            (Ball(0.8), ([0.7, 0.4, 0.1], X, Y)),
        ),
        e(
            "cylinders two loops",
            (Tube(0.5, 2.0), (O, Z, X)),
            (Tube(1.0, 2.0), (O, Y, X)),
        ),
        e(
            "cylinders two loops offset",
            (Tube(0.5, 2.0), ([0.3, 0.0, 0.0], Z, X)),
            (Tube(1.0, 2.0), (O, Y, X)),
        ),
        e(
            "cylinders one loop",
            (Tube(0.5, 2.0), ([0.8, 0.0, 0.0], Z, X)),
            (Tube(1.0, 2.0), (O, Y, X)),
        ),
        e(
            "cylinders oblique",
            (Tube(0.5, 3.0), (O, [0.3, 0.1, 1.0], X)),
            (Tube(1.0, 3.0), (O, Y, X)),
        ),
        e(
            "cylinders apart",
            (Tube(0.5, 2.0), ([1.6, 0.0, 0.0], Z, X)),
            (Tube(1.0, 2.0), (O, Y, X)),
        ),
        e(
            "cylinder sphere one loop",
            (Tube(0.5, 2.0), ([0.8, 0.0, 0.0], Z, X)),
            (Ball(1.0), (O, Z, X)),
        ),
        e(
            "cylinder sphere two loops",
            (Tube(0.5, 2.0), ([0.2, 0.0, 0.0], Z, X)),
            (Ball(1.0), (O, Z, X)),
        ),
        e(
            "cone sphere",
            (Funnel(0.7, half, -1.0, 1.2), ([0.2, 0.1, 0.0], Z, X)),
            (Ball(1.0), (O, X, Z)),
        ),
        e(
            "cone cylinder",
            (Funnel(0.6, 0.3, -1.5, 2.5), (O, Z, X)),
            (Tube(0.3, 3.0), ([0.0, 0.1, 0.4], X, Y)),
        ),
        e(
            "cone cone",
            (Funnel(0.5, 0.2, -2.0, 2.0), (O, Z, X)),
            (Funnel(1.2, 0.2, -2.5, 2.5), ([0.0, 0.1, 0.0], X, Y)),
        ),
        e(
            "torus sphere",
            (Ring(2.0, 0.5), (O, Z, X)),
            (Ball(1.0), ([2.1, 0.3, 0.2], Z, X)),
        ),
        // Tangencies.
        e(
            "viviani",
            (Tube(0.5, 1.5), ([0.5, 0.0, 0.0], Z, X)),
            (Ball(1.0), (O, Z, X)),
        ),
        e(
            "cylinders with a node",
            (Tube(0.5, 2.0), ([0.5, 0.0, 0.0], Z, X)),
            (Tube(1.0, 2.0), (O, Y, X)),
        ),
        e(
            "equal cylinders",
            (Tube(1.0, 2.0), (O, Z, X)),
            (Tube(1.0, 2.0), (O, Y, X)),
        ),
        e(
            "plane torus with a node",
            (Ring(2.0, 0.5), (O, Z, X)),
            (Flat(4.0), ([1.5, 0.0, 0.0], X, Y)),
        ),
        e(
            "cylinders touch outside",
            (Tube(0.5, 2.0), ([1.5, 0.0, 0.0], Z, X)),
            (Tube(1.0, 2.0), (O, Y, X)),
        ),
        e(
            "spheres touch",
            (Ball(1.0), (O, Z, X)),
            (Ball(0.5), ([0.9, 1.2, 0.0], Z, X)),
        ),
        e(
            "spheres touch at poles",
            (Ball(1.0), (O, Z, X)),
            (Ball(0.5), ([0.0, 0.0, 1.5], Z, X)),
        ),
        e(
            "plane touches sphere",
            (Ball(1.0), (O, X, Y)),
            (Flat(2.0), ([0.0, 0.0, 1.0], Z, X)),
        ),
        e(
            "plane along cylinder",
            (Tube(1.0, 1.0), (O, Z, X)),
            (Flat(2.0), ([1.0, 0.0, 0.0], X, Y)),
        ),
        e(
            "sphere in cylinder",
            (Tube(1.0, 1.5), (O, Z, X)),
            (Ball(1.0), ([0.0, 0.0, 0.1], Z, Y)),
        ),
        e(
            "torus on plane",
            (Ring(2.0, 0.5), (O, Z, X)),
            (Flat(4.0), ([0.0, 0.0, 0.5], Z, X)),
        ),
    ]
}

/// Distance from an analytic surface by its implicit form.
fn off(s: &BrepSurface, p: Point3) -> f64 {
    let split = |f: &Frame| {
        let d = p - f.origin();
        let z = d.dot(f.z());
        ((d - f.z() * z).norm(), z)
    };
    match s {
        BrepSurface::Plane(s) => split(s.frame()).1.abs(),
        BrepSurface::Cylinder(s) => (split(s.frame()).0 - s.radius()).abs(),
        BrepSurface::Cone(s) => {
            let (r, z) = split(s.frame());
            let (sin, cos) = kcore::math::sincos(s.half_angle());
            ((r - s.radius()) * cos - z * sin).abs()
        }
        BrepSurface::Sphere(s) => ((p - s.frame().origin()).norm() - s.radius()).abs(),
        BrepSurface::Torus(s) => {
            let (r, z) = split(s.frame());
            let x = r - s.major_radius();
            ((x * x + z * z).sqrt() - s.minor_radius()).abs()
        }
        _ => panic!("not analytic"),
    }
}

/// Points along a component of the unbounded surfaces.
fn along(c: &Component) -> (Vec<Point3>, bool) {
    const COUNT: usize = 48;
    let at = |i: usize, lo: f64, hi: f64| lo + (hi - lo) * (i as f64 + 0.5) / COUNT as f64;
    let turn = |f: &dyn Fn(f64) -> Point3| (0..COUNT).map(|i| f(at(i, 0.0, TAU))).collect();
    match c {
        Component::Line(l) => (
            (0..COUNT).map(|i| l.eval(at(i, -6.0, 6.0))).collect(),
            false,
        ),
        Component::Circle(c) => (turn(&|t| c.eval(t)), true),
        Component::Ellipse(c) => (turn(&|t| c.eval(t)), true),
        Component::Curve(c) => {
            let (lo, hi, closed) = match c.domain() {
                Domain::Periodic { period } => (0.0, period, true),
                Domain::Open { lo, hi } => (lo, hi, false),
            };
            ((0..COUNT).map(|i| c.eval(at(i, lo, hi))).collect(), closed)
        }
    }
}

/// Every claim about a pair of analytic surfaces against `ssi` and the
/// implicit forms.
/// A refusal is handed back.
fn agrees(entry: &Entry, m: &Motion) -> Result<(), MeetError> {
    let name = entry.name;
    let (a, p) = both(entry.a.0, entry.a.1, m);
    let (b, q) = both(entry.b.0, entry.b.1, m);
    let found = meet(&a, &b, &MeetOptions::default())?;
    let known = components(&p, &q).unwrap();
    let far = 1e-15 * m.shift.norm();
    let (mut nodes, mut isolated, mut touches) = (Vec::new(), Vec::new(), 0);
    for s in &known.singular {
        match s {
            Singular::Node { point, .. } => nodes.push(*point),
            Singular::Isolated { point } => isolated.push(*point),
            Singular::Touch { .. } => touches += 1,
        }
    }
    // Contacts, each at its place.
    assert_eq!(found.contacts.len(), nodes.len() + isolated.len(), "{name}");
    for c in &found.contacts {
        let of = match c.kind {
            ContactKind::Node => &nodes,
            ContactKind::Isolated => &isolated,
        };
        let near = of.iter().filter(|p| (c.point - **p).norm() < 1e-7);
        assert_eq!(near.count(), 1, "{name}: {c:?}");
    }
    // Curves: each on both surfaces, all of one component.
    let paths: Vec<(Vec<Point3>, bool)> = known.components.iter().map(along).collect();
    if nodes.is_empty() {
        assert_eq!(found.curves.len(), paths.len(), "{name}");
    } else {
        // Four arms at every node.
        assert_eq!(found.curves.len(), 2 * nodes.len(), "{name}");
    }
    assert_eq!(found.curves.iter().filter(|c| c.touch).count(), touches);
    let mut closed = 0;
    for c in &found.curves {
        closed += usize::from(c.ends.is_none());
        assert_eq!(c.curve.period().is_some(), c.ends.is_none(), "{name}");
        let (lo, hi) = c.curve.domain();
        for i in 0..=100 {
            let x = c.curve.eval(lo + (hi - lo) * f64::from(i) / 100.0);
            for (s, t) in [&p, &q].into_iter().zip(&c.traces) {
                assert!(t.deviation <= 1e-9 * 1.01 + 1e-8 * f64::from(u8::from(!nodes.is_empty())));
                let d = off(s, x);
                assert!(d <= t.deviation + 1e-14 + 4.0 * far, "{name}: {d:.2e}");
            }
        }
    }
    let known_closed = paths.iter().filter(|p| p.1).count();
    if nodes.is_empty() {
        assert_eq!(closed, known_closed, "{name}");
    }
    // The other way: every known point within both patches is on a curve.
    let mut used = vec![0; found.curves.len()];
    for (path, _) in &paths {
        let mut hit = Vec::new();
        for &x in path {
            let inside = [&a, &b]
                .into_iter()
                .all(|s| !invert::on_surface(s, x, 1e-8).unwrap().is_empty());
            let near = found
                .contacts
                .iter()
                .any(|c| (c.point - x).norm() < 2.0 * c.radius);
            if !inside || near {
                continue;
            }
            let on = (0..found.curves.len()).find(|&i| {
                let c = &found.curves[i];
                let reach = 1.01 * c.offset + 1e-8 + 4.0 * far;
                !invert::on_curve(&c.curve, x, reach).unwrap().is_empty()
            });
            hit.push(on.unwrap_or_else(|| panic!("{name}: {x:?} is on no curve")));
        }
        hit.sort_unstable();
        hit.dedup();
        for i in hit {
            used[i] += 1;
        }
    }
    assert!(used.iter().all(|&n| n == 1), "{name}: {used:?}");
    Ok(())
}

/// The names of the refused pairs, with the reasons.
fn refusals(m: &Motion, some: &[&str]) -> Vec<(&'static str, MeetError)> {
    catalogue()
        .iter()
        .filter(|e| some.is_empty() || some.contains(&e.name))
        .filter_map(|e| agrees(e, m).err().map(|why| (e.name, why)))
        .collect()
}

const QUICK: [&str; 6] = [
    "plane cylinder two lines",
    "plane sphere",
    "cylinders one loop",
    "plane torus with a node",
    "cylinders touch outside",
    "plane along cylinder",
];

#[test]
fn meetings_agree_with_the_analytic_answers() {
    assert_eq!(refusals(&Motion::WORLD, &QUICK), []);
}

#[test]
fn tilted_meetings_agree_with_the_analytic_answers() {
    assert_eq!(refusals(&Motion::random(3, 0.0), &QUICK[1..5]), []);
}

/// `cargo test --release -p kmodel --lib freeform::meet_tests -- --ignored every_pair`
#[test]
#[ignore = "minutes"]
fn every_pair_in_the_world_frame() {
    assert_eq!(refusals(&Motion::WORLD, &[]), []);
}

/// Two pairs with a contact or a node about the poles of a ball are
/// undecided in this placement, though not in the world frame.
#[test]
#[ignore = "minutes"]
fn every_pair_tilted() {
    let refused = refusals(&Motion::random(3, 0.0), &[]);
    println!("INFO {refused:?}");
    for (name, why) in refused {
        assert!(
            ["viviani", "spheres touch at poles"].contains(&name),
            "{name}"
        );
        assert!(matches!(why, MeetError::Ambiguous { .. }), "{why:?}");
    }
}

/// A plane through the rim of a dome that closes in a pole on the other
/// side: an arc of a known circle, ending on the rim twice.
#[test]
fn an_arc_on_a_dome_ends_on_the_rim_opposite_its_pole() {
    for m in [Motion::WORLD, Motion::random(3, 0.0)] {
        let f = m.frame((O, Z, X));
        let (o, x, z) = (f.origin(), f.x(), f.z());
        let half = make::conic(o, x * 2.0, z * 2.0, (0.0, 0.5 * PI)).unwrap();
        let dome = make::revolution(&half, o, z, (0.0, TAU), 1e-9).unwrap();
        assert!(dome.poles(1)[0].is_none() && dome.poles(1)[1].is_some());
        // x·0.6 + z·0.8 = 0.3 on the ball of radius 2, above z = 0.
        let (flat, _) = both(
            Shape::Flat(3.0),
            ([0.18, 0.0, 0.24], [0.6, 0.0, 0.8], Y),
            &m,
        );
        let centre = o + x * 0.18 + z * 0.24;
        let radius = (4.0_f64 - 0.09).sqrt();
        let cos = -0.4 / radius;
        let length = 2.0 * radius * kcore::math::atan2((1.0 - cos * cos).sqrt(), cos);
        let new = meet(&dome, &flat, &MeetOptions::default()).unwrap();
        assert_eq!((new.curves.len(), new.contacts.len()), (1, 0));
        let ends = new.curves[0].ends.unwrap();
        for end in ends {
            assert_eq!(
                end,
                MeetEnd::Border {
                    surface: 0,
                    axis: 1,
                    high: false
                }
            );
        }
        {
            let curve = &new.curves[0].curve;
            let (a, b) = curve.domain();
            assert!((b - a - length).abs() < 1e-7);
            for i in 0..=200 {
                let p = curve.eval(a + (b - a) * f64::from(i) / 200.0);
                assert!(((p - centre).norm() - radius).abs() < 3e-9);
                assert!((p - centre).dot(x * 0.6 + z * 0.8).abs() < 2e-9);
                assert!((p - o).dot(z) > -2e-9);
            }
            for t in [a, b] {
                assert!((curve.eval(t) - o).dot(z).abs() < 1e-9);
            }
        }
    }
}

/// Rational splines with smooth joints cannot be built much farther out:
/// `SplineCurve::new` reads their joints as creases. The polynomial pairs in
/// `meet_free_tests` go to `1e4`.
#[test]
#[ignore = "minutes"]
fn every_pair_far_from_the_origin() {
    let refused = refusals(&Motion::random(3, 100.0), &[]);
    println!("INFO {refused:?}");
    // The seam of a closed carrier with short segments is read as a crease
    // there too; the rest are the pairs refused near the origin.
    for (name, why) in refused {
        let crease = matches!(why, MeetError::Carrier(FreeformError::Crease { .. }));
        let pole = ["viviani", "spheres touch at poles"].contains(&name)
            && matches!(why, MeetError::Ambiguous { .. });
        assert!(crease || pole, "{name}: {why:?}");
    }
}

/// Closed curves, contacts, or the undecided answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Count {
    Loops(usize),
    Touch,
    Node,
    Unsure,
}

fn count(a: (Shape, Place), b: (Shape, Place), m: &Motion) -> Count {
    let pair = [a, b].map(|(s, p)| both(s, p, m).0);
    match meet(&pair[0], &pair[1], &MeetOptions::default()) {
        Err(MeetError::Ambiguous { .. } | MeetError::Carrier(FreeformError::Ambiguous { .. })) => {
            Count::Unsure
        }
        Err(e) => panic!("{e:?}"),
        Ok(found) => match &found.contacts[..] {
            [] => {
                assert!(found.curves.iter().all(|c| c.ends.is_none() && !c.touch));
                Count::Loops(found.curves.len())
            }
            [c] if c.kind == ContactKind::Isolated && found.curves.is_empty() => Count::Touch,
            [c] if c.kind == ContactKind::Node && found.curves.len() == 2 => Count::Node,
            _ => panic!("{found:?}"),
        },
    }
}

/// A plane at height `1 + g` over the unit ball: the loop shrinks and
/// vanishes at `g = 0`.
fn vanishing(g: f64, m: &Motion) -> Count {
    let (sin, cos) = (0.6, 0.8);
    let n = [sin, 0.0, cos];
    let h = 1.0 + g;
    count(
        (Shape::Ball(1.0), (O, Z, X)),
        (Shape::Flat(2.0), ([sin * h, 0.0, cos * h], n, Y)),
        m,
    )
}

/// A plane past the inner equator of a torus: two loops merge at `g = 0`.
fn merging(g: f64, m: &Motion) -> Count {
    count(
        (Shape::Ring(2.0, 0.5), (O, Z, X)),
        (Shape::Flat(4.0), ([1.5 + g, 0.0, 0.0], X, Y)),
        m,
    )
}

#[test]
fn a_loop_shrinks_to_a_point_and_vanishes() {
    let m = Motion::WORLD;
    for (g, expected) in [
        (-1.05e-7, Count::Loops(1)),
        (-3e-8, Count::Unsure),
        (0.0, Count::Touch),
        (1.05e-7, Count::Loops(0)),
    ] {
        assert_eq!(vanishing(g, &m), expected, "{g:e}");
    }
}

fn step(family: fn(f64, &Motion) -> Count, g: f64, m: &Motion) -> Count {
    let start = busy();
    let found = family(g, m);
    println!("INFO {g:e}: {found:?} {:.0} ms", busy() - start);
    found
}

/// The gap at the change is `g` itself. A shrinking loop is a contact up to
/// `1e-8`, undecided from there to `1e-7`, and beyond that the count is
/// right.
/// `cargo test --release -p kmodel --lib freeform::meet_tests -- --ignored band`
#[test]
#[ignore = "minutes"]
fn a_vanishing_loop_is_undecided_in_the_guard_band_only() {
    for m in [Motion::WORLD, Motion::random(3, 0.0)] {
        for (size, inside, outside) in [
            (1e-2, Count::Loops(1), Count::Loops(0)),
            (1e-5, Count::Loops(1), Count::Loops(0)),
            (1.05e-7, Count::Loops(1), Count::Loops(0)),
            (9e-8, Count::Unsure, Count::Unsure),
            (1.1e-8, Count::Unsure, Count::Unsure),
            (9e-9, Count::Touch, Count::Touch),
            (0.0, Count::Touch, Count::Touch),
        ] {
            assert_eq!(step(vanishing, -size, &m), inside, "-{size:e}");
            assert_eq!(step(vanishing, size, &m), outside, "{size:e}");
        }
    }
}

/// Merging loops: a node at the change, the right count from `1e-5` on, and
/// between them the right answer or none.
#[test]
#[ignore = "minutes"]
fn merging_loops_are_right_or_undecided_in_the_band() {
    for m in [Motion::WORLD, Motion::random(3, 0.0)] {
        assert_eq!(step(merging, 0.0, &m), Count::Node);
        for (sign, right) in [(-1.0, Count::Loops(2)), (1.0, Count::Loops(1))] {
            for size in [1e-2, 1e-3, 1e-4, 1e-5] {
                assert_eq!(step(merging, sign * size, &m), right, "{size:e}");
            }
            for size in [1e-6, 2e-7, 1.05e-7] {
                let found = step(merging, sign * size, &m);
                assert!(
                    found == right || found == Count::Unsure,
                    "{size:e}: {found:?}"
                );
            }
            for size in [9e-8, 1.1e-8] {
                assert_eq!(step(merging, sign * size, &m), Count::Unsure, "{size:e}");
            }
            let found = step(merging, sign * 9e-9, &m);
            assert!(found == Count::Node || found == Count::Unsure, "{found:?}");
        }
    }
}

#[test]
fn overlaps_and_budgets_are_typed() {
    let m = Motion::random(5, 0.0);
    let options = MeetOptions::default();
    // One cylinder twice, turned and shifted along its axis.
    let (a, _) = both(Shape::Tube(1.0, 1.0), (O, Z, X), &m);
    let (b, _) = both(
        Shape::Tube(1.0, 1.0),
        ([0.0, 0.0, 0.7], Z, [0.6, 0.8, 0.0]),
        &m,
    );
    let refused = meet(&a, &b, &options);
    assert!(
        matches!(refused, Err(MeetError::Overlap { .. })),
        "{refused:?}"
    );
    // Parallel planes as near as the outer bound, and beyond it.
    for (gap, apart) in [(5e-8, false), (2e-7, true)] {
        let [p, q] = [0.0, gap].map(|z| both(Shape::Flat(1.0), ([0.0, 0.0, z], Z, X), &m).0);
        match meet(&p, &q, &options) {
            Ok(found) => assert!(apart && found.curves.is_empty() && found.contacts.is_empty()),
            Err(e) => assert!(
                !apart && matches!(e, MeetError::Overlap { .. } | MeetError::Ambiguous { .. }),
                "{e:?}"
            ),
        }
    }
    let (ball, _) = both(Shape::Ball(1.0), ([0.9, 0.2, 0.1], Z, X), &m);
    let few = MeetOptions {
        pairs: 40,
        ..options
    };
    assert!(matches!(meet(&a, &ball, &few), Err(MeetError::Limit(_))));
    let few = MeetOptions {
        tubes: 2,
        ..options
    };
    assert!(matches!(meet(&a, &ball, &few), Err(MeetError::Limit(_))));
    let loose = MeetOptions {
        tolerance: 1e-3,
        ..options
    };
    assert_eq!(
        meet(&a, &ball, &loose),
        Err(MeetError::Invalid("tolerance"))
    );
}

/// The same input gives the same bits; the other order the same curves.
#[test]
fn answers_are_deterministic_and_symmetric() {
    let m = Motion::random(7, 0.0);
    let (a, _) = both(Shape::Tube(0.5, 1.0), ([0.8, 0.0, 0.0], Z, X), &m);
    let (b, _) = both(Shape::Flat(2.0), (O, [0.3, 0.2, 1.0], X), &m);
    let options = MeetOptions::default();
    let first = meet(&a, &b, &options).unwrap();
    assert_eq!(first, meet(&a, &b, &options).unwrap());
    let other = meet(&b, &a, &options).unwrap();
    assert_eq!((first.curves.len(), other.curves.len()), (1, 1));
    let l = [&first, &other].map(|f| f.curves[0].curve.domain().1);
    assert!((l[0] - l[1]).abs() < 1e-7, "{l:?}");
}
