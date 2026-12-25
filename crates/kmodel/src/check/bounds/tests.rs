//! The bounds on incident and displaced carriers of every class, over sizes,
//! aspect ratios and placements.

use super::*;
use crate::boolean::tests::fixtures::Lcg;
use crate::check::edge_on_surface;
use kgeom::curve::{Circle, Ellipse, Line};

fn tilted() -> Frame {
    Frame::new(
        Point3::new(0.3, -1.2, 2.5),
        Vec3::new(0.2, -0.7, 0.4),
        Vec3::new(1.0, 0.3, -0.1),
    )
    .unwrap()
}

fn ring(curve: BrepCurve) -> Carrier {
    Carrier::of(&curve, None).unwrap()
}

#[test]
fn incident_carriers_bound_at_rounding_level_and_offsets_are_measured() {
    let frame = tilted();
    let (r, big) = (0.75, 3.0);
    // Torus parallel at v = 0.6 and meridian circle at u = 0.4.
    let torus = BrepSurface::Torus(Torus::new(frame, big, r).unwrap());
    let (sv, cv) = sincos(0.6);
    let parallel_frame = frame.with_origin(frame.point_at(0.0, 0.0, r * sv));
    let parallel = Circle::new(parallel_frame, big + r * cv).unwrap();
    let (su, cu) = sincos(0.4);
    let radial = frame.x() * cu + frame.y() * su;
    let tangent = frame.y() * cu - frame.x() * su;
    let meridian_frame = Frame::new(frame.origin() + radial * big, tangent, radial).unwrap();
    let meridian = Circle::new(meridian_frame, r).unwrap();
    for circle in [parallel, meridian] {
        let bound = distance_bound(&ring(BrepCurve::Circle(circle)), &torus).unwrap();
        assert!(bound < 1.0e-12, "{bound}");
    }
    let lifted = Circle::new(
        parallel_frame.with_origin(parallel_frame.point_at(0.0, 0.0, 1.0e-6)),
        big + r * cv,
    )
    .unwrap();
    let off = distance_bound(&ring(BrepCurve::Circle(lifted)), &torus).unwrap();
    assert!(off > 1.0e-7 && off < 1.0e-4, "{off}");

    // A plane section of a sphere, a cone ruling and parallel, and an
    // oblique ellipse on a cylinder and its plane.
    let sphere = BrepSurface::Sphere(Sphere::new(frame, 2.0).unwrap());
    let section = Circle::new(frame.with_origin(frame.point_at(0.0, 0.0, 1.2)), 1.6).unwrap();
    assert!(distance_bound(&ring(BrepCurve::Circle(section)), &sphere).unwrap() < 1.0e-12);
    let cone = Cone::new(frame, 1.0, 0.5).unwrap();
    let (sa, ca) = sincos(0.5);
    let ruling_dir = frame.x() * sa + frame.z() * ca;
    let ruling = Line::new(frame.point_at(1.0, 0.0, 0.0), ruling_dir).unwrap();
    let carrier = Carrier::of(&BrepCurve::Line(ruling), Some((0.0, 2.0))).unwrap();
    assert!(distance_bound(&carrier, &BrepSurface::Cone(cone)).unwrap() < 1.0e-12);
    let rim = Circle::new(frame.with_origin(frame.point_at(0.0, 0.0, ca)), 1.0 + sa).unwrap();
    assert!(
        distance_bound(&ring(BrepCurve::Circle(rim)), &BrepSurface::Cone(cone)).unwrap() < 1.0e-12
    );
    let (sin, cos_t) = (0.6, 0.8);
    let top = Frame::new(
        frame.point_at(0.0, 0.0, 4.0),
        frame.z() * cos_t - frame.x() * sin,
        frame.x() * cos_t + frame.z() * sin,
    )
    .unwrap();
    let ellipse = BrepCurve::Ellipse(Ellipse::new(top, 2.5, 2.0).unwrap());
    let cylinder = BrepSurface::Cylinder(Cylinder::new(frame, 2.0).unwrap());
    assert!(distance_bound(&ring(ellipse), &cylinder).unwrap() < 1.0e-12);
    assert!(
        distance_bound(&ring(ellipse), &BrepSurface::Plane(Plane::new(top))).unwrap() < 1.0e-12
    );
    let stretched = BrepCurve::Ellipse(Ellipse::new(top, 2.5 + 1.0e-6, 2.0).unwrap());
    let off = distance_bound(&ring(stretched), &cylinder).unwrap();
    assert!(off > 1.0e-7, "{off}");
}

/// A plane nearly parallel to a cylinder's axis cuts it in an ellipse
/// hundreds of radii long. The bound on a short arc far out along it
/// stays at rounding level (it grew with the square of the reach when
/// the radial distance was a difference of squares), and an ellipse
/// that is really off the cylinder is still measured.
#[test]
fn a_long_ellipse_on_a_cylinder_is_bounded_along_its_whole_reach() {
    let frame = tilted();
    let radius = 0.7;
    let cylinder = BrepSurface::Cylinder(Cylinder::new(frame, radius).unwrap());
    for slope in [1.0e-1, 1.0e-2, 1.0e-3] {
        // Major axis `radius (x + z / slope)`, minor axis `radius y`.
        let major = frame.x() + frame.z() * (1.0 / slope);
        let section = Frame::new(frame.origin(), major.cross(frame.y()), major).unwrap();
        let reach = radius * major.norm();
        let ellipse = Ellipse::new(section, reach, radius).unwrap();
        for range in [(0.0, 3.0e-4), (1.3392, 1.3396), (2.65, 2.72), (0.0, 6.0)] {
            let carrier = Carrier::of(&BrepCurve::Ellipse(ellipse), Some(range)).unwrap();
            let bound = distance_bound(&carrier, &cylinder).unwrap();
            assert!(bound < 1.0e-10 * reach, "{slope} {range:?}: {bound}");
        }
        let wide = Ellipse::new(section, reach, radius + 1.0e-6).unwrap();
        let carrier = Carrier::of(&BrepCurve::Ellipse(wide), Some((1.3, 1.4))).unwrap();
        let off = distance_bound(&carrier, &cylinder).unwrap();
        assert!(off > 5.0e-7 && off < 1.0e-5, "{slope}: {off}");
    }
}

#[test]
fn apex_distance_and_vertex_bounds_are_certified() {
    let frame = tilted();
    let (apex, _) = cone_apex(&frame, 1.0, 0.5).unwrap();
    let cone = Cone::new(frame, 1.0, 0.5).unwrap();
    assert!((apex - cone.apex()).norm() < 1.0e-12);
    let circle = Circle::new(frame, 1.0).unwrap();
    let reach = least_distance(&ring(BrepCurve::Circle(circle)), apex).unwrap();
    let exact_reach = (apex - frame.point_at(1.0, 0.0, 0.0)).norm();
    assert!(
        reach <= exact_reach && reach > 0.99 * exact_reach,
        "{reach}"
    );
    let point = circle.frame().point_at(0.0, 1.0, 0.0);
    let bound = vertex_bound(
        &ring(BrepCurve::Circle(circle)),
        core::f64::consts::FRAC_PI_2,
        point,
    )
    .unwrap();
    assert!(bound < 1.0e-14, "{bound}");
    assert!(cos_range(0.1, 0.2).unwrap().contains(cos(0.15)));
    assert!(sin_range(3.0, 3.5).unwrap().contains(sin(3.25)));
    assert_eq!(sin_range(1.0, 2.0).unwrap().hi(), 1.0);
}

/// `major cos t + minor sin t` about the origin of `frame`, which gives the
/// plane by its x and z axes; the semi-axes may come in either order.
fn section(origin: Point3, along: Vec3, across: Vec3, a: f64, b: f64) -> BrepCurve {
    let (x, y, major, minor) = if a >= b {
        (along, across, a, b)
    } else {
        (across, along, b, a)
    };
    let frame = Frame::new(origin, x.cross(y), x).unwrap();
    BrepCurve::Ellipse(Ellipse::new(frame, major, minor).unwrap())
}

type Incident = (String, BrepCurve, Option<(f64, f64)>, BrepSurface);

/// Curves on every carrier class of size `s` in `frame`, by closed forms:
/// the longest are 10⁴ times longer than the surface is wide.
fn incident(frame: &Frame, s: f64) -> Vec<Incident> {
    let mut out: Vec<Incident> = Vec::new();
    let mut put = |name: String, curve, range, surface| out.push((name, curve, range, surface));
    let at = |x: f64, y: f64, z: f64| frame.point_at(x, y, z);
    let (x, y, z) = (frame.x(), frame.y(), frame.z());
    let whole = None;

    let plane = BrepSurface::Plane(Plane::new(*frame));
    let (sin, cos) = sincos(0.7);
    let slanted = Line::new(at(s, -s, 0.0), x * cos + y * sin).unwrap();
    put(
        "line".into(),
        BrepCurve::Line(slanted),
        Some((-s, 2.0 * s)),
        plane,
    );
    let round = Circle::new(frame.with_origin(at(-s, s, 0.0)), s).unwrap();
    put("circle".into(), BrepCurve::Circle(round), whole, plane);
    for thin in [0.5, 1e-2, 1e-4] {
        let ellipse = section(
            at(s, 0.0, 0.0),
            x * cos + y * sin,
            y * cos - x * sin,
            s,
            thin * s,
        );
        put(format!("ellipse {thin}"), ellipse, whole, plane);
    }

    // Rulings and plane sections `z = x / slope` of cylinders.
    for thin in [1.0, 1e-2, 1e-4] {
        let r = s * thin;
        let cylinder = BrepSurface::Cylinder(Cylinder::new(*frame, r).unwrap());
        let ruling = Line::new(frame.point_at(r * cos, r * sin, -s), z).unwrap();
        put(
            format!("ruling {thin}"),
            BrepCurve::Line(ruling),
            Some((0.0, 3.0 * s)),
            cylinder,
        );
        let rim = Circle::new(frame.with_origin(at(0.0, 0.0, s)), r).unwrap();
        put(
            format!("rim {thin}"),
            BrepCurve::Circle(rim),
            whole,
            cylinder,
        );
        let long = x * thin + z;
        let ellipse = section(at(0.0, 0.0, s), long, y, s * long.norm(), r);
        for range in [whole, Some((0.3, 0.301)), Some((1.5, 4.0))] {
            put(format!("cut {thin} {range:?}"), ellipse, range, cylinder);
        }
    }

    // Cones `ρ = k ζ`, `ζ` the height over the apex, cut by the planes
    // through the points `ζ₁` on one side and `ζ₂` on the other: semi-axes
    // half their distance and `√(ρ₁ ρ₂)`.
    for angle in [1e-3, 0.1, 0.8, 1.5] {
        let (sin, cos) = sincos(angle);
        let k = sin / cos;
        let base = 0.5 * s;
        let cone = BrepSurface::Cone(Cone::new(*frame, k * base, angle).unwrap());
        let on = |side: f64, height: f64| at(side * k * height, 0.0, height - base);
        for near in [0.9, 1e-2, 1e-3] {
            let ruling = Line::new(on(1.0, near * s), x * sin + z * cos).unwrap();
            let range = Some((0.0, s / cos));
            put(
                format!("ruling {angle} {near}"),
                BrepCurve::Line(ruling),
                range,
                cone,
            );
            let rim = Circle::new(
                frame.with_origin(at(0.0, 0.0, near * s - base)),
                k * near * s,
            );
            put(
                format!("rim {angle} {near}"),
                BrepCurve::Circle(rim.unwrap()),
                whole,
                cone,
            );
            let (p, q) = (on(-1.0, near * s), on(1.0, s));
            let (a, b) = (0.5 * (q - p).norm(), k * s * near.sqrt());
            let ellipse = section(p + (q - p) * 0.5, (q - p).normalized().unwrap(), y, a, b);
            for range in [whole, Some((3.0, 3.3)), Some((0.0, 1e-3))] {
                put(
                    format!("cut {angle} {near} {range:?}"),
                    ellipse,
                    range,
                    cone,
                );
            }
        }
    }

    let ball = BrepSurface::Sphere(Sphere::new(*frame, s).unwrap());
    for angle in [1e-3, 0.4, core::f64::consts::FRAC_PI_2] {
        let (sin, cos) = sincos(angle);
        let axis = x * 0.6 + z * 0.8;
        let circle = Frame::new(frame.origin() + axis * (s * cos), axis, y).unwrap();
        let circle = BrepCurve::Circle(Circle::new(circle, s * sin).unwrap());
        put(format!("cap {angle}"), circle, whole, ball);
    }

    // Parallels, meridians and the circles in bitangent planes.
    for thin in [0.9, 1e-2, 1e-4] {
        let r = s * thin;
        let torus = BrepSurface::Torus(Torus::new(*frame, s, r).unwrap());
        let level = frame.with_origin(at(0.0, 0.0, r * sin));
        let parallel = BrepCurve::Circle(Circle::new(level, s + r * cos).unwrap());
        put(format!("parallel {thin}"), parallel, whole, torus);
        let meridian = Frame::new(at(s, 0.0, 0.0), -y, x).unwrap();
        let meridian = BrepCurve::Circle(Circle::new(meridian, r).unwrap());
        put(format!("meridian {thin}"), meridian, whole, torus);
        let lean = (1.0 - thin * thin).sqrt();
        let oblique = Frame::new(at(r, 0.0, 0.0), z * lean - y * thin, x).unwrap();
        let oblique = BrepCurve::Circle(Circle::new(oblique, s).unwrap());
        put(format!("bitangent {thin}"), oblique, whole, torus);
    }
    out
}

fn displaced(curve: &BrepCurve, by: Vec3) -> BrepCurve {
    let moved = |frame: &Frame| frame.with_origin(frame.origin() + by);
    match curve {
        BrepCurve::Line(c) => BrepCurve::Line(Line::new(c.origin() + by, c.dir()).unwrap()),
        BrepCurve::Circle(c) => {
            BrepCurve::Circle(Circle::new(moved(c.frame()), c.radius()).unwrap())
        }
        BrepCurve::Ellipse(c) => BrepCurve::Ellipse(
            Ellipse::new(moved(c.frame()), c.major_radius(), c.minor_radius()).unwrap(),
        ),
        BrepCurve::Intersection(_) | BrepCurve::Spline(_) => unreachable!(),
    }
}

/// Every incident pair is accepted at the kernel's tolerance at every size
/// and placement, and refused once moved off by three tolerances. A move of
/// a third of the tolerance is still accepted where coordinates are small
/// enough for their rounding not to matter.
#[test]
fn incidence_is_decided_at_every_size_aspect_and_placement() {
    let tolerance = 1.0e-8;
    let world = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    let tilt = (Vec3::new(0.36, 0.48, 0.8), Vec3::new(0.8, -0.6, 0.0));
    let direction = Vec3::new(0.61, -0.52, 0.6);
    let mut faults = Vec::new();
    for ((z, x), far, sizes) in [
        (world, 0.0, &[1.0e-3, 1.0, 1.0e4][..]),
        (tilt, 1.0e2, &[1.0e-1, 1.0e2]),
        (tilt, 1.0e5, &[1.0e-3, 1.0, 1.0e2, 1.0e4]),
    ] {
        let frame = Frame::new(direction * far, z, x).unwrap();
        for &size in sizes {
            for (name, curve, range, surface) in incident(&frame, size) {
                let mut expect = |curve: &BrepCurve, want: bool, what: &str| {
                    let got = edge_on_surface(curve, range, &surface, tolerance);
                    if got != want {
                        let bound = distance_bound(&Carrier::of(curve, range).unwrap(), &surface);
                        faults.push(format!("{far} {size} {name}, {what}: {bound:?}"));
                    }
                };
                expect(&curve, true, "on");
                // Straight off the surface at the middle of the span.
                let (lo, hi) = range.unwrap_or((0.0, 1.0));
                let p = curve.eval(0.5 * (lo + hi));
                let normal = crate::ssi::fiber::Quad::of(&surface).normal(p.to_array());
                let normal = normal.unwrap();
                expect(&displaced(&curve, normal * 3.0e-8), false, "off");
                if far + size <= 1.0e3 {
                    expect(&displaced(&curve, normal * 3.0e-9), true, "near");
                }
            }
        }
    }
    assert!(
        faults.is_empty(),
        "{} faults: {:#?}",
        faults.len(),
        &faults[..faults.len().min(60)]
    );
}

/// The expanded bound of random carriers against every surface class, as
/// one hash of the bits of all results.
fn fingerprint(bound: impl Fn(&BrepCurve, Option<(f64, f64)>, &BrepSurface) -> Option<f64>) -> u64 {
    let mut random = Lcg(5);
    let mut within = |lo: f64, hi: f64| lo + (hi - lo) * random.next();
    let mut hash = 0xcbf2_9ce4_8422_2325_u64;
    for _ in 0..60 {
        let mut vector = |s: f64| Vec3::new(within(-s, s), within(-s, s), within(-s, s));
        let f = Frame::new(vector(3.0), vector(1.0), vector(1.0)).unwrap();
        let free = Frame::new(vector(3.0), vector(1.0), vector(1.0)).unwrap();
        let coaxial = f.with_origin(f.point_at(0.0, 0.0, within(-1.0, 1.0)));
        let g = if within(0.0, 1.0) < 0.5 {
            coaxial
        } else {
            free
        };
        let a = within(0.1, 3.0);
        let curves = [
            BrepCurve::Line(Line::new(g.origin(), g.x()).unwrap()),
            BrepCurve::Line(Line::new(g.point_at(a, 0.0, 0.0), g.z()).unwrap()),
            BrepCurve::Circle(Circle::new(g, a).unwrap()),
            BrepCurve::Ellipse(Ellipse::new(g, a, a * within(0.01, 1.0)).unwrap()),
        ];
        let surfaces = [
            BrepSurface::Plane(Plane::new(f)),
            BrepSurface::Cylinder(Cylinder::new(f, a).unwrap()),
            BrepSurface::Sphere(Sphere::new(f, a).unwrap()),
            BrepSurface::Cone(Cone::new(f, a, within(0.05, 1.5)).unwrap()),
            BrepSurface::Torus(Torus::new(f, a * within(1.1, 5.0), a).unwrap()),
        ];
        let lo = within(-3.0, 3.0);
        let range = Some((lo, lo + within(0.0, 3.0)));
        for curve in &curves {
            for surface in &surfaces {
                for range in [range, None] {
                    if range.is_none() && matches!(curve, BrepCurve::Line(_)) {
                        continue;
                    }
                    let bits = bound(curve, range, surface).unwrap_or(-1.0).to_bits();
                    for byte in bits.to_le_bytes() {
                        hash = (hash ^ u64::from(byte)).wrapping_mul(0x100_0000_01b3);
                    }
                }
            }
        }
    }
    hash
}

/// The value was recorded from the arithmetic that held its coefficients on
/// the stack, before they moved to the heap: not a bit changed.
#[test]
fn the_expanded_bound_keeps_its_bits() {
    let found = fingerprint(|curve, range, surface| {
        expanded_bound(&Carrier::of(curve, range).unwrap(), surface)
    });
    assert_eq!(found, 0xabaf_47ee_a3ea_4ba8, "{found:x}");
}

/// Stack of a thread that bounds one pair. An overflow aborts the process
/// under the name of the case. The single frame of `distance_bound` was
/// 43 KiB in debug builds; the whole chain, the thread's own needs included,
/// now takes 28 KiB.
const STACK: usize = 40 * 1024;

#[test]
fn bounds_fit_a_small_stack() {
    let frame = tilted();
    // Every surface class with a line or conic whose bound needs the
    // enclosures after the expansion, and one off its surface.
    for (name, curve, range, surface) in incident(&frame, 1.0e2) {
        std::thread::Builder::new()
            .name(name)
            .stack_size(STACK)
            .spawn(move || {
                let carrier = Carrier::of(&curve, range).unwrap();
                let _ = expanded_bound(&carrier, &surface);
                assert!(enclosed_bound(&carrier, &surface).is_some_and(|bound| bound <= 1.0e-8));
                assert!(distance_bound(&carrier, &surface).is_some_and(|bound| bound <= 1.0e-8));
            })
            .unwrap()
            .join()
            .unwrap();
    }
}

/// An oblique section of a cone, 24 times longer than wide, as a random
/// Boolean chain produced it: the difference of squares of the axial and
/// radial distances lost what the tolerance needs along its reach.
#[test]
fn a_long_ellipse_on_a_cone_is_on_it() {
    let (a, b) = (138.9, 5.75);
    let angle = 0.35_f64;
    let (sin, cos) = sincos(angle);
    let k = sin / cos;
    // Vertices at heights `h₁ ≤ h₂` over the apex: `k² h₁ h₂ = b²` and
    // `(h₂ − h₁)² + k² (h₂ + h₁)² = 4 a²`.
    let product = b * b / (k * k);
    let sum = ((4.0 * a * a + 4.0 * product) / (1.0 + k * k)).sqrt();
    let gap = (sum * sum - 4.0 * product).sqrt();
    let (low, high) = (0.5 * (sum - gap), 0.5 * (sum + gap));
    for frame in [Frame::world(), tilted()] {
        // A narrow face far below the ellipse's far end.
        let radius = 2.0 * k * low;
        let cone = BrepSurface::Cone(Cone::new(frame, radius, angle).unwrap());
        let apex = -radius / k;
        let on = |side: f64, h: f64| frame.point_at(side * k * h, 0.0, apex + h);
        let (p, q) = (on(-1.0, low), on(1.0, high));
        let along = (q - p).normalized().unwrap();
        let ellipse = |b: f64| section(p + (q - p) * 0.5, along, frame.y(), a, b);
        for range in [None, Some((3.0, 3.3)), Some((1.2, 1.9))] {
            assert!(edge_on_surface(&ellipse(b), range, &cone, 1.0e-8));
            assert!(!edge_on_surface(&ellipse(b + 1.0e-6), range, &cone, 1.0e-8));
        }
    }
}
