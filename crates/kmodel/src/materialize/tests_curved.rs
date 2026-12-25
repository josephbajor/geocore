//! Cones, spheres, tori, and ellipses: hand-built solids against closed
//! forms.
//!
//! Every solid is lowered, Fast-checked, Full-committed (Indeterminate
//! admitted), tessellated watertight at two chord tolerances with the
//! faceted volume within `chord · curved area` of the closed form (an
//! inscribed facet deviates from its surface by at most the chord
//! tolerance, so the volume error is bounded by that sag swept over the
//! curved area), extracted back with the same counts and vertex positions,
//! and lowered again from the extraction.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use kcore::tolerance::Tolerances;
use kgeom::curve::{Circle, Ellipse, Line};
use kgeom::frame::Frame;
use kgeom::surface::{Cone, Cylinder, Plane, Sphere, Torus};
use kgeom::vec::{Point3, Vec3};
use ktopo::check::{CheckLevel, CheckOutcome, check_body_report};
use ktopo::entity::Sense::{Forward, Reversed};
use ktopo::store::Store;
use ktopo::transaction::FullCommitRequirement;

use super::tests::{counts, mesh, solid_counts};
use super::tests_winding::Form;
use super::{LoweringTier, materialize_with_report};
use crate::brep::{Brep, BrepCurve, BrepSurface, CurveIx, EdgeIx, VertexIx};
use crate::extract::extract_solid;

/// What the oracle measured.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Outcome {
    pub(super) tier: LoweringTier,
    pub(super) full: CheckOutcome,
}

fn sorted_points(brep: &Brep) -> Vec<[f64; 3]> {
    let mut points: Vec<[f64; 3]> = brep.vertices.iter().map(|v| v.point.to_array()).collect();
    points.sort_by(|a, b| a.partial_cmp(b).unwrap());
    points
}

fn surface_classes(brep: &Brep) -> [usize; 5] {
    let mut tally = [0; 5];
    for face in &brep.faces {
        let class = match brep.surfaces[face.surface.0] {
            BrepSurface::Plane(_) => 0,
            BrepSurface::Cylinder(_) => 1,
            BrepSurface::Cone(_) => 2,
            BrepSurface::Sphere(_) => 3,
            BrepSurface::Torus(_) => 4,
            BrepSurface::Spline(_) => panic!("no such fixture"),
        };
        tally[class] += 1;
    }
    tally
}

/// The battery described in the module docs; `area` bounds the curved area.
pub(super) fn oracle(brep: &Brep, volume: f64, area: f64) -> Outcome {
    oracle_at(brep, volume, area, [2.0e-2, 5.0e-3])
}

/// [`oracle`] at chosen coarse and fine chord tolerances.
pub(super) fn oracle_at(brep: &Brep, volume: f64, area: f64, chords: [f64; 2]) -> Outcome {
    let mut store = Store::new();
    let mut transaction = store.transaction().unwrap();
    let lowered = materialize_with_report(&mut transaction, brep, Tolerances::default())
        .unwrap_or_else(|error| panic!("materialize refused: {error:?}"));
    let body = lowered[0].body;
    let fast = check_body_report(transaction.store(), body, CheckLevel::Fast).unwrap();
    assert!(fast.faults.is_empty(), "Fast faults: {:?}", fast.faults);
    let decision = transaction
        .commit_full(&[body], FullCommitRequirement::AllowIndeterminate)
        .unwrap();
    assert!(
        decision.is_committed(),
        "Full commit rejected: {decision:?}"
    );
    let full = decision
        .checks()
        .iter()
        .find(|check| check.body() == body)
        .map_or(CheckOutcome::Valid, |check| check.report().outcome());
    assert_eq!(counts(&store, body), solid_counts(brep, 0));
    let mut errors = Vec::new();
    for chord in chords {
        let mesh = mesh(&store, body, chord);
        let problems = ktopo::btess::check_watertight(&mesh);
        assert!(problems.is_empty(), "mesh not watertight: {problems:?}");
        let error = (ktopo::btess::signed_volume(&mesh) - volume).abs();
        let bound = chord * area + 1.0e-9 * volume.abs().max(1.0);
        assert!(
            error <= bound,
            "volume error {error} > {bound} at chord {chord}"
        );
        errors.push(error);
    }
    assert!(errors[1] <= errors[0] + 1.0e-9 * volume.abs().max(1.0));
    let again = extract_solid(&store, body).unwrap_or_else(|e| panic!("extract: {e:?}"));
    assert_eq!(solid_counts(&again, 0), solid_counts(brep, 0));
    assert_eq!(surface_classes(&again), surface_classes(brep));
    let (a, b) = (sorted_points(&again), sorted_points(brep));
    for (p, q) in a.iter().zip(&b) {
        let distance = (0..3).map(|k| (p[k] - q[k]).abs()).fold(0.0, f64::max);
        assert!(distance <= 1.0e-12 * (1.0 + q.iter().map(|c| c.abs()).fold(0.0, f64::max)));
    }
    let mut copy_store = Store::new();
    let mut copy = copy_store.transaction().unwrap();
    let relowered = materialize_with_report(&mut copy, &again, Tolerances::default())
        .unwrap_or_else(|error| panic!("re-materialize refused: {error:?}"));
    let report = check_body_report(copy.store(), relowered[0].body, CheckLevel::Fast).unwrap();
    assert!(
        report.faults.is_empty(),
        "re-lowered Fast faults: {:?}",
        report.faults
    );
    Outcome {
        tier: lowered[0].tier,
        full,
    }
}

pub(super) fn tilted() -> Frame {
    Frame::new(
        Point3::new(0.3, -1.2, 2.5),
        Vec3::new(0.36, 0.48, 0.8),
        Vec3::new(0.8, -0.6, 0.0),
    )
    .unwrap()
}

pub(super) fn frames() -> [Frame; 2] {
    [Frame::world(), tilted()]
}

/// World vector of local components in `frame`.
pub(super) fn vector(frame: &Frame, v: [f64; 3]) -> Vec3 {
    frame.x() * v[0] + frame.y() * v[1] + frame.z() * v[2]
}

/// A frame at local `origin` with local axis `z` and reference `x`.
pub(super) fn local(frame: &Frame, origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        frame.point_at(origin[0], origin[1], origin[2]),
        vector(frame, z),
        vector(frame, x),
    )
    .unwrap()
}

/// A frame at local `origin` normal to local `z` with a generic `x`.
pub(super) fn about(frame: &Frame, origin: [f64; 3], z: [f64; 3]) -> Frame {
    let x = if z[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    local(frame, origin, z, x)
}

/// A sphere frame unrelated to the cut axes (no topology in sphere frames).
pub(super) fn skew_sphere(frame: &Frame, center: [f64; 3], radius: f64) -> BrepSurface {
    let skew = local(frame, center, [0.3, -0.5, 0.81], [0.9, 0.2, -0.1]);
    BrepSurface::Sphere(Sphere::new(skew, radius).unwrap())
}

pub(super) fn plane(form: &mut Form, frame: Frame) -> crate::brep::SurfaceIx {
    form.surface(BrepSurface::Plane(Plane::new(frame)))
}

pub(super) fn circle(form: &mut Form, frame: Frame, radius: f64) -> CurveIx {
    form.curve(BrepCurve::Circle(Circle::new(frame, radius).unwrap()))
}

pub(super) fn point(form: &mut Form, frame: &Frame, p: [f64; 3]) -> VertexIx {
    form.vertex(frame.point_at(p[0], p[1], p[2]))
}

fn cap_volume(radius: f64, height: f64) -> f64 {
    PI * height * height * (3.0 * radius - height) / 3.0
}

// ---------------------------------------------------------------- (a)

#[test]
fn whole_sphere_torus_and_frustums_lower_and_round_trip() {
    for frame in frames() {
        // V = 4/3 π r³.
        let sphere = crate::build::sphere(&frame, 1.5).unwrap();
        let outcome = oracle(&sphere, 4.0 / 3.0 * PI * 1.5_f64.powi(3), 4.0 * PI * 2.25);
        assert_eq!(outcome.tier, LoweringTier::General);
        assert_eq!(outcome.full, CheckOutcome::Valid);
        // V = 2π² R r².
        let torus = crate::build::torus(&frame, 3.0, 0.75).unwrap();
        let outcome = oracle(
            &torus,
            2.0 * PI * PI * 3.0 * 0.5625,
            4.0 * PI * PI * 3.0 * 0.75,
        );
        assert_eq!(outcome.full, CheckOutcome::Valid);
        // V = π h (R² + R r + r²) / 3; area bound: lateral + discs.
        for (base, top) in [(2.0, 0.5), (0.5, 2.0)] {
            let frustum = crate::build::cone(&frame, base, top, 3.0).unwrap();
            let volume = PI * 3.0 * (base * base + base * top + top * top) / 3.0;
            let outcome = oracle(&frustum, volume, 2.0 * PI * 2.0 * 3.5);
            assert_eq!(outcome.tier, LoweringTier::General);
            assert_eq!(outcome.full, CheckOutcome::Indeterminate);
        }
    }
}

// ---------------------------------------------------------------- (b)

/// Sphere of `radius` (skew frame) cut by planes normal to local `axis` at
/// heights `cuts` (one cut: the cap above it; two: the zone between).
pub(super) fn sphere_slab(frame: &Frame, axis: [f64; 3], radius: f64, cuts: &[f64]) -> Brep {
    let mut form = Form::default();
    let sphere = form.surface(skew_sphere(frame, [0.0; 3], radius));
    let axis_frame = about(frame, [0.0; 3], axis);
    let level = |h: f64| {
        Frame::new(
            axis_frame.point_at(0.0, 0.0, h),
            axis_frame.z(),
            axis_frame.x(),
        )
        .unwrap()
    };
    let rings: Vec<EdgeIx> = cuts
        .iter()
        .map(|&h| {
            let curve = circle(&mut form, level(h), (radius * radius - h * h).sqrt());
            form.ring(curve)
        })
        .collect();
    match rings[..] {
        [top] => {
            // Cap above the cut: interior inside the ring seen from above.
            form.face(sphere, Forward, &[&[(top, Forward)]]);
            let base = plane(&mut form, level(cuts[0]));
            form.face(base, Reversed, &[&[(top, Reversed)]]);
        }
        [low, high] => {
            form.face(sphere, Forward, &[&[(high, Reversed)], &[(low, Forward)]]);
            let top = plane(&mut form, level(cuts[1]));
            form.face(top, Forward, &[&[(high, Forward)]]);
            let bottom = plane(&mut form, level(cuts[0]));
            form.face(bottom, Reversed, &[&[(low, Reversed)]]);
        }
        _ => unreachable!(),
    }
    form.solid()
}

#[test]
fn spherical_caps_and_zones_on_any_axis() {
    let r = 1.3;
    for frame in frames() {
        for axis in [[0.0, 0.0, 1.0], [0.6, 0.0, 0.8], [-0.48, 0.6, 0.64]] {
            for h in [-0.5 * r, 0.0, 0.6 * r] {
                // Cap of height H = r - h: V = π H² (3r - H) / 3.
                let brep = sphere_slab(&frame, axis, r, &[h]);
                let outcome = oracle(&brep, cap_volume(r, r - h), 4.0 * PI * r * r);
                assert_eq!(outcome.tier, LoweringTier::General);
            }
            // Zone between h1 and h2: V = π [r² z - z³/3] from h1 to h2.
            let (h1, h2) = (-0.4 * r, 0.7 * r);
            let antiderivative = |z: f64| PI * (r * r * z - z * z * z / 3.0);
            let brep = sphere_slab(&frame, axis, r, &[h1, h2]);
            oracle(
                &brep,
                antiderivative(h2) - antiderivative(h1),
                4.0 * PI * r * r,
            );
        }
    }
}

/// Half of a frustum (`y > 0`), cut by the plane through its axis.
pub(super) fn half_frustum(frame: &Frame, base: f64, top: f64, height: f64) -> Brep {
    let mut form = Form::default();
    let half_angle = kcore::math::atan((top - base).abs() / height);
    let carrier = if top > base {
        *frame
    } else {
        local(frame, [0.0; 3], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0])
    };
    let cone = form.surface(BrepSurface::Cone(
        Cone::new(carrier, base, half_angle).unwrap(),
    ));
    let low = form.curve(BrepCurve::Circle(Circle::new(*frame, base).unwrap()));
    let high_frame = local(frame, [0.0, 0.0, height], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let high = form.curve(BrepCurve::Circle(Circle::new(high_frame, top).unwrap()));
    let a = point(&mut form, frame, [base, 0.0, 0.0]);
    let b = point(&mut form, frame, [-base, 0.0, 0.0]);
    let c = point(&mut form, frame, [top, 0.0, height]);
    let d = point(&mut form, frame, [-top, 0.0, height]);
    let arc_low = form.arc(low, 0.0, PI, [a, b]);
    let arc_high = form.arc(high, 0.0, PI, [c, d]);
    let diameter_low = form.segment(a, b);
    let diameter_high = form.segment(c, d);
    let ruling_a = form.segment(a, c);
    let ruling_b = form.segment(b, d);
    let bottom = plane(&mut form, *frame);
    form.face(
        bottom,
        Reversed,
        &[&[(diameter_low, Forward), (arc_low, Reversed)]],
    );
    let lid = plane(&mut form, high_frame);
    form.face(
        lid,
        Forward,
        &[&[(arc_high, Forward), (diameter_high, Reversed)]],
    );
    let cut = plane(
        &mut form,
        local(frame, [0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
    );
    form.face(
        cut,
        Forward,
        &[&[
            (ruling_a, Forward),
            (diameter_high, Forward),
            (ruling_b, Reversed),
            (diameter_low, Reversed),
        ]],
    );
    form.face(
        cone,
        Forward,
        &[&[
            (arc_low, Forward),
            (ruling_b, Forward),
            (arc_high, Reversed),
            (ruling_a, Reversed),
        ]],
    );
    form.solid()
}

#[test]
fn frustum_halves_bounded_by_rulings() {
    for frame in frames() {
        for (base, top) in [(2.0, 0.75), (0.75, 2.0)] {
            // Half of π h (R² + R r + r²) / 3.
            let volume = PI * 2.5 * (base * base + base * top + top * top) / 6.0;
            let brep = half_frustum(&frame, base, top, 2.5);
            oracle(&brep, volume, 30.0);
        }
    }
}

/// The part of a torus above the plane `z = h` normal to its axis.
pub(super) fn torus_above(frame: &Frame, major: f64, minor: f64, h: f64) -> Brep {
    let mut form = Form::default();
    let torus = form.surface(BrepSurface::Torus(
        Torus::new(*frame, major, minor).unwrap(),
    ));
    let level = local(frame, [0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let half_width = (minor * minor - h * h).sqrt();
    let outer = circle(&mut form, level, major + half_width);
    let inner = circle(&mut form, level, major - half_width);
    let (outer, inner) = (form.ring(outer), form.ring(inner));
    form.face(torus, Forward, &[&[(outer, Forward)], &[(inner, Reversed)]]);
    let base = plane(&mut form, level);
    form.face(base, Reversed, &[&[(outer, Reversed)], &[(inner, Forward)]]);
    form.solid()
}

/// The wedge of a torus between the half planes at angles `0` and `angle`
/// about its axis (a half torus for `angle = π`).
pub(super) fn torus_wedge(frame: &Frame, major: f64, minor: f64, angle: f64) -> Brep {
    let mut form = Form::default();
    let torus = form.surface(BrepSurface::Torus(
        Torus::new(*frame, major, minor).unwrap(),
    ));
    let meridian = |form: &mut Form, phi: f64| {
        let (s, c) = kcore::math::sincos(phi);
        let radial = [c, s, 0.0];
        let center = [major * c, major * s, 0.0];
        // Circle frame: x radial, y axis; normal radial × axis = -tangential.
        let circle_frame = local(frame, center, [s, -c, 0.0], radial);
        let curve = circle(form, circle_frame, minor);
        let ring = form.ring(curve);
        // The disc's plane has the circle's frame; its outward normal is
        // the circle normal at φ = 0 and its opposite at φ = angle.
        let disc = plane(form, circle_frame);
        (ring, disc)
    };
    let (first, first_disc) = meridian(&mut form, 0.0);
    let (last, last_disc) = meridian(&mut form, angle);
    form.face(torus, Forward, &[&[(first, Reversed)], &[(last, Forward)]]);
    form.face(first_disc, Forward, &[&[(first, Forward)]]);
    form.face(last_disc, Reversed, &[&[(last, Reversed)]]);
    form.solid()
}

#[test]
fn torus_cut_normal_to_its_axis() {
    for frame in frames() {
        for h in [-0.3, 0.0, 0.45] {
            let (major, minor) = (2.5, 0.75_f64);
            // Pappus: segment area (r² acos(h/r) - h √(r²-h²)) swept at R.
            let segment = minor * minor * kcore::math::atan2((minor * minor - h * h).sqrt(), h)
                - h * (minor * minor - h * h).sqrt();
            let brep = torus_above(&frame, major, minor, h);
            oracle(&brep, TAU * major * segment, 4.0 * PI * PI * major * minor);
        }
    }
}

#[test]
fn torus_wedges_cut_by_planes_through_its_axis() {
    for frame in frames() {
        for angle in [PI, 2.0 * PI / 3.0, 0.4] {
            let (major, minor) = (2.5, 0.75_f64);
            // Pappus: π r² swept through `angle` at R. At chord 5e-3 the
            // 2π/3 wedge exceeds kgeom's interior-refinement pass budget
            // (25 > 24 passes, measured), so the fine level is 1e-2.
            let brep = torus_wedge(&frame, major, minor, angle);
            let area = 4.0 * PI * PI * major * minor;
            oracle_at(
                &brep,
                PI * minor * minor * major * angle,
                area,
                [2.0e-2, 1.0e-2],
            );
        }
    }
}

/// Cylinder of `radius` over `[0, height]` whose top is closed by `end`.
enum End {
    /// Hemisphere.
    Dome,
    /// Frustum to `top` radius over `rise`, then a disc.
    Taper { top: f64, rise: f64 },
    /// Quarter torus of tube `round`, then a disc.
    Round { round: f64 },
}

fn capped_cylinder(frame: &Frame, radius: f64, height: f64, end: &End, dome_below: bool) -> Brep {
    let mut form = Form::default();
    let level = |h: f64| local(frame, [0.0, 0.0, h], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let cylinder = form.surface(BrepSurface::Cylinder(
        Cylinder::new(*frame, radius).unwrap(),
    ));
    let low = circle(&mut form, level(0.0), radius);
    let high = circle(&mut form, level(height), radius);
    let (low, high) = (form.ring(low), form.ring(high));
    form.face(cylinder, Forward, &[&[(low, Forward)], &[(high, Reversed)]]);
    if dome_below {
        let sphere = form.surface(skew_sphere(frame, [0.0; 3], radius));
        form.face(sphere, Forward, &[&[(low, Reversed)]]);
    } else {
        let bottom = plane(&mut form, level(0.0));
        form.face(bottom, Reversed, &[&[(low, Reversed)]]);
    }
    match *end {
        End::Dome => {
            let sphere = form.surface(skew_sphere(frame, [0.0, 0.0, height], radius));
            form.face(sphere, Forward, &[&[(high, Forward)]]);
        }
        End::Taper { top, rise } => {
            let half_angle = kcore::math::atan((radius - top) / rise);
            let carrier = local(frame, [0.0, 0.0, height], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
            let cone = form.surface(BrepSurface::Cone(
                Cone::new(carrier, radius, half_angle).unwrap(),
            ));
            let lid_curve = circle(&mut form, level(height + rise), top);
            let lid_ring = form.ring(lid_curve);
            form.face(
                cone,
                Forward,
                &[&[(high, Forward)], &[(lid_ring, Reversed)]],
            );
            let lid = plane(&mut form, level(height + rise));
            form.face(lid, Forward, &[&[(lid_ring, Forward)]]);
        }
        End::Round { round } => {
            let torus = form.surface(BrepSurface::Torus(
                Torus::new(level(height), radius - round, round).unwrap(),
            ));
            let lid_curve = circle(&mut form, level(height + round), radius - round);
            let lid_ring = form.ring(lid_curve);
            form.face(
                torus,
                Forward,
                &[&[(high, Forward)], &[(lid_ring, Reversed)]],
            );
            let lid = plane(&mut form, level(height + round));
            form.face(lid, Forward, &[&[(lid_ring, Forward)]]);
        }
    }
    form.solid()
}

#[test]
fn coaxial_capsule_tapered_and_rounded_plugs() {
    let (r, h) = (0.8, 2.0);
    for frame in frames() {
        // Capsule: π r² h + 4/3 π r³.
        let capsule = capped_cylinder(&frame, r, h, &End::Dome, true);
        let volume = PI * r * r * h + 4.0 / 3.0 * PI * r * r * r;
        oracle(&capsule, volume, 2.0 * PI * r * h + 4.0 * PI * r * r);
        // Tapered plug: π r² h + π s (r² + r t + t²) / 3.
        let (t, s) = (0.3, 0.9);
        let tapered = capped_cylinder(&frame, r, h, &End::Taper { top: t, rise: s }, false);
        let volume = PI * r * r * h + PI * s * (r * r + r * t + t * t) / 3.0;
        oracle(&tapered, volume, 2.0 * PI * r * (h + s + r));
        // Rounded plug with fillet q, R = r - q:
        // π r² h + π (R² q + π R q² / 2 + 2 q³ / 3).
        let q = 0.25;
        let big = r - q;
        let rounded = capped_cylinder(&frame, r, h, &End::Round { round: q }, false);
        let volume =
            PI * r * r * h + PI * (big * big * q + PI * big * q * q / 2.0 + 2.0 * q * q * q / 3.0);
        oracle(&rounded, volume, 2.0 * PI * r * (h + 2.0 * r));
    }
}

#[allow(dead_code)]
fn unused(_: Line, _: Ellipse, _: f64) -> f64 {
    FRAC_PI_2
}

/// Store bodies from `ktopo::make` and an imported cut-sphere X_T fixture
/// extract, pass the conventions, and lower again Fast-clean with the same
/// counts.
#[test]
fn store_primitives_and_an_imported_cut_sphere_extract_and_lower() {
    let mut store = Store::new();
    let mut bodies = Vec::new();
    for frame in frames() {
        bodies.push(ktopo::make::block(&mut store, &frame, [1.0, 2.0, 3.0]).unwrap());
        bodies.push(ktopo::make::cylinder(&mut store, &frame, 0.5, 2.0).unwrap());
        bodies.push(ktopo::make::cone(&mut store, &frame, 2.0, 0.5, 3.0).unwrap());
        bodies.push(ktopo::make::cone(&mut store, &frame, 0.5, 2.0, 3.0).unwrap());
        bodies.push(ktopo::make::sphere(&mut store, &frame, 1.5).unwrap());
        bodies.push(ktopo::make::torus(&mut store, &frame, 3.0, 0.75).unwrap());
    }
    let path = format!(
        "{}/../kxt/tests/fixtures/sphere.x_t",
        env!("CARGO_MANIFEST_DIR")
    );
    let imported = kxt::import(&std::fs::read(path).unwrap(), &mut store).unwrap();
    bodies.extend(imported.bodies);
    for body in bodies {
        let brep = extract_solid(&store, body).unwrap();
        assert_eq!(counts(&store, body), solid_counts(&brep, 0));
        // Lineage sources name the original store's entities.
        let mut transaction = store.transaction().unwrap();
        let lowered = materialize_with_report(&mut transaction, &brep, Tolerances::default())
            .unwrap_or_else(|error| panic!("{error:?}"));
        let report =
            check_body_report(transaction.store(), lowered[0].body, CheckLevel::Fast).unwrap();
        assert!(report.faults.is_empty(), "{:?}", report.faults);
        transaction.commit_checked(&[lowered[0].body]).unwrap();
    }
}
