//! Revolve oracles: the Pappus–Guldin theorems.
//!
//! A region with area `A` and first moment `M₁ = ∫ρ dA` about the axis,
//! turned through `θ`, has volume `θ M₁`; a boundary curve of length `L`
//! with mean distance `ρ̄` sweeps area `θ L ρ̄`. The centroid follows from
//! `M₂ = ∫ρ² dA` and `∫ρh dA`. These are computed here from the profile
//! alone (polygon formulas, or by hand for arcs) and compared with the
//! measured solid, for whole and partial turns, in a world and a tilted
//! sketch plane, with the axis placed and directed arbitrarily in the
//! sketch and the profile on either side of it.

use core::f64::consts::PI;

use kcore::math::sincos;
use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Point3, Vec2, Vec3};

use super::{BuildError, Profile, ProfileSegment, RevolveAxis, RevolveSweep, revolve_profile};
use crate::brep::{Brep, BrepSurface};
use crate::check::check_brep;
use crate::measure::mass_properties;

const TAU: f64 = 2.0 * PI;

/// Where the meridian half plane sits in a sketch.
#[derive(Clone, Copy)]
struct Placement {
    frame: Frame,
    origin: Point2,
    along: Vec2,
    /// `+1` when the profile is on the right of the axis direction.
    side: f64,
}

impl Placement {
    fn axis(&self) -> RevolveAxis {
        RevolveAxis {
            origin: self.origin,
            // The builder must not depend on the direction's length.
            direction: Vec2::new(self.along.x * 2.5, self.along.y * 2.5),
        }
    }

    fn toward(&self) -> Vec2 {
        Vec2::new(self.along.y * self.side, -self.along.x * self.side)
    }

    /// Sketch point of meridian point `(rho, h)`.
    fn sketch(&self, rho: f64, h: f64) -> Point2 {
        let toward = self.toward();
        Point2::new(
            self.origin.x + toward.x * rho + self.along.x * h,
            self.origin.y + toward.y * rho + self.along.y * h,
        )
    }

    /// Model point at distance `x` toward the profile, `y` along the
    /// rotation at the sketch plane, and height `z` along the axis.
    fn model(&self, x: f64, y: f64, z: f64) -> Point3 {
        let lift = |v: Vec2| self.frame.x() * v.x + self.frame.y() * v.y;
        let (axis, toward) = (lift(self.along), lift(self.toward()));
        self.frame.point_at(self.origin.x, self.origin.y, 0.0)
            + toward * x
            + axis.cross(toward) * y
            + axis * z
    }

    fn line(&self, rho: f64, h: f64) -> ProfileSegment {
        ProfileSegment::Line {
            to: self.sketch(rho, h),
        }
    }

    /// Arc given in meridian coordinates; a mirrored placement turns the
    /// other way in the sketch.
    fn arc(&self, rho: f64, h: f64, center: (f64, f64), ccw: bool) -> ProfileSegment {
        ProfileSegment::Arc {
            to: self.sketch(rho, h),
            center: self.sketch(center.0, center.1),
            ccw: ccw == (self.side > 0.0),
        }
    }

    fn polygon(&self, vertices: &[(f64, f64)]) -> Vec<ProfileSegment> {
        vertices.iter().map(|&(rho, h)| self.line(rho, h)).collect()
    }
}

fn placements() -> Vec<Placement> {
    let tilted = Frame::new(
        Point3::new(3.0, -1.2, 2.5),
        Vec3::new(0.36, 0.48, 0.8),
        Vec3::new(0.8, -0.6, 0.0),
    )
    .unwrap();
    let mut out = Vec::new();
    for frame in [Frame::world(), tilted] {
        for (origin, along) in [
            (Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0)),
            (Point2::new(0.7, -0.4), Vec2::new(0.6, 0.8)),
            (Point2::new(-2.0, 1.5), Vec2::new(-0.28, -0.96)),
        ] {
            for side in [1.0, -1.0] {
                out.push(Placement {
                    frame,
                    origin,
                    along,
                    side,
                });
            }
        }
    }
    out
}

fn sweeps() -> [RevolveSweep; 6] {
    [
        RevolveSweep::Full,
        RevolveSweep::Angle(1.1),
        RevolveSweep::Angle(PI),
        RevolveSweep::Angle(-2.3),
        RevolveSweep::Angle(5.5),
        RevolveSweep::Angle(-0.02),
    ]
}

/// What a revolved region must measure.
#[derive(Clone, Copy, Default)]
struct Region {
    /// `A`.
    area: f64,
    /// `∫ρ dA`.
    m1: f64,
    /// `∫ρ² dA`.
    m2: f64,
    /// `∫ρh dA`.
    mh: f64,
    /// `Σ L ρ̄` over the boundary.
    rim: f64,
}

impl Region {
    /// A polygon in meridian coordinates, counter-clockwise.
    fn polygon(vertices: &[(f64, f64)]) -> Region {
        let mut out = Region::default();
        for (index, &(x0, y0)) in vertices.iter().enumerate() {
            let (x1, y1) = vertices[(index + 1) % vertices.len()];
            let cross = x0 * y1 - x1 * y0;
            out.area += cross / 2.0;
            out.m1 += (x0 + x1) * cross / 6.0;
            out.m2 += (x0 * x0 + x0 * x1 + x1 * x1) * cross / 12.0;
            out.mh += (x0 * y1 + 2.0 * x0 * y0 + 2.0 * x1 * y1 + x1 * y0) * cross / 24.0;
            let length = ((x1 - x0) * (x1 - x0) + (y1 - y0) * (y1 - y0)).sqrt();
            out.rim += length * (x0 + x1) / 2.0;
        }
        out
    }

    /// A disc of radius `r` centred at `(rho, h)`.
    fn disc(rho: f64, h: f64, r: f64) -> Region {
        let area = PI * r * r;
        Region {
            area,
            m1: area * rho,
            m2: area * (rho * rho + r * r / 4.0),
            mh: area * rho * h,
            rim: TAU * r * rho,
        }
    }

    /// This region with `hole` cut out of it.
    fn minus(self, hole: Region) -> Region {
        Region {
            area: self.area - hole.area,
            m1: self.m1 - hole.m1,
            m2: self.m2 - hole.m2,
            mh: self.mh - hole.mh,
            rim: self.rim + hole.rim,
        }
    }
}

/// Signed turn of a sweep, and whether it leaves caps.
fn turn(sweep: RevolveSweep) -> (f64, bool) {
    match sweep {
        RevolveSweep::Full => (TAU, false),
        RevolveSweep::Angle(angle) => (angle, true),
    }
}

fn expect(what: &str, brep: &Brep, place: &Placement, sweep: RevolveSweep, region: Region) {
    check_brep(brep, Tolerances::default()).unwrap_or_else(|error| panic!("{what}: {error:?}"));
    let measured = mass_properties(brep).unwrap_or_else(|error| panic!("{what}: {error:?}"));
    let (angle, caps) = turn(sweep);
    let volume = angle.abs() * region.m1;
    let area = angle.abs() * region.rim + if caps { 2.0 * region.area } else { 0.0 };
    let close = |actual: f64, expected: f64| (actual - expected).abs() <= 1e-11 * expected.abs();
    assert!(
        close(measured.volume, volume),
        "{what}: volume {} vs {volume}",
        measured.volume
    );
    assert!(
        close(measured.area, area),
        "{what}: area {} vs {area}",
        measured.area
    );
    let (sin, cos) = sincos(angle);
    let (x, y) = if caps {
        (
            region.m2 * sin / (angle * region.m1),
            region.m2 * (1.0 - cos) / (angle * region.m1),
        )
    } else {
        (0.0, 0.0)
    };
    let centroid = place.model(x, y, region.mh / region.m1);
    assert!(
        (measured.centroid - centroid).norm() <= 1e-10 * (1.0 + centroid.norm()),
        "{what}: centroid {:?} vs {centroid:?}",
        measured.centroid
    );
}

/// `(faces, edges, vertices, cavities)`.
fn counts(brep: &Brep) -> (usize, usize, usize, usize) {
    (
        brep.faces.len(),
        brep.edges.len(),
        brep.vertices.len(),
        brep.solids[0].cavities.len(),
    )
}

fn classes(brep: &Brep) -> [usize; 5] {
    let mut out = [0; 5];
    for face in &brep.faces {
        out[match brep.surfaces[face.surface.0] {
            BrepSurface::Plane(_) => 0,
            BrepSurface::Cylinder(_) => 1,
            BrepSurface::Cone(_) => 2,
            BrepSurface::Sphere(_) => 3,
            BrepSurface::Torus(_) => 4,
        }] += 1;
    }
    out
}

#[test]
fn polygons_revolve_to_their_pappus_measures() {
    let ring: &[(f64, f64)] = &[(1.0, 0.0), (2.5, 0.0), (2.5, 1.2), (1.0, 1.2)];
    let rod: &[(f64, f64)] = &[(0.0, 0.0), (1.5, 0.0), (1.5, 2.0), (0.0, 2.0)];
    let slanted: &[(f64, f64)] = &[(1.0, 0.0), (3.0, 0.5), (2.5, 2.0), (1.5, 1.6), (0.8, 0.9)];
    let frustum: &[(f64, f64)] = &[(0.0, 0.0), (2.0, 0.0), (1.0, 1.5), (0.0, 1.5)];
    let bottle: &[(f64, f64)] = &[
        (0.0, 0.0),
        (2.0, 0.0),
        (2.0, 3.0),
        (0.0, 3.0),
        (0.0, 2.0),
        (1.0, 2.0),
        (1.0, 1.0),
        (0.0, 1.0),
    ];
    // Name, polygon, (faces, edges, vertices, cavities) for a whole turn
    // and for a partial one, and faces per carrier class for a whole turn.
    type Case<'a> = (
        &'a str,
        &'a [(f64, f64)],
        (usize, usize, usize, usize),
        (usize, usize, usize, usize),
        [usize; 5],
    );
    let cases: [Case; 5] = [
        ("ring", ring, (4, 4, 0, 0), (6, 12, 8, 0), [2, 2, 0, 0, 0]),
        ("rod", rod, (3, 2, 0, 0), (5, 9, 6, 0), [2, 1, 0, 0, 0]),
        (
            "slanted",
            slanted,
            (5, 5, 0, 0),
            (7, 15, 10, 0),
            [0, 0, 5, 0, 0],
        ),
        (
            "frustum",
            frustum,
            (3, 2, 0, 0),
            (5, 9, 6, 0),
            [2, 0, 1, 0, 0],
        ),
        (
            "bottle",
            bottle,
            (6, 4, 0, 1),
            (8, 18, 12, 0),
            [4, 2, 0, 0, 0],
        ),
    ];
    for place in placements() {
        for (name, polygon, whole, part, by_class) in cases {
            let profile = Profile {
                outer: place.polygon(polygon),
                holes: Vec::new(),
            };
            for sweep in sweeps() {
                let what = format!("{name} side {} {sweep:?}", place.side);
                let brep = revolve_profile(&place.frame, &profile, place.axis(), sweep)
                    .unwrap_or_else(|error| panic!("{what}: {error:?}"));
                expect(&what, &brep, &place, sweep, Region::polygon(polygon));
                if sweep == RevolveSweep::Full {
                    assert_eq!(counts(&brep), whole, "{what}");
                    assert_eq!(classes(&brep), by_class, "{what}");
                } else {
                    assert_eq!(counts(&brep), part, "{what}");
                }
            }
        }
    }
}

#[test]
fn arcs_revolve_to_spheres_and_tori() {
    let (r, big, small) = (1.3, 2.4, 0.7);
    for place in placements() {
        for sweep in sweeps() {
            let build = |what: &str, profile: &Profile| {
                revolve_profile(&place.frame, profile, place.axis(), sweep)
                    .unwrap_or_else(|error| panic!("{what} {sweep:?}: {error:?}"))
            };
            let whole = sweep == RevolveSweep::Full;

            // Half disc on the axis: a ball, or a wedge of one.
            let half_disc = Profile {
                outer: vec![
                    place.arc(0.0, 0.5 + r, (0.0, 0.5), true),
                    place.line(0.0, 0.5 - r),
                ],
                holes: Vec::new(),
            };
            let brep = build("ball", &half_disc);
            let half = Region {
                area: PI * r * r / 2.0,
                m1: 2.0 * r * r * r / 3.0,
                m2: PI * r * r * r * r / 8.0,
                mh: 0.5 * 2.0 * r * r * r / 3.0,
                rim: 2.0 * r * r,
            };
            expect("ball", &brep, &place, sweep, half);
            assert_eq!(classes(&brep)[3], 1, "one sphere face");
            if whole {
                assert_eq!(counts(&brep), (1, 0, 0, 0), "a ball is one face");
            } else {
                // A lune between two semicircles, and two half-disc caps
                // that meet along the axis.
                assert_eq!(counts(&brep), (3, 3, 2, 0));
            }

            // Circle off the axis: a torus, or a bent tube.
            let circle = Profile {
                outer: vec![ProfileSegment::Circle {
                    center: place.sketch(big, -0.3),
                    radius: small,
                }],
                holes: Vec::new(),
            };
            let brep = build("torus", &circle);
            expect(
                "torus",
                &brep,
                &place,
                sweep,
                Region::disc(big, -0.3, small),
            );
            assert_eq!(
                counts(&brep),
                if whole { (1, 0, 0, 0) } else { (3, 2, 0, 0) }
            );

            // Ball with an axial bore: a zone of a sphere and a reversed
            // cylinder. The famous volume depends on the height alone.
            let (bore, reach) = (0.5, (r * r - 0.25_f64).sqrt());
            let ring = Profile {
                outer: vec![
                    place.arc(bore, reach, (0.0, 0.0), true),
                    place.line(bore, -reach),
                ],
                holes: Vec::new(),
            };
            let brep = build("napkin ring", &ring);
            let measured = mass_properties(&brep).unwrap();
            let (angle, caps) = turn(sweep);
            let fraction = angle.abs() / TAU;
            let height = 2.0 * reach;
            let volume = fraction * PI * height * height * height / 6.0;
            assert!(
                (measured.volume - volume).abs() < 1e-11 * volume,
                "napkin ring {sweep:?}: {} vs {volume}",
                measured.volume
            );
            // Segment of a disc of radius `r` beyond the chord at `bore`.
            let segment = r * r * kcore::math::atan2(reach, bore) - bore * reach;
            let area = fraction * (TAU * r * height + TAU * bore * height)
                + if caps { 2.0 * segment } else { 0.0 };
            assert!(
                (measured.area - area).abs() < 1e-11 * area,
                "napkin ring {sweep:?}: area {} vs {area}",
                measured.area
            );
            check_brep(&brep, Tolerances::default()).unwrap();
            assert_eq!(classes(&brep)[1], 1);
            assert_eq!(classes(&brep)[3], 1);

            // Stadium off the axis with tangent joins, and a round hole in
            // it: half tubes of a torus, cylinders, and a toroidal void.
            let (mid, half_length, radius, hole) = (2.0, 0.8, 0.6, 0.25);
            let stadium = Profile {
                outer: vec![
                    place.line(mid + radius, half_length),
                    place.arc(mid - radius, half_length, (mid, half_length), true),
                    place.line(mid - radius, -half_length),
                    place.arc(mid + radius, -half_length, (mid, -half_length), true),
                ],
                holes: vec![vec![ProfileSegment::Circle {
                    center: place.sketch(mid + 0.1, 0.2),
                    radius: hole,
                }]],
            };
            let brep = build("stadium", &stadium);
            let slab = Region::polygon(&[
                (mid - radius, -half_length),
                (mid + radius, -half_length),
                (mid + radius, half_length),
                (mid - radius, half_length),
            ]);
            // The two half discs together are one disc split along the
            // height; their moments about the axis add like a disc's, and
            // their height moments cancel.
            let ends = Region::disc(mid, 0.0, radius);
            let solid = Region {
                area: slab.area + ends.area,
                m1: slab.m1 + ends.m1,
                m2: slab.m2 + ends.m2,
                mh: slab.mh + ends.mh,
                // The slab's two horizontal sides are interior.
                rim: slab.rim - 2.0 * (2.0 * radius) * mid + ends.rim,
            };
            let region = solid.minus(Region::disc(mid + 0.1, 0.2, hole));
            expect("stadium", &brep, &place, sweep, region);
            assert_eq!(classes(&brep)[4], 3, "two half tubes and the void");
            assert_eq!(
                counts(&brep),
                if whole { (5, 4, 0, 1) } else { (7, 14, 8, 0) }
            );
        }
    }
}

#[test]
fn revolve_is_deterministic_and_independent_of_the_starting_segment() {
    let place = placements()[3];
    let polygon = [(1.0, 0.0), (3.0, 0.5), (2.5, 2.0), (1.5, 1.6), (0.8, 0.9)];
    let profile = Profile {
        outer: place.polygon(&polygon),
        holes: Vec::new(),
    };
    let sweep = RevolveSweep::Angle(2.0);
    let first = revolve_profile(&place.frame, &profile, place.axis(), sweep).unwrap();
    let again = revolve_profile(&place.frame, &profile, place.axis(), sweep).unwrap();
    assert_eq!(first, again);
    let mut rotated = polygon;
    rotated.rotate_left(2);
    let shifted = Profile {
        outer: place.polygon(&rotated),
        holes: Vec::new(),
    };
    let other = revolve_profile(&place.frame, &shifted, place.axis(), sweep).unwrap();
    let (a, b) = (
        mass_properties(&first).unwrap(),
        mass_properties(&other).unwrap(),
    );
    assert!((a.volume - b.volume).abs() < 1e-13 * a.volume);
    assert!((a.centroid - b.centroid).norm() < 1e-12);
}

#[test]
fn profiles_that_cannot_be_revolved_are_refused() {
    let place = placements()[0];
    let revolve = |outer: Vec<ProfileSegment>, sweep: RevolveSweep| {
        let profile = Profile {
            outer,
            holes: Vec::new(),
        };
        revolve_profile(&place.frame, &profile, place.axis(), sweep).map(|_| ())
    };
    let full = RevolveSweep::Full;
    let square =
        |low: f64| place.polygon(&[(low, 0.0), (low + 2.0, 0.0), (low + 2.0, 1.0), (low, 1.0)]);

    assert_eq!(revolve(square(-1.0), full), Err(BuildError::CrossesAxis));
    // A slanted line ending on the axis.
    assert!(matches!(
        revolve(place.polygon(&[(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)]), full),
        Err(BuildError::ConeApex { loop_index: 0, .. })
    ));
    // A disc and a bowl meeting at one point of the axis.
    let pinch = vec![
        place.line(0.0, 0.0),
        place.arc(1.0, 1.0, (0.0, 1.0), true),
        place.line(1.0, 0.0),
    ];
    assert!(matches!(
        revolve(pinch, full),
        Err(BuildError::AxisContact { loop_index: 0, .. })
    ));
    // A lens: an arc from the axis to the axis, centred beyond it.
    let lens = vec![
        place.arc(0.0, 1.0, (-1.0, 0.0), true),
        place.line(0.0, -1.0),
    ];
    assert!(matches!(
        revolve(lens, full),
        Err(BuildError::SpindleTorus { loop_index: 0, .. })
    ));
    let circle = |rho: f64| {
        vec![ProfileSegment::Circle {
            center: place.sketch(rho, 0.0),
            radius: 1.0,
        }]
    };
    assert!(matches!(
        revolve(circle(1.0), full),
        Err(BuildError::SpindleTorus { .. })
    ));
    assert_eq!(revolve(circle(0.5), full), Err(BuildError::CrossesAxis));
    assert!(revolve(circle(1.0 + 1e-6), full).is_ok());

    for angle in [0.0, 1e-12, TAU, -TAU, 7.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            revolve(square(1.0), RevolveSweep::Angle(angle)),
            Err(BuildError::InvalidDimension("revolve angle")),
            "{angle}"
        );
    }
    let profile = Profile {
        outer: square(1.0),
        holes: Vec::new(),
    };
    for direction in [Vec2::new(0.0, 0.0), Vec2::new(f64::NAN, 1.0)] {
        let axis = RevolveAxis {
            origin: Point2::new(0.0, 0.0),
            direction,
        };
        assert_eq!(
            revolve_profile(&place.frame, &profile, axis, full).map(|_| ()),
            Err(BuildError::InvalidAxis)
        );
    }
    // Profile validation still applies.
    assert!(matches!(
        revolve(place.polygon(&[(1.0, 0.0), (2.0, 0.0)]), full),
        Err(BuildError::DegenerateLoop { .. })
    ));
}

/// Two half turns of one profile, united, are its whole turn: the caps
/// coincide and vanish, and the swept faces join across them.
#[test]
fn two_half_turns_unite_into_the_whole_turn() {
    use crate::boolean::{BoolOp, BooleanError, boolean};
    let place = placements()[9];
    let (mid, half_length, radius) = (2.0, 0.8, 0.6);
    let (r, bore) = (1.3_f64, 0.5_f64);
    let reach = (r * r - bore * bore).sqrt();
    let profiles: [(&str, Profile); 5] = [
        (
            "ring",
            Profile {
                outer: place.polygon(&[(1.0, 0.0), (2.5, 0.0), (2.5, 1.2), (1.0, 1.2)]),
                holes: Vec::new(),
            },
        ),
        (
            "slanted",
            Profile {
                outer: place.polygon(&[(1.0, 0.0), (3.0, 0.5), (2.5, 2.0), (1.5, 1.6), (0.8, 0.9)]),
                holes: Vec::new(),
            },
        ),
        (
            "ball",
            Profile {
                outer: vec![
                    place.arc(0.0, 0.5 + r, (0.0, 0.5), true),
                    place.line(0.0, 0.5 - r),
                ],
                holes: Vec::new(),
            },
        ),
        (
            "bored ball",
            Profile {
                outer: vec![
                    place.arc(bore, reach, (0.0, 0.0), true),
                    place.line(bore, -reach),
                ],
                holes: Vec::new(),
            },
        ),
        (
            "stadium",
            Profile {
                outer: vec![
                    place.line(mid + radius, half_length),
                    place.arc(mid - radius, half_length, (mid, half_length), true),
                    place.line(mid - radius, -half_length),
                    place.arc(mid + radius, -half_length, (mid, -half_length), true),
                ],
                holes: Vec::new(),
            },
        ),
    ];
    for (name, profile) in profiles {
        let turn = |sweep| revolve_profile(&place.frame, &profile, place.axis(), sweep).unwrap();
        let whole = turn(RevolveSweep::Full);
        let (ahead, behind) = (
            turn(RevolveSweep::Angle(PI)),
            turn(RevolveSweep::Angle(-PI)),
        );
        let united = boolean(&ahead, &behind, BoolOp::Unite);
        if name == "stadium" {
            // Pinned refusal, to flip: where the tube meets the cylinder
            // smoothly, a cap edge of one half ends tangent to the other
            // half's torus, and the engine cannot yet tell that contact
            // from a crossing. Volume and area when fixed: the whole turn.
            assert!(
                matches!(united, Err(BooleanError::AmbiguousGeometry { .. })),
                "{name}: {united:?}"
            );
            continue;
        }
        let united = united.unwrap_or_else(|error| panic!("{name}: {error}"));
        check_brep(&united, Tolerances::default()).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let (expected, actual) = (
            mass_properties(&whole).unwrap(),
            mass_properties(&united).unwrap(),
        );
        assert!(
            (actual.volume - expected.volume).abs() < 1e-10 * expected.volume,
            "{name}: volume {} vs {}",
            actual.volume,
            expected.volume
        );
        assert!(
            (actual.area - expected.area).abs() < 1e-10 * expected.area,
            "{name}: area {} vs {}",
            actual.area,
            expected.area
        );
        assert_eq!(united.faces.len(), whole.faces.len(), "{name}: faces");
        assert_eq!(united.solids.len(), 1, "{name}");
        // Each half is what the whole loses to the other.
        let rest = boolean(&whole, &behind, BoolOp::Subtract)
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        let half = mass_properties(&rest).unwrap();
        assert!(
            (half.volume - 0.5 * expected.volume).abs() < 1e-10 * expected.volume,
            "{name}: half {} of {}",
            half.volume,
            expected.volume
        );
        // The half ball's two flat ends lie in one plane and share the
        // axis, so the engine reports them as one disc.
        let flat_ends_join = name == "ball";
        assert_eq!(
            rest.faces.len(),
            ahead.faces.len() - usize::from(flat_ends_join),
            "{name}: half faces"
        );
    }
}
