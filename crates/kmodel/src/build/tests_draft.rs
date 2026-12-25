//! Drafted and two-sided extrusions and mitred offsets against the exact
//! polynomial of the offset area.
//!
//! The area of a mitred offset by `d` is `A + P d + K d²`: `P` is the
//! length of the boundary, and `K` adds `tan(φ/2)` for a corner of signed
//! turn `φ` and half the signed sweep of an arc. Volume, side area and
//! centroid height of a drafted solid integrate it.

use core::f64::consts::PI;

use kcore::math::sincos;
use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::Point2;
use ktopo::store::Store;
use ktopo::transaction::FullCommitRequirement;

use super::tests_profile::frames;
use super::{
    BuildError, Draft, DraftPlane, ExtrudeExtent, Extrusion, Profile, ProfileSegment,
    extrude_profile, extrude_traced, mitre_profile,
};
use crate::brep::BrepSurface;
use crate::check::check_brep;
use crate::materialize::tests::{assert_fast_clean, commit};
use crate::measure;

fn line(x: f64, y: f64) -> ProfileSegment {
    ProfileSegment::Line {
        to: Point2::new(x, y),
    }
}

fn arc(x: f64, y: f64, cx: f64, cy: f64, ccw: bool) -> ProfileSegment {
    ProfileSegment::Arc {
        to: Point2::new(x, y),
        center: Point2::new(cx, cy),
        ccw,
    }
}

fn circle(cx: f64, cy: f64, radius: f64) -> Vec<ProfileSegment> {
    vec![ProfileSegment::Circle {
        center: Point2::new(cx, cy),
        radius,
    }]
}

fn rectangle(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<ProfileSegment> {
    vec![line(x1, y0), line(x1, y1), line(x0, y1), line(x0, y0)]
}

/// Name, profile, and `[A, P, K]`.
fn shapes() -> Vec<(&'static str, Profile, [f64; 3])> {
    let solid = |outer| Profile {
        outer,
        holes: Vec::new(),
    };
    let tan60 = 3.0_f64.sqrt();
    vec![
        (
            "rectangle",
            solid(rectangle(-1.0, -2.0, 3.0, 1.0)),
            [12.0, 14.0, 4.0],
        ),
        (
            "L with a reflex corner",
            solid(vec![
                line(4.0, 0.0),
                line(4.0, 1.5),
                line(1.5, 1.5),
                line(1.5, 5.0),
                line(0.0, 5.0),
                line(0.0, 0.0),
            ]),
            [6.0 + 1.5 * 3.5, 18.0, 4.0],
        ),
        (
            "equilateral triangle, clockwise",
            solid(vec![line(2.0, 2.0 * tan60), line(4.0, 0.0), line(0.0, 0.0)]),
            // Three turns of 120 degrees.
            [4.0 * tan60, 12.0, 3.0 * tan60],
        ),
        (
            "rounded rectangle with a round and a slot hole",
            Profile {
                outer: vec![
                    line(5.0, 0.0),
                    arc(6.0, 1.0, 5.0, 1.0, true),
                    line(6.0, 3.0),
                    arc(5.0, 4.0, 5.0, 3.0, true),
                    line(1.0, 4.0),
                    arc(0.0, 3.0, 1.0, 3.0, true),
                    line(0.0, 1.0),
                    arc(1.0, 0.0, 1.0, 1.0, true),
                ],
                holes: vec![
                    circle(4.5, 2.0, 0.75),
                    vec![
                        line(2.5, 1.5),
                        arc(2.5, 2.5, 2.5, 2.0, true),
                        line(1.5, 2.5),
                        arc(1.5, 1.5, 1.5, 2.0, true),
                    ],
                ],
            },
            [
                24.0 - (4.0 - PI) - PI * 0.5625 - (1.0 + 0.25 * PI),
                12.0 + 2.0 * PI + 1.5 * PI + 2.0 + PI,
                -PI,
            ],
        ),
        (
            "tangent S of arcs",
            // A band of width 1 between concentric arcs that change side.
            solid(vec![
                line(3.0, 0.0),
                arc(5.0, 2.0, 3.0, 2.0, true),
                arc(6.0, 3.0, 6.0, 2.0, false),
                line(8.0, 3.0),
                line(8.0, 4.0),
                line(6.0, 4.0),
                arc(4.0, 2.0, 6.0, 2.0, true),
                arc(3.0, 1.0, 3.0, 2.0, false),
                line(0.0, 1.0),
                line(0.0, 0.0),
            ]),
            [
                3.0 + 2.0 + 2.0 * 0.25 * PI * 3.0,
                10.0 + 2.0 + 2.0 * 0.5 * PI * 3.0,
                4.0,
            ],
        ),
        (
            "disc",
            solid(circle(0.5, -0.25, 2.0)),
            [4.0 * PI, 4.0 * PI, PI],
        ),
    ]
}

/// Integrals of the section over one band: heights `h`, offsets linear from
/// `d0` to `d1`. Returns volume, first height moment about the band's
/// start, and the integral of the boundary length.
fn band([a, p, k]: [f64; 3], h: f64, d0: f64, d1: f64) -> [f64; 3] {
    let s = d1 - d0;
    // Coefficients of the area in t = z / h.
    let c = [a + p * d0 + k * d0 * d0, (p + 2.0 * k * d0) * s, k * s * s];
    [
        h * (c[0] + c[1] / 2.0 + c[2] / 3.0),
        h * h * (c[0] / 2.0 + c[1] / 3.0 + c[2] / 4.0),
        h * (p + k * (d0 + d1)),
    ]
}

#[test]
fn drafted_and_two_sided_extrusions_match_the_offset_polynomial() {
    let degree = PI / 180.0;
    let mut worst = [0.0_f64; 3];
    for frame in frames() {
        for (name, profile, area) in shapes() {
            for (backward, forward) in [(0.0, 1.0), (0.6, 0.6), (0.25, 0.75), (0.5, 0.0)] {
                for angle in [0.0, 1.0 * degree, 10.0 * degree, -15.0 * degree] {
                    for plane in [DraftPlane::Through, DraftPlane::Split] {
                        let extent = if backward == forward {
                            ExtrudeExtent::Symmetric(backward + forward)
                        } else {
                            ExtrudeExtent::TwoSided { forward, backward }
                        };
                        let draft = Draft { angle, plane };
                        let extrusion = Extrusion {
                            extent,
                            draft: Some(draft),
                        };
                        let built = extrude_traced(&frame, &profile, &extrusion)
                            .unwrap_or_else(|error| panic!("{name} {extrusion:?}: {error:?}"));
                        let brep = built.brep;
                        check_brep(&brep, Tolerances::default()).unwrap();
                        let (sin, cos) = sincos(angle);
                        let tan = sin / cos;
                        let back = match plane {
                            DraftPlane::Through => tan * backward,
                            DraftPlane::Split => -tan * backward,
                        };
                        let low = band(area, backward, back, 0.0);
                        let high = band(area, forward, 0.0, -tan * forward);
                        let volume = low[0] + high[0];
                        let caps =
                            [back, -tan * forward].map(|d| area[0] + area[1] * d + area[2] * d * d);
                        let surface = caps[0] + caps[1] + (low[2] + high[2]) / cos;
                        let height = (low[1] - backward * low[0] + high[1]) / volume;
                        let got = measure::volume(&brep).unwrap();
                        let got_area = measure::area(&brep).unwrap();
                        let centroid = measure::mass_properties(&brep).unwrap().centroid;
                        let got_height = (centroid - frame.origin()).dot(frame.z());
                        let errors = [
                            (got - volume).abs() / volume,
                            (got_area - surface).abs() / surface,
                            (got_height - height).abs(),
                        ];
                        for (worst, error) in worst.iter_mut().zip(errors) {
                            assert!(error <= 1.0e-11, "{name} {extrusion:?}: {errors:?}");
                            *worst = worst.max(error);
                        }
                        let bands = if angle != 0.0
                            && plane == DraftPlane::Split
                            && back != 0.0
                            && forward != 0.0
                        {
                            2
                        } else {
                            1
                        };
                        let segments =
                            profile.outer.len() + profile.holes.iter().map(Vec::len).sum::<usize>();
                        assert_eq!(brep.faces.len(), 2 + bands * segments, "{name}");
                    }
                }
            }
        }
    }
    println!("worst volume, area, centroid height errors: {worst:?}");
}

#[test]
fn drafted_solids_lower_to_fast_valid_bodies() {
    for frame in frames() {
        for (name, profile, _) in shapes() {
            for plane in [DraftPlane::Through, DraftPlane::Split] {
                let extrusion = Extrusion {
                    extent: ExtrudeExtent::Symmetric(1.0),
                    draft: Some(Draft { angle: 0.1, plane }),
                };
                let brep = extrude_traced(&frame, &profile, &extrusion).unwrap().brep;
                let mut store = Store::new();
                let (bodies, reports) =
                    commit(&mut store, &brep, FullCommitRequirement::AllowIndeterminate);
                assert_fast_clean(&store, bodies[0]);
                assert!(reports[0].faults.is_empty(), "{name}: {:?}", reports[0]);
            }
        }
    }
}

/// Without draft the generator is the plain extrusion, moved back.
#[test]
fn an_undrafted_extrusion_is_the_plain_one() {
    let (_, profile, _) = &shapes()[3];
    let frame = Frame::world();
    let straight = |extent| {
        extrude_traced(
            &frame,
            profile,
            &Extrusion {
                extent,
                draft: None,
            },
        )
        .unwrap()
        .brep
    };
    assert_eq!(
        straight(ExtrudeExtent::Forward(2.0)),
        extrude_profile(&frame, profile, 2.0).unwrap()
    );
    let back = frame.with_origin(frame.point_at(0.0, 0.0, -1.0));
    assert_eq!(
        straight(ExtrudeExtent::Symmetric(2.0)),
        extrude_profile(&back, profile, 2.0).unwrap()
    );
}

#[test]
fn drafts_that_leave_the_carriers_or_collapse_are_refused_by_type() {
    let half_disc = vec![line(1.0, 0.0), arc(-1.0, 0.0, 0.0, 0.0, true)];
    let same_way = vec![arc(0.0, 1.0, 0.0, 0.0, true), arc(1.0, 0.0, 1.0, 1.0, true)];
    let (sin, cos) = sincos(PI / 6.0);
    // A corner between arcs bending opposite ways.
    let lune = vec![
        arc(-cos, -sin, 0.0, 0.0, true),
        arc(cos, -sin, 0.0, -2.0 * sin, false),
    ];
    let hourglass = vec![
        line(0.0, 0.2),
        line(4.0, -3.0),
        line(4.0, 3.0),
        line(0.0, 0.3),
        line(-4.0, 3.0),
        line(-4.0, -3.0),
    ];
    let draft = |angle: f64, height: f64| Extrusion {
        extent: ExtrudeExtent::Forward(height),
        draft: Some(Draft {
            angle,
            plane: DraftPlane::Through,
        }),
    };
    let corner = |vertex| BuildError::CornerNotMitred {
        loop_index: 0,
        vertex,
    };
    let collapse = |loop_index, segment| BuildError::SectionCollapses {
        loop_index,
        segment,
    };
    let solid = |outer: &[ProfileSegment]| Profile {
        outer: outer.to_vec(),
        holes: Vec::new(),
    };
    let plate = |radius: f64| Profile {
        outer: rectangle(0.0, 0.0, 4.0, 4.0),
        holes: vec![circle(2.0, 2.0, radius)],
    };
    let eighth = 0.25 * PI;
    let cases = [
        ("half disc", solid(&half_disc), draft(0.1, 1.0), corner(0)),
        ("lens", solid(&same_way), draft(0.1, 1.0), corner(0)),
        ("lune", solid(&lune), draft(0.1, 0.1), corner(0)),
        // The section would be a point at height 2, a segment at 1.5.
        (
            "pyramid",
            solid(&rectangle(0.0, 0.0, 4.0, 4.0)),
            draft(eighth, 2.0),
            collapse(0, 0),
        ),
        (
            "beyond the ridge",
            solid(&rectangle(0.0, 0.0, 4.0, 3.0)),
            draft(eighth, 5.0),
            collapse(0, 0),
        ),
        (
            "hole closes",
            plate(0.5),
            draft(-eighth, 0.75),
            collapse(1, 0),
        ),
        (
            "hole meets the side",
            plate(1.5),
            draft(eighth, 0.3),
            collapse(0, 0),
        ),
        // The neck closes long before the end section is reached.
        (
            "neck",
            solid(&hourglass),
            draft(eighth, 0.5),
            collapse(0, 0),
        ),
        (
            "right angle",
            plate(1.0),
            draft(0.5 * PI, 0.3),
            BuildError::InvalidDimension("draft angle"),
        ),
        (
            "no height",
            plate(1.0),
            draft(0.1, 0.0),
            BuildError::InvalidDimension("extrusion height"),
        ),
    ];
    for frame in frames() {
        for (name, profile, extrusion, expected) in &cases {
            assert_eq!(
                extrude_traced(&frame, profile, extrusion).map(|_| ()),
                Err(*expected),
                "{name}"
            );
        }
    }
    // Just short of the ridge of a 4 x 3 rectangle at height 1.5.
    let roof = extrude_traced(
        &Frame::world(),
        &solid(&rectangle(0.0, 0.0, 4.0, 3.0)),
        &draft(eighth, 1.5 - 1.0e-6),
    )
    .unwrap();
    let exact = band([12.0, 14.0, 4.0], 1.5, 0.0, -1.5)[0];
    assert!((measure::volume(&roof.brep).unwrap() - exact).abs() < 2.0e-6);
    assert!(
        roof.brep
            .surfaces
            .iter()
            .all(|surface| matches!(surface, BrepSurface::Plane(_)))
    );
}

#[test]
fn mitred_offsets_keep_the_segments_and_follow_the_polynomial() {
    let mut worst = 0.0_f64;
    for (name, profile, [a, p, k]) in shapes() {
        for distance in [-0.2, -0.05, 0.0, 0.1, 0.3] {
            let offset = mitre_profile(&profile, distance)
                .unwrap_or_else(|error| panic!("{name} {distance}: {error:?}"));
            assert_eq!(offset.outer.len(), profile.outer.len());
            assert_eq!(offset.holes.len(), profile.holes.len());
            let brep = extrude_profile(&Frame::world(), &offset, 1.0).unwrap();
            let exact = a + p * distance + k * distance * distance;
            let error = (measure::volume(&brep).unwrap() - exact).abs() / exact;
            assert!(error <= 1.0e-12, "{name} {distance}: {error:e}");
            worst = worst.max(error);
        }
    }
    println!("worst area error: {worst:e}");
}

#[test]
fn mitred_offsets_keep_the_order_and_direction_of_every_loop() {
    // Outer loop clockwise, hole counter-clockwise: both against the
    // normalized orientation.
    let profile = Profile {
        outer: vec![
            line(0.0, 0.0),
            line(0.0, 3.0),
            line(4.0, 3.0),
            line(4.0, 0.0),
        ],
        holes: vec![vec![
            line(1.0, 1.0),
            line(2.0, 1.0),
            line(2.0, 2.0),
            line(1.0, 2.0),
        ]],
    };
    let expected = Profile {
        outer: vec![
            line(-0.25, -0.25),
            line(-0.25, 3.25),
            line(4.25, 3.25),
            line(4.25, -0.25),
        ],
        holes: vec![vec![
            line(1.25, 1.25),
            line(1.75, 1.25),
            line(1.75, 1.75),
            line(1.25, 1.75),
        ]],
    };
    assert_eq!(mitre_profile(&profile, 0.25), Ok(expected));
    let mut turned = profile;
    turned.outer.reverse();
    turned.holes[0].reverse();
    let offset = mitre_profile(&turned, 0.25).unwrap();
    assert_eq!(offset.outer[0], line(4.25, -0.25));
    assert_eq!(offset.holes[0][0], line(1.25, 1.75));
}
