//! Generator oracles: `ktopo` primitives, closed-form volumes, tessellation
//! volumes, and X_T exchange.

use core::f64::consts::PI;

use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Point3, Vec3};
use ktopo::check::{CheckOutcome, VerificationGapKind};
use ktopo::store::Store;
use ktopo::transaction::FullCommitRequirement;

use super::{BuildError, Profile, ProfileSegment, block, cylinder, extrude_profile};
use crate::check::check_brep;
use crate::materialize::tests::{
    assert_fast_clean, certified, commit, counts, gap_kinds, mesh_volume,
};

fn frame_at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(x: f64, y: f64) -> ProfileSegment {
    ProfileSegment::Line { to: p(x, y) }
}

fn arc(x: f64, y: f64, cx: f64, cy: f64, ccw: bool) -> ProfileSegment {
    ProfileSegment::Arc {
        to: p(x, y),
        center: p(cx, cy),
        ccw,
    }
}

fn circle(cx: f64, cy: f64, radius: f64) -> Vec<ProfileSegment> {
    vec![ProfileSegment::Circle {
        center: p(cx, cy),
        radius,
    }]
}

/// Stadium between centers `(x0, y)` and `(x1, y)` of radius `r`, ccw.
fn slot(x0: f64, x1: f64, y: f64, r: f64) -> Vec<ProfileSegment> {
    vec![
        line(x1, y - r),
        arc(x1, y + r, x1, y, true),
        line(x0, y + r),
        arc(x0, y - r, x0, y, true),
    ]
}

fn rectangle(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<ProfileSegment> {
    vec![line(x1, y0), line(x1, y1), line(x0, y1), line(x0, y0)]
}

#[test]
fn generated_primitives_match_ktopo_primitives() {
    let frame = frame_at(0.5, -1.0, 2.0);
    let mut store = Store::new();
    let oracle_block = ktopo::make::block(&mut store, &frame, [2.0, 3.0, 4.0]).unwrap();
    let oracle_cylinder = ktopo::make::cylinder(&mut store, &frame, 1.25, 3.0).unwrap();
    let cases = [
        (block(&frame, [2.0, 3.0, 4.0]).unwrap(), oracle_block, 24.0),
        (
            cylinder(&frame, 1.25, 3.0).unwrap(),
            oracle_cylinder,
            PI * 1.25 * 1.25 * 3.0,
        ),
    ];
    for (brep, oracle, exact) in cases {
        check_brep(&brep, Tolerances::default()).unwrap();
        let (bodies, reports) = commit(&mut store, &brep, FullCommitRequirement::RequireValid);
        assert_eq!(reports[0].outcome(), CheckOutcome::Valid);
        assert_eq!(counts(&store, bodies[0]), counts(&store, oracle));
        let (volume, _) = certified(&store, bodies[0]).unwrap();
        let (oracle_volume, _) = certified(&store, oracle).unwrap();
        assert!(
            volume.0 <= exact && exact <= volume.1,
            "{volume:?} vs {exact}"
        );
        assert!(volume.0 <= oracle_volume.1 && oracle_volume.0 <= volume.1);
    }
}

struct Shape {
    name: &'static str,
    profile: Profile,
    /// Closed-form profile area.
    area: f64,
    /// Total length of curved profile boundary.
    curved_length: f64,
    /// Expected `(faces, edges, vertices)`.
    counts: (usize, usize, usize),
    /// Pinned Full outcome and sorted gap kinds at the current proof boundary.
    full: (CheckOutcome, &'static [VerificationGapKind]),
}

fn shapes() -> Vec<Shape> {
    use CheckOutcome::{Indeterminate, Valid};
    use VerificationGapKind as Gap;
    let quarter = 0.5 * PI;
    vec![
        Shape {
            name: "slot",
            profile: Profile {
                outer: slot(-1.0, 1.0, 0.0, 0.5),
                holes: Vec::new(),
            },
            area: 2.0 + PI * 0.25,
            curved_length: PI,
            counts: (6, 12, 8),
            full: (Valid, &[]),
        },
        Shape {
            name: "rounded rectangle",
            profile: Profile {
                outer: vec![
                    line(1.5, -1.0),
                    arc(2.0, -0.5, 1.5, -0.5, true),
                    line(2.0, 0.5),
                    arc(1.5, 1.0, 1.5, 0.5, true),
                    line(-1.5, 1.0),
                    arc(-2.0, 0.5, -1.5, 0.5, true),
                    line(-2.0, -0.5),
                    arc(-1.5, -1.0, -1.5, -0.5, true),
                ],
                holes: Vec::new(),
            },
            area: 8.0 - (4.0 - PI) * 0.25,
            curved_length: 4.0 * quarter * 0.5,
            counts: (10, 24, 16),
            full: (Valid, &[]),
        },
        Shape {
            name: "D-shape",
            profile: Profile {
                outer: vec![line(0.0, 1.0), arc(0.0, -1.0, 0.0, 0.0, true)],
                holes: Vec::new(),
            },
            area: 0.5 * PI,
            curved_length: PI,
            counts: (4, 6, 4),
            full: (Valid, &[]),
        },
        Shape {
            name: "D-shape crossing the angular origin",
            profile: Profile {
                outer: vec![line(0.0, -1.0), arc(0.0, 1.0, 0.0, 0.0, true)],
                holes: Vec::new(),
            },
            area: 0.5 * PI,
            curved_length: PI,
            counts: (4, 6, 4),
            full: (Valid, &[]),
        },
        Shape {
            name: "plate with circular holes",
            profile: Profile {
                outer: rectangle(0.0, 0.0, 6.0, 4.0),
                holes: vec![circle(1.5, 2.0, 0.5), circle(4.5, 2.0, 0.5)],
            },
            area: 24.0 - 2.0 * PI * 0.25,
            curved_length: 2.0 * PI,
            counts: (8, 16, 8),
            full: (Valid, &[]),
        },
        Shape {
            name: "plate with slot hole",
            profile: Profile {
                outer: rectangle(0.0, 0.0, 6.0, 4.0),
                holes: vec![slot(2.0, 4.0, 2.0, 0.5)],
            },
            area: 24.0 - (2.0 + PI * 0.25),
            curved_length: PI,
            counts: (10, 24, 16),
            full: (Valid, &[]),
        },
        Shape {
            name: "annulus",
            profile: Profile {
                outer: circle(0.0, 0.0, 2.0),
                holes: vec![circle(0.0, 0.0, 1.0)],
            },
            area: 3.0 * PI,
            curved_length: 6.0 * PI,
            counts: (4, 4, 0),
            full: (
                Indeterminate,
                &[Gap::ShellOrientation, Gap::ShellSelfIntersection],
            ),
        },
        Shape {
            name: "disk",
            profile: Profile {
                outer: circle(0.25, -0.5, 1.5),
                holes: Vec::new(),
            },
            area: PI * 2.25,
            curved_length: 3.0 * PI,
            counts: (3, 2, 0),
            full: (Valid, &[]),
        },
    ]
}

#[test]
fn extruded_profiles_materialize_with_pinned_full_outcomes() {
    let frame = frame_at(1.0, 2.0, -0.5);
    let height = 0.75;
    let chord = 1.0e-2;
    let mut measured = Vec::new();
    for shape in shapes() {
        let brep = extrude_profile(&frame, &shape.profile, height)
            .unwrap_or_else(|error| panic!("{}: {error:?}", shape.name));
        check_brep(&brep, Tolerances::default())
            .unwrap_or_else(|error| panic!("{}: {error:?}", shape.name));
        let mut store = Store::new();
        let (bodies, reports) =
            commit(&mut store, &brep, FullCommitRequirement::AllowIndeterminate);
        let body = bodies[0];
        assert_fast_clean(&store, body);
        assert_eq!(counts(&store, body), shape.counts, "{}", shape.name);
        measured.push((shape.name, reports[0].outcome(), gap_kinds(&reports[0])));

        let exact = shape.area * height;
        let mesh = mesh_volume(&store, body, chord);
        // Inscribed chords of sagitta <= chord lose at most chord * length
        // of area per unit height.
        let bound = height * shape.curved_length * chord + 1.0e-9 * exact.max(1.0);
        assert!(
            (mesh - exact).abs() <= bound,
            "{}: mesh {mesh} vs exact {exact} (bound {bound})",
            shape.name
        );
        if reports[0].outcome() == CheckOutcome::Valid {
            let (volume, _) = certified(&store, body)
                .unwrap_or_else(|| panic!("{}: Full-valid body must certify", shape.name));
            assert!(
                volume.0 - 1.0e-9 <= exact && exact <= volume.1 + 1.0e-9,
                "{}: {volume:?} vs {exact}",
                shape.name
            );
        }

        let text = kxt::export_text(&store, body).unwrap();
        let mut imported = Store::new();
        let reconstruction = kxt::import(text.as_bytes(), &mut imported)
            .unwrap_or_else(|error| panic!("{}: X_T re-import failed: {error:?}", shape.name));
        let [copy] = reconstruction.bodies[..] else {
            panic!("{}: X_T must carry one body", shape.name)
        };
        assert_fast_clean(&imported, copy);
        assert_eq!(counts(&imported, copy), shape.counts, "{}", shape.name);
    }
    let expected: Vec<_> = shapes()
        .into_iter()
        .map(|shape| (shape.name, shape.full.0, shape.full.1.to_vec()))
        .collect();
    assert_eq!(measured, expected);
}

#[test]
fn invalid_profiles_are_refused_with_specific_errors() {
    let frame = frame_at(0.0, 0.0, 0.0);
    let square = rectangle(0.0, 0.0, 4.0, 4.0);
    let refuse = |outer: Vec<ProfileSegment>, holes: Vec<Vec<ProfileSegment>>| {
        extrude_profile(&frame, &Profile { outer, holes }, 1.0).unwrap_err()
    };
    assert_eq!(
        refuse(Vec::new(), Vec::new()),
        BuildError::EmptyLoop { loop_index: 0 }
    );
    assert_eq!(
        refuse(vec![line(1.0, 0.0)], Vec::new()),
        BuildError::TooFewSegments { loop_index: 0 }
    );
    let bowtie = refuse(
        vec![
            line(4.0, 4.0),
            line(4.0, 0.0),
            line(0.0, 2.0),
            line(0.0, 0.0),
        ],
        Vec::new(),
    );
    assert!(
        matches!(bowtie, BuildError::SelfIntersection { loop_index: 0, .. }),
        "{bowtie:?}"
    );
    assert_eq!(
        refuse(
            vec![
                line(2.0, 0.0),
                line(4.0, 0.0),
                line(4.0, 4.0),
                line(0.0, 0.0)
            ],
            Vec::new()
        ),
        BuildError::CollinearJoin {
            loop_index: 0,
            segment: 1
        }
    );
    assert_eq!(
        refuse(square.clone(), vec![circle(5.0, 5.0, 0.5)]),
        BuildError::HoleOutsideOuter { hole: 0 }
    );
    assert_eq!(
        refuse(square.clone(), vec![circle(4.0, 2.0, 0.5)]),
        BuildError::LoopsIntersect {
            first_loop: 0,
            second_loop: 1
        }
    );
    assert_eq!(
        refuse(
            square.clone(),
            vec![circle(2.0, 2.0, 1.0), circle(2.0, 2.0, 0.5)]
        ),
        BuildError::NestedHoles {
            first: 0,
            second: 1
        }
    );
    assert_eq!(
        refuse(
            vec![line(1.0, 0.0), arc(0.0, 0.5, 0.0, 0.0, true)],
            Vec::new()
        ),
        BuildError::ArcRadiusMismatch {
            loop_index: 0,
            segment: 1
        }
    );
    assert_eq!(
        refuse(vec![line(f64::NAN, 0.0), line(1.0, 1.0)], Vec::new()),
        BuildError::NonFinite {
            loop_index: 0,
            segment: 0
        }
    );
    assert_eq!(
        refuse(
            vec![
                line(2.0, 0.0),
                ProfileSegment::Circle {
                    center: p(0.0, 0.0),
                    radius: 1.0
                }
            ],
            Vec::new()
        ),
        BuildError::CircleNotAlone {
            loop_index: 0,
            segment: 1
        }
    );
    // A clockwise outer loop is normalized, not refused.
    let clockwise: Vec<ProfileSegment> = vec![
        line(0.0, 4.0),
        line(4.0, 4.0),
        line(4.0, 0.0),
        line(0.0, 0.0),
    ];
    let brep = extrude_profile(
        &frame,
        &Profile {
            outer: clockwise,
            holes: Vec::new(),
        },
        1.0,
    )
    .unwrap();
    check_brep(&brep, Tolerances::default()).unwrap();
    assert_eq!(
        extrude_profile(
            &frame,
            &Profile {
                outer: square,
                holes: Vec::new()
            },
            0.0
        ),
        Err(BuildError::InvalidDimension("extrusion height"))
    );
}
