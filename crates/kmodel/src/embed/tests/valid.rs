//! Completeness: solids of every producer of the crate are certified. The
//! solids themselves are proven right elsewhere, against OpenCascade or
//! closed forms; here each count is exact, so a new refusal shows.

use core::f64::consts::PI;

use super::*;
use crate::blend::tests_occt as blends;
use crate::boolean::tests::occt;
use crate::brep::EdgeSpan;
use crate::build::{
    RevolveAxis, RevolveSweep, cone, revolve_profile, sphere, sweep_profile, torus,
};
use crate::offset::{offset_faces, shell, shell_outward};

/// Certify every solid as built and in the tilted placement.
fn all_certified(solids: &[(String, Brep)]) {
    let [_, tilt] = placements();
    let failed: Vec<String> = solids
        .iter()
        .flat_map(|(what, brep)| {
            let moved = transform(brep, &tilt).unwrap();
            [("as built", check(brep)), ("tilted", check(&moved))]
                .into_iter()
                .filter_map(move |(how, r)| r.err().map(|e| format!("{what} {how}: {e}")))
        })
        .collect();
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The non-empty results of a CSG case file.
fn csg(text: &str) -> Vec<(String, Brep)> {
    occt::parse_cases(text)
        .into_iter()
        .filter_map(|(name, steps)| Some((name, occt::run_case(&steps).ok()?)))
        .filter(|(_, brep)| !brep.solids.is_empty())
        .collect()
}

#[test]
fn boolean_corpora_are_certified() {
    let solids = csg(include_str!("../../../tests/fixtures/csg/cases.txt"));
    assert_eq!(solids.len(), 269);
    all_certified(&solids);
}

#[test]
fn revolved_boolean_corpora_are_certified() {
    let solids = csg(include_str!(
        "../../../tests/fixtures/csg/cases_revolved.txt"
    ));
    assert_eq!(solids.len(), 379);
    all_certified(&solids);
}

#[test]
fn even_blend_corpora_are_certified() {
    blends_are_certified(0, 314);
}

#[test]
fn odd_blend_corpora_are_certified() {
    blends_are_certified(1, 315);
}

/// Every second blend case from `first`, `count` of which give a solid.
fn blends_are_certified(first: usize, count: usize) {
    let text = include_str!("../../../tests/fixtures/blend/cases.txt");
    let cases = blends::parse(text);
    // Blending dominates; share it out.
    let counts: Vec<usize> = std::thread::scope(|scope| {
        let workers: Vec<_> = (0..8)
            .map(|k| {
                let mine = cases.iter().skip(first + 2 * k).step_by(16);
                scope.spawn(|| {
                    let solids: Vec<(String, Brep)> = mine
                        .filter_map(|case| match blends::run(case) {
                            blends::Outcome::Solid(solid, _) => Some((case.name.clone(), solid)),
                            _ => None,
                        })
                        .collect();
                    all_certified(&solids);
                    solids.len()
                })
            })
            .collect();
        workers.into_iter().map(|w| w.join().unwrap()).collect()
    });
    assert_eq!(counts.iter().sum::<usize>(), count);
}

fn stadium(l: f64, r: f64) -> Vec<ProfileSegment> {
    let arc = |x: f64, y: f64, cx: f64| ProfileSegment::Arc {
        to: Point2::new(x, y),
        center: Point2::new(cx, 0.0),
        ccw: true,
    };
    let line = |x: f64, y: f64| ProfileSegment::Line {
        to: Point2::new(x, y),
    };
    vec![line(l, -r), arc(l, r, l), line(-l, r), arc(-l, -r, -l)]
}

const ELL: [(f64, f64); 6] = [
    (0.0, 0.0),
    (3.0, 0.0),
    (3.0, 1.0),
    (1.0, 1.0),
    (1.0, 2.0),
    (0.0, 2.0),
];

fn sections() -> Vec<(&'static str, Profile)> {
    vec![
        ("ell", profile(polygon(&ELL), vec![])),
        ("disc", profile(circle(0.1, 0.0, 0.5), vec![])),
        (
            "tube",
            profile(circle(0.0, 0.1, 0.5), vec![circle(0.0, 0.1, 0.3)]),
        ),
        (
            "drilled",
            profile(
                polygon(&[(-0.5, -0.4), (0.5, -0.4), (0.5, 0.4), (-0.5, 0.4)]),
                vec![circle(-0.2, 0.0, 0.1), circle(0.2, 0.1, 0.15)],
            ),
        ),
        ("stadium", profile(stadium(0.3, 0.2), vec![])),
        (
            "slotted",
            profile(circle(0.0, 0.0, 0.6), vec![stadium(0.2, 0.1)]),
        ),
    ]
}

#[test]
fn primitives_extrusions_and_revolves_are_certified() {
    let w = Frame::world();
    let mut solids: Vec<(String, Brep)> = vec![
        ("block".into(), bx([0.0; 3], [1.0, 2.0, 3.0])),
        ("cylinder".into(), cylinder(&w, 1.0, 2.0).unwrap()),
        ("sphere".into(), sphere(&w, 1.0).unwrap()),
        ("torus".into(), torus(&w, 2.0, 0.5).unwrap()),
        ("cone".into(), cone(&w, 1.0, 0.3, 2.0).unwrap()),
    ];
    for (name, section) in sections() {
        solids.push((
            format!("extruded {name}"),
            extrude_profile(&w, &section, 1.5).unwrap(),
        ));
        let axis = |x: f64| RevolveAxis {
            origin: Point2::new(x, 0.0),
            direction: Vec2::new(0.0, 1.0),
        };
        for sweep in [
            RevolveSweep::Full,
            RevolveSweep::Angle(0.7),
            RevolveSweep::Angle(PI),
            RevolveSweep::Angle(5.5),
        ] {
            solids.push((
                format!("revolved {name} {sweep:?}"),
                revolve_profile(&w, &section, axis(-1.5), sweep).unwrap(),
            ));
        }
    }
    // Mirrored and scaled copies.
    let mirror = Transform::reflection(v3(0.2, 0.0, 0.0), v3(1.0, 2.0, 0.5)).unwrap();
    let scale = Transform::scaling(v3(1.0, 0.0, 0.0), 0.01).unwrap();
    for (name, brep) in solids.clone() {
        for (how, t) in [("mirrored", &mirror), ("scaled", &scale)] {
            solids.push((format!("{name} {how}"), transform(&brep, t).unwrap()));
        }
    }
    assert_eq!(solids.len(), 105);
    all_certified(&solids);
}

#[test]
fn sweeps_are_certified() {
    let line = |length: f64| PathPiece::Line { length };
    let arc = |radius: f64, angle: f64, x: f64, y: f64| PathPiece::Arc {
        radius,
        angle,
        toward: Vec2::new(x, y),
    };
    let quarter = arc(1.5, 0.5 * PI, 1.0, 0.0);
    let paths: [(&str, Vec<PathPiece>); 6] = [
        ("elbow", vec![line(1.0), arc(1.2, 1.3, 1.0, 0.0), line(0.8)]),
        (
            "s-bend",
            vec![
                line(1.0),
                arc(1.2, 0.5 * PI, 1.0, 0.0),
                arc(1.5, PI / 3.0, -1.0, 0.0),
                line(0.8),
            ],
        ),
        (
            "three-dimensional",
            vec![
                line(1.0),
                arc(1.5, 1.0, 1.0, 0.0),
                line(0.5),
                arc(1.5, 0.8, 0.0, 1.0),
                line(1.0),
            ],
        ),
        (
            "oblique",
            vec![arc(2.0, 1.0, 0.6, 0.8), arc(2.5, 0.9, -0.8, 0.6)],
        ),
        (
            "racetrack",
            vec![
                line(2.0),
                arc(1.5, PI, 1.0, 0.0),
                line(2.0),
                arc(1.5, PI, 1.0, 0.0),
            ],
        ),
        (
            "rounded frame",
            vec![
                line(2.0),
                quarter,
                line(1.0),
                quarter,
                line(2.0),
                quarter,
                line(1.0),
                quarter,
            ],
        ),
    ];
    let mut solids = Vec::new();
    for (name, section) in sections().into_iter().filter(|(name, _)| *name != "ell") {
        for (path, pieces) in &paths {
            // The generator refuses closed paths for sections with holes.
            let closed = ["racetrack", "rounded frame"].contains(path);
            if closed && !section.holes.is_empty() {
                continue;
            }
            for (at, frame) in [("world", Frame::world()), ("oblique", tilted())] {
                let brep = sweep_profile(&frame, &section, pieces).unwrap();
                solids.push((format!("{name} {path} {at}"), brep));
            }
        }
    }
    assert_eq!(solids.len(), 48);
    all_certified(&solids);
}

#[test]
fn offsets_and_shells_are_certified() {
    let w = Frame::world();
    let up = v3(0.0, 0.0, 1.0);
    let boss = unite(
        &bx([-3.0, -3.0, 0.0], [3.0, 3.0, 1.0]),
        &rod(v3(0.5, 0.0, 0.5), up, 1.0, 1.5),
    );
    let drilled = profile(
        polygon(&[(0.0, 0.0), (6.0, 0.0), (6.0, 4.0), (0.0, 4.0)]),
        vec![circle(2.5, 2.0, 0.75)],
    );
    let bases: Vec<(&str, Brep, f64)> = vec![
        ("block", bx([0.0; 3], [4.0, 3.0, 2.0]), 2.0),
        ("rod", rod(v3(0.0, 0.0, 0.0), up, 2.0, 3.0), 3.0),
        ("frustum", cone(&w, 2.0, 1.2, 2.0).unwrap(), 2.0),
        ("ball", sphere(&w, 2.0).unwrap(), f64::NAN),
        ("ring", torus(&w, 3.0, 1.0).unwrap(), f64::NAN),
        ("ell", extruded(&ELL, 2.0), 2.0),
        (
            "stadium",
            extrude_profile(&w, &profile(stadium(2.0, 1.0), vec![]), 2.0).unwrap(),
            2.0,
        ),
        ("plate", extrude_profile(&w, &drilled, 1.5).unwrap(), 1.5),
        ("boss", boss, 2.0),
    ];
    let mut solids = Vec::new();
    for (name, base, top) in &bases {
        let all: Vec<FaceIx> = (0..base.faces.len()).map(FaceIx).collect();
        for by in [0.1, -0.1] {
            let offsets: Vec<(FaceIx, f64)> = all.iter().map(|&f| (f, by)).collect();
            let grown = offset_faces(base, &offsets).unwrap();
            solids.push((format!("{name} grown {by}"), grown));
        }
        let mut open = vec![vec![]];
        if top.is_finite() {
            let found = (0..base.faces.len()).find(|&f| {
                let face = &base.faces[f];
                matches!(&base.surfaces[face.surface.0], BrepSurface::Plane(p)
                    if (p.frame().origin().z - top).abs() < 1e-9
                        && p.frame().z().z.abs() > 0.9)
            });
            open.push(vec![FaceIx(found.expect("top"))]);
        }
        for open in open {
            for (how, made) in [
                ("inward", shell(base, &open, 0.15)),
                ("outward", shell_outward(base, &open, 0.15)),
            ] {
                solids.push((
                    format!("{name} shelled {how} {}", open.len()),
                    made.unwrap(),
                ));
            }
        }
    }
    assert_eq!(solids.len(), 50);
    all_certified(&solids);
}

/// The octants of a rounded box, on spheres whose frames are turned by an
/// eighth so that their circles run through every axis and diagonal.
#[test]
fn ball_corners_in_any_frame_are_certified() {
    use crate::blend::{EdgeBlend, blend_edges};
    let brick = bx([0.0; 3], [4.0, 3.0, 2.0]);
    let every: Vec<EdgeIx> = (0..brick.edges.len()).map(EdgeIx).collect();
    let round = blend_edges(&brick, &every, EdgeBlend::Fillet { radius: 0.3 }).unwrap();
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let mut solids = Vec::new();
    for (k, (z, x)) in [
        (v3(0.0, h, h), v3(1.0, 0.0, 0.0)),
        (v3(h, 0.0, h), v3(0.0, 1.0, 0.0)),
        (v3(h, h, 0.0), v3(0.0, 0.0, 1.0)),
        (v3(0.0, 0.6, 0.8), v3(0.0, 0.8, -0.6)),
    ]
    .into_iter()
    .enumerate()
    {
        let mut turned = round.clone();
        let mut count = 0;
        for s in &mut turned.surfaces {
            if let BrepSurface::Sphere(ball) = s {
                let frame = Frame::new(ball.frame().origin(), z, x).unwrap();
                *s =
                    BrepSurface::Sphere(kgeom::surface::Sphere::new(frame, ball.radius()).unwrap());
                count += 1;
            }
        }
        assert_eq!(count, 8);
        solids.push((format!("turned {k}"), turned));
    }
    all_certified(&solids);
}

/// Paths that turn by more than half a turn.
pub(super) fn bends() -> Vec<(&'static str, Vec<PathPiece>)> {
    let line = |length: f64| PathPiece::Line { length };
    let arc = |radius: f64, angle: f64, x: f64, y: f64| PathPiece::Arc {
        radius,
        angle,
        toward: Vec2::new(x, y),
    };
    vec![
        (
            "hook",
            vec![line(4.0), arc(2.0, 1.5 * PI, 1.0, 0.0), line(0.8)],
        ),
        (
            "oblique hook",
            vec![line(1.0), arc(2.0, 1.3 * PI, 0.6, 0.8), line(1.5)],
        ),
        (
            "two hooks",
            vec![arc(2.0, 1.4 * PI, 1.0, 0.0), arc(2.2, 1.2 * PI, -1.0, 0.0)],
        ),
        (
            "knot",
            vec![arc(2.0, 1.2 * PI, 1.0, 0.0), arc(2.0, 1.2 * PI, 0.0, 1.0)],
        ),
    ]
}

/// Bends of more than half a turn: no plane separates such a bend from the
/// straight, or from the bend out of its plane, that it runs into.
#[test]
fn bends_beyond_half_a_turn_are_certified() {
    let paths = bends();
    // Every path with one section, every section once: the producer itself
    // certifies the solid as built, so the tilted copy is what is left.
    let [_, tilt] = placements();
    let sections = sections();
    let mut count = 0;
    for (section, path) in [
        ("disc", "hook"),
        ("disc", "oblique hook"),
        ("disc", "two hooks"),
        ("disc", "knot"),
        ("tube", "hook"),
        ("drilled", "oblique hook"),
        ("stadium", "two hooks"),
        ("slotted", "hook"),
    ] {
        let (_, profile) = sections.iter().find(|(name, _)| *name == section).unwrap();
        let (_, pieces) = paths.iter().find(|(name, _)| *name == path).unwrap();
        let brep = sweep_profile(&Frame::world(), profile, pieces);
        let brep = brep.unwrap_or_else(|e| panic!("{section} {path}: {e:?}"));
        let tilted = check(&transform(&brep, &tilt).unwrap());
        assert!(tilted.is_ok(), "{section} {path} tilted: {tilted:?}");
        count += 1;
    }
    assert_eq!(count, 8);
}

#[test]
fn hundreds_of_faces_are_certified() {
    // A prism with 120 sides and a plate with an 8 × 8 grid of holes.
    let ring: Vec<(f64, f64)> = (0..120)
        .map(|k| kcore::math::sincos(k as f64 * PI / 60.0))
        .map(|(s, c)| (10.0 * c, 10.0 * s))
        .collect();
    let holes = (0..64)
        .map(|k| circle(1.0 + 2.0 * (k % 8) as f64, 1.0 + 2.0 * (k / 8) as f64, 0.6))
        .collect();
    let plate = profile(
        polygon(&[(0.0, 0.0), (16.0, 0.0), (16.0, 16.0), (0.0, 16.0)]),
        holes,
    );
    let plate = extrude_profile(&Frame::world(), &plate, 1.0).unwrap();
    assert!(plate.edges.iter().any(|e| e.span == EdgeSpan::Ring));
    all_certified(&[
        ("120 sides".into(), extruded(&ring, 3.0)),
        ("64 holes".into(), plate),
    ]);
}
