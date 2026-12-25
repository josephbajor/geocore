//! Lofts, sweeps along paths and springs against OpenCascade, and through
//! the store.
//!
//! The default suite takes a part of the table; all of it:
//! `cargo test --release -p kmodel --lib tests_skin_oracle -- --ignored`.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use kcore::math::sincos;
use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::nurbs::NurbsCurve;
use kgeom::vec::{Point2, Point3, Vec3};
use ktopo::store::Store;
use ktopo::transaction::FullCommitRequirement;

use super::curved_solids::{Mass, p};
use super::tests_loft::{FREE, circle, lifted, measures, polygon, rounded, square, valid};
use super::tests_path::wire;
use super::{
    CurveProfile, CurveSegment, FrameRule, Generated, Helix, LoftSection, LoftStyle, PathCurve,
    loft, sweep_curves, sweep_helix,
};
use crate::embed::check_embedding;
use crate::extract::extract_solid;
use crate::materialize::materialize;
use crate::measure::mass_properties;

/// Name, then volume, area and centroid as printed by
/// `scripts/oracle/occt/sweep_loft_solids.py`.
const REFERENCE: [(&str, [f64; 5]); 24] = [
    (
        "loft frustum",
        [28.0000000000, 57.9473319220, 0.0, 0.0, 1.1785714286],
    ),
    (
        "loft twisted",
        [30.7758256189, 62.0027953620, 0.0, 0.0, 1.2563022324],
    ),
    (
        "loft tilted",
        [
            12.0971189487,
            32.6322066208,
            0.1760234362,
            0.0000000000,
            1.3053683563,
        ],
    ),
    (
        "loft oblique cone",
        [
            21.9911485297,
            45.7056666090,
            0.1964285676,
            0.0785714285,
            1.1785714297,
        ],
    ),
    (
        "loft ellipse to circle",
        [
            9.4247779432,
            25.8471127724,
            -0.0000000037,
            0.0000000000,
            0.8888888900,
        ],
    ),
    (
        "loft rounded",
        [9.1730972867, 27.8929985082, 0.0000000000, 0.0, 0.7857142861],
    ),
    (
        "loft lantern",
        [10.3117404198, 28.0439293429, 0.0, 0.0, 1.1113302182],
    ),
    (
        "loft smooth pair",
        [
            14.0710240696,
            33.6846042107,
            0.1582076959,
            0.0000000000,
            1.3386639831,
        ],
    ),
    (
        "sweep disc on arc",
        [
            7.2382294739,
            22.1168122813,
            0.6284783812,
            0.0000000000,
            1.6224452424,
        ],
    ),
    (
        "sweep bent bar",
        [
            2.5996251422,
            16.9107343673,
            1.2394343424,
            0.0000000000,
            2.5428774611,
        ],
    ),
    (
        "sweep bent triangle",
        [
            2.7894689145,
            20.7451546400,
            1.2393892655,
            -0.0003941816,
            2.5429225380,
        ],
    ),
    (
        "sweep wire",
        [
            3.6846230562,
            21.8246790941,
            2.5267958609,
            1.1742541967,
            3.2322464031,
        ],
    ),
    (
        "sweep ellipse on wire",
        [
            2.4062844449,
            19.0547439197,
            2.5254152918,
            1.1762946464,
            3.2317119769,
        ],
    ),
    (
        "sweep triangle on wire",
        [
            4.0212066707,
            29.5173462451,
            2.5254120394,
            1.1742806158,
            3.2326518736,
        ],
    ),
    (
        "sweep disc beside wire",
        [
            1.8262445914,
            15.0029011330,
            2.7833286267,
            1.3199909420,
            3.0688210667,
        ],
    ),
    (
        "sweep bar on plane spline",
        [
            3.1475096760,
            20.3097737932,
            1.9843638572,
            0.0000000000,
            2.8451935801,
        ],
    ),
    (
        "sweep two planes",
        [
            4.1089378290,
            30.1951037559,
            2.5379827880,
            0.2298740723,
            2.8505284376,
        ],
    ),
    (
        "sweep ring",
        [
            10.6591727535,
            54.7867508813,
            3.0000000004,
            0.0000000000,
            0.0000000000,
        ],
    ),
    (
        "sweep track",
        [5.2546719041, 32.5996370929, 1.5000000000, 0.0, 1.0000000000],
    ),
    (
        "helix wire",
        [
            28.4244606703,
            143.2280077838,
            0.0000000000,
            0.0,
            1.9999999945,
        ],
    ),
    (
        "helix left",
        [
            2.8424460675,
            15.2401137593,
            1.5203808086,
            -2.0926246575,
            0.7249999980,
        ],
    ),
    (
        "helix thread",
        [
            10.4719755051,
            79.5885365804,
            0.0,
            0.2840915734,
            1.2500000000,
        ],
    ),
    (
        "helix strip",
        [
            6.9087230797,
            51.3201745026,
            -0.1847334164,
            0.1847334164,
            0.6999999960,
        ],
    ),
    (
        "helix steep",
        [
            0.6509379981,
            9.1656247931,
            -0.1936294259,
            0.5959300969,
            2.0337837838,
        ],
    ),
];

/// OpenCascade's fitted surfaces are asked to be within `1e-8`, and its
/// helix and lofted surfaces are off by a few of these in the centroid.
const AGREEMENT: f64 = 2e-7;

/// OpenCascade's corrected Frenet frame turns about a space curve by up to
/// some `1e-3` radians, which a disc about the path does not show, and its
/// ring and spring of elliptic section are off by some `3e-6` in the area. These cases have a
/// second reference, `scripts/oracle/occt/sweep_frame_quadrature.py`, that
/// neither OpenCascade nor the kernel has a part in.
const LOOSE: f64 = 1e-3;
const QUADRATURE: [(&str, [f64; 5]); 5] = [
    (
        "sweep ellipse on wire",
        [
            2.4062844450,
            19.0546798803,
            2.5254048067,
            1.1763040688,
            3.2317165179,
        ],
    ),
    (
        "sweep triangle on wire",
        [
            4.0212066711,
            29.5168601611,
            2.5254046439,
            1.1742859385,
            3.2326562212,
        ],
    ),
    (
        "sweep disc beside wire",
        [
            1.8259833400,
            15.0005658020,
            2.7825557776,
            1.3203450919,
            3.0686025583,
        ],
    ),
    // Pappus: area and perimeter of the ellipse times the centre's way.
    ("sweep ring", [10.6591727532, 54.7868839578, 3.0, 0.0, 0.0]),
    // The area; the others in closed form: π·a·b·R·θ, and the first moment
    // `R² + a²/4` over `R` times the chord factor.
    (
        "helix strip",
        [
            6.9087230808,
            51.3203316534,
            -0.1847334161,
            0.1847334161,
            0.7,
        ],
    ),
];

const TOLERANCE: f64 = 1e-9;

fn ellipse(a: f64, b: f64) -> CurveProfile {
    CurveProfile {
        outer: vec![CurveSegment::Ellipse {
            center: p(0.0, 0.0),
            major: p(a, 0.0),
            ratio: b / a,
        }],
        holes: Vec::new(),
    }
}

fn triangle() -> CurveProfile {
    polygon(&[p(0.5, -0.3), p(0.1, 0.5), p(-0.6, -0.2)])
}

fn at(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn lofted(name: &str) -> Generated {
    let world = Frame::world();
    let (s, c) = sincos(0.5);
    let turned = [(1.5, -1.0), (1.5, 1.0), (-1.5, 1.0), (-1.5, -1.0)]
        .map(|(a, b)| Point2::new(c * a - s * b, s * a + c * b));
    let turned = polygon(&turned);
    let (s, c) = sincos(0.4);
    let tilted = Frame::new(
        at(0.5, 0.0, 3.0),
        Vec3::new(s, 0.0, c),
        Vec3::new(c, 0.0, -s),
    );
    let tilted = tilted.unwrap();
    let o = p(0.0, 0.0);
    let on = |z: f64, profile| LoftSection::new(lifted(&world, z), profile);
    let ruled = LoftStyle::Ruled;
    let (sections, style) = match name {
        "loft frustum" => (vec![on(0.0, square(2.0)), on(3.0, square(1.0))], ruled),
        "loft twisted" => (vec![on(0.0, square(2.0)), on(3.0, turned)], ruled),
        "loft tilted" => (
            vec![on(0.0, square(1.2)), LoftSection::new(tilted, square(0.8))],
            ruled,
        ),
        "loft oblique cone" => (
            vec![on(0.0, circle(o, 2.0)), on(3.0, circle(p(0.5, 0.2), 1.0))],
            ruled,
        ),
        "loft ellipse to circle" => (
            vec![on(0.0, ellipse(2.0, 1.0)), on(2.0, circle(o, 1.0))],
            ruled,
        ),
        "loft rounded" => (
            vec![
                on(0.0, rounded(2.0, 1.0, 0.4)),
                on(2.0, rounded(1.0, 0.5, 0.2)),
            ],
            ruled,
        ),
        "loft lantern" => (
            vec![on(0.0, square(1.0)), on(1.0, turned), on(2.5, square(0.7))],
            ruled,
        ),
        "loft smooth pair" => (
            vec![
                on(0.0, ellipse(2.0, 1.0)),
                LoftSection::new(tilted, circle(o, 1.0)),
            ],
            FREE,
        ),
        _ => panic!("{name}"),
    };
    loft(&sections, style).unwrap_or_else(|e| panic!("{name}: {e}"))
}

fn swept(name: &str) -> Generated {
    let world = Frame::world();
    let y = Vec3::new(0.0, 1.0, 0.0);
    let line = |x, y, z| PathCurve::Line { to: at(x, y, z) };
    let arc = |center, axis, angle| PathCurve::Arc {
        center,
        axis,
        angle,
    };
    let bent = || {
        vec![
            line(0.0, 0.0, 1.5),
            arc(at(2.0, 0.0, 1.5), y, FRAC_PI_2),
            line(4.0, 0.0, 3.5),
        ]
    };
    let along = || vec![PathCurve::Spline(wire(&world))];
    let bar = || rounded(0.4, 0.25, 0.1);
    let (path, profile) = match name {
        "sweep disc on arc" => (
            vec![arc(at(3.0, 0.0, 0.0), y, 1.2)],
            circle(p(0.0, 0.0), 0.8),
        ),
        "sweep bent bar" => (bent(), bar()),
        "sweep bent triangle" => (bent(), triangle()),
        "sweep wire" => (along(), circle(p(0.0, 0.0), 0.35)),
        "sweep ellipse on wire" => (along(), ellipse(0.4, 0.2)),
        "sweep triangle on wire" => (along(), triangle()),
        "sweep disc beside wire" => (along(), circle(p(0.3, 0.1), 0.25)),
        "sweep bar on plane spline" => {
            let points = vec![
                at(0.0, 0.0, 0.0),
                at(0.0, 0.0, 2.0),
                at(1.0, 0.0, 4.0),
                at(4.0, 0.0, 3.0),
                at(5.0, 0.0, 5.0),
            ];
            let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
            let curve = NurbsCurve::new(3, knots, points, None).unwrap();
            (vec![PathCurve::Spline(curve)], bar())
        }
        "sweep two planes" => {
            let mut path = bent();
            let z = Vec3::new(0.0, 0.0, 1.0);
            path.push(arc(at(4.0, 2.0, 3.5), z, FRAC_PI_2));
            (path, triangle())
        }
        "sweep ring" => (vec![arc(at(3.0, 0.0, 0.0), y, TAU)], ellipse(0.6, 0.3)),
        "sweep track" => (
            vec![
                line(0.0, 0.0, 2.0),
                arc(at(1.5, 0.0, 2.0), y, PI),
                line(3.0, 0.0, 0.0),
                arc(at(1.5, 0.0, 0.0), y, PI),
            ],
            bar(),
        ),
        _ => panic!("{name}"),
    };
    sweep_curves(&world, &profile, &path, FrameRule::Minimal, TOLERANCE)
        .unwrap_or_else(|e| panic!("{name}: {e}"))
        .solid
}

fn coiled(name: &str) -> Generated {
    let spring = |pitch, turns, left| Helix {
        pitch,
        turns,
        growth: 0.0,
        left,
    };
    let ellipse = CurveProfile {
        outer: vec![CurveSegment::Ellipse {
            center: p(2.0, 0.0),
            major: p(0.5, 0.0),
            ratio: 0.4,
        }],
        holes: Vec::new(),
    };
    let tooth = polygon(&[p(2.0, -0.4), p(2.5, -0.2), p(2.5, 0.2), p(2.0, 0.4)]);
    let wire = circle(p(3.0, 0.5), 0.4);
    let (profile, helix) = match name {
        "helix wire" => (wire, spring(1.0, 3.0, false)),
        "helix left" => (wire, spring(1.5, 0.3, true)),
        "helix thread" => (tooth, spring(1.0, 2.5, false)),
        "helix strip" => (ellipse, spring(0.8, 1.75, false)),
        "helix steep" => (
            polygon(&[p(1.0, 0.0), p(1.5, 0.1), p(1.2, 0.6)]),
            spring(6.0, 0.6, false),
        ),
        _ => panic!("{name}"),
    };
    sweep_helix(&Frame::world(), &profile, helix, TOLERANCE)
        .unwrap_or_else(|e| panic!("{name}: {e}"))
        .solid
}

/// Every solid agrees with OpenCascade's, passes the checks (the embedding
/// check knows nothing of the generators' own certificate), and lowers to
/// the store and comes back with the same measures.
fn compare(names: &[&str]) {
    for &name in names {
        let (_, reference) = REFERENCE.into_iter().find(|r| r.0 == name).unwrap();
        let made = match name.split(' ').next() {
            Some("loft") => lofted(name),
            Some("sweep") => swept(name),
            _ => coiled(name),
        };
        valid(name, &made.brep);
        assert_eq!(
            check_embedding(&made.brep, Tolerances::default()),
            Ok(()),
            "{name}"
        );
        let mass = |[volume, area, x, y, z]: [f64; 5]| Mass {
            volume,
            area,
            centroid: at(x, y, z),
        };
        let second = QUADRATURE.iter().find(|(other, _)| *other == name);
        let agreement = if second.is_some() { LOOSE } else { AGREEMENT };
        measures(name, &made.brep, mass(reference), agreement);
        if let Some((_, reference)) = second {
            measures(name, &made.brep, mass(*reference), 2e-9);
        }
        let mut store = Store::new();
        let mut transaction = store.transaction().unwrap();
        let bodies = materialize(&mut transaction, &made.brep, Tolerances::default())
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let decision = transaction
            .commit_full(&bodies, FullCommitRequirement::AllowIndeterminate)
            .unwrap();
        assert!(decision.is_committed(), "{name}");
        let back = extract_solid(&store, bodies[0]).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let own = mass_properties(&made.brep).unwrap();
        let own = Mass {
            volume: own.volume,
            area: own.area,
            centroid: own.centroid,
        };
        measures(name, &back, own, 1e-10);
    }
}

#[test]
fn opencascade_agrees_on_lofts() {
    compare(&[
        "loft frustum",
        "loft twisted",
        "loft oblique cone",
        "loft ellipse to circle",
        "loft lantern",
        "loft smooth pair",
    ]);
}

#[test]
fn opencascade_agrees_on_sweeps_and_springs() {
    compare(&["sweep disc on arc", "helix left"]);
}

#[test]
#[ignore = "minutes; see the head of the file"]
fn opencascade_agrees_on_every_solid() {
    compare(&REFERENCE.map(|r| r.0));
}
