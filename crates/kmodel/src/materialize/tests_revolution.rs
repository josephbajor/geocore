//! Full proofs for whole-turn solids of revolution: every class lowers and
//! certifies `Valid` in the world frame and in a tilted frame, and a
//! self-intersecting meridian never does.

use kcore::tolerance::Tolerances;
use kgeom::curve::Circle;
use kgeom::frame::Frame;
use kgeom::surface::Cone;
use kgeom::vec::{Point2, Vec2, Vec3};
use ktopo::check::{CheckLevel, CheckOutcome, check_body_report};
use ktopo::store::Store;

use super::{general, materialize_with_report};
use crate::brep::{Brep, BrepCurve, BrepSurface};
use crate::build::{
    Profile, ProfileSegment, RevolveAxis, RevolveSweep, extrude_profile, revolve_profile,
};
use ktopo::entity::Sense;

fn line(x: f64, y: f64) -> ProfileSegment {
    ProfileSegment::Line {
        to: Point2::new(x, y),
    }
}

fn arc(x: f64, y: f64, cx: f64, cy: f64) -> ProfileSegment {
    ProfileSegment::Arc {
        to: Point2::new(x, y),
        center: Point2::new(cx, cy),
        ccw: true,
    }
}

fn frames() -> [Frame; 2] {
    [
        Frame::world(),
        Frame::new(
            Vec3::new(0.3, -0.2, 0.7),
            Vec3::new(0.36, 0.48, 0.8),
            Vec3::new(0.8, -0.6, 0.0),
        )
        .expect("tilted frame"),
    ]
}

fn revolve(frame: &Frame, outer: Vec<ProfileSegment>, holes: Vec<Vec<ProfileSegment>>) -> Brep {
    let axis = RevolveAxis {
        origin: Point2::new(0.0, 0.0),
        direction: Vec2::new(0.0, 1.0),
    };
    revolve_profile(frame, &Profile { outer, holes }, axis, RevolveSweep::Full)
        .expect("profile revolves")
}

fn outcomes(brep: &Brep, certified_tier: bool) -> Vec<CheckOutcome> {
    let mut store = Store::new();
    let mut transaction = store.transaction().expect("transaction");
    let bodies = if certified_tier {
        materialize_with_report(&mut transaction, brep, Tolerances::default())
            .expect("lowers")
            .into_iter()
            .map(|lowered| lowered.body)
            .collect::<Vec<_>>()
    } else {
        general::assemble(&mut transaction, brep, Tolerances::default().linear())
            .expect("assembles")
    };
    bodies
        .into_iter()
        .map(|body| {
            check_body_report(transaction.store(), body, CheckLevel::Full)
                .expect("full check runs")
                .outcome()
        })
        .collect()
}

#[test]
fn whole_turn_solids_of_revolution_are_full_valid() {
    let classes: [(&str, Vec<ProfileSegment>); 9] = [
        (
            "tube",
            vec![
                line(2.0, 0.0),
                line(2.0, 1.0),
                line(1.0, 1.0),
                line(1.0, 0.0),
            ],
        ),
        (
            "frustum",
            vec![
                line(2.0, 0.0),
                line(1.0, 1.5),
                line(0.0, 1.5),
                line(0.0, 0.0),
            ],
        ),
        (
            "hollow frustum",
            vec![
                line(2.0, 0.0),
                line(1.5, 1.5),
                line(0.5, 1.5),
                line(1.0, 0.0),
            ],
        ),
        (
            "waisted cone pair",
            vec![
                line(2.0, 0.0),
                line(1.0, 1.0),
                line(2.0, 2.0),
                line(0.0, 2.0),
                line(0.0, 0.0),
            ],
        ),
        (
            "sphere cap",
            vec![line(0.8, 0.6), arc(0.0, 1.0, 0.0, 0.0), line(0.0, 0.6)],
        ),
        (
            "sphere zone",
            vec![
                line(0.8, -0.6),
                arc(0.8, 0.6, 0.0, 0.0),
                line(0.0, 0.6),
                line(0.0, -0.6),
            ],
        ),
        ("torus slice", vec![line(2.5, 0.0), arc(1.5, 0.0, 2.0, 0.0)]),
        (
            "torus band",
            vec![
                line(2.5, -0.3),
                line(2.5, 0.3),
                line(1.5, 0.3),
                line(1.5, -0.3),
            ],
        ),
        (
            "capsule",
            vec![
                arc(1.0, 0.0, 0.0, 0.0),
                line(1.0, 2.0),
                arc(0.0, 3.0, 0.0, 2.0),
                line(0.0, -1.0),
            ],
        ),
    ];
    for frame in frames() {
        for (name, outer) in &classes {
            let brep = revolve(&frame, outer.clone(), Vec::new());
            assert_eq!(
                outcomes(&brep, true),
                vec![CheckOutcome::Valid],
                "{name} in {frame:?}"
            );
        }
        // An extruded annulus is the same tube built another way.
        let circle = |radius| {
            vec![ProfileSegment::Circle {
                center: Point2::new(0.0, 0.0),
                radius,
            }]
        };
        let annulus = Profile {
            outer: circle(2.0),
            holes: vec![circle(1.0)],
        };
        let tube = extrude_profile(&frame, &annulus, 1.5).expect("annulus extrudes");
        assert_eq!(
            outcomes(&tube, true),
            vec![CheckOutcome::Valid],
            "annulus in {frame:?}"
        );
        // A holed profile revolves to a solid with a toroidal-band cavity:
        // the cavity shell certifies as inward.
        let hollow = revolve(
            &frame,
            vec![
                line(2.0, 0.0),
                line(2.0, 2.0),
                line(0.0, 2.0),
                line(0.0, 0.0),
            ],
            vec![vec![
                line(1.0, 0.5),
                line(1.0, 1.5),
                line(0.5, 1.5),
                line(0.5, 0.5),
            ]],
        );
        assert_eq!(
            outcomes(&hollow, true),
            vec![CheckOutcome::Valid],
            "cavity in {frame:?}"
        );
    }
}

/// A hollow frustum whose inner ring is moved outside the outer cone: the
/// meridian rings `(1, 0)`, `(2, 0)`, `(1.5, 1.5)`, `(2.5, 1.5)` make a
/// bow-tie whose two cone bands cross along one circle. The top annulus is
/// turned to face down so every face stays locally consistent; the inner
/// cone gets both senses.
fn bow_ties(frame: &Frame) -> Vec<Brep> {
    let base = revolve(
        frame,
        vec![
            line(2.0, 0.0),
            line(1.5, 1.5),
            line(0.5, 1.5),
            line(1.0, 0.0),
        ],
        Vec::new(),
    );
    let mut variants = Vec::new();
    for inner_sense in [Sense::Forward, Sense::Reversed] {
        let mut brep = base.clone();
        let BrepCurve::Circle(ring) = brep.curves[3] else {
            panic!("ring D is a circle");
        };
        brep.curves[3] = BrepCurve::Circle(Circle::new(*ring.frame(), 2.5).expect("ring"));
        let BrepSurface::Cone(inner) = brep.surfaces[3] else {
            panic!("inner band is a cone");
        };
        let axis = inner.frame().z() * -1.0;
        let base_point = inner.frame().origin() - axis * 1.5;
        let up = Frame::new(base_point, axis, inner.frame().x()).expect("cone frame");
        brep.surfaces[3] =
            BrepSurface::Cone(Cone::new(up, 1.0, core::f64::consts::FRAC_PI_4).expect("cone"));
        for face in &mut brep.faces {
            match face.surface.0 {
                2 => face.sense = face.sense.flipped(),
                3 => face.sense = inner_sense,
                _ => {}
            }
        }
        variants.push(brep);
    }
    variants
}

#[test]
fn a_self_intersecting_meridian_is_not_full_valid() {
    for frame in frames() {
        let mut assembled = 0;
        for brep in bow_ties(&frame) {
            let mut store = Store::new();
            let mut transaction = store.transaction().expect("transaction");
            let Ok(bodies) =
                general::assemble(&mut transaction, &brep, Tolerances::default().linear())
            else {
                continue;
            };
            for body in bodies {
                assembled += 1;
                let report = check_body_report(transaction.store(), body, CheckLevel::Full)
                    .expect("full check runs");
                eprintln!(
                    "BOW {:?}",
                    report
                        .gaps
                        .iter()
                        .map(|g| (g.kind, g.entity))
                        .collect::<Vec<_>>()
                );
                assert_ne!(report.outcome(), CheckOutcome::Valid, "{frame:?}");
            }
        }
        assert!(assembled > 0, "no bow-tie variant assembled in {frame:?}");
    }
}
