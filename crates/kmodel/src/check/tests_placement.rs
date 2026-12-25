//! Verdicts and measures of valid solids do not depend on where the solid
//! stands or how large it is.
//!
//! The solids are results of every producer (Booleans, blends, sweeps,
//! primitives, intersection-curve fixtures); each is compared with itself
//! under similarities, whose effect on the measures is exact. Scales above
//! one are left out for produced solids: they scale the producer's own
//! deviations past the tolerance, which the form check then rightly
//! refuses.

use super::*;
use crate::blend::tests_occt as blends;
use crate::boolean::tests::occt;
use crate::build;
use crate::measure::mass_properties;
use crate::ssi::solids;
use crate::transform::{Transform, transform};
use kgeom::frame::Frame;

/// Similarities with their scale: rotations about the origin and moves of
/// up to 10⁴.
fn similarities() -> Vec<(&'static str, Transform, f64)> {
    let origin = Vec3::default();
    let turn = |axis, angle, by| {
        let turned = Transform::rotation(origin, axis, angle).unwrap();
        turned.then(&Transform::translation(by).unwrap()).unwrap()
    };
    let mid = turn(
        Vec3::new(-0.7, 0.2, 0.4),
        0.77,
        Vec3::new(-411.0, 533.0, 219.0),
    );
    let far = turn(
        Vec3::new(0.3, -0.5, 0.8),
        2.1,
        Vec3::new(5770.0, -5333.0, 6190.0),
    );
    let small = Transform::scaling(origin, 1e-3).unwrap();
    vec![
        ("far", far, 1.0),
        ("small", small, 1e-3),
        ("small, moved", small.then(&mid).unwrap(), 1e-3),
    ]
}

fn verdict(brep: &Brep) -> Result<(), BrepCheckError> {
    check_brep(brep, Tolerances::default())?;
    check_orientation(brep, Tolerances::default())
}

/// Faults of one solid in every placement.
fn faults(name: &str, brep: &Brep, list: &[(&'static str, Transform, f64)]) -> Vec<String> {
    let mut out = Vec::new();
    if let Err(error) = verdict(brep) {
        return vec![format!("{name} as built: {error:?}")];
    }
    let own = mass_properties(brep).unwrap();
    let size = own.area.sqrt();
    for (how, similarity, scale) in list {
        let image = transform(brep, similarity).unwrap();
        if let Err(error) = verdict(&image) {
            out.push(format!("{name} {how}: {error:?}"));
        }
        let mass = match mass_properties(&image) {
            Ok(mass) => mass,
            Err(error) => {
                out.push(format!("{name} {how}: {error:?}"));
                continue;
            }
        };
        // Relative to the powers of the solid's own size; the coordinates
        // of the image are rounded at the size of its placement.
        let reach = similarity.point(own.centroid).norm();
        let slack = 1e-8 + 1e-14 * reach / (scale * size) * 1e2;
        let errors = [
            (mass.volume / scale.powi(3) - own.volume).abs() / size.powi(3),
            (mass.area / scale.powi(2) - own.area).abs() / size.powi(2),
            (mass.centroid - similarity.point(own.centroid)).norm() * own.volume
                / (scale * size.powi(4)),
            (0..3)
                .map(|k| {
                    let moved = mass.principal.moments[k] / scale.powi(5);
                    (moved - own.principal.moments[k]).abs() / size.powi(5)
                })
                .fold(0.0, f64::max),
        ];
        if !errors.iter().all(|error| *error <= slack) {
            out.push(format!("{name} {how}: {errors:?} over {slack:.1e}"));
        }
    }
    out
}

fn hold(solids: &[(String, Brep)], list: &[(&'static str, Transform, f64)]) {
    let found: Vec<String> = std::thread::scope(|scope| {
        let workers: Vec<_> = (0..4)
            .map(|k| {
                let mine = solids.iter().skip(k).step_by(4);
                scope.spawn(move || {
                    mine.flat_map(|(name, brep)| faults(name, brep, list))
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        workers
            .into_iter()
            .flat_map(|worker| worker.join().unwrap())
            .collect()
    });
    assert!(found.is_empty(), "{} faults: {found:#?}", found.len());
}

/// Every `step`-th case of a CSG file that gives a solid.
fn csg(text: &str, step: usize) -> Vec<(String, Brep)> {
    occt::parse_cases(text)
        .into_iter()
        .step_by(step)
        .filter_map(|(name, steps)| Some((name, occt::run_case(&steps).ok()?)))
        .filter(|(_, brep)| !brep.solids.is_empty())
        .collect()
}

#[test]
fn boolean_results_keep_their_verdicts_and_measures() {
    let mut solids = csg(include_str!("../../tests/fixtures/csg/cases.txt"), 6);
    let revolved = include_str!("../../tests/fixtures/csg/cases_revolved.txt");
    solids.extend(csg(revolved, 6));
    assert!(solids.len() > 90, "{}", solids.len());
    hold(&solids, &similarities());
}

#[test]
fn blended_solids_keep_their_verdicts_and_measures() {
    let text = include_str!("../../tests/fixtures/blend/cases.txt");
    let solids: Vec<(String, Brep)> = blends::parse(text)
        .iter()
        .step_by(16)
        .filter_map(|case| match blends::run(case) {
            blends::Outcome::Solid(brep, ..) => Some((case.name.clone(), brep)),
            _ => None,
        })
        .collect();
    assert!(solids.len() > 20, "{}", solids.len());
    hold(&solids, &similarities());
}

#[test]
fn fixtures_with_intersection_curves_keep_their_verdicts_and_measures() {
    let solids: Vec<(String, Brep)> = solids::all(&Frame::world())
        .into_iter()
        .map(|solid| (solid.name.to_string(), solid.brep))
        .collect();
    hold(&solids, &similarities());
}

/// Primitives have no deviations of their own to scale: they are valid at
/// every size from a thousandth to a thousand.
#[test]
fn primitives_keep_their_verdicts_and_measures_at_every_scale() {
    let world = Frame::world();
    let tilted = solids::placements()[1];
    let mut list = similarities();
    let big = Transform::scaling(Vec3::default(), 1e3).unwrap();
    let far = list[0].1;
    list.push(("big", big, 1e3));
    list.push(("big, moved", big.then(&far).unwrap(), 1e3));
    let mut found = Vec::new();
    for (place, frame) in [("world", world), ("tilted", tilted)] {
        for (name, brep) in [
            ("block", build::block(&frame, [1.0, 2.0, 0.3])),
            ("rod", build::cylinder(&frame, 0.4, 3.0)),
            ("frustum", build::cone(&frame, 1.0, 0.25, 1.5)),
            ("ball", build::sphere(&frame, 1.2)),
            ("torus", build::torus(&frame, 2.0, 0.5)),
            ("thin torus", build::torus(&frame, 2.0, 1e-3)),
        ] {
            found.push((format!("{name} {place}"), brep.unwrap()));
        }
    }
    hold(&found, &list);
}

/// A sphere with three round windows: each loop has the others on its left.
/// Running one of them backwards in both of its faces leaves every area
/// positive and closed, yet bounds no region.
#[test]
fn a_reversed_loop_on_a_sphere_is_named() {
    use crate::boolean::{BoolOp, boolean};
    for frame in solids::placements() {
        let mut brep = build::sphere(&frame, 1.0).unwrap();
        for (z, x) in [
            (frame.z(), frame.x()),
            (frame.x(), frame.y()),
            (-frame.z() - frame.x(), frame.y()),
        ] {
            // Slabs that cut caps of different sizes.
            let z = z.normalized().unwrap();
            let depth = 0.8 + 0.1 * z.dot(frame.x());
            let at = Frame::new(frame.origin() + z * (depth + 1.0), z, x).unwrap();
            let slab = build::block(&at, [3.0, 3.0, 2.0]).unwrap();
            brep = boolean(&brep, &slab, BoolOp::Subtract).unwrap();
        }
        verdict(&brep).unwrap();
        let sphere = brep
            .faces
            .iter()
            .position(|face| matches!(brep.surfaces[face.surface.0], BrepSurface::Sphere(_)));
        let sphere = sphere.unwrap();
        assert_eq!(brep.faces[sphere].loops.len(), 3);
        for flipped in 0..3 {
            let edge = brep.faces[sphere].loops[flipped].uses[0].edge;
            let mut bad = brep.clone();
            for face in &mut bad.faces {
                let mut touched = false;
                for lp in &mut face.loops {
                    for use_ in lp.uses.iter_mut().filter(|use_| use_.edge == edge) {
                        use_.sense = use_.sense.flipped();
                        touched = true;
                    }
                }
                // The window's flat face turns over with its loop.
                if touched && face.loops.len() == 1 {
                    face.sense = face.sense.flipped();
                }
            }
            check_brep(&bad, Tolerances::default()).unwrap();
            let error = check_orientation(&bad, Tolerances::default()).unwrap_err();
            let BrepCheckError::LoopOrientation { face, .. } = error else {
                panic!("{error:?}");
            };
            assert_eq!(face, FaceIx(sphere));
        }
    }
}
