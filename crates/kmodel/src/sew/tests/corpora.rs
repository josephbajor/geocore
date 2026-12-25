//! Every producer's solids survive being taken apart and sewn again.

use super::*;
use crate::blend::tests_occt as blends;
use crate::boolean::tests::occt;

/// Round trips of every solid as built and tilted, with different damage.
fn all_survive(solids: &[(String, Brep)]) {
    let [_, tilt] = placements();
    let failed: Vec<String> = std::thread::scope(|scope| {
        let workers: Vec<_> = (0..8)
            .map(|w| {
                scope.spawn(move || {
                    let mut failed = Vec::new();
                    for (i, (name, brep)) in solids.iter().enumerate().skip(w).step_by(8) {
                        let moved = transform(brep, &tilt).unwrap();
                        for (k, b) in [brep, &moved].into_iter().enumerate() {
                            if let Err(e) = round_trip(b, (2 * i + k + 1) as u64) {
                                failed.push(format!("{name} [{k}]: {e}"));
                            }
                        }
                    }
                    failed
                })
            })
            .collect();
        workers
            .into_iter()
            .flat_map(|w| w.join().unwrap())
            .collect()
    });
    assert!(failed.is_empty(), "{} failed: {failed:#?}", failed.len());
}

fn csg(text: &str) -> Vec<(String, Brep)> {
    occt::parse_cases(text)
        .into_iter()
        .filter_map(|(name, steps)| Some((name, occt::run_case(&steps).ok()?)))
        .filter(|(_, brep)| !brep.solids.is_empty())
        .collect()
}

#[test]
fn boolean_corpus_survives() {
    let solids = csg(include_str!("../../../tests/fixtures/csg/cases.txt"));
    assert!(solids.len() >= 266);
    all_survive(&solids);
}

#[test]
fn revolved_boolean_corpus_survives() {
    let solids = csg(include_str!(
        "../../../tests/fixtures/csg/cases_revolved.txt"
    ));
    assert!(solids.len() >= 372);
    all_survive(&solids);
}

/// Every third blend case from `first`.
fn blends_survive(first: usize, count: usize) {
    let cases = blends::parse(include_str!("../../../tests/fixtures/blend/cases.txt"));
    let solids: Vec<(String, Brep)> = std::thread::scope(|scope| {
        let workers: Vec<_> = (0..8)
            .map(|w| {
                let mine = cases.iter().skip(first + 3 * w).step_by(24);
                scope.spawn(|| {
                    mine.filter_map(|case| match blends::run(case) {
                        blends::Outcome::Solid(solid, _) => Some((case.name.clone(), solid)),
                        _ => None,
                    })
                    .collect::<Vec<_>>()
                })
            })
            .collect();
        workers
            .into_iter()
            .flat_map(|w| w.join().unwrap())
            .collect()
    });
    assert!(solids.len() >= count, "{}", solids.len());
    all_survive(&solids);
}

#[test]
fn blend_corpus_survives_a() {
    blends_survive(0, 150);
}

#[test]
fn blend_corpus_survives_b() {
    blends_survive(1, 147);
}

#[test]
fn blend_corpus_survives_c() {
    blends_survive(2, 150);
}

#[test]
fn solids_with_intersection_edges_survive() {
    let check = |k: usize, i: usize, s: &crate::ssi::solids::Solid| {
        let sewn = round_trip(&s.brep, (100 * k + i + 1) as u64)
            .unwrap_or_else(|e| panic!("{} [{k}]: {e}", s.name));
        assert_eq!(sewn.embedding, Embedding::Certified, "{}", s.name);
    };
    let placements = crate::ssi::solids::placements();
    std::thread::scope(|scope| {
        for (k, place) in placements.iter().enumerate() {
            scope.spawn(move || {
                let solids = crate::ssi::solids::all(place);
                std::thread::scope(|scope| {
                    for (i, s) in solids.iter().enumerate() {
                        scope.spawn(move || check(k, i, s));
                    }
                });
            });
        }
    });
}

/// Primitives and the profile generators.
#[test]
fn built_solids_survive() {
    use crate::build::*;
    use kgeom::vec::{Point2, Vec2};
    let world = Frame::world();
    let line = |x: f64, y: f64| ProfileSegment::Line {
        to: Point2::new(x, y),
    };
    let ell = |x0: f64| Profile {
        outer: vec![
            line(x0 + 2.0, 0.0),
            line(x0 + 2.0, 0.5),
            line(x0 + 0.5, 0.5),
            line(x0 + 0.5, 1.5),
            line(x0, 1.5),
            line(x0, 0.0),
        ],
        holes: Vec::new(),
    };
    let mut drilled = ell(0.0);
    drilled.holes.push(vec![ProfileSegment::Circle {
        center: Point2::new(0.25, 0.75),
        radius: 0.1,
    }]);
    let axis = RevolveAxis {
        origin: Point2::new(0.0, 0.0),
        direction: Vec2::new(0.0, 1.0),
    };
    let revolve = |p: &Profile, sweep| revolve_profile(&world, p, axis, sweep).unwrap();
    let bend = PathPiece::Arc {
        radius: 5.0,
        angle: 1.2,
        toward: Vec2::new(0.6, 0.8),
    };
    let path = [
        PathPiece::Line { length: 2.0 },
        bend,
        PathPiece::Line { length: 1.0 },
    ];
    let solids = [
        ("pipe", sweep_profile(&world, &drilled, &path).unwrap()),
        ("block", block(&world, [1.0, 2.0, 3.0]).unwrap()),
        ("cylinder", cylinder(&world, 0.5, 2.0).unwrap()),
        ("frustum", cone(&world, 1.0, 0.4, 2.0).unwrap()),
        ("sphere", sphere(&world, 1.5).unwrap()),
        ("torus", torus(&world, 2.0, 0.5).unwrap()),
        ("prism", extrude_profile(&world, &drilled, 0.7).unwrap()),
        ("ring", revolve(&ell(1.0), RevolveSweep::Full)),
        ("sector", revolve(&ell(1.0), RevolveSweep::Angle(2.0))),
    ];
    all_survive(&solids.map(|(name, b)| (name.to_owned(), b)));
}

/// Section curves given as splines (one side, or both cut differently) come
/// back as the exact curves they follow.
#[test]
fn edges_given_as_splines_become_exact() {
    use crate::brep::BrepCurve;
    use crate::ssi::approx::quintic_spline;
    use crate::ssi::recover::Approximant;
    let place = &crate::ssi::solids::placements()[1];
    let check = |i: usize, s: &crate::ssi::solids::Solid| {
        let mut faces = explode(&s.brep).unwrap();
        let mut replaced = 0;
        let uses = faces.iter_mut().flat_map(|f| &mut f.loops).flatten();
        for (k, u) in uses.enumerate() {
            let (curve, range) = match &u.edge {
                SewEdge::Arc { curve, range, .. } => (curve, *range),
                // A closed curve of another system has a marked point.
                SewEdge::Ring { curve } => (curve, (0.0, curve.period().unwrap())),
                SewEdge::Approximate { .. } => continue,
            };
            let BrepCurve::Intersection(c) = **curve else {
                continue;
            };
            replaced += 1;
            if (k + i).is_multiple_of(3) {
                continue;
            }
            let c = if k % 2 == 0 { c } else { c.reversed() };
            let range = if k % 2 == 0 {
                range
            } else {
                (-range.1, -range.0)
            };
            if k % 2 == 1 {
                u.sense = u.sense.flipped();
            }
            let q = quintic_spline(&c, range.0, range.1, 1e-9).unwrap();
            let curve = Approximant::spline(5, &q.knots(), &q.poles, None).unwrap();
            u.edge = SewEdge::Approximate {
                curve: Arc::new(curve),
                ends: [c.eval(range.0), c.eval(range.1)],
            };
        }
        assert!(replaced > 0, "{}", s.name);
        let sewn = sew(&faces, TOL).unwrap_or_else(|e| panic!("{}: {e}", s.name));
        same_solid(&s.brep, &sewn.brep).unwrap_or_else(|e| panic!("{}: {e}", s.name));
        assert!(sewn.deviation <= TOL && sewn.flipped.is_empty());
    };
    let solids = crate::ssi::solids::all(place);
    std::thread::scope(|scope| {
        for (i, s) in solids.iter().enumerate() {
            scope.spawn(move || check(i, s));
        }
    });
}

/// A small ball inside a body with section edges is its cavity, one in a
/// hole of it a solid beside it.
#[test]
fn balls_are_nested_in_bodies_with_section_edges() {
    use crate::query::{Inquiry, PointClass};
    let place = &crate::ssi::solids::placements()[1];
    let check = |s: &crate::ssi::solids::Solid| {
        let inquiry = Inquiry::new(&s.brep).unwrap();
        let bounds = crate::query::bounds(&s.brep).unwrap();
        let size = bounds.max - bounds.min;
        let radius = 0.02 * size.x.min(size.y).min(size.z);
        let ball = |k: usize| {
            let at = |axis: usize| (0.5 + ((k >> (2 * axis)) & 3) as f64) / 4.0;
            let o = bounds.min + v3(size.x * at(0), size.y * at(1), size.z * at(2));
            crate::build::sphere(&Frame::world().with_origin(o), radius).unwrap()
        };
        let mut done = [false; 2];
        for k in 0..64 {
            let ball = ball(k);
            let centre = match ball.surfaces[0] {
                crate::brep::BrepSurface::Sphere(s) => s.frame().origin(),
                _ => unreachable!(),
            };
            let clear = inquiry
                .closest_point(centre)
                .is_ok_and(|c| c.distance > 2.0 * radius);
            let inside = match inquiry.classify(centre) {
                Ok(PointClass::Inside) => true,
                Ok(PointClass::Outside) => false,
                _ => continue,
            };
            if !clear || done[usize::from(inside)] {
                continue;
            }
            done[usize::from(inside)] = true;
            let mut faces = explode(&s.brep).unwrap();
            faces.extend(explode(&ball).unwrap());
            let sewn = sew(&faces, TOL).unwrap_or_else(|e| panic!("{}: {e}", s.name));
            let shape: Vec<usize> = sewn.brep.solids.iter().map(|s| s.cavities.len()).collect();
            assert_eq!(
                shape,
                if inside { vec![1] } else { vec![0, 0] },
                "{}",
                s.name
            );
        }
        done
    };
    let solids = crate::ssi::solids::all(place);
    let done: Vec<[bool; 2]> = std::thread::scope(|scope| {
        let runs: Vec<_> = solids
            .iter()
            .map(|s| scope.spawn(move || check(s)))
            .collect();
        runs.into_iter().map(|r| r.join().unwrap()).collect()
    });
    for k in [0, 1] {
        assert!(done.iter().filter(|d| d[k]).count() >= 3, "{done:?}");
    }
}
