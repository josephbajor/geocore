//! Producers refuse what is not embedded, with the faces and a witness, and
//! build its valid neighbours: a little shorter, thinner or further apart,
//! down to walls just above the guard band. Volumes are closed forms.

use core::f64::consts::PI;

use super::random::hollow;
use super::*;
use crate::blend::{BlendError, EdgeBlend, FaceOrigin, blend_edges};
use crate::build::{BuildError, sphere, sweep_profile};
use crate::check::check_orientation;
use crate::offset::{offset_faces, shell, shell_outward};
use crate::resurface::{ResurfaceError, draft_faces, move_faces};
use ViolationKind::*;

/// Thicknesses of walls that must stand.
const WALLS: [f64; 4] = [3e-7, 1e-6, 1e-5, 0.1];

/// An embedded solid of the given volume.
fn built(what: &str, brep: Result<Brep, impl core::fmt::Debug>, volume: f64) {
    let brep = brep.unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let t = Tolerances::default();
    check(&brep).unwrap_or_else(|e| panic!("{what}: {e}"));
    check_orientation(&brep, t).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let found = crate::measure::volume(&brep).unwrap();
    assert!(
        (found - volume).abs() <= 1e-9 * volume,
        "{what}: volume {found}, not {volume}"
    );
}

/// A refusal between two of the faces `among`, at a local place where
/// `there` holds.
fn refused(
    what: &str,
    result: Result<Brep, ResurfaceError>,
    place: &Transform,
    among: &[FaceIx],
    there: impl Fn(Vec3) -> bool,
) {
    let Err(ResurfaceError::NotEmbedded { faces, at, kind }) = result else {
        panic!("{what}: {:?}", result.map(|_| ()));
    };
    assert_ne!(faces[0], faces[1], "{what}: {kind:?}");
    assert!(faces.iter().all(|f| among.contains(f)), "{what}: {faces:?}");
    let local = place.inverse().unwrap().point(Vec3::from_array(at));
    assert!(there(local), "{what}: {kind:?} at {local:?}");
}

/// The producer's result passes the local checks it is held to.
fn passes_local_checks(what: &str, brep: &Brep) {
    let t = Tolerances::default();
    crate::check::check_brep(brep, t).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    check_orientation(brep, t).unwrap_or_else(|e| panic!("{what}: {e:?}"));
}

/// A channel with a boss of radius 1 on its left wall, cap at `x = 4`.
fn bossed() -> Brep {
    unite(
        &channel(),
        &rod(v3(1.0, 5.0, 3.0), v3(1.0, 0.0, 0.0), 1.0, 3.0),
    )
}

#[test]
fn a_boss_pushed_through_a_remote_wall_is_refused() {
    let base = bossed();
    let x = v3(1.0, 0.0, 0.0);
    let cap = plane_at(&base, v3(4.0, 5.0, 3.0), x);
    let wall = plane_at(&base, v3(8.0, 5.0, 3.0), x * -1.0);
    let back = plane_at(&base, v3(10.0, 5.0, 3.0), x);
    let side = curved_at(&base, v3(3.0, 5.0, 4.0))[0];
    let radius = |p: Vec3| ((p.y - 5.0).powi(2) + (p.z - 3.0).powi(2)).sqrt();
    let volume = |by: f64| 264.0 + PI * (2.0 + by);
    for place in placements() {
        let placed = transform(&base, &place).unwrap();
        for wall in WALLS {
            let what = format!("{wall} short of the wall");
            let by = 4.0 - wall;
            built(&what, offset_faces(&placed, &[(cap, by)]), volume(by));
        }
        for by in [4.0 + 1e-6, 5.0, 7.0] {
            let what = format!("boss offset by {by}");
            let grown = offset_faces(&placed, &[(cap, by)]);
            refused(&what, grown, &place, &[side, cap, wall, back], |p| {
                near(radius(p), 1.0) && (near(p.x, 8.0) || near(p.x, 10.0))
            });
        }
        let flush = offset_faces(&placed, &[(cap, 4.0)]);
        refused("flush boss", flush, &place, &[side, cap, wall], |p| {
            near(p.x, 8.0) && radius(p) < 1.0 + 1e-8
        });
        // The same motion through `move_faces`.
        let push = |by| Transform::translation(place.vector(v3(by, 0.0, 0.0))).unwrap();
        built(
            "moved cap",
            move_faces(&placed, &[cap], &push(3.0)),
            volume(3.0),
        );
        let moved = move_faces(&placed, &[cap], &push(5.0));
        refused("moved cap", moved, &place, &[side, wall], |p| {
            near(radius(p), 1.0) && near(p.x, 8.0)
        });
    }
}

#[test]
fn a_thin_wall_driven_through_another_is_refused() {
    // A fin across `y` on the left wall, a fin across `z` on the right one.
    let left = bx([1.0, 4.9, 2.0], [4.0, 5.1, 4.0]);
    let right = bx([6.0, 3.0, 2.9], [9.0, 7.0, 3.1]);
    let base = unite(&unite(&channel(), &left), &right);
    let tip = plane_at(&base, v3(4.0, 5.0, 3.0), v3(1.0, 0.0, 0.0));
    let all: Vec<FaceIx> = (0..base.faces.len()).map(FaceIx).collect();
    for place in placements() {
        let placed = transform(&base, &place).unwrap();
        let grown = |by: f64| offset_faces(&placed, &[(tip, by)]);
        for wall in WALLS {
            let by = 2.0 - wall;
            built("fins apart", grown(by), 266.4 + 0.4 * by);
        }
        refused("fins", grown(3.0), &place, &all, |p| {
            within(p.x, 6.0, 7.0) && within(p.y, 4.9, 5.1) && within(p.z, 2.9, 3.1)
        });
    }
}

#[test]
fn a_blind_hole_through_the_far_side_is_refused() {
    let base = subtract(
        &bx([-2.0, -2.0, 0.0], [2.0, 2.0, 2.0]),
        &rod(v3(0.5, 0.0, 1.0), v3(0.0, 0.0, 1.0), 0.7, 2.0),
    );
    let floor = plane_at(&base, v3(0.5, 0.0, 1.0), v3(0.0, 0.0, 1.0));
    let bottom = plane_at(&base, v3(0.0, 0.0, 0.0), v3(0.0, 0.0, -1.0));
    let side = curved_at(&base, v3(1.2, 0.0, 1.5))[0];
    let rim = |p: Vec3| near(((p.x - 0.5).powi(2) + p.y * p.y).sqrt(), 0.7);
    for place in placements() {
        let placed = transform(&base, &place).unwrap();
        for wall in WALLS {
            // By the floor, by the bottom.
            let deep = offset_faces(&placed, &[(floor, wall - 1.0)]);
            built("floor", deep, 32.0 - PI * 0.49 * (2.0 - wall));
            let thin = offset_faces(&placed, &[(bottom, wall - 1.0)]);
            built("bottom", thin, 16.0 * (1.0 + wall) - PI * 0.49);
        }
        let deep = offset_faces(&placed, &[(floor, -1.5)]);
        refused("deep hole", deep, &place, &[side, bottom], |p| {
            near(p.z, 0.0) && rim(p)
        });
        let cut = offset_faces(&placed, &[(bottom, -1.5)]);
        refused("raised bottom", cut, &place, &[side, bottom], |p| {
            near(p.z, 1.5) && rim(p)
        });
        // The bottom tilted about its edge `x = -2`, `z = (x + 2) tan`: the
        // far side of the hole, `x = 1.2`, is met first, at tan = 1/3.2.
        let neutral = kgeom::surface::Plane::new(
            Frame::new(
                place.point(v3(-2.0, 0.0, 0.0)),
                place.vector(v3(1.0, 0.0, 0.0)),
                place.vector(v3(0.0, 1.0, 0.0)),
            )
            .unwrap(),
        );
        let pull = place.vector(v3(1.0, 0.0, 0.0));
        let tilt = |tan: f64| {
            let angle = kcore::math::atan2(tan, 1.0);
            draft_faces(&placed, &[bottom], pull, &neutral, angle)
        };
        let slope = 0.9 / 3.2;
        let volume = 32.0 - 32.0 * slope - PI * 0.49;
        built("tilted bottom", tilt(slope), volume);
        let slope = 1.2 / 3.2;
        let faces = [side, bottom, floor];
        refused("tilted through", tilt(slope), &place, &faces, |p| {
            within((p.x - 0.5).powi(2) + p.y * p.y, 0.0, 0.49) && near(p.z, (p.x + 2.0) * slope)
        });
    }
}

#[test]
fn bores_widened_into_each_other_are_refused() {
    // Bores along `x` at `z = 1` and along `y` at `z = 3`, both of radius
    // 0.7: 0.6 apart, and overlapping once both grow by 0.4.
    let a = rod(v3(-3.0, 0.0, 1.0), v3(1.0, 0.0, 0.0), 0.7, 6.0);
    let b = rod(v3(0.0, -3.0, 3.0), v3(0.0, 1.0, 0.0), 0.7, 6.0);
    // And side by side.
    let c = rod(v3(-3.0, 0.0, 3.0), v3(1.0, 0.0, 0.0), 0.7, 6.0);
    let block = subtract(&bx([-2.0, -2.0, -1.0], [2.0, 2.0, 5.0]), &a);
    let crossing = subtract(&block, &b);
    let parallel = subtract(&block, &c);
    for (what, base) in [("crossing", &crossing), ("parallel", &parallel)] {
        let bores = [
            curved_at(base, v3(0.0, 0.0, 1.7))[0],
            curved_at(base, v3(0.0, 0.0, 2.3))[0],
        ];
        let mut all = bores.to_vec();
        all.extend((0..base.faces.len()).map(FaceIx));
        for place in placements() {
            let placed = transform(base, &place).unwrap();
            let wide = |by: f64| offset_faces(&placed, &bores.map(|f| (f, -by)));
            for wall in WALLS {
                let by = 0.3 - 0.5 * wall;
                let r = 0.7 + by;
                built(what, wide(by), 96.0 - 8.0 * PI * r * r);
            }
            let second = |p: Vec3| if what == "crossing" { p.x } else { p.y };
            let on = |across: f64, h: f64| near((across * across + h * h).sqrt(), 1.1);
            if what == "crossing" {
                refused(what, wide(0.4), &place, &bores, |p| {
                    on(p.y, p.z - 1.0) && on(second(p), p.z - 3.0)
                });
            } else {
                // Their mouths cross in the end planes, which the
                // substitution itself refuses.
                let found = wide(0.4);
                assert!(
                    matches!(found, Err(ResurfaceError::BoundaryCrosses { .. })),
                    "{what}: {:?}",
                    found.map(|_| ())
                );
            }
        }
    }
}

/// The volume of `solid` less that of `inner`.
fn wall(solid: f64, inner: f64) -> f64 {
    solid - inner
}

#[test]
fn shells_whose_walls_cross_join() {
    // Inner walls through each other: around two bores 1.0 apart (axes),
    // around a ball cavity 0.5 behind the outer wall; and a blind hole whose
    // wall grows through the inner bottom.
    let z = v3(0.0, 0.0, 1.0);
    let bored = subtract(
        &bx([0.0; 3], [6.0; 3]),
        &rod(v3(3.0, 2.0, -1.0), z, 0.3, 8.0),
    );
    let bored = subtract(&bored, &rod(v3(3.0, 3.0, -1.0), z, 0.3, 8.0));
    let ball = sphere(&Frame::world().with_origin(v3(3.5, 0.0, 0.0)), 1.0).unwrap();
    let hollowed = hollow(&bx([-5.0; 3], [5.0; 3]), &[ball]);
    let drilled = subtract(
        &bx([-20.0, -20.0, -10.0], [20.0, 20.0, 10.0]),
        &rod(v3(0.0, 0.0, -4.0), z, 5.0, 20.0),
    );
    let ball_of = |r: f64| 4.0 / 3.0 * PI * r * r * r;
    // Outer walls through each other: a boss growing toward the far wall.
    let boss = unite(
        &channel(),
        &rod(v3(1.0, 5.5, 3.0), v3(1.0, 0.0, 0.0), 0.3, 6.0),
    );
    let grown = |t: f64| {
        let (w, h, d) = (10.0 + 2.0 * t, 8.0 + 2.0 * t, 6.0 + 2.0 * t);
        (w * h - (6.0 - 2.0 * t) * 6.0) * d + PI * (0.3 + t) * (0.3 + t) * 5.0
    };
    for place in placements() {
        let at = |b: &Brep| transform(b, &place).unwrap();
        let (bored, hollowed, drilled, boss) = (at(&bored), at(&hollowed), at(&drilled), at(&boss));
        // The inner bores end 0.1 inside each end.
        let inner = |t: f64| {
            let e = 6.0 - 2.0 * t;
            e * e * e - 2.0 * PI * (0.3 + t) * (0.3 + t) * e
        };
        let solid = 216.0 - 2.0 * PI * 0.09 * 6.0;
        built(
            "two bores",
            shell(&bored, &[], 0.15),
            wall(solid, inner(0.15)),
        );
        // The two inner bores overlap in a lens.
        let half = (0.55_f64 * 0.55 - 0.25).sqrt();
        let lens = 2.0 * (0.55 * 0.55 * kcore::math::atan2(half, 0.5) - 0.5 * half);
        built(
            "two bores in one",
            shell(&bored, &[], 0.25),
            wall(solid, inner(0.25) + lens * 5.5),
        );

        let solid = 1000.0 - ball_of(1.0);
        let inner = |t: f64| (10.0 - 2.0 * t).powi(3) - ball_of(1.0 + t);
        for t in [0.2, 0.25 - 5e-7] {
            built("ball", shell(&hollowed, &[], t), wall(solid, inner(t)));
        }
        // The grown ball leaves the inner wall by a cap 0.1 high.
        let cap = PI * 0.01 * (3.0 * 1.3 - 0.1) / 3.0;
        built(
            "ball in the wall",
            shell(&hollowed, &[], 0.3),
            wall(solid, inner(0.3) + cap),
        );

        let solid = 32000.0 - PI * 25.0 * 14.0;
        let inner = |t: f64| {
            let (w, h) = (40.0 - 2.0 * t, 20.0 - 2.0 * t);
            w * w * h - PI * (5.0 + t) * (5.0 + t) * 14.0
        };
        for t in [2.0, 3.0 - 1e-6] {
            built("blind hole", shell(&drilled, &[], t), wall(solid, inner(t)));
        }
        // The hole's wall stands on the bottom: the cavity is a ring.
        let ring = (32.0 * 32.0 - PI * 81.0) * 12.0;
        built(
            "blind hole to the bottom",
            shell(&drilled, &[], 4.0),
            wall(solid, ring),
        );

        let outward = |t: f64| shell_outward(&boss, &[], t);
        built("boss", outward(0.4), wall(grown(0.4), grown(0.0)));
        // The grown boss runs 0.2 into the grown far wall.
        let short = PI * 0.9 * 0.9 * 0.2;
        built("boss", outward(0.6), wall(grown(0.6) - short, grown(0.0)));
    }
}

/// A square turn that comes back `aside` of its start and runs on by `on`.
fn returning(aside: f64, on: f64) -> Vec<PathPiece> {
    let line = |length: f64| PathPiece::Line { length };
    let turn = PathPiece::Arc {
        radius: 1.0,
        angle: 0.5 * core::f64::consts::PI,
        toward: Vec2::new(1.0, 0.0),
    };
    let mut path = vec![
        line(4.0),
        turn,
        line(2.0),
        turn,
        line(4.0),
        turn,
        line(2.0 - aside),
        turn,
    ];
    if on > 0.0 {
        path.push(line(on));
    }
    path
}

/// The witness, in local coordinates, of a sweep refused between `pieces`.
fn swept_into_itself(
    what: &str,
    result: Result<Brep, BuildError>,
    place: &Transform,
    pieces: [usize; 2],
) -> Vec3 {
    let Err(BuildError::NotEmbedded {
        pieces: named, at, ..
    }) = result
    else {
        panic!("{what}: {:?}", result.map(|_| ()));
    };
    assert_eq!(named, Some(pieces), "{what}");
    place.inverse().unwrap().point(Vec3::from_array(at))
}

#[test]
fn a_sweep_that_returns_into_itself_is_refused() {
    // Profile `[-0.3, 0.5] × [-0.2, 0.4]`; the path stays in `y = 0` and the
    // last run lies `aside` in `x` beside the first.
    let bar = profile(
        polygon(&[(-0.3, -0.2), (0.5, -0.2), (0.5, 0.4), (-0.3, 0.4)]),
        vec![],
    );
    // The centroid runs at `x = 0.1`, inside every turn.
    let volume =
        |aside: f64, on: f64| 0.48 * (4.0 + 2.0 + 4.0 + 2.0 - aside + on + 4.0 * 0.5 * PI * 0.9);
    for (frame, place) in [Frame::world(), tilted()].iter().zip(placements()) {
        let sweep = |aside: f64, on: f64| sweep_profile(frame, &bar, &returning(aside, on));
        for wall in WALLS {
            let aside = 0.8 + wall;
            built("apart", sweep(aside, 2.0), volume(aside, 2.0));
        }
        // Overlapping by a sliver no carried interior point enters; side by
        // side in contact.
        for (aside, on) in [(0.79, 2.0), (0.8, 2.0)] {
            let p = swept_into_itself("runs", sweep(aside, on), &place, [0, 8]);
            assert!(within(p.x, aside - 0.3, 0.5), "{p:?}");
            assert!(within(p.y, -0.2, 0.4) && within(p.z, 0.0, 2.0), "{p:?}");
        }
        // The end cap on the start cap, half a width aside.
        let p = swept_into_itself("cap on cap", sweep(0.4, 0.0), &place, [0, 7]);
        assert!(near(p.z, 0.0) && within(p.x, 0.1, 0.5) && within(p.y, -0.2, 0.4));
    }
}

#[test]
fn a_cut_grazing_a_reentrant_edge_is_caught() {
    // The wedge face `x + y = 3` runs through the step's inner edge
    // `(2, 1)`: what remains hangs together in that line only.
    let step = extruded(
        &[
            (0.0, 0.0),
            (4.0, 0.0),
            (4.0, 1.0),
            (2.0, 1.0),
            (2.0, 3.0),
            (0.0, 3.0),
        ],
        5.0,
    );
    let below = Frame::world().with_origin(v3(0.0, 0.0, -1.0));
    let wedge = |c: f64| {
        let outer = polygon(&[(-1.0, -1.0), (c + 1.0, -1.0), (-1.0, c + 1.0)]);
        extrude_profile(&below, &profile(outer, vec![]), 7.0).unwrap()
    };
    for place in placements() {
        let placed = transform(&step, &place).unwrap();
        let cut = |c: f64| subtract(&placed, &transform(&wedge(c), &place).unwrap());
        check(&cut(2.5)).unwrap();
        let apart = cut(3.5);
        check(&apart).unwrap();
        assert_eq!(apart.solids.len(), 2);
        let grazed = cut(3.0);
        passes_local_checks("grazing cut", &grazed);
        caught("grazing cut", &grazed, &place, &[EdgeMeetsFace], |p| {
            near(p.x, 2.0) && near(p.y, 1.0) && within(p.z, 0.0, 5.0)
        });
    }
}

/// The straight edge whose midpoint is `p`.
fn edge_about(brep: &Brep, p: Vec3) -> EdgeIx {
    let found = (0..brep.edges.len()).find(|&e| match brep.edges[e].span {
        crate::brep::EdgeSpan::Bounded {
            vertices: [a, b], ..
        } => {
            let mid = (brep.vertices[a.0].point + brep.vertices[b.0].point) * 0.5;
            (mid - p).norm() < 1e-9
        }
        crate::brep::EdgeSpan::Ring => false,
    });
    EdgeIx(found.expect("edge"))
}

#[test]
fn a_blend_grazing_a_neighbour_or_swallowing_it_is_refused() {
    let pocketed = subtract(
        &bx([0.0; 3], [4.0, 4.0, 2.0]),
        &bx([1.0, 1.0, 1.0], [3.0, 3.0, 3.0]),
    );
    let upright = edge_about(&pocketed, v3(0.0, 0.0, 1.0));
    let plain = bx([0.0; 3], [2.0, 3.0, 4.0]);
    let long = edge_about(&plain, v3(0.0, 0.0, 2.0));
    for place in placements() {
        let placed = transform(&pocketed, &place).unwrap();
        let bevel =
            |distance: f64| blend_edges(&placed, &[upright], EdgeBlend::Chamfer { distance });
        for wall in WALLS {
            let d = 2.0 - wall;
            built("bevel", bevel(d), 28.0 - d * d);
        }
        let grazed = bevel(2.0);
        let Err(BlendError::NotEmbedded { between, at, .. }) = grazed else {
            panic!("{:?}", grazed.map(|_| ()));
        };
        assert!(
            between.contains(&Some(FaceOrigin::Edge(upright))),
            "{between:?}"
        );
        let p = place.inverse().unwrap().point(Vec3::from_array(at));
        assert!(near(p.x, 1.0) && near(p.y, 1.0) && within(p.z, 1.0, 2.0));
        // A chamfer as wide as the face beside it would remove that face;
        // the blend itself refuses, since it no longer meets both faces.
        let placed = transform(&plain, &place).unwrap();
        let swallowed = blend_edges(&placed, &[long], EdgeBlend::Chamfer { distance: 2.0 });
        assert!(
            matches!(swallowed, Err(BlendError::Interference { .. })),
            "{swallowed:?}"
        );
    }
}
