//! Substitutions around edges on intersection curves, against the fixtures
//! of [`crate::ssi::solids`] rebuilt at the new dimensions: assembled by hand
//! and measured by quadrature of their definition.

use core::f64::consts::PI;

use kcore::math::{cos, sin};
use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::surface::{Cylinder, Plane};
use kgeom::vec::Vec3;

use super::*;
use crate::measure;
use crate::offset::offset_faces;
use crate::ssi::solids::{
    self, BORES, Bore, CUT_CONES, CutCone, Mass, Solid, bored_shaft, cut_cone, drilled_ball,
    parted_torus, placements, sliced_torus,
};
use crate::tess::{TessOptions, tessellate};

/// Edges on intersection curves.
fn general(brep: &Brep) -> usize {
    let on = |e: &&BrepEdge| matches!(brep.curves[e.curve.0], BrepCurve::Intersection(_));
    brep.edges.iter().filter(on).count()
}

/// A valid solid with the expected measures.
fn agree(got: Result<Brep, ResurfaceError>, want: &Mass, what: &str) -> Brep {
    let brep = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
    check_brep(&brep, Tolerances::default()).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    check_orientation(&brep, Tolerances::default()).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let mass = measure::mass_properties(&brep).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let near = |a: f64, b: f64| (a - b).abs() <= 1e-10 * (1.0 + b.abs());
    assert!(
        near(mass.volume, want.volume),
        "{what}: volume {} for {}",
        mass.volume,
        want.volume
    );
    assert!(
        near(mass.area, want.area),
        "{what}: area {} for {}",
        mass.area,
        want.area
    );
    let miss = mass.centroid.dist(want.centroid);
    assert!(
        miss <= 1e-10 * (1.0 + want.centroid.norm()),
        "{what}: centroid off by {miss}"
    );
    brep
}

/// The same, with the fixture's topology.
fn same(got: Result<Brep, ResurfaceError>, want: &Solid, what: &str) -> Brep {
    let brep = agree(got, &want.mass, what);
    let counts = |b: &Brep| (b.faces.len(), b.edges.len(), b.vertices.len(), general(b));
    assert_eq!(counts(&brep), counts(&want.brep), "{what}");
    brep
}

/// The mesh of a result encloses its volume to the order of its tolerance.
fn meshed(brep: &Brep, want: &Mass, what: &str) {
    let mesh = tessellate(brep, &TessOptions::new(0.01)).unwrap_or_else(|e| panic!("{what}: {e}"));
    let off = (mesh.volume() - want.volume).abs();
    assert!(off <= 0.01 * want.area, "{what}: mesh volume off by {off}");
}

fn same_volume(brep: &Brep, want: f64) {
    let got = measure::volume(brep).unwrap();
    assert!((got - want).abs() < 1e-10, "volume {got} for {want}");
}

const SHAFT: FaceIx = FaceIx(0);
const TOP: FaceIx = FaceIx(1);
const BOTTOM: FaceIx = FaceIx(2);
const HOLE: FaceIx = FaceIx(3);

fn direction(place: &Frame, v: [f64; 3]) -> Vec3 {
    place.point_at(v[0], v[1], v[2]) - place.origin()
}

fn bored_shafts(place: Frame, moves: &[f64], all: bool) {
    for (name, bore) in BORES {
        let solid = bored_shaft(name, &place, bore);
        let check = |moves: &[(FaceIx, f64)], bore: Bore| {
            let what = format!("{name} {moves:?}");
            let want = bored_shaft(name, &place, bore);
            let out = same(offset_faces(&solid.brep, moves), &want, &what);
            (out, want, what)
        };
        for &d in moves {
            check(
                &[(SHAFT, d)],
                Bore {
                    shaft: bore.shaft + d,
                    ..bore
                },
            );
            // Outward from the material is into the hole.
            check(
                &[(HOLE, d)],
                Bore {
                    radius: bore.radius - d,
                    ..bore
                },
            );
            check(
                &[(TOP, d), (BOTTOM, d)],
                Bore {
                    half: bore.half + d,
                    ..bore
                },
            );
        }
        if !all {
            continue;
        }
        let t = 0.06;
        let every = [SHAFT, TOP, BOTTOM, HOLE].map(|f| (f, -t));
        let (out, want, what) = check(
            &every,
            Bore {
                shaft: bore.shaft - t,
                half: bore.half - t,
                radius: bore.radius + t,
                ..bore
            },
        );
        meshed(&out, &want.mass, &what);
    }
}

fn every_face_of_a_bored_shaft_moves_out(place: Frame) {
    bored_shafts(place, &[0.1], false);
}

fn every_face_of_a_bored_shaft_moves_in(place: Frame) {
    bored_shafts(place, &[-0.05], true);
}

fn a_cross_hole_is_moved_and_turned(place: Frame) {
    for (name, bore) in BORES {
        let solid = bored_shaft(name, &place, bore);
        let across = Transform::translation(direction(&place, [0.0, 0.05, 0.0])).unwrap();
        let want = bored_shaft(
            name,
            &place,
            Bore {
                offset: bore.offset + 0.05,
                ..bore
            },
        );
        same(move_faces(&solid.brep, &[HOLE], &across), &want, name);
        // The bore runs along (cos τ, 0, sin τ): turning about −y adds.
        let about = place.point_at(0.0, 0.0, 0.0);
        let turn = Transform::rotation(about, direction(&place, [0.0, -1.0, 0.0]), 0.2);
        let want = bored_shaft(
            name,
            &place,
            Bore {
                tilt: bore.tilt + 0.2,
                ..bore
            },
        );
        let out = same(
            move_faces(&solid.brep, &[HOLE], &turn.unwrap()),
            &want,
            name,
        );
        meshed(&out, &want.mass, name);
    }
}

const CONE: FaceIx = FaceIx(0);
const CUT: FaceIx = FaceIx(1);
const BASE: FaceIx = FaceIx(2);
const LID: FaceIx = FaceIx(3);

fn every_face_of_a_cut_cone_moves_like_the_rebuilt_fixture(place: Frame) {
    for (name, cut) in CUT_CONES {
        let solid = cut_cone(name, &place, cut);
        let slope = (cut.base - cut.top) / cut.height;
        let slant = (1.0 + slope * slope).sqrt();
        for d in [0.05, -0.1] {
            let what = format!("{name} by {d}");
            let moved = |face| offset_faces(&solid.brep, &[(face, d)]);
            let flat = CutCone {
                distance: cut.distance + d,
                ..cut
            };
            same(moved(CUT), &cut_cone(name, &place, flat), &what);
            let wide = CutCone {
                base: cut.base + d * slant,
                top: cut.top + d * slant,
                ..cut
            };
            let want = cut_cone(name, &place, wide);
            let out = same(moved(CONE), &want, &what);
            meshed(&out, &want.mass, &what);
            let tall = CutCone {
                height: cut.height + d,
                top: cut.top - slope * d,
                ..cut
            };
            same(moved(LID), &cut_cone(name, &place, tall), &what);
            let deep = CutCone {
                height: cut.height + d,
                base: cut.base + slope * d,
                distance: cut.distance + d * sin(cut.lean),
                ..cut
            };
            let below = place.with_origin(place.point_at(0.0, 0.0, -d));
            same(moved(BASE), &cut_cone(name, &below, deep), &what);
        }
    }
}

/// The same edge as a hyperbola, a parabola and an ellipse: the flat of a
/// cut cone drafted about its line on the base.
#[test]
fn a_drafted_flat_passes_through_every_conic() {
    for place in placements() {
        let (name, cut) = CUT_CONES[0];
        let solid = cut_cone(name, &place, cut);
        let ruling = kcore::math::atan2(1.0, 2.0);
        let neutral = Plane::new(place);
        let tilted = |angle: f64| CutCone {
            lean: angle,
            distance: cut.distance * cos(angle),
            ..cut
        };
        let draft = |b: &Brep, angle| draft_faces(b, &[CUT], place.z(), &neutral, angle);
        for angle in [-0.1, 0.15, ruling] {
            let want = cut_cone(name, &place, tilted(angle));
            same(draft(&solid.brep, angle), &want, "drafted flat");
        }
        // Steeper than the rulings: ellipse arcs, as normalization has them.
        let steep = ruling + 0.1;
        let want = solids::cut_cone_measures(&place, tilted(steep));
        let out = agree(draft(&solid.brep, steep), &want, "steep flat");
        assert_eq!(general(&out), 0);
        let ellipses = out
            .curves
            .iter()
            .filter(|c| matches!(c, BrepCurve::Ellipse(_)));
        assert_eq!(ellipses.count(), 2);
        // And back.
        let upright = Plane::new(
            Frame::new(place.point_at(cut.distance, 0.0, 0.0), place.x(), place.y()).unwrap(),
        );
        let back = replace_face(&out, CUT, BrepSurface::Plane(upright));
        same(back, &solid, "upright flat");
    }
}

fn balls_move_like_the_rebuilt_fixtures(place: Frame) {
    let (ball, flat) = (FaceIx(0), FaceIx(1));
    for (r, x) in [(0.4, 0.7), (0.6, 1.2)] {
        let solid = drilled_ball("ball", &place, 1.5, r, x);
        for d in [0.08, -0.07] {
            let what = format!("ball {r} {x} by {d}");
            let want = drilled_ball("ball", &place, 1.5 + d, r, x);
            same(offset_faces(&solid.brep, &[(ball, d)]), &want, &what);
            let want = drilled_ball("ball", &place, 1.5, r - d, x);
            same(offset_faces(&solid.brep, &[(flat, d)]), &want, &what);
            let shift = Transform::translation(direction(&place, [d, 0.0, 0.0])).unwrap();
            let want = drilled_ball("ball", &place, 1.5, r, x + d);
            let out = same(move_faces(&solid.brep, &[flat], &shift), &want, &what);
            meshed(&out, &want.mass, &what);
        }
    }
}

fn tori_move_like_the_rebuilt_fixtures(place: Frame) {
    let (tube, flat) = (FaceIx(0), FaceIx(1));
    let (big, small, lean, height) = (2.0, 0.6, 0.2, 0.1);
    let solid = sliced_torus("sliced", &place, (big, small), (lean, height));
    let other = parted_torus("parted", &place, (big, small), (0.25, 0.4));
    for d in [0.05, -0.08] {
        let what = format!("torus by {d}");
        let want = sliced_torus("sliced", &place, (big, small + d), (lean, height));
        same(offset_faces(&solid.brep, &[(tube, d)]), &want, &what);
        let want = sliced_torus("sliced", &place, (big, small), (lean, height + d));
        let out = same(offset_faces(&solid.brep, &[(flat, d)]), &want, &what);
        meshed(&out, &want.mass, &what);
        let want = parted_torus("parted", &place, (big, small + d), (0.25, 0.4));
        same(offset_faces(&other.brep, &[(tube, d)]), &want, &what);
        let want = parted_torus("parted", &place, (big, small), (0.25, 0.4 + d));
        let ends = [(FaceIx(1), d), (FaceIx(2), d)];
        same(offset_faces(&other.brep, &ends), &want, &what);
    }
}

/// Closed edges run together, come apart and vanish; edges are passed by.
fn holes_break_out_close_in_and_leave(place: Frame) {
    // A hole breaks out of the side of a shaft turned down.
    let bore = BORES[1].1;
    let solid = bored_shaft("hole", &place, bore);
    let thin = bored_shaft("groove", &place, Bore { shaft: 0.7, ..bore });
    same(
        offset_faces(&solid.brep, &[(SHAFT, -0.3)]),
        &thin,
        "break out",
    );
    // And closes in again, or by moving it.
    same(
        offset_faces(&thin.brep, &[(SHAFT, 0.3)]),
        &solid,
        "close in",
    );
    let shift = Transform::translation(direction(&place, [0.0, 0.4, 0.0])).unwrap();
    let want = bored_shaft(
        "groove",
        &place,
        Bore {
            offset: 0.75,
            ..bore
        },
    );
    same(move_faces(&solid.brep, &[HOLE], &shift), &want, "moved out");
    // Turned down past the hole nothing of it is left.
    let bore = Bore {
        radius: 0.2,
        offset: 0.6,
        ..bore
    };
    let solid = bored_shaft("far hole", &place, bore);
    let rod = |r: f64| Mass {
        volume: PI * r * r * 4.0,
        area: 2.0 * PI * r * (r + 4.0),
        centroid: place.origin(),
        central: [[0.0; 3]; 3],
    };
    let out = agree(
        offset_faces(&solid.brep, &[(SHAFT, -0.65)]),
        &rod(0.35),
        "past",
    );
    assert_eq!((out.faces.len(), out.edges.len()), (3, 2));
    let away = Transform::translation(direction(&place, [0.0, 0.7, 0.0])).unwrap();
    let out = agree(
        move_faces(&solid.brep, &[HOLE], &away),
        &rod(1.0),
        "moved away",
    );
    assert_eq!(out.faces.len(), 3);

    // The same for a ball.
    let drilled = drilled_ball("drilled", &place, 1.5, 0.4, 0.7);
    let notched = drilled_ball("notched", &place, 1.0, 0.4, 0.7);
    let grow = |b: &Brep, d: f64| offset_faces(b, &[(FaceIx(0), d)]);
    same(grow(&drilled.brep, -0.5), &notched, "notch");
    same(grow(&notched.brep, 0.5), &drilled, "drilled again");
    let r = 0.25;
    let whole = Mass {
        volume: 4.0 / 3.0 * PI * r * r * r,
        area: 4.0 * PI * r * r,
        centroid: place.origin(),
        central: [[0.0; 3]; 3],
    };
    for solid in [&drilled.brep, &notched.brep] {
        let radius = if core::ptr::eq(solid, &drilled.brep) {
            1.5
        } else {
            1.0
        };
        let out = agree(grow(solid, r - radius), &whole, "whole ball");
        assert_eq!((out.faces.len(), out.edges.len()), (1, 0));
    }

    // A flat moved out past the top of its cone frustum.
    let (name, cut) = CUT_CONES[0];
    let solid = cut_cone(name, &place, cut);
    let want = cut_cone(name, &place, CUT_CONES[1].1);
    same(
        offset_faces(&solid.brep, &[(CUT, 0.7)]),
        &want,
        "past the top",
    );
    // The way back parts the hyperbola.
    same(
        offset_faces(&want.brep, &[(CUT, -0.7)]),
        &solid,
        "back below the top",
    );
    // The slice of a torus lifted off it.
    let solid = sliced_torus("sliced", &place, (2.0, 0.6), (0.2, 0.1));
    let whole = Mass {
        volume: 2.0 * PI * PI * 2.0 * 0.36,
        area: 4.0 * PI * PI * 2.0 * 0.6,
        centroid: place.origin(),
        central: [[0.0; 3]; 3],
    };
    agree(
        offset_faces(&solid.brep, &[(FaceIx(1), 1.5)]),
        &whole,
        "whole torus",
    );
}

/// What has no certified outcome on the source topology is refused.
fn changes_of_shape_beyond_the_topology_are_refused(place: Frame) {
    let hole = bored_shaft("hole", &place, BORES[0].1);
    // The hole reaches the shaft's radius: its rings cross.
    let got = offset_faces(&hole.brep, &[(HOLE, -0.5)]);
    assert!(got.is_err(), "{got:?}");
    // Wider than the shaft, it cuts it in two.
    let got = offset_faces(&hole.brep, &[(HOLE, -0.7)]);
    assert!(got.is_err(), "{got:?}");
    // Caps moved into the hole and past it; the hole moved out of an end.
    for d in [-1.7, -2.2, -1.5, -2.5] {
        let got = offset_faces(&hole.brep, &[(TOP, d)]);
        assert!(got.is_err(), "{d}: {got:?}");
    }
    let moved = |z: f64| {
        let up = Transform::translation(direction(&place, [0.0, 0.0, z])).unwrap();
        move_faces(&hole.brep, &[HOLE], &up)
    };
    let got = moved(3.0);
    assert!(got.is_err(), "{got:?}");
    // The hole opened by an end of the shaft: what it takes is the integral
    // over the height `sin(u) / 2` about its axis, below that end, of the
    // shaft's section with the slab `|y| < cos(u) / 2`.
    let asin = |x: f64| kcore::math::atan2(x, ((1.0 - x) * (1.0 + x)).sqrt());
    for z in [1.7, 2.3] {
        let slab = |u: f64| {
            let h = 0.5 * cos(u);
            2.0 * (h * (1.0 - h * h).sqrt() + asin(h)) * h
        };
        let (from, to) = (-0.5 * PI, asin((2.0 - z) / 0.5));
        let steps = 2000;
        let step = (to - from) / f64::from(steps);
        let sum: f64 = (0..=steps)
            .map(|i| {
                let weight = match i {
                    0 => 1.0,
                    i if i == steps => 1.0,
                    i if i % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                weight * slab(from + step * f64::from(i))
            })
            .sum();
        same_volume(&moved(z).unwrap(), 4.0 * PI - sum * step / 3.0);
    }
    // The rod with two round ends a cylinder cuts from a ball: grown, the
    // ball's one face would fall into two.
    let ball = drilled_ball("notched", &place, 1.0, 0.4, 0.7);
    let mut lens = ball.brep.clone();
    for face in &mut lens.faces {
        if matches!(lens.surfaces[face.surface.0], BrepSurface::Cylinder(_)) {
            face.sense = ktopo::entity::Sense::Forward;
        }
        for u in face.loops.iter_mut().flat_map(|l| &mut l.uses) {
            u.sense = match u.sense {
                ktopo::entity::Sense::Forward => ktopo::entity::Sense::Reversed,
                ktopo::entity::Sense::Reversed => ktopo::entity::Sense::Forward,
            };
        }
    }
    check_orientation(&lens, Tolerances::default()).unwrap();
    same_volume(&lens, 4.0 / 3.0 * PI - ball.mass.volume);
    let smaller = drilled_ball("notched", &place, 0.95, 0.4, 0.7);
    let shrunk = offset_faces(&lens, &[(FaceIx(0), -0.05)]).unwrap();
    same_volume(
        &shrunk,
        4.0 / 3.0 * PI * 0.95 * 0.95 * 0.95 - smaller.mass.volume,
    );
    let got = offset_faces(&lens, &[(FaceIx(0), 0.5)]);
    assert!(got.is_err(), "{got:?}");
    // A torus against a cylinder off its axis has no solved meeting.
    let torus = sliced_torus("sliced", &place, (2.0, 0.6), (0.2, 0.1));
    let frame = Frame::new(place.point_at(0.0, 0.0, -9.0), place.x(), place.y()).unwrap();
    let round = BrepSurface::Cylinder(Cylinder::new(frame, 9.1).unwrap());
    let got = replace_face(&torus.brep, FaceIx(1), round);
    assert!(
        matches!(got, Err(ResurfaceError::NonRepresentableMeeting { .. })),
        "{got:?}"
    );
}

/// One test per solid and placement, to spread the work.
macro_rules! placed {
    ($($name:ident)*) => {$(
        mod $name {
            #[test]
            fn world() {
                super::$name(super::placements()[0]);
            }
            #[test]
            fn turned() {
                super::$name(super::placements()[1]);
            }
            #[test]
            fn far() {
                super::$name(super::placements()[2]);
            }
        }
    )*};
}

placed! {
    every_face_of_a_bored_shaft_moves_out
    every_face_of_a_bored_shaft_moves_in
    a_cross_hole_is_moved_and_turned
    every_face_of_a_cut_cone_moves_like_the_rebuilt_fixture
    balls_move_like_the_rebuilt_fixtures
    tori_move_like_the_rebuilt_fixtures
    holes_break_out_close_in_and_leave
    changes_of_shape_beyond_the_topology_are_refused
}
