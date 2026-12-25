//! Defective results of real producers: each returns `Ok` with a form that
//! satisfies `check_brep` and `check_orientation` but is not embedded.

use super::*;
use crate::blend::{BlendError, EdgeBlend, blend_edges};
use crate::build::sweep_profile;
use crate::check::check_orientation;
use crate::offset::offset_faces;
use crate::resurface::move_faces;
use ViolationKind::*;

/// The producer's result passes the local checks it is held to today.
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
fn an_offset_that_pushes_a_boss_through_a_remote_wall_is_caught() {
    let base = bossed();
    let cap = plane_at(&base, v3(4.0, 5.0, 3.0), v3(1.0, 0.0, 0.0));
    let radius = |p: Vec3| ((p.y - 5.0).powi(2) + (p.z - 3.0).powi(2)).sqrt();
    for place in placements() {
        let placed = transform(&base, &place).unwrap();
        check(&placed).unwrap();
        // Short of the wall, into it, through it.
        check(&offset_faces(&placed, &[(cap, 3.0)]).unwrap()).unwrap();
        for by in [5.0, 7.0] {
            let what = format!("boss offset by {by}");
            let grown = offset_faces(&placed, &[(cap, by)]).unwrap();
            passes_local_checks(&what, &grown);
            caught(&what, &grown, &place, &[FacesMeet], |p| {
                near(radius(p), 1.0) && (near(p.x, 8.0) || near(p.x, 10.0))
            });
        }
        // Flush with the wall.
        let flush = offset_faces(&placed, &[(cap, 4.0)]).unwrap();
        let kinds = [FacesOverlap, EdgeMeetsFace];
        caught("flush boss", &flush, &place, &kinds, |p| {
            near(p.x, 8.0) && radius(p) < 1.0 + 1e-8
        });
        // The same motion through `move_faces`.
        let push = Transform::translation(place.vector(v3(5.0, 0.0, 0.0))).unwrap();
        let moved = move_faces(&placed, &[cap], &push).unwrap();
        caught("moved cap", &moved, &place, &[FacesMeet], |p| {
            near(radius(p), 1.0) && near(p.x, 8.0)
        });
    }
}

#[test]
fn an_offset_that_drives_one_thin_wall_through_another_is_caught() {
    // A fin across `y` on the left wall, a fin across `z` on the right one.
    let left = bx([1.0, 4.9, 2.0], [4.0, 5.1, 4.0]);
    let right = bx([6.0, 3.0, 2.9], [9.0, 7.0, 3.1]);
    let base = unite(&unite(&channel(), &left), &right);
    let tip = plane_at(&base, v3(4.0, 5.0, 3.0), v3(1.0, 0.0, 0.0));
    for place in placements() {
        let placed = transform(&base, &place).unwrap();
        check(&placed).unwrap();
        check(&offset_faces(&placed, &[(tip, 1.9)]).unwrap()).unwrap();
        let grown = offset_faces(&placed, &[(tip, 3.0)]).unwrap();
        passes_local_checks("fins", &grown);
        let kinds = [EdgeMeetsFace, FacesMeet];
        caught("fins", &grown, &place, &kinds, |p| {
            within(p.x, 6.0, 7.0) && within(p.y, 4.9, 5.1) && within(p.z, 2.9, 3.1)
        });
    }
}

#[test]
fn an_offset_that_deepens_a_blind_hole_through_the_far_side_is_caught() {
    let base = subtract(
        &bx([-2.0, -2.0, 0.0], [2.0, 2.0, 2.0]),
        &rod(v3(0.5, 0.0, 1.0), v3(0.0, 0.0, 1.0), 0.7, 2.0),
    );
    let floor = plane_at(&base, v3(0.5, 0.0, 1.0), v3(0.0, 0.0, 1.0));
    for place in placements() {
        let placed = transform(&base, &place).unwrap();
        check(&offset_faces(&placed, &[(floor, -0.5)]).unwrap()).unwrap();
        let deep = offset_faces(&placed, &[(floor, -1.5)]).unwrap();
        passes_local_checks("deep hole", &deep);
        caught("deep hole", &deep, &place, &[FacesMeet], |p| {
            near(p.z, 0.0) && near(((p.x - 0.5).powi(2) + p.y * p.y).sqrt(), 0.7)
        });
    }
}

#[test]
fn an_offset_that_widens_crossing_bores_into_each_other_is_caught() {
    // Bores along `x` at `z = 1` and along `y` at `z = 3`, both of radius
    // 0.7: 0.6 apart, and overlapping once both grow by 0.4.
    let a = rod(v3(-3.0, 0.0, 1.0), v3(1.0, 0.0, 0.0), 0.7, 6.0);
    let b = rod(v3(0.0, -3.0, 3.0), v3(0.0, 1.0, 0.0), 0.7, 6.0);
    let base = subtract(&subtract(&bx([-2.0, -2.0, -1.0], [2.0, 2.0, 5.0]), &a), &b);
    let bores = [
        curved_at(&base, v3(0.0, 0.0, 1.7))[0],
        curved_at(&base, v3(0.0, 0.0, 2.3))[0],
    ];
    for place in placements() {
        let placed = transform(&base, &place).unwrap();
        let wide = |by: f64| offset_faces(&placed, &bores.map(|f| (f, -by))).unwrap();
        check(&wide(0.2)).unwrap();
        let crossed = wide(0.4);
        passes_local_checks("bores", &crossed);
        caught("bores", &crossed, &place, &[FacesMeet], |p| {
            near((p.y * p.y + (p.z - 1.0).powi(2)).sqrt(), 1.1)
                && near((p.x * p.x + (p.z - 3.0).powi(2)).sqrt(), 1.1)
        });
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

#[test]
fn a_sweep_that_returns_into_itself_is_caught() {
    // Profile `[-0.3, 0.5] × [-0.2, 0.4]`; the path stays in `y = 0` and the
    // last run lies `aside` in `x` beside the first.
    let bar = profile(
        polygon(&[(-0.3, -0.2), (0.5, -0.2), (0.5, 0.4), (-0.3, 0.4)]),
        vec![],
    );
    for (frame, place) in [Frame::world(), tilted()].iter().zip(placements()) {
        let sweep = |aside: f64, on: f64| sweep_profile(frame, &bar, &returning(aside, on));
        check(&sweep(0.9, 2.0).unwrap()).unwrap();
        // Overlapping by a sliver no carried interior point enters.
        let thin = sweep(0.79, 2.0).unwrap();
        passes_local_checks("thin overlap", &thin);
        caught(
            "thin overlap",
            &thin,
            &place,
            &[LoopsCross, EdgeMeetsFace, EdgeMeetsBoundary, FacesMeet],
            |p| within(p.x, 0.49, 0.5) && within(p.y, -0.2, 0.4) && within(p.z, 0.0, 2.0),
        );
        // Side by side in contact.
        let beside = sweep(0.8, 2.0).unwrap();
        caught(
            "flush runs",
            &beside,
            &place,
            &[
                LoopsCross,
                EdgeMeetsFace,
                EdgeMeetsBoundary,
                VertexOnFace,
                FacesOverlap,
            ],
            |p| near(p.x, 0.5) && within(p.y, -0.2, 0.4) && within(p.z, 0.0, 2.0),
        );
        // The end cap on the start cap, half a width aside.
        let capped = sweep(0.4, 0.0).unwrap();
        passes_local_checks("cap on cap", &capped);
        caught(
            "cap on cap",
            &capped,
            &place,
            &[
                LoopsCross,
                EdgeMeetsFace,
                EdgeMeetsBoundary,
                VertexOnFace,
                FacesOverlap,
            ],
            |p| near(p.z, 0.0) && within(p.x, 0.1, 0.5) && within(p.y, -0.2, 0.4),
        );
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
fn a_blend_grazing_a_neighbour_is_caught_and_a_swallowed_face_is_refused() {
    let pocketed = subtract(
        &bx([0.0; 3], [4.0, 4.0, 2.0]),
        &bx([1.0, 1.0, 1.0], [3.0, 3.0, 3.0]),
    );
    let upright = edge_about(&pocketed, v3(0.0, 0.0, 1.0));
    let plain = bx([0.0; 3], [2.0, 3.0, 4.0]);
    let long = edge_about(&plain, v3(0.0, 0.0, 2.0));
    for place in placements() {
        let placed = transform(&pocketed, &place).unwrap();
        let bevel = |distance: f64| {
            blend_edges(&placed, &[upright], EdgeBlend::Chamfer { distance }).unwrap()
        };
        check(&bevel(1.5)).unwrap();
        let grazed = bevel(2.0);
        passes_local_checks("chamfer", &grazed);
        let kinds = [EdgeMeetsFace, VertexOnFace];
        caught("chamfer", &grazed, &place, &kinds, |p| {
            near(p.x, 1.0) && near(p.y, 1.0) && within(p.z, 1.0, 2.0)
        });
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
