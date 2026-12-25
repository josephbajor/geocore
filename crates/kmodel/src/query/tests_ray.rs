//! Ray casting and picking.
//!
//! Oracles: closed-form line sections of the primitives and of a Boolean
//! result; the general engine's point location between the hits of random
//! rays; and rays aimed exactly at edges, vertices, rulings and tangent
//! points, whose contacts are known by construction.

use super::tests_zoo::{Random, bracket, lipped, zoo};
use super::{Aperture, Crossing, Entity, Hit, Inquiry, PointClass, QueryError, ray_cast};
use crate::boolean::point_in_brep;
use crate::brep::{Brep, EdgeSpan};
use crate::build::{block, cone, cylinder, sphere, torus};
use crate::geom::Curve;
use crate::measure::tests::{dir, frames};
use kgeom::frame::Frame;
use kgeom::vec::Vec3;

use Crossing::{Enter, Graze, Leave};

fn at(base: &Frame, p: [f64; 3]) -> Vec3 {
    base.point_at(p[0], p[1], p[2])
}

fn cast(b: &Brep, base: &Frame, o: [f64; 3], d: [f64; 3]) -> Vec<Hit> {
    ray_cast(b, at(base, o), dir(base, d)).unwrap_or_else(|e| panic!("{o:?} {d:?}: {e:?}"))
}

fn kind(e: Entity) -> char {
    match e {
        Entity::Face(_) => 'f',
        Entity::Edge(_) => 'e',
        Entity::Vertex(_) => 'v',
    }
}

/// One ray in local coordinates and its contacts: parameter, end, entity
/// class and crossing.
type Case = ([f64; 3], [f64; 3], Vec<(f64, f64, char, Crossing)>);

fn check(name: &str, solid: &dyn Fn(&Frame) -> Brep, cases: &[Case]) {
    for base in frames() {
        let b = solid(&base);
        for (o, d, want) in cases {
            let got = cast(&b, &base, *o, *d);
            let seen: Vec<_> = got
                .iter()
                .map(|h| (h.parameter, h.end, kind(h.entity), h.crossing))
                .collect();
            assert_eq!(seen.len(), want.len(), "{name} {o:?} {d:?}: {seen:?}");
            for (g, w) in seen.iter().zip(want) {
                assert!(
                    (g.0 - w.0).abs() < 1e-7
                        && (g.1 - w.1).abs() < 1e-7
                        && g.2 == w.2
                        && g.3 == w.3,
                    "{name} {o:?} {d:?}: {seen:?} vs {want:?}"
                );
                // Transversal hits are accurate to rounding.
                assert!(
                    (g.0 - w.0).abs() < 1e-12 || g.3 == Graze || g.2 != 'f',
                    "{name}: {g:?} vs {w:?}"
                );
            }
        }
    }
}

#[test]
fn rays_through_primitives_hit_at_their_closed_form_parameters() {
    let hit = |t: f64, c: Crossing| (t, t, 'f', c);
    let r2 = 2.0_f64.sqrt();
    check(
        "block",
        &|f| block(f, [2.0, 3.0, 4.0]).unwrap(),
        &[
            (
                [-5.0, 0.2, 0.3],
                [1.0, 0.0, 0.0],
                vec![hit(4.0, Enter), hit(6.0, Leave)],
            ),
            ([0.0, 0.0, 0.0], [0.0, 0.0, 2.0], vec![hit(2.0, Leave)]),
            ([-5.0, 2.0, 0.0], [1.0, 0.0, 0.0], vec![]),
            // From a point of a face: outwards and inwards.
            ([1.0, 0.1, 0.2], [1.0, 0.0, 0.0], vec![hit(0.0, Leave)]),
            (
                [1.0, 0.1, 0.2],
                [-1.0, 0.0, 0.0],
                vec![hit(0.0, Enter), hit(2.0, Leave)],
            ),
        ],
    );
    check(
        "cylinder",
        &|f| cylinder(f, 1.0, 3.0).unwrap(),
        &[
            (
                [-5.0, 0.6, 1.0],
                [1.0, 0.0, 0.0],
                vec![hit(4.2, Enter), hit(5.8, Leave)],
            ),
            (
                [0.3, 0.2, 5.0],
                [0.0, 0.0, -1.0],
                vec![hit(2.0, Enter), hit(5.0, Leave)],
            ),
            // Tangent to the wall.
            ([-5.0, 1.0, 1.0], [1.0, 0.0, 0.0], vec![hit(5.0, Graze)]),
            // Along a ruling: the rims, and the wall between them.
            (
                [0.6, 0.8, -1.0],
                [0.0, 0.0, 1.0],
                vec![
                    (1.0, 1.0, 'e', Graze),
                    (1.0, 4.0, 'f', Graze),
                    (4.0, 4.0, 'e', Graze),
                ],
            ),
            // Through a rim into the material, and out of the wall.
            (
                [-2.0, 0.0, 1.0],
                [1.0, 0.0, -1.0],
                vec![(r2, r2, 'e', Graze)],
            ),
            (
                [-2.0, 0.0, -0.5],
                [1.0, 0.0, 0.5],
                vec![
                    (1.25_f64.sqrt(), 1.25_f64.sqrt(), 'e', Enter),
                    hit(3.0 * 1.25_f64.sqrt(), Leave),
                ],
            ),
        ],
    );
    check(
        "sphere",
        &|f| sphere(f, 1.3).unwrap(),
        &[
            (
                [-5.0, 0.5, 0.0],
                [1.0, 0.0, 0.0],
                vec![hit(3.8, Enter), hit(6.2, Leave)],
            ),
            ([0.0, 1.3, -4.0], [0.0, 0.0, 1.0], vec![hit(4.0, Graze)]),
            ([0.0, 0.0, 0.0], [1.0, 1.0, 1.0], vec![hit(1.3, Leave)]),
            ([0.0, 0.0, 1.3], [1.0, 0.0, 0.0], vec![hit(0.0, Graze)]),
        ],
    );
    check(
        "torus",
        &|f| torus(f, 2.0, 0.6).unwrap(),
        &[
            (
                [-5.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                vec![
                    hit(2.4, Enter),
                    hit(3.6, Leave),
                    hit(6.4, Enter),
                    hit(7.6, Leave),
                ],
            ),
            // Tangent to the inner equator, inside the material on both sides.
            (
                [-5.0, 1.4, 0.0],
                [1.0, 0.0, 0.0],
                vec![
                    hit(5.0 - (2.6_f64 * 2.6 - 1.96).sqrt(), Enter),
                    hit(5.0, Graze),
                    hit(5.0 + (2.6_f64 * 2.6 - 1.96).sqrt(), Leave),
                ],
            ),
            // In the plane of the top circle, across it twice.
            (
                [-5.0, 0.0, 0.6],
                [1.0, 0.0, 0.0],
                vec![hit(3.0, Graze), hit(7.0, Graze)],
            ),
            ([0.0, 0.0, -3.0], [0.0, 0.0, 1.0], vec![]),
        ],
    );
    check(
        "cone",
        &|f| cone(f, 2.0, 0.5, 3.0).unwrap(),
        &[
            (
                [-5.0, 0.0, 1.0],
                [1.0, 0.0, 0.0],
                vec![hit(3.5, Enter), hit(6.5, Leave)],
            ),
            // Along a ruling, from the bottom rim to the top one.
            (
                [2.5, 0.0, -1.0],
                [-0.5, 0.0, 1.0],
                vec![
                    (1.25_f64.sqrt(), 1.25_f64.sqrt(), 'e', Graze),
                    (1.25_f64.sqrt(), 4.0 * 1.25_f64.sqrt(), 'f', Graze),
                    (4.0 * 1.25_f64.sqrt(), 4.0 * 1.25_f64.sqrt(), 'e', Graze),
                ],
            ),
        ],
    );
}

#[test]
fn edges_and_vertices_are_reported_once_with_their_extent() {
    let r2 = 2.0_f64.sqrt();
    let r3 = 3.0_f64.sqrt();
    let point = |t: f64, k: char, c: Crossing| (t, t, k, c);
    check(
        "cube",
        &|f| block(f, [2.0, 2.0, 2.0]).unwrap(),
        &[
            // Across an edge, entering and leaving through edges.
            (
                [-2.0, -2.0, 0.3],
                [1.0, 1.0, 0.0],
                vec![point(r2, 'e', Enter), point(3.0 * r2, 'e', Leave)],
            ),
            // Past an edge.
            (
                [-2.0, 0.0, 0.3],
                [1.0, 1.0, 0.0],
                vec![point(r2, 'e', Graze)],
            ),
            // Through two opposite corners.
            (
                [-2.0, -2.0, -2.0],
                [1.0, 1.0, 1.0],
                vec![point(r3, 'v', Enter), point(3.0 * r3, 'v', Leave)],
            ),
            // In the plane of the top face.
            (
                [-3.0, 0.4, 1.0],
                [1.0, 0.0, 0.0],
                vec![
                    point(2.0, 'e', Graze),
                    (2.0, 4.0, 'f', Graze),
                    point(4.0, 'e', Graze),
                ],
            ),
            // Along an edge.
            (
                [-3.0, 1.0, 1.0],
                [1.0, 0.0, 0.0],
                vec![
                    point(2.0, 'v', Graze),
                    (2.0, 4.0, 'e', Graze),
                    point(4.0, 'v', Graze),
                ],
            ),
            // From a corner along the diagonal of a face.
            (
                [-1.0, -1.0, 1.0],
                [1.0, 1.0, 0.0],
                vec![
                    point(0.0, 'v', Graze),
                    (0.0, 2.0 * r2, 'f', Graze),
                    point(2.0 * r2, 'v', Graze),
                ],
            ),
        ],
    );
    // The step of an L: in the plane of the lower tread, then through the
    // concave edge into the riser.
    let ell = |f: &Frame| {
        crate::boolean::boolean(
            &block(f, [4.0, 2.0, 2.0]).unwrap(),
            &block(
                &crate::measure::tests::sub(f, [1.0, 0.0, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                [2.0, 3.0, 2.0],
            )
            .unwrap(),
            crate::boolean::BoolOp::Subtract,
        )
        .unwrap()
    };
    check(
        "step",
        &ell,
        &[(
            [3.0, 0.1, 0.0],
            [-1.0, 0.0, 0.0],
            vec![
                point(1.0, 'e', Graze),
                (1.0, 3.0, 'f', Graze),
                point(3.0, 'e', Enter),
                point(5.0, 'f', Leave),
            ],
        )],
    );
}

#[test]
fn rays_through_a_boolean_result_meet_its_features_at_known_points() {
    let hit = |t: f64, c: Crossing| (t, t, 'f', c);
    check(
        "bracket",
        &bracket,
        &[
            // Down the stepped hole's shoulder ring: r = 0.6.
            (
                [-1.2, 0.0, 5.0],
                [0.0, 0.0, -1.0],
                vec![hit(3.6, Enter), hit(5.5, Leave)],
            ),
            // Down the middle of the stepped hole.
            ([-1.8, 0.0, 5.0], [0.0, 0.0, -1.0], vec![]),
            // Onto the countersink at r = 0.5, z = 0.4.
            (
                [2.0, 1.2, 5.0],
                [0.0, 0.0, -1.0],
                vec![hit(4.6, Enter), hit(5.5, Leave)],
            ),
            // Into the dimple's lowest point.
            (
                [1.4, -1.0, 5.0],
                [0.0, 0.0, -1.0],
                vec![hit(4.8, Enter), hit(5.5, Leave)],
            ),
            // Across the plate at mid height: hole r = 0.5, then the slot.
            (
                [-5.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                vec![
                    hit(2.0, Enter),
                    hit(2.7, Leave),
                    hit(3.7, Enter),
                    hit(7.5, Leave),
                ],
            ),
        ],
    );
}

#[test]
fn random_rays_alternate_and_agree_with_the_engine_between_hits() {
    for (round, base) in frames().into_iter().enumerate() {
        for (name, solid) in zoo(&base) {
            let inquiry = Inquiry::new(&solid).unwrap();
            let mut random = Random::new(91 + round as u64);
            let (mut hits_seen, mut checked) = (0, 0);
            for _ in 0..24 {
                let o = random.point(base.origin(), 5.0);
                let d = (random.point(base.origin(), 1.2) - o).normalized().unwrap();
                let hits = inquiry
                    .ray_cast(o, d)
                    .unwrap_or_else(|e| panic!("{name}: {o:?} {d:?}: {e:?}"));
                let mut state = inquiry.classify(o).unwrap() == PointClass::Inside;
                let mut last = 0.0;
                for h in &hits {
                    assert!(h.parameter >= last && h.end == h.parameter, "{name}");
                    assert_eq!(
                        h.crossing,
                        if state { Leave } else { Enter },
                        "{name}: {hits:?}"
                    );
                    let (Entity::Face(_), Some(n)) = (h.entity, h.normal) else {
                        panic!("{name}: random ray met {h:?}");
                    };
                    assert_eq!(n.dot(d) > 0.0, h.crossing == Leave, "{name}");
                    if checked < 10 && h.parameter - last > 1e-3 {
                        let m = o + d * (0.5 * (last + h.parameter));
                        assert_eq!(point_in_brep(&solid, m).unwrap(), state, "{name}");
                        checked += 1;
                    }
                    assert_eq!(
                        inquiry.classify(h.point).unwrap(),
                        PointClass::OnBoundary(h.entity),
                        "{name}"
                    );
                    state = !state;
                    last = h.parameter;
                }
                assert!(!state, "{name}: open at infinity");
                hits_seen += hits.len();
            }
            assert!(hits_seen > 12, "{name}: {hits_seen}");
        }
    }
}

#[test]
fn rays_aimed_at_edges_and_vertices_report_them() {
    for base in frames() {
        for (name, solid) in zoo(&base) {
            let inquiry = Inquiry::new(&solid).unwrap();
            let mut random = Random::new(17);
            let mut asked = 0;
            for (e, edge) in solid.edges.iter().enumerate() {
                let curve = Curve::of(&solid.curves[edge.curve.0]).unwrap();
                let (range, ends) = match edge.span {
                    EdgeSpan::Ring => ((0.0, crate::geom::TAU), None),
                    EdgeSpan::Bounded { range, vertices } => (range, Some(vertices)),
                };
                let share = 0.1 + 0.8 * random.unit();
                let q = curve.eval(range.0 + (range.1 - range.0) * share);
                let mut targets = vec![(q, Entity::Edge(crate::brep::EdgeIx(e)))];
                if let Some([v, _]) = ends {
                    targets.push((solid.vertices[v.0].point, Entity::Vertex(v)));
                }
                for (q, entity) in targets {
                    let d = random.direction();
                    let hits = match inquiry.ray_cast(q - d * 3.0, d) {
                        Ok(hits) => hits,
                        Err(e) => panic!("{name}: {entity:?}: {e:?}"),
                    };
                    let found: Vec<&Hit> = hits.iter().filter(|h| h.entity == entity).collect();
                    assert_eq!(found.len(), 1, "{name}: {entity:?}: {hits:?}");
                    assert!((found[0].parameter - 3.0).abs() < 1e-7, "{name}: {hits:?}");
                    // Nothing else is reported at the same place.
                    assert!(
                        hits.iter()
                            .all(|h| h.entity == entity || (h.parameter - 3.0).abs() > 1e-7),
                        "{name}: {hits:?}"
                    );
                    let enters = hits.iter().filter(|h| h.crossing == Enter).count();
                    let leaves = hits.iter().filter(|h| h.crossing == Leave).count();
                    let from = inquiry.classify(q - d * 3.0).unwrap() == PointClass::Inside;
                    assert_eq!(leaves, enters + usize::from(from), "{name}: {hits:?}");
                    asked += 1;
                }
            }
            assert!(asked > 0 || solid.edges.is_empty());
        }
    }
}

#[test]
fn rays_in_the_guard_band_are_refused() {
    for base in frames() {
        let ball = sphere(&base, 1.0).unwrap();
        let cube = block(&base, [2.0, 2.0, 2.0]).unwrap();
        let ring = torus(&base, 2.0, 0.6).unwrap();
        let x = [1.0, 0.0, 0.0];
        // (solid, height of a ray along x whose touching height is known)
        for (solid, touch) in [(&ball, 1.0), (&cube, 1.0), (&ring, 0.6)] {
            for (off, verdict) in [(5e-9, true), (-5e-9, true), (4e-8, false), (-4e-8, false)] {
                let got = ray_cast(solid, at(&base, [-5.0, 0.0, touch + off]), dir(&base, x));
                match got {
                    Ok(hits) => {
                        assert!(verdict, "{touch} {off}: {hits:?}");
                        assert!(hits.iter().all(|h| h.crossing == Graze), "{hits:?}");
                    }
                    Err(QueryError::Ambiguous { .. }) => assert!(!verdict, "{touch} {off}"),
                    Err(e) => panic!("{e:?}"),
                }
            }
            // Clear of the band on both sides.
            let miss = cast(solid, &base, [-5.0, 0.0, touch + 3e-7], x);
            assert!(miss.is_empty());
            let through = cast(solid, &base, [-5.0, 0.0, touch - 3e-7], x);
            assert!(through.len() >= 2 && through[0].crossing == Enter);
        }
        // Past an edge inside the band, and an origin inside it.
        let near = ray_cast(
            &cube,
            at(&base, [-2.0, -4e-8, 0.3]),
            dir(&base, [1.0, 1.0, 0.0]),
        );
        assert!(
            matches!(near, Err(QueryError::Ambiguous { .. })),
            "{near:?}"
        );
        let start = ray_cast(&cube, at(&base, [1.0 + 4e-8, 0.0, 0.0]), dir(&base, x));
        assert!(
            matches!(start, Err(QueryError::Ambiguous { .. })),
            "{start:?}"
        );
        for (o, d) in [
            (Vec3::new(f64::NAN, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)),
            (Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.0)),
            (Vec3::new(0.0, 0.0, 0.0), Vec3::new(f64::INFINITY, 0.0, 0.0)),
            (Vec3::new(1e300, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)),
        ] {
            let got = ray_cast(&cube, o, d);
            assert!(
                matches!(got, Err(QueryError::InvalidInput { .. })),
                "{got:?}"
            );
        }
    }
}

#[test]
fn picking_prefers_visible_vertices_then_edges_then_the_face() {
    for base in frames() {
        let cube = block(&base, [2.0, 2.0, 2.0]).unwrap();
        let inquiry = Inquiry::new(&cube).unwrap();
        let down = dir(&base, [0.0, 0.0, -1.0]);
        let look =
            |p: [f64; 3], aperture: Aperture| inquiry.pick(at(&base, p), down, aperture).unwrap();
        let local = |p: Vec3| base.to_local(p).to_array();
        let fine = Aperture::radius(0.06);
        // (origin, class, picked point, offset)
        for (o, k, p, offset) in [
            ([0.2, 0.3, 5.0], 'f', [0.2, 0.3, 1.0], 0.0),
            ([0.97, 0.3, 5.0], 'e', [1.0, 0.3, 1.0], 0.03),
            ([0.97, 0.96, 5.0], 'v', [1.0, 1.0, 1.0], 0.05),
            // Beside the solid, within reach of its silhouette.
            ([1.04, 0.3, 5.0], 'e', [1.0, 0.3, 1.0], 0.04),
        ] {
            let got = look(o, fine).unwrap();
            assert_eq!(kind(got.entity), k, "{o:?}: {got:?}");
            let q = local(got.point);
            assert!((0..3).all(|i| (q[i] - p[i]).abs() < 1e-9), "{got:?}");
            assert!((got.offset - offset).abs() < 1e-9 && (got.depth - 4.0).abs() < 1e-9);
        }
        assert!(look([1.2, 0.3, 5.0], fine).is_none());
        // A perspective aperture: 0.01 per unit of depth is 0.04 at depth 4.
        let cone = Aperture {
            radius: 0.0,
            spread: 0.01,
        };
        assert_eq!(kind(look([0.97, 0.3, 5.0], cone).unwrap().entity), 'e');
        assert_eq!(kind(look([0.95, 0.3, 5.0], cone).unwrap().entity), 'f');
        // The far edges of the bottom face are hidden from above.
        let hidden = look([0.0, 0.0, 5.0], Aperture::radius(0.9)).unwrap();
        assert_eq!(kind(hidden.entity), 'f');

        // The torus fillet's rim circles around a hole.
        let plate = lipped(&base);
        let plate = Inquiry::new(&plate).unwrap();
        let got = plate
            .pick(
                at(&base, [0.2 + 0.84, 0.1, 5.0]),
                down,
                Aperture::radius(0.02),
            )
            .unwrap()
            .unwrap();
        let q = local(got.point);
        assert_eq!(kind(got.entity), 'e');
        assert!(
            (q[0] - 1.05).abs() < 1e-9 && (q[1] - 0.1).abs() < 1e-9 && (q[2] - 0.5).abs() < 1e-9
        );
    }
}

/// The face hierarchy finds every face whose own box a ray passes.
#[test]
fn the_face_tree_misses_no_box() {
    let mut random = Random::new(12);
    let base = frames()[1];
    let (mut found, mut spared) = (0, 0);
    for (name, b) in zoo(&base) {
        let solid = Inquiry::new(&b).unwrap();
        for _ in 0..200 {
            let o = random.point(base.origin(), 5.0);
            let d = random.direction();
            let from = if random.unit() < 0.5 { 0.0 } else { 1.5 };
            let tree = solid.tree.along(o, d, from);
            for face in 0..b.faces.len() {
                if solid.pass(face, o, d, from).is_some() {
                    assert!(tree.contains(&face), "{name} {face}");
                    found += 1;
                } else if !tree.contains(&face) {
                    spared += 1;
                }
            }
        }
    }
    assert!(found > 500 && spared > found, "{found} {spared}");
}
