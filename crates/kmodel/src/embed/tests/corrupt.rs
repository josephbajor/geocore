//! Forms broken by hand: a valid solid with the geometry of some faces taken
//! from a moved copy, and solids thrown together.

use super::*;
use crate::brep::{BrepSolid, EdgeSpan};
use ViolationKind::*;

/// `brep` with the carriers, edges and vertices of `faces` moved by `d`.
/// The topology stays; faces beside the moved ones keep their carriers.
fn shifted(brep: &Brep, faces: &[FaceIx], d: Vec3) -> Brep {
    let image = transform(brep, &Transform::translation(d).unwrap()).unwrap();
    let mut out = brep.clone();
    for &f in faces {
        let face = &brep.faces[f.0];
        out.surfaces[face.surface.0] = image.surfaces[face.surface.0];
        for u in face.loops.iter().flat_map(|l| &l.uses) {
            let edge = &brep.edges[u.edge.0];
            out.curves[edge.curve.0] = image.curves[edge.curve.0];
            if let EdgeSpan::Bounded { vertices, .. } = edge.span {
                for v in vertices {
                    out.vertices[v.0] = image.vertices[v.0].clone();
                }
            }
        }
    }
    out
}

/// The faces of cavity `k` of the only solid.
fn cavity(brep: &Brep, k: usize) -> Vec<FaceIx> {
    brep.solids[0].cavities[k].faces.clone()
}

fn dist(p: Vec3, q: Vec3) -> f64 {
    (p - q).norm()
}

/// One broken form: the sound solid, what is moved and by how much, the
/// kinds that name it, and the local places where it happens.
struct Case {
    what: &'static str,
    sound: Brep,
    faces: Vec<FaceIx>,
    by: Vec3,
    kinds: &'static [ViolationKind],
    there: fn(Vec3) -> bool,
}

fn plate_with_boss() -> Brep {
    unite(
        &bx([-3.0, -3.0, 0.0], [3.0, 3.0, 1.0]),
        &rod(v3(0.5, 0.0, 0.5), v3(0.0, 0.0, 1.0), 1.0, 2.5),
    )
}

fn drilled_plate() -> Brep {
    let p = profile(
        polygon(&[(-3.0, -3.0), (3.0, -3.0), (3.0, 3.0), (-3.0, 3.0)]),
        vec![circle(0.0, 0.0, 1.0), circle(0.0, 2.2, 0.3)],
    );
    extrude_profile(&Frame::world(), &p, 1.0).unwrap()
}

/// A cube of side 8 with a ball and a box hollowed out.
fn hollowed() -> Brep {
    let ball = crate::build::sphere(&Frame::world().with_origin(v3(-2.0, 0.0, 0.0)), 1.0).unwrap();
    let out = subtract(
        &subtract(&bx([-4.0; 3], [4.0; 3]), &ball),
        &bx([1.0, -1.5, -1.5], [3.5, 1.5, 1.5]),
    );
    assert_eq!(out.solids[0].cavities.len(), 2);
    out
}

fn cases() -> Vec<Case> {
    let up = v3(0.0, 0.0, 1.0);
    let boss = plate_with_boss();
    let cap = plane_at(&boss, v3(0.5, 0.0, 3.0), up);
    let blind = subtract(
        &bx([-3.0, -3.0, 0.0], [3.0, 3.0, 1.0]),
        &rod(v3(0.5, 0.0, 0.5), up, 1.0, 1.0),
    );
    let floor = plane_at(&blind, v3(0.5, 0.0, 0.5), up);
    let plate = drilled_plate();
    let bore = curved_at(&plate, v3(1.0, 0.0, 0.0));
    let hollow = hollowed();
    let ball_first = hollow.solids[0].cavities[0].faces.len() == 1;
    let (ball, room) = if ball_first { (0, 1) } else { (1, 0) };
    let (ball, room) = (cavity(&hollow, ball), cavity(&hollow, room));
    let bossed = unite(
        &channel(),
        &rod(v3(1.0, 5.0, 3.0), v3(1.0, 0.0, 0.0), 1.0, 3.0),
    );
    let side = curved_at(&bossed, v3(3.0, 6.0, 3.0));
    let case = |what, sound: &Brep, faces: &[FaceIx], by, kinds, there| Case {
        what,
        sound: sound.clone(),
        faces: faces.to_vec(),
        by,
        kinds,
        there,
    };
    vec![
        case(
            "a hole floor pushed down through the plate",
            &blind,
            &[floor],
            v3(0.0, 0.0, -1.0),
            &[FacesMeet],
            |p| near(p.z, 0.0) && near(dist(p, v3(0.5, 0.0, 0.0)), 1.0),
        ),
        case(
            "a boss cap pulled below its foot: the side turns inside out",
            &boss,
            &[cap],
            v3(0.0, 0.0, -4.0),
            &[LoopLayout],
            |p| near(p.z, -1.0) && near(dist(p, v3(0.5, 0.0, -1.0)), 1.0),
        ),
        case(
            "a hole moved across the outer loop",
            &plate,
            &bore,
            v3(2.5, 0.0, 0.0),
            &[LoopsCross],
            |p| {
                (near(p.z, 0.0) || near(p.z, 1.0))
                    && near(p.x, 3.0)
                    && near(p.y.abs(), 0.75_f64.sqrt())
            },
        ),
        case(
            "a hole moved into another hole's edge",
            &plate,
            &bore,
            v3(0.0, 1.0, 0.0),
            &[LoopsCross],
            |p| near(dist(p, v3(0.0, 1.0, p.z)), 1.0) && near(dist(p, v3(0.0, 2.2, p.z)), 0.3),
        ),
        case(
            "a hole moved around another",
            &plate,
            &bore,
            v3(0.0, 1.9, 0.0),
            &[LoopLayout],
            |p| near(p.z, 0.0) || near(p.z, 1.0),
        ),
        case(
            "a hole moved off the plate",
            &plate,
            &bore,
            v3(9.0, 0.0, 0.0),
            &[LoopLayout],
            |p| near(p.z, 0.0) || near(p.z, 1.0),
        ),
        case(
            "a ball cavity moved outside",
            &hollow,
            &ball,
            v3(-9.0, 0.0, 0.0),
            &[CavityOutside],
            |p| near(dist(p, v3(-11.0, 0.0, 0.0)), 1.0),
        ),
        case(
            "a box cavity moved outside",
            &hollow,
            &room,
            v3(9.0, 0.0, 0.0),
            &[CavityOutside],
            |p| within(p.x, 10.0, 12.5),
        ),
        case(
            "a ball cavity moved through the wall",
            &hollow,
            &ball,
            v3(-1.5, 0.0, 0.0),
            &[FacesMeet],
            |p| near(p.x, -4.0) && near(dist(p, v3(-3.5, 0.0, 0.0)), 1.0),
        ),
        case(
            "a ball cavity touching the wall",
            &hollow,
            &ball,
            v3(-1.0, 0.0, 0.0),
            &[FacesTouch],
            |p| near(dist(p, v3(-4.0, 0.0, 0.0)), 0.0),
        ),
        case(
            "a ball cavity inside the box cavity",
            &hollow,
            &ball,
            v3(4.2, 0.0, 0.0),
            &[CavitiesNested],
            |p| within(dist(p, v3(2.2, 0.0, 0.0)), 1.0, 3.0),
        ),
        case(
            "a box cavity flush with the wall",
            &hollow,
            &room,
            v3(0.5, 0.0, 0.0),
            &[FacesOverlap, EdgeMeetsFace, VertexOnFace],
            |p| near(p.x, 4.0) && within(p.y, -1.5, 1.5) && within(p.z, -1.5, 1.5),
        ),
        case(
            "a boss moved sideways against the channel floor",
            &bossed,
            &side,
            v3(0.0, -2.0, 0.0),
            &[LoopsCross, FacesMeet, EdgeMeetsFace],
            |p| near(p.y, 2.0) && near(p.z, 3.0) && within(p.x, 2.0, 4.0),
        ),
    ]
}

#[test]
fn moved_faces_loops_and_cavities_are_caught() {
    for case in cases() {
        for place in placements() {
            let sound = transform(&case.sound, &place).unwrap();
            check(&sound).unwrap_or_else(|e| panic!("{} before: {e}", case.what));
            let broken = shifted(&sound, &case.faces, place.vector(case.by));
            caught(case.what, &broken, &place, case.kinds, case.there);
        }
    }
}

#[test]
fn lumps_may_touch_or_nest_in_cavities_but_not_overlap() {
    let cube = bx([0.0; 3], [2.0; 3]);
    let at = |d: Vec3| transform(&cube, &Transform::translation(d).unwrap()).unwrap();
    let ball = |x: f64, r: f64| {
        crate::build::sphere(&Frame::world().with_origin(v3(x, 1.0, 1.0)), r).unwrap()
    };
    let pin = rod(v3(1.0, 1.0, -1.0), v3(0.0, 0.0, 1.0), 0.5, 4.0);
    type There = fn(Vec3) -> bool;
    let inside: There = |p| [p.x, p.y, p.z].iter().all(|&c| within(c, 0.0, 2.0));
    let allowed = [
        ("apart", joined(&[&cube, &at(v3(3.0, 0.0, 0.0))])),
        ("face to face", joined(&[&cube, &at(v3(2.0, 0.5, 0.5))])),
        ("edge to edge", joined(&[&cube, &at(v3(2.0, 2.0, 0.0))])),
        ("corner to corner", joined(&[&cube, &at(v3(2.0, 2.0, 2.0))])),
        ("ball on a face", joined(&[&cube, &ball(3.0, 1.0)])),
        (
            "a lump in a cavity",
            joined(&[&hollowed(), &bx([1.5, -1.0, -1.0], [3.0, 1.0, 1.0])]),
        ),
    ];
    let overlapping: [(&str, Brep, There); 5] = [
        ("cubes", joined(&[&cube, &at(v3(1.0, 1.0, 1.0))]), inside),
        (
            "cube in line",
            joined(&[&cube, &at(v3(1.0, 0.0, 0.0))]),
            inside,
        ),
        ("one cube twice", joined(&[&cube, &cube]), inside),
        ("pinned cube", joined(&[&cube, &pin]), inside),
        ("ball inside", joined(&[&cube, &ball(1.0, 0.5)]), inside),
    ];
    for place in placements() {
        for (what, both) in &allowed {
            let placed = transform(both, &place).unwrap();
            check(&placed).unwrap_or_else(|e| panic!("{what}: {e}"));
        }
        for (what, both, there) in &overlapping {
            let placed = transform(both, &place).unwrap();
            let v = caught(what, &placed, &place, &[SolidsOverlap], there);
            assert_eq!(v.entities, [Entity::Solid(0), Entity::Solid(1)], "{what}");
        }
    }
}

#[test]
fn gaps_inside_the_guard_band_are_refused_and_wider_ones_pass() {
    // The ball cavity of radius 1 beside the wall `x = -4`, `gap` away.
    let hollow = hollowed();
    let ball = (0..2)
        .map(|k| cavity(&hollow, k))
        .find(|c| c.len() == 1)
        .unwrap();
    for place in placements() {
        let sound = transform(&hollow, &place).unwrap();
        let at = |gap: f64| shifted(&sound, &ball, place.vector(v3(gap - 1.0, 0.0, 0.0)));
        for gap in [1e-3, 1e-5, 3e-7] {
            check(&at(gap)).unwrap_or_else(|e| panic!("{gap}: {e}"));
        }
        for gap in [3e-8, -3e-8] {
            let found = check(&at(gap));
            let Err(EmbedError::Indeterminate(i)) = found else {
                panic!("{gap}: {found:?}");
            };
            let face = Entity::Face(ball[0]);
            assert!(i.entities.contains(&face), "{gap}: {i:?}");
        }
        for gap in [-1e-3, -1e-5, -1e-6] {
            assert!(
                check(&at(gap)).is_err_and(|e| e.violation().is_some()),
                "{gap}: {:?}",
                check(&at(gap))
            );
        }
    }
}

/// Deterministic draws in `0..n`.
struct Draw(u64);

impl Draw {
    fn below(&mut self, n: usize) -> usize {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((self.0 >> 33) as usize) % n.max(1)
    }
}

#[test]
fn nonsense_never_panics_and_answers_repeat() {
    let mut draw = Draw(7);
    let seeds = [hollowed(), drilled_plate(), plate_with_boss(), channel()];
    let odd = [0.0, 1.0, -3.0, 1e-9, 1e9, 1e300, f64::NAN, f64::INFINITY];
    for round in 0..400 {
        let mut b = seeds[round % seeds.len()].clone();
        for _ in 0..=draw.below(3) {
            let f = draw.below(b.faces.len());
            match draw.below(7) {
                0 => {
                    let v = draw.below(b.vertices.len());
                    b.vertices[v].point.x = odd[draw.below(odd.len())];
                }
                1 => b.faces[f].loops.clear(),
                2 => b.faces[f].surface.0 = draw.below(b.surfaces.len() + 1),
                3 => {
                    let e = draw.below(b.edges.len());
                    b.edges[e].curve.0 = draw.below(b.curves.len() + 1);
                }
                4 => {
                    let (s, t) = (draw.below(b.surfaces.len()), draw.below(b.surfaces.len()));
                    b.surfaces.swap(s, t);
                }
                5 => b.solids.push(BrepSolid {
                    outer: b.solids[0].outer.clone(),
                    cavities: vec![],
                }),
                _ => {
                    let e = draw.below(b.edges.len());
                    if let EdgeSpan::Bounded { range, .. } = &mut b.edges[e].span {
                        range.1 = odd[draw.below(odd.len())];
                    }
                }
            }
        }
        let (one, two) = (check(&b), check(&b));
        assert_eq!(format!("{one:?}"), format!("{two:?}"));
    }
    assert!(matches!(check(&Brep::default()), Err(EmbedError::Form(_))));
}

/// A solid with an edge on a general intersection curve is told apart from
/// an undecided one, and producers let it pass.
#[test]
fn intersection_curve_edges_are_their_own_answer() {
    use crate::ssi::solids;
    for place in solids::placements() {
        let every = solids::all(&place);
        assert!(!every.is_empty());
        for solid in every {
            match check(&solid.brep) {
                Err(EmbedError::Indeterminate(i)) => {
                    assert_eq!(i.kind, GapKind::IntersectionEdge, "{}", solid.name);
                    assert!(matches!(i.entities[0], Entity::Edge(_)));
                }
                other => panic!("{}: {other:?}", solid.name),
            }
            assert_eq!(certify(&solid.brep), Ok(()), "{}", solid.name);
        }
    }
}
