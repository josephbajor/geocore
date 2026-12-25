//! Solids with edges on intersection curves: the fixtures of
//! [`crate::ssi::solids`], shafts put together from them as plain values,
//! sound and broken, and random families whose clearance has a closed form.

use core::f64::consts::PI;

use super::random::{Lcg, hollow};
use super::*;
use crate::brep::{BrepCurve, BrepEdge, BrepFace, BrepLoop, CurveIx, EdgeUse, SurfaceIx};
use crate::build::sphere;
use crate::check::check_orientation;
use crate::ssi::solids::{self, Bore, bored_shaft};
use kcore::math::sincos;
use kgeom::curve::Circle;
use kgeom::surface::Plane;
use ktopo::entity::Sense;

#[test]
fn every_fixture_is_certified() {
    for place in solids::placements() {
        for solid in solids::all(&place) {
            assert_eq!(check(&solid.brep), Ok(()), "{}", solid.name);
        }
    }
}

const SIDE: FaceIx = FaceIx(0);
const WALL: FaceIx = FaceIx(3);

/// A shaft of radius 1 about the placement's axis.
pub(super) fn drilled(place: &Frame, half: f64, radius: f64, offset: f64, tilt: f64) -> Brep {
    let bore = Bore {
        shaft: 1.0,
        half,
        radius,
        offset,
        tilt,
    };
    bored_shaft("shaft", place, bore).brep
}

/// The placement turned about its axis by `turn` and moved along it by `up`.
pub(super) fn along(place: &Frame, turn: f64, up: f64) -> Frame {
    let (s, c) = sincos(turn);
    let x = place.x() * c + place.y() * s;
    Frame::new(place.origin() + place.z() * up, place.z(), x).unwrap()
}

/// The shaft `base` with the hole of `other`, a shaft on the same axis with
/// the same radius: its wall, its rims, and their loops on the side.
pub(super) fn with_hole(base: &Brep, other: &Brep) -> Brep {
    let mut out = base.clone();
    let first = out.edges.len();
    for e in &other.edges[..2] {
        out.curves.push(other.curves[e.curve.0]);
        out.edges.push(BrepEdge {
            curve: CurveIx(out.curves.len() - 1),
            ..e.clone()
        });
    }
    let moved = |l: &BrepLoop| BrepLoop {
        uses: l
            .uses
            .iter()
            .map(|u| EdgeUse {
                edge: EdgeIx(first + u.edge.0),
                sense: u.sense,
            })
            .collect(),
    };
    let rims = &other.faces[SIDE.0].loops[2..];
    out.faces[SIDE.0].loops.extend(rims.iter().map(moved));
    let wall = &other.faces[WALL.0];
    out.surfaces.push(other.surfaces[wall.surface.0]);
    out.faces.push(BrepFace {
        surface: SurfaceIx(out.surfaces.len() - 1),
        loops: wall.loops.iter().map(moved).collect(),
        ..wall.clone()
    });
    let new = FaceIx(out.faces.len() - 1);
    out.solids[0].outer.faces.push(new);
    out
}

/// The shaft with a hole drilled along `-x` from the side at `x > 0` down to
/// a flat floor in the plane `x = floor`.
fn blind(place: &Frame, radius: f64, offset: f64, floor: f64) -> Brep {
    let mut out = drilled(place, 2.0, radius, offset, 0.0);
    // The rim on the far side becomes the edge of the floor.
    let far = |e: &usize| {
        let p = out.curves[out.edges[*e].curve.0].eval(0.0);
        (p - place.origin()).dot(place.x()) < 0.0
    };
    let rim = (0..2).find(far).unwrap();
    let o = place.point_at(floor, offset, 0.0);
    let frame = Frame::new(o, place.x(), place.y()).unwrap();
    let circle = BrepCurve::Circle(Circle::new(frame, radius).unwrap());
    let (old, wall) = (out.edges[rim].curve.0, out.faces[WALL.0].surface.0);
    out.curves[old] = circle;
    out.surfaces.push(BrepSurface::Plane(Plane::new(frame)));
    let uses = |l: &BrepLoop| l.uses.iter().any(|u| u.edge.0 == rim);
    out.faces[SIDE.0].loops.retain(|l| !uses(l));
    // The floor looks along `x`, to the left of the circle; the wall lies on
    // the circle's other side and looks at the axis.
    for u in out.faces[WALL.0].loops.iter_mut().flat_map(|l| &mut l.uses) {
        if u.edge.0 == rim {
            u.sense = Sense::Reversed;
        }
    }
    let surface = SurfaceIx(out.surfaces.len() - 1);
    assert_ne!(surface.0, wall);
    out.faces.push(BrepFace {
        surface,
        sense: Sense::Forward,
        loops: vec![BrepLoop {
            uses: vec![EdgeUse {
                edge: EdgeIx(rim),
                sense: Sense::Forward,
            }],
        }],
        sources: Vec::new(),
    });
    let new = FaceIx(out.faces.len() - 1);
    out.solids[0].outer.faces.push(new);
    out
}

/// What the closed form says of a form, and what the check found.
#[derive(Default)]
struct Tally {
    clear: usize,
    caught: usize,
}

impl Tally {
    /// `gap` is the clearance, negative when the parts overlap by it. A
    /// witness must satisfy `there`, in the placement's coordinates.
    fn count(
        &mut self,
        what: &str,
        brep: &Brep,
        place: &Frame,
        gap: f64,
        mut there: impl FnMut(Vec3, &Violation) -> bool,
    ) {
        assert!(gap.abs() > 5e-7, "{what}: guard band");
        match check_boundary(brep) {
            Ok(()) => {
                assert!(gap > 0.0, "{what}: certified, gap {gap:e}");
                // The form is otherwise what it claims to be.
                check_orientation(brep, Tolerances::default()).unwrap();
                self.clear += 1;
            }
            Err(EmbedError::Violation(v)) => {
                assert!(gap < 0.0, "{what}: {v:?}, gap {gap:e}");
                for e in v.entities {
                    assert!(off(brep, e, v.at) < 1e-7, "{what}: {v:?}");
                }
                let p = place.to_local(v.at);
                assert!(there(p, &v), "{what}: {v:?} at {p:?}");
                self.caught += 1;
            }
            other => panic!("{what}: {other:?}, gap {gap:e}"),
        }
    }
}

/// A gap of either sign, from `1e-6` up to `most`, evenly by magnitude.
fn gap(r: &mut Lcg, most: f64) -> f64 {
    // `1e-6` times a power of ten.
    let mut size = 1e-6 * r.within(1.0, 10.0);
    for _ in 0..(r.within(0.0, 5.0) as usize) {
        size *= 10.0;
    }
    let size = if size > most { size * 0.1 } else { size };
    if r.within(0.0, 1.0) < 0.5 {
        size
    } else {
        -size
    }
}

fn faces_of(brep: &Brep, e: EdgeIx) -> Vec<FaceIx> {
    let has = |f: &usize| {
        let mut uses = brep.faces[*f].loops.iter().flat_map(|l| &l.uses);
        uses.any(|u| u.edge == e)
    };
    (0..brep.faces.len()).filter(has).map(FaceIx).collect()
}

/// Whether one of the named parts is a face of `faces` or an edge of one.
fn names(brep: &Brep, v: &Violation, faces: &[FaceIx]) -> bool {
    v.entities.iter().any(|e| match e {
        Entity::Face(f) => faces.contains(f),
        Entity::Edge(e) => faces_of(brep, *e).iter().any(|f| faces.contains(f)),
        _ => false,
    })
}

/// Two holes across a shaft, their axes at an angle: the axes are `up`
/// apart, at a place deep in the shaft, so the holes meet exactly when that
/// is less than the sum of the radii.
#[test]
fn skew_holes_meet_when_their_axes_are_closer_than_their_radii() {
    let mut r = Lcg::new(31);
    let mut tally = Tally::default();
    for round in 0..36 {
        let place = &solids::placements()[round % 3];
        let (a, b) = (r.within(0.1, 0.35), r.within(0.1, 0.35));
        let g = gap(&mut r, 0.15);
        let up = a + b + g;
        let turn = r.within(0.6, PI - 0.6);
        let offsets = [r.within(-0.15, 0.15), r.within(-0.15, 0.15)];
        let low = drilled(place, 2.0, a, offsets[0], 0.0);
        let high = drilled(&along(place, turn, up), 2.0, b, offsets[1], 0.0);
        let form = with_hole(&low, &high);
        let what = format!("{round}: {a} {b} {turn} {offsets:?}");
        tally.count(&what, &form, place, g, |p, v| {
            let (s, c) = sincos(turn);
            let first = ((p.y - offsets[0]).powi(2) + p.z * p.z).sqrt();
            let side = p.y * c - p.x * s - offsets[1];
            let second = (side * side + (p.z - up).powi(2)).sqrt();
            let walls = [WALL, FaceIx(4)].map(|w| names(&form, v, &[w]));
            first < a + 1e-7 && second < b + 1e-7 && walls == [true; 2]
        });
    }
    assert_eq!((tally.clear, tally.caught), (21, 15));
}

/// Two parallel holes side by side: their rims cross on the shaft.
#[test]
fn rims_of_parallel_holes_cross_when_the_holes_do() {
    let mut r = Lcg::new(32);
    let mut tally = Tally::default();
    for round in 0..30 {
        let place = &solids::placements()[round % 3];
        let (a, b) = (r.within(0.1, 0.35), r.within(0.1, 0.35));
        let g = gap(&mut r, 0.1);
        let offsets = [r.within(-0.3, 0.3), r.within(-0.3, 0.3)];
        let beside = offsets[1] - offsets[0];
        let reach = a + b + g;
        if beside.abs() >= reach {
            continue;
        }
        let up = (reach * reach - beside * beside).sqrt();
        let low = drilled(place, 2.0, a, offsets[0], 0.0);
        let high = drilled(&along(place, 0.0, up), 2.0, b, offsets[1], 0.0);
        let form = with_hole(&low, &high);
        let what = format!("{round}: {a} {b} {offsets:?}");
        tally.count(&what, &form, place, g, |p, v| {
            let first = ((p.y - offsets[0]).powi(2) + p.z * p.z).sqrt();
            let second = ((p.y - offsets[1]).powi(2) + (p.z - up).powi(2)).sqrt();
            let rims = v.entities.iter().all(|e| matches!(e, Entity::Edge(_)));
            near(first, a)
                && near(second, b)
                && near(p.x * p.x + p.y * p.y, 1.0)
                && rims
                && v.kind == ViolationKind::LoopsCross
        });
    }
    assert_eq!((tally.clear, tally.caught), (13, 12));
}

/// A hole near the end of the shaft: its rim crosses the edge of the cap
/// when the cap is nearer to the axis of the hole than its radius.
#[test]
fn a_rim_crosses_the_edge_of_the_cap_when_the_cap_comes_closer() {
    let mut r = Lcg::new(33);
    let mut tally = Tally::default();
    for round in 0..36 {
        let place = &solids::placements()[round % 3];
        let (a, offset) = (r.within(0.1, 0.45), r.within(-0.5, 0.5));
        let g = gap(&mut r, 0.09);
        let form = drilled(place, a + g, a, offset, 0.0);
        let what = format!("{round}: {a} {offset}");
        tally.count(&what, &form, place, g, |p, v| {
            let around = ((p.y - offset).powi(2) + p.z * p.z).sqrt();
            v.kind == ViolationKind::LoopsCross && near(p.z.abs(), a + g) && near(around, a)
        });
    }
    assert_eq!((tally.clear, tally.caught), (13, 23));
}

/// A blind hole: its floor is a disc whose farthest point from the axis is
/// at `(floor, |offset| + radius)`; the hole breaks through the far side
/// when that point does.
#[test]
fn a_blind_hole_breaks_through_when_its_floor_passes_the_far_side() {
    let mut r = Lcg::new(34);
    let mut tally = Tally::default();
    for round in 0..36 {
        let place = &solids::placements()[round % 3];
        let (a, offset) = (r.within(0.1, 0.4), r.within(-0.4, 0.4));
        let g = gap(&mut r, 0.5);
        let wide = offset.abs() + a;
        let floor = -(1.0 - wide * wide).sqrt() + g;
        let form = blind(place, a, offset, floor);
        let what = format!("{round}: {a} {offset} {floor}");
        tally.count(&what, &form, place, g, |p, v| {
            let around = ((p.y - offset).powi(2) + p.z * p.z).sqrt();
            let inside = around < a + 1e-7 && p.x > floor - 1e-7;
            inside && near(p.x * p.x + p.y * p.y, 1.0) && names(&form, v, &[SIDE])
        });
    }
    assert_eq!((tally.clear, tally.caught), (22, 14));
}

/// A ball hollowed out of a drilled shaft, at random: it is a cavity of the
/// shaft exactly when it keeps clear of the side, the caps and the hole.
#[test]
fn a_ball_is_a_cavity_when_it_lies_in_the_material() {
    let mut r = Lcg::new(35);
    let mut tally = Tally::default();
    let mut outside = 0;
    for round in 0..75 {
        let place = &solids::placements()[round % 3];
        let (a, tilt) = (r.within(0.2, 0.5), r.within(-0.4, 0.4));
        let offset = r.within(-0.3, 0.3);
        let ball = r.within(0.05, 0.25);
        let c = v3(
            r.within(-1.1, 1.1),
            r.within(-1.1, 1.1),
            r.within(-1.4, 1.4),
        );
        let (s, k) = sincos(tilt);
        let from_hole = |p: Vec3| {
            let across = p.z * k - p.x * s;
            ((p.y - offset).powi(2) + across * across).sqrt() - a
        };
        let from_side = |p: Vec3| 1.0 - (p.x * p.x + p.y * p.y).sqrt();
        let g = from_hole(c).min(from_side(c)).min(1.5 - c.z.abs()) - ball;
        if g.abs() < 1e-6 {
            continue;
        }
        let at = place.with_origin(place.point_at(c.x, c.y, c.z));
        let shaft = drilled(place, 1.5, a, offset, tilt);
        let form = hollow(&shaft, &[sphere(&at, ball).unwrap()]);
        let what = format!("{round}: {a} {tilt} {offset} {ball} {c:?}");
        tally.count(&what, &form, place, g, |p, v| {
            let depth = from_hole(p).min(from_side(p)).min(1.5 - p.z.abs());
            if v.kind == ViolationKind::CavityOutside {
                outside += 1;
                return depth < 0.0 && near(dist(p, c), ball);
            }
            near(depth, 0.0) && dist(p, c) < ball + 1e-7
        });
    }
    assert_eq!((tally.clear, tally.caught, outside), (38, 37, 14));
}

fn dist(p: Vec3, q: Vec3) -> f64 {
    (p - q).norm()
}

/// Forms put together by hand, each with the kind and the parts to name.
#[test]
fn broken_shafts_are_caught_by_name() {
    use ViolationKind::*;
    for frame in solids::placements() {
        let place = Transform::placement(&frame).unwrap();
        // Through the far side.
        let deep = blind(&frame, 0.3, 0.1, -1.4);
        let v = caught("deep", &deep, &place, &[FacesMeet], |p| {
            near(p.x * p.x + p.y * p.y, 1.0) && p.x < 0.0
        });
        let named = v.entities;
        assert!(named.contains(&Entity::Face(SIDE)) && named.contains(&Entity::Face(WALL)));
        // A hole through the top.
        let low = drilled(&frame, 0.3, 0.4, 0.2, 0.0);
        let v = caught("top", &low, &place, &[LoopsCross], |p| {
            near(p.z.abs(), 0.3) && near(p.x * p.x + p.y * p.y, 1.0)
        });
        assert!(matches!(v.entities, [Entity::Edge(a), Entity::Edge(b)] if a.0 < 2 && b.0 >= 2));
        // A shaft in the hole of another, and in its material.
        let outer = drilled(&frame, 2.0, 0.5, 0.0, 0.0);
        let turned = Frame::new(frame.origin(), frame.x(), frame.z()).unwrap();
        let small = |k: f64| {
            let size = Transform::scaling(frame.origin(), k).unwrap();
            transform(&drilled(&turned, 1.5, 0.4, 0.1, 0.2), &size).unwrap()
        };
        let form = hollow(&outer, &[small(0.3)]);
        caught("in the hole", &form, &place, &[CavityOutside], |p| {
            p.y * p.y + p.z * p.z < 0.25
        });
        // The same as a separate body stands free.
        assert_eq!(check(&joined(&[&outer, &small(0.3)])), Ok(()));
        // A loop turned over.
        let mut over = outer.clone();
        for u in &mut over.faces[SIDE.0].loops[2].uses {
            u.sense = u.sense.flipped();
        }
        assert!(check(&over).is_err());
    }
}
