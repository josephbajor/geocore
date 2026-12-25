//! Evidence for the embedding check: `valid` runs it over what the crate
//! produces, `producers` over defective results of real producers, and
//! `corrupt` over forms broken by hand.
//!
//! Every shape is laid out in local coordinates and placed in the world
//! frame and in a tilted one. A witness is judged twice, both times without
//! the check's own predicates: its distance to the two named carriers, and
//! a closed description of the contact in local coordinates.

use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::{Point2, Vec2, Vec3};

use super::*;
use crate::boolean::{BoolOp, boolean};
use crate::brep::{Brep, BrepSurface};
use crate::build::{PathPiece, Profile, ProfileSegment, block, cylinder, extrude_profile};
use crate::resurface::carrier::{curve_distance, distance};
use crate::transform::{Transform, transform};

mod angled;
mod campaign;
mod corrupt;
mod producers;
mod random;
mod sections;
mod speed;
mod splines;
mod tangent;
mod thin;
mod valid;

fn v3(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn tilted() -> Frame {
    Frame::new(v3(3.0, -1.2, 2.5), v3(0.36, 0.48, 0.8), v3(0.8, -0.6, 0.0)).unwrap()
}

/// The world placement and a tilted one.
fn placements() -> [Transform; 2] {
    [Frame::world(), tilted()].map(|f| Transform::placement(&f).unwrap())
}

fn check(brep: &Brep) -> Result<(), EmbedError> {
    check_embedding(brep, Tolerances::default())
}

/// The box `[lo, hi]`.
fn bx(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let mid = |k: usize| 0.5 * (lo[k] + hi[k]);
    let f = Frame::world().with_origin(v3(mid(0), mid(1), mid(2)));
    block(&f, [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]]).unwrap()
}

/// A cylinder from `o` along `d`.
fn rod(o: Vec3, d: Vec3, r: f64, h: f64) -> Brep {
    let x = if d.x.abs() > 0.5 {
        v3(0.0, 1.0, 0.0)
    } else {
        v3(1.0, 0.0, 0.0)
    };
    cylinder(&Frame::new(o, d, x).unwrap(), r, h).unwrap()
}

fn unite(a: &Brep, b: &Brep) -> Brep {
    boolean(a, b, BoolOp::Unite).unwrap()
}

fn subtract(a: &Brep, b: &Brep) -> Brep {
    boolean(a, b, BoolOp::Subtract).unwrap()
}

fn joined(parts: &[&Brep]) -> Brep {
    let mut out = Brep::default();
    for part in parts {
        out.append(part);
    }
    out
}

fn polygon(points: &[(f64, f64)]) -> Vec<ProfileSegment> {
    let n = points.len();
    (0..n)
        .map(|i| points[(i + 1) % n])
        .map(|(x, y)| ProfileSegment::Line {
            to: Point2::new(x, y),
        })
        .collect()
}

fn circle(x: f64, y: f64, radius: f64) -> Vec<ProfileSegment> {
    vec![ProfileSegment::Circle {
        center: Point2::new(x, y),
        radius,
    }]
}

fn profile(outer: Vec<ProfileSegment>, holes: Vec<Vec<ProfileSegment>>) -> Profile {
    Profile { outer, holes }
}

fn extruded(outer: &[(f64, f64)], h: f64) -> Brep {
    extrude_profile(&Frame::world(), &profile(polygon(outer), vec![]), h).unwrap()
}

/// Two walls `x ∈ [0, 2]` and `x ∈ [8, 10]` on a floor, 6 deep in `z`.
fn channel() -> Brep {
    extruded(
        &[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 8.0),
            (8.0, 8.0),
            (8.0, 2.0),
            (2.0, 2.0),
            (2.0, 8.0),
            (0.0, 8.0),
        ],
        6.0,
    )
}

/// The planar face with outward normal `n` through `p`.
fn plane_at(brep: &Brep, p: Vec3, n: Vec3) -> FaceIx {
    let found: Vec<usize> = (0..brep.faces.len())
        .filter(|&f| match &brep.surfaces[brep.faces[f].surface.0] {
            BrepSurface::Plane(plane) => {
                let z = plane.frame().z() * crate::resurface::sense_sign(brep.faces[f].sense);
                z.dot(n) > 1.0 - 1e-12 && (p - plane.frame().origin()).dot(n).abs() < 1e-9
            }
            _ => false,
        })
        .collect();
    assert_eq!(found.len(), 1, "one face at {p:?}");
    FaceIx(found[0])
}

/// The curved faces whose carrier passes through `p`.
fn curved_at(brep: &Brep, p: Vec3) -> Vec<FaceIx> {
    (0..brep.faces.len())
        .filter(|&f| {
            let s = &brep.surfaces[brep.faces[f].surface.0];
            !matches!(s, BrepSurface::Plane(_)) && distance(s, p).unwrap().0.abs() < 1e-9
        })
        .map(FaceIx)
        .collect()
}

/// Distance from `p` to the carrier of an entity; zero for loops, shells
/// and solids, which the local description judges.
fn off(brep: &Brep, entity: Entity, p: Vec3) -> f64 {
    match entity {
        Entity::Face(f) => distance(&brep.surfaces[brep.faces[f.0].surface.0], p)
            .unwrap()
            .0
            .abs(),
        Entity::Edge(e) => curve_distance(&brep.curves[brep.edges[e.0].curve.0], p),
        Entity::Vertex(v) => (brep.vertices[v.0].point - p).norm(),
        _ => 0.0,
    }
}

/// The violation of a form that must have one of `kinds`, its witness on
/// both named carriers and at a local place where `there` holds.
fn caught(
    what: &str,
    brep: &Brep,
    place: &Transform,
    kinds: &[ViolationKind],
    there: impl Fn(Vec3) -> bool,
) -> Violation {
    let found = check(brep);
    let Err(EmbedError::Violation(v)) = found else {
        panic!("{what}: not caught: {found:?}");
    };
    assert!(kinds.contains(&v.kind), "{what}: {v:?}");
    for e in v.entities {
        assert!(off(brep, e, v.at) < 1e-8, "{what}: {v:?} off {e:?}");
    }
    let local = place.inverse().unwrap().point(v.at);
    assert!(there(local), "{what}: {v:?}, local {local:?}");
    v
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-8
}

fn within(a: f64, lo: f64, hi: f64) -> bool {
    a > lo - 1e-8 && a < hi + 1e-8
}
