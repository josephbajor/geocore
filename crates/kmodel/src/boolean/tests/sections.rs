//! Results with general intersection edges against the hand-built fixtures
//! of [`crate::ssi::solids`] and their quadrature oracles.

use super::fixtures::*;
use crate::boolean::{BoolOp, boolean};
use crate::brep::{Brep, BrepCurve};
use crate::check::{check_brep, check_orientation};
use crate::measure::mass_properties;
use crate::ssi::SsiCurve;
use crate::ssi::canon::{Relation, compare};
use crate::ssi::solids::{BORES, CUT_CONES, Mass, all, placements};
use kcore::math::sincos;
use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;

/// Frame at local `o` of `place` with local axes `z` and `x`.
fn local(place: &Frame, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let dir = |v: [f64; 3]| place.x() * v[0] + place.y() * v[1] + place.z() * v[2];
    Frame::new(place.point_at(o[0], o[1], o[2]), dir(z), dir(x)).unwrap()
}

/// The half space `p · n ≥ d` near the origin, as a block; `n` is a unit
/// vector of the plane `y = 0`.
fn beyond(place: &Frame, n: [f64; 3], d: f64) -> Brep {
    let big = 8.0;
    let f = local(place, [n[0] * d, 0.0, n[2] * d], n, [0.0, 1.0, 0.0]);
    let corner = f.point_at(-0.5 * big, -0.5 * big, 0.0);
    block_in(&f.with_origin(corner), big, big, big)
}

/// The operands whose difference is the named fixture.
pub fn recipe(name: &str, place: &Frame) -> (Brep, Brep) {
    let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    if let Some((_, b)) = BORES.iter().find(|b| b.0 == name) {
        let shaft = cyl_in(
            &local(place, [0.0, 0.0, -b.half], z, x),
            b.shaft,
            2.0 * b.half,
        );
        let (s, c) = sincos(b.tilt);
        let reach = 3.0;
        let start = [-reach * c, b.offset, -reach * s];
        let drill = local(place, start, [c, 0.0, s], [0.0, 1.0, 0.0]);
        return (shaft, cyl_in(&drill, b.radius, 2.0 * reach));
    }
    if let Some((_, k)) = CUT_CONES.iter().find(|k| k.0 == name) {
        let cone = crate::build::cone(place, k.base, k.top, k.height).unwrap();
        let (s, c) = sincos(k.lean);
        return (cone, beyond(place, [c, 0.0, s], k.distance));
    }
    let ball = |radius: f64, offset: f64| {
        let drill = local(place, [offset, 0.0, -2.0], z, x);
        (
            crate::build::sphere(place, 1.5).unwrap(),
            cyl_in(&drill, radius, 4.0),
        )
    };
    let torus = || crate::build::torus(place, 2.0, 0.6).unwrap();
    match name {
        "drilled ball" => ball(0.4, 0.7),
        "notched ball" => ball(0.6, 1.2),
        "sliced torus" => {
            let (s, c) = sincos(0.2);
            (torus(), beyond(place, [-s, 0.0, c], 0.1))
        }
        "parted torus" => {
            let (s, c) = sincos(0.25);
            (torus(), beyond(place, [c, 0.0, s], 0.4))
        }
        other => panic!("no recipe for {other}"),
    }
}

pub fn section_curves(b: &Brep) -> Vec<SsiCurve> {
    b.curves
        .iter()
        .filter_map(|c| match c {
            BrepCurve::Intersection(c) => Some(*c),
            _ => None,
        })
        .collect()
}

/// Both gates, and the exact measures against an oracle.
pub fn check_against(what: &str, b: &Brep, mass: &Mass) {
    check_brep(b, Tolerances::default()).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    check_orientation(b, Tolerances::default()).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let got = mass_properties(b).unwrap();
    let size = mass.volume.cbrt();
    let errors = [
        (got.volume / mass.volume - 1.0).abs(),
        (got.area / mass.area - 1.0).abs(),
        (got.centroid - mass.centroid).norm() / size,
    ];
    assert!(errors.iter().all(|e| *e < 1e-9), "{what}: {errors:?}");
}

fn reproduce(place: &Frame, only: impl Fn(&str) -> bool) -> usize {
    let mut n = 0;
    for solid in all(place).into_iter().filter(|s| only(s.name)) {
        let (a, b) = recipe(solid.name, place);
        let got =
            boolean(&a, &b, BoolOp::Subtract).unwrap_or_else(|e| panic!("{}: {e}", solid.name));
        check_against(solid.name, &got, &solid.mass);
        assert_eq!(got.faces.len(), solid.brep.faces.len(), "{}", solid.name);
        assert_eq!(got.edges.len(), solid.brep.edges.len(), "{}", solid.name);
        // The fixtures may store one curve once per edge on it.
        let (mine, mut theirs) = (section_curves(&got), section_curves(&solid.brep));
        theirs.dedup();
        assert_eq!(mine.len(), theirs.len(), "{}", solid.name);
        for c in &theirs {
            let same = mine
                .iter()
                .filter(|d| matches!(compare(c, d), Relation::Same { .. }))
                .count();
            assert_eq!(same, 1, "{}: a fixture curve is missing", solid.name);
        }
        n += 1;
    }
    n
}

#[test]
fn fixtures_are_reproduced_in_world_axes() {
    assert_eq!(reproduce(&placements()[0], |_| true), 13);
}

#[test]
fn fixtures_are_reproduced_moved() {
    assert_eq!(reproduce(&placements()[1], |_| true), 13);
}

#[test]
fn fixtures_are_reproduced_moved_and_turned() {
    assert_eq!(reproduce(&placements()[2], |_| true), 13);
}
