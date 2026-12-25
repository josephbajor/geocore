//! Certified measures against closed forms and independent quadrature.

use core::f64::consts::PI;

use kgeom::vec::Vec3;

use super::enclosed;
use super::freeform::EnclosedMass;
use crate::brep::Brep;
use crate::build::curved_solids::{COUNT, fixture, frames};
use crate::ssi::num::Iv;
use crate::transform::{Transform, transform};

const FAR: Vec3 = Vec3 {
    x: 6.0e3,
    y: -8.0e3,
    z: 2.0e3,
};

fn moved(brep: &Brep, by: Vec3) -> Brep {
    transform(brep, &Transform::translation(by).unwrap()).unwrap()
}

/// `exact`, itself off by at most `error`, is inside; the bound is narrow.
#[track_caller]
fn holds(what: &str, bound: Iv, exact: f64, error: f64, width: f64) {
    let wide = bound.inflate(error);
    assert!(
        wide.lo() <= exact && exact <= wide.hi(),
        "{what}: {bound:?} {exact}"
    );
    assert!(bound.width() < width, "{what}: {:e}", bound.width());
}

/// Volume, area and centroid of a fixture lie in the bounds, near the origin
/// and `1e4` away from it, and the latter are as narrow as the former.
fn bounds_hold_independent_quadrature(index: usize, places: &[Vec3]) {
    let solid = fixture(index, &frames()[1]);
    let size = solid.mass.volume.max(1.0);
    for &by in places {
        let m: EnclosedMass = enclosed(&moved(&solid.brep, by)).unwrap();
        // A placement far away rounds every control point.
        let round = 1e-11 + 1e-15 * by.norm();
        let (name, width) = (solid.name, 1e-8);
        let v = solid.mass.volume;
        holds(name, m.volume, v, 10.0 * round * size, width * size);
        let a = solid.mass.area;
        holds(name, m.area, a, 10.0 * round * size, width * size);
        let c = (solid.mass.centroid + by).to_array();
        for (found, exact) in m.centroid.into_iter().zip(c) {
            holds(name, found, exact, 10.0 * round, width);
        }
    }
}

#[test]
fn bounds_hold_independent_quadrature_wherever_a_solid_is() {
    bounds_hold_independent_quadrature(6, &[FAR]);
}

/// `cargo test --release -p kmodel --lib measure::tests_enclosed -- --ignored`
#[test]
#[ignore = "minutes; see the command above"]
fn bounds_hold_independent_quadrature_for_every_fixture() {
    for index in 0..COUNT {
        // The freeform layer does not see that a vase or an elliptic
        // cylinder is closed when it is that far from the origin.
        let far = [2, 4, 5, 6].contains(&index);
        let places = [Vec3::default(), FAR];
        bounds_hold_independent_quadrature(index, &places[..1 + usize::from(far)]);
    }
}

/// Half an elliptic prism, half axes 2 and 1 and height 0.7, tilted: every
/// entry of both inertia tensors has a closed form.
#[test]
fn half_an_elliptic_prism_far_away_keeps_the_digits_of_its_inertia() {
    let (a, b, h) = (2.0, 1.0, 0.7);
    let frame = frames()[1];
    let brep = fixture(2, &frame).brep;
    let v = 0.5 * PI * a * b * h;
    let rise = 4.0 * b / (3.0 * PI);
    let c = frame.point_at(0.0, rise, 0.5 * h);
    // Second moments about the centroid, along the frame's axes.
    let s = [
        (frame.x(), v * a * a / 4.0),
        (frame.y(), v * (b * b / 4.0 - rise * rise)),
        (frame.z(), v * h * h / 12.0),
    ];
    let trace: f64 = s.iter().map(|x| x.1).sum();
    for by in [Vec3::default(), FAR] {
        let m = enclosed(&moved(&brep, by)).unwrap();
        holds("volume", m.volume, v, 1e-11, 1e-7);
        let d = c + by - m.about;
        for i in 0..3 {
            for j in 0..3 {
                let at = |v: Vec3, k: usize| v.to_array()[k];
                let unit = if i == j { 1.0 } else { 0.0 };
                let along: f64 = s.iter().map(|(e, x)| x * at(*e, i) * at(*e, j)).sum();
                let exact = trace * unit - along;
                holds("inertia", m.inertia_centroid[i][j], exact, 1e-10, 5e-7);
                // About the reference point, by the parallel axis theorem.
                let carried = v * (d.norm_sq() * unit - at(d, i) * at(d, j));
                holds("about", m.inertia_about[i][j], exact + carried, 1e-9, 1e-6);
            }
        }
    }
}
