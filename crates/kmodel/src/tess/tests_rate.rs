//! Convergence, triangle counts, options, exporters, and refusals.

use core::f64::consts::{PI, TAU};

use kcore::math::{atan2, cos};
use kgeom::frame::Frame;

use super::tests::{assert_mesh, frames, shapes};
use super::{LARGEST_MAX_TRIANGLES, TessError, TessOptions, tessellate};
use crate::brep::Brep;
use crate::{build, measure};

fn count(brep: &Brep, chord: f64) -> f64 {
    let mesh = tessellate(brep, &TessOptions::new(chord)).unwrap();
    mesh.triangles.len() as f64
}

/// Fewest segments of a full circle: the largest arc with sagitta `chord`.
fn segments(radius: f64, chord: f64) -> f64 {
    let s = (chord / (2.0 * radius)).sqrt();
    let arc = 4.0 * atan2(s, (1.0 - s * s).sqrt());
    (TAU / arc).ceil()
}

/// The chord height of a mesh is quadratic in its edge length, so errors
/// linear in the chord tolerance are of second order.
#[test]
fn volume_and_area_converge_at_second_order() {
    for shape in shapes() {
        let brep = (shape.build)(&frames()[1]);
        let volume = measure::volume(&brep).unwrap();
        let area = measure::area(&brep).unwrap();
        let error = |chord: f64| {
            let mesh = tessellate(&brep, &TessOptions::new(chord)).unwrap();
            let dv = (mesh.volume() - volume).abs();
            assert!(dv <= area * chord, "{} {chord}: {dv}", shape.name);
            (dv, (mesh.area() - area).abs())
        };
        let (coarse, fine) = (error(0.016), error(0.001));
        if shape.name == "block" {
            assert!(coarse.0.max(coarse.1).max(fine.0).max(fine.1) < 1e-12);
            continue;
        }
        let rates = (coarse.0 / fine.0, coarse.1 / fine.1);
        for rate in [rates.0, rates.1] {
            assert!((8.0..32.0).contains(&rate), "{}: {rates:?}", shape.name);
        }
    }
}

#[test]
fn counts_stay_near_the_theoretical_minimum() {
    let f = Frame::world();
    let block = build::block(&f, [1.0, 2.0, 3.0]).unwrap();
    assert_eq!(count(&block, 1e-6), 12.0);
    for chord in [1e-3, 1e-4, 1e-5] {
        // Two triangles per segment around, and two fans.
        let cylinder = build::cylinder(&f, 0.05, 0.1).unwrap();
        let n = segments(0.05, 0.9 * chord);
        let least = 4.0 * segments(0.05, chord) - 4.0;
        let found = count(&cylinder, chord);
        assert!(least <= found && found <= 4.0 * n + 8.0, "{found} {least}");

        // The band needs the rims' segments; its own sagitta is shorter.
        let frustum = build::cone(&f, 0.06, 0.03, 0.08).unwrap();
        let least = 2.0 * (segments(0.06, chord) + segments(0.03, chord)) - 4.0;
        let found = count(&frustum, chord);
        assert!(
            least <= found && found <= 1.35 * least + 16.0,
            "{found} {least}"
        );

        // A facet spans at most the inscribed triangle of the largest disc.
        let r = 0.05;
        let disc = 2.0 * r * chord - chord * chord;
        let least = 4.0 * PI * (r - chord) * (r - chord) / (0.75 * 3.0_f64.sqrt() * disc);
        let found = count(&build::sphere(&f, r).unwrap(), chord);
        assert!(least <= found && found <= 1.7 * least, "{found} {least}");

        // Asymptotic density for the principal curvatures; not a bound.
        let (major, minor) = (0.05, 0.02);
        let steps = 4096;
        let density: f64 = (0..steps)
            .map(|k| cos(TAU * (f64::from(k) + 0.5) / f64::from(steps)))
            .map(|c| {
                let area = (c.abs() * minor * (major + minor * c)).sqrt();
                area / if c > 0.0 { 2.598 } else { 4.472 }
            })
            .sum();
        let estimate = density * TAU * TAU / f64::from(steps) / chord;
        let found = count(&build::torus(&f, major, minor).unwrap(), chord);
        assert!(found <= 3.2 * estimate, "{found} {estimate}");
    }
}

#[test]
fn angle_and_length_limits_hold() {
    for shape in shapes() {
        let brep = (shape.build)(&frames()[1]);
        let options = TessOptions {
            angle_tol: Some(0.4),
            max_edge_len: Some(0.5),
            ..TessOptions::new(0.05)
        };
        let euler = 2 * (shape.shells - shape.genus);
        let mesh = assert_mesh(shape.name, &brep, &options, euler);
        // Measured on facets, which lean on the normals at their corners.
        for range in &mesh.face_triangles {
            for t in &mesh.triangles[range.clone()] {
                let [a, b, c] = t.map(|v| mesh.positions[v as usize]);
                assert!((b - a).cross(c - a).norm() > 0.0);
            }
        }
    }
}

#[test]
fn meshes_are_reproducible_to_the_bit() {
    for shape in shapes() {
        let brep = (shape.build)(&frames()[1]);
        let mesh = || tessellate(&brep, &TessOptions::new(0.02)).unwrap();
        let (a, b) = (mesh(), mesh());
        let bits = |m: &super::Mesh| -> Vec<[u64; 3]> {
            let xyz = |p: &kgeom::vec::Vec3| [p.x, p.y, p.z].map(f64::to_bits);
            m.positions.iter().map(xyz).collect()
        };
        assert_eq!(bits(&a), bits(&b));
        assert_eq!(a, b);
        assert_eq!(a.to_stl(), b.to_stl());
    }
}

#[test]
fn exporters_write_every_triangle() {
    let brep = build::cylinder(&frames()[1], 1.0, 2.0).unwrap();
    let mesh = tessellate(&brep, &TessOptions::new(0.01)).unwrap();
    let stl = mesh.to_stl();
    assert_eq!(stl.len(), 84 + 50 * mesh.triangles.len());
    let word = |at: usize| [stl[at], stl[at + 1], stl[at + 2], stl[at + 3]];
    assert_eq!(u32::from_le_bytes(word(80)) as usize, mesh.triangles.len());
    // First corner of the second triangle, after its normal.
    let x = f32::from_le_bytes(word(84 + 50 + 12));
    assert_eq!(x, mesh.positions[mesh.triangles[1][0] as usize].x as f32);

    let obj = mesh.to_obj();
    let lines = |tag: &str| obj.lines().filter(|l| l.starts_with(tag)).count();
    assert_eq!(lines("v "), mesh.positions.len());
    assert_eq!(lines("f "), mesh.triangles.len());
    // Coordinates survive the text form.
    let first = obj.lines().find_map(|l| l.strip_prefix("v ")).unwrap();
    let read: Vec<f64> = first.split(' ').map(|x| x.parse().unwrap()).collect();
    let p = mesh.positions[0];
    assert_eq!(read, [p.x, p.y, p.z]);
}

#[test]
fn bad_input_is_refused_with_its_reason() {
    let ball = build::sphere(&Frame::world(), 1.0).unwrap();
    let good = TessOptions::new(0.01);
    let refusal = |options: TessOptions| tessellate(&ball, &options).unwrap_err();
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            refusal(TessOptions::new(bad)),
            TessError::InvalidOption("chord_tol")
        );
        let angle_tol = Some(bad);
        assert_eq!(
            refusal(TessOptions { angle_tol, ..good }),
            TessError::InvalidOption("angle_tol")
        );
        let max_edge_len = Some(bad);
        assert_eq!(
            refusal(TessOptions {
                max_edge_len,
                ..good
            }),
            TessError::InvalidOption("max_edge_len")
        );
    }
    for max_triangles in [0, LARGEST_MAX_TRIANGLES + 1] {
        assert_eq!(
            refusal(TessOptions {
                max_triangles,
                ..good
            }),
            TessError::InvalidOption("max_triangles")
        );
    }
    let max_triangles = 100;
    assert_eq!(
        refusal(TessOptions {
            max_triangles,
            ..good
        }),
        TessError::TriangleBudget { limit: 100 }
    );
    // Far too fine for any budget: refused without the work.
    for tiny in [1e-14, 1e-200, f64::MIN_POSITIVE] {
        for shape in shapes().iter().filter(|s| s.name != "block") {
            let brep = (shape.build)(&Frame::world());
            assert!(
                tessellate(
                    &brep,
                    &TessOptions {
                        max_triangles: 20_000,
                        ..TessOptions::new(tiny)
                    }
                )
                .is_err()
            );
        }
    }

    let mut open = build::block(&Frame::world(), [1.0; 3]).unwrap();
    open.faces.pop();
    assert!(matches!(
        tessellate(&open, &good),
        Err(TessError::InvalidForm(_))
    ));
}
