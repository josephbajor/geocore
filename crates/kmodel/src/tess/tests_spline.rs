//! Meshes of solids with spline faces. Every promise is checked against
//! [`crate::query::tests_region`], which knows the solids from their
//! defining curves alone, and against `freeform::invert`; volumes and areas
//! against the quadrature of [`crate::build::curved_solids`].

use core::f64::consts::PI;

use kgeom::frame::Frame;
use kgeom::vec::Vec3;

use super::tests::{Carriers, assert_mesh_on, curve_distance, distance};
use super::{Mesh, TessError, TessOptions, tessellate};
use crate::brep::{Brep, BrepCurve, BrepSurface};
use crate::build::curved_solids::{COUNT, fixture, frames};
use crate::freeform::invert::on_surface;
use crate::query::tests_region::{Shape, known, known_spheroid};
use crate::query::tests_spline::spheroid;

/// Name of the solid with this index in the tests, its form, shape, Euler
/// characteristic, volume and area; the last one is the ellipsoid.
fn solid(index: usize, frame: &Frame) -> (Brep, Shape, i64, [f64; 2]) {
    if index == COUNT {
        // Prolate with semi-axes 1 and 2.
        let e = 0.75_f64.sqrt();
        let arcsin = kcore::math::atan2(e, (1.0 - e * e).sqrt());
        let area = 2.0 * PI * (1.0 + 2.0 / e * arcsin);
        let exact = [4.0 / 3.0 * PI * 2.0, area];
        return (spheroid(frame), known_spheroid(), 2, exact);
    }
    let s = fixture(index, frame);
    // Two through holes; a torus with a torus-shaped void.
    let euler = [-2, 2, 2, 2, 2, 2, 2, 0][index];
    (s.brep, known(index), euler, [s.mass.volume, s.mass.area])
}

/// A mesh with every promise of the module checked.
fn checked(index: usize, frame: &Frame, options: &TessOptions) -> (Mesh, [f64; 2]) {
    let (brep, shape, euler, exact) = solid(index, frame);
    let face = |f: usize, p: Vec3| match &brep.surfaces[brep.faces[f].surface.0] {
        BrepSurface::Spline(_) => shape.wall(frame.to_local(p)),
        plain => distance(plain, p),
    };
    let edge = |e: usize, p: Vec3| match &brep.curves[brep.edges[e].curve.0] {
        BrepCurve::Spline(_) => shape.rim(frame.to_local(p)),
        plain => curve_distance(plain, p),
    };
    let carriers = Carriers {
        face: &face,
        edge: &edge,
        exact: 1e-11,
        grid: 3,
    };
    let name = format!("solid {index} at {}", options.chord_tol);
    let mesh = assert_mesh_on(&name, &brep, options, euler, &carriers);
    let errors = [mesh.volume() / exact[0] - 1.0, mesh.area() / exact[1] - 1.0];
    (mesh, errors)
}

/// Closed, oriented, within tolerance, with pinned counts, and converging:
/// the chord is a third or a little less each time, and so is the error.
fn converge(index: usize, frame: &Frame, chords: &[f64], counts: &[usize]) {
    let mut last: Option<[f64; 2]> = None;
    let mut most = 0.6;
    for (&chord, &count) in chords.iter().zip(counts) {
        let (mesh, errors) = checked(index, frame, &TessOptions::new(chord));
        assert_eq!(mesh.triangles.len(), count, "solid {index} at {chord}");
        if let Some(last) = last {
            for k in 0..2 {
                let share = errors[k] / last[k];
                assert!(share.abs() < most, "solid {index} at {chord}: {share}");
            }
            most = 0.45;
        }
        last = Some(errors);
    }
    let [volume, area] = last.unwrap();
    assert!(volume.abs() < 0.03 && area.abs() < 0.02, "{volume} {area}");
}

macro_rules! converging {
    ($($name:ident $index:literal $placed:literal $counts:expr;)*) => {$(
        #[test]
        fn $name() {
            converge($index, &frames()[$placed], &[0.3, 0.1, 0.03][..$counts.len()], &$counts);
        }
    )*};
}

converging! {
    drilled_blob_meshes 0 0 [98, 136, 242];
    tilted_drilled_blob_meshes 0 1 [100, 140, 268];
    elliptic_cylinder_meshes 1 0 [32, 52, 92];
    tilted_elliptic_cylinder_meshes 1 1 [32, 56, 130];
    half_elliptic_cylinder_meshes 2 0 [16, 24, 44];
    tilted_half_elliptic_cylinder_meshes 2 1 [16, 24, 44];
    vase_meshes 3 0 [274, 644];
    tilted_vase_meshes 3 1 [252, 646];
    vase_slice_meshes 4 0 [102, 238, 636];
    tilted_vase_slice_meshes 4 1 [104, 236, 654];
    dome_meshes 5 0 [114, 342, 988];
    tilted_dome_meshes 5 1 [120, 348, 996];
    dome_slice_meshes 6 0 [30, 64, 192];
    tilted_dome_slice_meshes 6 1 [28, 72, 192];
    spheroid_meshes 8 0 [116, 312, 914];
    tilted_spheroid_meshes 8 1 [120, 316, 928];
}

/// No edges at all, and a void: every triangle is held by the cuts alone.
#[test]
fn hollow_ring_meshes() {
    let (mesh, errors) = checked(7, &frames()[1], &TessOptions::new(1.0));
    assert_eq!(mesh.triangles.len(), 528);
    assert!(errors[0].abs() < 0.08 && errors[1].abs() < 0.02);
}

/// Second order: on fine meshes the error falls as the triangles grow in
/// number, and their product stays level. The finest of the ring's needs its
/// cuts divided again before every triangle on them meets the tolerance.
#[test]
#[ignore = "slow without optimization; run with --release"]
fn large_meshes_converge() {
    let cases: [(usize, usize, &[usize]); 4] = [
        (3, 0, &[274, 644, 1898, 3912]),
        (3, 1, &[252, 646, 1884]),
        (7, 0, &[1214, 3208, 8558, 19318]),
        (7, 1, &[1278, 3244, 9268]),
    ];
    for (index, placed, counts) in cases {
        let mut first: Option<[f64; 2]> = None;
        for (chord, count) in [0.3, 0.1, 0.03, 0.01].into_iter().zip(counts) {
            let options = TessOptions::new(chord);
            let (mesh, errors) = checked(index, &frames()[placed], &options);
            assert_eq!(mesh.triangles.len(), *count, "solid {index} at {chord}");
            let level = errors.map(|e| e * *count as f64);
            let first = first.get_or_insert(level);
            for k in 0..2 {
                let share = level[k] / first[k];
                assert!((0.75..1.35).contains(&share), "{index} {chord}: {share}");
            }
        }
    }
}

/// Mesh vertices of a spline face are points of its surface, by inversion.
#[test]
fn vertices_invert_onto_their_surfaces() {
    for index in [0, 2, 5, 8] {
        let (brep, ..) = solid(index, &frames()[1]);
        let mesh = tessellate(&brep, &TessOptions::new(0.1)).unwrap();
        let mut seen = 0;
        for (face, range) in brep.faces.iter().zip(&mesh.face_triangles) {
            let BrepSurface::Spline(handle) = &brep.surfaces[face.surface.0] else {
                continue;
            };
            let surface = brep.splines.surface(*handle).unwrap();
            for t in mesh.triangles[range.clone()].iter() {
                let p = mesh.positions[t[0] as usize];
                let feet = on_surface(surface, p, 1e-9).unwrap();
                assert!(feet.iter().any(|f| f.distance.lo() <= 1e-12), "{p:?}");
                seen += 1;
            }
        }
        assert!(seen >= 12, "solid {index}: {seen}");
    }
}

/// A pole is one mesh vertex at the top of the solid, with a fan around it;
/// the seam of the closed direction leaves no trace.
#[test]
fn poles_are_single_vertices() {
    let frame = frames()[1];
    let (mesh, _) = checked(COUNT, &frame, &TessOptions::new(0.05));
    for y in [2.0, -2.0] {
        let pole = frame.point_at(0.0, y, 0.0);
        let near: Vec<u32> = (0..mesh.positions.len() as u32)
            .filter(|&v| mesh.positions[v as usize].dist(pole) < 1e-3)
            .collect();
        let [v] = near[..] else {
            panic!("{near:?}");
        };
        assert!(mesh.positions[v as usize].dist(pole) < 1e-14);
        let fan = mesh.triangles.iter().filter(|t| t.contains(&v)).count();
        assert!(fan >= 5, "{fan}");
    }
}

#[test]
fn angle_and_length_limits_hold_on_splines() {
    for index in [2, 6] {
        let options = TessOptions {
            angle_tol: Some(0.4),
            max_edge_len: Some(0.5),
            ..TessOptions::new(0.1)
        };
        let (mesh, _) = checked(index, &frames()[1], &options);
        let free = checked(index, &frames()[1], &TessOptions::new(0.1)).0;
        assert!(mesh.triangles.len() > free.triangles.len());
    }
}

#[test]
fn spline_meshes_are_reproducible_to_the_bit() {
    for index in [2, 6] {
        let (brep, ..) = solid(index, &frames()[1]);
        let mesh = || tessellate(&brep, &TessOptions::new(0.05)).unwrap();
        let (a, b) = (mesh(), mesh());
        let bits = |m: &Mesh| -> Vec<[u64; 3]> {
            let each = m.positions.iter();
            each.map(|p| p.to_array().map(f64::to_bits)).collect()
        };
        assert_eq!(bits(&a), bits(&b));
        assert_eq!(a, b);
    }
}

#[test]
fn spline_meshes_out_of_reach_are_refused_by_type() {
    let (brep, ..) = solid(6, &frames()[0]);
    let with = |chord: f64, max_triangles: usize| {
        let options = TessOptions {
            max_triangles,
            ..TessOptions::new(chord)
        };
        tessellate(&brep, &options).unwrap_err()
    };
    assert_eq!(with(0.01, 60), TessError::TriangleBudget { limit: 60 });
    for tiny in [1e-14, 1e-200] {
        let limit = 2000;
        assert_eq!(with(tiny, limit), TessError::TriangleBudget { limit });
    }
    // An edge off its face by more than the forms allow.
    let mut torn = brep.clone();
    torn.faces.pop();
    let options = TessOptions::new(0.1);
    assert!(matches!(
        tessellate(&torn, &options),
        Err(TessError::InvalidForm(_))
    ));
}
