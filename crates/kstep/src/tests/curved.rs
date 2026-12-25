//! OpenCascade fixtures with cone, sphere, torus and ellipse carriers: every
//! file reads into solids passing `kmodel::check::check_brep` with pinned
//! counts; volume and area match the manifest wherever `kmodel::measure`
//! supports the carriers; read → write → read is a fixed point of the tables
//! (metre and millimetre files); the full cone is refused at its apex.

use kcore::tolerance::Tolerances;
use kmodel::brep::{Brep, BrepSurface};
use kmodel::check::check_brep;
use kmodel::normalize::NormalizeError;

use super::compare::tables_match;
use super::support::{self, concat, counts, rel};
use crate::{LengthUnit, ReadOptions, StepReadError, WriteOptions, read_step, write_step};

/// Neutral `(faces, edges, vertices)` after normalization, by fixture.
///
/// OCCT's counts (manifest) include seams, the vertices only seams touch,
/// and the degenerate pole edges it keeps in memory; the neutral form has
/// none of them, and a complete circle or ellipse is one ring edge with no
/// vertex:
const PINNED: [(&str, (usize, usize, usize)); 14] = [
    // One face covering the sphere; OCCT's VERTEX_LOOP at the pole is dropped.
    ("sphere", (1, 0, 0)),
    // One face covering the torus; both seam circles and their vertex go.
    ("torus", (1, 0, 0)),
    // Two discs and the band; two rings (seam ruling and its 2 vertices go).
    ("cone_frustum", (3, 2, 0)),
    // Cap and disc; one ring (the pole seam and the pole vertex go).
    ("sphere_cap", (2, 1, 0)),
    // Zone and two discs; two rings.
    ("sphere_zone", (3, 2, 0)),
    // Zone and the bore; two rings.
    ("sphere_hole", (2, 2, 0)),
    // Two hemispheres and the band; two rings (3 seams, 2 pole edges go).
    ("capsule", (3, 2, 0)),
    // Disc, elliptic face and band; a circle ring and an ellipse ring.
    ("cylinder_oblique", (3, 2, 0)),
    // Six block faces and the bore; 12 lines and 2 ellipse rings; 8 corners.
    ("plate_oblique_hole", (7, 14, 8)),
    // Half torus and two discs; two meridian rings.
    ("torus_half_axial", (3, 2, 0)),
    // Half torus and an annulus; two equator rings.
    ("torus_half_equator", (2, 2, 0)),
    // Two discs, two cylinders, the cone and the torus fillet; five rings.
    ("revolve_profile", (6, 5, 0)),
    // 6 planes, 12 cylinder fillets, 8 sphere octants; 24 lines (plane/fillet)
    // and 24 arcs (fillet/corner) — OCCT's 8 in-memory pole edges are not in
    // the file; the 24 plane corners.
    ("fillet_block", (26, 48, 24)),
    // The same part in millimetres with angles in degrees.
    ("revolve_profile_mm_deg", (6, 5, 0)),
];

/// Fixtures `read_step` refuses, with the reason.
const REFUSED: [&str; 1] = ["cone_full"];

fn read_all(text: &str) -> (Brep, f64) {
    let import = read_step(text, &ReadOptions::default()).expect("read");
    let tol = import
        .solids
        .iter()
        .map(|s| s.tolerance)
        .fold(0.0, f64::max);
    let parts: Vec<Brep> = import.solids.iter().map(|s| s.brep.clone()).collect();
    (concat(&parts), tol)
}

fn curved_rows() -> Vec<support::ManifestRow> {
    support::manifest()
        .into_iter()
        .skip(support::PLANE_CYLINDER_FIXTURES)
        .collect()
}

#[test]
fn curved_fixtures_read_into_checked_solids_with_pinned_counts() {
    let rows = curved_rows();
    assert_eq!(rows.len(), PINNED.len() + REFUSED.len());
    for row in rows.iter().filter(|r| !REFUSED.contains(&r.name.as_str())) {
        let import = read_step(support::fixture(&row.name), &ReadOptions::default())
            .unwrap_or_else(|e| panic!("{}: {e}", row.name));
        assert_eq!(import.solids.len(), row.solids, "{}", row.name);
        for s in &import.solids {
            let tol = Tolerances::with_linear(s.tolerance).expect("tolerance");
            check_brep(&s.brep, tol).unwrap_or_else(|e| panic!("{}: {e}", row.name));
        }
        let (all, _) = read_all(support::fixture(&row.name));
        let pinned = PINNED
            .iter()
            .find(|(n, _)| *n == row.name)
            .unwrap_or_else(|| panic!("{} not pinned", row.name))
            .1;
        assert_eq!(counts(&all), pinned, "{}", row.name);
    }
}

#[test]
fn full_cone_is_refused_at_its_apex() {
    let e = read_step(support::fixture("cone_full"), &ReadOptions::default());
    match e {
        Err(StepReadError::Normalize {
            error: NormalizeError::ConeApex { apex, .. },
            ..
        }) => assert!(apex.dist(kgeom::vec::Point3::new(0.0, 0.0, 0.05)) < 1e-9),
        other => panic!("{other:?}"),
    }
}

/// Closed-form `(volume, area)` of the curved fixtures, from the shapes
/// `make_step_fixtures.py` builds; `None` where only OCCT's reference exists.
fn closed_form(name: &str) -> Option<(f64, f64)> {
    use core::f64::consts::PI;
    let ball = |r: f64| (4.0 / 3.0 * PI * r * r * r, 4.0 * PI * r * r);
    // Sphere radius r between heights z1 < z2: (volume, zone area, disc areas).
    let slice = |r: f64, z1: f64, z2: f64| {
        let v = PI * (r * r * (z2 - z1) - (z2 * z2 * z2 - z1 * z1 * z1) / 3.0);
        (
            v,
            2.0 * PI * r * (z2 - z1),
            PI * (2.0 * r * r - z1 * z1 - z2 * z2),
        )
    };
    Some(match name {
        "sphere" => ball(0.05),
        "torus" => {
            let (big, small) = (0.06, 0.015);
            (
                2.0 * PI * PI * big * small * small,
                4.0 * PI * PI * big * small,
            )
        }
        "cone_frustum" => {
            let (r1, r2, h): (f64, f64, f64) = (0.04, 0.02, 0.05);
            let slant = (h * h + (r1 - r2) * (r1 - r2)).sqrt();
            (
                PI * h / 3.0 * (r1 * r1 + r1 * r2 + r2 * r2),
                PI * (r1 + r2) * slant + PI * (r1 * r1 + r2 * r2),
            )
        }
        "sphere_cap" => {
            // The disc term counts the bottom pole (radius 0) and the cut.
            let (v, zone, discs) = slice(0.05, -0.05, 0.02);
            (v, zone + discs)
        }
        "sphere_zone" => {
            let (v, zone, discs) = slice(0.05, -0.02, 0.03);
            (v, zone + discs)
        }
        "sphere_hole" => {
            // Napkin ring: half height h = sqrt(R^2 - c^2), volume 4/3 pi h^3.
            let (r, c): (f64, f64) = (0.05, 0.015);
            let h = (r * r - c * c).sqrt();
            (
                4.0 / 3.0 * PI * h * h * h,
                4.0 * PI * r * h + 4.0 * PI * c * h,
            )
        }
        "capsule" => {
            let (r, l) = (0.03, 0.08);
            let (v, a) = ball(r);
            (v + PI * r * r * l, a + 2.0 * PI * r * l)
        }
        "cylinder_oblique" => {
            // Mean height 0.07; the top ellipse has semi-axes r / cos 30° and r.
            let r = 0.03;
            let cos30 = 3f64.sqrt() / 2.0;
            (
                PI * r * r * 0.07,
                2.0 * PI * r * 0.07 + PI * r * r + PI * r * r / cos30,
            )
        }
        "plate_oblique_hole" => {
            // Bore axis (0.4, 0, 1): axial length through the plate 0.02·√1.16,
            // section ellipses of area πr²·√1.16.
            let (r, t, k) = (0.01, 0.02, 1.16f64.sqrt());
            let plate = (0.1 * 0.1 * t, 2.0 * (0.1 * 0.1 + 2.0 * 0.1 * t));
            (
                plate.0 - PI * r * r * t * k,
                plate.1 - 2.0 * PI * r * r * k + 2.0 * PI * r * t * k,
            )
        }
        "torus_half_axial" => {
            let (big, small) = (0.05, 0.015);
            (
                PI * PI * big * small * small,
                2.0 * PI * PI * big * small + 2.0 * PI * small * small,
            )
        }
        "torus_half_equator" => {
            let (big, small) = (0.05, 0.015);
            (
                PI * PI * big * small * small,
                2.0 * PI * PI * big * small + 4.0 * PI * big * small,
            )
        }
        "fillet_block" => {
            // Box 0.1 × 0.08 × 0.06, every edge filleted with radius 0.01.
            let r = 0.01;
            let (a, b, c) = (0.1 - 2.0 * r, 0.08 - 2.0 * r, 0.06 - 2.0 * r);
            let faces = a * b + b * c + a * c;
            (
                a * b * c + 2.0 * r * faces + PI * r * r * (a + b + c) + 4.0 / 3.0 * PI * r * r * r,
                2.0 * faces + 2.0 * PI * r * (a + b + c) + 4.0 * PI * r * r,
            )
        }
        _ => return None,
    })
}

/// `kmodel::measure` volume and area of every readable fixture against the
/// closed form where one is known (relative 1e-12), else OCCT's manifest
/// value (relative 1e-9); the manifest itself agrees with the closed forms
/// to 1e-9 except OCCT's oblique cylinder (1.4e-6 volume, 2.5e-6 area).
#[test]
fn measures_match_closed_forms_and_the_manifest() {
    let mut closed = 0;
    for row in support::manifest() {
        if REFUSED.contains(&row.name.as_str()) {
            continue;
        }
        let (all, _) = read_all(support::fixture(&row.name));
        let v =
            kmodel::measure::volume(&all).unwrap_or_else(|e| panic!("{}: volume: {e:?}", row.name));
        let a = kmodel::measure::area(&all).unwrap_or_else(|e| panic!("{}: area: {e:?}", row.name));
        let (reference, limit) = match closed_form(&row.name) {
            Some(exact) => {
                closed += 1;
                let occt = if row.name == "cylinder_oblique" {
                    3e-6
                } else {
                    1e-9
                };
                assert!(
                    rel(exact.0, row.volume) < occt,
                    "{}: manifest volume",
                    row.name
                );
                assert!(rel(exact.1, row.area) < occt, "{}: manifest area", row.name);
                (exact, 1e-12)
            }
            None => ((row.volume, row.area), 1e-9),
        };
        assert!(
            rel(v, reference.0) < limit,
            "{}: volume {v} vs {}",
            row.name,
            reference.0
        );
        assert!(
            rel(a, reference.1) < limit,
            "{}: area {a} vs {}",
            row.name,
            reference.1
        );
    }
    assert_eq!(closed, 12);
}

#[test]
fn degree_file_reads_like_the_radian_file() {
    let (radians, _) = read_all(support::fixture("revolve_profile"));
    let (degrees, _) = read_all(support::fixture("revolve_profile_mm_deg"));
    tables_match(&radians, &degrees, 1e-12).expect("same solid");
    let cone = |b: &Brep| {
        b.surfaces.iter().find_map(|s| match s {
            BrepSurface::Cone(c) => Some(c.half_angle()),
            _ => None,
        })
    };
    let (a, b) = (cone(&radians).expect("cone"), cone(&degrees).expect("cone"));
    assert!((a - b).abs() < 1e-12, "{a} vs {b}");
    // atan(1/3): the profile's cone rises 0.03 while narrowing by 0.01.
    assert!((a - kcore::math::atan(1.0 / 3.0)).abs() < 1e-11, "{a}");
}

/// `read → write → read` keeps the counts, and from then on is a fixed
/// point: a second `write → read` reproduces the tables (up to carrier
/// re-framing and loop rotation; the writer may renumber vertices and edges
/// on its first pass), in metres and millimetres; in metres a third write is
/// byte-identical to the second. With `KSTEP_REEXPORT_DIR` set, the written
/// files go to `DIR/m/` and `DIR/mm/` for `scripts/oracle/occt/check_step.py`.
#[test]
fn read_write_read_is_a_fixed_point() {
    let dir = std::env::var_os("KSTEP_REEXPORT_DIR");
    for row in support::manifest() {
        if REFUSED.contains(&row.name.as_str()) {
            continue;
        }
        let (first, _) = read_all(support::fixture(&row.name));
        for (unit, tag) in [(LengthUnit::Metre, "m"), (LengthUnit::Millimetre, "mm")] {
            let options = WriteOptions {
                length_unit: unit,
                ..WriteOptions::default()
            };
            let text =
                write_step(&first, &options).unwrap_or_else(|e| panic!("{} {tag}: {e}", row.name));
            if let Some(dir) = &dir {
                let sub = std::path::Path::new(dir).join(tag);
                std::fs::create_dir_all(&sub).expect("dir");
                std::fs::write(sub.join(format!("{}.step", row.name)), &text).expect("file");
            }
            let (second, tol) = read_all(&text);
            check_brep(&second, Tolerances::with_linear(tol).expect("tol"))
                .unwrap_or_else(|e| panic!("{} {tag}: {e}", row.name));
            assert_eq!(counts(&second), counts(&first), "{} {tag}", row.name);
            let text2 = write_step(&second, &options).expect("rewrite");
            let (third, _) = read_all(&text2);
            tables_match(&second, &third, 1e-9)
                .unwrap_or_else(|e| panic!("{} {tag}: {e}", row.name));
            // Metre files repeat byte for byte; millimetre files may differ
            // in the last digit (scaling by 1000 and back is not exact).
            if unit == LengthUnit::Metre {
                let text3 = write_step(&third, &options).expect("rewrite");
                assert!(text3 == text2, "{} {tag}: third write differs", row.name);
            }
        }
    }
}
