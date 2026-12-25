//! Solids with spline carriers written and read back.
//!
//! The spline solids of `kmodel`'s own tests in two placements, whose
//! measures come from quadratures of their defining profiles, and the solids
//! read from [`super::spline`]'s OpenCascade files (whole closed surfaces,
//! windows across and beside seams, pipes). Each file is read back by
//! `kstep`, and by OpenCascade: `fixtures/spline/export.tsv` holds what it
//! made of the bytes hashed there. To regenerate it:
//!
//! ```text
//! KSTEP_EXPORT_DIR=DIR cargo test -p kstep --lib spline_export::write_corpus -- --ignored
//! occt-python scripts/oracle/occt/step_spline_reference.py DIR \
//!     crates/kstep/tests/fixtures/spline/export.tsv
//! ```

use kcore::tolerance::Tolerances;
use kgeom::vec::Vec3;
use kmodel::brep::Brep;
use kmodel::build::{
    CurveProfile, CurveSegment, RevolveAxis, RevolveSweep, extrude_curves, revolve_curves,
};
use kmodel::check::check_brep;
use kmodel::measure::{MassProperties, mass_properties};

use super::export::fnv;
use super::spline;
use super::support::counts;
use crate::{LengthUnit, ReadOptions, WriteOptions, read_step, write_step};

#[allow(dead_code)]
#[path = "../../../kmodel/src/build/curved_solids.rs"]
mod curved_solids;
use curved_solids::{COUNT, Mass, fixture, frames};

pub(super) struct Case {
    pub name: String,
    pub brep: Brep,
    pub mass: Mass,
}

/// OpenCascade files written again.
const IMPORTED: [&str; 11] = [
    "pipe_spline",
    "loft_smooth",
    "cut_spline",
    "windows_vase",
    "windows_torus",
    "nurbs_torus",
    "nurbs_sphere",
    "nurbs_frustum",
    "revolve_slice",
    "turned_elbow",
    "windows_staggered",
];

const REFERENCE: &str = include_str!("../../tests/fixtures/spline/export.tsv");

/// The spline solids of `kmodel` in both placements, with measures from
/// their defining profiles.
pub(super) fn cases() -> Vec<Case> {
    let mut out = Vec::new();
    for (frame, place) in frames().iter().zip(["world", "tilted"]) {
        for index in 0..COUNT {
            let solid = fixture(index, frame);
            out.push(Case {
                name: format!("{}_{place}", solid.name.replace(' ', "_")),
                brep: solid.brep,
                mass: solid.mass,
            });
        }
    }
    out
}

fn write(brep: &Brep, unit: LengthUnit) -> String {
    let options = WriteOptions {
        length_unit: unit,
        ..WriteOptions::default()
    };
    write_step(brep, &options).expect("written")
}

/// Every file of the corpus: name, text, and the kernel's measures.
fn files() -> Vec<(String, String, MassProperties)> {
    let imported = IMPORTED.iter().map(|name| {
        (
            format!("again_{name}"),
            spline::read(name, spline::text(name)).brep,
        )
    });
    let made = cases().into_iter().map(|c| (c.name, c.brep));
    made.chain(imported)
        .map(|(name, brep)| {
            let text = write(&brep, LengthUnit::Metre);
            let mass = mass_properties(&brep).expect("measured");
            (name, text, mass)
        })
        .collect()
}

#[test]
#[ignore = "writes the corpus for OpenCascade"]
fn write_corpus() {
    let dir = std::env::var("KSTEP_EXPORT_DIR").expect("KSTEP_EXPORT_DIR");
    for (name, text, _) in files() {
        std::fs::write(format!("{dir}/{name}.step"), text).expect("written");
    }
}

/// OpenCascade reads every file as one valid solid with the kernel's faces
/// and measures. Its own integration settles to `spread` (below 2e-9). Where
/// edges are approximate it bounds the faces by its own projections of them,
/// and the measures differ by up to 4e-8 (the edges' 1e-7 m would allow
/// 1e-5).
#[test]
fn opencascade_reads_every_written_spline_solid() {
    let mut rows = REFERENCE.lines().skip(1);
    let mut files = files();
    files.sort_by(|a, b| a.0.cmp(&b.0));
    for (name, text, mass) in files {
        let row: Vec<&str> = rows.next().expect("a row").split('\t').collect();
        let number = |s: &str| s.parse::<f64>().expect("number");
        assert_eq!((row[0], row[2], row[3]), (&*name, "1", "1"));
        assert_eq!(row[1], format!("{:016x}", fnv(&text)), "{name}: stale");
        assert_eq!(row[4], text.matches("ADVANCED_FACE(").count().to_string());
        let c: Vec<f64> = row[7].split(',').map(number).collect();
        let centroid = Vec3::new(c[0], c[1], c[2]);
        let original = name.trim_start_matches("again_");
        let tol = if spline::APPROXIMATE.contains(&original) {
            6e-8
        } else {
            1e-9
        };
        spline::agree(&name, &mass, number(row[5]), number(row[6]), centroid, tol);
    }
    assert_eq!(rows.next(), None);
}

/// Volume, area and centroid from the profiles, in both units; and the same
/// faces, edges and vertices.
fn round_trip(half: core::ops::Range<usize>) {
    for case in cases().drain(half) {
        for unit in [LengthUnit::Metre, LengthUnit::Millimetre] {
            let text = write(&case.brep, unit);
            let found = read_step(&text, &ReadOptions::default())
                .unwrap_or_else(|e| panic!("{}: {e}", case.name));
            let [solid] = &found.solids[..] else {
                panic!("{}: {} solids", case.name, found.solids.len());
            };
            check_brep(&solid.brep, Tolerances::default())
                .unwrap_or_else(|e| panic!("{}: {e:?}", case.name));
            assert_eq!(counts(&solid.brep), counts(&case.brep), "{}", case.name);
            let m = mass_properties(&solid.brep).expect("measured");
            let Mass {
                volume,
                area,
                centroid,
            } = case.mass;
            // Fifty times tighter than the contract's 1e-9.
            spline::agree(&case.name, &m, volume, area, centroid, 2e-11);
        }
    }
}

#[test]
fn spline_solids_survive_a_round_trip() {
    round_trip(0..COUNT);
}

#[test]
fn tilted_spline_solids_survive_a_round_trip() {
    round_trip(COUNT..2 * COUNT);
}

/// What is written depends on the form alone.
#[test]
fn spline_export_is_deterministic() {
    for case in cases().into_iter().take(COUNT) {
        let write = || write(&case.brep, LengthUnit::Metre);
        assert_eq!(write(), write(), "{}", case.name);
    }
}
