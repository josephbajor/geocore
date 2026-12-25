//! Writer: determinism, golden bytes, and round trips of hand-built solids.

use kgeom::vec::{Point3, Vec3};
use kmodel::brep::{Brep, EdgeIx};

use super::support::{block, block_with_cavity, check_conventions, counts, measure, rel, tube};
use crate::{LengthUnit, ReadOptions, StepWriteError, WriteOptions, read_step, write_step};

const PI: f64 = core::f64::consts::PI;

fn fnv1a(bytes: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in bytes {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    h
}

fn samples() -> Vec<(&'static str, Brep, f64)> {
    let (ro, ri, h) = (0.05, 0.02, 0.1);
    vec![
        (
            "block",
            block(Point3::new(-0.1, 0.2, 0.0), Vec3::new(0.3, 0.2, 0.1), false),
            0.3 * 0.2 * 0.1,
        ),
        (
            "cylinder",
            tube(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                ro,
                0.0,
                h,
            ),
            PI * ro * ro * h,
        ),
        (
            "tilted_tube",
            tube(
                Point3::new(0.1, -0.2, 0.3),
                Vec3::new(1.0, 2.0, -0.5),
                ro,
                ri,
                h,
            ),
            PI * (ro * ro - ri * ri) * h,
        ),
        (
            "cavity",
            block_with_cavity(),
            0.3 * 0.2 * 0.1 - 0.1 * 0.1 * 0.05,
        ),
    ]
}

#[test]
fn hand_built_solids_satisfy_conventions_and_volumes() {
    for (name, b, volume) in samples() {
        check_conventions(&b, 1e-12).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(rel(measure(&b).volume, volume) < 1e-12, "{name}");
    }
}

#[test]
fn output_is_byte_identical_and_matches_golden_hashes() {
    let mut hashes = Vec::new();
    for (name, b, _) in samples() {
        let a = write_step(&b, &WriteOptions::default()).expect("write");
        let c = write_step(&b.clone(), &WriteOptions::default()).expect("write");
        assert_eq!(a, c, "{name}");
        hashes.push((name, fnv1a(a.as_bytes())));
    }
    // Golden values: a change here means writer bytes changed (R5: mark
    // external STEP evidence stale and re-run check_step.py).
    let golden = [
        ("block", 0xf62ab8caa84fafc6),
        ("cylinder", 0xd97a2ee0f5e66cfa),
        ("tilted_tube", 0x17e023c199888cd7),
        ("cavity", 0xc46e06a118989b13),
    ];
    for ((name, h), (gname, g)) in hashes.iter().zip(golden) {
        assert_eq!(*name, gname);
        assert_eq!(*h, g, "{name}: {h:#x}");
    }
}

#[test]
fn round_trip_preserves_topology_and_volume_in_both_units() {
    for unit in [LengthUnit::Metre, LengthUnit::Millimetre] {
        let options = WriteOptions {
            length_unit: unit,
            ..WriteOptions::default()
        };
        for (name, b, volume) in samples() {
            let text = write_step(&b, &options).expect("write");
            if let Some(dir) = std::env::var_os("KSTEP_REEXPORT_DIR") {
                let file = format!("hand_{name}_{unit:?}.step").to_lowercase();
                std::fs::write(std::path::Path::new(&dir).join(file), &text).expect("write file");
            }
            let back =
                read_step(&text, &ReadOptions::default()).unwrap_or_else(|e| panic!("{name}: {e}"));
            assert_eq!(back.solids.len(), b.solids.len());
            let r = &back.solids[0].brep;
            check_conventions(r, 1e-9).unwrap_or_else(|e| panic!("{name}: {e}"));
            assert_eq!(counts(r), counts(&b), "{name}");
            assert_eq!(r.solids[0].cavities.len(), b.solids[0].cavities.len());
            let (m0, m1) = (measure(&b), measure(r));
            assert!(
                rel(m1.volume, volume) < 1e-12,
                "{name} {unit:?}: {}",
                m1.volume
            );
            assert!(rel(m1.area, m0.area) < 1e-12, "{name}");
        }
    }
}

#[test]
fn millimetre_files_declare_milli_metre_and_scale_coordinates() {
    let b = block(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.25, 0.5, 1.0), false);
    let text = write_step(
        &b,
        &WriteOptions {
            length_unit: LengthUnit::Millimetre,
            ..WriteOptions::default()
        },
    )
    .expect("write");
    assert!(text.contains("SI_UNIT(.MILLI.,.METRE.)"));
    assert!(text.contains("LENGTH_MEASURE(1.E-5)"));
    assert!(text.contains("CARTESIAN_POINT('',(250.,500.,1000.))"));
}

#[test]
fn header_fields_are_caller_supplied() {
    let b = block(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 1.0, 1.0), false);
    let text = write_step(
        &b,
        &WriteOptions {
            file_name: "part'1".into(),
            time_stamp: "2026-12-25T00:00:00".into(),
            product_name: "bracket".into(),
            ..WriteOptions::default()
        },
    )
    .expect("write");
    assert!(text.contains("FILE_NAME('part''1','2026-12-25T00:00:00',(''),(''),"));
    assert!(text.contains("PRODUCT('bracket','bracket','',"));
    assert!(text.contains("FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));"));
}

#[test]
fn writer_refusals_are_typed() {
    assert_eq!(
        write_step(&Brep::default(), &WriteOptions::default()),
        Err(StepWriteError::NoSolids)
    );
    let mut b = block(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 1.0, 1.0), false);
    b.faces[0].loops[0].uses[0].edge = EdgeIx(99);
    assert_eq!(
        write_step(&b, &WriteOptions::default()),
        Err(StepWriteError::IndexOutOfRange {
            table: "edges",
            index: 99
        })
    );
    let mut b = block(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 1.0, 1.0), false);
    b.vertices[0].point.x = f64::INFINITY;
    assert!(matches!(
        write_step(&b, &WriteOptions::default()),
        Err(StepWriteError::NonFinite { .. })
    ));
    let mut b = block(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 1.0, 1.0), false);
    b.edges[0].span = kmodel::brep::EdgeSpan::Ring;
    assert_eq!(
        write_step(&b, &WriteOptions::default()),
        Err(StepWriteError::RingOnLine { edge: 0 })
    );
}
