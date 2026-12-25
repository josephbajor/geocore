//! Bodies with a rim that touches an outline: a closed curve through a
//! vertex other edges use. The neutral form holds it as two arcs, other
//! systems as one closed edge on that vertex.
//!
//! The kernel's Boolean results, in the world and a tilted frame, read back
//! with equal measures and counts; OpenCascade reads the same bytes alike
//! (`written.tsv`); and the same bodies built by OpenCascade
//! (`step_touching.py`, `manifest.tsv`) read as the kernel's. Regenerate the
//! first table (dev time only):
//!
//! ```text
//! KSTEP_DOCUMENT_DIR=/scratch/dir cargo test -p kstep --lib touching::write_bodies -- --ignored
//! occt-python scripts/oracle/occt/step_assembly.py read /scratch/dir \
//!     crates/kstep/tests/fixtures/touching/written.tsv
//! ```

use kcore::math;
use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::{Point3, Vec3};
use kmodel::boolean::{BoolOp, boolean};
use kmodel::brep::Brep;
use kmodel::build::{block, cylinder, sphere};
use kmodel::check::check_brep;
use kmodel::measure::mass_properties;
use kmodel::sew;
use kmodel::transform::{Transform, transform};

use super::assembly::reference;
use super::export::fnv;
use super::support::{counts, rel};
use crate::{LengthUnit, ReadOptions, StepReadError, WriteOptions, read_step, write_step};

const WRITTEN: &str = include_str!("../../tests/fixtures/touching/written.tsv");
const MANIFEST: &str = include_str!("../../tests/fixtures/touching/manifest.tsv");

macro_rules! files {
    ($($name:literal),*) => {
        [$(($name, include_str!(concat!("../../tests/fixtures/touching/", $name, ".step")))),*]
    };
}

const FILES: [(&str, &str); 7] = files![
    "boss_on_edge",
    "boss_on_two_edges",
    "boss_in_corner",
    "boss_on_rim",
    "dimple",
    "half_out",
    "half_out_high"
];

/// The body of a fixture, in metres.
fn body(name: &str) -> Brep {
    let mm = |x: f64| 1e-3 * x;
    let at = |x: f64, y: f64, z: f64| Frame::world().with_origin(Point3::new(mm(x), mm(y), mm(z)));
    let slab = |x: f64, y: f64| block(&at(0.0, 0.0, 0.0), [mm(x), mm(y), mm(20.0)]);
    let post = |x: f64, y: f64, z: f64, h: f64| cylinder(&at(x, y, z), mm(5.0), mm(h));
    let (a, b, op) = match name {
        "boss_on_edge" => (slab(40.0, 40.0), post(15.0, 0.0, 10.0, 10.0), BoolOp::Unite),
        "boss_on_two_edges" => (slab(40.0, 10.0), post(0.0, 0.0, 10.0, 10.0), BoolOp::Unite),
        "boss_in_corner" => (
            slab(40.0, 40.0),
            post(15.0, 15.0, 10.0, 10.0),
            BoolOp::Unite,
        ),
        "boss_on_rim" => (
            cylinder(&at(0.0, 0.0, -10.0), mm(20.0), mm(20.0)),
            post(15.0, 0.0, 10.0, 10.0),
            BoolOp::Unite,
        ),
        "dimple" => (
            slab(40.0, 40.0),
            sphere(&at(15.0, 0.0, 13.0), mm(34f64.sqrt())),
            BoolOp::Subtract,
        ),
        "half_out" => (
            slab(40.0, 40.0),
            post(20.0, 0.0, -10.0, 20.0),
            BoolOp::Unite,
        ),
        "half_out_high" => (
            slab(40.0, 40.0),
            post(20.0, 0.0, -10.0, 30.0),
            BoolOp::Unite,
        ),
        other => panic!("{other}"),
    };
    let (a, b) = (a.expect("build"), b.expect("build"));
    boolean(&a, &b, op).unwrap_or_else(|e| panic!("{name}: {e}"))
}

/// Every body in the world and a tilted frame, by file name.
fn bodies() -> Vec<(String, Brep)> {
    let tilted = Frame::new(
        Vec3::new(0.03, -0.012, 0.025),
        Vec3::new(0.36, 0.48, 0.8),
        Vec3::new(0.8, -0.6, 0.0),
    )
    .expect("frame");
    let tilt = Transform::placement(&tilted).expect("placement");
    FILES
        .iter()
        .flat_map(|(name, _)| {
            let b = body(name);
            let moved = transform(&b, &tilt).expect("transform");
            [(format!("{name}.w"), b), (format!("{name}.t"), moved)]
        })
        .collect()
}

/// The one solid in `text`, checked.
fn read(name: &str, text: &str) -> Brep {
    let import = read_step(text, &ReadOptions::default()).unwrap_or_else(|e| panic!("{name}: {e}"));
    assert_eq!(import.solids.len(), 1, "{name}");
    let b = import.solids[0].brep.clone();
    check_brep(&b, Tolerances::default()).unwrap_or_else(|e| panic!("{name}: {e}"));
    b
}

fn measures(b: &Brep) -> (f64, f64, Vec3) {
    let m = mass_properties(b).expect("measure");
    (m.volume, m.area, m.centroid)
}

fn agree(name: &str, a: (f64, f64, Vec3), b: (f64, f64, Vec3)) {
    assert!(rel(a.0, b.0) < 1e-10, "{name}: volume {} {}", a.0, b.0);
    assert!(rel(a.1, b.1) < 1e-10, "{name}: area {} {}", a.1, b.1);
    // The bodies are 40 mm wide.
    assert!(a.2.dist(b.2) < 4e-12, "{name}: {:?} {:?}", a.2, b.2);
}

fn table(rows: &str, name: &str, text: &str) -> (f64, f64, Vec3) {
    let (hash, rows) = reference(rows, name);
    assert_eq!(
        hash,
        format!("{:016x}", fnv(text)),
        "{name}: stale reference"
    );
    assert_eq!(rows.len(), 1, "{name}");
    let c = &rows[0].centroid;
    (rows[0].volume, rows[0].area, Vec3::new(c[0], c[1], c[2]))
}

#[test]
fn bodies_with_touching_rims_read_back() {
    for (name, b) in bodies() {
        let text = write_step(&b, &WriteOptions::default()).expect("write");
        let back = read(&name, &text);
        agree(&name, measures(&back), measures(&b));
        assert_eq!(counts(&back), counts(&b), "{name}");
        agree(&name, measures(&b), table(WRITTEN, &name, &text));
        // The same faces with nothing shared.
        let sewn = sew::sew(&sew::explode(&b).expect("faces"), &b.splines, 1e-8)
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        agree(&name, measures(&sewn.brep), measures(&b));
    }
}

#[test]
fn opencascade_bodies_with_touching_rims_are_read() {
    for (name, text) in FILES {
        let (b, own) = (read(name, text), body(name));
        agree(name, measures(&b), measures(&own));
        agree(name, measures(&b), table(MANIFEST, name, text));
        // OpenCascade may give rim and outline vertices of their own.
        assert_eq!(b.faces.len(), own.faces.len(), "{name}");
    }
}

/// OpenCascade leaves a rim between two vertices at one point when its seam
/// starts at the contact. A full turn or nothing: the file does not say.
#[test]
fn an_edge_between_coincident_vertices_is_refused() {
    let text = include_str!("../../tests/fixtures/touching/seam_at_contact.step");
    let e = read_step(text, &ReadOptions::default());
    assert!(
        matches!(e, Err(StepReadError::InconsistentEdge { .. })),
        "{e:?}"
    );
}

#[test]
#[ignore = "writes the bodies for the OpenCascade reference"]
fn write_bodies() {
    let dir = std::env::var("KSTEP_DOCUMENT_DIR").expect("KSTEP_DOCUMENT_DIR");
    for (name, b) in bodies() {
        let text = write_step(&b, &WriteOptions::default()).expect("write");
        std::fs::write(format!("{dir}/{name}.step"), text).expect("write file");
    }
}

/// A post with a step cut into either end by planes that cross at an angle.
/// The upper has a vertex on the rim at (0, 5 mm), the lower one on the
/// other rim, `ahead` metres farther round: a seam from the one ends that
/// far from the other.
fn stepped_post(ahead: f64) -> Brep {
    let (r, w) = (5e-3, Frame::world());
    let post = cylinder(&w, r, 20e-3).expect("post");
    let step = |on: Vec3, z: f64, x: Vec3| {
        let centre = on + x * 10e-3 + Vec3::new(0.0, 0.0, z);
        let frame = Frame::new(centre, Vec3::new(0.0, 0.0, 1.0), x).expect("frame");
        block(&frame, [20e-3, 40e-3, 10e-3]).expect("block")
    };
    let upper = step(Vec3::new(0.0, r, 0.0), 20e-3, Vec3::new(1.0, 0.0, 0.0));
    let turn = ahead / r;
    let on = Vec3::new(-r * math::sin(turn), r * math::cos(turn), 0.0);
    let lower = step(on, 0.0, Vec3::new(0.8, -0.6, 0.0));
    let cut = boolean(&post, &upper, BoolOp::Subtract).expect("upper");
    boolean(&cut, &lower, BoolOp::Subtract).expect("lower")
}

/// A tee with a hole through its web that ends 5e-9 m deep in the flange's
/// side, in metres: a seam of the hole ends that far from an inner corner.
fn tee_with_a_hair_deep_hole() -> Brep {
    let at = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    let part = |c: Point3, size| block(&Frame::world().with_origin(c), size).expect("block");
    let web = part(at(0.0, -3.75, 22.625), [7.5, 51.0, 45.25]);
    let flange = part(at(0.0, 25.5, 22.625), [27.0, 7.5, 45.25]);
    let tee = boolean(&web, &flange, BoolOp::Unite).expect("tee");
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let across = Frame::new(at(-3.75, 16.15, 22.25), x, y).expect("frame");
    let hole = cylinder(&across, 5.6, 7.500_000_005).expect("hole");
    boolean(&tee, &hole, BoolOp::Subtract).expect("hole")
}

/// A seam that ends within the resolution of a vertex ends on it: a second
/// vertex there would make an edge no reader takes.
#[test]
fn a_seam_ending_next_to_a_vertex_ends_on_it() {
    let mut cases = vec![("tee".to_owned(), tee_with_a_hair_deep_hole())];
    // Halves of the disc above; all but a segment 3 mm off the axis below.
    let below = 25.0 * (core::f64::consts::PI - math::atan2(4.0, 3.0)) + 12.0;
    let volume = 1e-9 * (17.5 * 25.0 * core::f64::consts::PI - 5.0 * below);
    for ahead in [1e-10, 1e-9, 3e-9, -3e-9, 9.9e-9, -9.9e-9] {
        let post = stepped_post(ahead);
        assert!(rel(measures(&post).0, volume) < 1e-5, "{ahead:e}");
        cases.push((format!("post {ahead:e}"), post));
    }
    for (name, b) in cases {
        for length_unit in [LengthUnit::Metre, LengthUnit::Millimetre] {
            let options = WriteOptions {
                length_unit,
                ..WriteOptions::default()
            };
            let text = write_step(&b, &options).expect("write");
            let points = text.matches("VERTEX_POINT(").count();
            assert_eq!(points, b.vertices.len(), "{name}");
            let back = read(&name, &text);
            assert_eq!(counts(&back), counts(&b), "{name}");
            agree(&name, measures(&back), measures(&b));
        }
    }
}
