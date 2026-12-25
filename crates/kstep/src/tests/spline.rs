//! OpenCascade files with spline carriers (`fixtures/spline`, written by
//! `scripts/oracle/occt/step_spline_fixtures.py`).
//!
//! Every file is a valid solid to OpenCascade. It imports into a solid that
//! passes `check_brep` and measures as OpenCascade says, or is refused as
//! pinned in [`REFUSED`].

use kcore::math::sincos;
use kcore::tolerance::Tolerances;
use kgeom::frame::Frame;
use kgeom::vec::{Point3, Vec3};
use kmodel::brep::{Brep, BrepSurface};
use kmodel::check::{BrepCheckError, check_brep};
use kmodel::freeform::FreeformError;
use kmodel::measure::{MassProperties, mass_properties};
use kmodel::sew::SewError;

use super::support::rel;
use crate::part21::{Param, parse};
use crate::{
    ImportedSolid, ReadOptions, StepNote, StepReadError, WriteOptions, read_step, write_step,
};

macro_rules! files {
    ($($name:literal),* $(,)?) => {
        [$(($name, include_str!(concat!("../../tests/fixtures/spline/", $name, ".step")))),*]
    };
}

/// The fixtures by name, in manifest order.
const FILES: [(&str, &str); 25] = files![
    "prism_drilled",
    "prism_elliptic",
    "prism_arched",
    "revolve_vase",
    "revolve_slice",
    "revolve_dome",
    "revolve_dome_slice",
    "loft_smooth",
    "loft_high_degree",
    "loft_twisted",
    "pipe_spline",
    "fillet_spline",
    "cut_spline",
    "windows_vase",
    "windows_staggered",
    "windows_torus",
    "nurbs_block",
    "nurbs_cylinder",
    "nurbs_frustum",
    "nurbs_torus",
    "nurbs_sphere",
    "turned_knob",
    "turned_rims",
    "turned_elbow",
    "nurbs_vase",
];

const MANIFEST: &str = include_str!("../../tests/fixtures/spline/manifest.tsv");

struct Row {
    name: &'static str,
    faces: usize,
    volume: f64,
    area: f64,
    centroid: [f64; 3],
}

fn rows() -> Vec<Row> {
    let number = |s: &str| s.parse::<f64>().expect("number");
    MANIFEST
        .lines()
        .skip(1)
        .map(|line| {
            let c: Vec<&str> = line.split('\t').collect();
            assert_eq!((c[2], c[3]), ("1", "1"), "{line}");
            let centroid: Vec<f64> = c[7].split(',').map(number).collect();
            Row {
                name: c[0],
                faces: c[6].parse().expect("faces"),
                volume: number(c[4]),
                area: number(c[5]),
                centroid: centroid.try_into().expect("centroid"),
            }
        })
        .collect()
}

/// Files whose edges are OpenCascade's own approximations of intersection
/// curves: the boundary of a face, not a rounding, is what differs. An edge
/// off by the file's 1e-7 m moves the measures by up to `area × 1e-7`, some
/// 1e-5 of them here; what is observed is below 2.2e-8.
pub(super) const APPROXIMATE: [&str; 3] = ["cut_spline", "windows_vase", "windows_torus"];

/// Relative agreement elsewhere: the files give twelve decimals of
/// millimetres and OpenCascade's converted knots as many; the largest
/// difference observed is 5.7e-10 (`nurbs_cylinder`, whose OpenCascade
/// measure is that far from `πr²h`; the kernel's is not, see
/// [`converted_quadrics_measure_as_their_closed_forms`]).
const REL: f64 = 1e-9;

/// Files outside the subset, with the refusal.
const REFUSED: [&str; 3] = ["loft_high_degree", "fillet_spline", "windows_staggered"];

pub(super) fn text(name: &str) -> &'static str {
    let found = FILES.iter().find(|f| f.0 == name);
    found.unwrap_or_else(|| panic!("no fixture {name}")).1
}

pub(super) fn read(name: &str, text: &str) -> ImportedSolid {
    let found = read_step(text, &ReadOptions::default());
    let mut solids = found.unwrap_or_else(|e| panic!("{name}: {e}")).solids;
    assert_eq!(solids.len(), 1, "{name}");
    let solid = solids.pop().expect("one");
    let tol = Tolerances::with_linear(solid.tolerance).expect("tolerance");
    check_brep(&solid.brep, tol).unwrap_or_else(|e| panic!("{name}: {e:?}"));
    solid
}

pub(super) fn agree(
    name: &str,
    m: &MassProperties,
    volume: f64,
    area: f64,
    centroid: Vec3,
    tol: f64,
) {
    let size = area.sqrt();
    let found = [
        rel(m.volume, volume),
        rel(m.area, area),
        m.centroid.dist(centroid) / size,
    ];
    assert!(found.iter().all(|d| *d <= tol), "{name}: {found:?}");
}

/// Import, measure against the manifest, write, read again.
fn import(names: &[&str]) {
    for row in rows().iter().filter(|r| names.contains(&r.name)) {
        let solid = read(row.name, text(row.name));
        assert_eq!(solid.brep.faces.len(), row.faces, "{}", row.name);
        let m = mass_properties(&solid.brep).expect("measured");
        let tol = if APPROXIMATE.contains(&row.name) {
            3e-8
        } else {
            REL
        };
        let [x, y, z] = row.centroid;
        let centroid = Vec3::new(x, y, z);
        agree(row.name, &m, row.volume, row.area, centroid, tol);
        let written = write_step(&solid.brep, &WriteOptions::default())
            .unwrap_or_else(|e| panic!("{}: {e}", row.name));
        let again = mass_properties(&read(row.name, &written).brep).expect("measured");
        agree(row.name, &again, m.volume, m.area, m.centroid, 1e-10);
    }
}

#[test]
fn swept_spline_solids_import() {
    import(&[
        "prism_drilled",
        "prism_elliptic",
        "prism_arched",
        "revolve_vase",
        "revolve_slice",
    ]);
}

#[test]
fn lofts_and_domes_import() {
    import(&[
        "revolve_dome",
        "revolve_dome_slice",
        "loft_smooth",
        "loft_twisted",
    ]);
}

#[test]
fn a_pipe_along_a_spline_imports() {
    import(&["pipe_spline"]);
}

#[test]
fn spline_solids_with_cut_faces_import() {
    import(&APPROXIMATE);
}

#[test]
fn converted_and_turned_solids_import() {
    import(&[
        "nurbs_block",
        "nurbs_cylinder",
        "nurbs_frustum",
        "nurbs_torus",
        "nurbs_sphere",
        "nurbs_vase",
        "turned_knob",
        "turned_rims",
        "turned_elbow",
    ]);
}

/// The same solids as separately copied faces: sewn, with the measures of
/// the solid in one piece.
#[test]
fn loose_spline_faces_are_sewn() {
    let loose = files![
        "loose_prism_drilled",
        "loose_loft_smooth",
        "loose_loft_twisted",
        "loose_cut_spline",
        "loose_nurbs_frustum",
    ];
    let rows = rows();
    for (name, text) in loose {
        let import = read_step(text, &ReadOptions::default());
        let import = import.unwrap_or_else(|e| panic!("{name}: {e}"));
        let sewn = |n: &&StepNote| matches!(n, StepNote::Sewn { .. });
        assert_eq!(import.notes.iter().filter(sewn).count(), 1, "{name}");
        let whole = name.trim_start_matches("loose_");
        let row = rows.iter().find(|r| r.name == whole).expect("row");
        let [solid] = &import.solids[..] else {
            panic!("{name}: {} solids", import.solids.len());
        };
        assert_eq!(solid.brep.faces.len(), row.faces, "{name}");
        let m = mass_properties(&solid.brep).expect("measured");
        let tol = if APPROXIMATE.contains(&whole) {
            3e-8
        } else {
            REL
        };
        let [x, y, z] = row.centroid;
        agree(name, &m, row.volume, row.area, Vec3::new(x, y, z), tol);
    }
}

#[test]
fn every_fixture_is_valid_to_opencascade_and_accounted_for() {
    let rows = rows();
    assert_eq!(rows.len(), FILES.len());
    for (row, (name, _)) in rows.iter().zip(FILES) {
        assert_eq!(row.name, name);
    }
}

const PI: f64 = core::f64::consts::PI;

/// Dimensions from `step_spline_fixtures.py`, in metres.
#[test]
fn converted_quadrics_measure_as_their_closed_forms() {
    let slant = 10f64.sqrt() * 0.01;
    let cases = [
        ("nurbs_cylinder", PI * 3e-6, PI * 8e-4),
        ("nurbs_frustum", PI * 7e-6, PI * (5e-4 + 0.03 * slant)),
        ("nurbs_torus", 6.0 * PI * PI * 1e-6, 12.0 * PI * PI * 1e-4),
        ("nurbs_sphere", 4.5 * PI * 1e-6, 9.0 * PI * 1e-4),
    ];
    for (name, volume, area) in cases {
        let m = mass_properties(&read(name, text(name)).brep).expect("measured");
        // The files give twelve decimals of millimetres or metres.
        let found = [rel(m.volume, volume), rel(m.area, area)];
        assert!(found.iter().all(|d| *d <= 1e-11), "{name}: {found:?}");
    }
}

/// `u`-`v` classes of an import's surfaces.
fn classes(brep: &Brep) -> [usize; 6] {
    let mut n = [0; 6];
    for face in &brep.faces {
        n[match brep.surfaces[face.surface.0] {
            BrepSurface::Plane(_) => 0,
            BrepSurface::Cylinder(_) => 1,
            BrepSurface::Cone(_) => 2,
            BrepSurface::Sphere(_) => 3,
            BrepSurface::Torus(_) => 4,
            _ => 5,
        }] += 1;
    }
    n
}

/// Flat B-splines are planes; revolved lines and circles are the classes
/// they sweep. The counts are those of the parts' construction.
#[test]
fn surfaces_with_an_exact_class_are_read_as_it() {
    let expected = [
        // A drilled block converted to B-splines: the bore stays one.
        ("nurbs_block", [6, 0, 0, 0, 0, 1]),
        ("turned_rims", [2, 1, 1, 0, 1, 0]),
        ("prism_drilled", [2, 1, 0, 0, 0, 2]),
        ("revolve_dome", [1, 0, 0, 0, 0, 1]),
    ];
    for (name, expected) in expected {
        let found = classes(&read(name, text(name)).brep);
        assert_eq!(found, expected, "{name}");
    }
    for name in ["turned_knob", "turned_elbow"] {
        assert_eq!(classes(&read(name, text(name)).brep)[5], 0, "{name}");
    }
}

#[test]
fn files_outside_the_subset_are_refused_by_type() {
    for name in REFUSED {
        let e = read_step(text(name), &ReadOptions::default()).expect_err(name);
        let pinned = match name {
            // OpenCascade approximates rational sections and rolling balls
            // in degrees 12 and 13.
            "loft_high_degree" | "fillet_spline" => matches!(
                &e,
                StepReadError::Spline { entity, error: FreeformError::Invalid(why), .. }
                    if entity.starts_with("B_SPLINE_SURFACE") && why.contains("degree")
            ),
            // The measure of a face whose edges cross the surface's origin
            // cannot tell the two copies of a point there apart.
            _ => matches!(
                &e,
                StepReadError::NotOriented {
                    error: BrepCheckError::FaceNotMeasurable(_),
                    ..
                }
            ),
        };
        assert!(pinned, "{name}: {e:?}");
    }
}

/// The same limit met in sewing: this wedge's walls end on the seam of the
/// full turn its surface is made as.
#[test]
fn loose_faces_ending_on_a_seam_are_refused_by_type() {
    let text = include_str!("../../tests/fixtures/spline/loose_revolve_slice.step");
    let e = read_step(text, &ReadOptions::default()).expect_err("refused");
    let StepReadError::Sewing { error, .. } = &e else {
        panic!("{e:?}");
    };
    assert!(
        matches!(
            &**error,
            SewError::Form {
                error: BrepCheckError::FaceNotMeasurable(_),
                ..
            }
        ),
        "{e}"
    );
}

/// `text` with every `name(...)` instance of a simple entity rewritten.
fn rewrite(text: &str, name: &str, with: impl Fn(&[&str]) -> String) -> String {
    let mut out = String::new();
    let mut rest = text;
    let mut found = 0;
    let starts = [format!("= {name}("), format!("={name}(")];
    while let Some(at) = starts.iter().filter_map(|s| rest.find(s)).min() {
        let equals = rest[at..].find(name).expect("name");
        let (head, tail) = rest.split_at(at + equals);
        out.push_str(head);
        let end = tail.find(';').expect("end of record");
        let inner = &tail[name.len() + 1..end - 1];
        // Split at the commas outside brackets.
        let (mut depth, mut start, mut items) = (0, 0, Vec::new());
        for (i, c) in inner.char_indices() {
            match c {
                '(' => depth += 1,
                ')' => depth -= 1,
                ',' if depth == 0 => {
                    items.push(inner[start..i].trim());
                    start = i + 1;
                }
                _ => {}
            }
        }
        items.push(inner[start..].trim());
        out.push_str(&with(&items));
        rest = &tail[end..];
        found += 1;
    }
    assert!(found > 0, "no {name}");
    out + rest
}

fn measure(name: &str, text: &str) -> MassProperties {
    mass_properties(&read(name, text).brep).expect("measured")
}

/// The forms without knots mean the knots of ISO 10303-42: on a bilinear
/// patch all three are the file's own; on a cubic with two inner knots the
/// quasi-uniform form is the one with equal spans.
#[test]
fn implied_knots_are_those_of_the_standard() {
    let twisted = text("loft_twisted");
    let reference = measure("loft_twisted", twisted);
    for name in ["BEZIER_SURFACE", "UNIFORM_SURFACE", "QUASI_UNIFORM_SURFACE"] {
        let edited = rewrite(twisted, "B_SPLINE_SURFACE_WITH_KNOTS", |p| {
            format!("{name}({})", p[..8].join(","))
        });
        let m = measure(name, &edited);
        agree(
            name,
            &m,
            reference.volume,
            reference.area,
            reference.centroid,
            1e-12,
        );
    }
    let arched = text("prism_arched");
    let equal = rewrite(arched, "B_SPLINE_CURVE_WITH_KNOTS", |p| {
        let head = p[..7].join(",");
        format!("B_SPLINE_CURVE_WITH_KNOTS({head},(0.,1.,2.,3.),.UNSPECIFIED.)")
    });
    let implied = rewrite(arched, "B_SPLINE_CURVE_WITH_KNOTS", |p| {
        format!("QUASI_UNIFORM_CURVE({})", p[..6].join(","))
    });
    let (a, b) = (measure("equal", &equal), measure("implied", &implied));
    agree("quasi-uniform", &b, a.volume, a.area, a.centroid, 1e-13);
    // Another curve than the file's.
    let before = measure("prism_arched", arched);
    assert!(rel(a.volume, before.volume) > 1e-3);
}

/// Planes and cylinders written as extrusions of lines and circles.
#[test]
fn extruded_lines_and_circles_are_planes_and_cylinders() {
    let (sin, cos) = sincos(0.7);
    let frame = Frame::new(
        Point3::new(0.4, -0.2, 0.9),
        Vec3::new(sin, 0.0, cos),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .expect("frame");
    let brep = kmodel::build::cylinder(&frame, 0.3, 0.8).expect("cylinder");
    let written = write_step(&brep, &WriteOptions::default()).expect("written");
    let ex = parse(&written, 64).expect("well formed");
    let real = |p: &Param| match p {
        Param::Real(x) => *x,
        Param::Int(i) => *i as f64,
        other => panic!("{other:?}"),
    };
    let args = |id: u64, name: &str| ex.data[&id].part(name).expect("entity").params.to_vec();
    let id = |p: &Param| match p {
        Param::Ref(id) => *id,
        other => panic!("{other:?}"),
    };
    let direction = |p: &Param| match &args(id(p), "DIRECTION")[1] {
        Param::List(c) => Vec3::new(real(&c[0]), real(&c[1]), real(&c[2])),
        other => panic!("{other:?}"),
    };
    let added = core::cell::RefCell::new((90_000, String::new()));
    let add = |record: String| {
        let mut added = added.borrow_mut();
        added.0 += 1;
        let id = added.0;
        added.1.push_str(&format!("#{id} = {record};\n"));
        id
    };
    let vector = |d: Vec3| {
        let d = add(format!("DIRECTION('',({:?},{:?},{:?}))", d.x, d.y, d.z));
        add(format!("VECTOR('',#{d},1.)"))
    };
    let placement = |p: &str| args(p[1..].parse().expect("reference"), "AXIS2_PLACEMENT_3D");
    let edited = rewrite(&written, "PLANE", |p| {
        let axes = placement(p[1]);
        let (z, x) = (direction(&axes[2]), direction(&axes[3]));
        let line = add(format!("LINE('',#{},#{})", id(&axes[1]), vector(x)));
        let along = vector(z.cross(x));
        format!("SURFACE_OF_LINEAR_EXTRUSION('',#{line},#{along})")
    });
    let edited = rewrite(&edited, "CYLINDRICAL_SURFACE", |p| {
        let z = direction(&placement(p[1])[2]);
        let circle = add(format!("CIRCLE('',{},{})", p[1], p[2]));
        format!("SURFACE_OF_LINEAR_EXTRUSION('',#{circle},#{})", vector(z))
    });
    let added = added.into_inner().1;
    let edited = edited.replace("ENDSEC;\nEND-ISO", &format!("{added}ENDSEC;\nEND-ISO"));
    let solid = read("extruded", &edited);
    assert_eq!(classes(&solid.brep), [2, 1, 0, 0, 0, 0]);
    let m = mass_properties(&solid.brep).expect("measured");
    assert!(rel(m.volume, PI * 0.09 * 0.8) <= 1e-13);
    assert!(rel(m.area, PI * (0.18 + 0.48)) <= 1e-13);
}

/// Damage to one curve or surface of a sound file, with its refusal.
#[test]
fn unsound_spline_data_is_refused_by_type() {
    let arched = text("prism_arched");
    let options = ReadOptions::default();
    // A tenth of a millimetre off the face and its neighbour.
    let from = "#66 = CARTESIAN_POINT('',(24.122134981558,20.005298173822,\n    16.265462658406));";
    assert_eq!(arched.matches(from).count(), 1);
    let to = from.replace("16.265", "16.365");
    let e = read_step(&arched.replace(from, &to), &options).expect_err("off");
    assert!(
        matches!(&e, StepReadError::CurveOffSurface { edge, .. } if edge.id == 62)
            || matches!(&e, StepReadError::SplineEdge { edge, .. } if edge.id == 62),
        "{e:?}"
    );
    // A corner in the profile, by a knot as often as the degree.
    let creased = rewrite(arched, "B_SPLINE_CURVE_WITH_KNOTS", |p| {
        let head = p[..6].join(",");
        format!("B_SPLINE_CURVE_WITH_KNOTS({head},(4,2,4),(0.,0.5,1.),.UNSPECIFIED.)")
    });
    assert!(
        read_step(&creased, &options).is_ok(),
        "double knots are smooth"
    );
    let creased = rewrite(text("prism_arched"), "B_SPLINE_CURVE_WITH_KNOTS", |p| {
        let head = [p[0], "2", p[2], p[3], p[4], p[5]].join(",");
        format!("B_SPLINE_CURVE_WITH_KNOTS({head},(3,2,1,3),(0.,0.3,0.7,1.),.UNSPECIFIED.)")
    });
    let e = read_step(&creased, &options).expect_err("crease");
    assert!(
        matches!(
            &e,
            StepReadError::Spline {
                error: FreeformError::Crease { .. },
                ..
            }
        ),
        "{e:?}"
    );
    // A weight that is not positive.
    let sphere = text("nurbs_sphere");
    let rational = sphere.find("RATIONAL_B_SPLINE_SURFACE").expect("rational");
    let (head, tail) = sphere.split_at(rational);
    let edited = format!("{head}{}", tail.replacen("1.", "-1.", 1));
    let e = read_step(&edited, &options).expect_err("weight");
    assert!(
        matches!(
            &e,
            StepReadError::Spline { .. } | StepReadError::InvalidGeometry { .. }
        ),
        "{e:?}"
    );
}
