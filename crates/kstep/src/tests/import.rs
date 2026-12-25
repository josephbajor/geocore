//! OpenCascade import-breadth fixtures (`fixtures/import`, written by
//! `scripts/oracle/occt/step_import_fixtures.py`): OCCT's own fillets and
//! chamfers, thick solids, mirrored copies, cavities, several solids, full
//! and partial revolves, an elbow, faces split at their seams, one part under
//! AP203/AP214/AP242 and in metres, millimetres and inches, and text edits
//! OCCT confirms keep the solid (degrees, `MANIFOLD_SURFACE_SHAPE_
//! REPRESENTATION`, reversed bounds and edges, turned-over planes), and
//! solids whose faces meet in section curves that are not conics
//! (`fixtures/section`).
//!
//! Every file OCCT reads as a valid solid imports into solids passing
//! `kmodel::check::check_brep` whose `kmodel::measure` volume, area and
//! centroid match OCCT's (integrated to 1e-12, see the script) within
//! [`REL`], and survives `write_step` → `read_step`; the others are refused
//! with the typed reason pinned in [`REFUSED`].

use kcore::tolerance::Tolerances;
use kmodel::brep::{Brep, BrepSurface};
use kmodel::check::check_brep;
use kmodel::measure::{face_terms, mass_properties};
use kmodel::sew::SewError;

use super::compare::tables_match;
use super::support::{concat, rel};
use crate::{ReadOptions, StepNote, StepReadError, WriteOptions, read_step, write_step};

/// The fixtures by name, in manifest order.
const FILES: [(&str, &str); NUM] = [
    (
        "fillet_box_edges",
        include_str!("../../tests/fixtures/import/fillet_box_edges.step"),
    ),
    (
        "chamfer_box",
        include_str!("../../tests/fixtures/import/chamfer_box.step"),
    ),
    (
        "cylinder_rims",
        include_str!("../../tests/fixtures/import/cylinder_rims.step"),
    ),
    (
        "drilled_plate_rims",
        include_str!("../../tests/fixtures/import/drilled_plate_rims.step"),
    ),
    (
        "rounded_block",
        include_str!("../../tests/fixtures/import/rounded_block.step"),
    ),
    (
        "tilted_rounded_block",
        include_str!("../../tests/fixtures/import/tilted_rounded_block.step"),
    ),
    (
        "thick_box_open",
        include_str!("../../tests/fixtures/import/thick_box_open.step"),
    ),
    (
        "thick_box_arc",
        include_str!("../../tests/fixtures/import/thick_box_arc.step"),
    ),
    (
        "thick_cup",
        include_str!("../../tests/fixtures/import/thick_cup.step"),
    ),
    (
        "box_sphere_cavity",
        include_str!("../../tests/fixtures/import/box_sphere_cavity.step"),
    ),
    (
        "block_two_cavities",
        include_str!("../../tests/fixtures/import/block_two_cavities.step"),
    ),
    (
        "three_solids",
        include_str!("../../tests/fixtures/import/three_solids.step"),
    ),
    (
        "revolve_full",
        include_str!("../../tests/fixtures/import/revolve_full.step"),
    ),
    (
        "revolve_partial",
        include_str!("../../tests/fixtures/import/revolve_partial.step"),
    ),
    (
        "elbow",
        include_str!("../../tests/fixtures/import/elbow.step"),
    ),
    (
        "split_cylinder",
        include_str!("../../tests/fixtures/import/split_cylinder.step"),
    ),
    (
        "split_sphere_zone",
        include_str!("../../tests/fixtures/import/split_sphere_zone.step"),
    ),
    (
        "mirrored_bracket",
        include_str!("../../tests/fixtures/import/mirrored_bracket.step"),
    ),
    (
        "mirrored_rims",
        include_str!("../../tests/fixtures/import/mirrored_rims.step"),
    ),
    (
        "bracket_ap203",
        include_str!("../../tests/fixtures/import/bracket_ap203.step"),
    ),
    (
        "bracket_ap214",
        include_str!("../../tests/fixtures/import/bracket_ap214.step"),
    ),
    (
        "bracket_ap242",
        include_str!("../../tests/fixtures/import/bracket_ap242.step"),
    ),
    (
        "bracket_mm",
        include_str!("../../tests/fixtures/import/bracket_mm.step"),
    ),
    (
        "bracket_inch",
        include_str!("../../tests/fixtures/import/bracket_inch.step"),
    ),
    (
        "open_box_shell",
        include_str!("../../tests/fixtures/import/open_box_shell.step"),
    ),
    (
        "cylinder_rims_deg",
        include_str!("../../tests/fixtures/import/cylinder_rims_deg.step"),
    ),
    (
        "drilled_plate_rims_mm_deg",
        include_str!("../../tests/fixtures/import/drilled_plate_rims_mm_deg.step"),
    ),
    (
        "bracket_surface_rep",
        include_str!("../../tests/fixtures/import/bracket_surface_rep.step"),
    ),
    (
        "rims_reversed_bounds",
        include_str!("../../tests/fixtures/import/rims_reversed_bounds.step"),
    ),
    (
        "rims_reversed_edges",
        include_str!("../../tests/fixtures/import/rims_reversed_edges.step"),
    ),
    (
        "bracket_turned_planes",
        include_str!("../../tests/fixtures/import/bracket_turned_planes.step"),
    ),
    (
        "cavity_reversed_bounds",
        include_str!("../../tests/fixtures/import/cavity_reversed_bounds.step"),
    ),
    (
        "rims_split_seams",
        include_str!("../../tests/fixtures/import/rims_split_seams.step"),
    ),
    (
        "cross_centred",
        include_str!("../../tests/fixtures/section/cross_centred.step"),
    ),
    (
        "cross_offset",
        include_str!("../../tests/fixtures/section/cross_offset.step"),
    ),
    (
        "cross_oblique",
        include_str!("../../tests/fixtures/section/cross_oblique.step"),
    ),
    (
        "cross_blind",
        include_str!("../../tests/fixtures/section/cross_blind.step"),
    ),
    (
        "pipe_tee",
        include_str!("../../tests/fixtures/section/pipe_tee.step"),
    ),
    (
        "cone_parallel",
        include_str!("../../tests/fixtures/section/cone_parallel.step"),
    ),
    (
        "cone_below_top",
        include_str!("../../tests/fixtures/section/cone_below_top.step"),
    ),
    (
        "cone_oblique",
        include_str!("../../tests/fixtures/section/cone_oblique.step"),
    ),
    (
        "cone_parabola",
        include_str!("../../tests/fixtures/section/cone_parabola.step"),
    ),
    (
        "ball_offset",
        include_str!("../../tests/fixtures/section/ball_offset.step"),
    ),
    (
        "torus_sliced",
        include_str!("../../tests/fixtures/section/torus_sliced.step"),
    ),
    (
        "countersunk",
        include_str!("../../tests/fixtures/section/countersunk.step"),
    ),
];
const NUM: usize = 45;

const MANIFEST: &str = include_str!("../../tests/fixtures/import/manifest.tsv");
const SECTION_MANIFEST: &str = include_str!("../../tests/fixtures/section/manifest.tsv");

/// Relative agreement of volume, area and centroid (centroid distance over
/// the cube root of the volume) with OCCT.
const REL: f64 = 1e-9;

/// Looser agreement where OpenCascade's own integration is the limit, with
/// the reason; [`thick_arc_corners_match_the_closed_form`] proves the
/// kernel side.
const LOOSE: [(&str, f64, &str); 2] = [
    (
        "thick_box_arc",
        3e-9,
        "OCCT integrates its four sphere-octant joins 1.2e-7 above πr²/2",
    ),
    (
        "countersunk",
        2e-9,
        "OCCT bounds the faces by its B-splines ([`super::section`] integrates the exact solid)",
    ),
];

/// Neutral face count where it differs from OCCT's: faces split only at
/// their seams are one face of the neutral form.
const MERGED: [(&str, usize); 2] = [("split_cylinder", 4), ("torus_sliced", 2)];

pub(super) fn file(name: &str) -> &'static str {
    FILES
        .iter()
        .find(|f| f.0 == name)
        .unwrap_or_else(|| panic!("no fixture {name}"))
        .1
}

struct Row {
    name: String,
    valid: bool,
    solids: usize,
    volume: f64,
    area: f64,
    faces: usize,
    centroid: [f64; 3],
}

fn rows() -> Vec<Row> {
    let section = SECTION_MANIFEST.lines().skip(1);
    MANIFEST
        .lines()
        .skip(1)
        .chain(section)
        .map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            let centroid: Vec<f64> = c[12].split(',').map(|x| x.parse().expect("c")).collect();
            Row {
                name: c[0].to_owned(),
                valid: c[3] == "1",
                solids: c[4].parse().expect("solids"),
                volume: c[5].parse().expect("volume"),
                area: c[6].parse().expect("area"),
                faces: c[7].parse().expect("faces"),
                centroid: [centroid[0], centroid[1], centroid[2]],
            }
        })
        .collect()
}

fn read_all(text: &str) -> (Brep, crate::StepImport) {
    let import = read_step(text, &ReadOptions::default()).expect("read");
    let parts: Vec<Brep> = import.solids.iter().map(|s| s.brep.clone()).collect();
    (concat(&parts), import)
}

#[test]
fn import_fixtures_match_opencascade() {
    let rows = rows();
    assert_eq!(rows.len(), NUM);
    for (row, f) in rows.iter().zip(FILES) {
        assert_eq!(row.name, f.0);
    }
    for row in rows
        .iter()
        .filter(|r| r.valid && !REFUSED.iter().any(|x| x.0 == r.name))
    {
        let name = row.name.as_str();
        let import = read_step(file(name), &ReadOptions::default())
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(import.solids.len(), row.solids, "{name}");
        for s in &import.solids {
            let tol = Tolerances::with_linear(s.tolerance).expect("tolerance");
            check_brep(&s.brep, tol).unwrap_or_else(|e| panic!("{name}: {e}"));
        }
        let parts: Vec<Brep> = import.solids.iter().map(|s| s.brep.clone()).collect();
        let all = concat(&parts);
        let m = mass_properties(&all).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let bound = LOOSE.iter().find(|l| l.0 == name).map_or(REL, |l| l.1);
        let size = row.volume.cbrt();
        let c = m.centroid;
        let dc = ((c.x - row.centroid[0]).powi(2)
            + (c.y - row.centroid[1]).powi(2)
            + (c.z - row.centroid[2]).powi(2))
        .sqrt();
        assert!(
            rel(m.volume, row.volume) <= bound,
            "{name}: volume {} vs {}",
            m.volume,
            row.volume
        );
        assert!(
            rel(m.area, row.area) <= bound,
            "{name}: area {} vs {}",
            m.area,
            row.area
        );
        assert!(dc <= bound * size, "{name}: centroid off by {dc:e}");
        let faces = MERGED
            .iter()
            .find(|x| x.0 == name)
            .map_or(row.faces, |x| x.1);
        assert_eq!(all.faces.len(), faces, "{name}: faces");
        // Re-export and re-import keep the measures. OCCT writes 13
        // significant digits, so an imported form is self-consistent only to
        // ~1e-14 m and a second pass may move its measures by ~1e-11.
        let text =
            write_step(&all, &WriteOptions::default()).unwrap_or_else(|e| panic!("{name}: {e}"));
        let (again, _) = read_all(&text);
        let back = mass_properties(&again).expect("measure");
        assert!(
            rel(back.volume, m.volume) <= 1e-10,
            "{name}: re-export volume {} vs {}",
            back.volume,
            m.volume
        );
        assert!(rel(back.area, m.area) <= 1e-10, "{name}: re-export area");
    }
}

/// Files OCCT does not read as a valid solid, or whose curves are outside
/// the subset, with the typed refusal.
const REFUSED: [(&str, &str); 2] = [
    // OCCT's closed-face splitter approximates the sphere's cutting meridians
    // by degree-4 B-splines. Both faces lie on the one sphere, so no
    // intersection defines the curve.
    ("split_sphere_zone", "one surface"),
    // Five faces of a box in a surface model: its rim is free.
    ("open_box_shell", "open"),
];

/// A seam written as two edges on one line, each used once: OCCT reads an
/// open shell and no solid. Sewing joins the two edges.
const SEWN_ONLY_HERE: &str = "rims_split_seams";

#[test]
fn seams_written_as_two_edges_are_sewn() {
    let (reference, _) = read_all(file("cylinder_rims"));
    let (b, import) = read_all(file(SEWN_ONLY_HERE));
    let sewn = import
        .notes
        .iter()
        .any(|n| matches!(n, StepNote::Sewn { solids: 1, .. }));
    assert!(sewn && b.faces.len() == reference.faces.len());
    let measure = |b: &Brep| mass_properties(b).expect("measure");
    let (a, b) = (measure(&reference), measure(&b));
    assert!(rel(b.volume, a.volume) < 1e-12 && rel(b.area, a.area) < 1e-12);
}

#[test]
fn refusals_are_typed_and_pinned() {
    let mut refused: Vec<String> = Vec::new();
    for row in rows() {
        let r = read_step(file(&row.name), &ReadOptions::default());
        let Err(e) = r else {
            assert!(
                row.valid || row.name == SEWN_ONLY_HERE,
                "{} imports but OCCT rejects it",
                row.name
            );
            continue;
        };
        let (_, why) = REFUSED
            .iter()
            .find(|x| x.0 == row.name)
            .unwrap_or_else(|| panic!("{}: unexpected refusal {e}", row.name));
        let ok = match *why {
            "one surface" => {
                matches!(&e, StepReadError::Unsupported { entity, .. } if entity == "B_SPLINE_CURVE_WITH_KNOTS")
            }
            "open" => {
                matches!(&e, StepReadError::Sewing { model, error, .. }
                    if model.id == 15 && matches!(&**error, SewError::Free(r)
                        if r.edges.len() == 4 && r.boundaries == 1))
            }
            _ => false,
        };
        assert!(ok, "{}: {e:?}", row.name);
        refused.push(row.name);
    }
    assert_eq!(refused.len(), REFUSED.len());
}

#[test]
fn schemas_and_units_read_into_one_solid() {
    let (reference, import) = read_all(file("bracket_ap214"));
    let schema = |i: &crate::StepImport| {
        i.notes.iter().find_map(|n| match n {
            StepNote::Schema(s) => Some(s.join(" ")),
            _ => None,
        })
    };
    assert_eq!(
        schema(&import).as_deref(),
        Some("AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }")
    );
    for (name, declared) in [
        ("bracket_ap203", "CONFIG_CONTROL_DESIGN"),
        (
            "bracket_ap242",
            "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        ),
        ("bracket_mm", "AUTOMOTIVE_DESIGN"),
        ("bracket_inch", "AUTOMOTIVE_DESIGN"),
        ("bracket_surface_rep", "AUTOMOTIVE_DESIGN"),
    ] {
        let (b, import) = read_all(file(name));
        let s = schema(&import).unwrap_or_default();
        assert!(s.starts_with(declared), "{name}: {s}");
        // Inch coordinates are written with 13 significant digits.
        let tol = if name == "bracket_inch" { 1e-12 } else { 1e-15 };
        tables_match(&reference, &b, tol).unwrap_or_else(|e| panic!("{name}: {e}"));
    }
    // Planes turned over with `same_sense` flipped: the same faces on
    // opposite carriers.
    let (turned, _) = read_all(file("bracket_turned_planes"));
    let (a, b) = (
        mass_properties(&reference).expect("m"),
        mass_properties(&turned).expect("m"),
    );
    assert!(rel(b.volume, a.volume) < 1e-15 && rel(b.area, a.area) < 1e-15);
    assert!((b.centroid - a.centroid).norm() < 1e-17);
    let senses = |x: &Brep| x.faces.iter().map(|f| f.sense).collect::<Vec<_>>();
    assert_ne!(senses(&turned), senses(&reference));
    // Degrees: cone semi-angles converted, the same solid as in radians.
    for (deg, rad) in [
        ("cylinder_rims_deg", "cylinder_rims"),
        ("drilled_plate_rims_mm_deg", "drilled_plate_rims"),
    ] {
        let (a, _) = read_all(file(deg));
        let (b, _) = read_all(file(rad));
        assert!(
            a.surfaces.iter().any(|s| matches!(s, BrepSurface::Cone(_))),
            "{deg}"
        );
        tables_match(&a, &b, 1e-12).unwrap_or_else(|e| panic!("{deg}: {e}"));
    }
}

fn reversed_bounds(import: &crate::StepImport) -> usize {
    import
        .notes
        .iter()
        .map(|n| match n {
            StepNote::ReversedBounds { bounds, .. } => *bounds,
            _ => 0,
        })
        .sum()
}

#[test]
fn contradicting_bound_flags_are_repaired_from_edge_sharing() {
    // OCCT writes the bound of a face on a left-handed placement with the
    // flag inverted: the torus fillet of `cylinder_rims`, the bend of
    // `elbow`. Consistent files are untouched.
    for (name, expected) in [
        ("cylinder_rims", 1),
        ("elbow", 2),
        ("bracket_ap214", 0),
        ("box_sphere_cavity", 0),
    ] {
        let (_, import) = read_all(file(name));
        assert_eq!(reversed_bounds(&import), expected, "{name}");
    }
    // One flag of a plain chamfered box inverted by hand.
    let text = file("chamfer_box").replace(
        "#18 = FACE_BOUND('',#19,.F.);",
        "#18 = FACE_BOUND('',#19,.T.);",
    );
    assert_ne!(text, file("chamfer_box"));
    let (b, import) = read_all(&text);
    assert_eq!(reversed_bounds(&import), 1);
    let (reference, _) = read_all(file("chamfer_box"));
    tables_match(&reference, &b, 1e-15).expect("same solid");
    // A whole shell turned inside out is consistent topologically and is
    // refused by the geometric orientation check, not repaired.
    let flipped: String = file("chamfer_box")
        .lines()
        .map(|l| {
            if l.contains("ADVANCED_FACE") {
                if l.ends_with(".T.);") {
                    l.replace(".T.);", ".F.);")
                } else {
                    l.replace(".F.);", ".T.);")
                }
            } else {
                l.to_owned()
            }
        })
        .collect::<Vec<_>>()
        .join("\n");
    let e = read_step(&flipped, &ReadOptions::default());
    assert!(
        matches!(e, Err(StepReadError::InconsistentOrientation { .. })),
        "{e:?}"
    );
}

#[test]
fn straight_degree_one_b_splines_are_lines() {
    let text = file("split_cylinder");
    let (reference, _) = read_all(text);
    let poles = "B_SPLINE_CURVE_WITH_KNOTS('',1,(#51,#52),";
    assert_eq!(text.matches(poles).count(), 1);
    let with = |mid: &str| {
        text.replace(poles, "B_SPLINE_CURVE_WITH_KNOTS('',1,(#51,#9001,#52),")
            .replace(
                "(2,\n    2),(0.,4.E-02)",
                "(2,1,\n    2),(0.,1.E-02,4.E-02)",
            )
            .replace(
                "ENDSEC;\nEND-ISO",
                &format!("#9001 = CARTESIAN_POINT('',{mid});\nENDSEC;\nEND-ISO"),
            )
    };
    let (three, _) = read_all(&with("(-3.E-02,0.,1.E-02)"));
    tables_match(&reference, &three, 1e-15).expect("same solid");
    // Bent or doubling back, it is an approximate curve; the seam it lies on
    // is between two halves of one cylinder.
    for mid in ["(-3.E-02,1.E-04,1.E-02)", "(-3.E-02,0.,5.E-02)"] {
        let e = read_step(&with(mid), &ReadOptions::default());
        assert!(
            matches!(&e, Err(StepReadError::Unsupported { entity, .. }) if entity == "B_SPLINE_CURVE_WITH_KNOTS"),
            "{e:?}"
        );
    }
    let edit = text.replace(poles, "B_SPLINE_CURVE_WITH_KNOTS('',2,(#51,#52),");
    let e = read_step(&edit, &ReadOptions::default());
    assert!(
        matches!(&e, Err(StepReadError::InvalidGeometry { .. })),
        "{e:?}"
    );
}

#[test]
fn thick_arc_corners_match_the_closed_form() {
    // `thick_box_arc` joins its walls by sphere octants of the offset
    // radius 4 mm; the kernel integrates each to the closed form πr²/2.
    let (b, _) = read_all(file("thick_box_arc"));
    let r: f64 = 0.004;
    let octant = 0.5 * core::f64::consts::PI * r * r;
    let mut corners = 0;
    for (i, f) in b.faces.iter().enumerate() {
        if let BrepSurface::Sphere(s) = b.surfaces[f.surface.0] {
            assert!(rel(s.radius(), r) < 1e-14);
            assert!(rel(face_terms(&b, i).expect("terms").area, octant) < 1e-13);
            corners += 1;
        }
    }
    assert_eq!(corners, 4);
}
