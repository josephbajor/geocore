//! Products, instances, names and colours against OpenCascade's document
//! reader, both ways (`scripts/oracle/occt/step_assembly.py`).
//!
//! * `fixtures/assembly/*.step`, written by OpenCascade (nested and shared
//!   components, names, colours; located copies from its plain writer; the
//!   two other orderings a transformed relationship may have), give the tree
//!   OpenCascade reads back: `manifest.tsv`.
//! * `written.tsv` is OpenCascade's reading of the documents of
//!   [`documents`] as [`write_step_document`] writes them, with the hash of
//!   the bytes it read. Regenerate (dev time only):
//!
//! ```text
//! KSTEP_DOCUMENT_DIR=/scratch/dir cargo test -p kstep --lib assembly::write_documents -- --ignored
//! occt-python scripts/oracle/occt/step_assembly.py read /scratch/dir \
//!     crates/kstep/tests/fixtures/assembly/written.tsv
//! ```

use std::collections::BTreeMap;

use kgeom::frame::Frame;
use kgeom::vec::{Point3, Vec3};
use kmodel::brep::Brep;
use kmodel::build;
use kmodel::measure::{face_terms, mass_properties};
use kmodel::query::bounds;

use super::export::fnv;
use super::support::{block_with_cavity, rel, tube};
use crate::{
    DocumentError, LengthUnit, ReadOptions, Rgb, StepComponent, StepDocument, StepNote,
    StepProduct, StepReadError, StepSolid, StepWriteError, WriteOptions, read_step,
    read_step_document, write_step_document,
};

const MANIFEST: &str = include_str!("../../tests/fixtures/assembly/manifest.tsv");
const WRITTEN: &str = include_str!("../../tests/fixtures/assembly/written.tsv");

pub(super) const FILES: [(&str, &str); 4] = [
    (
        "cart",
        include_str!("../../tests/fixtures/assembly/cart.step"),
    ),
    (
        "copies",
        include_str!("../../tests/fixtures/assembly/copies.step"),
    ),
    (
        "cart_turned_relations",
        include_str!("../../tests/fixtures/assembly/cart_turned_relations.step"),
    ),
    (
        "cart_swapped_items",
        include_str!("../../tests/fixtures/assembly/cart_swapped_items.step"),
    ),
];

/// The cart with every component placed by a `MAPPED_ITEM`, with and without
/// the `NEXT_ASSEMBLY_USAGE_OCCURRENCE`s. OpenCascade's plain reader finds
/// the solids of the cart in both (`step_assembly.py mapped`); its
/// document reader crashes on them.
const MAPPED: [(&str, &str); 2] = [
    (
        "cart_mapped",
        include_str!("../../tests/fixtures/assembly/cart_mapped.step"),
    ),
    (
        "cart_mapped_alone",
        include_str!("../../tests/fixtures/assembly/cart_mapped_alone.step"),
    ),
];

/// One occurrence of a solid.
#[derive(Debug, Clone)]
pub(super) struct Row {
    products: String,
    occurrences: String,
    pub volume: f64,
    pub area: f64,
    pub centroid: Vec<f64>,
    bounds: Vec<f64>,
    colour: String,
    faces: String,
}

pub(super) fn reference(table: &str, file: &str) -> (String, Vec<Row>) {
    let numbers = |s: &str| s.split(',').map(|x| x.parse().expect("number")).collect();
    let mut hash = String::new();
    let mut rows = Vec::new();
    for l in table.lines().skip(1) {
        let c: Vec<&str> = l.split('\t').collect();
        if c[0] != file {
            continue;
        }
        assert_eq!(c[4], "1", "OpenCascade rejects {l}");
        hash = c[1].to_owned();
        // OpenCascade makes the own solids of an assembly a component more.
        let (products, occurrences) = match c[2].strip_suffix("/SOLID") {
            Some(product) => (product, c[3].rsplit_once('/').map_or("", |o| o.0)),
            None => (c[2], c[3]),
        };
        rows.push(Row {
            products: products.to_owned(),
            occurrences: occurrences.to_owned(),
            volume: c[5].parse().expect("volume"),
            area: c[6].parse().expect("area"),
            centroid: numbers(c[7]),
            bounds: numbers(c[8]),
            colour: c[9].to_owned(),
            faces: c[10].to_owned(),
        });
    }
    assert!(!rows.is_empty(), "{file}");
    (hash, rows)
}

fn text(c: &Rgb) -> String {
    let [r, g, b] = c.0;
    format!("{r:.4},{g:.4},{b:.4}")
}

/// The same table from a document of ours.
fn rows(d: &StepDocument) -> Vec<Row> {
    let mut out = Vec::new();
    for i in d.instances(1000).expect("instances") {
        let mut products = vec![d.products[i.root].name.as_str()];
        let mut occurrences = Vec::new();
        let mut at = i.root;
        for k in &i.path {
            let c = &d.products[at].components[*k];
            at = c.product;
            products.push(&d.products[at].name);
            occurrences.push(c.name.as_str());
        }
        assert_eq!(at, i.product);
        for s in &d.products[at].solids {
            let placed = i.place(&s.brep).expect("place");
            let m = mass_properties(&placed).expect("measure");
            let b = bounds(&placed).expect("bounds");
            let mut faces: BTreeMap<String, usize> = BTreeMap::new();
            for c in s.face_colours.values() {
                *faces.entry(text(c)).or_default() += 1;
            }
            let faces: Vec<String> = faces.iter().map(|(c, n)| format!("{c}*{n}")).collect();
            out.push(Row {
                products: products.join("/"),
                occurrences: occurrences.join("/"),
                volume: m.volume,
                area: m.area,
                centroid: m.centroid.to_array().to_vec(),
                bounds: [b.min.to_array(), b.max.to_array()].concat(),
                colour: s.colour.as_ref().map_or("-".into(), text),
                faces: if faces.is_empty() {
                    "-".into()
                } else {
                    faces.join(";")
                },
            });
        }
    }
    out
}

fn compare(name: &str, ours: &[Row], theirs: &[Row]) {
    assert_eq!(ours.len(), theirs.len(), "{name}: instances");
    // Two products may share a name: order by place as well.
    let key = |r: &Row| {
        let c: Vec<i64> = r
            .centroid
            .iter()
            .map(|x| (x * 1e6).round() as i64)
            .collect();
        (r.products.clone(), r.occurrences.clone(), c)
    };
    let sorted = |rows: &[Row]| {
        let mut rows = rows.to_vec();
        rows.sort_by_key(key);
        rows
    };
    for (a, b) in sorted(ours).iter().zip(&sorted(theirs)) {
        assert_eq!(
            (&a.products, &a.occurrences, &a.colour, &a.faces),
            (&b.products, &b.occurrences, &b.colour, &b.faces),
            "{name}"
        );
        let what = format!("{name}: {} at {}", a.products, a.occurrences);
        assert!(
            rel(a.volume, b.volume) < 1e-9,
            "{what}: {} {}",
            a.volume,
            b.volume
        );
        assert!(rel(a.area, b.area) < 1e-9, "{what}: {} {}", a.area, b.area);
        for (x, y) in a.centroid.iter().zip(&b.centroid) {
            assert!(
                (x - y).abs() < 1e-10,
                "{what}: {:?} {:?}",
                a.centroid,
                b.centroid
            );
        }
        for (x, y) in a.bounds.iter().zip(&b.bounds) {
            assert!(
                (x - y).abs() < 1e-8,
                "{what}: {:?} {:?}",
                a.bounds,
                b.bounds
            );
        }
    }
}

fn read(text: &str) -> Result<crate::StepDocumentImport, StepReadError> {
    read_step_document(text, &ReadOptions::default())
}

/// The placed solids of [`read_step`] are the instances of the tree.
fn flat_agrees(name: &str, text: &str, d: &StepDocument) {
    let measure = |b: &Brep| {
        let m = mass_properties(b).expect("measure");
        let mut v = m.centroid.to_array().to_vec();
        v.push(m.volume);
        v
    };
    let mut flat: Vec<Vec<f64>> = read_step(text, &ReadOptions::default())
        .unwrap_or_else(|e| panic!("{name}: {e}"))
        .solids
        .iter()
        .map(|s| measure(&s.brep))
        .collect();
    let mut tree: Vec<Vec<f64>> = Vec::new();
    for i in d.instances(1000).expect("instances") {
        for s in &d.products[i.product].solids {
            tree.push(measure(&i.place(&s.brep).expect("place")));
        }
    }
    assert_eq!(flat.len(), tree.len(), "{name}");
    let key = |v: &Vec<f64>| {
        v.iter()
            .map(|x| (x * 1e7).round() as i64)
            .collect::<Vec<_>>()
    };
    flat.sort_by_key(key);
    tree.sort_by_key(key);
    for (x, y) in flat.iter().flatten().zip(tree.iter().flatten()) {
        assert!((x - y).abs() < 1e-14, "{name}: {x} {y}");
    }
}

#[test]
fn opencascade_assemblies_read_into_the_tree_it_reads() {
    for (name, text) in FILES {
        let import = read(text).unwrap_or_else(|e| panic!("{name}: {e}"));
        let d = &import.document;
        let (hash, theirs) = reference(MANIFEST, name);
        assert_eq!(
            hash,
            format!("{:016x}", fnv(text)),
            "{name}: stale manifest"
        );
        compare(name, &rows(d), &theirs);
        flat_agrees(name, text, d);
        // Shared components are held once.
        let solids: usize = d.products.iter().map(|p| p.solids.len()).sum();
        let shape = (d.products.len(), solids, d.roots().len());
        let expected = if name == "copies" {
            (2, 1, 1)
        } else {
            (5, 3, 1)
        };
        assert_eq!(shape, expected, "{name}");
        let odd = |n: &&StepNote| matches!(n, StepNote::IgnoredColour { .. });
        assert_eq!(import.notes.iter().filter(odd).count(), 0, "{name}");
        // Written and read again it is the same tree.
        let again = write_step_document(d, &WriteOptions::default()).expect("write");
        same(name, d, &read(&again).expect("read").document);
    }
}

#[test]
fn mapped_items_place_components_like_relationships() {
    let (_, cart) = reference(MANIFEST, "cart");
    for (name, text) in MAPPED {
        let import = read(text).unwrap_or_else(|e| panic!("{name}: {e}"));
        compare(name, &rows(&import.document), &cart);
        flat_agrees(name, text, &import.document);
        assert_eq!(import.document.products.len(), 5, "{name}");
        let ignored = |n: &StepNote| matches!(n, StepNote::IgnoredEntities { entity, .. } if entity.contains("MAP"));
        assert!(!import.notes.iter().any(ignored), "{name}");
    }
}

/// The cart with colours of single occurrences as well (four components,
/// seven placed solids). OpenCascade reads the parts' own colours back as
/// those of the cart (rows of the manifest); the occurrences' are noted, not
/// given to the solids their occurrences share.
#[test]
fn a_colour_of_one_occurrence_is_not_the_parts() {
    let text = include_str!("../../tests/fixtures/assembly/cart_painted.step");
    let import = read(text).expect("read");
    let (hash, theirs) = reference(MANIFEST, "cart_painted");
    assert_eq!(hash, format!("{:016x}", fnv(text)), "stale manifest");
    compare("cart_painted", &rows(&import.document), &theirs);
    let by_context = text.matches("PRESENTATION_STYLE_BY_CONTEXT(").count();
    let ignored = |n: &&StepNote| matches!(n, StepNote::IgnoredColour { .. });
    assert_eq!(import.notes.iter().filter(ignored).count(), by_context);
    assert_eq!(by_context, 6);

    // The context may also be the placement itself ("left").
    let (left, placement) = ("((#652),#575)", "((#652),#550)");
    assert_eq!(text.matches(left).count(), 1);
    assert!(text.contains("#550 = CONTEXT_DEPENDENT_SHAPE_REPRESENTATION("));
    let direct = read(&text.replace(left, placement)).expect("read");
    compare("direct", &rows(&direct.document), &theirs);
    assert_eq!(direct.notes.iter().filter(ignored).count(), by_context);

    // A predefined colour of a part.
    let grey = "COLOUR_RGB('',0.199999998682,0.199999998682,0.250000000672)";
    assert_eq!(text.matches(grey).count(), 1);
    let named = text.replace(grey, "DRAUGHTING_PRE_DEFINED_COLOUR('cyan')");
    let document = read(&named).expect("read").document;
    let wheel = document.products.iter().find(|p| p.name == "wheel");
    let colour = wheel.expect("wheel").solids[0].colour;
    assert_eq!(colour, Some(Rgb([0.0, 1.0, 1.0])));
}

#[test]
fn mapped_items_are_refused_or_passed_over_by_type() {
    let edit = |file: usize, from: &str, to: &str| {
        let text = MAPPED[file].1;
        assert_eq!(text.matches(from).count(), 1, "{from}");
        text.replace(from, to)
    };
    let (listed, front) = ("(#11,#593,#595,#603)", "MAPPED_ITEM('front',#594,#19)");
    assert!(MAPPED[0].1.contains(listed) && MAPPED[1].1.contains(front));

    // An operator may scale.
    let scaled = edit(
        1,
        front,
        "MAPPED_ITEM('front',#594,#9001);\n#9001 = CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,$,#12,2.,$)",
    );
    let e = read(&scaled).expect_err("scaled");
    assert!(
        matches!(&e, StepReadError::Unsupported { entity, .. }
            if entity == "CARTESIAN_TRANSFORMATION_OPERATOR_3D"),
        "{e:?}"
    );
    // One item fewer than occurrences, and the same without occurrences.
    let e = read(&edit(0, listed, "(#11,#593,#595)")).expect_err("unplaced");
    assert!(matches!(e, StepReadError::Placement { .. }), "{e:?}");
    let fewer = read(&edit(1, listed, "(#11,#593,#595)")).expect("read");
    assert_eq!(rows(&fewer.document).len(), 4);
    // The axle holds itself.
    let e = read(&edit(
        1,
        "REPRESENTATION_MAP(#11,#380)",
        "REPRESENTATION_MAP(#11,#349)",
    ));
    let e = e.expect_err("cycle");
    assert!(matches!(e, StepReadError::CyclicReference { .. }), "{e:?}");
    // A drawing shows the cart: no further instance.
    let shown = edit(
        1,
        front,
        "MAPPED_ITEM('front',#594,#19);\n#9001 = REPRESENTATION_MAP(#11,#10);\n#9002 = MAPPED_ITEM('',#9001,#19);\n#9003 = DRAUGHTING_MODEL('',(#9002),#27)",
    );
    let shown = read(&shown).expect("read");
    compare(
        "shown",
        &rows(&shown.document),
        &reference(MANIFEST, "cart").1,
    );
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(v(o), v(z), v(x)).expect("frame")
}

fn component(name: &str, product: usize, placement: Frame) -> StepComponent {
    StepComponent {
        name: name.into(),
        product,
        placement,
    }
}

fn plain(name: &str, brep: Brep) -> StepSolid {
    StepSolid {
        name: name.into(),
        brep,
        colour: None,
        face_colours: BTreeMap::new(),
    }
}

/// Documents with everything the type holds.
fn documents() -> Vec<(&'static str, StepDocument)> {
    let world = Frame::world();
    let tilted = frame([0.4, -0.1, 0.3], [0.36, 0.48, 0.8], [0.8, -0.6, 0.0]);
    let turned = frame([-0.2, 0.05, 0.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]);
    let red = Rgb([1.0, 0.0, 0.0]);
    let grey = Rgb([0.25, 0.25, 0.25]);
    let bolt = build::cylinder(&world, 0.004, 0.03).expect("cylinder");
    let ball = build::sphere(&world, 0.01).expect("sphere");
    let plate = build::block(&world, [0.1, 0.06, 0.01]).expect("block");
    let mut coloured = plain("plate", plate);
    coloured.colour = Some(grey);
    coloured.face_colours = [(0, red), (3, Rgb([0.0, 0.5, 1.0])), (5, red)].into();
    let mut hollow = plain("höhl 'n'", block_with_cavity());
    hollow.colour = Some(red);
    let mut pin = plain("", bolt);
    pin.colour = Some(Rgb([0.8, 0.7, 0.1]));
    let part = |name: &str, solids| StepProduct {
        name: name.into(),
        solids,
        components: Vec::new(),
    };
    let nested = StepDocument {
        products: vec![
            StepProduct {
                name: "machine".into(),
                solids: Vec::new(),
                components: vec![
                    component("base", 1, world),
                    component("lid", 1, tilted),
                    component("loose bolt", 2, turned),
                    component("Größe → 'x'", 3, turned),
                ],
            },
            StepProduct {
                name: "bolted plate".into(),
                solids: Vec::new(),
                components: vec![
                    component("sheet", 4, world),
                    component(
                        "a",
                        2,
                        frame([0.03, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                    ),
                    component("b", 2, tilted),
                ],
            },
            part("bolt", vec![pin]),
            // The same name again: another product.
            part("bolt", vec![plain("ball", ball)]),
            part("sheet", vec![coloured]),
        ],
    };
    let tube = tube(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        0.02,
        0.01,
        0.05,
    );
    let several = StepDocument {
        products: vec![
            part("pair", vec![hollow.clone(), plain("tube", tube.clone())]),
            part("alone", vec![plain("tube", tube)]),
        ],
    };
    // Shared through two levels: a plate used in two assemblies.
    let shared = StepDocument {
        products: vec![
            part("leaf", vec![hollow]),
            StepProduct {
                name: "left".into(),
                solids: Vec::new(),
                components: vec![component("1", 0, turned), component("2", 0, tilted)],
            },
            StepProduct {
                name: "right".into(),
                solids: Vec::new(),
                components: vec![component("3", 0, tilted), component("4", 1, turned)],
            },
        ],
    };
    // A product with solids of its own and components.
    let mut mixed = nested.clone();
    let own = nested.products[3].solids[0].clone();
    mixed.products[1].solids.push(own);
    vec![
        ("nested", nested),
        ("several", several),
        ("shared", shared),
        ("mixed", mixed),
    ]
}

fn options(name: &str) -> WriteOptions {
    WriteOptions {
        length_unit: if name == "shared" {
            LengthUnit::Millimetre
        } else {
            LengthUnit::Metre
        },
        ..WriteOptions::default()
    }
}

/// Equal names, structure and colours; placements and solids to rounding.
fn same(name: &str, a: &StepDocument, b: &StepDocument) {
    assert_eq!(a.products.len(), b.products.len(), "{name}");
    let near = |x: Vec3, y: Vec3| x.dist(y) < 1e-14;
    for (p, q) in a.products.iter().zip(&b.products) {
        assert_eq!(p.name, q.name, "{name}");
        assert_eq!(p.components.len(), q.components.len(), "{name}: {}", p.name);
        for (c, d) in p.components.iter().zip(&q.components) {
            assert_eq!((&c.name, c.product), (&d.name, d.product), "{name}");
            let (f, g) = (c.placement, d.placement);
            assert!(
                near(f.origin(), g.origin()) && near(f.x(), g.x()) && near(f.z(), g.z()),
                "{name}: {}",
                c.name
            );
        }
        assert_eq!(p.solids.len(), q.solids.len(), "{name}: {}", p.name);
        for (s, t) in p.solids.iter().zip(&q.solids) {
            assert_eq!((&s.name, s.colour), (&t.name, t.colour), "{name}");
            assert_eq!(s.face_colours, t.face_colours, "{name}");
            // Tables are renumbered by first use; faces keep their order.
            assert_eq!(s.brep.faces.len(), t.brep.faces.len(), "{name}");
            for k in 0..s.brep.faces.len() {
                let terms = |b: &Brep| face_terms(b, k).expect("terms");
                let (f, g) = (terms(&s.brep), terms(&t.brep));
                let size = f.area.sqrt();
                assert!(rel(g.area, f.area) < 1e-12, "{name}: face {k}");
                assert!(
                    (f.volume - g.volume).abs() < 1e-12 * size * f.area,
                    "{name}: face {k}"
                );
            }
        }
    }
}

#[test]
fn written_documents_read_back_and_opencascade_reads_them_alike() {
    for (name, d) in documents() {
        let options = options(name);
        let text = write_step_document(&d, &options).unwrap_or_else(|e| panic!("{name}: {e}"));
        let import = read(&text).unwrap_or_else(|e| panic!("{name}: {e}"));
        same(name, &d, &import.document);
        flat_agrees(name, &text, &d);
        // Reading and writing again repeats the bytes.
        let again = write_step_document(&import.document, &options).expect("write");
        let third = read(&again).expect("read").document;
        assert_eq!(
            again,
            write_step_document(&third, &options).expect("write"),
            "{name}"
        );
        // Every solid is written once.
        let count = |w: &str| text.matches(w).count();
        let solids: usize = d.products.iter().map(|p| p.solids.len()).sum();
        let uses: usize = d.products.iter().map(|p| p.components.len()).sum();
        assert_eq!(
            count("=MANIFOLD_SOLID_BREP(") + count("=BREP_WITH_VOIDS("),
            solids
        );
        assert_eq!(count("=NEXT_ASSEMBLY_USAGE_OCCURRENCE("), uses);
        let (hash, theirs) = reference(WRITTEN, name);
        assert_eq!(
            hash,
            format!("{:016x}", fnv(&text)),
            "{name}: stale reference"
        );
        compare(name, &rows(&d), &theirs);
    }
}

#[test]
#[ignore = "writes the documents for the OpenCascade reference"]
fn write_documents() {
    let dir = std::env::var("KSTEP_DOCUMENT_DIR").expect("KSTEP_DOCUMENT_DIR");
    for (name, d) in documents() {
        let text = write_step_document(&d, &options(name)).expect("write");
        std::fs::write(format!("{dir}/{name}.step"), text).expect("write file");
    }
}

#[test]
fn unusable_documents_are_refused() {
    let base = || documents().remove(0).1;
    let write = |d: &StepDocument| write_step_document(d, &WriteOptions::default());
    let refused = |change: &dyn Fn(&mut StepDocument)| {
        let mut d = base();
        change(&mut d);
        let e = write(&d).expect_err("refused");
        assert!(!e.to_string().is_empty());
        e
    };
    let world = Frame::world();
    assert_eq!(
        refused(&|d| d.products[0].components[2].product = 9),
        StepWriteError::Document(DocumentError::MissingProduct {
            product: 0,
            component: 2
        })
    );
    assert!(matches!(
        refused(&|d| d.products[4].components.push(component("up", 1, world))),
        StepWriteError::Document(DocumentError::Cycle { .. })
    ));
    assert_eq!(
        refused(&|d| {
            for k in 0..40 {
                let next = d.products.len() + 1;
                d.products.push(StepProduct {
                    name: format!("{k}"),
                    solids: Vec::new(),
                    components: vec![component("in", if k == 39 { 2 } else { next }, world)],
                });
            }
        }),
        StepWriteError::Document(DocumentError::TooDeep { limit: 32 })
    );
    assert_eq!(
        refused(&|d| d.products[4].solids[0].brep.solids.clear()),
        StepWriteError::SolidCount {
            product: 4,
            solid: 0,
            found: 0
        }
    );
    let colour = StepWriteError::Colour {
        product: 4,
        solid: 0,
    };
    let grey = Rgb([0.5; 3]);
    for bad in [1.5, -0.1, f64::NAN] {
        let e = refused(&|d| d.products[4].solids[0].colour = Some(Rgb([bad, 0.0, 0.0])));
        assert_eq!(e, colour);
    }
    assert_eq!(
        refused(&|d| {
            d.products[4].solids[0].face_colours.insert(6, grey);
        }),
        colour
    );
    assert_eq!(
        refused(&|d| d.products.iter_mut().for_each(|p| p.solids.clear())),
        StepWriteError::NoSolids
    );
    // Instances are counted before they are built: 2^20 of them here.
    let mut d = StepDocument::default();
    for k in 0..21usize {
        let twice = |n: &str| component(n, k + 1, world);
        d.products.push(StepProduct {
            name: format!("{k}"),
            solids: Vec::new(),
            components: if k < 20 {
                vec![twice("a"), twice("b")]
            } else {
                Vec::new()
            },
        });
    }
    assert_eq!(
        d.instances(1000),
        Err(DocumentError::TooManyInstances { limit: 1000 })
    );
}

#[test]
fn dangling_spline_handles_are_refused_by_both_writers() {
    use kmodel::brep::{BrepCurve, BrepSurface, SplineCurveRef, SplineSurfaceRef};
    let options = WriteOptions::default();
    for (table, named) in [("curves", "spline curves"), ("surfaces", "spline surfaces")] {
        let mut d = documents().remove(0).1;
        let brep = &mut d.products[4].solids[0].brep;
        if table == "curves" {
            brep.curves[2] = BrepCurve::Spline(SplineCurveRef {
                index: 0,
                period: None,
            });
        } else {
            brep.surfaces[2] = BrepSurface::Spline(SplineSurfaceRef(0));
        }
        let refusal = Err(StepWriteError::IndexOutOfRange {
            table: named,
            index: 0,
        });
        assert_eq!(crate::write_step(brep, &options), refusal);
        assert_eq!(write_step_document(&d, &options), refusal);
    }
}

#[test]
fn contradicting_product_structure_is_refused() {
    let text = FILES[0].1;
    let edit = |from: &str, to: &str| {
        assert_eq!(text.matches(from).count(), 1, "{from}");
        read(&text.replace(from, to))
    };
    // The occurrence says "wheel in axle", its relationship "rod in axle".
    let e = edit("'3','left','',#344,#447,$", "'3','left','',#344,#5,$");
    assert!(matches!(e, Err(StepReadError::Placement { .. })), "{e:?}");
    // An occurrence nothing places.
    let e = edit(
        "ENDSEC;\nEND-ISO",
        "#9000 = NEXT_ASSEMBLY_USAGE_OCCURRENCE('9','x','',#5,#344,$);\nENDSEC;\nEND-ISO",
    );
    assert!(
        matches!(e, Err(StepReadError::Placement { at, .. }) if at.id == 9000),
        "{e:?}"
    );
    let e = edit(
        "COLOUR_RGB('',0.,0.500000003429,1.)",
        "COLOUR_RGB('',0.,5.,1.)",
    );
    assert!(
        matches!(e, Err(StepReadError::InvalidGeometry { .. })),
        "{e:?}"
    );
    // A colour on something that is not returned is noted.
    let import = edit(
        "STYLED_ITEM('color',(#568),#41)",
        "STYLED_ITEM('color',(#568),#40)",
    );
    let notes = import.expect("read").notes;
    assert!(notes.contains(&StepNote::IgnoredColour { item: 567 }));
    // The placed solids do not depend on names and colours.
    let flat = |t: &str| read_step(t, &ReadOptions::default()).map(|i| i.solids.len());
    assert_eq!(flat(&text.replace("PRODUCT('", "PRODUCT(1,'")), Ok(7));
}
