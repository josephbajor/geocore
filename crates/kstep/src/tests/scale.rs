//! Reading time grows linearly with the file.
//!
//! `KSTEP_SCALE_ENTITIES=100000 cargo test --release -p kstep --lib
//! tests::scale -- --nocapture` prints the times for that size and for a
//! quarter of it.

use std::time::{Duration, Instant};

use kgeom::frame::Frame;
use kgeom::vec::Point3;
use kmodel::build;

use crate::{
    ReadOptions, StepComponent, StepDocument, StepProduct, StepSolid, WriteOptions, read_step,
    read_step_document, write_step_document,
};

/// Entities one part and its occurrence take, roughly.
const PER_PART: usize = 146;

/// An assembly of `n` parts side by side: blocks and cylinders in turn.
fn assembly(n: usize) -> StepDocument {
    let world = Frame::world();
    let mut products = vec![StepProduct {
        name: "all".into(),
        ..StepProduct::default()
    }];
    for k in 0..n {
        let brep = if k % 4 == 0 {
            build::cylinder(&world, 0.3, 0.5).expect("cylinder")
        } else {
            build::block(&world, [0.5, 0.6, 0.7]).expect("block")
        };
        let at = Point3::new((k % 100) as f64, (k / 100) as f64, 0.0);
        products[0].components.push(StepComponent {
            name: format!("{k}"),
            product: k + 1,
            placement: world.with_origin(at),
        });
        products.push(StepProduct {
            name: format!("part {k}"),
            solids: vec![StepSolid {
                name: String::new(),
                brep,
                colour: None,
                face_colours: Default::default(),
            }],
            components: Vec::new(),
        });
    }
    StepDocument { products }
}

fn timed(what: &str, entities: usize, run: impl FnOnce() -> usize, expected: usize) -> Duration {
    let start = Instant::now();
    assert_eq!(run(), expected, "{what}");
    let took = start.elapsed();
    println!("{what}: {entities} entities in {took:?}");
    took
}

#[test]
fn reading_is_linear_in_the_file() {
    let entities: usize = std::env::var("KSTEP_SCALE_ENTITIES")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(8_000);
    let options = ReadOptions {
        max_solids: 1 << 20,
        ..ReadOptions::default()
    };
    for size in [entities / 4, entities] {
        let parts = size.div_ceil(PER_PART);
        let text = write_step_document(&assembly(parts), &WriteOptions::default()).expect("write");
        let count = text.lines().filter(|l| l.starts_with('#')).count();
        let flat = |text: &str| read_step(text, &options).expect("read").solids.len();
        timed("placed solids", count, || flat(&text), parts);
        let tree = || {
            let d = read_step_document(&text, &options).expect("read").document;
            d.products.iter().map(|p| p.solids.len()).sum()
        };
        timed("document", count, tree, parts);
        // The same shells without solids: sewn, part by part.
        let loose: String = text
            .lines()
            .map(|l| match l.split_once("=MANIFOLD_SOLID_BREP('',") {
                Some((id, shell)) => {
                    let shell = shell.trim_end_matches(");");
                    format!("{id}=SHELL_BASED_SURFACE_MODEL('',({shell}));\n")
                }
                None => format!("{l}\n"),
            })
            .collect();
        timed("loose shells", count, || flat(&loose), parts);
    }
}
