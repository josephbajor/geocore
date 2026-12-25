//! Malformed inputs yield their specific typed errors; a deterministic
//! mutation loop over a valid fixture never panics.

use kmodel::normalize::NormalizeError;

use super::support;
use crate::{ReadOptions, StepReadError, read_step, read_step_bytes};

fn read(text: &str) -> Result<crate::StepImport, StepReadError> {
    read_step(text, &ReadOptions::default())
}

fn cylinder() -> &'static str {
    support::fixture("cylinder")
}

/// The cylinder fixture with one exact substring replaced.
fn edit(from: &str, to: &str) -> String {
    let text = cylinder();
    assert_eq!(text.matches(from).count(), 1, "pattern {from:?}");
    text.replace(from, to)
}

#[test]
fn malformed_inputs_yield_specific_errors() {
    let truncated = &cylinder()[..cylinder().find("#60 =").expect("cut")];
    assert!(matches!(
        read(truncated),
        Err(StepReadError::UnexpectedEnd { .. })
    ));

    let e = read(&edit("VERTEX_POINT('',#23)", "VERTEX_POINT('',#9999)"));
    assert!(
        matches!(e, Err(StepReadError::MissingInstance { id: 9999, referenced_by }) if referenced_by.id == 22),
        "{e:?}"
    );

    let e = read(&edit("SURFACE_CURVE('',#25,", "SURFACE_CURVE('',#24,"));
    assert!(
        matches!(e, Err(StepReadError::CyclicReference { at }) if at.id == 24),
        "{e:?}"
    );

    let e = read(&edit(
        "#25 = CIRCLE('',#26,5.E-02);",
        "#25 = CIRCLE('',#26);",
    ));
    assert!(
        matches!(&e, Err(StepReadError::WrongParameterCount { entity, expected: 3, found: 2, at }) if entity == "CIRCLE" && at.id == 25 && at.line > 0),
        "{e:?}"
    );

    let e = read(&edit("VERTEX_POINT('',#23)", "VERTEX_POINT('',23)"));
    assert!(
        matches!(&e, Err(StepReadError::WrongParameterType { index: 1, entity, .. }) if entity == "VERTEX_POINT"),
        "{e:?}"
    );

    let deep = format!(
        "#9000 = X({}{});\nENDSEC;",
        "(".repeat(5000),
        ")".repeat(5000)
    );
    let e = read(&cylinder().replacen("ENDSEC;\nEND-ISO", &format!("{deep}\nEND-ISO"), 1));
    assert!(
        matches!(e, Err(StepReadError::NestingTooDeep { limit: 64, .. })),
        "{e:?}"
    );

    let e = read(&edit(
        "CYLINDRICAL_SURFACE('',#32,5.E-02)",
        "CONICAL_SURFACE('',#32,5.E-02,0.1)",
    ));
    assert!(
        matches!(&e, Err(StepReadError::Unsupported { entity, at }) if entity == "CONICAL_SURFACE" && at.id == 31),
        "{e:?}"
    );

    let e = read(&edit(
        "#107 = EDGE_LOOP('',(#108));",
        "#107 = VERTEX_LOOP('',#22);",
    ));
    assert!(
        matches!(&e, Err(StepReadError::Unsupported { entity, .. }) if entity == "VERTEX_LOOP"),
        "{e:?}"
    );

    let e = read(&edit(
        "#43 = PLANE('',#44);",
        "#43 = ( BOUNDED_SURFACE() B_SPLINE_SURFACE(1,1,((#45,#45),(#45,#45)),.UNSPECIFIED.,.F.,.F.,.F.) GEOMETRIC_REPRESENTATION_ITEM() );",
    ));
    assert!(
        matches!(&e, Err(StepReadError::Unsupported { entity, .. }) if entity.starts_with("BOUNDED_SURFACE+B_SPLINE_SURFACE")),
        "{e:?}"
    );

    let e = read(&edit("(6.E-02,-2.E-02,0.15)", "(6.1E-02,-2.E-02,0.15)"));
    assert!(
        matches!(e, Err(StepReadError::VertexOffCurve { vertex: 22, .. })),
        "{e:?}"
    );

    let e = read(&edit(
        "#104 = ORIENTED_EDGE('',*,*,#55,.T.);",
        "#104 = ORIENTED_EDGE('',*,*,#55,.F.);",
    ));
    assert!(
        matches!(
            e,
            Err(StepReadError::Normalize {
                error: NormalizeError::SameSenseUses { .. },
                ..
            })
        ),
        "{e:?}"
    );

    let inverted = cylinder()
        .replace(
            "#17 = ADVANCED_FACE('',(#18),#31,.T.);",
            "#17 = ADVANCED_FACE('',(#18),#31,.F.);",
        )
        .replace(
            "#105 = ADVANCED_FACE('',(#106),#43,.T.);",
            "#105 = ADVANCED_FACE('',(#106),#43,.F.);",
        )
        .replace(
            "#109 = ADVANCED_FACE('',(#110),#93,.F.);",
            "#109 = ADVANCED_FACE('',(#110),#93,.T.);",
        );
    let e = read(&inverted);
    assert!(
        matches!(e, Err(StepReadError::InconsistentOrientation { face, area }) if face.id == 17 && area < 0.0),
        "{e:?}"
    );

    let e = read(&edit("#22 = VERTEX_POINT", "#21 = VERTEX_POINT"));
    assert!(
        matches!(e, Err(StepReadError::DuplicateInstance { id: 21, .. })),
        "{e:?}"
    );

    let e = read(&edit("SI_UNIT($,.METRE.)", "SI_UNIT(.BOGUS.,.METRE.)"));
    assert!(matches!(e, Err(StepReadError::Units { .. })), "{e:?}");

    let e = read(
        "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n#1=CARTESIAN_POINT('',(0.,0.,0.));\nENDSEC;\nEND-ISO-10303-21;\n",
    );
    assert!(matches!(e, Err(StepReadError::NoSolids)), "{e:?}");

    let e = read_step_bytes(b"ISO-10303-21;\xff\xfe", &ReadOptions::default());
    assert!(
        matches!(e, Err(StepReadError::NotText { offset: 13 })),
        "{e:?}"
    );

    let e = read(&edit(
        "#10 = ADVANCED_BREP_SHAPE_REPRESENTATION",
        "#10 = MAPPED_ITEM('',#9001,#11);\n#9001 = REPRESENTATION_MAP(#11,#9002);\n#9002 = ADVANCED_BREP_SHAPE_REPRESENTATION",
    ));
    assert!(
        matches!(&e, Err(StepReadError::Unsupported { entity, .. }) if entity == "MAPPED_ITEM"),
        "{e:?}"
    );
}

#[test]
fn odd_strings_are_tolerated() {
    let text = edit(
        "#15 = MANIFOLD_SOLID_BREP('',#16);",
        "#15 = MANIFOLD_SOLID_BREP('\u{1}\u{7f}\u{e9}\\X2\\zz \\X\\ \\S\\\u{e9} ''q'' \\',#16);",
    );
    let import = read(&text).expect("tolerated");
    assert_eq!(import.solids.len(), 1);
}

/// Fixed-seed linear congruential generator.
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        self.0 >> 33
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % (n.max(1) as u64)) as usize
    }
}

#[test]
fn mutation_loop_never_panics() {
    let base = cylinder().as_bytes();
    let mut rng = Lcg(0x5eed_57e9);
    let mut outcomes = [0usize; 2];
    for _ in 0..3000 {
        let mut bytes = base.to_vec();
        for _ in 0..=rng.below(3) {
            let i = rng.below(bytes.len());
            match rng.below(4) {
                0 => bytes[i] ^= 1 << rng.below(8),
                1 => {
                    bytes.remove(i);
                }
                2 => {
                    let len = 1 + rng.below(16);
                    let chunk: Vec<u8> = bytes[i..(i + len).min(bytes.len())].to_vec();
                    let at = rng.below(bytes.len());
                    bytes.splice(at..at, chunk);
                }
                _ => bytes[i] = b"#(),;'.=$*0123456789E-"[rng.below(22)],
            }
        }
        let a = read_step_bytes(&bytes, &ReadOptions::default());
        let b = read_step(&String::from_utf8_lossy(&bytes), &ReadOptions::default());
        outcomes[usize::from(b.is_ok())] += 1;
        if let (Ok(a), Ok(b)) = (a, b) {
            assert_eq!(a, b);
        }
    }
    // Some mutations are harmless (inside names, insignificant digits).
    assert!(outcomes[0] > 0 && outcomes[1] > 0, "{outcomes:?}");
}
