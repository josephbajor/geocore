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
        "DEGENERATE_TOROIDAL_SURFACE('',#32,5.E-02,0.1,.T.)",
    ));
    assert!(
        matches!(&e, Err(StepReadError::Unsupported { entity, at }) if entity == "DEGENERATE_TOROIDAL_SURFACE" && at.id == 31),
        "{e:?}"
    );
    // Refused by name before its parameters are read.
    let e = read(&edit(
        "CYLINDRICAL_SURFACE('',#32,5.E-02)",
        "DEGENERATE_TOROIDAL_SURFACE('',#32,5.E-02)",
    ));
    assert!(
        matches!(&e, Err(StepReadError::Unsupported { entity, at }) if entity == "DEGENERATE_TOROIDAL_SURFACE" && at.id == 31),
        "{e:?}"
    );

    // A vertex loop as the only bound of a plane leaves the face empty.
    let e = read(&edit(
        "#107 = EDGE_LOOP('',(#108));",
        "#107 = VERTEX_LOOP('',#22);",
    ));
    assert!(
        matches!(
            &e,
            Err(StepReadError::Normalize {
                error: NormalizeError::EmptyFace { .. },
                ..
            })
        ),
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

/// `fixture` with one exact substring replaced.
fn edit_in(fixture: &str, from: &str, to: &str) -> String {
    let text = support::fixture(fixture);
    assert_eq!(text.matches(from).count(), 1, "pattern {from:?}");
    text.replace(from, to)
}

#[test]
fn malformed_curved_carriers_yield_specific_errors() {
    let deg = "revolve_profile_mm_deg";
    let cone = "#79 = CONICAL_SURFACE('',#80,40.,18.434948822942513);";
    for bad in ["90.", "0.", "-5.", "1.E300"] {
        let e = read(&edit_in(
            deg,
            cone,
            &format!("#79 = CONICAL_SURFACE('',#80,40.,{bad});"),
        ));
        assert!(
            matches!(&e, Err(StepReadError::InvalidGeometry { at, .. }) if at.id == 79),
            "{bad}: {e:?}"
        );
    }
    let e = read(&edit_in(
        deg,
        cone,
        "#79 = CONICAL_SURFACE('',#80,-1.,18.4);",
    ));
    assert!(
        matches!(&e, Err(StepReadError::InvalidGeometry { at, .. }) if at.id == 79),
        "{e:?}"
    );
    // The same semi-angle read as radians is not a cone angle.
    let e = read(&edit_in(
        deg,
        "PLANE_ANGLE_MEASURE(0.017453292519943295)",
        "PLANE_ANGLE_MEASURE(1.)",
    ));
    assert!(
        matches!(&e, Err(StepReadError::InvalidGeometry { at, .. }) if at.id == 79),
        "{e:?}"
    );
    // An uninterpretable plane-angle unit refuses the cone, not the file.
    let e = read(&edit_in(
        deg,
        "PLANE_ANGLE_MEASURE(0.017453292519943295),#152",
        "PLANE_ANGLE_MEASURE(0.017453292519943295),#79",
    ));
    assert!(
        matches!(&e, Err(StepReadError::Units { at, .. }) if at.id == 79),
        "{e:?}"
    );

    let torus = "#105 = TOROIDAL_SURFACE('',#106,30.,10.);";
    let e = read(&edit_in(
        deg,
        torus,
        "#105 = TOROIDAL_SURFACE('',#106,10.,10.);",
    ));
    assert!(
        matches!(&e, Err(StepReadError::Unsupported { entity, at }) if entity == "TOROIDAL_SURFACE" && at.id == 105),
        "{e:?}"
    );
    let e = read(&edit_in(
        deg,
        torus,
        "#105 = TOROIDAL_SURFACE('',#106,30.,0.);",
    ));
    assert!(
        matches!(&e, Err(StepReadError::InvalidGeometry { at, .. }) if at.id == 105),
        "{e:?}"
    );
    let e = read(&edit_in(
        deg,
        torus,
        "#105 = TOROIDAL_SURFACE('',#106,30.);",
    ));
    assert!(
        matches!(
            &e,
            Err(StepReadError::WrongParameterCount {
                expected: 4,
                found: 3,
                ..
            })
        ),
        "{e:?}"
    );

    let ellipse = "#24 = ELLIPSE('',#25,3.464101615138E-02,3.E-02);";
    for bad in ["0.,3.E-02", "3.464101615138E-02,-3.E-02"] {
        let e = read(&edit_in(
            "cylinder_oblique",
            ellipse,
            &format!("#24 = ELLIPSE('',#25,{bad});"),
        ));
        assert!(
            matches!(&e, Err(StepReadError::InvalidGeometry { at, .. }) if at.id == 24),
            "{bad}: {e:?}"
        );
    }
    // Swapped semi-axes describe the same ellipse.
    let swapped = edit_in(
        "cylinder_oblique",
        ellipse,
        "#24 = ELLIPSE('',#25,3.E-02,3.464101615138E-02);",
    );
    assert!(
        read(&swapped).is_err(),
        "a quarter-turned ellipse leaves the cylinder"
    );
    // The wrong ellipse leaves the plane and the cylinder.
    let e = read(&edit_in(
        "cylinder_oblique",
        ellipse,
        "#24 = ELLIPSE('',#25,3.6E-02,3.E-02);",
    ));
    assert!(
        matches!(
            e,
            Err(StepReadError::VertexOffCurve { .. } | StepReadError::CurveOffSurface { .. })
        ),
        "{e:?}"
    );

    // A vertex loop on a point instead of a vertex.
    let e = read(&edit_in(
        "sphere",
        "#19 = VERTEX_LOOP('',#20);",
        "#19 = VERTEX_LOOP('',#24);",
    ));
    assert!(
        matches!(&e, Err(StepReadError::Unsupported { entity, at }) if entity == "CARTESIAN_POINT" && at.id == 24),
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

/// `count` random byte mutations of `fixture` never panic; `read_step` and
/// `read_step_bytes` agree. Returns `[refused, read]` counts.
fn mutate(fixture: &str, seed: u64, count: usize) -> [usize; 2] {
    let base = support::fixture(fixture).as_bytes();
    let mut rng = Lcg(seed);
    let mut outcomes = [0usize; 2];
    for _ in 0..count {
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
    outcomes
}

#[test]
fn mutation_loop_never_panics() {
    // Some mutations are harmless (inside names, insignificant digits).
    let outcomes = mutate("cylinder", 0x5eed_57e9, 3000);
    assert!(outcomes[0] > 0 && outcomes[1] > 0, "{outcomes:?}");
}

#[test]
fn mutation_loop_on_curved_carriers_never_panics() {
    for (i, name) in [
        "sphere",
        "torus",
        "sphere_cap",
        "cone_full",
        "cylinder_oblique",
        "torus_half_axial",
        "revolve_profile_mm_deg",
    ]
    .into_iter()
    .enumerate()
    {
        let outcomes = mutate(name, 0x00c0_ffee + i as u64, 600);
        assert!(outcomes[0] > 0, "{name}: {outcomes:?}");
    }
}
