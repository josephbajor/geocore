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
pub(super) struct Lcg(pub u64);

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

/// One structured mutation of a Part 21 text: truncation, token swaps,
/// number rewrites (huge, overflowing, negative, zero), entity deletion,
/// dangling and enormous references, and huge repeated aggregates.
pub(super) fn structured(text: &str, rng: &mut Lcg) -> String {
    let lines: Vec<&str> = text.lines().collect();
    let pick = |rng: &mut Lcg| rng.below(lines.len());
    match rng.below(8) {
        0 => text[..text.floor_char_boundary(rng.below(text.len()))].to_owned(),
        1 => {
            // Swap two tokens (split at separators) of one instance.
            let i = pick(rng);
            let mut tokens: Vec<&str> = lines[i].split_inclusive([',', '(', ')']).collect();
            if tokens.len() > 1 {
                let (a, b) = (rng.below(tokens.len()), rng.below(tokens.len()));
                tokens.swap(a, b);
            }
            let mut out: Vec<String> = lines.iter().map(|l| (*l).to_owned()).collect();
            out[i] = tokens.concat();
            out.join("\n")
        }
        2 => {
            const NUMBERS: [&str; 8] = [
                "1.E308",
                "-1.E308",
                "1.E999",
                "0.",
                "-0.",
                "-1.",
                "1.E-320",
                "123456789012.",
            ];
            let i = pick(rng);
            let line = lines[i];
            let digits: Vec<usize> = line
                .match_indices(|c: char| c.is_ascii_digit())
                .map(|(k, _)| k)
                .collect();
            if digits.is_empty() {
                return text.to_owned();
            }
            let at = digits[rng.below(digits.len())];
            let end = line[at..]
                .find(|c: char| !(c.is_ascii_digit() || matches!(c, '.' | 'E' | '-')))
                .map_or(line.len(), |e| at + e);
            let new = format!(
                "{}{}{}",
                &line[..at],
                NUMBERS[rng.below(NUMBERS.len())],
                &line[end..]
            );
            text.replacen(line, &new, 1)
        }
        3 => {
            let i = pick(rng);
            text.replacen(lines[i], "", 1)
        }
        4 => {
            // A dangling, an enormous, or an overflowing reference.
            let i = pick(rng);
            let Some(k) = lines[i].rfind('#') else {
                return text.to_owned();
            };
            let target = [
                "#987654321",
                "#18446744073709551615",
                "#99999999999999999999999",
            ][rng.below(3)];
            let end = lines[i][k + 1..]
                .find(|c: char| !c.is_ascii_digit())
                .map_or(lines[i].len(), |e| k + 1 + e);
            let new = format!("{}{}{}", &lines[i][..k], target, &lines[i][end..]);
            text.replacen(lines[i], &new, 1)
        }
        5 => {
            // One reference repeated many times in its aggregate.
            let i = pick(rng);
            let Some(k) = lines[i].find(",#") else {
                return text.to_owned();
            };
            let rest = &lines[i][k + 1..];
            let end = rest[1..]
                .find(|c: char| !c.is_ascii_digit())
                .map_or(rest.len(), |e| e + 1);
            let r = &rest[..end];
            let repeated = vec![r; 2000 + rng.below(20_000)].join(",");
            let new = format!("{},{}{}", &lines[i][..k], repeated, &rest[end..]);
            text.replacen(lines[i], &new, 1)
        }
        6 => {
            // A very long numeric aggregate in some instance.
            let i = pick(rng);
            let Some(k) = lines[i].find("((") else {
                return text.to_owned();
            };
            let long = vec!["0."; 100_000].join(",");
            let new = format!("{}(({},{}", &lines[i][..k], long, &lines[i][k + 2..]);
            text.replacen(lines[i], &new, 1)
        }
        _ => {
            // Two random lines exchanged.
            let (a, b) = (pick(rng), pick(rng));
            let mut out: Vec<&str> = lines.clone();
            out.swap(a, b);
            out.join("\n")
        }
    }
}

/// Structured mutations of plane, curved, cavity and multi-solid fixtures
/// yield typed results: never a panic, and both entry points agree.
#[test]
fn structured_mutations_yield_typed_results() {
    let fixtures = [
        support::fixture("box"),
        support::fixture("torus"),
        support::fixture("revolve_profile"),
        super::import::file("box_sphere_cavity"),
        super::import::file("three_solids"),
        super::import::file("cylinder_rims"),
        super::import::file("cross_blind"),
        super::import::file("cone_parallel"),
    ];
    let mut rng = Lcg(0x0bad_5eed);
    let mut outcomes = [0usize; 2];
    for (k, text) in fixtures.iter().enumerate() {
        for _ in 0..[60, 60, 60, 60, 40, 60, 60, 60][k] {
            let mutated = structured(text, &mut rng);
            let a = read(&mutated);
            let b = read_step_bytes(mutated.as_bytes(), &ReadOptions::default());
            assert_eq!(a, b);
            outcomes[usize::from(a.is_ok())] += 1;
        }
    }
    assert!(outcomes[0] > 0 && outcomes[1] > 0, "{outcomes:?}");
}

/// `text` with the `B_SPLINE_CURVE_WITH_KNOTS` instance `#id` changed by
/// `edit` (body on one line).
fn with_spline(text: &str, id: u64, edit: impl Fn(&str) -> String) -> String {
    let start = text.find(&format!("\n#{id} = B_SPLINE")).expect("spline") + 1;
    let end = start + text[start..].find(";\n").expect("end");
    let body = text[start..end].replace("\n    ", "");
    let new = edit(&body);
    assert_ne!(new, body);
    format!("{}{new}{}", &text[..start], &text[end..])
}

/// `text` with the point `#id` moved by `by` along every coordinate axis.
fn with_point(text: &str, id: u64, by: f64) -> String {
    let start = text
        .find(&format!("\n#{id} = CARTESIAN_POINT"))
        .expect("point")
        + 1;
    let end = start + text[start..].find(";\n").expect("end");
    let at: Vec<f64> = text[start..end]
        .split(['(', ')', ','])
        .filter_map(|w| w.trim().parse().ok())
        .collect();
    let new = format!(
        "#{id} = CARTESIAN_POINT('',({:?},{:?},{:?}))",
        at[0] + by,
        at[1] + by,
        at[2] + by
    );
    format!("{}{new}{}", &text[..start], &text[end..])
}

/// Damage to the B-spline of an edge between two analytic faces: refused by
/// type, naming the curve or the edge.
#[test]
fn damaged_section_curves_are_refused_by_type() {
    use kmodel::ssi::recover::RecoverError;
    // `#42`: degree 6, 27 control points `#43`..`#69`, in millimetres.
    let text = super::import::file("cross_centred");
    let head = "B_SPLINE_CURVE_WITH_KNOTS('',6,(";
    let knots = "(7,5,5,5,5,7)";
    let off = |e: &StepReadError| {
        matches!(
            e,
            StepReadError::EdgeCurve {
                error: RecoverError::OffIntersection { .. }
                    | RecoverError::EndOffCurve { .. }
                    | RecoverError::Extent(_)
                    | RecoverError::Undecided(_),
                ..
            }
        )
    };
    // Control points off the surfaces, from hardly to grossly.
    for (id, by) in [
        (43, 1.0),
        (50, 1e-2),
        (55, 1e-3),
        (56, -30.0),
        (60, 1e9),
        (69, 0.1),
    ] {
        let e = read(&with_point(text, id, by)).expect_err("off the surfaces");
        assert!(off(&e), "#{id} by {by}: {e:?}");
    }
    let invalid = |e: &StepReadError| {
        matches!(
            e,
            StepReadError::InvalidGeometry { .. } | StepReadError::WrongParameterType { .. }
        )
    };
    for (from, to) in [
        // Knots out of order, repeated, not finite in effect.
        ("(0.,0.326", "(0.6,0.326"),
        ("(0.,0.326389225135,", "(0.,0.,"),
        ("0.773628225999,1.)", "0.773628225999,0.5)"),
        // Counts and degrees that disagree.
        (knots, "(7,5,5,5,5,6)"),
        (knots, "(7,5,5,5,5)"),
        (knots, "(7,5,5,0,10,7)"),
        (knots, "(7,5,5,-5,15,7)"),
        (knots, "(4294967303,5,5,5,5,7)"),
        (head, "B_SPLINE_CURVE_WITH_KNOTS('',5,("),
        (head, "B_SPLINE_CURVE_WITH_KNOTS('',0,("),
        (head, "B_SPLINE_CURVE_WITH_KNOTS('',-6,("),
        (head, "B_SPLINE_CURVE_WITH_KNOTS('',26,("),
        (head, "B_SPLINE_CURVE_WITH_KNOTS('',6.,("),
        (head, "B_SPLINE_CURVE_WITH_KNOTS('',6,(#43,"),
    ] {
        let e = read(&with_spline(text, 42, |b| b.replacen(from, to, 1))).expect_err("damaged");
        assert!(invalid(&e), "{from} -> {to}: {e:?}");
    }
    // Consistent, but another curve.
    for (from, to) in [
        ("0.326389225135", "0.35"),
        ("#50,#51", "#51,#50"),
        ("(#43,#44", "(#69,#44"),
    ] {
        let e = read(&with_spline(text, 42, |b| b.replacen(from, to, 1))).expect_err("moved");
        assert!(off(&e), "{from} -> {to}: {e:?}");
    }
    // The curve of the other hole: a component, but not through this edge's
    // vertices; and one that crosses over to it halfway.
    let mirrored = |ids: core::ops::Range<u64>| {
        ids.fold(text.to_owned(), |t, id| {
            let start = t
                .find(&format!("\n#{id} = CARTESIAN_POINT('',("))
                .expect("p");
            let at = start + t[start..].find(",(").expect("x") + 2;
            let (sign, rest) = match t[at..].strip_prefix('-') {
                Some(rest) => ("", rest),
                None => ("-", &t[at..]),
            };
            format!("{}{sign}{rest}", &t[..at])
        })
    };
    for ids in [43..70, 56..70] {
        let e = read(&mirrored(ids)).expect_err("another component");
        assert!(off(&e), "{e:?}");
    }
    // The cutting plane moved away from the torus: nothing to follow.
    let text = super::import::file("torus_sliced");
    let away = with_plane_moved(text, 200.0);
    assert!(off(&read(&away).expect_err("surfaces apart")));
}

/// `torus_sliced` with its cutting plane moved by `by` along every axis.
fn with_plane_moved(text: &str, by: f64) -> String {
    let reference = |line: &str| -> u64 {
        let at = line.rfind("('',#").expect("reference") + 5;
        let end = at + line[at..].find([',', ')']).expect("end");
        line[at..end].parse().expect("id")
    };
    let mut out = text.to_owned();
    for plane in text.lines().filter(|l| l.contains(" = PLANE(")) {
        let head = format!("\n#{} = ", reference(plane));
        let at = text.find(&head).expect("placement") + 1;
        let place = text[at..].lines().next().expect("line");
        out = with_point(&out, reference(place), by);
    }
    out
}

#[test]
fn control_points_are_read_within_a_budget() {
    // Every B-spline of the file is one edge's.
    let text = super::import::file("cross_centred");
    let with = |points: usize| ReadOptions {
        max_curve_points: points,
        ..ReadOptions::default()
    };
    let need: usize = text
        .split(";\n")
        .filter_map(|i| i.split_once("B_SPLINE_CURVE_WITH_KNOTS("))
        .map(|(_, body)| body.matches('#').count())
        .sum();
    assert!(need > 100 && read_step(text, &with(need)).is_ok());
    assert_eq!(
        read_step(text, &with(need - 1)),
        Err(StepReadError::LimitExceeded {
            what: "control points of approximate edge curves",
            limit: need - 1
        })
    );
}

#[test]
fn the_reader_budget_is_enforced_exactly() {
    // A box costs 6 faces + 6 bounds + 24 edge uses = 36 topological reads.
    let box_ = support::fixture("box");
    let with = |reads: usize| ReadOptions {
        max_topology_reads: reads,
        ..ReadOptions::default()
    };
    assert!(read_step(box_, &with(36)).is_ok());
    assert_eq!(
        read_step(box_, &with(35)),
        Err(StepReadError::LimitExceeded {
            what: "topological instance reads",
            limit: 35
        })
    );
    // Many solids sharing one shell spend the budget once per solid.
    let mut shared = String::new();
    for i in 0..50 {
        shared.push_str(&format!(
            "#{} = MANIFOLD_SOLID_BREP('',#16);\n",
            900_000 + i
        ));
    }
    let text = box_.replacen("ENDSEC;\nEND-ISO", &format!("{shared}ENDSEC;\nEND-ISO"), 1);
    assert_eq!(
        read_step(&text, &with(36 * 51)).map(|i| i.solids.len()),
        Ok(51)
    );
    assert!(matches!(
        read_step(&text, &with(36 * 51 - 1)),
        Err(StepReadError::LimitExceeded { limit, .. }) if limit == 36 * 51 - 1
    ));
    // One face listed 100 000 times in its shell: refused, within budget.
    let refs = vec!["#17"; 100_000].join(",");
    let dup = box_.replacen(
        "#16 = CLOSED_SHELL('',(#17,",
        &format!("#16 = CLOSED_SHELL('',({refs},#17,"),
        1,
    );
    assert!(matches!(
        read(&dup),
        Err(StepReadError::Normalize {
            error: NormalizeError::UseCount { .. },
            ..
        })
    ));
    assert!(matches!(
        read_step(&dup, &with(10_000)),
        Err(StepReadError::LimitExceeded { .. })
    ));
    // A placed-solid count over `max_solids` is refused before any copy.
    let few = ReadOptions {
        max_solids: 10,
        ..ReadOptions::default()
    };
    assert_eq!(
        read_step(&text, &few),
        Err(StepReadError::LimitExceeded {
            what: "placed solids",
            limit: 10
        })
    );
}

#[test]
fn many_placements_and_relationships_stay_linear() {
    // 1000 identity placements of the box among 20 000 unrelated
    // transformation relationships: each placement walk visits only the
    // relationships of its own representation.
    let mut extra = String::from("#800000 = ITEM_DEFINED_TRANSFORMATION('','',#11,#11);\n");
    for i in 0..1000 {
        let (rep, rel) = (800_001 + 2 * i, 800_002 + 2 * i);
        extra.push_str(&format!(
            "#{rep} = SHAPE_REPRESENTATION('',(#11),#165);\n#{rel} = ( REPRESENTATION_RELATIONSHIP('','',#10,#{rep}) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#800000) SHAPE_REPRESENTATION_RELATIONSHIP() );\n"
        ));
    }
    for i in 0..10_000 {
        let (a, b, rel) = (850_000 + 3 * i, 850_001 + 3 * i, 850_002 + 3 * i);
        extra.push_str(&format!(
            "#{a} = SHAPE_REPRESENTATION('',(#11),#165);\n#{b} = SHAPE_REPRESENTATION('',(#11),#165);\n#{rel} = ( REPRESENTATION_RELATIONSHIP('','',#{a},#{b}) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#800000) SHAPE_REPRESENTATION_RELATIONSHIP() );\n"
        ));
    }
    let text = support::fixture("box").replacen(
        "ENDSEC;\nEND-ISO",
        &format!("{extra}ENDSEC;\nEND-ISO"),
        1,
    );
    let import = read(&text).expect("read");
    assert_eq!(import.solids.len(), 1000);
    assert!(import.notes.iter().any(|n| matches!(
        n,
        crate::StepNote::Instanced {
            placements: 1000,
            ..
        }
    )));
    // Huge aggregates and instance names parse without trouble.
    let long = vec!["0."; 1_000_000].join(",");
    let text = support::fixture("box").replacen(
        "ENDSEC;\nEND-ISO",
        &format!("#18446744073709551615 = NOTE(({long}));\nENDSEC;\nEND-ISO"),
        1,
    );
    assert_eq!(read(&text).map(|i| i.solids.len()), Ok(1));
    let text = support::fixture("box").replacen("#17,", "#99999999999999999999999,", 1);
    let e = read(&text);
    assert!(
        matches!(e, Err(StepReadError::NumberOutOfRange { .. })),
        "{e:?}"
    );
}

#[test]
fn shells_in_several_pieces_are_refused() {
    // One whole-sphere face listed twice: no edge betrays the repetition,
    // and reading it would count the ball twice.
    let sphere = support::fixture("sphere");
    let at = sphere.find("CLOSED_SHELL('',(").expect("shell") + "CLOSED_SHELL('',(".len();
    let end = at + sphere[at..].find(')').expect("end");
    let face = &sphere[at..end];
    let twice = format!("{}{face},{face}{}", &sphere[..at], &sphere[end..]);
    let e = read(&twice);
    assert!(
        matches!(&e, Err(StepReadError::DisconnectedShell { pieces: 2, .. })),
        "{e:?}"
    );
    // Two separate closed boundaries in one shell.
    let two = support::fixture("two_solids");
    let shells: Vec<(usize, usize)> = two
        .match_indices("CLOSED_SHELL('',(")
        .map(|(i, head)| {
            let at = i + head.len();
            (at, at + two[at..].find(')').expect("end"))
        })
        .collect();
    let [(a0, a1), (b0, b1)] = shells[..] else {
        panic!("{shells:?}");
    };
    let joined = format!(
        "{}{},{}{}",
        &two[..a0],
        &two[a0..a1],
        &two[b0..b1],
        &two[a1..]
    );
    let e = read(&joined);
    assert!(
        matches!(&e, Err(StepReadError::DisconnectedShell { pieces: 2, .. })),
        "{e:?}"
    );
}
