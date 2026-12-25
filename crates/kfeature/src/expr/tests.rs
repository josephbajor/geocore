use super::*;

fn scope() -> Scope {
    let mut scope = Scope::new();
    scope.set("a", 3.0);
    scope.set("b", 4.0);
    scope.set("L_1", 0.5);
    scope.mark_broken("bad");
    scope
}

#[test]
fn evaluation_table() {
    let pi = core::f64::consts::PI;
    let cases: &[(&str, f64)] = &[
        ("1", 1.0),
        ("1.5", 1.5),
        (".25", 0.25),
        ("2.", 2.0),
        ("1e3", 1000.0),
        ("1.5E-2", 0.015),
        ("2e+1", 20.0),
        ("1 + 2 * 3", 7.0),
        ("(1 + 2) * 3", 9.0),
        ("10 - 4 - 3", 3.0),
        ("12 / 3 / 2", 2.0),
        ("2 ^ 3 ^ 2", 512.0),
        ("-2 ^ 2", -4.0),
        ("(-2) ^ 2", 4.0),
        ("2 ^ 0", 1.0),
        ("-a * b", -12.0),
        ("--a", 3.0),
        ("+a", 3.0),
        ("a * -b", -12.0),
        ("sqrt(a*a + b*b)", 5.0),
        ("abs(-7)", 7.0),
        ("min(a, b, 1)", 1.0),
        ("max(a, b)", 4.0),
        ("max(2)", 2.0),
        ("floor(-1.5)", -2.0),
        ("ceil(1.2)", 2.0),
        ("round(2.5)", 3.0),
        ("round(-2.5)", -3.0),
        ("pi", pi),
        ("sin(0)", 0.0),
        ("cos(0)", 1.0),
        ("atan(1) * 4", pi),
        ("atan2(1, 0)", pi / 2.0),
        ("atan2(0, -1)", pi),
        ("25 mm", 0.025),
        ("25mm", 0.025),
        ("2.5 cm", 0.025),
        ("3 m", 3.0),
        ("1 in", 0.0254),
        ("10 in", 0.254),
        ("180 deg", pi),
        ("90 deg", pi / 2.0),
        ("2 rad", 2.0),
        ("L_1 * 2", 1.0),
        ("10 mm + L_1", 0.51),
        ("2 * 3 mm", 0.006),
    ];
    for &(source, expected) in cases {
        let expr = Expr::parse(source).unwrap_or_else(|e| panic!("{source}: {e}"));
        let value = expr
            .eval(&scope())
            .unwrap_or_else(|e| panic!("{source}: {e}"));
        assert_eq!(value, expected, "{source}");
        assert_eq!(expr.source(), source);
    }
}

#[test]
fn trig_identities_hold_closely() {
    let expr = Expr::parse("sin(0.7)^2 + cos(0.7)^2").unwrap();
    assert!((expr.eval(&Scope::new()).unwrap() - 1.0).abs() < 1e-15);
    let tan = Expr::parse("tan(pi / 4)").unwrap();
    assert!((tan.eval(&Scope::new()).unwrap() - 1.0).abs() < 1e-15);
}

#[test]
fn syntax_error_table() {
    use ExprErrorKind as K;
    let cases: Vec<(&str, ExprErrorKind, usize)> = vec![
        ("", K::Empty, 1),
        ("   ", K::Empty, 1),
        ("1 +", K::UnexpectedEnd, 4),
        ("(1 + 2", K::UnexpectedEnd, 7),
        ("1 2", K::TrailingInput("2".into()), 3),
        ("1 $ 2", K::UnexpectedChar('$'), 3),
        ("foo(1)", K::UnknownFunction("foo".into()), 1),
        (
            "sqrt(1, 2)",
            K::Arity {
                func: Func::Sqrt,
                found: 2,
            },
            1,
        ),
        (
            "atan2(1)",
            K::Arity {
                func: Func::Atan2,
                found: 1,
            },
            1,
        ),
        ("1e999", K::InvalidNumber("1e999".into()), 1),
        (".", K::InvalidNumber(".".into()), 1),
        ("2 * mm", K::ReservedName("mm".into()), 5),
        ("sqrt + 1", K::ReservedName("sqrt".into()), 1),
        ("* 2", K::UnexpectedToken("*".into()), 1),
        ("()", K::UnexpectedToken(")".into()), 2),
        ("x mm", K::TrailingInput("mm".into()), 3),
    ];
    for (source, kind, column) in cases {
        let error = Expr::parse(source).expect_err(source);
        assert_eq!(error, ExprError { kind, column }, "{source}");
    }
}

#[test]
fn nesting_and_length_limits_are_typed() {
    let deep = format!("{}1{}", "(".repeat(500), ")".repeat(500));
    assert_eq!(Expr::parse(&deep).unwrap_err().kind, ExprErrorKind::TooDeep);
    let minus = format!("{}1", "-".repeat(500));
    assert_eq!(
        Expr::parse(&minus).unwrap_err().kind,
        ExprErrorKind::TooDeep
    );
    let long = "1+".repeat(3000) + "1";
    assert_eq!(Expr::parse(&long).unwrap_err().kind, ExprErrorKind::TooLong);
}

#[test]
fn evaluation_error_table() {
    let cases: Vec<(&str, EvalError)> = vec![
        ("zzz + 1", EvalError::UnknownName("zzz".into())),
        ("bad * 2", EvalError::BrokenParameter("bad".into())),
        ("1 / 0", EvalError::DivisionByZero),
        ("1 / (a - 3)", EvalError::DivisionByZero),
        (
            "sqrt(-1)",
            EvalError::Domain {
                func: Func::Sqrt,
                argument: -1.0,
            },
        ),
        ("2 ^ 0.5", EvalError::InvalidExponent(0.5)),
        ("2 ^ -1", EvalError::InvalidExponent(-1.0)),
        ("2 ^ 2000", EvalError::InvalidExponent(2000.0)),
        ("10 ^ 400", EvalError::NonFinite),
        ("1e308 * 10", EvalError::NonFinite),
    ];
    for (source, expected) in cases {
        let expr = Expr::parse(source).unwrap();
        assert_eq!(expr.eval(&scope()), Err(expected), "{source}");
    }
}

#[test]
fn references_and_rename_preserve_source() {
    let expr = Expr::parse("a*2 + max(a, b) - sqrt(aa)").unwrap();
    let refs: Vec<String> = expr.references().into_iter().collect();
    assert_eq!(refs, ["a", "aa", "b"]);
    let renamed = expr.rename("a", "width").unwrap();
    assert_eq!(renamed.source(), "width*2 + max(width, b) - sqrt(aa)");
    assert!(!renamed.references_name("a"));
    assert!(renamed.references_name("aa"));
}

#[test]
fn number_constructor_round_trips() {
    for value in [0.1, -2.5, 1e-7, 123456789.125, 6.02214076e23, -0.0] {
        let expr = Expr::number(value);
        let reparsed = Expr::parse(expr.source()).unwrap();
        assert_eq!(
            reparsed.eval(&Scope::new()).unwrap().to_bits(),
            value.to_bits()
        );
    }
    assert_eq!(
        Expr::number(f64::NAN).eval(&Scope::new()),
        Err(EvalError::DivisionByZero)
    );
}

#[test]
fn identifier_rules() {
    assert!(is_valid_identifier("width_2"));
    assert!(is_valid_identifier("_x"));
    assert!(!is_valid_identifier("2x"));
    assert!(!is_valid_identifier("mm"));
    assert!(!is_valid_identifier("pi"));
    assert!(!is_valid_identifier("sin"));
    assert!(!is_valid_identifier("a-b"));
    assert!(!is_valid_identifier(""));
}
