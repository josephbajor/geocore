use super::fixtures::*;
use crate::boolean::BoolOp::*;
use crate::boolean::validate::validate;
use crate::measure;

#[test]
fn fixtures_are_valid_with_closed_form_measures() {
    let p = plate();
    validate(&p).unwrap();
    assert!((vol(&p) - 160.0).abs() < 1e-9);
    assert!((area(&p) - (2.0 * 80.0 + 2.0 * 20.0 + 2.0 * 16.0)).abs() < 1e-9);
    let c = cyl(1.0, 2.0, 3.0, 1.5, 2.0);
    validate(&c).unwrap();
    let pi = core::f64::consts::PI;
    assert!((vol(&c) - pi * 2.25 * 2.0).abs() < 1e-9);
    let mp = measure::mass_properties(&c).unwrap();
    assert!(
        (mp.centroid - v3(1.0, 2.0, 4.0)).norm() < 1e-9,
        "{:?}",
        mp.centroid
    );
    let mp = measure::mass_properties(&p).unwrap();
    assert!((mp.centroid - v3(5.0, 4.0, 1.0)).norm() < 1e-9);
}

#[test]
fn smoke_overlapping_blocks() {
    let a = bx(0.0, 0.0, 0.0, 2.0, 2.0, 2.0);
    let b = bx(1.0, 1.0, 1.0, 3.0, 3.0, 3.0);
    let u = run(&a, &b, Unite).unwrap();
    assert!((vol(&u) - 15.0).abs() < 1e-9, "{}", vol(&u));
    let s = run(&a, &b, Subtract).unwrap();
    assert!((vol(&s) - 7.0).abs() < 1e-9);
    let i = run(&a, &b, Intersect).unwrap();
    assert!((vol(&i) - 1.0).abs() < 1e-9);
    assert_eq!(i.faces.len(), 6);
    assert_eq!(u.faces.len(), 12);
}

#[test]
fn smoke_plate_hole() {
    let r = run(&plate(), &cyl(5.0, 4.0, -1.0, 1.0, 4.0), Subtract).unwrap();
    let pi = core::f64::consts::PI;
    assert!((vol(&r) - (160.0 - 2.0 * pi)).abs() < 1e-9, "{}", vol(&r));
    assert_eq!(r.faces.len(), 7);
}
