//! Seeded sweeps: topology against elementary counting rules, tangent
//! configurations under many placements, and general pairs seen from both
//! fibrations.

use super::catalogue::{catalogue, check_kinds, samples, sing_of};
use super::support::*;
use crate::brep::BrepSurface;
use crate::ssi::{Component, HostChoice, components, components_with};

const Z: [f64; 3] = [0.0, 0.0, 1.0];
const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const O: [f64; 3] = [0.0, 0.0, 0.0];

#[test]
fn counts_follow_the_elementary_rules() {
    // A circle/segment argument in the plane of the common perpendicular:
    // round sections of radii r and s at axis (centre) distance d. If one
    // lies inside the other, the inner one pierces it on both sides; if
    // they cross, one loop; if apart, none. Exception: a sphere strictly
    // inside a cylinder does not meet it.
    let mut g = Lcg(0xc0de);
    let mut seen = [0usize; 3];
    for _ in 0..150 {
        let m = g.rigid();
        let (r, s, d) = (g.range(0.3, 1.5), g.range(0.3, 1.5), g.range(0.0, 2.5));
        let rule = if d > r + s {
            0
        } else if d + r < s || d + s < r {
            2
        } else {
            1
        };
        let hole = cyl(&m, fr([d, 0.0, 0.0], Z, X), r);
        let sec = components(&hole, &cyl(&m, fr(O, Y, X), s)).unwrap();
        assert_eq!(sec.components.len(), rule, "cyl/cyl {r} {s} {d}");
        assert!(sec.is_transversal());
        seen[rule] += 1;
        let ball = if d + s < r { 0 } else { rule };
        let sec = components(&hole, &sphere(&m, O, s)).unwrap();
        assert_eq!(sec.components.len(), ball, "cyl/sphere {r} {s} {d}");
        // Plane parallel to a torus axis at distance e: |e| < R − r two
        // ovals, < R + r one, else none.
        let (big, small, e) = (g.range(1.0, 2.0), g.range(0.2, 0.8), g.range(0.01, 3.0));
        let want = if e < big - small {
            2
        } else {
            usize::from(e < big + small)
        };
        let wall = plane(&m, fr([0.0, e, 0.0], Y, X));
        let sec = components(&wall, &torus(&m, fr(O, Z, X), big, small)).unwrap();
        assert_eq!(sec.components.len(), want, "plane/torus {big} {small} {e}");
    }
    assert!(seen.iter().all(|&k| k > 5), "{seen:?}");
}

#[test]
fn singular_and_degenerate_entries_survive_many_placements() {
    let mut g = Lcg(0x51f0);
    for e in catalogue() {
        let conics = !e.kinds.iter().all(|k| format!("{k:?}") == "Closed");
        if e.sing == (0, 0, 0) && !conics {
            continue;
        }
        for i in 0..20 {
            let (a, b) = (e.make)(&g.rigid());
            let sec = components(&a, &b).unwrap_or_else(|x| panic!("{} #{i}: {x}", e.name));
            check_kinds(e.name, &sec, &e.kinds);
            assert_eq!(sing_of(&sec), e.sing, "{} #{i}: {:?}", e.name, sec.singular);
        }
    }
}

#[test]
fn general_pairs_agree_between_fibrations() {
    let mut g = Lcg(0x6e6e);
    let (mut both, mut open) = (0, 0);
    for i in 0..150 {
        let mut pick = |k: u32| -> BrepSurface {
            let m = g.rigid();
            match k {
                0 => cyl(&m, fr(O, Z, X), g.range(0.5, 2.0)),
                _ => cone(&m, fr(O, Z, X), g.range(0.5, 2.0), g.range(0.2, 1.1)),
            }
        };
        let (a, b) = (pick(i % 2), pick(u32::from(i % 3 == 0)));
        let runs = [HostChoice::First, HostChoice::Second].map(|h| components_with(&a, &b, h));
        for r in &runs {
            match r {
                Ok(sec) => {
                    for c in &sec.components {
                        let Component::Curve(c) = c else { continue };
                        let prep = c.prepare();
                        for t in samples(c, 40) {
                            let p = prep.eval(t);
                            let tol = 1e-13 * (10.0 + p.norm());
                            let r = residual(&a, p).abs().max(residual(&b, p).abs());
                            assert!(r <= tol, "#{i}: residual {r:e} at {p:?}");
                        }
                    }
                }
                Err(e) => println!("#{i} refused: {e}"),
            }
        }
        if let [Ok(x), Ok(y)] = &runs {
            let shape = |s: &crate::ssi::Section| {
                let closed = |c: &&Component| match c {
                    Component::Curve(c) => c.is_closed(),
                    Component::Line(_) => false,
                    _ => true,
                };
                let n = s.components.iter().filter(closed).count();
                (n, s.components.len() - n)
            };
            assert_eq!(shape(x), shape(y), "#{i}: fibrations disagree");
            both += 1;
            open += usize::from(shape(x).1 > 0);
        }
    }
    println!("general pairs: {both}/150 decided by both fibrations, {open} with open components");
    // Random placements are nowhere near tangent: none may be refused.
    assert_eq!(both, 150);
    assert!(open >= 10, "{open}");
}
