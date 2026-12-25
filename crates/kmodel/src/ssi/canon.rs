//! Canonical form and certified comparison of intersection curves.
//!
//! The canonical form of a component is the one [`super::components`]
//! returns for its two surfaces in canonical order: the canonical host
//! (independent of operand order), oriented along `n_host × n_cutter`,
//! with the parameter origin of the canonical host frame (`u = 0` toward
//! the cutter for winding curves, `θ = 0` at the loop's mid angle). Two
//! values built from the same surfaces — operands swapped, either surface
//! as host, either orientation, shifted origin — have identical canonical
//! forms; values built from tolerantly equal surfaces compare
//! [`Relation::Same`] under [`compare`].

use kgeom::vec::Vec3;

use super::curve::{Domain, SsiCurve};
use super::fiber::Quad;
use super::query::{contains, param_of};
use super::{Component, HostChoice, SsiError, components_with};
use crate::numeric::{EPS_OFF, EPS_ON, Mag};

/// Relation of two curves as point sets.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Relation {
    /// The same component; `reversed` when the orientations disagree.
    Same {
        /// Opposite orientation.
        reversed: bool,
    },
    /// Different point sets.
    Different,
    /// Not decidable within the guard band.
    Ambiguous,
}

/// The canonical form of the component (possibly reduced to a conic class
/// when the canonical construction certifies it planar).
pub fn canonical(c: &SsiCurve) -> Result<Component, SsiError> {
    let (h, k) = (c.host, c.cutter);
    let (x, y) = if super::auto_host(&Quad::of(&h), &Quad::of(&k))? {
        (h, k)
    } else {
        (k, h)
    };
    let sec = components_with(&x, &y, HostChoice::Auto)?;
    let anchor = c.eval(anchor_t(c));
    for comp in sec.components {
        match comp {
            Component::Curve(cc) => {
                if param_of(&cc, anchor).is_ok() {
                    return Ok(Component::Curve(cc));
                }
            }
            other => {
                if conic_contains(&other, anchor) {
                    return Ok(other);
                }
            }
        }
    }
    Err(SsiError::Ambiguous {
        what: "component not found in its canonical construction",
        near: Some(anchor),
    })
}

/// A parameter well inside the curve and away from its self-crossings: of
/// a few spread samples, the one where the two surfaces are most
/// transversal (at a node they are tangent).
fn anchor_t(c: &SsiCurve) -> f64 {
    let (lo, hi) = match c.domain {
        Domain::Periodic { period } => (0.0, period),
        Domain::Open { lo, hi } => (lo, hi),
    };
    let (h, k) = (Quad::of(&c.host), Quad::of(&c.cutter));
    let prep = c.prepare();
    let mut best = (0.5 * (lo + hi), -1.0);
    for i in 1..8 {
        let t = lo + (hi - lo) * (0.12 * f64::from(i) + 0.013);
        let p = prep.eval(t).to_array();
        let s = match (h.normal(p), k.normal(p)) {
            (Some(a), Some(b)) => a.cross(b).norm(),
            _ => 0.0,
        };
        if s > best.1 {
            best = (t, s);
        }
    }
    best.0
}

fn conic_contains(c: &Component, p: Vec3) -> bool {
    match c {
        Component::Line(l) => {
            let y = p - l.origin();
            (y - l.dir() * y.dot(l.dir())).norm() <= EPS_OFF
        }
        Component::Circle(k) => {
            let l = k.frame().to_local(p);
            ((l.x * l.x + l.y * l.y).sqrt() - k.radius()).abs() <= EPS_OFF && l.z.abs() <= EPS_OFF
        }
        Component::Ellipse(e) => {
            let l = e.frame().to_local(p);
            let (a, b) = (e.major_radius(), e.minor_radius());
            l.z.abs() <= EPS_OFF
                && ((l.x / a).powi(2) + (l.y / b).powi(2) - 1.0).abs() * b <= EPS_OFF
        }
        Component::Curve(_) => false,
    }
}

/// Certified tolerant equality of two surfaces as point sets.
pub fn same_surface(a: &Quad, b: &Quad, ell: f64) -> Mag {
    let v = |x: [f64; 3]| Vec3::new(x[0], x[1], x[2]);
    let err = 64.0 * f64::EPSILON * (1.0 + ell);
    let tri = |dev: f64| {
        if dev + err <= EPS_ON {
            Mag::On
        } else if dev - err > EPS_OFF {
            Mag::Off
        } else {
            Mag::Ambiguous
        }
    };
    let all = |ms: &[Mag]| {
        if ms.contains(&Mag::Off) {
            Mag::Off
        } else if ms.iter().all(|m| *m == Mag::On) {
            Mag::On
        } else {
            Mag::Ambiguous
        }
    };
    let axis_dist = |p: Vec3, o: Vec3, w: Vec3| {
        let y = p - o;
        (y - w * y.dot(w)).norm()
    };
    match (*a, *b) {
        (Quad::Plane { o: o1, n: n1 }, Quad::Plane { o: o2, n: n2 }) => all(&[
            tri(v(n1).cross(v(n2)).norm() * ell),
            tri((v(o2) - v(o1)).dot(v(n1)).abs()),
        ]),
        (
            Quad::Cyl {
                o: o1,
                w: w1,
                r: r1,
            },
            Quad::Cyl {
                o: o2,
                w: w2,
                r: r2,
            },
        ) => all(&[
            tri(v(w1).cross(v(w2)).norm() * ell),
            tri(axis_dist(v(o2), v(o1), v(w1))),
            tri((r1 - r2).abs()),
        ]),
        (
            Quad::Cone {
                k: k1,
                w: w1,
                sb: s1,
                ..
            },
            Quad::Cone {
                k: k2,
                w: w2,
                sb: s2,
                ..
            },
        ) => all(&[
            tri(v(w1).cross(v(w2)).norm() * ell),
            tri((v(k2) - v(k1)).norm()),
            tri((s1 - s2).abs() * ell),
        ]),
        (Quad::Sphere { c: c1, r: r1 }, Quad::Sphere { c: c2, r: r2 }) => {
            all(&[tri((v(c2) - v(c1)).norm()), tri((r1 - r2).abs())])
        }
        (
            Quad::Torus {
                o: o1,
                w: w1,
                big: b1,
                small: s1,
            },
            Quad::Torus {
                o: o2,
                w: w2,
                big: b2,
                small: s2,
            },
        ) => all(&[
            tri(v(w1).cross(v(w2)).norm() * ell),
            tri((v(o2) - v(o1)).norm()),
            tri((b1 - b2).abs()),
            tri((s1 - s2).abs()),
        ]),
        _ => Mag::Off,
    }
}

/// Certified comparison of two intersection curves as point sets.
///
/// `Same` requires the two unordered surface pairs to be certified equal
/// and a point of `a` to lie on `b` (distinct components of one
/// intersection are separated by more than the guard band, or their
/// construction would have been refused). `Different` holds when the
/// surface pairs certainly differ and a point of `a` is certainly off `b`,
/// or when the pairs agree and the point is certainly off.
pub fn compare(a: &SsiCurve, b: &SsiCurve) -> Relation {
    let (a1, a2) = (Quad::of(&a.host), Quad::of(&a.cutter));
    let (b1, b2) = (Quad::of(&b.host), Quad::of(&b.cutter));
    let ell = 1.0
        + a1.size()
        + a2.size()
        + Vec3::from_array(a1.point()).norm()
        + Vec3::from_array(a2.point()).norm();
    let pair = |x: &Quad, y: &Quad| {
        let direct = [same_surface(&a1, x, ell), same_surface(&a2, y, ell)];
        if direct.contains(&Mag::Off) {
            Mag::Off
        } else if direct.iter().all(|m| *m == Mag::On) {
            Mag::On
        } else {
            Mag::Ambiguous
        }
    };
    let p1 = pair(&b1, &b2);
    let p2 = pair(&b2, &b1);
    let surfaces = if p1 == Mag::On || p2 == Mag::On {
        Mag::On
    } else if p1 == Mag::Off && p2 == Mag::Off {
        Mag::Off
    } else {
        Mag::Ambiguous
    };
    let ta = anchor_t(a);
    let pa = a.eval(ta);
    match (surfaces, contains(b, pa)) {
        (_, Mag::Off) => Relation::Different,
        (Mag::On, Mag::On) => {
            let Ok(tb) = param_of(b, pa) else {
                return Relation::Ambiguous;
            };
            let d = a.tangent(ta).dot(b.tangent(tb));
            if d.abs() < 0.5 {
                Relation::Ambiguous
            } else {
                Relation::Same { reversed: d < 0.0 }
            }
        }
        _ => Relation::Ambiguous,
    }
}
