//! How far an open component must be followed: the part of its domain that
//! can come near a given ball.

use kgeom::vec::Point3;

use super::curve::{Branch, Domain, Prepared, SsiCurve};
use super::fiber::Fibers;
use super::num::{Iv, Jet};
use super::trig::Trig;

/// Halvings of an end piece tried before giving up.
const HALVINGS: u32 = 200;

impl SsiCurve {
    /// A box around the arc over `range`, a few percent larger than the
    /// arc; the box of the arc's ends where no enclosure is finite.
    pub fn reach_box(&self, range: (f64, f64)) -> (Point3, Point3) {
        let prep = self.prepare();
        let (a, b) = (prep.eval(range.0), prep.eval(range.1));
        let mut out = (a.min(b), a.max(b));
        let n = 64;
        let at = |k: u32| range.0 + (range.1 - range.0) * f64::from(k) / f64::from(n);
        for k in 0..n {
            let x = prep.cell_box(Iv::new(at(k), at(k + 1)));
            if x.iter().all(|i| i.is_finite()) {
                out.0 = out.0.min(Point3::new(x[0].lo(), x[1].lo(), x[2].lo()));
                out.1 = out.1.max(Point3::new(x[0].hi(), x[1].hi(), x[2].hi()));
            }
        }
        out
    }
}

impl Prepared {
    /// A closed parameter interval inside the domain that holds every point
    /// of the component within `radius` of `center`: the full period of a
    /// closed component, and for an open one the domain without two end
    /// pieces on which the fiber coordinate is certified too large. `None`
    /// when an end cannot be certified.
    pub fn window(&self, center: Point3, radius: f64) -> Option<(f64, f64)> {
        let (lo, hi) = match self.curve.domain {
            Domain::Periodic { period } => return Some((0.0, period)),
            Domain::Open { lo, hi } => (lo, hi),
        };
        let Fibers::Lines { frame, r, l, .. } = self.curve.fibers else {
            return None;
        };
        // `|P − O| ≥ |s| − r` for the point at fiber coordinate `s` of a
        // ruling, `O` the frame origin.
        let far = (radius + r + (center - frame.origin()).norm()) * (1.0 + 1e-9);
        if !(far.is_finite() && lo < hi) {
            return None;
        }
        let beyond = |a: f64, b: f64| {
            let zeta = Iv::new(a, b) * Iv::pt(self.curve.dir) + Iv::pt(self.curve.off);
            self.fiber_beyond(zeta, l, far)
        };
        let end = |piece: &dyn Fn(f64) -> (f64, f64)| {
            let mut d = 0.25 * (hi - lo);
            for _ in 0..HALVINGS {
                let (a, b) = piece(d);
                if beyond(a, b) {
                    return Some(d);
                }
                d *= 0.5;
            }
            None
        };
        let window = (lo + end(&|d| (lo, lo + d))?, hi - end(&|d| (hi - d, hi))?);
        (lo < window.0 && window.0 < window.1 && window.1 < hi).then_some(window)
    }

    /// Whether the coordinate `s` on line fibers (length unit `l`) certainly
    /// exceeds `far` in magnitude for every `ζ` of a cell.
    fn fiber_beyond(&self, zeta: Iv, l: f64, far: f64) -> bool {
        let at = |p: &Trig<f64>, u: Iv| Trig { c: p.c.map(Iv::pt) }.at1(u);
        let (u, sign) = match self.curve.branch {
            // `s = num / den`.
            Branch::Graph { .. } => {
                return at(&self.g, zeta).mig() > far * at(&self.den, zeta).mag();
            }
            Branch::Root { sign, nodes } if nodes.list().is_empty() => (zeta, Iv::pt(sign)),
            Branch::Loop { u0, u1, nodes } if nodes.list().is_empty() => {
                let (sn, co) = Jet::<Iv, 1>::cst(zeta).sincos();
                let sign = if co.v().lo() > 0.0 {
                    Iv::pt(1.0)
                } else if co.v().hi() < 0.0 {
                    Iv::pt(-1.0)
                } else {
                    Iv::new(-1.0, 1.0)
                };
                let u = sn.v() * Iv::pt(0.5 * (u1 - u0)) + Iv::pt(0.5 * (u0 + u1));
                (u, sign)
            }
            // The root changes sign at each node.
            _ => return false,
        };
        // With `D = p² + q²`, `n = p w − σ q`, `m = q w + σ p` and
        // `σ² = D − w²`: `s = l m / (D + n)` and `m² = (D − n)(D + n)`, so
        // `|s| = l (D − n) / |m|` wherever `D − n > 0`, poles included.
        let (p, q, w) = (at(&self.cf.p, u), at(&self.cf.q, u), at(&self.cf.w, u));
        let d = at(&self.cf.d, u);
        let sigma = sign
            * Iv::new(
                d.lo().max(0.0).sqrt() * (1.0 - 1e-15),
                d.hi().max(0.0).sqrt() * (1.0 + 1e-15),
            );
        let rest = p.sqr() + q.sqr() - (p * w - sigma * q);
        rest.lo() > 0.0 && l * rest.lo() * (1.0 - 1e-12) > far * (q * w + sigma * p).mag()
    }
}

#[cfg(test)]
mod tests {
    use kgeom::frame::Frame;
    use kgeom::surface::{Cone, Cylinder, Plane};
    use kgeom::vec::Vec3;

    use super::*;
    use crate::brep::BrepSurface;
    use crate::ssi::{Component, components};

    /// No sampled point outside the window is within the radius, for open
    /// components of random cone sections of every branch kind.
    #[test]
    fn nothing_near_lies_outside_the_window() {
        let mut state = 11u64;
        let mut next = move || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        let (mut graphs, mut loops, mut roots, mut certified) = (0, 0, 0, 0);
        for case in 0..400 {
            let mut v = |k: f64| Vec3::new(next() - 0.5, next() - 0.5, next() - 0.5) * k;
            let f = Frame::from_z(v(2.0), v(1.0)).unwrap();
            let g = Frame::from_z(v(2.0), v(1.0)).unwrap();
            let host = BrepSurface::Cone(Cone::new(f, 1.0, 0.2 + next()).unwrap());
            let other = match case % 3 {
                0 => BrepSurface::Cone(Cone::new(g, 0.8, 0.2 + next()).unwrap()),
                1 => BrepSurface::Cylinder(Cylinder::new(g, 0.3 + next()).unwrap()),
                _ => BrepSurface::Plane(Plane::new(g)),
            };
            let Ok(found) = components(&host, &other) else {
                continue;
            };
            for c in &found.components {
                let Component::Curve(c) = c else { continue };
                let Domain::Open { lo, hi } = c.domain() else {
                    continue;
                };
                match c.branch() {
                    Branch::Graph { .. } => graphs += 1,
                    Branch::Loop { .. } => loops += 1,
                    Branch::Root { .. } => roots += 1,
                }
                let prep = c.prepare();
                let radius = 3.0;
                let Some((a, b)) = prep.window(Point3::default(), radius) else {
                    continue;
                };
                certified += 1;
                for i in 1..2000 {
                    let t = lo + (hi - lo) * f64::from(i) / 2000.0;
                    assert!(
                        (a..=b).contains(&t) || prep.eval(t).norm() > radius,
                        "case {case} {:?} t {t} window {a} {b}",
                        c.branch()
                    );
                }
            }
        }
        eprintln!("graphs {graphs} loops {loops} roots {roots} certified {certified}");
        assert!(loops > 20 && graphs + roots > 20);
        assert_eq!(certified, graphs + loops + roots);
    }
}
