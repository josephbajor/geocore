//! The implicit equation of a carrier along a curve, expanded.
//!
//! Piecewise enclosures of the distance of a curve from a surface lose the
//! cancellation that keeps a ruling on its cone or a circle on its
//! cylinder, and need a piece per `1e-4` of length to see it. Substituting
//! the curve into the surface's quadratic (on a torus quartic) equation
//! gives a polynomial in the parameter of a line, or a trigonometric
//! polynomial of a conic's, whose coefficients carry the cancellation. Their
//! sizes bound the distance over the whole range at once.

use crate::geom::{Curve, Fr, Surface};
use crate::numeric::{IVec3, ipt, ispan, isqrt};
use kcore::interval::Interval;
use kgeom::vec::Vec3;

/// Degree of the torus equation.
const TOP: usize = 4;

/// `Σ even[k]·uᵏ` over `u ∈ [-1, 1]` for a line, or
/// `Σ even[k]·cos kt + odd[k]·sin kt` for a conic.
#[derive(Clone, Copy)]
struct Form {
    trig: bool,
    even: [Interval; TOP + 1],
    odd: [Interval; TOP + 1],
}

impl Form {
    fn constant(trig: bool, c: Interval) -> Form {
        let zero = [ipt(0.0); TOP + 1];
        let mut even = zero;
        even[0] = c;
        Form {
            trig,
            even,
            odd: zero,
        }
    }

    fn plus(mut self, other: Form, factor: Interval) -> Form {
        for k in 0..=TOP {
            self.even[k] = self.even[k] + other.even[k] * factor;
            self.odd[k] = self.odd[k] + other.odd[k] * factor;
        }
        self
    }

    /// Product of two forms of total degree at most [`TOP`].
    fn times(&self, other: &Form) -> Form {
        let mut out = Form::constant(self.trig, ipt(0.0));
        let half = ipt(0.5);
        for i in 0..=TOP {
            for j in 0..=TOP - i {
                if !self.trig {
                    out.even[i + j] = out.even[i + j] + self.even[i] * other.even[j];
                    continue;
                }
                let (d, flip) = if i >= j {
                    (i - j, ipt(1.0))
                } else {
                    (j - i, ipt(-1.0))
                };
                let (cc, ss) = (
                    self.even[i] * other.even[j] * half,
                    self.odd[i] * other.odd[j] * half,
                );
                let (sc, cs) = (
                    self.odd[i] * other.even[j] * half,
                    self.even[i] * other.odd[j] * half,
                );
                out.even[d] = out.even[d] + cc + ss;
                out.even[i + j] = out.even[i + j] + cc - ss;
                out.odd[i + j] = out.odd[i + j] + sc + cs;
                out.odd[d] = out.odd[d] + (sc - cs) * flip;
            }
        }
        out
    }

    /// Enclosure over the whole range.
    fn range(&self) -> Interval {
        let size = |i: Interval| i.lo().abs().max(i.hi().abs());
        let mut spread = 0.0;
        for k in 1..=TOP {
            spread += size(self.even[k]) + size(self.odd[k]);
        }
        self.even[0] + ispan(-spread, spread) * ispan(1.0, 1.0 + 1e-14)
    }
}

/// The curve's coordinates in a frame as forms of its parameter.
fn coordinates(c: &Curve, range: (f64, f64), fr: &Fr) -> [Form; 3] {
    let (trig, base, first, second) = match c {
        Curve::Line { o, d } => {
            let (m, h) = (0.5 * (range.0 + range.1), 0.5 * (range.1 - range.0));
            // Cover the rounding of the middle and half length.
            let h = ipt(h) * ispan(1.0, 1.0 + 1e-14) + ispan(0.0, 1e-15 * m.abs());
            let base = IVec3::of(*o).add(IVec3::of(*d).scale(ipt(m)));
            let zero = IVec3::of(Vec3::new(0.0, 0.0, 0.0));
            (false, base, IVec3::of(*d).scale(h), zero)
        }
        Curve::Circle(f, r) => (
            true,
            IVec3::of(f.o),
            IVec3::of(f.x).scale(ipt(*r)),
            IVec3::of(f.y).scale(ipt(*r)),
        ),
        Curve::Ellipse(f, a, b) => (
            true,
            IVec3::of(f.o),
            IVec3::of(f.x).scale(ipt(*a)),
            IVec3::of(f.y).scale(ipt(*b)),
        ),
    };
    let base = base.sub(IVec3::of(fr.o));
    [fr.x, fr.y, fr.z].map(|axis| {
        let axis = IVec3::of(axis);
        let mut out = Form::constant(trig, base.dot(axis));
        out.even[1] = first.dot(axis);
        out.odd[1] = second.dot(axis);
        out
    })
}

/// Enclosure of the signed distance of the curve from the carrier (the
/// nappe of a cone with this sign) over its whole range, sharp when the
/// curve keeps its distance; `None` for planes, where the plain enclosure is
/// as good, and where a cone's nappe ends.
pub(super) fn offset_range(
    surf: &Surface,
    nappe: f64,
    c: &Curve,
    range: (f64, f64),
) -> Option<Interval> {
    let one = ipt(1.0);
    let [x, y, z] = coordinates(c, range, surf.frame());
    let rho2 = x.times(&x).plus(y.times(&y), one);
    let level = |f: Form, r: Interval| f.plus(Form::constant(f.trig, r), ipt(-1.0));
    let root = |f: &Form| isqrt(f.range());
    match surf {
        Surface::Plane(_) => None,
        // |p| − r = (|p|² − r²) / (|p| + r)
        Surface::Cyl(_, r) => {
            let r = ipt(*r);
            let q = level(rho2, r.square());
            q.range().checked_div(root(&rho2) + r)
        }
        Surface::Sphere(_, r) => {
            let r = ipt(*r);
            let all = rho2.plus(z.times(&z), one);
            let q = level(all, r.square());
            q.range().checked_div(root(&all) + r)
        }
        Surface::Cone(k) => {
            let tan = ipt(k.sa).checked_div(ipt(k.ca))?;
            let w = Form::constant(z.trig, ipt(k.r)).plus(z, tan);
            let q = rho2.plus(w.times(&w), ipt(-1.0));
            let wide = w.range() * ipt(nappe);
            if wide.lo() <= 0.0 {
                return None;
            }
            (q.range() * ipt(k.ca)).checked_div(root(&rho2) + wide)
        }
        // With h the distance from the spine: q = (h² − r²)(g² − r²), g the
        // distance from the far side of the spine, g ≥ R > r.
        Surface::Torus(_, big, small) => {
            let (big, small) = (ipt(*big), ipt(*small));
            let all = rho2.plus(z.times(&z), one);
            let n = level(all, small.square() - big.square());
            let q = n.times(&n).plus(rho2, ipt(-4.0) * big.square());
            let rho = root(&rho2);
            let height = z.range().square();
            let far = (rho + big).square() + height - small.square();
            let near = isqrt((rho - big).square() + height) + small;
            q.range().checked_div(far * near)
        }
    }
}
