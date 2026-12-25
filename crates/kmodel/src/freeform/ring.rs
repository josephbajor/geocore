//! Scalars the Bernstein evaluators run over.
//!
//! One formula, several scalars: [`Iv`] gives enclosures, `Jet<Iv, N>`
//! enclosures of Taylor coefficients along a curve, and [`Civ`] enclosures
//! over complex parameter boxes, from which the quadrature error bounds of
//! [`super::quad2`] follow. Coefficients are always real intervals.

use core::ops::{Add, Mul, Neg, Sub};

use crate::ssi::num::{Iv, Jet, Num};

/// A commutative ring containing the real intervals.
pub trait Ring:
    Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Neg<Output = Self>
{
    /// The constant `x`.
    fn of(x: Iv) -> Self;
    /// Product with a real interval.
    fn times(self, k: Iv) -> Self;
}

/// A [`Ring`] with the partial operations rational surfaces and areas need.
/// Where the operation is undefined the result is unbounded, never wrong.
pub trait Field: Ring {
    /// Quotient.
    fn over(self, d: Self) -> Self;
    /// Principal square root.
    fn root(self) -> Self;
}

impl Ring for Iv {
    fn of(x: Iv) -> Iv {
        x
    }
    fn times(self, k: Iv) -> Iv {
        self * k
    }
}

impl Field for Iv {
    fn over(self, d: Iv) -> Iv {
        Num::div(self, d)
    }
    fn root(self) -> Iv {
        Num::sqrt(self)
    }
}

/// Plain evaluation: enclosures of constants are read as their middle.
impl Ring for f64 {
    fn of(x: Iv) -> f64 {
        x.mid()
    }
    fn times(self, k: Iv) -> f64 {
        self * k.mid()
    }
}

impl Field for f64 {
    fn over(self, d: f64) -> f64 {
        self / d
    }
    fn root(self) -> f64 {
        Num::sqrt(self)
    }
}

impl<const N: usize> Ring for Jet<Iv, N> {
    fn of(x: Iv) -> Self {
        Jet::cst(x)
    }
    fn times(self, k: Iv) -> Self {
        self.mul_s(k)
    }
}

impl<const N: usize> Field for Jet<Iv, N> {
    fn over(self, d: Self) -> Self {
        self.div(d)
    }
    fn root(self) -> Self {
        self.sqrt()
    }
}

/// A complex rectangle `re + i·im`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Civ {
    /// Real parts.
    pub re: Iv,
    /// Imaginary parts.
    pub im: Iv,
}

impl Civ {
    /// Every complex number.
    pub const WHOLE: Civ = Civ {
        re: Iv::WHOLE,
        im: Iv::WHOLE,
    };

    /// Largest modulus of a member.
    pub fn mag(self) -> f64 {
        (self.re.sqr() + self.im.sqr()).root().hi()
    }
}

impl Add for Civ {
    type Output = Civ;
    fn add(self, o: Civ) -> Civ {
        Civ {
            re: self.re + o.re,
            im: self.im + o.im,
        }
    }
}

impl Sub for Civ {
    type Output = Civ;
    fn sub(self, o: Civ) -> Civ {
        Civ {
            re: self.re - o.re,
            im: self.im - o.im,
        }
    }
}

impl Neg for Civ {
    type Output = Civ;
    fn neg(self) -> Civ {
        Civ {
            re: -self.re,
            im: -self.im,
        }
    }
}

impl Mul for Civ {
    type Output = Civ;
    fn mul(self, o: Civ) -> Civ {
        Civ {
            re: self.re * o.re - self.im * o.im,
            im: self.re * o.im + self.im * o.re,
        }
    }
}

impl Ring for Civ {
    fn of(x: Iv) -> Civ {
        Civ {
            re: x,
            im: Iv::pt(0.0),
        }
    }
    fn times(self, k: Iv) -> Civ {
        Civ {
            re: self.re * k,
            im: self.im * k,
        }
    }
}

impl Field for Civ {
    fn over(self, d: Civ) -> Civ {
        let norm = d.re.sqr() + d.im.sqr();
        if norm.lo() <= 0.0 || !norm.is_finite() {
            return Civ::WHOLE;
        }
        let top = self
            * Civ {
                re: d.re,
                im: -d.im,
            };
        Civ {
            re: Num::div(top.re, norm),
            im: Num::div(top.im, norm),
        }
    }

    /// The principal root on the right half-plane. Elsewhere, on a box
    /// without zero, a box that holds both roots: a function without zeros
    /// on a simply connected region has an analytic root there, and only
    /// its size is known from this. A box with zero has no analytic root.
    fn root(self) -> Civ {
        if !self.re.is_finite() || !self.im.is_finite() {
            return Civ::WHOLE;
        }
        if self.re.lo() <= 0.0 {
            if self.re.has_zero() && self.im.has_zero() {
                return Civ::WHOLE;
            }
            let r = Iv::pt(self.mag()).root().hi();
            let side = Iv::new(-r, r);
            return Civ { re: side, im: side };
        }
        // With z = x + iy, √z has real part √((|z|+x)/2) and imaginary part
        // of magnitude √((|z|−x)/2) = |y| / (2 Re √z).
        let modulus = (self.re.sqr() + self.im.sqr()).root();
        let re = ((modulus + self.re).times(Iv::pt(0.5))).root();
        let im = Num::div(self.im, re.times(Iv::pt(2.0)));
        Civ { re, im }
    }
}

/// Dot product.
pub fn dot<T: Ring>(a: &[T; 3], b: &[T; 3]) -> T {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Cross product.
pub fn cross<T: Ring>(a: &[T; 3], b: &[T; 3]) -> [T; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Difference of vectors.
pub fn minus<T: Ring>(a: &[T; 3], b: &[T; 3]) -> [T; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// Enclosure of the Euclidean norm.
pub fn norm(a: &[Iv; 3]) -> Iv {
    (a[0].sqr() + a[1].sqr() + a[2].sqr()).root()
}

/// Point box of a float vector.
pub fn point(p: kgeom::vec::Vec3) -> [Iv; 3] {
    [Iv::pt(p.x), Iv::pt(p.y), Iv::pt(p.z)]
}
